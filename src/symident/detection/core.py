"""The detection pipeline: model preprocessing, coordinate trafos, conditions and the engines."""

import re
import time
import warnings

import numpy as np

from .. import session, state
from ..errors import ROUTE_FAILS, SYMPY_FAILS, InputError, swallow, sympy_fail
from ..options import reconst_control
from ..par import process_map
from ..rexpr import (
    eqn_lines,
    eval_numeric,
    exact_numbers,
    free_exponent_bases,
    get_symbols,
    is_number,
    replace_symbols,
    subst,
    sym_sort,
    tokens,
)
from ..sym.charts import log_arg_chart, log_arg_event, sign_chart
from ..sym.exact import bounded_cancel, linear_in, vanishes
from ..sym.parse import CLEAR_TERMS, expand_small, model_sympify, to_r
from ..sym.scaling import scaling_symmetries_multi, verify_scalings
from ..sym.steady import branch_premises, eliminant_notes
from ..sym.switching import hybrid_model
from ..sym.symbolic import observability_sympy_multi
from ..sym.tape import _OP_SPOW, compile_observability_tape_multi
from .classify import relabel_directions
from .conditions import (
    Grid,
    as_events,
    at_time,
    event_pinned_states,
    grid_pinned_states,
    initial_value_split,
    log_param_back,
    num_str,
    rename_result,
    resolve_conditions,
    scaling_component,
    start_time,
)
from .cq import (
    check_conserved,
    cq_events,
    equil_zero_branches,
    no_nonnegative_rest,
    pivot_decomposition,
    substitute_cq,
)
from .finalize import finalize, log_arg_back
from .gauge import gauge_suggest, gauged_detection
from .inputs import check_arguments
from .numbase import EXP_REFUSAL, numeric_bases, restore
from .observability import observability_analytic_multi


def _clean(e):
    if e is None:
        return None
    return {str(k): to_r(v) for k, v in dict(e).items()}


def _log_coordinates(trafo, exprs):
    """The coordinates that enter the trafo only through b^theta, or none on failure."""
    from ..sym.charts import log_coordinates

    trafos = [dict(t) for t in trafo if t] if isinstance(trafo, (list, tuple)) else [dict(trafo or {})]
    try:
        return log_coordinates(trafos, [str(e) for e in exprs])
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return []


def _sub_or_none(fn, e):
    return None if e is None else fn(e)


def _at_start(ic, start):
    """Initial values `ic` with the clock evaluated at the start."""
    return None if ic is None else {k: at_time(v, start) for k, v in ic.items()}


def _free_name(name, taken):
    """`name`, with underscores appended while it is in `taken`."""
    while name in taken:
        name += "_"
    return name


def _clock_texts(fdyn, gset, cond_subs, conditions):
    """The right-hand sides, observables, per-condition trafo values and grid strings: the expressions of the model that
    may depend on time."""
    texts = list(fdyn.values()) + [v for g in gset if g for v in g.values()]
    texts += [v for cs in cond_subs or [] if cs for v in cs.values()]
    if conditions is not None:
        texts += [v for vals in conditions.cols.values() for v in vals if isinstance(v, str)]
    return texts


def _clock_offset(fdyn, gset, cond_subs, conditions, tt0):
    """The model evaluated at time + tt0, for a clock that is zero at the start tt0."""
    sub = subst(["time"], [exact_numbers(f"time + {num_str(tt0)}" if tt0 > 0 else f"time - {num_str(-tt0)}")])
    fdyn = {k: v if k == "time" else sub(v) for k, v in fdyn.items()}
    gset = [_sub_or_none(sub, g) for g in gset]
    cond_subs = None if cond_subs is None else [{k: sub(v) for k, v in (cs or {}).items()} for cs in cond_subs]
    if conditions is not None:
        conditions = Grid(
            conditions.rows,
            {c: [sub(v) if isinstance(v, str) else v for v in vals] for c, vals in conditions.cols.items()},
        )
    return fdyn, gset, cond_subs, conditions


def _zeroed(before, after):
    """The right-hand sides `after`, with "0" for each one that vanishes identically after the substitution in
    `before`."""

    out = {}
    for k, v in after.items():
        if v != before.get(k) and str(v) != "0":
            try:
                v = "0" if expand_small(model_sympify(v), CLEAR_TERMS) == 0 else v
            except SYMPY_FAILS as exc:
                sympy_fail(exc)
        out[k] = v
    return out


def _undecided(k, what):
    session.note("limits", f"whether the right-hand side of {k} {what} is undecided within the caps of the zero test")


def _rest_idle_states(fdyn, forcings, zero=()):
    """Non-input states whose right-hand side, nonzero as written, vanishes with the inputs and `zero` at zero."""
    import sympy as spy

    from ..sym.parse import _make_local_parse

    _, parse = _make_local_parse([f"{k} = {v}" for k, v in fdyn.items()])
    at0 = {spy.Symbol(u): 0 for u in list(forcings) + list(zero)}
    out = []
    for k, v in fdyn.items():
        if k in set(forcings) or k in set(zero):
            continue
        e = parse(str(v).replace("^", "**"))
        zero_there = e != 0 and vanishes(e.xreplace(at0))
        if zero_there is None:
            _undecided(k, "vanishes with the inputs at zero")
        elif zero_there:
            out.append(k)
    return out


def _ode_zeros(fdyn, forcings, known=(), nonzero=()):
    """(forced, open): the states forced to zero by a linear right-hand side, and those whose coefficient vanishes
    together with other states; none of `nonzero`."""
    import sympy as spy

    from ..sym.parse import _make_local_parse

    _, parse = _make_local_parse([f"{k} = {v}" for k, v in fdyn.items()])
    rhs = {k: parse(str(v).replace("^", "**")) for k, v in fdyn.items()}
    zero = {spy.Symbol(u): 0 for u in list(forcings) + list(known)}
    found = []

    def may_vanish(e):
        # undecided counts as vanishing: the state is then a named branch and not forced to zero
        return e.has(spy.nan, spy.zoo) or vanishes(e) is not False or vanishes(spy.fraction(spy.together(e))[1]) is True

    while True:
        cand = {}
        for k, e in rhs.items():
            if k in found or k in forcings or k in known or k in nonzero:
                continue
            x = spy.Symbol(k)
            e0 = expand_small(e.xreplace(zero), CLEAR_TERMS)
            if e0.xreplace({x: 0}) != 0:
                continue
            linear = linear_in(spy.fraction(spy.together(e0))[0], x)
            if linear is None:
                _undecided(k, f"is linear in {k}")
            a = spy.diff(e0, x).xreplace({x: 0}) if linear else spy.Integer(0)
            if a != 0:
                cand[k] = a
        new = [k for k, a in cand.items() if not may_vanish(a.xreplace({spy.Symbol(o): 0 for o in cand if o != k}))]
        if not new:
            return found, list(cand)
        found += new
        zero.update({spy.Symbol(k): 0 for k in new})


def _zero_face(fdyn, forcings, known=(), nonzero=()):
    """The largest set of states whose right-hand sides all vanish with the set, the inputs and `known` at zero, with a
    Jacobian on the set invertible at generic values: an invariant face that rests at zero. States in the support of a
    left kernel vector of that Jacobian, such as those of a conserved total, are excluded. None of `nonzero`."""
    import random

    import sympy as spy

    from ..sym.parse import _make_local_parse

    _, parse = _make_local_parse([f"{k} = {v}" for k, v in fdyn.items()])
    rhs = {k: parse(str(v).replace("^", "**")) for k, v in fdyn.items()}
    base = {spy.Symbol(u): 0 for u in list(forcings) + list(known)}
    face = [k for k in rhs if k not in set(forcings) | set(known) | set(nonzero) and rhs[k] != 0]
    rng = random.Random(1)
    while face:
        at = {**base, **{spy.Symbol(k): 0 for k in face}}
        keep = [k for k in face if vanishes(rhs[k].xreplace(at)) is True]
        if keep != face:
            face = keep
            continue
        J = spy.Matrix([[spy.diff(rhs[k], spy.Symbol(j)).xreplace(at) for j in face] for k in face])
        vals = {x: spy.Integer(rng.randrange(2, 10**6)) for x in J.free_symbols}
        left = J.xreplace(vals).T.nullspace()
        if not left:
            return face
        drop = {face[i] for v in left for i in range(len(face)) if v[i] != 0}
        face = [k for k in face if k not in drop]
    return []


# results of _rest_zeros() with the branch notes, by model; a detection asks for them once per pass and pivot set
_REST_ZEROS: dict = {}


def _rest_zeros(fdyn, reactions, forcings, nonzero=()):
    """The states at zero at rest: those forced by the network and the right-hand sides, then one per branch, recorded
    as a note; none of `nonzero` (``free_initial``), whose resting value is free."""
    net = None
    if reactions is not None:
        S = np.nan_to_num(np.asarray(reactions["smatrix"], dtype=float))
        net = (S.tobytes(), S.shape, tuple(map(str, reactions["species"])), tuple(map(str, reactions["rates"])))
    key = (tuple((str(k), str(v)) for k, v in fdyn.items()), net, tuple(forcings), tuple(nonzero))
    if key not in _REST_ZEROS:
        if len(_REST_ZEROS) >= 16:
            _REST_ZEROS.clear()
        _REST_ZEROS[key] = _rest_zeros_noted(fdyn, reactions, forcings, nonzero)
    zero, notes = _REST_ZEROS[key]
    for n in notes:
        session.note("branches", n)
    return list(zero)


def _rest_zeros_noted(fdyn, reactions, forcings, nonzero):
    """(zero, notes) of _rest_zeros()."""
    zero, notes = [], []
    nonzero = [x for x in nonzero if x in fdyn]
    if reactions is not None:
        zero, notes = equil_zero_branches(reactions["smatrix"], reactions["species"], reactions["rates"], forcings)
        zero = [z for z in zero if z not in set(nonzero)]
    while True:
        forced, open_ = _ode_zeros(fdyn, forcings, zero, nonzero)
        zero = list(dict.fromkeys(zero + forced))
        if not open_:
            face = _zero_face(fdyn, forcings, zero, nonzero)
            if face:
                notes.append(
                    f"the resting states {', '.join(face)}: their right-hand sides vanish where all of them are "
                    "zero; the result holds for them at zero, `free_initial` takes another branch"
                )
            return list(dict.fromkeys(zero + face)), notes
        notes.append(
            f"the resting states {', '.join(open_)}: the right-hand side of {open_[0]} "
            f"vanishes at {open_[0]} = 0 and where another of them is zero; the result holds "
            f"for {open_[0]} = 0"
        )
        zero.append(open_[0])


def _note_signed_totals(totals, cq, positive):
    """Record a limit for each total of `reduce_cq` with coefficients of both signs, a coordinate assumed to be
    positive."""
    dec = cq.get("decomposition")
    if dec is None or positive is False:
        return
    for ci in cq["cq_info"]:
        name = ci["total_name"]
        if positive is not True and name not in set(map(str, positive)):
            continue
        row = dec["C"][list(totals).index(name)]
        if (row > 1e-12).any() and (row < -1e-12).any():
            session.note(
                "limits",
                f"the total {name} = {totals[name]} has coefficients of both signs; as a "
                "coordinate it is taken positive",
            )


def _zero_factor(fdyn, x, zero, forcings):
    """(a, states of a), where the right-hand side of the state `x` at rest equals x times a, with the other states of
    `zero` and the inputs at zero; None if it has no such factor."""
    import sympy as spy

    from ..sym.parse import _make_local_parse

    _, parse = _make_local_parse([f"{k} = {v}" for k, v in fdyn.items()])
    at0 = {spy.Symbol(u): 0 for u in list(forcings) + list(zero) if u != x}
    try:
        a = bounded_cancel(parse(str(fdyn[x]).replace("^", "**")).xreplace(at0) / spy.Symbol(x))
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return None
    if a is None or spy.Symbol(x) in a.free_symbols or spy.fraction(a)[1].has(spy.Symbol(x)):
        return None
    return a, {str(v) for v in a.free_symbols} & (set(fdyn) - set(zero) - set(forcings))


def _note_zero_branches(fdyn, zero, totals, forcings, free_initial):
    """Record a branch note for each state of a total at zero at rest whose right-hand side is the state times a factor
    of other states: on the branch where that factor vanishes, the state rests away from zero."""
    if not totals or not zero:
        return
    inside = set(get_symbols([str(v) for v in totals.values()]))
    for x in zero:
        if x not in inside or x in set(free_initial):
            continue
        za = _zero_factor(fdyn, x, zero, forcings)
        if za is not None and za[1]:
            session.note(
                "branches",
                f"{x} rests at zero; the resting set also has a branch with {x} away from "
                f"zero, where {str(za[0]).replace('**', '^')} = 0, which free_initial=['{x}'] "
                "takes without reduce_cq",
            )


def _free_zero_states(fdyn, reactions, forcings, free_initial):
    """The states at zero at rest with the states of `free_initial` away from zero; raises an InputError for such a
    state that rests at zero on every branch."""
    zero = _rest_zeros_noted(fdyn, reactions, forcings, ())[0] if free_initial else []
    hit = [x for x in free_initial if x in set(zero)]
    if not hit:
        return _rest_zeros(fdyn, reactions, forcings)
    others = [z for z in zero if z not in set(hit)]
    for x in hit:
        # with the other states of free_initial away from zero, a state whose balance is x times a factor free of
        # the states rests at zero
        za = _zero_factor(fdyn, x, others, forcings)
        if za is not None and not za[1]:
            raise InputError(f"`free_initial` names {x}, which rests at zero at every resting state")
    session.note(
        "branches",
        f"free_initial: {', '.join(hit)} {'rests' if len(hit) == 1 else 'rest'} away from "
        "zero; the result holds on that branch of the resting set",
    )
    return _rest_zeros(fdyn, reactions, forcings, free_initial)


def _drop_sinks(fdyn, g_exprs, trafo, events, reactions, totals, keep, zero=(), forcings=()):
    """The model without the states that occur in no right-hand side, observable, event or trafo value."""
    import sympy as spy

    trafos = (trafo if isinstance(trafo, (list, tuple)) else [trafo]) if trafo is not None else []
    rhs = list(fdyn.values())
    if zero and not events:
        at0 = {spy.Symbol(z): 0 for z in zero}
        rhs = [to_r(model_sympify(e).xreplace(at0)) for e in rhs]
    used = set(
        get_symbols(
            rhs
            + list(g_exprs)
            + [str(v) for t in trafos if t for v in dict(t).values()]
            + [str(e["value"]) for e in events]
            + [str(e["time"]) for e in events]
        )
    )
    sinks = [s for s in fdyn if s not in used and s not in set(keep) and s not in set(zero)]
    if totals and sinks:
        # a species of a total idle at rest stays: without it the others of the total rest at any sum
        in_totals = set(get_symbols([str(v) for v in totals.values()]))
        cand = {s: fdyn[s] for s in sinks if s in in_totals}
        idle = set(_rest_idle_states(cand, forcings, zero)) | {s for s, v in cand.items() if model_sympify(str(v)) == 0}
        sinks = [s for s in sinks if s not in idle]
        if moving := sorted(set(cand) - idle):
            session.note(
                "limits",
                f"the species {', '.join(moving)} of a total, which nothing reads, need not rest; the resting state "
                "is solved without them",
            )
    if not sinks:
        return fdyn, trafo, events, reactions, totals, []
    drop = set(sinks)
    fdyn = {k: v for k, v in fdyn.items() if k not in drop}

    def strip(t):
        return None if t is None else {k: v for k, v in dict(t).items() if k not in drop}

    trafo = [strip(t) for t in trafo] if isinstance(trafo, (list, tuple)) else strip(trafo)
    events = [e for e in events if e["var"] not in drop]
    if reactions is not None:
        keep_cols = [j for j, sp in enumerate(reactions["species"]) if sp not in drop]
        reactions = dict(
            reactions,
            species=[reactions["species"][j] for j in keep_cols],
            smatrix=[[row[j] for j in keep_cols] for row in reactions["smatrix"]],
        )
    if totals:
        totals = {k: v for k, v in totals.items() if not drop & set(get_symbols([str(v)]))}
    # a dropped state that still multiplies a state at zero becomes a known constant, so
    # that the rate constants of that state stay coordinates
    held = sorted(drop & set(get_symbols(list(fdyn.values()))))
    return fdyn, trafo, events, reactions, totals, held


def _off_domain(exprs, positive, generic=()):
    """The message for a logarithm or a fractional or symbolic power whose argument is not positive by the declared
    signs, or None."""
    import sympy as spy

    from ..sym.domain import is_positive

    # the `generic` symbols take values of their own and count as positive
    every = positive is True
    pos = set(generic) | (set() if positive in (True, False, None) else set(positive))
    # conditions repeat the same initial values
    for e in dict.fromkeys(map(str, exprs)):
        try:
            x = model_sympify(e)
        except SYMPY_FAILS as exc:
            sympy_fail(exc)
            continue
        for a in x.atoms(spy.log, spy.Pow):
            if isinstance(a, spy.log):
                u, what = a.args[0], "argument"
            elif not a.exp.is_number:
                u, what = a.base, "base"
            elif a.exp.is_Rational and not a.exp.is_Integer:
                u, what = a.base, "argument"
            else:
                continue
            if u.is_number:
                continue
            # coordinates are real; the declared ones and expressions positive
            names = sorted(v for v in pos if re.fullmatch(r"[A-Za-z_.][A-Za-z0-9_.]*", v))
            if is_positive(u, True if every else names) or (not every and is_positive(u, sorted(pos))):
                continue
            bad = [] if every else sym_sort([str(s) for s in u.free_symbols if str(s) not in pos])
            return (
                f"{str(a).replace('**', '^')} needs a positive {what} (`positive`): "
                f"{', '.join(bad) or str(u)} not declared positive"
            )
    return None


# piecewise constant functions with a jump at every integer
_STEPS = ("floor", "ceiling", "round")


def _check_steps(kw):
    """Raise a ValueError for a call of floor(), ceiling() or round() in the model."""
    texts = []
    for key in ("f", "g", "trafo", "events"):
        for x in kw.get(key) if isinstance(kw.get(key), (list, tuple)) else [kw.get(key)]:
            texts += [str(v) for v in (x.values() if isinstance(x, dict) else [x]) if v is not None]
    # conditions repeat the same texts; a text without the name of a step function holds no call of it
    for t in dict.fromkeys(texts):
        if not any(n in t for n in _STEPS):
            continue
        hit = [n for k, n in tokens(t) if k == "fun" and n in _STEPS]
        if hit:
            raise ValueError(
                f"{hit[0]}() in {t} jumps at every integer of the argument and is constant "
                "in between; symident does not analyze it: write the steps it takes with "
                "piecewise() on their thresholds"
            )


def _check_names(kw):
    """Raise a ValueError for a state, parameter or input named pi."""
    names = list(dict(kw.get("f") or {}))
    for key in ("parameters", "fixed", "forcings", "free_initial", "unknown_inputs", "known_inputs"):
        names += [str(x) for x in kw.get(key) or []]
    trafo = kw.get("trafo")
    for t in trafo if isinstance(trafo, (list, tuple)) else [trafo]:
        names += list(dict(t or {}))
    names += [str(e.get("var")) for e in kw.get("events") or []]
    if "pi" in names:
        raise ValueError("pi is the number in the equations and cannot name a state, parameter or input")


_NAME = re.compile(r"[A-Za-z.][A-Za-z0-9._]*")


def _check_input_starts(kw):
    """Raise a ValueError for an initial value of an input in `trafo` or a condition column: inputs start at zero."""
    trafo = kw.get("trafo")
    grid = Grid.from_any(kw.get("conditions"))
    for u in [str(u) for u in kw.get("forcings") or []]:
        vals = [
            num_str(dict(t or {}).get(u, "0")).strip() for t in (trafo if isinstance(trafo, (list, tuple)) else [trafo])
        ]
        if grid is not None and u in grid.colnames():
            vals += [grid.cell(i, u) for i in range(grid.nrow)]
        bad = [v for v in vals if v not in ("0", u)]
        if bad:
            raise ValueError(
                f"the input {u} starts at zero and cannot take the initial value {bad[0]}; an event "
                f"sets it, such as {{'var': '{u}', 'time': 0, 'value': '{bad[0]}', "
                "'method': 'replace'}"
            )


def _check_declared(kw, known):
    """Raise a ValueError for a declared name that does not occur in the model; for such a name in `positive`, issue a
    warning."""
    f = {str(k): str(v) for k, v in dict(kw.get("f") or {}).items()}
    states = set(f)
    eq = set(get_symbols(_model_texts(kw)))
    trafo = kw.get("trafo")
    trafos = [dict(t or {}) for t in (trafo if isinstance(trafo, (list, tuple)) else [trafo])]
    events = as_events(kw.get("events"))
    grid = Grid.from_any(kw.get("conditions"))
    totals = dict(kw.get("totals") or {})
    texts = (
        [str(v) for t in trafos for v in t.values()]
        + [e["value"] for e in events]
        + [e["time"] for e in events]
        + [str(v) for v in totals.values()]
    )
    if grid is not None:
        texts += [v for vals in grid.cols.values() for v in vals if isinstance(v, str)]
    names = states | eq | {str(k) for t in trafos for k in t} | set(get_symbols(list(dict.fromkeys(texts))))
    if kw.get("reduce_cq"):
        names |= set(totals)
    unknown = {str(w) for w in kw.get("unknown_inputs") or []}
    checks = [
        (
            [u for u in known if u in states],
            "known input {} has an equation in `odes`; a known input is a function of time without one",
        ),
        ([u for u in known if u not in eq], "known input {} enters no right-hand side or observable"),
        (
            [str(u) for u in kw.get("forcings") or [] if str(u) not in states],
            "input {} is not a state of `odes`; an input is a state that events set",
        ),
        (
            [e["var"] for e in events if e["var"] not in states and e["var"] not in unknown],
            "an event changes {}, which is not a state of `odes`",
        ),
        (
            [c for c in (grid.colnames() if grid is not None else []) if c not in names],
            "the condition column {} names no symbol of the model",
        ),
        (
            [str(x) for x in kw.get("fixed") or [] if str(x) not in names],
            "`fixed` names {}, which is no symbol of the model",
        ),
        (
            [str(x) for x in kw.get("parameters") or [] if str(x) not in names],
            "`parameters` names {}, which is no symbol of the model",
        ),
    ]
    for bad, why in checks:
        if bad:
            raise InputError(why.format(bad[0]))
    pos = kw.get("positive")
    if isinstance(pos, (list, tuple)):
        bad = [str(p) for p in pos if _NAME.fullmatch(str(p)) and str(p) not in names]
        if bad:
            warnings.warn(
                f"`positive` names {', '.join(bad)}, which {'is' if len(bad) == 1 else 'are'} no "
                "symbol of the model; ignored",
                stacklevel=3,
            )


def _model_texts(kw):
    """The right-hand sides and observables of the detection arguments `kw`."""
    gs = kw.get("g")
    return [str(v) for v in dict(kw.get("f") or {}).values()] + [
        str(v) for g in (gs if isinstance(gs, (list, tuple)) else [gs]) for v in dict(g or {}).values()
    ]


def _check_unknown_inputs(kw):
    """Raise a ValueError for unknown inputs in a model or with a setting for which they are not supported yet."""
    unknown = [str(w) for w in kw.get("unknown_inputs") or []]
    if not unknown:
        return
    f = dict(kw.get("f") or {})
    texts = _model_texts(kw)
    grid = Grid.from_any(kw.get("conditions"))
    if grid is not None:
        texts += [str(v) for c in grid.colnames() if grid.is_character(c) for v in grid.cols[c]]
    used = set(get_symbols(texts))
    for w in unknown:
        if w in f:
            raise ValueError(
                f"unknown input {w} has an equation in `odes`; an unknown input is a function of time without one"
            )
        if w in set(kw.get("forcings") or []) | set(kw.get("fixed") or []) | set(kw.get("parameters") or []):
            raise ValueError(f"unknown input {w} is also listed in `inputs`, `fixed` or `parameters`")
        if w not in used:
            raise ValueError(f"unknown input {w} enters no right-hand side or observable")
    for ev in as_events(kw.get("events")) or []:
        if str(ev.get("var")) in unknown:
            raise ValueError(
                f"an event changes the unknown input {ev['var']}; an unknown input has no "
                "events, since it is any function of time"
            )
    why = None
    if kw.get("sym_engine") == "symbolic":
        why = 'engine="symbolic"'
    elif kw.get("trafo") is not None and any(
        w in dict(t or {})
        for t in (kw["trafo"] if isinstance(kw["trafo"], (list, tuple)) else [kw["trafo"]])
        for w in unknown
    ):
        why = "a `trafo` entry for an unknown input"
    if why is not None:
        raise ValueError(f"unknown inputs are not supported together with {why} yet")


def _input_jets(f, unknown, order, taken):
    """(right-hand sides, jet names) with each input represented by a chain of `order` jet states w, w_d1, ..., the last
    constant."""
    jets = {}
    for w in unknown:
        names = [w] + [f"{w}_d{k}" for k in range(1, order)]
        clash = [n for n in names[1:] if n in taken]
        if clash:
            raise ValueError(
                f"{clash[0]} names a symbol of the model and a time derivative of the unknown input {w}; rename it"
            )
        jets[w] = names
    chain = {}
    for names in jets.values():
        for k, x in enumerate(names):
            chain[x] = names[k + 1] if k + 1 < len(names) else "0"
    return {**chain, **{k: v for k, v in f.items() if k not in chain}}, jets


def _jet_order(kw):
    """The number of jets per input: twice the number of symbols that are not fixed, plus the guard margin and 4."""
    n = len(set(get_symbols(_model_texts(kw))) | set(dict(kw.get("f") or {}))) - len(set(kw.get("fixed") or []))
    return 2 * max(1, n) + int(state.env_value("VERIFY_MARGIN", "6")) + 4


_NO_REST = "the implicit steady-state path could not be evaluated"


class _NoRestError(ValueError):
    """Raised if no resting point of the balances was found."""


def _no_nonnegative_rest(kw):
    """The conditions (numbered from 1) with no nonnegative resting state at any positive coordinates; [] if
    undecided."""
    net = kw.get("reactions")
    grid = Grid.from_any(kw.get("conditions"))
    if net is None or kw.get("unknown_inputs") or kw.get("known_inputs") or (grid is not None and grid.cols):
        return []
    S = net.get("smatrix", net.get("stoichiometry"))
    trafo = kw.get("trafo")
    trafos = list(trafo) if isinstance(trafo, (list, tuple)) else [trafo or {}]
    totals = kw.get("totals") or {}
    positive = kw.get("positive", True)
    if positive is True:
        texts = [str(r) for r in net["rates"]] + [str(v) for t in trafos for v in dict(t or {}).values()]
        texts += [str(v) for v in totals.values()]
        positive = set(get_symbols(texts)) - set(map(str, kw.get("fixed") or ()))
    elif positive is False:
        positive = set()
    out, seen = [], {}
    for c, t in enumerate(trafos):
        key = tuple(sorted((str(k), str(v)) for k, v in dict(t or {}).items()))
        if key not in seen:
            inputs = kw.get("forcings") or ()
            seen[key] = no_nonnegative_rest(S, net["species"], net["rates"], inputs, totals, t, positive)
        if seen[key]:
            out.append(c + 1)
    return out


def _with_rest_proof(kw):
    """_with_input_jets(); raises an InputError if neither a resting start nor a nonnegative resting state exists."""
    try:
        return _with_input_jets(kw)
    except ValueError as exc:
        if not kw.get("equilibrate") or not isinstance(exc, _NoRestError):
            raise
        conds = _no_nonnegative_rest(kw)
        if not conds:
            raise
        raise InputError(
            f"the resting balances of condition {', '.join(map(str, conds))} have no solution with every state "
            "nonnegative at positive values of the coordinates: `equilibrate` has no nonnegative resting start"
        ) from exc


def _with_input_jets(kw):
    """The detection with unknown inputs as jet chains, lengthened until they are exact at every Lie order used."""
    unknown = [str(w) for w in kw.get("unknown_inputs") or []]
    if not unknown:
        return detection_with_primes(kw)
    order = int(dict(kw.get("control") or {}).get("input_jet_order") or 0) or _jet_order(kw)
    for _ in range(_JET_DOUBLINGS + 1):
        res = detection_with_primes(dict(kw, unknown_inputs=unknown, jet_order=order))
        ui = (res.get("info") or {}).get("unknown_inputs") if isinstance(res, dict) else None
        if not ui or not ui.get("short") or dict(kw.get("control") or {}).get("input_jet_order"):
            break
        order *= 2
    if ui and ui.get("short"):
        session.note(
            "limits",
            f"unknown inputs: the {ui['jet_order']} jets of each input are exact up to "
            f"Lie order {ui['exact_order']}, below the orders the analysis took; the rank "
            f"holds at Lie order {ui['exact_order']}",
        )
    return res


def _gauged(kw):
    """The gauged detection for the arguments `kw`, including unknown inputs."""
    from ..gfp import all_primes

    gp = kw["gauge_preference"]
    pref = None if gp is None else [gp] if isinstance(gp, str) else list(gp)
    res = gauged_detection(
        {k: v for k, v in kw.items() if k != "gauge_preference"}, pref, kw.get("fixed"), kw.get("reconstruct")
    )
    ses = state.get("session")
    if ses is not None and ses.depth == 1:
        ses.primes = all_primes()
    return res


def _with_known_inputs(kw, known, order):
    """The arguments with each known input represented by a chain of `order` jets whose initial values are fixed
    symbols."""
    taken = set(get_symbols(_model_texts(kw))) | set(dict(kw.get("f") or {}))
    f, jets = _input_jets(dict(kw["f"]), known, int(order), taken)
    kw = dict(
        kw,
        known_order={
            "names": list(known),
            "jet_order": int(order),
            "states": [x for names in jets.values() for x in names],
        },
    )
    start = {x: f"{x}_0" for names in jets.values() for x in names}
    clash = [v for v in start.values() if v in taken]
    if clash:
        raise ValueError(f"{clash[0]} names a symbol of the model and the start value of a known input; rename it")
    fixed = list(kw.get("fixed") or []) + list(start.values())
    if kw.get("equilibrate"):
        # zero at rest like every input, the jets known from the start on
        events = as_events(kw.get("events")) + [
            {"var": x, "time": "0", "value": v, "method": "replace", "root": None} for x, v in start.items()
        ]
        return dict(kw, f=f, fixed=fixed, events=events, forcings=list(kw.get("forcings") or []) + list(start))
    trafo = kw.get("trafo")
    if isinstance(trafo, (list, tuple)):
        trafo = [dict(t or {}, **start) for t in trafo]
    else:
        trafo = dict(trafo or {}, **start)
    return dict(kw, f=f, trafo=trafo, fixed=fixed)


def _symbols_of(x):
    return set(get_symbols([str(v) for v in x if v is not None]))


def _model_symbols(kw):
    """The symbols of the right-hand sides and observables of `kw`."""
    gl = kw.get("g") if isinstance(kw.get("g"), (list, tuple)) else [kw.get("g")]
    return _symbols_of(list(dict(kw["f"]).values()) + [v for x in gl if x for v in dict(x).values()])


def _held(kw):
    """States, inputs, fixed symbols and the symbols in the trafo, the grid and the events."""
    held = set(dict(kw["f"])) | {"time"}
    for key in ("forcings", "fixed", "unknown_inputs"):
        held |= {str(u) for u in kw.get(key) or []}
    tr = kw.get("trafo")
    for t in tr if isinstance(tr, (list, tuple)) else [tr]:
        held |= set(dict(t or {})) | _symbols_of(dict(t or {}).values())
    grid = Grid.from_any(kw.get("conditions"))
    if grid is not None:
        held |= set(grid.colnames()) | _symbols_of(grid.cell(i, c) for i in range(grid.nrow) for c in grid.colnames())
    held |= _symbols_of([e.get(k) for e in as_events(kw.get("events")) for k in ("value", "time", "root")])
    return held


def _excluded_coords(kw, hy):
    """Symbols that occur only in a regime excluded by the declared signs; no allowed regime depends on them."""
    if isinstance(hy, dict):
        hg = hy["g"] if isinstance(hy["g"], (list, tuple)) else [hy["g"]]
        after = _symbols_of(list(hy["f"].values()) + [v for x in hg if x for v in dict(x).values()])
    else:
        after = {
            str(a)
            for e in list(hy.f.values()) + [v for x in hy.g for v in x.values()] + list(hy.sw.funcs)
            for a in e.free_symbols
        }
    return sym_sort(_model_symbols(kw) - after - _held(kw))


def _lost_coords(kw, kw2):
    """Symbols of `kw` that `kw2`, the model without the states that stay at zero, no longer contains."""
    return sym_sort(_model_symbols(kw) - _model_symbols(kw2) - _held(kw) - _held(kw2))


def _with_excluded(
    res,
    names,
    positive,
    route="a coordinate of excluded regimes only",
    proof="full rank on the coordinates of the allowed regimes",
):
    """The result extended by each coordinate of `names` as a separate exact direction, since no observable depends on
    it."""
    from .finalize import complete, display_form

    info = res.get("info") if isinstance(res, dict) else None
    if not names or not isinstance(info, dict) or info.get("coordinates") is None:
        return res
    names = [z for z in names if z not in set(info["coordinates"])]
    if not names:
        return res
    info["coordinates"] = list(info["coordinates"]) + names
    dirs = [
        {
            "type": "general",
            "generator": {z: "1"},
            "weights": None,
            "degree": 0,
            "support": [z],
            "explicit": True,
            "reason": None,
            "route": route,
            "level": "exact",
            "state_components": None,
            "input_change": None,
        }
        for z in names
    ]
    res["symmetries"] = list(res.get("symmetries") or []) + complete(display_form(dirs), positive, info["coordinates"])
    if res.get("dim") is None:
        return res
    full = res["rank"] == res["dim"]
    res["dim"] = int(res["dim"]) + len(names)
    res["identifiable"] = False
    if full:
        info["rank_proven"] = len(names)
        info["rank_proof"] = proof
    elif info.get("rank_proven") is not None:
        info["rank_proven"] = int(info["rank_proven"]) + len(names)
    return res


# doublings of the jet chains of the inputs past which their order is left as a limit
_JET_DOUBLINGS = 3


def symmetry_detection(*args, **kw):
    """Run the detection on plain inputs (see _symmetry_detection); a model with switches not decided by the declared
    signs is passed to the hybrid analysis."""
    import inspect

    known = [str(u) for u in kw.pop("known_inputs", None) or []]
    kw = dict(inspect.signature(_symmetry_detection).bind(*args, **kw).arguments)
    if state.get("session") is None:
        check_arguments(kw)
        _check_declared(kw, known)
    try:
        return _with_kinds(_detect_known(dict(kw), known))
    except ValueError as exc:
        sub = numeric_bases(kw) if kw.get("equilibrate") and str(exc).startswith(EXP_REFUSAL) else None
        if sub is None:
            raise
        try:
            res = _detect_known(sub[0], known)
        except ValueError:
            raise exc from None
    res = restore(res, sub[1], sub[2])
    if sub[1] and isinstance(res.get("info"), dict):
        res["info"].setdefault("limits", []).append(_numeric_base_note(sub[1]))
    return _with_kinds(res)


_STATUS = {"proven": 2, "verified": 1}


def _quality(raw):
    """The sort key for the results of several pivot sets: rank status, rank, levels, then the kinds of the
    directions."""
    syms = raw.get("symmetries") or []
    lv = [s.get("level") for s in syms]
    kinds = [s.get("kind") for s in syms]
    status = ((raw.get("info") or {}).get("rank_status") or {}).get("status")
    return (
        _STATUS.get(status, 0),
        raw.get("rank") or 0,
        lv.count("exact"),
        lv.count("exact") + lv.count("verified"),
        sum(x != "open" for x in lv),
        kinds.count("scaling"),
        kinds.count("scaling") + kinds.count("translation"),
    )


def _settled(raw):
    """Whether no pivot set can improve the result: the rank is proven, possibly only on the resting branch taken, and
    every direction is an exact scaling."""
    st = (raw.get("info") or {}).get("rank_status") or {}
    return (st.get("status") == "proven" or st.get("branch") is not None) and all(
        s.get("level") == "exact" and s.get("kind") == "scaling" for s in raw.get("symmetries") or []
    )


def _n_open(raw):
    return sum(s.get("level") == "open" for s in raw.get("symmetries") or [])


def pivot_choice(run, free_initial=None, reduce_cq=False, cores=1):
    """The best result by _quality() of ``run(free_initial, cq_pivots)`` over the pivot sets of the conserved totals
    that are tied by structure, so that it does not depend on the names or the order of the states and totals. Without
    ``reduce_cq``, further pivot sets are compared as long as directions remain open. With `cores` > 1 the runs of the
    tied pivot sets are distributed to forked workers; the seeds of a run are derived from the model of that run, so the
    choice agrees with that of sequential runs."""
    raw = run(free_initial, None)
    sets = (raw.get("info") or {}).pop("pivot_sets", None) or {}
    if free_initial is not None or not sets:
        return raw

    def alt(pivots):
        r = run(None, pivots) if reduce_cq else run(pivots, None)
        (r.get("info") or {}).pop("pivot_sets", None)
        return r

    ties = list(sets.get("ties") or [])
    if cores > 1 and len(ties) > 1 and not _settled(raw):
        gets = [lambda r=r: r for r in process_map(alt, ties, min(len(ties), int(cores)))]
    else:
        gets = [lambda p=p: alt(p) for p in ties]
    for get in gets:
        if _settled(raw):
            break
        r = get()
        if _quality(r) > _quality(raw):
            raw = r
    if not reduce_cq:
        # the state that holds the free resting value of a moiety decides which coordinates the directions use
        for pivots in sets.get("valid") or []:
            if not _n_open(raw):
                break
            r = alt(pivots)
            if (-_n_open(r), _quality(r)) > (-_n_open(raw), _quality(raw)):
                raw = r
    return raw


def _with_kinds(res):
    """The result with the orbit geometry of each direction under "kind": scaling, translation or curved."""
    from .classify import orbit_kind

    for d in res.get("symmetries") or []:
        d["kind"] = orbit_kind(d)
    return res


def _numeric_base_note(fixed):
    """The limit of the result that follows from treating b^n of a number b as a constant."""
    return (
        "a power b^n of the number "
        + ", ".join(str(b) for b in fixed.values())
        + " is held as a generic constant, with log(b) independent of the other constants"
    )


def _detect_known(kw, known):
    if not known:
        return _detection(kw)
    fixed_order = int(dict(kw.get("control") or {}).get("input_jet_order") or 0)
    order = fixed_order or _jet_order(kw)
    # the chains of known inputs are lengthened until exact at every Lie order taken
    for _ in range(_JET_DOUBLINGS + 1):
        res = _detection(_with_known_inputs(kw, known, order))
        ki = (res.get("info") or {}).get("known_inputs") if isinstance(res, dict) else None
        if fixed_order or not ki or not ki.get("short"):
            break
        order *= 2
    return res


def _detection(kw):
    """symmetry_detection() on the bound arguments, with the known inputs already represented by chains."""
    _check_steps(kw)
    _check_names(kw)
    _check_input_starts(kw)
    regimes = kw.pop("regimes", None)
    hy = None
    if kw.get("f") is not None:
        hy = hybrid_model(
            {str(k): str(v) for k, v in dict(kw["f"]).items()},
            kw.get("g"),
            kw.get("positive", True),
            events=kw.get("events"),
            inputs=kw.get("forcings") or (),
            taken=kw.get("parameters") or (),
        )
    _check_unknown_inputs(kw)
    excluded = _excluded_coords(kw, hy) if hy is not None else []
    if isinstance(hy, dict):
        kw.update(f=hy["f"], g=hy["g"])
        hy = None
    if hy is None and regimes is not None:
        raise ValueError("`regimes` names regimes, but the model has no switch that the declared signs leave open")
    outer = state.get("session") is None
    if outer:
        state.check_names()
    # the model whose result this is, and whether it has switches
    kw_res, switched, zero = kw, hy is not None, None
    with session.opened(kw) as ses:
        ses.depth += 1
        try:
            if hy is not None:
                from .hybrid import hybrid_detection, zero_restriction

                kw2, zero, notes, setup = zero_restriction(hy, kw, regimes)
                for n in notes:
                    session.note("limits", n)
                if kw2 is not None:
                    res = _detection(kw2)
                    kw_res = kw2
                    switched = isinstance(res, dict) and bool((res.get("info") or {}).get("switching"))
                    res = _with_excluded(
                        res,
                        _lost_coords(kw, kw2),
                        kw.get("positive", True),
                        "a coordinate that only states at zero read",
                        "full rank on the coordinates the states away from zero read",
                    )
                else:
                    res = hybrid_detection(hy, kw, regimes, setup)
            elif kw.get("gauge_preference", False) is not False and not kw.get("scalings_only"):
                res = _gauged(kw)
            else:
                res = _with_rest_proof(kw)
            res = _with_excluded(res, excluded, kw.get("positive", True))
        finally:
            ses.depth -= 1
        if (
            outer
            and not switched
            and isinstance(res, dict)
            and isinstance(res.get("info"), dict)
            and res["info"].get("closed_form_bound") is None
        ):
            res["info"]["closed_form_bound"] = _kernel_bound(kw_res, res)
        if outer and isinstance(res, dict) and isinstance(res.get("info"), dict):
            res["info"]["zero_states"] = zero or None
            if (
                res.get("dim") is not None
                and res.get("rank") == res["dim"]
                and not res["info"].get("lie_certified")
                and not (res["info"].get("unknown_inputs") or {}).get("short")
            ):
                # a full rank at a point cannot rise with the order
                res["info"]["lie_certified"] = True
                res["info"]["lie_certificate"] = "full rank at a point"
            _gap_settled(res["info"])
            _bound_needs_orders(res["info"])
            _checked_without_bound(res)
            pj = res["info"].get("projection") or {}
            if pj.get("status") == "verified" and pj.get("error_bound") is None:
                pj["error_bound"] = _projection_bound(kw_res, res)
        if (
            outer
            and isinstance(res, dict)
            and isinstance(res.get("info"), dict)
            and res.get("method") == "observability"
        ):
            res["info"]["branches"] = eliminant_notes(ses.notes["branches"], ses.notes["eliminants"])
            res["info"]["rank_status"] = _rank_status(res)
    if outer and isinstance(res, dict) and isinstance(res.get("info"), dict):
        from .. import __version__

        res["info"]["limits"] = list(ses.notes["limits"])
        res["info"]["errors"] = list(ses.notes["errors"])
        res["info"]["branches"] = eliminant_notes(ses.notes["branches"], ses.notes["eliminants"])
        if getattr(ses, "resting", None) is not None:
            res["info"]["resting"] = ses.resting
        st = res["info"].setdefault("settings", {})
        if getattr(ses, "rest_leaves", None):
            st["rest_leaves"] = ses.rest_leaves
        st.update(
            control=dict(ses.control),
            switches={n: v for n, v in state.active().items() if state.SWITCHES.get(n, ("",))[0] != "install"},
            primes=ses.primes,
            version=__version__,
        )
        res["info"]["assumptions"] = _assumptions(res)
    return res


def _rest_check(multi, equil_zero, cond_zero, forcings, positive):
    """Solve the resting balances at random parameter values, once per session. Raises an InputError if no solution
    exists over the complex numbers and issues a warning if a point has no solution in the declared domain; the counts
    are stored in info["resting"]."""
    from ..sym.restcheck import rest_check

    ses = session.current()
    key = tuple(tuple(t.get("constraint_model") or ()) for t in multi.get("tapes") or [])
    if getattr(ses, "resting_key", None) == key:
        return
    ses.resting_key = key
    fixed = set(equil_zero or []) | set(forcings or [])

    def zero_of(ti):
        return fixed | set(cond_zero[ti] if ti < len(cond_zero) else [])

    rep = rest_check(multi, zero_of, positive)
    ses.resting = rep
    if rep and rep.get("checked") and rep["points"] and rep["in_domain"] + rep["undecided"] < rep["points"]:
        n_out = rep["points"] - rep["in_domain"] - rep["undecided"]
        warnings.warn(
            f"equilibrate: at {n_out} of {rep['points']} random parameter values the resting balances "
            "have no solution in the declared domain (real, positive where declared positive); "
            "info['resting'] has the counts, from a check at random points, not a proof",
            stacklevel=2,
        )


def _rest_leaves(multi):
    """The resting states inside non-rational terms with their leaves, and the states whose resting value is drawn while
    one leaf is computed from the balance, for info["settings"]["rest_leaves"]."""
    rel = multi.get("exp_relation") or {}
    if not multi.get("rest_aux") or not rel:
        return
    eb = multi.get("exp_back") or {}
    back = dict(zip([str(n) for n in eb.get("names") or []], [str(v) for v in eb.get("values") or []]))
    real = set(str(x) for x in multi.get("real_state_names") or [])
    inv = {str(k): str(v) for k, v in (multi.get("rest_inverted") or {}).items()}
    real |= set(inv)
    leaves = {}
    for W, z in zip([str(w) for w in rel.get("W") or []], [str(z) for z in rel.get("z") or []]):
        if z in real:
            leaves.setdefault(z, []).append(back.get(W, W).replace("**", "^"))
    session.current().rest_leaves = {
        "states": {x: sorted(set(v)) for x, v in sorted(leaves.items())},
        "drawn": {x: back.get(w, w).replace("**", "^") for x, w in sorted(inv.items())},
    }


def _checked_without_bound(res):
    """Set the level of the verified directions to checked if the error bound has no probability."""
    b = res["info"].get("closed_form_bound")
    if isinstance(b, dict) and b.get("probability") is not None:
        return
    for s in res.get("symmetries") or []:
        if s.get("level") == "verified":
            s["level"] = "checked"


def _assumptions(res):
    """The declared domain and switch starts assumed by the result, and the error probability of the result."""
    info = res["info"]
    b = info.get("closed_form_bound")
    levels = [s.get("level") for s in res.get("symmetries") or []]
    starts = {
        c["name"]: c["declared"] for c in (info.get("switching") or {}).get("conditions") or [] if c.get("declared")
    }
    rs = info.get("rank_status") or {}
    closed = b.get("probability") if isinstance(b, dict) and "verified" in levels else None
    rank = rs.get("error_bound") if rs.get("status") == "verified" else None
    # a rank that rests on another check than the closed forms adds the error of that check
    errors = {p for p in (closed, rank) if p is not None}
    return {
        "domain": (info.get("settings") or {}).get("positive", True),
        "starts": starts or None,
        "error_bound": min(1.0, sum(errors)) if errors else None,
    }


def _past_premature_order(oam, out, tries=3):
    """Repeat the analysis from above the Lie order at which the saturation guard detected a growth of the rank."""
    plateau = max(1, int(state.env_value("LIEPLATEAU", "3")))
    for _ in range(tries):
        ver = out.get("verification") if isinstance(out, dict) else None
        grow = (ver or {}).get("grow_at")
        if not isinstance(ver, dict) or ver.get("ok") is not False or grow is None:
            return out
        with state.options(stacked_first=False, nt_floor=int(grow) + plateau):
            nxt = oam()
        if not isinstance(nxt, dict):
            return out
        out = nxt
    return out


def _rank_status(res):
    """{"status", "why", "error_bound"} of the rank: "proven", "verified" or "lower bound"; None without a rank."""
    st = _on_branch_taken(_rank_status_plain(res), res["info"])
    pj = (res.get("info") or {}).get("projection")
    if st is None or not pj or pj.get("status") == "proven" or st["status"] == "lower bound":
        return st
    of = pj.get("of", "the unknown inputs")
    if pj.get("status") == "verified" and pj.get("error_bound") is not None:
        return {
            "status": "verified",
            "error_bound": float(min(1.0, pj["error_bound"] + (st["error_bound"] or 0))),
            "why": f"{st['why']}; the rank modulo {of} holds at a random point modulo a prime",
        }
    why = {
        "differs": f"the rank modulo {of} differs between the base point and a random point",
        "unchecked": f"the rank modulo {of} rests on the base point, where their columns may drop rank",
    }.get(pj.get("status"), f"the rank modulo {of} holds at a random point, without an error bound")
    return {"status": "lower bound", "why": why, "error_bound": None}


def _on_branch_taken(st, info):
    """Reduce a proven rank to verified if the resting root taken is not shown to have the rank of every branch."""
    prem = branch_premises(info.get("branches") or [])
    if st is None or st["status"] != "proven" or not prem:
        return st
    return {
        "status": "verified",
        "error_bound": None,
        "branch": prem[0],
        "why": f"{st['why']}, on the resting branch taken; the branch the preequilibration reaches is not "
        "shown to have this rank",
    }


def _rank_status_plain(res):
    """_rank_status() without the checks of the projection and of the resting branch taken."""
    info = res["info"]
    if res.get("rank") is None or res.get("dim") is None:
        return None
    if res["rank"] >= res["dim"]:
        return {"status": "proven", "why": "full rank at a point", "error_bound": None}
    if info.get("rank_proven") is not None:
        return {"status": "proven", "why": info.get("rank_proof"), "error_bound": None}
    sw = (info.get("switching") or {}).get("uncertified")
    if sw:
        return {
            "status": "lower bound",
            "error_bound": None,
            "why": "the rule of the switches is not proven for every direction",
        }
    fields = None
    if info.get("rank_fields") is not None:
        b = info.get("rank_fields_bound") or {}
        if b.get("probability") is not None:
            return {
                "status": "verified",
                "error_bound": b["probability"],
                "why": "invariant fields hold the kernel at every order, checked at random points modulo a prime",
            }
        # without a bound of the fields, verified closed forms with a bound still verify the rank
        fields = {
            "status": "lower bound",
            "error_bound": None,
            "why": "invariant fields hold the kernel at every order, checked at random points modulo "
            f"a prime without an error bound ({b.get('why') or 'not taken'})",
        }
    syms = res.get("symmetries") or []
    if info.get("engine") == "symbolic" and not info.get("lie_certified"):
        why = "the Lie order of the symbolic engine is not proven sufficient" + (
            f": {info['lie_certificate']}" if info.get("lie_certificate") else ""
        )
    elif (info.get("unknown_inputs") or {}).get("short"):
        why = "the jet chains of the unknown inputs end below the Lie order reached"
    elif not info.get("lie_certified"):
        why = "the Lie order is not proven sufficient"
    elif (info.get("verification") or {}).get("ok") is False:
        why = "the rank grows past the orders used"
    elif info.get("gap_certified") is False:
        why = "the gap order is not proven sufficient"
    elif info.get("series_certified") is False:
        why = "the series order of the resting states is not proven sufficient"
    elif any(not s.get("explicit") for s in syms):
        why = "a direction has no closed form"
    elif any(s.get("level") == "checked" for s in syms):
        why = "a closed form is checked without an error bound"
    elif not isinstance(info.get("closed_form_bound"), dict) or info["closed_form_bound"].get("probability") is None:
        why = "the closed forms have no error bound"
    else:
        return {
            "status": "verified",
            "error_bound": info["closed_form_bound"]["probability"],
            "why": "every direction is closed and lies in the kernel; the rank holds unless a "
            "verified closed form is wrong",
        }
    return fields or {"status": "lower bound", "why": why, "error_bound": None}


_SPOW_LIMIT = (
    "a free power of a state that starts at 0 is expanded in t and (c t^k)^n; the stopping rule "
    "of the Lie order does not apply there, so the order is not proven sufficient"
)


def _gap_settled(info):
    """A proven rank proves the Lie, gap and series orders sufficient; otherwise a stopped order is recorded as a
    limit."""
    if not info.get("lie_certified") and info.get("rank_proven") is not None:
        info["lie_certified"] = True
        info["lie_certificate"] = f"the rank is proven: {info.get('rank_proof')}"
    if info.get("lie_certified"):
        s = state.get("session")
        if s is not None and _SPOW_LIMIT in s.notes["limits"]:
            s.notes["limits"].remove(_SPOW_LIMIT)
    for key, what in (("gap", "gap order"), ("series", "series order of the resting states")):
        if info.get(f"{key}_certified") is not False:
            continue
        if info.get("rank_proven") is not None:
            info[f"{key}_certified"], info[f"{key}_certificate"] = True, None
            continue
        session.note("limits", f"{what}: {info.get(f'{key}_certificate')}; the order is not proven sufficient")


def _bound_needs_orders(info):
    """info["closed_form_bound"] plus the probability of an incorrect certified order; removed if an unproven order
    leaves it undetermined."""
    b = info.get("closed_form_bound")
    fields = (
        info.get("rank_fields") is not None and (info.get("rank_fields_bound") or {}).get("probability") is not None
    )
    if (
        not isinstance(b, dict)
        or b.get("probability") is None
        or info.get("engine") == "symbolic"
        or info.get("rank_proven") is not None
        or fields
    ):
        return
    if not info.get("lie_certified"):
        why = "the Lie order is not proven sufficient"
    elif (info.get("verification") or {}).get("ok") is False:
        why = "the rank grows past the orders used"
    elif info.get("gap_certified") is False:
        why = "the gap order is not proven sufficient"
    elif info.get("order_bound") is None:
        why = "the certified orders have no error bound" + (
            f" ({info['order_bound_why']})" if info.get("order_bound_why") else ""
        )
    else:
        info["closed_form_bound"] = dict(
            b, probability=float(min(1.0, b["probability"] + info["order_bound"])), orders=float(info["order_bound"])
        )
        return
    info["closed_form_bound"] = dict(
        b, probability=None, applies=False, why=f"{why}, and the check runs at the order reached"
    )


def _projection_bound(kw, res):
    """Schwartz-Zippel bound for a loss of rank of the unknown-input columns at the point of info["projection"], or
    None."""
    info = res["info"]
    pj, ui = info.get("projection"), info.get("unknown_inputs")
    if not pj or pj.get("status") != "verified" or not ui:
        return None
    f = dict(kw["f"])
    taken = set(get_symbols(_model_texts(kw))) | set(f)
    fj = _input_jets(f, list(ui["names"]), int(ui["jet_order"]), taken)[0]
    b = _model_bound(dict(kw, f=fj), res, [{"_": "1"}], 1, int(pj["order"]))
    if not isinstance(b, dict) or b.get("probability") is None:
        return None
    return float(min(1.0, int(pj["columns"]) * b["degree"] / b["prime"]))


def _kernel_bound(kw, res):
    """The kernel-check error bound of the verified directions, or the reason why it does not apply; None without such
    directions."""
    vecs = [s["generator"] for s in res.get("symmetries") or [] if s.get("level") == "verified" and s.get("generator")]
    if not vecs:
        return None
    from .bound import drawn

    return _model_bound(kw, res, vecs, 2, int(res["info"].get("lie_order_used") or 0), drawn(2))


def _model_bound(kw, res, vecs, points, order, draws=None):
    """kernel_bound() of `vecs` over the model of `kw` up to Lie order `order`, the largest over the trafos and
    observables."""
    from ..gfp import verify_prime
    from .bound import kernel_bound, no_degree

    if (res.get("info") or {}).get("engine") == "symbolic":
        return {"applies": False, "why": "the symbolic engine takes the kernel exactly, up to the Lie order used"}
    if kw.get("equilibrate"):
        return {"applies": False, "why": "the error bound does not cover a start at rest (equilibrate)"}
    every = as_events(kw.get("events")) or []
    if any(e.get("root") is not None for e in every):
        return {"applies": False, "why": "an event at a root"}
    evs, later = [], {}
    for e in every:
        try:
            t = float(str(e.get("time")))
        except ValueError:
            return {"applies": False, "why": "an event time depends on the parameters"}
        if t == 0:
            evs.append(e)
        else:
            later.setdefault(t, []).append(e)
    later = [later[t] for t in sorted(later)]
    gap_order = int(res["info"].get("gap_order_used") or 0)
    f = {str(k): str(v) for k, v in dict(kw["f"]).items()}
    gs = kw.get("g")
    gs = [gs] if not isinstance(gs, (list, tuple)) else list(gs)
    trafos = kw.get("trafo")
    trafos = [trafos] if not isinstance(trafos, (list, tuple)) else list(trafos)
    out = None
    inputs = {str(u) for u in kw.get("forcings") or []}
    parsed = {}
    for tr in trafos or [None]:
        tr = {str(k): str(v) for k, v in dict(tr or {}).items()}
        sub = {k: v for k, v in tr.items() if k not in f}
        x0 = {x: "0" if x in inputs else tr.get(x, x) for x in f}
        for e in evs:
            x, v = str(e["var"]), str(e["value"])
            x0[x] = {"add": f"({x0.get(x, x)}) + ({v})", "replace": v, "multiply": f"({x0.get(x, x)})*({v})"}[
                e.get("method", "replace")
            ]
        # the rules of `sub` parsed once per trafo, the texts once per call
        memo = {"parsed": parsed}
        fs = {x: _subs(rhs, sub, memo) for x, rhs in f.items()}
        x0 = {x: _subs(v, sub, memo) for x, v in x0.items()}
        for g in gs:
            gg = {str(k): _subs(str(v), sub, memo) for k, v in dict(g or {}).items()}
            grp = [[dict(e, value=_subs(str(e["value"]), sub, memo)) for e in g_] for g_ in later]
            b = kernel_bound(
                fs, gg, x0, order, vecs, verify_prime(), points, events=grp, gap_order=gap_order, draws=draws
            )
            if b is None:
                why = no_degree(
                    list(fs.values()) + list(gg.values()) + list(x0.values()) + [c for v in vecs for c in v.values()]
                )
                return {"applies": False, "why": why or "a term has no degree bound"}
            out = b if out is None or b["probability"] > out["probability"] else out
    return out


def _log_back(expr, la):
    """`expr` with the log coordinates of the log recast `la` written in the coordinates they replace."""
    if la is None:
        return str(expr)
    import sympy as spy

    at = {spy.Symbol(m["L"]): spy.log(spy.Symbol(m["v"])) for m in la["map"]}
    return to_r(model_sympify(str(expr)).xreplace(at))


def _scalings_without_jets(dirs, jets):
    """The scalings on the coordinates of the model, with the weights of the unknown inputs as the input change."""
    every = {x for names in jets.values() for x in names}
    out = []
    for d in dirs:
        vec = {k: v for k, v in (d.get("vector") or {}).items() if k not in every}
        if not vec:
            continue
        out.append(
            dict(
                d,
                vector=vec,
                support=sym_sort(list(vec)),
                input_vector={w: scaling_component(d["vector"].get(w, "0"), w) for w in jets},
                input_form={k: scaling_component(v, k) for k, v in vec.items()},
            )
        )
    return out


def _resolved_scalings(fdyn, gset, g_per_cond, res, inputs, fixed, jets, multi, held, rest_zero=None):
    """The scalings of the equations of every segment that preserve the initial values, event values and times of the
    segment, on the coordinates of the compiled tapes `multi` (None: the free or `held` states and the parameters), with
    the jet weights; with `rest_zero`, the inputs at rest, a start at rest also requires that the resting model is
    preserved."""
    import sympy as spy

    model, obs, xm, xo = [], [], [], []
    for i, subs in enumerate(res["subs"]):
        sub = subst(list(subs), list(subs.values()))
        first = res["pos_in_chain"][i] == 1
        evs = res["events0"][i] if first else res["seg_events"][i]
        model.append(eqn_lines(sub(dict(fdyn))))
        g = gset[res["chain_of"][i] - 1] if g_per_cond else gset[0]
        obs.append(eqn_lines(sub(dict(g or {}))) or [])
        xm.append(
            [f"{k} = {sub(v)}" for k, v in (res["ic0"][i] if first else {}).items()]
            + [f"{e['var']} = {sub(e['value'])}" for e in evs if e["method"] != "multiply"]
        )
        if first and rest_zero is not None and res["seg_equil"][i]:
            at_rest = {k: v for k, v in subs.items() if k not in set(rest_zero)}
            at_rest.update(res["rest_subs"][i])
            at_rest.update({u: "0" for u in rest_zero})
            rest = subst(list(at_rest), list(at_rest.values()))
            xm[-1] += [f"{k} = {rest(v)}" for k, v in fdyn.items()]
        xo.append(
            [f"_ = {sub(e['value'])}" for e in evs if e["method"] == "multiply"]
            + ([f"_ = {res['times'][i]}"] if get_symbols([res["times"][i]]) else [])
        )
    r = scaling_symmetries_multi(
        per_cond_model=model,
        per_cond_obs=obs,
        inputs=inputs or None,
        fixed=fixed or None,
        logs=True,
        extra_model=xm,
        extra_obs=xo,
    )
    if r.get("skipped"):
        session.note(
            "limits",
            f"scalings: {r['skipped']} term(s) without polynomial form left out of the "
            "scaling conditions; each scaling is checked on them, and one that fails is not reported",
        )
        tapes = [
            {"model_lines": m, "ver_ic": x, "obs_lines": g + o} for m, x, g, o in zip(model, xm, obs, xo, strict=True)
        ]
        found = r.get("non_identifiable") or []
        held_by = verify_scalings([d["vector"] for d in found], tapes)
        r = dict(r, non_identifiable=[d for d, ok in zip(found, held_by, strict=True) if ok])
    every = {x for names in jets.values() for x in names}
    if multi is not None:
        drop = set(multi.get("z_state_names") or []) if multi.get("joint_steady_state") else set()
        drop |= set(multi.get("exp_atoms") or []) | set(multi.get("recast_atom_names") or [])
        back = {str(e["X"]): str(e["theta"]) for e in multi.get("log_params") or []}
        coords = [back.get(z, z) for z in multi["znames"] if z not in drop | set(multi.get("nuisance") or [])]
    else:
        # at rest only the held states keep a value of their own
        free = (
            set(held)
            if held is not None
            else {
                x
                for i, ic in enumerate(res["ic0"])
                if res["pos_in_chain"][i] == 1
                for x in fdyn
                if x not in ic or x in get_symbols([ic[x]])
            }
        )
        coords = [z for z in r["coordinates"] if (z in free or z not in fdyn) and z not in set(fixed) | every]
    rows, dirs = [], []
    for d in r.get("non_identifiable") or []:
        vec = {k: v for k, v in d["vector"].items() if (k in coords or k in every) and str(v) != "0"}
        row = [spy.Rational(str(vec.get(c, 0))) for c in coords]
        if spy.Matrix(rows + [row]).rank() == len(rows):
            continue
        rows.append(row)
        dirs.append(dict(d, vector=vec, support=sym_sort(list(vec)), exact=True))
    return {"method": "scaling", "non_identifiable": dirs, "coordinates": coords}


def _mark_nuisance(multi, spec):
    """Mark the nuisance coordinates of `spec` in the tapes: states, kept, tops, exact order, prolonged, starts."""
    every = set(spec["states"])
    multi["nuisance"] = [z for z in multi["znames"] if z in every]
    multi["nuisance_tops"] = list(spec.get("tops") or [])
    multi["nuisance_kept"] = list(spec.get("kept") or [])
    multi["nuisance_order"] = int(spec["exact_order"])
    multi["nuisance_prolonged"] = bool(spec.get("prolonged"))
    multi["nuisance_jet_states"] = list(spec.get("jet_states") or [])
    multi["nuisance_starts"] = dict(spec.get("starts") or {})
    cols = [i for i, z in enumerate(multi["znames"]) if z in every]
    for t in multi["tapes"]:
        r = list(t.get("lie_reach") or [])
        for i in cols:
            if i < len(r):
                r[i] = -1
        t["lie_reach"] = r


def _subs(text, sub, memo=None):
    """`text` with the parameter rules of `sub` applied, as a string; `memo` caches the parsed rules and texts across
    calls with the same `sub`."""
    if not sub:
        return str(text)
    import sympy as spy

    memo = {} if memo is None else memo
    if "rule" not in memo:
        memo["rule"] = {spy.Symbol(k): model_sympify(v) for k, v in sub.items()}
    parsed = memo.setdefault("parsed", {})
    text = str(text)
    if text not in parsed:
        parsed[text] = model_sympify(text)
    return to_r(parsed[text].xreplace(memo["rule"]))


def detection_with_primes(kw):
    """_symmetry_detection on `kw`, repeated with primes modulo which the square roots required by the model exist."""
    import contextlib

    from ..gfp import NeedPrimesError, all_primes, use_primes

    consts, degrees = [], []
    while True:
        try:
            with use_primes(consts, degrees) if consts or degrees else contextlib.nullcontext():
                res = _symmetry_detection(**kw)
                ses = state.get("session")
                if ses is not None and ses.depth == 1:
                    ses.primes = all_primes()
                return res
        except NeedPrimesError as e:
            new_c = [c for c in e.constants if c not in consts]
            new_d = [d for d in e.degrees if d not in degrees]
            if not new_c and not new_d:
                raise ValueError(f"no engine primes hold the {e}") from None
            consts += new_c
            degrees += new_d


def _symmetry_detection(
    f=None,
    g=None,
    trafo=None,
    parameters=None,
    fixed=None,
    gauge_preference=False,
    forcings=None,
    events=None,
    conditions=None,
    equilibrate=False,
    reduce_cq=False,
    free_initial=None,
    reconstruct=False,
    positive=True,
    verify=True,
    cores=1,
    control=None,
    scalings_only=False,
    sym_engine="modular",
    reactions=None,
    totals=None,
    regimes=None,
    unknown_inputs=None,
    jet_order=None,
    nuisance=None,
    known_order=None,
    cq_pivots=None,
    rest_model=None,
):
    """The result dictionary of the detection on plain inputs; `cq_pivots` are the species that `reduce_cq` eliminates,
    chosen by structure when None; `rest_model` (internal) contains per condition the balances, one per state, whose
    zero is the start at rest, in place of the right-hand sides, None for a state fixed at zero."""
    control = {**reconst_control(), **dict(control or {})}
    equilibrate = bool(equilibrate)
    method = "scaling" if scalings_only else "observability"
    if gauge_preference is not False and scalings_only:
        warnings.warn("`gauge` applies only without `scalings_only` and is ignored.", stacklevel=2)
    t0clock = time.monotonic()
    settings = {
        "positive": positive,
        "reduce_cq": bool(reduce_cq),
        "equilibrate": equilibrate,
        "reconstruct": bool(reconstruct),
        "verify": bool(verify),
        "engine": sym_engine,
        "degree_cap": control["degree_cap"],
        "scalings_only": bool(scalings_only),
    }
    ic_from, ic_to = [], []
    log_arg = None
    chart_coords = []
    fixed = list(fixed or [])
    forcings = list(forcings or [])
    conditions = Grid.from_any(conditions)
    events = as_events(events)
    model_exprs_box = {}

    pivot_box = {}

    def deliver(raw, method):
        raw = rename_result(log_arg_back(raw, log_arg), ic_from, ic_to)
        res = finalize(raw, method, settings, elapsed=time.monotonic() - t0clock)
        if pivot_box:
            # pivot sets of the same structure, and further ones, for detect() to compare
            res["info"]["pivot_sets"] = dict(pivot_box)
        res["info"]["model_exprs"] = model_exprs_box["v"]
        res["info"]["model_rhs"] = model_exprs_box["rhs"]
        res["info"]["log_coordinates"] = [
            c for c in model_exprs_box.get("log") or [] if c in set(res["info"].get("coordinates") or ())
        ]
        res["info"]["model_inputs"] = list(forcings)
        if jets:
            every = {x for names in jets.values() for x in names}
            # a jet under a log recast is a nuisance coordinate in the log coordinate of the recast
            charted = {m["L"] for m in (log_arg or {}).get("map") or [] if m["v"] in every}
            for s in res["symmetries"]:
                # the input change of a proven field; a kernel vector holds it only at the start
                lift = s.get("state_components") or {}
                ch = lift if any(w in lift for w in jets) else (s.get("input_change") or {})
                # a lift in the log coordinate of an input has no closed form in the input here
                s["input_change"] = (
                    {w: _log_back(ch.get(w, "0"), log_arg) for w in jets}
                    if s.get("level") == "exact" and not charted & set(lift)
                    else None
                )
                if lift:
                    # the states of the model, without the jets and the atoms of a recast
                    s["state_components"] = {
                        k: v for k, v in lift.items() if k in model_exprs_box["rhs"] and k not in every
                    } or None
            nu = raw.get("nuisance") or {}
            res["info"]["unknown_inputs"] = {
                "names": list(jets),
                "jets": jets,
                "jet_order": int(jet_order),
                "exact_order": nu.get("exact_order"),
                "short": bool(nu.get("short")),
                "nuisance_rank": None if not nu else len(nu["names"]) - int(nu["pinned"]),
            }
        elif nuisance and raw.get("nuisance"):
            nu = raw["nuisance"]
            res["info"]["nuisance"] = {
                "exact_order": nu["exact_order"],
                "short": bool(nu["short"]),
                "rank": len(nu["names"]) - int(nu["pinned"]),
            }
        if known_order:
            res["info"]["known_inputs"] = {
                "names": list(known_order["names"]),
                "jet_order": int(known_order["jet_order"]),
                "exact_order": int(known_order["jet_order"]) - 1,
                "short": bool(raw.get("known_short")),
            }
            if raw.get("known_short"):
                session.note(
                    "limits",
                    f"known inputs: the {known_order['jet_order']} jets of each input are "
                    f"exact up to Lie order {int(known_order['jet_order']) - 1}, below the orders "
                    "the analysis took",
                )
        if raw.get("kernel") is not None and not state.get("inner") and not state.get("keep_kernel"):
            try:
                res["info"]["gauge_suggestion"] = gauge_suggest(
                    res["symmetries"], raw["kernel"], res["info"]["coordinates"], fixed=fixed
                )
            except ROUTE_FAILS as exc:
                swallow(exc, "gauge suggestion")
                res["info"]["gauge_suggestion"] = None
        return res

    if f is None:
        raise ValueError("Provide the model right-hand sides via `f`.")
    fdyn = _clean(f)
    g_per_cond = isinstance(g, (list, tuple))
    gset = [_clean(x) for x in g] if g_per_cond else [_clean(g)]
    if g_per_cond and not gset:
        raise ValueError("`observables` is an empty list; give one dict per condition.")
    jets = {}
    if unknown_inputs:
        taken = (
            set(get_symbols(list(fdyn.values()) + [v for x in gset if x for v in x.values()]))
            | set(fdyn)
            | set(fixed)
            | set(parameters or [])
        )
        fdyn, jets = _input_jets(fdyn, [str(w) for w in unknown_inputs], int(jet_order), taken)
    jet_start = {}
    if jets and equilibrate:
        # zero at rest like every input, the jets free from the start on
        jet_start = {x: f"{x}_0" for names in jets.values() for x in names}
        clash = [v for v in jet_start.values() if v in taken]
        if clash:
            raise ValueError(
                f"{clash[0]} names a symbol of the model and the start value of an unknown input; rename it"
            )
        forcings = forcings + list(jet_start)
        events = events + [
            {"var": x, "time": "0", "value": v, "method": "replace", "root": None} for x, v in jet_start.items()
        ]
    states = list(fdyn)

    def g_char():
        return [v for x in gset if x for v in x.values()]

    def g_names():
        return list(dict.fromkeys(k for x in gset if x for k in x))

    def g_lines(k=0):
        return eqn_lines(gset[k])

    trafo_list = isinstance(trafo, (list, tuple))
    zero = []
    if rest_model is not None and not equilibrate:
        raise ValueError("internal: `rest_model` needs `equilibrate`")
    if equilibrate and rest_model is None:
        held_free = [] if reduce_cq else [str(x) for x in free_initial or []]
        zero = _free_zero_states(fdyn, reactions, forcings, held_free)
        _note_zero_branches(fdyn, zero, totals, forcings, held_free)
        fdyn, trafo, events, reactions, totals, held = _drop_sinks(
            fdyn, g_char(), trafo, events, reactions, totals, forcings + list(free_initial or []), zero, forcings
        )
        fixed = list(dict.fromkeys(fixed + held))
        states = list(fdyn)
    trafo_vals = (
        []
        if trafo is None
        else ([v for t in trafo if t for v in dict(t).values()] if trafo_list else list(dict(trafo).values()))
    )
    model_exprs_box["v"] = list(dict.fromkeys(list(fdyn.values()) + g_char() + [str(v) for v in trafo_vals]))
    model_exprs_box["rhs"] = {k: str(v) for k, v in fdyn.items()}
    model_exprs_box["log"] = _log_coordinates(trafo, list(fdyn.values()) + g_char() + list(fdyn))
    initial_box = {"v": None}
    cond_initial_box = {"v": None}

    def subst_model(fn):
        nonlocal gset
        gset = [_sub_or_none(fn, x) for x in gset]
        initial_box["v"] = _sub_or_none(fn, initial_box["v"])
        if cond_initial_box["v"] is not None:
            cond_initial_box["v"] = [_sub_or_none(fn, x) for x in cond_initial_box["v"]]

    clash = [n for n in g_names() if n in states]
    if clash:
        raise ValueError(
            f"observable(s) {', '.join(clash)} in `observables` have the "
            f"name of a state in `odes`. Rename the observable(s) (e.g. {clash[0]}_obs)."
        )
    parameters = list(parameters or [])
    free_initial = [str(x) for x in free_initial or []]
    if free_initial:
        bad = [s for s in free_initial if s not in states]
        if bad:
            raise InputError(f"`free_initial` names {bad[0]}, which is not a state of `odes`")
        if free_initial and not (equilibrate and not reduce_cq):
            warnings.warn(
                "`free_initial` applies only with `equilibrate` and without `reduce_cq` "
                "(the held-variable moiety parametrization); ignored.",
                stacklevel=2,
            )
            free_initial = []

    cond_subs = None
    trafo_syms = []
    trafo_subs = {}
    trafo_hit = []
    if trafo_list:
        trafos = [_clean(t) for t in trafo]
        ic_split = initial_value_split(trafos, states, taken=parameters + g_names())
        trafos, ic_from, ic_to = ic_split["trafos"], ic_split["from"], ic_split["to"]
        is_state = set(states)
        cond_subs = [{k: v for k, v in tr.items() if k not in is_state} for tr in trafos]
        cond_initial_box["v"] = [({k: v for k, v in tr.items() if k in is_state} or None) for tr in trafos]
        trafo_syms = list(dict.fromkeys(s for tr in trafos for s in get_symbols(list(tr.values()))))
    elif trafo is not None:
        ic_split = initial_value_split([_clean(trafo)], states, taken=parameters + g_names())
        tr = ic_split["trafos"][0]
        ic_from, ic_to = ic_split["from"], ic_split["to"]
        ic_entries = [k for k in tr if k in set(states)]
        subs = {k: v for k, v in tr.items() if k not in set(states)}
        sub = subst(list(subs), list(subs.values()))
        trafo_subs = {k: v for k, v in subs.items() if v.strip() != k}
        if trafo_subs:
            known = set(get_symbols(list(fdyn.values()) + g_char() + [tr[k] for k in ic_entries]))
            if events:
                known |= set(get_symbols([e["value"] for e in events] + [e["time"] for e in events]))
            if conditions is not None:
                known |= set(conditions.colnames())
                known |= set(get_symbols([v for vals in conditions.cols.values() for v in vals if isinstance(v, str)]))
            trafo_hit = [k for k in trafo_subs if k in known]
        fdyn = _zeroed(fdyn, sub(fdyn))
        subst_model(sub)
        if trafo_subs and conditions is not None:
            conditions = Grid(
                conditions.rows,
                {
                    c: [
                        replace_symbols(list(trafo_subs), list(trafo_subs.values()), v) if isinstance(v, str) else v
                        for v in vals
                    ]
                    for c, vals in conditions.cols.items()
                },
            )
        if ic_entries:
            initial_box["v"] = sub({k: tr[k] for k in ic_entries})
        if events and trafo_subs:
            for e in events:
                e["value"] = replace_symbols(list(trafo_subs), list(trafo_subs.values()), e["value"])
                e["time"] = replace_symbols(list(trafo_subs), list(trafo_subs.values()), e["time"])
    if ic_from:
        if conditions is not None:
            conditions.rename(ic_from, ic_to)
        for e in events:
            e["value"] = replace_symbols(ic_from, ic_to, e["value"])
    if conditions is not None:
        over = [
            k
            for k in list(trafo_subs) + [k for cs in cond_subs or [] for k in cs]
            if k in conditions.colnames() and k not in states
        ]
        if over:
            warnings.warn(
                f"`trafo` replaces {', '.join(dict.fromkeys(over))}, which a condition column of that name "
                "sets per condition; the column has no effect",
                stacklevel=2,
            )
    if "time" not in states:
        tt0 = start_time(events, conditions, cond_subs, len(gset) if g_per_cond else 1)
        start = num_str(tt0)
        # event values read the clock at their event time, initial values at the start
        for e in events:
            if e.get("root") is None:
                e["value"] = at_time(e["value"], e["time"])
        initial_box["v"] = _at_start(initial_box["v"], start)
        if cond_initial_box["v"] is not None:
            cond_initial_box["v"] = [_at_start(x, start) for x in cond_initial_box["v"]]
        if "time" in get_symbols(_clock_texts(fdyn, gset, cond_subs, conditions)):
            fdyn = dict(fdyn, time="1")
            states = list(fdyn)
            if equilibrate:
                # an input: zero at rest, counting from the start
                forcings = forcings + ["time"]
                if tt0 != 0:
                    fdyn, gset, cond_subs, conditions = _clock_offset(fdyn, gset, cond_subs, conditions, tt0)
            elif trafo_list:
                cond_initial_box["v"] = [dict(x or {}, time=start) for x in cond_initial_box["v"]]
            else:
                initial_box["v"] = dict(initial_box["v"] or {}, time=start)
    if conditions is not None:
        keep = [c for c in conditions.colnames() if c not in set(states)]
        chr_ = [c for c in keep if conditions.is_character(c)]
        hit = (
            [
                s
                for s in get_symbols([str(v) for c in chr_ for v in conditions.cols[c]])
                if s in set(states) and s not in jets
            ]
            if chr_
            else []
        )
        if hit:
            warnings.warn(
                f"condition-grid value(s) name the state(s) "
                f"{', '.join(hit)}. A grid value is substituted into `odes`, where that name "
                "is the running state and not an initial value. Pass it through a "
                "per-condition `trafo` instead.",
                stacklevel=2,
            )
    n_cond_obs = len(gset) if g_per_cond else 0
    if g_per_cond:
        n_grid_g = 0 if conditions is None else conditions.nrow
        if n_grid_g and n_cond_obs != n_grid_g:
            raise ValueError(
                f"the per-condition `observables` list length ({n_cond_obs}) "
                f"must match the condition grid rows ({n_grid_g})."
            )
        if cond_subs and n_cond_obs != len(cond_subs):
            raise ValueError(
                f"the per-condition `observables` list length ({n_cond_obs}) "
                f"must match the per-condition `trafo` list length ({len(cond_subs)})."
            )
    ic_names = list(
        dict.fromkeys(list(initial_box["v"] or {}) + [k for ci in (cond_initial_box["v"] or []) if ci for k in ci])
    )
    if equilibrate and ic_names:
        # inputs are zero at rest whatever their initial value
        told = [x for x in ic_names if x not in set(forcings)]
        if told:
            msg = (
                "`equilibrate` solves the steady state from f = 0; the "
                f"initial condition(s) for {', '.join(told)} in `trafo` are ignored."
            )
            warnings.warn(msg, stacklevel=2)
            session.note("limits", msg)
        initial_box["v"] = None
        if cond_initial_box["v"] is not None:
            cond_initial_box["v"] = [None for _ in cond_initial_box["v"]]
    if totals and (reduce_cq or equilibrate):
        check_conserved(totals, fdyn)
    cq_totals = []
    if reduce_cq and totals:
        # a species with an initial value stays a state where another species of the same moiety can be
        # eliminated, and a species at zero at rest stays a state held there
        told = [] if equilibrate else ic_names
        avoid_cq = free_exponent_bases(list(fdyn.values()) + g_char(), list(fdyn)) + told + list(zero) + forcings
        if equilibrate:
            # a species idle at rest keeps a separate resting value where each total that holds it has another
            # species away from zero at rest; eliminated, it would leave that total unpinned
            held_cq = set(zero) | set(forcings)
            in_total = [set(get_symbols([str(v)])) & set(fdyn) for v in totals.values()]
            idle = _rest_idle_states(fdyn, forcings, zero)
            avoid_cq += [s for s in idle if all(t - {s} - held_cq for t in in_total if s in t)]
        # an observed species stays a state
        seen = set(get_symbols(g_char()))
        cq = substitute_cq(
            totals,
            fdyn,
            list(fdyn),
            parameters,
            avoid=avoid_cq,
            prefer=cq_pivots or (),
            extra={x: int(x in seen) for x in fdyn},
        )
        clash_cq = [s for s in cq["elim_states"] if s in set(told)]
        if clash_cq:
            warnings.warn(
                "a `trafo` initial condition was supplied for "
                f"{', '.join(clash_cq)}, which `reduce_cq` would eliminate through a conserved "
                "quantity, discarding that relation. Forcing reduce_cq=False so the supplied "
                "initial values are used as given.",
                stacklevel=2,
            )
            reduce_cq = False
            settings["reduce_cq"] = False

    # a logarithm positive in the full model stays positive where the conserved quantities hold
    def off_domain():
        ic_texts = [str(v) for d in [initial_box["v"]] + list(cond_initial_box["v"] or []) if d for v in d.values()]
        return _off_domain(
            list(fdyn.values()) + g_char() + ic_texts + [str(e["value"]) for e in events],
            positive,
            generic=list(fixed) + list(forcings),
        )

    off_full = off_domain() if reduce_cq and totals else None
    cq_moved = []
    if reduce_cq and totals:
        fdyn = {k: v for k, v in cq["f"].items() if k not in set(cq["elim_states"])}
        parameters = cq["parameters"]
        if cq["cq_info"]:
            cq_totals = [ci["total_name"] for ci in cq["cq_info"]]
            subst_model(subst([ci["elim_state"] for ci in cq["cq_info"]], [ci["recon_expr"] for ci in cq["cq_info"]]))
            # an event on a species of a total changes the total: the total is a state without dynamics
            events, cq_moved = cq_events(events, totals, cq["cq_info"])
            given = set(trafo_subs) | {k for cs in cond_subs or [] for k in cs}
            given |= set() if conditions is None else set(conditions.colnames())
            split = [t for t in cq_moved if t in given]
            if split:
                # a total with a given value stays a parameter, and the jumps are a state that rests at zero
                taken = set(fdyn) | set(parameters) | set(g_names()) | set(get_symbols(list(fdyn.values()) + g_char()))
                jump = {t: _free_name(f"{t}_jump", taken) for t in split}
                sub_t = subst(split, [f"({t} + {jump[t]})" for t in split])
                fdyn = sub_t(fdyn)
                subst_model(sub_t)
                for e in events:
                    e["value"], e["time"] = (sub_t({"v": str(e[k])})["v"] for k in ("value", "time"))
                    e["var"] = jump.get(e["var"], e["var"])
                cq_moved = [jump.get(t, t) for t in cq_moved]
                if equilibrate:
                    forcings = forcings + list(jump.values())
                elif trafo_list:
                    zero_jump = dict.fromkeys(jump.values(), "0")
                    cond_initial_box["v"] = [dict(x or {}, **zero_jump) for x in cond_initial_box["v"]]
                else:
                    initial_box["v"] = dict(initial_box["v"] or {}, **dict.fromkeys(jump.values(), "0"))
            for t in cq_moved:
                fdyn[t] = "0"
            parameters = [p for p in parameters if p not in set(cq_moved)]
            _note_signed_totals(totals, cq, positive)
            dec = cq["decomposition"]
            settings["eliminated"] = list(cq["elim_states"])
            if cq_pivots is None and dec is not None:
                pivot_box.update(ties=list(dec["ties"]), valid=list(dec["valid"]))
        states = list(fdyn)
    if trafo_subs and cq_totals:
        hit_cq = [k for k in trafo_subs if k in cq_totals]
        if hit_cq:
            sub_cq = subst(hit_cq, [trafo_subs[k] for k in hit_cq])
            fdyn = _zeroed(fdyn, sub_cq(fdyn))
            subst_model(sub_cq)
            # an event value that read an eliminated species reads the total
            for e in events:
                e["value"], e["time"] = (next(iter(sub_cq({"v": str(e[k])}).values())) for k in ("value", "time"))
            parameters = [p for p in parameters if p not in hit_cq]
            trafo_hit = list(dict.fromkeys(trafo_hit + hit_cq))
    if trafo_subs:
        miss = [k for k in trafo_subs if k not in trafo_hit]
        if miss:
            warnings.warn(
                f"`trafo` entr{'y' if len(miss) == 1 else 'ies'} "
                f"{', '.join(miss)} {'does' if len(miss) == 1 else 'do'} not occur in the "
                "model and had no effect. Note that the `total` parameters of a conserved "
                "quantity only exist with `reduce_cq`.",
                stacklevel=2,
            )
    if any(
        re.search(r"\b(abs|sign|max|min|pmax|pmin|ifelse|Heaviside)\s*\(", x) for x in list(fdyn.values()) + g_char()
    ):
        sc = sign_chart(
            dict(fdyn),
            [dict(x or {}) for x in gset],
            True if positive is True else ([] if positive is False else list(positive)),
        )
        if sc.get("why") is not None:
            raise ValueError(f"{sc['why']}.")
        if rest_model is not None:
            raise ValueError("internal: `rest_model` holds the model before the sign recast")
        fdyn = {k: to_r(v) for k, v in sc["f"].items()}
        gset = [({k: to_r(v) for k, v in x.items()} or None) for x in sc["g"]]
    off = None if cq_totals and off_full is None else off_domain()
    if positive is not False and method != "scaling" and sym_engine != "symbolic":
        # under equilibrate a dose leaves the state to the power recast, whose resting model stays rational
        ev_ic = (
            [] if equilibrate else [{e["var"]: e["value"]} for e in events if e["method"] in ("replace", "multiply")]
        )
        # condition columns and constant states without events become numbers per condition
        per_cond = set(conditions.colnames()) if conditions is not None else set()
        for cs in cond_subs or []:
            per_cond |= set(cs) | set(get_symbols(list(cs.values())))
        moved = {e["var"] for e in events}
        per_cond |= {k for k, r in fdyn.items() if eval_numeric(r) == 0 and k not in moved}
        lc = log_arg_chart(
            dict(fdyn),
            [dict(x or {}) for x in gset],
            True if positive is True else list(positive),
            list(dict.fromkeys(parameters + g_names() + ic_to)),
            [dict(initial_box["v"] or {})] + [dict(x or {}) for x in (cond_initial_box["v"] or [])] + ev_ic,
            skip=per_cond,
        )
        if lc is not None and lc.get("why") is not None:
            raise ValueError(f"{lc['why']}.")
        if lc is not None and rest_model is not None:
            raise ValueError("internal: `rest_model` holds the model before the log recast")
        if lc is not None:
            vs = [m["v"] for m in lc["map"]]
            Ls = [m["L"] for m in lc["map"]]
            clashes = set(forcings)
            if conditions is not None:
                clashes |= set(conditions.colnames())
            for cs in cond_subs or []:
                clashes |= set(cs) | set(get_symbols(list(cs.values())))
            clash_l = [v for v in vs if v in clashes]
            if clash_l:
                raise ValueError(
                    f"{', '.join(clash_l)} appear(s) inside log() or "
                    "under a fractional power and is analyzed as exp(log_<name>); "
                    "inputs and conditions on it are not supported."
                )

            def from_py(e):
                return {k: to_r(v) for k, v in e.items()} if e else None

            fdyn = from_py(lc["f"])
            states = list(fdyn)
            gset = [from_py(x) for x in lc["g"]]
            lognum = list(lc.get("consts") or [])
            if events:
                for e in events:
                    ce = log_arg_event(
                        e["var"], e["value"], e["method"], lc["map"], True if positive is True else list(positive)
                    )
                    if ce.get("why") is not None:
                        raise ValueError(f"{ce['why']}.")
                    e["var"] = ce["var"]
                    e["value"] = to_r(ce["value"])
                    e["method"] = ce["method"]
                    lognum += list(ce.get("consts") or [])
                for e in events:
                    e["time"] = replace_symbols(vs, [f"exp({l})" for l in Ls], e["time"])
            initial_box["v"] = from_py(lc["ic"][0])
            if cond_initial_box["v"] is not None:
                cond_initial_box["v"] = [from_py(x) for x in lc["ic"][1:]]
            ab = get_symbols([x for m in lc["map"] for x in (m["a"], m["b"])])
            chart_coords = [s for s in ab if s not in set(states) | set(fixed) | set(vs)]
            parameters = list(dict.fromkeys(replace_symbols(vs, Ls, parameters) + chart_coords))
            fixed = replace_symbols(vs, Ls, fixed) if fixed else fixed
            if lognum:
                fixed = list(dict.fromkeys(fixed + [str(x) for x in lognum]))
            if vs:
                log_arg = {"v": vs, "L": Ls, "map": lc["map"]}
    if events:
        if any(e.get("root") is not None for e in events):
            raise ValueError("root events are not supported; give the event a time.")
        sym_time = [e["time"] for e in events if not is_number(e["time"])]
        if sym_time and method == "observability" and sym_engine != "modular":
            raise ValueError(
                f"an event time given in parameters ({', '.join(dict.fromkeys(sym_time))}) needs the modular engine."
            )

    initial = initial_box["v"]
    cond_initial = cond_initial_box["v"]
    extra_syms = []
    if initial is not None:
        extra_syms += get_symbols(list(initial.values()))
    if events:
        extra_syms += get_symbols([e["value"] for e in events] + [e["time"] for e in events])
    for x in cond_initial or []:
        if x is not None:
            extra_syms += get_symbols(list(x.values()))
    extra_syms += trafo_syms
    symbols = list(dict.fromkeys(states + g_names() + get_symbols(list(fdyn.values()) + g_char()) + extra_syms))
    const_states = [k for k, r in fdyn.items() if eval_numeric(r) == 0]
    # a constant state set by an event to a value of another state holds that value, not the running state
    while True:
        dep = {
            e["var"]
            for e in events or []
            if e["var"] in const_states and set(get_symbols([str(e["value"])])) & (set(states) - set(const_states))
        }
        if not dep:
            break
        const_states = [k for k in const_states if k not in dep]
    has_net = reactions is not None
    equil_zero = []
    if equilibrate and rest_model is None:
        # a signed net rate such as -k*(x - u) rests at zero without a dead producer; the states at zero in the
        # model before reduce_cq stay there
        equil_zero = [
            s
            for s in list(zero) + _rest_zeros(fdyn, reactions if has_net else None, forcings, free_initial)
            if s in states
        ]
        equil_zero = list(dict.fromkeys(equil_zero))
    held_state_params = {}
    if equilibrate and not reduce_cq and totals:
        bases = free_exponent_bases(list(fdyn.values()) + g_char(), list(fdyn))
        for x in free_initial:
            if x in set(forcings):
                raise InputError(f"`free_initial` names {x}, an input, which rests at zero")
            if x in set(bases):
                raise InputError(
                    f"`free_initial` names {x}, the base of a free exponent, whose resting value "
                    "the steady state solves; give another state of the total"
                )
        avoid_fv = list(dict.fromkeys(equil_zero + forcings + bases))
        # an observed species holds the free resting value first
        seen = set(get_symbols(g_char()))
        # a state of free_initial that rests at zero otherwise selects the branch, not the pivot of a total
        branch = set()
        if free_initial:
            branch = set(free_initial) & set(_rest_zeros_noted(fdyn, reactions if has_net else None, forcings, ())[0])
        dec = pivot_decomposition(
            totals,
            states,
            parameters,
            avoid=avoid_fv,
            prefer=[x for x in free_initial if x not in branch],
            extra={x: int(x not in seen) for x in states},
        )
        piv = [p for p in dec["basis"] if p in states and p not in set(equil_zero) | set(forcings)]
        held_state_params = {p: p for p in piv}
        settings["free_initial"] = list(piv)
        if not free_initial:
            pivot_box.update(ties=list(dec["ties"]), valid=list(dec["valid"]))
    if equilibrate and rest_model is None:
        # a state whose right-hand side vanishes at rest keeps a separate resting value
        for x in _rest_idle_states(fdyn, forcings, equil_zero):
            held_state_params.setdefault(x, x)
        # a total that events change by an amount that reads the states rests at the value of the total
        for t in cq_moved:
            if t not in set(const_states) | set(forcings):
                held_state_params.setdefault(t, t)
    res = resolve_conditions(
        conditions,
        events,
        initial,
        symbols,
        states,
        const_states,
        forcings,
        equilibrate=equilibrate,
        cond_subs=cond_subs,
        cond_initial=cond_initial,
        n_cond_obs=n_cond_obs,
        renamed=list(jets),
    )
    seg_obs = [g_lines(c - 1) for c in res["chain_of"]] if g_per_cond else None
    cond_zero = []
    if equilibrate and method == "observability" and rest_model is None:
        subs_z = []
        for i in range(len(res["subs"])):
            sub = dict(res["subs"][i])
            sub.update(res["rest_subs"][i])
            subs_z.append({k: v for k, v in sub.items() if k not in set(forcings)})
        keys = [";".join(f"{k}={v}" for k, v in s.items()) for s in subs_z]
        uk = [i for i, k in enumerate(keys) if k not in keys[:i]]

        def zero_one(i):
            sub = subs_z[i]
            rhs = {k: replace_symbols(list(sub), list(sub.values()), v) if sub else v for k, v in fdyn.items()}
            net = None
            if has_net:
                rates = reactions["rates"]
                if sub:
                    rates = replace_symbols(list(sub), list(sub.values()), list(rates))
                net = dict(reactions, rates=list(rates))
            z = _rest_zeros(rhs, net, forcings, free_initial)
            return [s for s in z if s in states and s not in equil_zero]

        nzc = min(max(1, int(cores)), len(uk))
        zs = process_map(zero_one, uk, nzc)
        cond_zero = [zs[uk.index(keys.index(k))] for k in keys]
    elif rest_model is not None:
        cond_zero = [[x for x, v in (rest_model[k - 1] or {}).items() if v is None] for k in res["chain_of"]]
    model_syms = get_symbols(list(fdyn.values()) + g_char())
    pinned_ic = list(
        dict.fromkeys(
            (states if equilibrate else ic_names)
            + event_pinned_states(events, conditions)
            + grid_pinned_states(conditions, [s for s in states if s not in jets])
            + [s for s in forcings + fixed + const_states if s in states]
        )
    )
    grid_pars = []
    if conditions is not None:
        grid_pars = [
            c
            for c in conditions.colnames()
            if c not in set(states) and conditions.is_numeric(c) and c in set(model_syms)
        ]
    pinned_par = list(
        dict.fromkeys(
            list(trafo_subs)
            + [k for cs in (cond_subs or []) for k in cs]
            + [s for s in fixed if s not in set(states)]
            + grid_pars
        )
    )
    codim_spec = len(pinned_ic) + len([p for p in pinned_par if p])
    if sym_engine == "symbolic" and method == "observability":
        if equilibrate:
            raise ValueError('engine="symbolic" does not support `equilibrate`.')
        if res["n_gaps"] > 0:
            raise ValueError('engine="symbolic" handles single-segment conditions only.')
        sr = observability_sympy_multi(
            model=eqn_lines(fdyn),
            observation=g_lines(),
            condition_subs=res["subs"],
            condition_ic0=res["ic0"],
            condition_obs=seg_obs,
            condition_rest_subs=res["rest_subs"],
            fixed=fixed or None,
            parameters=parameters or None,
        )
        if not sr.get("ok"):
            raise ValueError('engine="symbolic": ' + str(sr.get("why") or "could not build the symbolic system."))
        sr = dict(
            sr,
            method="observability",
            engine="symbolic",
            lie_order_used=int(sr["lie_order"]),
            conditions=int(res["n_conditions"]),
            segments=int(res["n_conditions"]),
            gap_order_used=0,
        )
        from .observability.proof import prove_symbolic

        prove_symbolic(sr, sr.pop("systems"))
        dirs = sr["non_identifiable"]
        if (
            sr.get("rank_proven") is None
            and dirs
            and all(d.get("exact") for d in dirs)
            and len(dirs) == sr["dim"] - sr["rank"]
        ):
            sr["rank_proven"], sr["rank_proof"] = len(dirs), "proven symmetries"
        sr["non_identifiable"] = relabel_directions(sr["non_identifiable"])
        return deliver(sr, method)
    if off is not None:
        # the rank is generic: a logarithm, fractional or free power needs a nonzero argument at a generic
        # point, not a positive one; the sign matters only for the domain claims of the reduction
        notes = session.current().notes
        notes["limits"].append(f"{off}; the rank is taken at generic values, which needs no sign")
        off = None
    if off is not None:
        multi = {"ok": False, "nonrational": [off]}
    else:
        multi = compile_observability_tape_multi(
            model=eqn_lines(fdyn),
            observation=g_lines(),
            condition_subs=res["subs"],
            condition_ic0=res["ic0"],
            condition_obs=seg_obs,
            condition_rest_subs=res["rest_subs"],
            fixed=fixed or None,
            parameters=parameters or None,
            equilibrate=equilibrate,
            seg_equilibrate=list(res["seg_equil"]),
            forcings=forcings or None,
            condition_events=res["seg_events"],
            condition_t0_events=res["events0"],
            condition_times=res["times"] if res["n_gaps"] > 0 else None,
            keep_coords=chart_coords or None,
            joint_steady_state=equilibrate,
            joint_fixed_states=equil_zero if equilibrate and equil_zero else None,
            held_state_params=held_state_params if equilibrate and held_state_params else None,
            const_states=const_states,
            positive=positive,
            condition_chain=res["chain_of"] if res["n_gaps"] > 0 else None,
            condition_rest_model=None if rest_model is None else [rest_model[k - 1] for k in res["chain_of"]],
        )
        if multi.get("ok") and any(_OP_SPOW in list(t["op"]) for t in multi["tapes"]):
            session.note("limits", _SPOW_LIMIT)
    if multi.get("ok") and jets:
        # the k-th Lie derivative of an observable holds the input and the input derivatives up to order k
        # a jet state under a log recast is a nuisance coordinate in the log coordinate of the recast
        logs = {m["v"]: m["L"] for m in (log_arg or {}).get("map") or []}

        def nm(x):
            return logs.get(jet_start.get(x, x), jet_start.get(x, x))

        _mark_nuisance(
            multi,
            {
                "states": [nm(x) for names in jets.values() for x in names],
                "kept": [nm(w) for w in jets],
                "tops": [nm(names[-1]) for names in jets.values()],
                "exact_order": int(jet_order) - 1,
                "prolonged": not jet_start,
                "jet_states": list(jet_start),
            },
        )
    elif multi.get("ok") and nuisance:
        _mark_nuisance(multi, nuisance)
    if multi.get("ok") and known_order:
        # a known input is a polynomial past the input jet chain: the rows past that order are a specialization
        top = int(known_order["jet_order"]) - 1
        multi["nuisance_order"] = top if multi.get("nuisance_order") is None else min(int(multi["nuisance_order"]), top)
        multi["known_jet_states"] = list(known_order.get("states") or [])
    if method == "scaling":
        r = _resolved_scalings(
            fdyn,
            gset,
            g_per_cond,
            res,
            [u for u in forcings if u not in jet_start],
            fixed,
            jets,
            multi if multi.get("ok") else None,
            held_state_params if equilibrate else None,
            forcings if equilibrate else None,
        )
        if jets:
            r = dict(r, non_identifiable=_scalings_without_jets(r.get("non_identifiable") or [], jets))
        return deliver(r, "scaling")
    if not multi.get("ok"):
        if multi.get("why") is not None:
            raise ValueError(f"{multi['why']}.")
        raise ValueError(
            "the observability engine requires right-hand sides, observables and initial "
            "conditions built from +, -, *, /, integer powers, exp(), b^x, trigonometric, "
            "hyperbolic and inverse trigonometric and hyperbolic functions, free power "
            "exponents x^n, and log() and fractional powers of arguments that are positive "
            "for the coordinates declared `positive`; observables may be a*log(h) + offset "
            "with a number a; anything else is not rational.\n  "
            + "\n  ".join(str(x) for x in (multi.get("nonrational") or []))
            + "\nUse the symbolic engine for other functions."
        )

    if equilibrate and multi.get("equilibrate"):
        _rest_check(multi, equil_zero, cond_zero, forcings, positive)
        _rest_leaves(multi)

    seen = []

    def oam():
        # a rerun starts the gap orders at the order an earlier pass reached
        with state.options(gap_seen=seen, gap_start=max(seen) if seen else None):
            return _oam()

    def _oam():
        return observability_analytic_multi(
            multi,
            closed_form=reconstruct,
            cores=cores,
            equil_zero_states=equil_zero,
            cond_zero_states=cond_zero,
            t0events=res["events0"],
            n_conditions=res["n_conditions"],
            chain_of=res["chain_of"],
            n_gaps=res["n_gaps"],
            implicit_steady_state=equilibrate,
            control=control,
            verify=verify,
            codim_spec=codim_spec,
        )

    out = oam()
    if isinstance(out, dict) and out.get("rerun_blocks"):
        with state.options(stacked_first=False):
            out = oam()
    out = _past_premature_order(oam, out)
    out = log_param_back(out, multi.get("log_params"))
    if out is None:
        if equilibrate:
            hint = (
                "declare each conserved quantity in `totals`"
                if reduce_cq
                else "reduce conserved moieties (`reduce_cq`)"
            )
            capped = [
                n
                for n in session.current().notes["limits"]
                if n.startswith(("the linear elimination", "the resting balance"))
            ]
            if capped:
                raise _NoRestError(f"{_NO_REST}: {capped[0]}. Supply an explicit steady state through `trafo`.")
            raise _NoRestError(
                f"{_NO_REST} (e.g. a singular resting Jacobian from an unreduced "
                f"conserved moiety). {hint[0].upper()}{hint[1:]} or "
                "supply an explicit steady state through `trafo`."
            )
        raise ValueError(
            "the observability kernel could not be evaluated at "
            "any generic point (a denominator vanishes at every point tried)."
        )
    out["non_identifiable"] = relabel_directions(out["non_identifiable"])
    if verify and isinstance(out.get("verification"), dict) and out["verification"].get("ok") is False:
        warnings.warn(
            "`verify`: the rank still grows past the Lie or gap order used; "
            "the directions may be over-reported; "
            f"inspect info['verification'] ({out['verification'].get('reason')}).",
            stacklevel=2,
        )
    return deliver(out, method)
