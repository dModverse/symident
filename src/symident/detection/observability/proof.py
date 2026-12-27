"""Exact proofs over Q of the closed directions; d["proof"] of an unproven direction lists the reason why each
attempt failed."""

import math
import re

import flint
import numpy as np
import sympy as spy

from ... import session, state
from ...errors import ROUTE_FAILS, SYMPY_FAILS, LimitError, RouteError, swallow, sympy_fail
from ...gfp import PRIMES, rref_modp, verify_prime
from ...par import process_map
from ...sym.direction import classify_generator
from ...sym.exact import (
    _rhs,
    _triangular,
    affine_in,
    bounded_cancel,
    bounded_lcm,
    certify,
    event_identities,
    output_identities,
    rate_parametrization,
    regime_identities,
    regular,
    rest_identities,
    rest_identities_sparse,
    rest_parametrization,
    solve_linear_system,
    solve_regular,
    vanishes,
)
from ...sym.parse import model_sympify
from ..conditions import scaling_component
from ..fields import (
    INIT,
    _evs,
    _lines,
    combined_field,
    condition_scaling,
    exact_direction,
    extended_fields,
    field_setup,
    initial_names,
    regime_keys,
    rescaled_lift,
    restricted_setup,
)
from .context import strs

# regimes beyond which no detection per regime is run for the combined lift
EXACT_REGIMES = 8

_IDENT = re.compile(r"[A-Za-z_][A-Za-z0-9_.]*")
# a resting state of condition k in a closed form: x_c<k>
_COPY = re.compile(r"(.+)_c([0-9]+)")


def _fail(dirs, why):
    for d in dirs:
        d["proof"] = f"{d['proof']}; {why}" if d.get("proof") else why


def _weights(vec):
    """Rational weights, or weights rational in coordinates (the weight of a recast power); None otherwise."""
    try:
        out = {k: model_sympify(str(v)) for k, v in vec.items()}
    except SYMPY_FAILS:
        return None
    return out if all(x.is_Rational or (x.is_rational_function() and x.free_symbols) for x in out.values()) else None


def _exact_scalings(an, dirs):
    """Mark as exact the directions proportional to an exact scaling of the model, with the state weights of the
    scaling as the lift."""
    ws = [_weights(w) for w in an.exact_scalings(an.scal_fixed, symbolic=True)]
    # the logarithm of a scaled coordinate is translated: the component is the weight itself
    shifts = {str(r["L"]) for r in an.recast or []}
    # a recast coordinate moves with the base and exponent it is built from, so the direction may leave it out
    coords = set(an.znames) - {an.znames[i] for i in an.run.nuis_cols} - shifts - {str(r["E"]) for r in an.recast or []}
    for d in dirs:
        v = _weights(
            {
                k: model_sympify(str(x)) if k in shifts else spy.cancel(model_sympify(str(x)) / spy.Symbol(k))
                for k, x in d["vector"].items()
            }
        )
        if not v:
            continue
        k0 = next(k for k, x in v.items() if x != 0)
        for w in ws:
            if not w or not w.get(k0):
                continue
            c = spy.cancel(v[k0] / w[k0])
            if c.is_Rational and all(
                spy.cancel(v.get(k, 0) - c * w.get(k, 0)) == 0 for k in set(v) | (set(w) & coords)
            ):
                d["exact"], d["proof"] = True, None
                d["state_components"] = {
                    k: scaling_component(c * x, k) for k, x in w.items() if x != 0 and k not in set(an.znames)
                }
                break


def _tape_scalings_exact(an, dirs):
    """Mark as exact the coordinate scalings that extend to a scaling of every tape, with state weights per tape."""
    shifts = {str(r["L"]) for r in an.recast or []}
    tapes = an.multi["tapes"]
    chains = an.run.chain_groups if an.run.has_gaps else [[i] for i in range(len(tapes))]
    memo = {}
    for d in dirs:
        if shifts & set(d["vector"]):
            continue
        raw = {k: spy.cancel(model_sympify(str(x)) / spy.Symbol(k)) for k, x in d["vector"].items()}
        # the kernel is a module over the functions: a multiple of a scaling is proven with the scaling
        for w0 in [x for x in raw.values() if x != 0]:
            weights = _weights({k: spy.cancel(x / w0) for k, x in raw.items()})
            if weights and not {str(y) for x in weights.values() for y in x.free_symbols} & set(weights):
                break
        else:
            continue
        if condition_scaling(an.multi, an.scal_fixed, weights, memo, chains):
            d["exact"], d["proof"] = True, None


def _condition_scalings_exact(an, dirs):
    """Mark as exact the directions that are scalings under which every tape is invariant (verify_scalings)."""
    from ...sym.scaling import verify_scalings
    from .reconstruct import _coord

    sys, tapes = an.sys, an.multi["tapes"]
    shifts = {str(r["L"]) for r in an.recast or []}
    chains = an.run.chain_groups if an.run.has_gaps else [[i] for i in range(len(tapes))]
    cond_of = {i: sys.equil_conds.index(ch[0]) + 1 for ch in chains if ch[0] in sys.equil_conds for i in ch}
    states = set(sys.real_state_names) | set(sys.state_base) | shifts | {str(r["E"]) for r in an.recast or []}
    params = {z for z in an.znames if "|c" not in z and z not in states}
    for d in dirs:
        shared, per = {}, {}
        # the vector of a scaling holds the weights, any other the components
        weights = d.get("type") == "scaling" and d.get("infinitesimals") is None
        try:
            for k, x in {**d["vector"], **(d.get("state_vector") or {})}.items():
                base, _, c = k.partition("|c")
                e = model_sympify(str(x))
                w = e if weights or base in shifts else spy.cancel(e / spy.Symbol(_coord(k)))
                # a weight is a constant of the scaling: rational or in parameters, verify_scalings checks they stay
                if not {str(y) for y in w.free_symbols} <= params:
                    break
                if c:
                    per.setdefault(int(c), {})[base] = w
                else:
                    shared[k] = w
            else:
                ok = True
                for i, t in enumerate(tapes):
                    w = dict(shared)
                    if i in cond_of:
                        # a held state rests at the value of the parameter that holds it
                        w.update({x: shared.get(p, 0) for x, p in sys.held_param_of.items()})
                        w.update(per.get(cond_of[i], {}))
                    t = _without_logs(t, w, an.recast or [])
                    if t is None or not verify_scalings([{k: str(v) for k, v in w.items()}], [t], shifts=shifts)[0]:
                        ok = False
                        break
                if ok:
                    d["exact"], d["proof"] = True, None
        except SYMPY_FAILS as exc:
            sympy_fail(exc)


def _without_logs(tape, w, recast):
    """`tape` with E = b^n written out and without unused lines L = log(b); None where `w` does not shift L by w_b."""
    keys = ("model_lines", "ver_ic", "ver_rest")
    tape, wE = _powers_written_out(tape, w, recast)
    lines = {k: _lines(tape.get(k)) for k in keys}
    drop = set()
    for r in recast:
        L, b = str(r["L"]), str(r["base"])
        wb = model_sympify(str(w[b])) if b in w else wE.get(b, spy.Integer(0))
        if spy.cancel(model_sympify(str(w.get(L, 0))) - wb) != 0:
            return None
        pat = re.compile(rf"(?<![A-Za-z0-9_.]){re.escape(L)}(?![A-Za-z0-9_.])")
        rest = [l for k in keys for l in lines[k] if l.split("=", 1)[0].strip() != L] + _lines(tape.get("obs_lines"))
        rest += [str(e.get("value")) for e in _evs(tape.get("ver_ev")) + _evs(tape.get("ver_t0"))]
        rest += [str(tape.get("ver_time") or "")]
        if not any(pat.search(l) for l in rest):
            drop.add(L)
    out = dict(tape)
    for k in keys:
        out[k] = [l for l in lines[k] if l.split("=", 1)[0].strip() not in drop]
    for L in drop:
        w.pop(L, None)
    return out


def _powers_written_out(tape, w, recast):
    """(`tape` with each E = b^n not inverted written as b^n, the weights n w_b of E); E is removed from `w`."""
    rs = [r for r in recast if not r.get("inverted")]
    if not rs:
        return tape, {}
    sub = {str(r["E"]): f"(({r['base']})**({r['exp']}))" for r in rs}
    pat = re.compile(r"(?<![A-Za-z0-9_.])(" + "|".join(map(re.escape, sub)) + r")(?![A-Za-z0-9_.])")

    def put(text):
        return pat.sub(lambda m: sub[m.group(1)], str(text))

    # a base that is itself a power is written out first
    for _ in range(len(sub)):
        sub = {E: put(v) for E, v in sub.items()}
    wE = {}
    for _ in range(len(rs)):
        for r in rs:
            b = str(r["base"])
            wb = model_sympify(str(w[b])) if b in w and b not in sub else wE.get(b, spy.Integer(0))
            wE[str(r["E"])] = model_sympify(str(r["exp"])) * wb
    out = dict(tape)
    for k in ("model_lines", "ver_ic", "ver_rest", "obs_lines"):
        # the lines of E itself go: E is no separate coordinate once written out
        out[k] = [put(l) for l in _lines(tape.get(k)) if l.split("=", 1)[0].strip() not in sub]
    for k in ("ver_ev", "ver_t0"):
        out[k] = [dict(e, value=put(e.get("value"))) for e in _evs(tape.get(k)) if str(e.get("var")) not in sub]
    if tape.get("ver_time"):
        out["ver_time"] = put(tape["ver_time"])
    for E in sub:
        w.pop(E, None)
    return out, wE


def recast_extended(vec, recast):
    """`vec` with components on the recast states E = b^n, L = log(b); None for an inverted recast."""
    if any(r.get("inverted") for r in recast):
        return None
    out = dict(vec)
    names = {}
    for r in recast:
        b, E, L, n = (spy.Symbol(str(r[k])) for k in ("base", "E", "L", "exp"))
        xb = model_sympify(vec.get(str(b), "0"))
        vn = model_sympify(vec.get(str(n), "0"))
        out[str(E)] = str(spy.cancel(n * E * xb / b + E * L * vn))
        out[str(L)] = str(spy.cancel(xb / b))
        names[(b, n)], names[spy.log(b)] = E, L

    def powers(p):
        # b**(c*n + k) = E**c * b**k for rational c and integer k
        for (b, n), E in ((k, v) for k, v in names.items() if isinstance(k, tuple)):
            if p.base == b and p.exp.is_polynomial(n) and spy.degree(p.exp, n) == 1:
                c, k = spy.Poly(p.exp, n).all_coeffs()
                if c.is_Rational and k.is_Integer:
                    return E**c * b**k
        return p

    # the components in the recast states as well, as the right-hand sides are
    if names:
        logs = {k: v for k, v in names.items() if not isinstance(k, tuple)}
        out = {
            k: str(model_sympify(v).replace(lambda e: e.is_Pow and not e.exp.is_Integer, powers).xreplace(logs))
            for k, v in out.items()
        }
    return {k: v for k, v in out.items() if v != "0"}


# components by which a representative is divided
_NORMED = 4


def representatives(d):
    """The distinct forms of `d` to lift: as reconstructed (a scaling as w*z), canonical, times the common
    denominator of `d`, and divided by each of the first nonconstant components."""
    vec = {k: str(v) for k, v in d["vector"].items()}
    if d.get("type") == "scaling":
        vec = {k: scaling_component(w, k) for k, w in vec.items()}
    out = [vec]
    try:
        out.append(classify_generator(vec)["components"])
        ex = {k: model_sympify(v) for k, v in vec.items()}
        den = spy.Integer(1)
        for e in ex.values():
            den = bounded_lcm(den, spy.fraction(spy.together(e))[1])
        forms = [{k: bounded_cancel(e * den) for k, e in ex.items()}]
        # divided by each component that is not a number, so that it is 1
        for e in list(ex.values())[:_NORMED]:
            if e != 0 and not e.is_number:
                forms.append({j: bounded_cancel(v / e) for j, v in ex.items()})
        out += [{k: str(e) for k, e in f.items()} for f in forms if None not in f.values()]
    except LimitError:
        # the forms so far stand
        pass
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
    seen, uniq = set(), []
    for v in out:
        key = tuple(sorted(v.items()))
        if v and key not in seen:
            seen.add(key)
            uniq.append(v)
    return uniq


def lift_of(d, rep, states):
    """The state components `states` of the lift of `rep`, with `rep` stored to rescale them to the published
    generator."""
    d["lift_form"] = dict(rep) if states else None
    return states


def _forms(an, d):
    """The representatives of `d` with the input components, in recast coordinates where the analysis uses them."""
    if d.get("input_vector"):
        # each form of the coordinates with the input components scaled alike
        form = d.get("input_form") or representatives(d)[0]
        reps = []
        for rep in representatives(dict(d, vector=form, type="general")):
            inp = rescaled_lift(rep, form, d["input_vector"])
            if inp is not None:
                reps.append({**rep, **inp})
    else:
        reps = representatives(d)
    if not an.recast:
        return reps
    try:
        return [v for v in (recast_extended(r, an.recast) for r in reps) if v is not None]
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return []


def _output_proof(light, chains, vec):
    """The result of certify() for the output identities of every chain; None where an output is not a polynomial in
    t."""
    ids = []
    for ch in chains:
        t1 = light["tapes"][ch[0]]
        rg = light["regimes"][light["regime_of"][ch[0]] - 1]
        part = output_identities(rg, _lines(t1.get("ver_ic")), vec)
        if part is None:
            return None
        ids += part
    return certify(ids)


def set_proofs(light, chains, dirs, forms):
    """Prove each of `dirs` with relations of the cofactor read-off on the linear set defined by the relations, where
    every chain is one segment without events."""
    from ...sym.invset import invariant_set_identities

    rel_dirs = [d for d in dirs if d.get("relations") and not d.get("exact")]
    if not rel_dirs:
        return
    if light.get("jets") or light.get("joins") or any(len(ch) != 1 for ch in chains):
        for d in rel_dirs:
            d["proof"] = "set of the relations: events or segments"
        return

    def attempt(d, vec, translate):
        ids = []
        for ch in chains:
            t1, r0 = light["tapes"][ch[0]], light["regime_of"][ch[0]] - 1
            if _evs(t1.get("ver_t0")):
                return None, {"ok": None, "why": "set of the relations: events at the start"}
            lift, part = invariant_set_identities(
                light["regimes"][r0],
                vec,
                _lines(t1.get("ver_ic")),
                d["relations"]["coefficients"],
                d["relations"]["forms"],
                light["states"],
                translate,
            )
            if lift is None:
                return None, {"ok": None, "why": f"set of the relations: {part}"}
            ids += part
        return lift, certify(ids)

    for d in rel_dirs:
        fs = forms(d)
        if not fs:
            continue
        lift, res = attempt(d, fs[0], False)
        if res["ok"] is not True:
            lift, res = attempt(d, fs[0], True)
        if res["ok"] is True:
            states = {k: str(v) for k, v in lift.items() if k in set(light["states"]) and str(v) != "0"}
            d["exact"], d["state_components"] = True, lift_of(d, fs[0], states)
            d.pop("proof", None)
        else:
            d["proof"] = res.get("why")


# directions past which a pass of the lifts runs in forked workers
_PAR_LIFTS = 16


def light_proofs(light, chains, dirs, joint, plain, forms, map_fn=None):
    """Prove each of `dirs` by the lift of one form of the direction, else, with `plain`, by the output identities.

    After a direction is proven, the others are attempted again, since their brackets may contain the proven field.
    With `map_fn` (f over items in workers) and many directions, a pass attempts every direction with the fields
    proven before the pass."""

    def attempt(d, known):
        first = None
        for vec in forms(d):
            ex = exact_direction(light, vec, chains, joint, known=known)
            if ex["ok"] is True:
                return vec, ex, None
            first = first or ex
        return (
            None,
            None,
            (
                "no lift through an inverted power recast"
                if first is None
                else f"lift of the closed form: {first.get('why') or 'undecided'}"
            ),
        )

    known, todo = [], list(dirs)
    while todo:
        left = []
        if map_fn is not None and len(todo) >= _PAR_LIFTS:
            fixed = list(known)
            got = map_fn(lambda d: attempt(d, fixed), todo)
        else:
            got = None
        for k, d in enumerate(todo):
            r = attempt(d, known) if got is None else got[k]
            vec, ex, why = r if r is not None else (None, None, "lift of the closed form: a worker failed")
            if ex is not None:
                d["exact"], d["state_components"] = True, lift_of(d, vec, ex.get("states"))
                d.pop("proof", None)
                known.append(ex["fields"])
            else:
                d["proof"] = why
                left.append(d)
        if len(left) == len(todo):
            break
        todo = left
    for d in dirs:
        fs = forms(d)
        if d.get("exact") or not plain:
            continue
        out = _output_proof(light, chains, fs[0]) if fs else None
        if out is None:
            _fail([d], "output is not a polynomial in t")
        elif out["ok"] is True:
            d["exact"], d["proof"] = True, None
        else:
            _fail([d], f"output: {out['why']}")


def prove_symbolic(result, systems):
    """Exact proofs of the symbolic engine's closed forms; `systems` contains per condition (f, g, ic) as "X = e"
    lines."""
    dirs = [d for d in result.get("non_identifiable") or [] if d.get("vector") and not d.get("exact")]
    if not dirs or state.get("inner") or state.env("NOFIELDS"):
        return
    regimes = [{"f": list(f), "g": list(g)} for f, g, _ in systems]
    tapes = [{"ver_ic": list(ic), "ver_t0": [], "ver_ev": []} for _, _, ic in systems]
    chains = [[i] for i in range(len(systems))]
    states = list(dict.fromkeys(l.split("=", 1)[0].strip() for f, _, _ in systems for l in f))
    light = {
        "regimes": regimes,
        "gens": [[{}]] * len(regimes),
        "regime_of": [i + 1 for i in range(len(regimes))],
        "joins": [],
        "states": states,
        "tapes": tapes,
    }
    try:
        light = restricted_setup(light, chains, False)
        light_proofs(light, chains, dirs, False, True, representatives)
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        _fail(dirs, f"{type(exc).__name__}")


# states per condition up to which the resting Jacobian is inverted symbolically
_REST_STATES = 8


def _mod(e, vals, p):
    v = e.xreplace(vals)
    if not v.is_Rational:
        return None
    den = int(v.q) % p
    return None if den == 0 else int(v.p) % p * pow(den, p - 2, p) % p


def _full_rank(A):
    """Whether the square matrix `A` of residues modulo the first prime has full rank; False with an undefined entry."""
    if any(v is None for r in A for v in r):
        return False
    return int(rref_modp(np.array(A, dtype=np.int64).reshape(len(A), -1), PRIMES[0])["rank"]) == len(A)


def _pivots(sys_):
    """Held moiety pivots as {state: parameter}, each resting at the value of the parameter of the pivot."""
    return {spy.Symbol(x): spy.Symbol(sys_.held_param_of[x]) for x in sys_.held_names}


def _rest_proof(an, d):
    """The result of certify() for the output identities at the resting states, or the reason why this proof does not
    apply."""
    sys_, run = an.sys, an.run
    if run.has_gaps:
        return "events after the start"
    if any(r.get("inverted") for r in sys_.recast):
        return "an inverted power recast"
    # the resting equations in the original coordinates: E = b^n, L = log(b)
    back = {}
    for r in sys_.recast:
        b, n = spy.Symbol(str(r["base"])), spy.Symbol(str(r["exp"]))
        back[spy.Symbol(str(r["E"]))] = b**n
        back[spy.Symbol(str(r["L"]))] = spy.log(b)
    # pi and Euler's number as the fixed leaves of the tape
    eb = an.multi.get("exp_back") or {}
    const = {
        model_sympify(v): spy.Symbol(n)
        for n, v in zip(eb.get("names") or [], eb.get("values") or [])
        if v in ("pi", "exp(1)")
    }
    back.update(const)
    conds, base = [], {}
    pivot = _pivots(sys_)
    for mi, ci in enumerate(sys_.equil_conds, start=1):
        tape = an.multi["tapes"][ci]
        if _lines(tape.get("ver_t0")):
            return "an event at the start"
        held = set(sys_.held_of(ci))
        names = [x for x in sys_.real_state_names if x not in held and spy.Symbol(x) not in pivot]
        ren = {spy.Symbol(x): spy.Symbol(f"{x}_c{mi}") for x in names}
        ren.update({spy.Symbol(x): spy.Integer(0) for x in held})
        ren.update(pivot)
        F = {
            k: v.xreplace(back).xreplace(ren)
            for k, v in _rhs(sys_.models[ci]).items()
            if str(k) in sys_.real_state_names
        }
        seg = {k: v.xreplace(back).xreplace(ren) for k, v in _rhs(_lines(tape.get("model_lines"))).items()}
        if any(vanishes(seg.get(k, spy.Integer(0)) - v) is not True for k, v in F.items()):
            return "an input switches on at the start"
        xs = [ren[spy.Symbol(x)] for x in names]
        # past the cap the closed form of the states is not sought: balances affine in the states rest on
        # the graph of the parameters solved from them, which keeps the states free
        if len(names) > _REST_STATES and not affine_in([F[k] for k in F if str(k) in names], xs):
            session.note("limits", f"resting proof: {len(names)} resting states, over the {_REST_STATES} parametrized")
            return f"more than {_REST_STATES} resting states per condition, not affine in the states"
        obs = [model_sympify(l.split("=", 1)[1]).xreplace(back).xreplace(ren) for l in _lines(tape.get("obs_lines"))]
        conds.append(({ren[k]: v for k, v in F.items() if str(k) in names}, xs, obs))
        sol = sys_.solve_cond(an.sc["point0"], PRIMES[0], ci)
        if sol is not None:
            base.update(
                {y: spy.Integer(int(sol["ptc"][run.slot(x)])) for x, y in zip(names, xs) if run.slot(x) is not None}
            )
    vec = {k: str(model_sympify(v).xreplace(const)) for k, v in representatives(d)[0].items()}
    if len(sys_.equil_conds) == 1:
        one = {spy.Symbol(x): spy.Symbol(f"{x}_c1") for x in sys_.real_state_names}
        one.update(pivot)
        vec = {k: str(model_sympify(v).xreplace(one)) for k, v in vec.items()}
    # an identity free of resting states holds one condition's own; with every resting Jacobian regular
    # at the base point each resting variety is a graph over the parameters, the joint one projects
    # dominantly onto each, and each condition is proven separately; else all are parametrized together
    rest = [x for _, xs, _ in conds for x in xs]
    vsyms = set().union(*[model_sympify(v).free_symbols for v in vec.values()]) if vec else set()
    pt = dict(base)
    pt.update(
        {
            spy.Symbol(n): spy.Integer(int(an.sc["point0"][run.slot(n)]))
            for n in {str(s_) for F, _, _ in conds for e in F.values() for s_ in e.free_symbols}
            if run.slot(n) is not None
        }
    )

    def regular(F, xs):
        J = [[_mod(spy.diff(F[x], y), pt, PRIMES[0]) for y in xs] for x in xs]
        if any(v is None for r in J for v in r):
            return False
        return int(rref_modp(np.array(J, dtype=np.int64).reshape(len(xs), len(xs)), PRIMES[0])["rank"]) == len(xs)

    split = not vsyms & set(rest) and all(regular(F, xs) for F, xs, _ in conds)
    groups = [[c] for c in conds] if split else [conds]
    ids = []
    for group in groups:
        xs = [x for _, xg, _ in group for x in xg]
        eqs = [F[x] for F, xg, _ in group for x in xg]
        params = sorted(set().union(*[e.free_symbols for e in eqs]) - set(xs), key=str) if eqs else []
        sparse = len(xs) > _REST_STATES
        if sparse and not affine_in(eqs, xs):
            return f"more than {_REST_STATES} resting states, not affine in the states"
        if sparse and not all(regular(F, xg) for F, xg, _ in group):
            return "a resting Jacobian is singular at the base point"
        par = rate_parametrization(eqs, params) if sparse else rest_parametrization(eqs, xs, params)
        if par is None:
            return "the resting states have no rational parametrization"
        if par["params"]:
            # the solved rates describe the resting branch where their Jacobian is regular
            bc = {k: v for k, v in base.items() if k in set(xs)}
            bc.update(
                {
                    spy.Symbol(n): spy.Integer(int(an.sc["point0"][run.slot(n)]))
                    for n in map(str, params)
                    if run.slot(n) is not None
                }
            )
            A = [[_mod(spy.diff(n, q), bc, PRIMES[0]) for q in par["params"]] for n in par["eqs"]]
            full = len(bc) >= len(xs) + len(params) and len(A) == len(par["params"]) and _full_rank(A)
            if not full or not _image_regular(eqs, xs, par["sub"]):
                return "the parametrization does not reach the resting branch at the base point"
        if sparse:
            got = rest_identities_sparse(group, vec, par["sub"])
            if got is None:
                return "the parameters move the resting states, past the closed form of the states"
            ids += got
            continue
        got = rest_identities(group, vec)
        if got is None:
            return "the resting identities exceed the cap on the size of an identity"
        ids += [(lab, e.xreplace(par["sub"])) for lab, e in got]
    return certify(ids)


def _image_regular(eqs, xs, sub):
    """Whether det(d eqs / d xs) after the parametrization `sub` is nonzero at an integer point, exactly over Q."""
    if len(eqs) != len(xs):
        return False
    try:
        A = [spy.diff(e, x) for e in eqs for x in xs]
        free = sorted(set().union(*[e.free_symbols for e in eqs], *[v.free_symbols for v in sub.values()]), key=str)
        free = [z for z in free if z not in sub]
        for k in range(4):
            pt = {z: spy.Integer(2 + (7 * i + 3 * k) % 13) for i, z in enumerate(free)}
            at = {q: v.xreplace(pt) for q, v in sub.items()}
            at.update(pt)
            if not all(v.is_Rational for v in at.values()):
                continue
            vals = [a.xreplace(at) for a in A]
            if not all(v.is_Rational for v in vals):
                continue
            M = flint.fmpq_mat(len(xs), len(xs), [flint.fmpq(int(v.p), int(v.q)) for v in vals])
            if M.det() != 0:
                return True
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
    return False


def _static_states(an, light):
    """The states that no event targets and that remain at their resting values in every segment, as a subsystem
    independent of the other states."""
    sys_, tapes = an.sys, light["tapes"]
    chains = an.field_chains
    targets = {
        str(e["var"]) for ch in chains for i in ch for e in _evs(tapes[i].get("ver_t0")) + _evs(tapes[i].get("ver_ev"))
    }
    seg = [{str(k): v for k, v in _rhs(_lines(t.get("model_lines"))).items()} for t in tapes]
    stset = set(light["states"])
    S = {x for x in sys_.real_state_names if x not in targets}
    while True:
        drop = set()
        for mi, ci in enumerate(sys_.equil_conds):
            rest = {str(k): v for k, v in _rhs(sys_.models[ci]).items()}
            for i in chains[mi]:
                for x in S:
                    f = seg[i].get(x)
                    if (
                        f is None
                        or x not in rest
                        or ({str(y) for y in f.free_symbols} & stset) - S
                        or vanishes(f - rest[x]) is not True
                    ):
                        drop.add(x)
        if not drop:
            break
        S -= drop
    return S


def affine_lift(setup, field, chains):
    """`field` with components xi = G z + a on the states z, solved from the identities of the regimes, which must
    all be the same affine system in z, their observables and events; None where this does not apply or no solution
    exists."""
    states = [spy.Symbol(x) for x in setup["states"]]
    regs = sorted({setup["regime_of"][i] - 1 for ch in chains for i in ch})
    if not regs or not states or any(setup["regimes"][r] != setup["regimes"][regs[0]] for r in regs):
        return None
    rg = setup["regimes"][regs[0]]
    n = len(states)
    G = spy.Matrix(n, n, lambda i, j: spy.Symbol(f"_g{i}_{j}"))
    a = spy.Matrix(n, 1, lambda i, j: spy.Symbol(f"_a{i}"))
    xi = G * spy.Matrix(states) + a
    unknown = list(G) + list(a)
    lifted = dict(field, **{str(z): str(xi[i]) for i, z in enumerate(states)})
    ids = (
        [e for _, e in regime_identities(rg, lifted)]
        + [
            e
            for ch in chains
            for i in ch
            for ev in [_evs(setup["tapes"][i].get("ver_t0"))]
            if ev
            for _, e in event_identities(ev, lifted, lifted, setup["states"])
        ]
        + [e for j in setup["joins"] for _, e in event_identities(j["ev"], lifted, lifted, setup["states"])]
    )
    ids = [e for e in ids if e != 0]
    if not ids:
        return None
    sol = solve_linear_system(ids, unknown, states)
    if sol is None or len(sol) != 1 or not sol[0]:
        return None
    out = dict(field)
    zero = {u: 0 for u in unknown}
    for i, z in enumerate(states):
        comp = bounded_cancel(xi[i].xreplace({u: sol[0].get(u, u) for u in unknown}).xreplace(zero))
        if comp is None:
            return None
        if comp != 0:
            out[str(z)] = str(comp)
    return out


def _moved_proofs(an, light, dirs):
    """Mark as exact the directions whose lift preserves the resting states of a subsystem not affected by the
    events."""
    try:
        made = moved_setup(an, light)
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        made = f"{type(exc).__name__}"
    if isinstance(made, str):
        return _fail(dirs, f"resting subsystem as coordinates: {made}")
    setup, ctx = made
    for d in dirs:
        ex = {}
        for vec in representatives(d):
            try:
                field = moved_field(ctx, vec)
                ex = (
                    exact_direction(setup, field, an.field_chains, True)
                    if field is not None
                    else {"ok": None, "why": "no resting components keep the variety tangent"}
                )
                if ex["ok"] is not True and field is not None:
                    lifted = affine_lift(setup, field, an.field_chains)
                    if lifted is not None:
                        ex = exact_direction(setup, lifted, an.field_chains, True)
            except SYMPY_FAILS as exc:
                sympy_fail(exc)
                ex = {"ok": None, "why": f"{type(exc).__name__}"}
            if ex["ok"] is True:
                d["exact"], d["proof"], d["state_components"] = True, None, lift_of(d, vec, ex.get("states"))
                break
        else:
            _fail([d], f"resting subsystem as coordinates: {ex.get('why') or 'undecided'}")


def static_setup(an, light):
    """`light` with the states that rest in every segment at their resting values; None if none exist or they are not
    rational."""
    sys_, tapes = an.sys, light["tapes"]
    chains = an.field_chains
    S = _static_states(an, light)
    if not S:
        return None
    pivot = {x: v for x, v in _pivots(sys_).items() if str(x) in S}
    Ssym = [spy.Symbol(x) for x in sorted(S) if spy.Symbol(x) not in pivot]
    regimes, regime_of, new_tapes, joins = [], [], [], []
    for mi, ci in enumerate(sys_.equil_conds):
        rest = {k: v.xreplace(pivot) for k, v in _rhs(sys_.models[ci]).items()}
        sub, rem, left = _triangular([spy.numer(spy.together(rest[x])) for x in Ssym], Ssym)
        if rem or left:
            return None
        sub.update(pivot)
        for j, i in enumerate(chains[mi]):
            t = tapes[i]
            f = [f"{x} = {e.xreplace(sub)}" for x, e in _rhs(_lines(t.get("model_lines"))).items() if str(x) not in S]
            g = [
                f"{l.split('=', 1)[0].strip()} = {model_sympify(l.split('=', 1)[1]).xreplace(sub)}"
                for l in _lines(t.get("obs_lines"))
            ]
            regimes.append({"f": f, "g": g})
            regime_of.append(len(regimes))
            ic = [l for l in _lines(t.get("ver_ic")) if l.split("=", 1)[0].strip() not in S]
            new_tapes.append(dict(t, ver_ic=ic))
            if j:
                joins.append(
                    {"from": len(regimes) - 2, "to": len(regimes) - 1, "ev": _evs(t.get("ver_ev")), "chain": mi + 1}
                )
    order = [i for ch in chains for i in ch]
    by_tape = dict(zip(order, range(len(order))))
    return {
        "regimes": regimes,
        "gens": [[{}]] * len(regimes),
        "regime_of": [regime_of[by_tape[i]] if i in by_tape else 1 for i in range(len(tapes))],
        "joins": joins,
        "states": [x for x in light["states"] if x not in S],
        "tapes": [new_tapes[by_tape[i]] if i in by_tape else tapes[i] for i in range(len(tapes))],
    }


def _subs_events(evs, sub):
    out = []
    for e in evs:
        e = dict(e)
        for k in ("value", "time", "root"):
            if e.get(k) is not None and str(e[k]) not in ("NA", "Inf", "-Inf"):
                e[k] = str(model_sympify(str(e[k])).xreplace(sub))
        out.append(e)
    return out


def moved_setup(an, light):
    """(setup, context) with the resting states of a subsystem not affected by events as constant coordinates and the
    resting variety parametrized; or the reason why none exists."""
    sys_, tapes, chains = an.sys, light["tapes"], an.field_chains
    if len(sys_.equil_conds) != 1:
        return "more than one resting condition"
    S = _static_states(an, light)
    if not S:
        return "no resting subsystem that the events leave alone"
    pivot = {x: v for x, v in _pivots(sys_).items() if str(x) in S}
    Ssym = [spy.Symbol(x) for x in sorted(S) if spy.Symbol(x) not in pivot]
    ci = sys_.equil_conds[0]
    rest = {k: v.xreplace(pivot) for k, v in _rhs(sys_.models[ci]).items()}
    eqs = [rest[x] for x in Ssym]
    params = sorted(set().union(*[e.free_symbols for e in eqs]) - set(Ssym), key=str) if eqs else []
    par = rest_parametrization(eqs, Ssym, params)
    if par is None:
        return "the resting states of the subsystem have no rational parametrization"
    run = an.run
    if par["params"]:
        sol = sys_.solve_cond(an.sc["point0"], PRIMES[0], ci)
        bc = {
            y: spy.Integer(int(sol["ptc"][run.slot(str(y))]))
            for y in Ssym
            if sol is not None and run.slot(str(y)) is not None
        }
        # a curve sample rests at the seed of the curve: the parameters are those of the seed
        at = sol["ptc"] if sol is not None and sol.get("cont") else an.sc["point0"]
        bc.update(
            {spy.Symbol(n): spy.Integer(int(at[run.slot(n)])) for n in map(str, params) if run.slot(n) is not None}
        )
        A = [[_mod(spy.diff(n, q), bc, PRIMES[0]) for q in par["params"]] for n in par["eqs"]]
        if len(bc) < len(Ssym) + len(params) or not _full_rank(A):
            return "the parametrization does not reach the resting branch at the base point"
    sub = dict(par["sub"])
    sub.update(pivot)
    regimes, regime_of, new_tapes, joins = [], [], [], []
    for j, i in enumerate(chains[0]):
        t = tapes[i]
        f = [f"{x} = {e.xreplace(sub)}" for x, e in _rhs(_lines(t.get("model_lines"))).items() if str(x) not in S]
        g = [
            f"{l.split('=', 1)[0].strip()} = {model_sympify(l.split('=', 1)[1]).xreplace(sub)}"
            for l in _lines(t.get("obs_lines"))
        ]
        regimes.append({"f": f, "g": g})
        regime_of.append(len(regimes))
        ic = [l for l in _lines(t.get("ver_ic")) if l.split("=", 1)[0].strip() not in S]
        new_tapes.append(dict(t, ver_ic=ic, ver_t0=_subs_events(_evs(t.get("ver_t0")), sub)))
        if j:
            joins.append(
                {
                    "from": len(regimes) - 2,
                    "to": len(regimes) - 1,
                    "ev": _subs_events(_evs(t.get("ver_ev")), sub),
                    "chain": 1,
                }
            )
    order = list(chains[0])
    by_tape = dict(zip(order, range(len(order))))
    setup = {
        "regimes": regimes,
        "gens": [[{}]] * len(regimes),
        "regime_of": [regime_of[by_tape[i]] if i in by_tape else 1 for i in range(len(tapes))],
        "joins": joins,
        "states": [x for x in light["states"] if x not in S],
        "tapes": [new_tapes[by_tape[i]] if i in by_tape else tapes[i] for i in range(len(tapes))],
    }
    return setup, {"sub": sub, "par": par, "left": [x for x in Ssym if x not in sub]}


def moved_field(ctx, vec):
    """`vec` on the coordinates of the parametrized resting variety, with the components of the resting states that
    keep it tangent; None where the corresponding system has no solution."""
    sub, par, left = ctx["sub"], ctx["par"], ctx["left"]
    comp = {spy.Symbol(k): model_sympify(v) for k, v in vec.items()}
    solved = list(par["params"])
    field = {k: v.xreplace(sub) for k, v in comp.items() if k not in sub}
    if left:
        # the solved parameters p = h(x, q) move as v(p) = h_x xi + h_q v(q)
        h = [sub[p] for p in solved]
        rhs = spy.Matrix(
            [
                comp.get(p, spy.Integer(0)).xreplace(sub)
                - sum((spy.diff(hp, q) * field.get(q, spy.Integer(0)) for q in set(field) - set(left)), spy.Integer(0))
                for p, hp in zip(solved, h)
            ]
        )
        J = spy.Matrix([[spy.diff(hp, x) for x in left] for hp in h])
        if J.shape[0] != J.shape[1] or not regular(J):
            return None
        try:
            xi = solve_regular(J, rhs)
        except LimitError:
            return None
        comp = {x: bounded_cancel(xi[i]) for i, x in enumerate(left)}
        if None in comp.values():
            return None
        field.update(comp)
    return {str(k): str(v) for k, v in field.items() if v != 0}


def combined_work(an, light):
    """Work of the regime detections of the combined lift: per regime, the coordinates times the tape length."""
    tapes = an.multi["tapes"]
    keys = regime_keys(tapes)
    first = {k: i for i, k in reversed(list(enumerate(keys)))}
    moved = len(an.znames) - len(an.field_fixed(an.N))
    coords = len(light["states"]) + moved
    return int(sum(coords * max(1, len(tapes[i].get("op") or [])) for i in first.values()))


def chain_bound(an, result):
    """info["bound"] of the unproven closed directions from the degree of the kernel's rational system, or None."""
    from ...gfp import verify_prime
    from ..bound import _vector_degree, chain_degree, drawn, identity_degree, no_degree, rest_identity_degree

    dirs = [
        d
        for d in result.get("non_identifiable") or []
        if d.get("closed_form") and not d.get("exact") and d.get("vector")
    ]
    if not dirs:
        return None
    if an.run.nuis_cols:
        return {"applies": False, "why": "the jet chains of the unknown inputs are truncated"}
    run, tapes = an.run, an.multi["tapes"]
    chains = run.chain_groups if run.has_gaps else [[i] for i in range(len(tapes))]
    order = int(an.sc["nt_used"])
    vecs = [d.get("checked") or representatives(d)[0] for d in dirs]
    unchecked = sorted(
        {d.get("route") or "" for d in dirs if not (_checked_at_random(d.get("route")) or d.get("random_checked"))}
    )
    if unchecked:
        return {
            "applies": False,
            "why": f"a direction of the route {unchecked[0]} is not checked at random "
            "points modulo the verification prime",
        }
    rest = None
    if an.field_joint is not None:
        rest = _rest_degrees(an, verify_prime())
        if "why" in rest:
            return {"applies": False, "why": rest["why"]}
    degs = []
    for ch in chains:
        forms = _chain_forms(an, ch) if rest is not None else _jet_forms(tapes, ch)
        if isinstance(forms, str):
            return {"applies": False, "why": forms}
        fs, g, x0, events, times = forms
        for v in vecs:
            try:
                d = (
                    chain_degree(fs, g, x0, events, order, int(run.mtot), v, times)
                    if run.has_gaps
                    else identity_degree(fs[0], g, x0, order, v)
                )
                if d is not None and getattr(an, "transient", False):
                    # the linearized recast relations: entries of degree up to three
                    d = max(d, _vector_degree([model_sympify(str(c)) for c in v.values()]) + 3)
            except SYMPY_FAILS as exc:
                sympy_fail(exc)
                d = None
            if d is None:
                why = no_degree(list(fs[0].values()) + list(g.values()) + list(x0.values()) + list(v.values()))
                return {"applies": False, "why": why or "a term has no degree bound"}
            if rest is not None:
                # the identity times det(J_x), which vanishes where a check point has a singular Jacobian
                read = _rests_read(an, v, ch[0], rest)
                d = rest_identity_degree(d, 2 * rest[ch[0]]["jac"], [b for b, _ in read], [x for _, x in read])
            degs.append(d)
    q, d, k = verify_prime(), max(degs), drawn(2)
    # the two passing points are a pair of the k drawn
    return {
        "degree": d,
        "points": 2,
        "draws": k,
        "prime": int(q),
        "probability": float(min(1.0, len(vecs) * math.comb(k, 2) * min(1.0, d / q) ** 2)),
    }


def _lines_dict(lines):
    return {k.strip(): v.strip() for k, v in (l.split("=", 1) for l in _lines(lines))}


def _jet_forms(tapes, ch):
    """(fs, g, x0, events, times) of the chain `ch` from the jets of the tapes of the chain, or the reason why none
    exist."""
    if any(not tapes[i].get("jet_f") for i in ch):
        return "no rational form of the kernel"
    t = tapes[ch[0]]
    return (
        [_lines_dict(tapes[i]["jet_f"]) for i in ch],
        {f"_y{i}": e for i, e in enumerate(_lines(t.get("jet_g")))},
        _lines_dict(t.get("jet_ic")),
        [_evs(tapes[i].get("jet_ev")) for i in ch[1:]],
        [str(tapes[i].get("ver_time") or "") for i in ch],
    )


def _chain_forms(an, ch):
    """_jet_forms() of a chain that starts at rest: the start is the resting state itself as a coordinate, with the
    held pivots at their parameters, the inputs and the states at zero set to zero, and the events at the start
    applied."""
    sys, tapes = an.sys, an.multi["tapes"]
    ci = ch[0]
    if ci not in sys.equil_conds:
        return "a condition does not start at rest"
    zero = set(sys.held_of(ci))
    x0 = {x: sys.held_param_of[x] if x in sys.held_param_of else "0" if x in zero else x for x in sys.real_state_names}
    for e in _evs(tapes[ci].get("ver_t0")):
        x, v = str(e["var"]), str(e["value"])
        x0[x] = {"add": f"({x0.get(x, x)}) + ({v})", "replace": v, "multiply": f"({x0.get(x, x)})*({v})"}[
            e.get("method", "replace")
        ]
    t = tapes[ci]
    return (
        [_lines_dict(tapes[i].get("model_lines")) for i in ch],
        _lines_dict(t.get("obs_lines")),
        x0,
        [_evs(tapes[i].get("ver_ev")) for i in ch[1:]],
        [str(tapes[i].get("ver_time") or "") for i in ch],
    )


def _rest_degrees(an, q):
    """{condition: {"bezout", "jac", "extra"}} of every resting condition, or {"why"} where the bound at rest does
    not apply."""
    sys = an.sys
    if an.recast or getattr(sys, "exp_rel", None):
        return {"why": "a power or an exponential in the resting balances"}
    if q in sys.cont_primes:
        return {"why": "resting states continued along a line at the check points"}
    out = {}
    for ci in sys.equil_conds:
        r = sys.rest_degree(ci, an.sc["point0"])
        if "why" in r:
            return r
        if not sys.rest_jacobian_regular(ci, an.sc["point0"], q):
            return {
                "why": f"the resting Jacobian of condition {sys.equil_conds.index(ci) + 1} is singular at "
                "the points tried"
            }
        out[ci] = r
    return out


# routes whose closed forms pass the kernel check at points uniform modulo the verification prime
_RANDOM_ROUTES = ("fit", "read-off", "narrow", "jets", "homotopy fit")


def _checked_at_random(route):
    return bool(route) and str(route).startswith(_RANDOM_ROUTES)


def _rests_read(an, v, ci, rest):
    """(degree factor, extra degree) of the resting systems on which the identity of condition `ci` with the closed
    form `v` depends: that of the condition, those of the states x_c<k>, and the largest for a state denoted by the
    plain name."""
    sys = an.sys
    states = set(sys.real_state_names)
    toks = {t for x in v.values() for t in _IDENT.findall(str(x))}
    read = {ci}
    for t in toks:
        m = _COPY.fullmatch(t)
        if m and m.group(1) in states and 1 <= int(m.group(2)) <= sys.kc:
            read.add(sys.equil_conds[int(m.group(2)) - 1])
    out = [(rest[c]["bezout"], rest[c].get("extra", rest[c]["bezout"])) for c in sorted(read)]
    if toks & states:
        out.append((max(r["bezout"] for r in rest.values()), max(r.get("extra", r["bezout"]) for r in rest.values())))
    return out


def _vanishes(e):
    """Whether `e` is zero as a rational function; an undecided case counts as nonzero."""
    try:
        return vanishes(e) is True
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return False


def _on_face(e, zero):
    """`e` with the states of `zero` set to zero; `e` itself where the result is undefined, so that no symbol is
    lost."""
    z = e.xreplace(zero)
    return e if z.has(spy.nan, spy.zoo, spy.oo, -spy.oo) else z


def _event_exprs(evs, zero):
    """(var, value) of events and the time and root expressions, with the states of `zero` set to zero."""
    out = []
    for e in evs:
        for k in ("value", "time", "root"):
            v = e.get(k)
            if v is not None and str(v) not in ("NA", "Inf", "-Inf"):
                out.append((str(e.get("var")) if k == "value" else None, _on_face(model_sympify(str(v)), zero)))
    return out


def _rest_relevant(eqs, unknowns, wanted):
    """The symbols of the blocks of `eqs` that contain a state of `wanted`, and of every balance without unknowns."""
    unk = set(unknowns)
    parent = {x: x for x in unk}

    def root(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    held = [(e, e.free_symbols & unk) for e in eqs if e != 0]
    for _, xs in held:
        xs = list(xs)
        for y in xs[1:]:
            parent[root(y)] = root(xs[0])
    want = {root(x) for x in wanted if x in unk}
    out = set()
    for e, xs in held:
        if not xs or root(next(iter(xs))) in want:
            out |= e.free_symbols
    return out


def _face_absent(an):
    """The coordinates without effect on the outputs on the zero faces; empty where this is not decided."""
    sys_, tapes, chains = an.sys, an.multi["tapes"], an.field_chains
    if an.recast or an.run.nuis_cols or len(chains) != len(sys_.equil_conds):
        return set()
    pivot = _pivots(sys_)
    states = {spy.Symbol(x) for x in list(sys_.state_names) + list(sys_.real_state_names)}
    stated, present = set(), set()
    for mi, ci in enumerate(sys_.equil_conds):
        held = set(sys_.held_of(ci))
        segs = [{str(k): v for k, v in _rhs(_lines(tapes[i].get("model_lines"))).items()} for i in chains[mi]]
        evs = [_evs(tapes[i].get("ver_t0")) + _evs(tapes[i].get("ver_ev")) for i in chains[mi]]
        # an initial line sets a state like an event at the start
        for ev, i in zip(evs, chains[mi]):
            for l in _lines(tapes[i].get("ver_ic")):
                ev.append({"var": l.split("=", 1)[0].strip(), "value": l.split("=", 1)[1]})
        # the face: states at zero at rest whose right-hand sides and resets vanish on it in every segment
        Z = {x for x in held if all(x in f for f in segs)}
        while True:
            zero = {spy.Symbol(x): spy.Integer(0) for x in Z}
            drop = {x for f in segs for x in Z if not _vanishes(f[x].xreplace(zero))}
            drop |= {v for ev in evs for v, e in _event_exprs(ev, zero) if v in Z and not _vanishes(e)}
            if not drop:
                break
            Z -= drop
        zero = {spy.Symbol(x): spy.Integer(0) for x in Z}
        # the states the outputs read, closed under the right-hand sides and the values set on them
        reads, sets = set(), {}
        for j, i in enumerate(chains[mi]):
            t = tapes[i]
            for x, e in segs[j].items():
                stated |= e.free_symbols
                sets.setdefault(x, set()).update(_on_face(e, zero).free_symbols)
            for l in _lines(t.get("obs_lines")):
                e = model_sympify(l.split("=", 1)[1])
                stated |= e.free_symbols
                reads |= _on_face(e, zero).free_symbols
            if t.get("ver_time"):
                reads |= model_sympify(str(t["ver_time"])).free_symbols
            for ev in evs[j]:
                for k in ("time", "root"):
                    if ev.get(k) is not None and str(ev[k]) not in ("NA", "Inf", "-Inf"):
                        reads |= _on_face(model_sympify(str(ev[k])), zero).free_symbols
            for v, e in _event_exprs(evs[j], zero):
                stated |= e.free_symbols
                if v is not None:
                    sets.setdefault(v, set()).update(e.free_symbols)
        todo, M = [x for x in reads if x in states], set()
        present |= {x for x in reads if x not in states}
        while todo:
            x = todo.pop()
            if x in M:
                continue
            M.add(x)
            for y in sets.get(str(x), ()):
                if y in states:
                    todo.append(y)
                else:
                    present.add(y)
        # the resting values of the states read: their pivots and the blocks of the balances that hold them
        rest = [e for e in _rhs(sys_.models[ci]).values()]
        for e in rest:
            stated |= e.free_symbols
        at0 = {spy.Symbol(x): spy.Integer(0) for x in held}
        eqs = [_on_face(e, at0).xreplace(pivot) for e in rest]
        present |= {pivot[x] for x in M if x in pivot}
        unknowns = {spy.Symbol(x) for x in sys_.real_state_names if x not in held and spy.Symbol(x) not in pivot}
        # without an isolated resting state the state reached may depend on any coordinate
        if not sys_.rest_jacobian_regular(ci, an.sc["point0"], verify_prime()):
            return set()
        present |= _rest_relevant(eqs, unknowns, M) - unknowns
    free = {str(v) for v in pivot.values()}
    names = {str(x) for x in stated | set(pivot.values())} - {str(x) for x in present}
    names = {x for x in names if x in free or spy.Symbol(x) not in states}
    return {z for z in an.znames if z in names}


def _face_proofs(an, dirs):
    """Mark as exact the directions that change only coordinates without effect on the zero faces (_face_absent)."""
    try:
        absent = _face_absent(an)
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return
    for d in dirs:
        moved = [k for k, v in d["vector"].items() if str(v).strip() not in ("0", "")]
        if moved and set(moved) <= absent:
            d["exact"], d["proof"], d["state_components"] = True, None, None


def prove_exact(an, result):
    """Prove the closed directions over Q: lift, resting output, fixed resting subsystem, combined fields."""
    dirs = [
        d
        for d in result.get("non_identifiable") or []
        if d.get("closed_form") and not d.get("exact") and d.get("vector")
    ]
    if not dirs or state.get("inner"):
        return
    if state.env("NOFIELDS"):
        return _fail(dirs, "switched off (NOFIELDS)")
    joint = an.field_joint is not None
    _exact_scalings(an, dirs)
    if not joint and not an.run.nuis_cols:
        _tape_scalings_exact(an, [d for d in dirs if not d.get("exact")])
    dirs = [d for d in dirs if not d.get("exact")]
    if not dirs:
        return
    if joint:
        _condition_scalings_exact(an, dirs)
        _face_proofs(an, [d for d in dirs if not d.get("exact")])
        dirs = [d for d in dirs if not d.get("exact")]
        if not dirs:
            return
    # the states a chain starts with at zero at rest
    rz = [an.sys.zero_of(ch[0]) for ch in an.field_chains] if joint else None
    try:
        light = restricted_setup(
            field_setup(an.multi, an.field_chains, an.run.cores, fields=[{}]), an.field_chains, joint, rz
        )
    except ROUTE_FAILS as exc:
        swallow(exc, "exact proof")
        return _fail(dirs, f"field setup failed: {type(exc).__name__}")
    # L = log(b) of a recast holds no separate state; the field F(b)/b enters the identities
    light["recast"] = [r for r in an.recast or [] if not r.get("inverted")]
    eb = an.multi.get("exp_back") or {}
    light["exp_back"] = dict(zip(map(str, eb.get("names") or []), map(str, eb.get("values") or [])))
    for r in an.recast or []:
        for rg in light["regimes"]:
            F = dict(line.split("=", 1) for line in rg["f"])
            F = {k.strip(): v for k, v in F.items()}
            b, L = str(r["base"]), str(r["L"])
            if b in F and L not in F:
                rg["f"] = list(rg["f"]) + [f"{L} = ({F[b]})/{b}"]
    nuis = [an.znames[i] for i in an.run.nuis_cols]
    if nuis and not an.multi.get("nuisance_prolonged"):
        return _fail([d for d in dirs if not d.get("exact")], "no exact proof with these nuisance coordinates")
    if nuis:
        # the input itself starts the chain (log_<name> under a log recast); the component of the input is free as well
        starts = []
        for w in strs(an.multi.get("nuisance_kept")):
            starts += [x for x in light["states"] if x == w or re.fullmatch(f"log_{re.escape(w)}_*", x)]
        light["jets"] = nuis + starts
        light["jet_tops"] = list(an.multi.get("nuisance_tops") or [])
        light["params"] = [z for z in an.znames if z not in set(light["states"]) | set(an.atom_names)]
    if not joint and not nuis:
        set_proofs(light, an.field_chains, dirs, lambda d: _forms(an, d))
        dirs = [d for d in dirs if not d.get("exact")]
    light_proofs(
        light,
        an.field_chains,
        dirs,
        joint,
        not joint and not an.run.has_gaps and not nuis,
        lambda d: _forms(an, d),
        map_fn=lambda f, xs: process_map(f, xs, an.run.cores, on_error=lambda x: None),
    )
    dirs = [d for d in dirs if not d.get("exact")]
    if nuis:
        return _fail(dirs, "no combined lift with unknown inputs")
    if joint:
        for d in dirs:
            try:
                out = _rest_proof(an, d)
            except SYMPY_FAILS as exc:
                sympy_fail(exc)
                out = f"{type(exc).__name__}"
            if isinstance(out, str):
                _fail([d], f"resting output: {out}")
            elif out["ok"] is True:
                d["exact"], d["proof"] = True, None
            else:
                _fail([d], f"resting output: {out['why']}")
        left = [d for d in dirs if not d.get("exact")]
        try:
            st = static_setup(an, light) if left and not an.recast else None
        except SYMPY_FAILS as exc:
            sympy_fail(exc)
            st = None
        for d in left if st is not None else []:
            ex = {}
            for vec in representatives(d):
                ex = exact_direction(st, vec, an.field_chains, joint)
                if ex["ok"] is True:
                    d["exact"], d["proof"], d["state_components"] = True, None, lift_of(d, vec, ex.get("states"))
                    break
            else:
                _fail([d], f"lift with the resting subsystem fixed: {ex.get('why') or 'undecided'}")
        left = [d for d in left if not d.get("exact")]
        if left and not an.recast:
            _moved_proofs(an, light, left)
    dirs = [d for d in dirs if not d.get("exact")]
    if not dirs:
        return
    if an.recast:
        return _fail(dirs, "no combined lift in power-recast coordinates")
    setup = getattr(an, "field_setup_done", None)
    if setup is None and getattr(an, "N", None) is None:
        return _fail(dirs, "no combined lift on the continued path")
    if setup is None:
        if not an.ctrl.get("exact_proof", True):
            return _fail(dirs, "combined lift switched off (reconst_control(exact_proof=False))")
        if len(set(regime_keys(an.multi["tapes"]))) > EXACT_REGIMES:
            session.note("limits", f"combined lift: more than {EXACT_REGIMES} regimes")
            return _fail(dirs, f"no combined lift: more than {EXACT_REGIMES} regimes")
        work = combined_work(an, light)
        if an.run.timing:
            print(f"[stage] exact proof: work {work} of the regime detections")
        cap = an.ctrl.get("exact_work_cap", math.inf)
        if work > cap:
            session.note("limits", f"exact proof: work {work} above exact_work_cap={cap}; raise it")
            return _fail(dirs, f"no combined lift: work {work} above exact_work_cap={cap}")
        try:
            setup = field_setup(an.multi, an.field_chains, an.run.cores, fixed=an.field_fixed(an.N))
        except RouteError as exc:
            return _fail(dirs, f"no combined lift: {exc}")
        except ROUTE_FAILS as exc:
            swallow(exc, "exact proof")
            return _fail(dirs, f"no combined lift: {type(exc).__name__}")
    try:
        ext = extended_fields(setup, an.field_chains)
        setup = restricted_setup(setup, an.field_chains, joint, rz)
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return _fail(dirs, f"no combined lift: {type(exc).__name__}")
    init = [] if joint else initial_names(setup, an.field_chains)
    ren = {spy.Symbol(x): spy.Symbol(x + INIT) for x in init}
    for d in dirs:
        why = "no combination of the regime fields moves the parameters alike"
        for rep in representatives(d):
            try:
                vec = {(k + INIT if k in init else k): str(model_sympify(v).xreplace(ren)) for k, v in rep.items()}
            except SYMPY_FAILS as exc:
                sympy_fail(exc)
                continue
            field = combined_field(ext, vec, setup["states"])
            if field is None:
                continue
            ex = exact_direction(setup, field, an.field_chains, joint, init)
            if ex.get("ok") is not True:
                why = f"combined lift: {ex.get('why') or 'undecided'}"
                continue
            # state components in an initial value coordinate have no public name
            sc = ex.get("states")
            clean = not any(INIT in v for v in (sc or {}).values())
            sc = lift_of(d, rep, sc) if clean else sc
            if not d.get("exact") or clean:
                d["exact"], d["state_components"] = True, sc if clean else None
            if clean:
                break
        if not d.get("exact"):
            _fail([d], why)
