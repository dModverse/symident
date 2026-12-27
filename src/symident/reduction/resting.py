"""Sections of the rate constants of a model that is observed at rest only (docs, "Resting fluxes")."""

import numpy as np
import sympy as spy
from scipy.optimize import linprog

from ..errors import SYMPY_FAILS, sympy_fail
from ..rexpr import sym_sort
from ..sym.parse import model_sympify
from .scaling import certify_transversal, coords_of, integer_transversal
from .sign import DOMAIN, positive_set
from .solve import _q_names


def _monomials(e):
    """{exponents: coefficient} of `e` as a sum of rational multiples of monomials, None for another expression."""
    out = {}
    for t in spy.Add.make_args(spy.expand(e)):
        c, m = t.as_coeff_Mul()
        if c == 0:
            continue
        pw = m.as_powers_dict() if m != 1 else {}
        if not c.is_Rational or any(not b.is_Symbol or not x.is_Integer for b, x in pw.items()):
            return None
        key = tuple(sorted((str(b), int(x)) for b, x in pw.items()))
        out[key] = out.get(key, 0) + c
    return {k: c for k, c in out.items() if c != 0}


def _entries(x):
    """The dicts of `x`, a dict, a list of dicts or None."""
    return [] if x is None else [dict(x)] if isinstance(x, dict) else [dict(d) for d in x if d]


def _balances(model, moved):
    """(states, columns, constant): per moved parameter and for the terms without one the stoichiometric vector of
    each monomial of the resting balances; None where the model is not observed at rest only, or the balances are
    not linear in the moved parameters."""
    if not model.equilibrate or model.events or model.regimes or model.conditions:
        return None
    if model.inputs or model.unknown_inputs or model.known_inputs or model.reactions is None and not model.odes:
        return None
    trafo = _entries(model.trafo)
    if len(trafo) > 1:
        return None
    trafo = {k: str(v) for k, v in (trafo[0] if trafo else {}).items() if str(v).strip() != k}
    states, totals = list(model.odes), model.totals or {}
    fixed = {k: model_sympify(v) for k, v in trafo.items() if k not in totals}
    outside = (
        list(trafo.values()) + [v for d in _entries(model.observables) for v in d.values()] + list(totals.values())
    )
    names = {str(s) for v in outside for s in model_sympify(str(v)).free_symbols}
    if set(fixed) & (set(states) | moved) or names & moved:
        return None
    if any(model_sympify(v).is_nonpositive for k, v in trafo.items() if k in totals):
        return None
    sub = {spy.Symbol(k): v for k, v in fixed.items()}
    cols, const = {p: {} for p in moved}, {}
    for i, x in enumerate(states):
        terms = _monomials(model_sympify(str(model.odes[x])).xreplace(sub))
        if terms is None or any(n in ("t", "time") for m in terms for n, _ in m):
            return None
        for m, c in terms.items():
            own = [(n, e) for n, e in m if n in moved]
            if len(own) > 1 or (own and own[0][1] != 1):
                return None
            col = cols[own[0][0]] if own else const
            rest = tuple(t for t in m if t not in own)
            col.setdefault(rest, [0] * len(states))[i] = c
    return states, cols, const


def _laws(model, states):
    """The integer rows of the conserved totals over `states`, None where a total has another form."""
    rows = []
    for v in (model.totals or {}).values():
        t = _monomials(model_sympify(str(v)))
        if t is None or any(len(m) != 1 or m[0][1] != 1 or m[0][0] not in states or c < 0 for m, c in t.items()):
            return None
        row = [t.get(((x, 1),), 0) for x in states]
        if any(int(c) != c for c in row):
            return None
        rows.append([int(c) for c in row])
    return np.array(rows, dtype=np.int64).reshape(len(rows), len(states))


def _largest(N, b, j):
    """Nonnegative rationals l with N l = `b` exactly and the largest l_j, None where that is 0 or has no bound."""
    sol = _combination(N, b, [0] * N.shape[1], [-int(i == j) for i in range(N.shape[1])])
    return sol if sol is not None and sol[j] > 0 else None


def _combination(N, b, lower, cost=None):
    """Nonnegative rationals l >= `lower` with N l = `b` exactly and the smallest cost, by default the sum; None
    without one."""
    r = linprog(
        np.ones(N.shape[1]) if cost is None else cost,
        A_eq=np.array(N.tolist(), dtype=float),
        b_eq=np.array([float(x) for x in b]),
        bounds=[(v, None) for v in lower],
        method="highs",
    )
    if r.status != 0:
        return None
    sol = [spy.Rational(str(round(v, 9))).limit_denominator(1000) for v in r.x]
    ok = all(v >= 0 for v in sol) and N * spy.Matrix(sol) == spy.Matrix(b)
    return sol if ok else None


def _fluxes(cols, held, const):
    """{free parameter: [(coefficient, held parameter or None, monomial)]}: the flux of each free reaction as a
    nonnegative combination of the held fluxes that balances them; None where a flux cannot be positive."""
    free = [p for p in cols if p not in held]
    if not free or any(len(cols[p]) != 1 for p in free):
        return None
    N = spy.Matrix([next(iter(cols[p].values())) for p in free]).T
    given = [(h, m, v) for h in held for m, v in cols[h].items()] + [(None, m, v) for m, v in const.items()]
    if not given:
        return None
    sols = []
    for _, _, v in given:
        sol = _combination(N, [-c for c in v], [0] * len(free))
        if sol is None:
            return None
        sols.append([sol])
    for j in range(len(free)):
        if any(sol[j] for one in sols for sol in one):
            continue
        # a reaction that the smallest combinations leave without flux: a further solution with flux there
        for one, (_, _, v) in zip(sols, given):
            sol = _combination(N, [-c for c in v], [int(i == j) for i in range(len(free))])
            sol = sol or _largest(N, [-c for c in v], j)
            if sol is not None:
                one.append(sol)
                break
        else:
            return None
    # the mean of the solutions of one balance solves it
    return {
        p: [(l, h, m) for one, (h, m, _) in zip(sols, given) if (l := sum(sol[j] for sol in one) / len(one)) != 0]
        for j, p in enumerate(free)
    }


def _held_sets(cols, const):
    """The candidate sets of held parameters: those that occur in several monomials, extended by one further
    parameter where these are not sufficient."""
    base = [p for p in cols if len(cols[p]) > 1]
    return ([base] if base or const else []) + [[p] + base for p in cols if p not in base]


def resting_fluxes(model, syms, labels, fixed, coords):
    """A block for the directions that move the rate constants of a model observed at rest only, or None.

    At a resting state x the constants of one output form the convex set of all positive solutions of the balances,
    which are linear in them. The section selects the solution whose fluxes are fixed nonnegative combinations of the
    fluxes of the held constants, so every entry is a positive sum of monomials in the resting values."""
    if any(d.get("level") not in (None, "exact") for d in syms) or DOMAIN.get("bounds"):
        return None
    try:
        rhs = {str(s) for v in model.odes.values() for s in model_sympify(str(v)).free_symbols}
        moved = {c for d in syms for c in coords_of(d)} & rhs
        idx = [i for i, d in enumerate(syms) if set(coords_of(d)) & moved]
        pos = positive_set()
        if all(syms[i].get("type") == "scaling" for i in idx) or moved & (set(fixed) | set(model.odes)):
            return None
        if any(set(coords_of(syms[i])) - moved for i in idx) or (pos is not None and moved - set(pos)):
            return None
        got = _balances(model, moved)
        if got is None:
            return None
        states, cols, const = got
        cols = {p: cols[p] for p in sym_sort(list(cols))}
        C = _laws(model, states)
        if C is None or not all(cols.values()):
            return None
        for held in _held_sets(cols, const):
            flux = _fluxes(cols, held, const)
            b = None if flux is None else _block(states, cols, const, held, flux, C, len(moved) - len(idx), coords)
            if b is not None:
                b.update(labels=[labels[i] for i in idx], support=sym_sort(list(moved)))
                return b
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
    return None


def _block(states, cols, const, held, flux, C, n_new, coords):
    """The block of the section with the given fluxes, None where the resting values are not coordinates of the
    orbits, which requires that the kernel of the monomials of the section is the span of the conservation laws."""
    # without a term free of the constants a common factor leaves the balances, so one constant is 1
    pinned = [] if const else held[-1:]
    kept = [h for h in held if h not in pinned]
    rows, entries = [], {}
    for p, terms in flux.items():
        own = dict(next(iter(cols[p])))
        entries[p] = []
        for l, h, m in terms:
            ex = dict(m)
            for n, e in own.items():
                ex[n] = ex.get(n, 0) - e
            rows.append([ex.get(x, 0) for x in states])
            entries[p].append((l, h, ex))
    E = spy.Matrix(rows)
    n_x = len(states) - C.shape[0]
    if E.rank() != n_x or n_x + len(kept) != n_new:
        return None
    ref, M = [], None
    if C.shape[0]:
        if any(x != 0 for x in E * spy.Matrix(C.T.tolist())) or spy.Matrix(C.tolist()).rank() < C.shape[0]:
            return None
        ref = integer_transversal(C, states, states)
        M = certify_transversal(C, states, ref) if ref else None
        if M is None:
            return None
    others = [x for x in states if x not in ref]
    names = dict(zip(others, _q_names(len(others), coords, 0)))
    to = {spy.Symbol(x): spy.Symbol(names[x]) if x in names else spy.Integer(1) for x in states}
    to.update({spy.Symbol(h): spy.Integer(1) for h in pinned})

    def text(e):
        return str(e).replace("**", "^")

    def mono(ex):
        return spy.Mul(*[spy.Symbol(n) ** e for n, e in ex.items()])

    meaning = {
        names[x]: text(mono({x: 1, **{t: -int(M[i, states.index(x)]) for i, t in enumerate(ref)}})) for x in others
    }
    pins = {h: "1" for h in pinned}
    section = [f"{h} = 1" for h in pinned]
    for p, terms in entries.items():
        val = sum(l * (spy.Symbol(h) if h else 1) * mono(ex) for l, h, ex in terms)
        pins[p] = text(val.xreplace(to))
        own = mono(dict(next(iter(cols[p]))))
        section.append(f"{text(spy.Symbol(p) * own)} = {text(spy.expand(val * own))}")
    linear = all(sum(e for n, e in m if n in states) <= 1 for c in [*cols.values(), const] for m in c)
    return {
        "type": "curved",
        "stage": "resting fluxes",
        "status": "reduced",
        "target": n_new,
        "count": "exact",
        "invariants": list(meaning.values()) + kept,
        "certificates": [
            "resting fluxes: the balances are linear in the moved parameters, so those with one resting state form a "
            "convex set, and the output depends on them through the resting state only",
            "the convex set is one orbit: the number of its dimensions is the number of directions of the block",
            "section met once: every flux is a positive combination of the held fluxes that solves the balances",
            "the monomials of the section and the conserved totals give the resting state, positive for all positive "
            "values of the new parameters",
        ],
        "reason": None,
        "module_combos": None,
        "transversal": list(pins),
        "section": section,
        "pins": pins,
        "new_parameters": meaning,
        "solved_domain": {q: "positive" for q in meaning},
        "resting_values": True,
        "face": False,
        "injective": linear,
        "reach": linear,
        "section_monotone": False,
        "coverage": "total",
        "unproven_entries": [],
        "sign_conditions": [],
        "gauge_note": f"{section[0]} and the balanced fluxes meet every orbit once",
    }
