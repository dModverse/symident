"""Resting states over GF(p) from the balances solved for turnover rates at given resting values."""

import contextlib
import contextvars
import copy
import functools
import sys

import sympy as spy

from .. import session
from ..gfp import PRIMES
from .exact import bounded_cancel, nonzero_mod_p, vanishes
from .linalg import _rank_mod
from .modp import _eval_terms, _poly_terms, _solve_mod
from .parse import _as_list
from .steady import _ss_compile

_excluded = contextvars.ContextVar("excluded_rates", default=())


@contextlib.contextmanager
def excluding_rates(names):
    """Context manager that excludes the rates in `names` from the rates solved for."""
    token = _excluded.set(tuple(names))
    try:
        yield
    finally:
        _excluded.reset(token)


def _is_monomial(t):
    """Whether `t` is a rational number times powers of symbols with positive integer exponents."""
    return all(
        a.is_Rational or a.is_Symbol or (a.is_Pow and a.base.is_Symbol and a.exp.is_Integer and a.exp > 0)
        for a in spy.Mul.make_args(t)
    )


def _degree(e, x):
    """The degree of the polynomial `e` in `x`, for a sum of monomials the largest exponent."""
    if all(map(_is_monomial, spy.Add.make_args(e))):
        return max(int(t.as_coeff_exponent(x)[1]) for t in spy.Add.make_args(e))
    return spy.Poly(e, x).degree()


class _In:
    """The coefficients of a balance `f` as a polynomial in the rate `r`, as those of spy.Poly(f, r): only the terms
    that hold `r` are brought over a common denominator. Raises a PolynomialError if `f` is no polynomial in `r`."""

    def __init__(self, f, r):
        terms = spy.Add.make_args(f)
        self.rest = spy.Add(*[t for t in terms if r not in t.free_symbols])
        held = [t for t in terms if r in t.free_symbols]
        self.slope = None
        if held and all(r in spy.Mul.make_args(t) and _is_monomial(t) for t in held):
            self.slope = spy.Add(*[t / r for t in held])
            return
        held = spy.Add(*held)
        own = [a for a in spy.Mul.make_args(held) if r in a.free_symbols]
        self.factor = spy.Mul(*[a for a in spy.Mul.make_args(held) if r not in a.free_symbols])
        inner = own[0] if len(own) == 1 and own[0].is_Add and self.factor != 1 else None
        self.P = spy.Poly(spy.Mul(*own), r) if inner is None else _In(inner, r)

    def degree(self):
        return self.P.degree() if self.slope is None else 1

    def nth(self, k):
        if self.slope is not None:
            return self.rest if k == 0 else self.slope
        c = self.P.nth(k)
        if self.factor != 1:
            c = self.factor * c
            c = c if k == 0 else bounded_cancel(c) or c
        return c + self.rest if k == 0 else c


@functools.lru_cache(maxsize=4096)
def _in(f, r):
    return _In(f, r)


def _divides(pv):
    """Whether the rate of `pv` divides the balance, in which case the solution for the rate is zero at every draw."""
    c = pv.nth(0)
    return c == 0 or (not nonzero_mod_p(c) and vanishes(c) is True)


def _forward_rate_pick(rhs_by_name, solve_states, param_names, forcings, keep_free=None):
    """One rate per solve state that enters the balance of that state linearly, excluding `keep_free`; None if no
    matching exists."""
    keep_free = set(keep_free or [])
    # never solve for a recast coordinate: it multiplies a turnover rate, which would make
    # f bilinear in the rates
    paramset = {
        spy.Symbol(pn)
        for pn in param_names
        if pn not in keep_free and not pn.startswith("_E_") and not pn.startswith("_L_")
    }
    forc = {spy.Symbol(nm) for nm in forcings}
    cand, appear = {}, {}
    for s in solve_states:
        f = spy.sympify(rhs_by_name[s])
        s_sym = spy.Symbol(s)
        lst = []
        for r in sorted(f.free_symbols & paramset, key=str):
            if r in forc:
                continue
            try:
                pv = _in(f, r)
            except spy.PolynomialError:
                continue
            if pv.degree() != 1 or r in pv.nth(1).free_symbols or _divides(pv):
                continue
            coef = pv.nth(1)
            turnover = s_sym in coef.free_symbols
            neg = turnover and coef.could_extract_minus_sign()
            # the lowest power of the state first: the rate of the highest power divides by it
            dx = _degree(coef, s_sym) if turnover and coef.is_polynomial(s_sym) else 0
            lst.append(((0 if neg else 1 if turnover else 2, dx), str(r)))
            appear[str(r)] = appear.get(str(r), 0) + 1
        cand[s] = lst
    order = sorted(solve_states, key=lambda s: len(cand[s]))
    used, assign = set(), {}
    for s in order:
        opts = sorted((sc, appear.get(r, 99), r) for sc, r in cand[s] if r not in used)
        if not opts:
            return _rate_matching(cand, appear, order)
        assign[s] = opts[0][2]
        used.add(opts[0][2])
    return [assign[s] for s in solve_states]


def _rate_matching(cand, appear, order):
    """A complete matching of states to candidate rates by augmenting paths, or None if there is none."""
    prefs = {s: [r for _, _, r in sorted((sc, appear.get(r, 99), r) for sc, r in cand[s])] for s in order}
    owner = {}

    def augment(s, seen):
        for r in prefs[s]:
            if r in seen:
                continue
            seen.add(r)
            if r not in owner or augment(owner[r], seen):
                owner[r] = s
                return True
        return False

    sys.setrecursionlimit(max(sys.getrecursionlimit(), 10 * len(order) + 100))
    for s in order:
        if not augment(s, set()):
            return None
    by_state = {s: r for r, s in owner.items()}
    return [by_state[s] for s in cand]


def _forward_plan(rhs_by_name, solve_states, param_names, forcings, keep_free=None):
    """(state_solve, solve_rates) for balances that share rates, the balances solved for states in dependency order;
    or None."""
    pre = []
    for _ in range(len(solve_states)):
        r = _forward_plan_once(rhs_by_name, solve_states, param_names, forcings, keep_free, pre)
        if r is None or r[0] != "dependent":
            return r
        new = [u for u in r[1] if u not in pre]
        if not new:
            return None
        pre = pre + new[:1]
    return None


def _forward_plan_once(rhs_by_name, solve_states, param_names, forcings, keep_free=None, pre_bs=()):
    keep_free = set(keep_free or [])
    paramset = {
        spy.Symbol(pn)
        for pn in param_names
        if pn not in keep_free and not pn.startswith("_E_") and not pn.startswith("_L_")
    }
    forc = {spy.Symbol(nm) for nm in forcings}
    polys = {s: spy.sympify(rhs_by_name[s]) for s in solve_states}
    params = {s: polys[s].free_symbols & paramset for s in solve_states}
    cand = {}
    for s in solve_states:
        lst = []
        for r in sorted(params[s] - forc, key=str):
            try:
                pv = _in(polys[s], r)
            except spy.PolynomialError:
                continue
            if pv.degree() == 1 and r not in pv.nth(1).free_symbols and not _divides(pv):
                lst.append(str(r))
        cand[s] = lst
    state_set = set(solve_states)
    # a parameter of higher degree in any balance cannot be solved for linearly
    nonlin = set()
    for s_ in solve_states:
        for r in params[s_]:
            try:
                if _in(polys[s_], r).degree() > 1:
                    nonlin.add(str(r))
            except spy.PolynomialError:
                nonlin.add(str(r))
    cand = {s_: [r for r in cand[s_] if r not in nonlin] for s_ in solve_states}
    # parameters sharing a monomial; no two of them are solve rates
    pnames = {str(r) for r in paramset}
    partners = {}
    for s in solve_states:
        for mono in spy.Add.make_args(spy.expand(polys[s])):
            ps = [str(x) for x in mono.free_symbols if str(x) in pnames]
            for a in ps:
                partners.setdefault(a, set()).update(x for x in ps if x != a)
    banned = set()
    bs = list(pre_bs)  # balances solved for their own state
    for u in bs:
        try:
            pu = spy.Poly(polys[u], spy.Symbol(u))
        except spy.PolynomialError:
            return None
        if pu.degree() != 1 or spy.Symbol(u) in pu.nth(1).free_symbols:
            return None
    while True:
        forbidden = {str(r) for u in bs for r in params[u]} | banned
        rest = [s for s in solve_states if s not in bs]
        match = {}  # rate -> balance, by augmenting paths

        def augment(s, seen):
            for r in cand[s]:
                if r in forbidden or r in seen:
                    continue
                seen.add(r)
                if r not in match or augment(match[r], seen):
                    match[r] = s
                    return True
            return False

        for s in sorted(rest, key=lambda s: len(cand[s])):
            augment(s, set())
        # ban the solve rate with the most partners among the chosen, then rematch
        chosen = set(match)
        clash = sorted(
            (r for r in chosen if partners.get(r, set()) & chosen), key=lambda r: (-len(partners.get(r, ())), r)
        )
        if clash:
            banned.add(clash[0])
            continue
        matched = set(match.values())
        unmatched = [s for s in rest if s not in matched]
        if not unmatched:
            break
        for u in unmatched:
            try:
                pu = spy.Poly(polys[u], spy.Symbol(u))
            except spy.PolynomialError:
                return None
            if pu.degree() != 1 or spy.Symbol(u) in pu.nth(1).free_symbols:
                return None
        bs.extend(unmatched)
    # dependency order: a state-solved balance reads the other states it contains
    deps = {u: {str(x) for x in polys[u].free_symbols if str(x) in state_set} & set(bs) - {u} for u in bs}
    order = []
    while len(order) < len(bs):
        ready = [u for u in bs if u not in order and deps[u] <= set(order)]
        if not ready:
            return None
        order.extend(sorted(ready))
    # rates as a column basis of the coefficient matrix at a random point, turnover
    # rates first, so the rate system is nonsingular
    rest = [s for s in solve_states if s not in bs]
    forbidden = {str(r) for u in bs for r in params[u]}
    Q = 2147483629
    rng = session.current().rng("restforward.basis", len(rest))
    syms = set().union(*(polys[s].free_symbols for s in rest)) if rest else set()
    pt = {x: rng.randrange(2, Q - 1) for x in sorted(syms, key=str)}

    def score(r):
        best = 2
        for s in rest:
            if r not in cand[s]:
                continue
            coef = _in(polys[s], spy.Symbol(r)).nth(1)
            if spy.Symbol(s) in coef.free_symbols:
                best = min(best, 0 if coef.could_extract_minus_sign() else 1)
        return best

    cols = sorted(
        {r for s in rest for r in cand[s]} - forbidden, key=lambda r: (score(r), sum(r in cand[s] for s in rest), r)
    )
    col_vec = {}

    def vec_of(r):
        if r not in col_vec:
            col_vec[r] = [
                int(_in(polys[s], spy.Symbol(r)).nth(1).xreplace(pt)) % Q if r in cand[s] else 0 for s in rest
            ]
        return col_vec[r]

    def pick_basis(col_order):
        basis, chosen = [], []  # echelon rows (pivot, vector) mod Q
        for r in col_order:
            if partners.get(r, set()) & set(chosen):
                continue
            v = list(vec_of(r))
            for piv, b in basis:
                if v[piv]:
                    fct = v[piv]
                    v = [(x - fct * y) % Q for x, y in zip(v, b)]
            piv = next((i for i, x in enumerate(v) if x), None)
            if piv is None:
                continue
            inv = pow(v[piv], Q - 2, Q)
            basis.append((piv, [x * inv % Q for x in v]))
            chosen.append(r)
            if len(chosen) == len(rest):
                break
        return chosen

    chosen = pick_basis(cols)
    # the partner rule can block the greedy order: shuffles within each preference class
    key_of = {r: score(r) for r in cols}
    for att in range(40):
        if len(chosen) == len(rest):
            break
        rs = session.current().rng("restforward.shuffle", att)
        shuffled = sorted(cols, key=lambda r: (key_of[r], rs.random()))
        cand2 = pick_basis(shuffled)
        if len(cand2) > len(chosen):
            chosen = cand2
    if len(chosen) < len(rest):
        # the balances whose coefficient rows depend on the earlier ones
        rows, dep = [], []
        for s in rest:
            v = [int(_in(polys[s], spy.Symbol(r)).nth(1).xreplace(pt)) % Q if r in cand[s] else 0 for r in cols]
            for piv, b in rows:
                if v[piv]:
                    fct = v[piv]
                    v = [(x - fct * y) % Q for x, y in zip(v, b)]
            piv = next((i for i, x in enumerate(v) if x), None)
            if piv is None:
                dep.append(s)
                continue
            inv = pow(v[piv], Q - 2, Q)
            rows.append((piv, [x * inv % Q for x in v]))
        return ("dependent", dep)
    return order, chosen


def _stuck_rates(model, state_names, param_names, svd, pvd, forcings, solve_rates, state_solve, held):
    """The rates of `solve_rates` with dependent Jacobian rows in the free resting values; empty at full rank."""
    Q = 2305843009213693951
    rng = session.current().rng("restforward.dominant", tuple(model), tuple(solve_rates), tuple(state_solve))
    sv = {k: v and rng.randrange(2, Q - 1) for k, v in svd.items()}
    pv = {k: v and rng.randrange(2, Q - 1) for k, v in pvd.items()}
    r = solve_forward_modular(
        model,
        state_names,
        param_names,
        sv,
        pv,
        Q,
        forcings=sorted(forcings),
        solve_rates=list(solve_rates),
        state_solve=list(state_solve),
        held=sorted(held),
    )
    if not r.get("ok"):
        return set(solve_rates)
    cols = r["df_state_cols"]
    free = [j for j, x in enumerate(cols) if x not in set(state_solve)]
    M = [
        [row[cols.index(u)] for u in state_solve] + [r["df_jt"][q][i] for q in solve_rates]
        for i, row in enumerate(r["df_jx"])
    ]
    N = [[(-row[j]) % Q for j in free] for row in r["df_jx"]]
    X = _solve_mod(M, N, Q)
    if X is None:
        return set(solve_rates)
    basis, stuck = [], set()
    for q, v in zip(solve_rates, X[len(state_solve) :]):
        v = [x % Q for x in v]
        for piv, b in basis:
            if v[piv]:
                f = v[piv]
                v = [(x - f * y) % Q for x, y in zip(v, b)]
        piv = next((i for i, x in enumerate(v) if x), None)
        if piv is None:
            stuck.add(q)
            continue
        inv = pow(v[piv], Q - 2, Q)
        basis.append((piv, [x * inv % Q for x in v]))
    return stuck


_forward_cache: dict = {}
# the plans depend on the balances only: every draw of one resting system shares them
_plan_cache: dict = {}


def _memo(key, make):
    if key not in _plan_cache:
        if len(_plan_cache) >= 256:
            _plan_cache.clear()
        _plan_cache[key] = make()
    return copy.deepcopy(_plan_cache[key])


def _forward_compile(model, state_names, param_names, forcings, solve_rates, state_solve=(), held=()):
    """Prime-independent compilation of the forward solve, cached, or {'bad': reason} if not linear in the rates."""
    state_solve = tuple(state_solve)
    held = set(held)
    key = (
        tuple(model),
        tuple(state_names),
        tuple(param_names),
        tuple(sorted(forcings)),
        tuple(solve_rates),
        state_solve,
        tuple(sorted(held)),
    )
    c = _forward_cache.get(key)
    if c is not None:
        return c
    (param_syms, solve_states, polys, _, _, gens0, jx_terms, jt_terms, _, _, _, _) = _ss_compile(
        model, state_names, param_names, forcings, linear=False
    )
    solve_set = set(solve_rates)
    r_syms = [spy.Symbol(r) for r in solve_rates]
    rgens = [th for th in param_syms if str(th) not in solve_set] + list(solve_states)
    rgenset = set(rgens)
    idx_of = {str(st): i for i, st in enumerate(solve_states)}
    state_t = []
    for u in state_solve:
        pu = spy.Poly(spy.sympify(polys[idx_of[u]]), spy.Symbol(u))
        c1, c0 = pu.nth(1).as_expr(), pu.nth(0).as_expr()
        if (c1.free_symbols | c0.free_symbols) - rgenset:
            return {"bad": "state-solved balance %s holds a solve rate" % u}
        state_t.append((u, _poly_terms(c1, rgens), _poly_terms(c0, rgens)))
    rate_rows = [i for i in range(len(solve_states)) if str(solve_states[i]) not in set(state_solve) | held]
    coef_t, const_t = [], []
    for i in rate_rows:
        fexp = spy.sympify(polys[i])
        row = []
        for r in r_syms:
            dexp = spy.diff(fexp, r)
            if dexp.free_symbols - rgenset:
                return {"bad": "not linear in the chosen rates at %s" % str(solve_states[i])}
            row.append(_poly_terms(dexp, rgens))
        cexp = fexp.subs({r: spy.Integer(0) for r in r_syms})
        if cexp.free_symbols - rgenset:
            return {"bad": "unsubstituted symbol in balance %s" % str(solve_states[i])}
        coef_t.append(row)
        const_t.append(_poly_terms(cexp, rgens))
    c = {
        "param_names": [str(s) for s in param_syms],
        "solve_states": [str(s) for s in solve_states],
        "rgens": [str(g) for g in rgens],
        "coef_t": coef_t,
        "const_t": const_t,
        "state_t": state_t,
        "jx_terms": jx_terms,
        "jt_terms": jt_terms,
        "gens": [str(g) for g in gens0],
    }
    _forward_cache[key] = c
    return c


# first entry of `state_solve` on the route that solves rates and states jointly
JOINT = "*joint"
# nodes of the integer program that picks the joint unknowns
_JOINT_PLAN_NODES = 100000
# the prime of the joint plan and of the repair, within the primes msolve -P takes
_JOINT_Q = PRIMES[0]


def _independent_columns(polys, rows, cols):
    """The columns of `cols`, in order, that raise the rank of the Jacobian of the balances `rows` at a random point."""
    Q = _JOINT_Q
    rng = session.current().rng("restforward.joint", len(cols))
    syms = sorted(set().union(*(polys[k].free_symbols for k in rows)), key=str)
    pt = {x: rng.randrange(2, Q - 1) for x in syms}
    basis, keep = [], []  # echelon rows (pivot, vector) mod Q over the balances
    for x in cols:
        w = spy.Symbol(x)
        v = [int(spy.diff(polys[k], w).xreplace(pt)) % Q if w in polys[k].free_symbols else 0 for k in rows]
        for piv, bv in basis:
            if v[piv]:
                f = v[piv]
                v = [(a - f * c) % Q for a, c in zip(v, bv)]
        piv = next((i for i, a in enumerate(v) if a), None)
        if piv is None:
            continue
        inv = pow(v[piv], Q - 2, Q)
        basis.append((piv, [a * inv % Q for a in v]))
        keep.append(x)
        if len(keep) == len(rows):
            break
    return keep


def _joint_plan(polys, solve_states, param_names, forcings, keep_free, held):
    """(rates, states) of the joint route with independent Jacobian columns of full rank, or None."""
    rows = [k for k, x in enumerate(solve_states) if x not in set(held or ())]
    plan = _joint_plan_once(polys, solve_states, param_names, forcings, keep_free, held)
    if plan is None:
        return None
    square = {
        str(b)
        for k in rows
        for mono in spy.Add.make_args(spy.expand(polys[k]))
        for b, e in mono.as_powers_dict().items()
        if e != 1
    }
    rest = sorted(
        (x for x in solve_states if x not in set(held or ()) | set(forcings) | set(plan[1])), key=lambda x: x in square
    )
    keep = _independent_columns(polys, rows, plan[0] + plan[1] + rest)
    if len(keep) != len(rows):
        return None
    return [x for x in keep if x in set(plan[0])], [x for x in keep if x not in set(plan[0])]


def _joint_plan_once(polys, solve_states, param_names, forcings, keep_free, held):
    """(rates, states) of the joint route from an integer program, or None."""
    # no monomial of the balances holds two unknowns, except two states, and no rate shares a monomial with a state;
    # a matching of the balances to the unknowns covers every balance, with the fewest states that co-occur
    import numpy as np
    from scipy.optimize import Bounds, LinearConstraint, milp
    from scipy.sparse import lil_matrix

    keep_free, held = set(keep_free or ()), set(held or ())
    rows = [k for k, x in enumerate(solve_states) if x not in held]
    states = [x for x in solve_states if x not in held and x not in forcings]
    pars = [r for r in param_names if r not in keep_free and r not in forcings and not r.startswith(("_E_", "_L_"))]
    cand = states + pars
    ci = {x: k for k, x in enumerate(cand)}
    nc = len(cand)
    pairs, inc, square = set(), set(), set()
    for k in rows:
        for mono in spy.Add.make_args(spy.expand(polys[k])):
            pw = {str(b): e for b, e in mono.as_powers_dict().items() if str(b) in ci}
            square |= {x for x, e in pw.items() if e != 1}
            inc |= {(k, ci[x]) for x in pw}
            xs = sorted(ci[x] for x in pw)
            pairs |= {(a, b) for i, a in enumerate(xs) for b in xs[i + 1 :]}
    inc = sorted(inc)
    # columns: u (linear unknowns) per candidate, v (other unknowns) per state, m per incidence
    nv_ = len(states)
    n = 2 * nc + len(inc)
    A = lil_matrix((nc + 3 * len(pairs) + len(inc) + len(rows) + nc, n))
    lo, hi, r = [], [], 0

    def row(cols, a, b):
        nonlocal r
        for c, w in cols:
            A[r, c] = w
        lo.append(a)
        hi.append(b)
        r += 1

    for k in range(nc):
        row([(k, 1), (nc + k, 1)], 0, 1)
    for a, b in pairs:
        row([(a, 1), (b, 1)], 0, 1)
        # a rate never co-occurs with a v state; two v states may
        if b < nv_:
            row([(a, 1), (nc + b, 1)], 0, 1)
        if a < nv_:
            row([(b, 1), (nc + a, 1)], 0, 1)
    for j, (_k, c) in enumerate(inc):
        row([(2 * nc + j, 1), (c, -1), (nc + c, -1)], -2, 0)
    by_row, by_col = {}, {}
    for j, (k, c) in enumerate(inc):
        by_row.setdefault(k, []).append(2 * nc + j)
        by_col.setdefault(c, []).append(2 * nc + j)
    for k in rows:
        row([(j, 1) for j in by_row.get(k, [])], 1, 1)
    for c in range(nc):
        row([(j, 1) for j in by_col.get(c, [])] + [(c, -1), (nc + c, -1)], 0, 0)
    ub = np.ones(n)
    for x in square:
        ub[ci[x]] = 0
    ub[nc + nv_ : 2 * nc] = 0
    # a state squared among the unknowns costs more than every other state together
    cost = np.zeros(n)
    cost[nc : nc + nv_] = [1 + nv_ * (x in square) for x in states]
    res = milp(
        cost,
        constraints=LinearConstraint(A[:r].tocsr(), lo, hi),
        integrality=np.ones(n),
        bounds=Bounds(np.zeros(n), ub),
        options={"node_limit": _JOINT_PLAN_NODES},
    )
    if res.x is None:
        return None
    take = [x for k, x in enumerate(cand) if res.x[k] > 0.5 or res.x[nc + k] > 0.5]
    return [x for x in take if x in set(pars)], [x for x in take if x in set(states)]


def _joint_compile(model, state_names, param_names, forcings, rates, jstates, held, cache=True):
    """Compilation of the joint route, cached unless `cache` is False: per balance the coefficients in the unknowns."""
    key = (
        "joint",
        tuple(model),
        tuple(state_names),
        tuple(param_names),
        tuple(sorted(forcings)),
        tuple(rates),
        tuple(jstates),
        tuple(sorted(held)),
    )
    c = _forward_cache.get(key)
    if c is not None:
        return c
    (param_syms, solve_states, polys, _, _, gens0, jx_terms, jt_terms, _, _, _, _) = _ss_compile(
        model, state_names, param_names, forcings, linear=False
    )
    W = [spy.Symbol(x) for x in list(rates) + list(jstates)]
    others = [g for g in gens0 if g not in set(W)]
    rows = []
    for k, st in enumerate(solve_states):
        if str(st) in held:
            continue
        P = spy.Poly(polys[k], *W)
        rows.append([(m, _poly_terms(cf, others)) for m, cf in P.terms()])
    c = {
        "W": W,
        "others": [str(g) for g in others],
        "rows": rows,
        "param_names": [str(s) for s in param_syms],
        "solve_states": [str(s) for s in solve_states],
        "jx_terms": jx_terms,
        "jt_terms": jt_terms,
        "gens": [str(g) for g in gens0],
    }
    if cache:
        _forward_cache[key] = c
    return c


def _joint_dps(c, vals, p):
    """The balances of the joint route over GF(p) as polynomials in the unknowns, at the values `vals` of the others."""
    ov = [vals.get(nm, 0) for nm in c["others"]]
    dps = []
    for terms in c["rows"]:
        d = {}
        for m, t in terms:
            v = _eval_terms(t, ov, p) % p
            if v:
                d[tuple(m)] = v
        dps.append(d)
    return dps


def _fix(dps, vals, p):
    """The polynomials `dps` with the values `vals` ({index: value}) substituted for the variables."""
    out = []
    for d in dps:
        e = {}
        for m, c in d.items():
            for i, v in vals.items():
                if m[i]:
                    c = c * pow(v, m[i], p) % p
            if c:
                m2 = tuple(0 if i in vals else x for i, x in enumerate(m))
                e[m2] = (e.get(m2, 0) + c) % p
        out.append({m: c for m, c in e.items() if c})
    return out


def _residual(dps, nv, p):
    """The polynomials that remain after the linear pass, and the variables they contain; None if the cap of the pass is
    exceeded."""
    from .steady import _linear_pass

    passed = _linear_pass(dps, ["v%d" % i for i in range(nv)], p)
    if passed is None:
        return None
    left = [d for d in passed[0] if d]
    return left, sorted({i for d in left for m in d for i, e in enumerate(m) if e})


def _empty(dps, nv, p, quick=True):
    """Whether `dps` have no zero with every variable nonzero over the closure of GF(p): True, False or None."""
    res = _residual(dps, nv, p)
    return None if res is None else _empty_left(res[0], p, quick)


def _empty_left(left, p, quick=True):
    """_empty() for the polynomials that remain after the linear pass."""
    from .msolve import _interior_empty

    vi = sorted({i for d in left for m in d for i, e in enumerate(m) if e})
    if any(not any(any(m) for m in d) for d in left):
        return True
    if not left:
        return False
    return _interior_empty(left, vi, p, quick)


def _empty_core(left, p):
    """Indices of a minimal subset of `left` without a common zero off the coordinate hyperplanes."""
    keep = list(range(len(left)))
    for k in list(keep):
        trial = [j for j in keep if j != k]
        if trial and _empty_left([left[j] for j in trial], p) is True:
            keep = trial
    return keep


def _normed(d, p):
    """`d` scaled to leading coefficient 1, for the comparison of polynomials up to a factor."""
    if not d:
        return {}
    m0 = max(d)
    inv = pow(d[m0], p - 2, p)
    return {m: v * inv % p for m, v in d.items()}


def _joint_repair(model, state_names, param_names, forcings, held, rates, jstates):
    """_joint_repair_steps() with the probabilistic linear algebra of msolve, as the plan is verified at each point."""
    from .msolve import probabilistic

    with probabilistic():
        return _joint_repair_steps(model, state_names, param_names, forcings, held, rates, jstates)


def _joint_repair_steps(model, state_names, param_names, forcings, held, rates, jstates):
    """(rates, states) of a joint plan with a nonempty interior fiber at a random point, or None."""
    # an empty interior fiber at random drawn values means the drawn coordinates are dependent on the resting set:
    # one unknown near a minimal empty core and one drawn coordinate the core coefficients read change sides, at most
    # once per unknown
    p = _JOINT_Q
    rng = session.current().rng("restforward.repair", len(rates) + len(jstates))
    fixed = set(forcings) | set(held)
    pset = set(param_names)
    for _ in range(len(rates) + len(jstates)):
        c = _joint_compile(model, state_names, param_names, forcings, rates, jstates, held)
        vals = {nm: rng.randrange(2, p - 1) for nm in c["others"]}
        nv = len(c["W"])
        res = _residual(_joint_dps(c, vals, p), nv, p)
        if res is None or _empty_left(res[0], p) is not True:
            return rates, jstates
        left = res[0]
        core = _empty_core(left, p)
        names = [str(w) for w in c["W"]]
        # unknowns of the core first, then by their distance from it in the residual
        held_by = [{i for m in d for i, e in enumerate(m) if e} for d in left]
        reach = set().union(*(held_by[k] for k in core))
        outs = []
        while reach:
            outs += sorted(names[i] for i in reach)
            seen = {names.index(x) for x in outs}
            reach = set().union(*(h for h in held_by if h & reach)) - seen
        base = [_normed(left[k], p) for k in core]
        ins = []
        for nm in c["others"]:
            if nm in fixed or nm.startswith(("_E_", "_L_")):
                continue
            r2 = _residual(_joint_dps(c, dict(vals, **{nm: rng.randrange(2, p - 1)}), p), nv, p)
            if r2 is None or len(r2[0]) != len(left) or [_normed(r2[0][k], p) for k in core] != base:
                ins.append(nm)
        if not ins or not outs:
            return None
        # one compile holds every candidate as an unknown; a swap sets the others to their drawn values
        ce = _joint_compile(
            model,
            state_names,
            param_names,
            forcings,
            list(rates) + [x for x in ins if x in pset],
            list(jstates) + [x for x in ins if x not in pset],
            held,
            cache=False,
        )
        ne = [str(w) for w in ce["W"]]
        dext = _joint_dps(ce, vals, p)
        draw = {x: rng.randrange(2, p - 1) for x in outs}

        def empty(out, inn, quick):
            fix = {ne.index(x): vals[x] for x in ins if x != inn}
            fix[ne.index(out)] = draw[out]
            return _empty(_fix(dext, fix, p), len(ne), p, quick=quick)

        pairs = [(out, inn) for out in outs for inn in ins]
        swapped, undecided = None, []
        for out, inn in pairs:
            e = empty(out, inn, True)
            if e is False:
                swapped = (out, inn)
                break
            if e is None:
                undecided.append((out, inn))
        for out, inn in [] if swapped else undecided:
            if empty(out, inn, False) is False:
                swapped = (out, inn)
                break
        if swapped is None:
            return None
        out, inn = swapped
        rates = [x for x in rates if x != out] + ([inn] if inn in pset else [])
        jstates = [x for x in jstates if x != out] + ([inn] if inn not in pset else [])
    return None


def _local_unknowns(sol, unknowns, p):
    """Whether the Jacobian of the balances at `sol` has full column rank in `unknowns`, equal to the full rank."""
    # the other coordinates are then local coordinates of the resting set at the point
    cols = sol["df_state_cols"]
    jx, jt = sol["df_jx"], sol["df_jt"]
    M = [[row[cols.index(u)] if u in cols else jt[u][i] for u in unknowns] for i, row in enumerate(jx)]
    r = _rank_mod(M, p)
    if r != len(unknowns):
        return False
    full = [list(row) + [jt[t][i] for t in jt] for i, row in enumerate(jx)]
    return _rank_mod(full, p) == r


def _joint_point(dps, nv, p):
    """(values, cut) of a zero of `dps` with every unknown nonzero, or a fail-dict; `cut` lists the unknowns with
    randomly drawn values."""
    # unknowns the residual leaves free, or one of a positive-dimensional residual, take random values
    import itertools

    from .gfpoly import _dp_value
    from .msolve import _component_points, _unfactor, probabilistic
    from .steady import _ELIM_TERMS_CAP, _linear_pass

    rng = session.current().rng("restforward.cut", sum(c for d in dps for c in d.values()) % p)
    cut = {}
    for _ in range(nv):
        work = _fix(dps, cut, p) if cut else dps
        passed = _linear_pass(work, ["v%d" % i for i in range(nv)], p)
        if passed is None:
            return {
                "ok": False,
                "why": f"the linear elimination of the resting balances passes {_ELIM_TERMS_CAP} terms",
            }
        left, rem, elim = passed
        left = [d for d in left if d]
        vi = sorted({i for d in left for m in d for i, e in enumerate(m) if e})
        free = set(rem) - set(vi) - set(cut)
        if free:
            cut.update({i: rng.randrange(2, p - 1) for i in sorted(free)})
            continue
        with probabilistic():
            cands = _component_points([_unfactor(d, vi) for d in left], nv, p, False) if left else iter([{}])
        if isinstance(cands, dict):
            if "positive" not in cands["why"] or not vi:
                return dict(cands, ok=False)
            cut[vi[-1]] = rng.randrange(2, p - 1)
            continue
        for cand in itertools.islice(cands, 4096):
            vals = [0] * nv
            for i, v in {**cut, **cand}.items():
                vals[i] = v
            for i, expr in reversed(elim):
                vals[i] = _dp_value(expr, vals, p)
            if all(vals) and all(_dp_value(d, vals, p) == 0 for d in dps):
                return vals, sorted(cut)
        return {"ok": False, "why": "no consistent interior point"}
    return {"ok": False, "why": "no consistent interior point"}


def _solve_joint(model, state_names, param_names, svd, pvd, p, forcings, rates, jstates, held):
    """Solution of the joint route at given values of the other coordinates, in the result format of
    solve_forward_modular."""
    c = _joint_compile(model, state_names, param_names, forcings, rates, jstates, held)
    dps = _joint_dps(c, {**pvd, **svd}, p)
    got = _joint_point(dps, len(c["W"]), p)
    if isinstance(got, dict):
        return got
    got, cut = got
    vals = {str(w): v for w, v in zip(c["W"], got)}
    cut = {str(c["W"][i]) for i in cut}

    def cvfull(nm):
        return vals[nm] if nm in vals else svd.get(nm, pvd.get(nm, 0))

    solve_states = c["solve_states"]
    ptvals = [cvfull(nm) for nm in c["gens"]]
    keep = [i for i, s in enumerate(solve_states) if s not in held]
    held_idx = [i for i, s in enumerate(solve_states) if s in held]
    df_jt = {th: [_eval_terms(c["jt_terms"][th][i], ptvals, p) for i in keep] for th in c["param_names"]}
    for hj in held_idx:
        df_jt[solve_states[hj]] = [_eval_terms(c["jx_terms"][i][hj], ptvals, p) for i in keep]
    out = {
        "ok": True,
        "rates": {r: vals[r] for r in rates},
        "solve_rates": [r for r in rates if r not in cut],
        "state_solve": [JOINT, *(x for x in jstates if x not in cut)],
        "drawn": sorted(cut),
        "solve_states": list(solve_states),
        "val_by": {s: cvfull(s) for s in solve_states},
        "df_jx": [[_eval_terms(c["jx_terms"][i][j], ptvals, p) for j in keep] for i in keep],
        "df_jt": df_jt,
        "df_state_cols": [solve_states[j] for j in keep],
        "df_param_cols": list(c["param_names"]) + [solve_states[j] for j in held_idx],
    }
    if not _local_unknowns(out, out["solve_rates"] + out["state_solve"][1:], p):
        return {"ok": False, "why": "the drawn coordinates are not local coordinates of the resting set at the point"}
    return out


def solve_forward_modular(
    model,
    state_names,
    param_names,
    state_vals,
    param_vals,
    prime,
    forcings=None,
    solve_rates=None,
    keep_free=None,
    state_solve=None,
    held=None,
):
    """Solve f = 0 over GF(prime) for a turnover subset of rates at given resting values, or {'ok': False, 'why'}."""
    p = int(prime)
    model = _as_list(model)
    forcings = set(_as_list(forcings))
    state_names = _as_list(state_names)
    param_names = _as_list(param_names)
    svd = {str(k): int(v) % p for k, v in dict(state_vals).items()}
    pvd = {str(k): int(v) % p for k, v in dict(param_vals).items()}
    state_solve = [] if state_solve is None else _as_list(state_solve)
    held = set(_as_list(held))
    if state_solve[:1] == [JOINT]:
        return _solve_joint(
            model, state_names, param_names, svd, pvd, p, forcings, _as_list(solve_rates), state_solve[1:], held
        )
    picked = solve_rates is None
    if solve_rates is None:
        keep_free = set(keep_free or []) | set(_excluded.get())
        (_ps, _ss, _polys, *_r) = _ss_compile(model, state_names, param_names, forcings, linear=False)
        rhs_by_name = {str(_ss[i]): _polys[i] for i in range(len(_ss))}
        ss_names = [str(s) for s in _ss if str(s) not in held]
        key = (
            session.current().seed("restforward.basis"),
            tuple(model),
            tuple(ss_names),
            tuple(param_names),
            tuple(sorted(forcings)),
            tuple(sorted(keep_free)),
        )

        def planned():
            return _memo(("plan", *key), lambda: _forward_plan(rhs_by_name, ss_names, param_names, forcings, keep_free))

        solve_rates = _memo(
            ("pick", *key), lambda: _forward_rate_pick(rhs_by_name, ss_names, param_names, forcings, keep_free)
        )
        state_solve = []
        if solve_rates is None:
            plan = planned()
            if plan is None:
                joint = _memo(
                    ("joint", *key),
                    lambda: _joint_plan(_polys, [str(x) for x in _ss], param_names, forcings, keep_free, held),
                )
                if joint is not None:
                    joint = _memo(
                        ("joint repaired", *key),
                        lambda: _joint_repair(
                            model, state_names, param_names, forcings, held, list(joint[0]), list(joint[1])
                        ),
                    )
                if joint is None:
                    return {"ok": False, "why": "no complete forward rate matching"}
                return _solve_joint(model, state_names, param_names, svd, pvd, p, forcings, joint[0], joint[1], held)
            state_solve, solve_rates = plan
    solve_rates = _as_list(solve_rates)
    c = _forward_compile(model, state_names, param_names, forcings, solve_rates, state_solve, held)
    if "bad" in c and picked:
        # the direct pick holds two rates of one product: use the planned matching
        plan = planned()
        if plan is not None:
            state_solve, solve_rates = plan
            c = _forward_compile(model, state_names, param_names, forcings, solve_rates, state_solve, held)
    if "bad" in c:
        return {"ok": False, "why": c["bad"]}
    solve_states = c["solve_states"]
    n_r = len(c["coef_t"])
    if len(solve_rates) != n_r:
        return {"ok": False, "why": "rate/state count mismatch (%d rates, %d balances)" % (len(solve_rates), n_r)}

    def cvfree(nm):
        return svd[nm] if nm in svd else (pvd[nm] if nm in pvd else 0)

    rg_idx = {nm: k for k, nm in enumerate(c["rgens"])}
    rgv = [cvfree(nm) for nm in c["rgens"]]
    # state-solved balances first, each x = -c0/c1 at the values known so far
    for u, c1_t, c0_t in c["state_t"]:
        c1 = _eval_terms(c1_t, rgv, p)
        if c1 == 0:
            return {"ok": False, "why": "vanishing state pivot mod p at %s" % u}
        xu = (-_eval_terms(c0_t, rgv, p)) * pow(c1, p - 2, p) % p
        if xu == 0:
            return {"ok": False, "why": "zero resting state %s" % u}
        svd[u] = xu
        rgv[rg_idx[u]] = xu
    A = [[_eval_terms(c["coef_t"][i][j], rgv, p) for j in range(n_r)] for i in range(n_r)]
    b = [[(-_eval_terms(c["const_t"][i], rgv, p)) % p] for i in range(n_r)]
    X = _solve_mod(A, b, p)
    if X is None and picked and not state_solve:
        # a matching of the direct pick is singular where a sum of balances holds none of the picked rates;
        # the plan takes a column basis of the coefficient matrix at a random point
        plan = planned()
        stuck = plan and _memo(
            ("stuck", *key, tuple(plan[0]), tuple(plan[1])),
            lambda: _stuck_rates(model, state_names, param_names, svd, pvd, forcings, plan[1], plan[0], held),
        )
        if stuck:
            return solve_forward_modular(
                model,
                state_names,
                param_names,
                state_vals,
                param_vals,
                prime,
                forcings=sorted(forcings),
                keep_free=sorted(keep_free | stuck),
                held=sorted(held),
            )
        if plan is not None and list(plan[1]) != list(solve_rates):
            return solve_forward_modular(
                model,
                state_names,
                param_names,
                state_vals,
                param_vals,
                prime,
                forcings=sorted(forcings),
                solve_rates=plan[1],
                state_solve=plan[0],
                held=sorted(held),
            )
    if X is None:
        return {"ok": False, "why": "singular forward system mod p"}
    if picked:
        stuck = _memo(
            ("stuck", *key, tuple(state_solve), tuple(solve_rates)),
            lambda: _stuck_rates(model, state_names, param_names, svd, pvd, forcings, solve_rates, state_solve, held),
        )
        if stuck:
            # a rate fixed by the resting values alone: the plan is taken again with it free
            return solve_forward_modular(
                model,
                state_names,
                param_names,
                state_vals,
                param_vals,
                prime,
                forcings=sorted(forcings),
                keep_free=sorted(keep_free | stuck),
                held=sorted(held),
            )
    rates_dict = {solve_rates[j]: int(X[j][0]) % p for j in range(len(solve_rates))}

    def cvfull(nm):
        if nm in rates_dict:
            return rates_dict[nm]
        return svd[nm] if nm in svd else (pvd[nm] if nm in pvd else 0)

    ptvals = [cvfull(nm) for nm in c["gens"]]
    keep = [i for i, s in enumerate(solve_states) if s not in held]
    held_idx = [i for i, s in enumerate(solve_states) if s in held]
    df_jx = [[_eval_terms(c["jx_terms"][i][j], ptvals, p) for j in keep] for i in keep]
    df_jt = {th: [_eval_terms(c["jt_terms"][th][i], ptvals, p) for i in keep] for th in c["param_names"]}
    for hj in held_idx:
        df_jt[solve_states[hj]] = [_eval_terms(c["jx_terms"][i][hj], ptvals, p) for i in keep]
    return {
        "ok": True,
        "rates": rates_dict,
        "solve_rates": list(solve_rates),
        "state_solve": list(state_solve),
        "solve_states": list(solve_states),
        "val_by": {s: cvfull(s) for s in solve_states},
        "df_jx": df_jx,
        "df_jt": df_jt,
        "df_state_cols": [solve_states[j] for j in keep],
        "df_param_cols": list(c["param_names"]) + [solve_states[j] for j in held_idx],
    }
