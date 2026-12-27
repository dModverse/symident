"""Resting states over GF(p): compiled models, the backward solve and the derivatives of the solution."""

import functools
import hashlib
import json
import random
import threading

import sympy as spy

from .. import session, state
from ..errors import SYMPY_FAILS, sympy_fail
from .exact import bounded_cancel, without_common
from .factor import factor_list
from .gfpoly import (
    _compile_linear_plan,
    _dp_subst,
    _dp_value,
    _eval_bipoly_dict,
    _reduce_system,
    _solve_states_reduced,
    note_branch,
)
from .irreducible import conjugate_samples, irreducible_over_q
from .modp import _bipoly, _eval_terms, _eval_terms_guarded, _poly_terms, _solve_mod, rational_terms
from .msolve import _solve_states_msolve
from .parse import (
    CLEAR_TERMS,
    _as_list,
    _build_symbol_table,
    _clean,
    _function_aliases,
    _make_local_parse,
    _make_parse,
    cleared,
)
from .tearing import solve_torn

_ss_modular_cache: dict = {}


# compiled t0 event value/derivative term lists keyed by the event tuple and the
# parameter order
_event_compile_cache: dict = {}


# test seam: force the per-point solve
_SS_FORCE_POINT = False


# force the numeric per-point steady-state seed; a test seam to cross-check it
# against the compiled steady-state IC tape
_FORCE_CONSTRAINT_SEED = False


# terms of the balances past which the linear elimination gives up: the solve of the point fails
_ELIM_TERMS_CAP = 200000
# the prime of the elimination at generic coefficients
_GENERIC_PRIME = (1 << 61) - 1


def _pivot_coefficient(d, i):
    """The constant coefficient of var i in `d` where `d` is linear in it with a constant coefficient, else None."""
    c1 = None
    for m, c in d.items():
        if m[i] > 1:
            return None
        if m[i] == 1:
            if any(e for k, e in enumerate(m) if k != i):
                return None
            c1 = c
    return c1


def _linear_pass(dps, names, p):
    """(dps, remaining indices, elim) after the states linear with a constant coefficient are eliminated, or None."""
    # each pivot the pair (equation, state) of least fill; None past _ELIM_TERMS_CAP terms
    nv = len(names)
    dps = [dict(d) for d in dps]
    rem_idx = set(range(nv))
    elim = []  # (var_index, expr dict poly over remaining vars)
    vars_of = [{k for m in d for k, e in enumerate(m) if e} for d in dps]
    while rem_idx:
        occ = {}
        for eqi, d in enumerate(dps):
            if d:
                for i in vars_of[eqi] & rem_idx:
                    occ[i] = occ.get(i, 0) + 1
        best = None
        for eqi, d in enumerate(dps):
            if not d:
                continue
            for i in sorted(vars_of[eqi] & rem_idx, key=lambda i: (occ[i], names[i])):
                cost = (len(d) - 1) * (occ[i] - 1)
                if best is not None and cost >= best[0]:
                    break
                c1 = _pivot_coefficient(d, i)
                if c1 is not None and c1 % p:
                    best = (cost, eqi, i, c1)
                    break
        if best is None:
            break
        _, eqi, i, c1 = best
        inv = pow(c1 % p, p - 2, p)
        expr = {m: (c * (-inv)) % p for m, c in dps[eqi].items() if m[i] == 0}
        expr = {m: c for m, c in expr.items() if c}
        elim.append((i, expr))
        dps[eqi] = None
        for j in range(len(dps)):
            if dps[j] and i in vars_of[j]:
                dps[j] = _dp_subst(dps[j], i, expr, nv, p)
                vars_of[j] = {k for m in dps[j] for k, e in enumerate(m) if e}
        rem_idx.discard(i)
        if sum(len(d) for d in dps if d) > _ELIM_TERMS_CAP:
            return None
    return dps, rem_idx, elim


def _fill_passes_cap(support, names):
    """Whether the linear pass over balances with this support exceeds the cap for generic coefficients."""
    memo = session.cache("elim_capped")
    key = (support, tuple(names))
    if key not in memo:
        rng = random.Random(0)
        dps = [{m: rng.randrange(1, _GENERIC_PRIME) for m in d} for d in support]
        memo[key] = _linear_pass(dps, names, _GENERIC_PRIME) is None
    return memo[key]


def _solve_states_fast(dps, solve_states, p, on_branch=None, accept=None):
    """Interior point of f = 0 over GF(p) by elimination: (sol, None) or (None, fail); `accept` selects among
    several roots."""
    nv = len(solve_states)
    names = [str(x) for x in solve_states]
    capped = {"ok": False, "why": f"the linear elimination of the resting balances passes {_ELIM_TERMS_CAP} terms"}
    # the cap is decided on the support, so that every point of one system meets it alike
    if _fill_passes_cap(tuple(tuple(sorted(d)) for d in dps), names):
        session.note("limits", capped["why"])
        return None, capped
    dps0 = dps
    passed = _linear_pass(dps, names, p)
    if passed is None:
        session.note("limits", capped["why"])
        return None, capped
    dps, rem_idx, elim = passed

    sol = {}
    coupled_idx = [i for i in range(nv) if i in rem_idx]
    if coupled_idx:
        full = _solve_blocks(
            [d for d in dps if d],
            coupled_idx,
            elim,
            solve_states,
            p,
            on_branch,
            lambda v: all(_dp_value(d, v, p) == 0 for d in dps0) and (accept is None or accept(v)),
        )
        if full is False:
            # a block solved through a tear variable has no root at this point: the next point is cheaper than msolve
            return None, {"ok": False, "why": "a block of the resting balances has no root modulo p"}
        if full is not None:
            return {x: spy.Integer(v) for x, v in zip(solve_states, full)}, None
        red = _solve_states_reduced(dps0, solve_states, p, on_branch, accept)
        if red is not None:
            return red
        red = _torn_rest(dps0, [d for d in dps if d], coupled_idx, elim, solve_states, p, on_branch, accept)
        if red is not None:
            return red
        return _solve_states_msolve(dps0, solve_states, p, on_branch, accept)

    val_by_id = {i: int(sol[solve_states[i]]) % p for i in coupled_idx}
    for i, expr in reversed(elim):  # resolve eliminated vars numerically, latest first
        acc = 0
        for m, c in expr.items():
            t = c
            for k in range(nv):
                if m[k]:
                    t = t * pow(val_by_id.get(k, 0), m[k], p) % p
            acc = (acc + t) % p
        val_by_id[i] = acc
        sol[solve_states[i]] = spy.Integer(acc)
    return sol, None


def _blocks(dps, idx):
    """Square blocks of `dps` in `idx`, each after the blocks it depends on; None without a perfect matching."""
    on = [{i for i in idx if any(m[i] for m in d)} for d in dps]
    match = {}  # variable -> polynomial

    def augment(j, seen):
        for i in on[j]:
            if i not in seen:
                seen.add(i)
                if i not in match or augment(match[i], seen):
                    match[i] = j
                    return True
        return False

    if len(dps) != len(idx) or not all(augment(j, set()) for j in range(len(dps))):
        return None
    var_of = {j: i for i, j in match.items()}
    # polynomial j reads the variables of on[j]; the block of j follows the blocks of their matched polynomials
    succ = {j: {match[i] for i in on[j] if match[i] != j} for j in range(len(dps))}
    low, num, stack, out = {}, {}, [], []

    def visit(j):
        num[j] = low[j] = len(num)
        stack.append(j)
        for k in succ[j]:
            if k not in num:
                visit(k)
                low[j] = min(low[j], low[k])
            elif k in stack:
                low[j] = min(low[j], num[k])
        if low[j] == num[j]:
            comp = []
            while True:
                k = stack.pop()
                comp.append(k)
                if k == j:
                    break
            out.append(comp)

    for j in range(len(dps)):
        if j not in num:
            visit(j)
    return [(comp, [var_of[j] for j in comp]) for comp in out]


# roots of a block solved through a tear variable tried against the blocks after it
_TORN_TRIES = 8


def _solve_blocks(dps, idx, elim, solve_states, p, on_branch, accept=None):
    """Values of all variables from the blocks in order; None without a root or a decomposition
    into blocks, False without a root if a block was solved by tearing."""
    blocks = _blocks(dps, idx)
    if blocks is None or len(blocks) < 2:
        return None
    torn = []

    def solve(b, vals):
        if b == len(blocks):
            for i, expr in reversed(elim):
                vals[i] = _dp_value(expr, [v or 0 for v in vals], p)
            return vals if all(vals) and (accept is None or accept(vals)) else None
        comp, vs = blocks[b]
        states = [solve_states[i] for i in vs]
        pos = {i: k for k, i in enumerate(vs)}
        sub = []
        for j in comp:
            d = {}
            for m, c in dps[j].items():
                t = c
                for k, e in enumerate(m):
                    if e and k not in pos:
                        t = t * pow(vals[k], e, p) % p
                key = tuple(m[i] for i in vs)
                d[key] = (d.get(key, 0) + t) % p
            sub.append({m: c for m, c in d.items() if c})
        hit = []
        r = _solve_states_reduced(sub, states, p, hit.append)
        if r is not None:
            if r[0] is None:
                return None
            cands = [[int(r[0][x]) % p for x in states]]
        else:
            cands = _torn_roots(sub, states, p)
            if cands is None:
                return None
            torn.append(b)
            hit = hit or cands[1:]
            cands = cands[:_TORN_TRIES]
        if hit:
            (on_branch or note_branch)(states)
        for c in cands:
            nxt = list(vals)
            for i, v in zip(vs, c):
                nxt[i] = v
            out = solve(b + 1, nxt)
            if out is not None:
                return out
        return None

    out = solve(0, [None] * len(solve_states))
    return False if out is None and torn else out


def _torn_roots(dps, states, p):
    """The roots of the square block `dps` through a tear variable, None without a plan."""
    torn = solve_torn(dps, len(states), p)
    if torn is None:
        return None
    roots, tear, degree, pattern = torn
    if degree > 1:
        names = sorted(map(str, states))
        session.note("branches", _eliminant_head(names, states[tear], degree) + _ONE_BRANCH)
        sample = {"system": getattr(_SYSTEM, "key", None), "states": names, "tear": str(states[tear])}
        session.note("eliminants", json.dumps(dict(sample, degree=degree, pattern=pattern, p=p), sort_keys=True))
    return roots


_ONE_BRANCH = "; the root taken modulo p lies on one branch of the eliminant"

# the resting system being solved in this thread, the key of the eliminant samples
_SYSTEM = threading.local()


def _system_key(polys, states):
    """A key of the symbolic resting balances `polys` in `states`, the same in every process."""
    return _system_key_of(tuple(polys), tuple(states))


@functools.lru_cache(maxsize=64)
def _system_key_of(polys, states):
    text = "\n".join(sorted(map(str, polys))) + "\0" + ",".join(map(str, states))
    return hashlib.blake2b(text.encode(), digest_size=12).hexdigest()


def _eliminant_head(names, tear, degree):
    return f"resting states {', '.join(names)}: the eliminant in {tear} has degree {degree}"


def eliminant_notes(branches, eliminants):
    """The branch notes with the note of each torn block for which the eliminant samples certify conjugate
    roots (irreducible.conjugate_samples) replaced by that statement."""
    groups = {}
    for e in map(json.loads, eliminants):
        if e.get("system") is None:
            continue
        groups.setdefault((e["system"], tuple(e["states"]), e["tear"]), []).append((e["degree"], e["pattern"]))
    out = list(branches)
    for (_, names, tear), samples in groups.items():
        k = conjugate_samples(samples)
        if k is None:
            continue
        d = max(deg for deg, _ in samples)
        head = f"resting states {', '.join(names)}: the eliminant in {tear} has degree "
        out = [b for b in out if not (b.startswith(head) and b.endswith(_ONE_BRANCH))]
        done = (
            _eliminant_head(list(names), tear, d) + f"; the factor degrees modulo p at {k} sample points have no "
            "common proper sub-sum, so an eliminant of degree " + str(d) + " over Q(theta) is irreducible, the roots "
            "are conjugate and the rank at the root taken holds on every branch of the tear plan, " + H2
        )
        if done not in out:
            out.append(done)
    return out


def _torn(dps, states, p, on_branch, accept=None):
    """_solve_states_reduced through a tear variable: (sol, None), (None, fail) or None."""
    roots = _torn_roots(dps, states, p)
    if roots is None:
        return None
    take = [x for x in roots if accept is None or accept(x)]
    if not take:
        return None, {"ok": False, "why": "no consistent interior point"}
    if len(roots) > 1:
        (on_branch or note_branch)(states)
    return {s: spy.Integer(v) for s, v in zip(states, take[0])}, None


def _torn_rest(dps0, dps, idx, elim, solve_states, p, on_branch, accept):
    """Solution of the polynomials `dps` that remain after linear eliminations through a tear variable; the point solves
    `dps0`."""
    sub = [{tuple(m[i] for i in idx): c for m, c in d.items()} for d in dps]
    if len(sub) != len(idx):
        return None
    full = [None] * len(solve_states)

    def whole(x):
        for i, v in zip(idx, x):
            full[i] = v
        for i, expr in reversed(elim):
            full[i] = _dp_value(expr, [v or 0 for v in full], p)
        return list(full)

    r = _torn(sub, [solve_states[i] for i in idx], p, on_branch, None if accept is None else lambda x: accept(whole(x)))
    if r is None or r[0] is None:
        return r
    vals = whole([int(r[0][solve_states[i]]) for i in idx])
    if not all(vals) or any(_dp_value(d, vals, p) for d in dps0):
        return None, {"ok": False, "why": "no consistent interior point"}
    return {x: spy.Integer(v) for x, v in zip(solve_states, vals)}, None


def branch_note(polys, states, at, p):
    """Note on a root selected from several mod p: the split factors it solves, else whether the roots are conjugate."""
    head = f"resting states {', '.join(sorted(map(str, states)))}: several interior roots modulo p"
    taken = _solved_factors(polys, states, at, p)
    if taken:
        ses = state.get("session")
        if ses is not None:
            ses.pins.setdefault(_branch_key(polys, states), taken)
        return head + ", the one taken on " + " and ".join(f"{_shown(F)} = 0" for F in taken)
    pars = {k: v for k, v in at.items() if k not in set(states)}
    proven = conjugate_proven(polys, states, pars)
    conj = True if proven else conjugate(polys, states, pars)
    if proven:
        return (
            head
            + ", all conjugate over Q(theta) (the eliminant over Q(theta) is irreducible at a point that keeps the "
            "degree), so the one taken has the rank of each"
        )
    if conj is True:
        return head + ", all conjugate over Q(theta) " + H2 + ", so the one taken has the rank of each"
    if conj is False:
        return head + ", the first is taken; the eliminant factors over Q at a point, the factor is not named"
    return head + ", the first is taken; the factor over Q is not determined"


def _branch_key(polys, states):
    return _branch_key_of(tuple(polys), tuple(states))


@functools.lru_cache(maxsize=64)
def _branch_key_of(polys, states):
    return frozenset(map(str, polys)), tuple(sorted(map(str, states)))


def _solved_factors(polys, states, at, p):
    """The factors of the split balances that the point `at` solves modulo p."""
    return tuple(dict.fromkeys(F for fs in _split_balances(polys, states) for F in fs if _vanishes_mod(F, at, p)))


def _pinned(polys, states, pars, p):
    """A predicate that a root of `states` solves the factors pinned in the session for these balances; None without
    pinned factors."""
    ses = state.get("session")
    pin = None if ses is None else ses.pins.get(_branch_key(polys, states))
    if not pin:
        return None
    return lambda vals: all(_vanishes_mod(F, {**pars, **dict(zip(states, vals))}, p) for F in pin)


def pin_branch(model, state_names, param_names, forcings, held, at, p):
    """Pin the branch of the resting balances to the factors that the point `at` (names to residues) solves."""
    ses = state.get("session")
    if ses is None:
        return
    try:
        c = _ss_compile(
            _as_list(model),
            _as_list(state_names),
            _as_list(param_names),
            set(_as_list(forcings)),
            tuple(sorted(held or ())),
        )
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return
    polys, states = c[2], c[1]
    if held:
        keep = [(s, pl) for s, pl in zip(states, polys) if str(s) not in set(held)]
        states, polys = [s for s, _ in keep], [pl for _, pl in keep]
    vals = {spy.Symbol(str(k)): int(v) % p for k, v in at.items()}
    taken = _solved_factors(tuple(polys), tuple(states), vals, p)
    if taken:
        ses.pins.setdefault(_branch_key(polys, states), taken)


def _shown(F):
    return str(-F if str(F).startswith("-") else F).replace("**", "^")


def _vanishes_mod(F, at, p):
    try:
        return int(F.xreplace({k: spy.Integer(v) for k, v in at.items()})) % p == 0
    except (TypeError, ValueError):
        return False


# operations of a balance past which it is not factored
_SPLIT_OPS = 4000


@functools.lru_cache(maxsize=64)
def _split_balances(polys, states):
    """The factors of each balance that splits over Q(theta) into several factors with states."""
    out = []
    for P in polys:
        if spy.count_ops(P) > _SPLIT_OPS:
            continue
        try:
            fs = [F for F, _ in factor_list(P)[1] if F.free_symbols & set(states)]
        except SYMPY_FAILS as exc:
            sympy_fail(exc)
            continue
        if len(fs) > 1:
            out.append(tuple(fs))
    return tuple(out)


# the premise of a conjugacy shown at sample points only
H2 = "provided the eliminant over Q(theta) has the largest degree seen (the degree hypothesis)"


def branch_premises(notes):
    """The branch notes for which the selected root is not proven to have the rank of the branch reached by the
    preequilibration."""
    return [n for n in notes if "the first is taken" in n or n.endswith(_ONE_BRANCH) or H2 in n]


# the eliminant over Q(theta) of a resting system with one state left, by system; the elimination over Q[theta]
# grows faster than at a point, so it stops at fewer terms
_GENERIC_TERMS = 400


def _generic_eliminant(polys, states, eliminate):
    """(x, P): the eliminant P in Q[theta][x] of the interior roots, by the elimination of _conjugate(); None
    if a cap is exceeded or more than one state remains."""
    memo = session.cache("generic_eliminant")
    key = (tuple(polys), tuple(states), eliminate)
    if key in memo:
        return memo[key]
    out = None
    try:
        F = [e for e in (spy.expand(P) for P in polys) if e != 0]
        sts, sat = list(states), []
        if F and len(sts) <= _ELIM_STATES_CAP and all(e.is_polynomial(*sts) for e in F):
            if len(sts) > 3 and eliminate:
                el = _linear_eliminated(F, sts, _GENERIC_TERMS)
                F, sts, sat = el if isinstance(el, tuple) else ([], [], [])
            if len(sts) == 1 and len(F) == 1:
                x = sts[0]
                P = spy.Poly(spy.numer(spy.together(F[0])), x)
                for s in [x] + list(dict.fromkeys(sat)):
                    p = without_common(P.as_expr(), s, x)
                    if p is None:
                        memo[key] = None
                        return None
                    P = spy.Poly(p, x)
                if P.degree() >= 1:
                    out = (x, P)
    except SYMPY_FAILS as exc:
        # a failure is not kept: a RecursionError depends on the stack of the caller
        sympy_fail(exc)
        return None
    memo[key] = out
    return out


def conjugate_proven(polys, states, pars, eliminate=True):
    """Whether the eliminant over Q(theta) is irreducible: irreducible over Q at `pars` with the same degree."""
    g = _generic_eliminant(polys, states, eliminate)
    if g is None:
        return False
    at = {spy.Symbol(str(k)): spy.Integer(int(v)) for k, v in pars.items()}
    cs = [spy.expand(spy.sympify(c).xreplace(at)) for c in g[1].all_coeffs()]
    if not all(c.is_Rational for c in cs) or cs[0] == 0:
        return False
    return irreducible_over_q([spy.Rational(c) for c in cs[::-1]]) is True


# resting systems with more states are left undecided by _conjugate: the symbolic eliminations grow past use
_ELIM_STATES_CAP = 32


def conjugate(polys, states, pars, eliminate=True):
    """Whether the interior roots are conjugate over Q(theta), at sample points of the session, else at `pars`."""
    # conjugacy at one point holds for the system
    key = (tuple(polys), tuple(states), eliminate)
    memo = session.cache("conjugate_system")
    if key not in memo:
        rng = session.current().rng("conjugate", *(str(e) for e in key[0] + key[1]), eliminate)
        names = sorted(set().union(*(spy.sympify(P).free_symbols for P in polys)) - set(states), key=str)
        memo[key] = any(
            _conjugate_at(polys, states, {k: rng.randrange(2, 1 << 31) for k in names}, eliminate) is True
            for _ in range(_CONJUGATE_SAMPLES)
        )
    return True if memo[key] else _conjugate_at(polys, states, pars, eliminate)


# sample points at which conjugacy of a system is tried before the point a caller gives
_CONJUGATE_SAMPLES = 3


def _conjugate_at(polys, states, pars, eliminate):
    """_conjugate() memoized per point, except for undecided points."""
    memo = session.cache("conjugate")
    at = (tuple(polys), tuple(states), eliminate, tuple(sorted((str(k), int(v)) for k, v in pars.items())))
    if at in memo:
        return memo[at]
    out = _conjugate(tuple(polys), tuple(states), pars, eliminate)
    if out is not None:
        memo[at] = out
    return out


# sizes past which the linear elimination before the conjugacy test stops; such systems stay undecided
_ELIM_STATES = 16
_ELIM_TERMS = 2000
_ELIM_GROEBNER = 40
_SATURATION_DEGREE = 16


def _common_root(p, q):
    """Whether the polynomials `p` and `q` over Q have a common root with every variable nonzero; None if undecided.

    A variable t with a monomial A as coefficient in p = A t + B is eliminated: the common roots are the roots of
    the resultant h with B nonzero, which exist if and only if h is zero or an irreducible factor of h with several
    terms does not divide B."""

    def terms(e):
        return len(spy.Add.make_args(e))

    if terms(p) == 1 or terms(q) == 1:
        return False
    for a, b in ((p, q), (q, p)):
        for t in sorted(a.free_symbols, key=str):
            if spy.degree(a, t) != 1:
                continue
            A = spy.expand(a.coeff(t, 1))
            B = spy.expand(a - A * t)
            if terms(A) > 1:
                continue
            if B == 0:
                return False
            cs = spy.Poly(b, t).all_coeffs()
            if sum(terms(c) * terms(B) ** (len(cs) - 1 - k) for k, c in enumerate(cs)) > CLEAR_TERMS:
                continue
            h = spy.expand(spy.Add(*[c * (-B) ** (len(cs) - 1 - k) * A**k for k, c in enumerate(cs)]))
            if h == 0:
                return True
            of_b = {F for F, _ in factor_list(B)[1]} if B.free_symbols else set()
            return h.free_symbols != set() and any(terms(F) > 1 and F not in of_b for F, _ in factor_list(h)[1])
    # SymPy decides systems this small in a moment; the Groebner basis of a larger one has no bound on the work
    vs = sorted(p.free_symbols | q.free_symbols, key=str)
    if len(vs) > 3 or terms(p) + terms(q) > 12:
        return None
    t = spy.Dummy("t")
    return list(spy.groebner([p, q, t * spy.Mul(*vs) - 1], t, *vs, order="grevlex").exprs) != [1]


def _linear_eliminated(F, states, terms=None):
    """(F, states, sat) after the elimination of the states that enter linearly; None if no interior root remains,
    "too big" if the size caps are exceeded."""
    F, states, sat = list(F), list(states), []
    terms = _ELIM_TERMS if terms is None else terms
    if len(states) > _ELIM_STATES or sum(len(spy.Add.make_args(e)) for e in F) > terms:
        return "too big"
    checks = 0
    while len(states) > 1:
        best = None
        for i, P in enumerate(F):
            for x in states:
                if spy.degree(P, x) != 1:
                    continue
                c1 = spy.expand(P.coeff(x, 1))
                c0 = spy.expand(P - c1 * x)
                if c0 == 0:
                    continue
                if not c1.is_number:
                    # c0 + c1 x = 0 with c1 = 0 forces c0 = 0: no interior root may have both
                    checks += 1
                    if checks > _ELIM_GROEBNER:
                        return "too big"
                    if _common_root(c0, c1) is not False:
                        continue
                size = spy.count_ops(c0) + spy.count_ops(c1)
                if best is None or (not c1.is_number, size) < best[0]:
                    best = ((not c1.is_number, size), i, x, c0, c1)
        if best is None:
            break
        _, i, x, c0, c1 = best
        val = -c0 / c1
        rest = [bounded_cancel(spy.together(Q.xreplace({x: val}))) for Q in F[:i] + F[i + 1 :]]
        sat = [bounded_cancel(spy.together(q.xreplace({x: val}))) for q in sat]
        if None in rest or None in sat:
            return "too big"
        rest, sat = ([spy.expand(spy.fraction(e)[0]) for e in es] for es in (rest, sat))
        # x = -c0/c1 is nonzero at an interior root, and c1 is nonzero there
        sat += [e for e in (c0, c1) if not e.is_number]
        F, states = [e for e in rest if e != 0], [s for s in states if s != x]
        if any(e.is_number for e in F) or any(e == 0 for e in sat):
            return None
        if sum(len(spy.Add.make_args(e)) for e in F + sat) > terms:
            return "too big"
    return F, states, sat


def _conjugate(polys, states, pars, eliminate=True):
    """Whether the interior roots are conjugate over Q(theta): an irreducible eliminant at `pars`; None if undecided."""
    F = [spy.expand(P.xreplace({k: spy.Integer(v) for k, v in pars.items()})) for P in polys]
    F = [e for e in F if e != 0]
    if not F or not all(e.is_polynomial(*states) for e in F):
        return None
    sat = []
    if len(states) > _ELIM_STATES_CAP:
        return None
    if len(states) > 3 and eliminate:
        # the size of the elimination depends on the system, not on the point
        too_big = session.cache("elimination_too_big")
        shape = (tuple(polys), tuple(states))
        if shape in too_big:
            return None
        try:
            el = _linear_eliminated(F, states)
        except SYMPY_FAILS as exc:
            sympy_fail(exc)
            return None
        if el == "too big":
            too_big[shape] = True
        if el is None or el == "too big":
            return None
        F, states, sat = el
    if not F or len(states) > 3 or len(F) != len(states):
        return None
    if sum(spy.Poly(e, *states).total_degree() for e in F) > 3 + len(states):
        return None
    sat = list(dict.fromkeys(sat))
    if len(states) == 1:
        # one state: saturation by the factors is division by their common roots
        x = states[0]
        try:
            P = spy.Poly(F[0], x, domain="QQ")
            for s in [x] + sat:
                S = spy.Poly(s, x, domain="QQ")
                g = P.gcd(S)
                while g.degree() > 0:
                    P = P.quo(g)
                    g = P.gcd(S)
        except SYMPY_FAILS as exc:
            sympy_fail(exc)
            return None
        if P.degree() < 1:
            return None
        return irreducible_over_q([spy.Rational(c) for c in P.all_coeffs()[::-1]])
    # the degree of the saturation bounds the lex Groebner basis of SymPy; past it the system stays undecided
    if len(states) + sum(spy.Poly(q, *states).total_degree() for q in sat) > _SATURATION_DEGREE:
        return None
    t = spy.Dummy("t")
    gens = [t] + list(states)
    try:
        G = list(spy.groebner(F + [t * spy.Mul(*states, *sat) - 1], *gens, order="lex").exprs)
        last = gens[-1]
        uni = [g for g in G if g.free_symbols == {last}]
        if len(G) != len(gens) or len(uni) != 1:
            return None
        for g in G:
            vs = [x for x in gens[:-1] if x in g.free_symbols]
            if g in uni:
                continue
            # x_i times a constant plus a polynomial in the last state
            if len(vs) != 1 or spy.diff(g, vs[0]).free_symbols or not g.xreplace({vs[0]: 0}).free_symbols <= {last}:
                return None
        coeffs = spy.Poly(uni[0], last).all_coeffs()[::-1]
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return None
    return irreducible_over_q([spy.Rational(c) for c in coeffs])


def _compile_t0events(events, param_names):
    """Value and parameter-derivative term lists of each t0 event, keyed by event tuple and parameter order."""
    key = (tuple((str(e["var"]), str(e["value"]), str(e["method"])) for e in events), tuple(param_names))
    compiled = _event_compile_cache.get(key)
    if compiled is not None:
        return compiled
    param_syms = [spy.Symbol(nm) for nm in param_names]
    eloc = _build_symbol_table([str(e["value"]) for e in events] + list(param_names))
    eloc.update(_function_aliases())
    eparse = _make_parse(eloc)
    compiled = []
    for evt in events:
        val = spy.sympify(eparse(str(evt["value"])))
        duals = {}
        for nm in param_names:
            d = spy.diff(val, spy.Symbol(nm))
            duals[nm] = None if d == 0 else _poly_terms(d, param_syms)
        compiled.append(
            {
                "var": str(evt["var"]),
                "method": str(evt["method"]),
                "val_t": _poly_terms(val, param_syms),
                "duals": duals,
            }
        )
    _event_compile_cache[key] = compiled
    return compiled


def _ss_compile(model, state_names, param_names, forcings, held_state_names=(), linear=True):
    """Memoized prime-independent compilation of f = 0 for the modular solve; `held_state_names` act as parameters."""
    key = (
        tuple(model),
        tuple(state_names),
        tuple(param_names),
        tuple(sorted(forcings)),
        tuple(sorted(held_state_names)),
    )
    cached = _ss_modular_cache.get(key)
    if cached is not None:
        return cached
    base = _ss_base_cache.get(key)
    if base is None:
        base = _ss_base(model, state_names, param_names, forcings, held_state_names)
        _ss_base_cache[key] = base
    if not linear:
        return base
    (param_syms, solve_states, polys, Jx, Jt, gens, jx_terms, jt_terms, poly_bi, _gl, _lt, point_plan) = base
    generic_linear, lin_terms = _compile_linear_plan(polys, solve_states, param_syms)
    if point_plan is not None:
        point_states, point_params, held_syms, point_poly_bi, keep_polys = point_plan
        point_generic_linear, point_lin_terms = _compile_linear_plan(keep_polys, point_states, point_params)
        point_plan = (point_states, point_params, held_syms, point_poly_bi, point_generic_linear, point_lin_terms)
    cached = (
        param_syms,
        solve_states,
        polys,
        Jx,
        Jt,
        gens,
        jx_terms,
        jt_terms,
        poly_bi,
        generic_linear,
        lin_terms,
        point_plan,
    )
    _ss_modular_cache[key] = cached
    return cached


_ss_base_cache: dict = {}


def _ss_base(model, state_names, param_names, forcings, held_state_names):
    """_ss_compile without the linear plans; the point plan contains the numerators in their place."""
    _, parse = _make_local_parse(model + list(param_names))
    rhs_by_name = {}
    for raw in model:
        line = _clean(raw)
        if "=" not in line:
            continue
        lhs, rhs = line.split("=", 1)
        rhs_by_name[lhs.strip()] = parse(rhs)
    state_syms = [spy.Symbol(nm) for nm in state_names]
    param_syms = [spy.Symbol(nm) for nm in param_names]
    solve_states = [s for s in state_syms if str(s) not in forcings]
    forcing_subs = {spy.Symbol(nm): spy.Integer(0) for nm in forcings}
    f_sym = [spy.sympify(rhs_by_name[str(s)]).subs(forcing_subs) for s in solve_states]
    polys = [cleared(fi, f"the resting balance of {s}") for s, fi in zip(solve_states, f_sym)]
    # sparse Jacobians: each equation is differentiated in the symbols of the equation only
    n_sc = len(solve_states)
    gens = list(param_syms) + list(solve_states)
    fs_sym = [fi.free_symbols for fi in f_sym]
    Jx = spy.zeros(n_sc, n_sc)
    Jt = {str(th): spy.zeros(n_sc, 1) for th in param_syms}
    for i, fi in enumerate(f_sym):
        for j, sj in enumerate(solve_states):
            if sj in fs_sym[i]:
                Jx[i, j] = spy.diff(fi, sj)
        for th in param_syms:
            if th in fs_sym[i]:
                Jt[str(th)][i] = spy.diff(fi, th)
    jx_terms = [[rational_terms(Jx[i, j], gens) for j in range(n_sc)] for i in range(n_sc)]
    jt_terms = {str(th): [rational_terms(Jt[str(th)][i], gens) for i in range(n_sc)] for th in param_syms}
    poly_bi = [_bipoly(pl, list(solve_states), list(param_syms)) for pl in polys]
    # held states are a moiety pivot set (detection.cq), so their own
    # equations are exactly the dependent rows of f = 0
    held_set = set(held_state_names)
    point_plan = None
    if held_set:
        held_syms = [s for s in solve_states if str(s) in held_set]
        point_states = [s for s in solve_states if str(s) not in held_set]
        point_params = list(param_syms) + held_syms
        keep_polys = [polys[i] for i, s in enumerate(solve_states) if str(s) not in held_set]
        point_poly_bi = [_bipoly(pl, list(point_states), list(point_params)) for pl in keep_polys]
        point_plan = (point_states, point_params, held_syms, point_poly_bi, keep_polys)
    return (param_syms, solve_states, polys, Jx, Jt, gens, jx_terms, jt_terms, poly_bi, None, None, point_plan)


_NAMES: dict = {}


def _names(cached):
    """{Symbol: name} for the symbols of a compiled steady-state system, cached per system."""
    hit = _NAMES.get(id(cached))
    if hit is None or hit[0] is not cached:
        syms = set()
        for part in list(cached) + list(cached[-1] or ()):
            if isinstance(part, (list, tuple)):
                syms |= {x for x in part if isinstance(x, spy.Symbol)}
        hit = (cached, {x: str(x) for x in syms})
        _NAMES[id(cached)] = hit
    return hit[1]


def resting_kind(model, state_names, param_names, param_vals, prime, forcings=None, held_states=None):
    """Class of the dependence of the resting state on the parameters: "rational", "core" (solved by a resultant) or
    "msolve"."""
    state_names, param_names, p = _as_list(state_names), _as_list(param_names), int(prime)
    held_states = {str(k): int(v) % p for k, v in (held_states or {}).items()}
    cached = _ss_compile(
        _as_list(model), state_names, param_names, set(_as_list(forcings)), tuple(sorted(held_states.keys()))
    )
    param_syms, solve_states, poly_bi, generic_linear, point_plan = (
        cached[0],
        cached[1],
        cached[8],
        cached[9],
        cached[11],
    )
    snm = _names(cached)
    if point_plan is not None:
        point_states, point_params, _, point_poly_bi, point_generic_linear = point_plan[:5]
        if point_generic_linear:
            return "rational"
        vals = [
            (held_states[snm[th]] if snm[th] in held_states else int(param_vals.get(snm[th], 0)) % p)
            for th in point_params
        ]
        dps, nv = [_eval_bipoly_dict(b, vals, p) for b in point_poly_bi], len(point_states)
    else:
        if generic_linear:
            return "rational"
        vals = [int(param_vals.get(snm[th], 0)) % p for th in param_syms]
        dps, nv = [_eval_bipoly_dict(b, vals, p) for b in poly_bi], len(solve_states)
    red = _reduce_system(dps, nv, p)
    return "core" if red is not None and len(red[3]) <= 2 and len(red[2]) == len(red[3]) else "msolve"


def solve_steady_state_modular(
    model,
    state_names,
    param_names,
    param_vals,
    prime,
    forcings=None,
    t0events=None,
    recast=None,
    l_vals=None,
    joint_mode=False,
    held_states=None,
):
    """Point on the interior component of f = 0 over GF(prime) and the sensitivities of this point: {'ok', 'xstar',
    'dx'}."""
    model = _as_list(model)
    forcings = set(_as_list(forcings))
    state_names = _as_list(state_names)
    param_names = _as_list(param_names)
    p = int(prime)

    held_states = {str(k): int(v) % p for k, v in (held_states or {}).items()}
    cached = _ss_compile(model, state_names, param_names, forcings, tuple(sorted(held_states.keys())))
    (param_syms, solve_states, polys, _, _, _, jx_terms, jt_terms, poly_bi, generic_linear, lin_terms, point_plan) = (
        cached
    )
    snm = _names(cached)

    paramvals = [int(param_vals.get(snm[th], 0)) % p for th in param_syms]

    if point_plan is not None:
        # held pivot states act as parameters; solve the square reduced system
        (point_states, point_params, _, point_poly_bi, point_generic_linear, point_lin_terms) = point_plan
        ppvals = [
            (held_states[snm[th]] if snm[th] in held_states else int(param_vals.get(snm[th], 0)) % p)
            for th in point_params
        ]
        sub = None
        if point_generic_linear and not _SS_FORCE_POINT:
            sub = {}
            for nm, terms in point_lin_terms:
                val = _eval_terms_guarded(terms, ppvals, p)
                if val is None:
                    sub = None
                    break
                sub[spy.Symbol(nm)] = spy.Integer(val)
        if sub is None:
            dps = [_eval_bipoly_dict(bip, ppvals, p) for bip in point_poly_bi]
            hit = []
            keep = tuple(pl for s, pl in zip(solve_states, polys) if snm[s] not in held_states)
            pars = dict(zip(point_params, ppvals))
            _SYSTEM.key = _system_key(keep, point_states)
            sub, fail = _solve_states_fast(
                dps, list(point_states), p, hit.append, _pinned(keep, tuple(point_states), pars, p)
            )
            if fail is not None:
                return fail
            if hit:
                session.note(
                    "branches",
                    branch_note(keep, tuple(point_states), {**pars, **{s: int(sub[s]) for s in point_states}}, p),
                )
        sol = {}
        for s in solve_states:
            sol[s] = spy.Integer(held_states[snm[s]]) if snm[s] in held_states else spy.Integer(int(sub[s]) % p)
    else:
        # fast path: each state is a compiled rational function of the parameters,
        # evaluated in integer arithmetic; a vanishing pivot denominator mod p (None)
        # routes the point to the symbolic solve
        sol = None
        if generic_linear and not _SS_FORCE_POINT:
            sol = {}
            for nm, terms in lin_terms:
                val = _eval_terms_guarded(terms, paramvals, p)
                if val is None:
                    sol = None
                    break
                sol[spy.Symbol(nm)] = spy.Integer(val)
        if sol is None:
            dps = [_eval_bipoly_dict(bip, paramvals, p) for bip in poly_bi]
            hit = []
            pars = dict(zip(param_syms, paramvals))
            _SYSTEM.key = _system_key(polys, solve_states)
            sol, fail = _solve_states_fast(
                dps, list(solve_states), p, hit.append, _pinned(tuple(polys), tuple(solve_states), pars, p)
            )
            if fail is not None:
                return fail
            if hit:
                session.note(
                    "branches",
                    branch_note(
                        tuple(polys), tuple(solve_states), {**pars, **{s: int(sol[s]) for s in solve_states}}, p
                    ),
                )

    n_s = len(solve_states)
    val_by = {snm[s]: int(sol[s]) % p for s in solve_states}
    s_idx = {snm[s]: i for i, s in enumerate(solve_states)}
    # point in gens order (params then solve-states), already reduced mod p
    ptvals = [int(param_vals.get(snm[th], 0)) % p for th in param_syms] + [val_by[snm[s]] for s in solve_states]
    jt_by = {snm[th]: [_eval_terms(jt_terms[snm[th]][i], ptvals, p) for i in range(n_s)] for th in param_syms}
    Jxeff = [[_eval_terms(jx_terms[i][j], ptvals, p) for j in range(n_s)] for i in range(n_s)]

    # resting Jacobian df_rest for the joint determining system (tangency
    # df_rest . xi = 0 in uneliminated (x, theta) coordinates), snapshot before the
    # recast folding below mutates Jxeff/jt_by; these rows are stacked by the caller
    if point_plan is not None:
        # reduced tangency: non-pivot rows and state columns; pivot state columns
        # become parameter columns, as the pivot's resting value is free
        held_idx = [i for i, s in enumerate(solve_states) if str(s) in held_states]
        keep_idx = [i for i, s in enumerate(solve_states) if str(s) not in held_states]
        df_jx = [[Jxeff[i][j] for j in keep_idx] for i in keep_idx]
        df_state_cols = [str(solve_states[j]) for j in keep_idx]
        df_jt = {str(th): [jt_by[str(th)][i] for i in keep_idx] for th in param_syms}
        for hj in held_idx:
            df_jt[str(solve_states[hj])] = [Jxeff[i][hj] for i in keep_idx]
        df_param_cols = [str(th) for th in param_syms] + [str(solve_states[hj]) for hj in held_idx]
    else:
        df_jx = [list(row) for row in Jxeff]
        df_jt = {nm: list(col) for nm, col in jt_by.items()}
        df_state_cols = [str(sst) for sst in solve_states]
        df_param_cols = [str(th) for th in param_syms]

    if joint_mode:
        # joint mode needs only val_by and df_rest; a singular dual solve would reject a good point
        return {
            "ok": True,
            "state_names": list(state_names),
            "val_by": dict(val_by),
            "df_jx": df_jx,
            "df_jt": df_jt,
            "df_state_cols": df_state_cols,
            "df_param_cols": df_param_cols,
        }

    # power/Hill recast: a normal entry holds E = base^exp generic, chain rule into base
    # and exponent; an inverted entry solves for E and takes the duals of base and
    # L = log(base) from d_e by the inverse chain rule. base0, E0, L0 are resting values.
    recast_out = []
    if recast:
        l_vals = l_vals or {}
        for rc in recast:
            E, L, base, exp = rc["E"], rc["L"], rc["base"], rc["exp"]
            inverted = bool(rc.get("inverted"))
            E0 = val_by[E] if E in val_by else int(param_vals.get(E, 0)) % p
            L0 = int(l_vals.get(L, 0)) % p
            base0 = val_by[base] if base in val_by else int(param_vals.get(base, 0)) % p
            expv = int(param_vals.get(exp, 0)) % p
            if not inverted:
                binv = pow(base0, p - 2, p) if base0 % p else 0
                d_ebase = expv * E0 % p * binv % p
                d_eexp = E0 * L0 % p
                j_e = jt_by.get(E, [0] * n_s)
                if base in s_idx:
                    bc = s_idx[base]
                    for i in range(n_s):
                        Jxeff[i][bc] = (Jxeff[i][bc] + j_e[i] * d_ebase) % p
                elif base in jt_by:
                    jt_by[base] = [(jt_by[base][i] + j_e[i] * d_ebase) % p for i in range(n_s)]
                if exp in jt_by:
                    jt_by[exp] = [(jt_by[exp][i] + j_e[i] * d_eexp) % p for i in range(n_s)]
            recast_out.append(
                {
                    "E": E,
                    "L": L,
                    "base": base,
                    "exp": exp,
                    "inverted": inverted,
                    "E0": E0,
                    "L0": L0,
                    "base0": base0,
                    "expv": expv,
                }
            )

    # solve Jxeff * dx = -Jt for every parameter column at once over GF(p)
    params_l = [str(th) for th in param_syms]
    B = [[(-jt_by[params_l[j]][i]) % p for j in range(len(params_l))] for i in range(n_s)]
    X = _solve_mod(Jxeff, B, p)
    if X is None:
        return {"ok": False, "why": "singular jacobian mod p"}
    dx_by = {params_l[j]: [X[i][j] % p for i in range(n_s)] for j in range(len(params_l))}

    # assemble in the full state order; held states stay at 0 with no duals
    xstar = [val_by.get(nm, 0) for nm in state_names]
    dx = {}
    for nm in param_names:
        col = dx_by.get(nm, [0] * n_s)
        dx[nm] = [col[s_idx[s]] if s in s_idx else 0 for s in state_names]

    # parameter-duals for the recast ic_seed rows. Each entry seeds the generic
    # partner (gen) and L: a normal entry derives them from dx[base], an inverted
    # one from dx[E]. gen is E for a normal entry and base for an inverted one.
    for rc in recast_out:
        E, L, base, exp = rc["E"], rc["L"], rc["base"], rc["exp"]
        E0, L0, base0, expv = rc["E0"], rc["L0"], rc["base0"], rc["expv"]
        g_d = {}
        l_d = {}
        if not rc["inverted"]:
            bi = s_idx.get(base)
            binv = pow(base0, p - 2, p) if base0 % p else 0
            d_ebase = expv * E0 % p * binv % p
            d_eexp = E0 * L0 % p
            for nm in param_names:
                dxb = dx_by[nm][bi] if (bi is not None and nm in dx_by) else 0
                g_d[nm] = (d_ebase * dxb + (d_eexp if nm == exp else 0)) % p
                l_d[nm] = binv * dxb % p
            rc["gen"], rc["gen0"] = E, E0
        else:
            ei = s_idx.get(E)
            xe = pow(expv, p - 2, p) if expv % p else 0
            einv = pow(E0, p - 2, p) if E0 % p else 0
            for nm in param_names:
                d_e = dx_by[nm][ei] if (ei is not None and nm in dx_by) else 0
                g_d[nm] = (base0 * xe % p * einv % p * d_e - (base0 * L0 % p * xe if nm == exp else 0)) % p
                l_d[nm] = (xe * einv % p * d_e - (L0 * xe if nm == exp else 0)) % p
            rc["gen"], rc["gen0"] = base, base0
        rc["gen_dual"] = g_d
        rc["l_dual"] = l_d
        for k in ("E", "base", "exp", "E0", "base0", "expv"):
            rc.pop(k, None)

    # compose the t0 events onto the seed (value mod p and parameter-duals)
    events = list(t0events) if t0events else []
    if events:
        idx_of_state = {nm: i for i, nm in enumerate(state_names)}
        for evt in _compile_t0events(events, list(param_names)):
            X = evt["var"]
            if X not in idx_of_state:
                continue
            i = idx_of_state[X]
            v0 = _eval_terms(evt["val_t"], paramvals, p)
            vdu = {
                nm: (_eval_terms(evt["duals"][nm], paramvals, p) if evt["duals"][nm] is not None else 0)
                for nm in param_names
            }
            meth = evt["method"]
            if meth == "replace":
                xstar[i] = v0
                for nm in param_names:
                    dx[nm][i] = vdu[nm]
            elif meth == "add":
                xstar[i] = (xstar[i] + v0) % p
                for nm in param_names:
                    dx[nm][i] = (dx[nm][i] + vdu[nm]) % p
            elif meth == "multiply":
                old = xstar[i]
                oldd = {nm: dx[nm][i] for nm in param_names}
                xstar[i] = old * v0 % p
                for nm in param_names:
                    dx[nm][i] = (old * vdu[nm] + v0 * oldd[nm]) % p
    return {
        "ok": True,
        "xstar": xstar,
        "dx": dx,
        "state_names": list(state_names),
        "recast": recast_out,
        "df_jx": df_jx,
        "df_jt": df_jt,
        "df_state_cols": df_state_cols,
        "df_param_cols": df_param_cols,
        "val_by": dict(val_by),
    }
