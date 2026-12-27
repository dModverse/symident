"""The steady-state parametrization of discrete() under equilibrate: the resting value of each state inside a
transcendental term is a new coordinate, and one coordinate per such state is solved from the balances in exchange
(docs/method/global.rst, "Rational form of the fiber")."""

import random

import sympy as spy

from ..sym.factor import factor_list
from ..sym.parse import model_sympify
from . import work
from .relax import _fresh, _non_rational, _str


def _atoms(e):
    return [a for a in spy.preorder_traversal(e) if _non_rational(a)]


def _solve_linear(eqs, unknowns, rng):
    """The unique solution of equations linear in `unknowns` with a coefficient matrix that is invertible at a
    random point, else None; None also where the elimination exceeds the cap rest_terms (sparse_solve)."""
    try:
        A, b = spy.linear_eq_to_matrix(eqs, unknowns)
    except (spy.polys.polyerrors.PolynomialError, ValueError):
        return None
    if any(c.has(*unknowns) for c in list(A) + list(b)):
        return None
    if _det_at(A, rng) == 0:
        return None
    most = work.CAPS["rest_products"]
    try:
        with work.budget(most, f"rest_products of {work._num(most)} products of terms"):
            sol = _block_solve(A, b)
    except work.ExhaustedError:
        return None
    return None if sol is None else {unknowns[j]: v for j, v in sol.items()}


def _block_solve(A, b):
    """{index: value} of the solution of A x = b, computed block by block; None where a block is singular or exceeds the
    cap rest_terms."""
    from sympy.utilities.iterables import strongly_connected_components

    n, cap = A.cols, work.CAPS["rest_terms"]
    nz = [[j for j in range(n) if A[i, j] != 0] for i in range(n)]
    match = {}  # column -> row

    def augment(i, seen):
        for j in nz[i]:
            if j not in seen:
                seen.add(j)
                if j not in match or augment(match[j], seen):
                    match[j] = i
                    return True
        return False

    for i in range(n):
        if not augment(i, set()):
            return None
    # the unknown of a row depends on the other unknowns of the row
    edges = [(j, k) for j, i in match.items() for k in nz[i] if k != j]
    sol = {}
    for block in strongly_connected_components((list(range(n)), edges)):
        rows = [match[j] for j in block]
        if any(k not in sol and k not in block for i in rows for k in nz[i]):
            return None
        Ab, bb = [], []
        for i in rows:
            rhs = spy.together(b[i] - sum((A[i, k] * sol[k] for k in nz[i] if k in sol), spy.Integer(0)))
            num, den = spy.fraction(rhs)
            num, den = spy.expand(num), spy.expand(den)
            if len(spy.Add.make_args(num)) > cap or len(spy.Add.make_args(den)) > cap:
                return None
            Ab.append([A[i, j] * den for j in block])
            bb.append(num)
        part = sparse_solve(spy.Matrix(Ab), spy.Matrix(bb))
        if part is None:
            return None
        sol.update({block[j]: v for j, v in part.items()})
    return sol


def sparse_solve(A, b):
    """{index: value} of the unique solution of A x = b, A and b polynomial, by fraction-free Gauss-Jordan
    elimination with the pivot of least fill; None where A is singular or the bound on the terms of an entry,
    computed before each step, exceeds the cap rest_terms."""
    from sympy.polys.rings import ring

    n, cap = A.cols, work.CAPS["rest_terms"]
    syms = sorted(set().union(*[e.free_symbols for e in list(A) + list(b)]), key=str) or [spy.Dummy("c")]
    R = ring(syms, spy.QQ)[0]
    # column n is the right-hand side
    rows = [{j: R(spy.expand(v)) for j, v in enumerate(list(A.row(i)) + [b[i]]) if v != 0} for i in range(A.rows)]
    done, pivots = set(), {}
    while len(pivots) < n:
        live = [(i, r) for i, r in enumerate(rows) if i not in done]
        cols = {}
        for _, r in live:
            for j in r:
                cols[j] = cols.get(j, 0) + 1
        # the pivot of least fill (Markowitz), then of fewest terms
        cand = [
            ((len(r) - 1) * (cols[j] - 1), len(r[j]), i, j) for i, r in live for j in r if j < n and j not in pivots
        ]
        if not cand:
            return None
        *_, i, k = min(cand)
        piv = rows[i]
        hit = [r for t, r in enumerate(rows) if t != i and k in r]
        if any(
            len(piv[k]) * len(r.get(j, R.zero)) + len(r[k]) * len(piv.get(j, R.zero)) > cap
            for r in hit
            for j in set(r) | set(piv)
        ):
            return None
        for r in hit:
            a, c = piv[k], r[k]
            work.charge(sum(len(a) * len(v) for v in r.values()) + sum(len(c) * len(v) for v in piv.values()))
            for j in set(r) | set(piv):
                v = a * r.get(j, R.zero) - c * piv.get(j, R.zero)
                if v:
                    r[j] = v
                else:
                    r.pop(j, None)
            # the content of the row divides out
            g = R.zero
            for v in r.values():
                g = v if not g else g.gcd(v)
                if g.is_ground:
                    break
            if not g.is_ground:
                for j in r:
                    r[j] = r[j].exquo(g)
        done.add(i)
        pivots[k] = i
    return {k: spy.cancel(rows[i].get(n, R.zero).as_expr() / rows[i][k].as_expr()) for k, i in pivots.items()}


def _det_at(A, rng):
    """The determinant of A at a random rational point, zero also at a pole; a nonzero value proves A invertible."""
    syms = sorted(set().union(*[e.free_symbols for e in A]), key=str)
    pt = {s: spy.Rational(rng.randint(2, 10**4), rng.randint(2, 10**4)) for s in syms}
    try:
        M = A.xreplace(pt).applyfunc(spy.cancel)
    except ZeroDivisionError:
        return 0
    if any(not v.is_Rational for v in M):
        return 0
    return M.det()


def _exchange(hb, cs, fixed, inside, pos, rng, free, rest=()):
    """{symbol: value} of the solution of the balances `hb` for coordinates of `cs`, then resting values of `rest`, or
    None."""
    syms = set().union(*[e.free_symbols for e in hb])
    lin = [
        p
        for p in sorted(set(cs) | set(rest), key=str)
        if p in syms
        and p not in inside
        and str(p) not in fixed
        and all(spy.Poly(e, p).degree() <= 1 for e in hb if p in e.free_symbols)
    ]
    if len(lin) < len(hb):
        return None
    nb = {p: sum(p in e.free_symbols for e in hb) for p in lin}
    # the pairs of unknowns sharing a term of a balance
    pairs = set()
    for e in hb:
        for m in spy.Poly(e, *lin).monoms():
            on = [lin[a] for a, k in enumerate(m) if k]
            pairs.update((a, b) for a in on for b in on if a != b)
    pt = {s: spy.Integer(rng.randint(2, 10**6)) for s in syms}
    prime = 2**61 - 1

    def at(e):
        v = spy.Rational(e.xreplace(pt))
        return int(v.p) * pow(int(v.q), -1, prime) % prime

    col = {p: [at(spy.diff(e, p)) for e in hb] for p in lin}
    partners = {p: {b for a, b in pairs if a == p} for p in lin}
    for key in (
        lambda p: (p in rest, pos is None or str(p) in pos, nb[p], str(p)),
        lambda p: (p in rest, nb[p], pos is None or str(p) in pos, str(p)),
        lambda p: (p not in rest, pos is None or str(p) in pos, nb[p], str(p)),
    ):
        # an unknown that blocks others by a shared term, or a coordinate whose value in the parametrization does not
        # move with the resting values, is left out in the next round
        banned = set()
        for _ in range(len(lin) + 1):
            pick, basis = [], []
            for p in sorted(lin, key=key):
                if p in banned or partners[p] & set(pick):
                    continue
                v = _reduce_row(list(col[p]), basis, prime)
                if v is None:
                    continue
                basis.append(v)
                pick.append(p)
                if len(pick) == len(hb):
                    break
            if len(pick) < len(hb):
                block = [p for p in pick if partners[p] - banned]
                if not block:
                    break
                banned.add(max(block, key=lambda p: (len(partners[p] - banned), str(p))))
                continue
            exch = _solve_linear(hb, pick, rng)
            if exch is None:
                break
            stuck = _dominant(exch, [p for p in pick if p not in rest], [r for r in free if r not in exch], rng)
            if not stuck:
                return exch
            banned |= stuck
    return None


def _dominant(exch, coords, free, rng):
    """Coordinates in `coords` whose Jacobian rows in `free` depend on earlier rows at a random point; all of
    `coords` if the point is a pole or `free` is empty."""
    if not coords:
        return set()
    syms = set().union(*[v.free_symbols for v in exch.values()]) | set(free)
    pt = {s: spy.Rational(rng.randint(2, 10**4), rng.randint(2, 10**4)) for s in syms}
    try:
        J = spy.Matrix([[spy.cancel(spy.diff(exch[p], r).xreplace(pt)) for r in free] for p in coords])
    except ZeroDivisionError:
        return set(coords)
    if not free:
        return set(coords)
    piv = J.T.rref()[1]
    return {p for i, p in enumerate(coords) if i not in piv}


def _reduce_row(v, basis, prime):
    """`v` reduced by the echelon rows `basis` modulo `prime`, leading entry one; None where `v` is in their span."""
    for b in basis:
        j = next(i for i, c in enumerate(b) if c)
        if v[j]:
            f = v[j]
            v = [(x - f * y) % prime for x, y in zip(v, b)]
    j = next((i for i, c in enumerate(v) if c), None)
    if j is None:
        return None
    inv = pow(v[j], -1, prime)
    return [x * inv % prime for x in v]


def _triangular(bal, unknowns):
    """{state: value} of the solution of the balances one at a time, each linear in the only remaining unknown, or
    None."""
    sol, todo = {}, dict(bal)
    while todo:
        hit = None
        for x, e in todo.items():
            e = spy.together(e.xreplace(sol))
            left = [u for u in unknowns if u not in sol and e.has(u)]
            if len(left) == 1 and spy.Poly(spy.fraction(e)[0], left[0]).degree() == 1:
                hit = (x, left[0], spy.fraction(e)[0])
                break
        if hit is None:
            return None if set(unknowns) - set(sol) else sol
        x, u, num = hit
        P = spy.Poly(num, u)
        sol[u] = -P.coeff_monomial(1) / P.coeff_monomial(u)
        del todo[x]
    return sol if not set(unknowns) - set(sol) else None


def rest_chart(odes, observables, inputs, coords, positive, fixed=(), events=(), trafo=None):
    """{"odes", "observables", "trafo", "events", "exchanged", "rest", "positive", "coordinates"}: the model on the
    resting set in the steady-state parametrization where the resting value R_x of each state x inside a
    transcendental term is a coordinate and a coordinate p, entering a balance linearly, is the solution of the
    balances. A ValueError states the reason where no such parametrization is obtained."""
    rng = random.Random("rest chart")
    # the trafo of the parameters, a section of a reduction, is applied first
    tp = {spy.Symbol(k): model_sympify(str(v)) for k, v in (trafo or {}).items()}
    f = {spy.Symbol(x): model_sympify(str(v)).xreplace(tp) for x, v in odes.items()}
    g = {y: model_sympify(str(v)).xreplace(tp) for y, v in observables.items()}
    events = [{**ev, "value": _str(model_sympify(str(ev["value"])).xreplace(tp))} for ev in events or []]
    ins = {spy.Symbol(u) for u in inputs}
    cs = {spy.Symbol(c) for c in coords} - set(f)
    rhs = {x: e.xreplace({u: spy.Integer(0) for u in ins}) for x, e in f.items()}
    start = {x: spy.Integer(0) for x in f if x in ins}
    for x, e in rhs.items():
        if x not in start and (str(x) in coords or e == 0):
            start[x] = x
    U = [x for x in f if x not in start]
    H = sorted({s for x in U for a in _atoms(rhs[x]) for s in a.free_symbols & set(U)}, key=str)
    if not H:
        raise ValueError("no resting state lies inside a transcendental term")
    taken = {str(s) for e in list(f.values()) + list(g.values()) for s in e.free_symbols} | {str(x) for x in f}
    R = {x: _fresh(f"si_{x}_rest", taken) for x in H}
    held = {**start, **R}
    dummies = {}

    def flat(e):
        # each transcendental term at rest is one symbol, with the term at the resting values
        e = e.xreplace(held)
        for a in sorted(_atoms(e), key=lambda a: -spy.count_ops(a)):
            if a.free_symbols & set(U):
                raise ValueError(f"{_str(a)} reads a resting state that no transcendental term determines")
            d = dummies.setdefault(a, spy.Dummy("w"))
            e = e.xreplace({a: d})
        return e

    bal = {x: flat(spy.together(rhs[x])) for x in U}
    if any(_atoms(e) for e in bal.values()):
        raise ValueError("a transcendental term at rest is nested")
    rest = [x for x in U if x not in H]
    sol = _triangular({x: bal[x] for x in rest}, rest)
    if sol is None:
        raise ValueError("the balances of " + ", ".join(map(str, rest)) + " are not solved one by one")
    hb = [spy.fraction(spy.together(bal[x].xreplace(sol)))[0] for x in H]
    pos = None if positive is True else {str(p) for p in (positive or ())}
    inside = {s for a in dummies for s in a.free_symbols}

    exch = _exchange(hb, cs, fixed, inside, pos, rng, list(R.values()))
    if exch is None:
        raise ValueError(
            "no coordinates enter the balances of " + ", ".join(map(str, H)) + " linearly with an "
            "invertible coefficient matrix"
        )
    back = {d: a.xreplace(held) for a, d in dummies.items()}
    exch = {p: v.xreplace(back) for p, v in exch.items()}
    sol = {x: v.xreplace(exch).xreplace(back) for x, v in sol.items()}

    def sub(e):
        return model_sympify(str(e)).xreplace(exch)

    trafo = {str(x): _str(v) for x, v in {**start, **R, **sol}.items()}
    trafo = {k: _str(sub(v)) for k, v in trafo.items()}
    new_pos = positive
    if pos is not None:
        new_pos = sorted((pos - {str(p) for p in exch}) | {str(R[x]) for x in H if str(x) in pos})
    evs = []
    for ev in events or []:
        if spy.Symbol(ev["var"]) in inside or spy.Symbol(ev["var"]) in H:
            raise ValueError(f"an event changes {ev['var']}, read by a transcendental term")
        evs.append({**ev, "value": _str(sub(ev["value"]))})
    return {
        "odes": {str(x): _str(sub(v)) for x, v in f.items()},
        "observables": {y: _str(sub(v)) for y, v in g.items()},
        "trafo": trafo,
        "events": evs,
        "exchanged": {str(p): _str(v) for p, v in exch.items()},
        "rest": {str(x): str(r) for x, r in R.items()},
        "positive": new_pos,
        "coordinates": [c for c in coords if spy.Symbol(c) not in exch] + [str(R[x]) for x in H],
    }


def rest_exchange(balances, coords, fixed=(), positive=True, stages=None):
    """(free, {coordinate: value}, {resting value: value}) for balances with no closed form in the states: the
    resting values, the keys of `balances` ({resting value: balance at rest}), are new coordinates, and as many
    coordinates and resting values entering the balances linearly, with a coefficient matrix invertible at a random
    point, are solved from them (_exchange); `free` lists the remaining resting values. With `stages`, lists of resting
    values whose balances depend only on those of earlier stages, the stages are solved successively after substitution
    of the values obtained before; no stage is solved for a coordinate that occurs in these values. The result is
    accepted where the Jacobian of all coordinates solved in the free resting values has full rank (_dominant). A
    ValueError where no such unknowns exist or a balance after the substitution exceeds the cap rest_terms."""
    rng = random.Random("rest exchange")
    R = list(balances)
    cs = {spy.Symbol(c) for c in coords} - set(R)
    pos = None if positive is True else {str(p) for p in (positive or ())}
    cap = work.CAPS["rest_terms"]
    exch = {}
    for stage in stages or [R]:
        hb = []
        for r in stage:
            num = spy.fraction(spy.together(balances[r].xreplace(exch)))[0]
            if len(spy.Add.make_args(spy.expand(num))) > cap:
                raise ValueError(f"a balance at rest is past the cap rest_terms of {cap}")
            hb.append(num)
        read = set().union(*[v.free_symbols for v in exch.values()])
        got = _exchange(hb, cs - set(exch) - read, fixed, set(), pos, rng, stage, stage)
        if got is None:
            raise ValueError(
                "no coordinates enter the balances of "
                + ", ".join(sorted(str(r) for r in stage))
                + " linearly with an invertible coefficient matrix"
            )
        exch = {p: v.xreplace(got) for p, v in exch.items()}
        exch.update(got)
    solved = {r: exch.pop(r) for r in R if r in exch}
    free = [r for r in R if r not in solved]
    if stages and len(stages) > 1 and _dominant(exch, list(exch), free, rng):
        raise ValueError("the coordinates solved from the balances at rest do not reach generic values")
    return free, exch, solved


def _half_powers(e):
    """The subexpressions b^(k/2) of `e` with k odd."""
    return [a for a in spy.preorder_traversal(e) if a.is_Pow and a.exp.is_Rational and a.exp.q == 2]


def _reduce(E, w, P):
    """(a, b) with E = a + b w modulo w^2 - P, E a polynomial in w."""
    q = spy.Poly(spy.expand(E), w).rem(spy.Poly(w**2 - P, w))
    return q.coeff_monomial(1), q.coeff_monomial(w)


def root_chart(parts, coords, positive=True, fixed=()):
    """{"rest", "exchanged", "kind", "root"} where the starts contain the square root w of one polynomial P of the
    coordinates: the start R of one state is a new coordinate, and a coordinate p of degree one in the factor of the
    relation of R and P that the start satisfies is solved from it. In the starts of `parts` the root is replaced by
    w as a rational function of R and the coordinates. None where no start contains a root; a ValueError where the roots
    are not of this form or no such coordinate exists. A count of one in this parametrization is one for the model:
    the map from the coordinates to it is injective, p being rational in it (docs/method/global.rst)."""
    cs = {spy.Symbol(c) for c in coords}
    starts = [seg["ic"] for part in parts for seg in part["segments"][:1] if seg.get("ic")]
    exprs = [(ic, k, model_sympify(str(v))) for ic in starts for k, v in ic.items() if v is not None]
    pows = [a for _, _, e in exprs for a in _half_powers(e)]
    if not pows:
        return None
    rads = {spy.expand(a.base) for a in pows}
    if len(rads) > 1:
        raise ValueError("discrete() handles starts with the square root of one polynomial of the coordinates")
    P = rads.pop()
    if not P.free_symbols <= cs or not P.is_polynomial(*sorted(P.free_symbols, key=str)):
        raise ValueError(f"discrete() handles square roots of polynomials of the coordinates, not of {_str(P)}")
    w = spy.Dummy("w")

    def in_w(e):
        return e.replace(
            lambda a: a.is_Pow and a.exp.is_Rational and a.exp.q == 2 and spy.expand(a.base) == P,
            lambda a: w ** int(2 * a.exp),
        )

    # the start of least size that depends on the root
    best = None
    for _, k, e in sorted(exprs, key=lambda t: spy.count_ops(t[2])):
        N, D = spy.fraction(spy.together(in_w(e)))
        (a, b), (c, d) = _reduce(N, w, P), _reduce(D, w, P)
        if b != 0 or d != 0:
            best = (k, e, a, b, c, d)
            break
    if best is None:
        return None
    k, e, a, b, c, d = best
    taken = {str(s) for _, _, x in exprs for s in x.free_symbols} | set(coords) | {kk for _, kk, _ in exprs}
    R = _fresh(f"si_{k}_start", taken)
    # w = (a - R c) / (R d - b); the factor of (a - R c)^2 - P (R d - b)^2 that the start satisfies
    Q = spy.expand((a - R * c) ** 2 - P * (R * d - b) ** 2)
    at = spy.together(in_w(e))
    F = None
    for f, _ in factor_list(Q)[1]:
        if R not in f.free_symbols:
            continue
        num = spy.fraction(spy.together(f.xreplace({R: at})))[0]
        if _reduce(spy.expand(num), w, P) == (0, 0):
            F = f
            break
    if F is None:
        raise ValueError("discrete(): no factor of the relation of the start and the root vanishes at the start")
    pos = None if positive is True else {str(p) for p in (positive or ())}
    cand = [p for p in sorted(F.free_symbols & cs, key=str) if str(p) not in fixed and spy.Poly(F, p).degree() == 1]
    if not cand:
        raise ValueError(f"discrete(): no coordinate enters the relation of the start of {k} and the root linearly")
    p = sorted(cand, key=lambda q: (pos is not None and str(q) not in pos, spy.count_ops(F.coeff(q)), str(q)))[0]
    L = spy.Poly(F, p)
    value = spy.cancel(-L.coeff_monomial(1) / L.coeff_monomial(p))
    root = (a - R * c) / (R * d - b)
    for ic, kk, x in exprs:
        if kk == k and x != e and in_w(x) != x:
            raise ValueError(f"discrete() needs the start of {k} with the root alike in every condition")
        if kk == k and x == e:
            ic[kk] = str(R)
        elif in_w(x) != x:
            ic[kk] = _str(spy.cancel(in_w(x).xreplace({w: root})))
    return {"rest": {k: str(R)}, "exchanged": {p: value}, "kind": "root", "root": _str(spy.sqrt(P))}
