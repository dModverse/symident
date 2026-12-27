"""Square polynomial systems over GF(p) through one tear variable: given the tear variable, the other
variables are determined by linear steps, and the remaining balances are univariate in the tear variable."""

import flint
import numpy as np

from .. import session
from .irreducible import factor_degrees

# evaluation points of the residual past which the solve gives up
_TEAR_POINTS_CAP = 4096
# points held out of the reconstruction to check it
_TEAR_CHECK = 6


def _degrees(dps):
    """Per polynomial, the variables it contains with their highest exponent."""
    out = []
    for d in dps:
        dg = {}
        for m in d:
            for i, e in enumerate(m):
                if e > dg.get(i, 0):
                    dg[i] = e
        out.append(dg)
    return out


def _match(eqs, vs, reads):
    """A matching of every variable of `vs` to an equation of `eqs` that contains it, {var: eq}; None if none exists."""
    match = {}

    def augment(i, seen):
        for j in eqs:
            if i in reads[j] and j not in seen:
                seen.add(j)
                if j not in match or augment(match[j], seen):
                    match[j] = i
                    return True
        return False

    for i in vs:
        if not augment(i, set()):
            return None
    return {i: j for j, i in match.items()}


def _plan(dps, nv, tear, degs=None):
    """Solve order for a given value of the variable `tear`: (steps, (eqs, vars), residuals) or None."""
    degs = degs or _degrees(dps)
    known, used, steps = {tear}, set(), []
    progress = True
    while progress:
        progress = False
        for j, dg in enumerate(degs):
            if j in used:
                continue
            unknown = [i for i in dg if i not in known]
            if len(unknown) == 1 and dg[unknown[0]] == 1:
                steps.append((j, unknown[0]))
                used.add(j)
                known.add(unknown[0])
                progress = True
    rest = [i for i in range(nv) if i not in known]
    left = [j for j in range(len(dps)) if j not in used]
    block = ([], [])
    if rest:
        lin = [j for j in left if all(sum(m[i] for i in rest) <= 1 for m in dps[j])]
        match = _match(lin, rest, [set(dg) for dg in degs])
        if match is None:
            return None
        block = ([match[i] for i in rest], rest)
        left = [j for j in left if j not in set(block[0])]
    if not left:
        return None
    return steps, block, left


def tear_plan(dps, nv):
    """A tear variable and the solve order of _plan, (tear, plan), with the smallest linear block, or None."""
    degs = _degrees(dps)
    best = None
    for t in range(nv):
        pl = _plan(dps, nv, t, degs)
        if pl is not None and (best is None or len(pl[1][1]) < len(best[1][1][1])):
            best = (t, pl)
    return best


def _inv(a, p):
    """Elementwise inverse mod p of the int64 array a (zero maps to zero)."""
    out = np.ones_like(a)
    base = a % p
    e = p - 2
    while e:
        if e & 1:
            out = out * base % p
        base = base * base % p
        e >>= 1
    return out


class _Compiled:
    """The polynomials as term lists for evaluation at many points at once."""

    def __init__(self, dps, p):
        self.p = p
        self.terms = [[(c % p, tuple((i, e) for i, e in enumerate(m) if e)) for m, c in d.items()] for d in dps]

    def _mono(self, ve, vals, ones, skip=None):
        out = None
        for i, e in ve:
            if i == skip:
                continue
            x = vals[i][e]
            out = x if out is None else out * x % self.p
        return ones if out is None else out

    def value(self, j, vals, ones):
        acc = np.zeros_like(ones)
        for c, ve in self.terms[j]:
            acc = (acc + c * self._mono(ve, vals, ones) % self.p) % self.p
        return acc

    def linear(self, j, vs, vals, ones):
        """Coefficients of the variables `vs` and the part independent of them, for polynomial j linear in `vs`."""
        pos = {v: k for k, v in enumerate(vs)}
        coef = [np.zeros_like(ones) for _ in vs]
        rest = np.zeros_like(ones)
        for c, ve in self.terms[j]:
            hit = [i for i, _ in ve if i in pos]
            if hit:
                k = pos[hit[0]]
                coef[k] = (coef[k] + c * self._mono(ve, vals, ones, hit[0]) % self.p) % self.p
            else:
                rest = (rest + c * self._mono(ve, vals, ones) % self.p) % self.p
        return coef, rest


def _powers(x, top, p):
    out = [np.ones_like(x), x]
    for _ in range(top - 1):
        out.append(out[-1] * x % p)
    return out


def _evaluate(comp, plan, tear, nv, ts, top):
    """Values of all variables and residuals at tear values `ts`, and a mask of the points where every step is
    defined."""
    p = comp.p
    steps, (beqs, bvars), left = plan
    ones = np.ones(len(ts), dtype=np.int64)
    ok = np.ones(len(ts), dtype=bool)
    vals = [None] * nv
    vals[tear] = _powers(np.asarray(ts, dtype=np.int64) % p, top[tear], p)
    for j, v in steps:
        (a,), b = comp.linear(j, [v], vals, ones)
        ok &= a != 0
        vals[v] = _powers((-b) % p * _inv(a, p) % p, top[v], p)
    if bvars:
        rows = [comp.linear(j, bvars, vals, ones) for j in beqs]
        sol = np.zeros((len(bvars), len(ts)), dtype=np.int64)
        for k in range(len(ts)):
            if not ok[k]:
                continue
            A = flint.nmod_mat([[int(c[k]) for c in coef] for coef, _ in rows], p)
            rhs = flint.nmod_mat([[int(-r[k]) % p] for _, r in rows], p)
            try:
                x = A.solve(rhs)
            except ZeroDivisionError:
                ok[k] = False
                continue
            for r in range(len(bvars)):
                sol[r, k] = int(x[r, 0])
        for r, v in enumerate(bvars):
            vals[v] = _powers(sol[r], top[v], p)
    res = [comp.value(j, vals, ones) for j in left]
    return vals, res, ok


def interpolate(xs, ys, p):
    """The nmod_poly through the points at distinct `xs` and the product of (x - x_i), over GF(p)."""
    x = flint.nmod_poly([0, 1], p)
    M = flint.nmod_poly([1], p)
    for a in xs:
        M *= x - a
    dM = M.derivative()
    P = flint.nmod_poly([0], p)
    for a, y in zip(xs, ys):
        if y:
            L = M // (x - a)
            P += L * (int(y) * pow(int(dM(a)), p - 2, p) % p)
    return P, M


def _reconstruct(xs, ys, p):
    """N/D with deg N + deg D < len(xs) through the points, by the half extended Euclid on (M, P)."""
    P, M = interpolate(xs, ys, p)
    r0, r1 = M, P
    u0, u1 = flint.nmod_poly([0], p), flint.nmod_poly([1], p)
    half = len(xs) // 2
    while not r1.is_zero() and r1.degree() >= half:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        u0, u1 = u1, u0 - q * u1
    return r1, u1


def solve_torn(dps, nv, p):
    """(roots, tear, degree, pattern): the roots over GF(p) of the square system `dps` with no variable zero, as
    value lists, each solving every polynomial of `dps`, the tear variable, the degree of the eliminant in it and the
    degrees of the factors of the eliminant over GF(p); None without a tear plan or if the cap is exceeded."""
    found = tear_plan(dps, nv)
    if found is None:
        return None
    tear, plan = found
    comp = _Compiled(dps, p)
    top = [max([m[i] for d in dps for m in d] + [1]) for i in range(nv)]
    rng = session.current().rng("tearing", p)
    xs, ys = [], []
    n = 32
    while n <= _TEAR_POINTS_CAP:
        # distinct points: the interpolation divides by the differences of the points
        seen, ts = set(xs), []
        while len(ts) < n - len(xs) + _TEAR_CHECK and len(seen) < p - 1:
            t = rng.randrange(1, p)
            if t not in seen:
                seen.add(t)
                ts.append(t)
        _, res, ok = _evaluate(comp, plan, tear, nv, ts, top)
        r = res[0]
        pts = [(t, int(r[k])) for k, t in enumerate(ts) if ok[k]]
        check, pts = pts[:_TEAR_CHECK], pts[_TEAR_CHECK:]
        xs += [t for t, _ in pts]
        ys += [y for _, y in pts]
        N, D = _reconstruct(xs, ys, p)
        if all(int(D(t)) and int(N(t)) * pow(int(D(t)), p - 2, p) % p == y for t, y in check):
            return _roots(comp, plan, tear, nv, N, top, dps), tear, N.degree(), factor_degrees(N)
        n *= 2
    return None


def _roots(comp, plan, tear, nv, N, top, dps):
    p = comp.p
    if N.is_zero():
        return []
    ts = [int(r) for r, _ in N.roots() if int(r)]
    if not ts:
        return []
    vals, _, ok = _evaluate(comp, plan, tear, nv, ts, top)
    out = []
    for k in range(len(ts)):
        if not ok[k]:
            continue
        x = [int(vals[i][1][k]) for i in range(nv)]
        if all(x) and all(_value(d, x, p) == 0 for d in dps):
            out.append(x)
    return out


def _value(d, x, p):
    acc = 0
    for m, c in d.items():
        t = c
        for i, e in enumerate(m):
            if e:
                t = t * pow(x[i], e, p) % p
        acc = (acc + t) % p
    return acc
