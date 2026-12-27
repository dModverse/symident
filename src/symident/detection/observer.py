"""Counts of the fiber by observer forms (docs/method/global.rst, "Observer forms"): the unknowns are the coordinates
and a small number of constants derived from them, never the Taylor coefficients of the states."""

import itertools
import math
import time
from fractions import Fraction

import flint
import sympy as spy

from .. import session
from ..errors import LimitError, RouteError
from ..gfp import PRIMES
from ..sym.factor import factor_list
from ..sym.tearing import interpolate
from . import work

# the units added one at a time before the count gives up
_MAX_UNITS = 64


class _CapError(LimitError):
    """A step exceeds the cap in work.CAPS."""


# ---- the units ----------------------------------------------------------------------------------


def _exact(e, known):
    """A model expression with the known symbols replaced by their values."""
    from ..sym.parse import model_sympify

    return model_sympify(str(e)).xreplace(known) if not isinstance(e, spy.Basic) else e.xreplace(known)


def unit_model(u):
    """(states, right-hand sides, outputs, starts) of a unit (a Series of one condition and one segment) as sympy
    expressions in the states and the coordinates of the unit; a start is None where it is free."""
    seg = u.raw_parts[0]["segments"][0]
    st = list(u.parts[0]["st"])
    F = [_exact(seg["f"][str(x)], u.known) for x in st]
    G = [_exact(v, u.known) for v in seg["g"].values()]
    x0 = [None if v is None else _exact(v, u.known) for v, _, _ in u.parts[0]["segs"][0]["x0"]]
    return st, F, G, x0


def linear_form(u):
    """{"M", "outs", "x0"} of a unit with right-hand sides affine in the states, a start that is no free start and
    outputs c L^e with L a linear form in the states and 1; for any other unit the reason as text. M acts on the
    states, extended by a last entry 1 where an affine term occurs; each output is (c, L, e)."""
    if u.inputs or u.start_powers:
        return "unknown inputs or a free power of a state at 0"
    seg = u.parts[0]["segs"][0]
    if seg.get("free") or seg.get("on") is not None:
        return "a free start"
    if len(u.parts[0]["st"]) > work.cap("observer_states"):
        return f"more than {work.cap('observer_states')} states"
    st, F, G, x0 = unit_model(u)
    if any(v is None for v in x0):
        return "a free start"
    S = set(st)
    rows, affine = [], False
    for f in F:
        # term by term: a dense polynomial in all the states is slow to form
        coef = {x: spy.Integer(0) for x in st}
        coef[1] = spy.Integer(0)
        for t in spy.Add.make_args(spy.expand(f)):
            c, shape = t.as_independent(*st, as_Add=False)
            if shape != 1 and shape not in S:
                return "a right-hand side that is not affine in the states"
            coef[shape] += c
        row = [spy.cancel(coef[x]) for x in st]
        c = spy.cancel(coef[1])
        affine = affine or c != 0
        rows.append(row + [c])
    n = len(st)
    N = n + 1 if affine else n
    M = [r[:N] for r in rows] + ([[spy.Integer(0)] * N] if affine else [])
    outs = []
    for g in G:
        num, den = spy.fraction(spy.cancel(spy.together(g)))
        if den.free_symbols & S:
            return "an output with a state in a denominator"
        c, fac = factor_list(num, *st)
        lin = [(q, e) for q, e in fac if q.free_symbols & S]
        if len(lin) != 1 or spy.Poly(lin[0][0], *st).total_degree() != 1:
            return "an output that is no power of a linear form in the states"
        q, e = lin[0]
        rest = spy.Mul(*[q_**e_ for q_, e_ in fac if not q_.free_symbols & S])
        Q = spy.Poly(q, *st)
        L = [Q.coeff_monomial(x) for x in st]
        if Q.coeff_monomial(1) != 0:
            if not affine:
                N += 1
                M = [r + [spy.Integer(0)] for r in M] + [[spy.Integer(0)] * N]
                affine = True
            L.append(Q.coeff_monomial(1))
        elif affine:
            L.append(spy.Integer(0))
        outs.append((spy.cancel(c * rest / den), L, e))
    # a constant first met in a later output widens the forms before it
    outs = [(c, L + [spy.Integer(0)] * (N - len(L)), e) for c, L, e in outs]
    start = list(x0) + ([spy.Integer(1)] if affine else [])
    return {"M": M, "outs": outs, "x0": start, "states": st}


# ---- sparse rows -----------------------------------------------------------------------------------


def _num(c, p):
    """A Fraction or an fmpq as an integer modulo p (p > 0) or a Fraction (p = 0)."""
    c = Fraction(int(c.numerator), int(c.denominator)) if not isinstance(c, Fraction) else c
    if not p:
        return c
    return c.numerator % p * pow(c.denominator % p, -1, p) % p


def _from_flint(P, p):
    """An fmpq_mpoly as a sparse polynomial {((variable, exponent), ...): coefficient}, modulo p unless p is 0."""
    out = {}
    for m, c in P.to_dict().items():
        v = _num(c, p)
        if v:
            out[tuple((i, e) for i, e in enumerate(m) if e)] = v
    return out


def _add(a, b, s=1, p=0):
    return _add_to(dict(a), b, s, p)


def _add_to(out, b, s=1, p=0):
    """Add s b to the polynomial `out` in place and return it."""
    for m, c in b.items():
        v = out.get(m, 0) + s * c
        v = v % p if p else v
        if v:
            out[m] = v
        else:
            out.pop(m, None)
    return out


def _deg(P):
    return max((sum(e for _, e in m) for m in P), default=0)


def _ev_dict(d, vals, p):
    """The value of a polynomial {exponents: Fraction} at `vals`, modulo p or over Q."""
    acc = 0 if p else Fraction(0)
    for m, c in d.items():
        t = _num(c, p)
        for x, e in zip(vals, m):
            if e:
                t = t * pow(x, e, p) % p if p else t * x**e
        acc = (acc + t) % p if p else acc + t
    return acc


def _ms(P, names):
    """A sparse polynomial with integer coefficients as msolve input."""
    out = []
    for mm, c in P.items():
        mono = "*".join(names[v] + (f"^{e}" if e > 1 else "") for v, e in mm)
        out.append(f"{c}*{mono}" if mono else f"{c}")
    return "+".join(out).replace("+-", "-") or "0"


def _clear(P):
    """P scaled over Q to coprime integer coefficients."""
    L = math.lcm(*[Fraction(c).denominator for c in P.values()]) if P else 1
    out = {m: int(Fraction(c) * L) for m, c in P.items()}
    g = math.gcd(*out.values()) if out else 1
    return {m: c // g for m, c in out.items()} if g > 1 else out


def _scaled(P, vals):
    """P with every unknown v replaced by vals[v] v (v where vals[v] is zero), over Q."""
    out = {}
    for m, c in P.items():
        for v, e in m:
            c = c * (vals[v] or 1) ** int(e)
        out[m] = c
    return out


# ---- the linear route ---------------------------------------------------------------------------


class _Rates:
    """Unknowns of a joint system: the coordinates first, then the rates, one per distinct function, and the zetas in
    the order of occurrence."""

    def __init__(self, cs):
        self.cs = list(cs)
        self.names = [f"si_o{i}" for i in range(len(cs))]
        self.rates = []
        self.key = {}
        self.kind = ["coord"] * len(cs)

    def var(self, kind):
        self.names.append(f"si_{kind[0]}{len(self.names)}")
        self.kind.append(kind)
        return len(self.names) - 1

    def poly(self, e):
        """A rational function of the coordinates as a sparse polynomial over Q in the unknowns: a number, plus or
        minus a coordinate, or a rate coordinate shared by every entry with the same function or the negative of it."""
        from .discrete import _dict

        e = spy.cancel(e)
        if e.is_number:
            r = spy.Rational(e)
            return {(): Fraction(int(r.p), int(r.q))} if r else {}
        if e in self.cs:
            return {((self.cs.index(e), 1),): Fraction(1)}
        if -e in self.cs:
            return {((self.cs.index(-e), 1),): Fraction(-1)}
        for s, k in ((1, e), (-1, -e)):
            if k in self.key:
                return {((self.key[k], 1),): Fraction(s)}
        num, den = spy.fraction(e)
        v = self.var("rate")
        self.key[e] = v
        self.rates.append(
            {"var": v, "num": _dict(spy.expand(num), self.cs), "den": _dict(spy.expand(den), self.cs), "den_expr": den}
        )
        return {((v, 1),): Fraction(1)}


def _matrix(lin, R):
    """Entries of M as sparse polynomials in the unknowns; the diagonal entry of a zero-sum column is the negative sum
    of the others."""
    M = lin["M"]
    N, n = len(M), len(lin["states"])
    out = [[None] * N for _ in range(N)]
    for i in range(N):
        for j in range(N):
            if i != j or j >= n:
                out[i][j] = R.poly(M[i][j])
    for j in range(n):
        off = spy.Add(*[M[i][j] for i in range(n) if i != j])
        if spy.cancel(M[j][j] + off) == 0:
            acc = {}
            for i in range(n):
                if i != j:
                    acc = _add(acc, out[i][j], -1)
            out[j][j] = acc
        else:
            out[j][j] = R.poly(M[j][j])
    return out


class _Poly:
    """Sparse polynomials over Q as fmpq_mpoly in a fixed number of unknowns, the number of terms limited by a meter."""

    def __init__(self, nvars, meter):
        self.ctx = flint.fmpq_mpoly_ctx.get([f"v{i}" for i in range(nvars)], ordering="degrevlex")
        self.meter = meter
        self.zero = self.ctx.from_dict({})

    def of(self, P):
        n = len(self.ctx.gens())
        d = {}
        for m, c in P.items():
            e = [0] * n
            for v, k in m:
                e[v] = k
            d[tuple(e)] = flint.fmpq(c.numerator, c.denominator)
        return self.ctx.from_dict(d)

    def spend(self, P):
        if self.meter.spend(len(P)):
            raise _CapError(self.meter.reason())
        if work.address_space_low():
            raise _CapError("the polynomials reached the address space limit of the process")
        return P


def _charpoly(A, T):
    """Coefficients c_1, ..., c_N of det(s - A) by Faddeev and LeVerrier, without division by a polynomial."""
    N = len(A)
    Mk = [[T.zero + (1 if i == j else 0) for j in range(N)] for i in range(N)]
    cs = []
    for k in range(1, N + 1):
        AM = [
            [
                T.spend(sum((A[i][l] * Mk[l][j] for l in range(N) if A[i][l] != 0 and Mk[l][j] != 0), T.zero))
                for j in range(N)
            ]
            for i in range(N)
        ]
        ck = T.spend(-sum((AM[i][i] for i in range(N)), T.zero) / k)
        cs.append(ck)
        Mk = [[AM[i][j] + (ck if i == j else 0) for j in range(N)] for i in range(N)]
    return cs


def _jets(A, L, x0, T, n):
    """L A^k x0 for k < n as polynomials."""
    N = len(A)
    v, out = list(x0), []
    for _ in range(n):
        out.append(T.spend(sum((L[i] * v[i] for i in range(N) if L[i] != 0 and v[i] != 0), T.zero)))
        v = [T.spend(sum((A[i][j] * v[j] for j in range(N) if A[i][j] != 0 and v[j] != 0), T.zero)) for i in range(N)]
    return out


class _NotLinearError(ValueError):
    """A unit that does not have the linear form required by linear_form()."""


class LinearUnits:
    """The rows of the linear units of a model in the unknowns of _Rates, at any point modulo p or over Q, with a
    bound on the degree of each row in theta and the unknowns."""

    def __init__(self, units, cs, meter):
        self.R = R = _Rates(cs)
        self.units = []
        for u in units:
            lin = linear_form(u)
            if isinstance(lin, str):
                raise _NotLinearError(lin)
            M = _matrix(lin, R)
            outs = []
            for c, L, e in lin["outs"]:
                cp = R.poly(c)
                # an output that is a fixed multiple of a linear form needs no unknown zeta
                z = None if (e == 1 and list(cp) in ([()], [])) else R.var("zeta")
                outs.append({"c": cp, "L": [R.poly(v) for v in L], "e": e, "zeta": z})
            self.units.append({"M": M, "x0": [R.poly(v) for v in lin["x0"]], "outs": outs, "N": len(M)})
        T = _Poly(len(R.names), meter)
        for un in self.units:
            A = [[T.of(P) for P in row] for row in un["M"]]
            un["cpoly"] = [_from_flint(c, 0) for c in _charpoly(A, T)]
            X = [T.of(P) for P in un["x0"]]
            for o in un["outs"]:
                o["jets"] = [_from_flint(J, 0) for J in _jets(A, [T.of(P) for P in o["L"]], X, T, un["N"])]
                polys = [x for row in un["M"] for x in row] + o["L"] + un["x0"]
                o["vars"] = sorted({v for P in polys for m in P for v, _ in m})
        # the degree in theta of every unknown but zeta: a coordinate (1, 0), a rate (numerator, denominator), and
        # the irreducible factors of the denominators with their multiplicities
        self.dth = {i: (1, 0) for i in range(len(R.cs))}
        self.fac, self.fdeg = {i: {} for i in range(len(R.cs))}, {}
        gens = [spy.Symbol(str(c)) for c in R.cs]
        for r in R.rates:
            self.dth[r["var"]] = (max(sum(m) for m in r["num"]), max((sum(m) for m in r["den"]), default=0))
            _, fl = factor_list(r["den_expr"], *gens)
            self.fac[r["var"]] = {}
            for f, e in fl:
                key = spy.srepr(spy.Poly(f, *gens).monic().as_expr())
                self.fdeg[key] = spy.Poly(f, *gens).total_degree()
                self.fac[r["var"]][key] = e

    def _data_degree(self, vs, s):
        """(deg B, bound) for data of degree at most s in `vs`: B clears the denominators, bound limits the degree of B
        times the data."""
        top = {}
        for v in vs:
            for f, e in self.fac.get(v, {}).items():
                top[f] = max(top.get(f, 0), e)
        hb = sum(s * e * self.fdeg[f] for f, e in top.items())
        ex = max([0] + [self.dth[v][0] - self.dth[v][1] for v in vs if v in self.dth])
        return hb, hb + s * ex

    def values(self, point, p):
        """The values of the unknowns at `point` (a list over the coordinates), the rates evaluated and each zeta set
        to 1; None at a pole."""
        vals = list(point) + [None] * (len(self.R.names) - len(point))
        for r in self.R.rates:
            d = _ev_dict(r["den"], point, p)
            if not d:
                return None
            n_ = _ev_dict(r["num"], point, p)
            vals[r["var"]] = n_ * pow(d, -1, p) % p if p else n_ / d
        for i, k in enumerate(self.R.kind):
            if k == "zeta":
                vals[i] = 1 if p else Fraction(1)
        return vals

    def rows(self, which, point, p):
        """(rows, degree bounds, saturation factors, unknowns that occur) of the units `which` at `point`, modulo p or
        over Q; None at a pole. A row with data of theta is multiplied by B(theta), a power of the least common multiple
        of the denominators of the unknowns in the data, with the degrees of _data_degree()."""
        vals = self.values(point, p)
        if vals is None:
            return None
        dth = self.dth

        def red(P):
            return {m: _num(c, p) for m, c in P.items()} if p else P

        def ev(P):
            acc = 0 if p else Fraction(0)
            for m, c in P.items():
                t = _num(c, p)
                for v, e in m:
                    t = t * pow(vals[v], e, p) % p if p else t * vals[v] ** e
                acc = (acc + t) % p if p else acc + t
            return acc

        def expo(Ps):
            out = {}
            for P in Ps:
                for m in P:
                    for v, e in m:
                        out[v] = max(out.get(v, 0), e)
            return out

        rows, degs, used = [], [], set()
        for ui in which:
            un = self.units[ui]
            N = un["N"]
            cp = [red(c) for c in un["cpoly"]]
            cdeg = max([0] + [_deg(c) for c in cp])
            for o in un["outs"]:
                h = _data(un, o, ev, p)
                if not any(h):
                    continue
                jets = [red(J) for J in o["jets"]]
                hb, hd = self._data_degree(o["vars"], 2 * N + 1)
                # the characteristic polynomial of eta annihilates the derivatives of the output of theta; the rows
                # in the reduced echelon form of the Hankel matrix of the data span the same ideal with small numbers
                for r in _hankel_echelon(h, N, p):
                    P = {(): r[0]} if r[0] else {}
                    for j in range(1, N + 1):
                        if r[j]:
                            P = _add(P, {m: c * r[j] for m, c in cp[j - 1].items()}, 1, p)
                    rows.append(P)
                # one bound for each of the N rows: the rank at a point may fall below the generic rank
                degs += [cdeg + hd] * N
                z = o["zeta"]
                for k in range(N):
                    if z is None:
                        rows.append(_add(jets[k], {(): h[k]}, -1, p))
                        degs.append(max(_deg(jets[k]) + hb, hd))
                    else:
                        rows.append(_add(jets[k], {((z, 1),): h[k]}, -1, p))
                        degs.append(max(_deg(jets[k]) + hb, 1 + hd))
                if z is not None:
                    # c(eta) zeta^e = c(theta)
                    c, e = red(o["c"]), o["e"]
                    P = {_mono(m, z, e): a for m, a in c.items()}
                    rows.append(_add(P, {(): ev(o["c"])}, -1, p))
                    cd = expo([o["c"]])
                    lo = _deg(c) + e + sum(x * dth[v][1] for v, x in cd.items())
                    degs.append(max(lo, sum(x * max(dth[v]) for v, x in cd.items())))
                    used |= {z}
                used |= {v for J in jets for m in J for v, _ in m}
                used |= {v for c in cp for m in c for v, _ in m}
        sat = []
        for r in self.R.rates:
            if r["var"] not in used:
                continue
            # the link row r den(eta) - num(eta)
            num = {tuple((i, e) for i, e in enumerate(m) if e): _num(c, p) for m, c in r["num"].items()}
            den = {tuple((i, e) for i, e in enumerate(m) if e): _num(c, p) for m, c in r["den"].items()}
            rows.append(_add({_mono(m, r["var"], 1): c for m, c in den.items()}, num, -1, p))
            degs.append(max(1 + _deg(den), _deg(num)))
            if _deg(den):
                sat.append(den)
            used |= {v for m in list(num) + list(den) for v, _ in m}
        return rows, degs, sat, sorted(used)


def _hankel_echelon(h, N, p):
    """Nonzero reduced echelon rows of the Hankel matrix of h modulo p or over Q, the column of c_j at j."""
    if p:
        M = flint.nmod_mat(N, N + 1, [h[k + N - j] % p for k in range(N) for j in range(N + 1)], p)
    else:
        M = flint.fmpq_mat(
            N,
            N + 1,
            [flint.fmpq(h[k + N - j].numerator, h[k + N - j].denominator) for k in range(N) for j in range(N + 1)],
        )
    # the pivots at the coefficients c_N, ..., c_1 first, the constant column last
    cols = list(range(N, -1, -1))
    P = M.__class__(N, N + 1, [M[k, j] for k in range(N) for j in cols], *([p] if p else []))
    E, rank = P.rref()
    out = []
    for i in range(rank):
        r = [0] * (N + 1)
        for a, j in enumerate(cols):
            x = E[i, a]
            r[j] = int(x) if p else Fraction(int(x.p), int(x.q))
        out.append(r)
    return out


def _data(un, o, ev, p):
    """The derivatives L A^k x0 at theta for k < 2N, computed numerically."""
    N = un["N"]
    A = [[ev(P) for P in row] for row in un["M"]]
    L = [ev(P) for P in o["L"]]
    v, h = [ev(P) for P in un["x0"]], []
    for _ in range(2 * N):
        s = sum(L[i] * v[i] for i in range(N))
        h.append(s % p if p else s)
        v = [sum(A[i][j] * v[j] for j in range(N)) for i in range(N)]
        v = [a % p for a in v] if p else v
    return h


def _mono(m, v, e):
    """The monomial m times v^e."""
    d = dict(m)
    d[v] = d.get(v, 0) + e
    return tuple(sorted(d.items()))


# ---- counts -------------------------------------------------------------------------------------


def _substitute(rows, ncoord, p):
    """The rows after elimination of the unknowns other than coordinates that a linear row determines, where neither the
    maximal degree of the rows nor the cap observer_step is exceeded."""
    from .discrete import _smul

    rows = [P for P in rows if P]
    top = max((_deg(P) for P in rows), default=0)
    for v in sorted({v for P in rows for m in P for v, _ in m if v >= ncoord}):
        fix = [P for P in rows if ((v, 1),) in P and all(m == ((v, 1),) for m in P if any(w == v for w, _ in m))]
        if not fix:
            continue
        P = min(fix, key=len)
        a = P[((v, 1),)]
        ia = pow(a, -1, p) if p else 1 / Fraction(a)
        sub = {m: (-c * ia) % p if p else -c * ia for m, c in P.items() if m != ((v, 1),)}
        ds = _deg(sub)
        hit = [R for R in rows if R is not P and any(w == v for m in R for w, _ in m)]
        if any(_deg({m: 1}) + dict(m).get(v, 0) * (ds - 1) > top for R in hit for m in R):
            continue
        # a substitution past the cap of one step keeps the unknown and the row that fixes it
        exps = [e for R in hit for m in R for w, e in m if w == v]
        if work.substitution_products(exps, len(sub)) > work.cap("observer_step"):
            continue
        new = []
        for R in hit:
            out, pw = {}, {0: {(): 1}}
            for m, c in R.items():
                e = dict(m).get(v, 0)
                while e not in pw:
                    pw[len(pw)] = _smul(pw[len(pw) - 1], sub, p)
                rest = tuple(x for x in m if x[0] != v)
                _add_to(out, _smul({rest: c}, pw[e], p), 1, p)
            new.append(out)
        rows = [R for R in rows if R is not P and R not in hit] + [R for R in new if R]
    return rows


def _system(rows, sat, used, names, ncoord, p, scale=None):
    """(names, equations) for msolve: the substituted rows and the saturation row, the unknowns scaled by `scale` if
    given; raises a _CapError where the saturation is past the cap saturation_products."""
    from .discrete import _ms_sparse, _smul

    rows = _substitute(rows, ncoord, p)
    if scale is not None:
        rows = [_scaled(P, scale) for P in rows]
        sat = [_scaled(f, scale) for f in sat]
    used = sorted({v for P in rows for m in P for v, _ in m} | {v for v in used if v < ncoord})
    keep = [names[v] for v in used]
    eqs = [_ms(_clear(P) if not p else P, names) for P in rows if P]
    fac = {(): 1}
    for v in used:
        if v < ncoord:
            fac = _smul(fac, {((v, 1),): 1}, p)
    for f in sat:
        if len(fac) * len(f) > work.cap("saturation_products"):
            raise _CapError(
                f"the product of the denominators passes the cap saturation_products of "
                f"{work.cap('saturation_products'):,} products of terms"
            )
        fac = _smul(fac, _clear(f) if not p else f, p)
    # si_w fac - fac(1, ..., 1): si_w is one at the point of ones
    one = (sum(fac.values()) if scale is not None else 1) or 1
    eqs.append(_ms_sparse(fac, names, "si_w") + (f"-{one}" if one > 0 else f"+{-one}"))
    return keep, eqs


def _count(keep, eqs, sep, p, proj=None):
    """Number of points with distinct `sep` modulo p; over Q the number of points with distinct `proj`, or the degree
    of the parametrization without `proj` or if the projected count fails. None where no finite count is obtained."""
    from .discrete import _gb_count, _msolve, _projected_count, lift_capped

    if p:
        return _gb_count(keep, p, eqs, sep)
    data = None
    for s in ((), sep):
        data = _msolve(keep, 0, eqs, ["-P", "1"], s)
        if data is not None or lift_capped():
            break
    if data is None or data[0] not in (0, -1):
        return None
    if data[0] == -1:
        return 0
    if proj is not None:
        k = _projected_count(data, proj)
        return int(data[1][2]) if k is None else k
    return int(data[1][2])


def _jacobian_rank(rows, used, vals, p):
    """The rank of the Jacobian of the rows in the unknowns `used` at `vals` modulo p."""
    col = {v: j for j, v in enumerate(used)}
    J = flint.nmod_mat(len(rows), len(used), p)
    for i, P in enumerate(rows):
        for m, c in P.items():
            for v, e in m:
                t = c * e
                for w, f in m:
                    t = t * pow(vals[w], f - (w == v), p) % p
                J[i, col[v]] = (int(J[i, col[v]]) + t) % p
    return J.rank()


def _bezout(degs, nu):
    """(bits, numerator) of the verified count from the degree bound prod deg F_i and nu unknowns."""
    from .discrete import _MIN_BITS, _VERIFIED_AIM

    D = math.prod(max(1, int(d)) for d in degs)
    num = (nu + 2 * D) * D
    return max(_MIN_BITS, math.ceil(math.log2(num) - math.log2(_VERIFIED_AIM))), num


def linear_count(units, ext, ncoord, floor, meter, verify=True, log=None):
    """The joint count of the linear units, or None where a unit is not linear: {"count", "units", "complete",
    "bound", "bits", "why", "rows", "unknowns", "seconds"}. Units are added until the count is finite and at most
    `floor` or all units are included; `complete` where the count modulo p equals `floor`, the size of the orbit of the
    proven maps, and `bound` where the count over Q at a random integer point equals it as well."""
    t0 = time.monotonic()
    try:
        LU = LinearUnits(units, ext, meter)
    except _NotLinearError:
        return None
    except _CapError as e:
        return {"count": None, "complete": False, "why": str(e), "route": "linear"}
    R = LU.R
    p = PRIMES[0]
    rng = session.current().rng("observer point", tuple(str(c) for c in ext))
    point = [rng.randint(2, p - 1) for _ in ext]
    vals = LU.values(point, p)
    out = {"route": "linear", "count": None, "complete": False, "bound": None, "bits": None, "why": None}
    if vals is None:
        out["why"] = "a pole of a rate at the random point"
        return out
    sep = [R.names[i] for i in range(ncoord)]
    which, best, capped = [], None, None
    for ui in range(min(len(LU.units), _MAX_UNITS)):
        which.append(ui)
        got = LU.rows(which, point, p)
        rows, degs, sat, used = got
        if any(i not in used for i in range(ncoord)):
            continue
        last = ui == len(LU.units) - 1
        if not last and _jacobian_rank(rows, used, vals, p) < len(used):
            continue
        try:
            keep, eqs = _system(rows, sat, used, R.names, len(ext), p)
        except _CapError as e:
            capped = str(e)
            break
        with work.shared_work(most=work.cap("observer_work")), work.local_caps(msolve_work=3 * work.cap("msolve_work")):
            k = _count(keep, eqs, [s for s in sep if s in keep], p)
        if log:
            log(f"linear units {len(which)}: {len(rows)} rows in {len(used)} unknowns, count {k}")
        if k is not None:
            best = (k, list(which), rows, degs, used)
            if k <= floor:
                break
    if best is None:
        out["why"] = capped or "the rows of the linear units have no finite count modulo p"
        return out
    k, which, rows, degs, used = best
    out.update(count=k, units=len(which), rows=len(rows), unknowns=len(used))
    out["complete"] = k == floor
    if not out["complete"] or not verify:
        out["seconds"] = round(time.monotonic() - t0, 2)
        return out
    out.update(_verified(LU, which, ext, ncoord, floor, degs, used))
    out["seconds"] = round(time.monotonic() - t0, 2)
    return out


def _verified(LU, which, ext, ncoord, floor, degs, used):
    """{"bound", "bits", "why", "count_q", "bezout_bits"}: the rows over Q at a random point of _bezout() bits."""
    from .discrete import _VERIFIED_BITS

    sdeg = 1 + sum(1 for v in used if v < len(ext)) + sum(max(LU.dth[v]) for v in used if LU.R.kind[v] == "rate")
    bits, num = _bezout(list(degs) + [sdeg], len(used) + 1)
    out = {"bound": None, "bits": bits, "count_q": None, "bezout_bits": round(math.log2(num), 1)}
    if bits > _VERIFIED_BITS:
        out["why"] = f"the point would need coordinates of {bits} bits"
        return out
    from .tower import _long_integers

    with _long_integers():
        return _verified_q(LU, which, ext, ncoord, floor, bits, num, out)


def _verified_q(LU, which, ext, ncoord, floor, bits, num, out):
    from .discrete import _FAILED, lift_capped

    rng = session.current().rng("observer verified", tuple(str(c) for c in ext))
    point = [Fraction(rng.randint(1, 2**bits)) for _ in ext]
    got = LU.rows(which, point, 0)
    if got is None:
        out["why"] = "a pole of a rate at the random integer point"
        return out
    rows, _, sat, used_q = got
    # the true point at ones: the rates of theta are numbers of large height
    try:
        keep, eqs = _system(rows, sat, used_q, LU.R.names, len(ext), 0, LU.values(point, 0))
    except _CapError as e:
        out["why"] = str(e)
        return out
    sep = [LU.R.names[i] for i in range(ncoord)]
    proj = sep if len(ext) > ncoord else None
    with work.shared_work(most=work.cap("observer_work")), work.local_caps(msolve_work=3 * work.cap("msolve_work")):
        k = _count(keep, eqs, sep, 0, proj)
    out["count_q"] = k
    if k is None and lift_capped():
        out["why"] = (
            f"no count over Q at a random integer point: {_FAILED['lift'].format(lift=work.cap('msolve_primes'))}"
        )
        return out
    if k != floor:
        out["why"] = f"the count over Q at a random integer point is {k}, not {floor}"
        return out
    out["bound"] = 2.0 ** (math.log2(num) - bits)
    return out


# ---- the cascade: states as polynomials in series atoms (outputs, exp(kappa t), X_m, I_m), solved linearly, by
# quadrature or by a pivot a1 Dt x + a0 x + s = 0; the equations left over are closing relations in the atoms.
# All arithmetic is modulo p at one point theta.

_AUX = 160
_BRANCHES = 16
_STEPS = 200
_MARGIN = 16
_ROOT_DEGREE = 4000
# the pivots of one run, each with an unknown rate kappa
_PIVOTS = 3


class _CascadeError(RouteError):
    """The cascade yields no observer form; the message names the step."""


def _mono_mul(a, b):
    d = dict(a)
    for v, e in b:
        d[v] = d.get(v, 0) + e
    return tuple(sorted(d.items()))


class _Online:
    """Taylor coefficients of polynomials in series whose coefficients are supplied one order at a time."""

    def __init__(self, polys, p):
        self.p, self.polys = p, polys
        self.order, self.ser = [], {}
        for m in sorted({m for P in polys for m, _ in P if any(m)}, key=sum):
            self._add(m)

    def _add(self, m):
        if m in self.ser or not any(m):
            return
        i = next(j for j, e in enumerate(m) if e)
        parent = tuple(e - (j == i) for j, e in enumerate(m))
        self._add(parent)
        self.ser[m] = []
        self.order.append((m, parent, i))

    def step(self, xs, k):
        """The coefficient k of every polynomial, given the series `xs` up to order k."""
        p = self.p
        for m, parent, i in self.order:
            x = xs[i]
            if not any(parent):
                self.ser[m].append(x[k])
                continue
            a = self.ser[parent]
            self.ser[m].append(sum(a[j] * x[k - j] for j in range(k + 1)) % p)
        return [sum(c * (self.ser[m][k] if any(m) else int(k == 0)) for m, c in P) % p for P in self.polys]


def _modp(v, p):
    v = spy.Rational(v)
    if int(v.q) % p == 0:
        raise ZeroDivisionError
    return int(v.p) % p * pow(int(v.q) % p, -1, p) % p


def _terms(e, gens):
    """{exponents in `gens`: coefficient} of a polynomial in `gens`."""
    # term by term: a dense Poly recurses once per generator
    idx = {s: i for i, s in enumerate(gens)}
    acc = {}
    for term in spy.Add.make_args(spy.expand(e)):
        m, c = [0] * len(gens), spy.Integer(1)
        for f in spy.Mul.make_args(term):
            b, k = f.as_base_exp()
            if b in idx and k.is_Integer and k > 0:
                m[idx[b]] += int(k)
            else:
                c *= f
        if c.free_symbols & idx.keys():
            raise _CascadeError("a right-hand side that is no polynomial in the states")
        m = tuple(m)
        acc[m] = acc.get(m, 0) + c
    return dict(sorted(acc.items(), reverse=True))


def _poly_mod(e, st, at, p):
    """[(exponents in the states, coefficient modulo p)] of a polynomial at the coordinates `at`."""
    out = [(m, _modp(c.xreplace(at), p) % p) for m, c in _terms(e, st).items()]
    return [(m, x) for m, x in out if x]


def taylor(st, F, G, x0, at, K, p):
    """The Taylor coefficients 0..K of the outputs of a unit at the coordinates `at` ({symbol: integer}) modulo p,
    computed by the recursion of the right-hand sides; None at a pole."""
    n = len(st)
    try:
        fr = [spy.fraction(spy.cancel(spy.together(f))) for f in F]
        gr = [spy.fraction(spy.cancel(spy.together(g))) for g in G]
        on = _Online([_poly_mod(e, st, at, p) for nd in fr + gr for e in nd], p)
        xs = [[_modp(v.xreplace(at), p)] for v in x0]
    except ZeroDivisionError:
        return None
    q = [[] for _ in range(n + len(G))]
    hist = [[] for _ in range(2 * (n + len(G)))]
    for k in range(K + 1):
        vals = on.step(xs, k)
        for j, v in enumerate(vals):
            hist[j].append(v)
        # each quotient num / den coefficient by coefficient
        for i in range(n + len(G)):
            num, den = hist[2 * i], hist[2 * i + 1]
            if not den[0]:
                return None
            s = (num[k] - sum(q[i][j] * den[k - j] for j in range(k))) % p
            q[i].append(s * pow(den[0], -1, p) % p)
        for i in range(n):
            xs[i].append(q[i][k] * pow(k + 1, -1, p) % p)
    return [q[n + r] for r in range(len(G))]


def _data_states(st, F, x0):
    """The largest set of states with a numeric start whose right-hand sides depend only on states of the set."""
    S = set(st)
    out = {j for j in range(len(st)) if x0[j] is not None and not x0[j].free_symbols and F[j].free_symbols <= S}
    while True:
        names = {st[j] for j in out}
        drop = {j for j in out if not F[j].free_symbols <= names}
        if not drop:
            return sorted(out)
        out -= drop


class Cascade:
    """The observer form of one unit modulo p at the coordinates `at`: the forms of the states, the closing
    relations, the side rows, and the branches (constants set to zero). A branch arises from a division by a constant
    that is not a monomial in the coordinates and is computed in a separate run; `zero` lists the constants set to
    zero in this run. With `reduce`, the derivative of an unknown state with a right-hand side polynomial in the
    states is replaced by that right-hand side, so the equations contain the unknown states at order 0 only."""

    def __init__(self, u, cs, at, p, meter, zero=(), reduce=False):
        if u.inputs or u.start_powers:
            raise _CascadeError("unknown inputs or a free power of a state at 0")
        st, F, G, x0 = unit_model(u)
        if any(v is None for v in x0):
            raise _CascadeError("a free start")
        # a state of a block without coordinates is a series known as data, an extra output
        known = _data_states(st, F, x0)
        if len(st) - len(known) > work.cap("observer_states"):
            raise _CascadeError(f"more than {work.cap('observer_states')} states")
        self.datastates = {j: len(G) + r for r, j in enumerate(known)}
        self.nout = len(G)
        self.st, self.F, self.G, self.x0 = st, F, G + [st[j] for j in known], x0
        self.reduce = reduce
        self.quot, self._red = {}, None
        self.cs, self.nc, self.at, self.p = list(cs), len(cs), at, p
        nc = self.nc
        self.names = (
            [f"si_o{i}" for i in range(nc)]
            + [f"si_i{i}" for i in range(nc)]
            + [f"si_a{i}" for i in range(_AUX)]
            + [f"si_{w}{j}" for j in range(_PIVOTS) for w in ("kap", "ikap")]
        )
        # the pairs whose product is one: a coordinate and the inverse on the torus, kappa and 1/kappa
        k0 = 2 * nc + _AUX
        self.pairs = [(i, nc + i) for i in range(nc)] + [(k0 + 2 * j, k0 + 2 * j + 1) for j in range(_PIVOTS)]
        self.ctx = flint.nmod_mpoly_ctx.get(self.names, modulus=p, ordering="degrevlex")
        gens = self.ctx.gens()
        self.kaps = [(gens[k0 + 2 * j], gens[k0 + 2 * j + 1]) for j in range(_PIVOTS)]
        self.one = self.ctx.from_dict({(0,) * len(self.names): 1})
        self.meter = meter
        self.zero = list(zero)
        self.aux, self.side, self.branches, self.defs = [], [], [], {}
        self.atoms, self.index = [], {}
        self.forms, self.how, self.pivots, self.uses_ikap = {}, {}, [], set()
        # the general pivots: Dt Z = g Z + r with known forms g and r, Z(0) = x0
        self.zpiv = []
        self.data, self.K = None, 0
        self.steps, self.systems, self.trace, self._src = [], [], [], {}
        # the coordinates whose distinct values are counted
        self.nsep = nc

    # -- constants

    def poly(self, e):
        """A polynomial in the coordinates (sympy) in the ring of constants."""
        n = len(self.names)
        d = {}
        for m, c in _terms(e, self.cs).items():
            d[m + (0,) * (n - self.nc)] = _modp(c, self.p)
        return self.ctx.from_dict(d)

    def rational(self, e):
        """A rational function of the coordinates as numerator times the inverse of the denominator, which the
        model requires to be nonzero."""
        num, den = spy.fraction(spy.cancel(spy.together(e)))
        return self.poly(num) * self.inverse(self.poly(den), branch=False)

    def monomial(self, c):
        """Whether c is a number times a monomial in the coordinates and their inverses: nonzero on the torus."""
        if len(c) != 1:
            return False
        (m,) = c.monoms()
        return all(e == 0 for e in m[2 * self.nc :])

    def norm(self, c):
        """c with every product of a coordinate and the inverse of that coordinate, and of kappa and 1/kappa,
        cancelled."""
        if c == 0:
            return c
        deg = c.degrees()
        pairs = [(i, j) for i, j in self.pairs if deg[i] and deg[j]]
        if not pairs:
            return c
        d = c.to_dict()
        if not any(m[i] and m[j] for m in d for i, j in pairs):
            return c
        out = {}
        for m, v in d.items():
            m = list(m)
            for i, j in pairs:
                k = min(m[i], m[j])
                m[i] -= k
                m[j] -= k
            m = tuple(m)
            out[m] = (out.get(m, 0) + int(v)) % self.p
        return self.ctx.from_dict({m: v for m, v in out.items() if v})

    def vanishes(self, c):
        """Whether c, after expansion of the auxiliary constants of define(), is zero or a multiple of a constant
        set to zero."""
        if c == 0:
            return True
        if not self.zero and not self.defs:
            return False
        e = self.expand(c)
        return e == 0 or any(e % z == 0 for z in self.zero)

    def inverse(self, c, branch=True):
        """1/c: a number, a monomial in the coordinates and their inverses, or for any other c an auxiliary constant
        v with the side row v c - 1 and, with `branch`, the branch c = 0."""
        if c.is_constant():
            return self.one * pow(int(c.leading_coefficient()), -1, self.p)
        if self.monomial(c):
            ((m, v),) = c.to_dict().items()
            nc = self.nc
            inv = [0] * len(self.names)
            for i in range(nc):
                inv[nc + i], inv[i] = m[i], m[nc + i]
            return self.ctx.from_dict({tuple(inv): pow(int(v), -1, self.p)})
        for v, d in self.aux:
            if d is not None and d == c:
                return v
        if len(self.aux) >= _AUX:
            raise _CascadeError(f"more than {_AUX} auxiliary constants")
        v = self.ctx.gens()[2 * self.nc + len(self.aux)]
        self.aux.append((v, c))
        self.side.append(v * c - 1)
        if branch and not self.monomial(c):
            self.branches.append(self.zero + [self.expand(c)])
        return v

    def expand(self, c):
        """c with every auxiliary constant of define() replaced by the coefficient it denotes."""
        return self.norm(self._expanded(c, self.defs))

    def _expanded(self, c, defs):
        """The polynomial c with the variables `defs` ({index: polynomial}) replaced, the products charged before."""
        deg = c.degrees() if defs else ()
        inside = [i for i in defs if deg[i]]
        if not inside:
            return c
        # the terms by the exponents of the constants to replace; the other symbols stay as they are
        parts = {}
        for m, v in c.to_dict().items():
            rest = list(m)
            for i in inside:
                rest[i] = 0
            parts.setdefault(tuple(m[i] for i in inside), {})[tuple(rest)] = v
        size = [len(defs[i]) for i in inside]
        self.charge(sum(len(q) * math.prod(n**e for n, e in zip(size, es)) for es, q in parts.items()))
        ring = c.context()
        out = ring.from_dict({})
        for es, q in parts.items():
            t = ring.from_dict(q)
            for i, e in zip(inside, es):
                if e:
                    t = t * defs[i] ** e
            out += t
        return out

    def truth(self):
        """The values of all constants at the point: the coordinates, their inverses, the auxiliary constants in the
        order of their definition, and each kappa from the pivot row; 0 where a value is not defined."""
        p, nc = self.p, self.nc
        vals = [self.at[s] % p for s in self.cs] + [pow(self.at[s], -1, p) for s in self.cs]
        vals += [0] * (len(self.names) - 2 * nc)
        # each pass fixes at least one more constant of the chain of definitions
        for _ in range(len(self.aux) + 2):
            before = list(vals)
            for k, (_, c) in enumerate(self.aux):
                j = 2 * nc + k
                if c is None:
                    vals[j] = int(self.defs[j](*vals))
                else:
                    x = int(c(*vals))
                    vals[j] = pow(x, -1, p) if x else 0
            for j, pv in enumerate(self.pivots):
                P, name, k = pv["row"], f"si_kap{j}", 2 * nc + _AUX + 2 * j
                a = int((P.subs({name: 1}) - P.subs({name: 0}))(*vals))
                b = int(P.subs({name: 0})(*vals))
                if a:
                    vals[k] = (-b) * pow(a, -1, p) % p
                    vals[k + 1] = pow(vals[k], -1, p) if vals[k] else 0
            if vals == before:
                break
        return vals

    # -- atoms and forms: {monomial: constant}, a monomial a sorted tuple of (atom, exponent)

    def atom(self, key):
        if key not in self.index:
            self.index[key] = len(self.atoms)
            self.atoms.append(key)
        return self.index[key]

    def unit_atom(self, key, c=None):
        return {((self.atom(key), 1),): self.one if c is None else c}

    def charge(self, n):
        """Charge n products of terms before they are formed."""
        try:
            work.charge(n)
        except work.ExhaustedError as e:
            raise _CapError(str(e)) from None

    def spend(self, f):
        if self.meter.spend(sum(len(c) for c in f.values()) + 1):
            raise _CapError(self.meter.reason())
        if work.address_space_low():
            raise _CapError("the cascade reached the address space limit of the process")
        return f

    def add(self, a, b, s=1):
        out = dict(a)
        for m, c in b.items():
            v = out.get(m, 0) + s * c
            if v == 0 or self.vanishes(v):
                out.pop(m, None)
            else:
                out[m] = v
        return out

    def scale(self, a, c):
        self.charge(sum(len(v) for v in a.values()) * len(c))
        out = {m: self.norm(v * c) for m, v in a.items()}
        return {m: v for m, v in out.items() if not self.vanishes(v)}

    def mul(self, a, b):
        self.charge(sum(len(c) for c in a.values()) * sum(len(c) for c in b.values()))
        out = {}
        for m1, c1 in a.items():
            if work.address_space_low():
                raise _CapError("the cascade reached the address space limit of the process")
            for m2, c2 in b.items():
                m = _mono_mul(m1, m2)
                out[m] = out.get(m, 0) + c1 * c2
        out = {m: self.norm(c) for m, c in out.items()}
        return self.spend({m: c for m, c in out.items() if not self.vanishes(c)})

    def unknowns(self, f):
        """{atom: (state, order)} of the unknown jets in a form."""
        return {a: self.atoms[a][1:] for m in f for a, _ in m if self.atoms[a][0] == "x"}

    def D(self, f):
        """The derivative in time of a form."""
        out = {}
        for m, c in f.items():
            for i, (a, e) in enumerate(m):
                rest = m[:i] + ((a, e - 1),) + m[i + 1 :] if e > 1 else m[:i] + m[i + 1 :]
                out = self.add(out, self.mul({rest: c * e}, self.datom(a)))
        return self.spend(out)

    def datom(self, a):
        k = self.atoms[a]
        if k[0] == "x":
            if k[2] == 0 and k[1] in self.reduced():
                return self.rhs(k[1])
            return self.unit_atom(("x", k[1], k[2] + 1))
        if k[0] == "t":
            return {(): self.one} if k[1] == 1 else self.unit_atom(("t", k[1] - 1))
        if k[0] == "y":
            return self.unit_atom(("y", k[1], k[2] + 1))
        if k[0] == "E0":
            return {((a, 1),): self.kaps[k[1]][0]}
        if k[0] == "X":
            return self.add({((a, 1),): self.kaps[k[1]][0]}, {k[2]: self.one})
        if k[0] == "Z":
            z = self.zpiv[k[1]]
            return self.add(self.mul(z["g"], {((a, 1),): self.one}), z["r"])
        return {k[1]: self.one}

    def ensure(self, n):
        """Extend the output coefficients at least up to order n."""
        if len(self.data[0]) <= n:
            data = self.extend(max(n, 2 * len(self.data[0])))
            if data is None:
                raise _CascadeError("a pole at the random point")
            self.data = data

    def y0(self, r, k):
        """The derivative k of output r at 0."""
        return self.data[r][k] * math.factorial(k) % self.p

    def X(self, m, j):
        """The solution of Dt X = kappa_j X + m from 0 as a form, reduced by X_(Dt b) = b - b(0) E0 + kappa X_b,
        X_1 = (E0 - 1) / kappa and X_(I_b) = (X_b - I_b) / kappa."""
        kap, ikap = self.kaps[j]
        self.trace.append({"step": "X", "pivot": j, "of": [self.atoms[a] for a, _ in m]})
        if m == ():
            self.uses_ikap.add(j)
            return self.scale(self.add(self.unit_atom(("E0", j)), {(): self.one}, -1), ikap)
        if len(m) == 1 and m[0][1] == 1:
            k = self.atoms[m[0][0]]
            if k[0] == "y" and k[2] >= 1:
                b = ((self.atom(("y", k[1], k[2] - 1)), 1),)
                f = self.add({b: self.one}, self.unit_atom(("E0", j), -self.one * self.y0(k[1], k[2] - 1)))
                return self.add(f, self.scale(self.X(b, j), kap))
            if k[0] == "I":
                self.uses_ikap.add(j)
                return self.scale(self.add(self.X(k[1], j), {m: self.one}, -1), ikap)
        return self.unit_atom(("X", j, m))

    def Int(self, f):
        """The integral from 0 of a form without unknowns."""
        out = {}
        for m, c in f.items():
            out = self.add(out, self.scale(self.int_mono(m), c))
        return self.spend(out)

    def int_mono(self, m):
        if m == ():
            return self.unit_atom(("t", 1))
        if len(m) == 1 and m[0][1] == 1:
            k = self.atoms[m[0][0]]
            if k[0] == "t":
                return self.unit_atom(("t", k[1] + 1))
            if k[0] == "y" and k[2] >= 1:
                return self.add(self.unit_atom(("y", k[1], k[2] - 1)), {(): self.one * self.y0(k[1], k[2] - 1)}, -1)
            if k[0] == "E0":
                self.uses_ikap.add(k[1])
                return self.scale(self.add({m: self.one}, {(): self.one}, -1), self.kaps[k[1]][1])
            if k[0] == "X":
                self.uses_ikap.add(k[1])
                return self.scale(self.add({m: self.one}, self.int_mono(k[2]), -1), self.kaps[k[1]][1])
        if any(self.atoms[a][0] in ("x", "Z") for a, _ in m):
            raise _CascadeError("an integral of an unknown or of a general pivot")
        return self.unit_atom(("I", m))

    def subs(self, f, a, g):
        """The form f with the atom a replaced by the form g."""
        out, pw = {}, {1: g}
        for m, c in f.items():
            e = dict(m).get(a, 0)
            if not e:
                out = self.add(out, {m: c})
                continue
            for j in range(2, e + 1):
                if j not in pw:
                    pw[j] = self.mul(pw[j - 1], g)
            rest = tuple(x for x in m if x[0] != a)
            out = self.add(out, self.mul({rest: c}, pw[e]))
        return self.spend(out)

    def at0(self, f):
        """The value of a form without unknowns at t = 0, a constant."""
        out = 0 * self.one
        for m, c in f.items():
            v = c
            for a, e in m:
                k = self.atoms[a]
                x = {"t": 0, "E0": 1, "X": 0, "I": 0}.get(k[0])
                if k[0] == "y":
                    x = self.y0(k[1], k[2])
                if k[0] == "Z":
                    x = self.zpiv[k[1]]["x0"]
                v = v * x**e
            out += v
        return self.norm(out)

    # -- the model

    def _template(self, e):
        """[(exponents in the states, constant)] of a polynomial in the states."""
        return [(m, self.poly(c)) for m, c in _terms(e, self.st).items() if c != 0]

    def setup(self, data):
        self.data = data
        self.eqs = []
        for r, g in enumerate(self.G):
            num, den = spy.fraction(spy.cancel(spy.together(g)))
            self.eqs.append(("y", r, self._template(num), self._template(den)))
        for i, f in enumerate(self.F):
            num, den = spy.fraction(spy.cancel(spy.together(f)))
            self.eqs.append(("x", i, self._template(num), self._template(den)))
        self.start = [self.rational(v) for v in self.x0]
        for j, r in self.datastates.items():
            self.forms[j] = self.unit_atom(("y", r, 0))
            self.how[j] = "data"
            self.trace.append({"step": "data", "state": str(self.st[j]), "row": None, "output": r})
        # the denominators of the model at the start are nonzero on the fiber
        for _, _, _, den in self.eqs:
            d = 0 * self.one
            for m, c in den:
                t = c
                for i, e in enumerate(m):
                    for _ in range(e):
                        t = t * self.start[i]
                d += t
            d = self.norm(d)
            if not d.is_constant() and not self.monomial(d):
                self.inverse(d, branch=False)

    def state_form(self, i):
        return self.forms[i] if i in self.forms else self.unit_atom(("x", i, 0))

    def instantiate(self, T):
        out = {}
        for m, c in T:
            f = {(): c}
            for i, e in enumerate(m):
                for _ in range(e):
                    f = self.mul(f, self.state_form(i))
            out = self.add(out, f)
        return out

    def equations(self):
        """The equations of the outputs and the states with the forms determined so far substituted and the quotient
        states eliminated."""
        out, self._src = [], {}
        red = self.reduced()
        for kind, i, num, den in self.eqs:
            if (kind == "x" and (i in self.datastates or i in red)) or (kind == "y" and i >= self.nout):
                continue
            N, Dn = self.instantiate(num), self.instantiate(den)
            lhs = (
                self.unit_atom(("y", i, 0))
                if kind == "y"
                else (self.D(self.forms[i]) if i in self.forms else self.unit_atom(("x", i, 1)))
            )
            e = self.clear(self.add(N, self.mul(lhs, Dn), -1))
            if e:
                out.append(e)
                self._src[id(e)] = ("output", i) if kind == "y" else ("state", str(self.st[i]))
        return out

    def record(self, step, i, e=None, **kw):
        """Append an entry to the trace: the step, the state it determines and the equation of the model it uses."""
        self.steps.append((step, str(self.st[i])))
        self.trace.append({"step": step, "state": str(self.st[i]), "row": self._src.get(id(e)), **kw})

    def reduced(self):
        """The unknown states whose derivative D() replaces by the right-hand side: with `reduce`, those with a
        right-hand side polynomial in the states that contains no quotient state and is not of the form a x + s with a
        and s functions of known states, which is treated by a pivot."""
        if not self.reduce:
            return set()
        key = (len(self.forms), len(self.quot))
        if self._red is not None and self._red[0] == key:
            return self._red[1]
        out = set()
        for kind, i, num, den in self.eqs:
            if kind != "x" or i in self.forms or i in self.quot or any(any(m) for m, _ in den):
                continue
            if any(m[j] for m, _ in num for j in self.quot):
                continue
            # Dt x = a x + s with s and a read from known states only is left to a pivot
            if all(m[i] <= 1 and all(not e or j == i or j in self.forms for j, e in enumerate(m)) for m, _ in num):
                continue
            out.add(i)
        self._red = (key, out)
        return out

    def rhs(self, i):
        """The right-hand side of state i as a form."""
        _, _, num, den = next(q for q in self.eqs if q[0] == "x" and q[1] == i)
        ((_, c),) = den
        return self.scale(self.instantiate(num), self.inverse(c, branch=False))

    def clear(self, e):
        """The equation with every jet of a quotient state x = N / C replaced by N_k / C^(k+1), N_0 = N and
        N_(k+1) = Dt(N_k) C - (k + 1) N_k Dt(C), times the power of C that clears every denominator."""
        for i, (N, C) in self.quot.items():
            jets = {a: self.atoms[a][2] for m in e for a, _ in m if self.atoms[a][:2] == ("x", i)}
            if not jets:
                continue
            Ns, DC = [N], self.D(C)
            for k in range(max(jets.values())):
                t = self.add(self.mul(self.D(Ns[-1]), C), self.scale(self.mul(Ns[-1], DC), self.one * (k + 1)), -1)
                Ns.append(t)
            w = {m: sum((jets[a] + 1) * x for a, x in m if a in jets) for m in e}
            top, pw = max(w.values()), [{(): self.one}]
            while len(pw) <= top:
                pw.append(self.mul(pw[-1], C))
            out = {}
            for m, c in e.items():
                f = {tuple(x for x in m if x[0] not in jets): c}
                for a, x in m:
                    for _ in range(x if a in jets else 0):
                        f = self.mul(f, Ns[jets[a]])
                out = self.add(out, self.mul(f, pw[top - w[m]]))
            e = self.spend(out)
        return e

    def finish(self, eqs):
        """Collect the closing relations, the start rows of the states solved from an equation, and kappa ikap = 1 for
        each pivot where a form divides by kappa; without such a division, kappa = 0 is not a separate branch."""
        self.relations = eqs
        for i, how in self.how.items():
            if how == "solve":
                self.side.append(self.at0(self.forms[i]) - self.start[i])
        for i, (N, C) in self.quot.items():
            self.side.append(self.norm(self.at0(N) - self.at0(C) * self.start[i]))
        for j, pv in enumerate(self.pivots):
            if j in self.uses_ikap:
                self.side.append(self.kaps[j][0] * self.kaps[j][1] - 1)
            elif pv["branch"] is not None:
                self.branches.remove(pv["branch"])

    def define(self, c):
        """An auxiliary constant w with the side row w - c for a coefficient that is not a monomial, which keeps the
        degree of the closing relations in the constants low."""
        if self.monomial(c) or c.is_constant():
            return c
        if len(self.aux) >= _AUX:
            raise _CascadeError(f"more than {_AUX} auxiliary constants")
        k = 2 * self.nc + len(self.aux)
        w = self.ctx.gens()[k]
        self.aux.append((w, None))
        self.side.append(w - c)
        self.defs[k] = self.expand(c)
        return w

    def assign(self, i, form, how):
        """Assign the form to state i, each coefficient a monomial or an auxiliary constant, and substitute it in every
        form that contains jets of i as unknowns."""
        form = {m: self.define(c) for m, c in form.items()}
        jets = sorted(
            {a for a in self.index.values() if self.atoms[a][0] == "x" and self.atoms[a][1] == i},
            key=lambda a: -self.atoms[a][2],
        )
        for j in list(self.forms):
            f = self.forms[j]
            for a in jets:
                if any(a == b for m in f for b, _ in m):
                    g = form
                    for _ in range(self.atoms[a][2]):
                        g = self.D(g)
                    f = self.subs(f, a, g)
            self.forms[j] = f
        self.forms[i] = form
        self.how[i] = how

    def linear_in(self, e, a):
        """The coefficient c where e = c a + (terms without a), else None."""
        c = None
        for m, v in e.items():
            if any(b == a for b, _ in m):
                if m != ((a, 1),):
                    return None
                c = v
        return c

    def run(self):
        """Derive the forms of all states and store the closing relations in self.relations."""
        for _ in range(_STEPS):
            unknown = [i for i in range(len(self.st)) if i not in self.forms and i not in self.quot]
            eqs = self.equations()
            if not unknown:
                self.finish(eqs)
                return
            if not (
                (not self.pivots and self._pivot(eqs))
                or self._solve(eqs)
                or self._conservation(unknown)
                or self._pivot(eqs, pure=True)
                or self._quotient(eqs)
                or self._pivot(eqs)
                or self._pivot(eqs, general=True)
            ):
                raise _CascadeError(
                    "no step applies to "
                    + ", ".join(str(self.st[i]) for i in unknown)
                    + " after "
                    + ", ".join(f"{h} {s}" for h, s in self.steps)
                )
        raise _CascadeError(f"more than {_STEPS} steps")

    def _solve(self, eqs):
        """Solve an equation that is linear in an unknown state with a constant coefficient for that state."""
        best = None
        for e in eqs:
            un = self.unknowns(e)
            for a, (i, k) in un.items():
                if k:
                    continue
                c = self.linear_in(e, a)
                if c is None or self.vanishes(c) or any(j == i and q for j, q in un.values()):
                    continue
                key = (not self.monomial(c), len(un), len(e))
                if best is None or key < best[0]:
                    best = (key, e, a, i, c)
        if best is None:
            return False
        _, e, a, i, c = best
        rest = self.add(e, {((a, 1),): c}, -1)
        form = self.scale(rest, -self.inverse(c))
        self.assign(i, form, "solve")
        self.record("solve", i, e)
        return True

    def _pivot(self, eqs, pure=False, general=False):
        """Solve a linear equation with constant coefficients in the jets 0 and 1 of one unknown state, of the kind
        selected by the flags."""
        for e in eqs:
            un = self.unknowns(e)
            states = {i for i, _ in un.values()}
            if len(states) != 1 or any(k > 1 for _, k in un.values()):
                continue
            (i,) = states
            by = {k: a for a, (_, k) in un.items()}
            cs = {k: self.linear_in(e, a) for k, a in by.items()}
            if general and cs.get(1) is not None and cs.get(0, 0) is None:
                if self._general_pivot(e, i, by, cs[1]):
                    return True
                continue
            if any(c is None for c in cs.values()) or 1 not in cs:
                continue
            a1 = cs[1]
            s = self.add(e, {((by[1], 1),): a1}, -1)
            if 0 in cs:
                s = self.add(s, {((by[0], 1),): cs[0]}, -1)
            if pure and (s or 0 not in cs):
                continue
            r = self.scale(s, -self.inverse(a1))
            x0 = self.start[i]
            if 0 not in cs:
                # Dt x = r: a quadrature
                self.assign(i, self.add({(): x0}, self.Int(r)), "quadrature")
                self.record("quadrature", i, e)
                return True
            j = len(self.pivots)
            if j >= _PIVOTS:
                continue
            a0 = cs[0]
            self.side.append(self.norm(self.kaps[j][0] * a1 + a0))
            form = self.scale(self.unit_atom(("E0", j)), x0)
            for m, c in r.items():
                form = self.add(form, self.scale(self.X(m, j), c))
            pv = {"state": str(self.st[i]), "a0": a0, "branch": None, "row": self.side[-1]}
            if not self.monomial(a0):
                pv["branch"] = self.zero + [self.expand(a0)]
                self.branches.append(pv["branch"])
            self.pivots.append(pv)
            self.assign(i, form, "pivot")
            self.record("pivot", i, e, pivot=j, branch=pv["branch"] is not None)
            return True
        return False

    def _general_pivot(self, e, i, by, a1):
        """The state of a row a1 Dt x + G x + s as an atom Z with Dt Z = -(G Z + s) / a1."""
        a = by[0]
        if any(dict(m).get(a, 0) > 1 for m in e):
            return False
        G = {tuple(x for x in m if x[0] != a): c for m, c in e.items() if dict(m).get(a)}
        s = {m: c for m, c in e.items() if not dict(m).get(a) and m != ((by[1], 1),)}
        ia = -self.inverse(a1)
        j = len(self.zpiv)
        self.zpiv.append(
            {"g": self.scale(G, ia), "r": self.scale(s, ia), "x0": self.start[i], "state": str(self.st[i])}
        )
        self.assign(i, self.unit_atom(("Z", j)), "pivot")
        self.record("general pivot", i, e, pivot=j)
        return True

    def _quotient(self, eqs):
        """Solve an equation C x + R in one unknown state x at order 0 as x = -R / C, which clear() then eliminates
        from every equation."""
        best = None
        for e in eqs:
            un = self.unknowns(e)
            if len({i for i, _ in un.values()}) != 1 or any(k for _, k in un.values()):
                continue
            ((a, (i, _)),) = un.items()
            if any(dict(m).get(a, 0) > 1 for m in e):
                continue
            if any(j == i for f in self.forms.values() for j, _ in self.unknowns(f).values()):
                continue
            C = {tuple(x for x in m if x[0] != a): c for m, c in e.items() if dict(m).get(a)}
            R = {m: c for m, c in e.items() if not dict(m).get(a)}
            if not C:
                continue
            key = (len(C), len(e))
            if best is None or key < best[0]:
                best = (key, i, R, C, e)
        if best is None:
            return False
        _, i, R, C, e = best
        self.quot[i] = (self.scale(R, -self.one), C)
        self.how[i] = "quotient"
        self.record("quotient", i, e)
        return True

    def _conservation(self, unknown):
        """Determine an unknown state u by integration of a numeric combination v of the right-hand sides, v_u = 1, that
        depends on known states only."""
        st = self.st
        known = [j for j in self.forms if not self.unknowns(self.forms[j])] + list(self.quot)
        if not known:
            return False
        out = set(st) - {st[j] for j in known}
        rng = session.current().rng("observer conservation", tuple(str(s) for s in st))
        for u in unknown:
            terms = {}
            for j in [u] + known:
                for t in spy.Add.make_args(spy.expand(self.F[j])):
                    c, shape = t.as_independent(*st, as_Add=False)
                    if shape.free_symbols & out:
                        terms.setdefault(shape, {})
                        terms[shape][j] = terms[shape].get(j, 0) + c
            if not terms:
                continue
            # numeric v from the coefficients at random rational points, checked by cancellation
            rows, rhs = [], []
            for _ in range(3):
                at = {c: spy.Rational(rng.randint(2, 97), rng.randint(2, 97)) for c in self.cs}
                for cj in terms.values():
                    rows.append([spy.sympify(cj.get(j, 0)).xreplace(at) for j in known])
                    rhs.append(-spy.sympify(cj.get(u, 0)).xreplace(at))
            A, b = spy.Matrix(rows), spy.Matrix(rhs)
            try:
                sol, params = A.gauss_jordan_solve(b)
            except ValueError:
                continue
            v = list(sol.xreplace({s: 0 for s in params}))
            expr = spy.cancel(spy.together(self.F[u] + sum(vj * self.F[j] for vj, j in zip(v, known))))
            if expr.free_symbols & out:
                continue
            num, den = spy.fraction(expr)
            if den.free_symbols & set(st):
                continue
            f = self.scale(self.instantiate(self._template(num)), self.inverse(self.poly(den), branch=False))
            if self.unknowns(f):
                continue
            # a quotient state N / C among the known: u is a quotient with the same denominator
            dens = {str(sorted(self.quot[j][1].items())) for vj, j in zip(v, known) if vj and j in self.quot}
            if len(dens) > 1:
                continue
            form, num = self.add({(): self.start[u]}, self.Int(f)), {}
            for vj, j in zip(v, known):
                if vj:
                    c = self.one * _modp(vj, self.p)
                    form = self.add(form, {(): c * self.start[j]})
                    if j in self.quot:
                        num, C = self.add(num, self.scale(self.quot[j][0], c), -1), self.quot[j][1]
                    else:
                        form = self.add(form, self.scale(self.forms[j], c), -1)
            comb = {str(st[j]): str(vj) for vj, j in zip(v, known) if vj}
            if not dens:
                self.assign(u, form, "conservation")
                self.record("conservation", u, combination=comb)
                return True
            self.quot[u] = (self.add(self.mul(form, C), num), C)
            self.how[u] = "quotient"
            self.record("conservation", u, combination=comb, quotient=True)
            return True
        return False


# ---- the numbers of a cascade -------------------------------------------------------------------


class _Series:
    """The Taylor coefficients 0..K of the atoms and their products at values of the kappas modulo p."""

    def __init__(self, cas, kap, K):
        self.cas, self.kap, self.K, self.p = cas, list(kap), K, cas.p
        self.memo = {}

    def atom(self, a):
        if a in self.memo:
            return self.memo[a]
        k, K, p = self.cas.atoms[a], self.K, self.p
        inv = [0] + [pow(i, -1, p) for i in range(1, K + 2)]
        if k[0] == "t":
            s = [0] * (K + 1)
            if k[1] <= K:
                s[k[1]] = pow(math.factorial(k[1]), -1, p)
        elif k[0] == "y":
            self.cas.ensure(K + k[2] + 1)
            y = self.cas.data[k[1]]
            s = []
            for i in range(K + 1):
                c = y[i + k[2]]
                for j in range(1, k[2] + 1):
                    c = c * (i + j) % p
                s.append(c)
        elif k[0] == "E0":
            s = [1]
            for i in range(K):
                s.append(s[-1] * self.kap[k[1]] % p * inv[i + 1] % p)
        elif k[0] in ("X", "I"):
            m = self.mono(k[-1])
            s = [0]
            for i in range(K):
                prev = self.kap[k[1]] * s[-1] if k[0] == "X" else 0
                s.append((prev + m[i]) * inv[i + 1] % p)
        else:
            raise _CascadeError(f"an unknown {k} in a closing relation")
        self.memo[a] = s
        return s

    def mono(self, m):
        key = ("m", m)
        if key in self.memo:
            return self.memo[key]
        K, p = self.K, self.p
        s = flint.nmod_poly([1], p)
        for a, e in m:
            b = flint.nmod_poly(self.atom(a), p)
            for _ in range(e):
                s = s.mul_low(b, K + 1)
        out = [int(x) for x in s.coeffs()][: K + 1]
        s = out + [0] * (K + 1 - len(out))
        self.memo[key] = s
        return s


def _relations(cas):
    """Per closing relation the products Gamma_m and their coefficients c_m."""
    out = []
    for e in cas.relations:
        mons = sorted(e)
        out.append((mons, [e[m] for m in mons]))
    return out


def _gmat(cas, mons, kap, K):
    if (K + 1) * len(mons) > work.cap("batch_entries"):
        raise _CapError(f"a matrix of {K + 1} orders x {len(mons)} products of a closing relation")
    S = _Series(cas, kap, K)
    G = flint.nmod_mat(K + 1, len(mons), cas.p)
    for j, m in enumerate(mons):
        s = S.mono(m)
        for i in range(K + 1):
            G[i, j] = s[i]
    return G


def _at_kappa(P, cas, kap):
    """A constant with each kappa and 1/kappa replaced by the numbers `kap`; unchanged for None."""
    if kap is None:
        return P
    at = {}
    for j, x in enumerate(kap):
        at.update({f"si_kap{j}": x, f"si_ikap{j}": pow(x, -1, cas.p) if x else 0})
    return P.subs(at)


def _sparse_of(P):
    return {tuple((i, e) for i, e in enumerate(m) if e): int(c) for m, c in zip(P.monoms(), P.coeffs())}


def _conditional(cas, rels, kap, K, extra=()):
    """The rows of the fiber points with kappa(eta) = kap, None for kappa unknown or no pivot."""
    rows = []
    for mons, cs in rels:
        G = _gmat(cas, mons, kap if kap is not None else [0] * _PIVOTS, K)
        R, rho = G.rref()
        for i in range(rho):
            P = 0 * cas.one
            for j in range(len(mons)):
                x = int(R[i, j])
                if x:
                    P += _at_kappa(cs[j], cas, kap) * x
            if P != 0:
                rows.append(P)
    rows += [_at_kappa(P, cas, kap) for P in cas.side] + list(cas.zero) + list(extra)
    return [P for P in rows if P != 0]


def _eliminate(cas, rows):
    """The rows after elimination of the auxiliary constants that a linear row determines, where neither the maximal
    degree of the rows nor the cap observer_step is exceeded."""
    gens = list(cas.ctx.gens())
    rows = [(P, P.degrees()) for P in rows if P != 0]
    top = max((P.total_degree() for P, _ in rows), default=0)
    present = sorted({k for _, d in rows for k in range(2 * cas.nc, len(gens)) if d[k]})
    for k in present:
        fix = [P for P, d in rows if d[k] == 1 and P.derivative(k).is_constant()]
        if not fix:
            continue
        P = min(fix, key=len)
        a = int(P.derivative(k).leading_coefficient())
        sub = -(P - a * gens[k]) * pow(a, -1, cas.p)
        ds = sub.total_degree()
        hit = [R for R, d in rows if R is not P and d[k]]
        cas.charge(sum(len(R) for R in hit))
        if ds > 1 and any(sum(m) + m[k] * (ds - 1) > top for R in hit for m in R.monoms()):
            continue
        # a substitution past the cap of one step keeps the constant and the row that fixes it
        size = sum(len(R) * len(sub) ** R.degrees()[k] for R in hit)
        if size > work.cap("observer_step"):
            continue
        if cas.meter.spend(size):
            raise _CapError(cas.meter.reason())
        new = [cas.norm(R.compose(*[sub if i == k else g for i, g in enumerate(gens)])) for R in hit]
        rows = [(R, d) for R, d in rows if R is not P and not d[k]] + [(R, R.degrees()) for R in new if R != 0]
    return [P for P, _ in rows]


def _prepared(cas, rows, shift=0):
    """The rows of _eliminate() as sparse polynomials without inverse coordinates, constants shifted by `shift`."""
    nc = cas.nc
    out = []
    for P in _eliminate(cas, rows):
        cas.charge(len(P))
        # times a monomial in the coordinates, with no inverse of a coordinate left: the same zeros on the torus
        top = [max((m[nc + i] for m in P.monoms()), default=0) for i in range(nc)]
        if any(top):
            P = cas.norm(P * cas.ctx.from_dict({tuple(top) + (0,) * (len(cas.names) - nc): 1}))
        out.append({tuple((v + shift if v >= 2 * nc else v, e) for v, e in m): c for m, c in _sparse_of(P).items()})
    return out


def _count_sparse(sp, names, nc, nsep, p, need=None, record=None):
    """Number of torus points of the sparse rows modulo p; None where it is not finite or a coordinate of `need`
    occurs in no row."""
    from .discrete import _gb_count, _ms_sparse, _smul

    sp = _reduce_rows(sp, p)
    used = sorted({v for P in sp for m in P for v, _ in m})
    entry = {
        "names": [names[v] for v in used],
        "rows": [{tuple((names[v], e) for v, e in m): c for m, c in P.items()} for P in sp],
        "degrees": [_deg(P) for P in sp],
        "torus": [names[v] for v in used if v < nc],
        "sep": [names[v] for v in used if v < nsep],
        "count": None,
    }
    if record is not None:
        record.append(entry)
    if any(list(P) == [()] for P in sp):
        entry["count"] = 0
        return 0
    keep = [names[v] for v in used]
    eqs = [_ms(P, names) for P in sp]
    fac = {(): 1}
    for v in used:
        if v < nc:
            fac = _smul(fac, {((v, 1),): 1}, p)
    eqs.append(_ms_sparse(fac, names, "si_w") + "-1")
    # one call may take what is left of the shared meter of the cascade
    with work.local_caps(msolve_work=work.cap("observer_work")):
        k = _gb_count(keep, p, eqs, [names[v] for v in used if v < nsep])
    # a coordinate in no row is free on every point there is
    k = None if k and any(v not in used for v in (range(nc) if need is None else need)) else k
    entry["count"] = k
    return k


def _count_polys(cas, rows, label="conditional"):
    """The number of points of the rows of one run as in _count_sparse(), recorded in cas.systems under `label`."""
    rec = []
    k = _count_sparse(_prepared(cas, rows), cas.names, cas.nc, cas.nsep, cas.p, record=rec)
    rec[0]["label"] = label
    cas.systems += rec
    return k


def _reduce_rows(rows, p):
    """The rows in reduced echelon form over their monomials modulo p, the constant last."""
    mons = sorted({m for P in rows for m in P}, key=lambda m: (-sum(e for _, e in m), m))
    if not mons:
        return []
    if len(rows) * len(mons) > work.cap("batch_entries"):
        raise _CapError(f"a matrix of {len(rows)} x {len(mons)} entries in the reduction of the rows")
    col = {m: j for j, m in enumerate(mons)}
    A = flint.nmod_mat(len(rows), len(mons), p)
    for i, P in enumerate(rows):
        for m, c in P.items():
            A[i, col[m]] = c % p
    work.tick((len(rows), len(mons)))
    R, rank = A.rref()
    return [{mons[j]: int(R[i, j]) for j in range(len(mons)) if int(R[i, j])} for i in range(rank)]


def _interp(xs, ys, p):
    """The nmod_poly through the points at distinct `xs` modulo p."""
    return interpolate(xs, ys, p)[0]


def _scan(cas, mons, rng):
    """(roots in GF(p), complete): the values of kappa at which one relation loses rank; None where the cap is exceeded
    or the relation does not attain full rank."""
    p, M = cas.p, len(mons)
    n = M
    while True:
        if n > 4 * M + 40:
            return None
        G = _gmat(cas, mons, _kap0(rng.randint(2, p - 1)), n - 1)
        if G.rank() == M:
            break
        n += 4
    W = [flint.nmod_mat(M, k, [rng.randint(0, p - 1) for _ in range(M * k)], p) for k in (n, n + 8)]
    bound = M * (n + 7)
    if bound > _ROOT_DEGREE:
        return None
    xs, d1, d2 = [], [], []
    for x in range(1, bound + 2):
        G = _gmat(cas, mons, _kap0(x), n + 7)
        Gn = flint.nmod_mat(n, M, [int(G[i, j]) for i in range(n) for j in range(M)], p)
        xs.append(x)
        d1.append(int((W[0] * Gn).det()))
        d2.append(int((W[1] * G).det()))
    g = _interp(xs, d1, p).gcd(_interp(xs, d2, p))
    if g == 0:
        # both minors vanish at every kappa: the roots are not bounded
        raise _CascadeError("both minors of the scan vanish identically")
    if g.degree() < 1:
        return [], True
    _, fac = g.factor()
    roots = [(-int(f[0]) * pow(int(f[1]), -1, p)) % p for f, _ in fac if f.degree() == 1]
    return roots, all(f.degree() == 1 for f, _ in fac)


def _kap0(x):
    """The values of the kappas, the first equal to x and the others zero."""
    return [x] + [0] * (_PIVOTS - 1)


def _kappa_atoms(cas, mons):
    """Whether a product of the list contains an atom that depends on kappa."""

    def dep(a):
        k = cas.atoms[a]
        return k[0] in ("E0", "X", "Z") or (k[0] == "I" and any(dep(b) for b, _ in k[-1]))

    return any(dep(a) for m in mons for a, _ in m)


def _empty_branch(cas):
    """Whether the closing relations without unknown jets and kappa, side rows and zero constants have no point."""
    eqs = [e for e in cas.equations() if not cas.unknowns(e)]
    cas.relations = eqs
    rels = [(m, c) for m, c in _relations(cas) if not _kappa_atoms(cas, m)]
    K = max([len(m) for m, _ in rels] + [0]) + _MARGIN
    return _count_polys(cas, _conditional(cas, rels, None, K)) == 0


def _check_truth(cas, rels, K):
    """Raise _CascadeError unless every side row and every closing relation vanishes at the point of the run."""
    tv = cas.truth()
    if any(int(P(*tv)) for P in cas.side):
        raise _CascadeError("a side row does not vanish at the point of the run")
    kap = [tv[2 * cas.nc + _AUX + 2 * j] for j in range(_PIVOTS)]
    for mons, cs in rels:
        G = _gmat(cas, mons, kap, K)
        c = flint.nmod_mat(len(mons), 1, [int(x(*tv)) for x in cs], cas.p)
        if any(int(x) for x in (G * c).entries()):
            raise _CascadeError("a closing relation does not vanish at the point of the run")


def _distinct(rels):
    """The relations, in increasing size, without constant multiples of an earlier one."""
    out = []
    for e in sorted(rels, key=len):
        m0 = next(iter(e))
        if any(set(f) == set(e) and all(e[m] * f[m0] == f[m] * e[m0] for m in e) for f in out):
            continue
        out.append(e)
    return out


def _eliminated(cas, rels=None):
    """(relations, start rows) after elimination of the atoms Z of the pivots, all zero on the fiber; None where no
    relation remains."""
    out, starts = [], []
    for e in cas.relations if rels is None else rels:
        mine = []
        while True:
            dep = {a for m in e for a, _ in m if _kappa_atoms(cas, [((a, 1),)])}
            lin = [a for a in sorted(dep) if all(dict(m).get(a, 0) <= 1 for m in e)]
            if not dep or not lin:
                break
            a = lin[-1]
            k = cas.atoms[a]
            A = {m: c for m, c in e.items() if not dict(m).get(a)}
            B = {tuple(x for x in m if x[0] != a): c for m, c in e.items() if dict(m).get(a)}
            if A and list(B) == [()]:
                # a constant B: the points where it vanishes are a branch of their own
                cas.inverse(B[()])
            # R = 0 iff R / B = C exp(lam t) vanishes: the Taylor coefficients of R up to the first order where the
            # one of B is not zero as a constant pin C = 0
            Rj, Bj = e, B
            for _ in range(_MARGIN):
                mine.append(cas.at0(Rj))
                if not cas.vanishes(cas.at0(Bj)):
                    break
                Rj, Bj = cas.D(Rj), cas.D(Bj)
            # Dt Z = g Z + r
            if k[0] == "Z":
                g, r = cas.zpiv[k[1]]["g"], cas.zpiv[k[1]]["r"]
            else:
                g = {(): cas.kaps[k[1]][0]} if k[0] in ("E0", "X") else {}
                r = {} if k[0] == "E0" else {k[-1]: cas.one}
            e = cas.add(cas.mul(cas.D(A), B), cas.mul(A, cas.D(B)), -1)
            e = cas.add(e, cas.mul(r, cas.mul(B, B)))
            e = cas.spend(cas.add(e, cas.mul(g, cas.mul(A, B)), -1))
        if dep and not lin:
            continue
        starts += mine
        if e:
            out.append(e)
    if not out and not starts:
        return None
    return out, [P for P in starts if P != 0]


def _eliminated_count(cas, K, log=None):
    """Upper bound on the count of a run: the pivot atoms are eliminated from one relation at a time, in increasing
    size, until the count is finite."""
    eqs, starts, k, K0 = [], [], None, K - _MARGIN
    rels_left = _distinct(cas.relations)
    for e in rels_left:
        got = _eliminated(cas, [e])
        if got is None:
            continue
        eqs += got[0]
        starts += got[1]
        rels = [(sorted(f), [f[m] for m in sorted(f)]) for f in eqs]
        K = max([len(m) for m, _ in rels] + [K0]) + _MARGIN
        if not cas.zero:
            _check_truth(cas, rels, K)
        k = _count_polys(cas, _conditional(cas, rels, None, K, starts), "eliminated")
        if log:
            log(f"pivots {', '.join(pv['state'] for pv in cas.pivots + cas.zpiv)}, {len(eqs)} relations: count {k}")
        if k is not None:
            break
    if not eqs and not starts:
        raise _CascadeError("an atom of a pivot that is not linear in every closing relation")
    return {"count": k, "roots": None}


def _branch_count(cas, rng, log=None):
    """{"count", "roots"} of one run by conditional counts at the roots of the scan, else by elimination of the pivot
    atoms."""
    rels = _relations(cas)
    if not rels:
        raise _CascadeError("no closing relation")
    K = max(len(m) for m, _ in rels) + _MARGIN
    if cas.zpiv or len(cas.pivots) > 1:
        # the atoms of a general pivot have no series at the point: the rows after the elimination are checked
        return _eliminated_count(cas, K, log)
    if not cas.zero:
        _check_truth(cas, rels, K)
    if not cas.pivots:
        k = _count_polys(cas, _conditional(cas, rels, None, K))
        return {"count": k, "roots": None}
    try:
        return _scanned_count(cas, rels, K, rng, log)
    except _CascadeError as e:
        try:
            return _eliminated_count(cas, K, log)
        except _CascadeError:
            raise e from None


def _scanned_count(cas, rels, K, rng, log):
    """The count of a run with one pivot by the scan of kappa."""
    full, roots, total = [], set(), 0
    free = [(m, c) for m, c in rels if not _kappa_atoms(cas, m)]
    for mons, cs in rels:
        if (mons, cs) in free:
            continue
        got = _scan(cas, mons, rng)
        if got is None:
            continue
        rts, rational = got
        if log:
            log(f"scan of a relation of {len(mons)} products: roots {rts}, all in GF(p): {rational}")
        if not rational:
            raise _CascadeError("a root of the scan outside GF(p)")
        full.append((mons, cs))
        roots |= set(rts)
    if not full:
        raise _CascadeError("no closing relation of full rank at a random kappa")
    if cas.uses_ikap or cas.monomial(cas.pivots[0]["a0"]):
        roots.discard(0)
    # the points where every relation of full rank vanishes term by term, kappa unknown; the relations free of
    # kappa hold there as everywhere
    struct = [c for _, cs in full for c in cs] + _conditional(cas, free, None, K)
    k0 = _count_polys(cas, [P for P in struct if P != 0], "structural")
    if k0 is None:
        raise _CascadeError("the points where the closing relations vanish term by term have no finite count")
    total = k0
    per = {}
    for r in sorted(roots):
        k = _count_polys(cas, _conditional(cas, rels, _kap0(r), K), f"kappa {r}")
        per[r] = k
        if log:
            log(f"root {r}: count {k}")
        if k is None:
            raise _CascadeError(f"no finite count at the root {r} of the scan")
        total += k
    if log:
        log(f"pivot {cas.pivots[0]['state']}: structural {k0}, roots {per}")
    return {"count": total, "roots": per, "structural": k0}


def cascade_count(u, cs, ncoord, floor, meter, log=None):
    """The count of one unit by the cascade, summed over the branches: an upper bound of the fiber at the point
    modulo p in the first `ncoord` coordinates, {"count", "complete", "why", "seconds", "route", "point", "branches",
    "skipped"}, "count" None where the cascade does not apply."""
    t0 = time.monotonic()
    p = PRIMES[0]
    rng = session.current().rng("observer cascade", tuple(str(c) for c in cs))
    syms = [spy.Symbol(str(c)) for c in cs]
    at = {s: rng.randint(2, p - 1) for s in syms}
    out = {"route": "cascade", "count": None, "complete": False, "why": None}
    skipped = []
    try:
        with work.shared_work(most=work.cap("observer_work")):
            total, steps = _branches(u, syms, ncoord, at, p, meter, rng, log, skipped)
    except (_CascadeError, _CapError) as e:
        out["why"] = str(e)
        return out
    out.update(count=total, complete=total == floor, branches=steps, seconds=round(time.monotonic() - t0, 2))
    out["skipped"] = skipped
    out["point"] = {"prime": p, "bits": p.bit_length(), "names": [str(c) for c in cs]}
    return out


def _run_one(u, syms, ncoord, at, p, meter, zero, evaluate=None):
    """(cascade, value) of one run on a branch: the plain cascade, or the one with reduced derivatives where the plain
    cascade fails."""
    errors = []
    for reduce in (False, True):
        cas = Cascade(u, syms, at, p, meter, zero, reduce)
        cas.nsep = ncoord
        data = taylor(cas.st, cas.F, cas.G, cas.x0, at, 40, p)
        if data is None:
            raise _CascadeError("a pole at the random point")
        cas.extend = lambda K, c=cas: taylor(c.st, c.F, c.G, c.x0, at, K, p)
        cas.setup(data)
        try:
            cas.run()
            return cas, (evaluate(cas) if evaluate else None)
        except _CascadeError as e:
            errors.append((f"{'reduced' if reduce else 'plain'}: {e.args[0]}", cas))
    raise _CascadeError("; ".join(t for t, _ in errors), errors[0][1])


def _runs(u, syms, ncoord, at, p, meter, log, skipped=None, evaluate=None):
    """The runs of the cascade of one unit, one per branch that arises from a division by a non-monomial constant."""
    todo, seen = [[]], set()
    while todo:
        zero = todo.pop(0)
        key = frozenset(str(z) for z in zero)
        if key in seen:
            continue
        seen.add(key)
        if len(seen) > _BRANCHES:
            raise _CascadeError(f"more than {_BRANCHES} branches")
        try:
            cas, value = _run_one(u, syms, ncoord, at, p, meter, zero, evaluate)
        except _CascadeError as e:
            if not zero or len(e.args) < 2 or not _empty_branch(e.args[1]):
                raise _CascadeError(e.args[0]) from None
            if skipped is not None:
                skipped.append({"zero": [str(z) for z in zero], "systems": e.args[1].systems})
            continue
        if log:
            log(f"branch with {len(zero)} constants zero, steps: " + ", ".join(f"{h} {x}" for h, x in cas.steps))
        yield cas, value
        todo += cas.branches


def _branch_info(cas):
    """The record of one run for cascade_count()."""
    return {
        "zero": [str(z) for z in cas.zero],
        "reduce": cas.reduce,
        "steps": cas.steps,
        "trace": cas.trace,
        "pivots": [pv["state"] for pv in cas.pivots],
        "general": [z["state"] for z in cas.zpiv],
        "data_order": len(cas.data[0]) - 1,
        "orders": [len(d) - 1 for d in cas.data[: cas.nout]],
    }


def _branches(u, syms, ncoord, at, p, meter, rng, log, skipped=None):
    """(count, steps) of one unit summed over the runs of the branches."""

    def evaluate(cas):
        got = _branch_count(cas, rng, log)
        if got["count"] is None:
            raise _CascadeError("the conditional system has no finite count")
        return got

    total, steps = 0, []
    for cas, got in _runs(u, syms, ncoord, at, p, meter, log, skipped, evaluate):
        steps.append({**_branch_info(cas), "count": got["count"], "roots": got.get("roots"), "systems": cas.systems})
        total += got["count"]
    return total, steps


def _plain_rows(cas):
    """The rows of a run: closing relations without the pivot atoms, side rows and constants set to zero."""
    rels, starts = _relations(cas), []
    if cas.pivots or cas.zpiv:
        got = _eliminated(cas, _distinct(cas.relations))
        if got is None:
            raise _CascadeError("an atom of a pivot that is not linear in every closing relation")
        rels, starts = [(sorted(e), [e[m] for m in sorted(e)]) for e in got[0]], got[1]
    K = max([len(m) for m, _ in rels] + [0]) + _MARGIN
    if not cas.zero:
        _check_truth(cas, rels, K)
    return _conditional(cas, rels, None, K, starts)


def joint_count(units, coords, floor, log=None):
    """The joint count of the units, added one at a time until the count is finite. The system consists of the rows of
    each run with the kappas of the pivots as unknowns, all units at one random point; the counts are summed over the
    combinations of the branches of the units. {"count", "complete", "units", "why", "seconds", "point", "branches",
    "systems"}, as in cascade_count(): "branches" lists per unit the runs ({"zero", "steps", "pivots", "data_order"}),
    "systems" one entry per combination of runs, with the auxiliary constants of unit j named si_a<j>_<k>."""
    t0 = time.monotonic()
    p = PRIMES[0]
    cs = list(coords) + [x for u in units for x in u.free_starts]
    syms = [spy.Symbol(str(c)) for c in cs]
    rng = session.current().rng("observer joint", tuple(cs))
    at = {s: rng.randint(2, p - 1) for s in syms}
    nc, width = len(cs), _AUX + 2 * _PIVOTS
    names = [f"si_o{i}" for i in range(nc)] + [f"si_i{i}" for i in range(nc)]
    out = {"route": "joint", "count": None, "complete": False, "why": None}
    out["point"] = {"prime": p, "bits": p.bit_length(), "names": cs}
    runs, need, out["branches"] = [], set(range(len(coords))), []
    try:
        for j, u in enumerate(units[:_MAX_UNITS]):
            meter = work.Meter("observer cascade", work.cap("observer_terms"), "terms")
            mine, info = [], []
            for cas, rows in _runs(u, syms, len(coords), at, p, meter, log, None, _plain_rows):
                mine.append(_prepared(cas, rows, j * width))
                info.append(_branch_info(cas))
            out["branches"].append(info)
            names += [f"si_a{j}_{k}" for k in range(width)]
            runs.append(mine)
            need |= {cs.index(x) for x in u.free_starts}
            combos = math.prod(len(r) for r in runs)
            if combos > _BRANCHES:
                raise _CascadeError(f"more than {_BRANCHES} combinations of branches")
            total, rec = 0, []
            for combo in itertools.product(*runs):
                k = _count_sparse([P for rows in combo for P in rows], names, nc, len(coords), p, sorted(need), rec)
                if k is None:
                    break
                total += k
            else:
                if log:
                    log(f"joint count of {j + 1} units: {total}")
                out.update(count=total, complete=total == floor, units=j + 1, systems=rec)
                break
            if log:
                log(f"joint count of {j + 1} units: no finite count")
    except (_CascadeError, _CapError) as e:
        out["why"] = str(e)
    out["seconds"] = round(time.monotonic() - t0, 2)
    return out


def _cascades(units, coords, floor, log=None):
    """The smallest count of a single unit by the cascade, None where no unit yields a count."""
    best, last = None, None
    for u in units:
        um = work.Meter("observer cascade", work.cap("observer_terms"), "terms")
        got = cascade_count(u, list(coords) + list(u.free_starts), len(coords), floor, um, log)
        if got["complete"]:
            from . import observerq

            got.update(observerq.verify(got, u, list(coords) + list(u.free_starts), len(coords), floor, log))
        if log:
            log(f"cascade of a unit: count {got['count']}, {got['why'] or 'finite'}")
        if got["count"] is not None and (best is None or got["count"] < best["count"]):
            best = got
        if best is not None and best["complete"]:
            break
        # units of one model fail alike: a second failure with the same text ends the single counts
        if got["count"] is None and best is None and got["why"] == last:
            break
        last = got["why"] if got["count"] is None else None
    return best


def run(parts, coords, positive, floor, timing=None, log=None):
    """The count of the fiber by the joint linear units of all conditions and segments, else by the cascade of single
    units or by the joint count of the units; None where no route yields a finite count. {"count", "complete", "cert",
    "premise", "info"}, `cert` the error bound of the verified count in the form of discrete.count_certificate(),
    available for the linear route and for the cascade of a single unit, not for the joint count."""
    from . import tower

    t = time.monotonic()
    units, ext, _ = tower.segment_units(parts, coords, positive)
    if not units:
        return None
    meter = work.Meter("observer", work.cap("observer_terms"), "terms")
    try:
        got = linear_count(units, ext, len(coords), floor, meter, log=log)
        if got is None:
            most = work.cap("observer_products")
            with (
                work.shared_work(most=work.cap("observer_work")),
                work.budget(most, f"observer_products of {work._num(most)} term products"),
            ):
                got = _cascades(units, coords, floor, log)
                if len(units) > 1 and (got is None or not got["complete"]):
                    both = joint_count(units, coords, floor, log)
                    if both["count"] is not None and (got is None or both["count"] < got["count"]):
                        got = both
    except _CapError:
        got = None
    if timing is not None:
        timing["observer"] = round(time.monotonic() - t, 2)
    if got is None or got["count"] is None:
        return None
    cert = {"bound": got.get("bound"), "why": got.get("why"), "bits": got.get("bits"), "count": got["count"]}
    cert["bezout"] = got.get("bezout_bits")
    info = {k: got.get(k) for k in ("route", "count", "units", "rows", "unknowns", "bits", "bound", "why", "seconds")}
    # a free start after an event is drawn with the coordinates
    premise = any(u.free_starts and not u.crossing for u in units)
    out = {"count": got["count"], "complete": got["complete"], "cert": cert, "premise": premise, "info": info}
    if got["route"] != "linear":
        # the count, the branches and the systems of the cascade (cascade_count()) for the bound of the count
        out["cascade"] = got
    return out
