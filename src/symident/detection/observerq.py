"""The count of a cascade of observer forms repeated over Q at an integer point with the same steps as the runs modulo
p, and the error bound of observerbound.cascade_bound()."""

import contextlib
import math
import time
from fractions import Fraction

import flint
import sympy as spy

from .. import session
from ..errors import RouteError
from ..gfp import PRIMES
from . import observer, observerbound, work

# (h, g, w, he, ge, we, o): the total degree in the unknowns, the degree in the inverses of the coordinates and the
# weight in the data; the same with the definitions expanded and an inverse 1/c of the weight of c; the largest
# order of a datum of an output read, definitions expanded (-1 for none)
_ZERO = (0, 0, 0, 0, 0, 0, -1)


class _RefusedError(RouteError):
    """The replay does not apply; the message names the step."""


def _max(a, b):
    return tuple(map(max, a, b))


def _sum(a, b):
    return tuple(x + y for x, y in zip(a[:6], b[:6])) + (max(a[6], b[6]),)


class _Tests:
    """The results of the zero tests of the runs in order, with the weights of the zero results and of the divisions
    with remainder zero."""

    def __init__(self):
        self.log, self.drops, self.divides = [], [], []

    def note(self, kind, answer, weight=0):
        answer = bool(answer)
        self.log.append((kind, answer))
        if answer and weight:
            self.drops.append(weight)
        return answer


class _C:
    """A constant: the value v (an mpoly over GF(p) or Q) with the bounds b of _ZERO; each zero test is recorded."""

    __slots__ = ("v", "b", "t")
    __hash__ = None  # type: ignore[assignment]
    _READ = ("monoms", "coeffs", "terms", "to_dict", "degrees", "total_degree", "leading_coefficient")

    def __init__(self, v, b, t):
        self.v, self.b, self.t = v, b, t

    @staticmethod
    def _of(o):
        if isinstance(o, _C):
            return o.v, o.b
        if isinstance(o, (int, flint.fmpq, flint.nmod)):
            return o, _ZERO
        raise _RefusedError(f"a constant combined with {type(o).__name__}")

    def __add__(self, o):
        v, b = _C._of(o)
        return _C(self.v + v, _max(self.b, b), self.t)

    __radd__ = __add__

    def __sub__(self, o):
        v, b = _C._of(o)
        return _C(self.v - v, _max(self.b, b), self.t)

    def __rsub__(self, o):
        v, b = _C._of(o)
        return _C(v - self.v, _max(self.b, b), self.t)

    def __neg__(self):
        return _C(-self.v, self.b, self.t)

    def __mul__(self, o):
        v, b = _C._of(o)
        return _C(self.v * v, _sum(self.b, b), self.t)

    __rmul__ = __mul__

    def __pow__(self, e):
        return _C(self.v**e, tuple(e * x for x in self.b[:6]) + self.b[6:], self.t)

    def __mod__(self, z):
        return _C(self.v % z.v, self.b, self.t)

    def __eq__(self, o):
        v, b = _C._of(o)
        return self.t.note("equal", self.v == v, max(self.b[5], b[5]))

    def __ne__(self, o):
        return not self.__eq__(o)

    def __bool__(self):
        return not self.__eq__(0)

    def __len__(self):
        return len(self.v)

    def __str__(self):
        return str(self.v)

    __repr__ = __str__

    def __call__(self, *a):
        return self.v(*a)

    def is_constant(self):
        return self.t.note("number", self.v.is_constant(), self.b[5])

    def __getattr__(self, name):
        if name in _C._READ:
            return getattr(self.v, name)
        raise _RefusedError(f"an operation {name} on a constant")


class _Ctx:
    """The ring of constants: gens() and from_dict() return constants with the bounds of their monomials."""

    def __init__(self, raw, nc, tests):
        self.raw, self.nc, self.t, self.ebounds, self._gens = raw, nc, tests, {}, None

    def _bounds(self, m):
        h, g = sum(m), sum(m[self.nc : 2 * self.nc])
        return (h, g, 0, h, g, 0, -1)

    def gens(self):
        if self._gens is None:
            n = len(self.raw.gens())
            self._gens = []
            for k, g in enumerate(self.raw.gens()):
                b = self._bounds([int(i == k) for i in range(n)])
                self._gens.append(_C(g, b[:3] + self.ebounds.get(k, b[3:]), self.t))
        return list(self._gens)

    def register(self, k, eb):
        self.ebounds[k] = tuple(eb)
        self._gens = None

    def from_dict(self, d):
        b = _ZERO
        for m in d:
            b = _max(b, self._bounds(m))
        return _C(self.raw.from_dict(d), b, self.t)


def _number(x, p):
    """A sympy rational or an integer modulo p, or as an fmpq for p = 0."""
    x = spy.Rational(x)
    if p:
        return observer._modp(x, p)
    return flint.fmpq(int(x.p), int(x.q))


class _Run(observer.Cascade):
    """The cascade over GF(p) (p > 0) or Q (p = 0) with constants of _C and the tests recorded in `tests`."""

    def __init__(self, u, cs, at, p, meter, zero, reduce, tests):
        super().__init__(u, cs, at, p or PRIMES[0], meter, (), reduce)
        self.p, self.tests = p, tests
        raw = (
            flint.nmod_mpoly_ctx.get(self.names, modulus=p, ordering="degrevlex")
            if p
            else flint.fmpq_mpoly_ctx.get(self.names, ordering="degrevlex")
        )
        self.rawctx, self.ctx = raw, _Ctx(raw, self.nc, tests)
        for name, val in list(vars(self).items()):
            setattr(self, name, self._wrap(val))
        self.zero = [_C(z.v, z.b, tests) for z in zero]
        # the rows v c - 1 of the divisions by a constant of the data, (degree, weight, order); the largest order of a
        # datum of an output and of any series read by a constant
        self.hidden, self.order = [], [-1, -1]

    def _wrap(self, val):
        if isinstance(val, (list, tuple)):
            return type(val)(self._wrap(x) for x in val)
        if not isinstance(val, flint.nmod_mpoly):
            return val
        d = val.to_dict()
        if any(int(c) != 1 for c in d.values()):
            raise _RefusedError("a constant of the cascade that is not a monomial")
        return self.ctx.from_dict({m: 1 for m in d})

    def _inv(self, x):
        if not x:
            raise _RefusedError("a division by zero")
        return pow(int(x), -1, self.p) if self.p else 1 / flint.fmpq(x)

    def poly(self, e):
        n, d = len(self.names), {}
        for m, c in spy.Poly(spy.expand(e), *self.cs).terms():
            d[tuple(m) + (0,) * (n - self.nc)] = _number(c, self.p)
        return self.ctx.from_dict(d)

    def monomial(self, c):
        res = len(c.v) == 1 and all(e == 0 for e in c.v.monoms()[0][2 * self.nc :])
        # a constant that is a monomial here and has two terms over Q(theta) lost one of two fixed coefficients
        return self.tests.note("monomial", res, 2 * c.b[5])

    def norm(self, c):
        d = c.v.to_dict()
        if not any(m[i] and m[j] for m in d for i, j in self.pairs):
            return c
        out = {}
        for m, v in d.items():
            m = list(m)
            for i, j in self.pairs:
                k = min(m[i], m[j])
                m[i] -= k
                m[j] -= k
            m = tuple(m)
            out[m] = (out.get(m, 0) + int(v)) % self.p if self.p else out.get(m, 0) + v
        return _C(self.rawctx.from_dict({m: v for m, v in out.items() if v}), c.b, self.tests)

    def _hidden(self, c, val, b):
        """`val` = 1/c times a monomial with bounds b; where c depends on the data, 1/c counts as an unknown v with the
        row v c - 1."""
        if not c.b[5]:
            return _C(val, b, self.tests)
        self.hidden.append((1, c.b[2], max(c.b[6], 0)))
        return _C(val, _sum(b, (1, 0, 0, 1, 0, c.b[5], c.b[6])), self.tests)

    def inverse(self, c, branch=True):
        if c.is_constant():
            one = self.rawctx.from_dict({(0,) * len(self.names): self._inv(c.v.leading_coefficient())})
            return self._hidden(c, one, _ZERO)
        if self.monomial(c):
            ((m, v),) = c.v.to_dict().items()
            nc, inv = self.nc, [0] * len(self.names)
            for i in range(nc):
                inv[nc + i], inv[i] = m[i], m[nc + i]
            b = (sum(m), sum(m[:nc]), 0) * 2 + (-1,)
            return self._hidden(c, self.rawctx.from_dict({tuple(inv): self._inv(v)}), b)
        for v, d in self.aux:
            if d is not None and d == c:
                return v
        if len(self.aux) >= observer._AUX:
            raise observer._CascadeError(f"more than {observer._AUX} auxiliary constants")
        k = 2 * self.nc + len(self.aux)
        self.ctx.register(k, (1, 0, c.b[5], c.b[6]))
        v = self.ctx.gens()[k]
        self.aux.append((v, c))
        self.side.append(v * c - 1)
        if branch and not self.monomial(c):
            self.branches.append(self.zero + [self.expand(c)])
        return v

    def vanishes(self, c):
        if c == 0:
            return True
        if not self.zero and not self.defs:
            return False
        e = self.expand(c)
        if e == 0:
            return True
        for z in self.zero:
            res = (e.v % z.v) == 0
            self.tests.log.append(("multiple", res))
            if res:
                # the steps of the division of e by z in a graded order, at most the monomials of degree deg e
                nv = 2 * self.nc + len(self.aux) + 2 * len(getattr(self, "pivots", ()))
                if e.b[5] or z.b[5]:
                    self.tests.divides.append((e.b[5], math.comb(nv + e.b[3], e.b[3]), z.b[5]))
                # the leading coefficient of z, nonzero at the point
                if z.b[5]:
                    self.tests.drops.append(z.b[5])
                return True
        return False

    def expand(self, c):
        if not self.defs:
            return c
        raw = self._expanded(c.v, {i: d.v for i, d in self.defs.items()})
        return self.norm(_C(raw, c.b[3:6] * 2 + c.b[6:], self.tests))

    def define(self, c):
        if self.monomial(c) or c.is_constant():
            return c
        if len(self.aux) >= observer._AUX:
            raise observer._CascadeError(f"more than {observer._AUX} auxiliary constants")
        k = 2 * self.nc + len(self.aux)
        self.ctx.register(k, c.b[3:])
        w = self.ctx.gens()[k]
        self.aux.append((w, None))
        self.side.append(w - c)
        self.defs[k] = self.expand(c)
        return w

    def y0(self, r, k):
        x = self.data[r][k] * math.factorial(k)
        x = x % self.p if self.p else x
        wt = int(r < self.nout)
        self.order[1] = max(self.order[1], k)
        if wt:
            self.order[0] = max(self.order[0], k)
        v = self.rawctx.from_dict({(0,) * len(self.names): x}) if x else 0 * self.one.v
        return _C(v, (0, 0, wt) * 2 + ((k if wt else -1),), self.tests)

    def truth(self):
        raise _RefusedError("the values of the constants are taken by _truth_q()")


@contextlib.contextmanager
def _rational_modp(p):
    """Context in which observer._modp returns fmpq where the cascade runs over Q."""
    if p:
        yield
        return
    old = observer._modp
    observer._modp = lambda v, q: _number(v, 0) if q == 0 else old(v, q)
    try:
        yield
    finally:
        observer._modp = old


# ---- the series over Q ---------------------------------------------------------------------------


def taylor_q(st, F, G, x0, at, K):
    """The Taylor coefficients 0..K of the outputs at the integer point `at` over Q (fmpq), as in observer.taylor();
    None at a pole."""
    n = len(st)

    def poly(e):
        return [(tuple(m), _number(spy.sympify(c).xreplace(at), 0)) for m, c in spy.Poly(spy.expand(e), *st).terms()]

    fr = [spy.fraction(spy.cancel(spy.together(f))) for f in F]
    gr = [spy.fraction(spy.cancel(spy.together(g))) for g in G]
    polys = [poly(e) for nd in fr + gr for e in nd]
    try:
        xs = [[_number(v.xreplace(at), 0)] for v in x0]
    except ZeroDivisionError:
        return None
    # the series of every monomial of the states, each from a smaller one times one state
    ser, order = {}, []

    def add(m):
        if m in ser or not any(m):
            return
        i = next(j for j, e in enumerate(m) if e)
        parent = tuple(e - (j == i) for j, e in enumerate(m))
        add(parent)
        ser[m] = []
        order.append((m, parent, i))

    for P in polys:
        for m, _ in P:
            add(m)
    q = [[] for _ in range(n + len(G))]
    hist = [[] for _ in polys]
    for k in range(K + 1):
        for m, parent, i in order:
            x = xs[i]
            if not any(parent):
                ser[m].append(x[k])
                continue
            a = ser[parent]
            ser[m].append(sum((a[j] * x[k - j] for j in range(k + 1)), flint.fmpq(0)))
        for j, P in enumerate(polys):
            hist[j].append(sum((c * (ser[m][k] if any(m) else int(k == 0)) for m, c in P), flint.fmpq(0)))
        for i in range(n + len(G)):
            num, den = hist[2 * i], hist[2 * i + 1]
            if not den[0]:
                return None
            s = num[k] - sum((q[i][j] * den[k - j] for j in range(k)), flint.fmpq(0))
            q[i].append(s / den[0])
        for i in range(n):
            xs[i].append(q[i][k] / (k + 1))
    return [q[n + r] for r in range(len(G))]


def _atom_info(cas, a):
    """(weight, offset) of an atom in a closing row."""
    k = cas.atoms[a]
    if k[0] == "t":
        return 0, 0
    if k[0] == "y":
        return int(k[1] < cas.nout), k[2]
    if k[0] == "I":
        return _mono_info(cas, k[1])
    if k[0] == "E0":
        return 0, 0
    if k[0] == "X":
        return _mono_info(cas, k[-1])
    raise _RefusedError(f"an atom {k[0]} in a closing row")


def _mono_info(cas, m):
    w, off = 0, 0
    for a, e in m:
        wa, oa = _atom_info(cas, a)
        w, off = w + e * wa, max(off, oa if wa else 0)
    return w, off


def _series_q(cas, m, K, memo):
    """The Taylor coefficients 0..K of a product of atoms t, y and I over Q."""
    if m in memo:
        return memo[m]
    out = [flint.fmpq(1)] + [flint.fmpq(0)] * K
    for a, e in m:
        k = cas.atoms[a]
        if k[0] == "t":
            s = [flint.fmpq(0)] * (K + 1)
            if k[1] <= K:
                s[k[1]] = flint.fmpq(1, math.factorial(k[1]))
        elif k[0] == "y":
            y = cas.data[k[1]]
            if len(y) <= K + k[2]:
                raise _RefusedError("the series over Q are too short")
            s = [y[i + k[2]] * math.prod(range(i + 1, i + k[2] + 1)) for i in range(K + 1)]
        elif k[0] == "I":
            inner = _series_q(cas, k[1], K, memo)
            s = [flint.fmpq(0)] + [inner[i] / (i + 1) for i in range(K)]
        else:
            raise _RefusedError(f"an atom {k[0]} in a closing row")
        for _ in range(e):
            out = [sum((out[j] * s[i - j] for j in range(i + 1)), flint.fmpq(0)) for i in range(K + 1)]
    memo[m] = out
    return out


def _kseries(cas, m, K, memo):
    """The Taylor coefficients 0..K of a product of atoms as polynomials in the kappa of the pivot."""
    if m in memo:
        return memo[m]
    p = cas.p

    def P(cs):
        return flint.nmod_poly(cs, p) if p else flint.fmpq_poly(cs)

    def num(x):
        return x % p if p else flint.fmpq(x)

    def inv(i):
        return pow(i, -1, p) if p else flint.fmpq(1, i)

    zero, one, kap = P([]), P([1]), P([0, 1])
    out = [one] + [zero] * K
    for a, e in m:
        k = cas.atoms[a]
        if k[0] == "t":
            s = [zero] * (K + 1)
            if k[1] <= K:
                s[k[1]] = one * inv(math.factorial(k[1]))
        elif k[0] == "y":
            y = cas.data[k[1]]
            if len(y) <= K + k[2]:
                cas.ensure(K + k[2] + 1)
                y = cas.data[k[1]]
            s = [one * num(y[i + k[2]] * math.prod(range(i + 1, i + k[2] + 1))) for i in range(K + 1)]
        elif k[0] == "E0" and k[1] == 0:
            s = [one]
            for i in range(K):
                s.append(s[-1] * kap * inv(i + 1))
        elif k[0] in ("X", "I") and (k[0] == "I" or k[1] == 0):
            inner = _kseries(cas, k[-1], K, memo)
            s = [zero]
            for i in range(K):
                s.append(((kap * s[-1] if k[0] == "X" else zero) + inner[i]) * inv(i + 1))
        else:
            raise _RefusedError(f"an atom {k[0]} in a closing row with kappa")
        for _ in range(e):
            out = [sum((out[j] * s[i - j] for j in range(i + 1)), zero) for i in range(K + 1)]
    memo[m] = out
    return out


class _SeriesData:
    """The atoms of a run with the outputs at another point modulo q, for observer._gmat()."""

    def __init__(self, cas, data, extend, q):
        self.atoms, self.data, self.extend, self.p = cas.atoms, data, extend, q

    def ensure(self, n):
        if len(self.data[0]) <= n:
            data = self.extend(max(n, 2 * len(self.data[0])))
            if data is None:
                raise _RefusedError("a pole at the point")
            self.data = data


def _independent(G, M, K):
    """The lowest orders whose rows of G (modulo p) are linearly independent, at most M."""
    rows, rank = [], 0
    for k in range(K + 1):
        A = flint.nmod_mat([[int(G[i, j]) for j in range(M)] for i in rows + [k]], G.modulus())
        if A.rank() > rank:
            rows.append(k)
            rank += 1
            if rank == M:
                break
    return rows


# ---- the rows of a run -------------------------------------------------------------------------


def _relations(cas, ok):
    """(relations [(products, coefficients)], start rows) of a run, with the pivot atoms eliminated or one kappa
    retained as an unknown; without `ok`, the relations free of unknown jets and kappa."""
    if not ok:
        eqs = [e for e in cas.equations() if not cas.unknowns(e)]
        cas.relations = eqs
        return [(m, c) for m, c in observer._relations(cas) if not observer._kappa_atoms(cas, m)], []
    if cas.pivots or getattr(cas, "zpiv", None):
        got = observer._eliminated(cas)
        if got is not None:
            return [(sorted(e), [e[m] for m in sorted(e)]) for e in got[0]], got[1]
        # the closing rows with kappa an unknown, for one pivot
        if getattr(cas, "zpiv", None) or len(cas.pivots) > 1:
            raise _RefusedError("an atom of a pivot that is not linear in a closing relation, with more than one pivot")
    return observer._relations(cas), []


def _decide(cas, rels, extra=0):
    """(decisions, values): per relation (full, orders), full whether G has full column rank modulo p on the orders,
    or "kappa" where the relation contains kappa."""
    out, vals = [], []
    rng = session.current().rng("observer replay orders", tuple(str(c) for c in cas.cs))
    for mons, _ in rels:
        M = len(mons)
        K = M + observer._MARGIN
        if observer._kappa_atoms(cas, mons):
            # the orders of full rank at a random kappa, and the closing rows with kappa an unknown
            G = observer._gmat(cas, mons, observer._kap0(rng.randint(2, cas.p - 1)), K)
            I = _independent(G, M, K)
            # further orders remove the values of kappa where only the first orders are dependent
            I += list(range(max(I) + 1, max(I) + 1 + extra))
            out.append(("kappa", I))
            memo = {}
            cols = [_kseries(cas, m, max(I), memo) for m in mons]
            vals.append({k: [col[k] for col in cols] for k in I})
            continue
        G = observer._gmat(cas, mons, [0] * observer._PIVOTS, K)
        I = _independent(G, M, K)
        out.append((len(I) == M, I))
        vals.append({k: [int(G[k, j]) for j in range(M)] for k in I})
    return out, vals


def _row_bound(c, nc):
    """(degree, weight, order) of a row after clearing the inverses of the coordinates."""
    return (c.b[0] + nc * c.b[1], c.b[2], max(c.b[6], 0))


def _assemble(cas, rels, starts, decisions, G=None):
    """(rows, bounds, data order) of a run, with bounds (degree, weight, order) of the rows, the hidden rows and the
    saturation."""
    nc = cas.nc
    rows = list(cas.side) + list(cas.zero) + list(starts)
    bounds = [_row_bound(c, nc) for c in rows] + list(cas.hidden) + [(1 + nc, 0, 0)]
    order = cas.order[0]
    for r, ((mons, cs), (full, I)) in enumerate(zip(rels, decisions)):
        if full is True:
            rows += cs
            bounds += [_row_bound(c, nc) for c in cs]
            continue
        info = [_mono_info(cas, m) for m in mons]
        deg = max(_row_bound(c, nc)[0] for c in cs)
        wt = max(c.b[2] + w for c, (w, _) in zip(cs, info))
        oc = max([0] + [c.b[6] for c in cs])
        kap = cas.kaps[0][0]
        for k in I:
            ok = max([oc] + [k + off for w, off in info if w])
            order = max(order, ok)
            # a coefficient of order k is a polynomial of degree at most k in kappa
            bounds.append((deg + (k if full == "kappa" else 0), wt, ok))
            P = 0 * cas.one
            for c, g in zip(cs, G[r][k]):
                if g == 0:
                    continue
                if full == "kappa":
                    g = sum((kap**i * g[i] for i in range(g.degree() + 1) if g[i]), 0 * cas.one)
                P = P + c * g
            rows.append(P)
    return rows, bounds, order


def _unknowns(cas):
    """The number of unknowns of the system of a run."""
    return cas.nc + len(cas.aux) + 2 * len(cas.pivots) + len(cas.hidden) + 1


def _sparse(cas, rows):
    """The rows as sparse polynomials {((variable, exponent), ...): coefficient} without inverses of coordinates."""
    nc, out = cas.nc, []
    for c in rows:
        P = c.v if isinstance(c, _C) else c
        if P == 0:
            continue
        top = [max((m[nc + i] for m in P.monoms()), default=0) for i in range(nc)]
        if any(top):
            mono = cas.rawctx.from_dict({tuple(top) + (0,) * (len(cas.names) - nc): 1})
            P = cas.norm(_C(P * mono, _ZERO, _Tests())).v
        sp = {}
        for m, x in zip(P.monoms(), P.coeffs()):
            key = tuple((i, e) for i, e in enumerate(m) if e)
            sp[key] = int(x) if cas.p else Fraction(int(x.p), int(x.q))
        out.append(sp)
    return out


# ---- the runs of a unit ------------------------------------------------------------------------


def _attempt(u, cs, ncoord, at, p, meter, zero, reduce, data):
    """(run, error) of one run of a branch; on failure the run with the steps completed before it."""
    tests = _Tests()
    cas = _Run(u, cs, at, p, meter, zero, reduce, tests)
    cas.nsep = ncoord
    cas.extend = data
    first = data(None)
    if first is None:
        raise _RefusedError("a pole at the point")
    cas.setup(first)
    try:
        with _rational_modp(p):
            cas.run()
    except observer._CascadeError as e:
        return cas, e
    return cas, None


def _enumerate(u, cs, ncoord, at, p, meter, data, script=None, hint=()):
    """(runs, events) of the branches in order; `script` prescribes the mode of each run over Q, `hint` the mode
    attempted first."""
    todo, seen, out, events = [[]], set(), [], []
    while todo:
        zero = todo.pop(0)
        key = frozenset(str(z) for z in zero)
        events.append(key in seen)
        if key in seen:
            continue
        seen.add(key)
        if len(seen) > observer._BRANCHES:
            raise _RefusedError(f"more than {observer._BRANCHES} branches")
        i = len(out)
        if script is not None:
            if i >= len(script):
                raise _RefusedError("more runs over Q than modulo p")
            modes = [script[i]["reduce"]]
        else:
            first = hint[sum(r["ok"] for r in out)] if sum(r["ok"] for r in out) < len(hint) else False
            modes = [first, not first]
        failed = None
        for reduce in modes:
            cas, err = _attempt(u, cs, ncoord, at, p, meter, zero, reduce, data)
            if err is None:
                break
            failed = failed or cas
        ok = err is None
        if not ok:
            if not zero or (script is not None and script[i]["ok"]):
                raise _RefusedError(f"the cascade fails: {err.args[0]}")
            # the first run that failed: the rows of the run must have no point
            cas = failed
        with _rational_modp(p):
            rels, starts = _relations(cas, ok)
        out.append({"cas": cas, "ok": ok, "reduce": cas.reduce, "tests": cas.tests, "rels": rels, "starts": starts})
        if ok:
            todo += cas.branches
    return out, events


def _count(cas, rows, ncoord, p, scale=None):
    """The count of the rows of a run at the point, modulo p or over Q; None where msolve yields no finite count."""
    sp = [P for P in _sparse(cas, rows) if P]
    if any(list(P) == [()] for P in sp):
        return 0
    nc = cas.nc
    if p:
        return observer._count_sparse(sp, cas.names, nc, ncoord, p)
    used = sorted({v for P in sp for m in P for v, _ in m} | set(range(nc)))
    scale = None if scale is None else [Fraction(int(x.p), int(x.q)) for x in scale]
    keep, eqs = observer._system(sp, [], used, cas.names, nc, 0, scale)
    sep = [cas.names[i] for i in range(ncoord)]
    proj = sep if nc > ncoord else None
    with work.shared_work(most=work.cap("observer_work")), work.local_caps(msolve_work=3 * work.cap("msolve_work")):
        return observer._count(keep, eqs, sep, 0, proj)


def _truth_q(cas, theta):
    """The values over Q of the unknowns at theta*; 0 where a value is not defined."""
    nc, n = cas.nc, len(cas.names)
    vals = [flint.fmpq(theta[s]) for s in cas.cs] + [1 / flint.fmpq(theta[s]) for s in cas.cs]
    vals += [flint.fmpq(0)] * (n - 2 * nc)
    for _ in range(len(cas.aux) + 2):
        before = list(vals)
        for k, (_, c) in enumerate(cas.aux):
            j = 2 * nc + k
            if c is None:
                vals[j] = cas.defs[j].v(*vals)
            else:
                x = c.v(*vals)
                vals[j] = 1 / x if x else flint.fmpq(0)
        for j, pv in enumerate(cas.pivots):
            P, name = pv["row"].v, f"si_kap{j}"
            k = cas.names.index(name)
            a = (P.subs({name: 1}) - P.subs({name: 0}))(*vals)
            b = P.subs({name: 0})(*vals)
            if a:
                vals[k] = -b / a
                vals[k + 1] = 1 / vals[k] if vals[k] else flint.fmpq(0)
        if vals == before:
            break
    return vals


def _check_truth(cas, rows, vals):
    """Raise _RefusedError unless every row of the run without constants set to zero vanishes at theta*."""
    if cas.zero:
        return
    for c in rows:
        P = c.v if isinstance(c, _C) else c
        if P != 0 and P(*vals) != 0:
            raise _RefusedError(f"a row does not vanish at the point: {str(P)[:80]}")


# ---- the replay ------------------------------------------------------------------------------------


def replay(result, u, cs, ncoord, floor=None, log=None):
    """Repeat a count by the cascade of one unit (`result` of observer.cascade_count(u, cs, ncoord, ...)) over Q at an
    integer point, with the same steps as the runs modulo p. Returns a dict:

    - "record": the record of observerbound.cascade_bound() with the bits of the point, None where the replay
      does not apply;
    - "count_p", "count_q": the counts of the systems of the replay modulo p and over Q, summed over the runs;
    - "bound", "bits", "why", "seconds": the bound of cascade_bound(), the bits of the point, the reason where
      no bound is available.

    With `floor`, the computation over Q is omitted where the count modulo p of the systems differs from `floor`."""
    t0 = time.monotonic()
    out = {"record": None, "count_p": None, "count_q": None, "bound": None, "bits": None, "why": None}
    try:
        with work.shared_work(most=work.cap("observer_work")):
            _replay(result, u, cs, ncoord, floor, out, log)
    except (_RefusedError, observer._CascadeError, observer._CapError) as e:
        out["why"] = str(e.args[0]) if e.args else type(e).__name__
        out["record"] = None
    except (ArithmeticError, LookupError, TypeError, ValueError, AttributeError) as e:
        # a step the replay does not know: no bound, and the count stays checked
        out["why"] = f"the replay failed: {type(e).__name__}: {e}"
        out["record"] = None
    out["seconds"] = round(time.monotonic() - t0, 2)
    return out


def verify(result, u, cs, ncoord, floor, log=None):
    """{"bound", "bits", "why", "count_q", "replay_seconds"} of a count by the cascade of one unit equal to `floor`;
    "bound" is set where the count over Q equals `floor` and the bound of cascade_bound() is at most the verified
    aim."""
    from .discrete import _VERIFIED_AIM

    got = replay(result, u, cs, ncoord, floor, log)
    out = {"bound": None, "bits": got["bits"], "why": got["why"], "count_q": got["count_q"]}
    out["replay_seconds"] = got["seconds"]
    if out["why"] is None and got["count_q"] != floor:
        out["why"] = f"the count over Q at an integer point is {got['count_q']}, not {floor}"
    if out["why"] is None and got["bound"] is not None and got["bound"] <= _VERIFIED_AIM:
        out["bound"] = got["bound"]
    return out


def _replay(result, u, cs, ncoord, floor, out, log):
    from .tower import _long_integers

    if result is None or result.get("route") != "cascade" or result.get("count") is None:
        raise _RefusedError("no count by the cascade of one unit")
    syms = [spy.Symbol(str(c)) for c in cs]
    names = [str(c) for c in cs]
    if result.get("point", {}).get("names") not in (None, names):
        raise _RefusedError("the coordinates differ from those of the count")
    p = result.get("point", {}).get("prime", PRIMES[0])
    rng = session.current().rng("observer cascade", tuple(names))
    at = {s: rng.randint(2, p - 1) for s in syms}
    st, F, Gs, x0 = observer.unit_model(u)
    meter = work.Meter("observer replay", work.cap("observer_terms"), "terms")
    # the unit with the states known as data as outputs, as the cascade reads it
    probe = _Run(u, syms, at, p, meter, (), False, _Tests())

    def data_p(K):
        return observer.taylor(probe.st, probe.F, probe.G, probe.x0, at, 40 if K is None else K, p)

    recorded = result.get("branches") or []
    hint = [bool(b.get("reduce")) for b in recorded]
    runs, events = _enumerate(u, syms, ncoord, at, p, meter, data_p, hint=hint)
    done = [r for r in runs if r["ok"]]
    for r, b in zip(done, recorded):
        if b.get("steps") is not None and [tuple(s) for s in b["steps"]] != [tuple(s) for s in r["cas"].steps]:
            raise _RefusedError("the runs modulo p differ from the runs of the count")

    # the rows, the bounds and the orders of the closing rows, fixed modulo p
    systems, order, total_p, top = [], -1, 0, -1
    counts = [b.get("count") for b in recorded]
    for r in runs:
        cas = r["cas"]
        i = next((j for j, d in enumerate(done) if d is r), None)
        want = counts[i] if i is not None and i < len(counts) else None
        for extra in (0, 8, 16):
            r["decide"], G = _decide(cas, r["rels"], extra)
            rows, bounds, o = _assemble(cas, r["rels"], r["starts"], r["decide"], G)
            k = _count(cas, rows, ncoord, p)
            if log:
                log(f"replay modulo p: run with {len(cas.zero)} constants zero, {len(rows)} rows, count {k}")
            if not any(d == "kappa" for d, _ in r["decide"]) or (k is not None and (want is None or k <= want)):
                break
        order, top = max(order, o), max(top, cas.order[1])
        if k is None:
            raise _RefusedError("a system of the replay has no finite count modulo p")
        if not r["ok"] and k:
            raise _RefusedError("a run that fails has rows with points modulo p")
        r["count_p"] = k
        total_p += k
        systems.append({"rows": bounds, "unknowns": _unknowns(cas), "counted": None})
    out["count_p"] = total_p
    if floor is not None and total_p != floor:
        raise _RefusedError(f"the systems of the replay count {total_p} modulo p, not {floor}")
    delta, mu = observerbound.data_degree(st, F, Gs, x0, syms)
    record = {
        "data": {"delta": delta, "mu": mu, "order": max(order, 0)},
        "systems": systems,
        "drops": [w for r in runs for w in r["tests"].drops],
        "divides": [d for r in runs for d in r["tests"].divides],
    }
    # a run without points modulo p must have none over Q, and costs as a run without points
    for s, r in zip(systems, runs):
        s["counted"] = r["count_p"] > 0
    bits = observerbound.bits_needed(record)
    out["bits"] = bits
    if log:
        L = observerbound.lam(delta, mu, record["data"]["order"])
        logd = [
            round(sum(math.log2(max(1, h + w * observerbound.lam(delta, mu, o))) for h, w, o in s["rows"]), 1)
            for s in systems
        ]
        log(f"replay: delta {delta}, mu {mu}, order {record['data']['order']}, Lambda {L}, log2 D per run {logd}")
    if bits is None:
        raise _RefusedError("a degree of the rows is not known")
    if bits > work.cap("observer_q_bits"):
        raise _RefusedError(f"the point would need coordinates of {bits} bits")
    L = observerbound.lam(delta, mu, max(top, 0))
    spent = max(1, meter.spent)
    wmax = max([1] + [c.b[5] for r in runs for c in r["cas"].side])
    size = spent * wmax * bits * L
    if size > work.cap("observer_q_size"):
        raise _RefusedError(f"the numbers over Q would take about {size:.3g} bits, past the cap observer_q_size")
    if log:
        log(f"replay: {bits} bits, rows {[len(s['rows']) for s in systems]}, order {order}, est. {size:.3g} bits")

    rq = session.current().rng("observer replay", tuple(names))
    theta = {s: rq.randint(1, 2**bits) for s in syms}
    with _long_integers():
        _over_q(u, syms, ncoord, theta, runs, events, top, out, log)
    record["bits"] = bits
    got = observerbound.cascade_bound(record)
    out.update(record=record, bound=got["bound"], why=got["why"])
    if out["count_q"] != total_p and out["why"] is None:
        out["why"] = f"the count over Q is {out['count_q']}, modulo p {total_p}"


def _over_q(u, syms, ncoord, theta, runs, events, top, out, log):
    """The runs over Q at theta* with the steps of the runs modulo p, their rows and counts."""
    from . import discrete

    probe = runs[0]["cas"]
    cache = {}

    def data_q(K):
        K = max(top + 2, 1) if K is None else K
        if K not in cache:
            cache[K] = taylor_q(probe.st, probe.F, probe.G, probe.x0, theta, K)
        return cache[K]

    meter = work.Meter("observer replay over Q", work.cap("observer_terms"), "terms")
    qruns, qevents = _enumerate(u, syms, ncoord, theta, 0, meter, data_q, runs)
    if len(qruns) != len(runs) or qevents != events:
        raise _RefusedError("the runs over Q differ in number from those modulo p")
    total = 0
    for r, q in zip(runs, qruns):
        if q["tests"].log != r["tests"].log:
            n = next((i for i, (a, b) in enumerate(zip(q["tests"].log, r["tests"].log)) if a != b), None)
            raise _RefusedError(f"a test over Q answers otherwise than modulo p (test {n})")
        cas = q["cas"]
        G = []
        for (mons, _), (full, I) in zip(q["rels"], r["decide"]):
            if full == "kappa":
                off = max([o for _, o in (_mono_info(cas, m) for m in mons)] + [0])
                cas.data = data_q(max(I) + off + 1)
                memo = {}
                cols = [_kseries(cas, m, max(I), memo) for m in mons]
                G.append({k: [col[k] for col in cols] for k in I})
                continue
            if full:
                _full_rank(cas, mons, I, theta)
                G.append({})
                continue
            K = max(I) if I else 0
            off = max([o for _, o in (_mono_info(cas, m) for m in mons)] + [0])
            cas.data = data_q(K + off + 1)
            memo = {}
            cols = [_series_q(cas, m, K, memo) for m in mons]
            G.append({k: [col[k] for col in cols] for k in I})
        rows, _, _ = _assemble(cas, q["rels"], q["starts"], r["decide"], G)
        vals = _truth_q(cas, theta)
        _check_truth(cas, rows, vals)
        k = _count(cas, rows, ncoord, 0, vals)
        if log:
            log(f"replay over Q: run with {len(cas.zero)} constants zero, count {k}")
        if k is None:
            capped = " below the cap msolve_primes" if discrete.lift_capped() else ""
            raise _RefusedError("a system of the replay has no finite count over Q" + capped)
        if not r["count_p"] and k:
            raise _RefusedError("a system without points modulo p has points over Q")
        total += k
    out["count_q"] = total


def _full_rank(cas, mons, I, theta):
    """Raise _RefusedError unless G at theta* has full column rank on the orders I, computed modulo a prime."""
    syms = list(cas.cs)
    for q in PRIMES[1:6]:
        at = {s: theta[s] % q for s in syms}
        data = observer.taylor(cas.st, cas.F, cas.G, cas.x0, at, max(I) + 2, q)
        if data is None:
            continue
        sd = _SeriesData(cas, data, lambda K, at=at, q=q: observer.taylor(cas.st, cas.F, cas.G, cas.x0, at, K, q), q)
        try:
            Gq = observer._gmat(sd, mons, [0] * observer._PIVOTS, max(I))
        except _RefusedError:
            continue
        A = flint.nmod_mat([[int(Gq[k, j]) for j in range(len(mons))] for k in I], q)
        if A.rank() == len(mons):
            return
    raise _RefusedError("a relation of full rank modulo p is not of full rank at the point")
