"""Symbolic routines of the reduction: replay of module reductions, Darboux cofactors, verification of invariants."""

import flint
import sympy as spy

from ..errors import SYMPY_FAILS, LimitError, sympy_fail
from .factor import cancel, size
from .parse import _as_list, _make_local_parse

# term products of the exact replay of one module reduction
MODULE_WORK = 2 * 10**7
# term products of the elimination of the square roots from one expression
ROOT_WORK = 10**6
ROOT_SIZE = 20000
# term products of one determinant with rational entries
DET_WORK = 10**7
# the size past which spy.simplify() is not asked whether an expression vanishes
SIMPLIFY_NODES = 400


def _parse_generators(gens, extra_lines):
    """The parsed xi dicts of a list of generator dicts and the parser of the shared symbol table."""
    gens = _as_list(gens)
    all_lines = (
        list(extra_lines) + [str(v) for g in gens for v in g.values()] + [str(kk) for g in gens for kk in g.keys()]
    )
    _, parse = _make_local_parse(all_lines)
    xis = [{str(kk): parse(str(v)) for kk, v in g.items()} for g in gens]
    return xis, parse


class _NotRationalError(Exception):
    """An expression outside the scope of the polynomial arithmetic."""


class Products:
    """The term products of a computation with flint polynomials, bounded before each product."""

    def __init__(self, cap, what):
        self.left, self.cap, self.what = cap, cap, what

    def spend(self, n):
        self.left -= n
        if self.left < 0:
            raise LimitError(f"{self.what} past the cap of {self.cap} term products")


def expression(P, syms):
    """The flint polynomial `P` as a SymPy expression in the symbols `syms` of the context."""
    terms = []
    for m, c in P.to_dict().items():
        t = spy.Rational(int(c.p), int(c.q))
        for s, k in zip(syms, m):
            if k:
                t = t * s**k
        terms.append(t)
    return spy.Add(*terms)


def primitive(P):
    """The irreducible factor `P` of flint, primitive over Z, with a positive leading coefficient."""
    return -P if P.leading_coefficient() < 0 else P


class _Frac:
    """Rational functions as numerator and denominator over a flint context of the symbol names."""

    def __init__(self, names):
        self.R = flint.fmpq_mpoly_ctx.get(tuple(names), "degrevlex")
        self.idx = {n: i for i, n in enumerate(names)}
        self.one, self.zero = self.R.constant(1), self.R.constant(0)
        self.gens = self.R.gens()

    def add(self, a, b):
        g = a[1].gcd(b[1])
        return a[0] * (b[1] / g) + b[0] * (a[1] / g), a[1] / g * b[1]

    def of(self, e):
        """`e` as (num, den); _NotRationalError for anything but sums, products and integer powers of symbols."""
        if e.is_Symbol:
            return self.gens[self.idx[e.name]], self.one
        if e.is_Rational:
            return self.R.constant(flint.fmpq(int(e.p), int(e.q))), self.one
        if e.is_Add:
            acc = (self.zero, self.one)
            for a in e.args:
                acc = self.add(acc, self.of(a))
            return acc
        if e.is_Mul:
            n, d = self.one, self.one
            for a in e.args:
                an, ad = self.of(a)
                n, d = n * an, d * ad
            return n, d
        if e.is_Pow and e.exp.is_Integer:
            bn, bd = self.of(e.base)
            k = int(e.exp)
            if k < 0:
                bn, bd, k = bd, bn, -k
            if bd.is_zero():
                raise _NotRationalError
            return bn**k, bd**k
        raise _NotRationalError

    def lie(self, f, xi):
        """X(f) for f = (num, den) and the components `xi` as (num, den) per symbol name."""
        n, d = f
        acc = (self.zero, self.one)
        for v, (a, b) in xi.items():
            i = self.idx[v]
            nv, dv = n.derivative(i), d.derivative(i)
            if nv.is_zero() and dv.is_zero():
                continue
            acc = self.add(acc, (a * (nv * d - n * dv), b * d * d))
        return acc

    def log_lie(self, e, xi, c=1):
        """c X(log(e)) = c X(e)/e for a product of rational functions, rational powers of them and exponentials."""
        acc = (self.zero, self.one)
        for a in spy.Mul.make_args(e):
            if a.is_Pow and not a.exp.is_Integer:
                if not a.exp.is_Rational:
                    raise _NotRationalError
                b = self.of(a.base)
                ln = self.lie(b, xi)
                term = (ln[0] * b[1] * self.R.constant(flint.fmpq(int(a.exp.p), int(a.exp.q))), ln[1] * b[0])
            elif isinstance(a, spy.exp):
                term = self.lie(self.of(a.args[0]), xi)
            else:
                b = self.of(a)
                ln = self.lie(b, xi)
                term = (ln[0] * b[1], ln[1] * b[0])
            if term[1].is_zero():
                raise _NotRationalError
            acc = self.add(acc, term)
        c = spy.Rational(c)
        return acc[0] * self.R.constant(flint.fmpq(int(c.p), int(c.q))), acc[1]


def _replay_flint(E, cols, schedule):
    """module_reduce_replay() computed in reduced fractions of flint polynomials; None for a non-rational entry,
    LimitError past MODULE_WORK term products."""
    names = sorted({t.name for r in E for e in r.values() for t in e.free_symbols} | {"_"})
    F = _Frac(names)
    try:
        M = [{c: F.of(r[c]) for c in cols} for r in E]
    except _NotRationalError:
        return None
    k, meter = len(M), Products(MODULE_WORK, "module reduction")

    def red(a):
        meter.spend(len(a[0]) * len(a[1]))
        g = a[0].gcd(a[1])
        n, d = a[0] / g, a[1] / g
        lc = d.leading_coefficient()
        return n / lc, d / lc

    def sub(a, m, b):
        # a - m * b, reduced
        num, den = len(m[0]) * len(b[0]), len(m[1]) * len(b[1])
        meter.spend(num + den)
        c = (-(m[0] * b[0]), m[1] * b[1])
        meter.spend(len(a[0]) * len(c[1]) + len(c[0]) * len(a[1]) + len(a[1]) * len(c[1]))
        return red(F.add(a, c))

    zero = (F.zero, F.one)
    C = [[(F.one, F.one) if i == j else zero for j in range(k)] for i in range(k)]
    for st in _as_list(schedule):
        r = int(st[0]) - 1
        cc = cols[int(st[1]) - 1]
        piv = M[r][cc]
        if piv[0].is_zero():
            continue
        for j in range(k):
            if j == r or M[j][cc][0].is_zero():
                continue
            meter.spend(len(M[j][cc][0]) * len(piv[1]) + len(M[j][cc][1]) * len(piv[0]))
            m = red((M[j][cc][0] * piv[1], M[j][cc][1] * piv[0]))
            for c2 in cols:
                M[j][c2] = sub(M[j][c2], m, M[r][c2])
            for l in range(k):
                C[j][l] = sub(C[j][l], m, C[r][l])

    def text(a):
        if a[1].is_one():
            return str(a[0])
        return f"({a[0]})/({a[1]})"

    return {
        "rows": [{c: text(M[j][c]) for c in cols if not M[j][c][0].is_zero()} for j in range(k)],
        "combo": [[text(x) for x in row] for row in C],
    }


def module_reduce_replay(rows, cols, schedule):
    """Exact replay of a module-reduction pivot schedule: the reduced 'rows' and their 'combo'."""
    cols = [str(c) for c in _as_list(cols)]
    rows = _as_list(rows)
    k = len(rows)
    all_lines = [str(v) for r in rows for v in r.values()] + cols
    _, parse = _make_local_parse(all_lines)
    E = [{c: (parse(str(r[c])) if c in r and str(r[c]) != "0" else spy.Integer(0)) for c in cols} for r in rows]
    fast = _replay_flint(E, cols, schedule)
    if fast is not None:
        return fast
    C = [[spy.Integer(1 if i == j else 0) for j in range(k)] for i in range(k)]
    for st in _as_list(schedule):
        r = int(st[0]) - 1
        cc = cols[int(st[1]) - 1]
        piv = E[r][cc]
        if piv == 0:
            continue
        for j in range(k):
            if j == r or E[j][cc] == 0:
                continue
            m = spy.cancel(E[j][cc] / piv)
            for c2 in cols:
                E[j][c2] = spy.cancel(E[j][c2] - m * E[r][c2])
            for l in range(k):
                C[j][l] = spy.cancel(C[j][l] - m * C[r][l])
    return {
        "rows": [{c: str(E[j][c]) for c in cols if E[j][c] != 0} for j in range(k)],
        "combo": [[str(x) for x in row] for row in C],
    }


def darboux_cofactors(candidates, generators):
    """{'Ps', 'lams'}: candidates P with X(P)/P polynomial for every generator, proportional candidates omitted."""
    cands = [str(c) for c in _as_list(candidates)]
    xis, parse = _parse_generators(generators, cands)
    Ps, lams, kept = [], [], []
    for cs in cands:
        try:
            P = parse(cs)
        except SYMPY_FAILS as exc:
            sympy_fail(exc)
            continue
        if getattr(P, "is_number", False):
            continue
        lam = []
        ok = True
        for xi in xis:
            XP = spy.Integer(0)
            for v, comp in xi.items():
                XP = XP + comp * spy.diff(P, spy.Symbol(v))
            q = cancel(spy.expand(XP) / P)
            if str(spy.fraction(q)[1]) != "1":
                ok = False
                break
            lam.append(str(q))
        if not ok:
            continue
        if any(getattr(cancel(P / Q), "is_number", False) for Q in kept):
            continue
        kept.append(P)
        Ps.append(str(P))
        lams.append(lam)
    return {"Ps": Ps, "lams": lams}


def _verify_rational(I, xis):
    """Whether X(I) = 0 for every generator, decided exactly by polynomial arithmetic; None outside the scope."""
    names = sorted(
        {t.name for t in I.free_symbols}
        | {v for xi in xis for v in xi}
        | {t.name for xi in xis for c in xi.values() for t in c.free_symbols}
    )
    F = _Frac(names)
    try:
        X = [{v: F.of(c) for v, c in xi.items()} for xi in xis]
    except _NotRationalError:
        return None
    try:
        f = F.of(I)
        return all(F.lie(f, xi)[0].is_zero() for xi in X)
    except _NotRationalError:
        pass
    try:
        if I.is_Mul or I.is_Pow or isinstance(I, spy.exp):
            return all(F.log_lie(I, xi)[0].is_zero() for xi in X)
        if not I.is_Add:
            return None
        for xi in X:
            acc = (F.zero, F.one)
            for a in I.args:
                c, rest = a.as_coeff_Mul()
                if isinstance(rest, spy.log) and c.is_Rational:
                    acc = F.add(acc, F.log_lie(rest.args[0], xi, c))
                else:
                    acc = F.add(acc, F.lie(F.of(a), xi))
            if not acc[0].is_zero():
                return False
        return True
    except _NotRationalError:
        return None


def determinant(M, meter):
    """The determinant of a square matrix of flint polynomials by fraction-free elimination."""
    M, n, sign = [list(r) for r in M], len(M), 1
    R = M[0][0].context()
    prev = R.constant(1)
    for k in range(n - 1):
        piv = min((r for r in range(k, n) if not M[r][k].is_zero()), key=lambda r: len(M[r][k]), default=None)
        if piv is None:
            return R.constant(0)
        if piv != k:
            M[k], M[piv], sign = M[piv], M[k], -sign
        for r in range(k + 1, n):
            for j in range(k + 1, n):
                meter.spend(len(M[k][k]) * len(M[r][j]) + len(M[r][k]) * len(M[k][j]))
                M[r][j] = (M[k][k] * M[r][j] - M[r][k] * M[k][j]) / prev
        prev = M[k][k]
    return M[-1][-1] if sign == 1 else -M[-1][-1]


def rational_det(M, meter=None):
    """spy.cancel(M.det()) of a square matrix, by flint for rational entries; LimitError past the products of `meter`,
    DET_WORK by default."""
    F = _Frac(sorted({s.name for s in M.free_symbols}) or ["_"])
    meter = meter or Products(DET_WORK, "determinant")
    try:
        rows = [[F.of(e) for e in M.row(r)] for r in range(M.rows)]
    except _NotRationalError:
        if size(sum(M, spy.Integer(0)), cap=SIMPLIFY_NODES) > SIMPLIFY_NODES:
            raise LimitError(f"a determinant above {SIMPLIFY_NODES} nodes") from None
        return spy.cancel(M.det(method="berkowitz"))
    clear, D = [], F.one
    for row in rows:
        L = F.one
        for _, d in row:
            L = L * (d / L.gcd(d))
        meter.spend(len(D) * len(L))
        D = D * L
        clear.append([n * (L / d) for n, d in row])
    syms = [spy.Symbol(n) for n in F.idx]
    return cancel(expression(determinant(clear, meter), syms) / expression(D, syms))


def root_fraction(e):
    """(num, den, syms, back): `e` as a quotient of flint polynomials in the symbols `syms`, where one symbol stands for
    each square root, of degree at most 1 in num and absent from den; `back` maps these symbols to the roots.

    None for an expression that is not rational in symbols and square roots of rational functions, or whose denominator
    is zero modulo the squares; LimitError past ROOT_WORK term products or above ROOT_SIZE nodes."""
    if size(e, cap=ROOT_SIZE) > ROOT_SIZE:
        raise LimitError(f"an expression with square roots above {ROOT_SIZE} nodes")
    pows = [a for a in e.atoms(spy.Pow) if a.exp.is_Rational and a.exp.q == 2]
    bases = sorted({a.base for a in pows}, key=str)
    roots = {b: spy.Symbol(f"si_s{k}") for k, b in enumerate(bases)}
    e = e.xreplace({a: roots[a.base] ** a.exp.p for a in pows})
    names = sorted({s.name for x in [e, *bases] for s in x.free_symbols} | {s.name for s in roots.values()} | {"_"})
    F, meter = _Frac(names), Products(ROOT_WORK, "square roots")
    try:
        n, d = F.of(e)
        squares = [(F.idx[roots[b].name], F.of(b)) for b in bases]
    except _NotRationalError:
        return None

    def split(P, i, sq):
        # (a, b, m) with P = (a + b s) / m modulo s^2 = sq
        by = {}
        for mono, c in P.to_dict().items():
            by.setdefault(mono[i], {})[mono[:i] + (0,) + mono[i + 1 :]] = c
        top, out = max(by, default=0) // 2, [F.zero, F.zero]
        for k, t in by.items():
            c = F.R.from_dict(t)
            for f in [sq[0]] * (k // 2) + [sq[1]] * (top - k // 2):
                meter.spend(len(c) * len(f))
                c = c * f
            out[k % 2] += c
        return out[0], out[1], sq[1] ** top

    for i, sq in squares:
        s = F.gens[i]
        a, b, m = split(n, i, sq)
        u, v, w = split(d, i, sq)
        if v.is_zero():
            meter.spend((len(a) + len(b)) * len(w) + len(u) * len(m))
            n, d = (a + b * s) * w, u * m
            continue
        # (a + b s) / (u + v s) = (a + b s) (u - v s) / (u^2 - v^2 s^2)
        meter.spend((len(a) + len(b)) * (len(u) + len(v)) * len(w) * len(sq[1]) * 2)
        meter.spend((len(u) ** 2 * len(sq[1]) + len(v) ** 2 * len(sq[0])) * len(m))
        n = ((a * u * sq[1] - b * v * sq[0]) + (b * u - a * v) * sq[1] * s) * w
        d = (u * u * sq[1] - v * v * sq[0]) * m
        if d.is_zero():
            return None
    return n, d, [spy.Symbol(x) for x in names], {r: spy.sqrt(b) for b, r in roots.items()}


def _lie_vanishes(I, xi):
    """Whether X(I) = 0 for the components `xi` by name: True and False are proven, None is undecided.

    For a product the logarithm of `I` is differentiated; every derivative that is rational in symbols and square roots
    is decided modulo the squares."""
    terms = [a.args[0] if isinstance(a, spy.exp) else None for a in spy.Mul.make_args(I)]
    if any(t is not None for t in terms):
        I = sum(
            (spy.log(a) if t is None else t for a, t in zip(spy.Mul.make_args(I), terms) if a.free_symbols),
            spy.Integer(0),
        )
    XI = sum((c * spy.diff(I, spy.Symbol(v)) for v, c in xi.items()), spy.Integer(0))
    got = root_fraction(XI)
    if got is None:
        return None
    if got[0].is_zero():
        return True
    return None if got[3] else False


def verify_invariants(invariants, generators):
    """Per invariant, whether the Lie derivative of the invariant along every generator is proven zero: exactly, or by
    simplify() for a small expression with other functions; False also where neither decides."""
    invs = [str(i) for i in _as_list(invariants)]
    xis, parse = _parse_generators(generators, invs)
    out = []

    def _real(e):
        return e.subs({t: spy.Symbol(t.name, real=True) for t in e.free_symbols})

    def zero(I, xi):
        try:
            got = _lie_vanishes(I, xi)
        except LimitError:
            got = None
        if got is not None:
            return got
        # real symbols: the coordinates are real, and Abs forms only cancel under that assumption
        I = _real(I)
        XI = sum((_real(c) * spy.diff(I, spy.Symbol(v, real=True)) for v, c in xi.items()), spy.Integer(0))
        if size(XI, cap=SIMPLIFY_NODES) > SIMPLIFY_NODES:
            return False
        XI = spy.cancel(spy.together(XI))
        return XI == 0 or spy.simplify(XI) == 0

    for s in invs:
        try:
            I = parse(s)
            fast = _verify_rational(I, xis)
            out.append(fast if fast is not None else all(zero(I, xi) for xi in xis))
        except SYMPY_FAILS as exc:
            sympy_fail(exc)
            out.append(False)
    return out
