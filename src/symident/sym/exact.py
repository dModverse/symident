"""Exact certificates of a field Y: every identity that makes Y a symmetry cancels to zero over Q."""

import collections
import functools
import math
import random

import flint
import sympy as spy
from sympy.core.exprtools import factor_terms
from sympy.polys.domains import QQ
from sympy.polys.matrices import DomainMatrix
from sympy.polys.polyutils import _sort_gens
from sympy.polys.rings import ring as _ring

from .. import session
from ..errors import SYMPY_FAILS, LimitError, sympy_fail
from .parse import CLEAR_TERMS, EXPAND_TERMS, _is_rational_expr, model_sympify, nodes, term_count

# operations of one identity beyond which it is left undecided rather than canceled
SIZE_CAP = 20000
# terms of a polynomial, and products of terms in one multiplication, beyond which an expansion stops
TERM_CAP = 5000
MUL_CAP = 1000000
# the same for bounded_cancel() and bounded_lcm(), whose results are published or used further, and the products of
# one call in total
CANCEL_TERMS = 20000
CANCEL_PRODUCTS = 2 * 10**7
# operations of a system with radicals of the unknowns beyond which it is not solved: sympy's solve has no bound there
RADICAL_SOLVE_CAP = 100
# the prime of the evaluation that shows an identity nonzero
_P = 2**61 - 1


@functools.lru_cache(maxsize=4096)
def _expr(text):
    return model_sympify(text)


def _polynomial_node(e):
    return e.is_Add or e.is_Mul or (e.is_Pow and e.exp.is_Integer and e.exp >= 0)


def _mod_p(e, vals, memo):
    """`e` modulo _P at the point `vals`; None at a pole modulo _P or if `e` is not rational."""
    if e in memo:
        return memo[e]
    out = None
    if e.is_Rational:
        out = int(e.p) % _P * pow(int(e.q), -1, _P) % _P if int(e.q) % _P else None
    elif e.is_Symbol:
        out = vals[e]
    elif e.is_Add or e.is_Mul:
        args = [_mod_p(a, vals, memo) for a in e.args]
        if None not in args:
            out = 0 if e.is_Add else 1
            for a in args:
                out = (out + a) % _P if e.is_Add else out * a % _P
    elif e.is_Pow and e.exp.is_Integer:
        b = _mod_p(e.base, vals, memo)
        out = None if b is None or (b == 0 and e.exp < 0) else pow(b, int(e.exp), _P)
    memo[e] = out
    return out


def _mod_p_at(e, at=()):
    """The value of `e` modulo _P at a random point with the values `at`, None as for _mod_p()."""
    rng = random.Random(1)
    vals = {s: rng.randrange(2, _P) for s in sorted(e.free_symbols, key=str)}
    return _mod_p(e, vals | dict(at), {})


def nonzero_mod_p(e):
    """Whether `e` is nonzero modulo _P at a random point, which proves that `e` is nonzero over Q."""
    return bool(_mod_p_at(e))


class _TooLargeError(LimitError):
    pass


def too_large(e, cap=SIZE_CAP):
    """Whether `e` has more than `cap` operations, decided by the number of nodes n where possible: an expression has
    at most 2 n and at least n/8 operations, and count_ops() evaluates assumptions."""
    n = nodes(e, 8 * cap)
    return 2 * n > cap and (n > 8 * cap or spy.count_ops(e) > cap)


class _Size:
    """The caps of one expansion: `terms` of a polynomial, `mul` products of one multiplication, `total` of all."""

    def __init__(self, terms=TERM_CAP, mul=MUL_CAP, total=100 * MUL_CAP):
        self.terms, self.mul, self.left = terms, mul, total

    def product(self, a, b):
        n = len(a) * len(b)
        self.left -= n
        if n > self.mul or self.left < 0:
            raise _TooLargeError
        return a * b


def _generators(e, opaque):
    """The symbols of the polynomial skeleton of `e`; other subexpressions are recorded in `opaque` as generators."""
    if e.is_Symbol:
        return {e}
    if e.is_Rational:
        return set()
    if _polynomial_node(e):
        return set().union(*(_generators(a, opaque) for a in e.args))
    return {opaque.setdefault(e, spy.Dummy())}


def _expanded(e, gen, opaque, memo, size):
    """`e` in the polynomial ring of `gen`; raises _TooLargeError if a cap of `size` is exceeded."""
    if e in memo:
        return memo[e]
    R = next(iter(gen.values())).ring
    if e.is_Rational:
        out = R(QQ(int(e.p), int(e.q)))
    elif e.is_Symbol:
        out = gen[e]
    elif e.is_Add:
        out = R.zero
        for a in e.args:
            out += _expanded(a, gen, opaque, memo, size)
            if len(out) > size.terms:
                raise _TooLargeError
    elif e.is_Mul:
        out = R.one
        for a in e.args:
            out = size.product(out, _expanded(a, gen, opaque, memo, size))
    elif _polynomial_node(e):
        b, out = _expanded(e.base, gen, opaque, memo, size), R.one
        if len(b) <= 1:
            out = b ** int(e.exp)
        else:
            for _ in range(int(e.exp)):
                out = size.product(out, b)
                if len(out) > size.terms:
                    raise _TooLargeError
    else:
        out = gen[opaque[e]]
    if len(out) > size.terms:
        raise _TooLargeError
    memo[e] = out
    return out


def _fraction(e):
    """(numerator, denominator, opaque) of `e` as polynomials over Q; None if a cap is exceeded."""
    num, den = spy.fraction(spy.together(e))
    opaque = {}
    syms = sorted(_generators(num, opaque) | _generators(den, opaque), key=str)
    if not syms:
        return None
    gen = dict(zip(syms, _ring(syms, QQ)[1:]))
    memo, size = {}, _Size()
    try:
        return _expanded(num, gen, opaque, memo, size), _expanded(den, gen, opaque, memo, size), opaque
    except _TooLargeError:
        return None


def capped_cancel(e):
    """`e` as one canceled fraction over Q, or None if SIZE_CAP, TERM_CAP or MUL_CAP is exceeded."""
    if too_large(e):
        return None
    if not e.free_symbols:
        return spy.cancel(e)
    try:
        parts = _fraction(e)
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return None
    if parts is None:
        return None
    num, den, opaque = parts
    num, den = _cancel_ring(num, den)
    back = {g: x for x, g in opaque.items()}
    return (num.as_expr() / den.as_expr()).xreplace(back)


def _flint_pair(f, g):
    """`f` and `g` of one ring over Q as integer polynomials of FLINT with the denominators cleared: (F, cf, G, cg)."""
    ctx = flint.fmpz_mpoly_ctx.get([f"v{i}" for i in range(f.ring.ngens)], "lex")
    out = []
    for h in (f, g):
        c, h = h.clear_denoms()
        out += [ctx.from_dict({m: int(x) for m, x in h.terms()}), int(c)]
    return out


def _from_flint(F, ring, scale=1):
    return ring.from_dict({tuple(int(i) for i in m): QQ(int(c) * scale) for m, c in F.to_dict().items()})


def _cancel_ring(f, g):
    """f.cancel(g) of SymPy for polynomials over Q, with the greatest common divisor of FLINT: the heuristic one of
    SymPy evaluates at integers whose length grows with the product of the degrees of the variables."""
    ring = f.ring
    if not f:
        return f, ring.one
    F, cf, G, cg = _flint_pair(f, g)
    h = F.gcd(G)
    c = math.gcd(cf, cg)
    p, q = _from_flint(F // h, ring, cg // c), _from_flint(G // h, ring, cf // c)
    return (-p, -q) if q.LC < 0 else (p, q)


def _polynomials(exprs):
    """The polynomial expressions `exprs` over Q in one ring with the order of the variables of SymPy; None if a cap
    of bounded_cancel() is exceeded."""
    syms = _sort_gens(set().union(*(e.free_symbols for e in exprs))) or [spy.Dummy()]
    gen = dict(zip(syms, _ring(syms, QQ)[1:]))
    memo, size = {}, _Size(CANCEL_TERMS, CANCEL_PRODUCTS, CANCEL_PRODUCTS)
    try:
        return [_expanded(e, gen, {}, memo, size) for e in exprs]
    except _TooLargeError:
        return None


def bounded_cancel(e):
    """sympy.cancel(e), or None where `e` exceeds the caps of the expansion."""
    e = spy.sympify(e)
    if not e.free_symbols:
        return spy.cancel(e)
    if nodes(e, 8 * SIZE_CAP) > 8 * SIZE_CAP:
        return None
    if not over_q(e):
        # SymPy relates the generators of roots, powers and functions
        return spy.cancel(e) if small(e) else None
    num, den = factor_terms(spy.signsimp(e), radical=True).as_numer_denom()
    got = _polynomials([num, den])
    if got is None:
        return None
    if not got[1]:
        return spy.nan if not got[0] else spy.zoo
    p, q = _cancel_ring(*got)
    return p.as_expr() / q.as_expr()


class Canceler:
    """bounded_cancel() with one cap on the nodes of all expressions passed; raises a LimitError past a cap."""

    def __init__(self, cap=5 * 10**6):
        self.cap = self.left = cap

    def __call__(self, e):
        self.left -= nodes(e, max(1, self.left))
        out = bounded_cancel(e) if self.left > 0 else None
        if out is None:
            raise _TooLargeError(f"an elimination over Q(theta) exceeds the caps of {self.cap:,} nodes or of a cancel")
        return out


# products of terms in the numerators and denominators of one elimination by FLINT
QUOTIENT_PRODUCTS = 2 * 10**8
# terms of a numerator and denominator together up to which the greatest common divisor is computed
QUOTIENT_TERMS = 2 * 10**5


class _Quotients:
    """Arithmetic of the rational functions `exprs` over Q as reduced pairs of FLINT polynomials, with a cap on the
    products of terms charged before each product; raises a LimitError past a cap."""

    def __init__(self, exprs):
        self.left = QUOTIENT_PRODUCTS
        fr = {e: spy.fraction(spy.together(e)) for e in dict.fromkeys(exprs)}
        polys = _polynomials([x for nd in fr.values() for x in nd])
        if polys is None:
            raise _TooLargeError(f"an entry of a linear system exceeds {CANCEL_TERMS:,} terms")
        self.ring = polys[0].ring
        self.of = {}
        for e, n, d in zip(fr, polys[::2], polys[1::2]):
            N, cn, D, cd = _flint_pair(n, d)
            self.of[e] = self.reduced(N * cd, D * cn)
        self.zero = (N - N, D // D)

    def times(self, a, b):
        self.left -= len(a) * len(b)
        if self.left < 0:
            raise _TooLargeError(f"an elimination over Q(theta) exceeds {QUOTIENT_PRODUCTS:,} products of terms")
        return a * b

    def reduced(self, n, d):
        if not len(n):
            return n, d // d
        if len(n) + len(d) > QUOTIENT_TERMS:
            raise _TooLargeError(f"a quotient of an elimination over Q(theta) exceeds {QUOTIENT_TERMS:,} terms")
        h = n.gcd(d)
        return n // h, d // h

    def minus(self, a, f, w):
        """a - f w."""
        n, d = self.reduced(self.times(f[0], w[0]), self.times(f[1], w[1]))
        return self.reduced(self.times(a[0], d) - self.times(n, a[1]), self.times(a[1], d))

    def over(self, a, b):
        return self.reduced(self.times(a[0], b[1]), self.times(a[1], b[0]))

    def expr(self, a):
        n, d = (_from_flint(x, self.ring) for x in a)
        return ((-n).as_expr() / (-d).as_expr()) if d.LC < 0 else n.as_expr() / d.as_expr()


def solve_square(A, b):
    """The canceled solution of A c = b for an invertible matrix `A` of rational functions, by Gaussian elimination
    over Q with FLINT; raises a LimitError past the caps of _Quotients, and for roots or functions in large entries."""
    n = A.rows
    if not A.free_symbols | b.free_symbols:
        return list(A.LUsolve(b))
    if not all(map(over_q, [*A, *b])):
        if not all(map(small, [*A, *b])):
            raise _TooLargeError(f"an entry with roots or functions exceeds {EXPAND_TERMS} terms")
        dA = DomainMatrix.from_Matrix(A.row_join(b)).to_field()
        sol = dA.extract(list(range(n)), list(range(n))).lu_solve(dA.extract(list(range(n)), [n])).to_Matrix()
        return [spy.cancel(x) for x in sol]
    Q = _Quotients([*A, *b])
    # sparse rows {column: entry}, the right-hand side in column n; the pivot with the least fill first
    rows = [{j: Q.of[e] for j, e in enumerate([*A.row(i), b[i]]) if len(Q.of[e][0])} for i in range(n)]
    order = []
    while rows:
        count = collections.Counter(j for r in rows for j in r)
        i, j = min(
            ((i, j) for i, r in enumerate(rows) for j in r if j < n),
            key=lambda ij: ((len(rows[ij[0]]) - 1) * (count[ij[1]] - 1), sum(map(len, rows[ij[0]][ij[1]])), ij),
        )
        own = rows.pop(i)
        piv = own.pop(j)
        order.append((j, piv, own))
        for r in rows:
            if j in r:
                f = Q.over(r.pop(j), piv)
                for k, w in own.items():
                    v = Q.minus(r.get(k, Q.zero), f, w)
                    if len(v[0]):
                        r[k] = v
                    else:
                        r.pop(k, None)
    out = [None] * n
    for j, piv, own in reversed(order):
        acc = own.pop(n, Q.zero)
        for k, w in own.items():
            if len(out[k][0]):
                acc = Q.minus(acc, w, out[k])
        out[j] = Q.over(acc, piv)
    return [Q.expr(x) for x in out]


def solve_regular(A, b):
    """The solution of A c = b for an invertible matrix `A`: canceled by solve_square(), past the caps by an elimination
    without simplification whose pivots have a nonzero value modulo a prime."""
    try:
        return solve_square(A, b)
    except LimitError:
        pass
    n, memo = A.rows, {}
    vals = {s: random.Random(str(s)).randrange(2, _P) for s in A.free_symbols | b.free_symbols}
    M = [[*A.row(i), b[i]] for i in range(n)]
    V = [[_mod_p(e, vals, memo) for e in r] for r in M]
    if any(v is None for r in V for v in r):
        raise _TooLargeError("a linear system with roots or functions exceeds the caps of an elimination")
    for j in range(n):
        i = next((i for i in range(j, n) if V[i][j]), None)
        if i is None:
            raise _TooLargeError("a linear system is singular at a random point")
        M[i], M[j], V[i], V[j] = M[j], M[i], V[j], V[i]
        inv = pow(V[j][j], -1, _P)
        for i in (i for i in range(j + 1, n) if M[i][j] != 0):
            f, v = M[i][j] / M[j][j], V[i][j] * inv % _P
            for k in (k for k in range(j + 1, n + 1) if M[j][k] != 0):
                M[i][k], V[i][k] = M[i][k] - f * M[j][k], (V[i][k] - v * V[j][k]) % _P
                if not V[i][k] and _zero(M[i][k]) is True:
                    M[i][k] = spy.Integer(0)
    out = [None] * n
    for i in reversed(range(n)):
        out[i] = (M[i][n] - sum((M[i][k] * out[k] for k in range(i + 1, n)), spy.Integer(0))) / M[i][i]
    return out


def bounded_lcm(a, b):
    """sympy.lcm(a, b) of two polynomials over Q in symbols; raises a LimitError where a cap is exceeded."""
    a, b = spy.sympify(a), spy.sympify(b)
    if not (over_q(a) and over_q(b) and a.is_polynomial() and b.is_polynomial()):
        if not (small(a) and small(b)):
            raise _TooLargeError(f"a common denominator exceeds {EXPAND_TERMS:,} terms")
        return spy.lcm(a, b)
    if not (a.free_symbols or b.free_symbols):
        return spy.lcm(a, b)
    got = _polynomials([a, b])
    if got is None:
        raise _TooLargeError(f"a common denominator exceeds {CANCEL_TERMS:,} terms")
    f, g = got
    if not f or not g:
        return spy.Integer(0)
    F, cf, G, cg = _flint_pair(f, g)
    if len(F) * len(G) > CANCEL_PRODUCTS:
        raise _TooLargeError(f"a common denominator exceeds {CANCEL_TERMS:,} terms")
    out = _from_flint((F // F.gcd(G)) * G, f.ring)
    # the factors of SymPy: monic over Q, the sign of a b over the integers
    if cf != 1 or cg != 1:
        return out.monic().as_expr()
    return (out if (out.LC > 0) == (f.LC * g.LC > 0) else -out).as_expr()


def without_common(p, s, x):
    """The polynomial `p` over Q divided by the greatest common divisor with `s` as long as it holds `x`; None past the
    caps of bounded_cancel()."""
    got = _polynomials([p, s])
    if got is None:
        return None
    ring = got[0].ring
    F, _, G, _ = _flint_pair(*got)
    k = [str(g) for g in ring.symbols].index(str(x))
    while (h := F.gcd(G)).degrees()[k] > 0:
        F = F // h
    return _from_flint(F, ring).as_expr()


def over_q(e):
    """Whether `e` is rational in the symbols it contains with rational numbers as coefficients."""
    return _is_rational_expr(e) and all(a.is_Symbol or a.is_Rational for a in e.atoms())


def small(e):
    """Whether `e` and every argument of a function or root in it expand to at most EXPAND_TERMS terms."""
    inner = {x for a in e.atoms(spy.Function, spy.Pow) if a.is_Function or not a.exp.is_Integer for x in a.args}
    return all(sum(map(term_count, spy.fraction(spy.together(x)))) <= EXPAND_TERMS for x in inner | {e})


def simplified(e):
    """sympy.simplify(e) of a small expression, else bounded_cancel(e)."""
    return spy.simplify(e) if small(e) else bounded_cancel(e)


def value_at(e, pt, digits):
    """`e` at the rational point `pt` in floating point of `digits` digits, inserted as floats: an exact rational number
    to a rational power has no bound on the size."""
    return e.xreplace({s: spy.Float(r, digits) for s, r in pt.items()}).evalf(digits)


def _nonzero_numerically(e):
    """Whether `e` has a value distinct from zero at a random point near one, the same with 60 and with 120 digits: the
    rounding error of a zero shrinks with the precision."""
    rng = random.Random(1)
    pt = {s: spy.Rational(rng.randint(50, 149), 97) for s in sorted(e.free_symbols, key=str)}
    try:
        v, w = value_at(e, pt, 60), value_at(e, pt, 120)
        return bool(w.is_number and w.is_finite and abs(w) > 1e-12 and abs(v - w) < 1e-6 * abs(w))
    except (TypeError, ValueError, *SYMPY_FAILS):
        return False


def vanishes(e):
    """Whether `e` is identically zero: False from a nonzero value, True from an exact cancellation or simplify() of
    SymPy; None where neither ends within the caps."""
    e = spy.sympify(e)
    z = _zero(e)
    if z is not None:
        return z
    if nodes(e, 8 * SIZE_CAP) > 8 * SIZE_CAP:
        return None
    if _nonzero_numerically(e):
        return False
    if not small(e):
        return None
    try:
        r = spy.cancel(spy.together(e))
    except (spy.PolynomialError, TypeError):
        r = e
    try:
        return r == 0 or spy.simplify(r) == 0
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return None


def _split_powers(e, atoms):
    """`e` with b**(c m + ...) as atom(b, m)**c ... and exp(c m + ...) as atom(exp, m)**c ..., for rational c.

    The atoms are new symbols, one per base and monomial m. If the result cancels as a polynomial in
    independent symbols, `e` vanishes on the positive domain, since the atoms are specializations of these symbols."""
    if e.is_Atom:
        return e

    def atom(key):
        return atoms.setdefault(key, spy.Dummy())

    def parts(x):
        out, k = [], spy.Integer(0)
        for t in spy.Add.make_args(spy.expand(x)):
            c, m = t.as_coeff_Mul()
            if m == 1:
                k += c
            else:
                out.append((c, m))
        return out, k

    if isinstance(e, spy.exp):
        terms, k = parts(_split_powers(e.args[0], atoms))
        if k != 0 or any(not c.is_Rational for c, _ in terms):
            return e
        return spy.Mul(*[atom(("exp", m)) ** c for c, m in terms])
    if e.is_Pow and not e.exp.is_Integer:
        b = _split_powers(e.base, atoms)
        terms, k = parts(e.exp)
        if not k.is_Integer or any(not c.is_Rational for c, _ in terms):
            return e
        return spy.Mul(*[atom((b, m)) ** c for c, m in terms]) * b**k
    return e.func(*[_split_powers(a, atoms) for a in e.args])


# the regimes of many conditions repeat an identity: each distinct one is decided once
@functools.lru_cache(maxsize=1 << 14)
def _zero(e):
    """Whether `e` cancels to zero over Q; None if a cap is exceeded or the question is undecided.

    A nonzero value modulo a prime proves that `e` is nonzero, a numerator that expands to zero that `e` is zero.
    Powers with symbolic exponents and exponentials are first split into powers of independent atoms,
    so that x**(2*n) is recognized as the square of x**n."""
    if e == 0:
        return True
    if nodes(e, 8 * SIZE_CAP) > 8 * SIZE_CAP:
        return None
    if nonzero_mod_p(e):
        return False
    if too_large(e):
        return None
    if e.has(spy.exp) or any(not p.exp.is_Integer for p in e.atoms(spy.Pow)):
        try:
            split = _split_powers(e, {})
        except SYMPY_FAILS as exc:
            sympy_fail(exc)
            split = None
        if split is not None and split != e:
            z = _zero_split(split)
            if z is True:
                return True
    return _zero_split(e)


def _radicals(e, roots):
    """`e` with b**(p/q) as b**k * r**s for p = k q + s, r a new symbol per base b and q, recorded in `roots`."""
    if e.is_Atom:
        return e
    args = [_radicals(a, roots) for a in e.args]
    if e.is_Pow and e.exp.is_Rational and not e.exp.is_Integer:
        k, s = divmod(int(e.exp.p), int(e.exp.q))
        return args[0] ** k * roots.setdefault((args[0], int(e.exp.q)), spy.Dummy("r")) ** s
    return e.func(*args)


def _root_reduced(v, r, q, n, d, size):
    """`v` modulo d r**q = n for the generator `r`, up to a power of `d`: of degree below q in r."""
    k = v.ring.gens.index(r)
    parts = {}
    for m, c in v.terms():
        a, b = divmod(m[k], q)
        parts.setdefault(a, {})[m[:k] + (b,) + m[k + 1 :]] = c
    # Horner's rule in r**q = n/d, times d per step
    top, out, dk = max(parts), v.ring.zero, v.ring.one
    for a in range(top, -1, -1):
        out = size.product(out, n)
        if a in parts:
            out += size.product(v.ring.from_dict(parts[a]), dk)
        dk = size.product(dk, d)
        if len(out) > size.terms:
            raise _TooLargeError
    return out


def _zero_split(e):
    """The algebraic part of _zero: the numerator of `e` over Q is reduced by r**q = b for each root r of a base b."""
    roots = {}
    try:
        num = spy.fraction(spy.together(_radicals(e, roots)))[0]
        bases = [spy.fraction(spy.together(b)) for b, _ in roots]
        opaque = {}
        syms = set(roots.values()).union(
            _generators(num, opaque), *(_generators(x, opaque) for nd in bases for x in nd)
        )
        syms = sorted(syms, key=str)
        if not syms:
            return num == 0
        gen = dict(zip(syms, _ring(syms, QQ)[1:]))
        memo, size = {}, _Size()
        v = _expanded(num, gen, opaque, memo, size)
        for (nb, db), ((_, q), r) in zip(bases, roots.items()):
            if v:
                n, d = (_expanded(x, gen, opaque, memo, size) for x in (nb, db))
                v = _root_reduced(v, gen[r], q, n, d, size)
    except _TooLargeError:
        return None
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return None
    # over generators that are not symbols, or roots with relations among them, a nonzero numerator may still vanish
    return True if not v else (None if opaque or roots else False)


@functools.lru_cache(maxsize=1 << 16)
def _free(e):
    """The free symbols of `e`, cached per expression, since the equations of a regime occur in every check."""
    return frozenset(e.free_symbols)


class _Field:
    """A vector field with SymPy expressions as components, and the derivation it defines."""

    def __init__(self, field):
        self.c = {spy.Symbol(str(k)): _expr(str(v)) for k, v in dict(field).items()}

    def __call__(self, e):
        """Y(e): the derivative of `e` along the field."""
        fs = _free(e)
        return sum((v * spy.diff(e, k) for k, v in self.c.items() if k in fs), spy.Integer(0))

    def at(self, s):
        """The component of the symbol `s`."""
        return self.c.get(s, spy.Integer(0))


def _rhs(lines):
    out = {}
    for line in lines:
        lhs, rhs = str(line).split("=", 1)
        out[spy.Symbol(lhs.strip())] = _expr(rhs)
    return out


@functools.lru_cache(maxsize=1 << 14)
def _rhs_of(lines):
    """_rhs() of a tuple of lines, cached, since the regimes of many conditions recur in every check."""
    return _rhs(lines)


def regime_identities(regime, field, skip=()):
    """(label, expression) of [Y, F] per state except `skip` and per constant coordinate, and Y(h) per observable.

    A state outside the field whose equation contains no coordinate of the field yields the identity 0 = 0 and is
    omitted."""
    Y = _Field(field)
    F = _rhs_of(tuple(str(x) for x in regime["f"]))
    moved = {k for k, v in Y.c.items() if v != 0}
    skip = {spy.Symbol(str(x)) for x in skip}
    out = []
    for x, fx in F.items():
        if x in skip or (x not in moved and not _free(fx) & moved):
            continue
        xi = Y.at(x)
        out.append(
            (f"[Y, F] on {x}", Y(fx) - sum((F[s] * spy.diff(xi, s) for s in xi.free_symbols if s in F), spy.Integer(0)))
        )
    for th, xi in Y.c.items():
        if th in F or th in skip or not xi.free_symbols & set(F):
            continue
        out.append(
            (f"[Y, F] on {th}", sum((F[s] * spy.diff(xi, s) for s in xi.free_symbols if s in F), spy.Integer(0)))
        )
    for line in regime["g"]:
        h = _expr(str(line).split("=", 1)[1]) if "=" in str(line) else _expr(str(line))
        if h.free_symbols & moved:
            out.append((f"Y({h})", Y(h)))
    return out


def _in_span(target, fields, coords, label):
    """(coefficients, identities) of target = sum c_i fields_i over the coordinates `coords`; None if no
    coordinates determine the coefficients. The coefficients are computed from coordinates selected at a random point,
    the other coordinates yield the identities; fields[0] must be among the independent fields."""
    import random

    A = spy.Matrix([[W.at(c) for W in fields] for c in coords])
    rng = random.Random(len(coords))
    pt = {x: spy.Rational(rng.randint(2, 997), rng.randint(2, 997)) for x in sorted(A.free_symbols, key=str)}
    try:
        An = A.xreplace(pt)
        if not all(x.is_Rational for x in An) or An[:, 0].is_zero_matrix:
            return None
        keep = list(An.rref()[1])
        if 0 not in keep:
            return None
        A, An = A[:, keep], An[:, keep]
        rows = list(An.T.rref()[1])
        coef = solve_regular(A.extract(rows, list(range(A.shape[1]))), spy.Matrix([target[coords[i]] for i in rows]))
        coef = [capped_cancel(x) for x in coef]
    except LimitError:
        return None
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return None
    if None in coef:
        return None
    used = [fields[j] for j in keep]
    out = [
        (f"{label} on {c}", target[c] - sum((m * W.at(c) for m, W in zip(coef, used)), spy.Integer(0)))
        for i, c in enumerate(coords)
        if i not in rows
    ]
    return coef, out


def line_identities(regime, field, others=(), skip=()):
    """(label, expression) of [Y, F] = lam Y + sum mu_j Z_j per coordinate and Y(h) per observable; or None.

    The Z_j are `others`, fields proven to annihilate every Lie derivative of h. If the identities
    are satisfied, Y(F(phi)) = F(Y(phi)) + lam Y(phi) + sum mu_j Z_j(phi), so Y annihilates every Lie derivative
    of h as well, as under [Y, F] = 0. The jets of unknown inputs `skip` yield no identity: their
    components are defined by the prolongation xi_{j+1} = F(xi_j) + lam xi_j + sum mu_j Z_j, which satisfies
    the identity by construction."""
    Y = _Field(field)
    Zs = [_Field(z) for z in others]
    F = _rhs(regime["f"])
    skip = {spy.Symbol(str(x)) for x in skip}
    coords = [c for c in dict.fromkeys(list(F) + [c for W in [Y] + Zs for c in W.c]) if c not in skip]
    br = {}
    for c in coords:
        xi = Y.at(c)
        br[c] = (Y(F[c]) if c in F else spy.Integer(0)) - sum(
            (F[s] * spy.diff(xi, s) for s in xi.free_symbols if s in F), spy.Integer(0)
        )
    got = _in_span(br, [Y] + Zs, coords, "[Y, F] - lam Y - mu Z")
    if got is None:
        return None
    out = got[1]
    for line in regime["g"]:
        h = _expr(str(line).split("=", 1)[1]) if "=" in str(line) else _expr(str(line))
        out.append((f"Y({h})", Y(h)))
    return out


def line_event_identities(events, field_from, field_to, states, others=(), skip=()):
    """(label, expression) of DE Y_from = nu Y_to + sum nu_j Z_j at E(x), E the event group; or None.

    Under [Y, F] = lam Y + ..., the flow moves the initial point along Y up to a factor and the fields `others`,
    so the argument extends across an event if the derivative of E maps Y into the span after the event."""
    Yf, Yt = _Field(field_from), _Field(field_to)
    Zs = [_Field(z) for z in others]
    E = {}
    for ev in events:
        s, v = spy.Symbol(str(ev["var"])), _expr(str(ev["value"]))
        E[s] = {"add": s + v, "replace": v, "multiply": s * v}[ev["method"]]
    skip = {spy.Symbol(str(x)) for x in skip}
    sts = [spy.Symbol(str(x)) for x in states if spy.Symbol(str(x)) not in skip]
    coords = list(dict.fromkeys(sts + [c for W in [Yf, Yt] + Zs for c in W.c if c not in skip]))
    target = {c: Yf(E.get(c, c)) if c in sts else Yf.at(c) for c in coords}

    class _At:
        def __init__(self, W):
            self.W = W

        def at(self, c):
            return self.W.at(c).xreplace(E)

    got = _in_span(target, [_At(Yt)] + [_At(Z) for Z in Zs], coords, "event: DE Y - nu Y - nu Z")
    if got is None:
        return None
    out = got[1]
    for ev in events:
        if "time" in ev and ev["time"] is not None:
            out.append((f"event time {ev['time']}", Yf(_expr(str(ev["time"])))))
    return out


def event_identities(events, field_from, field_to, states):
    """(label, expression) of xi_to(E(x)) = Y_from(E(x)) per state, E the event group applied together."""
    Yf, Yt = _Field(field_from), _Field(field_to)
    E = {}
    for ev in events:
        s, v = spy.Symbol(str(ev["var"])), _expr(str(ev["value"]))
        E[s] = {"add": s + v, "replace": v, "multiply": s * v}[ev["method"]]
    out = []
    for name in states:
        s = spy.Symbol(str(name))
        Es = E.get(s, s)
        out.append((f"event on {s}", Yt.at(s).xreplace(E) - Yf(Es)))
    for ev in events:
        if "time" in ev and ev["time"] is not None:
            out.append((f"event time {ev['time']}", Yf(_expr(str(ev["time"])))))
    return out


def initial_identities(ic_lines, field):
    """(label, expression) of xi_X(x0) = Y(x0_X) for the initial values "X = x0_X"."""
    Y = _Field(field)
    x0 = _rhs(ic_lines)
    return [(f"initial value of {x}", Y.at(x).xreplace(x0) - Y(e)) for x, e in x0.items()]


def first_integrals(f_lines, ic_lines, states):
    """(substitution, totals) of the linear first integrals c.x of the regime `f_lines`: totals c.x - c.x0, each
    solved for one pivot state, {x_k: x_k - total_k}; ({}, []) without a first integral or without initial values."""
    sts = {spy.Symbol(str(x)) for x in states}
    laws = _conserved(f_lines, sts)
    x0 = _rhs(ic_lines)
    if not laws or any(x not in x0 for law in laws for x in law):
        return {}, []
    order = list(laws[0])
    R, piv = spy.Matrix([[law.get(x, 0) for x in order] for law in laws]).rref()
    sub, totals = {}, []
    for i, k in enumerate(piv):
        t = spy.expand(sum((R[i, j] * (x - x0[x]) for j, x in enumerate(order) if R[i, j] != 0), spy.Integer(0)))
        totals.append(t)
        sub[order[k]] = spy.expand(order[k] - t)
    return sub, totals


def modulo_integrals(identities, field, sub, totals):
    """The identities on the set where every total vanishes, together with Y(total) = 0: Y is tangent to the set."""
    Y = _Field(field)
    out = [(label, e.xreplace(sub)) for label, e in identities]
    return out + [(f"first integral {t}", Y(t).xreplace(sub)) for t in totals]


def _conserved_rational(F):
    """_conserved() for nonpolynomial right-hand sides, from the kernel modulo a prime, each vector verified over Q."""
    import numpy as np

    from ..gfp import PRIMES, rref_modp
    from .linalg import _rational_reconstruct
    from .supportlift import _Residues

    xs, p = list(F), PRIMES[0]
    V = _Residues(set().union(*(f.free_symbols for f in F.values())), len(xs) + 8, p, 7)
    try:
        M = np.stack([V(f) for f in F.values()], axis=1) % p
    except (ZeroDivisionError, *SYMPY_FAILS):
        return []
    rr = rref_modp(M, p)
    piv = [int(c) for c in rr["piv"][: rr["rank"]]]
    out = []
    for free in (j for j in range(len(xs)) if j not in piv):
        c = {xs[free]: spy.Integer(1)}
        for r, j in enumerate(piv):
            v = -int(rr["R"][r, free]) % p
            if v:
                q = _rational_reconstruct(v, p)
                if q is None:
                    break
                c[xs[j]] = q
        else:
            if _zero(sum((k * F[x] for x, k in c.items()), spy.Integer(0))) is True:
                out.append(c)
    return out


def _conserved(f_lines, sts):
    """Constant vectors c, as {state: coefficient}, with c . f = 0 identically in the states and parameters."""
    key = (tuple(str(x) for x in f_lines), frozenset(str(x) for x in sts))
    return [dict(c) for c in _conserved_of(key)]


@functools.lru_cache(maxsize=64)
def _conserved_of(key):
    """_conserved() of the key (lines, state names), cached, since every lift and proof of a regime requires it."""
    f_lines, sts = key
    sts = {spy.Symbol(x) for x in sts}
    F = {x: f for x, f in _rhs(f_lines).items() if x in sts}
    if not F:
        return []
    try:
        syms = sorted(set().union(*(f.free_symbols for f in F.values())), key=str)
        terms = [dict(spy.Poly(spy.expand(f), *syms).terms()) for f in F.values()] if syms else []
    except spy.PolynomialError:
        return _conserved_rational(F)
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return []
    monos = sorted({m for t in terms for m in t})
    if not monos:
        return []
    kernel = spy.Matrix([[t.get(m, 0) for t in terms] for m in monos]).nullspace()
    return [dict(zip(F, v)) for v in kernel]


def _solve(eqs, unknowns):
    """sympy's solutions of eqs for unknowns as dicts; [] for radicals of the unknowns beyond RADICAL_SOLVE_CAP."""
    us = set(unknowns)
    radical = any(
        not (a.is_Atom or a.is_Add or a.is_Mul or (a.is_Pow and a.exp.is_Integer)) and a.free_symbols & us
        for e in eqs
        for a in spy.preorder_traversal(e)
    )
    if radical and sum(spy.count_ops(e) for e in eqs) > RADICAL_SOLVE_CAP:
        return []
    if len(unknowns) > len(eqs):
        # sympy tries subsets of the unknowns of an underdetermined system: one per equation, solved linearly
        linear = _linear_elimination(eqs, unknowns)
        if linear is not None or len(unknowns) > _SUBSET_SOLVE_CAP:
            return [linear] if linear is not None else []
    degree = _bezout(eqs, unknowns)
    if degree is None or degree > _SOLVE_BEZOUT:
        linear = _linear_elimination(eqs, unknowns)
        if linear is None:
            names = ", ".join(map(str, unknowns))
            session.note("limits", f"a system for {names} is not solved: a Bezout number above {_SOLVE_BEZOUT}")
        return [linear] if linear is not None else []
    return spy.solve(eqs, unknowns, dict=True)


# product of the total degrees in the unknowns past which SymPy is given no polynomial system: the Groebner basis of
# such a system has no bound on the work
_SOLVE_BEZOUT = 8


def _bezout(eqs, unknowns):
    """The product of the total degrees of the numerators in the unknowns, None past the caps of an expansion; 1 for
    a system with roots or functions of them."""
    out = 1
    for e in eqs:
        num = spy.numer(spy.together(e))
        if term_count(num) > CLEAR_TERMS:
            return None
        try:
            out *= max(1, spy.Poly(num, *unknowns).total_degree())
        except spy.PolynomialError:
            return 1
    return out


# unknowns past which an underdetermined system that no linear elimination solves gets no solution
_SUBSET_SOLVE_CAP = 8


def _linear_elimination(eqs, unknowns):
    """{unknown: value} from solving each equation for the first unknown in which the numerator is linear, or None."""
    sol = {}
    for e in eqs:
        num = spy.numer(spy.together(e.subs(sol) if sol else e))
        if num == 0:
            continue
        if term_count(num) > CLEAR_TERMS:
            return None
        for u in unknowns:
            if u in sol or u not in num.free_symbols:
                continue
            try:
                P = spy.Poly(num, u)
            except spy.PolynomialError:
                continue
            if P.degree() != 1:
                continue
            a, b = P.all_coeffs()
            if _zero(a) is not False:
                continue
            v = -b / a
            sol = {k: w.subs(u, v) for k, w in sol.items()}
            sol[u] = v
            break
        else:
            return None
    return sol


def initial_lift(field, ic_lines, states, f_lines=()):
    """`field` with state components from the initial values that depend on other parameters, or None.

    The identity xi_X(x0) = Y(x0_X) determines a component at the initial point. Solving "X = x0_X" for the
    parameters of the initial values expresses it in the states; for a combination of the states conserved by
    `f_lines`, the total at the initial values is used. The result is verified by the identities."""
    Y = _Field(field)
    sts = {spy.Symbol(str(x)) for x in states}
    x0 = _rhs(ic_lines)
    moved = {}
    for x, e in x0.items():
        if x in sts and x not in Y.c and e != x and not _zero(Y(e)):
            moved[x] = e
    pars = sorted(set().union(*(e.free_symbols for e in moved.values())) - sts, key=str)
    if not moved or not pars:
        return None
    # SymPy solves radicals of the parameters without a bound on the work; such starts get no lift
    if not all(_is_rational_expr(e) for e in moved.values()):
        return None
    eqs = [x - e for x, e in moved.items()]
    totals = [sum((c * (x - x0.get(x, x)) for x, c in law.items()), spy.Integer(0)) for law in _conserved(f_lines, sts)]
    implicit = None
    held = [t for t in totals if t.free_symbols & set(pars)]
    try:
        # a solution sets at most one unknown per equation, and only one that sets every parameter is taken
        sol = _solve(held, pars) if len(held) >= len(pars) else []
        if len(sol) != 1 or set(sol[0]) != set(pars):
            sol = _solve(eqs, pars)
            implicit = _implicit_lift(Y, list(moved), sol[0]) if len(sol) == 1 else None
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return None
    if len(sol) != 1:
        return None
    comps = implicit or {x: Y(e).subs(sol[0]) for x, e in moved.items()}
    out = dict(field)
    for x, c in comps.items():
        c = capped_cancel(c)
        if c is None:
            return None
        out[str(x)] = str(c)
    return out


def regular(J):
    """Whether the square matrix `J` is shown invertible, by a determinant that does not vanish modulo a prime."""
    n, memo = J.rows, {}
    vals = {s: random.Random(str(s)).randrange(2, _P) for s in J.free_symbols}
    M = [[_mod_p(e, vals, memo) for e in J.row(i)] for i in range(n)]
    if any(v is None for r in M for v in r):
        # roots have no value here
        return n <= 3 and vanishes(J.det()) is False
    return n == 0 or int(flint.nmod_mat(n, n, [v for r in M for v in r], _P).det()) != 0


def _refuted(targets, unknowns, states):
    """Whether the expressions `targets`, linear in `unknowns`, vanish identically in `states` for no values of the
    unknowns at a random point of the other symbols modulo a prime. For generic parameters no solution exists there
    except with the probability of a rank drop, and the lift that is then not sought is no part of a claim."""
    us = list(unknowns)
    col = {u: j for j, u in enumerate(us)}
    zero = dict.fromkeys(us, spy.Integer(0))
    rows = []
    for e in targets:
        own = [u for u in e.free_symbols if u in col]
        rows.append([(col[u], spy.diff(e, u)) for u in own] + [(len(us), -e.xreplace(zero))])
    rng = random.Random(len(us))
    fixed = {s: rng.randrange(2, _P) for s in sorted(set().union(*(e.free_symbols for e in targets)), key=str)}
    out = []
    for _ in range(len(us) // max(1, len(rows)) + 3):
        vals, memo = fixed | {x: rng.randrange(2, _P) for x in states}, {}
        for r in rows:
            got = [(j, _mod_p(c, vals, memo)) for j, c in r]
            if any(v is None for _, v in got):
                return False
            line = [0] * (len(us) + 1)
            for j, v in got:
                line[j] = v
            out.append(line)
    if not out:
        return False
    M = flint.nmod_mat(len(out), len(us) + 1, [v for r in out for v in r], _P)
    A = flint.nmod_mat(len(out), len(us), [v for r in out for v in r[:-1]], _P)
    return M.rank() > A.rank()


def _unique_solution(eqs, unknowns):
    """{unknown: value} of the equations `eqs` over Q, linear in the unknowns, from as many of them as determine every
    unknown at a random point modulo a prime; None if they do not, or past the caps of _Quotients."""
    n, col = len(unknowns), {u: j for j, u in enumerate(unknowns)}
    if len(eqs) < n or not all(map(over_q, eqs)):
        return None
    zero = dict.fromkeys(unknowns, spy.Integer(0))
    rows = [({col[u]: spy.diff(e, u) for u in e.free_symbols if u in col}, -e.xreplace(zero)) for e in eqs]
    rng = random.Random(n)
    vals = {s: rng.randrange(2, _P) for s in sorted(set().union(*(e.free_symbols for e in eqs)), key=str)}
    memo, T = {}, flint.nmod_mat(n, len(eqs), _P)
    for i, (row, _) in enumerate(rows):
        for j, c in row.items():
            v = _mod_p(c, vals, memo)
            if v is None:
                return None
            T[j, i] = v
    R, rank = T.rref()
    if rank < n:
        return None
    # the pivot columns of the transpose are independent equations
    own = [next(i for i in range(len(eqs)) if int(R[k, i])) for k in range(n)]
    A = spy.SparseMatrix(n, n, {(k, j): c for k, i in enumerate(own) for j, c in rows[i][0].items()})
    try:
        return dict(zip(unknowns, solve_square(A, spy.Matrix([rows[i][1] for i in own]))))
    except LimitError:
        return None


# operations of a linear system up to which SymPy solves it over the rational functions of the parameters
LINEAR_OPS = 20000


def _coefficients(num, states):
    """The nonzero coefficients of the polynomial `num` in `states`; None past the caps."""
    if num == 0:
        return []
    if term_count(num) <= CLEAR_TERMS:
        return [c for c in spy.Poly(num, *states).coeffs() if c != 0]
    # like terms are collected during the expansion, so that the caps apply to the terms that remain
    opaque, on = {}, set(states)
    _generators(num, opaque)
    if any(e.free_symbols & on for e in opaque):
        raise spy.PolynomialError("a root or function of the states")
    got = _polynomials([num.xreplace(opaque)])
    if got is None:
        return None
    back = {g: e for e, g in opaque.items()}
    ring, parts = got[0].ring, {}
    at = [i for i, g in enumerate(ring.symbols) if g in on]
    for m, c in got[0].terms():
        rest = tuple(0 if i in at else k for i, k in enumerate(m))
        parts.setdefault(tuple(m[i] for i in at), {})[rest] = c
    return [ring.from_dict(p).as_expr().xreplace(back) for p in parts.values()]


def solve_linear_system(targets, unknowns, states):
    """sympy's solutions, as dicts, of `targets` = 0 identically in `states` for the unknowns, which enter linearly;
    [] where a random point refutes a solution, None past the caps, recorded in the limits."""
    if _refuted(targets, unknowns, states):
        return []
    eqs = []
    for e in targets:
        own = _coefficients(spy.numer(spy.together(e)), states)
        if own is None:
            eqs = None
            break
        eqs += own
    unique = None if eqs is None else _unique_solution(eqs, list(unknowns))
    if unique is not None:
        return [unique]
    if eqs is None or sum(spy.count_ops(e) for e in eqs) > LINEAR_OPS:
        session.note("limits", f"a lift with {len(unknowns)} unknown coefficients exceeds the caps of a linear solve")
        return None
    return spy.solve(eqs, list(unknowns), dict=True) if eqs else [{}]


def _implicit_lift(Y, xs, sol):
    """Y(x0_X) at the states, {X: component}, from the solved form p = s(x, theta) of "X = x0_X"; or None.

    Y applied to p - s(x, theta) = 0 yields J Y(x0) = Y(p) - Y(s) with J = ds/dx, which is rational in the states
    whenever s is, also if x0 contains radicals. None if J is not square or is singular."""
    ps = list(sol)
    if len(ps) != len(xs):
        return None
    J = spy.Matrix([[spy.diff(sol[p], x) for x in xs] for p in ps])
    if not regular(J):
        return None
    rhs = spy.Matrix([(Y.c.get(p, spy.Integer(0)) - Y(sol[p])).subs(sol) for p in ps])
    try:
        return dict(zip(xs, solve_regular(J, rhs)))
    except LimitError:
        return None


# states past which no linear lift xi = G x is solved for: G has their square of unknowns
_LINEAR_LIFT_CAP = 64


def linear_lift(field, regime, ic_lines, states):
    """`field` with state components xi = G x for a regime linear in the states, or None.

    The identities [Y, F] = 0, Y(h) = 0 and xi(x0) = Y(x0) are linear in the entries of G; the
    result is verified by the identities of the lift."""
    Y = _Field(field)
    F = {x: f for x, f in _rhs(regime["f"]).items() if str(x) in {str(s) for s in states}}
    xs = list(F)
    if not xs or any(x in Y.c for x in xs):
        return None
    n = len(xs)
    try:
        # the Jacobian row by row, each equation checked linear before the next: a nonlinear one ends the search
        col = {x: j for j, x in enumerate(xs)}
        M = spy.zeros(n, n)
        for i, a in enumerate(xs):
            on = F[a].free_symbols & set(xs)
            for b in on:
                M[i, col[b]] = spy.diff(F[a], b)
            if _zero(F[a] - sum((M[i, col[b]] * b for b in on), spy.Integer(0))) is not True:
                return None
        if n > _LINEAR_LIFT_CAP:
            return None
        G = spy.Matrix(n, n, lambda i, j: spy.Symbol(f"_g{i}_{j}"))
        eqs = list(spy.Matrix([[Y(M[i, j]) for j in range(n)] for i in range(n)]) + M * G - G * M)
        xi = G * spy.Matrix(xs)
        for line in regime["g"]:
            h = _expr(str(line).split("=", 1)[1]) if "=" in str(line) else _expr(str(line))
            e = Y(h) + sum((spy.diff(h, x) * xi[i] for i, x in enumerate(xs)), spy.Integer(0))
            eqs.append(e)
        x0 = _rhs(ic_lines)
        if any(x not in x0 for x in xs):
            return None
        eqs += list(G * spy.Matrix([x0[x] for x in xs]) - spy.Matrix([Y(x0[x]) for x in xs]))
        sol = solve_linear_system([e for e in eqs if e != 0], list(G), xs)
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return None
    if sol is None or len(sol) != 1 or not sol[0]:
        return None
    G = G.xreplace({g: sol[0].get(g, g) for g in G})
    G = G.xreplace({g: 0 for g in G.free_symbols if str(g).startswith("_g")})
    out = dict(field)
    for i, x in enumerate(xs):
        comp = capped_cancel(sum((G[i, j] * xs[j] for j in range(n)), spy.Integer(0)))
        if comp is None:
            return None
        if comp != 0:
            out[str(x)] = str(comp)
    return out


def diagonal_lift(field, regime, states):
    """`field` with state components xi_x = g_x x, each g_x free of the states, for a regime rational in the
    states, or None.

    [Y, F] = 0 and Y(h) = 0 are linear in the g_x coefficient by coefficient of the numerators in the states;
    the initial values are not part of this system; radicals in them are left to the identities of the lift."""
    Y = _Field(field)
    F = {x: f for x, f in _rhs(regime["f"]).items() if str(x) in {str(s) for s in states}}
    xs = list(F)
    if not xs or len(xs) > _LINEAR_LIFT_CAP or any(x in Y.c for x in xs):
        return None
    # SymPy solves over radicals of the parameters without a bound on the work; such fields get no lift
    if not all(_is_rational_expr(c) for c in Y.c.values()):
        return None
    g = {x: spy.Symbol(f"_d{i}") for i, x in enumerate(xs)}

    def act(e):
        return Y(e) + sum((spy.diff(e, x) * g[x] * x for x in xs if x in e.free_symbols), spy.Integer(0))

    targets = [act(F[a]) - g[a] * F[a] for a in xs]
    for line in regime["g"]:
        targets.append(act(_expr(str(line).split("=", 1)[1]) if "=" in str(line) else _expr(str(line))))
    try:
        sol = solve_linear_system([e for e in targets if e != 0], list(g.values()), xs)
    except (spy.PolynomialError, *SYMPY_FAILS) as exc:
        if not isinstance(exc, spy.PolynomialError):
            sympy_fail(exc)
        return None
    if sol is None or len(sol) != 1:
        return None
    out = dict(field)
    for x in xs:
        c = capped_cancel(sol[0].get(g[x], spy.Integer(0)).xreplace({v: 0 for v in g.values()}) * x)
        if c is None or c.free_symbols & set(g.values()):
            return None
        if c != 0:
            out[str(x)] = str(c)
    return out


def _lie(F, e):
    return sum((fx * spy.diff(e, x) for x, fx in F.items() if x in e.free_symbols), spy.Integer(0))


# Lie orders and operations of one derivative up to which a polynomial output is sought
_OUTPUT_ORDERS = 3
_OUTPUT_OPS = 2000


def _vanishes(e):
    """Whether `e` cancels to zero; None if `e` exceeds the size cap of a Lie derivative."""
    if spy.count_ops(e) > _OUTPUT_OPS:
        return None
    return _zero(e)


def output_identities(regime, ic_lines, vector):
    """(label, v(L^k h(x0))) per output h, k = 0 at rest, else below the first vanishing Lie derivative of h; or
    None."""
    F = _rhs(regime["f"])
    x0 = _rhs(ic_lines)
    V = _Field(vector)
    obs = [_expr(str(l).split("=", 1)[1]) if "=" in str(l) else _expr(str(l)) for l in regime["g"]]
    at_rest = all(_vanishes(fx.xreplace(x0)) is True for fx in F.values())
    out = []
    for h in obs:
        series = [h]
        while not at_rest:
            if len(series) > _OUTPUT_ORDERS:
                return None
            nxt = _lie(F, series[-1])
            z = _vanishes(nxt)
            if z is None:
                return None
            if z:
                break
            series.append(nxt)
        out += [(f"order {k} of {h}", V(e.xreplace(x0))) for k, e in enumerate(series)]
    return out


# equations up to which a parametrization of the resting variety is sought
_REST_EQS = 12


def _degree_bound(n, r):
    """An upper bound of the degree of `n` in `r` from the expression tree, None if `n` is not a polynomial in r."""
    if r not in n.free_symbols:
        return 0
    if n == r:
        return 1
    if n.is_Add or n.is_Mul:
        ds = [_degree_bound(a, r) for a in n.args]
        return None if None in ds else (max(ds) if n.is_Add else sum(ds))
    if n.is_Pow and n.exp.is_Integer and n.exp >= 0:
        d = _degree_bound(n.base, r)
        return None if d is None else d * int(n.exp)
    return None


def linear_in(num, x):
    """Whether the numerator `num` has degree one in `x`; None past CLEAR_TERMS where values modulo a prime do not
    refute it."""
    if _degree_bound(num, x) == 1 and _zero(num) is False:
        a = _mod_p_at(spy.diff(num, x))
        if a:
            return True
    # the third difference in x of a polynomial of degree one is zero
    vals = [_mod_p_at(num, {x: k}) for k in (2, 3, 5)]
    if None not in vals and (vals[2] - vals[1] - 2 * (vals[1] - vals[0])) % _P:
        return False
    if term_count(num) > CLEAR_TERMS:
        return None
    try:
        return spy.Poly(num, x).degree() == 1
    except spy.PolynomialError:
        return False


def _triangular(nums, rest):
    """(substitution, remaining numerators, remaining symbols) after the symbols of rest are eliminated one at a time
    from numerators linear in them."""
    sub, todo, left = {}, list(nums), list(rest)

    while left:
        todo = [spy.numer(spy.together(n.xreplace(sub))) for n in todo]
        todo = [n for n in todo if n != 0]
        # numerators past SIZE_CAP are left undecided, as capped_cancel() leaves the values
        if any(spy.count_ops(n) > SIZE_CAP for n in todo):
            break
        free = [n.free_symbols for n in todo]
        # pairs by the order of choice; of degree at most one in r, a pair is linear where the slope is not zero
        pairs = sorted(
            (sum(r in f for f in free), left.index(r), i, r)
            for i, n in enumerate(todo)
            for r in left
            if r in free[i] and _degree_bound(n, r) == 1
        )
        best = next(((i, r) for _, _, i, r in pairs if _zero(spy.diff(todo[i], r)) is False), None)
        if best is None:
            break
        i, r = best
        c1, c0 = spy.diff(todo[i], r), todo[i].xreplace({r: 0})
        val = capped_cancel(-c0 / c1)
        nxt = {k: capped_cancel(v.xreplace({r: val})) for k, v in sub.items()} if val is not None else None
        if nxt is None or None in nxt.values():
            break
        sub = {**nxt, r: val}
        left.remove(r)
        del todo[i]
    rem = [spy.numer(spy.together(n.xreplace(sub))) for n in todo]
    return sub, [n for n in rem if n != 0], left


def rest_parametrization(eqs, rest, params):
    """{"sub", "params", "eqs"} parametrizing eqs = 0 by `rest`, then by `params` that enter linearly; or None.

    The parameters are eliminated in the given order; if that order fails, each parameter is placed first in turn.
    """
    params = list(params)
    for order in [params] + [[p] + [q for q in params if q != p] for p in params]:
        out = _rest_parametrization(eqs, rest, order)
        if out is not None:
            return out
    return None


def _rest_parametrization(eqs, rest, params):
    if not eqs or len(eqs) > _REST_EQS:
        return None
    try:
        nums = [spy.numer(spy.together(e)) for e in eqs]
        sub, rem, _ = _triangular(nums, rest)
        if not rem:
            return {"sub": sub, "params": [], "eqs": []}
        rng = random.Random(len(eqs))
        free = sorted(set().union(*[n.free_symbols for n in rem]), key=str)
        pt = {x: spy.Rational(rng.randint(2, 997), rng.randint(2, 997)) for x in free}
        chosen = []
        for p in params:
            trial = chosen + [p]
            if not any(p in n.free_symbols for n in rem):
                continue
            if not all(n.is_polynomial(*trial) for n in rem) or any(
                spy.Poly(n, *trial).total_degree() > 1 for n in rem
            ):
                continue
            A = spy.Matrix([[spy.diff(n, q).xreplace(pt) for q in trial] for n in rem])
            if A.rank() == len(trial):
                chosen = trial
            if len(chosen) == len(rem):
                break
        if len(chosen) < len(rem):
            return None
        if sum(spy.count_ops(n) for n in rem) > LINEAR_OPS:
            session.note("limits", f"the resting states are not parametrized: more than {LINEAR_OPS:,} operations")
            return None
        sol = spy.solve(rem, chosen, dict=True)
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return None
    if len(sol) != 1 or set(sol[0]) != set(chosen):
        return None
    ps = sol[0]
    out = {k: capped_cancel(v.xreplace(ps)) for k, v in sub.items()}
    if None in out.values():
        return None
    out.update(ps)
    return {"sub": out, "params": chosen, "eqs": rem}


def affine_in(eqs, xs):
    """Whether every expression in `eqs` has a numerator of total degree at most one in the symbols `xs`."""
    try:
        return all(spy.Poly(spy.numer(spy.together(e)), *xs).total_degree() <= 1 for e in eqs)
    except (spy.PolynomialError, *SYMPY_FAILS) as exc:
        if not isinstance(exc, spy.PolynomialError):
            sympy_fail(exc)
        return False


def rate_parametrization(eqs, params):
    """{"sub", "params", "eqs"} solving eqs = 0 for parameters, one at a time from a numerator linear in the parameter,
    with the states free; or None if a numerator remains unsolved.

    For balances affine in the states this parametrizes the resting variety by the states and the other parameters
    without the closed form of the states."""
    try:
        nums = [spy.numer(spy.together(e)) for e in eqs]
        sub, rem, left = _triangular(nums, list(params))
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return None
    if rem:
        return None
    return {"sub": sub, "params": [p for p in params if p not in set(left)], "eqs": nums}


def rest_identities_sparse(conds, vector, sub):
    """rest_identities() with the parametrization `sub` applied, for J_theta v = 0 on it: if J_x is regular, the
    resting states are then invariant, xi = 0, and the identities are v(h); None if J_theta v does not cancel."""
    out = []
    for k, (F, xs, obs) in enumerate(conds, start=1):
        vec = {spy.Symbol(str(a)): _expr(str(b)).xreplace(sub) for a, b in vector.items()}
        for x in xs:
            f = F[x]
            e = sum((spy.diff(f, p) * c for p, c in vec.items() if p in f.free_symbols), spy.Integer(0))
            if _zero(e.xreplace(sub)) is not True:
                return None
        for h in obs:
            e = sum((spy.diff(h, p) * c for p, c in vec.items() if p in h.free_symbols), spy.Integer(0))
            out.append((f"resting output {h} of condition {k}", e.xreplace(sub)))
    return out


def rest_identities(conds, vector):
    """(label, v(h) + h_x xi) with J_x xi = -J_theta v, per condition (F, states, observables) at rest; None where an
    identity exceeds the cap on the size."""
    out = []
    for k, (F, xs, obs) in enumerate(conds, start=1):
        vec = {spy.Symbol(str(a)): _expr(str(b)) for a, b in vector.items()}
        Jx = spy.Matrix([[spy.diff(F[x], y) for y in xs] for x in xs])
        b = spy.Matrix([-sum((spy.diff(F[x], p) * c for p, c in vec.items()), spy.Integer(0)) for x in xs])
        try:
            xi = solve_regular(Jx, b) if xs else []
        except LimitError:
            return None
        for h in obs:
            e = sum((spy.diff(h, p) * c for p, c in vec.items()), spy.Integer(0)) + sum(
                (spy.diff(h, y) * xi[j] for j, y in enumerate(xs)), spy.Integer(0)
            )
            # the tree of the elimination doubles with each state, before any other step reads it
            if nodes(e, 8 * SIZE_CAP) > 8 * SIZE_CAP:
                return None
            out.append((f"resting output {h} of condition {k}", e))
    return out


def certify(identities):
    """{"ok": True if all identities cancel, False at the first that does not, None if undecided; "why";
    "identities": the number of identities}."""
    undecided = None
    for label, e in identities:
        z = _zero(e)
        if z is False:
            return {"ok": False, "why": f"{label} does not vanish", "identities": len(identities)}
        if z is None and undecided is None:
            undecided = label
    if undecided is not None:
        return {"ok": None, "why": f"{undecided} is undecided over Q within the caps", "identities": len(identities)}
    return {"ok": True, "why": "", "identities": len(identities)}
