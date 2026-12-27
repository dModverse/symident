"""Evaluation of rational expressions modulo a prime and over the rationals."""

from fractions import Fraction

import sympy as spy
from sympy.printing.pycode import PythonCodePrinter

from ..errors import SYMPY_FAILS, InapplicableError, sympy_fail
from .parse import _as_list, _make_local_parse, term_count
from .taylor import NoSeriesError, series_of


def _modp_rational(val, p):
    """Residue mod p of a sympy Rational or of an integer-valued expression."""
    r = spy.Rational(val)
    return (int(r.p) % p) * pow(int(r.q) % p, p - 2, p) % p


class _Mono(tuple):
    """Exponent tuple with the nonzero (index, exponent) pairs as an attribute."""

    def __new__(cls, expo):
        t = tuple.__new__(cls, expo)
        t.nz = tuple((k, e) for k, e in enumerate(expo) if e)
        return t


def _mono_nz(expo):
    nz = getattr(expo, "nz", None)
    return nz if nz is not None else tuple((k, e) for k, e in enumerate(expo) if e)


# terms of a derivative over a common denominator past which it is evaluated from the expression
_TREE_TERMS = 2000


class Tree:
    """A rational expression in `gens` evaluated modulo p from the expression, for a common denominator of many
    factors."""

    def __init__(self, expr, gens):
        self.expr, self.gens = expr, list(gens)

    def series(self, values, n, p):
        """The first n coefficients at the values or series `values` of the generators; None at a pole."""
        try:
            return series_of(self.expr, dict(zip(self.gens, values)), n, p)
        except (NoSeriesError, ZeroDivisionError):
            return None


def rational_terms(expr, gens):
    """_poly_terms() of `expr`, or a Tree past _TREE_TERMS terms."""
    if sum(map(term_count, spy.fraction(spy.together(expr)))) > _TREE_TERMS:
        return Tree(expr, gens)
    return _poly_terms(expr, gens)


def _poly_terms(expr, gens):
    """(numerator, denominator) term lists [(exponents, (p, q))] of a rational expression, prime-independent."""
    if expr == 0:
        zero = _Mono([0] * len(gens))
        return [(zero, (0, 1))], [(zero, (1, 1))]
    num, den = spy.fraction(spy.together(expr))
    pos = {g: k for k, g in enumerate(gens)}

    def terms(e):
        # the Poly over the generators present only; a dense one over all of them
        # recurses through every level
        fs = e.free_symbols
        used = [g for g in gens if g in fs]
        if not used:
            r = spy.Rational(e)
            return [(_Mono([0] * len(gens)), (int(r.p), int(r.q)))]
        P = spy.Poly(e, *used)
        out = []
        for monom, coef in P.terms():
            r = spy.Rational(coef)
            full = [0] * len(gens)
            for g, m in zip(used, monom):
                full[pos[g]] = int(m)
            out.append((_Mono(full), (int(r.p), int(r.q))))
        return out

    return terms(num), terms(den)


def _bipoly(expr, state_gens, param_gens):
    """Polynomial in (states, params) as (state exponents, parameter-coefficient term list) pairs."""
    P = spy.Poly(expr, *state_gens)
    out = []
    for sm, coef in P.terms():
        ct = _poly_terms(coef, param_gens)
        out.append((tuple(int(m) for m in sm), ct))
    return out


def _solve_mod(A, B, p):
    """Solution X of A X = B over GF(p) as a list of rows, or None if A is singular."""
    n = len(A)
    if n == 0:
        return [[] for _ in range(0)]
    k = len(B[0]) if B and B[0] else 0
    M = [list(A[i]) + list(B[i]) for i in range(n)]
    for col in range(n):
        piv = next((r for r in range(col, n) if M[r][col] % p), None)
        if piv is None:
            return None
        M[col], M[piv] = M[piv], M[col]
        inv = pow(M[col][col] % p, p - 2, p)
        M[col] = [(x * inv) % p for x in M[col]]
        for r in range(n):
            if r != col and M[r][col] % p:
                f = M[r][col] % p
                M[r] = [(M[r][c] - f * M[col][c]) % p for c in range(n + k)]
    return [M[i][n:] for i in range(n)]


_inv_mod_cache: dict = {}


def _inv_mod(a, p):
    """Modular inverse of a mod p, memoized per (a, p); inv(0) = 0, as for the inverse by Fermat's theorem."""
    a %= p
    if a <= 1:
        return a
    key = (a, p)
    v = _inv_mod_cache.get(key)
    if v is None:
        v = pow(a, p - 2, p)
        _inv_mod_cache[key] = v
    return v


def _eval_poly_terms(terms, ptvals, p):
    """Residue mod p of one term list at the integer point `ptvals`, in gens order and reduced mod p."""
    acc = 0
    for monom, (cn, cd) in terms:
        if not cn:
            continue
        c = (cn % p) * _inv_mod(cd, p) % p  # cd is a compile-time constant
        for k, e in _mono_nz(monom):
            c = c * pow(ptvals[k], e, p) % p
        acc = (acc + c) % p
    return acc


def _eval_terms(numden, ptvals, p):
    """Residue num/den mod p of a (num, den) term list or a Tree at the point `ptvals`, 0 at a pole."""
    if isinstance(numden, Tree):
        got = numden.series([int(v) for v in ptvals], 1, p)
        return 0 if got is None else got[0]
    nv = _eval_poly_terms(numden[0], ptvals, p)
    dv = _eval_poly_terms(numden[1], ptvals, p)
    if dv == 1:  # polynomial entry: no inverse
        return nv
    return nv * pow(dv % p, p - 2, p) % p


def _eval_terms_guarded(numden, ptvals, p):
    """Residue num/den mod p, or None if the denominator vanishes mod p."""
    dv = _eval_poly_terms(numden[1], ptvals, p)
    if dv % p == 0:
        return None
    nv = _eval_poly_terms(numden[0], ptvals, p)
    if dv == 1:
        return nv
    return nv * pow(dv, p - 2, p) % p


def eval_rational_mod(expr, names, vals, q):
    """Value of `expr` at the integer point names -> vals mod the prime q, or None if the denominator vanishes."""
    q = int(q)
    if not isinstance(names, (list, tuple)):
        names = [names]
    if not isinstance(vals, (list, tuple)):
        vals = [vals]
    _, parse = _make_local_parse([str(expr)] + [str(n) for n in names])
    e = spy.sympify(parse(str(expr)))
    e = spy.together(e.subs({spy.Symbol(str(n)): spy.Integer(int(v)) for n, v in zip(names, vals)}))
    num, den = spy.fraction(e)
    if not (num.is_Integer and den.is_Integer):
        raise InapplicableError(f"{expr} is not a rational number at the point")
    num, den = int(num), int(den) % q
    if den == 0:
        return None
    return int((num % q) * pow(den, q - 2, q) % q)


_eval_batch_cache: dict = {}


class _FractionPrinter(PythonCodePrinter):
    """Printer of Python code with every rational number as a Fraction, so that no coefficient is rounded to a float."""

    def _print_Rational(self, e):
        return f"Fraction({e.p}, {e.q})"


def _exact_functions(exprs, names):
    """The expressions as functions of Fraction values of `names`, None if SymPy fails."""
    key = (tuple(exprs), tuple(names))
    fns = _eval_batch_cache.get(key)
    if fns is None:
        local, parse = _make_local_parse(exprs + names)
        argsyms = [local.get(n, spy.Symbol(n)) for n in names]
        printer = _FractionPrinter({"fully_qualified_modules": False, "allow_unknown_functions": True})
        fns = []
        for ex in exprs:
            try:
                fns.append(spy.lambdify(argsyms, parse(ex), modules=[{"Fraction": Fraction}, "math"], printer=printer))
            except SYMPY_FAILS as exc:
                sympy_fail(exc)
                fns.append(None)
        if len(_eval_batch_cache) > 512:
            _eval_batch_cache.clear()
        _eval_batch_cache[key] = fns
    return fns


def _exact_value(f, vals):
    """The rational value of `f`, None on failure or if the value is not an exact rational."""
    if f is None:
        return None
    try:
        v = f(*vals)
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return None
    return Fraction(v) if isinstance(v, (int, Fraction)) else None


def eval_rational_mod_batch(exprs, names, points, q):
    """Values of `exprs` mod q at each integer point, one list per point, -1 on a zero denominator or failure."""
    q = int(q)
    exprs = [str(e) for e in _as_list(exprs)]
    names = [str(n) for n in _as_list(names)]
    points = _as_list(points)
    if points and not isinstance(points[0], (list, tuple)):
        points = [points]
    fns = _exact_functions(exprs, names)
    out = []
    for pt in points:
        vals = [Fraction(int(v)) for v in pt]
        row = []
        for f in fns:
            v = _exact_value(f, vals)
            if v is None or v.denominator % q == 0:
                row.append(-1)
            else:
                row.append(int(v.numerator % q) * pow(v.denominator % q, q - 2, q) % q)
        out.append(row)
    return out


def eval_rational_batch(exprs, names, points):
    """Exact values of `exprs` at each integer point as decimal 'num'/'den' strings, den '0' on failure."""
    exprs = [str(e) for e in _as_list(exprs)]
    names = [str(n) for n in _as_list(names)]
    points = _as_list(points)
    if points and not isinstance(points[0], (list, tuple)):
        points = [points]
    fns = _exact_functions(exprs, names)
    nums, dens = [], []
    for pt in points:
        vals = [Fraction(int(v)) for v in pt]
        nrow, drow = [], []
        for f in fns:
            v = _exact_value(f, vals)
            if v is None:
                nrow.append("0")
                drow.append("0")
            else:
                nrow.append(str(v.numerator))
                drow.append(str(v.denominator))
        nums.append(nrow)
        dens.append(drow)
    return {"num": nums, "den": dens}
