"""Factorization over Q and the reduction of quotients to lowest terms."""

import flint
import sympy as spy
from sympy.core.mul import _keep_coeff
from sympy.polys.polytools import _sorted_factors
from sympy.polys.rings import sring


def factor_list(e, *gens):
    """sympy.factor_list(e, *gens), a polynomial with rational coefficients in symbols factored by FLINT.

    The multivariate factorization of sympy uses random evaluation points and does not terminate for some of them."""
    e = spy.sympify(e)
    if gens:
        got = _split_in(spy.together(e), gens)
        return spy.factor_list(e, *gens) if got is None else got
    num, den = spy.together(e).as_numer_denom() if isinstance(e, spy.Expr) else (e, None)
    got = _split(num) if den is not None and den.is_Rational else None
    if got is None:
        return spy.factor_list(e)
    lead, facs = got
    return lead / den, [(F.as_expr(), k) for F, k in _sorted_factors(facs.items(), "factor")]


def factor(e):
    """sympy.factor(e), a rational function with rational coefficients in symbols factored by FLINT."""
    e = spy.sympify(e)
    got = _split(spy.together(e)) if isinstance(e, spy.Expr) else None
    if got is None:
        return spy.factor(e)
    lead, facs = got
    return _keep_coeff(lead, spy.Mul(*[F.as_expr() ** k for F, k in facs.items()]))


def cancel(e):
    """sympy.cancel(e), a quotient of polynomials with rational coefficients in symbols reduced by FLINT."""
    e = spy.sympify(e)
    if not isinstance(e, spy.Expr) or e.is_Number:
        return spy.cancel(e)
    got = _integer_pair(*spy.factor_terms(e, radical=True).as_numer_denom())
    if got is None:
        return spy.cancel(e)
    p, q, back = got
    if p.is_zero():
        return spy.Integer(0)
    g = p.gcd(q)
    p, q = p // g, q // g
    if int(q.leading_coefficient()) < 0:
        p, q = -p, -q
    return back(p) / back(q)


def lcm(a, b):
    """sympy.lcm(a, b) of polynomials with integer coefficients in symbols, by FLINT."""
    got = _integer_pair(a, b)
    if got is None:
        return spy.lcm(a, b)
    p, q, back = got
    m = p // p.gcd(q) * q
    return back(-m if int(m.leading_coefficient()) < 0 else m)


def _integer_pair(num, den):
    """(p, q, back): integer FLINT polynomials with p/q = num/den and the map of such a polynomial to an expression;
    None outside the polynomials with rational coefficients in symbols."""
    try:
        R, (P, Q) = sring((num, den))
    except spy.PolynomialError:
        return None
    if not R.ngens or not (R.domain.is_ZZ or R.domain.is_QQ) or not all(s.is_Symbol for s in R.symbols):
        return None
    ctx = flint.fmpz_mpoly_ctx.get([f"v{i}" for i in range(R.ngens)], "lex")
    (cp, P), (cq, Q) = (A.clear_denoms() if R.domain.is_QQ else (1, A) for A in (P, Q))
    # P / Q = (cq p) / (cp q) in integers
    p, q = (ctx.from_dict({m: int(c) * int(s) for m, c in A.terms()}) for A, s in ((P, cq), (Q, cp)))

    def back(A):
        terms = {tuple(map(int, m)): R.domain.convert(int(c)) for m, c in A.to_dict().items()}
        return R.from_dict(terms).as_expr()

    return p, q, back


def size(e, sub=None, cap=None):
    """The number of nodes of `e` after the substitution `sub` {symbol: expression}, taken before it; the count ends
    above `cap`."""
    repl = {x: size(r) for x, r in (sub or {}).items()}
    n = 0
    for a in spy.preorder_traversal(e):
        n += repl.get(a, 1)
        if cap is not None and n > cap:
            break
    return n


def _split_in(e, gens):
    """(c, [(F, k)]) of factor_list(e, *gens) in the order of sympy, the factors free of `gens` in c; None if e is not a
    polynomial with rational coefficients in symbols."""
    num, den = e.as_numer_denom()
    if not den.is_Rational:
        return None
    lead, out = 1 / den, {}
    for arg in spy.Mul.make_args(num):
        if arg.is_Rational:
            lead *= arg
            continue
        base, k = arg.args if arg.is_Pow else (arg, spy.Integer(1))
        if not (k.is_Integer and base.is_polynomial()):
            return None
        P = spy.Poly(base, *gens)
        dom = P.domain
        rest = dom.symbols if dom.is_Poly else ()
        P = spy.Poly(base, *gens, *rest)
        if not (P.domain.is_ZZ or P.domain.is_QQ) or not all(g.is_Symbol for g in P.gens):
            return None
        c, facs = _flint_factors(P)
        lead *= c**k
        for F, j in facs:
            F = F.as_expr()
            if not F.has(*gens):
                lead *= F ** (j * k)
                continue
            F = spy.Poly(F, *gens, domain=dom)
            out[F] = out.get(F, 0) + int(j * k)
    return lead, [(F.as_expr(), k) for F, k in _sorted_factors(out.items(), "factor")]


def _split(e):
    """(c, {F: k}) with e = c prod F^k over Q, None if e is not such a product of polynomials in symbols."""
    if not e.free_symbols:
        return None
    lead, out = spy.Integer(1), {}
    for arg in spy.Mul.make_args(e):
        if arg.is_Rational:
            lead *= arg
            continue
        base, k = arg.args if arg.is_Pow else (arg, spy.Integer(1))
        if not (k.is_Integer and base.is_polynomial()):
            return None
        try:
            P = spy.Poly(base)
        except spy.GeneratorsNeeded:  # a constant once expanded
            return None
        if not (P.domain.is_ZZ or P.domain.is_QQ) or not all(g.is_Symbol for g in P.gens):
            return None
        c, facs = _flint_factors(P)
        lead *= c**k
        for F, j in facs:
            out[F] = out.get(F, 0) + int(j * k)
    return lead, out


def _flint_factors(P):
    """(c, [(F, k)]) with P = c prod F^k, each F primitive over Z, irreducible and of positive leading coefficient."""
    den, P = P.clear_denoms(convert=True)
    ctx = flint.fmpz_mpoly_ctx.get([f"v{i}" for i in range(len(P.gens))], "lex")
    lead, facs = ctx.from_dict({m: int(c) for m, c in P.terms()}).factor()
    lead, out = int(lead), []
    for f, k in facs:
        F, k = spy.Poly({m: int(c) for m, c in f.to_dict().items()}, *P.gens, domain="ZZ"), int(k)
        if F.LC() < 0:
            F, lead = -F, lead * (-1) ** k
        out.append((F, k))
    return spy.Rational(lead, int(den)), out
