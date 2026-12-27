"""Antiderivatives of rational functions by partial fractions over Q, and first integrals from them."""

import math

import sympy as spy

from ..errors import SYMPY_FAILS, LimitError, sympy_fail
from .factor import cancel, factor_list
from .invariants import Products, _Frac, _lie_vanishes, _NotRationalError, expression, primitive, root_fraction
from .parse import _make_local_parse

# term products of the linear system of one partial fraction decomposition
QUADRATURE_WORK = 10**6


def _coefficients(P, i):
    """{k: coefficient of x_i^k} of the flint polynomial P."""
    by = {}
    for m, a in P.to_dict().items():
        by.setdefault(m[i], {})[m[:i] + (0,) + m[i + 1 :]] = a
    return {k: P.context().from_dict(d) for k, d in by.items()}


def _solved(M, meter):
    """The solution (numerators, common denominator) of the augmented square system M by fraction-free elimination,
    None when singular."""
    n = len(M)
    R = M[0][0].context()
    prev = R.constant(1)
    for k in range(n):
        piv = min((r for r in range(k, n) if not M[r][k].is_zero()), key=lambda r: len(M[r][k]), default=None)
        if piv is None:
            return None
        M[k], M[piv] = M[piv], M[k]
        for r in range(n):
            if r == k:
                continue
            for j in range(k + 1, n + 1):
                meter.spend(len(M[k][k]) * len(M[r][j]) + len(M[r][k]) * len(M[k][j]))
                M[r][j] = (M[k][k] * M[r][j] - M[r][k] * M[k][j]) / prev
            M[r][k] = R.constant(0)
        prev = M[k][k]
    # the diagonal entries of the reduced matrix equal the last pivot
    return [M[k][n] for k in range(n)], prev


def rational_terms(e, v, cap=QUADRATURE_WORK):
    """The antiderivative of the rational function `e` in the symbol `v` as (rational part, [(c, f)], [(c, f)]), the sum
    of c log(f) over the first list and of c times the antiderivative of 1/f, f quadratic, over the second.

    None where a term has another form: an irreducible factor of the denominator of degree above 2 whose numerator is
    no multiple of the derivative, or a repeated one of degree 2 of that kind. LimitError past `cap` term products."""
    names = sorted({s.name for s in e.free_symbols} | {v.name})
    F, syms = _Frac(names), [spy.Symbol(n) for n in names]
    i, meter = names.index(v.name), Products(cap, "partial fractions")
    try:
        num, den = F.of(e.xreplace({s: spy.Symbol(s.name) for s in e.free_symbols}))
    except _NotRationalError:
        return None
    g = num.gcd(den)
    num, den = num / g, den / g
    moved = [(primitive(f), int(k)) for f, k in den.factor()[1] if f.degrees()[i] > 0]
    D = F.one
    for f, k in moved:
        for _ in range(k):
            meter.spend(len(D) * len(f))
            D = D * f
    lead = den / D
    dn, dd = num.degrees()[i], D.degrees()[i]
    x = F.gens[i]
    # e lead = sum_k p_k v^k + sum over the powers f^k of (sum_l n_l v^l) / f^k, times D a square linear system
    parts = [(None, k, 0) for k in range(dn - dd + 1)]
    parts += [(f, k, l) for f, m in moved for k in range(1, m + 1) for l in range(f.degrees()[i])]
    basis = []
    for f, k, l in parts:
        B = D
        if f is not None:
            for _ in range(k):
                B = B / f
        basis.append(_coefficients(B * x ** (k if f is None else l), i))
    n, rhs = len(parts), _coefficients(num, i)
    got = _solved([[b.get(r, F.zero) for b in basis] + [rhs.get(r, F.zero)] for r in range(n)], meter) if n else None
    if got is None:
        return (spy.Integer(0), [], []) if num.is_zero() else None
    sol, last = got
    last = last * lead

    def value(a, b=F.one):
        # a / (b last) reduced
        b = b * last
        g = a.gcd(b)
        a, b = a / g, b / g
        return expression(a, syms) / expression(b, syms)

    const, rest, logs, quads = F.R.constant, spy.Integer(0), [], []
    w = syms[i]
    by = {}
    for (f, k, l), s in zip(parts, sol):
        if f is None:
            rest += value(s, const(k + 1)) * w ** (k + 1)
        else:
            by.setdefault((k, str(f)), (f, {}))[1][l] = s
    for (k, _), (f, n) in by.items():
        d, a, fs = f.degrees()[i], _coefficients(f, i), expression(f, syms)
        zero = F.zero
        # the numerator as c f' plus a rest
        c, cd = n[d - 1], a[d] * const(d)
        left = [n[l] * cd - c * const(l + 1) * a.get(l + 1, zero) for l in range(d - 1)]
        if any(not x.is_zero() for x in left) and (d > 2 or k > 1):
            return None
        if not c.is_zero():
            if k == 1:
                logs.append((value(c, cd), fs))
            else:
                rest -= value(c, cd * const(k - 1)) / fs ** (k - 1)
        if d == 2 and not left[0].is_zero():
            quads.append((value(left[0], cd), fs))
    return rest, logs, quads


def _root(D):
    """(k, r) with D = k r^2, r free of roots and k without a square factor."""
    k, facs = factor_list(D)
    s, sq = spy.sqrt(abs(k.p) * k.q).as_coeff_Mul()
    k, r = spy.sign(k) * sq**2, s / k.q
    for f, m in facs:
        r *= f ** (m // 2)
        k *= f ** (m % 2)
    return k, r


def _discriminant(f, v):
    """(D, f') of the quadratic f in v."""
    a, b, c = spy.Poly(f, v).all_coeffs()
    return spy.expand(b**2 - 4 * a * c), 2 * a * v + b


def quadratic_integral(f, v):
    """The antiderivative of 1/f, f quadratic in v and irreducible: an arc tangent for a negative number as the
    discriminant up to a square, else a logarithm of a quotient."""
    D, u = _discriminant(f, v)
    k, r = _root(D)
    if k.is_number and k < 0:
        s = spy.sqrt(-k) * r
        return 2 / s * spy.atan(spy.expand(u / r) / spy.sqrt(-k))
    s = spy.sqrt(k) * r
    return spy.log((u - s) / (u + s)) / s


def integral(e, v):
    """The antiderivative of the rational function `e` in `v` as an expression, None where rational_terms() has none."""
    got = rational_terms(e, v)
    if got is None:
        return None
    rest, logs, quads = got
    return rest + sum(c * spy.log(f) for c, f in logs) + sum(c * quadratic_integral(f, v) for c, f in quads)


def _multiples(cs, fs):
    """(integers n, t) with n_k = t c_k, coprime, for the exponents c of the factors f; None where the quotients are no
    numbers."""
    q = [cancel(c / cs[0]) for c in cs]
    if not all(x.is_Rational for x in q):
        return None
    L = math.lcm(*[int(x.q) for x in q])
    n = [int(x * L) for x in q]
    g = math.gcd(*n)
    # a factor that can vanish belongs in the numerator
    if sum(x for x, f in zip(n, fs) if f.is_Add) < 0:
        g = -g
    return [x // g for x in n], cancel(spy.Rational(L, g) / cs[0])


def common_integral(a, b):
    """An invariant of dv/dt = 1/a'(v), dw/dt = 1/b'(w): a function of A(v) - B(w), `a` and `b` pairs (variable,
    rational_terms).

    Rational where the exponents of the logarithms are commensurable, or where the two terms are antiderivatives of
    inverse quadratics with equal residues up to the sign; there it is the quotient of the addition theorem of tanh."""
    (v, (Ra, La, Qa)), (w, (Rb, Lb, Qb)) = a, b
    rest = cancel(Ra - Rb)
    logs = La + [(-c, f) for c, f in Lb]
    quads = [(c, f, v) for c, f in Qa] + [(-c, f, w) for c, f in Qb]
    if not quads and not logs:
        return rest
    if not quads:
        got = _multiples(*zip(*logs))
        if got is not None:
            n, t = got
            return spy.Mul(*[f**k for k, (_, f) in zip(n, logs)]) * spy.exp(cancel(rest * t))
    if not logs and rest == 0 and len(Qa) == len(Qb) == 1:
        (ea, fa), (eb, fb) = Qa[0], Qb[0]
        (Da, ua), (Db, ub) = _discriminant(fa, v), _discriminant(fb, w)
        # a negative number as the discriminant gives arc tangents, which are defined on the whole line
        if not (_root(Da)[0].is_negative and _root(Da)[0].is_number) and cancel(ea**2 * Db - eb**2 * Da) == 0:
            ub = ub * ea / eb
            return cancel((ua * ub - Da) / (ua - ub))
    total = rest + sum(c * spy.log(f) for c, f in logs) + sum(c * quadratic_integral(f, x) for c, f, x in quads)
    return spy.exp(total) if total.has(spy.log) else total


def _power_integral(e, v):
    """The antiderivative of (a v + b)^r p(v), p a polynomial in v and r no integer, None for another integrand."""
    root = [x for x in spy.Mul.make_args(e) if x.is_Pow and x.exp.is_Rational and not x.exp.is_Integer and x.has(v)]
    if len(root) != 1 or not root[0].base.is_polynomial(v) or spy.degree(root[0].base, v) != 1:
        return None
    base, r = root[0].args
    rest = e / root[0]
    if not rest.is_polynomial(v):
        return None
    a, b = spy.Poly(base, v).all_coeffs()
    t = spy.Dummy("t")
    P = spy.Poly(spy.expand(rest.xreplace({v: (t - b) / a})), t)
    return sum(cancel(c) * base ** (r + m + 1) / (r + m + 1) for (m,), c in P.terms()) / a


def integrating_factor_integral(Mstr, xi1, xi2, z1, z2):
    """First integral by quadrature from a 2D integrating factor, or None if not evaluated or X(I) = 0 not proven."""
    _, parse = _make_local_parse([str(Mstr), str(xi1), str(xi2), str(z1), str(z2)])
    try:
        M, f1, f2 = parse(str(Mstr)), parse(str(xi1)), parse(str(xi2))
        s1, s2 = spy.Symbol(str(z1)), spy.Symbol(str(z2))

        def quad(e, v):
            return integral(e, v) if e.is_rational_function(v) else _power_integral(e, v)

        F = quad(M * f2, s1)
        if F is None:
            return None
        rest = _free_of(-M * f1 - spy.diff(F, s2), s1)
        phi = None if rest is None else quad(rest, s2)
        if phi is None:
            return None
        I = F + phi
        return str(I) if _lie_vanishes(I, {s1.name: f1, s2.name: f2}) else None
    except LimitError:
        raise
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return None


def _free_of(e, v):
    """`e` in lowest terms where that is free of the symbol `v`, None otherwise; a square root counts as a symbol."""
    got = root_fraction(e)
    if got is None:
        return None
    n, d, syms, back = got
    g = n.gcd(d)
    out = expression(n / g, syms) / expression(d / g, syms)
    return None if out.has(v) else out.xreplace(back)
