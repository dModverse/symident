import sympy as spy

from symident.sym.factor import cancel, factor, factor_list

a, b, c = spy.symbols("a b c")


def test_factors_over_q():
    F, G = a * b - c, a**2 + b * c / 2
    lead, facs = factor_list(spy.expand(-3 * b * F**2 * G))
    assert dict(facs) == {b: 1, F: 2, spy.expand(2 * G): 1} and lead == -spy.Rational(3, 2)
    assert spy.expand(lead * spy.prod(f**k for f, k in facs) + 3 * b * F**2 * G) == 0
    q = factor(spy.expand(F**2 * G) / spy.expand(G * b * F))
    assert q == F / b


def test_expressions_outside_q_go_to_sympy():
    for e in (spy.exp(a) * b + b, a**2 - spy.sqrt(2) * a, spy.Integer(6)):
        assert factor(e) == spy.factor(e)
        assert factor_list(e) == spy.factor_list(e)
    # a sum that expands to a constant
    assert factor((a + 1) ** 2 - a**2 - 2 * a) == 1


def test_factors_in_some_symbols_are_those_of_sympy_in_the_same_order():
    for e in (
        a * (b * a - c) * (a**2 * c + b) / 2,
        spy.expand((a * b - c) * (a - b) ** 2 * (b + c) * (a**2 + b * c)),
        spy.expand((-2 * a * c + b) * (3 * a + b + 1)),
    ):
        for gens in ((a,), (a, b)):
            (lead, facs), (want, wanted) = factor_list(e, *gens), spy.factor_list(e, *gens)
            assert facs == wanted and spy.expand(lead - want) == 0


def test_a_quotient_in_lowest_terms_is_the_one_of_sympy():
    F, G = a * b - c / 3, a**2 + b * c / 2
    for e in (
        spy.expand(F * G) / spy.expand(-2 * F * (b + 1)),
        a / (b + c) - c / (a * (b + c)) + spy.Rational(1, 3),
        (a**2 - b**2) / (b - a),
        a / 2 + 1,
        spy.exp(a) * b / (a * b),
        a - a,
    ):
        assert cancel(e) == spy.cancel(e)
