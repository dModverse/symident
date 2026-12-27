import pytest

from symident.sym.msolve import _interior_empty, _lex_points

P = 1518500183


def poly(*terms):
    """A polynomial in two variables as {exponents: coefficient}."""
    return {m: c % P for m, c in terms}


@pytest.mark.parametrize("quick", [True, False])
def test_a_system_whose_zeros_all_lie_on_a_coordinate_plane_has_an_empty_interior(quick):
    polys = [poly(((1, 1), 1)), poly(((1, 0), 1), ((0, 0), -1))]
    assert _interior_empty(polys, [0, 1], P, quick) is True


@pytest.mark.parametrize("quick", [True, False])
def test_a_system_with_a_zero_off_the_coordinate_planes_has_an_interior(quick):
    polys = [poly(((1, 1), 1), ((0, 0), -2)), poly(((1, 0), 1), ((0, 0), -1))]
    assert _interior_empty(polys, [0, 1], P, quick) is False


@pytest.mark.parametrize("quick", [True, False])
def test_a_monomial_factor_does_not_hide_an_interior_zero(quick):
    polys = [poly(((2, 1), 1), ((1, 0), -2)), poly(((1, 0), 1), ((0, 0), -1))]
    assert _interior_empty(polys, [0, 1], P, quick) is False


def test_the_lex_points_are_the_zeros_off_the_coordinate_planes():
    inv = pow(2, P - 2, P), pow(3, P - 2, P)
    polys = [poly(((3, 0), 1), ((2, 0), -5), ((1, 0), 6)), poly(((1, 1), 1), ((0, 0), -1))]
    assert sorted(tuple(pt[i] for i in (0, 1)) for pt in _lex_points(polys, [0, 1], P)) == [(2, inv[0]), (3, inv[1])]


def test_lex_points_leave_a_curve_of_zeros_to_msolve():
    polys = [poly(((1, 1), 1), ((0, 0), -1))]
    assert _lex_points(polys + [poly(((1, 1), 2), ((0, 0), -2))], [0, 1], P) is None


def test_lex_points_of_a_system_without_interior_zeros_are_empty():
    polys = [poly(((1, 1), 1)), poly(((1, 0), 1), ((0, 0), -1))]
    assert _lex_points(polys, [0, 1], P) == []
