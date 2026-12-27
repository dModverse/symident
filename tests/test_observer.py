"""Observer forms of linear units: the count of the fiber without the Taylor coefficients of the states."""

import subprocess
import sys

import pytest
import sympy

from symident.detection import observer
from symident.sym.msolve import MsolveMissingError, _msolve_binary


def _has_msolve():
    try:
        _msolve_binary()
    except MsolveMissingError:
        return False
    return True


pytestmark = pytest.mark.skipif(not _has_msolve(), reason="needs msolve")


def _part(f, g, ic):
    return {"segments": [{"f": f, "g": g, "ic": ic, "t": "0", "label": ""}]}


def test_an_exchange_of_two_rates_counts_two():
    coords = ["k1", "k2"]
    parts = [_part({"x1": "-k1*x1", "x2": "-k2*x2"}, {"y": "x1 + x2"}, {"x1": "1", "x2": "1"})]
    out = observer.run(parts, coords, True, 2)
    assert out["count"] == 2
    assert out["complete"]


def test_an_output_power_counts_every_root():
    coords = ["a", "k"]
    parts = [_part({"x": "-k*x"}, {"y": "x^2"}, {"x": "a"})]
    out = observer.run(parts, coords, True, 1)
    assert out["count"] == 2
    assert not out["complete"]


def test_a_conservation_column_counts_one():
    coords = ["k1", "k2"]
    parts = [_part({"x1": "-k1*x1 + k2*x2", "x2": "k1*x1 - k2*x2"}, {"y": "x1"}, {"x1": "1", "x2": "0"})]
    out = observer.run(parts, coords, True, 1)
    assert out["count"] == 1
    assert out["complete"] and out["cert"]["bound"] is not None


_PIVOT = {"x1": "-k1*x1", "x2": "-k2*x2", "w": "-c*w*(x1 + x2)"}


def test_the_cascade_counts_the_exchange_of_a_pivot_rate():
    coords = ["k1", "k2", "c"]
    parts = [_part(_PIVOT, {"y1": "x1 + x2", "y2": "w"}, {"x1": "1", "x2": "1", "w": "1"})]
    out = observer.run(parts, coords, True, 1)
    assert out["info"]["route"] == "cascade"
    assert out["count"] == 2
    assert not out["complete"]


def test_the_cascade_counts_one_where_the_start_breaks_the_exchange():
    coords = ["k1", "k2", "c", "a"]
    parts = [_part(_PIVOT, {"y1": "x1 + x2", "y2": "w"}, {"x1": "a", "x2": "1", "w": "1"})]
    out = observer.run(parts, coords, True, 1)
    assert out["count"] == 1
    # the replay over Q gives the bound of the verified count
    assert out["complete"] and out["cert"]["bound"] is not None


def test_the_cascade_gives_no_count_for_a_curve_of_points():
    coords = ["k1", "k2", "c", "s", "a"]
    parts = [_part(_PIVOT, {"y1": "s*(x1 + x2)", "y2": "w"}, {"x1": "a", "x2": "a", "w": "1"})]
    assert observer.run(parts, coords, True, 1) is None


def _toy_cascade(f, g, ic, coords):
    import random

    import sympy as spy

    from symident.detection import tower, work
    from symident.gfp import PRIMES

    units, _, _ = tower.segment_units([_part(f, g, ic)], coords, True)
    syms = [spy.Symbol(c) for c in coords]
    at = {s: 1000 + 7 * i for i, s in enumerate(syms)}
    meter = work.Meter("observer", 10**7, "terms")
    return observer._run_one(units[0], syms, len(coords), at, PRIMES[0], meter, [])[0], random.Random(1)


def test_the_scan_refuses_where_both_minors_vanish(monkeypatch):
    cas, rng = _toy_cascade(_PIVOT, {"y1": "x1 + x2", "y2": "w"}, {"x1": "1", "x2": "1", "w": "1"}, ["k1", "k2", "c"])
    rels = [r for r in observer._relations(cas) if observer._kappa_atoms(cas, r[0])]
    monkeypatch.setattr(observer, "_interp", lambda xs, ys, p: observer.flint.nmod_poly([], p))
    with pytest.raises(observer._CascadeError):
        observer._scan(cas, rels[0][0], rng)


def test_the_bound_of_a_linear_count_takes_every_row_of_the_characteristic_polynomial():
    from symident.detection import tower, work

    coords = ["k1", "k2"]
    parts = [_part({"x1": "-k1*x1", "x2": "-k2*x2"}, {"y": "x1"}, {"x1": "1", "x2": "1"})]
    units, ext, _ = tower.segment_units(parts, coords, True)
    LU = observer.LinearUnits(units, ext, work.Meter("observer", 10**7, "terms"))
    rows, degs, _, _ = LU.rows([0], [3, 5], observer.PRIMES[0])
    # one bound per row of the characteristic polynomial, the row the rank lacks included
    assert LU.units[0]["N"] == 2
    assert len(degs) == len(rows) + 1


def test_a_state_in_a_product_is_a_quotient():
    coords = ["s", "r", "k", "h", "a", "b", "d"]
    T = "(1 - (U + I1 + I2)/k)"
    f = {
        "U": f"-s*U*V + r*U*{T}",
        "I1": f"s*U*V - h*I1 + r*I1*{T}",
        "I2": f"h*I1 - a*I2 + r*I2*{T}",
        "V": "a*b*I2 - s*U*V - d*V",
    }
    parts = [_part(f, {"y": "U + I1 + I2"}, {"U": "1", "I1": "0", "I2": "0", "V": "3"})]
    out = observer.run(parts, coords, True, 1)
    assert ("quotient", "V") in out["cascade"]["branches"][0]["steps"]
    assert out["count"] == 2


def test_two_exponentials_are_counted_by_elimination():
    coords = ["t1", "t2", "k", "q", "s"]
    f = {"e1": "-e1/t1", "e2": "-e2/t2", "r": "-k*r*(1 - e1)*e2 + q*p", "p": "k*r*(1 - e1)*e2 - q*p"}
    parts = [_part(f, {"y": "s*p"}, {"e1": "1", "e2": "1", "r": "1", "p": "0"})]
    out = observer.run(parts, coords, True, 1)
    assert out["cascade"]["branches"][0]["pivots"] == ["e1", "e2"]
    assert out["count"] == 2


def test_the_terms_of_a_right_hand_side_in_many_states_are_read_without_recursion():
    st = sympy.symbols("x0:1200")
    a = sympy.Symbol("a")
    got = dict(observer._poly_mod(a * st[0] * st[5] ** 2 + 3 * st[1199] + a**2, st, {a: 2}, 101))
    assert got[tuple(2 if i == 5 else int(i == 0) for i in range(1200))] == 2
    assert got[tuple(int(i == 1199) for i in range(1200))] == 3
    assert got[(0,) * 1200] == 4
    assert observer._terms(a * st[0] * st[5] ** 2, st)[tuple(2 if i == 5 else int(i == 0) for i in range(1200))] == a


def test_a_reduction_past_the_entry_cap_refuses_instead_of_allocating():
    rows = [{((0, k),): 1} for k in range(1, 4)]
    with observer.work.local_caps(batch_entries=4), pytest.raises(observer._CapError):
        observer._reduce_rows(rows, 101)


@pytest.mark.skipif(sys.platform != "linux", reason="reads /proc and sets RLIMIT_AS")
def test_a_process_near_its_address_space_limit_is_told_so():
    code = (
        "import os, resource\n"
        "from symident.detection import work\n"
        "used = int(open('/proc/self/statm').read().split()[0]) * os.sysconf('SC_PAGE_SIZE')\n"
        "assert not work.address_space_low()\n"
        "resource.setrlimit(resource.RLIMIT_AS, (int(used / 0.95), resource.getrlimit(resource.RLIMIT_AS)[1]))\n"
        "assert work.address_space_low()\n"
    )
    subprocess.run([sys.executable, "-c", code], check=True)


def test_the_cascade_refuses_near_the_address_space_limit(monkeypatch):
    monkeypatch.setattr(observer.work, "address_space_low", lambda share=0.9: True)
    T = observer._Poly(2, observer.work.unlimited())
    with pytest.raises(observer._CapError):
        T.spend(T.of({((0, 1),): 1}))


def test_a_constant_in_a_later_output_joins_the_linear_forms():
    parts = [_part({"x1": "-k1*x1"}, {"y1": "x1", "y2": "x1 + k2"}, {"x1": "1"})]
    out = observer.run(parts, ["k1", "k2"], True, 1)
    assert out["count"] == 1 and out["complete"]


def test_a_substitution_past_the_cap_of_one_step_keeps_the_unknown_and_the_row_that_fixes_it():
    from symident.detection import work

    p = 101
    # v3 = v0 + v1 and v2 v3^2 - 1
    rows = [{((3, 1),): 1, ((0, 1),): 100, ((1, 1),): 100}, {((2, 1), (3, 2)): 1, (): 100}]
    (row,) = observer._substitute(rows, 3, p)
    assert row == {((0, 2), (2, 1)): 1, ((0, 1), (1, 1), (2, 1)): 2, ((1, 2), (2, 1)): 1, (): 100}
    with work.local_caps(observer_step=2):
        assert observer._substitute(rows, 3, p) == rows


def test_the_bound_on_the_products_of_a_substitution_holds_the_terms_of_the_powers():
    import flint

    from symident.detection import work

    R = flint.fmpz_mpoly_ctx.get(("x", "y", "z"), "lex")
    x, y, z = R.gens()
    P = x**5 + y**7 + z + 1
    for e in range(1, 5):
        assert len(P**e) == work.power_terms(4, e) <= work.substitution_products([e], 4)
