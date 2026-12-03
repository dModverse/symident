"""The stage tower: conditions alone, pins passed on, claims tested over Q."""

from fractions import Fraction

import pytest
import sympy as spy

from symident.detection import discrete, tower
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


def _units(parts, coords):
    return [discrete.Series([p], coords, True) for p in parts]


def test_a_coordinate_of_one_condition_is_a_pin_of_the_next():
    coords = ["a", "k", "p"]
    parts = [
        _part({"x": "-k*x"}, {"y": "x"}, {"x": "a"}),
        _part({"x": "-k*x + p*x^2"}, {"y": "x"}, {"x": "1"}),
    ]
    out = tower.run(_units(parts, coords), coords, True, [])
    assert out["pinned"] == [0, 1, 2]
    assert out["accepted"] == [0, 1, 2]
    assert out["bound"] is not None and out["bound"] < 1e-6
    last = out["claims"][-1]
    assert last["unit"] == 1 and coords.index("k") in last["pins"]


def test_a_start_with_a_denominator_is_staged_with_the_denominator_in_the_saturation():
    coords = ["a", "k"]
    parts = [_part({"x": "-k*x"}, {"y": "x"}, {"x": "a/(1 + k)"})]
    units = _units(parts, coords)
    assert tower.applies(units[0]) is None
    out = tower.run(units, coords, True, [])
    assert out["pinned"] == [0, 1] and out["accepted"] == [0, 1]
    assert out["bound"] is not None and out["bound"] < 1e-6


def test_a_coordinate_read_at_a_higher_order_is_staged():
    coords = ["c", "k"]
    parts = [_part({"x": "-k*x + z", "z": "c*w", "w": "x"}, {"y": "x"}, {"x": "1", "z": "0", "w": "0"})]
    out = tower.run(_units(parts, coords), coords, True, [])
    assert out["pinned"] == [0, 1]
    assert out["accepted"] == [0, 1]


def test_a_scaling_leaves_the_coordinates_open():
    coords = ["a", "c", "k"]
    parts = [_part({"x": "-k*x"}, {"y": "c*x"}, {"x": "a"})]
    out = tower.run(_units(parts, coords), coords, True, [])
    assert coords.index("k") in out["pinned"]
    assert len(out["pinned"]) < 3 and out["bound"] is None


def _test_claim(f, ic, coords, values, claimed, cut=None, order=1):
    """The test over Q of a claim on the whole system of one condition, with `cut` {coordinate: value}."""
    unit = tower._Unit(discrete.Series([_part(f, {"y": "x"}, ic)], coords, True), order, True)
    pt = {spy.Symbol(x): spy.Integer(v) for x, v in zip(coords, values)}
    val = {i: Fraction(v) for i, v in enumerate(values)}
    cut = {coords.index(x): v for x, v in (cut or {}).items()}
    claim = {
        "E": list(range(len(unit.raw(pt, 0)))) + [("c", v) for v in cut],
        "pinned": [coords.index(claimed)],
        "pins": [],
        "cut": cut,
    }
    return tower._test_q(unit, pt, val, claim)


def test_the_test_over_q_accepts_a_true_claim():
    assert _test_claim({"x": "-k*x"}, {"x": "a"}, ["a", "k"], [3, 5], "k")


def test_the_test_over_q_rejects_two_values():
    assert not _test_claim({"x": "-k^2*x"}, {"x": "1"}, ["k"], [3], "k")


def test_the_test_over_q_rejects_infinitely_many_points():
    assert not _test_claim({"x": "-k*x"}, {"x": "a*c"}, ["a", "c", "k"], [3, 7, 5], "a")


def test_the_test_over_q_rejects_one_value_other_than_the_point():
    assert not _test_claim({"x": "-k*x"}, {"x": "a*c"}, ["a", "c", "k"], [3, 7, 5], "a", cut={"c": 11})


def test_the_first_segment_of_a_condition_with_events_is_a_unit():
    seg = {"f": {"x": "-k*x + p*x^2"}, "g": {"y": "x"}, "ic": {"x": "a"}, "t": "0", "label": ""}
    ev = dict(seg, t="5", events=[{"var": "x", "value": "1", "method": "replace"}])
    coords = ["a", "k", "p"]
    parts = [{"segments": [seg, ev]}]
    out = discrete._tower(parts, coords, discrete.Series(parts, coords, True), True, [], [], {})
    assert out["complete"] and out["accepted"] == [0, 1, 2]


def _step(f, ic, t, coords):
    seg = {"f": f, "g": {"y": "x"}, "ic": ic, "t": "0", "label": ""}
    ev = dict(seg, t=t, events=[{"var": "u", "value": "1", "method": "replace"}])
    parts = [{"segments": [seg, ev]}]
    return discrete._tower(parts, coords, discrete.Series(parts, coords, True), True, [], [], {})


def test_a_start_after_an_event_that_is_not_known_rests_on_the_premise():
    out = _step({"x": "-k*x + q*u", "u": "0"}, {"x": "a", "u": "0"}, "5", ["a", "k", "q"])
    assert out["complete"] and out["premise"]


def test_a_state_at_rest_before_an_event_keeps_a_known_start():
    out = _step({"x": "-k*x*u", "u": "0"}, {"x": "a", "u": "0"}, "5", ["a", "k"])
    assert out["complete"] and not out["premise"]


def test_the_time_of_an_event_is_pinned_by_the_jump_of_the_output():
    out = _step({"x": "-k*x + q*u", "u": "0"}, {"x": "a", "u": "0"}, "tau", ["a", "k", "q", "tau"])
    assert out["jumps"] == ["tau"] and out["complete"]


def test_the_calls_of_msolve_of_the_stage_tower_share_one_budget():
    from symident.detection import work

    coords = ["k", "q"]
    parts = [_part({"x": "-k*x - k*q*x^2"}, {"y": "x"}, {"x": "1"})]
    assert tower.run(_units(parts, coords), coords, True, [])["bound"] is not None
    limits = []
    with work.caps(tower_work=1):
        out = tower.run(_units(parts, coords), coords, True, limits)
    assert out["bound"] is None
    assert any("tower_work" in x for x in limits)


def test_events_are_outside_the_count_by_stages():
    seg = {"f": {"x": "-k*x"}, "g": {"y": "x"}, "ic": {"x": "a"}, "t": "0", "label": ""}
    ev = dict(seg, t="tau", events=[{"var": "x", "value": "1", "method": "add"}])
    series = discrete.Series([{"segments": [seg, ev]}], ["a", "k", "tau"], True)
    assert "events" in tower.applies(series)


def test_a_coordinate_fixed_by_a_few_equations_gets_a_block_of_those():
    p = discrete.PRIMES[0]
    eqs = [
        {((0, 1), (2, 1)): 1, (): -6},
        {((2, 1),): 1, (): -2},
        {((0, 1),): 1, ((1, 1),): 1, ((3, 1),): 1, (): -9},
    ]
    beq = [(P, frozenset([j])) for j, P in enumerate(eqs)]
    tv = {0: 3, 1: 1, 2: 2, 3: 5}
    blocks = tower._local_blocks(beq, {0, 1, 2, 3}, tv, {0, 1}, 2, p)
    assert blocks[0] == (beq[:2], {0, 2})


def test_a_unit_past_the_terms_is_not_built_at_higher_orders(monkeypatch):
    from symident import state

    built = []
    init = tower._Unit.__init__

    def counted(self, series, order, positive):
        built.append(order)
        init(self, series, order, positive)

    monkeypatch.setattr(tower._Unit, "__init__", counted)
    coords = ["k", "q"]
    parts = [_part({"x": "-k*x - k*q*x^2"}, {"y": "x"}, {"x": "1"})]
    limits = []
    with state.switches(FIBER_TERMS=1):
        out = tower.run(_units(parts, coords), coords, True, limits)
    assert built == [1] and out["bound"] is None
    assert any("more terms than a count takes" in x for x in limits)
