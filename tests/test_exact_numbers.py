"""Decimal literals denote the fractions they write, wherever an expression enters."""

from fractions import Fraction

import pytest

import symident as si
from symident.detection.conditions import at_time
from symident.errors import InputError
from symident.rexpr import exact_numbers
from symident.rjson import kwargs_of


def test_decimal_literals_become_fractions_and_names_stay():
    assert exact_numbers("1.4*x/(7/5)") == "(7/5)*x/(7/5)"
    assert exact_numbers("k*1.8704e-8 + 5e-5") == "k*(1169/62500000000) + (1/20000)"
    assert exact_numbers("x^1.5 + 2.0 + .5 + 1E3") == "x^(3/2) + 2 + (1/2) + 1000"
    assert exact_numbers("v1_2.5 + x1e2 + a.b") == "v1_2.5 + x1e2 + a.b"


def test_the_detection_holds_the_model_with_every_number_exact():
    m = si.Model(
        {"x": "-0.5*k*x"},
        {"y": "1.25*s*x"},
        trafo={"x": 0.1},
        conditions={"rows": ["a", "b"], "cols": {"k": [0.1, "0.2"]}},
        events=[{"var": "x", "time": "1799.99", "value": 0.1, "method": "replace"}],
    )
    m.odes["x"] = "-0.25*k*x"
    r = si.detect(m)
    assert r.model.odes == {"x": "-(1/4)*k*x"}
    assert r.model.observables == {"y": "(5/4)*s*x"}
    assert r.model.trafo == {"x": "(1/10)"}
    assert (r.model.events[0]["time"], r.model.events[0]["value"]) == ("(179999/100)", "(1/10)")
    assert r.model.conditions["cols"]["k"] == [Fraction(1, 10), Fraction(1, 5)]
    assert m.trafo == {"x": 0.1} and m.odes == {"x": "-0.25*k*x"}


def test_the_r_entry_reads_numbers_given_as_strings_exactly():
    kw = kwargs_of({"f": {"x": "-k*x"}, "g": {"y": "x"}, "conditions": {"rows": ["a"], "cols": {"k": ["0.1"]}}})
    assert kw["conditions"]["cols"]["k"] == [Fraction(1, 10)]


def test_a_stoichiometry_is_exact_and_holds_numbers_only():
    for S in ([["-0.5", "0.5"]], [[-0.5, 0.5]], [["-1/2", "1/2"]]):
        m = si.Model(reactions={"species": ["A", "B"], "stoichiometry": S, "rates": ["k*A"]}, observables={"y": "B"})
        assert m.odes == {"A": "-(1/2)*(k*A)", "B": "+(1/2)*(k*A)"}
        assert m.reactions["smatrix"] == [[Fraction(-1, 2), Fraction(1, 2)]]
    with pytest.raises(InputError):
        si.Model(reactions={"species": ["A"], "stoichiometry": [["k"]], "rates": ["k*A"]}, observables={"y": "A"})


def test_clock_readings_are_exact():
    assert at_time("sin(time)", 0.3) == "sin((3/10))"


def test_a_decimal_factor_and_its_fraction_give_the_same_result():
    def rank(c):
        return si.detect(si.Model({"x": f"-{c}*k*x"}, {"y": "s*x"}, trafo={"x": "x0"})).rank

    assert rank("0.5") == rank("1/2")
