"""Exact proofs: the identities of a lifted field cancel over Q, one equation at a time."""

import pytest

import symident as si
from symident.gfp import PRIMES
from symident.sym.exact import (
    certify,
    event_identities,
    initial_identities,
    initial_lift,
    output_identities,
    regime_identities,
)

REGIME = {"f": ["x = -k*x + b", "z = c*x - d*z"], "g": ["y = s*z"]}
# a scaling of the regime, lifted onto the states
SCALE = {"x": "x", "z": "z", "b": "b", "c": "0", "s": "-s"}


def test_a_symmetry_and_its_lift_pass():
    assert certify(regime_identities(REGIME, SCALE))["ok"] is True
    assert certify(initial_identities(["x = x0", "z = 0"], dict(SCALE, x0="x0")))["ok"] is True
    ev = [{"var": "x", "method": "add", "value": "u"}]
    assert certify(event_identities(ev, dict(SCALE, u="u"), dict(SCALE, u="u"), ["x", "z"]))["ok"] is True


def test_the_initial_lift_reads_the_start_on_the_states():
    lift = initial_lift({"T": "T", "k1": "-k1", "k2": "k1"}, ["A = T - B", "B = B"], ["A", "B"])
    assert lift == {"T": "T", "k1": "-k1", "k2": "k1", "A": "A + B"}
    assert initial_lift(SCALE, ["x = x0", "z = 0"], ["x", "z"]) is None


def test_an_identity_with_a_root_cancels_by_the_relation_of_the_root():
    import sympy as spy

    from symident.sym.exact import _zero

    a, b = spy.symbols("a b", positive=True)
    root = spy.sqrt(a**2 + b / (a + 1))
    assert _zero((a + root) * (a - root) + b / (a + 1)) is True
    assert _zero(root - a) is not True


def test_the_initial_lift_leaves_a_large_radical_start_unsolved(monkeypatch):
    import sympy as spy

    from symident.sym import exact

    def solve(*a, **k):
        raise AssertionError("solved")

    monkeypatch.setattr(exact.spy, "solve", solve)
    root = "sqrt(" + " + ".join(f"k{i}*T^{i}" for i in range(1, 40)) + ")"
    assert spy.count_ops(spy.sympify(root)) > exact.RADICAL_SOLVE_CAP
    assert initial_lift({"T": "T", "k1": "-k1"}, [f"A = {root}"], ["A"]) is None


def test_a_wrong_field_fails_with_the_identity_named():
    wrong = dict(SCALE, s="s")
    out = certify(regime_identities(REGIME, wrong))
    assert out["ok"] is False and "Y(" in out["why"]
    ev = [{"var": "x", "method": "add", "value": "u"}]
    assert certify(event_identities(ev, SCALE, SCALE, ["x", "z"]))["ok"] is False


def test_closed_forms_reach_the_exact_level():
    # the general direction needs a different lift in each condition
    m = si.Model(
        {"x1": "kb + kin*u - (k1 + kl)*x1", "x2": "k1*x1 - k2*x2"},
        {"y": "s*x2"},
        trafo={"x1": "D", "x2": "0"},
        conditions={"rows": ["a", "b"], "cols": {"u": [1, 2]}},
    )
    r = si.detect(m, reconstruct=True)
    assert [s.level for s in r.symmetries] == ["exact", "exact"]
    assert r.info["rank_proof"] == "proven symmetries"


def test_a_multiple_of_the_closed_form_is_lifted():
    # the closed form is normalized on one coordinate; only a multiple of it is a field
    r = si.detect(si.Model({"x1": "-x2", "x2": "x1"}, {"y": "x1^2 + x2^2"}), reconstruct=True)
    (s,) = r.symmetries
    assert s.level == "exact" and set(s.state_components) == {"x1", "x2"}
    assert r.info["rank_proof"] == "proven symmetries" and r.info["proof"] == []


def test_a_start_at_rest_proves_directions_through_the_constant_output():
    r = si.detect(si.Model({"x": "k1 - k2*x"}, {"y": "x"}, trafo={"x": "k1/k2"}), reconstruct=True)
    assert [s.level for s in r.symmetries] == ["exact"]
    assert r.info["rank_proof"] == "proven symmetries"


def test_a_conserved_output_proves_the_rates_it_hides():
    r = si.detect(si.Model({"A": "-k1*A + k2*B", "B": "k1*A - k2*B"}, {"y": "A + B"}), reconstruct=True)
    assert {s.level for s in r.symmetries} == {"exact"} and len(r.symmetries) == 3


def test_initial_values_set_by_a_trafo_give_the_state_components():
    # A starts at T - B or r*B: T and r are no initial values, the lift solves for them
    for trafo, xi_a in (({"A": "T - B"}, "A + B"), ({"A": "r*B"}, "-A - B")):
        m = si.Model({"A": "-k1*A + k2*B", "B": "k1*A - k2*B"}, {"y": "s*B"}, trafo=trafo)
        r = si.detect(m, reconstruct=True)
        assert [s.level for s in r.symmetries] == ["exact", "exact"]
        assert r.symmetries[1].state_components == {"A": xi_a}


def test_output_identities_refute_a_wrong_direction():
    rg = {"f": ["x = k1 - k2*x"], "g": ["y = x"]}
    assert certify(output_identities(rg, ["x = k1/k2"], {"k1": "k1", "k2": "k2"}))["ok"] is True
    assert certify(output_identities(rg, ["x = k1/k2"], {"k1": "k1"}))["ok"] is False
    # away from rest the output is not a polynomial in t
    assert output_identities(rg, ["x = 0"], {"k1": "k1"}) is None


def test_directions_of_a_resting_start_are_exact_at_a_rational_rest():
    # a direction of the resting start only is decided exactly by the resting output
    m = si.Model(
        {"x1": "kb + kin*u - (k1 + kl)*x1", "x2": "k1*x1 - k2*x2"},
        {"y": "s*x2"},
        conditions={"rows": ["a", "b"], "cols": {"u": [1, 2]}},
    )
    r = si.detect(m, reconstruct=True, equilibrate=True)
    assert {s.level for s in r.symmetries} == {"exact"} and r.info["proof"] == []
    r = si.detect(si.Model({"x": "b - a*x"}, {"y": "s*x"}), reconstruct=True, equilibrate=True)
    assert {s.level for s in r.symmetries} == {"exact"}


def test_pi_in_a_resting_model_is_proven():
    r = si.detect(si.Model({"x": "pi*k - d*x"}, {"y": "s*x"}), reconstruct=True, equilibrate=True)
    assert {s.level for s in r.symmetries} == {"exact"} and r.info["proof"] == []


def test_a_held_moiety_pivot_rests_at_its_parameter():
    # the resting output and the resting subsystem take the pivot as a parameter
    pair = {"species": ["A", "B"], "smatrix": [[-1, 1], [1, -1]], "rates": ["k1*A", "k2*B"]}
    r = si.detect(si.Model(reactions=pair, observables={"Aobs": "alpha*A"}), reconstruct=True, equilibrate=True)
    assert {s.level for s in r.symmetries} == {"exact"} and r.info["rank_proof"] == "proven symmetries"
    net = {
        "species": ["A", "B", "C"],
        "smatrix": [[-1, 1, 0], [1, -1, 0], [0, 0, -1]],
        "rates": ["k1*A", "k2*B", "kc*C"],
    }
    m = si.Model(
        reactions=net,
        observables={"Aobs": "alpha*A", "Cobs": "s*C"},
        events=[{"var": "C", "time": 5, "value": "1", "method": "add"}],
    )
    r = si.detect(m, reconstruct=True, equilibrate=True)
    assert {s.level for s in r.symmetries} == {"exact"} and r.info["proof"] == []


def test_parameters_of_unobserved_or_vanishing_states_are_exact():
    # a parameter of a state that no observable of the same condition sees
    m = si.Model(
        {"A": "-k*A", "B": "-q*B"},
        [{"yA": "A"}, {"yB": "B"}],
        conditions={"rows": ["elisa", "wb"], "cols": {"q": ["q1", "q2"]}},
    )
    assert [s.level for s in si.detect(m, reconstruct=True).symmetries] == ["exact"]
    # parameters that act only through a state that starts and stays at zero
    m = si.Model(
        {"x1": "-k1*x1", "x2": "k1*x1 - k2*x2 + a*x3", "x3": "-k3*x3"},
        {"y": "x2"},
        trafo={"x1": "1", "x2": "0", "x3": "0"},
    )
    r = si.detect(m, reconstruct=True)
    assert {s.level for s in r.symmetries} == {"exact"} and r.info["rank_proof"] == "proven symmetries"


def test_a_start_event_is_part_of_the_initial_value():
    # a start event is composed into the initial value the lift has to match
    m = si.Model(
        {"A": "-k*A"},
        {"y": "s*A"},
        conditions={"rows": ["c1"], "cols": {"d0": [1]}},
        events=[{"var": "A", "time": 0, "value": "d0", "method": "add"}],
    )
    (s,) = si.detect(m, reconstruct=True).symmetries
    assert s.level == "exact" and s.state_components == {"A": "A"}


def test_symbolic_exponents_are_proven_in_recast_coordinates():
    # powers with a symbolic exponent enter as their own states; the lift follows by the chain rule
    r = si.detect(si.Model({"p": "kpr/(1 + kinh*p^nhill) - dp*p"}, {"y": "s*p"}), reconstruct=True)
    assert [s.level for s in r.symmetries] == ["exact"]
    m = si.Model({"FB": "k_pr_FB - d_FB*FB", "x": "k_pr_x*K^n/(K^n + FB^n) - d_x*x"}, {"xobs": "scale*x"})
    r = si.detect(m, reconstruct=True, equilibrate=True)
    assert {s.level for s in r.symmetries} == {"exact"} and r.info["proof"] == []


def test_closed_forms_of_the_symbolic_engine_are_proven():
    r = si.detect(si.Model({"m": "ktx - dm*m", "p": "ktl*m - dp*p"}, {"y": "p"}), engine="symbolic")
    assert [s.level for s in r.symmetries] == ["exact"] and r.info["lie_certified"]
    assert r.info["rank_status"] == {
        "status": "proven",
        "why": "Lie order proven sufficient, exact kernel",
        "error_bound": None,
    }
    # exponentials of single coordinates and a logarithm of a number enter as symbols
    m = si.Model({"x": "-exp(lk)*x + exp(lb)"}, {"y": "log10(s*x)"}, trafo={"x": "10^lx", "s": "10^ls"})
    r = si.detect(m, engine="symbolic")
    assert r.rank == 3 and [s.level for s in r.symmetries] == ["exact"] and r.info["rank_proven"] == 1
    # a state at rest from the initial value on is replaced by that value
    r = si.detect(si.Model({"x": "-k*(x - 1)"}, {"y": "s*x"}, trafo={"x": "1"}), engine="symbolic")
    assert r.info["rank_proof"] == "Lie order proven sufficient, exact kernel"


def test_without_a_certified_lie_order_the_symbolic_engine_proves_by_lifts():
    # a start on an invariant line hides a direction from the rows at the initial values
    m = si.Model(
        {"x1": "-k*x1 + a*(x2 - x1)", "x2": "-k*x2 + a*(x1 - x2)"}, {"y": "s*x1/q"}, trafo={"x1": "1", "x2": "1"}
    )
    r = si.detect(m, engine="symbolic")
    assert {tuple(s.support): s.level for s in r.symmetries} == {("a",): "checked", ("q", "s"): "exact"}
    assert not r.info["lie_certified"]
    st = r.info["rank_status"]
    assert st["status"] == "lower bound" and st["why"].endswith("stay below the generic rank")


def test_a_direction_of_the_reachable_set_says_why_it_stays_below_exact():
    r = si.detect(_unlifted_model(), reconstruct=True)
    (p,) = r.info["proof"]
    assert p["reason"].startswith("lift of the closed form: [Y, F] on")
    assert "output is not a polynomial in t" in p["reason"]


def test_rest_parametrization_solves_states_or_linear_rates():
    import sympy as spy

    from symident.sym.exact import rest_parametrization

    x, y, a, b, c = spy.symbols("x y a b c")
    par = rest_parametrization([b - a * x, a * x - c * y], [x, y], [a, b, c])
    assert par["params"] == [] and spy.simplify(par["sub"][y] - b / c) == 0
    # nonlinear in a state: the linear one is eliminated, a rate solves the rest
    eqs = [b - a * x**2, a * x - c * y]
    par = rest_parametrization(eqs, [x, y], [a, b, c])
    assert len(par["params"]) == 1 and set(par["sub"]) == {y} | set(par["params"])
    assert all(spy.cancel(e.xreplace(par["sub"])) == 0 for e in eqs)


def test_kernel_check_bound_from_the_degrees():
    from symident.detection.bound import identity_degree, kernel_bound

    f = {"x1": "kb - (k1 + kl)*x1", "x2": "k1*x1 - k2*x2"}
    # polynomial rates: each Lie derivative raises the degree by one
    assert identity_degree(f, {"y": "s*x2"}, {"x1": "D", "x2": "0"}, 3, {"k1": "k1", "s": "-s"}) == 6
    assert identity_degree({"x": "-k*exp(x)"}, {"y": "x"}, {"x": "x0"}, 3, {"k": "k"}) is None
    b = kernel_bound(f, {"y": "s*x2"}, {"x1": "D", "x2": "0"}, 3, [{"k1": "k1"}] * 2, 10**9 + 7, 2)
    assert b["degree"] == 6 and b["probability"] == 2 * (6 / (10**9 + 7)) ** 2


def test_directions_below_exact_get_the_bound():
    m = si.Model(
        {"x1": "kb + kin*u - (k1 + kl)*x1", "x2": "k1*x1 - k2*x2"},
        {"y": "s*x2"},
        trafo={"x1": "D", "x2": "0"},
        conditions={"rows": ["a", "b"], "cols": {"u": [1, 2]}},
    )
    with si.switches(NOFIELDS=True):
        r = si.detect(m, reconstruct=True)
    # the scaling of the whole model is exact without a field proof
    assert "verified" in {s.level for s in r.symmetries} <= {"exact", "verified"}
    assert {p["reason"] for p in r.info["proof"]} == {"switched off (NOFIELDS)"}
    assert 0 < r.info["closed_form_bound"]["probability"] < 1e-5 and r.info["closed_form_bound"]["points"] == 2


def test_the_regime_detections_of_the_combined_lift_keep_to_their_budget():
    m = _unlifted_model()
    r = si.detect(m, reconstruct=True, control=si.reconst_control(exact_work_cap=1))
    assert any(lim.startswith("exact proof: work") for lim in r.info["limits"])
    assert all("above exact_work_cap=1" in p["reason"] for p in r.info["proof"])
    # within the budget the combined lift runs
    r = si.detect(m, reconstruct=True)
    assert r.info["limits"] == []
    assert all("no combination of the regime fields" in p["reason"] for p in r.info["proof"])


def test_unproven_directions_are_listed_and_printed_with_their_level():
    r = si.detect(_unlifted_model(), reconstruct=True)
    assert [s.level for s in r.unproven] == ["verified"] and r.unproven[0].explicit
    text = repr(r)
    assert "X₁  (verified)" in text and "not proven" in text and "probability at most" in text
    exact = si.detect(si.Model({"x": "k1 - k2*x"}, {"y": "s*x"}), reconstruct=True)
    assert exact.unproven == [] and "exact = proven over Q." in repr(exact)


def test_the_bound_covers_events_after_the_start():
    # a direction that is no scaling
    ev = [
        {"var": "A", "time": 0, "value": "d", "method": "add"},
        {"var": "A", "time": 5, "value": "d", "method": "add"},
    ]
    m = si.Model({"A": "-k*A"}, {"y": "(a + b)*A"}, trafo={"A": "0"}, events=ev)
    with si.switches(NOFIELDS=True):
        r = si.detect(m, reconstruct=True)
    assert "verified" in [s.level for s in r.unproven]
    assert 0 < r.info["closed_form_bound"]["probability"] < 1e-6
    # an event time in the parameters enters the degree as a rational function of them, but the
    # gap order has no rank bound with a moving boundary
    m = si.Model({"A": "-k*A"}, {"y": "(a + b)*A"}, trafo={"A": "0"}, events=[dict(ev[0]), dict(ev[1], time="tau")])
    with si.switches(NOFIELDS=True):
        r = si.detect(m, reconstruct=True)
    assert r.info["closed_form_bound"]["degree"] > 0 and r.info["closed_form_bound"]["probability"] is None
    assert r.info["gap_certified"] is False and any("free symbol" in lim for lim in r.info["limits"])


def test_the_bound_holds_in_the_recast_coordinates_of_a_symbolic_exponent():
    m = si.Model({"x": "v*u^n/(K^n + u^n) - d*x", "u": "-e*u"}, {"y": "x"})
    with si.switches(NOFIELDS=True):
        r = si.detect(m, reconstruct=True)
    assert r.unproven and 0 < r.info["closed_form_bound"]["probability"] < 1e-5
    # the lift in the recast states E = u**n, L = log(u) proves it: n*log(u/K) and n*e stay
    assert [s.level for s in si.detect(m, reconstruct=True).symmetries] == ["exact", "exact"]


def test_a_gauged_detection_keeps_the_proofs_and_bound_of_its_second_pass():
    m = si.Model(
        {"x1": "kb + kin*u - (k1 + kl)*x1", "x2": "k1*x1 - k2*x2"},
        {"y": "s*x2"},
        trafo={"x1": "D", "x2": "0"},
        conditions={"rows": ["a", "b"], "cols": {"u": [1, 2]}},
    )
    with si.switches(NOFIELDS=True):
        r = si.detect(m, reconstruct=True, gauge="auto")
    ver = {tuple(s.support) for s in r.symmetries if s["weights"] is None and s.level == "verified"}
    assert ver and ver <= {tuple(p["support"]) for p in r.info["proof"]}
    assert 0 < r.info["closed_form_bound"]["probability"] < 1e-5


def test_the_rank_status_says_how_far_the_number_of_directions_holds():
    # every direction closed at a Lie order proven sufficient: the rank rests on the verified closed forms
    f = {"A": "k1 - d1*A + kx*X", "B": "k2*A - d2*B", "X": "kp*plasmid - dx*X"}
    rest = [
        {"X": f"kp*{u}/dx", "A": f"(k1 + kx*kp*{u}/dx)/d1", "B": f"k2*(k1 + kx*kp*{u}/dx)/(d1*d2)", "plasmid": str(u)}
        for u in (0, 1)
    ]
    m = si.Model(
        f,
        {"yA": "s*(A + X)", "yB": "B"},
        trafo=rest,
        conditions={"rows": ["ctrl", "oe"], "cols": {"dose": [1, 1]}},
        events=[{"var": "A", "time": 0, "value": "dose", "method": "add"}],
    )
    r = si.detect(m, reconstruct=True)
    st = r.info["rank_status"]
    assert st["status"] == "verified" and 0 < st["error_bound"] < 1e-5
    assert "The rank is verified, not proven" in repr(r)
    r = si.detect(
        si.Model({"x1": "-k*x1 + a*(x2 - x1)", "x2": "-k*x2 + a*(x1 - x2)"}, {"y": "x1"}, trafo={"x1": "1", "x2": "1"}),
        engine="symbolic",
    )
    assert r.info["rank_status"]["status"] == "lower bound" and "lower bound" in repr(r)
    exact = si.detect(si.Model({"x": "k1 - k2*x"}, {"y": "s*x"}), reconstruct=True)
    assert exact.info["rank_status"]["status"] == "proven"


def _late_switch(x0=None):
    tr = {"w": "0", "v": "0", "u": "0"}
    if x0 is not None:
        tr["x"] = x0
    return si.Model(
        {"x": "u*w - k*x", "w": "c*(1 - u)*v", "v": "1 - u", "u": "0"},
        {"y": "x"},
        trafo=tr,
        events=[
            {"var": "u", "time": 0, "value": "0", "method": "replace"},
            {"var": "u", "time": 1, "value": "1", "method": "replace"},
        ],
    )


CAP1 = si.reconst_control(gap_order_cap=1)


def test_a_gap_order_is_raised_to_its_rank_bound():
    for x0 in (None, "0"):
        r = si.detect(_late_switch(x0), reconstruct=True)
        assert r.identifiable and r.info["gap_certified"] is True and r.info["gap_order_used"] >= 2
        assert r.info["limits"] == []
    ev = [{"var": "u", "time": t, "value": v, "method": "replace"} for t, v in ((0, "0"), (1, "1"), (2, "0"))]
    m = si.Model(
        {"x": "u*w - k*x", "w": "c*(1 - u)*v", "v": "1 - u", "u": "0"},
        {"y": "x"},
        trafo={"w": "0", "v": "0", "u": "0"},
        events=ev,
    )
    assert si.detect(m, reconstruct=True).identifiable


def test_a_gap_order_below_its_bound_leaves_the_rank_a_lower_bound():
    r = si.detect(_late_switch(), reconstruct=True, verify=False, control=CAP1)
    assert r.info["gap_certified"] is False
    assert (
        r.info["gap_certificate"] == "the rank did not grow from gap order 0 to 1 (the rank stays below "
        "the bound 3 up to the cap)"
    )
    assert r.info["rank_status"] == {
        "status": "lower bound",
        "error_bound": None,
        "why": "the gap order is not proven sufficient",
    }
    assert any(lim.startswith("gap order: ") for lim in r.info["limits"])
    assert "the gap order is not proven sufficient" in " ".join(repr(r).split())
    r = si.detect(_late_switch(), reconstruct=True, verify=False, control=si.reconst_control(gap_order_cap=0))
    assert r.info["gap_certified"] is False and "gap_order_cap=0" in r.info["gap_certificate"]
    # a proven rank proves the gap order sufficient
    ev = [
        {"var": "A", "time": 0, "value": "d", "method": "add"},
        {"var": "A", "time": 5, "value": "d", "method": "add"},
    ]
    r = si.detect(si.Model({"A": "-k*A"}, {"y": "s*A"}, trafo={"A": "0"}, events=ev), reconstruct=True)
    assert r.info["rank_status"]["status"] == "proven" and r.info["gap_certified"] is True
    assert r.info["limits"] == []


def test_the_bound_needs_proven_orders():
    for x0 in (None, "0"):
        r = si.detect(_late_switch(x0), reconstruct=True, control=CAP1)
        assert r.unproven and r.info["closed_form_bound"]["probability"] is None
        assert r.info["closed_form_bound"]["why"].endswith(", and the check runs at the order reached")
        text = " ".join(repr(r).split())
        assert "checked = in the kernel at random points" in text and "no bound on the chance" in text
        assert {s.level for s in r.unproven} == {"checked"}


def _fields_model():
    # a nonlinear balance and a start event: only the lift on the support proves the direction, with state
    # components affine in the states and rational in the parameters
    f = {"A": "-k1*A*B + k2*C", "B": "-k1*A*B + k2*C", "C": "k1*A*B - k2*C"}
    return si.Model(
        f,
        {"Aobs": "alpha*A"},
        trafo={"k1": "k2*C/(A*B)"},
        events=[{"var": "A", "time": 0, "value": "1", "method": "add"}],
    )


def _unlifted_model():
    # a nonlinear back rate: no lift proves the direction, the invariant fields verify it
    f = {"A": "-k1*A*B + k2*C^2", "B": "-k1*A*B + k2*C^2", "C": "k1*A*B - k2*C^2"}
    return si.Model(
        f,
        {"Aobs": "alpha*A"},
        trafo={"k1": "k2*C^2/(A*B)"},
        events=[{"var": "A", "time": 0, "value": "1", "method": "add"}],
    )


def test_a_direction_through_a_start_event_is_proven_by_the_lift_on_the_support():
    r = si.detect(_fields_model(), reconstruct=True)
    assert [s.level for s in r.symmetries] == ["exact"] and r.info["rank_proof"] == "proven symmetries"


def test_a_rank_through_invariant_fields_is_verified():
    r = si.detect(_unlifted_model(), reconstruct=True)
    assert r.info["rank_fields"] == 1 and r.info["rank_proven"] is None
    b = r.info["rank_fields_bound"]
    assert b["prime"] not in PRIMES and b["points"] == 2 and b["degree"] > 0
    assert r.info["rank_status"]["status"] == "verified" and r.info["rank_status"]["error_bound"] == b["probability"]
    assert 0 < b["probability"] < 1e-10
    assert "invariant fields hold the kernel at every order" in " ".join(repr(r).split())
    assert "rank: verified (1 directions, invariant fields at random points, probability" in str(r.summary())


def test_a_field_wrong_over_q_but_right_modulo_the_engine_prime_does_not_verify_the_rank(monkeypatch):
    from symident.detection import fields
    from symident.detection.observability import analysis, proof, reconstruct

    setup = fields.field_setup

    def shifted(*a, **k):
        out = setup(*a, **k)
        out["gens"] = [
            [dict(x, alpha=f"({x.get('alpha', '0')}) + {PRIMES[0]}*alpha") for x in gl] for gl in out["gens"]
        ]
        return out

    # every module that binds field_setup, so none loaded during the run keeps the patch
    for mod in (fields, analysis, proof, reconstruct):
        monkeypatch.setattr(mod, "field_setup", shifted)
    r = si.detect(_unlifted_model(), reconstruct=True)
    assert r.info["rank_fields"] is None and r.info["rank_fields_bound"] is None
    assert "invariant fields" not in r.info["rank_status"]["why"]


def test_the_gap_guard_finds_a_rank_past_the_gap_order_used():
    r = si.detect(_late_switch(), reconstruct=True, control=CAP1)
    v = r.info["verification"]
    assert v["ok"] is False and v["method"] == "gap guard" and v["kernel_rank_extended"] > r.rank
    assert r.info["rank_status"]["why"] == "the rank grows past the orders used"


def test_identifiable_false_follows_the_rank_status():
    r = si.detect(_late_switch(), reconstruct=True, verify=False, control=CAP1)
    assert r.identifiable is False and r.info["rank_status"]["status"] == "lower bound"
    assert "identifiable" in si.Symmetries.__doc__ and "rank_status" in si.Symmetries.__doc__


def test_the_field_check_bounds_its_random_points():
    from symident.sym.fields import verify_distribution

    p, q = PRIMES[0], 1000000007

    def check(g, field, vec):
        lift = {"regime": 0, "point": {"x": 3, "k": 5, "s": 7}, "vectors": [vec], "times": []}
        return verify_distribution([{"f": ["x = -k*x"], "g": [g]}], [[field]], [], [lift], p, q=q)

    out = check("y = s*x", {"x": "x", "s": "-s"}, {"x": 3, "s": p - 7})
    assert out["ok"] is True and out["bound"]["prime"] == q and 0 < out["bound"]["probability"] < 1e-12
    assert check("y = s*x", {"x": "x", "s": f"-s + {p}*s"}, {"x": 3, "s": p - 7})["ok"] is False


def test_the_field_check_takes_brackets_in_the_span_over_the_rational_functions():
    from symident.sym.fields import verify_distribution

    p, q = PRIMES[0], 1000000007
    f = ["x = k", "y = 0"]
    field = {"y": "x^2"}
    lift = {"regime": 0, "point": {"x": 2, "y": 3, "k": 5}, "vectors": [{"y": 1}], "times": []}
    # the coefficient of the bracket over the field has a pole that the trajectory crosses
    out = verify_distribution([{"f": f, "g": ["o = x"]}], [[field]], [], [lift], p, q=q)
    assert out["ok"] is True and 0 < out["bound"]["probability"] < 1e-12
    # past an event an output that reads the direction refuses the fields
    join = {"from": 0, "to": 1, "ev": [{"var": "x", "value": "1", "method": "add"}], "lift": 0}
    out = verify_distribution(
        [{"f": f, "g": ["o = x"]}, {"f": f, "g": ["o = y"]}], [[field], [field]], [join], [lift], p, q=q
    )
    assert out == {"ok": False, "why": "regime 2: a field changes the output"}


def test_a_kernel_check_on_part_of_the_entries_is_checked_not_verified(monkeypatch):
    from symident.detection import finalize, verify

    entry = {"vector": {"a": "1"}}
    monkeypatch.setattr(verify, "_in_nullspace_at", lambda *a: "partial")
    assert verify.verify_in_nullspace(entry, 0, ["a"], [], [1], 1, None, 0, 1)
    assert entry["partial_check"]
    assert finalize.level_of(entry, entry["vector"]) == "checked"
    full = {"vector": {"a": "1"}}
    monkeypatch.setattr(verify, "_in_nullspace_at", lambda *a: True)
    assert verify.verify_in_nullspace(full, 0, ["a"], [], [1], 1, None, 0, 1)
    assert finalize.level_of(full, full["vector"]) == "verified"
    assert finalize.level_of(dict(entry, exact=True), entry["vector"]) == "exact"


def test_a_direction_that_leaves_out_resting_state_columns_is_verified_on_the_ones_it_states():
    import numpy as np

    from symident.detection import finalize, verify

    # a check on the given columns ignores the entries of the others, a full check does not
    def kcall(pt, p, nt):
        R = np.array([[1, 0, -1, 0], [0, 1, 1, 0], [0, 0, -1, 1]]) % p
        return {"ok": True, "R": R.ravel(), "pivots": [0, 1, 3], "rank": 3, "dim": 4}

    names = ["a", "b", "s1", "s2"]

    def check(vec, cols):
        e = {"vector": vec}
        return verify.verify_in_nullspace(e, 2, names, names, [1] * 4, 1, kcall, 0, 4, cols=cols), e

    held, e = check({"a": "1", "b": "-1", "s1": "1"}, [0, 1])
    assert held and finalize.level_of(e, e["vector"]) == "verified"
    assert not check({"a": "2", "b": "-1", "s1": "1"}, [0, 1])[0]
    assert not check({"a": "1", "b": "-1", "s1": "1"}, None)[0]


def test_a_lift_whose_parameter_components_move_along_the_flow_is_refused():
    from symident.detection.fields import exact_direction

    rg = {"f": ["x = -k*x"], "g": ["y = c*x"]}
    # a parameter component that moves along the flow is no symmetry, whatever the state identities say
    field = {"k": "k*x", "c": "-c*x", "x": "x^2"}
    assert certify(regime_identities(rg, field))["ok"] is False
    light = {
        "regimes": [rg],
        "gens": [[{}]],
        "regime_of": [1],
        "joins": [],
        "states": ["x"],
        "tapes": [{"ver_ic": ["x = x"], "ver_t0": [], "ver_ev": []}],
    }
    assert exact_direction(light, field, [[0]], False)["ok"] is not True
    assert exact_direction(light, {"c": "-c", "x": "x"}, [[0]], False)["ok"] is True


def _light(f, g, ic):
    """The setup of exact_direction for one regime without regime fields."""
    return {
        "regimes": [{"f": f, "g": g}],
        "gens": [[{}]],
        "regime_of": [1],
        "joins": [],
        "states": [line.split("=", 1)[0].strip() for line in f],
        "tapes": [{"ver_ic": ic, "ver_t0": [], "ver_ev": []}],
    }


def test_a_scaling_that_rate_sums_absorb_is_lifted_on_the_states_it_reaches():
    # more regimes than the combined lift takes, a start at 0 and a nonlinear regime: only the support holds the lift
    f = {"x1": "u - (k1 + k2)*x1 + kd*x2", "x2": "k1*x1 - (kd + k3)*x2", "x3": "k4*x2^2 - k5*x3"}
    cg = {"rows": [f"c{i}" for i in range(10)], "cols": {"u": list(range(1, 11))}}
    m = si.Model(f, {"y": "e*x3", "y1": "x1"}, trafo={"x1": "0", "x2": "0", "x3": "0"}, conditions=cg)
    r = si.detect(m, reconstruct=True)
    assert [s.level for s in r.symmetries] == ["exact", "exact"]
    assert r.info["rank_status"]["status"] == "proven"
    curved = [s for s in r.symmetries if s.state_components]
    assert len(curved) == 1 and set(curved[0].state_components) == {"x2", "x3"}


def test_a_lift_rational_in_the_parameters_is_solved_on_the_support():
    from symident.detection.fields import exact_direction

    # a change of basis of the linear block x5, x3 that keeps the input on x5 and the readout c*x3
    f = ["x5 = u - (a + k)*x5 + kd*x3", "x3 = k*x5 - (b + kd)*x3", "w = c*x3 - m*w^2"]
    field = {
        "a": "1",
        "b": "-kd/(a + k - b)",
        "k": "(b + kd - a - k)/(a + k - b)",
        "c": "c*(a + k - b - kd)/(k*(a + k - b))",
    }
    ex = exact_direction(_light(f, ["y = w"], ["x5 = 0", "x3 = 0", "w = 0"]), field, [[0]], False)
    assert ex["ok"] is True and set(ex["states"]) == {"x5", "x3"}
    assert "kd" in ex["states"]["x5"]


def test_a_lift_quadratic_in_the_states_is_solved_on_the_support():
    from symident.detection.fields import exact_direction

    # z + q*x^2 is observed: z moves by x^2, the start of z by x0^2
    f = ["x = -k*x", "z = p*x^2 - m*z"]
    field = {"q": "-1", "p": "m - 2*k", "z0": "x0^2"}
    ex = exact_direction(_light(f, ["y = z + q*x^2"], ["x = x0", "z = z0"]), field, [[0]], False)
    assert ex["ok"] is True and ex["states"] == {"z": "x**2"}


def test_a_transfer_between_copies_of_a_subnetwork_is_lifted_on_the_copies():
    from symident.detection.fields import exact_direction

    # A and B bind E alike and only their sums are seen: the start moves from B to A along the copies
    f = [
        "A = -k1*A*E + k2*AE",
        "B = -k1*B*E + k2*BE",
        "AE = k1*A*E - (k2 + k3)*AE",
        "BE = k1*B*E - (k2 + k3)*BE",
        "E = -k1*E*(A + B) + k2*(AE + BE) - k4*E",
    ]
    ic = ["A = a0", "B = b0", "AE = 0", "BE = 0", "E = e0"]
    ex = exact_direction(_light(f, ["y = AE + BE", "y2 = E"], ic), {"a0": "1", "b0": "-1"}, [[0]], False)
    assert ex["ok"] is True and set(ex["states"]) == {"A", "B", "AE", "BE"}


def test_a_lift_on_the_set_of_a_first_integral_is_proven_there():
    from symident.detection.fields import exact_direction

    # the offset takes the total of A and B, which holds only on the solutions from the start
    f = ["A = -k*A*u + m*B", "B = k*A*u - m*B"]
    field = {"T0": "-T0", "s": "s", "off": "c*T0"}
    light = _light(f, ["y1 = off + c*(A + B)", "y2 = s*B"], ["A = T0", "B = 0"])
    ex = exact_direction(light, field, [[0]], False)
    assert ex["ok"] is True and ex["states"] == {"A": "-A", "B": "-B"}


def test_a_conserved_total_reads_the_initial_value_on_all_its_states():
    regime = ["A = -k1*A + k2*B", "B = k1*A - k2*B"]
    lift = initial_lift({"T": "T", "k1": "-k1", "k2": "k1"}, ["A = T", "B = 0"], ["A", "B"], regime)
    assert lift["A"] == "A + B"


def test_directions_through_a_moiety_are_exact():
    m = si.Model({"A": "-k1*A + k2*B", "B": "k1*A - k2*B"}, {"y": "s*B"}, trafo={"A": "T", "B": "0"})
    r = si.detect(m, reconstruct=True)
    assert [s.level for s in r.symmetries] == ["exact", "exact"]
    assert r.info["rank_proof"] == "proven symmetries"
    m = si.Model({"A": "-k1*A + k2*B", "B": "k1*A - (k2 + k3)*B"}, {"y": "s*B"}, trafo={"A": "D", "B": "0"})
    assert [s.level for s in si.detect(m, reconstruct=True).symmetries] == ["exact", "exact"]


def _rest_with_events(names, events):
    """A quadratic resting subsystem, a state it drives, and events on the driven state only."""
    a, b, c, e, f, g, h = names
    odes = {"x": f"{a} - {b}*x^2 - {c}*x", "z": f"{f}*x - {e}*z"}
    return si.detect(si.Model(odes, {"y": f"{g}*z"}, events=events), equilibrate=True, reconstruct=True)


@pytest.mark.parametrize(
    "names",
    [
        ("k1", "k2", "k3", "k4", "k5", "s", "d"),
        ("q9", "a", "b", "c", "e", "r", "w"),
        ("zz", "k", "kk", "k4", "k1", "s", "d"),
    ],
)
@pytest.mark.parametrize("method, time", [("add", 3), ("replace", 3), ("add", 0)])
def test_resting_variety_directions_are_exact_with_events_on_a_driven_state(names, method, time):
    ev = [{"var": "z", "time": time, "value": "w" if method == "add" else "1", "method": method}]
    ev[0]["value"] = ev[0]["value"].replace("w", names[6])
    r = _rest_with_events(names, ev)
    assert [d["level"] for d in r.symmetries].count("exact") == len(r.symmetries) >= 3
    assert not r.info["proof"]


def test_a_rate_of_a_state_on_the_zero_face_after_the_start_is_exact():
    # z rests at zero, and the stimulus reaches it only through v, which also rests at zero
    f = {"x": "a - b*x + kr*z", "z": "kp*stim*v - kz*z", "v": "-kv*v", "stim": "0"}
    ev = [
        {"var": "stim", "time": 0, "value": "1", "method": "replace"},
        {"var": "x", "time": 1, "value": "d1", "method": "add"},
    ]
    r = si.detect(si.Model(f, {"y": "s*x"}, events=ev, inputs=["stim"]), equilibrate=True, reconstruct=True, cores=1)
    assert {"kz": "kz"} in [s.generator for s in r.symmetries]
    assert [s.level for s in r.symmetries] == ["exact"] * len(r.symmetries)


def test_a_field_whose_lines_the_flow_keeps_and_one_whose_bracket_holds_it_are_exact():
    # p1 + p12 is closed, so moving p1(0) against p12(0) keeps the output: [Y, F] = -(d + m) Y; the
    # bracket of m*d/dm with F is m*p1 times that direction
    import symident as si

    r = si.detect(
        si.Model({"z": "-k*z", "p1": "k*z - (d + m)*p1", "p12": "m*p1 - d*p12"}, {"y": "p1 + p12", "w": "z"}),
        reconstruct=True,
    )
    assert r.rank == 4 and sorted(s.level for s in r.symmetries) == ["exact", "exact"]


@pytest.mark.parametrize(
    "ev, proven",
    [
        ({"var": "z", "time": 1, "value": "D", "method": "add"}, True),
        ({"var": "p1", "time": 1, "value": "D", "method": "add"}, True),
        ({"var": "p1", "time": 1, "value": "0", "method": "replace"}, False),
    ],
)
def test_an_event_keeps_a_field_whose_lines_the_flow_keeps_where_it_maps_the_field_into_their_span(ev, proven):
    # a reset of p1 ends the split of p1(0) against p12(0), so nothing is proven there
    r = si.detect(
        si.Model(
            {"z": "-k*z", "p1": "k*z - (d + m)*p1", "p12": "m*p1 - d*p12"}, {"y": "p1 + p12", "w": "z"}, events=[ev]
        ),
        reconstruct=True,
    )
    assert ("exact" in [s.level for s in r.symmetries]) is proven


def test_directions_with_an_unknown_input_are_exact_through_their_lines():
    # the input absorbs every change but x1(0): the input component is prolonged along the jets
    r = si.detect(
        si.Model({"x1": "-(k12 + k1e)*x1 + k21*x2 + b*u", "x2": "k12*x1 - k21*x2"}, {"y1": "x1"}, unknown_inputs=["u"]),
        reconstruct=True,
    )
    assert (r.rank, r.dim) == (1, 6) and r.info["rank_status"]["status"] == "proven"
    assert [s.level for s in r.symmetries] == ["exact"] * 5


def test_an_unknown_input_under_a_log_recast_and_free_powers_is_exact():
    r = si.detect(
        si.Model(
            {"x1": "k01 + k1/(1 + (x2/(1 + w1))^ntetr) - x1", "x2": "k02 + k2/(1 + (x1/(1 + w2))^nlaci) - x2"},
            {"y1": "x1", "y2": "x2"},
            unknown_inputs=["w1", "w2"],
        ),
        reconstruct=True,
    )
    assert r.info["rank_status"]["status"] == "proven" and [s.level for s in r.symmetries] == ["exact"] * 6


def test_the_determinant_of_the_elimination_is_the_expansion_within_the_term_cap():
    import flint

    from symident.detection import elim

    ctx = flint.fmpz_mpoly_ctx.get(("a", "b", "c"), "lex")
    a, b, c = ctx.gens()
    one = ctx.from_dict({(0, 0, 0): 1})
    M = [[a + b, c, one], [b, a + c, b], [one, c, a + b + c]]
    want = (a + b) * ((a + c) * (a + b + c) - b * c) - c * (b * (a + b + c) - b) + (b * c - (a + c))
    assert elim._det(M) == want
    assert elim._det(M, 10**6) == want
    with pytest.raises(ValueError, match="the cap elimination_terms"):
        elim._det(M, 5)


def test_a_product_in_the_jets_past_the_term_products_is_not_formed(monkeypatch):
    import sympy as spy

    from symident.detection import ioproj

    R, x, y = spy.ring("x,y", spy.QQ)
    a, b = (1 + x + y) ** 3, (1 - x) ** 2
    assert ioproj._mul(a, b) == a * b
    monkeypatch.setattr(ioproj, "_JET_PRODUCTS", len(a) * len(b) - 1)
    with pytest.raises(ioproj.JetTooLargeError):
        ioproj._mul(a, b)


def test_a_monomial_of_the_base_functions_past_the_term_products_is_not_formed(monkeypatch):
    import flint

    from symident.detection import ioproj

    ctx = flint.fmpq_mpoly_ctx.get(("x", "y"), "degrevlex")
    x, y = ctx.gens()
    J = type("J", (), {"R": ctx, "one": ctx.constant(1)})()
    base = [ioproj.Quo(1 + x + y, []), ioproj.Quo(1 - x, [])]
    assert ioproj.products(J, base, [(2, 1)])[0].numer == (1 + x + y) ** 2 * (1 - x)
    monkeypatch.setattr(ioproj, "_JET_PRODUCTS", 8)
    with pytest.raises(ioproj.JetTooLargeError):
        ioproj.products(J, base, [(2, 1)])


def test_a_scaling_with_a_radical_start_is_exact_by_a_diagonal_lift():
    # the start is quasi-homogeneous under the scaling, so the lift xi_x = g x is solved from the regime alone
    m = si.Model({"x": "b - k*x^2"}, {"y": "s*x"}, trafo={"x": "2*a/(1 + sqrt(1 + 4*k*a))"})
    r = si.detect(m, reconstruct=True, cores=1)
    assert r.rank == 3 and [s.level for s in r.symmetries] == ["exact"]


def test_a_resting_output_past_the_state_cap_is_proven_without_the_closed_form_of_the_states():
    import sympy as spy

    from symident.detection.observability.proof import _REST_STATES
    from symident.sym.exact import affine_in, certify, rate_parametrization, rest_identities_sparse

    n = _REST_STATES + 1
    xs = spy.symbols(f"x1:{n + 1}")
    a, k = spy.symbols(f"a1:{n + 1}"), spy.symbols(f"k1:{n + 1}")
    # a cycle: the balances couple every state, affine in the states
    F = {xs[i]: a[i] - k[i] * xs[i] + k[i - 1] * xs[i - 1] for i in range(n)}
    obs = [xs[0] + xs[1]]
    assert affine_in(list(F.values()), list(xs))
    par = rate_parametrization(list(F.values()), list(a) + list(k))
    assert par is not None and len(par["params"]) == n
    # the inflows and outflows of every state scaled together keep the resting states in place
    keep = {str(p): str(p) for p in a + k}
    ids = rest_identities_sparse([(F, list(xs), obs)], keep, par["sub"])
    assert ids is not None and certify(ids)["ok"] is True
    # an inflow alone moves the resting states: no proof by this route
    assert rest_identities_sparse([(F, list(xs), obs)], {"a1": "1"}, par["sub"]) is None
    assert not affine_in([a[0] - k[0] * xs[0] * xs[1]], list(xs))


def test_a_state_its_chain_keeps_at_zero_from_rest_drops_out_of_the_lift():
    # x1 rests at zero where H = 0 and x2 where H = 1, and no regime produces them there
    odes = {
        "x1": "H*(a + b*S) - k*exp(H*d)*x1",
        "x2": "(1 - H)*(a + b*S) - k*exp(H*d)*xi*x2",
        "S": "-r*S",
        "z": "c*(x1 + x2) - g*z",
    }
    ev = [{"var": "S", "time": 0, "value": "1", "method": "replace"}]
    m = si.Model(odes, {"y": "s*z"}, events=ev, conditions={"rows": ["h", "m"], "cols": {"H": [1, 0]}})
    r = si.detect(m, reconstruct=True, equilibrate=True)
    assert [s.level for s in r.symmetries] == ["exact"] * 3
    assert r.info["rank_proof"] == "proven symmetries"


def test_a_state_an_event_or_a_regime_moves_off_zero_stays_in_the_lift():
    from symident.detection.fields import _chain_zeros
    from symident.sym.parse import model_sympify

    eqs = [{x: model_sympify(e) for x, e in (("x1", "-k*x1"), ("x2", "b*S - k*x2"), ("x3", "-k*x3"))}]
    ev = [[{"var": "x3", "value": "1"}]]
    assert _chain_zeros(eqs, [1], [[0]], ev, [["x1", "x2", "x3"]]) == {0: {"x1"}}


def test_a_translation_of_starts_is_proven_on_the_totals():
    odes = {
        "Fc": "-kIm*Fc + kEx*Fn",
        "Fn": "kIm*Fc - kEx*Fn - kAs*Fn*P + kDi*C",
        "P": "kDi*C - kAs*Fn*P",
        "C": "kAs*Fn*P - kDi*C",
        "Y": "kSy1 + kSy2*C - d*Y",
    }
    m = si.Model(odes, {"y": "Y"}, trafo={"Fc": "fc0", "Fn": "fn0", "P": "p0", "C": "c0", "Y": "0"})
    r = si.detect(m, reconstruct=True, cores=2)
    gens = [s for s in r.symmetries if s["weights"] is None]
    assert len(gens) == 1 and gens[0].level == "exact"
    assert r.info["rank_status"]["status"] == "proven"


def test_an_underdetermined_start_system_is_solved_one_unknown_per_equation():
    import sympy as spy

    from symident.sym.exact import _solve

    ks = spy.symbols("k0:30")
    x, y = spy.symbols("x y")
    big = sum(k for k in ks[3:])
    eqs = [x - ks[0] * ks[1] / (ks[2] + big), y - ks[2] ** 2 * ks[1]]
    (sol,) = _solve(eqs, list(ks))
    assert len(sol) == 2
    assert all(spy.simplify(e.subs(sol)) == 0 for e in eqs)


def test_a_scaling_with_a_weight_in_invariant_parameters_is_exact():
    # the weight r*s of a is a product of two exponents that the scaling leaves fixed
    m = si.Model({"x": "-d*x", "y": "a*x^(r*s) - e*y"}, {"o1": "c*x", "o2": "y"})
    r = si.detect(m, reconstruct=True)
    scal = [s for s in r.symmetries if "c" in s.support]
    assert len(scal) == 1 and scal[0].level == "exact"


def test_a_scaling_of_the_states_of_one_condition_with_a_weight_in_parameters_is_exact():
    # g and h act in the second condition only, and the exponent differs: state weights differ between conditions
    m = si.Model(
        {"x": "q*p - d*x", "y": "h*a*(x/v)^k - e*y"},
        {"o1": "s*x", "o2": "y"},
        trafo={"x": "0", "y": "0"},
        conditions={"rows": ["A", "B"], "cols": {"q": [1, "g"], "h": [1, "h"], "k": ["k", "k*m"], "s": ["s1", "s2"]}},
    )
    r = si.detect(m, reconstruct=True)
    assert len(r.symmetries) == 3 and all(s.level == "exact" for s in r.symmetries)


def test_a_direction_through_a_power_with_an_estimated_exponent_lifts_onto_the_recast_state():
    # the start of the recast state z^n is an atom of the initial value z0, which the direction moves
    m = si.Model(
        {"z": "v0 + b*v1 - k*z", "a": "b*Vp - a*z^n/(Kd^n + z^n)"},
        {"y1": "s*z", "y2": "a"},
        trafo={"z": "z0", "a": "a0"},
    )
    r = si.detect(m, reconstruct=True, cores=2)
    gens = [s for s in r.symmetries if "Kd" in s.support]
    assert len(gens) == 1 and gens[0].level == "exact"
    assert r.info["rank_status"]["status"] == "proven"


def test_the_quotients_by_flint_are_those_of_sympy():
    import random

    import sympy as spy

    from symident.sym.exact import bounded_cancel, bounded_lcm, solve_square

    x, y, k, V = syms = spy.symbols("x y k V")
    rng = random.Random(4)

    def poly():
        return 1 + sum(rng.choice([-3, 1, 2, spy.Rational(1, 2)]) * rng.choice(syms) * rng.choice(syms) for _ in "ab")

    for _ in range(30):
        a, b, c, d = (poly() for _ in range(4))
        for e in (a / b + c / d, a * c / (b * c), (x - a) / (a - x)):
            assert bounded_cancel(e) == spy.cancel(e)
        assert bounded_lcm(spy.expand(a * c), spy.expand(b * c)) == spy.lcm(spy.expand(a * c), spy.expand(b * c))
    A, b = spy.Matrix([[x / k, 1, 0], [V, y / (x + k), x], [0, k, 1 / V]]), spy.Matrix([1, x / y, k])
    assert all(spy.cancel(e) == 0 for e in A * spy.Matrix(solve_square(A, b)) - b)


def test_a_zero_test_and_a_degree_need_no_common_denominator():
    import sympy as spy

    from symident.sym.exact import linear_in, vanishes

    x = spy.Symbol("x")
    # 2^16 terms over the common denominator
    s = sum(spy.Symbol(f"V{i}") / (spy.Symbol(f"K{i}") + spy.Symbol(f"s{i}")) for i in range(16))
    assert vanishes(s) is False and vanishes(x * s - s * x) is True
    assert linear_in(spy.fraction(spy.together(-x * s))[0], x) is True
    assert linear_in(x**2 + 1, x) is False and linear_in((x + 1) ** 2 - x**2, x) is True
    assert vanishes(spy.sqrt(x + 1) ** 3 - (x + 1) * spy.sqrt(x + 1)) is True and vanishes(spy.exp(x) - 1) is False


def test_common_roots_away_from_the_axes():
    import sympy as spy

    from symident.sym.steady import _common_root

    x, y, a, b = spy.symbols("x y a b")
    assert _common_root(a * x + b, x * y - 1) is True
    # b (x - 1) = 0 and b (x - 2) = 0 meet at b = 0 only
    assert _common_root(b * x - b, b * x - 2 * b) is False
    # x = -b/a leaves the monomial a b^2, or a factor that divides b + a y
    assert _common_root(a * x + b, a**2 * x**2) is False
    assert _common_root(a * x + a * y + b, spy.expand((a * y + b) * (y + 1))) is True
    assert _common_root(a * x + a * y + b, spy.expand((a * y + b) * y)) is False


def test_a_large_rational_exponent_is_decided_by_a_value():
    import sympy as spy

    from symident.sym.exact import vanishes

    a, b = spy.symbols("a b")
    e = spy.exp(a * spy.log(b) * spy.Rational(10**12 + 1, 10**9 + 7))
    assert vanishes(e - 1) is False and vanishes(e * b - b * e) is True
