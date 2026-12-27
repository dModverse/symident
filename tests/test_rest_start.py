"""Starts of the resting states: the forward seed where a sum of balances holds none of the directly picked rates,
and the diagonal start without the private rates of states that rest at zero there."""

import random

import numpy as np
import sympy as spy

from symident.detection.observability.start import DiagonalStart
from symident.sym.restforward import solve_forward_modular

P = 2147483647

# phosphorylated Smad2 pool (pSmad2 + C234 + C234_SnoN) turns over only by k_phos_Smad2 and k_dephos_pSmad2
SMAD = [
    "Smad2 = -Smad2*k_phos_Smad2 + k_dephos_pSmad2*(pSmad2 + C234 + C234_SnoN)",
    "pSmad2 = Smad2*k_phos_Smad2 - k_dephos_pSmad2*pSmad2 - k_form_C234*pSmad2*pSmad3*Smad4"
    " + k_dephos_pSmad3*(C234 + C234_SnoN)",
    "Smad3 = -Smad3*k_phos_Smad3 + k_dephos_pSmad3*(pSmad3 + C234 + C234_SnoN)",
    "pSmad3 = Smad3*k_phos_Smad3 - k_dephos_pSmad3*pSmad3 - k_form_C234*pSmad2*pSmad3*Smad4"
    " + k_dephos_pSmad2*(C234 + C234_SnoN)",
    "Smad4 = -k_form_C234*pSmad2*pSmad3*Smad4 + (k_dephos_pSmad2 + k_dephos_pSmad3)*(C234 + C234_SnoN)",
    "C234 = k_form_C234*pSmad2*pSmad3*Smad4 - (k_dephos_pSmad2 + k_dephos_pSmad3)*C234"
    " - k_form_C234_SnoN*C234*SnoN + k_dec_C234_SnoN*C234_SnoN",
    "SnoN = k_transl_SnoN - k_dg_SnoN*SnoN - k_form_C234_SnoN*C234*SnoN"
    " + (k_dec_C234_SnoN + k_dephos_pSmad2 + k_dephos_pSmad3)*C234_SnoN",
    "C234_SnoN = k_form_C234_SnoN*C234*SnoN - (k_dec_C234_SnoN + k_dephos_pSmad2 + k_dephos_pSmad3)*C234_SnoN",
]
SMAD_STATES = ["Smad2", "pSmad2", "Smad3", "pSmad3", "Smad4", "C234", "SnoN", "C234_SnoN"]
SMAD_PARS = [
    "k_phos_Smad2",
    "k_phos_Smad3",
    "k_dephos_pSmad2",
    "k_dephos_pSmad3",
    "k_form_C234",
    "k_form_C234_SnoN",
    "k_dec_C234_SnoN",
    "k_transl_SnoN",
    "k_dg_SnoN",
]


def test_forward_seed_with_a_pool_of_a_total():
    rng = random.Random(1)
    sv = {s: rng.randrange(2, P) for s in SMAD_STATES}
    pv = {q: rng.randrange(2, P) for q in SMAD_PARS}
    r = solve_forward_modular(SMAD, SMAD_STATES, SMAD_PARS, sv, pv, P, held=["Smad2", "Smad3", "Smad4"])
    assert r["ok"], r.get("why")
    assert {"k_dephos_pSmad2", "k_phos_Smad2"} & set(r["solve_rates"])
    vals = {spy.Symbol(k): v for k, v in {**pv, **r["rates"], **r["val_by"]}.items()}
    for line in SMAD:
        assert int(spy.sympify(line.split("=", 1)[1]).subs(vals)) % P == 0


def test_a_rate_that_divides_a_balance_is_never_solved_for():
    model = ["x1 = a - b*x1", "x2 = k*(x1 - x2)"]
    rng = random.Random(2)
    sv = {s: rng.randrange(2, P) for s in ("x1", "x2")}
    pv = {q: rng.randrange(2, P) for q in ("a", "b", "k")}
    r = solve_forward_modular(model, ["x1", "x2"], ["a", "b", "k"], sv, pv, P)
    assert r["ok"], r.get("why")
    assert "k" not in r["solve_rates"]
    assert all(v % P for v in r["rates"].values())
    vals = {spy.Symbol(n): v for n, v in {**pv, **sv, **r["rates"], **r["val_by"]}.items()}
    for line in model:
        assert int(spy.sympify(line.split("=", 1)[1]).subs(vals)) % P == 0


def test_diagonal_start_keeps_the_rates_of_states_at_zero():
    ctrl = ["m = kt - kd*m", "r = kl*m - kdr*r", "s = kb - ks*s"]
    knd = ["m = kt - kdK*m", "r = kl*m - kdr*r", "s = kb - ks*s"]
    oe = ["m = ktO - kd*m", "r = kl*m - kdr*r", "s = kb - ks*s"]
    pars = ["kt", "ktO", "kd", "kdK", "kl", "kdr", "kb", "ks"]
    ds = DiagonalStart([ctrl, knd, oe], [0, 1, 2], 0, lambda ci: [], pars)
    assert ds.ok
    assert ds.Z == ["kt", "ktO"]
    assert ds.S == ["m", "r"]


def test_a_face_of_several_states_rests_at_zero():
    from symident.detection.core import _rest_zeros

    f = {
        "L": "ka*X*A - kd*L",
        "X": "kx*L - dx*X",
        "A": "kb - da*A",
        "S": "-kp*S + kq*P",
        "P": "kp*S - kq*P",
    }
    assert sorted(_rest_zeros(f, None, [])) == ["L", "X"]
    assert _rest_zeros(f, None, [], nonzero=["X"]) == []


def test_a_forward_seed_never_solves_a_rate_the_resting_values_fix():
    model = ["x1 = p - p*x1 - a*x1 + b*x2", "x2 = -p*x2 + a*x1 - b*x2 - c*x2 + d*x3", "x3 = -p*x3 + c*x2 - d*x3"]
    states, pars = ["x1", "x2", "x3"], ["p", "a", "b", "c", "d"]
    rng = random.Random(3)
    sv = {s: rng.randrange(2, P) for s in states}
    pv = {q: rng.randrange(2, P) for q in pars}
    r = solve_forward_modular(model, states, pars, sv, pv, P)
    assert not r["ok"] or all(v % P for v in r["rates"].values())


def test_balances_affine_in_the_states_rest_on_the_graph_of_cramers_rule():
    from symident.detection.bound import balance_degrees
    from symident.detection.observability.rest import _cramer_degree

    a, b, k1, k2, k3, k4, d = spy.symbols("a b k1 k2 k3 k4 d")
    x1, x2, x3, x4 = xs = spy.symbols("x1:5")
    polys = [
        a - k1 * x1 + k4 * x4,
        k1 * x1 - k2 * x2 + b * x3,
        k2 * x2 - (b + k3) * x3,
        k3 * x3 - (k4 + d) * x4,
    ]
    assert balance_degrees(polys) == (16, 4)
    assert _cramer_degree(polys, list(xs)) == 4
    assert _cramer_degree(polys, list(xs[:3])) is None
    assert _cramer_degree([polys[0] * x1] + polys[1:], list(xs)) is None


def test_balances_not_affine_in_the_states_keep_the_bezout_number_and_the_branch_check():
    from symident.detection.bound import balance_degrees
    from symident.detection.observability.rest import _cramer_degree
    from symident.sym.steady import conjugate, conjugate_proven

    k, x1, x2, x3, x4 = spy.symbols("k x1:5")
    xs = (x1, x2, x3, x4)
    polys = (k - x1 * x2, x2 - x3, x3 - x4, x4 - x1)
    assert _cramer_degree(polys, list(xs)) is None
    assert balance_degrees(polys) == (2, 1)
    assert conjugate_proven(polys, xs, {k: 7})
    split = (k**2 - x1 * x2,) + polys[1:]
    assert not conjugate_proven(split, xs, {k: 7})
    assert conjugate(split, xs, {k: 7}) is False


CHAIN = ["a - b*x1^2 - c*x1", "k1*x1 - k2*x2", "k3*x2 - k4*x3", "k5*x3 - k6*x3*x4 - k7*x4"]


def test_states_linear_in_a_balance_are_solved_before_the_conjugacy_test():
    from symident.sym.parse import model_sympify
    from symident.sym.steady import _conjugate

    rng = random.Random(3)
    states = tuple(spy.Symbol(f"x{i}") for i in range(1, 5))
    pars = {spy.Symbol(q): rng.randrange(2, P) for q in ("a", "b", "c", "k1", "k2", "k3", "k4", "k5", "k6", "k7")}
    polys = tuple(model_sympify(e) for e in CHAIN)
    assert _conjugate(polys, states, pars) is True
    # parameter values at which a balance has rational roots: the roots are not conjugate
    pars[spy.Symbol("a")], pars[spy.Symbol("b")], pars[spy.Symbol("c")] = 6, 1, -5
    assert _conjugate(polys, states, pars) is False


def _dict_polys(polys, xs, p):
    return [{m: int(c) % p for m, c in spy.Poly(f, *xs, modulus=p).terms()} for f in polys]


# a feedback loop that one tear variable breaks
T, A, U1, U2 = spy.symbols("t a u1 u2")
LOOP = [2 - A * (1 + T), 3 - U1 * (1 + A) + U2, A * U1 - 2 * U2, 5 - T - T * U2 - T**2 * U1]


def _at(e, t, p):
    """The rational function e of t at t over GF(p), None at a pole."""
    n, d = spy.fraction(spy.cancel(e))
    n, d = int(n.subs(T, t)) % p, int(d.subs(T, t)) % p
    return None if d == 0 else n * pow(d, p - 2, p) % p


def _loop_roots(p):
    """The roots of the loop over GF(p) with no state zero, from the eliminant in t."""
    a = 2 / (1 + T)
    u1 = 3 / (1 + a - a / 2)
    u2 = a * u1 / 2
    num, _ = spy.fraction(spy.cancel(LOOP[3].subs({U1: u1, U2: u2})))
    out = set()
    for f, _ in spy.Poly(num, T, modulus=p).factor_list()[1]:
        if f.degree() == 1:
            c1, c0 = (int(c) % p for c in f.all_coeffs())
            t = -c0 * pow(c1, p - 2, p) % p
            vals = (t, _at(a, t, p), _at(u1, t, p), _at(u2, t, p))
            if all(vals):
                out.add(vals)
    return out


def test_a_feedback_loop_is_solved_through_one_tear_variable():
    from symident.sym.tearing import solve_torn

    for p in (10007, 10009, 10037, 10039):
        roots = solve_torn(_dict_polys(LOOP, [T, A, U1, U2], p), 4, p)[0]
        assert {tuple(x) for x in roots} == _loop_roots(p)


def test_a_feedback_loop_past_the_elimination_cap_is_solved(monkeypatch):
    from symident.sym import gfpoly, steady

    monkeypatch.setattr(gfpoly, "_REDUCE_TERMS_CAP", 0)
    monkeypatch.setattr(steady, "_solve_states_msolve", lambda *a, **k: (None, {"ok": False, "why": "off"}))
    p = next(q for q in (10007, 10009, 10037, 10039) if _loop_roots(q))
    sol, fail = steady._solve_states_fast(_dict_polys(LOOP, [T, A, U1, U2], p), [T, A, U1, U2], p)
    assert fail is None
    assert tuple(int(sol[x]) for x in (T, A, U1, U2)) in _loop_roots(p)


K1, K2, K3, K4 = spy.symbols("k1:5")
# the loop with parameters, and a variant whose eliminant factors for every parameter value
LOOP_K = [K1 - A * (1 + T), K2 - U1 * (1 + A) + U2, A * U1 - 2 * U2, K4 - T - T * U2 - T**2 * U1]
SPLIT_K = LOOP_K[:3] + [(T**2 - K3) * (T - K4)]


def _eliminant_branches(polys, n):
    from symident import session
    from symident.sym import steady

    key = getattr(steady._SYSTEM, "key", None)
    try:
        with session.opened({}) as ses:
            steady._SYSTEM.key = "toy"
            rng = np.random.default_rng(3)
            for p in (10007, 10009, 10037, 10039, 10061, 10067)[:n]:
                for _ in range(4):
                    ks = {K: int(v) for K, v in zip((K1, K2, K3, K4), rng.integers(2, p, 4))}
                    steady._torn_roots(_dict_polys([e.subs(ks) for e in polys], [T, A, U1, U2], p), [T, A, U1, U2], p)
            return steady.eliminant_notes(ses.notes["branches"], ses.notes["eliminants"])
    finally:
        steady._SYSTEM.key = key


def test_eliminant_factor_degrees_at_sample_points_certify_conjugate_roots():
    notes = _eliminant_branches(LOOP_K, 6)
    assert any("are conjugate" in b for b in notes)
    assert not any("lies on one branch" in b for b in notes)


def test_an_eliminant_that_factors_for_every_parameter_is_not_certified():
    notes = _eliminant_branches(SPLIT_K, 6)
    assert not any("are conjugate" in b for b in notes)
    assert any("lies on one branch" in b for b in notes)


def test_the_eliminant_of_a_loop_over_a_small_field_has_the_generic_degree():
    from symident import session
    from symident.sym.tearing import solve_torn

    p = 10037
    rng = np.random.default_rng(5)
    ks = {K: int(v) for K, v in zip((K1, K2, K3, K4), rng.integers(2, p, 4))}
    dps = _dict_polys([e.subs(ks) for e in LOOP_K], [T, A, U1, U2], p)
    for seed in range(40):
        with session.opened({"control": {"seed": seed}}):
            assert solve_torn(dps, 4, p)[2] == 3


def test_irreducibility_over_q_from_factor_degrees_modulo_primes():
    from symident.sym.irreducible import irreducible_over_q

    x = spy.Symbol("x")

    def coeffs(e):
        return [spy.Rational(c) for c in spy.Poly(e, x).all_coeffs()[::-1]]

    assert irreducible_over_q(coeffs(x**5 - x - 1)) is True
    assert irreducible_over_q(coeffs(x**4 + 1)) is True
    assert irreducible_over_q(coeffs((x**2 - 2) * (x**3 + x + 1) / 3)) is False
    assert irreducible_over_q(coeffs((x**2 + 1) ** 2)) is None


def test_conjugacy_over_q_theta_is_proven_only_at_a_point_that_keeps_the_degree():
    from symident.sym.steady import conjugate_proven

    a, x = spy.symbols("a x")
    k1, k2, k3, k4, y1, y2, y3 = spy.symbols("k1 k2 k3 k4 y1 y2 y3")
    P = ((a - 1) * x**3 + x - 2,)
    assert not conjugate_proven(P, (x,), {a: 1})
    assert conjugate_proven(P, (x,), {a: 3})
    assert not conjugate_proven((x**2 - a**2,), (x,), {a: 2})
    assert conjugate_proven((x * (x**2 - a),), (x,), {a: 2})
    chain = (k1 * x - y1, k2 * y1 - y2, k3 * y2 - y3)
    at = {k1: 2, k2: 3, k3: 5, k4: 7}
    assert conjugate_proven(chain + (y3 * x**2 - k4,), (x, y1, y2, y3), at)
    assert not conjugate_proven(chain + (y3 * x - k1 * k2 * k3 * k4**2,), (x, y1, y2, y3), at)


def test_a_proven_rank_on_a_branch_not_shown_to_be_reached_is_verified():
    from symident.detection.core import _on_branch_taken
    from symident.sym.steady import H2

    st = {"status": "proven", "why": "full rank at a point", "error_bound": None}
    taken = "resting states x: several interior roots modulo p, the first is taken"
    for note in (taken, "resting states x: several interior roots modulo p, all conjugate over Q(theta) " + H2):
        out = _on_branch_taken(dict(st), {"branches": [note]})
        assert out["status"] == "verified" and out["error_bound"] is None and out["branch"] == note
    named = "resting states x: several interior roots modulo p, the one taken on x - 1 = 0"
    assert _on_branch_taken(dict(st), {"branches": [named]}) == st
