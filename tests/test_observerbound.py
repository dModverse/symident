"""The error bound of a count by the cascade: the degree of the data in theta and the numerator of the bound."""

import sympy as spy

from symident.detection import observerbound as ob


def test_the_data_times_beta_are_polynomials_within_the_degree_bound():
    k1, k2, c, a = spy.symbols("k1 k2 c a")
    x1, x2 = spy.symbols("x1 x2")
    st, coords = [x1, x2], [k1, k2, c, a]
    F = [-k1 * x1, k1 * x1 - k2 * x2]
    G = [(x1 + x2) / (c + x1)]
    x0 = [a, 1 / (1 + a)]
    delta, mu = ob.data_degree(st, F, G, x0, coords)
    J = 2
    L = ob.lam(delta, mu, J)
    Q = spy.Integer(1)
    Qg = spy.denom(spy.together(G[0]))
    W = spy.Integer(1) + a
    at = {x1: x0[0], x2: x0[1]}

    def lift(e):
        return spy.cancel(W**delta * e.xreplace(at))

    beta = lift(Q) ** (2 * J) * lift(Qg) ** (J + 1)
    assert spy.Poly(beta, *coords).total_degree() <= L
    h = G[0]
    for _ in range(J + 1):
        v = spy.cancel(beta * h.xreplace(at))
        assert spy.fraction(v)[1].is_number
        assert spy.Poly(spy.expand(v), *coords).total_degree() <= L
        h = spy.cancel(sum(F[i] * spy.diff(h, s) for i, s in enumerate(st)))


def test_the_numerator_adds_the_systems_the_skipped_runs_and_the_drops():
    rec = {
        "lam": 5,
        "systems": [
            {"rows": [(2, 0), (1, 0)], "unknowns": 4, "counted": True},
            {"rows": [(1, 0), (1, 0)], "unknowns": 4, "counted": False},
        ],
        "drops": [2],
        "divides": [(1, 2, 1)],
    }
    assert ob.cascade_bound(rec)["numerator"] == 16 + 4 + 10 + 15


def test_a_run_with_a_pivot_reaches_the_aim_and_an_unknown_weight_gives_no_bound():
    rows = [(2 + k, 2) for k in range(4)] + [(2, 0), (2, 1), (2, 0), (4, 0)]
    rec = {"data": {"delta": 2, "mu": 1, "order": 8}, "systems": [{"rows": rows, "unknowns": 6}], "drops": [1, 1]}
    need = ob.bits_needed(rec)
    rec["bits"] = need
    got = ob.cascade_bound(rec)
    assert got["bound"] is not None and got["bound"] <= 1e-6 and got["why"] is None
    rec["systems"][0]["rows"][0] = (2, None)
    got = ob.cascade_bound(rec)
    assert got["bound"] is None and "weight" in got["why"]
