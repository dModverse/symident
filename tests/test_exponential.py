"""Detection and reduction on models with states inside exponentials, logarithms and
trigonometric functions."""

import pytest
import sympy as spy

import symident as si


def det(f, g, **kw):
    kw.setdefault("cores", 1)
    model = si.Model(f, g, trafo=kw.pop("trafo", None), events=kw.pop("events", None))
    return si.detect(model, **kw)


def f_ab(pre="kE*"):
    return {"A": "kA - kd*A", "B": f"kB - {pre}exp(A)*B"}


G_AB = {"y": "s*B"}


def general(res):
    return [d for d in res.symmetries if d["weights"] is None]


def expr_equal(a, b):
    # exact symbolic equality of two expression strings
    d = spy.sympify(f"({a}) - ({b})".replace("^", "**"))
    return spy.simplify(d) == 0


def event(var, time, value, method):
    return {"var": var, "time": str(time), "value": str(value), "method": method}


def scaled_weights(d, names):
    # weights over `names`, divided by the weight of the first name
    w = {k: float(v) for k, v in d["weights"].items()}
    return [w[k] / w[names[0]] for k in names]


def test_exp_blocks_scaling():
    sc = det(f_ab(""), G_AB, scalings_only=True)
    assert len(sc.symmetries) == 1
    assert set(sc.symmetries[0]["generator"]) == {"B", "kB", "s"}
    # an invariant exponent lets A scale with a
    sc2 = det({"A": "kA - kd*A", "B": "kB - kE*exp(-A/a)*B"}, G_AB, scalings_only=True)
    assert any(set(d["generator"]) == {"A", "a", "kA"} for d in sc2.symmetries)


def test_modular_state_in_exp():
    obs = det(f_ab(""), G_AB)
    assert (obs.rank, obs.dim) == (5, 6)
    assert set(obs.info["coordinates"]) == {"A", "B", "kA", "kB", "kd", "s"}

    tr = det(f_ab(), G_AB, reconstruct=True)
    assert (tr.rank, tr.dim) == (5, 7)
    d = general(tr)
    assert len(d) == 1
    gen = d[0]["generator"]
    assert set(gen) == {"A", "kA", "kE"}
    assert expr_equal(gen["kA"], f"kd*({gen['A']})")
    assert expr_equal(gen["kE"], f"-kE*({gen['A']})")

    # a known initial value removes the translation
    assert general(det(f_ab(), G_AB, trafo={"A": "0"})) == []
    # an observable inside exp() holds the same information as the argument
    assert det({"A": "-k*A"}, {"y": "s*exp(A)"}).identifiable


def test_bases_offsets_hyperbolic():
    g10 = general(det({"A": "kA - kd*A", "B": "kB - kE*exp10(A)*B"}, G_AB, reconstruct=True))[0]["generator"]
    assert expr_equal(g10["kE"], f"-log(10)*kE*({g10['A']})")

    mixed = det({"A": "kA - kd*A", "B": "kB - kE*exp((10 - A)/10)*B + 2^(A/3)*c"}, G_AB, reconstruct=True)
    assert (mixed.rank, mixed.dim) == (6, 8)
    gm = general(mixed)[0]["generator"]
    assert expr_equal(gm["c"], f"-log(2)/3*c*({gm['A']})")
    assert expr_equal(gm["kE"], f"kE/10*({gm['A']})")

    # a shift of u, Vh and a, and a scaling of u, Vh, k and a
    th = det({"x": "tanh((u - Vh)/k) - x", "u": "a - u"}, {"y": "x"})
    assert (th.rank, th.dim) == (3, 5)


def test_events_on_state_in_exp():
    ev0 = event("B", 0, "0", "add")
    add = det(f_ab(), G_AB, reconstruct=True, events=[ev0, event("A", 5, "dA", "add")])
    assert (add.rank, add.dim) == (6, 8)
    assert not any("dA" in (d.get("support") or []) for d in add.symmetries)

    rep = det(f_ab(), G_AB, reconstruct=True, events=[ev0, event("A", 5, "a1", "replace")])
    assert "a1" in general(rep)[0]["support"]

    # a relative dose on A breaks the shift of A that the exponential otherwise absorbs
    for e in (event("A", 5, "2", "multiply"), event("A", 5, "2*A", "replace")):
        mul = det(f_ab(), G_AB, reconstruct=True, events=[ev0, e])
        assert (mul.rank, mul.dim) == (6, 7) and [sorted(d["support"]) for d in mul.symmetries] == [["B", "kB", "s"]]


def test_hodgkin_huxley():
    def gate(a, b, x):
        return f"({a})*(1 - {x}) - ({b})*{x}"

    hh = {
        "V": "(I - gNa*m^3*h*(V - ENa) - gK*n^4*(V - EK) - gL*(V - EL))/C",
        "m": gate("0.1*(V + 40)/(1 - exp(-(V + 40)/10))", "4*exp(-(V + 65)/18)", "m"),
        "h": gate("0.07*exp(-(V + 65)/20)", "1/(1 + exp(-(V + 35)/10))", "h"),
        "n": gate("0.01*(V + 55)/(1 - exp(-(V + 55)/10))", "0.125*exp(-(V + 65)/80)", "n"),
    }
    obs = det(hh, {"y": "V"}, reconstruct=True)
    assert (obs.rank, obs.dim) == (10, 12)
    sc = [d for d in obs.symmetries if d["weights"] is not None]
    assert set(sc[0]["generator"]) == {"C", "I", "gK", "gL", "gNa"}
    gl = general(obs)[0]["generator"]
    assert set(gl) == {"EL", "I"}
    assert expr_equal(gl["I"], f"-gL*({gl['EL']})")
    sc2 = det(hh, {"y": "V"}, scalings_only=True)
    assert set(sc2.symmetries[0]["generator"]) == {"C", "I", "gK", "gL", "gNa"}


def test_translation_gauge_real_coordinates():
    obs = det(f_ab(), G_AB, reconstruct=True)
    # with every coordinate positive the orbit leaves the domain: the section covers part of the orbits
    b = next(b for b in si.reduce(obs).blocks if b["kind"] != "scaling")
    assert b["coverage"] == "partial" and b["pins"]["kA"] == "1" and b["injective"]
    red = si.reduce(obs, positive=["B", "kB", "kd", "kE", "s"])
    assert red.remaining == []
    assert det(f_ab(), G_AB, trafo=red.trafo).identifiable


def test_exp_stage_wide_block():
    # thermal abuse of a Li-ion cell (Hatchard et al. 2001), T measured: eight
    # directions over 25 coordinates, one of them a translation of tsei
    rsei = "Asei*exp(-Esei/T)*csei"
    rne = "Ane*exp(-tsei/tref)*exp(-Ene/T)*cneg"
    rpe = "Ape*exp(-Epe/T)*alpha*(1 - alpha)"
    re_ = "Ae*exp(-Ee/T)*ce"
    f = {
        "csei": f"-{rsei}",
        "cneg": f"-{rne}",
        "tsei": rne,
        "alpha": rpe,
        "ce": f"-{re_}",
        "T": f"(Hsei*Wc*{rsei} + Hne*Wc*{rne} + Hpe*Wp*{rpe} + He*We*{re_} - hA*(T - Ta))/rhocp",
    }
    obs = det(f, {"y": "T"}, reconstruct=True)
    assert len(obs.symmetries) == 8
    red = si.reduce(obs)
    assert red.remaining == []
    inv = [s for b in red.blocks for s in (b.get("invariants") or [])]
    assert any("exp(" in str(s) for s in inv)
    assert det(f, {"y": "T"}, trafo=red.trafo).identifiable


def test_time_is_clock():
    f = {"x": "A*exp(-lam*time) - d*x"}
    obs = det(f, {"y": "s*x"}, reconstruct=True)
    assert "time" not in obs.info["coordinates"]
    assert len(obs.symmetries) == 1
    assert set(obs.symmetries[0]["generator"]) == {"A", "s", "x"}
    sc = det(f, {"y": "s*x"}, scalings_only=True)
    assert len(sc.symmetries) == 1
    assert set(sc.symmetries[0]["generator"]) == {"A", "s", "x"}


def test_log_and_fractional_powers():
    # Gompertz growth: x and K scale together, the scale s inversely
    gz = {"x": "a*x*log(K/x)"}
    gg = {"y": "s*x"}
    for m in (False, True):
        r = det(gz, gg, scalings_only=m, reconstruct=True)
        assert len(r.symmetries) == 1
        assert r.symmetries[0]["weights"] is not None
        assert scaled_weights(r.symmetries[0], ["K", "s", "x"]) == [1, -1, 1]
    obs = det(gz, gg, reconstruct=True)
    assert set(obs.info["coordinates"]) == {"x", "K", "a", "s"}
    red = si.reduce(obs)
    assert red.remaining == []
    assert det(gz, gg, trafo=red.trafo).identifiable
    # without signs the rank is the same, and log() is named in the limits
    free = det(gz, gg, positive=False)
    assert (free.rank, free.dim) == (obs.rank, obs.dim)
    assert any("not declared positive" in x or "needs a positive" in x for x in free.info["limits"])

    # sqrt: x scales by lambda^2, k by lambda, s by lambda^-2
    sq = {"x": "-k*sqrt(x)"}
    for m in (False, True):
        r = det(sq, gg, scalings_only=m, reconstruct=True)
        assert len(r.symmetries) == 1
        assert scaled_weights(r.symmetries[0], ["k", "s", "x"]) == [1, -2, 2]


def test_events_abs_log_of_sums():
    gz = {"x": "a*x*log(K/x)"}
    gg = {"y": "s*x"}
    # a known dose separates s and K; log(2) enters exactly, as a known constant
    assert det(gz, gg, events=[event("x", 0, "2", "replace")]).identifiable
    # a dose in a parameter joins the coordinate change
    r = det(gz, gg, events=[event("x", 0, "D", "replace")], reconstruct=True)
    assert set(r.symmetries[0]["generator"]) == {"D", "K", "s"}
    # an added dose in log coordinates: a known one breaks the scaling, a free one scales with it
    assert det(gz, gg, events=[event("x", 3, "1", "add")]).identifiable
    r = det(gz, gg, events=[event("x", 3, "D", "add")], reconstruct=True)
    assert (r.rank, r.dim) == (4, 5) and set(r.symmetries[0]["generator"]) == {"D", "K", "s", "x"}

    # abs() of a positive state resolves; max() of a state and a parameter switches
    r = det({"x": "-k*abs(x)*x"}, gg, reconstruct=True)
    assert set(r.symmetries[0]["generator"]) == {"k", "s", "x"}
    r = det({"x": "-k*max(x, c)"}, gg, scalings_only=True)
    assert r.info["switching"]["surfaces"] == ["c - x = 0"]
    assert r.symmetries[0]["weights"] == {"x": "1", "c": "1", "s": "-1"}

    # log(c + x): c and x trade places, mapped back by the chain rule
    fc = {"x": "-k*log(c + x)"}
    gc = {"y": "s*(c + x)"}
    r = det(fc, gc, reconstruct=True)
    assert len(r.symmetries) == 1
    gen = r.symmetries[0]["generator"]
    assert set(gen) == {"c", "x"}
    assert expr_equal(gen["x"], f"-({gen['c']})")
    red = si.reduce(r)
    assert det(fc, gc, trafo=red.trafo).identifiable
    # log(1 + K/x) = log(K + x) - log(x): x keeps log(x), K takes the coordinate log(K + x)
    for _ in range(3):
        r = det({"x": "r*x*log(1 + K/x)"}, gg)
        assert r.rank == 3
        assert set(r.symmetries[0]["support"]) == {"K", "s", "x"}


def test_trig_half_angle():
    pend = {"th": "om", "om": "-grav/len*sin(th) - b*om"}
    r = det(pend, {"y": "th"})
    assert (r.rank, r.dim) == (4, 5)
    assert set(r.symmetries[0]["generator"]) == {"grav", "len"}
    assert r.symmetries[0]["weights"] is not None

    # pi is the number, not a coordinate
    r = det({"x": "-k*x + A*cos(2*pi*w*time + ph)"}, {"y": "c*x"})
    assert set(r.info["coordinates"]) == {"x", "A", "c", "k", "w", "ph"}
    assert set(r.symmetries[0]["generator"]) == {"A", "c", "x"}
    # angle terms that sum to zero leave their factor free
    r = det({"x": "-a*x + k*(sin(pi*(time + 1)) + sin(pi*time))"}, {"y": "x"}, trafo={"x": "1"})
    assert set(r.info["coordinates"]) == {"a", "k"} and (r.rank, r.dim) == (1, 2)

    # a direction that is no scaling comes back in the full angle
    r = det({"x": "-k*x"}, {"y": "sin(a)*x"}, reconstruct=True)
    gen = general(r)[0]["generator"]
    assert set(gen) == {"a", "x"}
    assert "tan" not in " ".join(str(v) for v in gen.values())
    assert expr_equal(f"({gen['x']})*sin(a)", f"-x*cos(a)*({gen['a']})")
    r = det({"x": "-k*x"}, {"y": "cos(a + b)*x"})
    assert (r.rank, r.dim) == (2, 4)

    # a later event restarts the half angle, a reset as well as a shift
    fs = {"x": "-k*sin(x)"}
    ev = [event("x", 0, "x0", "replace"), event("x", 1, "x1", "replace")]
    assert det(fs, {"y": "c*x"}, events=ev).identifiable
    ev[1]["method"] = "add"
    assert det(fs, {"y": "c*x"}, events=ev).identifiable
    with pytest.raises(Exception, match=r"sin\(exp"):
        det({"x": "-k*sin(exp(x))"}, {"y": "x"})


def test_log_and_powers_of_sums_products():
    pos = ["x", "y", "k1", "k2", "d1", "d2", "K", "a"]

    def run(fx):
        return det({"x": fx, "y": "k2 - d2*y"}, {"h1": "x", "h2": "y"}, positive=pos)

    # a log of a sum of states, the coordinate log(1 + x + y) in place of y
    assert run("k1 - d1*x*log(1 + x + y)").identifiable
    # a free Hill exponent of a sum
    assert run("k1*(x + y)^n/(K^n + (x + y)^n) - d1*x").identifiable
    # a fractional power of a product splits into powers of the factors
    assert run("k1*sqrt(x*y) - d1*x").identifiable
    # a free power of a product: a and k1 enter only as k1*a^n
    r = run("k1*(a*y)^n - d1*x")
    assert len(r.symmetries) == 1
    assert set(r.symmetries[0]["support"]) == {"a", "k1"}


def test_a_numeric_base_with_a_free_exponent_adds_no_coordinate():
    m = si.Model({"x": "-k*D^n/(D^n+h)*x"}, {"y": "x"}, conditions={"rows": ["a", "b", "c"], "cols": {"D": [2, 3, 5]}})
    r = si.detect(m, reconstruct=True, cores=1)
    assert r.identifiable and set(r.info["coordinates"]) == {"x", "k", "n", "h"}


def test_numeric_bases_with_shared_primes():
    m = si.Model(
        {"x": "-k*D^n/(D^n+h)*x"}, {"y": "x"}, conditions={"rows": list("abcd"), "cols": {"D": [1, 3, 10, 30]}}
    )
    assert si.detect(m, cores=1).identifiable


def test_exponents_dependent_up_to_a_constant():
    kempt = "(kmin + (kmax-kmin)/2*(tanh(5/(2*(1-b))*(Qs1+Qs2-b)) - tanh(5/(2*c)*(Qs1+Qs2-c)) + 2))"
    odes = {"Qs1": "-kmax*Qs1", "Qs2": "-%s*Qs2 + kmax*Qs1" % kempt, "Qg": "-kabs*Qg + %s*Qs2" % kempt}
    m = si.Model(odes, {"Ra": "kabs*Qg"}, trafo={"Qs1": "1", "Qs2": "0", "Qg": "0"})
    assert si.detect(m, cores=1).identifiable


def test_a_free_exponent_of_a_sum_and_of_its_summand():
    e = "Em*tau^n*A^n/((A+KA)^n + tau^n*A^n)"
    r = si.detect(si.Model({"A": "1"}, {"E": e}, trafo={"A": "1"}), cores=1)
    assert r.identifiable and not r.info["errors"]


def test_a_free_exponent_of_a_condition_value_and_of_zero():
    odes = {
        "S": "kg*S - (kd + Emax*C^gam/(EC50^gam + C^gam))*S - (kg-kd)*(S+R)/Bmax*S",
        "R": "(kg-kd)*(S+R)/Bmax*S - kd*R",
    }
    grid = {"rows": ["c0", "c1", "c4", "c16"], "cols": {"C": [0, 1, 4, 16]}}
    m = si.Model(odes, {"cfu": "S + R"}, trafo={"S": "S0", "R": "0"}, conditions=grid, fixed=["C"])
    assert si.detect(m, cores=1).identifiable
    odes["C"] = "0"
    m = si.Model(odes, {"cfu": "S + R"}, trafo=[{"S": "S0", "R": "0", "C": str(c)} for c in (1, 4, 16)])
    r = si.detect(m, cores=1)
    assert (r.rank, r.dim) == (6, 7)


def test_a_state_under_a_free_exponent_that_starts_at_zero_is_expanded():
    # x^a is not analytic at x = 0: the kernel expands it in t and (c t^k)^a
    odes = {"x": "-k*x + u0", "z": "x^a/(g^a + x^a) - m*z"}
    r = si.detect(si.Model(odes, {"y": "z"}, trafo={"x": "0", "z": "0"}), cores=1)
    assert (r.rank, r.dim) == (4, 5) and r.info["lie_certified"] and r.info["rank_proven"] is not None
    r = si.detect(si.Model(odes, {"y": "z"}, trafo={"x": "x0", "z": "0"}), reconstruct=True, cores=1)
    assert "zoo" not in r.info["coordinates"]


def test_a_declared_positive_expression_recasts_the_logarithm():
    m = si.Model({"x": "s*x^a*(1-x) - (1-s)*x*(1-x)^a"}, {"y": "x"})
    r = si.detect(m, positive=["s", "a", "x", "1-x"], cores=1)
    assert r.rank == r.dim
    m = si.Model({"x": "-k*log(1-x)"}, {"y": "x"})
    free = si.detect(m, positive=["k", "x"], cores=1)
    assert free.identifiable and any("needs a positive" in x for x in free.info["limits"])
    assert si.detect(m, positive=["k", "x", "1-x"], cores=1).identifiable


def test_powers_of_a_sum_with_symbolic_and_high_exponents():
    odes = {
        "Ac": "-ke*Ac",
        "x1": "l0*x1/(1 + (l0/l1*(x1+x2+x3+x4))^psi)^(1/psi) - k2*Ac*x1",
        "x2": "k2*Ac*x1 - k1*x2",
        "x3": "k1*(x2 - x3)",
        "x4": "k1*(x3 - x4)",
    }
    ev = [{"var": "Ac", "time": 1, "value": 1, "method": "add"}]
    tr = {"Ac": "0", "x2": "0", "x3": "0", "x4": "0"}
    assert si.detect(si.Model(odes, {"y": "x1+x2+x3+x4"}, events=ev, trafo=tr, fixed=["ke"]), cores=1).identifiable
    odes12 = dict(odes, x1=odes["x1"].replace("psi", "12"))
    assert si.detect(si.Model(odes12, {"y": "x1+x2+x3+x4"}, events=ev, trafo=tr, fixed=["ke"]), cores=1).identifiable


def test_a_high_power_of_a_state_beside_a_free_scale():
    base = {"h": "(-p0*(h^8 - p1) + p2*(h - p1) - (T - p3))/C", "T": "kT", "I": "T"}
    r = si.detect(
        si.Model(base, {"y": "a + b*h + g*I"}, trafo={"T": "1/3", "kT": "2/7", "I": "0"}, fixed=["kT"]),
        reconstruct=True,
        cores=1,
    )
    assert (r.rank, r.dim) == (7, 9) and {s.level for s in r.symmetries} == {"exact"}


def test_a_free_exponent_of_a_parameter_keeps_the_exponent_as_a_coordinate():
    # c^p enters as one value: (c, p) -> (c^l, p/l) is the direction; p once vanished from the coordinates
    m = si.Model({"x": "-k*x"}, {"y": "c^p*x*s"}, trafo={"x": "1"})
    r = si.detect(m, reconstruct=True, cores=1)
    assert sorted(r.info["coordinates"]) == ["c", "k", "p", "s"] and (r.rank, r.dim) == (2, 4)
    assert all(s.level == "exact" for s in r.symmetries)
    # a pin of log(c) at one is c = exp(1), which the model reads as Euler's number, not as a symbol E
    red = r.reduce()
    assert red.trafo["c"] == "exp(1)" and red.checks["invariants"] and red.checks["loop"]["ok"]


def test_a_large_integer_power_costs_a_logarithmic_tape():
    from symident.sym.tape import _emit_tape_shared

    x = spy.Symbol("x")
    n = 10**13
    op = _emit_tape_shared([x**n], [x ** (-n)], {"x": 0}, 1)[0]
    # square and multiply: below 2 log2(n) products per power, the inverse shared
    assert len(op) <= 2 * n.bit_length() + 2


def test_degrees_past_the_dense_limit_come_from_the_expression_tree():
    from symident.detection.bound import _total_degree, _vector_degree

    x, y = spy.symbols("x y")
    n = 10**13
    assert _total_degree(x**n * (1 - y) - x ** (n // 3) * y, [x, y]) == n + 1
    assert _vector_degree([(x**n * (1 - y) - x ** (n // 3) * y) / (1 + x ** (n // 2))]) == n + 1


# the sodium current of Luo-Rudy 1991 with the gates h and j in the branch V >= -40, and the inward rectifier
LR91_RATES = {
    "am": "0.32*(V+47.13)/(1-exp(-0.1*(V+47.13)))",
    "bm": "0.08*exp(-V/11)",
    "bh": "1/(0.13*(1+exp((V+10.66)/(-11.1))))",
    "bj": "0.3*exp(-2.535e-7*V)/(1+exp(-0.1*(V+32)))",
    "aK": "1.02/(1+exp(0.2385*(V-EK1-59.215)))",
    "bK": "(0.49124*exp(0.08032*(V-EK1+5.476)) + exp(0.06175*(V-EK1-594.31)))/(1+exp(-0.5143*(V-EK1+4.753)))",
}


def test_a_heart_model_with_unround_rates_keeps_to_small_degrees():
    r = LR91_RATES
    f = {
        "V": f"-(gNa*m^3*h*j*(V - ENa) + gK1*({r['aK']})/(({r['aK']}) + ({r['bK']}))*(V - EK1))/Cm",
        "m": f"{r['am']}*(1-m) - {r['bm']}*m",
        "h": f"-{r['bh']}*h",
        "j": f"-{r['bj']}*j",
    }
    res = det(f, {"y": "V"})
    assert (res.rank, res.dim) == (6, 9)
    gens = sorted(sorted(d["generator"]) for d in res.symmetries)
    assert gens == [["Cm", "gK1", "gNa"], ["gNa", "h"], ["gNa", "j"]]
    assert res.info["lie_certified"]
    assert res.info["order_bound"] is None
    assert res.info["order_bound_why"].startswith("the Schwartz-Zippel bound reaches 1")


def test_a_logarithm_of_a_state_and_a_parameter_leaves_the_parameter_constant():
    # A in terms of log(A + x^2) would move with the state
    res = si.detect(si.Model({"x": "-k*x"}, {"y": "x*log(A + x^2)"}, positive=True), cores=1)
    assert res.identifiable
    assert sorted(res.info["coordinates"]) == ["A", "k", "x"]


def test_logarithms_of_two_states_in_each_other_and_a_fixed_start():
    # two reversal potentials: each logarithm holds both states, which start at numbers
    f = {"K": "-c*K", "N": "-d*N", "O": "-k*O", "P": "k*O - m*P"}
    g = {"y": "g*O*log((1 + 2*R)/(N + R*K)) + h*P*log((1 + 2*S)/(N + S*K))"}
    res = si.detect(si.Model(f, g, trafo={"K": "10", "N": "1", "O": "1", "P": "0"}, positive=True), cores=1)
    assert res.identifiable
    assert sorted(res.info["coordinates"]) == sorted("RScdghkm")


def test_scalings_and_degrees_past_the_expansion_cap(monkeypatch):
    # read off the expression tree they are those of the expanded expression
    from symident.detection import bound
    from symident.sym import scaling

    X = spy.symbols("x y z")
    x, y, z = X
    e = (x * y + z**2) ** 3 * (x + 2 * y) / ((x**2 + y**2) * (z + x) ** 2 * z**3)

    def rows():
        scaling._expanded.cache_clear()
        scaling._expr_rows.cache_clear()
        return spy.Matrix([[dict(r).get(j, 0) for j in range(3)] for r in scaling._expr_rows(e, -1, X)])

    full = rows()
    monkeypatch.setattr(scaling, "_TERMS", 1)
    tree = rows()
    assert full.rank() == tree.rank() == full.col_join(tree).rank() == 2
    assert bound._total_degree(spy.fraction(e)[0], X) == 7
