"""Coordinate changes: signs, logarithms, exponents and their back-substitution."""

import sympy as spy

from ..errors import InapplicableError
from .domain import declared, is_positive
from .factor import factor
from .parse import EXPAND_TERMS, _make_local_parse, _make_parse, term_count, to_r

_HYPERBOLIC = (spy.sinh, spy.cosh, spy.tanh, spy.coth, spy.sech, spy.csch)


def _hyp_to_exp(e):
    """Hyperbolic functions written in exponentials."""
    e = spy.sympify(e)
    if not e.has(*_HYPERBOLIC):
        return e
    return e.replace(lambda x: isinstance(x, _HYPERBOLIC), lambda x: x.rewrite(spy.exp))


def _has_exp(e):
    """Whether e contains an exponential or the number E."""
    e = spy.sympify(e)
    return e.has(spy.E) or any(_exp_atom(a) is not None for a in e.atoms(spy.exp, spy.Pow))


def _strip_log_obs(g):
    """kappa*(sum a_i log(h_i)) + c as the equivalent prod h_i^a_i * exp(c/kappa); other forms are unchanged."""
    g = spy.sympify(g)
    logs = [a for a in g.atoms(spy.log) if not a.args[0].is_number]
    if not logs:
        return g
    consts = [spy.Integer(1)] + [a for a in g.atoms(spy.log) if a.args[0].is_number]
    dums = [spy.Dummy() for _ in logs]
    gd = g.xreplace(dict(zip(logs, dums)))
    for kap in consts:
        g2 = spy.expand(gd * kap)
        coeffs = [g2.coeff(d) for d in dums]
        rest = spy.expand(g2 - sum(c * d for c, d in zip(coeffs, dums)))
        if rest.has(*dums):
            continue
        if not all(c.is_Rational for c in coeffs):
            continue
        if any(not a.args[0].is_number for a in rest.atoms(spy.log)):
            continue
        out = spy.Integer(1)
        for c, L in zip(coeffs, logs):
            out = out * L.args[0] ** c
        for t in spy.Add.make_args(rest):
            nl = [a for a in t.atoms(spy.log) if a.args[0].is_number]
            out = out * (nl[0].args[0] ** spy.cancel(t / nl[0]) if len(nl) == 1 else spy.exp(t))
        if not out.atoms(spy.log):
            return out
    return g


def _exp_atom(e):
    """(base, exponent) of an exponential atom with a numeric base, else None."""
    if isinstance(e, spy.exp):
        return spy.E, e.args[0]
    if e.is_Pow and e.base.is_number and e.base.is_positive and not e.exp.is_number:
        return e.base, e.exp
    return None


def _detect_log_params(exprs, states):
    """{theta: base} of the parameters in exponents base^(sum of c*theta + k), c rational; occurrences elsewhere are not
    checked."""
    base_of, bad = {}, set()
    for e in exprs:
        for at in spy.sympify(e).atoms(spy.exp, spy.Pow):
            be = _exp_atom(at)
            if be is None:
                continue
            base, ex = be
            terms = spy.expand(ex).as_coefficients_dict()
            k = terms.pop(spy.Integer(1), spy.Integer(0))
            # a base that holds symbols is no constant: base^theta would tie two coordinates, which the free
            # power recast handles
            ok = base.is_number and (k == 0 or (base != spy.E and base.is_Rational and k.is_Integer))
            for t, cf in terms.items():
                if not (t.is_Symbol and cf.is_Rational and t not in states) or not ok:
                    bad |= ex.free_symbols
                    break
                if base_of.get(t, base) != base:
                    bad.add(t)
                base_of[t] = base
    return {t: b for t, b in base_of.items() if t not in bad}


def _log_param_denominators(base_of, exprs):
    """Per parameter the lcm L of the denominators of the exponent coefficients, so that X = base^(theta/L) occurs in
    integer powers."""
    den = {t: 1 for t in base_of}
    for e in exprs:
        for at in spy.sympify(e).atoms(spy.exp, spy.Pow):
            be = _exp_atom(at)
            if be is None:
                continue
            for t, cf in spy.expand(be[1]).as_coefficients_dict().items():
                if t in den and cf.is_Rational:
                    den[t] = int(spy.ilcm(den[t], cf.q))
    return den


def _log_param_sub(lp):
    """Function that rewrites base^(sum c_i theta_i + k) as base^k * prod X_i^(c_i L_i), lp: theta -> (X, base[, L])."""

    def repl(at):
        be = _exp_atom(at)
        if be is None:
            return at
        base, ex = be
        terms = spy.expand(ex).as_coefficients_dict()
        k = terms.pop(spy.Integer(1), spy.Integer(0))
        if not terms or any(t not in lp or lp[t][1] != base for t in terms):
            return at
        out = base**k if k != 0 else spy.Integer(1)
        for t, cf in terms.items():
            L = lp[t][2] if len(lp[t]) > 2 else 1
            out = out * lp[t][0] ** (cf * L)
        return out

    def sub(e):
        e = spy.sympify(e)
        if not lp:
            return e
        return e.replace(lambda x: _exp_atom(x) is not None, repl)

    return sub


def _log_params_only_in_atoms(base_of, exprs):
    """The candidates that the substitution eliminates, i.e. those that occur only in exponents."""
    base_of = dict(base_of)
    while base_of:
        sub = _log_param_sub({t: (spy.Dummy(), b) for t, b in base_of.items()})
        left = set()
        for e in exprs:
            left |= sub(e).free_symbols
        drop = [t for t in base_of if t in left]
        if not drop:
            break
        for t in drop:
            del base_of[t]
    return base_of


def sign_chart(f, gs, positive):
    """The model with abs() and sign() resolved by the declared signs as {'f', 'g'}, or {'why': ...} if undecided."""
    fl = dict(f)
    gl = [dict(g) for g in gs]
    lines = list(fl.values()) + [v for g in gl for v in g.values()] + [str(k) for k in fl]
    local, parse = _make_local_parse(lines)
    local = dict(local)
    local.update({"abs": spy.Abs, "sign": spy.sign})
    parse = _make_parse(local)
    pos, _ = declared(positive)
    names = {str(sym) for sym in local.values() if isinstance(sym, spy.Symbol)}
    to_pos = {spy.Symbol(n): spy.Symbol(n, positive=True) for n in names if pos is None or n in pos}
    back = {v: k for k, v in to_pos.items()}

    def one(k, rhs):
        if any(t in rhs for t in ("max(", "min(", "pmax(", "pmin(", "ifelse(", "Heaviside(")):
            raise InapplicableError(
                "%s: max, min and steps are not analytic; analyze each regime separately, e.g. through `conditions`" % k
            )
        e = parse(rhs).xreplace(to_pos)
        if e.atoms(spy.Abs, spy.sign):
            raise InapplicableError(
                "%s: the sign inside abs() or sign() is not decided by the coordinates declared `positive`" % k
            )
        return to_r(e.xreplace(back))

    try:
        Fn = {k: one(k, str(v)) for k, v in fl.items()}
        Gn = [{k: one(k, str(v)) for k, v in g.items()} for g in gl]
    except ValueError as err:
        return {"why": str(err)}
    return {"f": Fn, "g": Gn}


def _log_numbers(e, consts):
    """Logarithms of positive rationals as sums of lognum_p over their prime factors, collected in consts."""
    rep = {}
    for a in e.atoms(spy.log):
        n = a.args[0]
        if not n.is_number:
            continue
        n = spy.nsimplify(n)
        if not (n.is_Rational and n > 0):
            raise InapplicableError("log(%s) of a number that is not a positive rational" % n)
        out = spy.Integer(0)
        for q, sgn in ((n.p, 1), (n.q, -1)):
            for pr, ex in spy.factorint(q).items():
                sym = spy.Symbol("lognum_%d" % pr)
                consts.add(str(sym))
                out += sgn * ex * sym
        rep[a] = out
    return e.xreplace(rep)


# degree past which a log argument is split by common factors only, not factored
_FACTOR_DEGREE = 8


def _split(u):
    """u over a common denominator, factored, or with only the common factors extracted when the degree is high."""
    t = spy.together(u)
    try:
        deg = max((spy.Poly(x, *x.free_symbols).total_degree() if x.free_symbols else 0) for x in spy.fraction(t))
    except (spy.PolynomialError, spy.GeneratorsNeeded):
        deg = 0
    return spy.factor_terms(t) if deg > _FACTOR_DEGREE else factor(t)


def _over_exp(e, L):
    """`e` * exp(-L), expanded if the number of terms is small, else divided term by term."""
    if term_count(e) <= EXPAND_TERMS:
        return spy.powsimp(spy.expand(e * spy.exp(-L)))
    return spy.Add(*[spy.powsimp(t * spy.exp(-L)) for t in spy.Add.make_args(e)])


def log_arg_chart(f, gs, positive, taken, ics=None, skip=()):
    """Model in L = log(a + b*v) for positive arguments of log() and of fractional powers except `skip`; None
    if the model is unchanged, {'why': ...} if an initial value or a logarithm excludes the substitution."""
    fl = dict(f)
    gl = [dict(g) for g in gs]
    il = [dict(ic) for ic in (ics or [])]
    lines = (
        list(fl.values())
        + [v for g in gl for v in g.values()]
        + [v for ic in il for v in ic.values()]
        + [str(k) for k in fl]
        + [str(t) for t in taken]
    )
    # conditions repeat the same texts: each distinct text is parsed and normalized once
    _, parse = _make_local_parse(list(dict.fromkeys(str(x) for x in lines)))
    pos, _ = declared(positive)

    def is_pos(sym):
        return pos is None or str(sym) in pos

    # a power of a product splits into powers of the positive factors, and a non-integer
    # power of a sum becomes exp(exponent*log(sum)), which the log coordinates make rational
    def norm(e):
        P = {x: spy.Symbol(str(x), positive=True) for x in e.free_symbols if is_pos(x)}
        e = spy.expand_power_base(e.xreplace(P), deep=True)
        e = e.xreplace({v: k for k, v in P.items()})
        return e.replace(
            lambda x: x.is_Pow and x.base.is_Add and not x.exp.is_number, lambda x: spy.exp(x.exp * spy.log(x.base))
        )

    def sum_powers(e):
        # u^c of a sum u with c not an integer is exp(c*log(u)): the base u is treated like log(u)
        return [pw.base for pw in e.atoms(spy.Pow) if pw.base.is_Add and pw.exp.is_Rational and not pw.exp.is_Integer]

    normal = {}

    def normal_of(v):
        v = str(v)
        if v not in normal:
            normal[v] = norm(parse(v))
        return normal[v]

    F = {k: normal_of(v) for k, v in fl.items()}
    G = [{k: normal_of(v) for k, v in g.items()} for g in gl]
    I = [{k: normal_of(v) for k, v in ic.items()} for ic in il]
    # the distinct expressions of the observables, in the order of their first occurrence
    G_exprs = list(dict.fromkeys(e for g in G for e in g.values()))
    g_texts = list(dict.fromkeys(str(v) for g in gl for v in g.values()))
    normed = (
        any(spy.simplify(F[k] - parse(str(v))) != 0 for k, v in fl.items())
        or any(spy.simplify(normal[v] - parse(v)) != 0 for v in g_texts)
        or any(sum_powers(e) for e in list(F.values()) + G_exprs)
    )
    states = {spy.Symbol(k) for k in fl}
    one, zero = spy.Integer(1), spy.Integer(0)

    def positive_on(e):
        # sign certificate on the declared domain: coordinates are real, the declared ones positive
        return is_positive(e, positive)

    chart = {}  # v -> (a, b)

    skip = {str(x) for x in skip}

    contested = set()

    def claim(v, a, b):
        if str(v) in skip:
            return
        if v in chart and (spy.simplify(chart[v][0] - a) != 0 or spy.simplify(chart[v][1] - b) != 0):
            # two logarithms of one symbol: no coordinate change, the recasts take the powers and logarithms
            contested.add(v)
            return
        chart[v] = (a, b)

    def reads(e, v):
        # whether e holds v once the symbols of the chart are written out
        seen, todo = set(), set(e.free_symbols)
        while todo:
            x = todo.pop()
            if x == v:
                return True
            seen.add(x)
            if x in chart:
                todo |= (chart[x][0].free_symbols | chart[x][1].free_symbols) - seen
        return False

    # pass 0 claims log(v) and v^(p/q) of symbols, pass 1 the affine arguments, so a
    # plain logarithm keeps the symbol whatever the order of the terms
    def scan(e, ps):
        e = e.xreplace({at: spy.log(_split(at.args[0])) for at in e.atoms(spy.log)})
        e = spy.expand_log(e, force=True)
        args = [at.args[0] for at in e.atoms(spy.log)] + [_split(u) for u in sum_powers(e)]
        for arg in sorted(set(args), key=spy.default_sort_key):
            if arg.is_number:
                continue
            if arg.is_Symbol:
                if is_pos(arg) and ps == 0:
                    claim(arg, zero, one)
                continue
            if ps == 0:
                continue
            # affine in one symbol, a state first, then a parameter; a and b may hold
            # other coordinates
            if not positive_on(arg):
                continue
            done = False
            for v in sorted(arg.free_symbols, key=lambda x: (x not in states, str(x))):
                b = spy.diff(arg, v)
                if v in b.free_symbols or b == 0:
                    continue
                a = spy.expand(arg - b * v)
                if v in chart and (spy.simplify(chart[v][0] - a) != 0 or spy.simplify(chart[v][1] - b) != 0):
                    continue
                # coordinates that read each other are no substitution
                if reads(a, v) or reads(b, v):
                    continue
                # a parameter in a coordinate that holds a state would move with the state
                if v not in states and (a.free_symbols | b.free_symbols) & states:
                    continue
                claim(v, a, b)
                done = True
                break
            if not done:
                continue  # left to the function recast of the tapes
        for pw in e.atoms(spy.Pow):
            if pw.base.is_Symbol and pw.exp.is_Rational and not pw.exp.is_Integer:
                if is_pos(pw.base) and ps == 0:
                    claim(pw.base, zero, one)

    try:
        for ps in (0, 1):
            for e in F.values():
                scan(e, ps)
            for e in G_exprs:
                scan(_strip_log_obs(e), ps)
        # a free-exponent base with a given initial value has no leaf for the recast; a state that
        # starts at 0 keeps the name, and the kernel expands the free powers of that state at the start;
        # each name and each value object is tested once
        names, zero_names, is0 = set(), set(), {}
        for ic in I:
            names.update(ic.keys())
            for k in ic.keys() & fl.keys():
                v = ic[k]
                z = is0.get(id(v))
                if z is None:
                    z = is0[id(v)] = bool(v == 0)
                if z:
                    zero_names.add(k)
        given = {spy.Symbol(k) for k in names}
        at_zero = {spy.Symbol(k) for k in zero_names if spy.Symbol(k) in states}
        for e in list(F.values()) + G_exprs:
            for pw in e.atoms(spy.Pow):
                if pw.base in given and pw.base not in at_zero and not pw.exp.is_number and is_pos(pw.base):
                    claim(pw.base, zero, one)

        def charted():
            # the names whose symbol the chart holds
            return {str(v) for v in chart if spy.Symbol(str(v)) in chart}

        # an initial value of a transformed state enters as the logarithm of the argument
        while True:
            n0 = len(chart)
            held = charted()
            for ic in I:
                for k, _e in ic.items():
                    if k not in held:
                        continue
                    ks = spy.Symbol(k)
                    if ks in chart:
                        a, b = chart[ks]
                        at0 = {spy.Symbol(n): x for n, x in ic.items()}
                        for ps in (0, 1):
                            scan(spy.log((a + b * ks).xreplace(at0)), ps)
                        held = charted()
            if len(chart) == n0:
                break
    except ValueError as err:
        return {"why": str(err)}
    # an affine coordinate change turns a free power of the symbol into a power of a sum
    for e in list(F.values()) + G_exprs:
        for pw in e.atoms(spy.Pow):
            v = pw.base
            if v in chart and not pw.exp.is_number and chart[v] != (zero, one):
                contested.add(v)
    for v in contested:
        chart.pop(v, None)
    if not chart and not normed:
        return None

    used = {str(t) for t in taken} | {str(k) for k in fl}
    L = {}
    for v in sorted(chart, key=str):
        nm = "log_%s" % v
        while nm in used:
            nm += "_"
        used.add(nm)
        L[v] = spy.Symbol(nm, real=True)
    sub0 = {v: (spy.exp(L[v]) - chart[v][0]) / chart[v][1] for v in chart}
    # a and b may hold other transformed symbols
    sub = dict(sub0)
    for _ in chart:
        sub = {v: e.xreplace(sub) for v, e in sub0.items()}
    consts = set()

    tidied = {}

    def tidy(e):
        # memoized: the constants it adds to `consts` are the same for the same expression
        r = tidied.get(e)
        if r is None:
            x = e.xreplace(sub)
            x = x.xreplace({at: spy.log(spy.cancel(at.args[0])) for at in x.atoms(spy.log)})
            r = tidied[e] = _log_numbers(spy.powsimp(spy.expand_log(x, force=True)), consts)
        return r

    texts = {}

    def tidy_text(e):
        if e not in texts:
            texts[e] = str(tidy(e))
        return texts[e]

    Fn = {}
    for k, e in F.items():
        ks = spy.Symbol(k)
        if ks in chart:
            # log(u)' = u'/u with u = a + b*v and u' over every state it holds
            a, b = chart[ks]
            u = a + b * ks
            du = sum(
                (spy.diff(u, spy.Symbol(s_)) * F[s_] for s_ in F if spy.Symbol(s_) in u.free_symbols), spy.Integer(0)
            )
            Fn[str(L[ks])] = str(_over_exp(tidy(du), L[ks]))
        else:
            Fn[k] = str(tidy(e))
    Gn = [{k: tidy_text(e) for k, e in g.items()} for g in G]
    In = []
    for ic in I:
        d = {}
        for k, e in ic.items():
            ks = spy.Symbol(k)
            if ks in chart:
                a, b = chart[ks]
                at0 = {spy.Symbol(n): x for n, x in ic.items()}
                u0 = (a + b * ks).xreplace(at0)
                if u0.is_number and u0.is_positive is not True:
                    # log(u) and u^n are not analytic at a start of 0: no Lie derivatives at t = 0
                    return {
                        "why": "the initial value %s = %s makes %s start at %s, but a logarithm, "
                        "fractional power or base of a free exponent must be positive, also at the start; "
                        "give that initial value as a positive parameter" % (k, e, a + b * ks, u0)
                    }
                le = tidy(spy.log(u0))
                # a logarithm left over is a function of the coordinates, for the recasts
                if any(not at.args[0].is_number and not positive_on(at.args[0]) for at in le.atoms(spy.log)):
                    # the logarithms of this state go to the recasts
                    return log_arg_chart(f, gs, positive, taken, ics, skip | {k})
                try:
                    d[str(L[ks])] = str(_log_numbers(le, consts))
                except ValueError as err:
                    return {"why": str(err)}
            else:
                d[k] = tidy_text(e)
        In.append(d)
    return {
        "f": Fn,
        "g": Gn,
        "ic": In,
        "consts": sorted(consts),
        "map": [
            {"v": str(v), "L": str(L[v]), "a": str(chart[v][0]), "b": str(chart[v][1])} for v in sorted(chart, key=str)
        ],
    }


def log_arg_event(var, value, method, maps, positive=True):
    """One event expressed in the log coordinates as {'var', 'value', 'method', 'consts'}, or {'why': ...}."""
    maps = list(maps)
    lines = [str(value)] + [str(m[k]) for m in maps for k in ("v", "L", "a", "b")]
    _, parse = _make_local_parse(lines)
    ent = {str(m["v"]): (spy.Symbol(str(m["L"]), real=True), parse(str(m["a"])), parse(str(m["b"]))) for m in maps}
    sub = {parse(v): (spy.exp(Lv) - a) / b for v, (Lv, a, b) in ent.items()}
    e = parse(str(value)).subs(sub)
    if str(var) not in ent:
        return {"var": str(var), "value": str(e), "method": str(method), "consts": []}
    Lv, a, b = ent[str(var)]
    if method == "add" and e == 0:
        return {"var": str(Lv), "value": "0", "method": "add", "consts": []}
    if method == "multiply" and a == 0:
        le, kind = spy.log(e), "add"
    else:
        # the argument after the event, from exp(L) = a + b*v before it
        u = {"replace": a + b * e, "add": spy.exp(Lv) + b * e, "multiply": a + (spy.exp(Lv) - a) * e}[str(method)]
        le, kind = spy.log(u), "replace"
    # positive on the domain, with the argument before the event positive
    h = spy.Dummy("h", positive=True)
    v0 = parse(str(value))
    u_old = {"replace": a + b * v0, "add": h + b * v0, "multiply": a + (h - a) * v0}[str(method)]
    if method == "multiply" and a == 0:
        u_old = v0
    if not is_positive(u_old, positive):
        return {
            "why": "the event value %s for %s, which is analyzed as log(%s), does not keep "
            "the argument positive" % (value, var, a + b * parse(str(var)))
        }
    le = spy.powsimp(spy.expand_log(le, force=True))
    consts = set()
    try:
        le = _log_numbers(le, consts)
    except ValueError as err:
        return {"why": str(err)}
    return {"var": str(Lv), "value": str(le), "method": kind, "consts": sorted(consts)}


def log_arg_back_vec(vec, maps):
    """A generator in the log coordinates, expressed in the symbols of the model."""
    maps = list(maps)
    lines = (
        [str(x) for x in vec.values()] + [str(k) for k in vec] + [str(m[k]) for m in maps for k in ("v", "L", "a", "b")]
    )
    _, parse = _make_local_parse(lines)
    V = {str(k): parse(str(x)) for k, x in vec.items()}
    ent = [(parse(str(m["v"])), str(m["L"]), parse(str(m["a"])), parse(str(m["b"]))) for m in maps]
    Lnames = {Ln for _, Ln, _, _ in ent}
    vp = {v: spy.Symbol(str(v), positive=True) for v, _, _, _ in ent}
    to_l = {parse(Ln): spy.log(a + b * v) for v, Ln, a, b in ent}
    out = {k: e.subs(to_l) for k, e in V.items() if k not in Lnames}
    # a coordinate whose a, b hold another transformed symbol comes after it
    order = sorted(ent, key=lambda t: len((t[2].free_symbols | t[3].free_symbols) & set(vp)))
    for v, Ln, a, b in order:
        e_l = V.get(Ln, spy.Integer(0)).subs(to_l)

        def grad(h):
            return sum((spy.diff(h, parse(k)) * e for k, e in out.items()), spy.Integer(0))

        nv = ((a + b * v) * e_l - grad(a) - v * grad(b)) / b
        out[str(v)] = nv
    res = {}
    for k, e in out.items():
        e = spy.powsimp(spy.expand_log(e.xreplace(vp), force=True))
        e = spy.factor_terms(spy.cancel(e)).xreplace({s: v for v, s in vp.items()})
        if e != 0 or k in vec:
            res[k] = str(e)
    return res


def scaling_weights(comps):
    """{name: weight} if every component is a numeric multiple of the coordinate of that component, else None."""
    _, parse = _make_local_parse([str(v) for v in comps.values()] + [str(k) for k in comps])
    out = {}
    for k, v in comps.items():
        w = spy.cancel(parse(str(v)) / parse(str(k)))
        if not w.is_Rational:
            return None
        out[str(k)] = str(w)
    return out


def log_coordinates(trafos, exprs):
    """The outer coordinates that enter the model in every trafo of `trafos` only through b^(c*theta), c rational,
    and that do not occur by name in the model expressions `exprs`: their domain is the real line."""
    # the distinct values: conditions repeat the same entries
    vals = list(dict.fromkeys(str(v) for t in trafos for v in t.values()))
    if not vals:
        return []
    _, parse = _make_local_parse(vals + [str(e) for e in exprs])
    tv = [spy.sympify(parse(v)) for v in vals]
    base_of = _log_params_only_in_atoms(_detect_log_params(tv, set()), tv)
    inner = set().union(*[spy.sympify(parse(str(e))).free_symbols for e in exprs]) if exprs else set()
    keep = []
    for t in base_of:
        if t in inner and not all(str(t) in tr for tr in trafos):
            continue
        keep.append(str(t))
    return sorted(keep)


def log_chart_generators(gens, coords, translated=()):
    """Generators in X = b^theta for coordinates that occur only in b^(c*theta), None unless rational."""
    exprs_of = []
    names = [str(c) for c in coords]
    for g in gens:
        if g is None:
            exprs_of.append(None)
            continue
        _, parse = _make_local_parse([str(v) for v in g.values()] + names)
        exprs_of.append({str(k): spy.sympify(parse(str(v))) for k, v in g.items()})
    all_e = [e for g in exprs_of if g for e in g.values()]
    coord_syms = {spy.Symbol(n) for n in names}
    base_of = _detect_log_params(all_e, set())
    base_of = {t: b for t, b in base_of.items() if t in coord_syms}
    # a coordinate whose own component contains 1/log(b) and that enters nowhere else
    for g in exprs_of:
        if not g:
            continue
        for k, v in g.items():
            t = spy.Symbol(k)
            nl = {a.args[0] for a in v.atoms(spy.log) if a.args[0].is_number}
            if t in base_of or len(nl) != 1:
                continue
            if all(t not in e.free_symbols for e in all_e):
                base_of[t] = nl.pop()
    base_of = _log_params_only_in_atoms(base_of, all_e)
    # a log coordinate with a constant component in every generator, read by none, is moved by translations only:
    # X = exp(theta) makes them scalings
    free = {s for e in all_e for s in e.free_symbols}
    moved = set()
    for t in sorted({spy.Symbol(c) for c in translated} & coord_syms - set(base_of) - free, key=str):
        comps = [g[str(t)] for g in exprs_of if g and str(t) in g]
        if comps and all(c.is_Rational for c in comps):
            base_of[t] = spy.E
            moved.add(t)
    if not base_of:
        return None
    taken = set(names)
    lp = {}
    for t, b in sorted(base_of.items(), key=lambda kv: str(kv[0])):
        nm = "exp_%s" % t
        while nm in taken:
            nm += "_"
        taken.add(nm)
        lp[t] = (spy.Symbol(nm), b)
    sub = _log_param_sub(lp)
    out = []
    for g in exprs_of:
        if g is None:
            out.append(None)
            continue
        h = {}
        for k, v in g.items():
            t = spy.Symbol(k)
            if t in lp:
                X, b = lp[t]
                h[str(X)] = sub(X * spy.log(b) * v)
            else:
                h[k] = sub(v)
        h = {k: spy.cancel(v) for k, v in h.items()}
        # a translation of theta is X*log(b) d/dX: the constant factor goes
        if any(v.atoms(spy.log) for v in h.values()):
            for b in sorted({b for _, b in lp.values()}, key=str):
                h2 = {k: spy.cancel(v / spy.log(b)) for k, v in h.items()}
                if not any(v.atoms(spy.log) for v in h2.values()):
                    h = h2
                    break
        for v in h.values():
            if v.atoms(spy.log, spy.exp) or any(t in v.free_symbols for t in lp):
                return None
        out.append({k: str(v) for k, v in h.items()})
    return {
        "map": [
            {"theta": str(t), "X": str(X), "base": "E" if b == spy.E else str(b), "translated": t in moved}
            for t, (X, b) in lp.items()
        ],
        "gens": out,
    }


def exp_chart_generators(gens, coords, positive):
    """Generators in L = log(v) for positive v that occur in log(v) or in a symbolic scaling, None unless rational."""
    names = [str(c) for c in coords]
    pos, _ = declared(positive)
    exprs_of = []
    for g in gens:
        if g is None:
            exprs_of.append(None)
            continue
        _, parse = _make_local_parse([str(v) for v in g.values()] + names)
        exprs_of.append({str(k): spy.expand_log(spy.sympify(parse(str(v))), force=True) for k, v in g.items()})
    coord_syms = {spy.Symbol(n) for n in names}
    cand = set()
    for g in exprs_of:
        for e in (g or {}).values():
            for a in e.atoms(spy.log):
                if a.args[0] in coord_syms and (pos is None or str(a.args[0]) in pos):
                    cand.add(a.args[0])
    # a scaling with symbolic weights w translates log(z) at the rate w
    for g in exprs_of:
        if not g:
            continue
        supp = {spy.Symbol(k) for k in g}
        w = {k: spy.cancel(e / spy.Symbol(k)) for k, e in g.items()}
        if any(ww.free_symbols & supp or ww.atoms(spy.log, spy.exp) for ww in w.values()):
            continue
        if all(ww.is_number for ww in w.values()):
            continue
        if all(pos is None or str(z) in pos for z in supp):
            cand |= supp
    if not cand:
        return None
    taken = set(names)
    L = {}
    for v in sorted(cand, key=str):
        nm = "log_%s" % v
        while nm in taken:
            nm += "_"
        taken.add(nm)
        L[v] = spy.Symbol(nm, real=True)
    sub = {v: spy.exp(L[v]) for v in cand}
    out = []
    for g in exprs_of:
        if g is None:
            out.append(None)
            continue
        h = {}
        for k, e in g.items():
            ks = spy.Symbol(k)
            e2 = spy.expand_log(e.subs(sub), force=True)
            if ks in cand:
                h[str(L[ks])] = spy.cancel(spy.powsimp(e2 * spy.exp(-L[ks])))
            else:
                h[k] = spy.cancel(spy.powsimp(e2))
        for v in h.values():
            if v.atoms(spy.log, spy.exp):
                return None
        out.append({k: str(v) for k, v in h.items()})
    return {"map": [{"v": str(v), "L": str(L[v])} for v in sorted(cand, key=str)], "gens": out}


def _model_str(e):
    """`e` as a model expression: Euler's number written as exp(1), since E denotes a symbol in a model."""
    return str(e.xreplace({spy.E: spy.Symbol("exp(1)")}))


def exp_chart_back(expr, v_names, l_names, solve_for=None):
    """An expression in L = log(v), rewritten in v; if solve_for names an L, exp() of the expression, the value of v."""

    def as_list(v):
        return list(v) if isinstance(v, (list, tuple)) else [v]

    v_names, l_names = as_list(v_names), as_list(l_names)
    _, parse = _make_local_parse([str(expr)] + [str(x) for x in v_names + l_names])
    e = parse(str(expr))
    vp = {str(l): spy.Symbol(str(v), positive=True) for v, l in zip(v_names, l_names)}
    e = e.subs({parse(l): spy.log(v) for l, v in vp.items()})
    if solve_for is not None and str(solve_for) in vp:
        e = spy.exp(e)
    e = spy.powsimp(spy.expand_log(e, force=True))
    return _model_str(e.subs({v: spy.Symbol(str(v)) for v in vp.values()}))


def log_chart_back(expr, x_names, thetas, bases, solve_for=None):
    """An expression in X = b^theta, rewritten in theta; if solve_for names an X, log_b of it, the value of theta."""

    def as_list(v):
        return list(v) if isinstance(v, (list, tuple)) else [v]

    x_names, thetas, bases = as_list(x_names), as_list(thetas), as_list(bases)
    _, parse = _make_local_parse([str(expr)] + [str(x) for x in x_names + thetas])
    e = parse(str(expr))
    subs = {}
    logb = None
    for X, th, b in zip(x_names, thetas, bases):
        bb = spy.E if str(b) == "E" else spy.sympify(str(b))
        subs[parse(str(X))] = bb ** parse(str(th))
        if solve_for is not None and str(X) == str(solve_for):
            logb = spy.log(bb)
    e = e.subs(subs)
    if logb is not None:
        e = spy.cancel(spy.expand_log(spy.log(e), force=True) / logb)
    return _model_str(e)


def log_param_backsub(expr, comp, x_names, thetas, bases):
    """A component in X = base^theta, rewritten in theta and divided by X*log(base) if comp names an X."""

    def as_list(v):
        return list(v) if isinstance(v, (list, tuple)) else [v]

    x_names, thetas, bases = as_list(x_names), as_list(thetas), as_list(bases)
    _, parse = _make_local_parse([str(expr)] + [str(x) for x in x_names + thetas])
    e = parse(str(expr))
    subs = {}
    for X, th, b in zip(x_names, thetas, bases):
        bb = spy.E if str(b) == "E" else spy.sympify(str(b))
        Xs = parse(str(X))
        if str(comp) == str(X):
            e = e / (Xs * spy.log(bb))
        subs[Xs] = bb ** parse(str(th))
    return _model_str(spy.powsimp(spy.cancel(e.subs(subs))))


def _split_power_bases(per_cond):
    """`per_cond` with symbolic powers of products split into powers of the factors and nested powers combined."""

    def split(e):
        e = spy.sympify(e)
        if any(not pw.exp.is_number and not pw.base.is_Symbol and not pw.base.is_number for pw in e.atoms(spy.Pow)):
            e = spy.expand_power_base(e, force=True)
            return e.replace(
                lambda x: x.is_Pow and x.base.is_Pow and x.base.exp.is_Integer and not x.exp.is_number,
                lambda x: x.base.base ** (x.base.exp * x.exp),
            )
        return e

    return [
        (
            [split(e) for e in f_c],
            [split(e) for e in g_c],
            {k: split(v) for k, v in ic_c.items()},
            [split(e) for e in f_ss],
        )
        for (f_c, g_c, ic_c, f_ss) in per_cond
    ]


def _power_terms(ex):
    """(c0, [(c, n), ...]) of an expanded exponent c0 + sum of c*n, c0 and c rational, each n a monomial; else None."""
    c0, rest = spy.expand(ex).as_coeff_Add()
    if not c0.is_Rational or rest == 0:
        return None
    terms = [t.as_coeff_Mul() for t in spy.Add.make_args(rest)]
    if not all(c.is_Rational and _is_monomial(n) for c, n in terms):
        return None
    return c0, terms


def _is_monomial(n):
    """Whether n is a product of positive integer powers of symbols."""
    factors = n.args if n.is_Mul else (n,)
    return bool(n.free_symbols) and all(
        f.is_Symbol or (f.is_Pow and f.base.is_Symbol and f.exp.is_Integer and f.exp > 0) for f in factors
    )


def _first_factor(n):
    """The first symbol by name of the monomial n: a power b^(s*m) is recast as (b^s)^m, one symbol per step."""
    return min(n.free_symbols, key=str)


def _detect_power_atoms(per_cond, states=()):
    """Sorted (base, m) of the powers base^(c0 + sum of c*n), m the first factor of a monomial n free of states; None
    for another form."""
    pairs = set()
    states = set(states)
    for f_c, g_c, ic_c, f_ss in per_cond:
        for e in list(f_c) + list(g_c) + list(ic_c.values()) + list(f_ss):
            for pw in spy.sympify(e).atoms(spy.Pow):
                if pw.exp.is_number or _exp_atom(pw) is not None:
                    continue
                cn = _power_terms(pw.exp)
                if not pw.base.is_Symbol or cn is None or any(n.free_symbols & states for _c, n in cn[1]):
                    return None
                pairs |= {(pw.base, _first_factor(n)) for _c, n in cn[1]}
    return sorted(pairs, key=lambda t: (str(t[0]), str(t[1])))


def _apply_power_recast(pairs, S, per_cond):
    """States, conditions and metadata with E = base^n per pair and L = log(base) per base as new states."""
    recast = {}
    Lof = {}
    for base, n in pairs:
        recast[(base, n)] = spy.Symbol("_E_%s_%s" % (base, n))
        if base not in Lof:
            Lof[base] = spy.Symbol("_L_%s" % base)

    def sub(expr):
        def repl(pw):
            if pw.exp.is_number or not pw.base.is_Symbol:
                return pw
            cn = _power_terms(pw.exp)
            if cn is None or any((pw.base, _first_factor(n)) not in recast for _c, n in cn[1]):
                return pw
            # b^(c0 + sum of c*n) = b^c0 * prod of (b^m)^(c*n/m), m the first factor of n, for b > 0
            out = pw.base ** cn[0]
            for c, n in cn[1]:
                m = _first_factor(n)
                out *= recast[(pw.base, m)] ** (c * n / m)
            return out

        return spy.sympify(expr).replace(lambda x: x.is_Pow, repl)

    extra = [recast[(b, n)] for (b, n) in pairs] + [Lof[b] for b in sorted(Lof, key=str)]
    new_per_cond = []
    for f_c, g_c, ic_c, f_ss in per_cond:
        f_r = [sub(e) for e in f_c]
        g_r = [sub(e) for e in g_c]
        ic_r = {k: sub(v) for k, v in ic_c.items()}
        ss_r = [sub(e) for e in f_ss]
        rhs_of = {str(X): f_r[i] for i, X in enumerate(S)}
        # a base state with a given initial value fixes the initial values of E and L
        b0 = {b: spy.sympify(ic_c[str(b)]) for b in Lof if str(b) in ic_c and spy.sympify(ic_c[str(b)]) not in (b, 0)}
        for b, n in pairs:
            E = recast[(b, n)]
            brhs = rhs_of.get(str(b), spy.Integer(0))
            ic_r[str(E)] = spy.exp(n * spy.log(b0[b])) if b in b0 else E
            f_r.append(n * E * brhs / b if brhs != 0 else spy.Integer(0))
        for b in sorted(Lof, key=str):
            L = Lof[b]
            brhs = rhs_of.get(str(b), spy.Integer(0))
            ic_r[str(L)] = spy.log(b0[b]) if b in b0 else L
            f_r.append(brhs / b if brhs != 0 else spy.Integer(0))
        new_per_cond.append((f_r, g_r, ic_r, ss_r))
    meta = [{"E": str(recast[(b, n)]), "L": str(Lof[b]), "base": str(b), "exp": str(n)} for (b, n) in pairs]
    return list(S) + extra, new_per_cond, meta


def recast_backsub_expr(expr, e_names, l_names, bases, exps):
    """The canceled expression after the back-substitution E -> base**exp and L -> log(base)."""

    def as_list(v):
        return list(v) if isinstance(v, (list, tuple)) else [v]

    e_names, l_names, bases, exps = (as_list(e_names), as_list(l_names), as_list(bases), as_list(exps))
    _, parse = _make_local_parse([str(expr)] + [str(x) for x in e_names + l_names + bases + exps])
    e = parse(str(expr))
    subs = {}
    for E, L, base, exp in zip(e_names, l_names, bases, exps):
        b = parse(str(base))
        subs[parse(str(E))] = b ** parse(str(exp))
        subs[parse(str(L))] = spy.log(b)
    # a base may be the E of another power: one pass per level of the nesting
    for _ in range(len(subs) + 1):
        e, before = e.subs(subs), e
        if e == before:
            break
    return str(spy.cancel(e))
