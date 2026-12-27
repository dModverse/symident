"""The relaxed model of discrete(): every non-rational term of the states is replaced by a new state with a numeric
start, times or plus a new coordinate, the value of the term at the start (docs/method/global.rst, "Rational form of
the fiber")."""

import random

import sympy as spy

from ..sym.domain import is_positive
from ..sym.parse import _RPrinter, model_sympify
from .startpow import leading, power_exponent


def _str(e):
    return _RPrinter().doprint(e).replace("**", "^")


def _non_rational(a):
    return isinstance(a, (spy.exp, spy.log)) or (a.is_Pow and not a.exp.is_Integer)


def _innermost(exprs):
    """The non-rational subterms whose own arguments are rational, in a fixed order."""
    out = {}
    for e in exprs:
        for a in spy.postorder_traversal(e):
            if _non_rational(a) and not any(_non_rational(b) for b in spy.preorder_traversal(a) if b is not a):
                out.setdefault(a, None)
    return sorted(out, key=spy.default_sort_key)


def _fresh(stem, taken):
    k = 1
    while f"{stem}{k}" in taken:
        k += 1
    taken.add(f"{stem}{k}")
    return spy.Symbol(f"{stem}{k}")


def _monotone_in(w, c):
    """Whether the value `w`, b^mu, exp(u) or log(b), is strictly monotone in the positive coordinate c with the
    other coordinates fixed: mu free of c and b = c^(+-1) times a factor free of c, or u = a*c^(+-1) + d with a, d
    free of c."""
    if isinstance(w, spy.log):
        w = w.args[0] ** spy.Integer(2)
    if isinstance(w, spy.exp):
        u = spy.expand(w.args[0])
        for v in (c, 1 / c):
            a = u.coeff(v)
            if a != 0 and not a.has(c) and not (u - a * v).has(c):
                return True
        return False
    if not w.is_Pow or w.exp.has(c):
        return False
    rest = spy.cancel(w.base / c)
    if not rest.has(c):
        return True
    return not spy.cancel(w.base * c).has(c)


def _same_leaf(leaves, value):
    """W^k of the leaf whose value is `value` or, for an exponential, an integer power k of it; else None."""
    for lf in leaves:
        v, W = lf["value"], spy.Symbol(lf["name"])
        if isinstance(v, spy.exp) and isinstance(value, spy.exp):
            k = spy.cancel(value.args[0] / v.args[0])
            if k.is_Integer:
                return W**k
        elif v == value:
            return W
    return None


def _log_states(f, g, pos):
    """{x: R} of the positive states x that enter the model only through log(x), through the factor x of f_x =
    x*R(log x, ...) and through observables x^k with an integer k: L = log x then satisfies L' = R."""
    out = {}
    for x, e in f.items():
        if pos is not True and str(x) not in pos:
            continue
        L = spy.Dummy("L")
        R = spy.cancel(e / x).replace(lambda a: isinstance(a, spy.log) and a.args[0] == x, lambda a: L)
        if R.has(x):
            continue
        rest = [
            v.replace(lambda a: isinstance(a, spy.log) and a.args[0] == x, lambda a: L) for z, v in f.items() if z != x
        ] + [
            v.replace(lambda a: isinstance(a, spy.log) and a.args[0] == x, lambda a: L)
            for v in g.values()
            if not (v.is_Pow and v.base == x and v.exp.is_Integer) and v != x
        ]
        if any(v.has(x) for v in rest):
            continue
        out[x] = R
    return out


def _start_power(x, al, B, f, g, tr, starts, states, ins, leaves, rewrites, taken, positive):
    """(f, g, tr) with B = x^alpha of a state x at 0 written as Z N, N = (x/c_x)^alpha and Z = c_x^alpha, c_x the
    leading coefficient of x. Z is eliminated where it cancels against a leaf c_x^(q alpha); else on the slice Z = 1 of
    the scaling of Z and the leaves b^(q alpha) that preserves the model, each such leaf then (b/c_x)^(q alpha); else Z
    is a leaf (docs/method/global.rst, "Rational form of the fiber")."""
    f0 = {str(s): v.xreplace({B: spy.Integer(0)}) for s, v in f.items()}
    ic = {str(s): starts.get(s, s) for s in f}
    # a known input is a chain of jets with free starts: the leading coefficient must not read them
    jsyms = set()
    for u in sorted(ins, key=str):
        names = [str(_fresh(f"si_j{u}_", taken)) for _ in range(12)]
        f0[str(u)] = spy.Symbol(names[0])
        for a_, b_ in zip([str(u)] + names, names + [None]):
            if b_ is None:
                f0[a_] = spy.Integer(0)
            ic[a_] = _fresh(f"si_j{a_}0_", taken)
            jsyms.add(ic[a_])
        for a_, b_ in zip(names, names[1:]):
            f0[a_] = spy.Symbol(b_)
    k, c = leading(f0, ic, x, al)
    if c.free_symbols & jsyms:
        raise ValueError(f"the leading coefficient {_str(c)} of {x} reads a known input")
    if positive is None or not is_positive(c, positive):
        raise ValueError(f"the leading coefficient {_str(c)} of {x}, which starts at 0, is not positive on the domain")
    Zs, Nn, lam = spy.Dummy("Z"), spy.Dummy("N"), spy.Dummy("lam", positive=True)

    def power_of(lf):
        # (b, q) of a leaf b^(q*alpha) of the coordinates
        v = lf["value"]
        if lf["kind"] != "constant" or not v.is_Pow:
            return None
        q = spy.cancel(v.exp / al)
        return (v.base, int(q)) if q.is_Integer and q != 0 else None

    sub = {B: Zs * Nn}
    for lf in leaves:
        bq = power_of(lf)
        if bq is not None and (spy.cancel(bq[0] - c) == 0 or spy.cancel(bq[0] * c - 1) == 0):
            sub[spy.Symbol(lf["name"])] = Zs ** (bq[1] if spy.cancel(bq[0] - c) == 0 else -bq[1])
    exprs = {
        **{("f", s): v for s, v in f.items()},
        **{("g", y): v for y, v in g.items()},
        **{("t", s): v for s, v in tr.items() if s in states},
    }

    vals = {k_: v.xreplace(sub) for k_, v in exprs.items()}
    # Z cancels in an expression where the cancelled form is free of it
    vals = {k_: spy.cancel(v) if v.has(Zs) and not spy.cancel(v).has(Zs) else v for k_, v in vals.items()}
    moved = {}
    if any(v.has(Zs) for v in vals.values()):
        # the scaling Z -> lam Z, b^(q alpha) -> lam^q b^(q alpha) of the leaves left
        for lf in leaves:
            bq = power_of(lf)
            if bq is not None and spy.Symbol(lf["name"]) not in sub:
                moved[spy.Symbol(lf["name"])] = (lf, bq)
        scale = {Zs: lam * Zs, **{P: lam ** bq[1] * P for P, (_, bq) in moved.items()}}
        if moved and all(spy.cancel(v.xreplace(scale) - v) == 0 for v in vals.values()):
            for lf, (b, q) in moved.values():
                lf["value"] = spy.Pow(spy.cancel(b / c), q * al)
            vals = {k_: v.xreplace({Zs: spy.Integer(1)}) for k_, v in vals.items()}
        else:
            moved = {}
            W = str(_fresh("si_W", taken))
            leaves.append({"name": W, "kind": "power", "value": spy.Pow(c, al), "state": None})
            vals = {k_: v.xreplace({Zs: spy.Symbol(W)}) for k_, v in vals.items()}
    N = x**al * spy.Pow(c, -al)
    vals = {k_: v.xreplace({Nn: N}) for k_, v in vals.items()}
    # leaves that are powers of c_x or have the value 1 are gone
    gone = {P for P in sub if P != B}
    for lf in leaves:
        if lf["kind"] == "constant" and lf["value"] == 1:
            gone.add(spy.Symbol(lf["name"]))
            vals = {k_: v.xreplace({spy.Symbol(lf["name"]): spy.Integer(1)}) for k_, v in vals.items()}
    leaves[:] = [lf for lf in leaves if spy.Symbol(lf["name"]) not in gone]
    f = {s: vals[("f", s)] for s in f}
    g = {y: vals[("g", y)] for y in g}
    tr = {s: vals.get(("t", s), v) for s, v in tr.items()}
    if moved or any(
        lf["kind"] == "power" and lf.get("state") is None and lf["value"] == spy.Pow(c, al) for lf in leaves
    ):
        rewrites.append(
            {
                "from": _str(x**al),
                "to": _str(N),
                "state": None,
                "rate": None,
                "start": "0",
                "order": k,
                "leading": _str(c),
            }
        )
    return f, g, tr


def terms_of_states(odes, observables):
    """Whether a non-rational term of the model depends on a state."""
    states = {spy.Symbol(x) for x in odes}
    exprs = [model_sympify(str(v)) for v in list(odes.values()) + list(dict(observables).values())]
    return any(a.free_symbols & states for e in exprs for a in spy.preorder_traversal(e) if _non_rational(a))


def relax(odes, observables, trafo, coords, inputs=(), positive=True):
    """The relaxed model as {"odes", "observables", "trafo", "leaves", "dropped", "positive", "rewrites", "inputs",
    "known"}.

    A term phi(psi) of the states (exp, log, a power with a non-integer exponent) is W*nu for exp and powers, W + nu
    for log, with nu a new state with start 1 (0 for log), so that nu = exp(psi - psi0), (b/b0)^mu or
    log(psi/psi0), and W = phi(psi0) a new coordinate. A term of the coordinates alone is a new coordinate P. A
    coordinate that occurs in no equation afterwards and is determined on the positive reals by one P or W is dropped.
    A known input inside a term becomes a state with a known start and a new known input as rate. A ValueError names a
    term that cannot be rewritten.
    """
    taken = {str(s) for s in coords} | set(odes) | set(observables) | set(inputs)
    f = {spy.Symbol(x): model_sympify(v) for x, v in odes.items()}
    g = {y: model_sympify(v) for y, v in observables.items()}
    tr = {spy.Symbol(k): model_sympify(v) for k, v in (trafo or {}).items()}
    for e in list(f.values()) + list(g.values()) + list(tr.values()):
        taken |= {str(s) for s in e.free_symbols}
    states = set(f)
    ins = {spy.Symbol(u) for u in inputs}
    time = spy.Symbol("time")
    starts = {x: tr.get(x, x) for x in f}
    params = {s: v for s, v in tr.items() if s not in states}
    leaves, rewrites = [], []
    new_inputs, known = [], []
    cset, zpow = {spy.Symbol(c) for c in coords}, {}
    # a positive state read only through log(x) and the factor x is L = log x with a rational rate
    pos = True if positive is True else {str(p) for p in (positive or ())}
    logx = _log_states(f, g, pos) if positive is not None else {}
    if logx:
        Ls = {x: _fresh("si_L", taken) for x in logx}
        to_L = {spy.log(x): L for x, L in Ls.items()}
        for x, L in Ls.items():
            P = _fresh("si_P", taken)
            leaves.append({"name": str(P), "kind": "constant", "value": spy.log(starts[x].xreplace(params))})
            rewrites.append(
                {
                    "from": _str(x),
                    "to": f"exp({L})",
                    "state": str(L),
                    "rate": _str(logx[x].xreplace({d: Ls[x] for d in logx[x].atoms(spy.Dummy)})),
                    "start": str(P),
                }
            )
            tr[L] = starts[L] = P
            tr.pop(x, None)
            starts.pop(x)
        f = {
            Ls.get(x, x): (logx[x].xreplace({d: Ls[x] for d in logx[x].atoms(spy.Dummy)}) if x in logx else v)
            for x, v in f.items()
        }
        f = {x: v.xreplace(to_L) for x, v in f.items()}
        # an observable x^k is k*log(x), injective on the positive reals
        g = {
            y: (v.exp * Ls[v.base] if v.is_Pow and v.base in Ls else Ls[v] if v in Ls else v.xreplace(to_L))
            for y, v in g.items()
        }
        states = set(f)
    while True:
        exprs = list(f.values()) + list(g.values())
        atoms = _innermost(exprs)
        if not atoms:
            break
        a = atoms[0]
        if a.is_Pow and not a.exp.is_Integer and a.exp.free_symbols & (states | ins):
            # a state in the exponent: b^e = exp(e*log(b))
            new = spy.exp(a.exp * spy.log(a.base))
            f = {x: v.xreplace({a: new}) for x, v in f.items()}
            g = {y: v.xreplace({a: new}) for y, v in g.items()}
            continue
        pe = power_exponent(a.exp, cset - states) if a.is_Pow and a.base in states - ins else None
        if pe is not None and starts.get(a.base) == 0:
            # a free power of a state at 0: B = x^alpha in place, Z = c_x^alpha after the loop
            key = (a.base, pe[2])
            if key not in zpow:
                zpow[key] = _fresh("si_B", taken)
            new = a.base ** pe[0] * zpow[key] ** pe[1]
            f = {x: v.xreplace({a: new}) for x, v in f.items()}
            g = {y: v.xreplace({a: new}) for y, v in g.items()}
            continue
        if a.is_Pow and a.exp.is_Rational:
            raise ValueError(
                f"a root or rational power, {_str(a)}, has an algebraic start: the relaxation needs a "
                "transcendental term"
            )
        reads = a.free_symbols
        for u in sorted(reads & ins, key=str):
            # a known input u inside a term is a state with a known start and the known input du as rate
            du, u0 = _fresh(f"si_d{u}_", taken), _fresh(f"si_{u}0_", taken)
            f[u], tr[u], starts[u] = du, u0, u0
            states.add(u)
            ins.discard(u)
            new_inputs.append(str(du))
            known.append(str(u0))
        if time in reads:
            raise ValueError(f"{_str(a)} reads the time")
        if not reads & states:
            # a term that equals the start of a leaf is that leaf
            new = _same_leaf(leaves, a.xreplace(params))
            if new is None:
                new = _fresh("si_P", taken)
                leaves.append({"name": str(new), "kind": "constant", "value": a.xreplace(params)})
        else:
            arg = a.args[0] if not a.is_Pow else a.base
            dpsi = sum((spy.diff(arg, x) * f[x] for x in states & arg.free_symbols), spy.Integer(0))
            nu = _fresh("si_nu", taken)
            W = _fresh("si_W", taken)
            psi0 = arg.xreplace(starts).xreplace(params)
            if isinstance(a, spy.exp):
                f[nu], kind, w0 = nu * dpsi, "exp", spy.exp(psi0)
                new = W * nu
            elif isinstance(a, spy.log):
                f[nu], kind, w0 = dpsi / arg, "log", spy.log(psi0)
                new = W + nu
            else:
                if psi0 == 0:
                    raise ValueError(f"the base of {_str(a)} starts at 0")
                f[nu], kind, w0 = a.exp * nu * dpsi / arg, "power", psi0 ** a.exp.xreplace(params)
                new = W * nu
            tr[nu] = spy.Integer(0) if kind == "log" else spy.Integer(1)
            starts[nu] = tr[nu]
            states.add(nu)
            same = _same_leaf(leaves, w0)
            if w0.is_number and w0.is_Rational:
                new = new.xreplace({W: w0})
            elif same is not None:
                new = new.xreplace({W: same})
            else:
                leaves.append({"name": str(W), "kind": kind, "value": w0, "state": str(nu)})
            rewrites.append(
                {"from": _str(a), "to": _str(new), "state": str(nu), "rate": _str(f[nu]), "start": _str(tr[nu])}
            )
        f = {x: v.xreplace({a: new}) for x, v in f.items()}
        g = {y: v.xreplace({a: new}) for y, v in g.items()}
    for (x, al), B in zpow.items():
        f, g, tr = _start_power(x, al, B, f, g, tr, starts, states, ins, leaves, rewrites, taken, positive)
    # a start that holds a term of the coordinates, a resting state, reads the leaf of that term
    for x in [x for x in tr if x in states]:
        while True:
            at = _innermost([tr[x]])
            if not at:
                break
            a = at[0]
            if a.free_symbols & states:
                raise ValueError(f"the start {_str(tr[x])} of {x} reads a state")
            new = _same_leaf(leaves, a.xreplace(params))
            if new is None:
                new = _fresh("si_P", taken)
                leaves.append({"name": str(new), "kind": "constant", "value": a.xreplace(params)})
            tr[x] = tr[x].xreplace({a: new})
    for e in list(f.values()) + list(g.values()):
        bad = next((a for a in spy.preorder_traversal(e) if a.is_Function), None)
        if bad is not None:
            raise ValueError(f"{_str(bad)} is no exponential, logarithm or power")
    # the starts of the leaves in the coordinates of the model: a nested term reads the start of an inner leaf
    back = {}
    for lf in leaves:
        lf["value"] = lf["value"].xreplace(back)
        back[spy.Symbol(lf["name"])] = lf["value"]
    used = set()
    for e in list(f.values()) + list(g.values()) + list(tr.values()):
        used |= {str(s) for s in e.free_symbols}
    used |= {str(x) for x in f if x not in tr}
    dropped = {}
    for c in coords:
        if c in used:
            continue
        cs = spy.Symbol(c)
        hit = [
            lf
            for lf in leaves
            if lf["kind"] != "log"
            and cs in lf["value"].free_symbols
            and lf["name"] not in dropped.values()
            and _monotone_in(lf["value"], cs)
        ]
        if not hit:
            raise ValueError(f"{c} enters only through non-rational terms of the coordinates that do not determine it")
        dropped[c] = hit[0]["name"]
    for lf in leaves:
        lf["absorbs"] = next((c for c, P in dropped.items() if P == lf["name"]), None)
    if zpow and not leaves and not rewrites:
        raise ValueError(
            "the free powers of states at 0 enter as (x/c_x)^alpha, which the count takes without relaxation"
        )
    pos = None
    if positive is not None:
        dec = set(coords) if positive is True else {str(p) for p in positive}
        # a logarithm of the coordinates is signed
        pos = sorted(
            (dec - set(dropped))
            | {lf["name"] for lf in leaves if lf["kind"] != "log" and not isinstance(lf["value"], spy.log)}
            | {str(x) for x in f if str(x).startswith("si_nu") and tr.get(x) == 1}
        )
        pos = [p for p in pos if p in used or p in {str(x) for x in f}]
    return {
        "odes": {str(x): _str(v) for x, v in f.items()},
        "observables": {y: _str(v) for y, v in g.items()},
        "trafo": {str(k): _str(v) for k, v in tr.items()},
        "leaves": leaves,
        "dropped": dropped,
        "positive": pos,
        "rewrites": rewrites,
        "inputs": [u for u in inputs if spy.Symbol(u) in ins] + new_inputs,
        "known": known,
    }


def _start_reads(leaves, dropped):
    """The names on which the starts of the leaves without an absorbed coordinate depend, a dropped coordinate replaced
    by the constant P that determines it and the other coordinates of P."""
    at = {lf["name"]: lf for lf in leaves}
    todo = [str(s) for lf in leaves if lf["absorbs"] is None for s in lf["value"].free_symbols]
    out, seen = set(), set()
    while todo:
        c = todo.pop()
        if c in seen:
            continue
        seen.add(c)
        if c not in dropped:
            out.add(c)
            continue
        out.add(dropped[c])
        todo += [str(s) for s in at[dropped[c]]["value"].free_symbols]
    return out


def _is_positive(x, positive):
    return positive is True or str(x) in {str(p) for p in positive or ()}


def _signed_scaled(rows, cols, additive, positive):
    """The first coordinate not positive on the domain that the scalings with the weights `rows` multiply by a factor
    other than one at some complex parameters that fix the leaves `cols`, the leaves `additive` shifted; None if no such
    coordinate exists."""
    M = spy.Matrix([[model_sympify(str(w.get(n, 0))) for n in cols] for w in rows])
    inv = M.inv()
    for x in sorted({k for w in rows for k in w} - set(cols)):
        if _is_positive(x, positive):
            continue
        # the factor is one at all of them where the weights are an integer combination of those of the leaves
        comb = inv * spy.Matrix([model_sympify(str(w.get(x, 0))) for w in rows])
        if any(n not in additive and not spy.cancel(a).is_Integer for n, a in zip(cols, comb)):
            return x
    return None


def scalings_keep_leaves(symmetries, leaves, dropped, positive=True):
    """None if each orbit of the continuous directions of the relaxed model meets the starts of the leaves in a
    connected set, else the reason. The conditions are: every direction that moves a leaf W is exact, is a scaling or a
    constant shift of the leaves it moves, and moves no coordinate on which the starts depend; the weights or shifts on
    these leaves form an invertible matrix; no direction moves a coordinate in the start of a leaf that none of them
    moves. The orbits are those of real parameters: a coordinate not in `positive` may be scaled only by a factor that
    is determined by the leaves over the complex numbers as well."""
    names = {lf["name"] for lf in leaves if lf["absorbs"] is None}
    every = _start_reads(leaves, dropped)
    every |= {str(s) for lf in leaves for s in lf["value"].free_symbols} - set(dropped)
    rows, moved = [], set()
    for s in symmetries:
        sup = set(s.get("support") or [])
        if not sup & names:
            continue
        gen = s.get("generator") or {}
        if s.get("level") != "exact":
            return f"the direction on {', '.join(sorted(sup))} that moves a new coordinate is not exact"
        if s.get("weights") is not None:
            rows.append(s.get("weights") or {})
        elif all(model_sympify(str(gen.get(n, 0))).is_number for n in sup & names):
            # a translation of the leaves it moves, with a log leaf in place of the log of a scaled one
            rows.append({n: gen.get(n, 0) for n in sup & names})
        else:
            return f"a direction on {', '.join(sorted(sup))} moves a new coordinate neither by a scaling nor by a shift"
        if sup & every:
            return f"a direction moves {', '.join(sorted(sup & every))}, read by the starts of the new states"
        moved |= sup & names
    cols = sorted(moved)
    if rows and (
        len(rows) != len(cols)
        or spy.Matrix([[model_sympify(str(w.get(n, 0))) for n in cols] for w in rows]).rank() < len(cols)
    ):
        return "the weights or shifts on the new coordinates they move are no invertible matrix"
    if rows:
        additive = {lf["name"] for lf in leaves if lf["kind"] == "log" or isinstance(lf["value"], spy.log)}
        x = _signed_scaled(rows, cols, additive, positive)
        if x is not None:
            return f"a scaling moves {x}, not positive on the domain, by a factor the new coordinates do not determine"
    kept = {lf["name"] for lf in leaves if lf["absorbs"] is None and lf["name"] in moved}
    still = _start_reads([lf for lf in leaves if lf["name"] not in kept], dropped)
    for s in symmetries:
        hit = set(s.get("support") or []) & still
        if hit:
            return f"a direction moves {', '.join(sorted(hit))}, read by the start of a new coordinate no scaling moves"
    return None


def _orbit_rates(symmetries, leaves, dropped):
    """(reason, fields, rates): the exact directions that move a leaf W or a coordinate in a start, as fields
    {symbol: component}, and per leaf the rates X(c_W) of c_W = Lambda(W) - Lambda(omega_W(theta)) along each field,
    Lambda the logarithm for a product leaf and the identity for a log leaf; the reason where the directions are not
    exact or do not commute."""
    rows = [lf for lf in leaves if lf["absorbs"] is None]
    names = {lf["name"] for lf in rows}
    every = _start_reads(leaves, dropped)
    fields = []
    for s in symmetries:
        sup = set(s.get("support") or [])
        if not sup & (names | every):
            continue
        if s.get("level") != "exact":
            return (
                f"the direction on {', '.join(sorted(sup))} that moves a new coordinate or a start is not exact",
                [],
                [],
            )
        gen = s.get("generator") or {}
        fields.append({spy.Symbol(k): model_sympify(str(v)) for k, v in gen.items() if str(v) != "0"})
    for i, X in enumerate(fields):
        for Y in fields[i + 1 :]:
            for x in set(X) | set(Y):
                if spy.simplify(_apply(X, Y.get(x, 0)) - _apply(Y, X.get(x, 0))) != 0:
                    return "the directions that move the new coordinates or their starts do not commute", [], []
    fields, why = _with_dropped(fields, leaves, dropped)
    if why is not None:
        return why, [], []
    rates = []
    for lf in rows:
        W, w = spy.Symbol(lf["name"]), lf["value"]
        lam = (lambda e: e) if lf["kind"] == "log" or isinstance(w, spy.log) else spy.log
        rates.append([spy.simplify(spy.expand_log(_apply(X, lam(W)) - _apply(X, lam(w)), force=True)) for X in fields])
    return None, fields, rates


def _with_dropped(fields, leaves, dropped):
    """(fields, reason): each field with the components of the dropped coordinates, X(c) = (X(P) - sum of dP/dd X(d))
    / (dP/dc), d the other coordinates of P; the reason where dropped coordinates determine each other."""
    at = {lf["name"]: lf["value"] for lf in leaves}
    todo = {spy.Symbol(c): spy.Symbol(P) for c, P in dropped.items()}
    out = [dict(X) for X in fields]
    while todo:
        c = next((c for c, P in todo.items() if not (at[str(P)].free_symbols - {c}) & set(todo)), None)
        if c is None:
            return fields, "the coordinates replaced by new coordinates determine each other"
        P = todo.pop(c)
        e = at[str(P)]
        for X in out:
            v = X.get(P, spy.Integer(0)) - sum(
                (spy.diff(e, d) * X.get(d, 0) for d in e.free_symbols - {c}), spy.Integer(0)
            )
            if v != 0:
                X[c] = spy.simplify(v / spy.diff(e, c))
    return out, None


def _real_orbits(fields, positive):
    """None if two points of the domain on one orbit over the complex numbers lie on one orbit over the real ones, else
    the reason: each component is free of the moved coordinates (a shift) or a positive coordinate times such a
    factor (a scaling)."""
    moved = {x for X in fields for x in X}
    for X in fields:
        for x, v in X.items():
            if not v.free_symbols & moved:
                continue
            if spy.cancel(v / x).free_symbols & moved:
                return f"a direction moves {x} neither by a scaling nor by a shift"
            if not _is_positive(x, positive):
                return f"a scaling moves {x}, not positive on the domain"
    return None


def _moves_dropped(fields, dropped):
    return any(spy.Symbol(c) in X for X in fields for c in dropped)


def _apply(X, e):
    return spy.together(sum((v * spy.diff(e, x) for x, v in X.items()), spy.Integer(0)))


def affine_on_orbits(symmetries, leaves, dropped, positive=True):
    """None if each orbit of the continuous directions of the relaxed model meets the starts of the leaves in a
    connected set, else the reason. The condition is that the rate of each c_W along the directions of _orbit_rates() is
    invariant under them; then c is affine in the group parameters on every orbit, and the solutions of c = 0 form an
    affine subspace. The orbits are those of real parameters (_real_orbits())."""
    why, fields, rates = _orbit_rates(symmetries, leaves, dropped)
    if why is None:
        why = _real_orbits([{x: v for x, v in X.items() if str(x) not in dropped} for X in fields], positive)
    if why is not None:
        return why
    for row in rates:
        for rate in row:
            if any(spy.simplify(_apply(Y, rate)) != 0 for Y in fields):
                return "a direction changes the condition of a new coordinate at a rate that moves along the orbit"
    return None


def _sign_on_orthant(e, syms):
    """+1 or -1 where the rational function e has this sign for all positive values of the symbols, determined from the
    signs of the coefficients of numerator and denominator; else 0."""
    num, den = spy.fraction(spy.together(e))
    out = 1
    for p in (num, den):
        if not p.free_symbols <= syms:
            return 0
        if p.is_number:
            if p == 0:
                return 0
            out *= 1 if p > 0 else -1
            continue
        if not p.is_polynomial(*p.free_symbols):
            return 0
        cs = spy.Poly(spy.expand(p), *sorted(p.free_symbols, key=str)).coeffs()
        if all(c > 0 for c in cs):
            continue
        if all(c < 0 for c in cs):
            out = -out
            continue
        return 0
    return out


def monotone_on_orbits(symmetries, leaves, dropped, positive, limit=5000):
    """None if each orbit of the continuous directions of the relaxed model meets the starts of the leaves in at most
    one point, else the reason. The directions of _orbit_rates() are scalings or shifts, no positive coordinate with two
    shifts, so the part of an orbit in the domain is the image of a box of R^r. If r of the conditions c_W, with
    signs, have a matrix of rates X_i(c_W) whose principal minors are positive for all positive values of the
    coordinates in them, t -> c(g_t q) is injective on the box (Gale and Nikaido)."""
    why, fields, rates = _orbit_rates(symmetries, leaves, dropped)
    if why is not None:
        return why
    if not fields:
        return None
    if _moves_dropped(fields, dropped) and any(
        {str(s) for s in lf["value"].free_symbols} & set(dropped) for lf in leaves if lf["absorbs"] is None
    ):
        return "a direction moves a replaced coordinate that the start of a new coordinate reads"
    fields = [{x: v for x, v in X.items() if str(x) not in dropped} for X in fields]
    why = _real_orbits(fields, positive)
    if why is not None:
        return why
    for X in fields:
        for x, v in X.items():
            if not (v.is_number or (v / x).is_number):
                return "a direction that moves a new coordinate or a start is neither a scaling nor a shift"
    # the parameters that keep the orbit in the domain form a box only if no positive coordinate has two shifts
    shifted = [x for X in fields for x, v in X.items() if v.is_number and v != 0]
    held = None if positive is True else {str(p) for p in positive or ()}
    if held is not None and any(not p.isidentifier() for p in held):
        return "the domain holds an expression declared positive"
    rows = [lf for lf in leaves if lf["absorbs"] is None]
    # the start of a logarithm takes both signs
    signed = {spy.Symbol(lf["name"]) for lf in leaves if lf["kind"] == "log" or isinstance(lf["value"], spy.log)}
    pos = {spy.Symbol(lf["name"]) for lf in rows}
    pos |= {x for row in rates for e in row for x in e.free_symbols} if positive is True else set()
    if positive is not True:
        pos |= {spy.Symbol(str(p)) for p in positive or ()}
    pos -= signed
    if any(shifted.count(x) > 1 and (x in pos or positive is True) and x not in signed for x in shifted):
        return "two shifts move one positive coordinate"
    r = len(fields)
    sign = {(j, i): _sign_on_orthant(rates[j][i], pos) for j in range(len(rates)) for i in range(r)}
    tried = 0

    def search(i, used, chosen):
        nonlocal tried
        if i == r:
            tried += 1
            M = spy.Matrix([[sg * rates[j][k] for k in range(r)] for j, sg in chosen])
            return all(
                _sign_on_orthant(M.extract(list(sub), list(sub)).det(), pos) > 0
                for size in range(2, r + 1)
                for sub in _subsets(r, size)
            )
        for j in range(len(rates)):
            if j in used or not sign[(j, i)] or tried > limit:
                continue
            if search(i + 1, used | {j}, chosen + [(j, sign[(j, i)])]):
                return True
        return False

    if search(0, frozenset(), []):
        return None
    return "no conditions of the new coordinates have rates whose principal minors keep one sign"


def _subsets(r, size):
    from itertools import combinations

    return combinations(range(r), size)


def keeps_leaves(sigma, leaves, dropped):
    """Whether a map sigma of the relaxed coordinates is a map of the model: on the starts of the leaves, the image of
    each leaf W is the start of W at the image of the coordinates, sigma(W)(omega) = omega_W(sigma(theta))."""
    sub = {spy.Symbol(k): model_sympify(v) for k, v in sigma.items()}
    on = {spy.Symbol(lf["name"]): lf["value"] for lf in leaves if lf["absorbs"] is None}
    absorbed = {spy.Symbol(c): spy.Symbol(P) for c, P in dropped.items()}
    img = {s: e.xreplace(on) for s, e in sub.items() if s not in on}
    for lf in leaves:
        if lf["absorbs"] is not None:
            continue
        # a coordinate the start reads through a constant term P is moved where P is
        if any(P in sub for c, P in absorbed.items() if c in lf["value"].free_symbols):
            return False
        W = spy.Symbol(lf["name"])
        lhs = sub.get(W, W).xreplace(on)
        rhs = lf["value"].xreplace(img)
        if spy.simplify(spy.powsimp(lhs - rhs, force=True)) != 0:
            return False
    return True


def private_leaves(leaves, coords):
    """Whether every leaf has a coordinate that occurs in no other leaf and in which the leaf is transcendental over the
    rational functions of this coordinate: in the exponent of exp(psi0), the argument of log(psi0), or the exponent of
    b0^mu with b0 free of it. Then the leaves are algebraically independent over the rational functions of the
    coordinates, by induction on the leaves (docs/method/global.rst, "Rational form of the fiber")."""
    cs = {spy.Symbol(c) for c in coords}
    vals = [lf["value"] for lf in leaves]
    for k, w in enumerate(vals):
        others = set().union(*[v.free_symbols for j, v in enumerate(vals) if j != k])
        if isinstance(w, (spy.exp, spy.log)):
            u, base = w.args[0], spy.Integer(0)
        elif w.is_Pow:
            u, base = w.exp, w.base
            if base == 1:
                return False
        else:
            return False
        own = (u.free_symbols & cs) - others - base.free_symbols
        if not any(spy.diff(u, c) != 0 for c in own):
            return False
    return True


def independent_leaves(leaves, coords, seed=0):
    """Whether the Jacobian of the exponents of the leaves (psi0 of exp(psi0), mu*log(b0) of b0^mu, and log(psi0))
    in the coordinates has full rank at a random rational point, the logarithms of the bases treated as new symbols."""
    rng = random.Random(seed)
    cs = [spy.Symbol(c) for c in coords]
    lam = {}
    rows = []
    for lf in leaves:
        if lf["absorbs"] is not None:
            continue
        w = lf["value"]
        if isinstance(w, spy.exp):
            u = w.args[0]
        elif isinstance(w, spy.log):
            u = w
        elif w.is_Pow:
            L = lam.setdefault(w.base, spy.Dummy("L"))
            u = w.exp * L
        else:
            return False
        rows.append(u)
    if not rows:
        return True

    def d(u, c):
        out = spy.diff(u, c)
        for b, L in lam.items():
            out += spy.diff(u, L) * spy.diff(b, c) / b
        return out

    pt = {c: spy.Rational(rng.randint(2, 10**6), rng.randint(2, 10**6)) for c in cs}
    pt.update({L: spy.Rational(rng.randint(2, 10**6), rng.randint(2, 10**6)) for L in lam.values()})
    J = spy.Matrix(
        [
            [
                d(u, c).xreplace(pt)
                if not isinstance(u, spy.log)
                else (spy.diff(u.args[0], c) / u.args[0]).xreplace(pt)
                for c in cs
            ]
            for u in rows
        ]
    )
    return J.rank() == len(rows)
