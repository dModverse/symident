"""The coordinates that the orbits of a block can drive to zero."""

import itertools
import re
from fractions import Fraction

import numpy as np
import sympy as spy

from ..errors import SYMPY_FAILS, sympy_fail
from ..rexpr import sym_sort
from ..sym.factor import factor_list
from .expr import fraction_of, free_syms, red_locals, red_sympify, tri_solve
from .sign import is_zero, reduced, sgn, sgn_poly, work_up


def ineq_str(e):
    """`e` > 0 as positive terms > negated negative terms, or None when all terms share a sign."""
    try:
        ex = spy.expand(e)
        tm = [str(x).replace("**", "^") for x in spy.Add.make_args(ex)]
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return None
    if not tm:
        return None
    neg = [t.startswith("-") for t in tm]
    if all(neg) or not any(neg):
        return None
    return (
        " + ".join(t for t, n in zip(tm, neg) if not n)
        + " > "
        + " + ".join(re.sub(r"^-", "", t) for t, n in zip(tm, neg) if n)
    )


def condition(e):
    """Sign of `e` on the domain, else the inequality under which it is positive; both None when undecided."""
    na = {"sign": None, "cond": None}
    try:
        fr = fraction_of(e)
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return na
    try:
        if spy.expand(fr[0]).is_zero:
            return {"sign": 0, "cond": None}
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        pass
    try:
        # num and den have no common factor, so the factors of the product are those of both
        fl = [factor_list(part) for part in fr]
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return na
    s = sgn_poly(fl[0][0]) * sgn_poly(fl[1][0])
    if s == 0:
        return na
    keep = []
    for f, k in fl[0][1] + fl[1][1]:
        try:
            k = int(k)
        except SYMPY_FAILS as exc:
            sympy_fail(exc)
            return na
        if k % 2 == 0:
            continue
        sf = sgn(f)
        if sf == 1:
            continue
        if sf == -1:
            s = -s
            continue
        keep.append(f)
    if not keep:
        return {"sign": s, "cond": None}
    q = spy.Integer(1)
    for f in keep:
        q = q * f
    if s < 0:
        q = q * spy.Integer(-1)
    sq = sgn_poly(q)
    if sq != 0:
        return {"sign": sq, "cond": None}
    return {"sign": None, "cond": ineq_str(q)}


def _any3(vals):
    """True if one value is True, None if none is but one is unknown, else False."""
    vals = list(vals)
    return True if any(v is True for v in vals) else (None if any(v is None for v in vals) else False)


def _nonnegative(A, j):
    """A combination w >= 0 of the rows of `A` with w_j > 0 and a small sum, or None; the candidate of the linear
    program is checked exactly."""
    from scipy.optimize import linprog

    A = np.asarray(A, dtype=np.int64)
    one = np.zeros(A.shape[1])
    one[j] = 1
    lp = linprog(A.sum(axis=1), A_ub=-A.T, b_ub=-one, bounds=(None, None))
    if lp.status != 0:
        return None
    c = [Fraction(float(x)).limit_denominator(1000) for x in lp.x]
    w = [sum(x * int(a) for x, a in zip(c, col)) for col in A.T]
    return w if w[j] > 0 and min(w) >= 0 else None


def weight_limit(b, v):
    """(coordinates, verdict) of the coordinate `v` of a scaling block at zero: a combination of the scalings with
    weights >= 0 and positive on `v` takes the coordinates of positive weight to zero, "yes"; a monomial invariant with
    exponents >= 0 and positive on `v` excludes it, "no"."""
    w = _nonnegative(b["Wres"], b["Wcols"].index(v))
    if w is not None:
        return [c for c, x in zip(b["Wcols"], w) if x > 0], "yes"
    K = np.asarray(b["inv_exps"], dtype=np.int64)
    if K.shape[1] and _nonnegative(K.T, b["support"].index(v)) is not None:
        return [v], "no"
    return [v], "unknown"


def zero_compat(b, fixed=()):
    """The coordinate sets that the orbit can drive to zero without divergence of another coordinate."""
    supp = [v for v in b["support"] if v not in set(fixed)]
    invs = b.get("invariants") or []
    if b.get("status") == "fixed" or b.get("resting_values") or not supp or not invs:
        return None
    loc = red_locals(list(invs) + supp)
    try:
        Ies = [red_sympify(iv.replace("^", "**"), loc) for iv in invs]
        fr = [spy.fraction(reduced(e)) for e in Ies]
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return None
    zero = spy.Integer(0)
    pv = {v: f"si_zero{i + 1}" for i, v in enumerate(supp)}
    certain = b.get("target") is None or len(invs) >= b["target"]
    comp_loc = red_locals([x for pr in b["preps"] for x in pr["comps"].values()]) if b.get("preps") else None

    def darboux_(v):
        if b.get("type") == "scaling":
            return True
        if b.get("preps") is None:
            return None
        for pr in b["preps"]:
            if v not in pr["comps"]:
                continue
            try:
                e = red_sympify(pr["comps"][v], comp_loc)
                if not spy.expand(e.subs([(spy.Symbol(v), zero)])).is_zero:
                    return False
            except SYMPY_FAILS as exc:
                sympy_fail(exc)
                return False
        return True

    def face_solve(eqs, unk, info):
        if not unk:
            return [{}]
        if len(eqs) >= len(unk):
            return tri_solve(eqs, unk, info)
        out = []
        for cols in itertools.combinations(unk, len(eqs)):
            if work_up():
                info["complete"] = False
                break
            out += tri_solve(eqs, list(cols), info)
        return out

    def face_eqs(Z):
        other = [u for u in supp if u not in Z]
        subs_v = [(spy.Symbol(u), spy.Symbol(pv[u])) for u in other] + [(spy.Symbol(u), zero) for u in Z]
        unk = [pv[u] for u in other]
        eqs, dens = [], []
        for num, den in fr:
            try:
                E = spy.expand(num.subs(subs_v) * den - num * den.subs(subs_v))
            except SYMPY_FAILS as exc:
                sympy_fail(exc)
                return None
            if E.is_zero:
                continue
            if not set(unk) & set(free_syms(E)):
                return "blocked"
            eqs.append(E)
            dens.append(den.subs(subs_v))
        return {"eqs": eqs, "dens": dens, "unk": unk, "other": other}

    def analyze(Z):
        f = face_eqs(Z)
        if f is None:
            return {"verdict": "unknown"}
        if f == "blocked":
            return {"verdict": "no"}
        info = {"complete": True}
        try:
            sols = face_solve(f["eqs"], f["unk"], info)
        except SYMPY_FAILS as exc:
            sympy_fail(exc)
            sols, info["complete"] = [], False
        grow, unclear = [], False
        for br in sols:
            free = [br.get(u) is None for u in f["unk"]]
            vals = {u: (spy.Symbol(u) if br.get(u) is None else br[u]) for u in f["unk"]}
            pairs = [(spy.Symbol(u), vals[u]) for u in f["unk"]]

            def vanishes(e):
                try:
                    return is_zero(e.subs(pairs))
                except SYMPY_FAILS as exc:
                    sympy_fail(exc)
                    return False

            hold = [vanishes(e) for e in f["eqs"]]
            if False in hold:
                continue
            if None in hold:
                unclear = True
                continue
            cnd, dead, opn = [], [], False
            for i, u in enumerate(f["unk"]):
                s = condition(vals[u])
                if s["sign"] == 1:
                    continue
                if s["sign"] is not None:
                    dead.append(f["other"][i])
                    continue
                free_u = [w for w, fr_ in zip(f["unk"], free) if fr_]
                if s["cond"] is None or any(re.search(r"\b" + w + r"\b", s["cond"]) for w in free_u):
                    opn = True
                    continue
                if s["cond"] not in cnd:
                    cnd.append(s["cond"])
            if dead:
                grow = list(dict.fromkeys(grow + dead))
                continue
            poles = [vanishes(d) for d in f["dens"]]
            if True in poles:
                continue
            if opn or None in poles:
                unclear = True
                continue
            parts = [f"{z} = 0" for z in Z] + [
                f"{o} = " + ("(free)" if fr_ else str(vals[u]).replace("**", "^"))
                for o, u, fr_ in zip(f["other"], f["unk"], free)
            ]
            at = ", ".join(parts)
            for u, p in pv.items():
                at = re.sub(r"\b" + p + r"\b", f"{u}'", at)
            return {"verdict": "if" if cnd else "yes", "condition": " & ".join(cnd), "at": at}
        if grow:
            return {"verdict": "grow", "grow": grow}
        return {"verdict": "no" if info["complete"] and not unclear else "unknown"}

    monomial = b.get("type") == "scaling" and b.get("Wres") is not None and b.get("inv_exps") is not None
    rows, seen = [], set()
    for v0 in supp:
        Z = [v0]
        if monomial:
            Z, verdict = weight_limit(b, v0)
            Z = sym_sort(Z)
            a = {"verdict": verdict}
            if verdict == "yes":
                a["at"] = ", ".join([f"{z} = 0" for z in Z] + [f"{u} = {u}'" for u in supp if u not in Z])
        while not monomial:
            a = analyze(Z)
            if a["verdict"] != "grow":
                break
            Z2 = sym_sort(list(dict.fromkeys(Z + a["grow"])))
            if len(Z2) == len(Z):
                a["verdict"] = "unknown"
                break
            Z = Z2
        key = ", ".join(Z)
        if key in seen:
            continue
        seen.add(key)
        if b.get("face") and key == ", ".join(sym_sort(b.get("transversal") or [])):
            continue
        rows.append(
            {
                "coordinates": key,
                "verdict": a["verdict"],
                "limit": _any3(darboux_(z) for z in Z) if a["verdict"] in ("yes", "if") else None,
                "certain": certain or a["verdict"] == "no",
                "condition": a.get("condition") or "",
                "at": a.get("at") or "",
            }
        )
    if b.get("face") and b.get("transversal"):
        Z = sym_sort(b["transversal"])
        sm = b.get("new_parameters") or {}
        pins_inv = {v: k for k, v in (b.get("pins") or {}).items()}
        parts = [f"{z} = 0" for z in Z] + [f"{pins_inv.get(cn, cn)} = {m}" for cn, m in sm.items()]
        rows = [
            {
                "coordinates": ", ".join(Z),
                "verdict": "yes",
                "limit": False,
                "certain": True,
                "condition": "",
                "at": ", ".join(parts),
            }
        ] + rows
    return rows or None
