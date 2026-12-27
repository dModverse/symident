"""Expressions of the reduction: parsing, generator preparation, module reduction and small algebraic solvers."""

import numpy as np
import sympy as spy

from .. import session
from ..errors import SYMPY_FAILS, LimitError, sympy_fail
from ..gfp import PRIMES, Pool, invmod, mulmod
from ..rexpr import sym_sort
from ..sym.factor import cancel, lcm, size
from ..sym.invariants import Products, _Frac, _NotRationalError, module_reduce_replay
from ..sym.invariants import expression as _from_flint
from ..sym.modp import eval_rational_mod_batch
from .scaling import _ID, rank_modp


def red_locals(strings):
    """SymPy symbols for the identifiers in `strings`, as locals for sympify."""
    if isinstance(strings, str):
        strings = [strings]
    return {x: spy.Symbol(x) for s in strings for x in _ID.findall(str(s)) if x}


_SYMP: dict = {}


def red_sympify(x, locals_):
    """`x` sympified with `locals_`, memoized."""
    key = str(x)
    hit = _SYMP.get(key)
    if hit is not None:
        return hit
    val = spy.sympify(key, locals=locals_)
    if len(_SYMP) > 4096:
        _SYMP.clear()
    _SYMP[key] = val
    return val


def free_syms(e):
    """The sorted names of the free symbols of `e`."""
    return sym_sort([str(s) for s in e.free_symbols])


# term products of one component with cleared denominators
CLEAR_WORK = 10**6


def _cleared(e, L):
    """The polynomial e L expanded, `L` a multiple of the denominator of `e`."""
    n, d = spy.fraction(cancel(e))
    q = cancel(L / d)
    F = _Frac(sorted({s.name for s in n.free_symbols | q.free_symbols} | {"_"}))
    try:
        (n, d), (q, r) = F.of(n), F.of(q)
    except _NotRationalError:
        return spy.expand(cancel(e * L))
    Products(CLEAR_WORK, "cleared denominators").spend(len(n) * len(q))
    return _from_flint(n * q / (d * r), [spy.Symbol(x) for x in F.idx])


def gen_prep(d, pins=None):
    """A curved generator with denominators cleared, as polynomial components."""
    out = {"ok": False, "comps": None, "support": None, "vars": None, "degree": None}
    comp0 = {k: str(v).replace("^", "**") for k, v in d["generator"].items()}
    pins = {k: v for k, v in (pins or {}).items() if not (k in comp0 and comp0[k] != "0")}
    loc = red_locals(list(comp0.values()) + list(pins.values()))
    try:
        exprs = {k: red_sympify(x, loc) for k, x in comp0.items()}
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        out["reason"] = "component not parseable by sympy"
        return out
    if pins:
        try:
            subs = [(spy.Symbol(nm), red_sympify(str(v).replace("^", "**"), loc)) for nm, v in pins.items()]
            exprs = {k: e.subs(subs) for k, e in exprs.items()}
        except SYMPY_FAILS as exc:
            sympy_fail(exc)
            out["reason"] = "gauge not substitutable"
            return out
    L = spy.Integer(1)
    for e in exprs.values():
        L = lcm(L, spy.fraction(cancel(e))[1])
    try:
        exprs = {k: _cleared(e, L) for k, e in exprs.items()}
    except LimitError as exc:
        session.note("limits", f"generator on {', '.join(comp0)}: {exc}")
        out["reason"] = str(exc)
        return out
    for e in exprs.values():
        try:
            if not e.is_polynomial():
                out["reason"] = "component not a rational function"
                return out
        except SYMPY_FAILS as exc:
            sympy_fail(exc)
            out["reason"] = "component not a rational function"
            return out
    comps = {k: str(e) for k, e in exprs.items()}
    nz = [k for k in comps if comps[k] != "0"]
    out["den"] = str(L)
    out["ok"] = True
    out["comps"] = {k: comps[k] for k in nz}
    out["support"] = nz
    out["vars"] = sym_sort(list(dict.fromkeys(nz + [s for k in nz for s in free_syms(exprs[k])])))
    degs = []
    for k in nz:
        try:
            degs.append(int(spy.total_degree(exprs[k])))
        except SYMPY_FAILS as exc:
            sympy_fail(exc)
            pass
    out["degree"] = max(degs) if degs else None
    return out


def group_by(sets):
    """Index groups of `sets`, joined transitively where sets share an element."""
    k = len(sets)
    if not k:
        return []
    parent = list(range(k))

    def find(i):
        while parent[i] != i:
            i = parent[i]
        return i

    for i in range(k - 1):
        for j in range(i + 1, k):
            if set(sets[i]) & set(sets[j]):
                parent[find(j)] = find(i)
    groups = {}
    for i in range(k):
        groups.setdefault(find(i), []).append(i)
    return [groups[g] for g in sorted(groups)]


def reduce_schedule(V, p):
    """Pivots (row, column) of a greedy elimination of `V` mod `p` with low fill-in, and the final fill."""
    V = np.array(V, dtype=np.int64)
    k = V.shape[0]
    used = [False] * k
    sched = []
    for _ in range(k):
        nz_r = np.sum(V != 0, axis=1)
        nz_c = np.sum(V != 0, axis=0)
        best = None
        for r in [i for i in range(k) if not used[i]]:
            for cc in np.nonzero(V[r])[0]:
                if nz_c[cc] < 2:
                    continue
                pinv = invmod(int(V[r, cc]), p)
                delta = 0
                for j in np.nonzero(V[:, cc])[0]:
                    if j == r:
                        continue
                    m = int(V[j, cc]) * pinv % p
                    delta += int(np.sum((V[j] - mulmod(V[r], m, p)) % p != 0)) - int(nz_r[j])
                if best is None or delta < best[2]:
                    best = (r, int(cc), delta)
        if best is None:
            break
        r, cc, _ = best
        piv = int(V[r, cc])
        for j in range(k):
            if j != r and V[j, cc] != 0:
                m = int(V[j, cc]) * invmod(piv, p) % p
                V[j] = (V[j] - mulmod(V[r], m, p)) % p
        used[r] = True
        sched.append((r, cc))
    return {"sched": sched, "fill": int(np.sum(V != 0))}


def eval_batch(exprs, pt, p):
    """Rational expressions at one integer point mod p; None where a denominator vanishes."""
    if not exprs:
        return []
    try:
        v = eval_rational_mod_batch([str(e) for e in exprs], list(pt.keys()), [[int(x) for x in pt.values()]], int(p))
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return [None] * len(exprs)
    out = [int(x) for x in np.asarray(v[0]).ravel()]
    return [None if x < 0 else x for x in out]


def module_reduce(preps, labels):
    """Module reduction of a curved block over the function field, replayed exactly."""
    k = len(preps)
    cols = sym_sort(list(dict.fromkeys(c for pr in preps for c in pr["support"])))
    vars_ = sym_sort(list(dict.fromkeys(v for pr in preps for v in pr["vars"])))
    if k < 2:
        return {"preps": preps, "labels_of": [[i] for i in range(k)], "combos": []}
    has = [[j for j, c in enumerate(cols) if c in pr["comps"]] for pr in preps]
    scheds = []
    for p in PRIMES[:2]:
        pool = Pool()
        vals0 = pool(np.arange(1, len(vars_) + 1) + 7)
        pt = dict(zip(vars_, [int(x) for x in vals0]))
        exprs = [preps[r]["comps"][cols[c]] for r in range(k) for c in has[r]]
        vals = [0 if x is None else x for x in eval_batch(exprs, pt, p)]
        V = np.zeros((k, len(cols)), dtype=np.int64)
        off = 0
        for r in range(k):
            for c in has[r]:
                V[r, c] = vals[off]
                off += 1
        scheds.append(reduce_schedule(V, p))
    sched = min(scheds, key=lambda s: s["fill"])["sched"]
    try:
        rr = module_reduce_replay(
            [dict(pr["comps"]) for pr in preps], list(cols), [[int(r) + 1, int(c) + 1] for r, c in sched]
        )
    except LimitError as exc:
        # the directions as detected span the same module
        session.note("limits", f"directions {', '.join(labels)} not combined: {exc}")
        return {"preps": preps, "labels_of": [[i] for i in range(k)], "combos": []}
    cand = [{"pr": preps[j], "src_idx": [j], "combo": None} for j in range(k)]
    for j in range(k):
        comps = {kk: v for kk, v in (rr["rows"][j] or {}).items()}
        if not comps:
            continue
        pr = gen_prep({"generator": comps})
        if not pr["ok"] or not pr["support"]:
            continue
        Crow = [str(x) for x in rr["combo"][j]]
        src_idx = [i for i, x in enumerate(Crow) if x != "0"]
        if len(src_idx) == 1 and src_idx[0] == j and Crow[j] == "1":
            continue
        combo = " + ".join(f"({Crow[i]})*{labels[i]}" for i in src_idx) + f"  [support {len(pr['support'])}]"
        cand.append({"pr": pr, "src_idx": src_idx, "combo": combo})
    p = PRIMES[0]
    pool = Pool()
    pt = dict(zip(vars_, [int(x) for x in pool(np.arange(1, len(vars_) + 1) + 23)]))

    def vrow(pr):
        out = np.zeros(len(cols), dtype=np.int64)
        hs = [j for j, c in enumerate(cols) if c in pr["comps"]]
        if hs:
            v = eval_batch([pr["comps"][cols[j]] for j in hs], pt, p)
            for j, x in zip(hs, v):
                out[j] = 0 if x is None else x
        return out

    order = sorted(range(len(cand)), key=lambda j: len(cand[j]["pr"]["support"]))
    acc = np.zeros((0, len(cols)), dtype=np.int64)
    out_preps, labels_of, combos = [], [], []
    for j in order:
        if acc.shape[0] == k:
            break
        aug = np.vstack([acc, vrow(cand[j]["pr"])])
        if rank_modp(aug, p) > acc.shape[0]:
            acc = aug
            out_preps.append(cand[j]["pr"])
            labels_of.append(cand[j]["src_idx"])
            if cand[j]["combo"] is not None:
                combos.append(cand[j]["combo"])
    return {"preps": out_preps, "labels_of": labels_of, "combos": combos}


RADICAL_NODES = 3000


# a discriminant is tested for a square only below this size
SQUARE_NODES = 400
# the size past which an equation is not solved by elimination: the conversion to a polynomial has no bound on time
ROOT_NODES = 5000
# the size of an equation after the substitution of a root with a radical, past which it is not combined
SUBST_NODES = 20000
# term products of one substitution in flint
SUBST_WORK = 10**7


def _incomplete(info, why=None):
    """Mark the record `info` as incomplete, if one is given, and record the cap `why` that a step would pass."""
    from .sign import DOMAIN

    if info is not None:
        info["complete"] = False
    if why is not None and why not in DOMAIN["cuts"]:
        DOMAIN["cuts"].append(why)


def _substituted(e, v, r, info):
    """`e` at v = r, a root with a radical, as one fraction, or None past the size or the work of the search, both taken
    before the substitution."""
    from .sign import charge

    sv = spy.Symbol(v)
    n = size(e, {sv: r}, SUBST_NODES)
    if n > SUBST_NODES:
        _incomplete(info, f"an equation above {SUBST_NODES} nodes is not combined")
        return None
    if charge(n, 250):
        _incomplete(info)
        return None
    out = fast_cancel(e.subs([(sv, r)]), True)
    if _radical_heavy(out):
        _incomplete(info)
        return None
    return out


def _nodes_above(e, cap=None):
    """Whether `e` has more than `cap` (RADICAL_NODES) nodes."""
    cap = RADICAL_NODES if cap is None else cap
    return size(e, cap=cap) > cap


def _radical_heavy(e):
    """Whether `e` contains a radical and more than RADICAL_NODES nodes."""
    return any(not a.exp.is_Integer for a in e.atoms(spy.Pow)) and _nodes_above(e)


def _low_roots(c):
    """The roots of the linear or quadratic polynomial with coefficients `c`, highest first, by the formulas."""
    if len(c) == 2:
        return [spy.cancel(-c[1] / c[0])]
    a, b, d = c
    disc = spy.expand(b**2 - 4 * a * d)
    if disc == 0:
        return [spy.cancel(-b / (2 * a))]
    if _nodes_above(disc, SQUARE_NODES):
        r = spy.sqrt(disc)
        return [(-b + r) / (2 * a), (-b - r) / (2 * a)]
    k, fl = spy.sqf_list(disc)
    odd = spy.Mul(*[f for f, m in fl if m % 2])
    if k < 0:
        # a negative content stays under the root with the odd part: no imaginary unit for a real radicand
        k, odd = -k, spy.expand(-odd)
    # a square discriminant gives rational roots
    r = spy.sqrt(k) * spy.Mul(*[f ** (m // 2) for f, m in fl]) * spy.sqrt(odd)
    return [(-b + r) / (2 * a), (-b - r) / (2 * a)]


def _flint_frac(e):
    """(F, syms, num, den) of a rational `e` reduced by the gcd, or None outside the scope of _Frac."""
    syms = sorted(e.free_symbols, key=lambda t: t.name)
    names = [t.name for t in syms]
    if len(set(names)) < len(names):
        return None
    F = _Frac(names or ["_"])
    try:
        num, den = F.of(e)
    except (_NotRationalError, ZeroDivisionError):
        return None
    if den.is_zero():
        return None
    g = num.gcd(den)
    if not g.is_zero():
        num, den = num / g, den / g
    lc = den.leading_coefficient()
    return F, syms, num / lc, den / lc


def fast_cancel(e, together=False):
    """`e` as one reduced fraction num/den of expanded polynomials over Q; spy.cancel (spy.together) outside it."""
    fr = _flint_frac(e)
    if fr is None:
        return spy.together(e) if together else spy.cancel(e)
    _, syms, num, den = fr
    n = _from_flint(num, syms)
    return n if den.is_one() else n / _from_flint(den, syms)


def fraction_of(e):
    """(num, den) of `e` reduced, polynomials over Q for a rational `e`; the parts of spy.cancel outside it."""
    fr = _flint_frac(e)
    if fr is None:
        return spy.fraction(spy.cancel(spy.together(e)))
    _, syms, num, den = fr
    return _from_flint(num, syms), _from_flint(den, syms)


def _roots_flint(e, v):
    """(roots, complete) of roots_in for a rational `e`, factored by flint over Q; None outside that scope."""
    if v not in {t.name for t in e.free_symbols}:
        return [], True
    fr = _flint_frac(e)
    if fr is None:
        return None
    F, syms, num, _ = fr
    i = [t.name for t in syms].index(v)

    def coeffs(f):
        """Coefficients of `f` in v, highest first."""
        by = {}
        for m, c in f.to_dict().items():
            by.setdefault(m[i], {})[m[:i] + (0,) + m[i + 1 :]] = c
        d = max(by)
        return [F.R.from_dict(by[k]) if k in by else F.zero for k in range(d, -1, -1)]

    deg = num.degrees()[i]
    if deg <= 0:
        return [], True
    if deg <= 2:
        facs = [num]
    elif _nodes_above(e):
        return [], False
    else:
        facs = [f for f, _ in num.factor()[1] if f.degrees()[i] > 0]
    out, complete = [], True
    for f in facs:
        dg = f.degrees()[i]
        if dg > 2:
            complete = False
            continue
        c = coeffs(f)
        if dg == 1:
            g = c[1].gcd(c[0])
            out.append(_from_flint(-(c[1] / g), syms) / _from_flint(c[0] / g, syms))
            continue
        out += _low_roots([_from_flint(x, syms) for x in c])
    return out, complete


def roots_in(e, v, info=None):
    """Roots in `v` of the linear and quadratic numerator factors of `e`; else `info["complete"]` is False.

    Roots free of `v` (from an earlier quadratic) are factored as separate symbols: over Q with them as generators,
    not over an algebraic number field, whose construction in SymPy is very slow. A factor that splits only over the
    field remains of degree above 2 and marks the branches as incomplete."""
    from .sign import charge

    sv = spy.Symbol(v)
    n = size(e, cap=ROOT_NODES)
    if n > ROOT_NODES or charge(n, 250):
        _incomplete(info)
        return []
    fast = _roots_flint(e, v)
    if fast is not None:
        if not fast[1]:
            _incomplete(info)
        return fast[0]
    try:
        num = spy.fraction(spy.together(e))[0]
        if _radical_heavy(num):
            # factoring a large polynomial over a radical has no bound on time
            _incomplete(info)
            return []
        rad = {a: spy.Dummy() for a in num.atoms(spy.Pow) if not a.exp.is_Integer and not a.has(sv)}
        num = num.xreplace(rad)
        if not num.is_polynomial(sv):
            _incomplete(info)
            return []
        # a factorization is needed only past degree 2, and only below a bounded size
        pn = spy.Poly(num, sv)
        if pn.degree() <= 2:
            fl = (1, [(pn, 1)])
        elif _nodes_above(num):
            _incomplete(info)
            return []
        else:
            fl = spy.factor_list(num, sv)
        back = {d: a for a, d in rad.items()}
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        _incomplete(info)
        return []
    out = []
    for fm in fl[1]:
        f = fm[0]
        try:
            pf = f if isinstance(f, spy.Poly) else spy.Poly(f, sv)
            dg = int(pf.degree())
            if dg > 2:
                raise ValueError("degree above 2")
            if dg >= 1:
                out += [r.xreplace(back) for r in _low_roots(pf.all_coeffs())]
        except SYMPY_FAILS + (ValueError,) as exc:
            if not isinstance(exc, ValueError):
                sympy_fail(exc)
            _incomplete(info)
    return out


# flint terms per unit of work of the section search, where SymPy expressions spend 250 nodes per unit
_TERMS_PER_UNIT = 60


# the size of an entry of the fraction-free elimination past which a linear system goes to the triangular search
_LINEAR_TERMS = 2000


class _TriFlint:
    """tri_solve on the numerators of rational equations in flint; a quadratic branch continues in SymPy."""

    def __init__(self, F, syms):
        self.F, self.syms = F, syms
        self.idx = {t.name: i for i, t in enumerate(syms)}

    def norm(self, P):
        return P / P.leading_coefficient() if not P.is_zero() else P

    def subst(self, P, i, c, d):
        """The numerator of P at x_i = c/d: sum_j a_j c^j d^(k-j) for the coefficients a_j of P in x_i."""
        k = P.degrees()[i]
        if k <= 0:
            return P, 0
        by = {}
        for m, a in P.to_dict().items():
            by.setdefault(m[i], {})[m[:i] + (0,) + m[i + 1 :]] = a
        coef = [self.F.R.from_dict(by[j]) if j in by else self.F.zero for j in range(k + 1)]
        H = coef[k]
        dp = self.F.one
        for j in range(k - 1, -1, -1):
            dp = dp * d
            H = H * c + coef[j] * dp
        return H, k

    def frac_subst(self, fr, i, c, d):
        """The fraction fr at x_i = c/d, None where the denominator vanishes there."""
        n, kn = self.subst(fr[0], i, c, d)
        m, km = self.subst(fr[1], i, c, d)
        if kn > km:
            m = m * d ** (kn - km)
        elif km > kn:
            n = n * d ** (km - kn)
        if m.is_zero():
            return None
        g = n.gcd(m)
        n, m = n / g, m / g
        lc = m.leading_coefficient()
        return n / lc, m / lc

    def off_domain(self, sol):
        """Whether the branch `sol` sets a positive coordinate to zero or to a value negative on the declared domain."""
        from .sign import positive_set, sgn

        pos = positive_set()
        for w, x in sol.items():
            if pos is not None and w not in {str(c) for c in pos}:
                continue
            e = self.to_sympy(x) if isinstance(x, tuple) else x
            if e == 0 or sgn(e) == -1:
                return True
        return False

    def to_sympy(self, fr):
        n = _from_flint(fr[0], self.syms)
        return n if fr[1].is_one() else n / _from_flint(fr[1], self.syms)

    def solve(self, sys_, vars_, info):
        from .sign import DOMAIN, budget_spent, charge, work_up

        if not vars_:
            return [{}]
        if work_up():
            _incomplete(info)
            return []
        F = self.F
        for i, P in enumerate(sys_):
            if P.is_zero():
                continue
            degs = P.degrees()
            for v in vars_:
                vi = self.idx[v]
                if degs[vi] <= 0:
                    continue
                if DOMAIN.get("work") is not None:
                    DOMAIN["work"] += len(P) // _TERMS_PER_UNIT
                if len(P) * 4 > ROOT_NODES or budget_spent():
                    # past the size of roots_in, or past the budget, the equation is not solved
                    _incomplete(info)
                    continue
                if degs[vi] <= 2:
                    facs = [P]
                elif len(P) * 4 > RADICAL_NODES:
                    _incomplete(info)
                    continue
                else:
                    facs = [f for f, _ in P.factor()[1] if f.degrees()[vi] > 0]
                out, off = [], 0
                for f in facs:
                    dg = f.degrees()[vi]
                    if dg > 2:
                        _incomplete(info)
                        continue
                    rest = [Q for j, Q in enumerate(sys_) if j != i]
                    later = [x for x in vars_ if x != v]
                    if dg == 2:
                        out += self.quadratic(f, vi, v, rest, later, info)
                        continue
                    by = {}
                    for m, a in f.to_dict().items():
                        by.setdefault(m[vi], {})[m[:vi] + (0,) + m[vi + 1 :]] = a
                    c1, c0 = F.R.from_dict(by.get(1, {})), F.R.from_dict(by.get(0, {}))
                    g = c1.gcd(c0)
                    c, d = -(c0 / g), c1 / g
                    lc = d.leading_coefficient()
                    c, d = c / lc, d / lc
                    top = max(len(c), len(d))
                    if sum(len(Q) * 2 * top ** max(Q.degrees()[vi], 0) for Q in rest) > SUBST_WORK:
                        _incomplete(info, f"a substitution past {SUBST_WORK} term products is not done")
                        continue
                    sub = [self.norm(self.subst(Q, vi, c, d)[0]) for Q in rest]
                    if DOMAIN.get("work") is not None:
                        DOMAIN["work"] += sum(len(Q) for Q in sub) // _TERMS_PER_UNIT
                    if budget_spent():
                        _incomplete(info)
                        break
                    for sol in self.solve(sub, later, info):
                        sol = dict(sol)
                        if all(isinstance(x, tuple) for x in sol.values()):
                            piv = d
                            for w, x in sol.items():
                                piv = self.subst(piv, self.idx[w], x[0], x[1])[0]
                            r = (c, d)
                            for w, x in sol.items():
                                r = r and self.frac_subst(r, self.idx[w], x[0], x[1])
                            # where the coefficient of v vanishes the equation holds for every v,
                            # and off the declared domain one point of that family stands for it
                            if piv.is_zero() and not self.off_domain(sol):
                                _incomplete(info)
                                continue
                            if piv.is_zero() and r is None:
                                off += 1
                                continue
                        else:
                            # a branch through a quadratic root holds radicals: SymPy substitutes them
                            vals = {w: self.to_sympy(x) if isinstance(x, tuple) else x for w, x in sol.items()}
                            e = self.to_sympy((c, d)).subs([(self.syms[self.idx[w]], x) for w, x in vals.items()])
                            if _radical_heavy(e) or e.has(spy.zoo, spy.nan) or charge(size(e), 250):
                                _incomplete(info)
                                continue
                            r, sol = fast_cancel(e), vals
                        sol[v] = r
                        out.append(sol)
                        if budget_spent():
                            _incomplete(info)
                            break
                if out:
                    return out
                if off and len(facs) == 1:
                    # every branch of this pivot lies off the domain: the search ends as on a solution
                    return []
        if not any(Q.is_constant() and not Q.is_zero() for Q in sys_):
            _incomplete(info)
        return []

    def linear(self, sys_, vars_):
        """The solution of a square system affine in `vars_` by fraction-free elimination, None when singular."""
        n = len(vars_)
        vi = [self.idx[v] for v in vars_]
        M = []
        for P in sys_:
            row = [{} for _ in range(n + 1)]
            for m, a in P.to_dict().items():
                hit = [k for k, i in enumerate(vi) if m[i]]
                if len(hit) > 1 or (hit and m[vi[hit[0]]] > 1):
                    return None
                k = hit[0] if hit else n
                mm = list(m)
                if hit:
                    mm[vi[k]] = 0
                row[k][tuple(mm)] = a if hit else -a
            M.append([self.F.R.from_dict(d) for d in row])
        prev, meter = self.F.one, Products(SUBST_WORK, "elimination")
        for k in range(n):
            piv = min((r for r in range(k, n) if not M[r][k].is_zero()), key=lambda r: len(M[r][k]), default=None)
            if piv is None:
                return None
            M[k], M[piv] = M[piv], M[k]
            for r in range(n):
                if r == k:
                    continue
                meter.spend(sum(len(M[k][k]) * len(M[r][j]) + len(M[r][k]) * len(M[k][j]) for j in range(n + 1)))
                M[r] = [(M[k][k] * M[r][j] - M[r][k] * M[k][j]) / prev if j != k else self.F.zero for j in range(n + 1)]
                if any(len(x) > _LINEAR_TERMS for x in M[r]):
                    return None
            prev = M[k][k]
        out = {}
        for k, v in enumerate(vars_):
            num, den = M[k][n], M[k][k]
            g = num.gcd(den)
            num, den = num / g, den / g
            lc = den.leading_coefficient()
            out[v] = (num / lc, den / lc)
        return out

    def quadratic(self, f, vi, v, rest, later, info):
        """The branches of a quadratic factor in v: the roots by formula, the rest of the system in SymPy."""
        by = {}
        for m, a in f.to_dict().items():
            by.setdefault(m[vi], {})[m[:vi] + (0,) + m[vi + 1 :]] = a
        cs = [_from_flint(self.F.R.from_dict(by.get(k, {})), self.syms) for k in (2, 1, 0)]
        out = []
        for r in _low_roots(cs):
            if r.has(spy.I):
                _incomplete(info)
                continue
            sub = _all_substituted([_from_flint(Q, self.syms) for Q in rest], v, r, info)
            if sub is None:
                continue
            for s in _tri_solve_sympy(sub, later, info):
                s = {k: (self.to_sympy(x) if isinstance(x, tuple) else x) for k, x in s.items()}
                e = _root_at(r, s, info)
                if e is None:
                    continue
                s[v] = e
                out.append(s)
        return out


def _all_substituted(eqs, v, r, info):
    """The equations at v = r by _substituted(), None where one is missing."""
    out = []
    for e in eqs:
        x = _substituted(e, v, r, info)
        if x is None:
            return None
        out.append(x)
    return out


def _root_at(r, sol, info):
    """The root `r` at the solution `sol` of the other variables, reduced; None where it is above RADICAL_NODES nodes
    with a radical, since canceling a large one has no bound on time, or past the work of the search."""
    from .sign import charge

    if not sol:
        return r
    e = r.subs([(spy.Symbol(k), x) for k, x in sol.items()])
    if _radical_heavy(e) or charge(size(e), 250):
        _incomplete(info)
        return None
    return fast_cancel(e)


def tri_solve(sys_, vars_, info=None):
    """Triangular elimination of the equations; `info["complete"]` is False when a branch may be missing.

    The elimination ends, with the branches marked as incomplete, when the work cap of the section search is
    exhausted; each call consumes one unit. Rational equations are eliminated on their numerators in flint, with the
    same branches."""
    if vars_ and sys_:
        syms = sorted({t for e in sys_ for t in e.free_symbols}, key=lambda t: t.name)
        names = [t.name for t in syms]
        if len(set(names)) == len(names) and set(vars_) <= set(names):
            F = _Frac(names)
            try:
                polys = []
                for e in sys_:
                    n, d = F.of(e)
                    if d.is_zero():
                        raise _NotRationalError
                    n = n / n.gcd(d) if not n.is_zero() else n
                    polys.append(n / n.leading_coefficient() if not n.is_zero() else n)
            except (_NotRationalError, ZeroDivisionError):
                polys = None
            if polys is not None:
                T = _TriFlint(F, syms)
                polys_v = [P for P in polys if not P.is_zero()]
                if len(polys_v) == len(vars_) and all(sum(P.degrees()[T.idx[v]] for v in vars_) >= 1 for P in polys_v):
                    try:
                        lin = T.linear(polys_v, list(vars_))
                    except LimitError:
                        lin = None
                    if lin is not None:
                        from .sign import work_up

                        if work_up():
                            _incomplete(info)
                            return []
                        return [{k: T.to_sympy(x) for k, x in lin.items()}]
                return [
                    {k: (T.to_sympy(x) if isinstance(x, tuple) else x) for k, x in s.items()}
                    for s in T.solve(polys, list(vars_), info)
                ]
    return _tri_solve_sympy(sys_, vars_, info)


def _tri_solve_sympy(sys_, vars_, info=None):
    """The elimination of tri_solve in SymPy."""
    from .sign import budget_spent, work_up

    if not vars_:
        return [{}]
    if work_up():
        _incomplete(info)
        return []
    for i, eq in enumerate(sys_):
        fs = set(free_syms(eq))
        for v in vars_:
            if v not in fs:
                continue
            here = {"complete": True}
            roots = roots_in(eq, v, here)
            # a root with the imaginary unit gives no real section: the branch of the root is dropped
            # and counts as missing
            real = [r for r in roots if not r.has(spy.I)]
            if len(real) < len(roots):
                here["complete"] = False
                roots = real
            if not here["complete"]:
                _incomplete(info)
            if not roots:
                continue
            out = []
            for r in roots:
                try:
                    rest = _all_substituted([e for j, e in enumerate(sys_) if j != i], v, r, info)
                except SYMPY_FAILS as exc:
                    sympy_fail(exc)
                    _incomplete(info)
                    continue
                if rest is None:
                    continue
                for s in _tri_solve_sympy(rest, [x for x in vars_ if x != v], info):
                    s = dict(s)
                    e = _root_at(r, s, info)
                    if e is None:
                        continue
                    s[v] = e
                    out.append(s)
                    if budget_spent():
                        _incomplete(info)
                        break
            if out:
                return out
    # no branch is complete only when an equation is a nonzero constant
    if not any(e.is_number and e != 0 for e in sys_):
        _incomplete(info)
    return []
