"""Monomial, polynomial and rational invariants from modular nullspaces."""

import math
import re

import numpy as np
import sympy as spy

from .. import _core
from ..errors import SYMPY_FAILS, InapplicableError, sympy_fail
from ..gfp import PRIMES, Pool, invmod, mulmod, rat_recon, rref_extend, rref_modp
from ..rexpr import sym_sort
from ..sym.invariants import verify_invariants
from .expr import eval_batch, red_locals, red_sympify
from .scaling import mono_string, primitive_rows


def exact_rank(rows):
    """Rank modulo the first engine prime of a matrix of exact rationals, a lower bound over Q; None if not rational."""
    p = PRIMES[0]
    if not len(rows):
        return 0
    M = []
    for r in rows:
        out = []
        for x in r:
            try:
                q = spy.Rational(x)
            except (TypeError, ValueError):
                return None
            if not q.is_Rational or int(q.q) % p == 0:
                return None
            out.append(int(q.p) % p * invmod(int(q.q) % p, p) % p)
        M.append(out)
    return int(rref_modp(np.array(M, dtype=np.int64), p)["rank"])


def certified_rank(rows):
    """A lower bound of the rank of a matrix of exact numbers, modulo a prime or by a certified nonzero minor."""
    import scipy.linalg

    r = exact_rank(rows)
    if r is not None:
        return r
    sel, fl = [], []
    for row in rows:
        try:
            f = [float(spy.N(x)) for x in row]
        except SYMPY_FAILS as exc:
            sympy_fail(exc)
            continue
        if not np.all(np.isfinite(f)):
            continue
        cand = sel + [row]
        cols = sorted(scipy.linalg.qr(np.array(fl + [f]), pivoting=True)[2][: len(cand)])
        try:
            det = spy.Matrix([[r_[c] for c in cols] for r_ in cand]).det(method="berkowitz")
            ok = det.evalf(30, strict=True) != 0
        except SYMPY_FAILS + (spy.core.evalf.PrecisionExhausted,) as exc:
            sympy_fail(exc)
            ok = False
        if ok:
            sel.append(row)
            fl.append(f)
    return len(sel)


def eta_rows(preps, vars_, pt, p):
    """Log-derivative rows eta_i = xi_i(z)/z_i of a block at one point mod p."""
    idx = [[i for i, v in enumerate(vars_) if v in pr["comps"]] for pr in preps]
    exprs = [preps[g]["comps"][vars_[i]] for g in range(len(preps)) for i in idx[g]]
    vals = eval_batch(exprs, pt, p)
    if any(v is None for v in vals):
        return None
    rows = np.zeros((len(preps), len(vars_)), dtype=np.int64)
    off = 0
    for g in range(len(preps)):
        for k, i in enumerate(idx[g]):
            rows[g, i] = vals[off + k] * invmod(int(pt[vars_[i]]) % p, p) % p
        off += len(idx[g])
    return rows


def modular_nullspace(rows_at, n, eval_vars, min_rows=0):
    """Common nullspace of sampled rows over the engine primes as primitive integer columns, from at least `min_rows`
    rows."""
    basis_per, pivots_per, n_rows = {}, {}, 0
    nv = len(eval_vars)
    for pi, p in enumerate(PRIMES, start=1):
        pool = Pool()
        n_new = 0
        prev, flat = -1, 0
        off, draws = 50 * pi, 0
        chunk = max(1, min(16, n // 8))
        red, rpiv = np.zeros((0, n), dtype=np.int64), []
        pend = np.zeros((0, n), dtype=np.int64)
        while True:
            pt = dict(zip(eval_vars, [int(x) for x in pool(np.arange(1, nv + 1) + off)]))
            off += nv
            draws += 1
            new = rows_at(pt, p)
            if new is None:
                if draws > 25:
                    break
                continue
            new = np.asarray(new, dtype=np.int64).reshape(-1, n)
            n_new += new.shape[0]
            pend = np.vstack([pend, new])
            if pend.shape[0] < chunk and n_new <= 4 * n + 20:
                continue
            red, rpiv = rref_extend(red, rpiv, pend, p)
            pend = np.zeros((0, n), dtype=np.int64)
            r = len(rpiv)
            if r == n:
                break
            flat = flat + 1 if r == prev else 0
            prev = r
            if (flat >= 2 and n_new >= min_rows) or n_new > max(4 * n + 20, min_rows):
                break
        n_rows = max(n_rows, n_new)
        if n_new == 0:
            return {"basis": None, "rows": 0}
        if pend.shape[0]:
            red, rpiv = rref_extend(red, rpiv, pend, p)
        ref = {"R": red}
        piv = list(rpiv)
        free = [c for c in range(n) if c not in set(piv)]
        if not free:
            return {"basis": np.zeros((n, 0), dtype=np.int64), "rows": n_rows}
        pivots_per[pi] = piv
        B = np.zeros((n, len(free)), dtype=np.int64)
        for j, fc in enumerate(free):
            v = np.zeros(n, dtype=np.int64)
            v[fc] = 1
            for ri, pc in enumerate(piv):
                v[pc] = (p - int(ref["R"][ri, fc])) % p
            B[:, j] = v
        basis_per[pi] = B
    first = pivots_per.get(1)
    use = [pi for pi in sorted(pivots_per) if pivots_per[pi] == first]
    if len(use) < 2:
        return {"basis": None, "rows": n_rows}
    nf = basis_per[use[0]].shape[1]
    residues = np.stack([basis_per[pi].flatten(order="F") for pi in use], axis=1)
    rec = rat_recon(residues, [PRIMES[pi - 1] for pi in use])
    if any(d == "0" for d in rec["den"]):
        return {"basis": None, "rows": n_rows}
    num = [int(x) for x in rec["num"]]
    den = [int(x) for x in rec["den"]]
    if any(abs(x) > 2**40 for x in num) or any(x > 2**40 for x in den):
        return {"basis": None, "rows": n_rows}
    B = np.zeros((n, nf), dtype=object)
    for j in range(nf):
        dj = den[j * n : (j + 1) * n]
        L = 1
        for d in set(dj):
            L = L * d // math.gcd(L, d)
        for i in range(n):
            B[i, j] = num[j * n + i] * (L // dj[i])
    B = B.astype(np.int64)
    return {"basis": primitive_rows(B.T).T, "rows": n_rows}


def monomial_invariants(preps):
    """Laurent-monomial invariants: the integer kernel of the log-derivative rows."""
    vars_ = sym_sort(list(dict.fromkeys(v for pr in preps for v in pr["support"])))
    eval_vars = sym_sort(list(dict.fromkeys(vars_ + [v for pr in preps for v in pr["vars"]])))
    n = len(vars_)
    ns = modular_nullspace(lambda pt, p: eta_rows(preps, vars_, pt, p), n, eval_vars)
    cert = f"monomial stage: exact modular nullspace over {len(PRIMES)} primes, {ns['rows']} sampling rows"
    if ns["basis"] is None:
        return {"ok": False, "invariants": [], "exps": None, "cert": cert + "; reconstruction failed (inconclusive)"}
    if ns["basis"].shape[1] == 0:
        return {"ok": False, "invariants": [], "exps": None, "cert": f"no Laurent-monomial invariant ({cert})"}
    inv = [mono_string(ns["basis"][:, j], vars_) for j in range(ns["basis"].shape[1])]
    return {"ok": True, "invariants": inv, "exps": ns["basis"], "vars": vars_, "cert": cert}


def poly_string(cf, expts, vars_):
    """The integer polynomial with coefficients `cf` on the monomials `expts` as a string."""
    terms = []
    for k in np.nonzero(np.asarray(cf))[0]:
        mono = mono_string(expts[k], vars_)
        a = int(cf[k])
        if mono == "1":
            terms.append(str(a))
        elif a == 1:
            terms.append(mono)
        elif a == -1:
            terms.append(f"-{mono}")
        else:
            terms.append(f"{a}*{mono}")
    out = terms[0]
    for t in terms[1:]:
        out += (" - " if t.startswith("-") else " + ") + re.sub(r"^-", "", t)
    return out


def _rows_mono(preps, vars_, expts):
    def rows_at(pt, p):
        eta = eta_rows(preps, vars_, pt, p)
        if eta is None:
            return None
        mv = np.asarray(_core.sym_mono_residues(expts, [int(pt[v]) % p for v in vars_], p), dtype=np.int64)
        inner = (expts @ eta.T) % p
        return np.stack([mulmod(mv, inner[:, g], p) for g in range(eta.shape[0])])

    return rows_at


def _direction_rank(preps, moved, vars_, ipt):
    """A certified lower bound of the rank of the block directions on the moved coordinates at the point `ipt`."""
    from ..sym.modp import eval_rational_mod

    P = PRIMES[0]
    rows = []
    try:
        for pr in preps:
            row = []
            for v in moved:
                x = eval_rational_mod(str(pr["comps"][v]), vars_, ipt, P) if v in pr["comps"] else 0
                if x is None:
                    raise InapplicableError("pole")
                row.append(int(x))
            rows.append(row)
        return int(rref_modp(np.array(rows, dtype=np.int64).reshape(len(preps), len(moved)), P)["rank"])
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
    sub = {spy.Symbol(v): spy.Integer(int(x)) for v, x in zip(vars_, ipt)}
    loc = red_locals([str(x) for pr in preps for x in pr["comps"].values()])
    try:
        M = [
            [
                red_sympify(str(pr["comps"][v]).replace("^", "**"), loc).xreplace(sub)
                if v in pr["comps"]
                else spy.Integer(0)
                for v in moved
            ]
            for pr in preps
        ]
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return 0
    return certified_rank(M)


def independent_poly(B, expts, vars_, moved, preps):
    """A functionally independent subset by a greedy Jacobian rank test modulo a prime at an integer point."""
    ip = [int(x) for x in Pool()(np.arange(1, len(vars_) + 1) + 5)]
    target = len(moved) - _direction_rank(preps, moved, vars_, ip)
    m_idx = [vars_.index(m) for m in moved]
    deg = expts.sum(axis=1)
    key = [float(np.max(deg[B[:, j] != 0])) * 1e4 + float(np.sum(B[:, j] != 0)) for j in range(B.shape[1])]
    cfs = [[spy.Rational(x) for x in B[:, j]] for j in range(B.shape[1])]
    P = next((q for q in PRIMES if all(int(c.q) % q for col in cfs for c in col) and all(x % q for x in ip)), None)
    if P is None:
        return list(range(min(1, B.shape[1])))
    mvp = [int(np.prod([pow(ip[k], int(e), P) for k, e in enumerate(row)], dtype=object) % P) for row in expts]

    def grad_p(cf):
        # the gradient of sum_i cf_i m_i at the integer point, exactly modulo P
        c = [int(x.p) % P * invmod(int(x.q) % P, P) % P for x in cf]
        return [
            sum(c[i] * int(expts[i, k]) * mvp[i] for i in range(len(c))) % P * invmod(ip[k] % P, P) % P for k in m_idx
        ]

    Jp, sel = [], []
    for j in sorted(range(B.shape[1]), key=lambda j: key[j]):
        if len(sel) >= target and target > 0:
            break
        r = grad_p(cfs[j])
        if int(rref_modp(np.array(Jp + [r], dtype=np.int64), P)["rank"]) > len(Jp):
            Jp.append(r)
            sel.append(j)
    if not sel:
        sel = list(range(min(1, B.shape[1])))
    return sel


def poly_invariants(preps, d_poly):
    """Polynomial invariants of total degree <= d_poly."""
    from ..gfp import mono_table

    moved = sym_sort(list(dict.fromkeys(v for pr in preps for v in pr["support"])))
    vars_ = sym_sort(list(dict.fromkeys(moved + [v for pr in preps for v in pr["vars"]])))
    # the ansatz of the largest degree up to d_poly within POLY_CAP unknowns; it holds those of lower degree
    d_used = int(d_poly)
    while (
        d_used >= 1
        and math.comb(len(vars_) + d_used, d_used) - math.comb(len(vars_) - len(moved) + d_used, d_used) > POLY_CAP
    ):
        d_used -= 1
    if d_used < 1:
        return {
            "ok": False,
            "invariants": [],
            "cert": f"polynomial stage skipped: degree 1 is over the {POLY_CAP}-unknown budget",
        }
    expts = mono_table(len(vars_), d_used)
    mi = [vars_.index(m) for m in moved]
    expts = expts[expts[:, mi].sum(axis=1) > 0]
    N = expts.shape[0]
    if not N:
        return {"ok": False, "invariants": [], "cert": "polynomial stage skipped: empty ansatz"}
    ns = _checked_nullspace(preps, vars_, expts, N)
    capped = f", lowered from {d_poly} to the {POLY_CAP}-unknown budget" if d_used < int(d_poly) else ""
    d_poly = d_used
    cert = (
        f"polynomial stage (degree <= {d_poly}{capped}, {N} monomials): exact modular nullspace over "
        f"{len(PRIMES)} primes, {ns['rows']} sampling rows" + ns["note"]
    )
    if ns["basis"] is None:
        return {"ok": False, "invariants": [], "cert": cert + "; reconstruction failed (inconclusive)"}
    if ns["basis"].shape[1] == 0:
        return {
            "ok": False,
            "invariants": [],
            "cert": f"no polynomial invariant of total degree <= {d_poly} beyond functions of "
            f"the unmoved coordinates ({cert})",
        }
    sel = independent_poly(ns["basis"], expts, vars_, moved, preps)
    inv = [poly_string(ns["basis"][:, j], expts, vars_) for j in sel]
    return {
        "ok": True,
        "invariants": inv,
        "coefs": ns["basis"][:, sel],
        "expts": expts,
        "vars": vars_,
        "cert": cert + f"; {len(sel)} functionally independent of {ns['basis'].shape[1]}",
    }


def _checked_nullspace(preps, vars_, expts, N):
    """The sampled nullspace with every basis vector checked exactly as an invariant; `note` states what was omitted."""
    ns = modular_nullspace(_rows_mono(preps, vars_, expts), N, vars_)
    ns["note"] = ""
    for attempt in range(2):
        B = ns.get("basis")
        if B is None or B.shape[1] == 0:
            return ns
        gens = [dict(pr["comps"]) for pr in preps]
        try:
            ok = verify_invariants(
                [poly_string(B[:, j], expts, vars_).replace("^", "**") for j in range(B.shape[1])], gens
            )
        except SYMPY_FAILS as exc:
            sympy_fail(exc)
            ns["basis"] = None
            ns["note"] += "; the exact check X(I) = 0 failed to run"
            return ns
        if all(ok):
            return ns
        if attempt == 0:
            ns = modular_nullspace(_rows_mono(preps, vars_, expts), N, vars_, min_rows=4 * N + 20)
            ns["note"] = "; resampled after a vector failed X(I) = 0"
            continue
        keep = [j for j, k in enumerate(ok) if k]
        ns["basis"] = B[:, keep]
        ns["note"] += f"; {len(ok) - len(keep)} vector(s) failing X(I) = 0 left out"
    return ns


RATIONAL_CAP = 700
# unknowns of the polynomial ansatz; past it the degree is lowered
POLY_CAP = 2000


def rational_invariants(preps, d_poly):
    """Rational invariants with a single-coordinate denominator (Laurent ansatz)."""
    from ..gfp import mono_table

    moved = sym_sort(list(dict.fromkeys(v for pr in preps for v in pr["support"])))
    vars_ = sym_sort(list(dict.fromkeys(moved + [v for pr in preps for v in pr["vars"]])))

    def skip(cert):
        return {"ok": False, "invariants": [], "cert": cert}

    if d_poly < 1:
        return skip("rational stage skipped (d_poly = 0)")
    pool = Pool()
    divisible = []
    for v in moved:
        xs = [pr["comps"][v] for pr in preps if v in pr["comps"]]
        if not xs:
            divisible.append(True)
            continue
        ok = True
        for t in (1, 2):
            pt = dict(zip(vars_, [int(x) for x in pool(np.arange(1, len(vars_) + 1) + 31 * t)]))
            pt[v] = 0
            val = eval_batch(xs, pt, PRIMES[0])
            if any(x is None for x in val) or not all(x == 0 for x in val):
                ok = False
                break
        divisible.append(ok)
    den_c = [m for m, d in zip(moved, divisible) if d]
    if not den_c:
        return skip(
            "rational stage skipped: no moved coordinate divides the generator component "
            "component (no usable denominator)"
        )
    moved_idx = [vars_.index(m) for m in moved]
    nv, d = len(vars_), int(d_poly)
    N = math.comb(nv + d, d) - math.comb(nv - len(moved) + d, d) + len(den_c) * math.comb(nv - 1 + d, d)
    if N > RATIONAL_CAP:
        return skip(f"rational stage skipped ({N} Laurent monomials over the {RATIONAL_CAP}-unknown budget)")
    T0 = mono_table(len(vars_), int(d_poly))
    keep0 = T0[:, moved_idx].sum(axis=1) > 0
    laur = []
    for v in den_c:
        i = vars_.index(v)
        Ti = T0[T0[:, i] == 0].copy()
        Ti[:, i] = -1
        laur.append(Ti)
    expts = np.vstack([T0[keep0]] + laur)
    N = expts.shape[0]
    if N > RATIONAL_CAP:
        return skip(f"rational stage skipped ({N} Laurent monomials over the {RATIONAL_CAP}-unknown budget)")
    ns = _checked_nullspace(preps, vars_, expts, N)
    cert = (
        f"rational stage (numerator degree <= {d_poly}, denominator one of {{{', '.join(den_c)}}}; "
        f"{N} Laurent monomials): exact modular nullspace over {len(PRIMES)} primes, "
        f"{ns['rows']} sampling rows" + ns["note"]
    )
    if ns["basis"] is None:
        return skip(cert + "; reconstruction failed (inconclusive)")
    if ns["basis"].shape[1] == 0:
        return skip(
            f"no rational invariant with a single-coordinate denominator and numerator degree <= {d_poly} ({cert})"
        )
    sel = independent_poly(ns["basis"], expts, vars_, moved, preps)
    inv = [poly_string(ns["basis"][:, j], expts, vars_) for j in sel]
    loc = red_locals(inv)
    out = []
    for s in inv:
        try:
            e = spy.cancel(spy.together(red_sympify(s.replace("^", "**"), loc)))
            out.append(str(e).replace("**", "^"))
        except SYMPY_FAILS as exc:
            sympy_fail(exc)
            out.append(s)
    return {
        "ok": True,
        "invariants": out,
        "cert": cert + f"; {len(sel)} functionally independent of {ns['basis'].shape[1]}",
    }
