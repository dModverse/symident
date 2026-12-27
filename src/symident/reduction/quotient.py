"""Invariants on the quotient by the monomial invariants."""

import itertools
import math

import numpy as np
import sympy as spy

from .. import _core
from ..errors import ROUTE_FAILS, SYMPY_FAILS, swallow, sympy_fail
from ..gfp import mono_table, mulmod
from ..rexpr import sym_sort
from ..sym.factor import factor, factor_list
from ..sym.invariants import darboux_cofactors, verify_invariants
from .expr import eval_batch, gen_prep, module_reduce, red_locals, red_sympify
from .invariants import eta_rows, modular_nullspace, poly_string
from .scaling import int_kernel, mono_string, rank_modp
from .sections import unmoved_compress
from .sign import DOMAIN, positive_set, set_positive, work_up
from .solve import _q_names, solve_invariants

# choices of the coordinates that stay and of the constants set to one, unknowns of one ansatz, factors of a
# denominator, unknowns of the stage
BASE_CAP = 20000
SCALING_CHOICES = 200
ANSATZ_CAP = 300
DENOMINATOR_FACTORS = 3
WORK_CAP = 60000


def _base(exps, n_free, used):
    """(kept rows, other rows, exponents): invariant monomials that each contain one other coordinate, to the power one,
    and the kept coordinates to the integer powers of the column.

    `used` contains, per row, the rows on which the logarithmic derivative depends; the choice minimizes the number
    of monomials in the generators."""
    n = exps.shape[0]
    if n_free < 1 or math.comb(n, n_free) > BASE_CAP:
        return None
    best = None
    for keep in itertools.combinations(range(n), n_free):
        dep = [i for i in range(n) if i not in keep]
        M = exps[dep].astype(float)
        if abs(np.linalg.det(M)) < 0.5:
            continue
        E = np.rint(np.linalg.solve(M.T, exps[list(keep)].T.astype(float)).T).astype(np.int64)
        if not np.array_equal(E @ exps[dep], exps[list(keep)]):
            continue
        size = (len(set().union(*[used[i] for i in keep]) - set(keep)), int(np.abs(E).sum()))
        if best is None or size < best[0]:
            best = (size, list(keep), dep, E)
    return None if best is None else best[1:]


def _tight(exprs, syms):
    """(polynomials, {symbol: power}): `exprs` times one monomial, each symbol replaced by the largest power of it
    that they contain."""
    e = spy.cancel(spy.together(sum((x * spy.Dummy(f"t{i}") for i, x in enumerate(exprs)), spy.Integer(0))))
    num = spy.expand(spy.fraction(e)[0])
    tags = sorted(num.free_symbols - set(syms), key=lambda s: s.name)
    tags = [t for t in tags if isinstance(t, spy.Dummy)]
    P = spy.Poly(num, *tags, *syms)
    k = len(tags)
    lows = [min(m[k + j] for m in P.monoms()) for j in range(len(syms))]
    pows = [math.gcd(*[m[k + j] - lows[j] for m in P.monoms()]) for j in range(len(syms))]
    out = {t.name: spy.Integer(0) for t in tags}
    for m, c in P.terms():
        t = tags[m.index(1)]
        out[t.name] += c * spy.prod([s ** ((m[k + j] - lows[j]) // (pows[j] or 1)) for j, s in enumerate(syms)])
    common = spy.Integer(0)
    for v in out.values():
        common = spy.gcd(common, v)
    out = {t: spy.cancel(v / common) for t, v in out.items()}
    return [out.get(f"t{i}", spy.Integer(0)) for i in range(len(exprs))], dict(zip(syms, pows))


def _reduced(preps, exps, moved, n_free):
    """The generators on the kept coordinates with the monomials as constants, the inverse map, the monomials and the
    kept coordinates."""
    loc = red_locals([x for pr in preps for x in pr["comps"].values()] + moved)
    x = [red_sympify(v, loc) for v in moved]
    logs = [[spy.cancel(red_sympify(pr["comps"].get(v, "0"), loc) / s) for pr in preps] for v, s in zip(moved, x)]
    b = _base(exps, n_free, [{i for i, s in enumerate(x) if any(e.has(s) for e in es)} for es in logs])
    if b is None:
        return None
    keep, dep, E = b
    kept = [x[r] for r in keep]
    consts = [spy.Symbol(f"si_c{a + 1}") for a in range(len(dep))]
    rest = [spy.prod([v ** int(E[q, a]) for q, v in enumerate(kept)]) for a in range(len(dep))]
    sub = {x[i]: consts[a] / rest[a] for a, i in enumerate(dep)}
    # the powers are common to the generators, one symbol stands for each
    flat = []
    for g in range(len(preps)):
        flat += [logs[r][g].xreplace(sub) for r in keep]
    per = [_tight(flat[g * len(keep) : (g + 1) * len(keep)], kept + consts) for g in range(len(preps))]
    pows = {s: math.gcd(*[p[1][s] for p in per]) or 1 for s in kept + consts}
    gens = []
    for eqs, own in per:
        full = [e.xreplace({s: s ** (own[s] // pows[s]) for s in own}) for e in eqs]
        gens.append({v.name: str(spy.expand(pows[v] * v * e)) for v, e in zip(kept, full) if e != 0})
    values = {consts[a]: x[i] * rest[a] for a, i in enumerate(dep)}

    def back(e):
        powers = {s: (values.get(s, s)) ** pows[s] for s in kept + consts}
        return factor(spy.together(e.xreplace(powers)))

    monos = []
    for a, j in enumerate(dep):
        ex = np.zeros(len(moved), dtype=np.int64)
        ex[keep], ex[j] = E[:, a], 1
        monos.append(mono_string(ex, moved))
    return gens, back, monos, [moved[i] for i in keep]


def _unit_weights(ker, n_const):
    """[(constant, weights)]: for as many of the first `n_const` rows as possible integer combinations of the columns
    of `ker` that equal one on this row and zero on the other selected rows."""
    n, d = ker.shape
    for k in range(min(d, n_const), 0, -1):
        for S in itertools.islice(itertools.combinations(range(n_const), k), SCALING_CHOICES):
            order = list(S) + [i for i in range(n) if i not in S]
            M, piv = spy.Matrix(ker[order].T.tolist()).rref()
            if piv[:k] != tuple(range(k)) or not all(x.is_Integer for x in M[:k, :]):
                continue
            return [(c, [M[a, order.index(i)] for i in range(n)]) for a, c in enumerate(S)]
    return []


def _normalized(preps):
    """The generators with constants set to one by the scalings that map each generator to a multiple of itself, and
    the inverse map."""
    names = sym_sort(list(dict.fromkeys(v for p in preps for v in p["vars"])))
    moved = {v for p in preps for v in p["support"]}
    order = [v for v in names if v not in moved] + [v for v in names if v in moved]
    loc = red_locals(names)
    syms = [red_sympify(v, loc) for v in order]
    D = []
    for p in preps:
        terms = []
        for v, x in p["comps"].items():
            unit = np.array([int(w == v) for w in order])
            terms += [np.array(m) - unit for m in spy.Poly(red_sympify(x, loc), *syms).monoms()]
        D += [t - terms[0] for t in terms[1:]]
    ker = int_kernel(np.array(D)) if D else np.zeros((len(order), 0), dtype=np.int64)
    one, back_sub = {}, {}
    for c, w in _unit_weights(ker, sum(v not in moved for v in order)):
        one[syms[c]] = spy.Integer(1)
        for j, x in enumerate(w):
            if x != 0 and j != c:
                back_sub[syms[j]] = back_sub.get(syms[j], syms[j]) * syms[c] ** (-x)
    out = [
        gen_prep({"generator": {v: str(red_sympify(x, loc).xreplace(one)) for v, x in p["comps"].items()}})
        for p in preps
    ]
    return out, lambda e: e.xreplace(back_sub)


def _ansatz(preps, vars_, moved, target):
    """Invariants g/h with h a product of Darboux polynomials of the generators, at most `target` independent ones."""
    from .blocks import independent_set

    loc = red_locals([x for pr in preps for x in pr["comps"].values()] + vars_)
    cands = [red_sympify(v, loc) for v in moved]
    for pr in preps:
        for x in pr["comps"].values():
            cands += [f for f, _ in factor_list(red_sympify(x, loc))[1]]
    dc = darboux_cofactors([str(c) for c in cands], [dict(pr["comps"]) for pr in preps])
    Ps = [red_sympify(s, loc) for s in dc["Ps"]]
    lams = [[red_sympify(s, loc) for s in lr] for lr in dc["lams"]]
    degs = [int(spy.total_degree(P)) for P in Ps]
    hs = [c for k in range(DENOMINATOR_FACTORS + 1) for c in itertools.combinations_with_replacement(range(len(Ps)), k)]
    hs.sort(key=lambda c: (sum(degs[i] for i in c), len(c)))
    nv, K = len(vars_), len(preps)
    found, work, top = [], 0, 1
    while math.comb(nv + top + 1, nv) <= ANSATZ_CAP:
        top += 1
    for deg in range(1, top + 1):
        expts = mono_table(nv, deg)
        n = expts.shape[0]
        for h in hs:
            if sum(degs[i] for i in h) > deg:
                continue
            work += n
            if work > WORK_CAP:
                return found, f"capped at {WORK_CAP} unknowns"
            cof = [str(spy.expand(sum((lams[i][g] for i in h), spy.Integer(0)))) for g in range(K)]

            def rows_at(pt, p, expts=expts, cof=cof):
                eta = eta_rows(preps, vars_, pt, p)
                lam = eval_batch(cof, pt, p)
                if eta is None or any(v is None for v in lam):
                    return None
                mv = np.asarray(_core.sym_mono_residues(expts, [int(pt[v]) % p for v in vars_], p), dtype=np.int64)
                inner = (expts @ eta.T) % p
                return np.stack([mulmod(mv, (inner[:, g] - int(lam[g])) % p, p) for g in range(K)])

            B = modular_nullspace(rows_at, n, vars_)["basis"]
            if B is None or B.shape[1] < 2:
                continue
            H = spy.prod([Ps[i] for i in h])
            new = []
            for j in range(B.shape[1]):
                e = spy.cancel(red_sympify(poly_string(B[:, j], expts, vars_).replace("^", "**"), loc) / H)
                if {s.name for s in e.free_symbols} & set(moved):
                    new.append(str(e))
            new = [c for c, ok in zip(new, verify_invariants(new, [dict(pr["comps"]) for pr in preps])) if ok]
            found = independent_set(found + sorted(new, key=len), vars_, target, moved)
            if len(found) >= target:
                return found, "complete"
    return found, f"numerator degree <= {top}"


def quotient_invariants(preps, mono, target):
    """A full set of invariants from the monomials `mono`: the missing ones are determined with the monomials as
    constants, and each monomial is linear in one coordinate."""

    def fail(cert):
        return {"ok": False, "invariants": [], "cert": cert}

    if not mono.get("ok"):
        return fail("quotient stage skipped (no monomial invariant)")
    moved, exps = mono["vars"], np.asarray(mono["exps"], dtype=np.int64)
    r = exps.shape[1]
    if rank_modp(exps) < r or r >= target:
        return fail("quotient stage skipped (the monomials are no independent part of the invariants)")
    try:
        red = _reduced(preps, exps, moved, len(moved) - r)
        if red is None:
            return fail("quotient stage skipped (the monomials do not solve for the other coordinates in integers)")
        gens, back, monos, kept = red
        small = [p for p in (gen_prep({"generator": g}) for g in gens) if p["ok"] and p["support"]]
        if len(small) < len(gens):
            return fail("quotient stage skipped (a generator is no polynomial there)")
        small = module_reduce(small, [str(i) for i in range(len(small))])["preps"]
        small, scaled = _normalized(small)
        uc = unmoved_compress(small)
        small = small if uc is None else uc["preps"]
        names = sym_sort(list(dict.fromkeys(v for p in small for v in p["support"])))
        vars_ = sym_sort(list(dict.fromkeys(names + [v for p in small for v in p["vars"]])))
        got, note = _ansatz(small, vars_, names, target - r)
        if got and uc is not None:
            got = uc["back"](got)
        inv = [str(back(scaled(red_sympify(s.replace("^", "**"), red_locals([s]))))).replace("**", "^") for s in got]
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return fail("quotient stage failed")
    except ROUTE_FAILS as exc:
        swallow(exc, "monomial quotient")
        return fail("quotient stage failed")
    cert = f"quotient stage ({r} monomials constant, {len(names)} coordinates left; {note}): {len(inv)} invariant(s)"
    return {"ok": bool(inv), "invariants": monos + inv, "kept": kept, "cert": cert}


def _section_values(rest, kept, sub, syms):
    """Other forms of a single invariant: the value of one kept coordinate where another one is two and the rest are
    one, on the level set of the point."""
    if len(rest) != 1 or len(kept) < 2:
        return []
    J, out, c = spy.cancel(rest[0].xreplace(sub)), [], spy.Dummy("c")
    for v, g in itertools.permutations(kept, 2):
        at = {syms[w]: spy.Integer(1) for w in kept if w not in (v, g)}
        num = spy.fraction(spy.cancel(J.xreplace({**at, syms[g]: spy.Integer(2), syms[v]: c}) - J))[0]
        if spy.degree(num, c) != 1:
            continue
        P = spy.Poly(num, c)
        out.append(str(factor(spy.cancel(-P.coeff_monomial(1) / P.coeff_monomial(c)))).replace("**", "^"))
    return out


def quotient_section(b, pins, coords, inv_start, gens):
    """A section of a block of the quotient stage, solved on the kept coordinates, as solve_invariants() returns it.

    Each monomial invariant yields one coordinate as the quotient of a new parameter and a monomial of the kept
    coordinates, positive where these are positive. None where the invariants have another form or no section is
    found."""
    moved, pos = list(b["support"]), positive_set()
    if not gens or DOMAIN.get("bounds") or set(pins) & set(moved) or (pos is not None and set(moved) - set(pos)):
        return None
    try:
        loc = red_locals(list(b["invariants"]) + moved + [x for g in gens for x in g.values()])
        invs = [spy.cancel(spy.together(red_sympify(x.replace("^", "**"), loc))) for x in b["invariants"]]
        syms = {v: red_sympify(v, loc) for v in moved}
        mono = [e for e in invs if e.is_Symbol or (not e.is_Add and all(f.is_Symbol for f in e.as_powers_dict()))]
        rest = [e for e in invs if e not in mono]
        own = {}
        for e in mono:
            hit = [
                v
                for v, s in syms.items()
                if v not in b["kept"] and e.as_powers_dict().get(s) == 1 and not any(m.has(s) for m in mono if m != e)
            ]
            if not hit:
                return None
            own[hit[0]] = e
        names = dict(zip(own, _q_names(len(own), coords, inv_start)))
        qs = {v: spy.Symbol(q) for v, q in names.items()}
        value = {v: qs[v] * syms[v] / e for v, e in own.items()}
        sub = {syms[v]: e for v, e in value.items()}
        kept = [v for v in moved if v not in own]
        small = [
            {v: str(spy.cancel(red_sympify(g[v], loc).xreplace(sub))) for v in kept if g.get(v, "0") != "0"}
            for g in gens
        ]
        block = {
            "labels": b["labels"],
            "stage": b["stage"],
            "support": kept,
            "invariants": [str(spy.cancel(e.xreplace(sub))).replace("**", "^") for e in rest],
            "preps": [gen_prep({"generator": g}) for g in small],
        }
        known = list(coords) + list(names.values())
        old = set_positive(None if pos is None else list(pos) + list(names.values()))
        try:
            sol = {"solved": False}
            for J in [None] + _section_values(rest, kept, sub, syms):
                if J is not None:
                    block["invariants"] = [J]
                new = solve_invariants(block, pins, known, inv_start + len(own), gens=small)
                if new.get("solved") and (J is None or new.get("coverage") == "total"):
                    sol = new
                if sol.get("coverage") == "total" or work_up():
                    break
        finally:
            set_positive(old)
        if not sol.get("solved"):
            return None
        at = {syms[v]: red_sympify(str(sol["pins"][v]).replace("^", "**"), red_locals([sol["pins"][v]])) for v in kept}
        back = {q: own[v] for v, q in qs.items()}
        given = {q: red_sympify(e.replace("^", "**"), red_locals([e])) for q, e in sol["meaning"].items()}
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return None

    def text(e):
        return str(e).replace("**", "^")

    solved = {v: factor(spy.cancel(e.xreplace(at))) for v, e in value.items()}
    meaning = {
        **{names[v]: text(e) for v, e in own.items()},
        **{q: text(factor(spy.cancel(e.xreplace(back)))) for q, e in given.items()},
    }
    if not all(verify_invariants([e.replace("^", "**") for e in meaning.values()], gens)):
        raise RuntimeError("internal error: a new parameter of a block of the quotient stage is no invariant")
    return dict(
        sol,
        pins={v: text(solved[v]) if v in solved else sol["pins"][v] for v in moved},
        meaning=meaning,
        inv_names=list(names.values()) + sol["inv_names"],
        solved_domain={**dict.fromkeys(names.values(), "positive"), **(sol.get("solved_domain") or {})},
    )
