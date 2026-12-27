"""Solutions of polynomial systems over GF(p) computed by msolve."""

import contextlib
import contextvars
import itertools
import math
import os

import sympy as spy
from sympy.polys import galoistools as _gft
from sympy.polys.domains import ZZ as _ZZ

from .. import session
from ..install import find_msolve
from .gfpoly import _dp_coeffs, _dp_subst_rat, _dp_value, _gf_roots, note_branch

_MSOLVE_THREADS = 1
# a block with at most this Bezout number is solved in the process: a lex basis is cheaper than starting msolve
_LEX_BEZOUT = 256
# the most term products of the substitution of one state in all balances
_SUB_PRODUCTS = 10**6
# the linear algebra of msolve within probabilistic() in this thread: the sparse probabilistic variant
_LINALG = contextvars.ContextVar("msolve_linalg", default=())


class MsolveMissingError(RuntimeError):
    """Raised when the msolve executable is not available."""


@contextlib.contextmanager
def msolve_threads(n):
    """Context manager that sets the number of threads per msolve call, for calls without concurrent ones."""
    global _MSOLVE_THREADS
    old, _MSOLVE_THREADS = _MSOLVE_THREADS, max(1, int(n))
    try:
        yield
    finally:
        _MSOLVE_THREADS = old


@contextlib.contextmanager
def probabilistic():
    """Context manager for the probabilistic linear algebra of msolve (-l 44), for searches with verified results."""
    # it may drop pivots, so roots can be missing: never for an answer that enters a claim
    token = _LINALG.set(("-l", "44"))
    try:
        yield
    finally:
        _LINALG.reset(token)


def _msolve_binary():
    """Path of the msolve executable."""
    path, _ = find_msolve()
    if path is None:
        raise MsolveMissingError(
            "this analysis needs msolve, which was not found; run symident.install_msolve(), or "
            "set SYMIDENT_MSOLVE to an msolve executable."
        )
    return path


def _const_reduce(dps, nv, p):
    """(plan, rest): pivots x_i = -b/a0 with constant a0 eliminated, plan as (i, b, 1/a0) in order, unless the
    substitution takes more than _SUB_PRODUCTS term products."""
    from ..detection import work

    dps = [dict(d) for d in dps if d]
    plan = []
    while True:
        pick = None
        for j, d in enumerate(dps):
            for i in range(nv):
                if not any(m[i] for m in d) or max(m[i] for m in d) != 1:
                    continue
                cs = _dp_coeffs(d, i)
                a = cs[1]
                if len(a) == 1 and not any(next(iter(a))):
                    exps = [m[i] for e in dps if e is not d for m in e if m[i]]
                    if work.substitution_products(exps, len(cs.get(0, {}))) > _SUB_PRODUCTS:
                        continue
                    pick = (j, i, cs.get(0, {}), pow(next(iter(a.values())) % p, p - 2, p))
                    break
            if pick:
                break
        if pick is None:
            return plan, dps
        j, i, b, inv = pick
        dps.pop(j)
        plan.append((i, b, inv))
        a1 = {tuple([0] * nv): 1}
        b1 = {m: c * inv % p for m, c in b.items()}  # x_i = -(b * inv)
        dps = [(_dp_subst_rat(d, i, a1, b1, nv, p) if any(m[i] for m in d) else d) for d in dps]
        dps = [d for d in dps if d]


def _ms_names(vars_idx):
    return {i: "x%d" % i for i in vars_idx}


def _ms_text(d, names, vars_idx, p):
    out = []
    for m, c in d.items():
        mono = "*".join(names[i] + ("^%d" % m[i] if m[i] > 1 else "") for i in vars_idx if m[i])
        out.append("%d*%s" % (c % p, mono) if mono else "%d" % (c % p))
    return "+".join(out) or "0"


def _unfactor(d, vars_idx):
    """`d` divided by the monomial gcd of the terms, which preserves the zeros with every variable nonzero."""
    g = {i: min(m[i] for m in d) for i in vars_idx}
    if not any(g.values()):
        return d
    return {tuple(e - g.get(i, 0) for i, e in enumerate(m)): c for m, c in d.items()}


def _run_msolve(vs, eqs, p, args):
    """(output text, None) of one msolve call on `eqs` in `vs`, or (None, the reason of the failure)."""
    import tempfile

    from ..detection import work

    with tempfile.TemporaryDirectory() as td:
        fi, fo = os.path.join(td, "in.ms"), os.path.join(td, "out.ms")
        with open(fi, "w") as fh:
            fh.write(", ".join(vs) + "\n" + str(p) + "\n" + ",\n".join(eqs) + "\n")
        r = work.run_msolve([_msolve_binary(), "-f", fi, "-o", fo, *args, *_LINALG.get(), "-t", str(_MSOLVE_THREADS)])
        txt = ""
        if os.path.exists(fo):
            with open(fo) as fh:
                txt = fh.read()
    if r.capped:
        return None, r.capped
    if r.returncode != 0 or "too large" in (r.stdout + r.stderr) or not txt.strip():
        return None, "msolve failed: %s" % (r.stdout + r.stderr).strip()[-200:]
    return txt, None


def _parsed(txt):
    """(dimension flag, parametrization) of the output of msolve -P 1, or None for another output."""
    import ast

    try:
        data = ast.literal_eval(txt.strip().rstrip(":"))
        if data[0] != 0:
            return data[0], None
        _, _, deg, vnames, lin, par = data[1]
        if deg <= 0:
            return -1, None
        if par[0] != 1 or len(par[1][2]) != len(vnames) - 1:
            return None
        return 0, (vnames, [int(c) for c in lin], par[1][0][1], par[1][1][1], [q[0][1] for q in par[1][2]])
    except (ValueError, SyntaxError, TypeError, IndexError, KeyError):
        return None


def _interior_count(txt, p):
    """The count of zeros with every variable nonzero over the closure of GF(p), from msolve -P 1, or None."""
    # the degree of the squarefree eliminating polynomial once the factors it shares with a numerator are removed
    import flint

    got = _parsed(txt)
    if got is None or got[0] not in (0, -1):
        return None
    if got[0] == -1:
        return 0
    vnames, lin, elim, den, nums = got[1]
    last = len(vnames) - 1
    if lin[last] % p == 0:
        return None

    def poly(c):
        return flint.nmod_poly([int(x) % p for x in c], p)

    E, den = poly(elim), poly(den)
    E = E // E.gcd(E.derivative())
    nums = [poly(q) for q in nums]
    # x_k = -q_k(t)/den(t) for k < last, the last variable from the linear form t = sum_k lin_k x_k
    lastq = flint.nmod_poly([0, 1], p) * den
    for k, q in enumerate(nums):
        lastq += (lin[k] % p) * q
    for q in [*nums, lastq]:
        while E.degree() > 0:
            g = E.gcd(q % E)
            if g.degree() <= 0:
                break
            E = E // g
    return max(E.degree(), 0)


def _interior_empty(polys, vars_idx, p, quick=True):
    """Whether `polys` have no zero with every variable nonzero over the closure of GF(p): True, False or None."""
    # the Groebner basis with an inverse per variable decides, or the count of interior zeros of the parametrization
    # without saturation; None past the caps of msolve, the short ones where `quick`
    from ..detection import work

    names = _ms_names(vars_idx)
    plain = [_ms_text(_unfactor(d, vars_idx), names, vars_idx, p) for d in polys if d]
    inv = {i: "y%d" % i for i in vars_idx}
    eqs = plain + ["%s*%s-1" % (names[i], inv[i]) for i in vars_idx]
    vs = [names[i] for i in vars_idx] + [inv[i] for i in vars_idx]
    if work.msolve_too_large(vs, eqs):
        return None

    def basis():
        txt, _ = _run_msolve(vs, eqs, p, ["-g", "2"])
        if txt is None or "[" not in txt:
            return None
        return txt[txt.index("[") + 1 : txt.rindex("]")].strip() == "1"

    def count():
        txt, _ = _run_msolve([names[i] for i in vars_idx], plain, p, ["-P", "1"])
        n = None if txt is None else _interior_count(txt, p)
        return None if n is None else n == 0

    # under the short caps the basis first, which ends fast on a contradiction; else the count first
    with work.quick_msolve() if quick else contextlib.nullcontext():
        for step in (basis, count) if quick else (count, basis):
            e = step()
            if e is not None:
                return e
    return None


def _param_points(txt, vars_idx, p, nonzero):
    """The points over GF(p) from msolve -P 1, with every variable nonzero if `nonzero` is set, or a fail-dict."""
    names = _ms_names(vars_idx)
    got = _parsed(txt)
    if got is None:
        return {"ok": False, "why": "msolve: unexpected output"}
    if got[0] == -1:
        return {"ok": False, "why": "no consistent interior point"}
    if got[0] != 0:
        return {"ok": False, "why": "positive-dimensional steady state"}
    vnames, lin, elim, den, params = got[1]
    lin = [c % p for c in lin]
    last = len(vnames) - 1
    if lin[last] == 0:
        return {"ok": False, "why": "msolve: unexpected linear form"}
    idx_of = {names[i]: i for i in vars_idx}

    def ev(coeffs, x):  # coefficients lowest degree first
        acc = 0
        for c in reversed(coeffs):
            acc = (acc * x + c) % p
        return acc

    out = []
    for t in _gf_roots(list(reversed([int(c) % p for c in elim])), p):
        dv = ev(den, t)
        if dv == 0:
            continue
        dinv = pow(dv, p - 2, p)
        vals = {}
        for k, q in enumerate(params):
            vals[vnames[k]] = (-ev(q, t)) * dinv % p
        # last variable from the linear form
        rest = (t - sum(lin[k] * vals[vnames[k]] for k in range(last))) % p
        vals[vnames[last]] = rest * pow(lin[last], p - 2, p) % p
        pt = {idx_of[nm]: v for nm, v in vals.items() if nm in idx_of}
        if nonzero and not all(pt.values()):
            continue
        out.append(pt)
    return out


def _msolve_points(polys, vars_idx, p, saturate_first=True):
    """Interior points of `polys` over GF(p) as a list of {index: value}, or a fail-dict."""
    # two forms: saturated by the product of the variables, and unsaturated on each polynomial divided by the
    # monomial gcd, points with a zero dropped; the other is taken where msolve
    # fails, the saturated one also where the unsaturated one is positive-dimensional
    from ..detection import work

    names = _ms_names(vars_idx)
    sat = [_ms_text(d, names, vars_idx, p) for d in polys] + ["w*" + "*".join(names[i] for i in vars_idx) + "-1"]
    vs = [names[i] for i in vars_idx] + ["w"]
    plain = [_ms_text(_unfactor(d, vars_idx), names, vars_idx, p) for d in polys]
    forms = [(vs, sat, False), (vs[:-1], plain, True)]
    if not saturate_first:
        forms.reverse()
    first = None
    for names_f, eqs, nonzero in forms:
        why = work.msolve_too_large(names_f, eqs)
        txt, why = (None, why) if why else _run_msolve(names_f, eqs, p, ["-P", "1"])
        if txt is None:
            first = first or {"ok": False, "why": why}
            continue
        pts = _param_points(txt, vars_idx, p, nonzero)
        if nonzero and isinstance(pts, dict) and "positive" in pts["why"]:
            first = first or pts
            continue
        return pts
    if "positive" not in first["why"]:
        session.note("limits", f"msolve: a resting state was not solved: {first['why']}")
    return first


def _lex_points(polys, vars_idx, p):
    """Interior points of `polys` over GF(p) from a lex Groebner basis, or None if _LEX_BEZOUT is exceeded or the
    number of points is infinite."""
    degs = sorted(max(sum(m[i] for i in vars_idx) for m in d) for d in polys if d)
    if len(degs) < len(vars_idx) or math.prod(degs[-len(vars_idx) :]) > _LEX_BEZOUT:
        return None
    xs = spy.symbols([f"x{i}" for i in vars_idx])
    gens = (spy.Symbol("w"), *xs)
    eqs = [
        spy.Poly.from_dict({(0, *(m[i] for i in vars_idx)): c % p for m, c in d.items()}, *gens).as_expr()
        for d in polys
        if d
    ]
    # the variable w saturates by the product of the coordinates, so the basis below w holds the interior points
    eqs.append(gens[0] * spy.Mul(*xs) - 1)
    basis = [g.as_dict() for g in spy.groebner(eqs, *gens, order="lex", modulus=p).polys]
    if any(not any(e) for g in basis if len(g) == 1 for e in g):
        return []
    pts = [()]
    for k in range(len(gens) - 1, 0, -1):
        tier = [g for g in basis if any(e[k] for e in g) and not any(e[j] for e in g for j in range(k))]
        if not tier:
            return None
        nxt = []
        for pt in pts:
            # the gcd of the basis elements of this variable at the point (Gianni, Kalkbrener)
            h = []
            for g in tier:
                co = [0] * (1 + max(e[k] for e in g))
                for e, c in g.items():
                    v = int(c) % p
                    for j, x in zip(range(k + 1, len(gens)), pt):
                        v = v * pow(x, e[j], p) % p
                    co[-1 - e[k]] = (co[-1 - e[k]] + v) % p
                h = _gft.gf_gcd(h, _gft.gf_strip(co), p, _ZZ)
            if not h:
                return None
            nxt.extend((r, *pt) for r in _gf_roots(h, p))
        pts = nxt
    return [dict(zip(vars_idx, pt)) for pt in pts]


def _component_points(polys, nv, p, saturate_first=True):
    """Interior points of `polys` over GF(p), computed per block of shared variables: an iterator or a fail-dict."""
    vs = [{i for m in d for i in range(nv) if m[i]} for d in polys]
    parent = list(range(len(polys)))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    owner = {}
    for j, v in enumerate(vs):
        for i in v:
            if i in owner:
                parent[find(j)] = find(owner[i])
            else:
                owner[i] = j
    blocks = {}
    for j in range(len(polys)):
        blocks.setdefault(find(j), []).append(j)
    lists = []
    for js in blocks.values():
        bv = sorted(set().union(*(vs[j] for j in js)))
        if not bv:
            return {"ok": False, "why": "no consistent interior point"}
        if len(bv) == 1:
            i = bv[0]
            roots = None
            for j in js:
                deg = max(m[i] for m in polys[j])
                co = [0] * (deg + 1)
                for m, c in polys[j].items():
                    co[deg - m[i]] = (co[deg - m[i]] + c) % p
                r = set(_gf_roots(co, p))
                roots = r if roots is None else roots & r
            pts = [{i: t} for t in sorted(roots)]
        else:
            pts = _lex_points([polys[j] for j in js], bv, p)
            if pts is None:
                pts = _msolve_points([polys[j] for j in js], bv, p, saturate_first)
            if isinstance(pts, dict):
                return pts
        if not pts:
            return {"ok": False, "why": "no consistent interior point"}
        lists.append(pts)

    def merged():
        for combo in itertools.product(*lists):
            out = {}
            for c in combo:
                out.update(c)
            yield out

    return merged()


def _solve_states_msolve(dps, solve_states, p, on_branch=None, accept=None):
    """Interior point of f = 0 over GF(p), verified in f; `on_branch` is called if there are several roots, `accept`
    selects one."""
    nv = len(solve_states)
    plan, rest = _const_reduce(dps, nv, p)
    # outputs: a state in a single remaining balance, linearly, is solved after msolve
    sinks = []
    while True:
        occ = {}
        for j, d in enumerate(rest):
            for i in {i for m in d for i in range(nv) if m[i]}:
                occ.setdefault(i, []).append(j)
        pick = next(
            (
                (i, js[0])
                for i, js in sorted(occ.items())
                if len(js) == 1 and max(m[i] for m in rest[js[0]]) == 1 and len(occ) > 1
            ),
            None,
        )
        if pick is None:
            break
        i, j = pick
        cs = _dp_coeffs(rest[j], i)
        sinks.append((i, cs[1], cs.get(0, {})))
        rest = rest[:j] + rest[j + 1 :]
    vars_left = sorted({i for d in rest for m in d for i in range(nv) if m[i]})
    if rest and not vars_left:
        return None, {"ok": False, "why": "no consistent interior point"}
    cands = _component_points(rest, nv, p) if rest else iter([{}])
    if isinstance(cands, dict):
        return None, cands
    first, taken, several = None, None, False
    for cand in itertools.islice(cands, 4096):
        vals = [0] * nv
        for i, v in cand.items():
            vals[i] = v
        ok = True
        for i, a, b in reversed(sinks):
            av = _dp_value(a, vals, p)
            if av == 0:
                ok = False
                break
            vals[i] = (-_dp_value(b, vals, p)) * pow(av, p - 2, p) % p
        if not ok:
            continue
        for i, b, inv in reversed(plan):
            vals[i] = (-_dp_value(b, vals, p)) * inv % p
        if all(vals) and all(_dp_value(d, vals, p) == 0 for d in dps):
            first, several = (list(vals), several) if first is None else (first, several or vals != first)
            if taken is None and (accept is None or accept(vals)):
                taken = list(vals)
            if taken is not None and several:
                break
    # a pinned branch without a root here leaves the point out, as a point without any root
    if first is None or (accept is not None and taken is None):
        return None, {"ok": False, "why": "no consistent interior point"}
    if several:
        (on_branch or note_branch)(solve_states)
    taken = first if taken is None else taken
    return {solve_states[i]: spy.Integer(taken[i]) for i in range(nv)}, None
