"""Gap series, exact scalings, field analyses per regime and the proof that the Lie order suffices."""

import hashlib
import json
import re
import threading

import numpy as np
import sympy as spy

from .. import _core, session, state
from ..errors import ROUTE_FAILS, SYMPY_FAILS, LimitError, RouteError, swallow, sympy_fail
from ..gfp import PRIMES, invmod, mulmod, random_point, uniform_point, verify_prime
from ..par import process_map, thread_map
from ..rexpr import get_symbols, sym_sort
from ..sym.exact import (
    bounded_cancel,
    certify,
    diagonal_lift,
    event_identities,
    first_integrals,
    initial_identities,
    initial_lift,
    line_event_identities,
    line_identities,
    linear_lift,
    modulo_integrals,
    regime_identities,
    solve_square,
    vanishes,
)
from ..sym.fields import (
    extend_fields,
    lift_start,
    static_fields_symbolic,
    verify_distribution,
)
from ..sym.invset import initial_scaling_lift
from ..sym.modp import eval_rational_mod_batch
from ..sym.parse import model_sympify
from ..sym.scaling import scaling_symmetries_multi, verify_scalings
from ..sym.supportlift import support_lift
from .bound import lie_row_degree


def series_embed(S, N, col_map, nz_out, p, scale=None):
    """Series rows with column c scaled by scale[c] and moved to column col_map[c] (0-based)."""
    S = np.asarray(S, dtype=np.int64)
    out = np.zeros((S.shape[0], nz_out * N), dtype=np.int64)
    for c, cm in enumerate(col_map):
        v = S[:, c * N : (c + 1) * N]
        if scale is not None:
            v = mulmod(v, scale[c], p)
        out[:, cm * N : (cm + 1) * N] = v
    return out


def ser_mul(a, b, p):
    """Product of the truncated power series `a` and `b` mod `p`."""
    N = len(a)
    out = [0] * N
    for k in range(N):
        acc = 0
        for j in range(k + 1):
            acc = (acc + int(a[j]) * int(b[k - j])) % p
        out[k] = acc
    return out


def ser_inv(b, p):
    """Inverse of the truncated power series `b` mod `p`; `b[0]` must be nonzero."""
    N = len(b)
    out = [0] * N
    out[0] = invmod(b[0], p)
    for k in range(1, N):
        acc = 0
        for j in range(1, k + 1):
            acc = (acc + int(b[j]) * out[k - j]) % p
        out[k] = (p - out[0] * acc % p) % p
    return out


def series_const(M, N):
    """Series rows of the constant matrix `M`, `N` coefficients per column, zero beyond order 0."""
    M = np.asarray(M, dtype=np.int64)
    out = np.zeros((M.shape[0], M.shape[1] * N), dtype=np.int64)
    if M.shape[0]:
        out[:, np.arange(M.shape[1]) * N] = M
    return out


def series_stack(res, sblocks, nz, N, p, cores=1):
    """Series rank of the stacked series blocks attached to a reduced kernel result."""
    S = np.vstack(sblocks).astype(np.int64, copy=False)
    sr = _core.sym_series_rank(S, int(nz), int(N), p, [], at_one_below=int(res["rank"]), cores=int(cores))
    res = dict(res)
    res["rank_s"] = sr["rank"]
    res["S"] = sr["S"]
    res["N"] = N
    res["at_one"] = sr.get("R") is not None
    if res["at_one"]:
        res["R"] = sr["R"]
        res["pivots"] = np.atleast_1d(sr["pivots"]).astype(np.int64)
        res["rank"] = len(res["pivots"])
    return res


def rank_of(r):
    """The series rank of a kernel result, else the plain rank."""
    return r["rank"] if r.get("rank_s") is None else r["rank_s"]


def rank_score(r):
    """Rank plus series rank of a kernel result, the saturation score."""
    return r["rank"] + rank_of(r)


def lie_reach_max(tapes):
    """The largest first Lie order at which a coordinate enters some tape; 0 if the tapes do not contain this
    information."""
    R = [np.atleast_1d(np.asarray(t.get("lie_reach"), dtype=np.int64)) for t in tapes if t.get("lie_reach") is not None]
    R = [r for r in R if r.size]
    if not R or len({r.size for r in R}) != 1:
        return 0
    M = np.vstack(R).astype(float)
    M[M < 0] = np.nan
    if np.all(np.isnan(M)):
        return 0
    with np.errstate(all="ignore"):
        first = np.nanmin(np.where(np.isnan(M), np.inf, M), axis=0)
    first = first[np.isfinite(first)]
    return int(first.max()) if first.size else 0


def _uniq(items):
    seen, out = set(), []
    for x in items:
        k = json.dumps(x, sort_keys=True, default=str)
        if k not in seen:
            seen.add(k)
            out.append(x)
    return out


def _lines(x):
    if x is None:
        return []
    if isinstance(x, str):
        return [x]
    return [str(v) for v in x]


def _evs(x):
    if x is None:
        return []
    if isinstance(x, dict):
        return [x]
    return list(x)


def scaling_tapes(multi):
    """One tape per group of conditions with the same monomials (multi['scaling_groups'] of a shared tape): the
    scaling rows and checks of a group are those of any member."""
    if multi.get("scaling_tapes"):
        return list(multi["scaling_tapes"])
    groups = multi.get("scaling_groups")
    tapes = multi["tapes"]
    return [tapes[g[0]] for g in groups] if groups else list(tapes)


# the entries of a tape the exact check of a scaling reads
_VER_KEYS = ["model_lines", "obs_lines", "ver_ic", "ver_ev", "ver_t0", "ver_time", "ver_rest"]


def _ver_tapes(multi):
    """The distinct tapes of `multi` reduced to the entries used by the exact check of a scaling."""
    return _uniq([{k: t[k] for k in _VER_KEYS if k in t} for t in scaling_tapes(multi)])


def _scalings_of(multi, ver_tapes, fixed):
    """scaling_symmetries_multi over `ver_tapes` with values, events and rest lines; None on failure."""
    jets = set(multi.get("nuisance_jet_states") or [])
    inputs = [u for u in multi.get("forcings") or [] if u not in jets]

    def ev_lines(t, add):
        out = []
        for e in _evs(t.get("ver_ev")) + _evs(t.get("ver_t0")):
            if (e["method"] != "multiply") == add:
                out.append(f"{e['var']} = {e['value']}" if add else f"_ = {e['value']}")
        return out

    # a recast E = base^e scales with weight e times that of the base, L = log(base) is translated
    recast = _recasts(multi)
    try:
        return scaling_symmetries_multi(
            per_cond_model=[_lines(t.get("model_lines")) for t in ver_tapes],
            per_cond_obs=[_lines(t.get("obs_lines")) for t in ver_tapes],
            inputs=inputs or None,
            fixed=list(fixed) if fixed else None,
            recast=recast or None,
            powers=True,
            extra_model=[_lines(t.get("ver_ic")) + ev_lines(t, True) + _lines(t.get("ver_rest")) for t in ver_tapes],
            extra_obs=[ev_lines(t, False) + ([f"_ = {t['ver_time']}"] if t.get("ver_time") else []) for t in ver_tapes],
        )
    except ROUTE_FAILS as exc:
        swallow(exc, "exact scalings")
        return None


def _recasts(multi):
    """The recasts E = base^e, L = log(base) of `multi` that a scaling moves."""
    return [r for r in multi.get("power_recast") or [] if not r.get("inverted")]


def _recast_names(multi):
    """(names of E, names of L) of the recasts a scaling moves."""
    recast = _recasts(multi)
    return {str(r["E"]) for r in recast}, {str(r["L"]) for r in recast}


def exact_scaling_set(multi, fixed, symbolic=False):
    """Weight vectors of the scalings of the whole model, exactly checked; with `symbolic`, also those whose weights are
    rational in coordinates fixed by the scaling."""
    ver_tapes = _ver_tapes(multi)
    full = _scalings_of(multi, ver_tapes, fixed)
    if full is None:
        return []
    ws = [d["vector"] for d in full.get("non_identifiable", [])]
    exps, shifts = _recast_names(multi)
    if not symbolic:
        ws = [w for w in ws if all(k in exps or re.match(r"^-?[0-9]+$", str(v)) for k, v in w.items())]
    if not ws:
        return []
    try:
        ok = [bool(x) for x in verify_scalings(ws, ver_tapes, shifts=shifts)]
    except ROUTE_FAILS as exc:
        swallow(exc, "scaling verification")
        ok = [False] * len(ws)
    if state.env("LIEDIAG"):
        print(f"[liediag] exact scalings: {len(ws)} candidate(s), verified {ok}")
    return [w for w, k in zip(ws, ok) if k]


def condition_scaling(multi, fixed, weights, memo, chains):
    """Whether the coordinate `weights` extend to an exactly checked scaling of every chain of tapes in `chains`."""
    # the state weights are solved per chain over the rational functions in the fixed coordinates; `memo` keeps
    # the scalings per chain across calls
    exps, shifts = _recast_names(multi)
    # the atoms of a recast move with the coordinates they are made of
    znames = set(multi["znames"])
    aux = exps | shifts | set(multi.get("exp_atoms") or []) | set(multi.get("recast_atom_names") or [])
    for ch in chains:
        tapes = _uniq([{k: multi["tapes"][i][k] for k in _VER_KEYS if k in multi["tapes"][i]} for i in ch])
        key = json.dumps(tapes, sort_keys=True, default=str)
        if key not in memo:
            memo[key] = _scalings_of(multi, tapes, fixed)
        full = memo[key]
        if full is None:
            return False
        gens = [{k: model_sympify(str(v)) for k, v in d["vector"].items()} for d in full["non_identifiable"]]
        states = {l.split("=", 1)[0].strip() for t in tapes for l in _lines(t.get("model_lines"))}
        # every coordinate of the chain other than a state has the given weight, a state where it is given
        held = [z for z in full["coordinates"] if z in znames - aux and (z not in states or z in weights)]
        target = spy.Matrix([model_sympify(str(weights.get(z, 0))) for z in held])
        if not gens:
            if any(x != 0 for x in target):
                return False
            continue
        A = spy.Matrix([[g.get(z, spy.Integer(0)) for g in gens] for z in held])
        alpha = spy.symbols(f"_a0:{len(gens)}")
        sol = spy.linsolve((A, target), alpha)
        if not sol:
            return False
        part = [spy.sympify(x).subs({a: 0 for a in alpha}) for x in next(iter(sol))]
        w = {}
        for a, g in zip(part, gens):
            for k, x in g.items():
                w[k] = w.get(k, spy.Integer(0)) + a * x
        w = {k: str(spy.cancel(x)) for k, x in w.items() if spy.cancel(x) != 0}
        try:
            if not all(verify_scalings([w], tapes, shifts=shifts)):
                return False
        except ROUTE_FAILS as exc:
            swallow(exc, "scaling verification")
            return False
    return True


def regime_keys(tapes):
    """Key per tape from the model and observation lines of the tape; equal keys share one regime."""
    return ["\n".join(_lines(t.get("model_lines")) + ["\x1f"] + _lines(t.get("obs_lines"))) for t in tapes]


def regime_work(tapes, moved):
    """The estimated work of one detection per regime: per distinct regime, the number of states plus the `moved`
    coordinates times the tape length (the measure of reconst_control(exact_work_cap))."""
    keys = regime_keys(tapes)
    first = {k: i for i, k in reversed(list(enumerate(keys)))}
    return int(
        sum(
            (len(_lines(tapes[i].get("model_lines"))) + moved) * max(1, len(tapes[i].get("op") or []))
            for i in first.values()
        )
    )


def _as_eqn(lines):
    out = {}
    for l in lines:
        lhs, rhs = l.split("=", 1)
        out[lhs.strip()] = rhs.strip()
    return out


def field_setup(multi, chains, cores, fixed=None, fields=None):
    """Generators of each regime with a closed form, the reason why the other directions of the regime are open, and the
    joins of every chain."""
    from .core import symmetry_detection

    tapes = multi["tapes"]
    key_of = regime_keys(tapes)
    rkeys = list(dict.fromkeys(key_of))
    regime_of = [rkeys.index(k) + 1 for k in key_of]
    regimes = []
    for k in rkeys:
        t = tapes[key_of.index(k)]
        regimes.append({"f": _lines(t.get("model_lines")), "g": _lines(t.get("obs_lines"))})
    par = fields is None and len(regimes) >= max(2, cores // 2) and cores > 1
    cores_r = 1 if par else cores

    def one(rg):
        fe = _as_eqn(rg["f"])
        ge = _as_eqn(rg["g"])
        syms = set(get_symbols(list(fe.values()) + list(ge.values())))
        fx = [s for s in (fixed or []) if s in syms and s not in fe]
        try:
            with state.options(inner=True, order_hint=None):
                r = symmetry_detection(
                    fe,
                    ge,
                    reconstruct=True,
                    verify=False,
                    cores=cores_r,
                    fixed=fx if fx else None,
                    control=session.current().control,
                )
        except ROUTE_FAILS as e:
            swallow(e, "regime detection")
            if state.env("LIEDIAG"):
                print(f"[liediag] regime analysis failed: {e!r}")
            return [], []
        gens = [dict(d["generator"]) for d in r["symmetries"] if d.get("generator") is not None]
        why = [str(d["reason"]) for d in r["symmetries"] if d.get("generator") is None and d.get("reason")]
        why += [str(w) for d in r["info"].get("attempts") or [] for _, w in d["attempts"]]
        return gens, list(dict.fromkeys(why))

    # the regime detections depend on the regimes and the fixed coordinates only: a rerun of the analysis takes
    # them from the session
    ses = session.current()
    memo = ses.__dict__.setdefault("regime_gens", {})
    key = json.dumps([regimes, sorted(fixed or []), repr(sorted((ses.control or {}).items()))], sort_keys=True)
    if fields is not None:
        found = [(fields, []) for _ in regimes]
    elif key in memo:
        found = memo[key]
    else:
        found = memo[key] = (
            process_map(one, regimes, min(cores, len(regimes)), on_error=lambda x: ([], []))
            if par
            else [one(rg) for rg in regimes]
        )
    gens = [[dict(g) for g in gs] for gs, _ in found] if fields is None else [fields for _ in regimes]
    joins = []
    for ci, ch in enumerate(chains, start=1):
        for j in range(1, len(ch)):
            a = regime_of[ch[j - 1]]
            b = regime_of[ch[j]]
            ev = tapes[ch[j]].get("ver_ev")
            if a != b or _evs(ev):
                joins.append({"from": a - 1, "to": b - 1, "ev": _evs(ev), "chain": ci})
    states = list(dict.fromkeys(l.split("=", 1)[0].strip() for rg in regimes for l in rg["f"]))
    return {
        "regimes": regimes,
        "gens": gens,
        "open": [why for _, why in found],
        "regime_of": regime_of,
        "joins": joins,
        "states": states,
        "tapes": tapes,
    }


def own_fields(dirs):
    """Closed forms of the directions as fields; a scaling with weight w moves z by w*z."""
    if not dirs:
        return None
    out = []
    for d in dirs:
        if not d.get("closed_form") or not d.get("vector"):
            return None
        v = {k: str(x) for k, x in d["vector"].items()}
        if d.get("type") == "scaling":
            v = {k: f"({x})*{k}" for k, x in v.items()}
        out.append(v)
    return out


_CSUFFIX = re.compile(r"\|c[0-9]+$")


def field_check(setup, V, znames, leaf_names, point, chains, joint):
    """Certificate that V lies in the kernel of every order, with 'bound' the probability that an incorrect V passes."""
    P = PRIMES[0]
    leaf_val = {nm: int(point[i]) % P for i, nm in enumerate(leaf_names)}
    V = np.asarray(V, dtype=np.int64).reshape(len(znames), -1)
    lifts = []
    lift_of = [None] * len(chains)
    for ci, ch in enumerate(chains):
        t1 = setup["tapes"][ch[0]]
        t0 = [] if joint is None else _evs(t1.get("ver_t0"))
        if joint is None:
            base = dict(leaf_val)
            state_col = None
        else:
            if ch[0] not in joint["conds"]:
                continue
            mi = joint["conds"].index(ch[0])
            sol = joint["solve"](point, P, joint["conds"][mi])
            if sol is None:
                raise RouteError("no resting state at the evaluation point")
            xs = sol["sol"]["val_by"]
            if sol.get("cont"):
                raise RouteError("the resting states are a curve sample, not a point")
            base = dict(leaf_val)
            base.update({k: int(v) % P for k, v in xs.items()})
            state_col = {f"{k}|c{mi + 1}" for k in xs}
        vecs = []
        for k in range(V.shape[1]):
            v = V[:, k] % P
            d = {}
            for j in np.nonzero(v)[0]:
                nm = znames[j]
                if state_col is not None and nm in state_col:
                    st = _CSUFFIX.sub("", nm)
                    d[st] = int(v[j]) * int(base[st]) % P
                elif not _CSUFFIX.search(nm):
                    d[nm] = int(v[j])
            lf = lift_start(_lines(t1.get("ver_ic")), t0, base, d, P, joint=joint is not None)
            if lf is None:
                raise RouteError("the lift has a pole")
            vecs.append(lf["vector"])
        lf0 = lift_start(_lines(t1.get("ver_ic")), t0, base, {}, P, joint=joint is not None)
        times = [t["ver_time"] for t in (setup["tapes"][i] for i in ch) if t.get("ver_time")]
        lift_of[ci] = len(lifts)
        lifts.append({"regime": setup["regime_of"][ch[0]] - 1, "point": lf0["point"], "vectors": vecs, "times": times})
    joins = []
    for e in setup["joins"]:
        e = dict(e)
        li = lift_of[e["chain"] - 1]
        e["lift"] = li
        del e["chain"]
        joins.append(e)
    out = verify_distribution(setup["regimes"], setup["gens"], joins, lifts, P, q=verify_prime())
    if out.get("ok") and joint is not None:
        out["bound"] = {"applies": False, "why": "the error bound does not cover a start at rest (equilibrate)"}
    return out


def field_proof(multi, N, znames, leaf_names, point, chains, joint, cores, fixed=None):
    """The field certificate of the kernel vectors `N` from a fresh field setup."""
    setup = field_setup(multi, chains, cores, fixed=fixed)
    return field_check(setup, N, znames, leaf_names, point, chains, joint)


_IDENT = re.compile(r"[A-Za-z._][A-Za-z0-9._]*")


def extended_fields(setup, chains):
    """Fields of the first chain's regime, extended to the initial-value and event-value parameters of the chain."""
    reg1 = setup["regime_of"][chains[0][0]]
    t1 = setup["tapes"][chains[0][0]]
    groups = [_evs(t1.get("ver_t0"))] + [_evs(setup["tapes"][i].get("ver_ev")) for i in chains[0][1:]]
    groups = [g for g in groups if g]
    return extend_fields(setup["gens"][reg1 - 1], _lines(t1.get("ver_ic")), groups, setup["states"])


def field_directions(setup, N, n_res, scal_rows, znames, leaf_names, point, chains, joint, partial=False):
    """Closed forms of the residual kernel from the first regime's fields; raises a RouteError if they do not cover
    it."""
    P = PRIMES[0]
    stset = set(setup["states"])
    p_cols = [i for i, z in enumerate(znames) if not _CSUFFIX.search(z) and z not in stset]
    p_names = [znames[i] for i in p_cols]
    li = {nm: i for i, nm in enumerate(leaf_names)}
    vals = [int(point[li[n]]) % P for n in p_names]
    ext = extended_fields(setup, chains)
    cand = []
    for g in ext:
        th = {k: g[k] for k in g if k in p_names}
        if not th:
            continue
        syms = {m for v in th.values() for m in _IDENT.findall(str(v))}
        if syms & stset:
            continue
        # a field that reads a symbol off the coordinates, such as a fixed one, has no value at the point
        if not set(get_symbols([str(v) for v in th.values()])) <= set(p_names):
            continue
        try:
            ev = eval_rational_mod_batch([str(v) for v in th.values()], p_names, [vals], P)
            ev = [int(x) for x in np.asarray(ev).ravel()]
        except SYMPY_FAILS as exc:
            sympy_fail(exc)
            ev = None
        if ev is None or any(x < 0 for x in ev):
            continue
        x = np.zeros(len(p_names), dtype=np.int64)
        for k, e in zip(th.keys(), ev):
            x[p_names.index(k)] = e
        cand.append({"expr": th, "val": x, "field": g})
    if not cand:
        raise RouteError(f"no regime field in the parameters among {len(ext)}")
    N = np.asarray(N, dtype=np.int64)
    Np = N[p_cols, :] % P
    scal_rows = np.asarray(scal_rows, dtype=np.int64).reshape(-1, len(znames))
    Sp = scal_rows[:, p_cols] % P if scal_rows.shape[0] else np.zeros((0, len(p_cols)), dtype=np.int64)

    def matrix_rank(M):
        if M.shape[0] == 0:
            return 0
        return int(_core.sym_rref_mod(M.astype(np.float64), P)["rank"])

    basis = Sp
    chosen = []
    r_np = matrix_rank(Np.T)
    for c0 in cand:
        in_ker = matrix_rank(np.vstack([Np.T, c0["val"]])) == r_np
        if not in_ker or matrix_rank(np.vstack([basis, c0["val"]])) == matrix_rank(basis):
            continue
        basis = np.vstack([basis, c0["val"]])
        chosen.append(c0)
        if len(chosen) == n_res:
            break
    if state.env("LIEDIAG"):
        print(
            f"[liediag] global symmetries: {len(ext)} field(s), {len(cand)} candidate(s), "
            f"{len(chosen)} chosen of {n_res}"
        )
    if not chosen or (len(chosen) < n_res and not partial):
        raise RouteError(f"the regime fields give {len(chosen)} of {n_res} directions")
    Vw = np.zeros((N.shape[0], len(chosen)), dtype=np.int64)
    for j, c0 in enumerate(chosen):
        cc = _core.sym_solve_mod(Np, c0["val"], P)
        if cc is None:
            raise RouteError("a direction is not in the kernel")
        acc = np.zeros(N.shape[0], dtype=np.int64)
        for k, ck in enumerate(np.atleast_1d(cc)):
            acc = (acc + mulmod(N[:, k], int(ck), P)) % P
        Vw[:, j] = acc
    # a coordinate named like a state (the held resting value of a total) has no component in the parameter form
    held = [i for i, z in enumerate(znames) if not _CSUFFIX.search(z) and z in stset]
    if held and np.any(Vw[held, :] % P):
        keep = [j for j in range(len(chosen)) if not np.any(Vw[held, j] % P)]
        if not keep:
            raise RouteError("a field moves the resting value of a state that is a coordinate")
        chosen, Vw = [chosen[j] for j in keep], Vw[:, keep]
        if len(chosen) < n_res and not partial:
            raise RouteError(f"the regime fields give {len(chosen)} of {n_res} directions")
    chk = field_check(setup, Vw, znames, leaf_names, point, chains, joint)
    if not chk.get("ok"):
        raise RouteError(f"the fields are not proven: {chk.get('why')}")
    out = []
    for c0 in chosen:
        ex = exact_direction(setup, c0["field"], chains, joint is not None)
        out.append(
            {
                "support": sym_sort(list(c0["expr"])),
                "vector": c0["expr"],
                "type": "general",
                "closed_form": True,
                "route": "global symmetry",
                "certified": True,
                "exact": ex["ok"] is True,
                "state_components": ex.get("states"),
                "lift_form": dict(c0["expr"]),
            }
        )
    if len(chosen) < n_res:
        return {"partial": True, "dirs": out, "vectors": Vw}
    return out


# suffix of an initial value that is a coordinate named like the state
INIT = "__0"


def initial_names(setup, chains):
    """The states whose name is a coordinate in an initial value of the first chain."""
    t1 = setup["tapes"][chains[0][0]]
    states = set(setup["states"])
    try:
        used = {str(y) for l in _lines(t1.get("ver_ic")) for y in model_sympify(l.split("=", 1)[1]).free_symbols}
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return []
    return [x for x in setup["states"] if x in used and x in states]


def _rename_init(expr, init):
    if not init:
        return expr
    e = model_sympify(expr)
    return str(e.xreplace({spy.Symbol(x): spy.Symbol(x + INIT) for x in init}))


_NAMES = re.compile(r"[A-Za-z_][A-Za-z0-9_.]*")


def _chain_zeros(eqs, regime_of, chains, events, rest_zeros):
    """Per regime the states at zero along every chain through it."""
    memo, out = {}, {}
    for ch, z0 in zip(chains, rest_zeros):
        z = set(z0 or ()) - {str(e["var"]) for i in ch for e in events[i]}
        rs = sorted({regime_of[i] - 1 for i in ch})
        while z:
            sub = {spy.Symbol(x): spy.Integer(0) for x in z}
            key = frozenset(z)
            drop = set()
            for x in z:
                for r in rs:
                    if x not in eqs[r]:
                        continue
                    k = (key, str(eqs[r][x]))
                    if k not in memo:
                        memo[k] = vanishes(eqs[r][x].xreplace(sub)) is not True
                    if memo[k]:
                        drop.add(x)
                        break
            if not drop:
                break
            z -= drop
        for r in rs:
            out[r] = set(z) if r not in out else out[r] & z
    return out


def restricted_setup(setup, chains, joint, rest_zeros=None):
    """The setup on the states that reach an observable of their chain, with the states that remain at zero set to 0.

    `rest_zeros` contains per chain the states at zero at rest; those that remain at zero along the chain are set to 0
    as well."""
    regimes, tapes = setup["regimes"], setup["tapes"]
    states = list(setup["states"])
    stset = set(states)
    eqs = [{l.split("=", 1)[0].strip(): model_sympify(l.split("=", 1)[1]) for l in rg["f"]} for rg in regimes]
    events = [_evs(t.get("ver_t0")) + _evs(t.get("ver_ev")) for t in tapes]
    targets = {str(e["var"]) for ch in chains for i in ch for e in events[i]}
    zero = set()
    if not joint:
        zero = set(states) - targets
        for i in dict.fromkeys(ch[0] for ch in chains):
            zero &= {
                l.split("=", 1)[0].strip()
                for l in _lines(tapes[i].get("ver_ic"))
                if l.split("=", 1)[1].strip() in ("0", "0.0")
            }
        visited = sorted({setup["regime_of"][i] - 1 for ch in chains for i in ch})
        while True:
            sub = {spy.Symbol(x): spy.Integer(0) for x in zero}
            # the regimes of many conditions repeat an equation: each distinct one is checked once
            drop = {
                x
                for x in zero
                if any(vanishes(e.xreplace(sub)) is not True for e in {eqs[r][x] for r in visited if x in eqs[r]})
            }
            if not drop:
                break
            zero -= drop
    # the states at zero per regime: the common ones, and those every chain through the regime keeps at zero
    zr = [set(zero) for _ in regimes]
    if joint and rest_zeros:
        for r, z in _chain_zeros(eqs, setup["regime_of"], chains, events, rest_zeros).items():
            zr[r] |= z
    subs = [{spy.Symbol(x): spy.Integer(0) for x in z} for z in zr]

    def syms(e, r):
        names = {str(y) for y in e.free_symbols}
        if names & zr[r]:
            names = {str(y) for y in e.xreplace(subs[r]).free_symbols}
        return names & stset

    # the states each equation, observable and event value holds, once per regime and tape
    dep = [{x: syms(f, r) for x, f in eq.items()} for r, eq in enumerate(eqs)]
    obs_dep = [
        set().union(*[syms(model_sympify(l.split("=", 1)[1] if "=" in l else l), r) for l in rg["g"]])
        for r, rg in enumerate(regimes)
    ]
    ev_dep = [
        set().union(*[syms(model_sympify(str(e["value"])), setup["regime_of"][i] - 1) for e in evs])
        for i, evs in enumerate(events)
    ]
    # regimes that differ in values only have the same dependencies, and the same closure from the same start
    kinds = {}
    kind = [kinds.setdefault(tuple(sorted((x, frozenset(d)) for x, d in dr.items())), len(kinds)) for dr in dep]
    keep_of, closure = {}, {}
    for ch in chains:
        rs = sorted({setup["regime_of"][i] - 1 for i in ch})
        seen = set().union(*[obs_dep[r] for r in rs]) | set().union(*[ev_dep[i] for i in ch])
        both = set.intersection(*[zr[r] for r in rs])
        seen -= both
        key = (tuple(sorted({kind[r] for r in rs})), frozenset(seen), frozenset(both))
        if key not in closure:
            while True:
                more = set().union(*[dep[r][x] for r in rs for x in seen if x in dep[r]]) - both - seen
                if not more:
                    break
                seen |= more
            closure[key] = seen
        seen = closure[key]
        for i in ch:
            keep_of[i] = keep_of.get(i, set()) | seen
    keep_r = {}
    for i, k in keep_of.items():
        r = setup["regime_of"][i] - 1
        keep_r[r] = keep_r.get(r, set()) | k
    for r in keep_r:
        keep_r[r] -= zr[r]
    if not any(zr) and all(keep_r.get(r, stset) >= {x for x in eqs[r]} for r in keep_r):
        return setup

    zeroed = {}

    def cut(lines, keep, r):
        out = []
        for l in _lines(lines):
            lhs, rhs = (u.strip() for u in l.split("=", 1))
            if lhs in keep or lhs not in stset:
                if (rhs, r) not in zeroed:
                    # a value that holds no state at zero stays as written
                    zeroed[rhs, r] = (
                        str(model_sympify(rhs).xreplace(subs[r])) if set(_NAMES.findall(rhs)) & zr[r] else rhs
                    )
                out.append(f"{lhs} = {zeroed[rhs, r]}")
        return out

    new_regimes = [
        {
            "f": cut(rg["f"], keep_r.get(r, stset - zr[r]), r),
            "g": [
                f"{l.split('=', 1)[0].strip()} = {model_sympify(l.split('=', 1)[1]).xreplace(subs[r])}" for l in rg["g"]
            ],
        }
        for r, rg in enumerate(regimes)
    ]
    new_tapes = []
    for i, t in enumerate(tapes):
        keep = keep_of.get(i, stset)
        t = dict(
            t,
            ver_ic=cut(t.get("ver_ic"), keep, setup["regime_of"][i] - 1),
            ver_t0=[e for e in _evs(t.get("ver_t0")) if str(e["var"]) in keep],
            ver_ev=[e for e in _evs(t.get("ver_ev")) if str(e["var"]) in keep],
        )
        new_tapes.append(t)
    union = set().union(*keep_r.values()) if keep_r else set()
    joins = [dict(e, ev=[v for v in e["ev"] if str(v["var"]) in union]) for e in setup["joins"]]
    return dict(setup, regimes=new_regimes, tapes=new_tapes, joins=joins, states=[x for x in states if x in union])


def _integrals(setup, chains, r, ics):
    """first_integrals() of regime `r` if each chain through it is a single segment from the same start; None
    otherwise."""
    through = [ch for ch in chains if any(setup["regime_of"][i] - 1 == r for i in ch)]
    ic0 = _lines(setup["tapes"][through[0][0]].get("ver_ic")) if through else None
    if not through or any(len(ch) != 1 or _lines(setup["tapes"][ch[0]].get("ver_ic")) != ic0 for ch in through):
        return None
    sub, totals = first_integrals(setup["regimes"][r]["f"], ics, setup["states"])
    return (sub, totals) if totals else None


def _frozen(field):
    return tuple(sorted(dict(field).items()))


def _recast_lift(lift, recast):
    """`lift` with the components on E = b^n and L = log(b) of each recast determined by the component on b."""
    if not lift or not recast:
        return lift
    out = dict(lift)
    for r in recast:
        b, E, L, n = (str(r[k]) for k in ("base", "E", "L", "exp"))
        if b not in out or E in out:
            continue
        xb, vn = model_sympify(out[b]), model_sympify(out.get(n, "0"))
        Es, Ls, bs = spy.Symbol(E), spy.Symbol(L), spy.Symbol(b)
        out[E] = str(spy.cancel(spy.Symbol(n) * Es * xb / bs + Es * Ls * vn))
        out.setdefault(L, str(spy.cancel(xb / bs)))
    return out


def _atom_lift(field, ics, back):
    """`field` with the component W Y(log W) on each atom W of `ics` for which Y(log W) is rational."""
    if not back:
        return field
    out = dict(field)
    Y = {spy.Symbol(str(k)): model_sympify(str(v)) for k, v in out.items()}
    sub = {spy.Symbol(k): model_sympify(v) for k, v in back.items()}
    for W in sorted({w for line in ics for w in re.findall(r"[A-Za-z_][A-Za-z0-9_]*", line)} & set(back)):
        if W in out:
            continue
        p = model_sympify(back[W])
        for _ in range(len(sub)):
            p = p.xreplace(sub)
        logp = spy.expand_log(spy.log(p), force=True)
        d = sum((c * spy.diff(logp, z) for z, c in Y.items() if z in logp.free_symbols), spy.Integer(0))
        d = spy.cancel(d)
        if d != 0 and not d.has(spy.log, spy.exp):
            out[W] = str(spy.cancel(spy.Symbol(W) * d))
    return out


def exact_direction(setup, field, chains, joint, init=(), known=()):
    """Whether `field` is proven over Q to be a symmetry of every regime, join, initial value and start event.

    `known` are the regime fields of previously proven directions ("fields" of the result), which the bracket of `field`
    with a regime may contain."""
    regimes, states = setup["regimes"], setup["states"]
    used = sorted({setup["regime_of"][i] - 1 for ch in chains for i in ch})
    extra = {k: v for k, v in dict(field).items() if k.endswith(INIT)}
    theta = {k: v for k, v in dict(field).items() if k not in set(states)}
    # a jet of an unknown input has no identity: the jet component prolongs the input component; the last
    # jet has no derivative in the chain
    jets, tops = setup.get("jets") or (), set(setup.get("jet_tops") or ())

    def names(v):
        return set(re.findall(r"[A-Za-z_][A-Za-z0-9_]*", str(v)))

    if tops and any(tops & names(v) for v in dict(field).values()):
        return {"ok": None, "why": "a component holds the last jet of an unknown input"}
    # a parameter component is constant in time, which no identity checks once it holds an input; the
    # lines below allow it, since they show only that the field annihilates every Lie derivative
    param_input = bool(jets) and any(
        set(jets) & names(v) for k, v in theta.items() if k in set(setup.get("params") or ())
    )
    # a field whose lines the flow keeps is a symmetry as well, unless a switch moves the joins
    lines_ok = not joint and all(e["ev"] for e in setup["joins"])
    if param_input and not lines_ok:
        return {"ok": None, "why": "a parameter component holds an unknown input"}
    by_line = set()

    def holds(r, f, on_set=True):
        if not param_input and certify(regime_identities(regimes[r], f, jets))["ok"] is True:
            return True
        # on the set the linear first integrals fix from the start, which the flow keeps
        if (
            on_set
            and not param_input
            and mods.get(r)
            and certify(modulo_integrals(regime_identities(regimes[r], f, jets), f, *mods[r]))["ok"] is True
        ):
            return True
        ids = line_identities(regimes[r], f, [k[r] for k in known if r in k], jets) if lines_ok else None
        if ids is not None and certify(ids)["ok"] is True:
            by_line.add(r)
            return True
        return False

    of, found, mods = {}, {}, {}
    starts = {setup["regime_of"][ch[0]] - 1 for ch in chains}
    # the regimes where chains start first: their lifts are tried in the regimes after events
    for r in sorted(used, key=lambda r: (r not in starts, r)):
        own = [ch for ch in chains if setup["regime_of"][ch[0]] - 1 == r]
        ics = None
        if own and not joint:
            ics = [
                f"{x.strip()} = {_rename_init(e.strip(), init)}"
                for x, e in (line.split("=", 1) for line in _lines(setup["tapes"][own[0][0]].get("ver_ic")))
            ]
            mods[r] = _integrals(setup, chains, r, ics)
            # the lift of a regime with the same initial values first: the regimes of many conditions share it
            if tuple(ics) in found and holds(r, found[tuple(ics)]):
                of[r] = found[tuple(ics)]
                continue
        if ics is None and found:
            # past an event the states hold the lift of the start
            lift = next((x for x in dict.fromkeys(map(_frozen, found.values())) if holds(r, dict(x))), None)
            if lift is not None:
                of[r] = dict(lift)
                continue
        # a field that moves initial values the regime does not read needs state components as well
        if holds(r, field) and (ics is None or certify(initial_identities(ics, field))["ok"] is True):
            of[r] = field
            continue
        # initial values set by other parameters: the state components from their identities
        if ics is not None:
            lifts = (
                lambda: initial_lift(field, ics, states, regimes[r]["f"]),
                lambda: linear_lift(field, regimes[r], ics, states),
                lambda: None if jets else support_lift(field, regimes[r], ics, states, mods.get(r)),
                lambda: diagonal_lift(field, regimes[r], states),
                lambda: initial_scaling_lift(field, ics, states, translate=True),
            )
            made = []

            def candidates():
                for make in lifts:
                    made.append(_recast_lift(make(), setup.get("recast")))
                    yield made[-1]

            # a lift that holds everywhere before one that holds on the set of the first integrals only
            lift = next((x for x in candidates() if x is not None and holds(r, x, False)), None)
            if lift is None and mods.get(r):
                lift = next((x for x in made if x is not None and holds(r, x)), None)
            if lift is not None:
                of[r] = found[tuple(ics)] = lift
                continue
        # in another regime the direction may need other state components
        alt = None if jets else combined_field(extended_fields(setup, own) if own else setup["gens"][r], theta, states)
        res = certify(regime_identities(regimes[r], alt if alt is not None else field, jets))
        if res["ok"] is not True:
            return res
        of[r] = dict(alt, **extra)
    ids = []
    for e in setup["joins"]:
        if e["from"] in of and e["to"] in of:
            if e["from"] in by_line or e["to"] in by_line:
                part = line_event_identities(
                    e["ev"], of[e["from"]], of[e["to"]], states, [k[e["to"]] for k in known if e["to"] in k], jets
                )
                if part is None:
                    at = e["ev"][0].get("time")
                    return {"ok": None, "why": f"no factor maps the field through the event at {at}"}
                ids += part
            else:
                ids += event_identities(e["ev"], of[e["from"]], of[e["to"]], states)
    seen_ics = set()
    for ch in chains:
        t1, r0 = setup["tapes"][ch[0]], setup["regime_of"][ch[0]] - 1
        if not joint:
            # start events are composed into the initial values; a value off the field, of a state no component
            # reads, holds the identity 0 = 0, and chains with the same values give the same identities
            moved = {str(k) for k, v in dict(of[r0]).items() if str(v) != "0"}
            read = set().union(*[names(v) for v in dict(of[r0]).values()]) if of[r0] else set()
            ics = []
            for line in _lines(t1.get("ver_ic")):
                x, e = (u.strip() for u in line.split("=", 1))
                e = _rename_init(e, init)
                if x in moved or x in read or names(e) & moved:
                    ics.append(f"{x} = {e}")
            key = (r0, tuple(ics))
            if key not in seen_ics:
                seen_ics.add(key)
                ids += initial_identities(ics, _atom_lift(of[r0], ics, setup.get("exp_back")))
            continue
        t0 = _evs(t1.get("ver_t0"))
        if t0:
            ids += event_identities(t0, of[r0], of[r0], states)
    res = certify(ids)
    if res["ok"] is True and used:
        res["fields"] = of
        f0 = of[used[0]]
        res["states"] = {k: str(v) for k, v in f0.items() if k in set(states) and str(v) != "0"}
    return res


# regime fields beyond which no combination is solved for
_COMBINE_CAP = 24


def _in_span_at_a_point(A, b):
    """False when b is outside the column span of A at a random rational point."""
    import random

    rng = random.Random(len(A))
    syms = sorted(A.free_symbols | b.free_symbols, key=str)
    pt = {x: spy.Rational(rng.randint(2, 997), rng.randint(2, 997)) for x in syms}
    try:
        An, bn = A.xreplace(pt), b.xreplace(pt)
        if not all(x.is_Rational for x in list(An) + list(bn)):
            return True
        return An.rank() == An.row_join(bn).rank()
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return True


# operation count of a system beyond which no symbolic solve is tried
_SOLVE_OPS = 20000


def _square_solve(A, b):
    """A solution of A c = b, free entries zero, over the pivots at a random point; None if none exists or if the system
    is above the cap."""
    import random

    if sum(spy.count_ops(x) for x in list(A) + list(b)) > _SOLVE_OPS:
        session.note("limits", "combined lift: the system is past the size of a symbolic solve")
        return None
    rng = random.Random(len(A))
    syms = sorted(A.free_symbols | b.free_symbols, key=str)
    pt = {x: spy.Rational(rng.randint(2, 997), rng.randint(2, 997)) for x in syms}
    An = A.xreplace(pt)
    if not all(x.is_Rational for x in An):
        return None
    cols = list(An.rref()[1])
    rows = list(An[:, cols].T.rref()[1])
    if not cols:
        return [spy.Integer(0)] * A.shape[1]
    As, bs = A.extract(rows, cols), b.extract(rows, [0])
    try:
        sol = solve_square(As, bs)
    except LimitError as exc:
        session.note("limits", f"combined lift: {exc}")
        return None
    c = [spy.Integer(0)] * A.shape[1]
    for col, x in zip(cols, sol):
        c[col] = x
    return c


def combined_field(gens, vec, states):
    """Combination of the regime fields `gens` whose parameter part is `vec`, with state components, or None."""
    sts = set(states)
    vp = {k: v for k, v in dict(vec).items() if k not in sts and not k.endswith(INIT)}
    use = [g for g in gens if any(k not in sts for k in g)]
    if len(use) > _COMBINE_CAP:
        session.note("limits", f"combined lift: {len(use)} regime fields, over the {_COMBINE_CAP} solved for")
    if not vp or not use or len(use) > _COMBINE_CAP:
        return None
    try:
        keys = sorted(set(vp) | {k for g in use for k in g if k not in sts})
        A = spy.Matrix([[model_sympify(g[k]) if k in g else spy.Integer(0) for g in use] for k in keys])
        b = spy.Matrix([model_sympify(vp[k]) if k in vp else spy.Integer(0) for k in keys])
        if not _in_span_at_a_point(A, b):
            return None
        c = _square_solve(A, b)
        if c is None:
            return None
        if any(x.free_symbols & {spy.Symbol(s) for s in sts} for x in c):
            return None
        if any(vanishes(e) is not True for e in (A * spy.Matrix(c) - b)):
            return None
        names = sorted({k for g in use for k in g} | set(vp))
        out = {}
        for k in names:
            e = bounded_cancel(sum((ci * model_sympify(g[k]) for ci, g in zip(c, use) if k in g), spy.Integer(0)))
            if e is None:
                return None
            if e != 0:
                out[k] = str(e)
        out.update({k: str(v) for k, v in dict(vec).items() if k.endswith(INIT)})
        return out
    except (ValueError, *SYMPY_FAILS):
        return None


def static_fields(multi, models, conds, chains, p_names, leaf_names, point, forcings=None, zeros=None):
    """Fields of the static subsystems of the resting conditions with values at point."""
    tp = multi["tapes"]
    cl = []
    for i, ci in enumerate(conds):
        idx = chains[i]
        cl.append(
            {
                "rest": _lines(models[ci]),
                "zero": [str(z) for z in zeros[i]] if zeros is not None and len(zeros) > i and zeros[i] else [],
                "segs": [
                    {
                        "f": _lines(tp[t].get("model_lines")),
                        "g": _lines(tp[t].get("obs_lines")),
                        "ev": _evs(tp[t].get("ver_ev")),
                    }
                    for t in idx
                ],
                "t0": _evs(tp[idx[0]].get("ver_t0")),
            }
        )
    try:
        sf = static_fields_symbolic(cl, list(p_names), list(forcings) if forcings else None)
    except ROUTE_FAILS as exc:
        swallow(exc, "static fields")
        sf = None
    if state.env("STATICDIAG"):
        print(f"[staticdiag] {sf}")
    if sf is None or not sf.get("fields"):
        return None
    P = PRIMES[0]
    li = {nm: i for i, nm in enumerate(leaf_names)}
    vals = [int(point[li[n]]) % P for n in p_names]
    out = []
    for f in sf["fields"]:
        try:
            ev = eval_rational_mod_batch([str(v) for v in f.values()], list(p_names), [vals], P)
            ev = [int(x) for x in np.asarray(ev).ravel()]
        except SYMPY_FAILS as exc:
            sympy_fail(exc)
            ev = None
        if ev is None or any(x < 0 for x in ev):
            continue
        x = np.zeros(len(p_names), dtype=np.int64)
        for k, e in zip(f.keys(), ev):
            x[list(p_names).index(k)] = e
        lx = np.array([0 if x[i] == 0 else int(x[i]) * invmod(vals[i], P) % P for i in range(len(x))], dtype=np.int64)
        out.append(
            {
                "support": sym_sort(list(f)),
                "vector": dict(f),
                "val": x,
                "lval": lx,
                "type": "general",
                "closed_form": True,
                "route": "static subsystem",
                "certified": True,
            }
        )
    return out or None


def _flat_at(r):
    r = np.asarray(r)
    d = np.nonzero(np.diff(r) == 0)[0]
    return None if not len(d) else int(d[0])


def _rate_order(r, top):
    """The order at which the ranks `r` reach `top` when extrapolated at the rate of the last orders, 0 without a rate.
    The ranks at an order do not depend on the order computed, so the extrapolation affects the cost only."""
    n = len(r) - 1
    back = max(1, min(8, n // 4))
    rate = (int(r[n]) - int(r[n - back])) / back if n >= back else 0
    return int(n + (int(top) - int(r[n])) / rate) + 2 if rate > 0 else 0


def _segment_key(sg):
    """The entries of the tape of a segment that determine the ranks of the segment from a given start."""
    return tuple(
        tuple(np.atleast_1d(np.asarray(sg[k])).tolist()) if sg.get(k) is not None else None
        for k in (
            "op",
            "a",
            "b",
            "cnum",
            "cden",
            "state_slots",
            "f_out",
            "g_out",
            "tm_op",
            "tm_a",
            "tm_b",
            "tm_cnum",
            "tm_cden",
            "tm_out",
            "leaf_slot",
            "leaf_src",
            "leaf_num",
            "leaf_den",
        )
    )


def _jet_key(key):
    """The name under which the kernel caches the jets of the ranks `key`."""
    return hashlib.sha256(repr(key).encode()).hexdigest()


def _reach_at(r, rho):
    i = np.nonzero(np.asarray(r) >= rho)[0]
    return None if not len(i) else int(i[0])


def event_space(V, evi, evm, fixed, n_states, p):
    """A basis of the directions of the affine space V after the events are applied in order."""
    V = np.asarray(V, dtype=np.int64).reshape(-1, n_states).copy()
    fixed = np.atleast_1d(np.asarray(fixed, dtype=bool))
    # a replace by a value over the leaves resets the target state, a value that reads a state or a multiply frees it
    for s, m, fx in zip(np.atleast_1d(evi), np.atleast_1d(evm), fixed):
        if m == 0 and fx:
            V[:, int(s)] = 0
        elif m == 2 or not fx:
            V = np.vstack([V, np.eye(n_states, dtype=np.int64)[[int(s)]]])
    if not V.shape[0]:
        return V
    rr = _core.sym_rref_mod(V.astype(np.float64), p)
    return np.asarray(rr["R"], dtype=np.int64).reshape(int(rr["rank"]), n_states)


def _sz_term(deg, n_cols, K, draws=None, rest=1):
    """Schwartz-Zippel numerator of a block: per segment the closure stop and a maximal minor per order up to K, each
    composed with the start of degree d0, times the Bezout number of a resting variety, plus the parameters off the
    component; each term times the number of points drawn for the random point of the term, `draws` per segment stop and
    generic point, `rest` for the resting point. None if the degrees are unknown."""
    if deg is None:
        return None
    if not isinstance(deg, dict):
        deg = {"mds": deg}
    mds = deg["mds"]
    if mds is None or any(md is None for md in mds):
        return None
    d0s = list(deg.get("d0s") or [1] * len(mds))
    stops = list((draws or {}).get("stop") or [1] * len(mds))
    if len(stops) != len(mds):
        stops = [max(stops)] * len(mds)
    gen = int((draws or {}).get("generic") or 1)
    out = 0
    for md, d0, ns in zip(mds, d0s, stops):
        n_obs = max(1, len(md[2]))
        out += int(d0) * (
            int(ns) * md[0] + gen * sum(min((k + 1) * n_obs, n_cols) * lie_row_degree(md, k + 1) for k in range(K + 1))
        )
    return int(rest) * (int(deg.get("bezout", 1)) * out + int(deg.get("extra", 0)))


def lie_certificate(
    segs,
    seeds,
    n_leaves,
    n_states,
    z_slots,
    p,
    cap,
    map_fn=None,
    threads=1,
    start=None,
    degs=None,
    terms=None,
    at_rest=False,
    start_seeds=None,
    start_p=None,
    rest_draws=1,
    draws=None,
    drop_states=(),
    cores=None,
):
    """Certified Lie order per block, None if the start does not attain the generic rank; `terms` receives the error
    bounds and `draws` per block the maximum number of points drawn for one random point, `rest_draws` those of the
    resting point.

    The generic rank is that of a set that contains the start for every value of the coordinates, so a start that
    attains it proves the order for generic values as well. The set consists of the starts shifted by the smallest
    subspace of states preserved by the field, at random values of the coordinates. At rest that subspace is zero and
    the set is the resting variety; `seeds` are random points of it and `start_seeds` the starts (modulo `start_p`).
    Otherwise the start is at `seeds`.

    The ranks exclude the columns of `drop_states`, the jets of known inputs. The field of these jets does not depend on
    the states and coordinates, so the rows on the other columns form a separate filtration, which becomes stationary
    within as many orders as it has columns; the jets are free in the set."""
    none = np.zeros((0, 0), dtype=np.int64)
    drop = np.array(sorted(int(i) for i in drop_states), dtype=np.int64)
    n_cols = len(z_slots) + n_states - len(drop) + 1
    # the generic ranks rise strictly up to their plateau, so a wrong plateau shows by order n_cols + 1
    K = int(min(n_cols + 1, cap))
    th = np.array([] if at_rest else [int(s) for s in np.atleast_1d(z_slots) if int(s) < n_leaves], dtype=np.int64)
    nt = len(th)

    from .observability.context import read_columns

    # blocks with the same segment and start share the start ranks; the threads of a block grow as the blocks
    # still running drop below the cores
    shared, seg_keys, lock, active = {}, {}, threading.Lock(), [0]

    def width():
        return max(1, int(cores or 1) // max(1, active[0]))

    def one(b):
        with lock:
            active[0] += 1
        try:
            return one_block(b)
        finally:
            with lock:
                active[0] -= 1

    def one_block(b):
        seed = np.asarray(seeds[b], dtype=np.int64) % p
        sb = segs[b]
        n_seg = len(sb)
        # the ranks over the coordinates the block reads: the other columns of the rows are zero
        cols = read_columns(sb, n_leaves, z_slots)
        z_b = np.asarray(z_slots, dtype=np.int64) if cols is None else np.asarray(z_slots, dtype=np.int64)[cols]
        base = _core.sym_segment_ranks(sb, n_leaves, n_states, z_b, seed, p, 0, none)
        if not base.get("ok"):
            return None
        Q = np.asarray(base["start"], dtype=np.int64).reshape(n_seg, n_states)
        draw = {"n": 0}

        def rnd(n):
            draw["n"] += 1
            sd = 7919 * (b + 1) + draw["n"]
            return random_point(n, sd) if degs is None else uniform_point(n, p, sd)

        def rand_in(q, V):
            y = np.array(q, dtype=np.int64)
            if V.shape[0] == 0:
                return y
            r = rnd(V.shape[0])
            for i in range(V.shape[0]):
                y = (y + mulmod(V[i], r[i], p)) % p
            return y

        def values():
            """Leaves at random values of the coordinates, the segment starts at these values and the number of points
            drawn; None if every point drawn is a pole."""
            if not nt:
                return seed, Q, 1
            for k in range(8):
                lv = seed.copy()
                lv[th] = np.asarray(rnd(nt), dtype=np.int64) % p
                s0 = _core.sym_segment_ranks(sb, n_leaves, n_states, z_b, lv, p, 0, none)
                if s0.get("ok"):
                    return lv, np.asarray(s0["start"], dtype=np.int64).reshape(n_seg, n_states), k + 1
            return None, None, 8

        Vs, stops = [], []
        V = np.eye(n_states, dtype=np.int64)[drop]
        for j in range(n_seg):
            sg = sb[j]
            if j > 0 and sg.get("ev_var_idx") is not None and len(np.atleast_1d(sg["ev_var_idx"])):
                evi = np.atleast_1d(sg["ev_var_idx"]).astype(np.int64)
                V = event_space(
                    V,
                    evi,
                    np.atleast_1d(sg["ev_method"]).astype(np.int64),
                    sg.get("ev_leaf_only", np.ones(len(evi), dtype=bool)),
                    n_states,
                    p,
                )
            while True:
                lv, Qt, n_drawn = values()
                if lv is None:
                    return None
                y = rand_in(Qt[j], V)
                Y = Qt[: j + 1].copy()
                Y[j] = y
                fz = _core.sym_segment_ranks(sb[: j + 1], n_leaves, n_states, z_b, lv, p, 0, Y)
                if not fz.get("ok"):
                    return None
                field = np.asarray(fz["field"], dtype=np.int64).reshape(j + 1, n_states)[j]
                rr = _core.sym_rref_mod(np.vstack([V, field]).astype(np.float64), p)
                if int(rr["rank"]) == V.shape[0]:
                    break
                V = np.asarray(rr["R"], dtype=np.int64).reshape(int(rr["rank"]), n_states)
            Vs.append(V.copy())
            # the point that ends U is the accepted one of the draws of U
            stops.append(n_drawn)
        # a uniform point of the set: random coordinates, and per segment a random shift of the start
        lv_g, Qg, n_gen = values()
        if lv_g is None:
            return None
        st_g = np.vstack([rand_in(Qg[j], Vs[j]) for j in range(n_seg)])
        Nt = 16 if start is None or start[b] is None else int(min(16, max(2, start[b])))
        Nt = int(min(Nt, cap))
        if start_seeds is not None and start_seeds[b] is None:
            return None
        s_seed = np.asarray(seeds[b] if start_seeds is None else start_seeds[b], dtype=np.int64)
        s_p = p if start_p is None else int(start_p)

        def step(t):
            return 16 if t < 16 else int(min(cap, 2 * t))

        # each segment is ranked alone from the start of the segment (from_states), the generic ranks at the
        # starts of the set, the start ranks at the starts of the seed; a segment and start that another block
        # has already ranked reuse those ranks
        q_base = _core.sym_segment_ranks(sb, n_leaves, n_states, z_b, s_seed % s_p, s_p, 0, none)
        if not q_base.get("ok"):
            return None
        q_start = np.asarray(q_base["start"], dtype=np.int64).reshape(n_seg, n_states)
        G, Q = [None] * n_seg, [None] * n_seg

        def call(kind, s, Nc, threads):
            if id(sb[s]) not in seg_keys:
                seg_keys[id(sb[s])] = _segment_key(sb[s])
            if kind == "g":
                # the jets of a call continue those of the call before at a lower order
                jets = _jet_key(
                    (
                        seg_keys[id(sb[s])],
                        st_g[s].tobytes(),
                        np.asarray(lv_g).tobytes(),
                        int(p),
                        z_b.tobytes(),
                        drop.tobytes(),
                    )
                )
                return _core.sym_segment_ranks(
                    [sb[s]], n_leaves, n_states, z_b, lv_g, p, Nc, st_g[s : s + 1], threads, drop, True, jets
                )
            key = (
                seg_keys[id(sb[s])],
                q_start[s].tobytes(),
                (s_seed % s_p).tobytes(),
                int(s_p),
                z_b.tobytes(),
                drop.tobytes(),
            )
            kept = shared.get(key)
            if kept is not None and len(kept) > Nc:
                return {"ok": True, "ranks": kept[: Nc + 1]}
            r = _core.sym_segment_ranks(
                [sb[s]],
                n_leaves,
                n_states,
                z_b,
                s_seed % s_p,
                s_p,
                Nc,
                q_start[s : s + 1],
                threads,
                drop,
                True,
                _jet_key(key),
            )
            if r.get("ok"):
                shared[key] = np.asarray(r["ranks"]).ravel()
            return r

        def extend(jobs):
            """The ranks of (kind, segment, order) jobs computed in parallel, with the threads of the block shared among
            them; False if a call fails."""
            if threads == 1:
                n = min(len(jobs), max(2, width()))
                got = thread_map(lambda j: call(*j, max(1, width() // n)), jobs, n)
            else:
                got = [call(*j, threads) for j in jobs]
            for (kind, sj, Nc), r in zip(jobs, got):
                if not r.get("ok"):
                    return False
                (G if kind == "g" else Q)[sj] = np.asarray(r["ranks"]).ravel()[: Nc + 1]
            return True

        def known(Nt):
            """Per segment the first flat order of the generic ranks and the first order the start ranks reach the rank
            after it, up to Nt; the jobs required for the ranks up to Nt."""
            g_n, ordv, jobs = [], [], []
            for sj in range(n_seg):
                gn = _flat_at(G[sj][: Nt + 1])
                if gn is None and len(G[sj]) <= Nt:
                    jobs.append(("g", sj))
                g_n.append(gn)
                ra = None if gn is None else _reach_at(Q[sj][: Nt + 1], G[sj][gn + 1])
                if gn is not None and ra is None and len(Q[sj]) <= Nt:
                    jobs.append(("q", sj))
                ordv.append(ra)
            return g_n, ordv, jobs

        def target(kind, sj, Nt):
            """The order of the next ranks of a segment: the order at which they reach the plateau at the current rate,
            above 1.5 times the order computed so far; without a rate, the order of the sequence at which a flat start
            fails, or Nt."""
            r = G[sj] if kind == "g" else Q[sj]
            n = len(r) - 1
            est = _rate_order(r, len(z_b) + n_states if kind == "g" else G[sj][_flat_at(G[sj]) + 1])
            if est:
                Nc = max(n + n // 2 + 1, int(1.1 * est) + 8)
            else:
                Nc = max(Nt, n + n // 2 + 1)
                gns = [_flat_at(G[x]) for x in range(n_seg)]
                if kind == "q" and all(x is not None for x in gns):
                    h = Nt
                    while h < min(cap, 4 * max(gns) + 16):
                        h = step(h)
                    Nc = max(Nc, h)
            return int(min(cap, Nc))

        # The orders Nt of the sequence are checked on prefixes: the ranks at an order do not depend on the order
        # taken, so the first flat order and the first order that reaches a rank are those of every prefix that
        # holds them. A segment is taken further only where the check at Nt needs it.
        Nc0 = Nt if start is None or start[b] is None else max(Nt, int(min(cap, int(1.1 * int(start[b])) + 8)))
        if not extend([(k, sj, Nc0) for sj in range(n_seg) for k in ("g", "q")]):
            return None
        while True:
            g_n, ordv, jobs = known(Nt)
            if jobs:
                if not extend([(k, sj, target(k, sj, Nt)) for k, sj in jobs]):
                    return None
                continue
            if state.env("LIEDIAG"):
                print(f"[liediag] certificate block {b + 1} at order {Nt}")
            if all(o is not None for o in ordv):
                return max(ordv), {"stop": stops, "generic": n_gen}
            if Nt >= cap or (all(x is not None for x in g_n) and Nt >= 4 * max(g_n) + 16):
                return None
            Nt = step(Nt)

    idx = list(range(len(segs)))
    if map_fn is not None:
        # the blocks of the most lanes over all segments first, then of the highest orders, so that the longest
        # calls do not start last: the ranks with the states as columns rise past the saturated order
        def lanes(b):
            cols = read_columns(segs[b], n_leaves, z_slots)
            return len(segs[b]) * ((len(z_slots) if cols is None else len(cols)) + n_states)

        order = sorted(
            idx, key=lambda b: (-lanes(b), -(start[b] or 0) if start is not None and len(start) == len(idx) else 0)
        )
        got = dict(zip(order, map_fn(one, order)))
        res = [got[b] for b in idx]
    else:
        res = [one(b) for b in idx]
    out = [None if r is None else r[0] for r in res]
    nd = [None if r is None else r[1] for r in res]
    if terms is not None:
        # the accepted point is bad only if one of the points drawn is: a union over the draws
        for b in idx:
            t = None if degs is None or nd[b] is None else _sz_term(degs[b], n_cols, K, nd[b], rest_draws)
            terms.append(None if t is None else float(t) / p)
    if draws is not None:
        draws += [None if d is None else int(rest_draws) * max(d["stop"] + [d["generic"]]) for d in nd]
    return out


def rescaled_lift(target, form, states):
    """State components of the lift of `form` rescaled to the multiple `target` of `form`, None if it is no multiple."""
    if not states:
        return states
    try:
        base = {k: model_sympify(str(v)) for k, v in target.items()}
        fm = {k: model_sympify(str(v)) for k, v in form.items()}
        ratios = {bounded_cancel(base[k] / fm[k]) for k in fm if fm[k] != 0 and k in base}
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return None
    if len(ratios) != 1 or None in ratios:
        return None
    r = ratios.pop()
    out = {x: bounded_cancel(r * model_sympify(str(v))) for x, v in states.items()}
    return None if None in out.values() else {x: str(e) for x, e in out.items()}
