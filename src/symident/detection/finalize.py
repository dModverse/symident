"""The public result: directions with generators, display forms and complete generators."""

import re
import warnings

import sympy as spy

from .. import state
from ..errors import SYMPY_FAILS, LimitError, sympy_fail
from ..rexpr import get_symbols, replace_symbols, sym_sort
from ..sym.charts import log_arg_back_vec, scaling_weights
from ..sym.exact import bounded_cancel, bounded_lcm
from ..sym.factor import factor
from ..sym.parse import model_sympify
from .conditions import scaling_component

_ID = re.compile(r"(?<![0-9.A-Za-z_])[A-Za-z_][A-Za-z0-9_.]*(?![A-Za-z0-9_.])(?!\s*\()")


def red_locals(strings):
    """SymPy symbols for the identifiers in `strings`, as locals for sympify."""
    if isinstance(strings, str):
        strings = [strings]
    ids = {m for s in strings for m in _ID.findall(str(s))}
    return {x: spy.Symbol(x) for x in ids if x}


def public_symmetry(d):
    """One raw direction as a public direction with generator and, for a scaling, weights."""
    gen = d.get("vector") if d.get("vector") is not None else d.get("infinitesimals")
    weights = None
    if d.get("type") == "scaling" and d.get("vector") is not None and d.get("infinitesimals") is None:
        weights = dict(d["vector"])
        gen = {k: scaling_component(v, k) for k, v in d["vector"].items()}
    if gen is not None:
        gen = {k: str(v).replace("**", "^") for k, v in gen.items()}
    inp = d.get("input_vector") or None
    if inp is not None and gen is not None:
        from .fields import rescaled_lift

        inp = rescaled_lift(gen, d.get("input_form") or gen, inp)
    if inp is not None:
        inp = {k: str(v).replace("**", "^") for k, v in inp.items()}
    return {
        "type": re.sub(r"^Type: ", "", str(d.get("type"))),
        "generator": gen,
        "weights": weights,
        "degree": d.get("degree"),
        "support": d.get("support") if d.get("support") is not None else list(gen or []),
        "explicit": gen is not None,
        "reason": d.get("reason"),
        "route": d.get("route"),
        "level": level_of(d, gen),
        "state_components": _lift(d, gen),
        "input_change": inp,
    }


def _lift(d, gen):
    """The state components of the proving lift, rescaled to the published generator."""
    sc = d.get("state_components") or None
    if sc is None or gen is None or d.get("lift_form") is None:
        return sc
    from .fields import rescaled_lift

    return rescaled_lift(gen, d["lift_form"], sc)


def level_of(d, gen):
    """ "exact" if proven over Q, "verified" if checked modulo a prime on every entry at uniform points, "checked" if
    checked on part of the entries or at points with redrawn parameters, "open" without a closed form."""
    if gen is None:
        return "open"
    if d.get("exact"):
        return "exact"
    return "checked" if d.get("partial_check") or d.get("conditioned_check") else "verified"


def display_form(syms):
    """Factored display form of the components if it is shorter."""
    out = []
    for d in syms:
        if d["generator"] is None or d["type"] == "scaling":
            out.append(d)
            continue
        disp = {}
        for k, x in d["generator"].items():
            x = str(x)
            if len(x) > 4000:
                disp[k] = x.replace("**", "^")
                continue
            try:
                y = str(factor(model_sympify(x)))
            except SYMPY_FAILS as exc:
                sympy_fail(exc)
                y = x
            if len(y) >= len(x):
                y = x
            disp[k] = y.replace("**", "^")
        d = dict(d, display=disp)
        out.append(d)
    return out


def denominator(xi):
    """Common denominator of the components, "1" when polynomial, None when undecided."""
    try:
        comp = [str(x).replace("^", "**") for x in xi.values()]
        loc = red_locals(comp)
        acc = spy.Integer(1)
        for x in comp:
            e = bounded_cancel(spy.together(spy.sympify(x, locals=loc)))
            if e is None:
                return None
            acc = bounded_lcm(acc, spy.fraction(e)[1])
        return str(acc).replace("**", "^")
    except LimitError:
        return None
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return None


def tidy(x):
    """`x` factored or over a common denominator by SymPy if that is shorter, else `x`."""
    n_sym = len(set(re.findall(r"[A-Za-z_.][A-Za-z0-9_.]*", x)))
    wide = n_sym > 10 or len(x) > 600
    try:
        e = spy.sympify(x.replace("^", "**"), locals=red_locals(x))
        y = str(spy.together(e) if wide else factor(spy.cancel(e))).replace("**", "^")
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        y = x
    return y if len(y) < len(x) else x


_COMPLETE_MAX_CHARS = 20000


def complete(syms, positive=True, coordinates=None):
    """Complete form f X of a general generator; a scaling is complete already."""
    if isinstance(positive, (list, tuple)) and coordinates:
        unknown = [p for p in positive if p not in set(coordinates)]
        if unknown:
            warnings.warn(f"`positive` names no coordinate: {', '.join(unknown)}; ignored.", stacklevel=2)
    out = []
    for d in syms:
        if d["generator"] is None:
            out.append(d)
            continue
        d = dict(d, complete_generator=dict(d["generator"]), factor="1")
        if d["type"] == "scaling":
            out.append(d)
            continue
        xi = d["generator"]
        if sum(len(str(x)) for x in xi.values()) > _COMPLETE_MAX_CHARS:
            out.append(dict(d, complete_generator=None, factor=None))
            continue
        if positive is True:
            pos = set(xi)
        elif positive is False:
            pos = set()
        else:
            pos = set(xi) & set(positive)
        den = denominator(xi)
        if den is None:
            out.append(dict(d, complete_generator=None, factor=None))
            continue
        D2 = f"({den})^2"
        Q = [f"{D2}*({x})/{k}" if k in pos else f"{D2}*({x})" for k, x in xi.items()]
        f = tidy(f"{D2}/(1 + " + " + ".join(f"({q})^2" for q in Q) + ")")
        d["complete_generator"] = {k: f"({f})*({x})" for k, x in xi.items()}
        d["factor"] = f
        out.append(d)
    return out


def finalize(raw, method, settings, elapsed=None, coordinates=None):
    """The public result: verdict at top level, computation in info."""
    is_obs = method == "observability"
    raw_syms = raw.get("non_identifiable") if isinstance(raw, dict) else raw
    raw_syms = raw_syms or []
    syms = [public_symmetry(d) for d in raw_syms]
    if not state.get("inner"):
        syms = complete(display_form(syms), settings.get("positive", True), coordinates)
    rank = int(raw["rank"]) if raw.get("rank") is not None else None
    dim = int(raw["dim"]) if raw.get("dim") is not None else None
    identifiable = (rank == dim) if is_obs else None
    engine = "integer-kernel" if method == "scaling" else ("symbolic" if raw.get("engine") == "symbolic" else "modular")
    keep = bool(state.get("keep_kernel"))
    info = {
        "engine": engine,
        "lie_order_used": raw.get("lie_order_used"),
        "lie_order_driver": raw.get("lie_order_driver"),
        "lie_plateau": raw.get("lie_plateau"),
        "lie_certified": raw.get("lie_certified"),
        "lie_uncertified": raw.get("lie_uncertified"),
        "lie_certificate": raw.get("lie_certificate"),
        "lie_block_orders": raw.get("lie_block_orders"),
        "kernel": raw.get("kernel") if keep else None,
        "sat_score": raw.get("sat_score") if keep else None,
        "stacked": raw.get("stacked") if keep else None,
        "rank_proven": raw.get("rank_proven"),
        "rank_proof": raw.get("rank_proof"),
        "rank_fields": raw.get("rank_fields"),
        "rank_fields_bound": raw.get("rank_fields_bound"),
        "gap_order_used": raw.get("gap_order_used"),
        "gap_certified": raw.get("gap_certified"),
        "gap_certificate": raw.get("gap_certificate"),
        "gap_bound": raw.get("gap_bound"),
        "order_bound": raw.get("order_bound"),
        "order_bound_why": raw.get("order_bound_why"),
        "order_draws": raw.get("order_draws"),
        "projection": raw.get("projection"),
        "series_certified": raw.get("series_certified"),
        "series_certificate": raw.get("series_certificate"),
        "conditions": raw.get("conditions"),
        "selection": raw.get("selection"),
        "segments": raw.get("segments"),
        "coordinates": list(raw["coordinates"]) if raw.get("coordinates") is not None else coordinates,
        "settings": settings,
        "seconds": elapsed,
        "timing": raw.get("timing"),
        "verification": raw.get("verification"),
        "closed_form_bound": raw.get("bound"),
        "attempts": [
            {"support": d.get("support"), "attempts": [list(a) for a in d["attempts"]]}
            for d in raw_syms
            if d.get("attempts")
        ],
        "proof": [
            {"support": s["support"], "reason": d.get("proof") or "no exact proof on this path"}
            for d, s in zip(raw_syms, syms)
            if s["level"] == "verified"
        ],
    }
    return {"method": method, "identifiable": identifiable, "rank": rank, "dim": dim, "symmetries": syms, "info": info}


def log_arg_back(raw, la):
    """Directions analyzed in log_v = log(v) mapped back to v."""
    if la is None or raw is None or not isinstance(raw, dict):
        return raw

    def ren(x):
        if not x:
            return x
        return replace_symbols(la["L"], la["v"], list(x))

    def back(vec):
        if not vec:
            return vec
        out = log_arg_back_vec({k: str(x).replace("^", "**") for k, x in vec.items()}, la["map"])
        return {k: str(x).replace("**", "^") for k, x in out.items()}

    ab_syms = set(get_symbols([x for m in la["map"] for x in (m["a"], m["b"])]))
    Lset = set(la["L"])
    pat = re.compile(r"\b(" + "|".join(re.escape(l) for l in la["L"]) + r")\b") if la["L"] else None

    def fix_dir(d):
        if not isinstance(d, dict):
            return d
        names = (
            list((d.get("vector") or {}).keys())
            + list((d.get("infinitesimals") or {}).keys())
            + list(d.get("support") or [])
        )
        vals = [
            str(v)
            for v in list((d.get("vector") or {}).values())
            + list((d.get("infinitesimals") or {}).values())
            + list((d.get("input_vector") or {}).values())
        ]
        hit = any(n in Lset | ab_syms for n in names) or (pat is not None and any(pat.search(v) for v in vals))
        if not hit:
            return d
        d = dict(d)
        if d.get("vector") is not None:
            vec = d["vector"]
            if d.get("type") == "scaling":
                vec = {k: scaling_component(v, k) for k, v in vec.items()}
            vec = back(vec)
            try:
                w = scaling_weights({k: x.replace("^", "**") for k, x in vec.items()})
            except SYMPY_FAILS as exc:
                sympy_fail(exc)
                w = None
            if w is not None:
                d["vector"] = {k: str(x) for k, x in w.items()}
                d["type"] = "scaling"
                d["degree"] = 1
            else:
                d["vector"] = vec
                d["type"] = "general"
                if d.get("degree") is not None:
                    d["degree"] = -1
            d["support"] = sym_sort(list(d["vector"]))
        elif d.get("support") is not None:
            sup = ren(d["support"])
            while True:
                add = [
                    m["v"]
                    for m in la["map"]
                    if m["v"] not in sup and any(s in sup for s in get_symbols([m["a"], m["b"]]))
                ]
                if not add:
                    break
                sup = sup + add
            d["support"] = sym_sort(sup)
        if d.get("infinitesimals") is not None:
            d["infinitesimals"] = back(d["infinitesimals"])
        if d.get("input_vector"):
            at = {spy.Symbol(m["L"]): spy.log(spy.Symbol(m["v"])) for m in la["map"]}
            d["input_vector"] = {k: str(model_sympify(str(v)).xreplace(at)) for k, v in d["input_vector"].items()}
            d["input_form"] = back(d.get("input_form"))
        return d

    raw = dict(raw)
    if raw.get("coordinates") is not None:
        raw["coordinates"] = ren(raw["coordinates"])
    if isinstance(raw.get("kernel"), dict) and raw["kernel"].get("coords") is not None:
        # the coordinate change is diagonal, so the kernel in the new coordinates has the same span pattern
        back_of = dict(zip(la["L"], la["v"]))
        raw["kernel"] = dict(raw["kernel"], coords=[back_of.get(z, z) for z in raw["kernel"]["coords"]])
    if raw.get("non_identifiable") is not None:
        raw["non_identifiable"] = [fix_dir(d) for d in raw["non_identifiable"]]
    return raw
