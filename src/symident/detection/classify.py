"""Classification of directions, the report on physical coordinates and scaling peeling."""

import numpy as np

from .. import _core
from ..errors import SYMPY_FAILS, sympy_fail
from ..gfp import in_span, rref_modp
from ..rexpr import get_symbols, sym_sort
from ..sym.direction import classify_generator
from .closedform import eval_modq
from .conditions import scaling_component
from .rank import nullspace_basis

# the orbit geometry of a direction, in the order of the report and of the labels X1, X2, ...
KINDS = ("scaling", "translation", "curved")


def orbit_kind(d):
    """``"scaling"`` (xi_i = w_i theta_i up to a common factor), ``"translation"`` (xi a constant vector up to a common
    factor), ``"curved"`` (all others) or None without a closed form: the geometry of the orbits, a line in log
    coordinates, a line in linear coordinates, or neither."""
    import sympy as spy

    from ..sym.parse import model_sympify

    if d.get("type") == "scaling" or d.get("weights") is not None:
        return "scaling"
    gen = d.get("generator")
    if not gen:
        return None
    try:
        comps = {spy.Symbol(str(k)): model_sympify(str(v)) for k, v in gen.items()}
        comps = {k: v for k, v in comps.items() if v != 0}
        if not comps:
            return None
        k0, v0 = next(iter(comps.items()))
        if all(spy.cancel(v / v0).is_number for v in comps.values()):
            return "translation"
        if all(spy.cancel((v / k) / (v0 / k0)).is_number for k, v in comps.items()):
            return "scaling"
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return None
    return "curved"


def direction_order(syms):
    """The indices of the directions by orbit geometry, scalings first, then translations, curved directions and
    those without a closed form."""
    rank = {k: i for i, k in enumerate(KINDS)}
    return sorted(range(len(syms)), key=lambda i: (rank.get(syms[i].get("kind") or orbit_kind(syms[i]), len(KINDS)), i))


def _is_int(s):
    try:
        int(str(s))
        return True
    except ValueError:
        return False


def classify_direction(d):
    """Classify a direction as scaling or general on the canonical poly-primitive generator; updates type, vector and
    degree."""
    if d.get("vector") is None:
        return d
    if d.get("type") == "scaling":
        if not all(_is_int(v) for v in d["vector"].values()):
            return d
        lit = {k: f"{v}*{k}" for k, v in d["vector"].items()}
    else:
        lit = {k: str(v) for k, v in d["vector"].items()}
    try:
        cls = classify_generator(lit)
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        cls = None
    if cls is None or cls.get("type") is None:
        return d
    d = dict(d)
    d["type"] = str(cls["type"])
    d["degree"] = int(cls["degree"]) if cls.get("degree") is not None else None
    if d["type"] == "scaling":
        d["vector"] = {k: str(w) for k, w in cls["weights"].items()}
        d["support"] = sym_sort(list(cls["weights"]))
    else:
        d["vector"] = {k: str(x) for k, x in cls["components"].items()}
        d["support"] = sym_sort(list(cls["components"]))
    return d


def relabel_directions(non_id):
    """The directions `non_id`, each one with a vector reclassified as scaling or general."""
    if not non_id:
        return non_id
    return [d if d.get("vector") is None else classify_direction(d) for d in non_id]


def report_physical(result, znames, aux_names, sc, nz, P, aux_field, flag_joint=False):
    """Restrict the result to the physical coordinates if the kernel was also computed over auxiliary coordinates."""
    aux = set(aux_names)
    phys_coords = [z for z in znames if z not in aux]
    phys_set = set(phys_coords)
    result = dict(result)
    result["non_identifiable"] = [
        d for d in result["non_identifiable"] if any(s in phys_set for s in d.get("support", []))
    ]
    phys_cols = [i for i, z in enumerate(znames) if z in phys_set]
    piv = {int(x) for x in np.atleast_1d(sc["pivots"])}
    N = nullspace_basis(sc["ref"], [c for c in range(nz) if c not in piv], P)
    phys_null = rref_modp(N[phys_cols, :], P)["rank"] if phys_cols and N.shape[1] else 0
    if sc.get("rank_s") is not None and sc["rank_s"] < sc["rank"]:
        aux_cols = [i for i, z in enumerate(znames) if z not in phys_set]
        r_aux = (
            int(
                _core.sym_series_rank(
                    np.asarray(sc["ref"]["S"], dtype=np.int64), int(nz), int(sc["ref"]["N"]), P, aux_cols
                )["rank"]
            )
            if aux_cols
            else 0
        )
        phys_null = (nz - sc["rank_s"]) - (len(aux_cols) - r_aux)
    result["dim"] = len(phys_coords)
    result["coordinates"] = phys_coords
    result["rank"] = int(len(phys_coords) - phys_null)
    result["identifiable"] = phys_null == 0
    out = []
    for d in result["non_identifiable"]:
        d = dict(d)
        d["support"] = sym_sort([s for s in d["support"] if s in phys_set])
        if d.get("vector") is not None:
            d[aux_field] = {k: v for k, v in d["vector"].items() if k in aux}
            phys = {k: v for k, v in d["vector"].items() if k not in aux}
            if aux_field == "input_vector":
                # components, with the form they belong to for the rescaling to the generator
                comp = (lambda k, v: scaling_component(v, k)) if d.get("type") == "scaling" else (lambda k, v: str(v))
                d[aux_field] = {k: comp(k, v) for k, v in d[aux_field].items()}
                d["input_form"] = {k: comp(k, v) for k, v in phys.items()}
            if flag_joint and any(set(get_symbols(str(e))) & aux for e in phys.values()):
                d["joint_form"] = True
            d["vector"] = phys
        out.append(d)
    result["non_identifiable"] = out
    return result


def _completed(t, N, cols, P):
    """The vector of the column span of N that agrees with `t` outside the columns `cols`; None if there is no such
    vector."""
    if not N.shape[1]:
        return None
    known = [i for i in range(len(t)) if i not in set(cols)]
    c = _core.sym_solve_mod(np.asarray(N, dtype=np.int64)[known, :] % P, np.asarray(t)[known] % P, P)
    if c is None:
        return None
    return (np.asarray(N, dtype=object) @ np.asarray(c, dtype=object) % P).astype(np.int64)


def peel_scalings(scal_res, znames, nz, zval, P, N, modulo=None, shifts=(), unknown=()):
    """Independent scalings of all conditions with tangent in the nullspace (modulo `modulo`), exact per entry; a
    coordinate in `shifts` is translated by the weight. The tangent entries of the coordinates `unknown`, whose values
    at the kernel point are not known, are those of the kernel vector that agrees in the other entries."""
    scaling = []
    Bmat = np.zeros((nz, 0), dtype=np.int64)
    env = {z: int(v) for z, v in zip(znames, zval)}
    zi = {z: i for i, z in enumerate(znames)}

    def eval_w(w):
        try:
            wi = float(str(w))
            if wi == round(wi):
                return int(wi) % P
        except ValueError:
            pass
        return eval_modq(w, env, P)

    for d in scal_res.get("non_identifiable", []):
        names = [k for k in d["vector"] if k in zi]
        if not names:
            continue
        wsym = [str(d["vector"][k]) for k in names]
        wv = [eval_w(w) for w in wsym]
        if any(w is None for w in wv):
            continue
        v = np.zeros(nz, dtype=np.int64)
        for k, w in zip(names, wv):
            v[zi[k]] = w % P
        if not np.any(v):
            continue
        moved = set(names) & set(shifts)
        if moved and not d.get("exact"):
            continue
        scale = np.asarray(zval, dtype=np.int64) % P
        scale[[zi[k] for k in moved]] = 1
        tangent = (v * scale) % P
        if unknown:
            tangent = _completed(tangent, N, [zi[k] for k in unknown if k in zi], P)
            if tangent is None:
                continue
        if modulo is not None and N.shape[1]:
            free, nuis = modulo
            proj = (N.astype(object) @ tangent[free].astype(object)) % P
            phys = [i for i in range(nz) if i not in set(nuis)]
            if np.any((proj[phys] - tangent[phys]) % P):
                continue
            tangent = proj.astype(np.int64)
        if not np.any(tangent) or not in_span(N, tangent, nz, P) or in_span(Bmat, tangent, nz, P):
            continue
        Bmat = np.concatenate([Bmat, tangent.reshape(nz, 1)], axis=1)
        order = sorted(range(len(names)), key=lambda i: names[i].encode())
        supp = [names[i] for i in order]
        if moved:
            # a translated coordinate: the generator itself, not weights
            vec = {names[i]: wsym[i] if names[i] in shifts else scaling_component(wsym[i], names[i]) for i in order}
            scaling.append(
                {
                    "support": supp,
                    "vector": vec,
                    "type": "general",
                    "closed_form": True,
                    "exact": bool(d.get("exact", False)),
                }
            )
            continue
        scaling.append(
            {
                "support": supp,
                "vector": {names[i]: wsym[i] for i in order},
                "type": "scaling",
                "closed_form": True,
                "exact": bool(d.get("exact", False)),
                **(
                    {
                        "state_components": d["state_components"],
                        "lift_form": {names[i]: scaling_component(wsym[i], names[i]) for i in order},
                    }
                    if d.get("state_components")
                    else {}
                ),
            }
        )
    return {"scaling": scaling, "Bmat": Bmat}


def joint_expand_scal(scal_res, state_base, Kc, held_param_of=None, pinned=()):
    """Expand the scalings to the per-condition state columns and the held pivots."""
    held_param_of = held_param_of or {}
    pinned = set(pinned)
    state_base = set(state_base)
    out = []
    for d in scal_res.get("non_identifiable", []):
        vec = {}
        for nm, w in d["vector"].items():
            if nm in held_param_of:
                vec[held_param_of[nm]] = w
            elif nm in state_base:
                for m in range(1, Kc + 1):
                    wn = f"{nm}|c{m}"
                    if wn not in pinned:
                        vec[wn] = w
            else:
                vec[nm] = w
        d = dict(d)
        d["vector"] = vec
        d["support"] = list(vec)
        out.append(d)
    scal_res = dict(scal_res)
    scal_res["non_identifiable"] = out
    return scal_res
