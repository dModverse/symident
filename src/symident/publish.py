"""The published form of a result, and the form the package computes with."""

import re

from .detection.classify import orbit_kind

# entries of info the reduction reads from a detection; no part of the documented result
_INFO = ("model_exprs", "model_rhs", "model_inputs", "log_coordinates")
# entries of info that pass between two detections of one analysis
_PASSED = ("kernel", "sat_score", "stacked")
# entries of a block that only the report reads
_BLOCK = (
    "absorbed_by_inputs",
    "gauge_note",
    "kept",
    "matroid",
    "module_combos",
    "monotone",
    "redundant_fixed",
    "removed_by_fixed",
    "resting_values",
    "section_monotone",
    "target",
    "unproven_entries",
)


def _packed(d, names):
    """`d` with the entries `names` under the key ``internal``."""
    inner = {**(d.get("internal") or {}), **{k: d[k] for k in names if k in d}}
    return {**{k: v for k, v in d.items() if k not in names and k != "internal"}, "internal": inner}


def published(raw):
    """The detection result `raw` in the documented form: the directions without ``type``, internal entries of
    ``info`` under ``internal``."""
    info = {k: v for k, v in (raw.get("info") or {}).items() if k not in _PASSED}
    syms = [{k: v for k, v in d.items() if k != "type"} for d in raw.get("symmetries") or []]
    return dict(raw, symmetries=syms, info=_packed(info, _INFO))


def unpacked(raw):
    """The inverse of published(), also for a result that is not published."""
    info = raw.get("info") or {}
    syms = [
        dict(d, type=d.get("type") or ("scaling" if d.get("weights") is not None else "general"))
        for d in raw.get("symmetries") or []
    ]
    flat = {k: v for k, v in info.items() if k != "internal"}
    return dict(raw, symmetries=syms, info={**(info.get("internal") or {}), **flat})


def publish_reduction(raw, red):
    """Bring the reduction `red` of the detection `raw` into the documented form in place: ``kind`` of each block from
    the directions, the entries only the report reads under ``internal``."""
    from .reduction.core import ordered

    o = ordered(raw)
    kinds = {l: d.get("kind") or orbit_kind(d) for l, d in zip(o["labels"], o["syms"])}
    out = []
    for b in red.get("blocks") or []:
        names = {n for l in b.get("labels") or [] for n in re.split(r"[()+]", l) if n}
        own = {kinds.get(n) for n in names}
        kind = own.pop() if len(own) == 1 else "curved"
        b = dict(b, kind=kind)
        weighted = b.pop("type", None) == "scaling"
        b = _packed(b, _BLOCK)
        b["internal"].setdefault("weighted", weighted)
        out.append(b)
    red["blocks"] = out
    red.pop("family", None)


def report_view(red):
    """The reduction `red` with the internal entries of the blocks beside the documented ones."""
    return dict(red, blocks=[{**(b.get("internal") or {}), **b} for b in red.get("blocks") or []])
