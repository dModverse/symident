"""The status of a result: one integer and one line on what is established and what is missing."""

ERROR, SUCCESS, CHECKED, UNDECIDED, LIMIT, UNSUPPORTED = -1, 0, 1, 2, 3, 4

# the caps named in a message, at most
_NAMED = 3


def _capped(why):
    """Whether a reason names a cap or a setting to raise."""
    return why is not None and any(w in str(why) for w in ("raise", " cap"))


def _combined(found):
    """(status, message) of the findings: an error first, else the highest status with the messages of that status."""
    if not found:
        return None
    codes = [c for c, _ in found]
    top = ERROR if ERROR in codes else max(codes)
    return top, "; ".join(dict.fromkeys(m for c, m in found if c == top))


def _failed(info):
    """The recorded exceptions that are neither a limit nor a route that does not apply."""
    return [e for e in info.get("errors") or [] if ": MemoryError" in e]


def _directions(raw):
    """The findings on the rank and the directions of a detection."""
    info = raw.get("info") or {}
    syms = raw.get("symmetries") or []
    found = []
    # a closed form that was not requested is not missing
    asked = bool((info.get("settings") or {}).get("reconstruct"))
    names = [s for s in syms if s.get("level") == "open"]
    if names and asked:
        why = [str(s["reason"]) for s in names if s.get("reason")]
        why += [str(w) for a in info.get("attempts") or [] for _, w in a.get("attempts") or []]
        caps = list(dict.fromkeys(w for w in why if _capped(w)))
        what = f"{len(names)} of {len(syms)} directions without a closed form"
        if caps:
            found.append((LIMIT, f"{what}: {'; '.join(caps[:_NAMED])}"))
        else:
            found.append((UNDECIDED, what + (f": {why[0]}" if why else "")))
    n = sum(s.get("level") == "checked" for s in syms)
    if n:
        found.append((CHECKED, f"{n} of {len(syms)} directions checked without an error bound"))
    rs = info.get("rank_status") or {}
    # the bound on the rank that only says that a closed form is missing or checked is not a finding
    if rs.get("status") == "lower bound" and not found and (asked or not names):
        found.append((UNDECIDED, f"the rank is a lower bound: {rs.get('why')}"))
    if (info.get("verification") or {}).get("ok") is False:
        found.append((UNDECIDED, "the rank still increases beyond the orders used"))
    return found


def _global(info):
    """The findings on the global analysis `info` of a detection."""
    if info.get("unsupported"):
        return [(UNSUPPORTED, f"global analysis not supported: {info['unsupported']}")]
    cert = info.get("certificate") or {}
    level, k = cert.get("level"), info.get("count")
    maps = k is None or k == 1 or info.get("count_final")
    if level in ("exact", "verified") and maps:
        return []
    if info.get("failed"):
        return [(ERROR, "global analysis: msolve stopped with an error")]
    if k is None:
        what = "global analysis: the number of solutions is open"
    elif not maps:
        what = f"global analysis: {k} solutions, not all of them explained by a map"
    else:
        what = f"global analysis: {k} solutions, counted without an error bound"
    caps = list(info.get("reached") or [])
    if cert.get("relaxed_why"):
        # the count is finished; a higher cap does not transfer it to the model
        n = (info.get("relaxed") or {}).get("count")
        form = "the rational form of the model" + (f" ({n})" if n is not None else "")
        why = "the model has non-rational terms such as log or exp, and the count of " + form
        return [(UNDECIDED, f"global analysis: the number of solutions is not decided: {why} does not transfer to it")]
    if caps:
        more = f" and {len(caps) - _NAMED} more" if len(caps) > _NAMED else ""
        return [(LIMIT, f"{what}: {'; '.join(caps[-_NAMED:])}{more}")]
    if k is not None and maps and level == "checked":
        return [(CHECKED, what)]
    why = cert.get("count_bound_why")
    return [(UNDECIDED, what + (f": {why}" if why else ""))]


def of_detection(raw):
    """(status, message) of the detection result `raw`."""
    info = raw.get("info") or {}
    dis = info.get("discrete")
    found = _directions(raw) + (_global(dis) if dis else [])
    failed = _failed(info)
    if found and failed:
        found.append((ERROR, f"a step ended with an error: {failed[0]}"))
    if found:
        return _combined(found)
    levels = {s.get("level") for s in raw.get("symmetries") or []}
    levels.add({"proven": "exact"}.get((info.get("rank_status") or {}).get("status"), "verified"))
    if raw.get("rank") is None:
        levels.discard("verified")
    cert = (dis or {}).get("certificate") or {}
    if dis:
        levels.add(cert.get("level"))
    prem = [p.get("text") for p in cert.get("premises") or []]
    if "open" in levels:
        return SUCCESS, "the directions are determined; no closed forms were requested (reconstruct=True)"
    text = "every statement is " + ("verified with an error bound" if "verified" in levels else "exact")
    return SUCCESS, text + (f", under the premise: {'; '.join(map(str, prem))}" if prem else "")


def of_reduction(red):
    """(status, message) of the reduction `red`."""
    checks, found = red.get("checks") or {}, []
    loop = checks.get("loop") or {}
    if checks.get("failed") or loop.get("ok") is False:
        found.append((ERROR, "the check of the reparametrization failed (Reduction.checks)"))
    left = red.get("remaining") or []
    if left:
        what = f"directions not removed: {', '.join(left)}"
        why = [str(b["reason"]) for b in red.get("blocks") or [] if b.get("status") != "reduced" and b.get("reason")]
        code, text = red.get("detection_status") or (SUCCESS, "")
        caps = list(red.get("limits") or []) + [w for w in why if _capped(w)] + ([text] if code == LIMIT else [])
        if caps:
            found.append((LIMIT, f"{what}: {'; '.join(dict.fromkeys(caps[:_NAMED]))}"))
        else:
            found.append((UNDECIDED, what + (f": {why[0]}" if why else "")))
    level = red.get("level", "exact")
    if level == "checked":
        found.append((CHECKED, "a removed direction is checked without an error bound"))
    elif level == "open":
        found.append((UNDECIDED, "a statement on a section is not proven (`unproven` of the block)"))
    if found:
        return _combined(found)
    if not red.get("removed"):
        return SUCCESS, "no direction to remove"
    return SUCCESS, "every direction removed, " + ("exact" if level == "exact" else "verified with an error bound")
