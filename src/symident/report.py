"""Text rendering of detection and reduction results."""

import re
import shutil
import textwrap

from .publish import report_view


def _width(width):
    return width or shutil.get_terminal_size((80, 24)).columns


def plural(n, one, many):
    """`n` with the singular `one` or the plural `many`."""
    return f"{n} {one if n == 1 else many}"


def _eta(var):
    return f"ξ({var})"


def _split_terms(s):
    if not s:
        return ["0"]
    depth, start, out = 0, 0, []
    for i, ch in enumerate(s):
        if ch == "(":
            depth += 1
        elif ch == ")":
            depth -= 1
        elif depth == 0 and ch in "+-" and i > start:
            j = i - 1
            while j >= 0 and s[j] == " ":
                j -= 1
            prev = s[j] if j >= 0 else ""
            if re.match(r"^[A-Za-z0-9_.)]$", prev) and not (prev in "eE" and j > 0 and re.match(r"^[0-9.]$", s[j - 1])):
                out.append(s[start:i])
                start = i
    out.append(s[start:])
    return [x.strip() for x in out]


def _signed_terms(s):
    return [("- " if x.startswith("-") else "+ ") + re.sub(r"^[+-]", "", x).strip() for x in _split_terms(s)]


def format_generator(gen, indent, width):
    """Lines of the generator `gen`, one ξ row per coordinate, wrapped at `width`."""
    nm = list(gen)
    if not nm:
        return [indent + "0"]
    ops = [_eta(v) for v in nm]
    ow = max(len(o) for o in ops)
    pad = " " * (len(indent) + ow + 4)
    room = max(24, width - len(pad))
    lines = []
    for i, v in enumerate(nm):
        rows, cur = [], ""
        for t in _signed_terms(str(gen[v]).strip()):
            if not cur:
                cur = t
            elif len(cur) + 1 + len(t) <= room:
                cur = f"{cur} {t}"
            else:
                rows.append(cur)
                cur = t
        rows.append(cur)
        lines.append(f"{indent}{ops[i].ljust(ow)} :  {rows[0]}")
        lines += [pad + r for r in rows[1:]]
    return lines


def _labels(syms):
    from .detection.classify import direction_order

    sub = "₀₁₂₃₄₅₆₇₈₉"
    order = direction_order(syms)
    return [syms[i] for i in order], ["X" + "".join(sub[int(c)] for c in str(k + 1)) for k in range(len(syms))]


def generators_lines(res, verbose=False, width=None):
    """Report lines of the generators, grouped by orbit geometry."""
    width = _width(width)
    syms, labels = _labels(res["symmetries"])
    if not syms:
        return []
    out = ["Generators  X = Σᵢ ξ(i) ∂ᵢ", ""]
    lw = max(len(l) for l in labels)
    from .detection.classify import orbit_kind

    cur = ""
    for d, lab in zip(syms, labels):
        kind = d.get("kind") or orbit_kind(d) or "none"
        if kind != cur:
            cur = kind
            out.append(
                {"scaling": "Scalings", "translation": "Translations", "curved": "Curved", "none": "Open"}[cur] + ":"
            )
        lead = f"  {lab.ljust(lw)}  "
        ind = " " * len(lead)
        if d.get("generator") is None:
            out.append(lead + "support only")
            out.append(ind + ", ".join(d.get("support") or []))
            if verbose and d.get("reason"):
                out.append(f"{ind}reason: {d['reason']}")
            out.append("")
            continue
        out.append((lead + (f"({d['level']})" if d.get("level") else "")).rstrip())
        out += format_generator(d.get("display") or d["generator"], ind, width)
        if d.get("input_change"):
            out.append(f"{ind}input change:")
            out += format_generator(d["input_change"], ind, width)
        out.append("")
    levels = {d.get("level") for d in syms}
    if "exact" in levels:
        out += [_wrap("exact = proven over Q.", "", width)]
    b = (res.get("info") or {}).get("closed_form_bound")
    if "verified" in levels:
        out += [
            _wrap(
                "verified = in the kernel at random points modulo a large prime, not proven; a wrong "
                f"closed form passes with probability at most {b['probability']:.1e}. info['proof'] "
                "says why it is not proven.",
                "",
                width,
            )
        ]
    if "checked" in levels:
        why = f" ({b['why']})" if isinstance(b, dict) and b.get("why") else ""
        out += [
            _wrap(
                "checked = in the kernel at random points modulo a large prime, with no bound on the "
                f"chance that a wrong closed form passes{why}.",
                "",
                width,
            )
        ]
    if levels & {"exact", "verified", "checked"}:
        out.append("")
    return out


def _wrap(text, indent, width):
    return textwrap.fill(text, width=max(40, width - 2), initial_indent=indent, subsequent_indent=indent)


def reduction_hint_lines(res, width=None):
    """Report lines on the removal of the scalings and the general directions."""
    width = _width(width)
    syms, labels = _labels(res["symmetries"])
    if not syms:
        return []
    is_scal = [d.get("weights") is not None for d in syms]
    out = ["Reduction:"]
    sl = [l for l, s in zip(labels, is_scal) if s]
    gl = [l for l, s in zip(labels, is_scal) if not s]
    if sl:
        out.append(
            _wrap(
                ", ".join(sl)
                + (
                    " is a scaling: gauge it by holding any one of the coordinates fixed, at any value."
                    if len(sl) == 1
                    else " are scalings: gauge them by holding one coordinate of each fixed, at any value."
                ),
                "  ",
                width,
            )
        )
    if gl:
        out.append(
            _wrap(
                ", ".join(gl)
                + (
                    " is not a scaling: reparametrize onto the invariants with reduce()."
                    if len(gl) == 1
                    else " are not scalings: reparametrize onto their invariants with reduce()."
                ),
                "  ",
                width,
            )
        )
    return out


def _status_lines(res, width):
    """The line on a rank that is verified or a lower bound, with the basis of that status."""
    info = res.get("info") or {}
    rs = info.get("rank_status")
    if not isinstance(rs, dict) or rs.get("status") not in ("verified", "lower bound"):
        return []
    if rs["status"] == "lower bound":
        tail = (
            "there may be fewer non-identifiable directions"
            if res["rank"] < res["dim"]
            else "the full rank may hold at this point only"
        )
        return [_wrap(f"The rank is a lower bound ({rs['why']}): {tail}.", "         ", width)]
    prob = rs.get("error_bound")
    if rs.get("branch"):
        return [_wrap(f"The rank is verified, not proven: {rs['why']} ({rs['branch']}).", "         ", width)]
    if info.get("rank_fields") is not None:
        return [
            _wrap(
                f"The rank is verified, not proven: the {rs['why']}"
                + (f" (probability of a wrong pass at most {prob:.1e})." if prob is not None else "."),
                "         ",
                width,
            )
        ]
    pj = info.get("projection") or {}
    risks = ["a verified closed form is wrong"] if (rs.get("why") or "").startswith("every direction is closed") else []
    if pj.get("status") == "verified":
        risks.append(
            f"the columns of {pj.get('of', 'the unknown inputs')} drop rank at the random point that checked them"
        )
    return [
        _wrap(
            "The rank is verified, not proven: it holds unless "
            + " or ".join(risks or ["a verified closed form is wrong"])
            + (f" (probability at most {prob:.1e})." if prob is not None else "."),
            "         ",
            width,
        )
    ]


def result_lines(res, verbose=False, width=None, fixing=False):
    """Report lines of the detection result: identifiability, or the rank and the generators."""
    width = _width(width)
    is_obs = res["method"] == "observability"
    n = len(res["symmetries"])
    if is_obs and res.get("identifiable"):
        return [f"Result:  structurally locally identifiable (rank {res['rank']} / {res['dim']})"] + _status_lines(
            res, width
        )
    sw = ((res.get("info") or {}).get("switching") or {}) if is_obs else {}
    cands, unc = sw.get("candidates") or [], sw.get("uncertified")
    if is_obs:
        more = res["dim"] - res["rank"] - n
        out = [
            f"Result:  rank {res['rank']} / {res['dim']}  |  "
            f"{plural(n, 'non-identifiable direction', 'non-identifiable directions')}"
            + (f", up to {more} more" if more > 0 and (cands or unc) else "")
        ]
        out += _status_lines(res, width)
        out.append("")
    else:
        out = [f"Result:  {plural(n, 'scaling symmetry', 'scaling symmetries')} (exact integer kernel)", ""]
    out += generators_lines(res, verbose, width)
    out += candidate_lines(cands, width)
    if unc and not cands:
        out.append(_wrap(f"Open: {unc}.", "", width))
    if fixing:
        out += reduction_hint_lines(res, width)
    return out


def global_lines(res, width=None):
    """The global analysis of detect(mode="global"): the count of the values with the same output and the maps. Not
    part of result_lines, whose callers in host languages print the discrete symmetries themselves."""
    info = (res.get("info") or {}).get("discrete")
    if not info:
        return []
    width = _width(width)
    if info.get("unsupported"):
        return ["", _wrap(f"Global: not analyzed, {info['unsupported']}", "", width)]
    k = info.get("count")
    dom = sorted({c["in_domain"] for c in info.get("counts") or [] if c.get("in_domain") is not None})
    route = (info.get("certificate") or {}).get("route")
    order = (
        f"{route['experiments']} experiments, order {max(route['orders'])}" if route else f"order {info.get('order')}"
    )
    head = (
        (f"{k} over the algebraic closure" if k is not None else "no finite count")
        + (f", {' or '.join(map(str, dom))} in the domain" if dom else "")
        + f" ({order}"
        + (f", gap order {info['gap_order']}" if info.get("gap_order") else "")
        + (", stable)" if info.get("order_stable") else ")")
    )
    where = " of the reduced model" if info.get("reduced") else ""
    out = [
        "",
        f"Global: values{where} with the output of a generic one, counted at random points",
        _wrap(head, "  ", width),
    ]
    cert = info.get("certificate") or {}
    if k is not None:
        cb = cert.get("count_bound")
        text = (
            f"exactly {k} values at a generic point, proven"
            if cert.get("level") == "exact"
            else f"at most {k} values at a generic point, error bound {cb:.3g}"
            if cb is not None
            else f"{k} values modulo a prime at a random point, without an error bound"
            + (f" ({cert['count_bound_why']})" if cert.get("count_bound_why") else "")
        )
        out.append(_wrap(text, "  ", width))
        for pr in cert.get("premises") or []:
            out.append(_wrap(f"under the premise: {pr['text']}", "  ", width))
    if route:
        out.append(
            _wrap(
                "counted on experiments with shared parameters and free starts; no rational first "
                "integral, proven at one point of the parameters",
                "  ",
                width,
            )
        )
    pin = cert.get("pinned") or {}
    if not route and pin.get("count_bound") is not None:
        rel = pin.get("relation") or {}
        some = [f for f in pin["functions"] if f in (rel.get("checks") or {})] if pin.get("relation_bound") else []
        out.append(
            _wrap(
                f"counted on {len(pin['functions'])} functions proven in the field of the output "
                f"coefficients and the output coefficients up to order {max(pin['orders'].values())}"
                + (
                    f"; {len(some)} of the functions are coefficients of a relation of {rel.get('terms')} "
                    "terms, verified at random points"
                    if some
                    else ""
                ),
                "  ",
                width,
            )
        )
    for i, s in enumerate(res.get("discrete_symmetries") or [], 1):
        pd = s.get("preserves_domain")
        side = (
            "maps the domain into itself"
            if pd is True
            else "leaves the domain"
            if pd is False
            else "in the domain where " + ", ".join(s.get("domain_conditions") or [])
        )
        m = ", ".join(f"{a} -> {b}" for a, b in s["map"].items())
        out.append(_wrap(f"sigma{i} ({s['level']}): {m}; {side}", "  ", width))
    if info.get("fundamental_domain"):
        out.append(_wrap("fundamental domain: " + ", ".join(info["fundamental_domain"]), "  ", width))
    return out


def candidate_lines(cands, width=None):
    """The directions of the stacked rows that are not proven by the rule of the switches."""
    if not cands:
        return []
    width = _width(width)
    out = ["Candidates, not proven (info['switching']['candidates']):"]
    for c in cands:
        gen = c.get("generator")
        text = (
            ", ".join(f"ξ({k}) = {v}" for k, v in gen.items())
            if gen
            else "support " + ", ".join(c.get("support") or [])
        )
        out.append(_wrap(text, "  ", width))
    return out


def summary_lines(res, verbose=False, width=None):
    """The detection report: header, computation details and result."""
    info = res["info"]
    s = info.get("settings") or {}
    is_obs = res["method"] == "observability"
    eng = {
        "modular": "modular (GF(p) + CRT)",
        "symbolic": "symbolic (pure sympy)",
        "integer-kernel": "integer kernel (exact)",
    }.get(info.get("engine"), str(info.get("engine")))
    bar = "-" * 60
    out = [bar, f"detect  |  {'observability' if is_obs else 'scalings only'}   engine: {eng}", bar]
    comp = []
    if is_obs and info.get("lie_order_used") is not None:
        drv = info.get("lie_order_driver")
        comp.append(
            f"Lie order {info['lie_order_used']} (gap order {info.get('gap_order_used') or 0})"
            + (f", set by condition {drv + 1}" if drv is not None else "")
        )
    if is_obs and info.get("rank_proven") is not None:
        comp.append(f"rank: proven ({info['rank_proven']} directions, {info.get('rank_proof')})")
    elif is_obs and info.get("rank_fields") is not None:
        b = info.get("rank_fields_bound") or {}
        comp.append(
            (
                f"rank: verified ({info['rank_fields']} directions, invariant fields at random points, "
                f"probability of a wrong pass at most {b['probability']:.1e})"
            )
            if b.get("probability") is not None
            else f"rank: lower bound ({info['rank_fields']} directions, invariant fields at random points "
            "without an error bound)"
        )
    elif is_obs and info.get("lie_plateau") is not None:
        if info.get("lie_certified"):
            ob = info.get("order_bound")
            comp.append(
                "saturation: certified (every segment at the rank bound of the invariant space"
                + (
                    ""
                    if ob == 0
                    else f"; sufficient except with probability at most {ob:.1e}"
                    if ob is not None
                    else "; the random points of the certificate have no error bound"
                    + (f": {info['order_bound_why']}" if info.get("order_bound_why") else "")
                )
                + ")"
            )
        elif info.get("lie_uncertified"):
            comp.append(
                "saturation: certified except condition "
                + ", ".join(str(c + 1) for c in info["lie_uncertified"])
                + " (rank bound not reached)"
            )
        else:
            comp.append(f"saturation: provisional (plateau {info['lie_plateau']}, no rank bound reached)")
    gs = info.get("gauge_suggestion")
    if is_obs and res.get("gauge") is None and gs:
        comp.append(
            f"gauge: fixing {', '.join(gs['gauge'])} leaves the general directions on "
            f"{', '.join(map(str, gs['sizes']))} coordinates"
            + (
                f" ({', '.join(gs['plain'])}: up to {max(gs['plain_sizes'])})"
                if max(gs["plain_sizes"] or [0]) > max(gs["sizes"] or [0])
                else ""
            )
            + "; gauge='auto' takes it"
        )
    if info.get("conditions") and info["conditions"] > 1:
        comp.append(
            f"{plural(info['conditions'], 'condition', 'conditions')}, "
            f"{plural(info['segments'], 'segment', 'segments')}"
        )
    sel = info.get("selection")
    if sel:
        comp.append(
            f"selection: {len(sel['kept'])} of {sel['conditions']} conditions analyzed, each direction proven "
            "on the others (info['selection'])"
        )
    sw = info.get("switching")
    if sw:
        comp.append(
            "switches: "
            + ", ".join(
                [plural(len(sw["surfaces"]), "surface", "surfaces"), plural(len(sw["regimes"]), "regime", "regimes")]
                + (
                    [plural(len(sw["excluded"]), "excluded sign pattern", "excluded sign patterns")]
                    if sw.get("excluded")
                    else []
                )
            )
            + " (info['switching']); a direction is free only where it is "
            "free in every allowed regime, from any point of a switching surface"
        )
    if info.get("zero_states"):
        comp.append(
            f"states at zero: {', '.join(info['zero_states'])} start at zero and every regime keeps them "
            "there, so the analysis runs without them (info['zero_states'])"
        )
    for lim in info.get("limits") or []:
        comp.append(f"stopped: {lim}")
    if info.get("errors"):
        comp.append(
            f"errors: {plural(len(info['errors']), 'exception', 'exceptions')} turned into failed "
            "routes (info['errors'])"
        )
    for b in info.get("branches") or []:
        comp.append(f"branch: {b}")
    keys = ["reduce_cq", "equilibrate", "reconstruct"] + (["verify", "engine", "degree_cap"] if verbose else [])
    keys = [k for k in keys if s.get(k) is not None] if is_obs else []
    if keys:
        comp.append("settings: " + ", ".join(f"{k}={s[k]}" for k in keys))
    v = info.get("verification")
    if isinstance(v, dict):
        if v.get("ok") is True:
            comp.append(f"saturation guard: PASSED ({v.get('reason')})")
        elif v.get("ok") is False:
            comp.append(f"saturation guard: FAILED ({v.get('reason')}; directions may be over-reported)")
        else:
            comp.append(f"saturation guard: inconclusive ({v.get('reason') or 'unavailable'})")
    el = info.get("seconds")
    if el is not None and el >= 0.05:
        ph = _phases(info.get("timing"))
        comp.append(f"elapsed: {el:.1f}s" + (f" ({', '.join(ph)})" if ph else ""))
    if comp:
        out.append("Computation:")
        out += ["  " + l for l in comp]
    out.append("")
    out += result_lines(res, verbose, width, fixing=True)
    return out


def _phases(stages):
    """The seconds of the rank, the reconstruction and the proofs from the cumulative stage times, where recorded."""
    at = {s.get("stage"): s.get("seconds") for s in stages or []}
    rank, rec, proof = at.get("scalings peeled"), at.get("reconstruction"), at.get("field proof")
    out = [] if rank is None else [f"rank {rank:.1f}s"]
    if rank is not None and rec is not None:
        out.append(f"reconstruction {rec - rank:.1f}s")
    if rec is not None and proof is not None:
        out.append(f"proofs {proof - rec:.1f}s")
    return out


def _pairs(names, vals, width, ind="  "):
    w = max(len(n) for n in names)
    out = []
    for n, v in zip(names, vals):
        lead = f"{ind}{n.ljust(w)} = "
        out.append(textwrap.fill(str(v), width=max(30, width), initial_indent=lead, subsequent_indent=" " * len(lead)))
    return out


def partial_labels(x):
    """Labels of the removed directions whose section covers only part of the domain."""
    return [
        lab
        for b in x.get("blocks") or []
        if b.get("coverage") == "partial" and b.get("status") == "reduced"
        for lab in b.get("labels") or []
    ]


def _domain(x):
    """The declared domain of the reduction, as named in the reports."""
    return "positive orthant" if (x.get("settings") or {}).get("positive", True) is True else "declared domain"


def red_verdict(x):
    """One line on the number of directions removed by the reduction and the directions with a partial section."""
    domain = _domain(x)
    n_dir = len(x["removed"]) + len(x["remaining"])
    part = partial_labels(x)
    dep = x.get("dependent") or []
    return (
        f"Reduced {len(x['removed'])} of {n_dir} direction{'' if n_dir == 1 else 's'}"
        + (f"  ({', '.join(x['remaining'])} remaining)" if x["remaining"] else "")
        + (f"; {', '.join(dep)} {'depends' if len(dep) == 1 else 'depend'} on the others" if dep else "")
        + (f"; the section of {', '.join(part)} covers only part of the {domain}" if part else "")
        + (
            "; the closed loop does not confirm it"
            if ((x.get("checks") or {}).get("loop") or {}).get("ok") is False
            else ""
        )
        + "."
    )


def red_chart_lines(x, width):
    """Report lines of the non-identity trafo entries and the invariants."""
    domain = _domain(x)
    out = []
    tr = x.get("trafo") or {}
    nonid = {k: v for k, v in tr.items() if v != k}
    if nonid:
        out += ["", "Trafo (non-identity entries)"] + _pairs(list(nonid), list(nonid.values()), width)
    fresh, dom = {}, {}
    for b in x["blocks"]:
        if not b["weighted"] and b.get("new_parameters"):
            fresh.update(b["new_parameters"])
        dom.update(b.get("solved_domain") or {})
    if fresh:
        real = [dom.get(k) == "real" for k in fresh]
        out += ["", "Invariants:"] + _pairs(
            # a resting state that keeps the name of the coordinate
            [f"{k} (new)" if k in tr else k for k in fresh],
            [v + ("        [real-valued]" if r else "") for v, r in zip(fresh.values(), real)],
            width,
        )
        if any(real):
            out.append(f"  [real-valued] takes both signs on the {domain}; fit it linearly, not on a log scale")
    for b in x["blocks"]:
        given = b.get("implicit_parameters") or {}
        if given:
            one = len(given) == 1
            out += ["", f"{', '.join(given)} > 0 {'is' if one else 'are'} fixed by the value{'' if one else 's'} of"]
            out += [textwrap.fill(v, width, initial_indent="  ", subsequent_indent="    ") for v in given.values()]
    return out


DETAIL_CALL = "summary(detailed=True)"


def _section_rows(x):
    rows = []
    for b in x["blocks"]:
        if b["status"] != "reduced":
            continue
        if b.get("section"):
            what = ", ".join(b["section"])
        elif b.get("transversal"):
            pins = b.get("pins") or {}
            what = ", ".join(f"{t} = {pins.get(t, '1')}" for t in b["transversal"])
        else:
            continue
        rows.append(("{" + ", ".join(b["labels"]) + "}", what, b))
    return rows


def _section_reason(b, what, domain):
    labs = ", ".join(b["labels"])
    moved = ", ".join(b.get("support") or [])
    if b["weighted"]:
        t = ", ".join(b.get("transversal") or [])
        return [
            f"{labs} rescales {moved}: along an orbit each is multiplied by a power of one "
            f"factor λ > 0, and {t} by a nonzero power. {what} therefore holds at exactly one λ."
        ]
    out = [f"{labs} moves {moved}. Constant along each orbit:"]
    inv = b.get("new_parameters") or {}
    out += [("  ", k, v) for k, v in inv.items()]
    if b.get("stage") == "resting fluxes":
        out.append(
            f"The output is that of a resting state, and the balances are linear in the coordinates that {labs} "
            f"moves. Those with one resting state form a convex set, which is one orbit. The section takes the one "
            f"point where each flux is a fixed combination of the held ones, so every "
            f"entry is positive on the {domain}."
        )
        return out
    if b.get("stage") == "weighted sums":
        t = ", ".join(b.get("transversal") or [])
        out += [("  ", "", v) for v in (b.get("implicit_parameters") or {}).values()]
        out.append(
            f"With the ratios fixed the sums are linear in {t}, so an orbit is the convex set of the positive values "
            f"with the given sums. It holds exactly one point where each of {t} is a product of powers of "
            f"{', '.join(b.get('implicit_parameters') or {})}, with the coefficients of the sums as exponents."
        )
        return out
    if b.get("stage") == "linear flow":
        pins, dom = b.get("pins") or {}, b.get("solved_domain") or {}
        logs = [c for c in b.get("support") or [] if pins.get(c) == "1" or dom.get(pins.get(c, c)) == "positive"]
        t = ", ".join(b.get("transversal") or [])
        coords = f", taking the logarithm of {', '.join(logs)}," if logs else ""
        out.append(
            f"In the moved coordinates{coords} every component of {labs} depends only on coordinates "
            f"that {labs} does not move, so each orbit is an affine subspace on which every moved "
            f"coordinate takes every real value. The components on {t} form a minor of one sign on the "
            f"{domain}, so {what} holds at exactly one point of every orbit."
        )
        return out
    sec = set(b.get("section") or [])
    pins = b.get("pins") or {}
    pt = {k: v for k, v in pins.items() if f"{k} = {v}" not in sec}
    real = [k for k, v in (b.get("solved_domain") or {}).items() if v == "real"]
    if b.get("face"):
        out.append(
            f"A section that sets coordinates to 0 is preferred: each other coordinate then "
            f"becomes one of the invariants. With {what} the invariants give"
        )
    elif b.get("section") and b.get("injective") and len(b.get("transversal") or []) > 1:
        out.append(
            f"Setting coordinates to 0 gives no point with all others positive on every orbit. "
            f"The invariants determine each point with {what}, and two points of one orbit "
            f"have the same invariants, so the orbit meets {what} at most once. With {what} "
            f"the invariants give"
        )
    elif b.get("section") and (len(b.get("transversal") or []) > 1 or not b.get("section_monotone")):
        out.append(
            f"Setting coordinates to 0 gives no point with all others positive on every orbit. "
            f"That each orbit meets {what} at most once is not proven. With {what} the invariants "
            f"give"
        )
    elif b.get("section"):
        out.append(
            f"Setting coordinates to 0 gives no point with all others positive on every orbit. "
            f"The ratio of the two sides of {what} changes in one direction only along "
            f"each orbit ({labs} applied to the logarithm has a fixed sign), so the orbit meets "
            f"{what} at most once. With {what} the invariants give"
        )
    else:
        out.append(
            f"Neither setting coordinates to 0 nor a ratio of them gives a section. With {what} the invariants give"
        )
    out += [("  ", k, v) for k, v in pt.items()]
    if b.get("reach"):
        indep = f"{labs} vanishes nowhere" if len(b["labels"]) == 1 else f"{labs} are independent at every point"
        out.append(
            "The points with given invariants are one orbit: they are the graph of these values "
            f"over a connected set of {', '.join(b.get('transversal') or [])}, and {indep}."
        )
    if b.get("coverage") == "partial" and b.get("sign_conditions"):
        out.append(
            f"These values are positive where {', '.join(b['sign_conditions'])}; an orbit on which "
            f"they are not may not reach {what} inside the {domain}, and the trafo does not "
            f"represent it."
        )
    elif b.get("coverage") == "partial" and real:
        out.append(
            f"These values are certified positive where {', '.join(real)} > 0; an orbit with other "
            f"values of {', '.join(real)} may not reach {what} inside the {domain}, and the trafo "
            f"does not represent it."
        )
    elif b.get("coverage") == "partial":
        out.append(
            f"These values are not certified positive for all values of the invariants; an orbit "
            f"may not reach {what} inside the {domain}, and the trafo does not represent it."
        )
    elif b.get("unproven"):
        out.append(
            f"The invariants determine these values uniquely, and they are positive for all "
            f"values of the invariants. That every orbit in the {domain} has exactly one such "
            f"point rests on the claims listed as unproven."
        )
    elif b.get("face"):
        out.append(
            f"The invariants determine these values uniquely, and they are positive for all "
            f"values of the invariants. So every orbit in the {domain} approaches exactly one "
            f"point with {what}, where the model is continuous, and that point gives the output "
            f"of the orbit."
        )
        if b.get("face_level") == "checked":
            out.append("The resting state there is checked at random points, without an error bound.")
    else:
        out.append(
            f"The invariants determine these values uniquely, and they are positive for all "
            f"values of the invariants. So every orbit in the {domain} contains "
            f"exactly one point with {what}."
        )
    if "square root" in (b.get("gauge_note") or ""):
        out.append("Of the two roots, the positive one is taken.")
    return out


def red_section_lines(x, width, detailed=False, detail_call=DETAIL_CALL):
    """Report lines of the section of each reduced block; with `detailed`, the reason for the choice of the section."""
    domain = _domain(x)
    rows = _section_rows(x)
    if not rows:
        return []
    if not detailed:
        w = max(len(r[0]) for r in rows)
        out = ["", "Sections:"] + [f"  {r[0].ljust(w)}  {r[1]}" for r in rows]
        if detail_call:
            out.append(f"  {detail_call} explains each section.")
        return out
    ind = "    "
    out = [
        "",
        "Sections",
        textwrap.fill(
            "A direction is removed by choosing one point on each orbit. The invariants are "
            "constant along an orbit and become the new parameters; the section is the equation that "
            "picks the point.",
            width=max(40, width),
            initial_indent="  ",
            subsequent_indent="  ",
        ),
    ]
    for lab, what, b in rows:
        out += ["", f"  {lab}  {what}"]
        pend = []
        for item in _section_reason(b, what, domain) + [None]:
            if isinstance(item, tuple):
                pend.append(item)
                continue
            if pend:
                out += _pairs([p[1] for p in pend], [p[2] for p in pend], width, ind + "  ")
                pend = []
            if item is not None:
                out.append(textwrap.fill(item, width=max(40, width), initial_indent=ind, subsequent_indent=ind))
    return out


def red_zero_lines(x):
    """Report lines of the coordinates that can be zero, with the conditions, and of the undecided ones."""
    v = x.get("zero_compatibility") or []
    if not v:
        return []
    open_f = [not r["certain"] and r["verdict"] != "no" for r in v]
    hit = [i for i, r in enumerate(v) if not open_f[i] and r["verdict"] in ("yes", "if")]

    def parts(ix):
        return {p for i in ix for p in v[i]["coordinates"].split(", ")}

    undecided = parts([i for i, r in enumerate(v) if open_f[i] or r["verdict"] == "unknown"]) - parts(hit)
    if not hit and not undecided:
        return []
    out = ["", "Zero limits"]
    w = max([len(v[i]["coordinates"]) for i in hit] + [0])
    for i in hit:
        r = v[i]
        txt = ("everywhere" if r["verdict"] == "yes" else f"where  {r['condition']}") + (
            ", in the limit" if r.get("limit") else ""
        )
        out.append(f"  {r['coordinates'].ljust(w)} = 0   {txt}")
    if undecided:
        out.append("  undecided: " + ", ".join(sorted(undecided)))
    return out


def _level_lines(x, width):
    """Lines on the removed directions based on a verified closed form and on failed checks."""
    out = []
    for lev, what in (
        ("verified", "a verified closed form, checked modulo a prime with an error bound, not proven"),
        ("checked", "a closed form checked modulo a prime without an error bound"),
    ):
        labs = [
            l
            for b in x.get("blocks") or []
            if b.get("generator_level", b.get("level")) == lev and b["status"] in ("reduced", "fixed")
            for l in b["labels"]
        ]
        if labs:
            out.append(_wrap(f"The section of {', '.join(labs)} rests on {what}.", "", width))
    for b in x.get("blocks") or []:
        if b.get("unproven") and b["status"] in ("reduced", "fixed"):
            out.append(
                _wrap(f"{{{', '.join(b['labels'])}}} leaves unproven: " + "; ".join(b["unproven"]) + ".", "", width)
            )
    ck = x.get("checks") or {}
    if ck.get("failed"):
        out.append(_wrap("Check failed over Q: " + "; ".join(ck["failed"]) + ".", "", width))
    lp = ck.get("loop")
    if isinstance(lp, dict) and lp.get("directions") is None and lp.get("reason"):
        out.append(_wrap(f"Closed loop: {lp.get('reason')}.", "", width))
    elif isinstance(lp, dict) and not lp.get("ok"):
        out.append(
            _wrap(
                f"Closed loop: the reduced model has {plural(lp['directions'], 'direction', 'directions')}, "
                f"{lp['expected']} expected (rank {lp['rank']} / {lp['dim']}, {lp['rank_status']})"
                + (f"; {lp['reason']}" if lp.get("reason") else "")
                + ".",
                "",
                width,
            )
        )
    return out


def reduction_lines(x, width=None, detail_call=DETAIL_CALL):
    """Report lines of the reduction result."""
    x, width = report_view(x), _width(width)
    if not x["removed"] and not x["remaining"]:
        return ["Nothing to reduce."] + branch_lines(x, width)
    out = (
        [red_verdict(x)]
        + _level_lines(x, width)
        + red_chart_lines(x, width)
        + red_section_lines(x, width, detail_call=detail_call)
        + red_input_lines(x, width)
        + red_zero_lines(x)
        + branch_lines(x, width)
    )
    for b in x["blocks"]:
        if b["status"] in ("reduced", "fixed"):
            continue
        out.append("")
        out.append(
            "Not reduced: "
            + ", ".join(b["labels"])
            + (" | invariants: " + ", ".join(b["invariants"]) if b.get("invariants") else "")
        )
        if b.get("reason"):
            out.append(_wrap(f"{b['reason']}.", "  ", width))
        if b.get("split"):
            sp = b["split"]
            out.append(
                f"  split orbits: {', '.join(sp['positive'])} where {sp['invariant']} > 0, "
                f"{', '.join(sp['negative'])} where it is < 0"
            )
    return out


def red_input_lines(x, width=None):
    """For each reduced block absorbed by unknown inputs: the inputs, the proof and the condition of the section."""
    groups = {}
    for b in x.get("blocks") or []:
        ui = b.get("inputs")
        if not ui or b.get("status") != "reduced":
            continue
        proof = ui["proof"] if isinstance(ui["proof"], str) else " and ".join(ui["proof"])
        how = {
            "inversion": "solved from the derivatives of the observables",
            "lift": "changed along a pointwise lift",
            "inversion and lift": "solved from the observables or changed along a lift",
        }.get(proof, proof)
        groups.setdefault((", ".join(ui["absorb"]), how, ui["condition"]), []).extend(b["labels"])
    out = [_wrap(f"{{{', '.join(labs)}}}  {w} {how}: {cond}.", "  ", width) for (w, how, cond), labs in groups.items()]
    return ["", "Unknown inputs:"] + out if out else []


def branch_lines(x, width=None):
    """The branches of a discrete symmetry: per side of the fixed set the coordinate solved for, with the chosen side
    marked; the boundary once."""
    d = x.get("discrete") or {}
    bs = d.get("branches") or []
    if not bs:
        return [_wrap(f"Branches: none, {d['why']}.", "", width)] if d.get("why") and d.get("symmetries") else []
    chosen = (d.get("branch") or {}).get("branch")
    out = ["", "Branches (sides of the fixed set of the discrete symmetry):"]
    for b in bs:
        ((dl, dv),) = b["new_parameters"].items()
        ((xk, xv),) = b["solved"].items()
        mark = "  [trafo]" if b["branch"] == chosen else ""
        claims = "" if not b["unproven"] else "; unproven: " + ", ".join(u.split(":")[0] for u in b["unproven"])
        out.append(_wrap(f"{b['branch']}: {xk} = {xv}, {dl} = {dv} > 0{claims}{mark}", "  ", width))
    out.append(
        _wrap(
            "boundary: "
            + ", ".join(bs[0]["boundary"])
            + ("" if chosen else "; reduce(branch=...) takes one as the trafo"),
            "  ",
            width,
        )
    )
    return out


def _verbose_family_lines(fam, ind, width):
    """The possible choices, the matroid rows and the gauge note of a block."""

    def wrap(lead, items, sep=", "):
        return textwrap.fill(
            lead + sep.join(items), width=max(40, width), initial_indent=ind, subsequent_indent=ind + " " * len(lead)
        )

    out = []
    if fam.get("choices") is not None:
        out.append(wrap("choices  ", ["{" + ",".join(T) + "}" for T in fam["choices"]]))
    for r in fam.get("matroid") or []:
        out.append(wrap("pick one of  ", list(r)))
    if fam.get("gauge_note") is not None:
        out.append(wrap("gauge  ", [str(fam["gauge_note"])], sep=" "))
    return out


def reduction_summary_lines(x, verbose=False, width=None, detailed=False, detail_call=DETAIL_CALL):
    """The reduction report: header, verdict, trafo, sections and one entry per block."""
    x, width = report_view(x), _width(width)
    bar = "-" * 60
    n_dir = len(x["removed"]) + len(x["remaining"])
    out = [bar, f"reduce  |  directions: {n_dir}", bar]
    if not n_dir:
        return out + ["Nothing to reduce."]
    out += (
        [red_verdict(x)]
        + red_chart_lines(x, width)
        + red_section_lines(x, width, detailed=detailed, detail_call=detail_call)
        + red_input_lines(x, width)
        + red_zero_lines(x)
    )
    out += ["", "Blocks"]
    rows = []
    for b in x["blocks"]:
        fam = b if b["status"] == "reduced" else {}
        kind = b.get("kind") or "general"
        gauge = []
        if b.get("removed_by_fixed"):
            k = b["removed_by_fixed"]
            gauge.append(
                f"fixed removed {k} direction{'' if k == 1 else 's'}"
                + (f" (redundant: {', '.join(b['redundant_fixed'])})" if b.get("redundant_fixed") else "")
            )
        if b.get("section"):
            gauge.append(", ".join(b["section"]))
        elif b.get("transversal"):
            pins = b.get("pins") or {}
            gauge.append(", ".join(f"{t} = {pins.get(t, '1')}" for t in b["transversal"]))
        if fam.get("choices") is not None:
            n = len(fam["choices"])
            if b.get("transversal") and not b.get("section"):
                gauge[-1] += f" (one of {n} choices)" if n > 1 else " (the only choice)"
            else:
                gauge.append(f"{n} choice{'' if n == 1 else 's'}")
        elif fam.get("matroid") is not None:
            gauge.append(f"matroid of {len(fam['matroid'])} row{'' if len(fam['matroid']) == 1 else 's'}")
        full = b["status"] not in ("reduced", "fixed") or verbose
        st = b.get("stage")
        head = f"{kind}, {b['status']}" + (f" [{st}]" if st and st not in ("transversal", "fixed", "none") else "")
        ind = "      "
        more = []
        if b.get("module_combos"):
            more.append(ind + "module reduction  " + ";  ".join(b["module_combos"]))
        if b.get("invariants") and full:
            more.append(ind + "invariants  " + ", ".join(b["invariants"]))
        if b.get("reason"):
            more.append(
                textwrap.fill(
                    "reason  " + b["reason"],
                    width=max(40, width),
                    initial_indent=ind,
                    subsequent_indent=ind + "        ",
                )
            )
        if verbose:
            more += _verbose_family_lines(fam, ind, width)
        rows.append(("{" + ", ".join(b["labels"]) + "}", head, ", ".join(gauge), more))
    if rows:
        wl = max(len(r[0]) for r in rows)
        wh = max(len(r[1]) for r in rows)
    for lab, head, gauge, more in rows:
        out.append((f"  {lab.ljust(wl)}  {head.ljust(wh)}" + (f"  | {gauge}" if gauge else "")).rstrip())
        out += more
    if x["remaining"]:
        out += [
            "",
            textwrap.fill(
                f"Remaining: {', '.join(x['remaining'])} | options: a structural "
                "assumption, a separating experiment, or prediction profiles.",
                width=max(40, width),
            ),
        ]
    if x.get("fixed"):
        out += ["", "fixed coordinates stay identity entries; keep passing fixed= to downstream calls."]
    return out
