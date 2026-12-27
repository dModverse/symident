"""Saturation of the Lie and gap orders at a generic base point, with cross-prime checks."""

import time

import numpy as np

from .. import session, state
from ..errors import ROUTE_FAILS, swallow
from ..gfp import PRIMES, Pool, null_residues, random_point
from .fields import rank_of, rank_score


def _ok(r):
    return r is not None and bool(r.get("ok"))


def _next_order(rk, nt, nt_end, need, cols):
    """The Lie order of the next rank profile after `nt`: the order at which the ranks `rk` reach `cols` at the rate of
    the last orders, plus the plateau and a margin, at most four times `nt`; twice `nt` without a rate."""
    top = 2 * nt
    if cols:
        back = max(1, min(8, nt // 4))
        rate = (int(rk[nt]) - int(rk[nt - back])) / back
        if rate > 0:
            est = nt + (int(cols) - int(rk[nt])) / rate
            top = min(4 * nt, max(nt + need + 2, int(1.05 * est) + need + 4))
    return min(nt_end, top)


def saturate_certify(
    kcall,
    n_leaves,
    nz,
    max_m=0,
    *,
    warm,
    set_caps,
    probe_block=1,
    block_call=None,
    budget=None,
    block_map=None,
    nt_min=0,
    nt_min_block=None,
    prep=None,
    rank_cap=None,
    block_profile=None,
    checks=True,
    longest_first=False,
    stacked_profile=None,
):
    """Saturated reference rank after raising the Lie and gap orders, or None without a usable point; `longest_first`
    scans the blocks of the highest known orders first, for blocks without shared state; `stacked_profile` returns the
    rank per Lie order of the stacked rows from one jet."""
    if rank_cap is None:
        rank_cap = nz
    block_call = block_call or []
    nt_min = int(nt_min) if nt_min is not None else 0
    P = PRIMES[0]
    pool = Pool()
    point0 = pool(np.arange(1, n_leaves + 1))
    pool_next = n_leaves + 1

    plateau_need = max(1, int(state.env_value("LIEPLATEAU", "3")))
    bo = state.env_value("LIEPLATEAU_BLOCK")
    try:
        block_override = int(bo) if bo is not None else None
    except ValueError:
        block_override = None
    lie_diag = state.env("LIEDIAG")
    timing = state.env("TIMING")
    per_block = len(block_call) > 1 and (block_override is None or block_override > 0)
    use_budget = per_block or len(block_call) == 1
    # the codimension budget shortens the plateau the scan waits for and certifies nothing: lower rows can
    # vanish at the point
    if block_override is not None and block_override > 0:
        need_used = block_override
    elif not use_budget or budget is None:
        need_used = plateau_need
    else:
        need_used = min(plateau_need, budget + 1)

    def scan_nt(call1, point, Mtot, frm, need, label, lo0=0, prof1=None, rel=0.0):
        lo0 = int(lo0)
        need0 = need
        if prof1 is not None and Mtot == 0 and not _ok(prof1(point, P, 1)):
            # a chain with a moving boundary has no profile; the orders are scanned
            prof1 = None
        if prof1 is not None and Mtot == 0:
            nt_end = nz + 2 + lo0
            nt_try = min(nt_end, max(16, frm + need + 1, lo0 + need + 2))
            while True:
                pr = prof1(point, P, nt_try)
                if not _ok(pr):
                    return None
                rk = [int(x) for x in np.atleast_1d(pr["ranks"])]
                Nt = max(1, frm)
                prev, flat, grew, stop = -1, 0, Nt, False
                while Nt <= nt_try:
                    if rk[Nt] == prev:
                        if Nt > lo0:
                            flat += 1
                    else:
                        grew = Nt
                        if rel:
                            # a plateau of consecutive orders, growing with the order the rank last rose at
                            flat = 0
                    need = max(need0, int(rel * grew))
                    if rk[Nt] >= nz or (flat >= need and Nt >= 2) or Nt > nz + 1 + lo0:
                        stop = True
                        break
                    prev = rk[Nt]
                    Nt += 1
                if stop:
                    break
                nt_try = _next_order(rk, nt_try, nt_end, need, pr.get("cols"))
            res = call1(point, P, Nt, Mtot)
            if not _ok(res):
                return None
            if lie_diag:
                print(
                    f"[liediag] {label} Mtot={Mtot} ranks from Lie order {max(1, frm)}: "
                    f"{','.join(str(x) for x in rk[max(1, frm) : Nt + 1])} (nz={nz}, profile to {nt_try})"
                )
            return {"res": res, "Nt": Nt, "grew": grew, "ranks": rk}
        if frm > 1 and frm > lo0:
            # the higher order first: the kernel of the lower one reads the rows of the higher one
            hi = call1(point, P, frm + need, Mtot)
            lo = call1(point, P, frm, Mtot)
            if not _ok(lo):
                return None
            if not _ok(hi):
                return None
            if rank_score(lo) == rank_score(hi):
                if lie_diag:
                    print(
                        f"[liediag] {label} Mtot={Mtot} rank {lo['rank']} flat over Lie order "
                        f"{frm}-{frm + need} (nz={nz})"
                    )
                return {"res": hi, "Nt": frm + need, "grew": frm}
        if Mtot > 0 and frm > 1:
            memo = {}

            def at(o):
                if o not in memo:
                    memo[o] = call1(point, P, o, Mtot)
                return memo[o]

            def sc1(r):
                return rank_score(r) if _ok(r) else None

            cap = nz + 1 + lo0
            x, step = max(1, frm), need
            while True:
                b = at(min(cap, x + need))
                a = at(x)
                if sc1(a) is None or sc1(b) is None:
                    return None
                if sc1(a) == sc1(b) or rank_of(b) >= nz or x + need >= cap:
                    break
                x = min(cap, x + step)
                step *= 2
            top = sc1(b)
            hi, lo = min(cap, x + need), max(1, frm)
            while lo < hi:
                mid = (lo + hi) // 2
                if sc1(at(mid)) == top:
                    hi = mid
                else:
                    lo = mid + 1
            grew = hi
            Nt = min(cap, grew + need)
            if lie_diag:
                print(
                    f"[liediag] {label} Mtot={Mtot} galloped from {frm} to order {grew} in {len(memo)} calls (nz={nz})"
                )
            return {"res": at(Nt), "Nt": Nt, "grew": grew}
        Nt = max(1, frm)
        prev, flat, grew = -1, 0, Nt
        res, ranks = None, []
        while True:
            r = call1(point, P, Nt, Mtot)
            if not _ok(r):
                return None
            res = r
            ranks.append(int(rank_of(r)))
            if rank_score(r) == prev:
                if Nt > lo0:
                    flat += 1
            else:
                grew = Nt
            if rank_of(r) >= nz or (flat >= need and Nt >= 2) or Nt > nz + 1 + lo0:
                break
            prev = rank_score(r)
            Nt += 1
        if lie_diag:
            print(
                f"[liediag] {label} Mtot={Mtot} ranks from Lie order {max(1, frm)}: "
                f"{','.join(map(str, ranks))} (nz={nz})"
            )
        return {"res": res, "Nt": Nt, "grew": grew}

    def lo_of(bi):
        return nt_min if nt_min_block is None else int(nt_min_block[bi])

    def prof_of(bi):
        return block_profile[bi] if block_profile is not None and len(block_profile) == len(block_call) else None

    def saturate_nt(point, Mtot, from_orders=None):
        if prep is not None:
            point = prep(point)
            if point is None:
                return None
        if not per_block:
            # the stacked rows of many conditions stall and rise again: the plateau grows with the order
            sb = scan_nt(
                kcall,
                point,
                Mtot,
                1,
                need_used,
                "stacked",
                nt_min,
                stacked_profile,
                rel=float(state.env_value("STACKEDPLATEAU", "0.5")) if stacked_profile is not None else 0.0,
            )
            if sb is not None:
                sb["point"] = point
            return sb
        orders = [0] * len(block_call)
        Nt, driver, block_ranks = 1, 0, None
        t_scan = time.monotonic()
        if block_map is not None:

            def one(bi):
                known = from_orders is not None and len(from_orders) == len(block_call)
                frm = max(1, int(from_orders[bi])) if known else 1
                return scan_nt(block_call[bi], point, Mtot, frm, need_used, f"block {bi + 1}", lo_of(bi), prof_of(bi))

            # the blocks of the highest known orders first, so that the longest scans do not start last
            nb = len(block_call)
            idx = list(range(nb))
            if longest_first and from_orders is not None and len(from_orders) == nb:
                idx.sort(key=lambda bi: -int(from_orders[bi]))
            got = block_map(one, idx)
            sbs = [None] * nb
            for bi, sb in zip(idx, got):
                sbs[bi] = sb
            if any(s is None for s in sbs):
                return None
            orders = [int(s["grew"]) for s in sbs]
            Nt = max([1] + orders)
            driver = int(np.argmax(orders))
            block_ranks = [s.get("ranks") for s in sbs]
        else:
            for bi in range(len(block_call)):
                sb = scan_nt(block_call[bi], point, Mtot, Nt, need_used, f"block {bi + 1}", lo_of(bi), prof_of(bi))
                if sb is None:
                    return None
                orders[bi] = sb["grew"]
                if sb["grew"] > Nt:
                    Nt, driver = sb["grew"], bi
        first = Mtot == 0 and from_orders is None
        t_caps = time.monotonic()
        set_caps(orders, point, Mtot, first)
        t_call = time.monotonic()
        r = kcall(point, P, Nt, Mtot)
        if timing:
            print(
                f"[sat] Mtot {Mtot}: scans {t_caps - t_scan:.1f}s, caps {t_call - t_caps:.1f}s, "
                f"call {time.monotonic() - t_call:.1f}s; orders {min(orders)}-{max(orders)}"
            )
        if not _ok(r):
            return None
        if lie_diag:
            print(f"[liediag] block Lie orders: {','.join(map(str, orders))} -> stacked order {Nt}, rank {r['rank']}")
        return {
            "res": r,
            "Nt": Nt,
            "block_orders": orders,
            "block_driver": driver,
            "point": point,
            "block_ranks": block_ranks,
        }

    hint = state.get("order_hint")
    using_hint = False
    if hint is not None and block_call and len(hint.get("block_orders") or []) == len(block_call):
        using_hint = True

        def saturate_nt(point, Mtot, from_orders=None):  # noqa: F811
            if prep is not None:
                point = prep(point)
                if point is None:
                    return None
            Nt = max(1, int(hint["nt_used"]))
            r = kcall(point, P, Nt, Mtot)
            if not _ok(r):
                return None
            bo_ = list(hint["block_orders"])
            return {"res": r, "Nt": Nt, "block_orders": bo_, "block_driver": int(np.argmax(bo_)), "point": point}

    sat = None
    for attempt in range(1, 51):
        if probe_block > 1 and attempt >= 2 and (attempt - 2) % probe_block == 0:
            pts = [
                point0 if k == 0 else pool(pool_next + (k - 1) * n_leaves + np.arange(n_leaves))
                for k in range(probe_block)
            ]
            warm(pts, [P] * probe_block)
        sat = saturate_nt(point0, 0)
        if sat is not None:
            point0 = sat["point"]
            break
        point0 = pool(pool_next + np.arange(n_leaves))
        pool_next += n_leaves
    if sat is None:
        return None
    # an accepted hint fixes both orders; the checks at other primes and points still run
    hinted = False
    if using_hint and hint.get("sat_score") is not None and hint.get("Mtot") is not None:
        r = kcall(point0, P, sat["Nt"], hint["Mtot"]) if hint["Mtot"] > 0 else sat["res"]
        if timing:
            print(f"[sat] hint score {rank_score(r) if _ok(r) else '-'} of {hint['sat_score']}")
        if _ok(r) and rank_score(r) >= hint["sat_score"]:
            sat["res"], hinted = r, True
    sat_t0 = time.monotonic()

    def sat_log(what):
        if timing:
            print(f"[sat {time.monotonic() - sat_t0:7.1f}s] {what}")

    sat_log(f"scanned, Lie order {sat['Nt']}")
    nt_used, mtot_used = sat["Nt"], (int(hint["Mtot"]) if hinted else 0)
    # why the gap order stopped: "full" proves it sufficient, "plateau", "cap" and "failed" do not
    gap_stop = hint.get("gap_stop") if hinted else None

    # a gap order known from fewer conditions is a start: the rank does not fall as the order rises
    m0 = min(int(state.get("gap_start") or 0), max_m)
    if m0 > 0 and not hinted and not state.get("inner") and rank_of(sat["res"]) < rank_cap:
        sat_m = saturate_nt(point0, m0, sat.get("block_orders"))
        if sat_m is not None and rank_score(sat_m["res"]) >= rank_score(sat["res"]):
            sat_log(f"gap order {m0} from the start: Lie order {sat_m['Nt']}, score {rank_score(sat_m['res'])}")
            sat, nt_used, mtot_used = sat_m, sat_m["Nt"], m0

    if max_m > 0 and not hinted:
        while True:
            if rank_of(sat["res"]) >= rank_cap:
                gap_stop = "full"
                break
            if mtot_used >= max_m:
                gap_stop = "cap"
                break
            sat_m = saturate_nt(point0, mtot_used + 1, sat.get("block_orders"))
            if sat_m is None:
                gap_stop = "failed"
                break
            sat_log(
                f"gap order {mtot_used + 1}: Lie order {sat_m['Nt']}, score "
                f"{rank_score(sat_m['res'])} (was {rank_score(sat['res'])})"
            )
            mtot_used += 1
            if rank_score(sat_m["res"]) <= rank_score(sat["res"]):
                gap_stop = "plateau"
                break
            sat = sat_m
            nt_used = sat["Nt"]

    if sat.get("block_orders"):
        set_caps(sat["block_orders"], point0, mtot_used, None)
    mtot_rank = mtot_used
    while not hinted and rank_of(sat["res"]) < min(sat["res"]["rank"], rank_cap) and mtot_used < max_m:
        r = kcall(point0, P, nt_used, mtot_used + 1)
        if not _ok(r):
            break
        mtot_used += 1
        sat["res"] = r

    sat_log("gap order")
    if checks:
        if prep is None:
            warm([point0] * (len(PRIMES) - 1), list(PRIMES[1:]))
        rank_max = rank_score(sat["res"])
        for pj in PRIMES[1:]:
            ptj = point0 if prep is None else prep(point0, pj)
            if ptj is None:
                continue
            rj = kcall(ptj, pj, nt_used, mtot_used)
            if _ok(rj):
                rank_max = max(rank_max, rank_score(rj))
        rand_pts = [random_point(n_leaves, 1)]
        if prep is not None:
            rand_pts = [(prep(rp) if prep(rp) is not None else rp) for rp in rand_pts]
        warm(rand_pts, [P] * len(rand_pts))
        for rp in rand_pts:
            try:
                rj = kcall(rp, P, nt_used, mtot_used)
            except ROUTE_FAILS as exc:
                swallow(exc, "uniform-point rank")
                rj = None
            if _ok(rj):
                rank_max = max(rank_max, rank_score(rj))
        sat_log("cross-prime and uniform-point checks")
        tries = 0
        # the saturated point of the highest rank stands, also when the retries end short
        best = (rank_score(sat["res"]), sat, point0, nt_used)
        while rank_score(sat["res"]) < rank_max:
            tries += 1
            if tries <= 20:
                point0 = pool(pool_next + np.arange(n_leaves))
                pool_next += n_leaves
            else:
                point0 = rand_pts[0]
            sat = saturate_nt(point0, mtot_used, sat.get("block_orders"))
            if sat is None:
                return None
            point0 = sat["point"]
            nt_used = sat["Nt"]
            if rank_score(sat["res"]) > best[0]:
                best = (rank_score(sat["res"]), sat, point0, nt_used)
            for rp in rand_pts:
                try:
                    rj = kcall(rp, P, nt_used, mtot_used)
                except ROUTE_FAILS as exc:
                    swallow(exc, "uniform-point rank")
                    rj = None
                if _ok(rj):
                    rank_max = max(rank_max, rank_score(rj))
            if tries > 22:
                break
        _, sat, point0, nt_used = best
        if best[0] < rank_max:
            session.note(
                "limits",
                "rank: no saturated point reached the rank seen at another prime "
                "or point; a direction may be reported too many",
            )
    return {
        "ref": sat["res"],
        "nt_used": nt_used,
        "mtot_used": mtot_used,
        "mtot_rank": mtot_rank,
        "gap_stop": gap_stop,
        "point0": point0,
        "pool": pool,
        "pool_next": pool_next,
        "block_orders": sat.get("block_orders"),
        "block_driver": sat.get("block_driver"),
        "block_ranks": sat.get("block_ranks"),
        "budget": budget,
        "plateau": need_used,
        "rank": sat["res"]["rank"],
        "rank_s": rank_of(sat["res"]),
        "pivots": sat["res"]["pivots"],
    }


def nullspace_basis(ref, free_cols, P):
    """The nullspace basis of the reduced kernel result, one column per free coordinate."""
    dim = int(ref["dim"])
    if not free_cols:
        return np.zeros((dim, 0), dtype=np.int64)
    return np.stack([null_residues(ref, fc, P) for fc in free_cols], axis=1)
