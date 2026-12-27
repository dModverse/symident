"""Joint system under a steady state: resting states as coordinates, tangency rows [Jx | Jt] with observability rows."""

import re

import numpy as np

from ... import _core, session, state
from ...errors import ROUTE_FAILS, SYMPY_FAILS, swallow, sympy_fail
from ...gfp import PRIMES, exp_rows, invmod, mulmod, random_point, tape_fn
from ...sym.continuation import continue_resting_state
from ...sym.restforward import solve_forward_modular
from ..fields import series_const, series_embed, series_stack
from .context import ints, ok, strs
from .rest import RestingStates
from .start import DiagonalStart

# the diagonal start depends on the models only: passes and pivot sets of one model share it
_diag_memo: dict = {}

# the series order of the curve samples is doubled at most this often where a kernel at eps = 1 needs more coefficients
_CURVE_RAISES = 2

_IDENT = re.compile(r"[A-Za-z._][A-Za-z0-9._]*")


def _rref(M, p):
    """(R, pivots) of the reduced row echelon form of `M` modulo `p`."""
    if not M.shape[0] or not M.shape[1]:
        return np.zeros((0, M.shape[1]), dtype=np.int64), np.zeros(0, dtype=np.int64)
    rr = _core.sym_rref_mod(M.astype(np.float64), p)
    rk = int(rr["rank"])
    return np.asarray(rr["R"], dtype=np.int64).reshape(rk, M.shape[1]), np.atleast_1d(rr["piv"]).astype(np.int64)[:rk]


def _mulmod(A, B, p):
    """A B modulo `p`."""
    if not A.size or not B.size:
        return np.zeros((A.shape[0], B.shape[1]), dtype=np.int64)
    out = _core.sym_matmul_mod(A.astype(np.float64), B.astype(np.float64), p)
    return np.asarray(out, dtype=np.int64).reshape(A.shape[0], B.shape[1]) % p


class JointSystem(RestingStates):
    """Resting states per condition, their solutions and the wide kernel over shared and per-condition state columns."""

    def __init__(self, run):
        self.run = run
        multi = run.multi
        self.state_names = strs(multi.get("state_names"))
        self.param_names = strs(multi.get("param_names"))
        self.forcings = strs(multi.get("forcings"))
        self.solve_held = list(dict.fromkeys(self.forcings + run.equil_zero_states))
        self.held_state_params = multi.get("held_state_params") or {}
        self.models = [strs(t.get("constraint_model")) for t in multi["tapes"]]
        is_equil = [
            len(strs(t.get("constraint_model"))) > 0 and run.first_of_chain[i] for i, t in enumerate(multi["tapes"])
        ]
        self.recast = list(multi.get("power_recast") or [])
        # power recasts and the states of other recasts, which start at their leaf values, are no resting unknowns
        self.real_state_names = (
            strs(multi.get("real_state_names")) if (self.recast or multi.get("rest_aux")) else self.state_names
        )
        gen_names = [str(r["base"]) if r.get("inverted") else str(r["E"]) for r in self.recast]
        self.l_names = list(dict.fromkeys(str(r["L"]) for r in self.recast))
        held_solve = {str(v) for v in self.held_state_params.values()}
        # a state that enters the balance only through leaves is drawn, and one leaf of the state is solved
        inverted = {str(k): str(v) for k, v in (multi.get("rest_inverted") or {}).items()}
        gen_names += list(inverted)
        held_solve |= set(inverted.values())
        self.solve_param_names = [n for n in self.param_names + gen_names if n not in held_solve]
        self.held_param_of = {str(k): str(v) for k, v in self.held_state_params.items()}
        self.held_names = [n for n in self.held_param_of if n in self.real_state_names and n not in self.solve_held]
        z_state = set(strs(multi.get("z_state_names")))
        znames = run.znames
        nz = len(znames)
        self.per_cond_cols = [i for i, z in enumerate(znames) if z in z_state]
        self.log_cols = [i for i, z in enumerate(znames) if z in z_state - set(self.l_names)]
        self.joint_state_slot = run.z_slots[self.log_cols]
        self.equil_conds = [i for i, e in enumerate(is_equil) if e]
        self.kc = len(self.equil_conds)
        per = set(self.per_cond_cols)
        self.shared_idx = [i for i in range(nz) if i not in per]
        self.n_shared = len(self.shared_idx)
        self.n_st = len(self.per_cond_cols)
        self.nz_wide = self.n_shared + self.kc * self.n_st
        self.wide_cols = []
        for mi in range(self.kc):
            wc = np.zeros(nz, dtype=np.int64)
            wc[self.shared_idx] = np.arange(self.n_shared)
            wc[self.per_cond_cols] = self.n_shared + mi * self.n_st + np.arange(self.n_st)
            self.wide_cols.append(wc)
        self.state_base = [znames[i] for i in self.per_cond_cols]
        self.znames_wide = [znames[i] for i in self.shared_idx] + [
            f"{s}|c{mi + 1}" for mi in range(self.kc) for s in self.state_base
        ]
        self.z_slots_wide = (
            np.concatenate([run.z_slots[self.shared_idx]] + [run.z_slots[self.per_cond_cols]] * self.kc)
            if nz
            else run.z_slots
        )
        self.z_state_names_wide = self.znames_wide[self.n_shared : self.nz_wide] if self.n_st else []
        self.nz_local = nz
        self.znames_local = list(znames)
        self.z_slots_local = run.z_slots.copy()
        self.z_index_local = {z: i for i, z in enumerate(znames)}
        zi = self.z_index_local
        self.recast_rel = [
            {
                "base_col": zi.get(str(rc["base"])),
                "ECol": zi.get(str(rc["E"])),
                "LCol": zi.get(str(rc["L"])),
                "exp_col": zi.get(str(rc["exp"])),
                "exp_slot": run.slot(str(rc["exp"])),
                "LSlot": run.slot(str(rc["L"])),
                "ESlot": run.slot(str(rc["E"])),
                "base_slot": run.slot(str(rc["base"])),
                "base_param": str(rc["base"]) in self.param_names,
            }
            for rc in self.recast
        ]
        # exponential leaves outside the resting model: their relations over the local columns
        self.exp_rel = run.multi.get("exp_relation") if run.multi.get("exp_atoms") else None
        self.exp_rel_fn = tape_fn(self.exp_rel, run.n_leaves) if self.exp_rel else None
        self.df_droppable = (
            set(self.forcings)
            | set(run.equil_zero_states)
            | {s for z in run.cond_zero_states for s in (z or [])}
            | (set(run.leaf_names) - set(znames))
        )
        self.solve_cache = {}
        # primes at which a solve was continued along a line instead of solved at the point
        self.cont_primes = set()
        self.solve_secs = [0.0, 0]
        self.model_key = ["\n".join(self.models[ci] + self.zero_of(ci)) for ci in range(len(self.models))]
        if run.timing:
            print(
                f"[sym] {self.kc} equilibrate condition(s), "
                f"{len({self.model_key[c] for c in self.equil_conds})} distinct steady state(s)"
            )
        sp = set(self.solve_param_names)
        self.model_params = []
        for m in self.models:
            found = [tok for line in m for tok in _IDENT.findall(line) if tok in sp]
            self.model_params.append([n for n in self.solve_param_names if n in set(found)])
        held_vals = set(self.held_param_of.values())
        self.private_of = []
        for ci in range(len(self.models)):
            if ci not in self.equil_conds:
                self.private_of.append([])
                continue
            other = {
                n for cj in self.equil_conds if self.model_key[cj] != self.model_key[ci] for n in self.model_params[cj]
            }
            cand = [n for n in self.model_params[ci] if n not in other and n not in self.l_names and n not in held_vals]
            self.private_of.append([n for n in cand if run.slot(n) is not None])
        self.fwd_solve_cache = {}
        self.fwd_cond = self.equil_conds[0] if self.equil_conds else None
        self.fwd_rates = None
        # the leaves of non-rational terms are drawn, never solved from the balances
        self.fwd_banned = [n for n in strs(multi.get("exp_atoms")) if n in set(self.solve_param_names)]
        self.fwd_on = not any(r.get("inverted") for r in self.recast) and not state.env("NOFWDSEED")
        self.cont_t = max(1, int(run.ctrl["gap_order_cap"]))
        self.cont_top = self.cont_t << _CURVE_RAISES
        n_eq = (max(self.equil_conds) + 1) if self.equil_conds else 0
        self.cont_off = [False] * n_eq
        self.cont_seen = [False] * n_eq
        self.chains = (
            [run.chain_tapes(run.chain_groups[run.chain_idx[self.equil_conds[mi]]]) for mi in range(self.kc)]
            if run.has_gaps
            else None
        )
        self.fwd_sel = list(range(self.kc))
        self.warm_off = False
        self.diag = self.diagonal_start()
        self.curve = None
        self.curve_seeds = {}
        self.curve_bases = {}
        self.diag_ref = {}
        self.chained = False
        if self.diag is not None and not run.has_gaps:
            self.chain()

    def chain(self):
        """Convert single segments to chains, for the series of the diagonal start."""
        run = self.run
        run.as_chains()
        self.chains = [run.chain_tapes(run.chain_groups[run.chain_idx[self.equil_conds[mi]]]) for mi in range(self.kc)]
        self.chained = True

    def unchain(self):
        """Revert to single segments, for kernels at points of GF(p) itself."""
        self.run.as_segments()
        self.chains = None
        self.chained = False
        if self.held_names and self.diag is None:
            self.fwd_on = False

    def diagonal_start(self):
        """The diagonal start of the resting conditions, or None."""
        run = self.run
        if not self.fwd_on or state.env("NODIAG"):
            return None
        reps = list({self.model_key[ci]: ci for ci in reversed(self.equil_conds)}.values())
        if len(reps) < 2 and not self.held_names:
            return None
        cand = [
            n
            for n in self.solve_param_names
            if run.slot(n) is not None and n not in self.l_names and n not in self.fwd_banned
        ]
        conds = list(dict.fromkeys([*reps, self.fwd_cond]))
        key = (
            tuple(tuple(self.models[ci]) for ci in conds),
            tuple(reps),
            self.fwd_cond,
            tuple(tuple(self.held_of(ci)) for ci in conds),
            tuple(sorted(cand)),
            tuple(sorted(self.held_names)),
        )
        try:
            ds = _diag_memo.get(key)
            if ds is None:
                ds = DiagonalStart(self.models, reps, self.fwd_cond, self.held_of, cand, keep=self.held_names)
                if len(_diag_memo) >= 32:
                    _diag_memo.clear()
                _diag_memo[key] = ds
        except SYMPY_FAILS as exc:
            sympy_fail(exc)
            return None
        except ROUTE_FAILS as exc:
            swallow(exc, "diagonal start")
            return None
        good = ds.ok and self.diagonal_trial(ds)
        if run.timing:
            print(
                f"[sym] diagonal start: Z = {ds.Z}, zero at the start {ds.S}" if good else "[sym] diagonal start: none"
            )
        return ds if good else None

    def diagonal_trial(self, ds):
        """Whether a random forward seed at Z = 0 lifts every distinct condition into the torus."""
        p, T = PRIMES[0], self.cont_t
        names = list(self.real_state_names) + list(self.solve_param_names)
        vals = random_point(len(names), seed=session.current().seed("diagonal trial") % (1 << 31))
        sv = {n: int(v) for n, v in zip(names, vals) if n in set(self.real_state_names)}
        pv = {n: int(v) for n, v in zip(names, vals) if n in set(self.solve_param_names)}
        sv.update({x: 0 for x in ds.S})
        pv.update({z: 0 for z in ds.Z})
        forc = list(dict.fromkeys(self.held_of(self.fwd_cond) + ds.S))
        keep = list(dict.fromkeys(ds.Z + ds.dead))
        held = {n: 0 for n in self.held_names} or None
        try:
            for _ in range(6):
                fw = solve_forward_modular(
                    self.models[self.fwd_cond],
                    list(self.real_state_names),
                    list(self.solve_param_names),
                    sv,
                    pv,
                    p,
                    forcings=forc,
                    keep_free=keep,
                    held=self.held_names or None,
                )
                if not fw.get("ok"):
                    return False
                zero = [r for r, v in fw["rates"].items() if int(v) % p == 0]
                if not zero:
                    break
                keep = list(dict.fromkeys(keep + zero))
            else:
                return False
            pv.update({str(r): int(v) % p for r, v in fw["rates"].items()})
            x0 = {x: 0 for x in self.real_state_names}
            x0.update({str(k): int(v) % p for k, v in fw["val_by"].items()})
            x0.update({x: 0 for x in ds.S})
            if ds.pole({**pv, **x0}, p):
                return False
            dz = {z: int(v) for z, v in zip(ds.Z, random_point(len(ds.Z), seed=7))}
            for ci in dict.fromkeys(self.equil_conds):
                if ci != {self.model_key[c]: c for c in reversed(self.equil_conds)}[self.model_key[ci]]:
                    continue
                pz = [z for z in ds.Z if z in set(self.model_params[ci])]
                sol = continue_resting_state(
                    self.models[ci],
                    list(self.real_state_names),
                    list(self.solve_param_names),
                    pv,
                    {z: dz[z] for z in pz},
                    x0,
                    p,
                    T,
                    forcings=self.held_of(ci) or None,
                    held=held,
                )
                if not sol.get("ok"):
                    return False
                if any(
                    not any(int(v) for v in sol["val_by"][x])
                    for x in ds.S
                    if x in sol["val_by"] and x not in self.held_of(ci)
                ):
                    return False
        except SYMPY_FAILS as exc:
            sympy_fail(exc)
            return False
        except ROUTE_FAILS as exc:
            swallow(exc, "diagonal trial")
            return False
        return True

    # ---- conditions -----------------------------------------------------------------

    # ---- steady-state solves --------------------------------------------------------

    # ---- continuation from the forward-seeded resting state --------------------------

    # ---- rows of one condition ------------------------------------------------------

    def df_rows(self, sol, p):
        """df constraint rows of one condition over the local columns."""
        Jx, Jt = sol["df_jx"], sol["df_jt"]
        nz_l = self.nz_local
        if not len(Jx):
            return np.zeros((0, nz_l), dtype=np.int64)
        scn, pcn = strs(sol["df_state_cols"]), strs(sol["df_param_cols"])
        n = len(Jx)
        M = np.zeros((n, nz_l), dtype=np.int64)
        if state.env("JOINTDIAG"):
            for nm in scn:
                if nm not in self.z_index_local and nm not in self.df_droppable:
                    print(f"[jointdiag] df drops non-fixed state column: {nm}")
        Jxm = np.array([[int(x) % p for x in row] for row in Jx], dtype=np.int64).reshape(n, len(scn))
        for j, nm in enumerate(scn):
            c = self.z_index_local.get(nm)
            if c is not None:
                M[:, c] = (M[:, c] + Jxm[:, j]) % p
        for th in pcn:
            c = self.z_index_local.get(self.held_param_of.get(th, th))
            if c is not None:
                col = np.array([int(x) % p for x in Jt[th][:n]], dtype=np.int64)
                M[:, c] = (M[:, c] + col) % p
        return M

    def cond_local(self, mi, obs, sc0, p, scale=True):
        """One condition's rows on the local columns of the condition, state columns scaled unless continued; None
        where the point is rejected."""
        from ..fields import ser_inv, ser_mul

        if not ok(obs):
            return None
        nz_l = self.nz_local
        cont = bool(sc0.get("cont"))
        o_r = np.asarray(obs["R"], dtype=np.int64).reshape(int(obs["rank"]), nz_l).copy()
        d_r = self.df_rows(self.sol_at(sc0["sol"], 0) if cont else sc0["sol"], p)
        zc = [self.z_index_local[z] for z in self.zero_of(self.equil_conds[mi]) if z in self.z_index_local]
        e_z = np.zeros((len(zc), nz_l), dtype=np.int64)
        for i, c in enumerate(zc):
            e_z[i, c] = 1
        scl = np.ones(nz_l, dtype=np.int64)
        if not cont:
            xvals = np.asarray(sc0["ptc"], dtype=np.int64)[self.joint_state_slot] % p
            zcs = set(zc)
            for m, lc in enumerate(self.log_cols):
                if lc in zcs:
                    xvals[m] = 1
            if np.any(xvals == 0):
                if state.env("FWDDIAG"):
                    print("[fwddiag] zero log-normal coord")
                return None
            if scale:
                scl[self.log_cols] = xvals
        for lc in self.log_cols:
            if scl[lc] != 1:
                o_r[:, lc] = mulmod(o_r[:, lc], scl[lc], p)
                if d_r.shape[0]:
                    d_r[:, lc] = mulmod(d_r[:, lc], scl[lc], p)
        rel = []
        if not cont:
            for rc in self.recast_rel:
                expv = int(sc0["ptc"][rc["exp_slot"]]) % p
                Lv = int(sc0["ptc"][rc["LSlot"]]) % p
                b_scale = 1
                if rc["base_param"]:
                    bv = int(sc0["ptc"][rc["base_slot"]]) % p
                    if bv == 0:
                        return None
                    b_scale = invmod(bv, p)
                r1 = np.zeros(nz_l, dtype=np.int64)
                r2 = np.zeros(nz_l, dtype=np.int64)
                if rc["ECol"] is not None:
                    r1[rc["ECol"]] = 1
                if rc["base_col"] is not None:
                    r1[rc["base_col"]] = (p - expv * b_scale % p) % p
                if rc["exp_col"] is not None:
                    r1[rc["exp_col"]] = (-Lv) % p
                if rc["LCol"] is not None:
                    r2[rc["LCol"]] = 1
                if rc["base_col"] is not None:
                    r2[rc["base_col"]] = (p - b_scale) % p
                rel.append(np.vstack([r1, r2]))
        if self.exp_rel_fn is not None:
            if cont:
                return None
            e_m = exp_rows(self.exp_rel, self.exp_rel_fn, self.znames_local, np.asarray(sc0["ptc"], dtype=np.int64), p)
            if e_m is None:
                return None
            e_m = np.asarray(e_m, dtype=np.int64).reshape(-1, nz_l)
            # a leaf of an event value may read a resting state, whose column is scaled as above
            for lc in self.log_cols:
                if scl[lc] != 1:
                    e_m[:, lc] = mulmod(e_m[:, lc], scl[lc], p)
            rel.append(e_m)
        rel_s = []
        if cont and self.recast_rel:
            Ns = 1 if obs.get("N") is None else int(obs["N"])

            def series_of(sl):
                v = [0] * Ns
                if sl is None:
                    return v
                v[0] = int(sc0["ptc"][sl]) % p
                for j in range(min(Ns - 1, sc0["ser"].shape[1])):
                    v[1 + j] = int(sc0["ser"][sl, j]) % p
                return v

            for rc in self.recast_rel:
                if rc["base_slot"] is None or rc["ESlot"] is None:
                    return None
                Es, bs = series_of(rc["ESlot"]), series_of(rc["base_slot"])
                if bs[0] == 0:
                    return None
                ib = ser_inv(bs, p)
                c_b1 = [(p - x) % p for x in ser_mul(ser_mul(series_of(rc["exp_slot"]), Es, p), ib, p)]
                c_x1 = [(p - x) % p for x in ser_mul(Es, series_of(rc["LSlot"]), p)]
                c_b2 = [(p - x) % p for x in ib]
                R1 = np.zeros((2, nz_l * Ns), dtype=np.int64)
                one = [1] + [0] * (Ns - 1)
                for i, col, v in (
                    (0, rc["ECol"], one),
                    (0, rc["base_col"], c_b1),
                    (0, rc["exp_col"], c_x1),
                    (1, rc["LCol"], one),
                    (1, rc["base_col"], c_b2),
                ):
                    if col is not None:
                        R1[i, col * Ns : (col + 1) * Ns] = v
                rel_s.append(R1)
                rel.append(R1[:, np.arange(nz_l) * Ns])
        parts = [d_r, e_z] + rel
        cst = np.vstack(parts) if sum(x.shape[0] for x in parts) else np.zeros((0, nz_l), dtype=np.int64)
        out = {"M": np.vstack([o_r, cst]), "S": None, "N": obs.get("N")}
        if obs.get("S") is None:
            return out
        N = int(obs["N"])
        S = np.asarray(obs["S"], dtype=np.int64).reshape(-1, nz_l * N)
        if np.any(scl != 1):
            S = series_embed(S, N, list(range(nz_l)), nz_l, p, scl)
        if not cont:
            out["S"] = np.vstack([S, series_const(cst, N)])
            return out
        d_s = np.zeros((d_r.shape[0], nz_l * N), dtype=np.int64)
        for k in range(N):
            dk = self.df_rows(self.sol_at(sc0["sol"], k), p)
            for c in range(nz_l):
                if np.any(dk[:, c] != 0):
                    d_s[:, c * N + k] = dk[:, c]
        out["S"] = np.vstack([S, d_s, series_const(e_z, N)] + rel_s)
        return out

    def wide_blocks(self, mi, obs, sc0, p):
        """The local rows embedded in the wide space."""
        loc = self.cond_local(mi, obs, sc0, p)
        if loc is None:
            return None
        wc = self.wide_cols[mi]
        W = np.zeros((loc["M"].shape[0], self.nz_wide), dtype=np.int64)
        W[:, wc] = loc["M"]
        ser = None if loc["S"] is None else series_embed(loc["S"], int(loc["N"]), list(wc), self.nz_wide, p)
        return {"W": W, "series": ser}

    def _project(self, locs, p, cores):
        """The rows on the shared columns after elimination of the state columns within each condition, with series
        projections."""
        st_l, sh_l = self.per_cond_cols, self.shared_idx
        n_first = len(st_l)
        r_p, Q, r_ps, QS, prec, series = 0, [], 0, [], [], True
        for loc in locs:
            M = loc["M"][:, st_l + sh_l]
            rr = (
                _core.sym_rref_mod(M.astype(np.float64), p)
                if M.shape[0]
                else {"piv": [], "R": np.zeros((0, M.shape[1]))}
            )
            piv = np.atleast_1d(rr["piv"]).astype(np.int64)
            is_p = piv < n_first
            r_p += int(is_p.sum())
            if np.any(~is_p):
                R = np.asarray(rr["R"], dtype=np.int64).reshape(len(piv), M.shape[1])
                Q.append(R[~is_p][:, n_first : n_first + len(sh_l)])
            if loc["S"] is None:
                series = False
                continue
            sp = _core.sym_series_project(
                np.asarray(loc["S"], dtype=np.int64), int(self.nz_local), int(loc["N"]), p, list(st_l), int(cores)
            )
            r_ps += int(sp["r1"])
            width = len(sh_l) * int(loc["N"])
            q = np.asarray(sp["Q"], dtype=np.int64)
            # without shared columns the projection has no entries, and reshape(-1, 0) has no row count
            QS.append(q.reshape(-1, width) if width else np.zeros((0, 0), dtype=np.int64))
            prec.extend(ints(sp["prec"]))
        return r_p, Q, r_ps, QS, prec, series

    def joint_rank(self, locs, p, cores):
        """The joint rank from the local rows."""
        r_p, Q, r_ps, QS, prec, series = self._project(locs, p, cores)
        QQ = np.vstack(Q) if Q else None
        r_q = int(_core.sym_rref_mod(QQ.astype(np.float64), p)["rank"]) if QQ is not None and QQ.shape[0] else 0
        res = {
            "ok": True,
            "rank": int(r_p + r_q),
            "dim": self.nz_wide,
            "block_rank": True,
            "pivots": np.zeros(0, dtype=np.int64),
        }
        if not series or not locs:
            return res
        N = int(locs[0]["N"])
        nsh = len(self.shared_idx)
        QSm = np.vstack(QS) if QS else np.zeros((0, nsh * N), dtype=np.int64)
        r_qs = (
            int(_core.sym_series_rank(QSm, nsh, N, p, [], cores=int(cores), row_prec=prec)["rank"])
            if QSm.shape[0]
            else 0
        )
        res["rank_s"] = int(r_ps + r_qs)
        res["N"] = N
        return res

    def block_reduce(self, Ms, p, cols=None):
        """The reduced row echelon form of the stacked local rows `Ms` (one matrix per resting condition, None for an
        omitted condition) over the wide columns `cols`, from the kernel: the state columns are eliminated within
        each condition, so only the rows on the shared columns are stacked. Equal to the form of the dense stack."""
        cl = list(range(self.nz_wide)) if cols is None else [int(c) for c in cols]
        pos = {w: k for k, w in enumerate(cl)}
        m = len(cl)
        shared = [k for k, w in enumerate(cl) if w < self.n_shared]
        s_of = {k: i for i, k in enumerate(shared)}
        conds, Q = [], []
        for mi, M in enumerate(Ms):
            if M is None:
                continue
            wc = self.wide_cols[mi]
            own = [j for j in range(self.nz_local) if int(wc[j]) in pos and int(wc[j]) >= self.n_shared]
            shr = [j for j in range(self.nz_local) if int(wc[j]) in pos and int(wc[j]) < self.n_shared]
            R, piv = _rref(np.asarray(M, dtype=np.int64)[:, own + shr] % p, p)
            mine = piv < len(own)
            sh_s = [s_of[pos[int(wc[j])]] for j in shr]
            Qi = np.zeros((int((~mine).sum()), len(shared)), dtype=np.int64)
            Qi[:, sh_s] = R[~mine][:, len(own) :]
            Q.append(Qi)
            own_k = [pos[int(wc[j])] for j in own]
            conds.append((own_k, sh_s, R[mine], piv[mine]))
        Rq, pq = _rref(np.vstack(Q), p) if Q else (np.zeros((0, len(shared)), dtype=np.int64), np.zeros(0, int))
        covered = set(shared) | {k for c in conds for k in c[0]}
        vecs = [np.eye(1, m, k, dtype=np.int64)[0] for k in range(m) if k not in covered]
        free_s = [j for j in range(len(shared)) if j not in set(pq.tolist())]
        if free_s:
            Z = np.zeros((len(shared), len(free_s)), dtype=np.int64)
            Z[free_s, np.arange(len(free_s))] = 1
            Z[pq] = (-Rq[:, free_s]) % p
            Kz = np.zeros((m, len(free_s)), dtype=np.int64)
            Kz[shared] = Z
            for own_k, sh_s, P, piv in conds:
                if len(piv):
                    Kz[[own_k[i] for i in piv]] = (-_mulmod(P[:, len(own_k) :], Z[sh_s], p)) % p
            vecs.extend(Kz.T)
        for own_k, _, P, piv in conds:
            pv = set(piv.tolist())
            for f in range(len(own_k)):
                if f in pv:
                    continue
                v = np.zeros(m, dtype=np.int64)
                v[own_k[f]] = 1
                v[[own_k[i] for i in piv]] = (-P[:, f]) % p
                vecs.append(v)
        # the kernel reduced from the last column down: one vector per free column, zero on the other free columns
        if vecs:
            E, fr = _rref(np.vstack(vecs)[:, ::-1] % p, p)
            E, free = E[:, ::-1], (m - 1 - fr)
        else:
            E, free = np.zeros((0, m), dtype=np.int64), np.zeros(0, dtype=np.int64)
        piv = np.array(sorted(set(range(m)) - set(free.tolist())), dtype=np.int64)
        R = np.zeros((len(piv), m), dtype=np.int64)
        R[np.arange(len(piv)), piv] = 1
        if len(free):
            R[:, free] = (-E[:, piv].T) % p
        return {"ok": True, "R": R, "pivots": piv, "rank": len(piv), "dim": m}

    def _reduced(self, locs, p, series, cols=None):
        """block_reduce() of local rows `locs`, with series fields where `series` is set; None without series rows or
        where their rank is insufficient."""
        live = [loc for loc in locs if loc is not None]
        res = self.block_reduce([None if loc is None else loc["M"] for loc in locs], p, cols)
        if not series:
            return res
        N = int(live[0]["N"]) if live and live[0].get("N") is not None else 1
        if N == 1:
            res.update(rank_s=res["rank"], S=res["R"], N=1, at_one=False)
            return res
        if any(loc.get("S") is None for loc in live):
            return None
        keep = None if cols is None else {int(c) for c in cols}
        masked = []
        for mi, loc in enumerate(locs):
            if loc is None:
                continue
            S = np.asarray(loc["S"], dtype=np.int64).reshape(-1, self.nz_local * N)
            if keep is not None:
                gone = [j for j in range(self.nz_local) if int(self.wide_cols[mi][j]) not in keep]
                S = S.copy()
                S[:, (np.asarray(gone, dtype=np.int64)[:, None] * N + np.arange(N)).ravel()] = 0
            masked.append({"M": loc["M"], "S": S, "N": N})
        _, _, r_ps, QS, prec, _ = self._project(masked, p, self.run.cores_call)
        nsh = len(self.shared_idx)
        QSm = np.vstack(QS) if QS else np.zeros((0, nsh * N), dtype=np.int64)
        r_qs = (
            int(_core.sym_series_rank(QSm, nsh, N, p, [], cores=int(self.run.cores_call), row_prec=prec)["rank"])
            if QSm.shape[0]
            else 0
        )
        if r_ps + r_qs != res["rank"]:
            return None
        res.update(rank_s=res["rank"], S=None, N=N, at_one=False)
        return res

    # ---- kernels --------------------------------------------------------------------

    def cond_obs(self, ci, ptc, p, Nt, Mtot, ser=None):
        """One condition's observability kernel at the seeded resting state of the condition."""
        run = self.run
        pt = np.asarray(ptc, dtype=np.int64) % p
        if run.has_gaps:
            return _core.sym_obs_null_chain(
                [run.chain_tapes(run.chain_groups[run.chain_idx[ci]])],
                run.n_leaves,
                run.n_states,
                self.z_slots_local,
                pt,
                p,
                run.exact_nt(Nt, Mtot),
                int(Mtot),
                1,
                [],
                None if ser is None else np.asarray(ser) % p,
            )
        return _core.sym_obs_null_multi(
            [run.tapes[ci]], run.n_leaves, run.n_states, self.z_slots_local, pt, p, run.exact_nt(Nt), 1
        )

    def cond_obs_sel(self, scs, sel, p, Nt, Mtot):
        """cond_obs for the conditions `sel` (others None), one batch on chains."""
        run = self.run
        out = [None] * self.kc
        if not run.has_gaps or len(sel) < 2:
            for mi in sel:
                out[mi] = self.cond_obs(
                    self.equil_conds[mi], scs[mi]["ptc"], p, Nt, Mtot, scs[mi]["ser"] if scs[mi].get("cont") else None
                )
            return out
        seeds = np.vstack([np.asarray(scs[mi]["ptc"], dtype=np.int64) % p for mi in sel])
        sers = [np.asarray(scs[mi]["ser"]) % p if scs[mi].get("cont") else None for mi in sel]
        res = _core.sym_obs_null_chain_seed_batch(
            self.chains,
            list(sel),
            seeds,
            [p] * len(sel),
            run.n_leaves,
            run.n_states,
            self.z_slots_local,
            run.exact_nt(Nt, Mtot),
            int(Mtot),
            int(min(run.cores_call, len(sel))),
            [run.nt_cap[mi] for mi in sel] if len(run.nt_cap) == self.kc else [],
            sers if any(s is not None for s in sers) else None,
        )
        for k, mi in enumerate(sel):
            out[mi] = res[k]
        return out

    def cond_obs_all(self, scs, p, Nt, Mtot):
        """cond_obs for every resting condition, one batch on chains when there are gaps."""
        if not self.run.has_gaps or self.kc < 2:
            return [self.cond_obs(self.equil_conds[mi], scs[mi]["ptc"], p, Nt, Mtot) for mi in range(self.kc)]
        return self.cond_obs_sel(scs, list(range(self.kc)), p, Nt, Mtot)

    def curve_order(self, Mtot):
        """The gap order of a kernel: in curve mode that of the continuation, the maximum number of coefficients for
        the Pade form at eps = 1."""
        return max(int(Mtot), self.cont_t) if self.curve and self.run.has_gaps else int(Mtot)

    def kcall(self, point, p, Nt, Mtot=0, solve_fn=None, rank_only=False):
        """The wide kernel at a point: every condition solved, rows stacked and reduced."""
        run = self.run
        if not rank_only:
            Mtot = self.curve_order(Mtot)
        own = solve_fn is None
        if solve_fn is None:
            solve_fn = self.solve_cond
            if self.kc > 1 and self.solve_cond(point, p, self.equil_conds[0]) is not None:
                self.warm_solves([point], [p])
        scs = []
        for mi in range(self.kc):
            sc0 = solve_fn(point, p, self.equil_conds[mi])
            if sc0 is None:
                run.ss_why = "joint solve failed"
                return {"ok": False}
            scs.append(sc0)
        obs = self.cond_obs_all(scs, p, Nt, Mtot)
        if rank_only:
            locs = []
            for mi in range(self.kc):
                loc = self.cond_local(mi, obs[mi], scs[mi], p, scale=len(self.recast_rel) > 0)
                if loc is None:
                    return {"ok": False}
                locs.append(loc)
            return self.joint_rank(locs, p, run.cores_call)
        if not self.curve and (not run.has_gaps or Mtot == 0 or not run.nuis_cols):
            locs = [self.cond_local(mi, obs[mi], scs[mi], p) for mi in range(self.kc)]
            if any(loc is None for loc in locs):
                return {"ok": False}
            red = self._reduced(locs, p, run.has_gaps)
            if red is not None:
                return run.modulo_nuisance(red, p)
        blocks, sblocks = [], []
        for mi in range(self.kc):
            b = self.wide_blocks(mi, obs[mi], scs[mi], p)
            if b is None:
                return {"ok": False}
            sblocks.append(b["series"])
            blocks.append(b["W"])
        if self.curve and run.has_gaps:
            out = self.curve_kernel(sblocks, range(self.nz_wide), Mtot + 1, p)
            if out.get("short") and own and self.raise_order():
                return self.kcall(point, p, Nt, Mtot)
            return run.modulo_nuisance(out, p)
        rr = _core.sym_rref_mod(np.vstack(blocks).astype(np.float64), p)
        res = {
            "ok": True,
            "R": np.asarray(rr["R"], dtype=np.int64).reshape(int(rr["rank"]), self.nz_wide),
            "pivots": np.atleast_1d(rr["piv"]).astype(np.int64),
            "rank": int(rr["rank"]),
            "dim": self.nz_wide,
        }
        if run.has_gaps:
            res = series_stack(res, sblocks, self.nz_wide, Mtot + 1, p, run.cores_call)
        return run.modulo_nuisance(res, p)

    def curve_kernel(self, sblocks, cols, N, p):
        """The kernel in curve mode on the columns `cols` (wide indices): the state columns eliminated from the
        series rows, the parameter part at eps = 1 by Pade, the state columns as unit rows. The parameter part
        determines a kernel vector, since the resting Jacobian is invertible on the curve."""
        cols = list(cols)
        st = [j for j, c in enumerate(cols) if c >= self.n_shared]
        th = [j for j, c in enumerate(cols) if c < self.n_shared]
        nth = len(th)
        live = [np.asarray(b, dtype=np.int64) for b in sblocks if b is not None]
        if not live:
            return {"ok": False, "why": "no series rows"}
        S = np.vstack(live).reshape(-1, len(cols) * int(N)) % p
        R_th, piv_th = np.zeros((0, nth), dtype=np.int64), np.zeros(0, dtype=np.int64)
        if nth:
            sp = _core.sym_series_project(S, len(cols), int(N), p, st, int(self.run.cores_call))
            QS = np.asarray(sp["Q"], dtype=np.int64).reshape(-1, nth * int(N))
            if QS.shape[0]:
                sr = _core.sym_series_rank(
                    QS,
                    nth,
                    int(N),
                    p,
                    [],
                    at_one_below=nth + 1,
                    cores=int(self.run.cores_call),
                    row_prec=ints(sp["prec"]),
                )
                if state.env("CURVEDIAG"):
                    print(
                        f"[curvediag] {int(N)} coefficients, rank {int(sr['rank'])} of {nth}, Pade "
                        + ("found" if sr.get("R") is not None else "none"),
                        flush=True,
                    )
                if sr.get("R") is None:
                    return {"ok": False, "why": "no kernel at eps = 1", "short": True}
                piv_th = np.atleast_1d(sr["pivots"]).astype(np.int64)
                R_th = np.asarray(sr["R"], dtype=np.int64).reshape(len(piv_th), nth)
        rows = [(j, np.eye(1, len(cols), j, dtype=np.int64)[0]) for j in st]
        for i, pc in enumerate(piv_th):
            r = np.zeros(len(cols), dtype=np.int64)
            r[th] = R_th[i] % p
            rows.append((th[int(pc)], r))
        rows.sort(key=lambda x: x[0])
        Rm = np.vstack([r for _, r in rows]) if rows else np.zeros((0, len(cols)), dtype=np.int64)
        pv = np.array([c for c, _ in rows], dtype=np.int64)
        return {
            "ok": True,
            "R": Rm,
            "pivots": pv,
            "rank": len(pv),
            "rank_s": len(pv),
            "dim": len(cols),
            "at_one": True,
        }

    def raise_order(self):
        """Double the series order of the curve samples for the rest of the analysis; False at the maximum order,
        with an entry in the limits."""
        if self.cont_t < self.cont_top:
            self.cont_t *= 2
            return True
        session.note(
            "limits",
            f"curve samples: a kernel at eps = 1 needs more than {self.cont_top + 1} series coefficients; the point is "
            "skipped, a larger gap_order_cap raises them",
        )
        return False

    def kcall_fwd(self, point, p, Nt, solve_rates):
        """The wide kernel with the forward solve for the turnover rates."""
        return self.kcall(point, p, Nt, self.run.mtot, lambda pt, pp, cc: self.solve_cond_fwd(pt, pp, cc, solve_rates))

    def kcall_fwd_shared(self, point, p, Nt, solve_rates, sel=None):
        """The forward kernel on the shared columns only, on the conditions `sel`."""
        run = self.run
        if sel is None:
            sel = self.fwd_sel
        scs = [None] * self.kc
        for mi in sel:
            sc0 = self.solve_cond_fwd(point, p, self.equil_conds[mi], solve_rates)
            if sc0 is None:
                return {"ok": False}
            scs[mi] = sc0
        obs = (
            self.cond_obs_all(scs, p, Nt, run.mtot)
            if len(sel) == self.kc
            else self.cond_obs_sel(scs, sel, p, Nt, run.mtot)
        )
        locs = []
        for mi in sel:
            loc = self.cond_local(mi, obs[mi], scs[mi], p)
            if loc is None:
                return {"ok": False}
            locs.append(loc)
        _, Q, _, QS, prec, series = self._project(locs, p, run.cores_call)
        nsh = len(self.shared_idx)
        if Q:
            r0 = _core.sym_rref_mod(np.vstack(Q).astype(np.float64), p)
            rk = int(r0["rank"])
            R = np.asarray(r0["R"], dtype=np.int64).reshape(rk, nsh)
            piv = np.atleast_1d(r0["piv"]).astype(np.int64)
        else:
            rk, R, piv = 0, np.zeros((0, nsh), dtype=np.int64), np.zeros(0, dtype=np.int64)
        if series and QS:
            QSm = np.vstack(QS)
            if QSm.shape[0]:
                sr = _core.sym_series_rank(
                    QSm, nsh, run.mtot + 1, p, [], at_one_below=rk, cores=int(run.cores_call), row_prec=prec
                )
                if sr.get("R") is not None:
                    piv = np.atleast_1d(sr["pivots"]).astype(np.int64)
                    R = np.asarray(sr["R"], dtype=np.int64).reshape(len(piv), nsh)
        Rw = np.zeros((R.shape[0], self.nz_wide), dtype=np.int64)
        Rw[:, :nsh] = R
        return run.modulo_nuisance({"ok": True, "R": Rw, "pivots": piv, "rank": len(piv), "dim": self.nz_wide}, p)

    def fwd_select(self, point, p, Nt, solve_rates):
        """The forward kernel of all conditions; `fwd_sel` is set to the shortest initial subsequence of the
        conditions with the same rank."""
        self.fwd_sel = list(range(self.kc))
        full = self.kcall_fwd_shared(point, p, Nt, solve_rates)
        if not ok(full) or self.kc < 3:
            return full
        sel = []
        for mi in range(self.kc):
            sel.append(mi)
            r = self.kcall_fwd_shared(point, p, Nt, solve_rates, sel=list(sel))
            if ok(r) and r["rank"] == full["rank"]:
                self.fwd_sel = list(sel)
                break
        return full

    def block_calls(self):
        """One condition's observability rows for the saturation."""

        def mk(mi):
            def f(point, p, Nt, Mtot=0):
                sc0 = self.solve_cond(point, p, self.equil_conds[mi])
                if sc0 is None:
                    self.run.ss_why = "joint solve failed"
                    return {"ok": False}
                return self.cond_obs(self.equil_conds[mi], sc0["ptc"], p, Nt, Mtot, sc0.get("ser"))

            return f

        return [mk(mi) for mi in range(self.kc)]

    def stacked_profile(self):
        """No stacked profile, since the joint rows contain the resting constraints."""
        return None

    def block_profiles(self):
        """The rank per Lie order of a condition's chain from one jet (gap paths)."""
        run = self.run
        if not run.has_gaps:
            return None

        def mk(mi):
            def f(point, p, Nt):
                sc0 = self.solve_cond(point, p, self.equil_conds[mi])
                # a continued condition rests at eps = 0 only; the orders are scanned on the series instead
                if sc0 is None or sc0.get("cont"):
                    return {"ok": False}
                return _core.sym_obs_chain_rank_profile(
                    run.chain_tapes(run.chain_groups[run.chain_idx[self.equil_conds[mi]]]),
                    run.n_leaves,
                    run.n_states,
                    self.z_slots_local,
                    np.asarray(sc0["ptc"], dtype=np.int64) % p,
                    p,
                    int(Nt),
                    1,
                )

            return f

        return [mk(mi) for mi in range(self.kc)]

    def chunk(self, point_list, prime_vec, Nt, cols=None, conds=None, touch=False):
        """Coupled gap path: solve the (point, condition) seeds, batch the chain kernels, then reduce per point."""
        run = self.run
        nz_l = self.nz_local
        mis = list(range(self.kc)) if conds is None else [int(c) for c in conds]
        self.warm_solves(point_list, prime_vec, conds=[self.equil_conds[mi] for mi in mis])
        if cols is None:
            loc_sel = list(range(nz_l))
        else:
            cs = {int(c) for c in cols}
            loc_sel = sorted({j for mi in mis for j, w in enumerate(self.wide_cols[mi]) if int(w) in cs})

        def embed(o):
            if cols is None or not ok(o):
                return o
            o = dict(o)
            R = np.zeros((int(o["rank"]), nz_l), dtype=np.int64)
            R[:, loc_sel] = np.asarray(o["R"], dtype=np.int64).reshape(int(o["rank"]), len(loc_sel))
            o["R"] = R
            if o.get("S") is not None:
                Nn = int(o["N"])
                o["S"] = series_embed(
                    np.asarray(o["S"], dtype=np.int64).reshape(-1, len(loc_sel) * Nn), Nn, loc_sel, nz_l, 1
                )
            return o

        n_p = len(point_list)
        mt = self.curve_order(run.mtot)
        per_cond = [None] * n_p
        seed_rows, ser_rows, ev_chain, ev_prime = [], [], [], []
        for i in range(n_p):
            pt, pp = point_list[i], prime_vec[i]
            per = [None] * self.kc
            ok_all = True
            for mi in mis:
                sc0 = self.solve_cond(pt, pp, self.equil_conds[mi])
                if sc0 is None:
                    ok_all = False
                    break
                per[mi] = sc0
            if not ok_all:
                continue
            per_cond[i] = per
            for mi in mis:
                seed_rows.append(np.asarray(per[mi]["ptc"], dtype=np.int64) % pp)
                ser_rows.append(np.asarray(per[mi]["ser"]) % pp if per[mi].get("cont") else None)
                ev_chain.append(mi)
                ev_prime.append(pp)
        kr = (
            _core.sym_obs_null_chain_seed_batch(
                self.chains,
                ev_chain,
                np.vstack(seed_rows),
                ev_prime,
                run.n_leaves,
                run.n_states,
                self.z_slots_local[loc_sel],
                run.exact_nt(Nt, mt),
                int(mt),
                int(min(run.cores, len(ev_chain))),
                [run.nt_cap[e] for e in ev_chain] if len(run.nt_cap) == self.kc else [],
                ser_rows if any(s is not None for s in ser_rows) else None,
            )
            if seed_rows
            else []
        )
        out = [None] * n_p
        e = 0
        for i in range(n_p):
            if per_cond[i] is None:
                out[i] = {"ok": False}
                continue
            blocks, sblocks, bad, hit = [], [], False, []
            if not touch and not self.curve and (run.mtot == 0 or not run.nuis_cols):
                locs, e0 = [None] * self.kc, e
                for mi in mis:
                    locs[mi] = self.cond_local(mi, embed(kr[e]), per_cond[i][mi], prime_vec[i])
                    e += 1
                    bad = bad or locs[mi] is None
                out[i] = {"ok": False} if bad else self._reduced(locs, prime_vec[i], True, cols)
                if out[i] is not None:
                    continue
                e = e0
            for mi in mis:
                b = self.wide_blocks(mi, embed(kr[e]), per_cond[i][mi], prime_vec[i])
                e += 1
                if b is None:
                    bad = True
                    continue
                blocks.append(b["W"])
                sblocks.append(b["series"])
                if touch:
                    hit.append(bool(np.any(b["W"][:, list(cols)] % prime_vec[i] != 0)))
            if bad:
                out[i] = {"ok": False}
            elif touch:
                out[i] = {"ok": True, "touch": hit}
            elif self.curve:
                cl = list(range(self.nz_wide)) if cols is None else list(cols)
                Nb = mt + 1
                sk = [c * Nb + j for c in cl for j in range(Nb)]
                out[i] = self.curve_kernel(
                    [None if S is None else np.asarray(S)[:, sk] for S in sblocks],
                    cl,
                    Nb,
                    prime_vec[i],
                )
            elif cols is not None:
                cl = list(cols)
                rr = _core.sym_rref_mod(np.vstack(blocks)[:, cl].astype(np.float64), prime_vec[i])
                Nb = run.mtot + 1
                sk = [c * Nb + j for c in cl for j in range(Nb)]
                out[i] = series_stack(
                    {
                        "ok": True,
                        "R": np.asarray(rr["R"], dtype=np.int64).reshape(int(rr["rank"]), len(cl)),
                        "pivots": np.atleast_1d(rr["piv"]).astype(np.int64),
                        "rank": int(rr["rank"]),
                        "dim": len(cl),
                    },
                    [None if S is None else S[:, sk] for S in sblocks],
                    len(cl),
                    Nb,
                    prime_vec[i],
                    run.cores,
                )
            else:
                rr = _core.sym_rref_mod(np.vstack(blocks).astype(np.float64), prime_vec[i])
                out[i] = series_stack(
                    {
                        "ok": True,
                        "R": np.asarray(rr["R"], dtype=np.int64).reshape(int(rr["rank"]), self.nz_wide),
                        "pivots": np.atleast_1d(rr["piv"]).astype(np.int64),
                        "rank": int(rr["rank"]),
                        "dim": self.nz_wide,
                    },
                    sblocks,
                    self.nz_wide,
                    run.mtot + 1,
                    prime_vec[i],
                    run.cores,
                )
        short = [i for i in range(n_p) if out[i].get("short")]
        if short and self.raise_order():
            again = self.chunk([point_list[i] for i in short], [prime_vec[i] for i in short], Nt, cols, conds, touch)
            for i, o in zip(short, again):
                out[i] = o
        return out

    hom_kind = "resting states"
    hom_tries = 4

    def hom_prepare(self, point):
        """Vary the parameters of the resting solve and the logarithms of the recast bases."""
        self.hom_params = list(self.solve_param_names) + [nm for nm in self.l_names if nm not in self.solve_param_names]

    def rest_point(self, point, q):
        """The drawn `point` with every condition at rest modulo `q`, as for the saturation (sat_prep): the private
        parameters of a condition without a resting state there are redrawn; None where no draw yields one."""
        if self.curve:
            return point
        why = self.run.ss_why
        try:
            return self.sat_prep(point, q)
        finally:
            self.run.ss_why = why

    def wide_scale(self, point, q):
        """Per wide column the factor of the column in the kernel at `point` modulo `q` (cond_local): the resting
        value of a state column in log form, else one; None where a condition cannot be solved."""
        out = np.ones(self.nz_wide, dtype=np.int64)
        for mi, ci in enumerate(self.equil_conds):
            sc0 = self.solve_cond(point, q, ci)
            if sc0 is None:
                return None
            if sc0.get("cont"):
                continue
            xv = np.asarray(sc0["ptc"], dtype=np.int64)[self.joint_state_slot] % q
            zc = {self.z_index_local[z] for z in self.zero_of(ci) if z in self.z_index_local}
            for m, lc in enumerate(self.log_cols):
                out[self.wide_cols[mi][lc]] = 1 if lc in zc else int(xv[m])
        return out

    def rest_env(self, point, q):
        """The resting states of each condition at `point` modulo `q` as X_c<k>, and as X with one condition, from
        the solutions used by the kernel there; None where a condition cannot be solved."""
        run = self.run
        env = {}
        if self.curve:
            # a curve sample has the resting states at eps = 0 only; the entries in them are not checked
            return env
        for mi, ci in enumerate(self.equil_conds):
            sc0 = self.solve_cond(point, q, ci)
            if sc0 is None:
                return None
            for nm in self.state_base:
                sl = run.slot(nm)
                if sl is not None:
                    env[f"{nm}_c{mi + 1}"] = int(sc0["ptc"][sl]) % q
                    if self.kc == 1:
                        env[nm] = env[f"{nm}_c{mi + 1}"]
        return env

    def hom_env(self, point, q, mi_plain=None):
        """Leaves at `point`, resting states as X_c<k> (X in `mi_plain`); None where a condition cannot be solved."""
        env = {nm: int(point[i]) for i, nm in enumerate(self.run.leaf_names) if i < len(point)}
        for mi, ci in enumerate(self.equil_conds):
            # the resting state at the point itself, not a series continued to it
            sol = self.solve_direct(point, q, ci)
            if sol is None:
                return None
            for nm, v in sol["sol"]["val_by"].items():
                env[f"{nm}_c{mi + 1}"] = int(v) % q
                if mi == mi_plain:
                    env[nm] = int(v) % q
        return env

    def hom_line(self, point, d, T, p, Nt):
        """Wide series rows along theta0 + t d, each condition's chain started at the resting state on the line."""
        run = self.run
        sp = set(self.solve_param_names)
        blocks = []
        self.hom_states = []
        for mi in range(self.kc):
            ci = self.equil_conds[mi]
            ref = self.solve_cond(point, p, ci)
            if ref is not None and ref.get("cont"):
                ref = self.solve_direct(point, p, ci)
            if ref is None:
                return None
            pv = self.joint_pv(point, p)
            dv = {k: v for k, v in d.items() if k in sp}
            try:
                sol = continue_resting_state(
                    self.models[ci],
                    list(self.real_state_names),
                    list(self.solve_param_names),
                    pv["param_vals"],
                    dv,
                    ref["sol"]["val_by"],
                    p,
                    int(T),
                    forcings=self.held_of(ci) or None,
                )
            except SYMPY_FAILS as exc:
                sympy_fail(exc)
                sol = None
            except ROUTE_FAILS as exc:
                swallow(exc, "homotopy continuation")
                sol = None
            if sol is None or not sol.get("ok"):
                return None
            ptc = np.array(ref["ptc"], dtype=np.int64)
            ser = np.zeros((run.n_leaves, T), dtype=np.int64)
            self.hom_states.append({nm: [int(x) % p for x in vals[: T + 1]] for nm, vals in sol["val_by"].items()})
            for nm, vals in sol["val_by"].items():
                sl = run.slot(nm)
                if sl is None:
                    continue
                v = [int(x) % p for x in vals]
                ptc[sl] = v[0]
                ser[sl, :] = v[1 : 1 + T]
            for nm, v in d.items():
                sl = run.slot(nm)
                if sl is not None and (nm in sp or nm in self.l_names):
                    ser[sl, 0] = int(v) % p
            for nm in self.zero_of(ci):
                sl = run.slot(nm)
                if sl is not None:
                    ptc[sl] = 0
                    ser[sl, :] = 0
            try:
                chain = run.chain_tapes(run.chain_groups[run.chain_idx[ci]]) if run.has_gaps else [run.tapes[ci]]
                nt_c = [run.nt_cap[mi]] if run.has_gaps and len(run.nt_cap) == self.kc else []
                obs = _core.sym_obs_null_chain(
                    [chain],
                    run.n_leaves,
                    run.n_states,
                    self.z_slots_local,
                    ptc % p,
                    p,
                    int(Nt),
                    int(run.mtot) if run.has_gaps else 0,
                    1,
                    nt_c,
                    ser % p,
                    int(T),
                )
            except ROUTE_FAILS as exc:
                swallow(exc, "homotopy series")
                obs = None
            if not ok(obs):
                return None
            loc = self.cond_local(mi, obs, {"sol": sol, "ptc": ptc, "ser": ser, "cont": True}, p)
            if loc is None or loc["S"] is None:
                return None
            blocks.append(series_embed(loc["S"], int(loc["N"]), list(self.wide_cols[mi]), self.nz_wide, p))
        return np.vstack(blocks)

    def pinned(self):
        """The per-condition state columns that are zero in the condition."""
        base = set(self.state_base)
        return [f"{z}|c{mi + 1}" for mi in range(self.kc) for z in self.zero_of(self.equil_conds[mi]) if z in base]
