"""Resting states over GF(p): backward and forward solves, continuation and warm-up across worker processes."""

import contextlib
import copy
import os
import time

import flint
import numpy as np
import sympy as spy

from ... import _core, session, state
from ...errors import ROUTE_FAILS, SYMPY_FAILS, BalanceSizeError, InputError, swallow, sympy_fail
from ...gfp import PRIMES, exp_rows, random_point, uniform_point, verify_prime
from ...par import process_map
from ...sym.continuation import continue_resting_state
from ...sym.factor import factor_list
from ...sym.gfpoly import _compile_linear_plan
from ...sym.modp import _eval_terms
from ...sym.msolve import MsolveMissingError, msolve_threads
from ...sym.restforward import JOINT, solve_forward_modular
from ...sym.steady import (
    H2,
    _branch_key,
    _ss_compile,
    conjugate,
    conjugate_proven,
    pin_branch,
    resting_kind,
    solve_steady_state_modular,
)
from ..bound import balance_degrees
from ..forward import SolveRates


def _cramer_degree(polys, states):
    """A degree bound for det(A) and the Cramer numerators of balances A x + b; None unless affine and square."""
    polys = [P for P in polys if P != 0]
    if not states or len(polys) != len(states):
        return None
    dA, db = 0, 0
    try:
        for P in polys:
            Q = spy.Poly(P, *states)
            if Q.total_degree() > 1:
                return None
            for mono, c in Q.terms():
                d = int(spy.Poly(c, *sorted(c.free_symbols, key=str)).total_degree()) if c.free_symbols else 0
                if sum(mono):
                    dA = max(dA, d)
                else:
                    db = max(db, d)
    except (spy.PolynomialError, *SYMPY_FAILS) as exc:
        if not isinstance(exc, spy.PolynomialError):
            sympy_fail(exc)
        return None
    n = len(states)
    return max(n * dA, (n - 1) * dA + db)


class RestingStates:
    """Resting-state solves of a joint system, mixed into JointSystem, whose constructor sets their attributes."""

    def zero_of(self, ci):
        """The states that condition ci forces to zero at rest."""
        if ci < len(self.run.cond_zero_states):
            z = self.run.cond_zero_states[ci] or []
            return [s for s in z if s in self.state_names and s not in self.held_state_params]
        return []

    def held_of(self, ci):
        """The held states of condition `ci`: those held by the solve and those the condition forces to zero."""
        return list(dict.fromkeys(self.solve_held + self.zero_of(ci)))

    def joint_pv(self, point, p):
        """Parameter, log and held-pivot values of a point for the steady-state solve."""

        def val(nm):
            s = self.run.slot(nm)
            return 0 if s is None else int(point[s]) % p

        return {
            "param_vals": {nm: val(nm) for nm in self.solve_param_names},
            "l_vals": {nm: val(nm) for nm in self.l_names} if self.l_names else None,
            "held_vals": {nm: val(self.held_param_of[nm]) for nm in self.held_names} if self.held_names else None,
        }

    def solve_key(self, p, pv, ci):
        """Cache key of the steady state solve of condition `ci` at the values `pv` mod `p`."""
        return (
            self.model_key[ci],
            p,
            tuple(pv["param_vals"][n] for n in self.model_params[ci]),
            tuple((pv["l_vals"] or {}).values()),
            tuple((pv["held_vals"] or {}).values()),
        )

    def solve_raw(self, p, pv, ci):
        """The modular steady state of condition `ci` at the values `pv` (`ok` False without one), None on an error."""
        run = self.run
        ev_c = run.t0events[ci] if ci < len(run.t0events) and run.t0events[ci] else None
        t0 = time.monotonic()
        try:
            out = solve_steady_state_modular(
                model=self.models[ci],
                state_names=list(self.real_state_names),
                param_names=list(self.solve_param_names),
                param_vals=pv["param_vals"],
                prime=p,
                forcings=self.held_of(ci) or None,
                t0events=ev_c,
                recast=self.recast or None,
                l_vals=pv["l_vals"],
                joint_mode=True,
                held_states=pv["held_vals"] if self.held_names else None,
            )
        except MsolveMissingError:
            raise
        except SYMPY_FAILS as exc:
            sympy_fail(exc)
            out = None
        except ROUTE_FAILS as exc:
            swallow(exc, "resting-state solve")
            out = None
        self.solve_secs[0] += time.monotonic() - t0
        self.solve_secs[1] += 1
        if state.env("SOLVEDIAG"):
            print(f"[sym]   solve cond {ci + 1}, pid {os.getpid()}: {time.monotonic() - t0:.1f}s")
        return out

    def curve_mode(self):
        """Whether reconstruction and checks use curves of the resting variety (continued conditions, kernels at eps
        = 1) instead of points at which every condition is solved directly."""
        if self.curve is None:
            self.curve = self._curve_needed()
        return self.curve

    def direct_caps(self):
        """The short caps of msolve for direct solutions in curve mode: a point beyond them is skipped like a pole."""
        from .. import work

        return work.quick_msolve() if self.curve else contextlib.nullcontext()

    def _curve_needed(self):
        """Whether every resting condition can be continued and a direct solution at a random point exceeds the short
        caps of msolve, so that curves are required; NORESTCURVE excludes them, RESTCURVE omits the test of the
        direct solution."""
        if state.env("NORESTCURVE") or not self.equil_conds:
            return False
        if not all(self.cont_eligible(ci) for ci in self.equil_conds):
            return False
        if state.env("RESTCURVE"):
            return True
        from .. import work

        p = PRIMES[0]
        point = random_point(self.run.n_leaves, seed=session.current().seed("curve probe") % (1 << 31))
        pv = self.joint_pv(point, p)
        reps = {self.model_key[ci]: ci for ci in self.equil_conds}
        with work.quick_msolve():
            for ci in reps.values():
                sol = self.solve_raw(p, pv, ci)
                if sol is not None and not sol.get("ok") and "cap" in str(sol.get("why", "")):
                    return True
        return False

    _ROUTE = ("cont_off", "fwd_on", "fwd_rates", "fwd_banned", "fwd_sel")

    def route_state(self):
        """The settings that are modified by solves and used by later ones."""
        return {k: copy.copy(getattr(self, k)) for k in self._ROUTE}

    def set_route_state(self, st):
        """Restore a route_state()."""
        for k, v in st.items():
            setattr(self, k, copy.copy(v))

    def merge_route_states(self, base, states):
        """Route state after items that each started from `base`, merged in item order."""
        out = {k: copy.copy(v) for k, v in base.items()}
        for st in states:
            out["cont_off"] = [a or b for a, b in zip(out["cont_off"], st["cont_off"])]
            out["fwd_on"] = out["fwd_on"] and st["fwd_on"]
            out["fwd_banned"] = list(dict.fromkeys(out["fwd_banned"] + st["fwd_banned"]))
            if out["fwd_rates"] is None:
                out["fwd_rates"] = st["fwd_rates"]
            if out["fwd_sel"] == base["fwd_sel"]:
                out["fwd_sel"] = st["fwd_sel"]
        self.set_route_state(out)

    def rest_kind(self, p, pv, ci):
        """resting_kind() of condition `ci` at the values `pv`."""
        return resting_kind(
            self.models[ci],
            list(self.real_state_names),
            list(self.solve_param_names),
            pv["param_vals"],
            p,
            forcings=self.held_of(ci) or None,
            held_states=pv["held_vals"] if self.held_names else None,
        )

    def warm_solves(self, pts, primes, conds=None):
        """The solve cache for a batch of points, in forked workers."""
        run = self.run
        if self.warm_off or run.cores <= 1:
            return
        # the mean solve time decides only where the solves run, not their values
        if self.solve_secs[1] >= 2 and self.solve_secs[0] < 0.02 * self.solve_secs[1]:
            return
        if conds is None:
            conds = self.equil_conds
        jobs, seen = [], set()
        for pt, p in zip(pts, primes):
            pv = self.joint_pv(pt, p)
            for ci in conds:
                if self.cont_active(ci):
                    continue
                key = self.solve_key(p, pv, ci)
                if key in self.solve_cache or key in seen:
                    continue
                seen.add(key)
                jobs.append({"key": key, "ci": ci, "p": p, "pv": pv})
        if len(jobs) < 2:
            return
        t0 = time.monotonic()
        res = process_map(lambda j: self._warm_one(j), jobs, min(run.cores, len(jobs)), on_error=lambda j: None)
        if run.timing:
            print(
                f"[sym] warm fill: {len(jobs)} solve(s), fork x{min(run.cores, len(jobs))}, "
                f"{time.monotonic() - t0:.1f}s"
            )
        for j, r in zip(jobs, res):
            if r is not None:
                self.solve_cache[j["key"]] = r if r.get("ok") else {"ok": False}

    def _warm_one(self, job):
        """One solve of warm_solves(), under the caps of a direct solve."""
        with self.direct_caps():
            return self.solve_raw(job["p"], job["pv"], job["ci"])

    def _seed(self, point, p, sol, ci, rates=None):
        """The point with the solved resting states (and rates) in the leaves."""
        run = self.run
        ptc = np.array(point[: run.n_leaves], dtype=np.int64)
        for r, v in (rates or {}).items():
            s = run.slot(r)
            if s is not None:
                ptc[s] = int(v) % p
        for nm in self.real_state_names:
            s = run.slot(nm)
            v = sol["val_by"].get(nm)
            if s is not None and v is not None:
                ptc[s] = int(v) % p
        for nm in self.zero_of(ci):
            s = run.slot(nm)
            if s is not None:
                ptc[s] = 0
        return {"sol": sol, "ptc": ptc}

    def solve_cond(self, point, p, ci):
        """Condition ci solved at the point (continued where that applies), cached."""
        if self.cont_active(ci) and (self.diag is None or self.curve or self.base_key(point, p) in self.diag_ref):
            cr = self.cont_cond(point, p, ci)
            self.cont_trace(ci, cr is not None)
            if cr is not None:
                return cr
            self.cont_off[ci] = True
        return self.solve_direct(point, p, ci)

    def solve_direct(self, point, p, ci):
        """Condition ci solved at the point itself, cached."""
        pv = self.joint_pv(point, p)
        key = self.solve_key(p, pv, ci)
        sol = self.solve_cache.get(key)
        if sol is None:
            with msolve_threads(self.run.cores_call), self.direct_caps():
                sol = self.solve_raw(p, pv, ci)
            self.solve_cache[key] = {"ok": False} if sol is None or not sol.get("ok") else sol
        if sol is None or not sol.get("ok"):
            return None
        if p == verify_prime() and not self.at_check_point(sol, p, ci):
            return None
        return self._seed(point, p, sol, ci)

    def at_check_point(self, sol, p, ci):
        """Whether a resting state solved modulo the verification prime is accepted: no zero state where the balances
        are not solved by linear elimination."""
        if self.rest_system(ci, pinned=False)[3]:
            return True
        held = set(self.held_names)
        return all(int(v) % p for k, v in sol["val_by"].items() if k not in held)

    def rest_jacobian_regular(self, ci, point, q, tries=8):
        """Whether the resting Jacobian of condition `ci` is invertible at a resting point: the base point modulo the
        first engine prime, else the first of `tries` points uniform modulo `q` that solve; in curve mode the seed of
        a lift, at which the Newton steps require an invertible Jacobian."""
        if self.curve:
            sc0 = self.solve_cond(point, PRIMES[0], ci)
            if sc0 is not None and sc0.get("cont"):
                return True
        sol = self.solve_direct(point, PRIMES[0], ci)
        p = PRIMES[0]
        for k in range(tries + 1):
            if sol is not None:
                break
            p = q
            sol = self.solve_direct(uniform_point(len(point), q, session.current().seed("jacobian point", k)), q, ci)
        if sol is None:
            return False
        jx = sol["sol"].get("df_jx") or []
        if not len(jx):
            return True
        M = np.array([[int(x) % p for x in row] for row in jx], dtype=np.int64)
        return M.shape[0] == M.shape[1] and int(_core.sym_rref_mod(M.astype(np.float64), p)["rank"]) == M.shape[0]

    def solve_fwd(self, *args, **kw):
        """solve_forward_modular() with the cores of a call that runs alone assigned to msolve."""
        with msolve_threads(self.run.cores_call):
            return solve_forward_modular(*args, **kw)

    def forward_rest(self, point, p, ci):
        """A resting point of condition `ci` drawn forward: states and parameters from `point`, the turnover rates and
        the states of the plan solved from the balances; None where the solve is singular or does not apply."""
        run = self.run
        if self.recast or self.l_names:
            return None

        def rd(nm):
            s = run.slot(nm)
            return 0 if s is None else int(point[s]) % p

        zero = set(self.zero_of(ci)) | set(run.equil_zero_states)
        sv = {nm: 0 if nm in zero else rd(nm) for nm in self.real_state_names}
        for h in self.held_names:
            sv[h] = rd(self.held_param_of[h])
        try:
            sol = self.solve_fwd(
                self.models[ci],
                list(self.real_state_names),
                list(self.solve_param_names),
                sv,
                {nm: rd(nm) for nm in self.solve_param_names},
                p,
                forcings=self.held_of(ci) or None,
                held=self.held_names or None,
            )
        except SYMPY_FAILS as exc:
            sympy_fail(exc)
            return None
        except ROUTE_FAILS as exc:
            swallow(exc, "forward resting point")
            return None
        if state.env("FWDDIAG") and (sol is None or not sol.get("ok")):
            print("[fwddiag] forward resting point:", "error" if sol is None else sol.get("why"))
        if sol is None or not sol.get("ok") or any(run.slot(r) is None for r in sol["rates"]):
            return None
        return self._seed(point, p, sol, ci, rates=sol["rates"])

    def on_forward_component(self, point, p, ci, fwd):
        """Whether the resting state of condition `ci`, continued to `point`, lies on the component parametrized by
        the forward solve of `fwd`: the balances are regular in the unknowns of that solve along the continuation,
        over GF(p)((eps))."""
        sc0 = self.solve_cond(point, p, ci)
        if sc0 is None or not sc0.get("cont"):
            return False
        sol, fs = sc0["sol"], fwd["sol"]
        jx, jt, xcols = sol["df_jx"], sol["df_jt"], list(sol["df_state_cols"])
        cols = []
        for u in fs["state_solve"]:
            if u == JOINT:
                continue
            if u not in xcols:
                return False
            cols.append([r[xcols.index(u)] for r in jx])
        for r in fs["solve_rates"]:
            if r not in jt:
                return False
            cols.append(jt[r])
        n = len(jx)
        if n == 0 or len(cols) != n:
            return n == 0 and not cols
        N = min(len(x) for col in cols for x in col)
        S = np.zeros((n, n * N), dtype=np.int64)
        for c, col in enumerate(cols):
            for i in range(n):
                S[i, c * N : (c + 1) * N] = [int(x) % p for x in col[i][:N]]
        return int(_core.sym_series_rank(S, n, N, p, [])["rank"]) == n

    def cert_bases(self, point, p, tries=8):
        """(bases, drawn): per resting condition the start of the Lie order certificate, the resting point at `point`
        where the condition is solved there, else a resting point drawn forward on the component of the continuation
        to `point`; `drawn` whether any is drawn. A string states the reason where none is available."""
        out, drawn = [], False
        for ci in self.equil_conds:
            sc0 = self.solve_cond(point, p, ci)
            if sc0 is None:
                return "no resting state at the base point"
            if sc0.get("cont") and not self.curve_mode():
                sc0 = self.solve_direct(point, p, ci) or sc0
            if not sc0.get("cont"):
                out.append(np.asarray(sc0["ptc"], dtype=np.int64) % p)
                continue
            fwd = None
            for k in range(tries):
                pt = uniform_point(len(point), p, session.current().seed("forward certificate point", k))
                fwd = self.forward_rest(pt, p, ci)
                if fwd is not None:
                    break
            if fwd is None:
                return "a continued condition has no resting point drawn forward"
            if not self.on_forward_component(point, p, ci, fwd):
                return "a continued condition is not shown to rest on the component of the forward draws"
            out.append(np.asarray(fwd["ptc"], dtype=np.int64) % p)
            drawn = True
        return out, drawn

    def rest_system(self, ci, pinned=True):
        """(balances, states, parameters, linear) of the resting solve of condition `ci`: held pivots as parameters,
        with `pinned` each split balance replaced by the factor pinned in the session."""
        held = tuple(sorted(self.held_names))
        c = _ss_compile(
            list(self.models[ci]),
            list(self.real_state_names),
            list(self.solve_param_names),
            set(self.held_of(ci)),
            held,
        )
        params, states, polys, linear, plan = list(c[0]), list(c[1]), list(c[2]), c[9], c[11]
        if plan is not None:
            keep = [(s, P) for s, P in zip(states, polys) if str(s) not in set(held)]
            states, polys, params, linear = [s for s, _ in keep], [P for _, P in keep], list(plan[1]), plan[4]
        ses = state.get("session")
        pin = None if ses is None or not pinned else ses.pins.get(_branch_key(tuple(polys), tuple(states)))
        if pin:
            polys = [_pinned_factor(P, pin, states) for P in polys]
            linear = _compile_linear_plan(polys, states, params)[0]
        return polys, states, params, linear

    def rest_degree(self, ci, point, eliminate=True):
        """{"bezout", "jac", "extra"} of the resting balances of condition `ci` when every root selected by the
        solves lies on one component over Q(theta), else {"why"}; `eliminate` solves linear states before the
        conjugacy test."""
        polys, states, params, linear = self.rest_system(ci)
        k = self.equil_conds.index(ci) + 1
        bd = balance_degrees(polys)
        if bd is None:
            return {"why": f"the resting balances of condition {k} have no degree bound"}
        # balances affine in the states rest at one point per regular parameter value, a single component
        e = _cramer_degree(polys, states)
        if not linear and e is None:
            pv = self.joint_pv(point, PRIMES[0])
            vals = dict(pv["param_vals"], **(pv["held_vals"] or {}))
            if any(str(s) not in vals for s in params):
                return {"why": f"the resting balances of condition {k} read a coordinate without a sample value"}
            at = {s: int(vals[str(s)]) for s in params}
            proven = conjugate_proven(tuple(polys), tuple(states), at, eliminate)
            conj = True if proven else conjugate(tuple(polys), tuple(states), at, eliminate)
            if conj is True and not proven:
                return {"why": f"the resting states of condition {k} are conjugate over Q(theta) only " + H2}
            if conj is not True:
                return {
                    "why": f"the resting states of condition {k} have "
                    + (
                        "several branches over Q(theta)"
                        if conj is False
                        else "branches that are not decided over Q(theta)"
                    )
                }
        if e is not None and 1 + e < bd[0]:
            # x = adj(A) b / det(A): a form of degree D in the coordinates and states composes to degree D (1 + e),
            # and the solve leaves the graph only where det(A), of degree at most e, vanishes
            return {"bezout": 1 + e, "jac": bd[1], "extra": e}
        return {"bezout": bd[0], "jac": bd[1], "extra": bd[0]}

    def solve_cond_fwd(self, point, p, ci, solve_rates):
        """States from the point and the turnover rates solved linearly (every prime)."""
        run = self.run

        def rd(nm):
            s = run.slot(nm)
            return 0 if s is None else int(point[s]) % p

        sv = {nm: rd(nm) for nm in self.real_state_names}
        pv = {nm: rd(nm) for nm in self.solve_param_names}
        key = (
            self.model_key[ci],
            p,
            tuple(sv.values()),
            tuple(pv.values()),
            solve_rates.key() if hasattr(solve_rates, "key") else tuple(solve_rates),
            tuple(self.held_of(ci)),
        )
        sol = self.fwd_solve_cache.get(key)
        if sol is None:
            try:
                sol = self.solve_fwd(
                    self.models[ci],
                    list(self.real_state_names),
                    list(self.solve_param_names),
                    sv,
                    pv,
                    p,
                    forcings=self.held_of(ci) or None,
                    solve_rates=list(solve_rates),
                    state_solve=list(getattr(solve_rates, "state_solve", [])),
                    held=self.held_names or None,
                )
            except SYMPY_FAILS as exc:
                sympy_fail(exc)
                sol = None
            except ROUTE_FAILS as exc:
                swallow(exc, "forward seed")
                sol = None
            if len(self.fwd_solve_cache) > 2000:
                self.fwd_solve_cache.clear()
            self.fwd_solve_cache[key] = {"ok": False} if sol is None else sol
        if sol is None or not sol.get("ok"):
            return None
        return self._seed(point, p, sol, ci, rates=sol.get("rates"))

    def base_key(self, point, p):
        """Key of the diagonal base of a point: the values of the point off Z."""
        jp = self.joint_pv(point, p)
        z = set(self.diag.Z)
        return (p, tuple(v for n, v in jp["param_vals"].items() if n not in z), tuple((jp["held_vals"] or {}).values()))

    def fwd_seed(self, point, p):
        """The first condition solved forward, at Z = 0 under the diagonal start; the rates are written into the
        point."""
        run = self.run
        diag = self.diag
        sv = {nm: (0 if run.slot(nm) is None else int(point[run.slot(nm)]) % p) for nm in self.real_state_names}
        pv = self.joint_pv(point, p)["param_vals"]
        forc = list(self.held_of(self.fwd_cond))
        keep = list(self.fwd_banned)
        if diag is not None:
            pv = dict(pv, **{z: 0 for z in diag.Z})
            sv.update({s: 0 for s in diag.S})
            forc = list(dict.fromkeys(forc + diag.S))
            keep = list(dict.fromkeys(diag.Z + diag.dead + keep))

        def solve():
            fr = self.fwd_rates
            try:
                return self.solve_fwd(
                    self.models[self.fwd_cond],
                    list(self.real_state_names),
                    list(self.solve_param_names),
                    sv,
                    pv,
                    p,
                    forcings=forc or None,
                    solve_rates=list(fr) if fr is not None else None,
                    state_solve=list(fr.state_solve) if fr is not None else None,
                    keep_free=keep or None,
                    held=self.held_names or None,
                )
            except SYMPY_FAILS as exc:
                sympy_fail(exc)
                return None
            except ROUTE_FAILS as exc:
                swallow(exc, "forward seed")
                return None

        sol = solve()
        if self.fwd_rates is None:
            for _ in range(5):
                if sol is None or not sol.get("ok"):
                    break
                z = [k for k, v in sol["rates"].items() if int(v) % p == 0]
                if not z:
                    break
                self.fwd_banned = list(dict.fromkeys(self.fwd_banned + z))
                keep = list(dict.fromkeys(keep + z))
                sol = solve()
        if sol is None or not sol.get("ok"):
            if state.env("FWDDIAG"):
                print("[fwddiag] forward seed failed:", "error" if sol is None else sol.get("why"))
            if self.fwd_rates is None:
                self.fwd_on = False
                if run.timing:
                    print("[sym] forward seed off:", "solve error" if sol is None else sol.get("why"))
            return None
        if self.fwd_rates is None:
            fr = SolveRates(sol["solve_rates"], sol.get("state_solve"))
            self.fwd_rates = fr
            if any(run.slot(r) is None for r in fr):
                self.fwd_on = False
                return None
        rv = [int(sol["rates"][r]) % p for r in self.fwd_rates]
        if any(v == 0 for v in rv):
            return None
        free = sorted(str(x) for x in self.real_state_names if x not in set(diag.S if diag is not None else ()))
        # the backward solves at other points take roots on the branch of the seed
        pin_branch(
            self.models[self.fwd_cond],
            list(self.real_state_names),
            list(self.solve_param_names),
            forc,
            self.held_names or None,
            {**pv, **sol["rates"], **sol["val_by"]},
            p,
        )
        session.note(
            "branches",
            f"forward seed: the resting states {', '.join(free) or '-'} drawn, the rates "
            f"{', '.join(map(str, self.fwd_rates))} solved from the balances; the result holds "
            "on the component of the resting set these values parametrize",
        )
        point = np.array(point, dtype=np.int64)
        for r, v in zip(self.fwd_rates, rv):
            point[run.slot(r)] = v
        if diag is None:
            self.solve_cache[self.solve_key(p, self.joint_pv(point, p), self.fwd_cond)] = sol
            return point
        x0 = {s: 0 for s in self.real_state_names}
        x0.update({str(k): int(v) % p for k, v in sol["val_by"].items()})
        x0.update({s: 0 for s in diag.S})
        if diag.pole({**self.joint_pv(point, p)["param_vals"], **{z: 0 for z in diag.Z}, **x0}, p):
            return None
        self.diag_ref[self.base_key(point, p)] = x0
        self._register_base(point, p, x0)
        return point

    def cont_eligible(self, ci):
        """Whether condition `ci` may be continued from the forward condition."""
        if getattr(self, "exp_rel_fn", None) is not None:
            return False
        if self.diag is not None:
            return self.fwd_on and ci in self.equil_conds
        return (
            self.fwd_on
            and self.run.has_gaps
            and ci != self.fwd_cond
            and self.model_key[ci] != self.model_key[self.fwd_cond]
            and not self.held_names
        )

    def cont_active(self, ci):
        """Whether condition `ci` is eligible for continuation and the continuation is enabled."""
        return self.cont_eligible(ci) and not self.cont_off[ci]

    def cont_trace(self, ci, success):
        """Print once per condition whether the continuation of the condition succeeded, when timing is on."""
        if self.cont_seen[ci] or not self.run.timing:
            return
        self.cont_seen[ci] = True
        print(f"[sym] condition {ci + 1}: " + ("continued" if success else "continuation failed, solved directly"))

    def cont_params(self, ci):
        """The parameters along which condition `ci` is continued."""
        if self.diag is not None:
            return [z for z in self.diag.Z if z in set(self.model_params[ci])]
        base = set(self.model_params[self.fwd_cond])
        return [n for n in self.model_params[ci] if n not in base]

    def curve_base(self, point, p):
        """(moved, x0) in curve mode: a forward seed at Z = 0 with resting states x0 and the parameters off Z that
        change along the line to `point`, with their values at the seed; the registered seed with the fewest such
        parameters, else the seed of the point itself, whose rates change. None where no seed applies."""
        key = (p, np.asarray(point[: self.run.n_leaves], dtype=np.int64).tobytes())
        if key in self.curve_seeds:
            return self.curve_seeds[key]
        jp = self.joint_pv(point, p)
        tv, th = jp["param_vals"], tuple((jp["held_vals"] or {}).values())
        best = None
        for bv, bh, x0 in self.curve_bases.get(p, ()):
            if bh != th:
                continue
            mv = {n: v for n, v in bv.items() if tv.get(n) != v}
            if best is None or len(mv) < len(best[0]):
                best = (mv, x0)
        if best is None or len(best[0]) > len(self.fwd_rates or ()):
            seeded = self.fwd_seed(point, p)
            if seeded is not None:
                z = set(self.diag.Z)
                sv = self.joint_pv(seeded, p)["param_vals"]
                mv = {n: v for n, v in sv.items() if n not in z and tv.get(n) != v}
                x0 = self.diag_ref.get(self.base_key(seeded, p))
                if x0 is not None and (best is None or len(mv) < len(best[0])):
                    best = (mv, x0)
        if len(self.curve_seeds) > 4000:
            self.curve_seeds.clear()
        self.curve_seeds[key] = best
        return best

    def _register_base(self, point, p, x0):
        """Register a forward seed as a base of curves; the first seeds and the most recent ones are retained."""
        jp = self.joint_pv(point, p)
        z = set(self.diag.Z)
        bases = self.curve_bases.setdefault(p, [])
        bases.append(
            ({n: v for n, v in jp["param_vals"].items() if n not in z}, tuple((jp["held_vals"] or {}).values()), x0)
        )
        if len(bases) > 64:
            del bases[8]

    def cont_cond(self, point, p, ci):
        """Condition ci continued along the parameters of ci from the first condition; in curve mode a point off the
        forward seed is reached on a line from a seed, along Z and the parameters in which the two differ."""
        run = self.run
        pv = self.joint_pv(point, p)
        key = ("cont", self.solve_key(p, pv, ci), self.cont_t)
        sol = self.solve_cache.get(key)
        moved, rest = {}, None
        if self.diag is not None:
            rest = self.diag_ref.get(self.base_key(point, p))
            if rest is None and self.curve:
                cb = self.curve_base(point, p)
                if cb is None:
                    return None
                moved, rest = cb
                if state.env("CURVEDIAG"):
                    print(f"[curvediag] line moves {len(moved)} parameters", flush=True)
        if sol is None:
            if self.diag is None:
                ref = self.solve_cond(point, p, self.fwd_cond)
                rest = None if ref is None else ref["sol"]["val_by"]
            if rest is None:
                return None
            priv = self.cont_params(ci)
            pv0 = dict(pv["param_vals"])
            for n in priv:
                pv0[n] = 0
            pv0.update(moved)
            dirs = {n: pv["param_vals"][n] for n in priv}
            dirs.update({n: (pv["param_vals"][n] - v) % p for n, v in moved.items()})
            try:
                sol = continue_resting_state(
                    self.models[ci],
                    list(self.real_state_names),
                    list(self.solve_param_names),
                    pv0,
                    dirs,
                    rest,
                    p,
                    self.cont_t,
                    forcings=self.held_of(ci) or None,
                    held={n: 0 for n in self.held_names} or None,
                )
            except SYMPY_FAILS as exc:
                sympy_fail(exc)
                sol = None
            except ROUTE_FAILS as exc:
                swallow(exc, "continuation")
                sol = None
            success = sol is not None and sol.get("ok") and self.in_torus(sol, ci)
            self.solve_cache[key] = sol if success else {"ok": False}
            if not success:
                return None
        elif not sol.get("ok"):
            return None
        ptc = np.array(point[: run.n_leaves], dtype=np.int64)
        ser = np.zeros((run.n_leaves, self.cont_t), dtype=np.int64)
        for nm, vals in sol["val_by"].items():
            sl = run.slot(nm)
            if sl is None:
                continue
            v = [int(x) % p for x in vals]
            ptc[sl] = v[0]
            ser[sl, :] = v[1 : 1 + self.cont_t]
        for nm in self.cont_params(ci):
            sl = run.slot(nm)
            if sl is None:
                continue
            ser[sl, 0] = ptc[sl] % p
            ptc[sl] = 0
        for nm, v in moved.items():
            sl = run.slot(nm)
            if sl is not None:
                ser[sl, 0] = (ptc[sl] - v) % p
                ptc[sl] = v % p
        for nm in self.zero_of(ci):
            sl = run.slot(nm)
            if sl is not None:
                ptc[sl] = 0
        self.cont_primes.add(p)
        return {"sol": sol, "ptc": ptc, "ser": ser, "cont": True}

    def in_torus(self, sol, ci):
        """Whether a continued resting state leaves the zero set of the diagonal start."""
        if self.diag is None:
            return True
        return all(
            any(int(v) for v in sol["val_by"][s])
            for s in self.diag.S
            if s in sol["val_by"] and s not in self.held_of(ci)
        )

    @staticmethod
    def sol_at(sol, k):
        """The df payload of a continued solve at eps^k."""
        return {
            "df_jx": [[int(x[k]) for x in r] for r in sol["df_jx"]],
            "df_jt": {th: [int(x[k]) for x in col] for th, col in sol["df_jt"].items()},
            "df_state_cols": sol["df_state_cols"],
            "df_param_cols": sol["df_param_cols"],
        }

    def rest_chart(self, point, p):
        """Raise an InputError where the resting values of the states inside non-rational terms do not vary
        independently of the parameters inside these terms at `point`, which is required for drawing the leaves at
        rest independently."""
        rel = getattr(self, "exp_rel", None)
        if rel is None or not self.run.multi.get("rest_aux") or getattr(self, "chart_checked", False):
            return
        self.chart_checked = True
        z_rel = set(str(z) for z in rel["z"])
        held = set(self.held_names)
        H = [x for x in self.real_state_names if x in z_rel and x not in held]
        if not H:
            return
        A = [z for z in z_rel if z not in set(self.real_state_names) and z in self.z_index_local]
        cols = sorted({self.z_index_local[z] for z in A + H if z in self.z_index_local})
        for mi, ci in enumerate(self.equil_conds):
            sc0 = self.solve_direct(point, p, ci)
            if sc0 is None:
                return
            e_m = exp_rows(rel, self.exp_rel_fn, self.znames_local, np.asarray(sc0["ptc"], dtype=np.int64), p)
            if e_m is None:
                return
            zc = [self.z_index_local[z] for z in self.zero_of(ci) if z in self.z_index_local]
            e_z = np.zeros((len(zc), self.nz_local), dtype=np.int64)
            for i, c in enumerate(zc):
                e_z[i, c] = 1
            M = (
                np.vstack(
                    [self.df_rows(sc0["sol"], p), e_z, np.asarray(e_m, dtype=np.int64).reshape(-1, self.nz_local)]
                )
                % p
            )
            rest = [c for c in range(self.nz_local) if c not in set(cols)]

            def rank(X):
                return int(_core.sym_rref_mod(X.astype(np.float64), p)["rank"]) if X.size else 0

            # the tangent space of the resting set projects onto the columns `cols` exactly when deleting them keeps
            # the rank of the rows
            if rank(M[:, rest]) < rank(M):
                k = f" of condition {mi + 1}" if self.kc > 1 else ""
                raise InputError(
                    f"equilibrate: the resting values{k} of {', '.join(H)}, which enter "
                    f"non-rational terms, do not vary independently of the parameters inside these terms "
                    f"({', '.join(sorted(z for z in A if z in set(self.param_names) and not z.startswith('_')))}); "
                    f"no parameter outside these terms can be solved for them from the resting balances. "
                    f"Give the steady state through `trafo` or start from free initial values"
                )

    def sat_prep(self, point, P1=None, rounds=8):
        """A point with every resting state solved at P1; for failed conditions the private parameters are redrawn."""
        run = self.run
        P1 = PRIMES[0] if P1 is None else P1
        point = np.array(point, dtype=np.int64)
        for rnd in range(rounds + 1):
            if self.fwd_on:
                fp = self.fwd_seed(point, P1)
                if fp is not None:
                    point = fp
            failed = [self.equil_conds[0]] if self.solve_cond(point, P1, self.equil_conds[0]) is None else []
            if not failed:
                self.warm_solves([point], [P1])
                failed = [ci for ci in self.equil_conds[1:] if self.solve_cond(point, P1, ci) is None]
                if not failed:
                    self.rest_chart(point, P1)
                    return point
            run.ss_why = "joint solve failed for condition " + ", ".join(str(c + 1) for c in dict.fromkeys(failed))
            run.ss_why += self.free_rest_note(failed[0])
            redraw = list(dict.fromkeys(n for ci in failed for n in self.private_of[ci]))
            if any(len(self.private_of[ci]) == 0 for ci in failed):
                return None
            vals = random_point(len(redraw), seed=session.current().seed("redraw", point.tobytes(), rnd))
            for k, nm in enumerate(redraw):
                point[run.slot(nm)] = vals[k]
            if run.timing:
                print(
                    f"[sym] redraw {','.join(redraw)} for condition(s) "
                    f"{','.join(str(c + 1) for c in dict.fromkeys(failed))}"
                )
        return None

    def free_rest_note(self, ci):
        """Where the Jacobian of the resting balances of condition `ci` in the states is singular at a random point
        modulo a prime, a note that names the states of the kernel, which the balances do not determine; else ""."""
        notes = self.__dict__.setdefault("free_notes", {})
        if ci in notes:
            return notes[ci]
        notes[ci] = ""
        held = tuple(sorted(self.held_names))
        try:
            c = _ss_compile(
                list(self.models[ci]),
                list(self.real_state_names),
                list(self.solve_param_names),
                set(self.held_of(ci)),
                held,
            )
        except BalanceSizeError:
            return ""
        states, gens, jx = [str(x) for x in c[1]], c[5], c[6]
        keep = [i for i, x in enumerate(states) if x not in set(held)]
        if not keep:
            return ""
        p = PRIMES[0]
        pt = [int(v) % p for v in uniform_point(len(gens), p, session.current().seed("free rest note", ci))]
        M = flint.nmod_mat(len(keep), len(keep), p)
        for a, i in enumerate(keep):
            for b, j in enumerate(keep):
                M[a, b] = _eval_terms(jx[i][j], pt, p)
        K, nk = M.nullspace()
        if nk == 0:
            return ""
        free = sorted({states[keep[a]] for a in range(len(keep)) for k in range(nk) if int(K[a, k])})
        notes[ci] = (
            f"; the Jacobian of the resting balances in the states has rank {len(keep) - nk} of {len(keep)} at a "
            f"random point modulo p, and the kernel moves {', '.join(free)}, which the balances leave free"
        )
        return notes[ci]


def _pinned_factor(P, pin, states):
    """The first pinned factor of the balance `P`, else `P`."""
    try:
        fs = [F for F, _ in factor_list(P)[1] if F.free_symbols & set(states)]
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return P
    return next((F for F in fs if F in pin), P)
