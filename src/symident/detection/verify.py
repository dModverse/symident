"""Verification of reconstructed directions at fresh points and primes."""

import re

import numpy as np

from .. import _core, session
from ..gfp import invmod, mulmod, null_residues, uniform_point, verify_prime
from .closedform import eval_modq
from .forward import _free_cols

_IDENT = re.compile(r"[A-Za-z_][A-Za-z0-9_.]*")

# draws per try of verify_in_nullspace where the resting states must exist at the drawn point
_REST_DRAWS = 4


def verify_direction(entry, f, znames, leaf_names, point0, nt_used, kcall, residue_fn=None, tries=4):
    """Whether the direction matches the gauge null vector modulo the verification prime at a fresh seeded point."""
    if entry.get("vector") is None:
        return True
    q = verify_prime()
    leaves = set(leaf_names)
    for k in range(tries):
        pt = uniform_point(len(point0), q, session.current().seed("verify direction", f, k))
        rq = kcall(pt, q, int(nt_used))
        if not rq.get("ok"):
            continue
        aq = null_residues(rq, f, q) if residue_fn is None else residue_fn(rq, q, None)
        if aq is None:
            continue
        env = {nm: int(pt[i]) for i, nm in enumerate(leaf_names)}
        for nm, ex in entry["vector"].items():
            if nm not in znames:
                continue
            on_leaves = set(_IDENT.findall(str(ex))) <= leaves
            got = eval_modq(ex, env, q) if on_leaves else None
            if got is None:
                if on_leaves:
                    return False
                continue
            if got % q != int(aq[znames.index(nm)]) % q:
                return False
        return True
    return False


def verify_in_nullspace(
    entry,
    f,
    znames,
    leaf_names,
    point0,
    nt_used,
    kcall,
    pool_next,
    nz,
    dir_call=None,
    tries=6,
    need=2,
    cols=None,
    rest=None,
    key=None,
):
    """Gauge-independent check that a direction lies in the nullspace at `need` of `tries` fresh seeded points. With
    resting conditions `rest` (JointSystem), the entries may depend on the resting states, the entry of a state column
    in log form is divided by the resting value, and the private parameters are redrawn at a point where a condition
    does not rest; an entry that passes only with such points is marked `conditioned_check`. The points are seeded by
    `key`, or by the anchor `f` without a key, so that checks with one key use the same points."""
    if entry.get("vector") is None:
        return True
    q = verify_prime()
    passed = held = 0
    # a draw where a condition has no resting state modulo q is drawn again, the private parameters only
    for k in range(tries * (_REST_DRAWS if rest is not None else 1)):
        seed = session.current().seed("verify kernel", f if key is None else key, pool_next, k)
        pt = uniform_point(len(point0), q, seed)
        ok_ = _in_nullspace_at(entry, f, znames, leaf_names, pt, nt_used, kcall, nz, dir_call, q, cols, rest)
        redrawn = False
        if ok_ is None and rest is not None:
            pt2 = rest.rest_point(pt, q)
            if pt2 is None:
                continue
            redrawn = not np.array_equal(pt2, pt)
            ok_ = _in_nullspace_at(entry, f, znames, leaf_names, pt2, nt_used, kcall, nz, dir_call, q, cols, rest)
        if ok_ is False:
            return False
        if ok_ not in (True, "partial"):
            continue
        # the error bound does not cover a check on part of the stated entries
        if ok_ == "partial":
            entry["partial_check"] = True
        if redrawn:
            held += 1
        else:
            passed += 1
        if passed >= need:
            session.note("draws", k + 1)
            return True
    if passed + held < need:
        return False
    # the error bound covers uniform points only, not points with parameters drawn again
    entry["conditioned_check"] = True
    return True


def verify_batch(entries, anchors, znames, leaf_names, n_point, nt_used, batch_fn, nz, tries=6, need=2):
    """verify_in_nullspace of several closed forms at the same fresh seeded points, with one pass of `batch_fn(point, q,
    Nt, V)` per point over every condition for all of them: per entry True or False, None if an entry cannot be
    evaluated on the leaves (it is then checked separately)."""
    q = verify_prime()
    leaves = set(leaf_names)
    out = [None] * len(entries)
    todo = [
        i
        for i, e in enumerate(entries)
        if all(nm in znames and set(_IDENT.findall(str(ex))) <= leaves for nm, ex in e["vector"].items())
    ]
    passed = {i: 0 for i in todo}
    off = set()
    for k in range(tries):
        live = [i for i in todo if out[i] is None and i not in off]
        if not live:
            break
        pt = uniform_point(n_point, q, session.current().seed("verify kernel batch", k))
        env = {nm: int(pt[j]) for j, nm in enumerate(leaf_names)}
        V = np.zeros((nz, len(live)), dtype=np.int64)
        for col, i in enumerate(live):
            V[anchors[i], col] = 1
            for nm, ex in entries[i]["vector"].items():
                got = eval_modq(ex, env, q)
                if got is None:
                    off.add(i)
                    break
                V[znames.index(nm), col] = got % q
        res = batch_fn(pt, q, int(nt_used), V)
        if res is None:
            continue
        for col, i in enumerate(live):
            if i in off:
                continue
            if not res[col]:
                out[i] = False
                continue
            passed[i] += 1
            if passed[i] >= need:
                out[i] = True
                session.note("draws", k + 1)
    for i in todo:
        if out[i] is None and i not in off:
            out[i] = False
    return out


def _in_nullspace_at(entry, f, znames, leaf_names, pt, nt_used, kcall, nz, dir_call, q, cols=None, rest=None):
    """The check of verify_in_nullspace() at one point: True, False, "partial" when only the entries that can be
    evaluated pass, or None if the kernel does not exist."""
    env = {nm: int(pt[i]) for i, nm in enumerate(leaf_names)}
    scale = None
    if rest is not None:
        # the states at the point are the resting states the kernel was taken at
        extra = rest.rest_env(pt, q)
        scale = rest.wide_scale(pt, q)
        if extra is None or scale is None:
            return None
        env.update(extra)
    v = np.zeros(nz, dtype=np.int64)
    v[f] = 1
    known = np.ones(nz, dtype=bool)
    if cols is not None:
        # the entry states the columns `cols`; off them a kernel vector may take any value
        known[:] = False
        known[list(cols) + [f]] = True
    stated = known.copy()
    for nm, ex in entry["vector"].items():
        if nm not in znames:
            continue
        col = znames.index(nm)
        got = eval_modq(ex, env, q) if set(_IDENT.findall(str(ex))) <= set(env) else None
        if got is None:
            known[col] = False
        else:
            v[col] = got % q
    if scale is not None:
        if np.any(scale % q == 0):
            return None
        for col in np.nonzero(scale % q != 1)[0]:
            v[col] = int(v[col]) * invmod(int(scale[col]), q) % q
    # with every entry known, the direction is in the kernel where it annihilates every row
    if dir_call is not None and known.all():
        ok = dir_call(pt, q, int(nt_used), v)
        if ok is not None:
            return bool(ok)
    rq = kcall(pt, q, int(nt_used))
    if not rq.get("ok"):
        return None
    free = _free_cols(rq, nz)
    if not free:
        return False
    basis = np.stack([null_residues(rq, fcol, q) for fcol in free]) % q
    if known.all() or all(known[c] for c in free):
        recon = np.zeros(nz, dtype=np.int64)
        for j, fcol in enumerate(free):
            if v[fcol] % q:
                recon = (recon + mulmod(basis[j], int(v[fcol]) % q, q)) % q
        ok = bool(np.all(((recon - v) % q == 0)[known]))
        return "partial" if ok and not known[stated].all() else ok
    # the free columns do not all evaluate: membership of the known part in the kernel
    if _core.sym_solve_mod(basis[:, known].T, v[known] % q, q) is None:
        return False
    return "partial" if not known[stated].all() else True


def in_kernel(rq, v, known, nz, q):
    """Whether a kernel vector of `rq` modulo `q` agrees with `v` on the columns `known`."""
    free = _free_cols(rq, nz)
    if not free:
        return not np.any(np.asarray(v)[known] % q)
    basis = np.stack([null_residues(rq, fcol, q) for fcol in free]) % q
    return _core.sym_solve_mod(basis[:, known].T, np.asarray(v)[known] % q, q) is not None
