"""Directions whose log-coordinate entries fall into few groups, computed as cofactors of linear relations.

In log coordinates such a direction is a sum of constant integer vectors with coefficients r_j(theta). If the r_j
satisfy relations with affine-linear coefficients that determine them up to a factor, the r_j are the signed maximal
minors of the relation matrix. These polynomials are computed from a number of kernel samples linear in the number of
groups and variables, without dense rational fits of every entry.
"""

import numpy as np
import sympy as spy

from .. import session
from ..gfp import PRIMES, invmod, mulmod, null_basis_rows, rat_recon, rref_modp
from ..rexpr import sym_sort
from .closedform import simplify
from .sparse import _pivots_eq

# samples beyond the number of unknowns of the relations
_MARGIN = 8
# terms of a minor up to which SymPy divides the minors by their greatest common divisor
_MINOR_TERMS = 2000


def _nullspace(A, p):
    """A basis of the right null space of `A` over GF(p), one vector per row, in reduced form."""
    nc = A.shape[1]
    rr = rref_modp(A, p)
    piv = [int(x) for x in rr["piv"][: rr["rank"]]]
    free = [c for c in range(nc) if c not in set(piv)]
    return null_basis_rows({"dim": nc, "R": rr["R"], "pivots": piv}, free, p)


def _lift(vals, p):
    """The rational numbers with the residues `vals` modulo `p` as sympy numbers, None if one has no small preimage."""
    rr = rat_recon(np.asarray(vals, dtype=np.int64).reshape(-1, 1), [p])
    nums, dens = rr["num"], rr["den"]
    if any(str(d) == "0" for d in dens):
        return None
    return [spy.Rational(int(n), int(d)) for n, d in zip(nums, dens)]


def _values_at(M, x, p):
    """The matrix of affine forms `M` (rows x groups x (1 + vars)) at the point `x` over GF(p)."""
    vals = M[:, :, 0] % p
    for v in range(len(x)):
        vals = (vals + mulmod(M[:, :, 1 + v], int(x[v]), p)) % p
    return vals


def cofactor_direction(
    fn,
    anchor,
    relevant,
    support_cols,
    point0,
    kbatch,
    pivots,
    nt_used,
    zvals_of,
    leaf_names,
    znames,
    key,
    max_groups=6,
    max_vars=40,
):
    """The direction of the log-coordinate residue function `fn` as cofactors of affine relations, or the reason for the
    failure. `relevant` are the leaves on which the entries depend, `support_cols` the columns besides the anchor."""
    P = PRIMES[0]
    cols = [int(anchor)] + [int(c) for c in support_cols if int(c) != int(anchor)]
    n = len(relevant)
    if n == 0 or n > max_vars:
        return None, f"cofactors: {n} variables, outside 1 to {max_vars}"
    rng = session.current().rng("cofactor samples", *key)
    pts, etas = [], []

    def sample(m):
        new = []
        for _ in range(m):
            pt = np.array(point0, dtype=np.int64)
            pt[relevant] = [rng.randrange(2, P) for _ in relevant]
            new.append(pt)
        res = kbatch(new, [P] * len(new), nt_used)
        for pt, rp in zip(new, res):
            if not _pivots_eq(rp, pivots):
                continue
            v = fn(rp, P, zvals_of(pt))
            if v is None:
                continue
            pts.append(pt)
            etas.append(np.asarray(v, dtype=np.int64)[cols] % P)

    sample(2 * _MARGIN)
    if len(etas) < _MARGIN:
        return None, "cofactors: the kernel did not evaluate at the samples"
    E = np.stack(etas)
    if np.any(E[0] == 0):
        return None, "cofactors: an entry vanishes at a sample"
    # columns whose ratio is the same at every sample form one group
    norm = np.stack([mulmod(E[:, i], invmod(int(E[0, i]), P), P) for i in range(len(cols))], axis=1)
    groups = {}
    for i in range(len(cols)):
        groups.setdefault(norm[:, i].tobytes(), []).append(i)
    reps = [g[0] for g in groups.values()]
    k = len(reps)
    if k < 2 or k > max_groups:
        return None, f"cofactors: {k} groups of entries, outside 2 to {max_groups}"
    w = {}
    for g in groups.values():
        ratios = [int(mulmod(E[0, i], invmod(int(E[0, g[0]]), P), P)) for i in g]
        lifted = _lift(ratios, P)
        if lifted is None:
            return None, "cofactors: a constant factor within a group has no small rational"
        w.update({i: q for i, q in zip(g, lifted)})
    unknowns = k * (n + 1)
    if len(etas) < unknowns + _MARGIN:
        sample(unknowns + 2 * _MARGIN - len(etas))
    if len(etas) < unknowns + _MARGIN:
        return None, "cofactors: too few samples where the kernel evaluates"
    E = np.stack(etas)
    X = np.stack([pt[relevant] for pt in pts]) % P
    # a row per sample: sum over groups j of r_j * (a_j0 + sum_v a_jv x_v) = 0
    A = np.zeros((len(etas), unknowns), dtype=np.int64)
    for j, rep in enumerate(reps):
        r = E[:, rep]
        A[:, j * (n + 1)] = r
        for v in range(n):
            A[:, j * (n + 1) + 1 + v] = mulmod(r, X[:, v], P)
    N = _nullspace(A % P, P)
    if N.shape[0] < k - 1:
        return None, f"cofactors: {N.shape[0]} affine relations among {k} groups, fewer than {k - 1}"
    Mres = N.reshape(N.shape[0], k, n + 1)
    # rows independent at a random point; the relations leave the coefficients one free factor only
    x0 = np.array([rng.randrange(2, P) for _ in relevant], dtype=np.int64)
    vals = _values_at(Mres, x0, P)
    rows, got = [], 0
    for i in range(vals.shape[0]):
        if int(rref_modp(vals[rows + [i]], P)["rank"]) > got:
            rows.append(i)
            got += 1
        if got == k - 1:
            break
    if got < k - 1:
        return None, f"cofactors: the relations have rank {got} at a random point, below {k - 1}"
    coefs = _lift(Mres[rows].reshape(-1), P)
    if coefs is None:
        return None, "cofactors: a relation coefficient has no small rational"
    syms = [spy.Symbol(leaf_names[li]) for li in relevant]
    terms = [spy.Integer(1)] + syms
    C = np.array(coefs, dtype=object).reshape(k - 1, k, n + 1)
    M = spy.Matrix(k - 1, k, lambda a, b: sum(C[a, b, t] * terms[t] for t in range(n + 1)))
    minors = [spy.expand((-1) ** j * M[:, [b for b in range(k) if b != j]].det(method="berkowitz")) for j in range(k)]
    if all(m == 0 for m in minors):
        return None, "cofactors: every minor vanishes"
    if max(len(spy.Add.make_args(m)) for m in minors) > _MINOR_TERMS:
        return None, f"cofactors: a minor exceeds {_MINOR_TERMS} terms"
    g = minors[0]
    for m in minors[1:]:
        g = spy.gcd(g, m)
    if g not in (0, 1, -1):
        minors = [spy.cancel(m / g) for m in minors]
    # every relation lifted over Q, else the ones chosen: g = sum_j r_j l_j vanishes at the start, the
    # invariant set of the proof
    every = _lift(Mres.reshape(-1), P)
    rel_rows = np.array(every if every is not None else coefs, dtype=object).reshape(-1, k, n + 1)
    relations = [[str(sum(row[j, t] * terms[t] for t in range(n + 1))) for j in range(k)] for row in rel_rows]
    vector = {}
    for j, rep in enumerate(reps):
        for i in next(gg for gg in groups.values() if gg[0] == rep):
            vector[znames[cols[i]]] = simplify(str(spy.expand(w[i] * minors[j])))
    return {
        "support": sym_sort(list(vector)),
        "vector": vector,
        "type": "general",
        "closed_form": True,
        "fit_how": f"{k - 1} affine relations",
        "relations": {"coefficients": [str(m) for m in minors], "forms": relations},
    }, None
