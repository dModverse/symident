"""Sections of blocks whose invariants are monomials and positive linear forms (docs, "Weighted sums")."""

import itertools

import numpy as np
import sympy as spy

from ..errors import SYMPY_FAILS, LimitError, sympy_fail
from ..sym.factor import cancel
from ..sym.invariants import Products, rational_det
from .expr import red_locals, red_sympify
from .invariants import verify_invariants
from .scaling import certify_transversal, int_kernel, integer_transversal, rank_modp
from .sign import DOMAIN, positive_set, sgn
from .solve import _q_names


def _exponents(m, moved):
    """(exponents over `moved`, the other factors) of the monomial `m`, None for another expression."""
    ex, rest = [0] * len(moved), spy.Integer(1)
    for b, e in m.as_powers_dict().items():
        if not e.is_Integer:
            return None
        if b.is_Symbol and str(b) in moved:
            ex[moved.index(str(b))] = int(e)
        elif b.free_symbols & {spy.Symbol(v) for v in moved}:
            return None
        else:
            rest *= b**e
    return ex, rest


def _split(invs, moved):
    """The invariants as monomials and as sums of terms (exponents, coefficient), None where one is neither."""
    mono, sums = [], []
    for e in invs:
        terms = [_exponents(t, moved) for t in spy.Add.make_args(spy.expand(e))]
        if any(t is None for t in terms):
            return None
        (mono if len(terms) == 1 else sums).append(terms)
    return [t[0][0] for t in mono], sums


def _base(kernel, sums, positive):
    """Per weight of the terms of `sums`, one coordinate of the indices `positive` with that weight, or None."""
    weights = list(dict.fromkeys(tuple(int(x) for x in np.array(ex) @ kernel) for terms in sums for ex, _ in terms))
    if len(weights) != kernel.shape[1]:
        return None
    rows = [tuple(int(x) for x in r) for r in kernel]
    # a coordinate that is itself a term comes first
    own = {ex.index(1) for terms in sums for ex, _ in terms if sum(map(abs, ex)) == 1 and 1 in ex}
    out = []
    for w in weights:
        hit = [j for j, r in enumerate(rows) if r == w and j in positive]
        if not hit:
            return None
        out.append(min(hit, key=lambda j: (j not in own, j)))
    return out


# maximal minors of A tried for one of one sign
_MINORS = 2000
# term products of these minors together
_MINOR_WORK = 10**7


def _full_rank(M):
    """Whether a maximal minor of the matrix `M` has one sign on the domain."""
    picks = itertools.islice(itertools.combinations(range(M.cols), M.rows), _MINORS)
    meter = Products(_MINOR_WORK, "maximal minors")
    try:
        return any(sgn(rational_det(M.extract(range(M.rows), list(c)), meter)) != 0 for c in picks)
    except LimitError:
        return False


def weighted_sums(b, pins, coords, inv_start, gens):
    """A global section of block `b` with the generators `gens`, as solve_invariants() returns it, or None.

    The monomials fix the moved coordinates up to factors t_1, ..., t_k, one positive coordinate each, and the other
    invariants are sums c_j = sum_i A_ji t_i. The t with given sums form a convex set with exactly one point of the
    form t_i = prod_j L_j^A_ji, L > 0: the minimum of the strictly convex sum_i t_i (log t_i - 1) there. The set is
    an orbit where A has full rank; without a maximal minor of one sign, `excluded` specifies the points at which the
    rank is lower."""
    moved = list(b["support"])
    pos = positive_set()
    if not gens or DOMAIN.get("bounds") or set(pins) & set(moved):
        return None
    signed = [] if pos is None else [v for v in moved if v not in set(pos)]
    try:
        loc = red_locals(list(b["invariants"]) + moved)
        invs = [cancel(red_sympify(x.replace("^", "**"), loc)) for x in b["invariants"]]
        got = _split(invs, moved)
        if got is None or len(got[1]) < 1:
            return None
        rows, sums = got
        B = np.array(rows, dtype=np.int64).reshape(len(rows), len(moved))
        if len(rows) and rank_modp(B) < len(rows):
            return None
        if any(ex[moved.index(v)] < 0 for v in signed for terms in sums for ex, _ in terms):
            return None
        kernel = np.eye(len(moved), dtype=np.int64)
        if len(rows):
            kernel = int_kernel(B)
        k = kernel.shape[1]
        if k != len(moved) - len(rows) or k - len(sums) != len(gens):
            return None
        base = _base(kernel, sums, {j for j, v in enumerate(moved) if v not in signed})
        base = None if base is None else sorted(base)
        W = kernel.T
        ref = None if base is None else [moved[j] for j in base]
        if ref is None or integer_transversal(W, moved, ref) is None:
            return None
        M = certify_transversal(W, moved, ref)
        if M is None:
            return None
        others = [v for v in moved if v not in ref]
        names = _q_names(len(others) + len(sums), coords, inv_start)
        ratio, factor = dict(zip(others, names)), names[len(others) :]

        def symbol(v):
            return spy.Symbol(v)

        meaning = {
            ratio[v]: symbol(v) * spy.Mul(*[symbol(t) ** -int(M[i, moved.index(v)]) for i, t in enumerate(ref)])
            for v in others
        }
        if not all(verify_invariants([str(e) for e in meaning.values()], gens)):
            raise RuntimeError("internal error: a new parameter of a block of weighted sums is no invariant")
        A = [dict.fromkeys(ref, spy.Integer(0)) for _ in sums]
        for row, terms in zip(A, sums):
            for ex, c in terms:
                w = tuple(int(x) for x in np.array(ex) @ kernel)
                t = ref[[tuple(int(x) for x in kernel[j]) for j in base].index(w)]
                row[t] += c * spy.Mul(*[symbol(ratio[v]) ** ex[moved.index(v)] for v in others])
        if spy.Matrix([[row[t] for t in ref] for row in A]).rank() < len(sums):
            return None
        back = {symbol(q): e for q, e in meaning.items()}
        weights = spy.Matrix([[row[t] for t in ref] for row in A]).xreplace(back)
        excluded = None
        if not _full_rank(weights):
            excluded = f"rank {[[str(e) for e in r] for r in weights.tolist()]} < {weights.rows}"
            excluded = excluded.replace("'", "").replace("**", "^")
        fixed = {symbol(p): red_sympify(str(v).replace("^", "**"), red_locals([str(v)])) for p, v in pins.items()}
        value = {t: spy.Mul(*[symbol(q) ** row[t].xreplace(fixed) for q, row in zip(factor, A)]) for t in ref}
        for v in others:
            value[v] = symbol(ratio[v]) * spy.Mul(*[value[t] ** int(M[i, moved.index(v)]) for i, t in enumerate(ref)])
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return None

    def text(e):
        return str(e).replace("**", "^")

    section = [f"{t} = {text(value[t])}" for t in ref]
    given = dict(zip(factor, [text(spy.expand(e)) for e in invs if len(spy.Add.make_args(spy.expand(e))) > 1]))
    return {
        "solved": True,
        "stage": "weighted sums",
        "pins": {v: text(value[v]) for v in moved},
        "meaning": {q: text(e) for q, e in meaning.items()},
        "implicit": given,
        "gauge": ref,
        "section": section,
        "inv_names": names,
        "injective": True,
        "reach": True,
        "excluded": excluded,
        "monotone": False,
        "coverage": "total",
        "unproven_entries": [],
        "sign_conditions": [],
        "solved_domain": {**dict.fromkeys(names, "positive"), **{ratio[v]: "real" for v in signed}},
    }
