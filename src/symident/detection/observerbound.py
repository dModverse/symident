"""The error bound of a count by the cascade of observer forms over Q at a random integer point (docs/method/
global.rst, "Cascade bound")."""

import math

import sympy as spy

from .discrete import _MIN_BITS, _VERIFIED_AIM


def data_degree(st, F, G, x0, coords):
    """(delta, mu) of a unit for Lambda_J: delta bounds the total degrees in (states, coordinates) of the numerators
    and of the common denominator of the right-hand sides and of the outputs, mu those in the coordinates of the
    numerators and of the common denominator of the starts."""
    # a coordinate named as a state (a start value) is one generator
    gens = list(st) + [c for c in coords if c not in set(st)]

    def deg(e, vs):
        e = spy.expand(e)
        return 0 if e.is_number else spy.Poly(e, *vs).total_degree()

    def common(exprs, vs):
        fr = [spy.fraction(spy.cancel(spy.together(e))) for e in exprs]
        den = spy.Integer(1)
        for _, d in fr:
            den = spy.lcm(den, d)
        nums = [spy.cancel(n * den / d) for n, d in fr]
        return max([deg(den, vs)] + [deg(n, vs) for n in nums])

    delta = max(common(F, gens), common(G, gens))
    mu = common(x0, list(coords))
    return delta, mu


def lam(delta, mu, order):
    """Lambda_J: the degree in theta of beta_J and of beta_J times a datum of order at most J."""
    return (mu + 1) * (3 * order + 1) * delta


def _numerator(record):
    """(numerator, why) of the bound; the numerator is None, with the reason, where a degree, a weight or a count is
    not known."""
    data = record.get("data")
    L = record.get("lam")
    if L is None and data is not None:
        if any(data.get(k) is None for k in ("delta", "mu", "order")):
            return None, "a degree of the data is not known"
        L = lam(data["delta"], data["mu"], data["order"])
    if L is None:
        return None, "the degree of the data is not known"
    systems = record.get("systems")
    if not systems:
        return None, "no system"
    total = 0
    for s in systems:
        nu = s.get("unknowns")
        rows = s.get("rows")
        if nu is None or not rows:
            return None, "a system without rows or without the number of unknowns"
        D = 1
        for r in rows:
            if r is None or any(x is None for x in r):
                return None, "a row of unknown degree or weight"
            # a third entry: the largest order of a datum the row reads, Lambda of that order
            Lr = lam(data["delta"], data["mu"], r[2]) if len(r) > 2 and data and data.get("delta") is not None else L
            D *= max(1, int(r[0]) + int(r[1]) * Lr)
        total += (nu + 2 * D) * D if s.get("counted", True) else nu * D
    for w in record.get("drops", ()):
        if w is None:
            return None, "a dropped coefficient of unknown weight"
        total += int(w) * L
    for t in record.get("divides", ()):
        if t is None or any(x is None for x in t):
            return None, "a division in a branch of unknown weight"
        wq, steps, wz = t
        total += (int(wq) + int(steps) * int(wz)) * L
    return total, None


def bits_needed(record, aim=_VERIFIED_AIM):
    """The bits of the integer point for which the bound of `record` is at most `aim`; None where a degree is not
    known. Computed from the record of the run modulo p, before the point is drawn."""
    num, _ = _numerator(record)
    if num is None:
        return None
    return max(_MIN_BITS, math.ceil(math.log2(num) - math.log2(aim)))


def cascade_bound(record, aim=_VERIFIED_AIM):
    """{"bound", "numerator", "bits", "why"} of a count by the cascade over Q at an integer point uniform in
    {1, ..., 2^b}^d.

    `record`, built along the steps fixed by the run modulo p:
      "bits": b, the bits of the point (None: only "bits" needed is returned);
      "data": {"delta", "mu", "order"} from data_degree() and J, the largest order of a datum in the rows
          (or "lam": Lambda_J directly);
      "systems": one per run (per combination of runs in a joint count), {"rows": [(deg_omega, weight), ...] or
          [(deg_omega, weight, order), ...] with Lambda of the largest order of a datum in the row,
          "unknowns": n_u with w, "counted": True for a run counted, False for a run whose rows have no point};
          the rows are all rows of the run before eliminations and echelon forms (closing rows at the fixed orders
          with kappa an unknown, definitions, inverses, start rows, pivot, kappa iota - 1, constants set to zero,
          saturation), inverses of the coordinates cleared by monomials;
      "drops": the weights of the coefficients dropped as zero, after expansion of the definitions, an inverse of a
          constant of the data counted with the weight of that constant;
      "divides": (weight of q, steps of the division, weight of z) per term dropped in a branch as a multiple of a
          constant z set to zero.
    The weight of a constant is the largest number of data in a term (a datum 1, an unknown or a number 0); a
    closing row has the weight of c_m plus that of the product Gamma_m. "bound" is None with "why" where a degree is
    not known; "why" also reports a point with fewer bits than the aim requires."""
    num, why = _numerator(record)
    out = {"bound": None, "numerator": num, "bits": None, "why": why}
    if num is None:
        return out
    out["bits"] = need = max(_MIN_BITS, math.ceil(math.log2(num) - math.log2(aim)))
    b = record.get("bits")
    if b is None:
        out["why"] = "no point drawn"
        return out
    out["bound"] = 2.0 ** (math.log2(num) - b)
    if b < need:
        out["why"] = f"the point has {b} bits, the aim needs {need}"
    return out
