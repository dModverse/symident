"""Proof of a direction on a linear set that is invariant under the flow and contains the initial point.

The set is {g = 0} for forms g linear in the states with coefficients in the parameters. If g vanishes at
the initial values and F(g) vanishes on the set, every trajectory remains in it. If the identities of the lift
also vanish on the set, the output sensitivity along the direction is zero for all times.
"""

import sympy as spy

from ..errors import SYMPY_FAILS, sympy_fail
from .exact import _expr, _Field, _rhs, initial_identities, regime_identities


def initial_scaling_lift(field, ic_lines, states, translate=False):
    """`field` with the component xi_x = (xi_p / p) x on each state x whose initial value is a moved parameter p;
    with `translate` the component xi_p, constant in the states."""
    Y = _Field(field)
    sts = {spy.Symbol(str(x)) for x in states}
    out = dict(field)
    for x, e in _rhs(ic_lines).items():
        if x not in sts or str(x) in out or not e.is_Symbol or e not in Y.c or Y.c[e] == 0:
            continue
        out[str(x)] = str(Y.c[e] if translate else spy.cancel(Y.c[e] / e) * x)
    return out


def set_forms(coefficients, forms, ic_lines, states):
    """The forms g_m = sum_j c_j l_mj(x), where every parameter of the relations l_mj that is the initial value of a
    state is replaced by that state."""
    sts = {spy.Symbol(str(x)) for x in states}
    to_state = {}
    for x, e in _rhs(ic_lines).items():
        if x in sts and e.is_Symbol:
            to_state.setdefault(e, []).append(x)
    swap = {p: xs[0] for p, xs in to_state.items() if len(xs) == 1}
    cs = [_expr(c) for c in coefficients]
    return [spy.expand(sum((c * _expr(l).xreplace(swap) for c, l in zip(cs, row)), spy.Integer(0))) for row in forms]


def _solved(gs, xs):
    """{pivot state: value} solving the linear forms `gs` = 0 for states among `xs`, or None."""
    import random

    A = spy.Matrix([[spy.diff(g, x) for x in xs] for g in gs])
    b = spy.Matrix([-g.xreplace({x: 0 for x in xs}) for g in gs])
    rng = random.Random(len(xs))
    pt = {s: spy.Rational(rng.randint(2, 997), rng.randint(2, 997)) for s in sorted(A.free_symbols, key=str)}
    order = sorted(range(len(xs)), key=lambda c: sum(spy.count_ops(a) for a in A[:, c]))
    An = A.xreplace(pt)
    piv = [order[i] for i in An[:, order].rref()[1]]
    rows = list(An[:, piv].T.rref()[1])
    if len(rows) < An.rank():
        return None
    Ap = A.extract(rows, piv)
    free = [j for j in range(len(xs)) if j not in piv]
    rhs = spy.Matrix([b[i] - sum((A[i, j] * xs[j] for j in free), spy.Integer(0)) for i in rows])
    det = spy.expand(Ap.det(method="berkowitz"))
    if det == 0:
        return None
    num = Ap.adjugate(method="berkowitz") * rhs
    return {xs[k]: spy.cancel(num[i] / det) for i, k in enumerate(piv)}


def invariant_set_identities(regime, field, ic_lines, coefficients, forms, states, translate=False):
    """(lift, identities) of the proof on the set {g = 0} defined by the relations, or (None, why).

    The identities: g at the initial values, F(g) on the set, [Y, F] and Y(h) of the lift on the set, and the
    initial values of the lift."""
    try:
        lift = initial_scaling_lift(field, ic_lines, states, translate)
        gs = [g for g in set_forms(coefficients, forms, ic_lines, states) if g != 0]
        if not gs:
            return None, "no form of the set"
        x0 = _rhs(ic_lines)
        F = _rhs(regime["f"])
        xs = [x for x in F if any(g.has(x) for g in gs)]
        if any(spy.Poly(g, *xs).total_degree() > 1 for g in gs):
            return None, "a form of the set is not linear in the states"
        sub = _solved(gs, xs)
        if sub is None:
            return None, "the forms of the set have no solution for states"
        ids = [(f"set form {i} at the start", g.xreplace(x0)) for i, g in enumerate(gs)]
        ids += [
            (f"F of set form {i} on the set", sum((spy.diff(g, x) * F[x] for x in xs), spy.Integer(0)).xreplace(sub))
            for i, g in enumerate(gs)
        ]
        ids += [(label, e.xreplace(sub)) for label, e in regime_identities(regime, lift)]
        ids += initial_identities(ic_lines, lift)
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return None, f"{type(exc).__name__}"
    return lift, ids
