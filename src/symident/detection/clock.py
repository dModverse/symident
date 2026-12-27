"""Switches on the clock alone as events: piecewise(A, time < c, B) is A + (B - A) s with an indicator state s, s' = 0,
which an event at time c sets from 0 to 1 (docs/method/global.rst, "Conditions, events, resting states and
switches")."""

import sympy as spy

from ..errors import RouteError
from ..sym.parse import model_sympify
from ..sym.switching import _SWITCHY as _SWITCH
from .rationalize import _str

TIME = spy.Symbol("time")


def _threshold(cond, states):
    """(c, after) for a comparison of a + b time with 0, b a nonzero number and a free of the clock and the states, c =
    -a/b: `after` states whether the comparison is true after the time c. None otherwise."""
    if not isinstance(cond, (spy.StrictLessThan, spy.LessThan, spy.StrictGreaterThan, spy.GreaterThan)):
        return None
    d = spy.expand(cond.lhs - cond.rhs)
    b = d.coeff(TIME, 1)
    a = spy.expand(d - b * TIME)
    if not b.is_number or b == 0 or a.has(TIME) or a.free_symbols & states:
        return None
    greater = isinstance(cond, (spy.StrictGreaterThan, spy.GreaterThan))
    return spy.nsimplify(-a / b, rational=True) if a.is_number else -a / b, greater == bool(b > 0)


def clock_events(f, gs, starts, positive, start=0):
    """(f, gs, {indicator: start}, events) with every piecewise() on the clock alone in the right-hand sides `f` and the
    observables `gs` (a list of dicts) replaced by indicators; None if no expression contains such a switch or if
    another switch remains. A threshold c is a number or a coordinate declared positive, and the conditions start at
    `start` = 0; `starts` are the names in use."""
    states = {spy.Symbol(x) for x in f}
    pos = None if positive is True else {str(p) for p in (positive or ())}
    ind, events, init = {}, [], {}
    taken = set(starts) | set(f)

    def indicator(c):
        """The indicator equal to 1 from the time c on: an indicator state, or 1 for a number c at or before the
        start."""
        key = spy.srepr(c)
        if key not in ind:
            if c.is_number:
                if c <= start:
                    return spy.Integer(1)
            elif not (c.is_Symbol and (pos is None or str(c) in pos)):
                raise _SkipError
            k = 1
            while f"si_clock{k}" in taken:
                k += 1
            name = f"si_clock{k}"
            taken.add(name)
            ind[key] = spy.Symbol(name)
            init[name] = "0"
            events.append({"var": name, "time": _str(c), "value": "1", "method": "replace"})
        return ind[key]

    def holds(cond):
        """The condition as a product of indicators: comparisons of the clock, joined by and, or and not."""
        if isinstance(cond, spy.And):
            return spy.Mul(*[holds(c) for c in cond.args])
        if isinstance(cond, spy.Or):
            return 1 - spy.Mul(*[1 - holds(c) for c in cond.args])
        if isinstance(cond, spy.Not):
            return 1 - holds(cond.args[0])
        th = _threshold(cond, states)
        if th is None:
            raise _SkipError
        s = indicator(th[0])
        return s if th[1] else 1 - s

    def piece(pw):
        # piecewise(v1, c1, v2, c2, ..., otherwise) of the expression language
        args = pw.args
        if len(args) % 2 == 0:
            raise _SkipError
        out = args[-1]
        for e, cond in reversed(list(zip(args[:-1:2], args[1:-1:2]))):
            if spy.cancel(e - out) == 0:
                # a switch between equal pieces is none
                continue
            out = out + holds(cond) * (e - out)
        return out

    def conv(text):
        e = model_sympify(str(text))
        if not _pieces(e):
            return text, False
        while _pieces(e):
            # the innermost first
            inner = next(a for a in _pieces(e) if len(_pieces(a)) == 1)
            e = e.xreplace({inner: piece(inner)})
        if _SWITCH.search(_str(e)):
            raise _SkipError
        return _str(spy.cancel(e) if e.is_rational_function() else e), True

    try:
        f2, hit = {}, False
        for x, v in f.items():
            f2[x], h = conv(v)
            hit |= h
        gs2 = []
        for g in gs:
            d = {}
            for y, v in g.items():
                d[y], h = conv(v)
                hit |= h
            gs2.append(d)
    except _SkipError:
        return None
    if not hit:
        return None
    # an indicator whose switch leaves every expression unchanged is dropped
    texts = list(f2.values()) + [w for g in gs2 for w in g.values()]
    used = {str(s) for v in texts for s in model_sympify(v).free_symbols}
    events = [e for e in events if e["var"] in used]
    f2.update({e["var"]: "0" for e in events})
    return f2, gs2, {e["var"]: init[e["var"]] for e in events}, events


def _pieces(e):
    return [a for a in spy.preorder_traversal(e) if isinstance(a, spy.Function) and a.func.__name__ == "piecewise"]


class _SkipError(RouteError):
    """Raised for a switch that depends on more than the clock or a threshold not covered by the indicators."""
