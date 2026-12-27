"""Closed forms of narrow directions from jets of the observables."""

import functools

import sympy as spy

from .. import session
from ..rexpr import replace_symbols
from .factor import factor
from .parse import _as_list, _make_local_parse


def _chars(e, cap):
    """len(str(e)), or a number above `cap` if the expression tree of `e` already implies a longer string."""
    n, stack = 0, [e]
    while stack:
        n += 1
        # a node prints as at least half a character (-x is three nodes, two characters)
        if n > 2 * cap + 2:
            return n // 2
        stack.extend(stack.pop().args)
    return len(str(e))


class _Jets:
    """The Lie derivatives of the observables of one condition and the gradients of the derivatives at the initial
    values, with their lengths; every support of a direction reads the same ones."""

    def __init__(self, states, rhs, ic, g):
        self.states, self.rhs, self.ic = states, rhs, ic
        self.orders = [[(h, 0) for h in g]]
        self.start, self.entries = {}, {}

    def entry(self, order, i, z, cap):
        """(dh/dz, length) for the i-th derivative h of the order at the initial values, the length as _chars()."""
        key = (order, i, z, cap)
        if key not in self.entries:
            h = self.start.get((order, i))
            if h is None:
                h = self.orders[order][i][0]
                h = self.start[(order, i)] = h.xreplace(self.ic) if self.ic else h
            d = spy.diff(h, z)
            self.entries[key] = (d, _chars(d, cap))
        return self.entries[key]

    def extend(self, order, cap):
        """The derivatives (h, length) of the order, one by one, from those of the order before; none after the first
        longer than `cap`."""
        if len(self.orders) == order:
            self.orders.append([])
        now, before = self.orders[order], self.orders[order - 1]
        for i in range(len(before)):
            if i == len(now):
                h = before[i][0]
                d = sum((spy.diff(h, x) * r for x, r in zip(self.states, self.rhs)), spy.Integer(0))
                now.append((d, _chars(d, cap)))
            yield now[i]


@functools.lru_cache(maxsize=32)
def _jets_of(f, ic, g):
    """_Jets of the lines "X = e" of `f` and `ic` and the observables `g`."""
    local, parse = _make_local_parse([*f, *ic, *g])

    def pairs(lines):
        split = [l.split(" = ", 1) for l in lines]
        return [(local.get(a.strip(), spy.Symbol(a.strip())), spy.sympify(parse(b))) for a, b in split]

    fl = pairs(f)
    return _Jets([x for x, _ in fl], [e for _, e in fl], dict(pairs(ic)), [spy.sympify(parse(x)) for x in g])


def jet_generator(conds, support, anchor, max_order=8, max_chars=20000, work_limit=None):
    """{'ok': True, 'vector'} with support S from |S| - 1 independent jet gradients, else {'ok': False}."""
    # a closed form much longer than max_chars is no usable result and costs minutes to verify
    work = [0, 50 * max_chars if work_limit is None else int(work_limit)]
    primary, extra = _jet_expand_chains(conds)
    res = _jet_core(primary, support, anchor, max_order, max_chars, work)
    if not res["ok"] and extra and str(res.get("reason", "")).startswith("rank"):
        res = _jet_core(primary + extra, support, anchor, max_order, max_chars, work)
    return res


def _jet_core(conds, support, anchor, max_order, max_chars, work):
    """jet_generator() on a fixed list of jet conditions; `work` = [done, limit] is shared between calls."""
    support = [str(s) for s in _as_list(support)]
    anchor = str(anchor)
    m = len(support)
    if m < 2 or anchor not in support:
        return {"ok": False, "reason": "support"}
    zs = [spy.Symbol(s) for s in support]
    rng = session.current().rng("jets.point")
    point = {}

    def num(e):
        for sym in sorted(e.free_symbols, key=str):
            if sym not in point:
                point[sym] = spy.Integer(rng.randint(2, 997))
        return e.xreplace(point)

    jets = [_jets_of(*(tuple(str(x) for x in _as_list(c[k])) for k in ("f", "ic", "g"))) for c in conds]
    rows, numrows = [], []
    rank = 0
    for order in range(max_order + 1):
        for js in jets:
            for i in range(len(js.orders[order])):
                if work[0] > work[1]:
                    return {"ok": False, "reason": "work limit"}
                got = [js.entry(order, i, z, max_chars // 20) for z in zs]
                row = [r for r, _ in got]
                if all(r == 0 for r in row):
                    continue
                size = sum(n for _, n in got)
                work[0] += size
                # a minor of rows this large does not simplify in bounded time
                if size > max_chars // 20:
                    continue
                nr = [num(r) for r in row]
                if spy.Matrix(numrows + [nr]).rank() > rank:
                    rows.append(row)
                    numrows.append(nr)
                    rank += 1
                    if rank == m - 1:
                        break
            if rank == m - 1:
                break
        if rank == m - 1:
            break
        if order == max_order:
            break
        for js in jets:
            for _, size in js.extend(order + 1, max_chars):
                work[0] += size
                if size > max_chars:
                    return {"ok": False, "reason": "jet too large"}
    if rank < m - 1:
        return {"ok": False, "reason": "rank %d of %d within order %d" % (rank, m - 1, max_order)}
    M = spy.Matrix(rows)
    comps = []
    for i in range(m):
        sub = M[:, [j for j in range(m) if j != i]]
        # the minor by cofactor expansion, kept as a product/sum tree (no expansion)
        comps.append((-1) ** i * (sub.det(method="berkowitz") if m > 2 else sub[0, 0]))
    ia = support.index(anchor)
    if comps[ia] == 0:
        return {"ok": False, "reason": "anchor component vanishes"}
    vec = {}
    for i in range(m):
        e = spy.together(comps[i] / comps[ia])
        # cancel() and factor() only while they stay cheap; the caller verifies the
        # entry modulo a fresh prime either way
        if len(str(e)) <= max_chars // 40:
            e = factor(spy.cancel(e))
        if len(str(e)) > max_chars:
            return {"ok": False, "reason": "closed form too large"}
        if e != 0:
            vec[support[i]] = str(e)
    return {"ok": True, "vector": vec, "order": int(order)}


def _jet_expand_chains(conds):
    """Chains of segments as jet conditions at gap order 0, in two lists: the first and the later segments."""
    out, extra = [], []
    for c in _as_list(conds):
        c = dict(c)
        if "segments" not in c:
            out.append(c)
            continue
        segs = [dict(sg) for sg in _as_list(c["segments"])]
        if not segs:
            continue
        ic = [str(l) for l in _as_list(segs[0]["ic"])]
        out.append({"f": segs[0]["f"], "g": segs[0]["g"], "ic": ic})
        for sg in segs[1:]:
            if not sg.get("time_fixed", True):
                break
            icd = dict(l.split(" = ", 1) for l in ic)
            pre = dict(icd)
            for ev in _as_list(sg.get("ev", [])):
                ev = dict(ev)
                X, v, how = str(ev["var"]), str(ev["value"]), str(ev["method"])
                # at gap order 0 a state in the value stands for the start value before the events
                v = replace_symbols(list(pre), ["(%s)" % e for e in pre.values()], v)
                old = icd.get(X, X)
                icd[X] = (
                    "(%s)" % v
                    if how == "replace"
                    else "(%s) + (%s)" % (old, v)
                    if how == "add"
                    else "(%s)*(%s)" % (old, v)
                )
            ic = ["%s = %s" % (X, e) for X, e in icd.items()]
            extra.append({"f": sg["f"], "g": sg["g"], "ic": ic})
    return out, extra
