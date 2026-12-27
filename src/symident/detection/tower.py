"""The stage tower (docs/method/global.rst, "The stage tower"): every segment of a condition is analyzed separately at
increasing orders, the free directions are cut at random values, and a coordinate with a unique value on the points of
the cut system is pinned for every later stage. A run modulo a prime yields the list of claims, each with the set E of
the original equations from which the system of the claim was formed. A test over Q at an integer point drawn after the
list accepts a claim where the system of E has finitely many points, at least one, and the claimed coordinate has the
value of the point on all of them (the pin by descent and the verified pin)."""

import contextlib
import heapq
import math
import sys
import time
from fractions import Fraction

import sympy as spy

from .. import session
from ..gfp import PRIMES
from ..sym.degrees import Atoms, Deg
from ..sym.parse import model_sympify
from . import work

# the closed parts of a block taken to msolve, and the points of a cut system kept
_MAX_PART = 250
_MAX_POINTS = 64
# the terms of the triangular elimination: the whole system, and one polynomial that grows
_TRI_TOTAL = 200000
_TRI_EACH = 4000
# the most term products of the substitution of one unknown in all equations, and of all substitutions of one system
_SUB_PRODUCTS = 5 * 10**6
_SUB_TOTAL = 5 * 10**7


def applies(series):
    """None where every condition consists of one segment without switch, free start, free power of a state at 0 and
    unknown input, with every start a number, a coordinate or a rational function of the coordinates; else the
    reason."""
    if series.inputs:
        return "the stage tower covers models without unknown inputs"
    if series.start_powers:
        return "the stage tower covers models without a free power of a state at 0"
    for part in series.parts:
        if len(part["segs"]) > 1:
            return "the stage tower covers models without events"
        seg = part["segs"][0]
        if seg.get("free") or seg.get("on") is not None:
            return "the stage tower covers models without switches and free starts"
        for v, _num, _den in seg["x0"]:
            if v is None:
                return "the stage tower covers models without free starts"
    return None


def _vanishes(e):
    """Whether the expression `e` is zero; a value at a rational point excludes it before e is put in normal form."""
    rng = session.current().rng("vanishing", str(sorted(map(str, e.free_symbols))))
    at = e.xreplace({s: spy.Integer(rng.randint(2, 10**6)) for s in sorted(e.free_symbols, key=str)})
    if at.is_Rational and at != 0:
        return False
    return spy.cancel(e) == 0


def _constant_states(f, known):
    """The states of `known` ({symbol: value}) that are constant along the segment with the right-hand sides `f`
    ({symbol: expression}): the largest set C whose right-hand sides vanish with the states of C at their values,
    for every value of the other states."""
    C = {x for x in known if x in f}
    while True:
        at = {x: known[x] for x in C}
        drop = {x for x in C if not _vanishes(f[x].xreplace(at))}
        if not drop:
            return C
        C -= drop


def _jump_pins(part, coords, positive, p, rng, order=4):
    """The time of the first event of a condition as a coordinate pinned without a random step, else None. The
    coordinate must occur nowhere else in the condition, and an output coefficient at the start must differ between
    the right-hand sides and the states before and after the event (the lemma of the time of an event)."""
    from .conditions import compose_event
    from .discrete import Series

    segs = part["segments"]
    if len(segs) < 2:
        return None
    t = str(segs[1]["t"]).strip("() ")
    if t not in coords:
        return None
    texts = [str(v) for seg in segs for d in (seg["f"], seg["g"], seg.get("ic") or {}) for v in d.values() if v]
    texts += [str(e["value"]) for seg in segs[1:] for e in seg.get("events") or []]
    if any(spy.Symbol(t) in model_sympify(x).free_symbols for x in texts):
        return None
    ic = dict(segs[0]["ic"])
    if any(v is None for v in ic.values()):
        return None
    after = dict(ic)
    sub = {spy.Symbol(x): model_sympify(f"({v})") for x, v in ic.items()}
    for e in segs[1].get("events") or []:
        v = model_sympify(str(e["value"])).xreplace(sub)
        after[e["var"]] = compose_event(after[e["var"]], e["method"], f"({v})")
    a = {**segs[0], "ic": ic}
    b = {"f": segs[1]["f"], "g": segs[1]["g"], "ic": after, "t": segs[0]["t"], "label": ""}
    point = {spy.Symbol(c): spy.Integer(rng.randint(2, p - 1)) for c in coords}
    try:
        ya = Series([{"segments": [a]}], coords, positive).numeric(point, order, p=p)
        yb = Series([{"segments": [b]}], coords, positive).numeric(point, order, p=p)
    except (ValueError, ZeroDivisionError):
        return None
    if ya is None or yb is None or len(ya) != len(yb):
        return None
    return coords.index(t) if any(u != v for u, v in zip(ya, yb)) else None


def segment_units(parts, coords, positive):
    """(units, coordinates, exact): the units of the stage tower, each one segment of a condition, over the
    coordinates and a new coordinate for each unknown start after an event, and the event times pinned by the jump
    at the event. A start after an event is known where the state is constant at a known value on the preceding
    segment, or where an event sets the state from known values. The unit after an event whose time is neither a number
    nor pinned is omitted, and so is every later unit of the condition. Each Series has the attributes `free_starts`,
    the new coordinates it depends on, and `crossing`."""
    from .conditions import compose_event, time_value
    from .discrete import Series

    rng = session.current().rng("discrete jumps", tuple(coords))
    p = PRIMES[0]
    ext = list(coords)
    exact = []
    plan = []
    for c, part in enumerate(parts):
        segs = part["segments"]
        if segs[0].get("on") is not None and None in segs[0]["ic"].values():
            got = _crossing_unit(c, segs[0])
            if got is not None:
                ext += [x for x in got[1] if x not in ext]
                plan.append(({**part, "segments": [got[0]]}, got[1], True))
            continue
        plan.append(({**part, "segments": segs[:1]}, [], False))
        if len(segs) < 2 or any(v is None for v in segs[0]["ic"].values()):
            continue
        tau = _jump_pins(part, coords, positive, p, rng)
        if tau is not None and tau not in exact:
            exact.append(tau)
        known = {spy.Symbol(x): model_sympify(f"({v})") for x, v in segs[0]["ic"].items()}
        for j in range(1, len(segs)):
            prev, seg = segs[j - 1], segs[j]
            fp = {spy.Symbol(x): model_sympify(f"({v})") for x, v in prev["f"].items()}
            pre = {x: known[x] for x in _constant_states(fp, known)}
            if "time" in seg["f"]:
                pre[spy.Symbol("time")] = model_sympify(f"({seg['t']})")
            start = dict(pre)
            for e in seg.get("events") or []:
                x, v = spy.Symbol(e["var"]), model_sympify(f"({e['value']})")
                if v.free_symbols - {spy.Symbol(c_) for c_ in coords} - set(pre):
                    start.pop(x, None)
                    continue
                v = v.xreplace(pre)
                if e["method"] == "replace":
                    start[x] = v
                elif x in start:
                    start[x] = model_sympify(compose_event(f"({start[x]})", e["method"], f"({v})"))
            ic, new = {}, []
            for x in seg["f"]:
                if spy.Symbol(x) in start:
                    ic[x] = str(start[spy.Symbol(x)])
                else:
                    ic[x] = f"si_s{c}_{j}_{x}"
                    new.append(ic[x])
            known = dict(start)
            tname = str(seg["t"]).strip("() ")
            # the coefficients after an event are invariants of the output where the event time is
            if time_value(str(seg["t"])) is None and not (tname in coords and coords.index(tname) in exact):
                break
            unit = {"f": seg["f"], "g": seg["g"], "ic": ic, "t": seg["t"], "label": seg.get("label", "")}
            ext += [x for x in new if x not in ext]
            plan.append(({**part, "segments": [unit]}, new, False))
    units = []
    for unit, new, crossing in plan:
        u = Series([unit], ext, positive if positive is True else list(positive) + new)
        u.free_starts, u.crossing = new, crossing
        units.append(u)
    return units, ext, exact


def _crossing_unit(c, seg):
    """(segment, new coordinates) of a copy started on the switching surface q = 0; None if the
    numerator of q is linear in no free state."""
    free = [x for x, v in seg["ic"].items() if v is None]
    num = spy.fraction(spy.together(model_sympify(f"({seg['on']})")))[0]
    order = [x for x in free if x != "time"] + [x for x in free if x == "time"]
    solve = None
    for x in order:
        P = spy.Poly(num, spy.Symbol(x))
        if P.degree() == 1:
            solve = (x, P.all_coeffs())
            break
    if solve is None:
        return None
    names = {x: f"si_s{c}_0_{x}" for x in free if x != solve[0]}
    to = {spy.Symbol(x): spy.Symbol(n) for x, n in names.items()}
    A, B = (e.xreplace(to) for e in solve[1])
    ic = {x: names.get(x, v) for x, v in seg["ic"].items()}
    ic[solve[0]] = str(spy.cancel(-B / A))
    unit = {"f": seg["f"], "g": seg["g"], "ic": ic, "t": seg["t"], "label": seg.get("label", "")}
    return unit, list(names.values())


# sparse polynomials {((variable, exponent), ...): coefficient}, modulo p (p > 0) or over Q (p = 0)


def _vars(P):
    return {v for mm in P for v, _ in mm}


def _deg(P):
    return max((sum(e for _, e in mm) for mm in P), default=0)


def _norm(c, p):
    return c % p if p else c


def _div(a, b, p):
    return a * pow(b, -1, p) % p if p else Fraction(a) / b


def _mul(a, b, p):
    work.charge(len(a) * len(b))
    out = {}
    for ma, ca in a.items():
        da = dict(ma)
        for mb, cb in b.items():
            d = dict(da)
            for v, e in mb:
                d[v] = d.get(v, 0) + e
            mm = tuple(sorted(d.items()))
            out[mm] = _norm(out.get(mm, 0) + ca * cb, p)
    return {m: c for m, c in out.items() if c}


def _sub(P, v, expr, p, pows=None):
    """P with the variable v replaced by the polynomial expr; `pows` caches the powers of expr across calls."""
    if v not in _vars(P):
        return P
    if len(expr) <= 1 and all(not mm for mm in expr):
        return _sub_number(P, v, expr.get((), 0), p)
    if pows is None:
        pows = [{(): 1}]
    out = {}
    for mm, c in P.items():
        e = dict(mm).get(v)
        if not e:
            out[mm] = _norm(out.get(mm, 0) + c, p)
            continue
        while len(pows) <= e:
            pows.append(_mul(pows[-1], expr, p))
        # the power times one term has the terms in the order of the repeated product with expr
        t = _mul({tuple(x for x in mm if x[0] != v): c}, pows[e], p)
        for m2, c2 in t.items():
            out[m2] = _norm(out.get(m2, 0) + c2, p)
    return {m: c for m, c in out.items() if c}


def _sub_number(P, v, x, p):
    """P with the variable v replaced by the number x, the terms in the same order as in _sub()."""
    out = {}
    for mm, c in P.items():
        e = 0
        for w, f in mm:
            if w == v:
                e = f
                break
        if not e:
            out[mm] = _norm(out.get(mm, 0) + c, p)
            continue
        t = c * pow(x, e, p) % p if p else c * x**e
        if not t:
            continue
        m2 = tuple(y for y in mm if y[0] != v)
        out[m2] = _norm(out.get(m2, 0) + t, p)
    return {m: c for m, c in out.items() if c}


def _eval(P, vals, p):
    acc = 0
    for mm, c in P.items():
        t = c
        for v, e in mm:
            if v not in vals:
                return None
            t = t * pow(vals[v], e, p) % p if p else t * vals[v] ** e
        acc = _norm(acc + t, p)
    return acc


def target_polys(expr, syms):
    """(numerator, denominator) of the rational function `expr` of the coordinates `syms` as polynomials
    {((index, exponent), ...): integer} over the indices of the coordinates."""
    num, den = spy.fraction(spy.cancel(spy.together(expr)))
    polys = [spy.Poly(e, *syms) for e in (num, den)]
    scale = math.lcm(*[int(spy.Rational(c).q) for P in polys for c in P.coeffs()])
    return tuple({tuple((i, k) for i, k in enumerate(m) if k): int(c * scale) for m, c in P.terms()} for P in polys)


def _target_value(g, vals, p):
    """The value of the target g = (num, den) at {index: value}; None at a pole or where a coordinate has no value."""
    a, b = _eval(_reduce(g[0], p), vals, p), _eval(_reduce(g[1], p), vals, p)
    if a is None or b is None or not b:
        return None
    return _div(a, b, p)


def _reduce(P, p):
    return {m: c % p for m, c in P.items() if c % p} if p else {m: Fraction(c) for m, c in P.items()}


def _target_pin(g, w, p):
    """The equation num(x) - w den(x) of a target with the value w."""
    out = dict(_reduce(g[0], p))
    for m, c in _reduce(g[1], p).items():
        out[m] = _norm(out.get(m, 0) - w * c, p)
    return {m: c for m, c in out.items() if c}


def _target_vars(g):
    return _vars(g[0]) | _vars(g[1])


class _System:
    """Equations, each with the set of original equations it was formed from, the saturation, and the solved variables:
    {variable: (polynomial in the remaining variables, provenance)}. Every step is an equivalence outside the zeros of
    the saturation. The order of the equations is preserved; an index of the variables locates the equations changed
    by a step."""

    def __init__(self, eqs, sat, p, n, prov=None, solved=None):
        self.sat, self.p, self.n = [dict(f) for f in sat], p, n
        self._satv = [_vars(f) for f in self.sat]
        self.empty = False
        self._spent = 0
        self._eq, self._occ, self._next, self._const = {}, {}, 0, set()
        if prov is None:
            prov = [(P, frozenset([j])) for j, P in enumerate(eqs) if P]
        for P, pr in prov:
            self._add(P, pr)
        self.solved = dict(solved or {})

    def _add(self, P, pr):
        k = self._next
        self._next += 1
        vs = _vars(P)
        self._eq[k] = (P, pr, vs)
        for v in vs:
            self._occ.setdefault(v, set()).add(k)
        if not vs:
            self._const.add(k)
        return k

    def _drop(self, k):
        _, _, vs = self._eq.pop(k)
        for v in vs:
            self._occ[v].discard(k)

    @property
    def eqs(self):
        return [(P, pr) for P, pr, _ in self._eq.values()]

    @property
    def solved(self):
        return self._solved

    @solved.setter
    def solved(self, d):
        self._solved, self._socc = d, {}
        for w, (e, _) in d.items():
            for v in _vars(e):
                self._socc.setdefault(v, set()).add(w)

    def _apply(self, v, expr, prov, skip=None, done=None):
        """Replace v by expr and return the keys of the changed equations. `done` contains equations in which v is
        already replaced."""
        p = self.p
        ev = _vars(expr)
        pows = [{(): 1}]
        for w in sorted(self._socc.pop(v, ())):
            e, pr = self._solved[w]
            if v not in _vars(e):
                continue
            e = _sub(e, v, expr, p, pows)
            self._solved[w] = (e, pr | prov)
            for u in ev:
                self._socc.setdefault(u, set()).add(w)
        self._solved[v] = (expr, prov)
        for u in ev:
            self._socc.setdefault(u, set()).add(v)
        if skip is not None:
            self._drop(skip)
        changed = []
        for k in sorted(self._occ.pop(v, ())):
            P, pr, old = self._eq[k]
            P, pr = done[k] if done and k in done else _sub(P, v, expr, p, pows), pr | prov
            if not P:
                for u in old:
                    if u != v:
                        self._occ[u].discard(k)
                del self._eq[k]
                continue
            vs = _vars(P)
            for u in old - vs:
                if u != v:
                    self._occ[u].discard(k)
            for u in vs - old:
                self._occ.setdefault(u, set()).add(k)
            self._eq[k] = (P, pr, vs)
            if not vs:
                self._const.add(k)
            changed.append(k)
        # a nonzero number among the equations: no point
        if any(k in self._eq for k in self._const):
            self.empty = True
        for i, f in enumerate(self.sat):
            if v in self._satv[i]:
                self.sat[i] = f = _sub(f, v, expr, p, pows)
                self._satv[i] = _vars(f)
                if not f:
                    self.empty = True
        return changed

    def _first(self, check, step):
        """Apply step(key, hit) to the first equation for which check(P, pr) returns a hit, until none remains."""
        heap = []
        for k, (P, pr, _) in self._eq.items():
            if check(P, pr) is not None:
                heap.append(k)
        heapq.heapify(heap)
        while heap and not self.empty:
            k = heapq.heappop(heap)
            if k not in self._eq:
                continue
            hit = check(*self._eq[k][:2])
            if hit is None:
                continue
            for c in step(k, hit):
                heapq.heappush(heap, c)
            if k in self._eq:
                heapq.heappush(heap, k)

    def fix(self, keep=frozenset()):
        """Solve successively for the variables determined by an equation a*v + b. A jet that is not in `keep`, occurs
        in no factor of the saturation and in one equation only, there as a separate linear term, is removed with that
        equation."""
        p = self.p

        def unary(P, pr):
            vs = {mm[0][0] for mm in P if mm}
            if len(vs) == 1 and all(not mm or (len(mm) == 1 and mm[0][1] == 1) for mm in P):
                v = next(iter(vs))
                return v, {(): _div(-P.get((), 0), P[((v, 1),)], p)}, pr
            return None

        self._first(unary, lambda k, h: self._apply(*h, skip=k))
        if self.empty:
            return
        insat = set().union(*[_vars(f) for f in self.sat]) if self.sat else set()
        occ = self._occ

        def lone(P, _pr):
            for mm in P:
                if len(mm) == 1 and mm[0][1] == 1:
                    w = mm[0][0]
                    if w >= self.n and w not in insat and w not in keep and len(occ[w]) == 1:
                        return True
            return None

        def drop(k, _hit):
            vs = self._eq[k][2]
            self._drop(k)
            return [next(iter(occ[w])) for w in vs if len(occ[w]) == 1]

        self._first(lone, drop)

    def monomials(self, keep=frozenset()):
        """Substitute v = c*m for an equation a*v + b*m with m free of v; a coordinate is replaced only by a monomial
        in coordinates."""
        p = self.p

        def pair(P, pr):
            if len(P) != 2:
                return None
            for (mv, a), (mo, b) in (tuple(P.items()), tuple(P.items())[::-1]):
                if len(mv) == 1 and mv[0][1] == 1:
                    v = mv[0][0]
                    if v in keep or any(w == v for w, _ in mo):
                        continue
                    if v >= self.n or all(w < self.n for w, _ in mo):
                        return v, {mo: _div(-b, a, p)}, pr
            return None

        self._first(pair, lambda k, h: self._apply(*h))

    def _fits(self, v, expr):
        """Whether the term products of replacing v by expr everywhere are within the caps; they are counted if so."""
        polys = [self._eq[k][0] for k in self._occ.get(v, ())] + [self._solved[w][0] for w in self._socc.get(v, ())]
        polys += [f for f, vs in zip(self.sat, self._satv) if v in vs]
        n = work.substitution_products([e for P in polys for mm in P for w, e in mm if w == v], len(expr))
        if n > _SUB_PRODUCTS or self._spent + n > _SUB_TOTAL:
            return False
        self._spent += n
        return True

    def linear(self, keep=frozenset()):
        """Solve each equation of degree one for the unknown with the largest (is a jet, index), unless the substitution
        is past the caps on the term products."""
        p = self.p

        def lin(P, pr):
            if _deg(P) != 1:
                return None
            cands = [v for v in _vars(P) if v not in keep]
            if not cands:
                return None
            v = max(cands, key=lambda w: (w >= self.n, w))
            if not self._fits(v, P):
                return None
            a = P[((v, 1),)]
            return v, {mm: _div(-c, a, p) for mm, c in P.items() if mm != ((v, 1),)}, pr

        self._first(lin, lambda k, h: self._apply(*h, skip=k))

    def triangular(self, keep=frozenset()):
        """Replace each jet that occurs in an equation in one term only, a number times the jet, by the remainder of
        the equation, the shortest equation first, within the caps on the terms."""
        skipped = set()
        lone = {}

        def alone(key):
            # the jets in one term of the equation only, that term the jet itself, in the order of _vars()
            P, _, vs = self._eq[key]
            if key not in lone or lone[key][0] is not P:
                cnt = {}
                for mm in P:
                    for w, _ in mm:
                        cnt[w] = cnt.get(w, 0) + 1
                lone[key] = (P, [v for v in vs if v >= self.n and v not in keep and cnt[v] == 1 and ((v, 1),) in P])
            return lone[key][1]

        while not self.empty:
            best = None
            keys = list(self._eq)
            for j, key in enumerate(keys):
                P = self._eq[key][0]
                if best is not None and len(P) >= best[0]:
                    continue
                for v in alone(key):
                    if (j, v) not in skipped:
                        best = (len(P), j, v)
                        break
            if best is None:
                break
            _, j, v = best
            P, pr, _ = self._eq[keys[j]]
            a = P[((v, 1),)]
            expr = {mm: _div(-c, a, self.p) for mm, c in P.items() if mm != ((v, 1),)}
            if not self._fits(v, expr):
                skipped.add((j, v))
                continue
            total, ok, done = 0, True, {}
            occ = self._occ.get(v, set())
            pows = [{(): 1}]
            for k, key in enumerate(keys):
                Q = self._eq[key][0]
                if k == j or key not in occ:
                    total += len(Q)
                    continue
                R = done[key] = _sub(Q, v, expr, self.p, pows)
                if len(R) > _TRI_EACH and len(R) > len(Q):
                    ok = False
                    break
                total += len(R)
            if not ok or total > _TRI_TOTAL:
                skipped.add((j, v))
                continue
            self._apply(v, expr, pr, skip=keys[j], done=done)
            skipped = {(a_ - (1 if a_ > j else 0), b_) for a_, b_ in skipped if a_ != j}

    def value(self, v, sol, depth=0):
        if v in sol:
            return sol[v]
        if v not in self.solved or depth > 200:
            return None
        e, _ = self.solved[v]
        vals = {}
        for w in _vars(e):
            x = self.value(w, sol, depth + 1)
            if x is None:
                return None
            vals[w] = x
        return _eval(e, vals, self.p)

    def prov_of(self, v):
        return self.solved[v][1] if v in self.solved else frozenset()


def _components(keep, polys, sat):
    parent = {i: i for i in keep}

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for P in list(polys) + list(sat):
        vs = sorted(_vars(P) & parent.keys())
        for a, b in zip(vs, vs[1:]):
            parent[find(a)] = find(b)
    out = {}
    for i in keep:
        out.setdefault(find(i), []).append(i)
    return list(out.values())


def _matching(adj):
    """A maximum matching of the equations (lists of variables) with the variables: {variable: equation}."""
    mv, me = {}, {}
    for e0 in range(len(adj)):
        parent, seen, stack, end = {}, {e0}, [e0], None
        while stack and end is None:
            e = stack.pop()
            for v in adj[e]:
                if v in parent:
                    continue
                parent[v] = e
                if v not in mv:
                    end = v
                    break
                if mv[v] not in seen:
                    seen.add(mv[v])
                    stack.append(mv[v])
        if end is None:
            continue
        v = end
        while True:
            e = parent[v]
            prev = me.get(e)
            mv[v], me[e] = e, v
            if e == e0:
                break
            v = prev
    return mv


def _closure(seeds, adj, mv):
    """The unknowns reachable from `seeds` through the matched equations; None where one of them is unmatched."""
    c, todo = set(seeds), list(seeds)
    if any(v not in mv for v in c):
        return None
    while todo:
        for w in adj[mv[todo.pop()]]:
            if w not in c:
                if w not in mv:
                    return None
                c.add(w)
                todo.append(w)
    return c


def _parts(eqs, sat, keep, need):
    """Per component of the unknowns `keep` that contains one of `need`: the closed parts to be tested, smallest
    first."""
    out = []
    for sub in _components(keep, [P for P, _ in eqs], sat) if keep else []:
        if not set(sub) & need:
            continue
        sp = [(P, pr) for P, pr in eqs if _vars(P) & set(sub)]
        adj = [sorted(_vars(P)) for P, _ in sp]
        mv = _matching(adj)
        seeds = [v for v in sub if v in need]
        small = min((c for c in (_closure([v], adj, mv) for v in seeds) if c), key=len, default=None)
        tries = [c for c in (small, _closure(seeds, adj, mv)) if c and len(c) < len(sub)] + [set(sub)]
        out.append((sub, sp, tries))
    return out


def _local_blocks(beq, loc, tv, need, n, p, jo=None):
    """[(equations, unknowns)]: for each coordinate of `need` in `loc`, the equations within a set A of unknowns that is
    extended from the coordinate by the equation with the fewest unknowns outside A. The first A is returned where that
    coordinate vanishes on the kernel of the Jacobian at the true values `tv` and the kernel is free in coordinates
    only; smallest first, each smaller than `loc`. A stage treats such a block as a component. `jo` ({jet: order})
    orders the pivots among the jets, highest order first, which keeps the elimination sparse; the blocks do not
    depend on it."""
    vs = [_vars(P) for P, _ in beq]
    on = {}
    for j, V in enumerate(vs):
        for v in V:
            on.setdefault(v, []).append(j)
    shared = {"vs": vs, "on": on, "beq": beq, "tv": tv, "n": n, "p": p, "jo": jo, "grads": {}}
    # the growth from a set depends on the set alone: a growth that reaches a set of an earlier one follows it
    seen = {}
    out = {}
    for i in sorted(v for v in loc if v < n and v in need):
        path, s = _Growth(i, shared), 0
        own = True
        while True:
            if own:
                h = path.hash[s]
                if h in seen and seen[h][0].at(seen[h][1]) == path.at(s):
                    path, s = seen[h]
                    own = False
                else:
                    seen.setdefault(h, (path, s))
            if path.size[s] >= len(loc):
                break
            if path.closed[s] and path.ok[s] and path.rank[s] == path.jets[s] and path.ech.spans(i, s):
                A = path.at(s)
                out.setdefault(A, [beq[j] for j in sorted(path.eqs[: path.closed[s]])])
                break
            if not path.ok[s] or not path.reach(s + 1):
                break
            s += 1
    return [(out[A], set(A)) for A in sorted(out, key=len)]


class _Growth:
    """The sequence of sets A of _local_blocks() from one start; per state the size, equations, jets, jet rank and hash
    of A."""

    def __init__(self, start, sh):
        self.sh, self.start = sh, start
        self.A, self.left, self.near, self.eqs, self.adds = {start}, {}, [], [], []
        self.ech = _Echelon(sh["n"], sh["p"], sh["jo"])
        self.size, self.closed, self.ok, self.jets, self.rank, self.hash = [], [], [], [], [], []
        self._ok, self._jets, self._hash, self.end = True, 0, 0, False
        self._grow([start], 0)
        self._record()

    def _grow(self, new, s):
        sh = self.sh
        vs, tv, n = sh["vs"], sh["tv"], sh["n"]
        for v in new:
            self._ok = self._ok and v in tv
            self._jets += v >= n
            self._hash = (self._hash + (v + 1) * 0x9E3779B97F4A7C15) % (1 << 64)
            for j in sh["on"].get(v, ()):
                self.left[j] = self.left.get(j, len(vs[j])) - 1
                if self.left[j]:
                    heapq.heappush(self.near, (self.left[j], j))
                    continue
                self.eqs.append(j)
                if self._ok:
                    if j not in sh["grads"]:
                        g = _gradient(sh["beq"][j][0], tv, sh["p"])
                        sh["grads"][j] = {self.ech.key(w): x for w, x in g.items()}
                    self.ech.add(sh["grads"][j], s)

    def _record(self):
        self.size.append(len(self.A))
        self.closed.append(len(self.eqs))
        self.ok.append(self._ok)
        self.jets.append(self._jets)
        self.rank.append(self.ech.jets)
        self.hash.append(self._hash)

    def reach(self, s):
        """Whether state s exists; the steps up to it are computed as required."""
        while len(self.size) <= s and not self.end:
            near, left = self.near, self.left
            while near and left[near[0][1]] != near[0][0]:
                heapq.heappop(near)
            if not near:
                self.end = True
                break
            add = self.sh["vs"][near[0][1]] - self.A
            self.A |= add
            self.adds.append(sorted(add))
            self._grow(self.adds[-1], len(self.size))
            self._record()
        return len(self.size) > s

    def at(self, s):
        """A at state s."""
        return frozenset([self.start, *(v for a in self.adds[:s] for v in a)])


def _gradient(P, vals, p):
    """{variable: value} of the gradient of P at `vals` modulo p, without the zeros."""
    r = {}
    for mm, c in P.items():
        for v, e in mm:
            t = c * e % p
            for w, f in mm:
                t = t * pow(vals[w], f - (1 if w == v else 0), p) % p
            if t:
                r[v] = (r.get(v, 0) + t) % p
    return {v: x for v, x in r.items() if x}


class _Echelon:
    """Rows modulo p in echelon form with leading entry 1, jets before coordinates; `jets` is the rank on the jets."""

    def __init__(self, n, p, jo=None):
        self.n, self.p, self.piv, self.jets, self.jo, self.when = n, p, {}, 0, jo, {}

    def key(self, v):
        if v < self.n:
            return v + (1 << 62)
        return v if self.jo is None else v - (self.jo[v] << 32)

    def _reduce(self, r, upto=None):
        """(leading key, row) of r reduced by the pivots up to tag `upto`, (None, {}) in the row space; changes r."""
        p, piv, when = self.p, self.piv, self.when
        h = list(r)
        heapq.heapify(h)
        while h:
            j = heapq.heappop(h)
            f = r.get(j)
            if f is None:
                continue
            row = piv.get(j)
            if row is None or (upto is not None and when[j] > upto):
                return j, r
            work.charge(len(row))
            # the leading entry of a pivot row is 1, the others lie after it
            del r[j]
            for k, x in row.items():
                if k == j:
                    continue
                y = r.get(k)
                if y is None:
                    r[k] = -f * x % p
                    heapq.heappush(h, k)
                else:
                    y = (y - f * x) % p
                    if y:
                        r[k] = y
                    else:
                        del r[k]
        return None, r

    def add(self, row, tag=0):
        j, r = self._reduce(dict(row))
        if j is None:
            return
        inv = pow(r[j], -1, self.p)
        self.piv[j] = {k: x * inv % self.p for k, x in r.items()}
        self.when[j] = tag
        self.jets += j < (1 << 62)

    def spans(self, i, upto=None):
        """Whether the unit row for the variable i lies in the span of the rows up to the tag `upto`."""
        return self._reduce({self.key(i): 1}, upto)[0] is None


# the kernel of the Jacobian of a block at the point


def _jacobian_rows(polys, cols, vals, p):
    at = {v: j for j, v in enumerate(cols)}
    rows = []
    for Q in polys:
        r = {}
        for mm, c in Q.items():
            for v, e in mm:
                if v not in at:
                    continue
                t = c * e % p
                for w, f in mm:
                    t = t * pow(vals[w], f - (1 if w == v else 0), p) % p
                if t:
                    r[at[v]] = (r.get(at[v], 0) + t) % p
        rows.append({j: x for j, x in r.items() if x})
    return rows


def _kernel_structure(rows, ncols, p):
    """(free, clean): the columns without pivot of the reduced row echelon form, pivots in the order of the columns,
    and the pivot columns whose reduced row has no entry in a free column, which are zero on the kernel."""
    ech = _Echelon(0, p)
    for r in rows:
        ech.add(r)
    piv = ech.piv
    free = [j for j in range(ncols) if j not in piv]
    red = {}
    for j in sorted(piv, reverse=True):
        r = dict(piv[j])
        for k in [k for k in r if k != j and k in red]:
            f = r.pop(k)
            for k2, x in red[k].items():
                if k2 != k:
                    y = (r.get(k2, 0) - f * x) % p
                    if y:
                        r[k2] = y
                    else:
                        r.pop(k2, None)
        red[j] = r
    clean = [j for j, r in red.items() if all(k == j for k in r)]
    return free, clean


class _Unit:
    """One condition at one order: the original equations at a point as a list with a tag each, ("static", j),
    ("row", r, k), ("pin", j), and the degree bounds of the rows."""

    def __init__(self, series, order, positive):
        from .discrete import Fiber, _fiber_degrees

        self.series, self.order = series, order
        self.fib = Fiber(series, order, positive)
        self.n = len(self.fib.names)
        self.too_large = getattr(self.fib, "too_large", None)
        self._rows = self._degrees = None
        self._free = {}
        self._raw, self._tv, self._jo = {}, {}, None
        self._fd = _fiber_degrees if not self.too_large else None

    def raw(self, point, p):
        """[(polynomial, tag)] of the equations at `point`, modulo p or over Q; None at a pole. The polynomials are
        shared between calls and never modified in place."""
        key = (p, tuple(sorted((str(s), int(v)) for s, v in point.items())))
        if key not in self._raw:
            self._raw[key] = self._build_raw(point, p)
        return self._raw[key]

    def true_values(self, point, truth, p):
        key = (p, tuple(sorted((str(s), int(v)) for s, v in point.items())))
        if key not in self._tv:
            self._tv[key] = _true_values(self, point, truth, p)
        return self._tv[key]

    def _build_raw(self, point, p):
        from .discrete import _clear

        fib = self.fib
        vals = fib.values(point, p)
        if vals is None:
            return None
        out = [(_clear(P, p), ("static", j)) for j, P in enumerate(fib.static)]
        for r, ((E, M), b, n) in enumerate(zip(fib.outs, vals, fib.orders)):
            for k in range(n + 1):
                P = {mm: -c for mm, c in M[k][0].items()}
                for l_ in range(k + 1):
                    for mm, c in E[l_][0].items():
                        P[mm] = P.get(mm, 0) + c * b[k - l_][0]
                out.append((_clear({mm: c for mm, c in P.items() if c}, p), ("row", r, k)))
        out += [(_clear(P, p), ("pin", j)) for j, P in enumerate(fib.pin_polys(point, p))]
        return out

    def jet_orders(self):
        """{jet: order} from the names of the jets."""
        if self._jo is None:
            self._jo = _jet_orders(self.fib, self.n)
        return self._jo

    def degrees(self):
        """({(r, k): (numerator, denominator degree)} of every row, degree of the saturation with the starts,
        [degrees of the pins]): bounds from the recursion of the series; a number has the degrees (0, 0)."""
        if self._degrees is None:
            s = self.series
            A = Atoms()
            outs = s._outputs([Deg(A, 1) for _ in s.cs], self.order, 0, Deg.const(A, 1), Deg.const(A, 0))
            rd = _row_pairs(outs, self.order, A)
            fd = self._fd(self.fib)
            ns = len(self.fib.static)
            satdeg = int(fd[ns])
            pins = [int(x) for x in fd[ns + 1 : ns + 1 + len(s.pins)]]
            starts = [(num, den) for part in s.parts for v, num, den in part["segs"][0]["x0"] if num]
            sdeg = max([1] + [max((sum(m) for m in num), default=0) for num, _ in starts])
            # the starts over the product L of their distinct denominators: deg s' <= deg s (max(1, q) + deg L)
            dens = {tuple(sorted(den.items())) for _, den in starts if den and max(sum(m) for m in den) > 0}
            dl = sum(max(sum(m) for m, _ in d) for d in dens)
            self._degrees = (rd, (sdeg + dl) * (satdeg - 1), pins)
        return self._degrees

    def free_degrees(self, free):
        """{(r, k): (numerator, denominator degree)} of every row with the jets `free` unknowns of degree one."""
        key = frozenset(free)
        if key not in self._free:
            s = self.series
            A = Atoms()
            names = self.fib.allnames
            s.given = {tuple(int(x) for x in names[v].split("_")[3:5]): Deg(A, 1) for v in free}
            try:
                outs = s._outputs([Deg(A, 1) for _ in s.cs], self.order, 0, Deg.const(A, 1), Deg.const(A, 0))
            finally:
                s.given = None
            self._free[key] = _row_pairs(outs, self.order, A)
        return self._free[key]


def _row_pairs(outs, order, A):
    out = {}
    for r, y in enumerate(outs or []):
        for k in range(order + 1):
            v = y[k][0] if y[k] else None
            if v is not None:
                out[(r, k)] = (0, 0) if v.c is not None else (v.dn, A.of(v.den))
    return out


def _defined_jet(P, n, jkey):
    """The jet defined by an equation of the model: the jet of highest order in it."""
    js = [(jkey[v], v) for v in _vars(P) if v >= n]
    if not js:
        return None
    top = max(o for o, _ in js)
    tops = [v for o, v in js if o == top]
    return tops[0] if len(tops) == 1 else None


def _jet_orders(fib, n):
    out = {}
    for i, nm in enumerate(fib.allnames[n:], n):
        out[i] = int(nm.rsplit("_", 1)[1])
    return out


def _product_defs(unit, raw, E):
    """{product jet: index of the equation of the jet} among the equations E."""
    names = unit.fib.allnames
    out = {}
    for j in E:
        if isinstance(j, tuple) or raw[j][1][0] != "static":
            continue
        P = raw[j][0]
        lone = [v for v in _vars(P) if names[v].startswith("si_q") and ((v, 1),) in P]
        if lone:
            out.setdefault(max(lone, key=lambda v: int(names[v].split("_")[2])), j)
    return out


def _with_products(unit, raw, E):
    """E extended recursively by the equation of every product jet that occurs in the equations of E."""
    defines = _product_defs(unit, raw, range(len(raw)))
    out = set(E)
    while True:
        read = {v for j in out if not isinstance(j, tuple) for v in _vars(raw[j][0]) if v in defines}
        add = {defines[v] for v in read} - out
        if not add:
            return frozenset(out)
        out |= add


def claim_bound(unit, raw, E, pins, cut, targets=(), tpins=()):
    """(numerator, info): the numerator of eps of the verified pin for the system of the original equations E, None
    without a degree bound: max(D_1, (m + deg s' + 2 delta_x) delta). Jets that occur in E without their equation count
    as open unknowns. A claimed target g = num / den enters as an additional unknown y with the row den(x) y - num(x),
    a pinned one (`tpins`) as the row num(x) den(theta) - den(x) num(theta)."""
    n = unit.n
    jkey = _jet_orders(unit.fib, n)
    tags = [t for _, t in raw]
    read = {v for j in E for v in _vars(raw[j][0]) if v >= n}
    have = {_defined_jet(raw[j][0], n, jkey) for j in E if tags[j][0] == "static"}
    names = unit.fib.allnames
    # a product jet whose equation E holds is defined by it, as _with_products() adds them; one without is not
    # a Taylor coefficient of a state, which the recursion of the degrees takes as free
    have |= {v for v in read if names[v].startswith("si_q")} & set(_product_defs(unit, raw, E))
    free = read - have
    if any(names[v].startswith("si_q") for v in free):
        return None, {"open": None, "free_jets": len(free), "rows": None}
    fixed = set(pins) | set(cut)
    opn = {v for j in E for v in _vars(raw[j][0]) if v < n} - fixed
    for g in targets:
        opn |= _target_vars(g) - fixed
    m = len(opn) + len(free) + len(targets)
    rd, ds, pindeg = unit.degrees()
    rx = unit.free_degrees(free)
    rows = [tags[j][1:] for j in E if tags[j][0] == "row"]
    info = {"open": len(opn), "free_jets": len(free), "rows": len(rows)}
    if any(r not in rd or r not in rx for r in rows):
        return None, info
    # f_k = A(x) B(theta) - B(x) A(theta): the free jets enter A(x) and B(x) only
    e = [max(rx[r][0] + rd[r][1], rx[r][1] + rd[r][0]) for r in rows]
    ex = [max(rx[r]) for r in rows]
    npin = [tags[j][1] for j in E if tags[j][0] == "pin"]
    for g in tpins:
        e.append(_deg(g[0]) + _deg(g[1]))
        ex.append(max(_deg(g[0]), _deg(g[1])))
    for g in targets:
        e.append(max(_deg(g[0]), _deg(g[1]) + 1))
        ex.append(max(_deg(g[0]), _deg(g[1]) + 1))
    e = sorted(e + [pindeg[i] for i in npin if i < len(pindeg)], reverse=True)
    ex = sorted(ex + [pindeg[i] for i in npin if i < len(pindeg)], reverse=True)
    q = min(m, len(e))
    delta, dx = math.prod(e[:q]), math.prod(ex[:q])
    d1 = math.prod(sorted(e + [1 + ds], reverse=True)[: min(m + 2, len(e) + 1)])
    info["rows"] = len(e)
    return max(d1, (m + ds + 2 * dx) * delta), info


def _stage(unit, point, truth, tv, pins, p, rng, need_all, targets=None, tpins=None, moved=frozenset()):
    """The claims of one unit at one order modulo p with the coordinates `pins` known: [claim], each {"pinned",
    "targets", "pins", "tpins", "cut", "E", "points"}. `targets` ({key: (num, den)}) are functions of the coordinates,
    pinned where they have a unique value on the points, `tpins` ({key: ((num, den), value)}) functions pinned before,
    `moved` the coordinates moved by a group of exact maps, which are never cut."""
    targets, tpins = targets or {}, tpins or {}
    from .discrete import _stage_points

    n = unit.n
    raw = unit.raw(point, p)
    if raw is None:
        return []
    base = [P for P, _ in raw]
    extra_tags = []
    for i in sorted(pins):
        base.append({((i, 1),): 1, (): (-truth[i]) % p})
        extra_tags.append(("x", i))
    for k in sorted(tpins):
        base.append(_target_pin(tpins[k][0], tpins[k][1], p))
        extra_tags.append(("g", k))
    nraw = len(raw)
    sat = [{m: c % p for m, c in f.items()} for f in unit.fib.sat]
    S = _System(base, sat, p, n)
    S.fix()
    S.monomials()
    S.fix()
    if S.empty:
        return []
    claims = []
    newly = [i for i in need_all if i in S.solved and not _vars(S.solved[i][0])]
    for i in newly:
        if S.solved[i][0].get((), 0) % p == truth[i]:
            claims.append(
                {
                    "pinned": [i],
                    "targets": [],
                    "pins": sorted(pins),
                    "tpins": sorted(tpins),
                    "cut": {},
                    "E": _tags(S.prov_of(i), nraw, extra_tags),
                    "points": 1,
                }
            )
    if claims:
        return claims
    keep = sorted({v for P, _ in S.eqs for v in _vars(P)})
    blocks = []
    for idx in _components(keep, [P for P, _ in S.eqs], S.sat):
        loc = set(idx)
        if not any(i < n for i in loc):
            continue
        beq = [(P, pr) for P, pr in S.eqs if _vars(P) & loc]
        blocks += _local_blocks(beq, loc, tv, need_all, n, p, unit.jet_orders()) + [(beq, loc)]
    for beq, loc in blocks:
        T = _System([], [f for f in S.sat if _vars(f) & loc], p, n, prov=beq)
        T.linear()
        if T.empty:
            continue
        cols = sorted({v for P, _ in T.eqs for v in _vars(P)}, key=lambda v: (v < n, v))
        if any(v not in tv for v in cols):
            continue
        free, clean = _kernel_structure(_jacobian_rows([P for P, _ in T.eqs], cols, tv, p), len(cols), p)
        det = {cols[j] for j in clean}
        detc = {i for i in det if i < n} | {v for v, (e, _) in T.solved.items() if v < n and _vars(e) <= det}
        q = sorted(detc & set(need_all))
        tq = sorted(k for k, g in targets.items() if _target_vars(g) <= detc | set(pins))
        if not q and not tq:
            continue
        cut = {cols[j]: rng.randint(2, 2**32) for j in free}
        if any(v >= n or v in moved for v in cut):
            # a jet in the cut: Theorem 1 cuts the kernel by coordinates; a moved coordinate leaves the orbit
            continue
        tcoords = set().union(*[_target_vars(targets[k]) for k in tq]) - set(pins) if tq else set()
        q = sorted(set(q) | tcoords)
        cuts = [({((v, 1),): 1, (): (-x) % p}, frozenset([("c", v)])) for v, x in cut.items()]
        U = _System([], T.sat, p, n, prov=T.eqs + cuts, solved=T.solved)
        U.fix(keep=set(q))
        U.linear(keep=set(q))
        U.triangular(keep=set(q))
        if U.empty:
            continue
        need = set(q)
        grown = True
        while grown:
            grown = False
            for v in list(need):
                if v in U.solved and not _vars(U.solved[v][0]) <= need:
                    need |= _vars(U.solved[v][0])
                    grown = True
        used = {v for P, _ in U.eqs for v in _vars(P)}
        keepu = [v for v in sorted(used) if v not in U.solved]
        sols, E, ok = [dict()], set(), True
        for _sub, sp, tries in _parts(U.eqs, U.sat, keepu, need):
            pts = None
            for A in tries:
                if len(A) > _MAX_PART:
                    continue
                inA = [(P, pr) for P, pr in sp if _vars(P) <= A]
                satA = [f for f in U.sat if _vars(f) <= A]
                got = _stage_points(unit.fib, A, [P for P, _ in inA], satA, p, memo=True)
                if got:
                    pts, EA = got, set().union(*[pr for _, pr in inA])
                    # a part that fixes one of the coordinates sought is enough for a claim
                    if len(got) == 1 or any(len({pt.get(v) for pt in got}) == 1 for v in need & A if v < n):
                        break
            if not pts or len(sols) * len(pts) > _MAX_POINTS:
                ok = False
                break
            E |= EA
            sols = [{**a, **b} for a in sols for b in pts]
        if not ok:
            continue

        def value(i, sol):
            return S.value(i, sol) if i in S.solved else U.value(i, sol)

        one = []
        for i in q:
            if i not in need_all:
                continue
            vs = {value(i, s) for s in sols}
            if len(vs) == 1 and None not in vs and next(iter(vs)) % p == truth[i]:
                one.append(i)
                E |= U.prov_of(i)
        tone = []
        for k in tq:
            g = targets[k]
            vs = set()
            for s_ in sols:
                at = {v: (pins[v] if v in pins else value(v, s_)) for v in _target_vars(g)}
                vs.add(None if None in at.values() else _target_value(g, at, p))
            if len(vs) == 1 and None not in vs and next(iter(vs)) == _target_value(g, truth, p):
                tone.append(k)
                for v in _target_vars(g):
                    E |= U.prov_of(v) | S.prov_of(v)
        if one or tone:
            E = _tags(E, nraw, extra_tags)
            claims.append(
                {
                    "pinned": one,
                    "targets": tone,
                    "pins": sorted(pins),
                    "tpins": sorted(tpins),
                    "cut": cut,
                    "E": E,
                    "points": len(sols),
                    "largest": len(E),
                }
            )
            return claims
    return claims


def _tags(E, nraw, extra_tags):
    """The provenance as indices of the raw equations and tags of the pins and the cut."""
    out = set()
    for j in E:
        if isinstance(j, tuple):
            out.add(j)
        elif j >= nraw:
            out.add(extra_tags[j - nraw])
        else:
            out.add(j)
    return frozenset(out)


def _true_values(unit, point, truth, p):
    """{variable: value} of the coordinates and of the jets determined by the equations at the point, modulo p; None at
    a pole."""
    raw = unit.raw(point, p)
    if raw is None:
        return None
    eqs = [P for P, _ in raw] + [{((i, 1),): 1, (): (-truth[i]) % p} for i in range(unit.n)]
    sat = [{m: c % p for m, c in f.items()} for f in unit.fib.sat]
    got = _closure_values(eqs, sat, p)
    if got is not None:
        return got
    S = _System(eqs, sat, p, unit.n)
    S.fix(keep=set(range(len(unit.fib.allnames))))
    return {v: e.get((), 0) % p for v, (e, _) in S.solved.items() if not _vars(e)}


def _residual(P, val, p):
    """P with the variables of `val` replaced by their values, as {monomial in the others: coefficient}."""
    out = {}
    for mm, c in P.items():
        rest = []
        for w, f in mm:
            if w in val:
                c = c * pow(val[w], f, p) % p
            else:
                rest.append((w, f))
        rest = tuple(rest)
        out[rest] = (out.get(rest, 0) + c) % p
    return {m: c for m, c in out.items() if c}


def _closure_values(eqs, sat, p):
    """The values of the variables determined by _System.fix(); None where an equation reduces to a nonzero number or a
    saturation factor vanishes."""
    val = {}
    vs = [_vars(P) for P in eqs]
    left = [len(V) for V in vs]
    on = {}
    for j, V in enumerate(vs):
        for v in V:
            on.setdefault(v, []).append(j)
    todo = [j for j, k in enumerate(left) if k == 1]
    while todo:
        j = todo.pop()
        if left[j] != 1:
            continue
        r = _residual(eqs[j], val, p)
        v = next(w for w in vs[j] if w not in val)
        if any(m and m != ((v, 1),) for m in r) or ((v, 1),) not in r:
            continue
        val[v] = -r.get((), 0) * pow(r[((v, 1),)], -1, p) % p
        for k in on[v]:
            left[k] -= 1
            if left[k] == 1:
                todo.append(k)
    for P in eqs:
        if list(_residual(P, val, p)) == [()]:
            return None
    if any(not _residual(f, val, p) for f in sat):
        return None
    return val


def run(series_parts, coords, positive, limits, log=None, need=None, exact=(), targets=None, moved=()):
    """{"claims", "pinned", "targets", "bound", "bits", "accepted", "why", "premise", "seconds"}: the stages modulo p,
    the bound of the list, and the test over Q. `series_parts` are the Series of the units, one segment each; `need`
    the indices of the coordinates to be pinned (all by default), `exact` those pinned before without a random step. A
    unit with the attribute `free_starts` depends on starts drawn as coordinates; "premise" states whether an accepted
    claim uses such a unit. `targets` ({key: (num, den)}, from target_polys()) are functions to be pinned in addition to
    the coordinates, the generators of the field fixed by a group of exact maps; `moved` the coordinates moved by the
    group, never pinned or cut."""
    t0 = time.monotonic()
    out = {"claims": [], "pinned": [], "targets": [], "bound": None, "bits": None, "accepted": [], "why": None}
    targets = dict(targets or {})
    moved = frozenset(moved)
    tknown = {}
    n = len(coords)
    p = PRIMES[0]
    rng = session.current().rng("discrete tower", tuple(coords))
    point = {spy.Symbol(c): spy.Integer(rng.randint(2, p - 1)) for c in coords}
    truth = {i: int(point[spy.Symbol(c)]) % p for i, c in enumerate(coords)}
    cap = 2 * n
    goal = (set(range(n)) if need is None else set(need)) - moved
    known = {i: truth[i] for i in exact}

    def done():
        return goal <= set(known) and set(targets) <= set(tknown)

    def eligible(u, N):
        return {k: g for k, g in targets.items() if k not in tknown and _target_vars(g) <= reads[(u, N)] | set(known)}

    dead = set()
    # a unit past the terms at one order is past them at every higher order
    large = set()
    units = {}
    reads = {}
    N = 1
    meter = work.Meter("the stage tower", work.CAPS["tower_stages"], "stages")
    most, spent = work.cap("tower_products"), None
    # the calls of msolve of all stages share one budget of work, and all products of terms another
    try:
        with (
            work.shared_work(most=work.cap("tower_work"), what="tower_work of the stage tower") as budget,
            work.local_caps(msolve_work=work.cap("msolve_work") / 4),
            work.budget(most, f"tower_products of {work._num(most)} products of terms"),
        ):
            while (
                not done()
                and N <= cap
                and not meter.over
                and budget.spent < budget.cap
                and len(large) < len(series_parts)
            ):
                new, tnew = {}, {}
                for u, s in enumerate(series_parts):
                    if budget.spent >= budget.cap:
                        break
                    key = (u, N, frozenset(i for i in reads.get((u, N), ()) if i in known), frozenset(tknown))
                    if u in large or key in dead or (u, N) in dead:
                        continue
                    if (u, N) in reads and not (reads[(u, N)] - set(known) - moved) and not eligible(u, N):
                        continue
                    if (u, N) not in units:
                        units[(u, N)] = _Unit(s, N, positive)
                    unit = units[(u, N)]
                    if unit.too_large:
                        large.add(u)
                        continue
                    if (u, N) not in reads:
                        # the coordinates read grow with the order
                        reads[(u, N)] = {v for P in unit.fib.static for mm in P for v, _ in mm if v < n}
                        for E_, M_ in unit.fib.outs:
                            for rows in (E_, M_):
                                for row in rows:
                                    for P in row:
                                        reads[(u, N)] |= {v for mm in P for v, _ in mm if v < n}
                    key = (u, N, frozenset(i for i in reads[(u, N)] if i in known), frozenset(tknown))
                    need = sorted(reads[(u, N)] - set(known) - moved)
                    tgo = eligible(u, N)
                    if not need and not tgo:
                        continue
                    tv = unit.true_values(point, truth, p)
                    if tv is None:
                        dead.add(key)
                        continue
                    meter.spend(1)
                    tp = {k: (targets[k], tknown[k]) for k in tknown}
                    got = _stage(unit, point, truth, tv, dict(known), p, rng, set(need), tgo, tp, moved)
                    if not got:
                        dead.add(key)
                        continue
                    for c in got:
                        # a coordinate that a unit before in this round claims already leaves the claim; the list is
                        # fixed before the point over Q, so the bound sums the claims kept
                        c["pinned"] = [i for i in c["pinned"] if i not in new]
                        c["targets"] = [k for k in c.get("targets", []) if k not in tnew]
                        if not c["pinned"] and not c["targets"]:
                            continue
                        c["unit"], c["order"] = u, N
                        if log:
                            log(
                                f"unit {u} order {N}: pinned {[coords[i] for i in c['pinned']]} and "
                                f"{len(c['targets'])} functions, {len(c['E'])} equations"
                            )
                        out["claims"].append(c)
                        new.update({i: truth[i] for i in c["pinned"]})
                        tnew.update({k: _target_value(targets[k], truth, p) for k in c["targets"]})
                if new or tnew:
                    known.update(new)
                    tknown.update(tnew)
                else:
                    for k_ in [k_ for k_ in units if k_[1] <= N]:
                        del units[k_]
                    N += 1
    except work.ExhaustedError as exc:
        # the coordinates pinned before the cap stand
        spent = str(exc)
    out["pinned"] = sorted(known)
    out["targets"] = sorted(tknown)
    out["seconds_modp"] = round(time.monotonic() - t0, 2)
    if meter.over:
        limits.append(f"the stage tower stopped: {meter.reason()}")
    if spent:
        limits.append(f"the stage tower stopped: {spent}")
    if budget.spent >= budget.cap:
        limits.append(f"the stage tower stopped: the calls of msolve reached the cap {budget.what}")
    if large and len(large) == len(series_parts) and not done():
        limits.append("the stage tower stopped: the equations of every unit have more terms than a count takes")
    if not done():
        out["why"] = f"the stages modulo p pin {len(goal & set(known))} of {len(goal)} coordinates"
        if targets:
            out["why"] += f" and {len(tknown)} of {len(targets)} functions fixed by the exact maps"
        out["seconds"] = round(time.monotonic() - t0, 2)
        return out
    _verify(out, series_parts, coords, positive, rng, log, goal, exact, targets, units)
    out["seconds"] = round(time.monotonic() - t0, 2)
    return out


def _verify(out, series_parts, coords, positive, rng, log=None, need=None, exact=(), targets=None, built=None):
    """The test over Q of the claims at one integer point drawn after the list, with as many bits as required for the
    sum of the bounds of all claims to be below _VERIFIED_AIM; `built` contains units of the stages by (unit, order)."""
    targets = targets or {}
    from .discrete import _MIN_BITS, _VERIFIED_AIM, _VERIFIED_BITS

    n = len(coords)
    need = set(range(n)) if need is None else set(need)
    p = PRIMES[0]
    units = dict(built or {})
    total = 0
    probe = {spy.Symbol(c): spy.Integer(rng.randint(2, p - 1)) for c in coords}
    for c in out["claims"]:
        key = (c["unit"], c["order"])
        if key not in units:
            units[key] = _Unit(series_parts[c["unit"]], c["order"], positive)
        unit = units[key]
        raw = unit.raw(probe, p)
        if raw is None:
            c["bounded"] = False
            continue
        c["E"] = _with_products(unit, raw, c["E"])
        E = [j for j in c["E"] if not isinstance(j, tuple)]
        b, info = claim_bound(
            unit,
            raw,
            E,
            c["pins"],
            c["cut"],
            [targets[k] for k in c.get("targets", [])],
            [targets[k] for k in c.get("tpins", [])],
        )
        c["bound_numerator"], c["structure"] = b, info
        if b is None:
            # a row without a degree bound: not counted, not tested, the coordinates stay open
            c["bounded"] = False
            continue
        total += b
    if not total:
        if need <= set(exact) and not targets:
            out["accepted"], out["bound"], out["premise"] = sorted(exact), 0.0, False
        else:
            out["why"] = "no claim has a degree bound"
        return
    bits = max(_MIN_BITS, math.ceil(math.log2(total) - math.log2(_VERIFIED_AIM)))
    if bits > _VERIFIED_BITS:
        out["why"] = f"the point would need coordinates of {bits} bits for a bound below {_VERIFIED_AIM:g}"
        return
    out["bits"] = bits
    pt = {spy.Symbol(x): spy.Integer(rng.randint(1, 2**bits)) for x in coords}
    val = {i: Fraction(int(pt[spy.Symbol(x)])) for i, x in enumerate(coords)}
    accepted = set(exact)
    taccepted = set()
    premise = False
    for c in out["claims"]:
        if c.get("bounded") is False or not set(c["pins"]) <= accepted or not set(c.get("tpins", [])) <= taccepted:
            continue
        unit = units[(c["unit"], c["order"])]
        t = time.monotonic()
        with _long_integers():
            got = _test_q(unit, pt, val, c, targets)
        if got:
            accepted |= set(c["pinned"])
            taccepted |= set(c.get("targets", []))
            c["accepted"] = True
            premise = premise or bool(getattr(series_parts[c["unit"]], "free_starts", None))
        if log:
            log(f"over Q: unit {c['unit']} order {c['order']} {got} ({time.monotonic() - t:.1f}s)")
    out["accepted"] = sorted(accepted)
    out["accepted_targets"] = sorted(taccepted)
    out["premise"] = premise
    if need <= accepted and set(targets) <= taccepted:
        out["bound"] = 2.0 ** (math.log2(total) - bits)
    else:
        out["why"] = f"the test over Q accepts {len(need & accepted)} of {len(need)} coordinates"
        if targets:
            out["why"] += f" and {len(taccepted)} of {len(targets)} functions fixed by the exact maps"


@contextlib.contextmanager
def _long_integers():
    """Context without the limit on the digits of int and str conversions, which the systems over Q exceed."""
    get = getattr(sys, "get_int_max_str_digits", None)
    if get is None:
        yield
        return
    old = get()
    sys.set_int_max_str_digits(0)
    try:
        yield
    finally:
        sys.set_int_max_str_digits(old)


def _test_q(unit, pt, val, c, targets=None):
    """Whether the system of the original equations of the claim at the integer point has finitely many points over
    Q, at least one, and the claimed coordinates and functions have the values of the point on all of them."""
    targets = targets or {}
    from .discrete import _stage_points

    n = unit.n
    raw = unit.raw(pt, 0)
    if raw is None:
        return False
    eqs = []
    for j in c["E"]:
        if not isinstance(j, tuple):
            eqs.append(raw[j][0])
        elif j[0] == "x":
            eqs.append({((j[1], 1),): 1, (): -val[j[1]]})
        elif j[0] == "c":
            eqs.append({((j[1], 1),): 1, (): -Fraction(c["cut"][j[1]])})
        elif j[0] == "g":
            w = _target_value(targets[j[1]], val, 0)
            if w is None:
                return False
            eqs.append(_target_pin(targets[j[1]], w, 0))
    tw = {k: _target_value(targets[k], val, 0) for k in c.get("targets", [])}
    if None in tw.values():
        return False
    want = set(c["pinned"]) | set().union(*[_target_vars(targets[k]) for k in tw])
    sat = [dict(f) for f in unit.fib.sat]
    for tri in (True, False):
        S = _System(eqs, sat, 0, n)
        S.fix(keep=want)
        S.linear(keep=want)
        if tri:
            S.triangular(keep=want)
        if S.empty:
            return False
        used = sorted({v for P, _ in S.eqs for v in _vars(P)})
        keep = [v for v in used if v not in S.solved]
        sols, ok = [dict()], True
        for idx in _components(keep, [P for P, _ in S.eqs], S.sat):
            A = set(idx)
            if len(A) > _MAX_PART:
                ok = False
                break
            inA = [P for P, _ in S.eqs if _vars(P) & A]
            with work.shared_work():
                pts = _stage_points(unit.fib, A, inA, [f for f in S.sat if _vars(f) <= A], 0)
            if not pts or len(sols) * len(pts) > _MAX_POINTS:
                ok = False
                break
            sols = [{**a, **{k: Fraction(v) for k, v in b.items()}} for a in sols for b in pts]
        if not ok:
            continue
        for i in c["pinned"]:
            vs = {S.value(i, s) for s in sols} if i not in sols[0] else {s[i] for s in sols}
            if vs != {val[i]}:
                return False
        for k, w in tw.items():
            g = targets[k]
            vs = set()
            for s_ in sols:
                at = {v: (s_[v] if v in s_ else S.value(v, s_)) for v in _target_vars(g)}
                vs.add(None if None in at.values() else _target_value(g, at, 0))
            if vs != {w}:
                return False
        return True
    return False
