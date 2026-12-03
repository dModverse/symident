"""The stage tower (docs/method/global.rst, "The stage tower"): every segment of a condition alone at rising
orders, the free directions cut at random values, and a coordinate with one value on the points of the cut system
pinned for every later stage. A run modulo a prime makes the list of claims, each with the set E of the original
equations that the system of the claim was formed from; a test over Q at an integer point drawn after the list
accepts a claim where the system of E has finitely many points, at least one, and the claimed coordinate has the
value of the point on all of them (the pin by descent and the verified pin)."""

import contextlib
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


def applies(series):
    """None where every condition is one segment without switch, free start, free power of a state at 0 and unknown
    input, with every start a number, a coordinate or a rational function of the coordinates; else the reason."""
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


def _constant_states(f, known):
    """The states of `known` ({symbol: value}) that stay at their value along the segment of the right-hand
    sides `f` ({symbol: expression}): the largest set C whose right-hand sides vanish with the states of C at their
    values, whatever the other states do."""
    C = {x for x in known if x in f}
    while True:
        at = {x: known[x] for x in C}
        drop = {x for x in C if spy.cancel(f[x].xreplace(at)) != 0}
        if not drop:
            return C
        C -= drop


def _jump_pins(part, coords, positive, p, rng, order=4):
    """The event time of the first event of a condition as a coordinate pinned without a random step: a
    coordinate read nowhere else in the condition, where an output coefficient at the start differs between the
    right-hand sides and the states before and after the event (the lemma of the time of an event); else None."""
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
    coordinates and a new coordinate for each start after an event that is not known, and the event times pinned
    by their jump. A start after an event is known where the state stays constant on the segment before from a
    known value, or an event sets it from known values. A unit after an event at a time neither a number nor
    pinned is left out. Each Series has `free_starts`, the new coordinates it reads."""
    from .conditions import compose_event, time_value
    from .discrete import Series

    rng = session.current().rng("discrete jumps", tuple(coords))
    p = PRIMES[0]
    ext = list(coords)
    exact = []
    plan = []
    for c, part in enumerate(parts):
        segs = part["segments"]
        plan.append(({**part, "segments": segs[:1]}, []))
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
            plan.append(({**part, "segments": [unit]}, new))
    units = []
    for unit, new in plan:
        u = Series([unit], ext, positive if positive is True else list(positive) + new)
        u.free_starts = new
        units.append(u)
    return units, ext, exact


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


def _sub(P, v, expr, p):
    """P with the variable v replaced by the polynomial expr."""
    if v not in _vars(P):
        return P
    out = {}
    for mm, c in P.items():
        e = dict(mm).get(v)
        if not e:
            out[mm] = _norm(out.get(mm, 0) + c, p)
            continue
        t = {tuple(x for x in mm if x[0] != v): c}
        for _ in range(e):
            t = _mul(t, expr, p)
        for m2, c2 in t.items():
            out[m2] = _norm(out.get(m2, 0) + c2, p)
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


class _System:
    """Equations with the set of original equations each was formed from, the saturation, and the variables solved:
    {variable: (polynomial in the variables left, provenance)}. Every step is an equivalence away from the
    saturation."""

    def __init__(self, eqs, sat, p, n):
        self.eqs = [(P, frozenset([j])) for j, P in enumerate(eqs) if P]
        self.sat, self.p, self.n = [dict(f) for f in sat], p, n
        self.solved = {}
        self.empty = False

    def _apply(self, v, expr, prov, skip=None):
        p = self.p
        self.solved = {
            w: ((_sub(e, v, expr, p), pr | prov) if v in _vars(e) else (e, pr)) for w, (e, pr) in self.solved.items()
        }
        self.solved[v] = (expr, prov)
        out = []
        for k, (P, pr) in enumerate(self.eqs):
            if k == skip:
                continue
            if v in _vars(P):
                P, pr = _sub(P, v, expr, p), pr | prov
            if P:
                if list(P) == [()]:
                    self.empty = True
                out.append((P, pr))
        self.eqs = out
        self.sat = [_sub(f, v, expr, p) for f in self.sat]
        if any(not f for f in self.sat):
            self.empty = True

    def fix(self, keep=frozenset()):
        """The variables that an equation a*v + b fixes, in turn; jets alone and linear in one equation, in no factor
        of the saturation and not kept, leave with it."""
        while not self.empty:
            hit = None
            for j, (P, pr) in enumerate(self.eqs):
                vs = {mm[0][0] for mm in P if mm}
                if len(vs) == 1 and all(not mm or (len(mm) == 1 and mm[0][1] == 1) for mm in P):
                    v = vs.pop()
                    hit = (j, v, {(): _div(-P.get((), 0), P[((v, 1),)], self.p)}, pr)
                    break
            if hit is None:
                break
            j, v, expr, pr = hit
            self._apply(v, expr, pr, skip=j)
        insat = set().union(*[_vars(f) for f in self.sat]) if self.sat else set()
        while not self.empty:
            count = {}
            for P, _ in self.eqs:
                for v in _vars(P):
                    count[v] = count.get(v, 0) + 1
            hit = next(
                (
                    j
                    for j, (P, _) in enumerate(self.eqs)
                    for mm in P
                    if len(mm) == 1
                    and mm[0][1] == 1
                    and mm[0][0] >= self.n
                    and mm[0][0] not in insat
                    and mm[0][0] not in keep
                    and count[mm[0][0]] == 1
                ),
                None,
            )
            if hit is None:
                break
            self.eqs.pop(hit)

    def monomials(self, keep=frozenset()):
        """v = c*m for an equation a*v + b*m with m free of v; a coordinate only for a monomial in coordinates."""
        while not self.empty:
            hit = None
            for P, pr in self.eqs:
                if len(P) != 2:
                    continue
                for (mv, a), (mo, b) in (tuple(P.items()), tuple(P.items())[::-1]):
                    if len(mv) == 1 and mv[0][1] == 1:
                        v = mv[0][0]
                        if v in keep or any(w == v for w, _ in mo):
                            continue
                        if v >= self.n or all(w < self.n for w, _ in mo):
                            hit = (v, {mo: _div(-b, a, self.p)}, pr)
                            break
                if hit:
                    break
            if hit is None:
                break
            self._apply(*hit)

    def linear(self, keep=frozenset()):
        """The equations of degree one, each solved for the unknown of largest (is a jet, index)."""
        while not self.empty:
            hit = None
            for j, (P, pr) in enumerate(self.eqs):
                if _deg(P) == 1:
                    cands = [v for v in _vars(P) if v not in keep]
                    if cands:
                        v = max(cands, key=lambda w: (w >= self.n, w))
                        a = P[((v, 1),)]
                        hit = (j, v, {mm: _div(-c, a, self.p) for mm, c in P.items() if mm != ((v, 1),)}, pr)
                        break
            if hit is None:
                break
            j, v, expr, pr = hit
            self._apply(v, expr, pr, skip=j)

    def triangular(self, keep=frozenset()):
        """The jets that an equation holds in one term only, a number times the jet, replaced by the rest of the
        equation, the shortest equation first, within the caps on the terms."""
        skipped = set()
        while not self.empty:
            best = None
            for j, (P, _) in enumerate(self.eqs):
                for v in _vars(P):
                    if v < self.n or v in keep or (j, v) in skipped:
                        continue
                    if [mm for mm in P if any(w == v for w, _ in mm)] == [((v, 1),)]:
                        if best is None or len(P) < best[0]:
                            best = (len(P), j, v)
            if best is None:
                break
            _, j, v = best
            P, pr = self.eqs[j]
            a = P[((v, 1),)]
            expr = {mm: _div(-c, a, self.p) for mm, c in P.items() if mm != ((v, 1),)}
            total, ok = 0, True
            for k, (Q, _) in enumerate(self.eqs):
                if k == j or v not in _vars(Q):
                    total += len(Q)
                    continue
                R = _sub(Q, v, expr, self.p)
                if len(R) > _TRI_EACH and len(R) > len(Q):
                    ok = False
                    break
                total += len(R)
            if not ok or total > _TRI_TOTAL:
                skipped.add((j, v))
                continue
            self._apply(v, expr, pr, skip=j)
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
    """The unknowns reached from `seeds` through the matched equations; None where one is unmatched."""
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
    """Per component of the unknowns `keep` that holds one of `need`: the closed parts to try, smallest first."""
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


def _local_blocks(beq, loc, tv, need, n, p):
    """[(equations, unknowns)]: per coordinate of `need` in `loc`, the equations within a set A grown from it by the
    equation with the fewest unknowns outside A, at the first A where the Jacobian at the true values `tv` is zero in
    that coordinate on the kernel and the kernel is free in coordinates only; smallest first, each smaller than `loc`.
    The stage runs on such a block as on a component."""
    vs = [_vars(P) for P, _ in beq]
    out = {}
    for i in sorted(v for v in loc if v < n and v in need):
        A = {i}
        while len(A) < len(loc):
            inA = [j for j, V in enumerate(vs) if V <= A]
            if inA and all(v in tv for v in A):
                cols = sorted(A, key=lambda v: (v < n, v))
                rows = _jacobian_rows([beq[j][0] for j in inA], cols, tv, p)
                free, clean = _kernel_structure(rows, len(cols), p)
                if cols.index(i) in clean and all(cols[j] < n for j in free):
                    out.setdefault(frozenset(A), [beq[j] for j in inA])
                    break
            touch = [V - A for V in vs if V & A and not V <= A]
            if not touch:
                break
            A |= min(touch, key=len)
    return [(out[A], set(A)) for A in sorted(out, key=len)]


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
    piv = {}
    for r in rows:
        r = dict(r)
        while r:
            j = min(r)
            if j not in piv:
                inv = pow(r[j], -1, p)
                piv[j] = {k: x * inv % p for k, x in r.items()}
                break
            f = r[j]
            for k, x in piv[j].items():
                y = (r.get(k, 0) - f * x) % p
                if y:
                    r[k] = y
                else:
                    r.pop(k, None)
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
        self._fd = _fiber_degrees if not self.too_large else None

    def raw(self, point, p):
        """[(polynomial, tag)] of the equations at `point`, modulo p or over Q; None at a pole."""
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

    def degrees(self):
        """({(r, k): (numerator, denominator degree)} of every row, degree of the saturation with the starts,
        [degrees of the pins]): bounds from the recursion of the series, a number (0, 0)."""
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
    """The jet of highest order in an equation of the model: the jet whose equation it is."""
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


def claim_bound(unit, raw, E, pins, cut):
    """The numerator of eps of the verified pin for the system of the original equations E, with the jets that E reads
    without their equation counted as open unknowns: max(D_1, (m + deg s' + 2 delta_x) delta)."""
    n = unit.n
    jkey = _jet_orders(unit.fib, n)
    tags = [t for _, t in raw]
    read = {v for j in E for v in _vars(raw[j][0]) if v >= n}
    have = {_defined_jet(raw[j][0], n, jkey) for j in E if tags[j][0] == "static"}
    free = read - have
    fixed = set(pins) | set(cut)
    opn = {v for j in E for v in _vars(raw[j][0]) if v < n} - fixed
    m = len(opn) + len(free)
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
    e = sorted(e + [pindeg[i] for i in npin if i < len(pindeg)], reverse=True)
    ex = sorted(ex + [pindeg[i] for i in npin if i < len(pindeg)], reverse=True)
    q = min(m, len(e))
    delta, dx = math.prod(e[:q]), math.prod(ex[:q])
    d1 = math.prod(sorted(e + [1 + ds], reverse=True)[: min(m + 2, len(e) + 1)])
    info["rows"] = len(e)
    return max(d1, (m + ds + 2 * dx) * delta), info


def _stage(unit, point, truth, tv, pins, p, rng, need_all):
    """The claims of one unit at one order modulo p with the coordinates `pins` known: [claim], each {"pinned",
    "pins", "cut", "E", "points"}."""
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
                    "pins": sorted(pins),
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
        blocks += _local_blocks(beq, loc, tv, need_all, n, p) + [(beq, loc)]
    for beq, loc in blocks:
        T = _System([], [f for f in S.sat if _vars(f) & loc], p, n)
        T.eqs, T.solved = list(beq), {}
        T.linear()
        if T.empty:
            continue
        cols = sorted({v for P, _ in T.eqs for v in _vars(P)}, key=lambda v: (v < n, v))
        if any(v not in tv for v in cols):
            continue
        free, clean = _kernel_structure(_jacobian_rows([P for P, _ in T.eqs], cols, tv, p), len(cols), p)
        det = {cols[j] for j in clean}
        q = sorted(
            {i for i in det if i < n and i in need_all}
            | {v for v, (e, _) in T.solved.items() if v < n and v in need_all and _vars(e) <= det}
        )
        if not q:
            continue
        cut = {cols[j]: rng.randint(2, 2**32) for j in free}
        if any(v >= n for v in cut):
            # a jet in the cut: Theorem 1 cuts the kernel by coordinates
            continue
        U = _System([], T.sat, p, n)
        U.eqs = list(T.eqs) + [({((v, 1),): 1, (): (-x) % p}, frozenset([("c", v)])) for v, x in cut.items()]
        U.solved = dict(T.solved)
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
                got = _stage_points(unit.fib, A, [P for P, _ in inA], [f for f in U.sat if _vars(f) <= A], p)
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
        one = []
        for i in q:
            vs = {S.value(i, s) if i in S.solved else U.value(i, s) for s in sols}
            if len(vs) == 1 and None not in vs and next(iter(vs)) % p == truth[i]:
                one.append(i)
                E |= U.prov_of(i)
        if one:
            E = _tags(E, nraw, extra_tags)
            claims.append(
                {"pinned": one, "pins": sorted(pins), "cut": cut, "E": E, "points": len(sols), "largest": len(E)}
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
    """{variable: value} of the coordinates and jets at the point, modulo p; None where a jet is not fixed."""
    raw = unit.raw(point, p)
    if raw is None:
        return None
    eqs = [P for P, _ in raw] + [{((i, 1),): 1, (): (-truth[i]) % p} for i in range(unit.n)]
    S = _System(eqs, [{m: c % p for m, c in f.items()} for f in unit.fib.sat], p, unit.n)
    S.fix(keep=set(range(len(unit.fib.allnames))))
    return {v: e.get((), 0) % p for v, (e, _) in S.solved.items() if not _vars(e)}


def run(series_parts, coords, positive, limits, log=None, need=None, exact=()):
    """{"claims", "pinned", "bound", "bits", "accepted", "why", "premise", "seconds"}: the stages modulo p, the bound
    of the list, and the test over Q. `series_parts` are the Series of the units, one segment each; `need` the
    indices of the coordinates to pin (all by default), `exact` those pinned before without a random step. A unit
    with the attribute `free_starts` reads starts drawn as coordinates; "premise" says an accepted claim rests on
    one."""
    t0 = time.monotonic()
    out = {"claims": [], "pinned": [], "bound": None, "bits": None, "accepted": [], "why": None}
    n = len(coords)
    p = PRIMES[0]
    rng = session.current().rng("discrete tower", tuple(coords))
    point = {spy.Symbol(c): spy.Integer(rng.randint(2, p - 1)) for c in coords}
    truth = {i: int(point[spy.Symbol(c)]) % p for i, c in enumerate(coords)}
    cap = 2 * n
    goal = set(range(n)) if need is None else set(need)
    known = {i: truth[i] for i in exact}
    dead = set()
    # a unit past the terms at one order is past them at every higher order
    large = set()
    units = {}
    reads = {}
    N = 1
    meter = work.Meter("the stage tower", work.CAPS["tower_stages"], "stages")
    # the calls of msolve of all stages share one budget of work
    with work.shared_work(most=work.cap("tower_work"), what="tower_work of the stage tower") as budget:
        while (
            not goal <= set(known)
            and N <= cap
            and not meter.over
            and budget.spent < budget.cap
            and len(large) < len(series_parts)
        ):
            new = {}
            for u, s in enumerate(series_parts):
                if budget.spent >= budget.cap:
                    break
                key = (u, N, frozenset(i for i in reads.get((u, N), ()) if i in known))
                if u in large or key in dead or (u, N) in dead or ((u, N) in reads and reads[(u, N)] <= set(known)):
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
                key = (u, N, frozenset(i for i in reads[(u, N)] if i in known))
                need = sorted(reads[(u, N)] - set(known))
                if not need:
                    continue
                tv = _true_values(unit, point, truth, p)
                if tv is None:
                    dead.add(key)
                    continue
                meter.spend(1)
                got = _stage(unit, point, truth, tv, dict(known), p, rng, set(need))
                if not got:
                    dead.add(key)
                    continue
                for c in got:
                    # a coordinate that a unit before in this round claims already leaves the claim; the list is fixed
                    # before the point over Q, so the bound sums the claims kept
                    c["pinned"] = [i for i in c["pinned"] if i not in new]
                    if not c["pinned"]:
                        continue
                    c["unit"], c["order"] = u, N
                    if log:
                        log(f"unit {u} order {N}: pinned {[coords[i] for i in c['pinned']]}, {len(c['E'])} equations")
                    out["claims"].append(c)
                    new.update({i: truth[i] for i in c["pinned"]})
            if new:
                known.update(new)
            else:
                for k_ in [k_ for k_ in units if k_[1] <= N]:
                    del units[k_]
                N += 1
    out["pinned"] = sorted(known)
    out["seconds_modp"] = round(time.monotonic() - t0, 2)
    if meter.over:
        limits.append(f"the stage tower stopped: {meter.reason()}")
    if budget.spent >= budget.cap:
        limits.append(f"the stage tower stopped: the calls of msolve reached the cap {budget.what}")
    if large and len(large) == len(series_parts) and not goal <= set(known):
        limits.append("the stage tower stopped: the equations of every unit have more terms than a count takes")
    if not goal <= set(known):
        out["why"] = f"the stages modulo p pin {len(goal & set(known))} of {len(goal)} coordinates"
        out["seconds"] = round(time.monotonic() - t0, 2)
        return out
    _verify(out, series_parts, coords, positive, rng, log, goal, exact)
    out["seconds"] = round(time.monotonic() - t0, 2)
    return out


def _verify(out, series_parts, coords, positive, rng, log=None, need=None, exact=()):
    """The test over Q of the claims at one integer point drawn after the list, with the bits for the sum of the
    bounds of every claim below _VERIFIED_AIM."""
    from .discrete import _MIN_BITS, _VERIFIED_AIM, _VERIFIED_BITS

    n = len(coords)
    need = set(range(n)) if need is None else set(need)
    p = PRIMES[0]
    units = {}
    total = 0
    probe = {spy.Symbol(c): spy.Integer(rng.randint(2, p - 1)) for c in coords}
    for c in out["claims"]:
        key = (c["unit"], c["order"])
        if key not in units:
            units[key] = _Unit(series_parts[c["unit"]], c["order"], positive)
        unit = units[key]
        raw = unit.raw(probe, p)
        E = [j for j in c["E"] if not isinstance(j, tuple)]
        b, info = claim_bound(unit, raw, E, c["pins"], c["cut"])
        c["bound_numerator"], c["structure"] = b, info
        if b is None:
            # a row without a degree bound: not counted, not tested, the coordinates stay open
            c["bounded"] = False
            continue
        total += b
    if not total:
        if need <= set(exact):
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
    premise = False
    for c in out["claims"]:
        if c.get("bounded") is False or not set(c["pins"]) <= accepted:
            continue
        unit = units[(c["unit"], c["order"])]
        t = time.monotonic()
        with _long_integers():
            got = _test_q(unit, pt, val, c)
        if got:
            accepted |= set(c["pinned"])
            c["accepted"] = True
            premise = premise or bool(getattr(series_parts[c["unit"]], "free_starts", None))
        if log:
            log(f"over Q: unit {c['unit']} order {c['order']} {got} ({time.monotonic() - t:.1f}s)")
    out["accepted"] = sorted(accepted)
    out["premise"] = premise
    if need <= accepted:
        out["bound"] = 2.0 ** (math.log2(total) - bits)
    else:
        out["why"] = f"the test over Q accepts {len(need & accepted)} of {len(need)} coordinates"


@contextlib.contextmanager
def _long_integers():
    """Lifts the limit on the digits of int and str conversions, which the systems over Q exceed."""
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


def _test_q(unit, pt, val, c):
    """Whether the system of the original equations of the claim at the integer point has finitely many points over
    Q, at least one, and the claimed coordinates have the values of the point on all of them."""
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
    want = set(c["pinned"])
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
        for i in want:
            vs = {S.value(i, s) for s in sols} if i not in sols[0] else {s[i] for s in sols}
            if vs != {val[i]}:
                return False
        return True
    return False
