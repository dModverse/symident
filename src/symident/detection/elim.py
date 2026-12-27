"""Input-output relations by elimination (docs/method/global.rst, "The exact count"). The states are eliminated by
resultants over Z[theta] in the order of StructuralIdentifiability.jl (find_ioequations), each resultant is factored,
and a factor that is nonzero at a point of a trajectory modulo a prime is discarded. The product of the remaining
factors vanishes along every trajectory, so that the relation is exact."""

import math
import random
import types

import flint

from ..gfp import all_primes
from . import ioproj, work

# test points of the refutation of a factor
_POINTS = 3


class _Ring:
    """The polynomial ring over Z in the coordinates, the unknown states and their derivatives, the known states and the
    derivatives of the observables up to `order`, those of `naux` auxiliary observables last."""

    def __init__(self, rel, order, naux=0):
        self.rel = rel
        states = [j for j in range(rel.ns) if rel.X[j] is not None]
        self.unknown = [j for j in states if j not in rel.known]
        self.known = [j for j in states if j in rel.known]
        state_names = {str(rel.X[j]) for j in states}
        self.params = [n for n in rel.names if n not in state_names]
        self.order = order
        self.names = (
            list(self.params)
            + [f"si_x{j}" for j in self.unknown]
            + [f"si_d{j}" for j in self.unknown]
            + [f"si_u{j}" for j in self.known]
            + [f"si_y{r}_{k}" for r in range(len(rel.y) + naux) for k in range(order + 1)]
        )
        self.at = {n: i for i, n in enumerate(self.names)}
        self.ctx = flint.fmpz_mpoly_ctx.get(tuple(self.names), "lex")
        self.gens = self.ctx.gens()
        # the generators of the ring of the relations in this ring
        self.map = {i: self.at[n] for i, n in enumerate(rel.names) if n in self.at}
        for j in states:
            g = rel.names.index(str(rel.X[j]))
            self.map[g] = self.at[f"si_x{j}" if j in self.unknown else f"si_u{j}"]

    def x(self, j):
        return self.gens[self.at[f"si_x{j}"]]

    def d(self, j):
        return self.gens[self.at[f"si_d{j}"]]

    def y(self, r, k):
        return self.gens[self.at[f"si_y{r}_{k}"]]

    def poly(self, P):
        """A polynomial over Q of the ring of the relations, multiplied by the least common denominator, as a polynomial
        over Z."""
        terms = list(P.terms())
        den = math.lcm(*[int(c.denominator) for _, c in terms]) if terms else 1
        n = len(self.names)
        d = {}
        for m, c in terms:
            e = [0] * n
            for i, k in enumerate(m):
                if k:
                    e[self.map[i]] += k
            d[tuple(e)] = int(c.numerator) * (den // int(c.denominator))
        return self.ctx.from_dict(d)

    def parts(self, q):
        """(numerator, denominator) over Z of a function of the ring of the relations."""
        if hasattr(q, "numer"):
            N, D = self.poly(q.numer), self.poly(q.denom)
            # the rational factors of numerator and denominator cleared apart
            fn = math.lcm(*[int(c.denominator) for _, c in q.numer.terms()]) if q.numer.terms() else 1
            fd = math.lcm(*[int(c.denominator) for _, c in q.denom.terms()]) if q.denom.terms() else 1
            return N * fd, D * fn
        return self.poly(q), self.ctx.from_dict({(0,) * len(self.names): 1})


def _deg(P, v):
    return P.degrees()[v] if not P.is_zero() else -1


def _coeff(P, v, k):
    """The coefficient of variable v to the power k, a polynomial in the others: the k-th derivative in v at v = 0 over
    k!, computed by FLINT without conversion of the terms to Python objects."""
    D = P
    for _ in range(k):
        D = D.derivative(v)
    if _deg(D, v) > 0:
        D = D.subs({P.context().names()[v]: 0})
    return D // math.factorial(k) if k > 1 else D


# the most terms of a polynomial the elimination factors
_FACTOR_TERMS = 200
# the most terms of the polynomials whose common factors are removed; the products of longer ones pass the caps
_GCD_TERMS = 300000


def _times(a, b):
    """The product of two polynomials, the term products charged to the meter of work.budget() before."""
    work.charge(len(a) * len(b))
    return a * b


def _quotient(a, b):
    """a / b over Z where b divides a, else None. The values at one integer point exclude most polynomials b without the
    division, whose quotient and remainder can have far more terms than a."""
    if b.is_zero() or any(x < y for x, y in zip(a.degrees(), b.degrees())):
        return None
    if not b.is_constant():
        rng = random.Random(0)
        pt = [rng.randrange(2, 1 << 20) for _ in b.degrees()]
        den = int(b(*pt))
        if den and int(a(*pt)) % den:
            return None
    q, r = divmod(a, b)
    return q if r.is_zero() else None


class Eliminator:
    """The elimination for one model: the equations, the derivation and the test points of the refutation."""

    def __init__(self, rel, rng, terms=math.inf, saturate=False):
        self.rel, self.rng, self.terms = rel, rng, terms
        ns = sum(1 for j in range(rel.ns) if rel.X[j] is not None and j not in rel.known)
        self.p = all_primes()[0]
        # auxiliary observables [(r, j, N, D)]: the j-th Lie derivative N / D of observable r
        self.aux = saturation(rel, _Ring(rel, ns + 1), self.p, rng) if saturate else []
        top = max((j for _, j, _, _ in self.aux), default=0)
        self.R = R = _Ring(rel, ns + 1 + top, len(self.aux))
        self.points = self._points()
        # x_j' den_j = num_j for the unknown states; the derivatives of the known states as polynomials
        self.x_eqs = {}
        for j in R.unknown:
            N, D = R.parts(rel.f[j])
            self.x_eqs[j] = D * R.d(j) - N
        self.known_d = {}
        for j in R.known:
            N, D = R.parts(rel.f[j])
            if not D.is_constant():
                raise ValueError("a known state with a rational right-hand side")
            self.known_d[j] = (N, D)
        self.y_eqs = {}
        for r, q in enumerate(rel.y):
            M, E = R.parts(q)
            self.y_eqs[r] = E * R.y(r, 0) - M
        for i, (_, _, N, D) in enumerate(self.aux):
            r = len(rel.y) + i
            self.y_eqs[r] = _lift(D, R.ctx) * R.y(r, 0) - _lift(N, R.ctx)
        self.steps = []
        # per state eliminated, (A, B) with A x + B = 0 along every trajectory, or None
        self.states = {}
        # the states replaced by x + B / A in change()
        self.changed = set()

    def _points(self):
        """Values of every variable at the start of trajectories at random coordinates modulo p."""
        R, rel, p = self.R, self.rel, self.p
        out = []
        tries = 0
        while len(out) < _POINTS:
            tries += 1
            if tries > 20:
                raise ValueError("no trajectory without a pole at random coordinates")
            vals = {s: self.rng.randrange(1, p) for s in rel.syms}
            got = ioproj.trajectory(rel, vals, p, R.order + 2 + max((j for _, j, _, _ in self.aux), default=0))
            if got is None:
                continue
            obs, states = got
            pt = [0] * len(R.names)
            byname = {str(s): v for s, v in vals.items()}
            for n in R.params:
                pt[R.at[n]] = byname.get(n, self.rng.randrange(1, p)) % p
            for j in R.unknown:
                pt[R.at[f"si_x{j}"]] = int(states[j][0]) % p
                pt[R.at[f"si_d{j}"]] = int(states[j][1]) % p
            for j in R.known:
                pt[R.at[f"si_u{j}"]] = int(states[j][0]) % p
            for r in range(len(rel.y)):
                for k in range(R.order + 1):
                    pt[R.at[f"si_y{r}_{k}"]] = int(obs[r][k]) * math.factorial(k) % p
            for i, (r, j, _, _) in enumerate(self.aux):
                for k in range(R.order + 1):
                    pt[R.at[f"si_y{len(rel.y) + i}_{k}"]] = int(obs[r][j + k]) * math.factorial(j + k) % p
            out.append(pt)
        return out

    def value(self, P, pt):
        return int(P(*pt)) % self.p

    def derive(self, P):
        """The derivative along the flow: x_j -> d_j, u -> the right-hand side of u, y_r,k -> y_r,k+1."""
        R = self.R
        out = P.context().from_dict({})
        for j in R.unknown:
            v = R.at[f"si_x{j}"]
            if _deg(P, v) > 0:
                out += _times(P.derivative(R.names[v]), R.d(j))
        for j, (N, D) in self.known_d.items():
            v = R.at[f"si_u{j}"]
            if _deg(P, v) > 0:
                if j in getattr(self.rel, "cut", ()):
                    raise ValueError("the derivative of the last jet of a known input that the relations keep")
                c = int(D.coeffs()[0])
                if c != 1:
                    raise ValueError("a known state whose derivative has a rational coefficient")
                out += _times(P.derivative(R.names[v]), N)
        for r in range(len(self.rel.y) + len(self.aux)):
            for k in range(R.order + 1):
                v = R.at[f"si_y{r}_{k}"]
                if _deg(P, v) > 0:
                    if k == R.order:
                        raise ValueError("the derivatives of an observable past the order of the ring")
                    out += _times(P.derivative(R.names[v]), R.y(r, k + 1))
        if any(_deg(P, R.at[f"si_d{j}"]) > 0 for j in R.unknown):
            raise ValueError("a derivative of a state in a polynomial to differentiate")
        return out

    def eliminate(self, f, g, v):
        """A polynomial free of variable v obtained from f and g, which both vanish along every trajectory: their
        resultant in v after the reductions of the leading coefficients, factored, without the factors that are nonzero
        at a test point."""
        while not f.is_zero() and not g.is_zero():
            self._within(f, g)
            if _deg(f, v) > _deg(g, v):
                f, g = g, f
            df, dg = _deg(f, v), _deg(g, v)
            lf, lg = _coeff(f, v, df), _coeff(g, v, dg)
            q = _quotient(lg, lf)
            if q is not None:
                work.charge(len(q) * len(f))
                g = g - q * f * self.R.gens[v] ** (dg - df)
                continue
            if df == dg:
                q = _quotient(lf, lg)
                if q is not None:
                    work.charge(len(q) * len(g))
                    f = f - q * g
                    continue
            break
        if f.is_zero() or g.is_zero():
            return f + g
        if _deg(f, v) == 0:
            res = f
        elif _deg(g, v) == 0:
            res = g
        else:
            # polynomials in v^d: the resultant in v^d
            d = math.gcd(*[math.gcd(*(x[v] for x in P.deflation_index())) for P in (f, g)])
            if d > 1:
                f, g = (_deflate(P, v, d) for P in (f, g))
            res, extra = _resultant(f, g, v, self.terms)
            return self.keep(res, extra)
        return self.keep(res)

    def keep(self, P, extra=()):
        """The product of those irreducible factors of P and of the polynomials `extra` that vanish at every test point.
        The product of P and `extra` vanishes along every trajectory, hence so does one of the factors, and a factor
        that is nonzero at a point of a trajectory is excluded."""
        if P.is_zero():
            return P
        self._within(P, *extra)
        facs = []
        for Q in [P] + list(extra):
            # past _FACTOR_TERMS the polynomial is kept whole: it vanishes along every trajectory as well
            for F in [F for F, _ in Q.factor()[1]] if len(Q) <= _FACTOR_TERMS else [Q]:
                if not F.is_constant() and all(F != G and F != -G for G in facs):
                    facs.append(F)
        kept = [F for F in facs if all(self.value(F, pt) == 0 for pt in self.points)]
        self.steps.append((len(P), [len(F) for F in facs], len(kept)))
        if not kept:
            raise ValueError("every factor of a resultant is nonzero at a point of a trajectory")
        out = kept[0]
        for F in kept[1:]:
            out = _times(out, F)
        return out

    def _within(self, *polys):
        """Raise a ValueError if a polynomial has more terms than the cap."""
        n = max(len(P) for P in polys)
        if n > self.terms:
            raise ValueError(f"a polynomial of {n:,} terms, past the cap elimination_terms of {int(self.terms):,}")

    def run(self):
        """({observable: relation}, {observable: order}): relations in the derivatives of the observables, the known
        states and the coordinates."""
        R = self.R
        y_orders = {r: 0 for r in self.y_eqs}
        while True:
            degs = []
            for r, eq in self.y_eqs.items():
                ds = [_deg(eq, R.at[f"si_x{j}"]) for j in self.x_eqs if _deg(eq, R.at[f"si_x{j}"]) > 0]
                if ds:
                    degs.append((min(ds) * len(eq), min(ds), -ds.count(min(ds)) + len(eq) / 30, len(eq), r))
            if not degs:
                break
            r = sorted(degs)[0][-1]
            y_orders[r] += 1
            nxt = self.derive(self.y_eqs[r])
            for j, eq in self.x_eqs.items():
                nxt = self.eliminate(eq, nxt, R.at[f"si_d{j}"])
            for r2, eq in self.y_eqs.items():
                if r2 != r:
                    nxt = self.eliminate(nxt, eq, R.at[f"si_y{r2}_{y_orders[r2]}"])
            cand = sorted(
                (_deg(self.y_eqs[r], R.at[f"si_x{j}"]), _deg(nxt, R.at[f"si_x{j}"]), j)
                for j in self.x_eqs
                if _deg(self.y_eqs[r], R.at[f"si_x{j}"]) > 0
            )
            v = cand[0][2]
            vi = R.at[f"si_x{v}"]
            if len(self.y_eqs) < 3 and _deg(self.y_eqs[r], vi) == 1:
                nxt = self.change(r, v, nxt)
            del self.x_eqs[v]
            for j in list(self.x_eqs):
                self.x_eqs[j] = self.eliminate(self.x_eqs[j], self.y_eqs[r], vi)
            for r2 in self.y_eqs:
                if r2 != r:
                    self.y_eqs[r2] = self.eliminate(self.y_eqs[r2], self.y_eqs[r], vi)
            # a state changed by change() has no relation of the start
            self.states[v] = None if v in self.changed else self.linear(self.y_eqs[r], nxt, vi)
            self.y_eqs[r] = self.eliminate(self.y_eqs[r], nxt, vi)
        return self.y_eqs, y_orders

    def change(self, r, v, nxt):
        """The change of variables of StructuralIdentifiability.jl before the elimination of the state v from the
        equation of observable r, linear in v: if the coefficient of v is A x + B in another state x, with A free of the
        states and B nonzero, x + B / A is the new variable x, and x' + (B / A)' the new x', in every equation and test
        point. Return the prolonged equation `nxt` in the new variables."""
        R = self.R
        AyB = _coeff(self.y_eqs[r], R.at[f"si_x{v}"], 1)
        states = {R.at[f"si_x{j}"] for j in self.x_eqs} | {R.at[f"si_d{j}"] for j in self.x_eqs}
        for x in self.x_eqs:
            xi = R.at[f"si_x{x}"]
            if x == v or _deg(AyB, xi) != 1:
                continue
            A, B = _coeff(AyB, xi, 1), _coeff(AyB, xi, 0)
            if len(AyB) > _GCD_TERMS:
                continue
            h = A.gcd(B)
            A, B = A // h, B // h
            if B.is_zero() or any(_deg(A, s_) > 0 for s_ in states):
                continue
            try:
                dA, dB = self.derive(A), self.derive(B)
            except ValueError:
                continue
            nd, dd = _times(A, dB) - _times(dA, B), _times(A, A)
            if len(nd) + len(dd) > _GCD_TERMS:
                continue
            h = nd.gcd(dd)
            nd, dd = nd // h, dd // h
            pts = []
            for pt in self.points:
                a, d = self.value(A, pt), self.value(dd, pt)
                if not a or not d:
                    break
                q = list(pt)
                q[xi] = (pt[xi] + self.value(B, pt) * pow(a, -1, self.p)) % self.p
                di = R.at[f"si_d{x}"]
                q[di] = (pt[di] + self.value(nd, pt) * pow(d, -1, self.p)) % self.p
                pts.append(q)
            if len(pts) != len(self.points):
                continue
            self.points = pts
            di = R.at[f"si_d{x}"]
            # x' -> x' - (B / A)', then x -> x - B / A, each over the denominator
            self.x_eqs[x] = _subst(self.x_eqs[x], di, dd * R.gens[di] - nd, dd)
            sub = (A * R.gens[xi] - B, A)
            self.x_eqs = {j: _subst(eq, xi, *sub) for j, eq in self.x_eqs.items()}
            self.y_eqs = {j: _subst(eq, xi, *sub) for j, eq in self.y_eqs.items()}
            nxt = _subst(nxt, xi, *sub)
            for xx in list(self.x_eqs):
                if xx != x:
                    self.x_eqs[x] = self.eliminate(self.x_eqs[x], self.x_eqs[xx], R.at[f"si_d{xx}"])
            self.changed.add(x)
            break
        return nxt

    def restore(self, R):
        """The map of a polynomial of this ring into the ring R without the auxiliary observables: the k-th derivative
        of the auxiliary observable of (r, j) becomes the (j + k)-th of observable r."""
        S, ny = self.R, len(self.rel.y)
        to = {}
        for i, (r, j, _, _) in enumerate(self.aux):
            for k in range(S.order + 1):
                to[S.at[f"si_y{ny + i}_{k}"]] = R.at[f"si_y{r}_{j + k}"] if j + k <= R.order else None
        n = len(R.names)

        def back(P):
            out = {}
            for m, c in P.to_dict().items():
                e = list(m[:n])
                for v, w in to.items():
                    if m[v]:
                        if w is None:
                            raise ValueError("an auxiliary observable past the order of the ring")
                        e[w] += m[v]
                out[tuple(e)] = out.get(tuple(e), 0) + c
            return R.ctx.from_dict(out)

        return back

    def linear(self, f, g, v):
        """(A, B) with A v + B in the ideal of f and g and A nonzero at a test point: one of the two polynomials if it
        has degree one in v, else their first subresultant in v; None if A vanishes at the test points."""
        self._within(f, g)
        pair = None
        for P in (f, g):
            if _deg(P, v) == 1:
                c = _coeffs(P, v)
                pair = (c[1], c[0])
                break
        if pair is None and min(_deg(f, v), _deg(g, v)) >= 2:
            pair = _subresultant1(f, g, v, self.terms)
        if pair is None or pair[0].is_zero() or all(self.value(pair[0], pt) == 0 for pt in self.points):
            return None
        return pair


# the most degree in the states and the most total degree of an auxiliary observable, as in
# StructuralIdentifiability.jl (saturate_outputs)
_AUX_DEGREE = (3, 10)
# the most term products of one Lie derivative that saturation() forms, and of the denominators of a model
_AUX_PRODUCTS = 10**9


def _lift(P, ctx):
    """P, a polynomial in the coordinates and the states, as an element of the ring `ctx` whose first variables are
    those of P."""
    n = len(ctx.names())
    return ctx.from_dict({tuple(m) + (0,) * (n - len(m)): c for m, c in P.to_dict().items()})


def saturation_orders(rel, R):
    """{observable: order}: two plus the largest number of steps along the dependency graph of the states at which a
    step reaches further states whose right-hand side depends on a known state, zero if there is none (propose_orders of
    StructuralIdentifiability.jl)."""
    reads, with_u = {}, set()
    for j in R.unknown:
        N, D = R.parts(rel.f[j])
        used = {v for P in (N, D) for m in P.monoms() for v, k in enumerate(m) if k}
        reads[j] = {i for i in R.unknown if R.at[f"si_x{i}"] in used}
        if any(R.at[f"si_u{i}"] in used for i in R.known):
            with_u.add(j)
    out = {}
    for r, q in enumerate(rel.y):
        M, E = R.parts(q)
        used = {v for P in (M, E) for m in P.monoms() for v, k in enumerate(m) if k}
        cur = {i for i in R.unknown if R.at[f"si_x{i}"] in used}
        reached = len(cur & with_u)
        out[r] = 2 if reached else 0
        step = 1
        while True:
            new = cur.union(*(reads[i] for i in cur))
            if new == cur:
                break
            cur = new
            if len(cur & with_u) > reached:
                out[r] = step + 2
            reached = len(cur & with_u)
            step += 1
    return out


def saturation(rel, R, p, rng, split=()):
    """[(r, j, N, D)]: Lie derivatives N / D of the observables, in R, algebraically independent of the observables and
    of each other over the coordinates and the known states, in increasing degree and number of terms (saturate_outputs
    of StructuralIdentifiability.jl); empty without known states. Each is the j-th derivative of observable r along
    every trajectory or, with the known states `split`, a coefficient of such a derivative in these states. An
    observable ends before a derivative of more than _AUX_PRODUCTS term products; the attribute `cut_aux` of `rel` then
    names this limit."""
    if not R.known:
        return []
    xs = [R.at[f"si_x{j}"] for j in R.unknown]
    one = R.ctx.from_dict({(0,) * len(R.names): 1})
    Q, rhs = one, {}

    def limited(n):
        """Charge n term products to be formed and return whether they are within the cap of one derivative."""
        if n > _AUX_PRODUCTS:
            rel.cut_aux = f"a Lie derivative of more than {_AUX_PRODUCTS:,} term products"
            return False
        work.charge(n)
        return True

    for j in R.unknown + R.known:
        N, D = R.parts(rel.f[j])
        if j in R.known and not D.is_constant():
            return []
        rhs[R.at[f"si_{'u' if j in R.known else 'x'}{j}"]] = (N, D)
        if not limited(len(Q) * len(D)):
            return []
        Q = Q * D // Q.gcd(D)
    cut = {R.at[f"si_u{j}"] for j in getattr(rel, "cut", ())}
    if not limited(sum(len(N) * len(Q) for N, _ in rhs.values())):
        return []
    F = {v: N * (Q // D) for v, (N, D) in rhs.items()}

    def flow(P):
        """The derivative of P times Q along the flow; None past the cap."""
        dP = {v: P.derivative(R.names[v]) for v in F if _deg(P, v) > 0}
        if not limited(sum(len(d) * len(F[v]) for v, d in dP.items())):
            return None
        return sum((d * F[v] for v, d in dP.items()), R.ctx.from_dict({}))

    def x_degree(P):
        return max((sum(m[v] for v in xs) for m in P.monoms()), default=0)

    pt = [rng.randrange(1, p) for _ in R.names]

    def grad(N, D):
        n, d = int(N(*pt)) % p, int(D(*pt)) % p
        if not d:
            return None
        inv = pow(d, -2, p)
        return [(int(N.derivative(R.names[v])(*pt)) * d - n * int(D.derivative(R.names[v])(*pt))) * inv % p for v in xs]

    basis = []

    def raises(g):
        g = list(g)
        for piv, row in basis:
            if g[piv]:
                c = g[piv]
                g = [(a - c * b) % p for a, b in zip(g, row)]
        piv = next((i for i, a in enumerate(g) if a), None)
        if piv is None:
            return False
        inv = pow(g[piv], -1, p)
        basis.append((piv, [a * inv % p for a in g]))
        return True

    us = [R.at[f"si_u{j}"] for j in split]

    def pieces(N, D):
        """N / D, or with `split` the coefficients of N in the known states over D, provided that D is free of them."""
        if not us or any(_deg(D, v) > 0 for v in us):
            return [(N, D)]
        out = {}
        for m, c in N.to_dict().items():
            key = tuple(m[v] for v in us)
            e = list(m)
            for v in us:
                e[v] = 0
            out.setdefault(key, {})[tuple(e)] = c
        return [(R.ctx.from_dict(d), D) for d in out.values()]

    cands = []
    orders = saturation_orders(rel, R)
    for r, q in enumerate(rel.y):
        N, D = R.parts(q)
        g = grad(N, D)
        if g is not None:
            raises(g)
        cur = [(N, D)]
        for j in range(1, orders[r] + 1):
            nxt = []
            for N0, D0 in cur:
                if any(_deg(P, v) > 0 for P in (N0, D0) for v in cut):
                    continue
                dN, dD = flow(N0), flow(D0)
                size = None if dN is None or dD is None else len(dN) * len(D0) + len(N0) * len(dD)
                if size is None or not limited(size + (len(Q) + work.power_terms(len(D0), 2)) * len(D0)):
                    nxt = []
                    break
                N1, D1 = dN * D0 - N0 * dD, Q * D0 * D0
                h = N1.gcd(D1)
                for N, D in pieces(N1 // h, D1 // h):
                    h = N.gcd(D)
                    N, D = N // h, D // h
                    if N.is_constant() and D.is_constant():
                        continue
                    nxt.append((N, D))
                    deg = max(N.total_degree(), D.total_degree())
                    if max(x_degree(N), x_degree(D)) <= _AUX_DEGREE[0] and deg <= _AUX_DEGREE[1]:
                        cands.append((deg, len(N) + len(D), r, j, N, D))
            cur = nxt if us else [(N, D) for N, D in nxt[:1] if max(x_degree(N), x_degree(D)) <= _AUX_DEGREE[0]]
    out = []
    for _, _, r, j, N, D in sorted(cands, key=lambda c: c[:4]):
        g = grad(N, D)
        if g is not None and raises(g):
            out.append((r, j, N, D))
    return out


def _subst(P, v, num, den):
    """P with the variable v replaced by num / den, times den^(degree of P in v): sum_k c_k num^k den^(d - k)."""
    cs = _coeffs(P, v)
    d = len(cs) - 1
    out = P.context().from_dict({})
    for k, c in enumerate(cs):
        if not c.is_zero():
            out += _times(_times(c, _power(num, k)), _power(den, d - k))
    return out


def _power(P, e):
    """P^e, the term products of the repeated product charged before."""
    work.charge(sum(work.power_terms(len(P), k) * len(P) for k in range(1, e)))
    return P**e


def _deflate(P, v, d):
    """P(v^(1/d)) for a polynomial in v^d."""
    N = [1] * P.context().nvars()
    N[v] = d
    return P.deflate(N)


def _coeffs(P, v):
    """The coefficients of P in variable v, lowest degree first."""
    return [_coeff(P, v, k) for k in range(_deg(P, v) + 1)]


def _resultant(f, g, v, cap=math.inf):
    """(D, factors): the determinant D of the Bezout matrix of f and g in v (the Sylvester matrix if the lower degree is
    one) after division by the greatest common divisors of the rows and columns, and these divisors: D times their
    product is the resultant times a power of a leading coefficient, as in StructuralIdentifiability.jl. A ValueError is
    raised if a minor has more than `cap` terms."""
    if _deg(f, v) > _deg(g, v):
        f, g = g, f
    df, dg = _deg(f, v), _deg(g, v)
    zero = f.context().from_dict({})
    cf, cg = _coeffs(f, v), _coeffs(g, v)
    if df > 1:
        n = dg
        cf += [zero] * (n + 1 - len(cf))
        # the term products of the entries: each pair of coefficients at most n times in each of the two sums
        work.charge(2 * n * sum(len(a) for a in cf) * sum(len(b) for b in cg))
        M = [
            [
                sum((cf[j + k + 1] * cg[i - k] - cg[j + k + 1] * cf[i - k] for k in range(min(i, n - 1 - j) + 1)), zero)
                for j in range(n)
            ]
            for i in range(n)
        ]
    else:
        n = df + dg
        M = [[zero] * n for _ in range(n)]
        for i in range(df):
            for j in range(dg + 1):
                M[i][i + j] = cg[j]
        for i in range(dg):
            for j in range(df + 1):
                M[df + i][i + j] = cf[j]
    removed = []
    # past the cap the determinant holds the common factors, and the products in it end the elimination
    lines = [[(i, j) for j in range(n)] for i in range(n)] + [[(i, j) for i in range(n)] for j in range(n)]
    for cells in lines if sum(len(c) for row in M for c in row) <= _GCD_TERMS else []:
        nz = [(i, j) for i, j in cells if not M[i][j].is_zero()]
        if not nz:
            continue
        h = M[nz[0][0]][nz[0][1]]
        for i, j in nz[1:]:
            h = h.gcd(M[i][j])
        if not h.is_constant():
            for i, j in nz:
                M[i][j] = M[i][j] // h
            removed.append(h)
    return _det(M, cap), removed


def _subresultant1(f, g, v, cap=math.inf):
    """(A, B): the first subresultant A v + B of f and g in v, of degrees at least two, a combination U f + V g; a
    ValueError is raised if a minor has more than `cap` terms."""
    m, n = _deg(f, v), _deg(g, v)
    cf, cg = _coeffs(f, v), _coeffs(g, v)
    zero = f.context().from_dict({})
    size = m + n - 2
    # the rows v^k f for k < n - 1 and v^k g for k < m - 1, the columns of the powers size .. 2 and then one power
    rows = [(k, cf) for k in range(n - 1)] + [(k, cg) for k in range(m - 1)]

    def entry(row, power):
        k, c = row
        d = power - k
        return c[d] if 0 <= d < len(c) else zero

    out = []
    for last in (1, 0):
        powers = list(range(size, 1, -1)) + [last]
        out.append(_det([[entry(row, q) for q in powers] for row in rows], cap))
    return out[0], out[1]


def _det(M, cap=math.inf):
    """The determinant by expansion along the rows, with cached minors; a ValueError is raised if a product in it or the
    cached minors together have more than `cap` terms. The number of term products of each product is charged to the
    meter of work.budget() before the product is computed."""
    n = len(M)
    cache = {}
    held = [0]
    one = M[0][0].context().from_dict({(0,) * M[0][0].context().nvars(): 1})

    def minor(row, cols):
        if row == n:
            return one
        key = (row, cols)
        if key in cache:
            return cache[key]
        out, sign = None, 1
        for j in range(n):
            if cols >> j & 1:
                continue
            if not M[row][j].is_zero():
                sub = minor(row + 1, cols | 1 << j)
                work.charge(len(M[row][j]) * len(sub) + 1)
                t = M[row][j] * sub
                t = t if sign > 0 else -t
                out = t if out is None else out + t
                if len(t) > cap or held[0] + len(out) > cap:
                    raise ValueError(f"minors of more than {int(cap):,} terms, the cap elimination_terms")
            sign = -sign
        out = out if out is not None else one - one
        cache[key] = out
        held[0] += len(out)
        return out

    return minor(0, 0)


def split(P, R):
    """{(monomial in the derivatives of the observables and the known states): {monomial in the coordinates: integer}}
    of a relation."""
    npar = len(R.params)
    out = {}
    for m, c in P.to_dict().items():
        out.setdefault(tuple(m[npar:]), {})[tuple(m[:npar])] = int(c)
    return out


def relation_projection(rel, R, P):
    """(base, support, coefficients) of the relation P on the base functions of a projection of ioproj, the derivatives
    y_r^(k), k <= ms[r], and the known states that occur: the orders and the number of the base functions as required by
    ioproj.series_rank(), the support in the exponents of that base and per monomial {monomial in the parameters:
    integer}; None if P contains a known state outside the base."""
    terms = split(P, R)
    ny = len(rel.y)
    ms = [-1] * ny
    for m in terms:
        for r in range(ny):
            for k in range(R.order + 1):
                if m[2 * len(R.unknown) + len(R.known) + r * (R.order + 1) + k]:
                    ms[r] = max(ms[r], k)
    inputs = rel.inputs(max(ms))
    # what ioproj.series_rank() reads of a projection: the orders and the number of base functions, no symbolic
    # derivatives
    pr = types.SimpleNamespace(ms=ms, nb=sum(k + 1 for k in ms if k >= 0) + len(inputs), mons=None)
    off_known = 2 * len(R.unknown)
    support, coefs = [], []
    for m, co in terms.items():
        if any(m[:off_known]):
            return None
        e = []
        for r in range(ny):
            if ms[r] >= 0:
                e += [m[off_known + len(R.known) + r * (R.order + 1) + k] for k in range(ms[r] + 1)]
        known = dict(zip(R.known, m[off_known : off_known + len(R.known)]))
        if any(k and j not in inputs for j, k in known.items()):
            return None
        e += [known.get(j, 0) for j in inputs]
        support.append(tuple(e))
        coefs.append(co)
    pr.mons = support
    return pr, support, coefs


def normalized(coefs):
    """The index of the reference coefficient, a monomial if one exists, else one with the fewest terms, and the indices
    of the others ordered by number of terms and degree."""
    ref = min(range(len(coefs)), key=lambda j: (len(coefs[j]), max(sum(m) for m in coefs[j]), j))
    order = sorted(
        (j for j in range(len(coefs)) if j != ref), key=lambda j: (len(coefs[j]), max(sum(m) for m in coefs[j]), j)
    )
    return ref, order


def gradient_select(coefs, ref, order, nparams, p, rng):
    """The coefficients whose quotients by the reference have gradients in the parameters that increase the rank at a
    random point modulo p, fewest terms first, and these followed by as many more that are not constant multiples of the
    reference."""
    theta = [rng.randrange(1, p) for _ in range(nparams)]

    def val(co, th):
        s = 0
        for m, c in co.items():
            t = c % p
            for x, k in zip(th, m):
                if k:
                    t = t * pow(x, k, p) % p
            s += t
        return s % p

    def grad(co):
        out = []
        for v in range(nparams):
            d = {}
            for m, c in co.items():
                if m[v]:
                    mm = list(m)
                    mm[v] -= 1
                    d[tuple(mm)] = d.get(tuple(mm), 0) + c * m[v]
            out.append(val(d, theta) if d else 0)
        return out

    r0, dr = val(coefs[ref], theta), grad(coefs[ref])
    if not r0:
        return [], []
    inv = pow(r0, -1, p)
    basis, piv, first, rest = [], [], [], []
    for j in order:
        cj, dj = val(coefs[j], theta), grad(coefs[j])
        # the gradient of c_j / c_ref
        row = [(a * r0 - cj * b) * inv * inv % p for a, b in zip(dj, dr)]
        if not any(row):
            continue
        for b, c in zip(basis, piv):
            if row[c]:
                row = [(x - row[c] * y) % p for x, y in zip(row, b)]
        c = next((i for i, x in enumerate(row) if x), None)
        if c is not None:
            ic = pow(row[c], -1, p)
            basis.append([x * ic % p for x in row])
            piv.append(c)
            first.append(j)
        else:
            rest.append(j)
    return first, first + rest[: len(first)]


def eliminate_relations(rel, rng, terms=math.inf):
    """The relations of the observables by elimination, {"relations": {observable: flint polynomial}, "orders", "ring",
    "steps", "states"}; a ValueError is raised if a polynomial of the elimination has more than `terms` terms."""
    el = Eliminator(rel, rng, terms)
    eqs, orders = el.run()
    if not el.aux:
        return {"relations": eqs, "orders": orders, "ring": el.R, "steps": el.steps, "states": el.states}
    R = _Ring(rel, el.R.order)
    back = el.restore(R)
    eqs = {r: back(P) for r, P in eqs.items()}
    states = {j: None if ab is None else tuple(back(P) for P in ab) for j, ab in el.states.items()}
    return {"relations": eqs, "orders": orders, "ring": R, "steps": el.steps, "states": states}
