"""Discrete symmetries: the further points of the domain whose output coincides with that of a generic point."""

import ast
import itertools
import math
import os
import re
import sys
import tempfile
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction

import flint
import numpy as np
import sympy as spy
from sympy.utilities.iterables import strongly_connected_components

from .. import _core, session, state
from ..errors import SYMPY_FAILS, LimitError, sympy_fail
from ..gfp import PRIMES, rat_recon, rref_modp
from ..rexpr import get_symbols
from ..sym import msolve
from ..sym.degrees import Atoms, Deg, common
from ..sym.domain import declared, is_positive
from ..sym.factor import cancel, factor, factor_list
from ..sym.gfpoly import _gf_roots
from ..sym.modp import _modp_rational
from ..sym.parse import model_sympify
from . import observer, startpow, work

# total degree past which a coefficient of a characteristic polynomial is not interpolated
_DEG_CAP = 6
# sample points of the real count in the domain
_POINTS = 5
# orders past the fiber at which a reconstructed map is checked on the output, and raises of the order on a failure
_DEEPER = 4
_RAISES = 2
# the raises of the orders of the count by one past the first, where the count is not yet stable
_ORDER_RAISES = 4
# the most terms of the equations of the fiber that a count reduces and hands to msolve
_FIBER_TERMS = 400000
# the most unknowns of the prolonged model, coordinates and jets, that a count takes: FLINT keeps exponent vectors on
# the stack, and past about 7000 unknowns an 8 MB stack overflows
_FIBER_UNKNOWNS = 5000
# the most distinct points of a stage over Q whose rational roots are sought
_STAGE_ROOTS = 16
# the most points over Q whose projection is counted exactly
_PROJ_POINTS = 64
# the error bound the verified count aims at, and the least and most bits of a coordinate of the point drawn
_VERIFIED_AIM = 1e-6
_MIN_BITS = 64
_VERIFIED_BITS = 4096
# the ratio of the bound on the terms of a balance before it is solved to the cap rest_terms on the terms of the value
_REST_BOUND = 10
# the most states whose map is solved from the outputs: the solve grows with the number of states
_SOLVE_STATES = 12


# the numerators and denominators of the right-hand sides and outputs of the segments, by text, generators and known
# values: the units of one model repeat them; at most _FRACS_MOST entries
_FRACS: dict = {}
_FRACS_MOST = 20000


def _fiber_terms():
    """The maximum number of terms of the equations of the fiber: the switch FIBER_TERMS, else _FIBER_TERMS."""
    n = state.env_value("FIBER_TERMS")
    return int(n) if n not in (None, "") else _FIBER_TERMS


# why a call of msolve gave no count, by kind, since the last reset
_FAILURES: set = set()
# the work caps that stopped a proof of a map since the last reset, as reasons
_CAPPED: set = set()
_FAILED = {
    "memory": "msolve ran out of memory ({gib:g} GiB of address space per call)",
    "size": "a system past the caps of msolve ({unknowns} unknowns, {terms:,} terms)",
    "work": "msolve reached the cap msolve_work of {entries:,} units of work of F4",
    "shared": "the calls of msolve of one count reached twice the cap msolve_work, {shared:,} units of work of F4 "
    "together",
    "lift": "msolve reached the cap msolve_primes of {lift:,} primes of the lift to Q",
    "dimension": "the equations of the fiber have a component of positive dimension up to order {order}, which "
    "the denominators and coordinates do not exclude",
    "quotient": "the quotient of a block has more than {cap} standard monomials",
    "saturation": "the product of the factors that must not vanish in a block is past the cap saturation_products "
    "of {products:,} products of terms or the cap msolve_terms",
    "error": "msolve stopped with an error",
}
_NO_FINITE_COUNT = "msolve found no finite count: " + _FAILED["dimension"]


def _failed(r=None, kind=None):
    """Record the reason for a call of msolve without a count: `kind`, or the kind of the failed process `r`.
    Termination by a signal is classified as exhaustion of the address space, since msolve does not check the
    allocations."""
    if kind is None and getattr(r, "capped", None):
        kind = "lift" if getattr(r, "lifted", False) else "shared" if getattr(r, "shared", False) else "work"
    if kind is None:
        err = (r.stderr or "") if isinstance(r.stderr, str) else ""
        kind = "memory" if r.returncode < 0 or "alloc" in err.lower() or "memory" in err.lower() else "error"
    if kind == "memory":
        work.reached(_FAILED[kind].format(gib=work.MSOLVE_MEMORY / (1 << 30)) + "; raise memory")
    elif kind in ("quotient", "saturation"):
        work.reached(_FAILED[kind].format(cap=5000, products=int(work.cap("saturation_products"))))
    _FAILURES.add(kind)


def no_count_reason(order):
    """The limit that prevented a count, composed from the failures recorded since the last reset."""
    if not _FAILURES:
        return _NO_FINITE_COUNT.format(order=order)
    gib = work.MSOLVE_MEMORY / (1 << 30)
    cap = work.cap
    why = [
        _FAILED[k].format(
            order=order,
            gib=gib,
            cap=5000,
            unknowns=cap("msolve_unknowns"),
            terms=cap("msolve_terms"),
            entries=int(cap("msolve_work")),
            shared=int(2 * cap("msolve_work")),
            products=int(cap("saturation_products")),
            lift=int(cap("msolve_primes")),
        )
        for k in ("memory", "work", "shared", "lift", "size", "saturation", "dimension", "quotient", "error")
        if k in _FAILURES
    ]
    return f"msolve found no finite count up to order {order}: " + "; ".join(why)


class NoClosedRestError(ValueError):
    """Resting balances that discrete() does not solve in closed form within the caps."""


class CapError(LimitError):
    """A stage reached the work cap: the points of the reconstruction of the maps, or the work of the Taylor series of
    the outputs."""


# ---- the equations of the fiber ------------------------------------------------------------


class FiberTooLargeError(LimitError):
    """The equations of the fiber have more than _FIBER_TERMS terms, or more than _FIBER_UNKNOWNS unknowns (the
    arguments n, "unknowns"); no count is performed."""


class _Dual:
    """A value and the gradient over the coordinates modulo p; the gradient is None for a dual without coordinates."""

    __slots__ = ("v", "g", "p")

    def __init__(self, v, d, p):
        self.v, self.p = v % p, p
        self.g = None if d is None or len(d) == 0 else np.asarray(d, dtype=np.int64 if p < _P31 else object) % p

    @classmethod
    def _make(cls, v, g, p):
        out = cls.__new__(cls)
        out.v, out.g, out.p = v % p, g, p
        return out

    @property
    def d(self):
        return [] if self.g is None else self.g.tolist()

    def _const(self, x):
        """The rational x modulo p, or None where x is a dual."""
        if isinstance(x, _Dual):
            return None
        if isinstance(x, int):
            return x % self.p
        x = Fraction(x)
        return x.numerator * pow(x.denominator, -1, self.p) % self.p

    def _of(self, x):
        if isinstance(x, _Dual):
            return x
        c = self._const(x)
        return _Dual._make(c, None if self.g is None else np.zeros_like(self.g), self.p)

    @staticmethod
    def _both(a, b):
        return a is not None and b is not None

    def __add__(self, x):
        c = self._const(x)
        if c is not None:
            return _Dual._make(self.v + c, self.g, self.p)
        g = (self.g + x.g) % self.p if self._both(self.g, x.g) else None
        return _Dual._make(self.v + x.v, g, self.p)

    __radd__ = __add__

    def __neg__(self):
        return _Dual._make(-self.v, None if self.g is None else (-self.g) % self.p, self.p)

    def __sub__(self, x):
        c = self._const(x)
        if c is not None:
            return _Dual._make(self.v - c, self.g, self.p)
        g = (self.g - x.g) % self.p if self._both(self.g, x.g) else None
        return _Dual._make(self.v - x.v, g, self.p)

    def __rsub__(self, x):
        return self._of(x) - self

    def __mul__(self, x):
        p = self.p
        c = self._const(x)
        if c is not None:
            return _Dual._make(self.v * c, None if self.g is None else self.g * c % p, p)
        g = (self.v * x.g + x.v * self.g) % p if self._both(self.g, x.g) else None
        return _Dual._make(self.v * x.v, g, p)

    __rmul__ = __mul__

    def __truediv__(self, x):
        p = self.p
        x = self._of(x)
        if x.v == 0:
            raise ZeroDivisionError("division by a value zero modulo p")
        iv = pow(x.v, -1, p)
        g = (self.g * x.v - x.g * self.v) % p * (iv * iv % p) % p if self._both(self.g, x.g) else None
        return _Dual._make(self.v * iv, g, p)

    def __rtruediv__(self, x):
        return self._of(x) / self

    def __pow__(self, e):
        out = self._of(1)
        for _ in range(e):
            out = out * self
        return out

    def __eq__(self, x):
        c = self._const(x)
        return self.v == (x.v if c is None else c)

    __hash__ = None  # type: ignore[assignment]


_P31 = 2**31
# rows per exact product modulo p of int64 arrays: the halves of 16 bits times entries below 2^31 sum below 2^63
_DOT_ROWS = 2**14


class _MixedZeroError(Exception):
    """A test for zero or a division in a batch of points where the value is zero at some points only."""


class _Vec:
    """Values modulo p < 2^31 at a batch of points; _MixedZeroError where a value is zero at some points only."""

    __slots__ = ("a", "p")

    def __init__(self, a, p):
        self.a, self.p = a, p

    def _const(self, x):
        """The rational x modulo p, or None where x is a batch; TypeError for a dual."""
        if isinstance(x, _Vec):
            return None
        if isinstance(x, int):
            return x % self.p
        x = Fraction(x)
        return x.numerator * pow(x.denominator, -1, self.p) % self.p

    def _arr(self, x):
        c = self._const(x)
        return x.a if c is None else c

    def __add__(self, x):
        return _Vec((self.a + self._arr(x)) % self.p, self.p)

    __radd__ = __add__

    def __neg__(self):
        return _Vec(-self.a % self.p, self.p)

    def __sub__(self, x):
        return _Vec((self.a - self._arr(x)) % self.p, self.p)

    def __rsub__(self, x):
        return _Vec((self._arr(x) - self.a) % self.p, self.p)

    def __mul__(self, x):
        return _Vec(self.a * self._arr(x) % self.p, self.p)

    __rmul__ = __mul__

    def __truediv__(self, x):
        c = self._const(x)
        if c is not None:
            if not c:
                raise ZeroDivisionError("division by a value zero modulo p")
            return _Vec(self.a * pow(c, -1, self.p) % self.p, self.p)
        return _Vec(self.a * _vinv(x.a, self.p) % self.p, self.p)

    def __rtruediv__(self, x):
        return _Vec(np.full_like(self.a, self._const(x)), self.p) / self

    def __pow__(self, e):
        out = self * 0 + 1
        for _ in range(e):
            out = out * self
        return out

    def __eq__(self, x):
        m = self.a == self._arr(x)
        if m.all():
            return True
        if m.any():
            raise _MixedZeroError()
        return False

    __hash__ = None  # type: ignore[assignment]


def _vpow(a, e, p):
    """The entries of a to the power e modulo p."""
    out = np.ones_like(a)
    for _ in range(e):
        out = out * a % p
    return out


def _vinv(a, p):
    """Inverses modulo p of the entries of a; ZeroDivisionError where all are zero, _MixedZeroError where some are."""
    if not a.size:
        return a.copy()
    z = a == 0
    if z.all():
        raise ZeroDivisionError("division by a value zero modulo p")
    if z.any():
        raise _MixedZeroError()
    if (a == a.flat[0]).all():
        return np.full_like(a, pow(int(a.flat[0]), -1, p))
    out, b, e = np.ones_like(a), a, p - 2
    while e:
        if e & 1:
            out = out * b % p
        b, e = b * b % p, e >> 1
    return out


def _dotp(u, M, p):
    """u @ M modulo p, exact for int64 entries in [0, p) with p < 2^31: the factor u split into halves of 16 bits."""
    if u.dtype == object or M.dtype == object:
        return (u @ M) % p
    out = None
    for s in range(0, len(u), _DOT_ROWS):
        us, Ms = u[s : s + _DOT_ROWS], M[s : s + _DOT_ROWS]
        part = (((us >> 16) @ Ms % p) << 16) + (us & 0xFFFF) @ Ms
        out = part % p if out is None else (out + part) % p
    return out


def _conv(a, b, lo, hi, k, zero):
    """sum_{j = lo}^{hi} a[j] b[k - j], starting from zero; for duals with gradients as products of arrays."""
    if hi < lo:
        return zero
    if isinstance(zero, _Dual) and zero.g is not None and hi > lo:
        A, B = a[lo : hi + 1], b[k - hi : k - lo + 1][::-1]
        if all(type(x) is _Dual and x.g is not None for x in A) and all(
            type(x) is _Dual and x.g is not None for x in B
        ):
            p, dt = zero.p, zero.g.dtype
            av, bv = [x.v for x in A], [x.v for x in B]
            v = (zero.v + sum(x * y for x, y in zip(av, bv))) % p
            g = (zero.g + _dotp(np.array(av, dtype=dt), np.stack([x.g for x in B]), p)) % p
            g = (g + _dotp(np.array(bv, dtype=dt), np.stack([x.g for x in A]), p)) % p
            return _Dual._make(v, g, p)
    if isinstance(zero, _Dual) and zero.g is None and all(type(x) is _Dual for x in a[lo : hi + 1]):
        B = b[k - hi : k - lo + 1]
        if all(type(x) is _Dual for x in B):
            v = sum(a[j].v * b[k - j].v for j in range(lo, hi + 1))
            return _Dual._make(zero.v + v, None, zero.p)
    return sum((a[j] * b[k - j] for j in range(lo, hi + 1)), zero)


def _ser_mul(a, b, n, zero, limit=None):
    """The product of two power series truncated after degree n. With `limit`, a FiberTooLargeError is raised if the
    coefficients of the product have more terms; no partial product is formed past the limit."""
    if limit is None:
        return [sum((a[i] * b[k - i] for i in range(k + 1)), zero) for k in range(n + 1)]
    out, done = [], 0
    for k in range(n + 1):
        acc = zero
        for i in range(k + 1):
            work.charge(_terms(a[i]) * _terms(b[k - i]))
            acc = _mul_add(acc, a[i], b[k - i], limit - done)
        done += _terms(acc)
        out.append(acc)
    return out


def _mul_add(acc, x, y, room):
    """acc + x*y with at most `room` terms, else FiberTooLargeError. A product of sparse polynomials whose term
    bound exceeds the room is formed in slices of x."""
    if isinstance(acc, _Eps) or isinstance(x, _Eps) or isinstance(y, _Eps):
        L = len(next(v for v in (acc, x, y) if isinstance(v, _Eps)).c)
        acc, x, y = (v.c if isinstance(v, _Eps) else [v] + [v * 0] * (L - 1) for v in (acc, x, y))
        c = list(acc)
        for k in range(L):
            for i in range(k + 1):
                c[k] = _mul_add(c[k], x[i], y[k - i], room - sum(_terms(u) for j, u in enumerate(c) if j != k))
        return _Eps(c)
    if not _is_poly(x) or not _is_poly(y) or len(x) * len(y) <= room:
        acc = acc + x * y
    else:
        items, step = list(x.terms()), max(1, room // max(1, len(y)))
        for s in range(0, len(items), step):
            part = items[s : s + step]
            if isinstance(x, flint.fmpq_mpoly):
                part = x.context().from_dict(dict(part))
            else:
                part = x.ring.dtype(part)
            acc = acc + part * y
            if _terms(acc) > room:
                raise FiberTooLargeError(room)
    if _terms(acc) > room:
        raise FiberTooLargeError(room)
    return acc


def _terms(x):
    """The terms of a sparse polynomial, summed over the coefficients of a series in eps."""
    return sum(_terms(c) for c in x.c) if isinstance(x, _Eps) else len(x) if _is_poly(x) else 1


def _is_poly(x):
    """Whether x is a polynomial of the fiber, FLINT or a dict (not a number, a dual or a series in eps)."""
    return isinstance(x, (flint.fmpq_mpoly, dict))


def _scalar(one, c):
    """The rational number c in the arithmetic of `one`: fmpq for FLINT polynomials, Fraction otherwise."""
    base = one.c[0] if isinstance(one, _Eps) else one
    if isinstance(base, flint.fmpq_mpoly) and isinstance(c, Fraction):
        return flint.fmpq(c.numerator, c.denominator)
    return c


def _ser_poly(P, xs, params, n, one, zero, limit=None, nodes=None):
    """The value of a polynomial {exponents: coefficient} in states and parameters at the series xs of the states. With
    `limit`, for series of sparse polynomials, a FiberTooLargeError is raised if a power, a product or the sum of the
    series has more terms. `nodes` maps sorted tuples of state indices to the series of their product (product jets): a
    monomial of three or more state factors is the product of the node of all but the last factor and the last
    factor."""
    out = [zero] * (n + 1)
    cache = {}

    def check(ser):
        if limit is not None and sum(_terms(t) for t in ser) > limit:
            raise FiberTooLargeError(limit)
        return ser

    def power(i, e):
        if (i, e) not in cache:
            cache[(i, e)] = check(xs[i] if e == 1 else _ser_mul(power(i, e - 1), xs[i], n, zero, limit))
        return cache[(i, e)]

    ns = len(xs)
    for m, c in P.items():
        coef = one * _scalar(one, c)
        for j, e in enumerate(m[ns:]):
            if e:
                coef = coef * params[j] ** e
        fac = _factors(m[:ns])
        if nodes and len(fac) >= 3 and fac[:-1] in nodes:
            ser = [coef * t for t in _ser_mul(nodes[fac[:-1]], xs[fac[-1]], n, zero, limit)]
        else:
            ser = [coef] + [zero] * n
            for i, e in enumerate(m[:ns]):
                if e:
                    ser = _ser_mul(ser, power(i, e), n, zero, limit)
        out = check([u + v for u, v in zip(out, ser)])
    return out


def _factors(exps):
    """The state indices of a monomial with their multiplicity, sorted: (0, 0, 2) for x0^2 x2."""
    out = []
    for i, e in enumerate(exps):
        if e:
            out += [i] * e
    return tuple(out)


class _Jets:
    """Taylor coefficients of polynomials in states and parameters at the power series xs, one degree per step(k)."""

    def __init__(self, polys, xs, params, one, zero):
        ns = len(xs)
        self.xs, self.one, self.zero = xs, one, zero
        self.nodes = {}
        self.polys = []
        for P in polys:
            terms = {}
            for m, c in P.items():
                coef = one * _scalar(one, c)
                for j, e in enumerate(m[ns:]):
                    if e:
                        coef = coef * params[j] ** e
                fac = _factors(m[:ns])
                for r in range(2, len(fac) + 1):
                    self.nodes.setdefault(fac[:r], [])
                terms[fac] = terms[fac] + coef if fac in terms else coef
            self.polys.append(list(terms.items()))
        self.vals = [[] for _ in polys]
        self.terms = sum(len(t) for t in self.polys)
        self.fast = isinstance(zero, _Dual) and zero.g is not None
        if self.fast:
            self.packed = [self._pack(t) for t in self.polys]

    def products(self, k):
        """The number of products of duals or numbers formed by step(k)."""
        return len(self.nodes) * (k + 1) + self.terms

    def _pack(self, terms):
        """The coefficients of a polynomial as arrays; None if one of them is not a dual with a gradient."""
        cs = [c for _, c in terms]
        if not cs or not all(type(c) is _Dual and c.g is not None for c in cs):
            return None
        return [f for f, _ in terms], [c.v for c in cs], np.stack([c.g for c in cs])

    def _at(self, fac, k):
        if not fac:
            return self.one if k == 0 else self.zero
        return self.xs[fac[0]][k] if len(fac) == 1 else self.nodes[fac][k]

    def step(self, k):
        """Append coefficient k of each polynomial to vals."""
        for fac, ser in self.nodes.items():
            head = self.xs[fac[0]] if len(fac) == 2 else self.nodes[fac[:-1]]
            ser.append(_conv(head, self.xs[fac[-1]], 0, k, k, self.zero))
        for i, terms in enumerate(self.polys):
            self.vals[i].append(self._lincomb(i, terms, k))

    def _lincomb(self, i, terms, k):
        packed = self.packed[i] if self.fast else None
        if packed is not None:
            facs, cv, CG = packed
            xs = [self._at(f, k) for f in facs]
            if all(type(x) is _Dual and x.g is not None for x in xs):
                zero = self.zero
                p, dt = zero.p, zero.g.dtype
                xv = [x.v for x in xs]
                v = (zero.v + sum(c * x for c, x in zip(cv, xv))) % p
                g = (zero.g + _dotp(np.array(cv, dtype=dt), np.stack([x.g for x in xs]), p)) % p
                g = (g + _dotp(np.array(xv, dtype=dt), CG, p)) % p
                return _Dual._make(v, g, p)
        return sum((c * self._at(f, k) for f, c in terms), self.zero)


class _Eps:
    """A power series in the formal gap variable eps, truncated after a fixed degree, over the coefficients of any
    ring: the gaps between events are eps times the given gaps, as in the local analysis."""

    __slots__ = ("c",)

    def __init__(self, c):
        self.c = list(c)

    def _lift(self, x):
        return x if isinstance(x, _Eps) else _Eps([x] + [x * 0] * (len(self.c) - 1))

    def __add__(self, x):
        x = self._lift(x)
        return _Eps([a + b for a, b in zip(self.c, x.c)])

    __radd__ = __add__

    def __neg__(self):
        return _Eps([-a for a in self.c])

    def __sub__(self, x):
        return self + (-self._lift(x))

    def __rsub__(self, x):
        return self._lift(x) - self

    def __mul__(self, x):
        if not isinstance(x, _Eps):
            return _Eps([a * x for a in self.c])
        return _Eps(
            [sum((self.c[i] * x.c[k - i] for i in range(1, k + 1)), self.c[0] * x.c[k]) for k in range(len(self.c))]
        )

    __rmul__ = __mul__

    def __truediv__(self, x):
        if not isinstance(x, _Eps):
            return _Eps([a / x for a in self.c])
        q = []
        for k in range(len(self.c)):
            q.append((self.c[k] - sum((x.c[i] * q[k - i] for i in range(1, k + 1)), self.c[0] * 0)) / x.c[0])
        return _Eps(q)

    def __rtruediv__(self, x):
        return self._lift(x) / self


def _lead(x):
    """The constant term in eps, which determines whether a value is invertible."""
    return x.c[0] if isinstance(x, _Eps) else x


def _at_gap(xs, dt, gap, one, zero):
    """The state at the end of a gap dt * eps from the Taylor coefficients xs: sum_k xs[k] (dt eps)^k in eps."""
    c = [zero] * (gap + 1)
    w = one
    for k in range(min(gap, len(xs) - 1) + 1):
        xk = xs[k].c if isinstance(xs[k], _Eps) else [xs[k]]
        for m in range(k, gap + 1):
            if m - k < len(xk):
                c[m] = c[m] + xk[m - k] * w
        w = w * dt
    return _Eps(c)


def _shift(xs, d, order, gap, one, zero):
    """The Taylor coefficients up to `order` at the point d * eps away from the point of xs: coefficient k is sum_n C(n,
    k) xs[n] (d eps)^(n - k), exact in eps up to `gap` provided that xs extends to order + gap."""
    out = []
    for k in range(order + 1):
        c = [zero] * (gap + 1)
        w = one
        for n in range(k, min(len(xs), k + gap + 1)):
            xn = xs[n].c if isinstance(xs[n], _Eps) else [xs[n]]
            f = math.comb(n, k)
            for m in range(n - k, gap + 1):
                if m - (n - k) < len(xn):
                    c[m] = c[m] + xn[m - (n - k)] * w * f
            w = w * d
        out.append(_Eps(c))
    return out


def _coeffs(x):
    """The coefficients in eps of a value, a single one for a value of the first segment."""
    return x.c if isinstance(x, _Eps) else [x]


def _msum(a, B, p):
    """sum_j a[n, j] B[n, j, :] modulo p, exact for int64 entries in [0, p) with p < 2^31."""
    out = np.zeros((B.shape[0], B.shape[2]), dtype=np.int64)
    for s in range(0, a.shape[1], _DOT_ROWS):
        aa, BB = a[:, s : s + _DOT_ROWS], B[:, s : s + _DOT_ROWS]
        hi = np.einsum("nj,njc->nc", aa >> 16, BB) % p
        out = (out + (hi << 16) + np.einsum("nj,njc->nc", aa & 0xFFFF, BB)) % p
    return out


def _dconv(A, B, p):
    """Per row n the sum over j of the duals A[n, j] B[n, j] modulo p, the value in column 0 and the gradient after."""
    out = _msum(A[:, :, 0], B, p)
    if A.shape[2] > 1:
        out[:, 1:] = (out[:, 1:] + _msum(B[:, :, 0], A[:, :, 1:], p)) % p
    return out


def _ddiv(a, b, p):
    """The duals a / b modulo p row by row; None where a value of b is zero."""
    if not b[:, 0].all():
        return None
    iv = np.array([pow(int(x), -1, p) for x in b[:, 0]], dtype=np.int64)
    out = np.empty_like(a)
    out[:, 0] = a[:, 0] * iv % p
    if a.shape[1] > 1:
        g = (a[:, 1:] * b[:, :1] - a[:, :1] * b[:, 1:]) % p
        out[:, 1:] = g * (iv * iv % p)[:, None] % p
    return out


def _segment_plan(polys, ns):
    """The structure of _DualSegment for polynomials in ns states: prefix rows of state products, term rows."""
    nodes, terms = {}, []
    for pi, P in enumerate(polys):
        grouped = {}
        for mon, c in P.items():
            fac = _factors(mon[:ns])
            for r in range(2, len(fac) + 1):
                nodes.setdefault(fac[:r], None)
            pe = tuple((j, e) for j, e in enumerate(mon[ns:]) if e)
            grouped.setdefault(fac, []).append((pe, c))
        terms += [(pi, fac, g) for fac, g in grouped.items()]
    # rows: the states, the constant series one, then the prefixes in order of length
    row = {(i,): i for i in range(ns)}
    row[()] = ns
    levels = {}
    for fac in sorted(nodes, key=len):
        row[fac] = len(row)
        levels.setdefault(len(fac), []).append(fac)
    levels = [
        tuple(np.array(x, dtype=np.int64) for x in zip(*[(row[f], row[f[:-1]], f[-1]) for f in fs]))
        for _, fs in sorted(levels.items())
    ]
    tp = np.array([t[0] for t in terms], dtype=np.int64)
    ts = np.array([row[t[1]] for t in terms], dtype=np.int64)
    return row, levels, len(nodes), tp, ts, [t[2] for t in terms], len(polys)


class _DualSegment:
    """Series of the states and observables of a segment modulo p as arrays of duals, batched over eps."""

    def __init__(self, F, G, xs, params, order, one, live, plans=None):
        p, ns = one.p, len(xs)
        self.p, self.order, self.ns, self.live = p, order, ns, list(live)
        # a batch of points: values only, one column per point
        self.batch = isinstance(one, _Vec)
        self.m1 = len(one.a) if self.batch else 1 if one.g is None else 1 + len(one.g)
        self.nf = 2 * len(self.live)
        # the coefficients in eps of a segment after an event, one for a first segment
        self.E = max([len(v.c) for x in xs for v in x[: order + 1] if isinstance(v, _Eps)], default=1)
        key = tuple(self.live)
        plan = (plans or {}).get(key) or _segment_plan(
            [P for i in self.live for P in F[i]] + [P for MG in G for P in MG], ns
        )
        if plans is not None:
            plans[key] = plan
        self.row, self.levels, self.nodes, tp, ts, groups, npoly = plan
        power = {(): one}

        def monomial(pe):
            if pe not in power:
                j, e = pe[-1]
                power[pe] = monomial(pe[:-1]) * params[j] ** e
            return power[pe]

        coefs = []
        if self.batch:
            qs = self._numbers(plans, key, groups, one)
            pv = [x.a for x in params]
            mono = {(): 1}

            def vmono(pe):
                if pe not in mono:
                    j, e = pe[-1]
                    mono[pe] = vmono(pe[:-1]) * _vpow(pv[j], e, p) % p
                return mono[pe]

            for group, qg in zip(groups, qs):
                c = np.zeros(self.m1, dtype=np.int64)
                for (pe, _), t in zip(group, qg):
                    c = (c + t * vmono(pe)) % p
                coefs.append(_Vec(c, p))
        elif self.m1 == 1 and all(isinstance(x, _Dual) for x in params):
            # values only: the coefficients as integers modulo p, the numbers of the plan reduced once per p
            pv = [x.v for x in params]
            qs = self._numbers(plans, key, groups, one)
            for group, qg in zip(groups, qs):
                c = 0
                for (pe, _), t in zip(group, qg):
                    for j, e in pe:
                        t = t * pow(pv[j], e, p) % p
                    c += t
                coefs.append(_Dual._make(c, None, p))
        else:
            for group in groups:
                c = None
                for pe, q in group:
                    t = one * _scalar(one, q) * monomial(pe) if pe else one * _scalar(one, q)
                    c = t if c is None else c + t
                coefs.append(c)
        self.S = np.zeros((len(self.row), order + 1, self.E, self.m1), dtype=np.int64)
        for i, x in enumerate(xs):
            for r, v in enumerate(x[: order + 1]):
                if not isinstance(v, _Dual) or v.v or (v.g is not None and v.g.any()):
                    self.S[i, r] = self._erow(v)
        self.S[ns, 0] = self._erow(one)
        self.tp, self.ts = tp, ts
        # the terms come grouped by polynomial: the sum per polynomial is one reduction over the runs of tp
        self.tpu, self.tps = np.unique(tp, return_index=True)
        self.tc = np.array([self._row(c) for c in coefs], dtype=np.int64).reshape(len(coefs), self.m1)
        self.terms = len(coefs)
        self.P = np.zeros((npoly, order + 1, self.E, self.m1), dtype=np.int64)
        # the orders of the live states and of the observables formed so far
        self.done, self.y = 0, None

    @property
    def entries(self):
        """The number of entries of the arrays of the series."""
        return self.S.size + self.P.size

    def extend(self, order, xs):
        """Extend the arrays to `order`, with the coefficients of the states that are not live read from xs; flow() and
        outputs() then continue from the orders already computed."""
        pad = order - self.order
        if pad <= 0:
            return
        tail = (pad, self.E, self.m1)
        self.S = np.concatenate([self.S, np.zeros((self.S.shape[0],) + tail, dtype=np.int64)], axis=1)
        self.P = np.concatenate([self.P, np.zeros((self.P.shape[0],) + tail, dtype=np.int64)], axis=1)
        for i in set(range(self.ns)) - set(self.live):
            for r in range(self.order + 1, order + 1):
                v = xs[i][r]
                if not isinstance(v, _Dual) or v.v or (v.g is not None and v.g.any()):
                    self.S[i, r] = self._erow(v)
        self.order = order

    @staticmethod
    def _numbers(plans, key, groups, one):
        """The numerical coefficients of the plan modulo p, reduced once per p."""
        qkey = (key, "q", one.p)
        if plans is not None and qkey in plans:
            return plans[qkey]
        qs = [[one._const(q) for _, q in group] for group in groups]
        if plans is not None:
            plans[qkey] = qs
        return qs

    def _row(self, x):
        if self.batch:
            if not isinstance(x, _Vec):
                raise TypeError("a coefficient that is no batch")
            return x.a
        if not isinstance(x, _Dual):
            raise TypeError("a coefficient that is no dual")
        out = np.zeros(self.m1, dtype=np.int64)
        out[0] = x.v
        if self.m1 > 1 and x.g is not None:
            out[1:] = x.g
        return out

    def _erow(self, x):
        """The coefficients in eps of a value as rows; a value without eps occupies the first row."""
        out = np.zeros((self.E, self.m1), dtype=np.int64)
        for e, c in enumerate(x.c[: self.E] if isinstance(x, _Eps) else [x]):
            out[e] = self._row(c)
        return out

    def products(self, k):
        return self.nodes * (k + 1) + self.terms

    def step(self, k):
        """Compute coefficient k of every prefix and polynomial from the coefficients of the states up to k."""
        S, p = self.S, self.p
        for rows, heads, lasts in self.levels:
            S[rows, k] = self._conv(S[heads, : k + 1], S[lasts, k::-1])
        X, c = S[self.ts, k], self.tc[:, None, :]
        if self.batch:
            prod = c * X % p
        else:
            prod = np.empty_like(X)
            prod[..., 0] = c[..., 0] * X[..., 0] % p
            if self.m1 > 1:
                prod[..., 1:] = (c[..., :1] * X[..., 1:] + X[..., :1] * c[..., 1:]) % p
        acc = np.zeros((self.P.shape[0], self.E, self.m1), dtype=np.int64)
        if len(prod):
            acc[self.tpu] = np.add.reduceat(prod, self.tps, axis=0)
        self.P[:, k] = acc % p

    def flow(self, meter=None, weight=1):
        """Compute the Taylor coefficients of the live states up to the order; False at a pole, CapError past the
        cap."""
        S, p, live = self.S, self.p, np.array(self.live, dtype=np.int64)
        nl, k0 = len(self.live), self.done
        dx = np.zeros((nl, self.order + 1, self.E, self.m1), dtype=np.int64)
        dx[:, :k0] = S[live, :k0] * np.arange(k0, dtype=np.int64)[None, :, None, None] % p
        for k in range(k0, self.order):
            if meter is not None and meter.spend(weight * (self.products(k) + k * nl)):
                raise CapError()
            work.charge(self.E * self.m1 * (self.products(k) + k * nl))
            if k:
                dx[:, k] = S[live, k] * k % p
            self.step(k)
            if not nl:
                continue
            N, D = self.P[0 : self.nf : 2], self.P[1 : self.nf : 2]
            num = N[:, k]
            if k:
                num = (num - self._conv(D[:, 1 : k + 1], dx[:, k:0:-1])) % p
            x = self._div(num, D[:, 0] * (k + 1) % p)
            if x is None:
                return False
            S[live, k + 1] = x
        self.done = self.order
        return True

    def outputs(self):
        """Per observable the Taylor coefficients as duals, None at a pole."""
        self.step(self.order)
        p, n = self.p, self.order + 1
        M, Q = self.P[self.nf :: 2], self.P[self.nf + 1 :: 2]
        y = np.zeros_like(M)
        k0 = 0 if self.y is None else self.y.shape[1]
        if k0:
            y[:, :k0] = self.y
        for k in range(k0, n):
            num = M[:, k]
            if k:
                num = (num - self._conv(Q[:, 1 : k + 1], y[:, k - 1 :: -1][:, :k])) % p
            x = self._div(num, Q[:, 0])
            if x is None:
                return None
            y[:, k] = x
        self.y = y
        return [[[self._dual(c) for c in r] for r in ys] for ys in y]

    def _conv(self, A, B):
        """Per row n the sum over j of A[n, j] B[n, j] modulo p, as series in eps."""
        if self.E == 1:
            return self._conv1(A[:, :, 0], B[:, :, 0])[:, None]
        out = np.zeros((A.shape[0], self.E, self.m1), dtype=np.int64)
        for e in range(self.E):
            for i in range(e + 1):
                out[:, e] = (out[:, e] + self._conv1(A[:, :, i], B[:, :, e - i])) % self.p
        return out

    def _conv1(self, A, B):
        if self.batch:
            return (A * B % self.p).sum(axis=1) % self.p
        return _dconv(A, B, self.p)

    def _mul1(self, a, b):
        """The duals a b modulo p row by row."""
        p = self.p
        if self.batch:
            return a * b % p
        out = np.empty_like(a)
        out[:, 0] = a[:, 0] * b[:, 0] % p
        if self.m1 > 1:
            out[:, 1:] = (a[:, :1] * b[:, 1:] + a[:, 1:] * b[:, :1]) % p
        return out

    def _div(self, a, b):
        """a / b modulo p row by row as series in eps; None where a value of b at eps = 0 is zero."""
        q = np.zeros_like(a)
        for e in range(self.E):
            t = a[:, e]
            for i in range(1, e + 1):
                t = (t - self._mul1(b[:, i], q[:, e - i])) % self.p
            x = self._div1(t, b[:, 0])
            if x is None:
                return None
            q[:, e] = x
        return q

    def _div1(self, a, b):
        if not self.batch:
            return _ddiv(a, b, self.p)
        zero = (b == 0).any(axis=0)
        if zero.all():
            return None
        if zero.any():
            raise _MixedZeroError()
        return a * _vinv(b, self.p) % self.p

    def _dual(self, r):
        if self.batch:
            return _Vec(r.copy(), self.p)
        return _Dual._make(int(r[0]), r[1:].copy() if self.m1 > 1 else None, self.p)

    def states(self, xs):
        """Write the series of the live states back into xs as duals."""
        p = self.p
        for i in self.live:
            if self.E > 1:
                xs[i][1:] = [_Eps([self._dual(c) for c in r]) for r in self.S[i, 1:]]
            elif self.m1 == 1 and not self.batch:
                xs[i][1:] = [_Dual._make(v, None, p) for v in self.S[i, 1:, 0, 0].tolist()]
            else:
                xs[i][1:] = [self._dual(r[0]) for r in self.S[i, 1:]]


def _exact(one):
    """Whether the arithmetic of one is exact: numbers modulo p or rationals, also as series in eps."""
    return isinstance(one.c[0] if isinstance(one, _Eps) else one, (_Dual, _Vec, Fraction))


def _flow(F, xs, params, order, one, zero, skip=(), meter=None, weight=1, given=None):
    """Compute the Taylor coefficients xs[i][k + 1] from coefficient k of D(x) x' = N(x), with D nonzero at the start;
    False at a pole. `skip` contains the states with a known series, `given` {(i, k): value} the prescribed
    coefficients. For coefficient k, `weight` times the number of products of series coefficients is charged to `meter`;
    CapError past the cap."""
    if not _exact(one):
        return _flow_bounds(F, xs, params, order, one, zero, skip, meter, weight, given)
    live = [i for i in range(len(F)) if i not in skip]
    jets = _Jets([P for i in live for P in F[i]], xs, params, one, zero)
    # dx[i][r] = r xs[i][r], the coefficients of the derivative
    dx = {i: [zero] for i in live}
    for k in range(order):
        if meter is not None and meter.spend(weight * (jets.products(k) + k * len(live))):
            raise CapError()
        if k:
            for i in live:
                dx[i].append(xs[i][k] * k)
        jets.step(k)
        for r, i in enumerate(live):
            nser, dser = jets.vals[2 * r], jets.vals[2 * r + 1]
            if _lead(dser[0]) == 0:
                return False
            rest = _conv(dser, dx[i], 1, k, k + 1, zero)
            xs[i][k + 1] = (nser[k] - rest) / ((k + 1) * dser[0])
            if given and (i, k + 1) in given:
                xs[i][k + 1] = given[(i, k + 1)]
    return True


def _flow_bounds(F, xs, params, order, one, zero, skip, meter, weight, given):
    """_flow() with the order of operations of _ser_poly(), for an arithmetic of degree bounds."""
    size = sum(len(N) + len(D) for N, D in F) * weight
    for k in range(order):
        if meter is not None and meter.spend(size * (k + 1) ** 2):
            raise CapError()
        for i, (N, D) in enumerate(F):
            if i in skip:
                continue
            nser = _ser_poly(N, xs, params, k, one, zero)
            dser = _ser_poly(D, xs, params, k, one, zero)
            if _lead(dser[0]) == 0:
                return False
            rest = sum((dser[l] * (k + 1 - l) * xs[i][k + 1 - l] for l in range(1, k + 1)), zero)
            xs[i][k + 1] = (nser[k] - rest) / ((k + 1) * dser[0])
            if given and (i, k + 1) in given:
                xs[i][k + 1] = given[(i, k + 1)]
    return True


def _value(P, xs, params, one, zero):
    """The value of a polynomial {exponents: coefficient} in states and parameters at the values xs of the states."""
    return _ser_poly(P, [[x] for x in xs], params, 0, one, zero)[0]


def _grad(x, m):
    """The gradient of a dual as an array of length m."""
    return np.zeros(m, dtype=np.int64) if x.g is None else x.g


class _Basis:
    """Rows modulo p in reduced echelon form; a row is independent where the reduced row is nonzero."""

    def __init__(self, m, p):
        self.p, self.m = p, m
        self.dt = np.int64 if p < _P31 else object
        self.B = np.zeros((0, m), dtype=self.dt)
        self.piv = []

    @property
    def rank(self):
        return len(self.piv)

    def add(self, row):
        """Whether the row increases the rank; if so, it is added to the basis."""
        p = self.p
        r = np.asarray(row, dtype=self.dt) % p
        if self.piv:
            r = (r - _dotp(r[self.piv], self.B, p)) % p
        nz = np.flatnonzero(r)
        if not len(nz):
            return False
        c = int(nz[0])
        r = r * pow(int(r[c]), -1, p) % p
        if self.piv:
            self.B = (self.B - self.B[:, c : c + 1] * r) % p
        self.B = np.vstack([self.B, r])
        self.piv.append(c)
        return True


class Series:
    """The model in prolonged form, as in SIAN: the derivatives of the states at the start of each segment are unknowns,
    related by the coefficients of D(x) x' = N(x) and E(x) y = M(x) as power series in t.

    `parts` contains one entry per condition, with shared coordinates: {"segments": [...]}, the first segment {"f", "g",
    "ic", "t", "label"}, each later one {"f", "g", "events", "t", "label"} with the events at the start time t ({"var",
    "method", "value"}, where the values refer to the states before the events). After an event every coefficient is a
    power series in the formal variable eps, each gap being eps times the given gap (docs/method/conditions.rst,
    "Conditions and events"). A segment whose start time depends on coordinates is expanded at the start of the
    condition, so that the series depends on the time of the event."""

    # the Taylor series of jacobian() spend on `meter`; `capped` holds the order not formed within the cap
    meter = capped = None
    _cap_hit = _growing = False
    # {(state, k): value} Taylor coefficients of the first condition taken as given in _outputs()
    given = None

    def __init__(self, parts, coords, positive=True):
        self.coords = list(coords)
        self.positive = positive
        cs = [spy.Symbol(c) for c in self.coords]
        self.cs = cs
        segs = [seg for part in parts for seg in part["segments"]]
        texts = []
        for seg in segs:
            texts += (
                list(seg["f"].values())
                + list(seg["g"].values())
                + [v for v in (seg.get("ic") or {}).values() if v is not None]
                + [seg.get("on") or "0"]
            )
            texts += [e["value"] for e in seg.get("events") or []] + [seg.get("t") or "0"]
        allsyms = set().union(*[model_sympify(str(e)).free_symbols for e in texts])
        states = {spy.Symbol(x) for seg in segs for x in seg["f"]}
        self.params = [c for c in cs if c not in states]
        rng = session.current().rng("discrete known", tuple(self.coords))
        # a symbol that is neither a state nor a coordinate is known: one value in a point and in the solutions
        self.known = {x: spy.Integer(rng.randint(2, 9)) for x in sorted(allsyms - states - set(cs), key=str)}
        # the states whose start is neither given nor a coordinate, taken at a drawn number
        self.drawn_starts = []
        self.parts = [self._part(part, rng) for part in parts]
        self.labels = [lab for part in self.parts for seg in part["segs"] for lab in seg["labels"]]
        # the rows of the copies with a free start: their values at sigma(theta) need the image of the start
        self.free_rows = {
            k
            for k, (part, seg, _) in enumerate((p, s_, y) for p in self.parts for s_ in p["segs"] for y in s_["labels"])
            if part["segs"][0].get("free")
        }
        self.has_events = any(len(part["segs"]) > 1 for part in self.parts)
        # the jets of unknown inputs: free starts that are no coordinates, with values drawn or set (uinputs.py)
        self.inputs = [(pi, i) for pi, part in enumerate(self.parts) for i in part["segs"][0]["inputs"]]
        self.input_values = None
        self.raw_parts = parts
        self._kser, self._jac, self._orders, self._plans, self._jac_keep = {}, {}, {}, {}, {}
        # functions of the coordinates proven in the field of the outputs: equal at every point of the fiber; the
        # exponent of a free power of a state at 0 is equal on the domain
        self._pins, self._base_pins = [], []
        for pi, part in enumerate(self.parts):
            if part.get("spow") is not None:
                self._start_power(pi)

    @property
    def pins(self):
        return self._base_pins + [P for P in self._pins if P not in self._base_pins]

    @pins.setter
    def pins(self, value):
        self._pins = list(value)

    @property
    def start_powers(self):
        """The description of each free power of a state at 0, one per part that has one (docs/method/global.rst)."""
        return [part["spow"] for part in self.parts if part.get("spow") is not None]

    def _start_power(self, pi):
        part = self.parts[pi]
        sp, seg = part["spow"], part["segs"][0]
        v, vy = startpow.valuations(seg["F"], seg["G"], len(part["st"]), sp["N"], part["known"])
        if v[sp["base"]] is not None and v[sp["base"]] < sp["k"]:
            raise ValueError(
                f"discrete(): {sp['state']}^{sp['alpha']} enters the dynamics of {sp['state']} below "
                f"the order {sp['k']} of {sp['state']}"
            )
        sp["v"], sp["vy"] = v, vy
        a = self.cs[sp["alpha_index"]]
        if not is_positive(a, self.positive):
            raise ValueError(f"discrete() needs the exponent {a} of a power of a state at 0 declared positive")
        sp["proof"] = startpow.proof(self, pi, self.positive)
        self._base_pins.append((_dict(a, self.cs), _dict(spy.Integer(1), self.cs)))

    def _part(self, part, rng):
        st = [spy.Symbol(x) for x in part["segments"][0]["f"]]
        gens = st + self.params
        cs = self.cs

        kkey = (tuple(map(str, gens)), tuple(sorted((str(k), str(v)) for k, v in self.known.items())))
        rings = {}

        def ring(syms):
            # the sparse ring of the generators of this part, looked up once
            if id(syms) not in rings:
                rings[id(syms)] = _sparse_ring(tuple(syms)) if syms else None
            return rings[id(syms)]

        def frac(e):
            key = (str(e), kkey)
            got = _FRACS.get(key)
            if got is None:
                if len(_FRACS) > _FRACS_MOST:
                    _FRACS.clear()
                num, den = spy.fraction(spy.cancel(spy.together(model_sympify(str(e)).xreplace(self.known))))
                got = _FRACS[key] = (_dict(num, gens, ring(gens)), _dict(den, gens, ring(gens)))
            return dict(got[0]), dict(got[1])

        def poly(text):
            e = spy.cancel(model_sympify(str(text)).xreplace(self.known))
            num, den = spy.fraction(e)
            if not den.is_number or (num.free_symbols - set(cs)):
                raise ValueError(f"discrete() needs event times polynomial in the coordinates, not {e}")
            return e

        t0 = poly(part["segments"][0].get("t", "0"))
        # each segment is expanded at the segment start, or, where the start holds coordinates, at the start of the
        # condition: there the series of a later start tells the time of the event
        anchor = t0
        out = {"st": st, "segs": []}
        for j, seg in enumerate(part["segments"]):
            if list(seg["f"]) != [str(x) for x in st]:
                raise ValueError("discrete(): the segments of a condition have other states")
            s = {
                "F": [frac(seg["f"][str(x)]) for x in st],
                "G": [frac(v) for v in seg["g"].values()],
                "labels": [f"{seg.get('label', '')}{y}" for y in seg["g"]],
            }
            if j == 0:
                # the start of each state: a coordinate, a number, or a rational function of the coordinates; without
                # initial values (a copy switched into a regime) every state starts free, a number at the point
                # and a separate variable in the fiber
                jets = set(seg.get("inputs") or ())
                free = seg["ic"] is None or None in [v for k, v in seg["ic"].items() if k not in jets]
                X0 = {k: model_sympify(str(v)) for k, v in (seg["ic"] or {}).items() if v is not None}
                s["x0"], s["free"], s["inputs"] = [], {}, {}
                for i, x in enumerate(st):
                    if str(x) in jets:
                        s["inputs"][i] = spy.Integer(rng.randint(2, 9))
                        s["x0"].append((None, None, None))
                        continue
                    if seg["ic"] is None or (str(x) in seg["ic"] and seg["ic"][str(x)] is None):
                        s["free"][i] = spy.Integer(rng.randint(2, 9))
                        s["x0"].append((None, None, None))
                        continue
                    v = spy.sympify(X0.get(str(x), x)).xreplace(self.known)
                    if x not in cs and v == x:
                        v = spy.Integer(rng.randint(2, 9))
                        self.drawn_starts.append(x)
                    s["x0"].append((v, *_start_fraction(v, cs, ring(cs))))
                # a copy switched into a regime starts on the surface it crosses: q(z, theta) = 0, solved at the point
                # for a state in which q is linear
                s["on"] = None
                if free and seg.get("on") is not None:
                    N, D = frac(seg["on"])
                    ns = len(st)
                    lin = [
                        i
                        for i in range(ns)
                        if max(m[i] for m in N) == 1
                        and all(not any(m[:i] + m[i + 1 : ns]) or m[i] == 0 for m in N if m[i] == 1)
                    ]
                    lin = lin or [i for i in range(ns) if max(m[i] for m in N) == 1]
                    if not lin:
                        raise ValueError(f"discrete() needs the switching surface {seg['on']} = 0 linear in a state")
                    i = lin[0]

                    def drop(m, i=i):
                        return m[:i] + (0,) + m[i + 1 :]

                    s["on"] = (
                        i,
                        {drop(m): c for m, c in N.items() if m[i] == 1},
                        {m: c for m, c in N.items() if m[i] == 0},
                        N,
                        D,
                    )
                # a state with a numeric start whose right-hand side reads only such states (the jets of a known
                # input, the clock) has a known series: it enters as numbers, not as unknowns
                ns, known = len(st), set()
                while True:
                    more = {
                        i
                        for i in range(ns)
                        if i not in known
                        and s["x0"][i][0] is not None
                        and s["x0"][i][0].is_number
                        and all(not e or j_ in known for P in s["F"][i] for m in P for j_, e in enumerate(m[:ns]))
                        and all(not any(m[ns:]) for P in s["F"][i] for m in P)
                    }
                    if not more:
                        break
                    known |= more
                out["known"] = known
            else:
                after = {}
                for e in seg["events"]:
                    x = spy.Symbol(e["var"])
                    v = model_sympify(str(e["value"]))
                    cur = after.get(x, x)
                    after[x] = v if e["method"] == "replace" else cur + v if e["method"] == "add" else cur * v
                s["event"] = {i: frac(after[x]) for i, x in enumerate(st) if x in after and after[x] != x}
                tj = poly(seg["t"])
                at = t0 if tj.free_symbols else tj
                # the gap from the expansion point before, and the start from the own expansion point
                s["dt"] = _dict(spy.expand(tj - anchor), cs, ring(cs))
                s["off"] = _dict(spy.expand(tj - at), cs, ring(cs)) if tj.free_symbols else None
                anchor = at
            out["segs"].append(s)
        if part.get("spow") is not None:
            out["spow"] = self._spow_part(part, out)
        return out

    def _spow_part(self, part, out):
        """The free power of a state at 0 of a part as indices: the state N of the normalized power, the base and
        the coordinate of the exponent."""
        sp = dict(part["spow"])
        names = [str(x) for x in out["st"]]
        if len(out["segs"]) > 1:
            raise ValueError("discrete() handles a free power of a state at 0 without events")
        sp["N"], sp["base"] = names.index(sp["N"]), names.index(sp["state"])
        a = spy.Symbol(sp["alpha"])
        if a not in self.params:
            raise ValueError(f"discrete() needs the exponent {a} of a power of a state at 0 as a coordinate")
        if out["segs"][0]["x0"][sp["base"]][0] != 0:
            raise ValueError(f"discrete(): {sp['state']} does not start at 0")
        sp["alpha_index"] = self.cs.index(a)
        out["known"] = out["known"] - {sp["N"]}
        return sp

    def _spow_jets(self, pi, order, kser):
        """{key: name} of the jets of a part with a free power of a state at 0: per state, index n and layer m >= 1
        those with n - k*m at least the valuation of the state, and the coefficients of Q likewise."""
        part = self.parts[pi]
        sp, seg = part["spow"], part["segs"][0]
        k, L, need = sp["k"], order // sp["k"] + 1, sp["need"]
        out = {}
        for i in range(len(part["st"])):
            if i in kser or i == sp["N"]:
                continue
            v = seg["x0"][i][0]
            lo = 0 if v is None or (not (v.is_Symbol and v in self.cs) and not v.is_number) else 1
            for n in range(lo, need[i] + 1):
                for m in range(L):
                    if m == 0 or (sp["v"][i] is not None and n >= 1 and n - k * m >= sp["v"][i]):
                        out[(pi, 0, i, n, m)] = f"si_j{pi}_0_{i}_{n}_{m}"
        # a term of Q of layer m >= 1 holds a term of the base of layer m or less over t^k
        w = None if sp["v"][sp["base"]] is None else sp["v"][sp["base"]] - k
        for q in range(1, need[sp["N"]] - k + 1):
            for m in range(L):
                if m == 0 or (w is not None and q - k * m >= w):
                    out[("q", pi, q, m)] = f"si_q{pi}_{q}_{m}"
        return out

    def _known_series(self, pi, order):
        """{state index: Taylor coefficients up to `order`} of the states of part `pi` with a known series."""
        key = (pi, order)
        if key not in self._kser:
            part = self.parts[pi]
            seg, known = part["segs"][0], part["known"]
            one, zero = Fraction(1), Fraction(0)

            def start(v):
                v = spy.Rational(v)
                return Fraction(int(v.p), int(v.q))

            xs = [
                [start(seg["x0"][i][0])] + [zero] * order if i in known else [zero] * (order + 1)
                for i in range(len(part["st"]))
            ]
            nop = [zero] * len(self.params)
            if not _flow(seg["F"], xs, nop, order, one, zero, skip=set(range(len(xs))) - set(known)):
                raise ZeroDivisionError("a known series has a pole at the start")
            self._kser[key] = {i: xs[i] for i in known}
        return self._kser[key]

    def _outputs(self, cvals, order, gap, one, zero, meter=None, weight=1, keep=None):
        """Per observable of each segment of each condition, the Taylor coefficients up to `order`, each as the
        coefficients in eps up to `gap` (one for the first segment), with the coordinates at `cvals` in the arithmetic
        of one and zero; None at a pole, CapError past the cap of `meter` (_flow()). `keep` {(part, segment):
        _DualSegment} contains the array series of an earlier call at the same values, which are extended instead of
        recomputed, and stores those of this call."""
        val = dict(zip(self.cs, cvals))
        params = [val[s] for s in self.params]
        out = []
        for pi, part in enumerate(self.parts):
            xs = None
            given = self.given if pi == 0 else None
            for j, seg in enumerate(part["segs"]):
                if j == 0:
                    kser = self._known_series(pi, order)
                    xs = []
                    for i, (_, num, den) in enumerate(seg["x0"]):
                        if i in kser:
                            xs.append([one * c for c in kser[i]])
                            continue
                        if i in seg["free"]:
                            v = seg["free"][i]
                            xs.append([one * Fraction(int(v.p), int(v.q))] + [zero] * order)
                            continue
                        if i in seg["inputs"]:
                            v = (self.input_values or {}).get((pi, i), seg["inputs"][i])
                            xs.append(
                                [one * (Fraction(int(v.p), int(v.q)) if isinstance(v, spy.Rational) else v)]
                                + [zero] * order
                            )
                            continue
                        d = _eval(den, cvals, zero)
                        if d == 0:
                            return None
                        xs.append([_eval(num, cvals, zero) / d] + [zero] * order)
                    for (i, k), v in (given or {}).items():
                        if k == 0:
                            xs[i][0] = v
                    if seg["on"] is not None:
                        i, A, B = seg["on"][:3]
                        start = [x[0] for x in xs]
                        a = _value(A, start, params, one, zero)
                        if a == 0:
                            return None
                        xs[i][0] = -_value(B, start, params, one, zero) / a
                    o, z = one, zero
                    sp = part.get("spow")
                    if sp is not None:
                        # the layers S^m of the free power of a state at 0, one per k orders
                        o, z = _Eps([one] + [zero] * (order // sp["k"])), _Eps([zero] * (order // sp["k"] + 1))
                        xs = [[o * c for c in x] for x in xs]
                        if not startpow.layered_flow(
                            seg["F"], xs, params, order, o, z, kser, sp, val[self.cs[sp["alpha_index"]]]
                        ):
                            return None
                else:
                    sp = None
                    o, z = _Eps([one] + [zero] * gap), _Eps([zero] * (gap + 1))
                    dt = _eval(seg["dt"], cvals, zero)
                    pre = [_at_gap(x, dt, gap, one, zero) for x in xs]
                    w0 = list(pre)
                    for i, (N, D) in seg["event"].items():
                        d = _value(D, pre, params, o, z)
                        if _lead(d) == 0:
                            return None
                        w0[i] = _value(N, pre, params, o, z) / d
                    kser = {}
                    if seg["off"] is not None:
                        # the series at the event, one coefficient in eps longer per order, then at the anchor
                        n = order + gap
                        xs = [[w] + [z] * n for w in w0]
                        if not _flow(seg["F"], xs, params, n, o, z, meter=meter, weight=weight):
                            return None
                        off = _eval(seg["off"], cvals, zero)
                        xs = [_shift(x, -off, order, gap, one, zero) for x in xs]
                    else:
                        xs = [[w] + [z] * order for w in w0]
                dseg = None
                flat = j > 0 and seg["off"] is None and gap == 0
                later = j > 0 and seg["off"] is None
                if (later or (j == 0 and sp is None and not given)) and isinstance(one, (_Dual, _Vec)) and one.p < _P31:
                    # duals modulo p: the whole segment in arrays, where every value is a dual; a series in eps
                    # of degree 0 is the constant term, and of higher degree an axis of the arrays
                    try:
                        xd = [[_lead(v) for v in x] for x in xs] if flat else xs
                        live = set(range(len(xs))) - set(kser)
                        plans = self._plans.setdefault((pi, j), {})
                        dseg = (keep or {}).pop((pi, j), None)
                        if dseg is not None and dseg.order <= order and set(dseg.live) == live:
                            dseg.extend(order, xd)
                        else:
                            dseg = _DualSegment(seg["F"], seg["G"], xd, params, order, one, live, plans)
                        # the kept arrays stay within work.CAPS["series_keep"] entries
                        if keep is not None and sum(d.entries for d in keep.values()) + dseg.entries <= work.cap(
                            "series_keep"
                        ):
                            keep[(pi, j)] = dseg
                        xs = xd
                    except TypeError:
                        dseg = None
                if dseg is not None:
                    if not dseg.flow(meter, weight):
                        return None
                    dseg.states(xs)
                    if pi == 0 and j == 0:
                        self.states0 = xs
                    ys = dseg.outputs()
                    if ys is None:
                        return None
                    out += ys
                    continue
                if (
                    sp is None
                    and (j == 0 or seg["off"] is None)
                    and not _flow(seg["F"], xs, params, order, o, z, kser, meter, weight, given if j == 0 else None)
                ):
                    return None
                if pi == 0 and j == 0:
                    # the series of the states at the start of the first condition, for the exact count and the
                    # stage tower
                    self.states0 = xs
                for mser, eser in self._output_series(seg["G"], xs, params, order, o, z):
                    if _lead(eser[0]) == 0:
                        return None
                    y = []
                    for k in range(order + 1):
                        y.append((mser[k] - _conv(eser, y, 1, k, k, z)) / eser[0])
                    out.append([_coeffs(v) for v in y])
        return out

    @staticmethod
    def _output_series(G, xs, params, order, o, z):
        """Per observable the series of M and E up to `order` at the series xs."""
        if not _exact(o):
            for M, E in G:
                yield _ser_poly(M, xs, params, order, o, z), _ser_poly(E, xs, params, order, o, z)
            return
        jets = _Jets([P for ME in G for P in ME], xs, params, o, z)
        for k in range(order + 1):
            jets.step(k)
        for r in range(len(G)):
            yield jets.vals[2 * r], jets.vals[2 * r + 1]

    def numeric(self, point, order, gap=0, p=0):
        """The Taylor coefficients of the observables at `point` ({symbol: Rational}) up to `order` and `gap`, one
        list per observable and segment, as Fractions or, with p, as integers modulo p; None at a pole."""
        cv = [Fraction(int(spy.Rational(point[s]).p), int(spy.Rational(point[s]).q)) for s in self.cs]
        try:
            if not p:
                return self._outputs(cv, order, gap, Fraction(1), Fraction(0))
            out = self._outputs([_Dual(0, [], p) + c for c in cv], order, gap, _Dual(1, [], p), _Dual(0, [], p))
        except ZeroDivisionError:
            return None
        return None if out is None else [[[x.v for x in ym] for ym in y] for y in out]

    def numeric_batch(self, points, order, gap=0, p=0):
        """numeric() modulo the prime p at each of `points`, lists of integers in the order of the coordinates,
        evaluated in passes over arrays of at most work.CAPS["batch_entries"] entries; a pass with a pole at some of the
        points only is split in halves."""
        if (
            not p
            or p >= _P31
            or self.given is not None
            or any(not isinstance(v, spy.Rational) for v in (self.input_values or {}).values())
        ):
            return [self.numeric(dict(zip(self.cs, v)), order, gap, p) for v in points]
        # array entries per point: the prefixes, polynomials and terms of the plans, and the series of the states
        plans = [pl for d in self._plans.values() for pl in d.values() if isinstance(pl, tuple)]
        rows = max((len(pl[0]) + pl[6] for pl in plans), default=0)
        terms = max((len(pl[5]) for pl in plans), default=0)
        states = sum(len(part["st"]) for part in self.parts)
        size = 3 * (rows + states) * (order + gap + 1) * (gap + 1) + 2 * terms
        step = max(1, int(work.CAPS["batch_entries"] // size))
        out = []
        for s in range(0, len(points), step):
            out += self._numeric_pass(points[s : s + step], order, gap, p)
        return out

    def _numeric_pass(self, points, order, gap, p):
        B = len(points)
        cv = [_Vec(np.array([int(v[i]) % p for v in points], dtype=np.int64), p) for i in range(len(self.cs))]
        one, zero = _Vec(np.ones(B, dtype=np.int64), p), _Vec(np.zeros(B, dtype=np.int64), p)
        had, keep = hasattr(self, "states0"), getattr(self, "states0", None)
        try:
            ys = self._outputs(cv, order, gap, one, zero)
        except ZeroDivisionError:
            ys = None
        except _MixedZeroError:
            ys = False
        finally:
            # the states of a batch are no series of one point
            if had:
                self.states0 = keep
            else:
                self.__dict__.pop("states0", None)
        if ys is False and B == 1:
            return [self.numeric(dict(zip(self.cs, points[0])), order, gap, p)]
        if ys is False:
            h = B // 2
            return self._numeric_pass(points[:h], order, gap, p) + self._numeric_pass(points[h:], order, gap, p)
        if ys is None:
            return [None] * B
        cols = [[np.stack([x.a for x in ym], axis=1).tolist() for ym in y] for y in ys]
        return [[[c[b] for c in y] for y in cols] for b in range(B)]

    def output_orders(self, cap, p, gap=0, seed=()):
        """Per observable the least order whose next Taylor coefficient does not increase the rank of the Jacobian in
        the coordinates, as in SIAN, at a random point modulo p, or, if the rank is then deficient, the last order that
        increases the rank; None if the rank remains below the number of coordinates up to `cap`. The gradients `seed`
        are added to the basis first."""
        key = (cap, p, gap, tuple(tuple(int(x) for x in row) for row in seed))
        if self.given is None and key in self._orders:
            out = self._orders[key]
            return None if out is None else list(out)
        self._cap_hit = False
        # the coefficients up to an order depend on none above it: the series grows by doubling up to `cap`
        n = min(cap, 8)
        self._growing = True
        try:
            while True:
                out = self._output_orders(n, p, gap, seed)
                if out != "short" or n >= cap:
                    break
                n = min(cap, 2 * n)
        finally:
            self._growing = False
            self._jac_keep.clear()
        out = None if out == "short" else out
        # a result at the cap of `meter` is not kept: a later meter may allow the series
        if self.given is None and not self._cap_hit:
            self._orders[key] = out
        return None if out is None else list(out)

    def jacobian(self, order, p, gap=0):
        """The output coefficients up to `order` at the random point of output_orders modulo p, as duals with the
        gradient over the coordinates; None at a pole, or if the series reaches the cap of `meter`, which is recorded in
        `capped`."""
        key = (p, gap)
        have = self._jac.get(key)
        if have is not None and have[0] >= order:
            return None if have[1] is None else [y[: order + 1] for y in have[1]]
        m = len(self.cs)
        cv = self._jac_point(p)
        one, zero = _Dual(1, [0] * m, p), _Dual(0, [0] * m, p)
        # within the doubling of output_orders() and rank_rows(), the array series of the order before grow in
        # place: kept only after a call that ends without a stop, and dropped when the doubling ends
        keep = self._jac_keep.pop(key, {}) if self.given is None and self._growing else None
        try:
            ys = self._outputs(cv, order, gap, one, zero, self.meter, m + 1, keep)
        except ZeroDivisionError:
            ys = None
        except CapError:
            # the series past the cap: no rows at this order, and none cached
            self.capped, self._cap_hit = order, True
            return None
        self._jac[key] = (order, ys)
        if ys is not None and keep is not None:
            self._jac_keep[key] = keep
        return ys

    def _jac_point(self, p):
        """The random point of jacobian() modulo p, each coordinate a dual with a unit gradient."""
        rng = session.current().rng("discrete orders", tuple(self.coords))
        m = len(self.cs)
        return [_Dual(rng.randint(2, p - 1), [int(i == j) for j in range(m)], p) for i in range(m)]

    def pin_values(self, p):
        """The pins num/den at the random point of jacobian() modulo p, as duals with the gradient over the
        coordinates; None at a pole."""
        cv = self._jac_point(p)
        zero = _Dual(0, [0] * len(self.cs), p)
        out = []
        for num, den in self.pins:
            d = _eval(den, cv, zero)
            if not d.v:
                return None
            out.append(_eval(num, cv, zero) / d)
        return out

    def rank_rows(self, cap, p, skip=(), pins=False):
        """The pairs (observable, order) of Taylor coefficients whose gradients in the coordinates are linearly
        independent at the random point of output_orders modulo the columns `skip`, as many as the other coordinates,
        lowest order first; None if fewer exist up to `cap`. With `pins`, the gradients of the pins precede them, each
        row of a pin denoted by ("pin", i)."""
        # the rows up to an order are the first rows up to any higher one: the series grows by doubling up to `cap`
        n = min(cap, 8)
        self._growing = True
        try:
            while True:
                out = self._rank_rows(n, p, skip, pins)
                if out is not None or n >= cap or self.jacobian(n, p, 0) is None:
                    return out
                n = min(cap, 2 * n)
        finally:
            self._growing = False
            self._jac_keep.clear()

    def _rank_rows(self, cap, p, skip, pins):
        ys = self.jacobian(cap, p, 0)
        if ys is None:
            return None
        m = len(self.cs)
        basis = _Basis(m, p)
        for c in skip:
            basis.add([int(i == c) for i in range(m)])
        out = []
        if basis.rank == m:
            return out
        rows = []
        if pins:
            pv = self.pin_values(p)
            if pv is None:
                return None
            # the pins of least degree first
            least = sorted(range(len(pv)), key=lambda i: _pin_degree(self.pins[i]))
            rows += [(("pin", i), pv[i]) for i in least]
        rows += [
            ((j, k), ys[j][k][0] if isinstance(ys[j][k], list) else ys[j][k])
            for k in range(cap + 1)
            for j in range(len(ys))
            if k < len(ys[j])
        ]
        for key, row in rows:
            if not basis.add(_grad(row, m)):
                continue
            out.append(key)
            if basis.rank == m:
                return out
        return None

    def pinned_orders(self, cap, p):
        """Per observable the least order at which the gradients of the pins and of the Taylor coefficients up to the
        orders attain the number of coordinates as rank, as output_orders() with the pins first in the basis; None if
        this rank is not attained up to `cap` or a pin has a pole at the point."""
        pv = self.pin_values(p)
        return None if pv is None else self.output_orders(cap, p, 0, [v.d for v in pv])

    def _output_orders(self, cap, p, gap, seed=()):
        m = len(self.cs)
        ys = self.jacobian(cap, p, gap)
        if ys is None:
            return None
        basis = _Basis(m, p)

        def adds(v):
            return basis.add(_grad(v, m))

        for row in seed:
            basis.add(row)
        orders = [0] * len(ys)
        active = list(range(len(ys)))
        for k in range(cap + 1):
            for j in list(active):
                if any([adds(v) for v in ys[j][k]]):
                    orders[j] = k
                elif k:
                    active.remove(j)
            if basis.rank == m or not active:
                break
        if basis.rank == m:
            return orders
        # an observable may add rank after an order that adds none (a state at rest moves later): each keeps the
        # last order that adds rank, until the rank is full
        basis = _Basis(m, p)
        for row in seed:
            basis.add(row)
        orders = [0] * len(ys)
        for k in range(cap + 1):
            for j in range(len(ys)):
                if any([adds(v) for v in ys[j][k]]):
                    orders[j] = k
            if basis.rank == m:
                return orders
        return "short"

    def _needs(self, pi, orders, order):
        """Per state of part `pi` the highest jet the observables at `orders` read, directly or through the
        equations of the jets they read; None for a part with events, a free power at the start or inputs."""
        part = self.parts[pi]
        if len(part["segs"]) > 1 or part.get("spow") is not None or self.inputs:
            return None
        seg = part["segs"][0]
        ns = len(part["st"])
        row0 = sum(len(s["labels"]) for p_ in self.parts[:pi] for s in p_["segs"])

        def states(*polys):
            return {i for P in polys for m in P for i in range(ns) if m[i]}

        need = [0] * ns
        for (M, E), n in zip(seg["G"], orders[row0 : row0 + len(seg["G"])]):
            for i in states(M, E):
                need[i] = max(need[i], n)
        reads = [states(N, D) for N, D in seg["F"]]
        changed = True
        while changed:
            changed = False
            for i in range(ns):
                for j in reads[i]:
                    if need[i] - 1 > need[j]:
                        need[j], changed = need[i] - 1, True
        return [min(n, order) for n in need]

    def _product_nodes(self, pi, orders, need):
        """{factors: order} of the product jets of part `pi`: every proper prefix of two or more factors of a monomial
        of three or more state factors, up to the highest order at which a right-hand side or an observable contains the
        monomial."""
        seg = self.parts[pi]["segs"][0]
        ns = len(self.parts[pi]["st"])
        row0 = sum(len(s["labels"]) for p_ in self.parts[:pi] for s in p_["segs"])
        uses = [(polys, need[i] - 1) for i, polys in enumerate(seg["F"]) if need[i] >= 1]
        uses += list(zip(seg["G"], orders[row0 : row0 + len(seg["G"])]))
        nodes = {}
        for polys, o in uses:
            for P in polys:
                for m in P:
                    fac = _factors(m[:ns])
                    for L in range(2, len(fac)):
                        nodes[fac[:L]] = max(nodes.get(fac[:L], 0), o)
        return nodes

    def _jet_names(self, orders, order, gap):
        """{key: name} of the jet variables of the prolonged model; sets the orders `need` of a free power of a state
        at 0."""
        jets = {}
        for pi, part in enumerate(self.parts):
            kser = self._known_series(pi, order)
            sp = part.get("spow")
            if sp is not None:
                row0 = sum(len(seg["labels"]) for part_ in self.parts[:pi] for seg in part_["segs"])
                seg = part["segs"][0]
                sp["need"] = startpow.needs(
                    seg["F"], seg["G"], len(part["st"]), sp, orders[row0 : row0 + len(seg["G"])], part["known"]
                )
                jets.update(self._spow_jets(pi, order, kser))
                continue
            need = self._needs(pi, orders, order) or [order] * len(part["st"])
            for j, seg in enumerate(part["segs"]):
                for i in range(len(part["st"])):
                    if j == 0:
                        if i in kser:
                            continue
                        v = seg["x0"][i][0]
                        lo = 0 if v is None or (not (v.is_Symbol and v in self.cs) and not v.is_number) else 1
                        for k in range(lo, need[i] + 1):
                            jets[(pi, j, i, k, 0)] = f"si_j{pi}_{j}_{i}_{k}"
                    else:
                        # the start after an event is a separate jet where the event divides by the states, and
                        # at an anchor before the event
                        ev = seg["event"].get(i)
                        lo = 0 if seg["off"] is not None or (ev is not None and any(any(m) for m in ev[1])) else 1
                        for k in range(lo, order + 1):
                            for m in range(gap + 1):
                                jets[(pi, j, i, k, m)] = f"si_j{pi}_{j}_{i}_{k}_{m}"
        return jets

    def prolonged(self, orders, gap=0):
        """(names, equations, outputs, sat) up to the order of each observable in `orders` and `gap`: the jet
        variables after the coordinates, the equations of the model, the starts and the events as {((variable,
        exponent), ...): Fraction} over coordinates and jets, the series (E, M) of each observable as E[l][a] and
        M[k][m] (Taylor coefficient, then coefficient in eps), and the factors that must not vanish."""
        order = max(orders)
        names = [str(c) for c in self.cs]
        jets = self._jet_names(orders, order, gap)
        # the jets of unknown inputs above those the outputs read at these orders start at zero
        zero_in = set()
        if self.inputs:
            from .uinputs import unread_jets

            zero_in = unread_jets(self, orders)
            jets = {key: v for key, v in jets.items() if (key[0], key[2]) not in zero_in or key[3] > 0}
        # product jets: a product of three or more state factors as a chain of products of two series
        nodes = {}
        for pi in range(len(self.parts)):
            need = self._needs(pi, orders, order)
            if need is not None:
                nodes[pi] = sorted(self._product_nodes(pi, orders, need).items(), key=lambda kv: (len(kv[0]), kv[0]))
                for idx, (_, o) in enumerate(nodes[pi]):
                    jets.update({("q", pi, idx, k): f"si_q{pi}_{idx}_{k}" for k in range(o + 1)})
        if len(names) + len(jets) > _FIBER_UNKNOWNS:
            raise FiberTooLargeError(len(names) + len(jets), "unknowns")
        R = flint.fmpq_mpoly_ctx.get(tuple(names + list(jets.values())), "degrevlex")
        gens = list(R.gens())
        g = dict(zip(names + list(jets.values()), gens))
        one_, zero_ = R.constant(1), R.from_dict({})
        cof = {c: g[c] for c in names}
        params = [g[str(p)] for p in self.params]
        pad = (0,) * len(jets)

        def in_ring(P):
            return (
                R.from_dict({mm + pad: flint.fmpq(c.numerator, c.denominator) for mm, c in P.items()}) if P else zero_
            )

        def number(v):
            v = spy.Rational(v)
            return R.constant(flint.fmpq(int(v.p), int(v.q)))

        eqs, outs = [], []
        sat = [cof[c] for c in names]

        size = [0]

        def add_eq(e):
            cs = _coeffs(e)
            eqs.extend(cs)
            # the equations past the limit of a count are not built further
            size[0] += sum(_terms(c) for c in cs)
            if size[0] > _fiber_terms():
                raise FiberTooLargeError(size[0])

        def add_sat(e):
            e = _lead(e)
            if not e.is_constant():
                sat.append(e)

        row = 0
        for pi, part in enumerate(self.parts):
            kser = self._known_series(pi, order)
            xs = None
            sp = part.get("spow")
            # the jets each state needs: the observables at `orders` determine the others by the equations alone
            need = self._needs(pi, orders, order) or [order] * len(part["st"])
            for j, seg in enumerate(part["segs"]):
                if j == 0:
                    xs = []
                    for i in range(len(part["st"])):
                        v, num, den = seg["x0"][i]
                        if i in kser:
                            xs.append([number(spy.Rational(c.numerator, c.denominator)) for c in kser[i]])
                            continue
                        if sp is not None and i == sp["N"]:
                            xs.append(None)
                            continue
                        if (pi, i) in zero_in:
                            a0 = zero_
                        elif v is None:
                            # a free start: a variable without an equation
                            a0 = g[jets[(pi, 0, i, 0, 0)]]
                        elif (pi, 0, i, 0, 0) in jets:
                            a0 = g[jets[(pi, 0, i, 0, 0)]]
                            # the start is a rational function of the coordinates; the jet variables follow them in R,
                            # and the denominator of the start joins the saturation
                            add_eq(in_ring(den) * a0 - in_ring(num))
                            add_sat(in_ring(den))
                        elif v.is_number:
                            a0 = number(v)
                        else:
                            a0 = cof[str(v)]
                        if sp is not None:
                            xs.append([a0] + [None] * order)
                            continue
                        xs.append([a0] + [g[jets[(pi, 0, i, k, 0)]] for k in range(1, need[i] + 1)])
                    if seg["on"] is not None:
                        N, D = seg["on"][3:]
                        start = [x[0] for x in xs]
                        add_eq(_value(N, start, params, one_, zero_))
                        add_sat(_value(D, start, params, one_, zero_))
                    o, z = one_, zero_
                else:
                    o, z = _Eps([one_] + [zero_] * gap), _Eps([zero_] * (gap + 1))
                    pre = [_at_gap(x, in_ring(seg["dt"]), gap, one_, zero_) for x in xs]
                    xs = []
                    for i in range(len(part["st"])):

                        def jet(k, i=i):
                            return _Eps([g[jets[(pi, j, i, k, m)]] for m in range(gap + 1)])

                        ws = [jet(k) for k in range(1, order + 1)]
                        w0 = pre[i]
                        if (pi, j, i, 0, 0) in jets:
                            w0 = jet(0)
                        # the state at the event: the series at the anchor where the start holds coordinates
                        at = _at_gap([w0] + ws, in_ring(seg["off"]), gap, one_, zero_) if seg["off"] is not None else w0
                        if i in seg["event"]:
                            N, D = seg["event"][i]
                            nv, dv = _value(N, pre, params, o, z), _value(D, pre, params, o, z)
                            if (pi, j, i, 0, 0) in jets:
                                add_eq(dv * at - nv)
                                add_sat(dv)
                            else:
                                c = next(iter(D.values()))
                                w0 = nv * number(spy.Rational(c.denominator, c.numerator))
                        elif seg["off"] is not None:
                            add_eq(at - pre[i])
                        xs.append([w0] + ws)
                if sp is not None:
                    # the layers of each index: jets where a term can be other than 0
                    L = order // sp["k"] + 1
                    o, z = _Eps([one_] + [zero_] * (L - 1)), _Eps([zero_] * L)

                    def layers(key):
                        return _Eps([g[jets[key + (m,)]] if key + (m,) in jets else zero_ for m in range(L)])

                    for i in range(len(xs)):
                        if i == sp["N"]:
                            xs[i] = [z] * (order + 1)
                        elif i in kser:
                            xs[i] = [o * c for c in xs[i]]
                        else:
                            xs[i] = [o * xs[i][0]] + [layers((pi, 0, i, k)) for k in range(1, order + 1)]
                    Q = [o] + [layers(("q", pi, q)) for q in range(1, sp["need"][sp["N"]] - sp["k"] + 1)]
                    startpow.layered_equations(
                        seg["F"],
                        xs,
                        params,
                        sp["need"],
                        o,
                        z,
                        kser,
                        sp,
                        cof[str(self.cs[sp["alpha_index"]])],
                        Q,
                        add_eq,
                        add_sat,
                        _fiber_terms(),
                    )
                pn = None
                if j == 0 and pi in nodes:
                    # each product jet is the product of a shorter one (or a state) and one state, order by order
                    pn = {}
                    for idx, (key, top) in enumerate(nodes[pi]):
                        A = pn[key[:-1]] if len(key) > 2 else xs[key[0]]
                        B = xs[key[-1]]
                        q = [g[jets[("q", pi, idx, k)]] for k in range(top + 1)]
                        for k in range(top + 1):
                            add_eq(q[k] - sum((A[l] * B[k - l] for l in range(k + 1)), z))
                        pn[key] = q
                for i, (N, D) in enumerate(seg["F"]):
                    if (j == 0 and i in kser) or sp is not None:
                        continue
                    top = need[i] if j == 0 else order
                    nser = _ser_poly(N, xs, params, top - 1, o, z, _fiber_terms(), pn) if top else []
                    dser = _ser_poly(D, xs, params, top - 1, o, z, _fiber_terms(), pn) if top else []
                    for k in range(top):
                        add_eq(sum((dser[l] * (k + 1 - l) * xs[i][k + 1 - l] for l in range(0, k + 1)), z) - nser[k])
                    add_sat(_ser_poly(D, xs, params, 0, o, z, _fiber_terms())[0])
                for M, E in seg["G"]:
                    n = orders[row]
                    row += 1
                    mser = _ser_poly(M, xs, params, n, o, z, _fiber_terms(), pn)
                    eser = _ser_poly(E, xs, params, n, o, z, _fiber_terms(), pn)
                    add_sat(eser[0])
                    outs.append(
                        (
                            [[_rsparse(c) for c in _coeffs(e)] for e in eser],
                            [[_rsparse(c) for c in _coeffs(m)] for m in mser],
                        )
                    )
        return list(jets.values()), [_rsparse(e) for e in eqs if e], outs, [_rsparse(f) for f in sat]


def _start_fraction(v, cs, R):
    """The start v of a state as coprime numerator and denominator {exponents: Fraction} in cs, cached."""
    key = ("start", str(v), tuple(map(str, cs)))
    got = _FRACS.get(key)
    if got is None:
        if len(_FRACS) > _FRACS_MOST:
            _FRACS.clear()
        num, den = spy.fraction(spy.together(v))
        if not cs or den.is_number:
            num, den = spy.fraction(spy.cancel(v))
            got = (_dict(num, cs, R), _dict(den, cs, R))
        else:
            ctx = flint.fmpq_mpoly_ctx.get(tuple(map(str, cs)), "degrevlex")
            N, D = (
                ctx.from_dict({m: flint.fmpq(c.numerator, c.denominator) for m, c in R.from_expr(e).terms()})
                for e in (num, den)
            )
            g = N.gcd(D)
            N, D = (
                {tuple(int(e) for e in m): Fraction(int(c.p), int(c.q)) for m, c in (P / g).to_dict().items()}
                for P in (N, D)
            )
            # integer coefficients without a common content, the leading coefficient of the denominator positive
            cs_ = list(N.values()) + list(D.values())
            scale = Fraction(math.lcm(*(c.denominator for c in cs_)), math.gcd(*(c.numerator for c in cs_)))
            if D[max(D, key=lambda m: (sum(m), m))] < 0:
                scale = -scale
            got = tuple({m: c * scale for m, c in P.items()} for P in (N, D))
        _FRACS[key] = got
    return dict(got[0]), dict(got[1])


def _dict(e, syms, ring=None):
    """A polynomial in `syms` as {exponents: Fraction}, computed in the sparse ring (`ring`, else the cached ring of
    `syms`), since the dense form recurses once per symbol and exceeds the recursion limit with the jets of known
    inputs."""
    if not syms:
        c = spy.Rational(spy.expand(e))
        return {(): Fraction(int(c.p), int(c.q))} if c else {}
    return _rdict((ring or _sparse_ring(tuple(syms))).from_expr(e))


_RINGS: dict = {}


def _sparse_ring(syms):
    """The sparse polynomial ring over Q in `syms`, cached."""
    R = _RINGS.get(syms)
    if R is None:
        R = _RINGS[syms] = spy.polys.rings.ring(syms, spy.QQ)[0]
    return R


def _rdict(P):
    """A ring element as {exponents: Fraction}."""
    return {tuple(int(e) for e in m): Fraction(int(c.numerator), int(c.denominator)) for m, c in P.terms()}


def _rsparse(P):
    """A FLINT polynomial as {((variable, exponent), ...): Fraction} in the order of the terms."""
    deg = P.degrees()
    act = [i for i, d in enumerate(deg) if d]
    work.charge(len(P) * len(act))
    if len(P) <= 1:
        # a single term has the degrees as exponents
        if not len(P):
            return {}
        c = P.coeffs()[0]
        return {tuple((i, int(deg[i])) for i in act): Fraction(int(c.numerator), int(c.denominator))}
    out = {}
    for k, c in enumerate(P.coeffs()):
        m = P.monomial(k)
        out[tuple((i, int(m[i])) for i in act if m[i])] = Fraction(int(c.numerator), int(c.denominator))
    return out


def _clear(P, p=0):
    """{exponents: integer} of a polynomial with Fraction coefficients, times the lcm of the denominators, mod p."""
    L = math.lcm(*[c.denominator for c in P.values()]) if P else 1
    out = {m: c.numerator * (L // c.denominator) for m, c in P.items()}
    if p:
        out = {m: c % p for m, c in out.items()}
    return {m: c for m, c in out.items() if c}


class Fiber:
    """The points of the prolonged model whose observables have the Taylor coefficients of a given point."""

    def __init__(self, series, orders, positive=True, gap=0, proj=None):
        self.series = series
        self.coords = list(series.coords)
        self.syms = [spy.Symbol(c) for c in self.coords]
        # the count modulo p is that of the distinct values of the first `proj` coordinates (all by default)
        self.proj = len(self.coords) if proj is None else int(proj)
        # one order per observable of each segment; a number is the same order for all
        self.orders = [int(orders)] * len(series.labels) if isinstance(orders, int) else [int(n) for n in orders]
        self.order = max(self.orders)
        # the coefficients in eps after an event; the state at the end of a gap needs the jets up to `gap`
        self.gap = min(int(gap), self.order) if series.has_events else 0
        self.positive = positive
        self.known = series.known
        self.names = [f"x{i}" for i in range(len(self.syms))]
        try:
            jets, static, outs, sat = series.prolonged(self.orders, self.gap)
        except FiberTooLargeError as exc:
            # a series past the limit: the equations have more terms, and no count is taken
            self.too_large, self.allnames, self.static, self.outs, self.sat = (
                _fiber_terms() + 1,
                list(self.names),
                [],
                [],
                [],
            )
            self.unknowns = exc.args[0] if exc.args[1:] == ("unknowns",) else None
            self.sep_mode = {}
            return
        self.allnames = self.names + jets
        # the monomials as (variable, exponent) pairs: the system has hundreds of variables and few terms
        self.static, self.outs = static, outs
        self.sat = []
        for f in (_clear(f) for f in sat):
            if f not in self.sat:
                self.sat.append(f)
        # per characteristic, whether msolve gets the separating form (decided at the first call)
        self.sep_mode = {}

    def pin_polys(self, point, p=0):
        """num(x) den(point) - den(x) num(point) per pin num/den of the series, in the sparse form of the system."""
        out = []
        for num, den in self.series.pins:
            x = [Fraction(str(point[s])) for s in self.syms]
            a, b = _eval(num, x), _eval(den, x)
            if p and (a.denominator % p == 0 or b.denominator % p == 0):
                continue
            P = {}
            for mm, c in num.items():
                P[mm] = P.get(mm, 0) + c * b
            for mm, c in den.items():
                P[mm] = P.get(mm, 0) - c * a
            P = {mm: Fraction(c) for mm, c in P.items() if c}
            out.append(_sparse(P))
        return out

    def values(self, point, p=0):
        """The Taylor coefficients of the observables at `point` ({symbol: Rational}), modulo p with p, None at a
        pole."""
        return self.series.numeric(point, self.order, self.gap, p)

    def system(self, point, p=0, eliminate=False, extra=()):
        """{"blocks", "fixed"}: the msolve input of the points with the coefficients of `point`, over Q (p = 0) or
        GF(p). Variables determined as numbers by a linear equation in one variable are substituted, and `fixed`
        contains the coordinates among them; the sparse polynomials `extra` are added to the equations. With
        `eliminate`, for a count only, variables that an equation a*v + b*m sets equal to a monomial m are substituted
        as well (_monomial_eliminate()). The remaining system is decomposed into blocks without a shared variable in an
        equation or a factor of the saturation, each {"names", "sep", "proj", "eqs"} with `sep` the coordinates of the
        block and `proj` those of the projection; the fiber is the product of the fibers of the blocks. None if the
        point has a pole or the system has no solution."""
        if getattr(self, "too_large", None):
            raise FiberTooLargeError(self.too_large)
        vals = self.values(point, p)
        if vals is None:
            return None
        polys = [_clear(P, p) for P in self.static]
        # coefficient k in t and m in eps of E(x) y = M(x), with y the values at the point
        for (E, M), b, n in zip(self.outs, vals, self.orders):
            for k in range(n + 1):
                for m in range(len(M[k])):
                    P = {mm: -c for mm, c in M[k][m].items()}
                    for l in range(k + 1):
                        for a in range(m + 1):
                            for mm, c in E[l][a].items():
                                P[mm] = P.get(mm, 0) + c * b[k - l][m - a]
                    polys.append(_clear({mm: c for mm, c in P.items() if c}, p))
        polys += [_clear(P, p) for P in self.pin_polys(point, p)] + [dict(P) for P in extra]
        polys = [P for P in polys if P]
        terms = sum(len(P) for P in polys)
        if eliminate and terms > _fiber_terms():
            self.too_large = max(terms, getattr(self, "too_large", 0))
            raise FiberTooLargeError(terms)
        sat = [{m: c % p if p else c for m, c in f.items()} for f in self.sat]
        red = _reduce(polys, sat, len(self.allnames), len(self.names), p)
        if red is None:
            return None
        polys, sat, fixed, gone = red
        if eliminate:
            # a coordinate outside the projection may leave for any monomial, as a jet does
            polys, sat, elim = _monomial_eliminate(polys, sat, getattr(self, "proj", len(self.names)), p)
            if any(list(P) == [()] for P in polys) or any(not f for f in sat):
                return None
            if elim:
                red = _reduce(polys, sat, len(self.allnames), len(self.names), p)
                if red is None:
                    return None
                polys, sat, fixed2, gone2 = red
                fixed, gone = {**fixed, **fixed2}, gone | gone2 | elim
        keep = [i for i in range(len(self.allnames)) if i not in fixed and i not in gone]
        # an unknown that is no coordinate and in no equation is free and leaves the count of the coordinates
        used = {v for P in polys + sat for mm in P for v, _ in mm}
        keep = [i for i in keep if i < len(self.names) or i in used]
        # blocks: the components of the variables joined by an equation or a factor of the saturation
        parent = {i: i for i in keep}

        def find(i):
            while parent[i] != i:
                parent[i] = parent[parent[i]]
                i = parent[i]
            return i

        for P in polys + sat:
            vs = sorted({v for mm in P for v, _ in mm})
            for a, b_ in zip(vs, vs[1:]):
                parent[find(a)] = find(b_)
        comp = {}
        for i in keep:
            comp.setdefault(find(i), []).append(i)
        m = len(self.names)
        blocks = []
        for idx in comp.values():
            loc = set(idx)
            bp = [P for P in polys if {v for mm in P for v, _ in mm} & loc]
            bs = [f for f in sat if {v for mm in f for v, _ in mm} & loc]
            blocks.append(_Block(self, p, idx=list(idx), polys=bp, sat=bs))
        return {"blocks": blocks, "fixed": {self.names[i]: v for i, v in fixed.items() if i < m}}

    def _ms_block(self, idx, polys, sat, p):
        """{"names", "sep", "proj", "eqs"}: the msolve input of the sparse equations `polys` in the variables `idx`,
        with the product of the factors `sat` inverted by si_w."""
        m = len(self.names)
        eqs = [_ms_sparse(_clear(P, p), self.allnames) for P in polys]
        fac = {(): 1}
        for f in sat:
            f = _clear(f, p)
            # the product has at most |fac| |f| terms; past the caps msolve would refuse the input
            if len(fac) * len(f) > work.cap("saturation_products") or len(fac) > work.cap("msolve_terms"):
                _failed(kind="saturation")
                raise FiberTooLargeError(len(fac) * len(f))
            fac = _smul(fac, f, p)
        # points where a coordinate or a denominator at the start vanishes do not count; msolve reads no
        # brackets, so si_w multiplies each term
        eqs.append(_ms_sparse(fac, self.allnames, "si_w") + "-1")
        proj = getattr(self, "proj", m)
        return {
            "names": [self.allnames[i] for i in idx],
            "sep": [self.names[i] for i in idx if i < m],
            "proj": [self.names[i] for i in idx if i < proj],
            "eqs": eqs,
        }


class _Block(dict):
    """A block of Fiber.system() whose msolve input of _ms_block() is computed on first access."""

    def __init__(self, fib, p, **kw):
        super().__init__(kw)
        self._fib, self._p = fib, p

    def __missing__(self, key):
        if key not in ("names", "sep", "proj", "eqs"):
            raise KeyError(key)
        self.update(self._fib._ms_block(self["idx"], self["polys"], self["sat"], self._p))
        return self[key]


def _monomial_eliminate(polys, sat, m, p=0):
    """(polys, sat, gone): the sparse system after substituting v = -b/a m for each equation a*v + b*m with a monomial m
    free of v, in turn, over Q (p = 0) or GF(p). A coordinate (index below `m`) is eliminated only in favor of a
    monomial in coordinates: the remaining coordinates of a point then determine the eliminated one, and distinct points
    remain distinct in the remaining coordinates. The substitution maps monomials to monomials, so the number of terms
    of an equation does not increase."""
    polys, sat, gone = [dict(P) for P in polys], [dict(f) for f in sat], set()

    def div(a, b):
        return a * pow(b, -1, p) % p if p else Fraction(a) / b

    def subst(P, v, c, mono):
        out = {}
        for mm, k in P.items():
            e = dict(mm).get(v)
            if e:
                k = k * pow(c, e, p) % p if p else k * Fraction(c) ** e
                d = {w: f for w, f in mm if w != v}
                for w, f in mono:
                    d[w] = d.get(w, 0) + e * f
                mm = tuple(sorted(d.items()))
            out[mm] = (out.get(mm, 0) + k) % p if p else out.get(mm, 0) + k
        return {mm: k for mm, k in out.items() if k}

    def target(P):
        if len(P) != 2:
            return None
        for (mv, a), (mo, b) in (tuple(P.items()), tuple(P.items())[::-1]):
            if len(mv) == 1 and mv[0][1] == 1:
                v = mv[0][0]
                if all(w != v for w, _ in mo) and (v >= m or all(w < m for w, _ in mo)):
                    return v, div(-b, a), mo
        return None

    while True:
        hit = next((t for P in polys for t in [target(P)] if t is not None), None)
        if hit is None:
            break
        v, c, mono = hit
        gone.add(v)
        polys = [Q for Q in (subst(P, v, c, mono) for P in polys) if Q]
        sat = [subst(f, v, c, mono) for f in sat]
    polys = [_clear(P, p) if not p else P for P in polys]
    sat = [_clear(f, p) if not p else f for f in sat]
    return polys, sat, gone


def _sparse(P):
    """A polynomial {exponents: coefficient} with each monomial as (variable, exponent) pairs."""
    return {tuple((i, e) for i, e in enumerate(mm) if e): c for mm, c in P.items()}


def _smul(a, b, p):
    """The product of two sparse polynomials, modulo p unless p is 0."""
    out = {}
    for ma, ca in a.items():
        for mb, cb in b.items():
            d = dict(ma)
            for v, e in mb:
                d[v] = d.get(v, 0) + e
            mm = tuple(sorted(d.items()))
            out[mm] = (out.get(mm, 0) + ca * cb) % p if p else out.get(mm, 0) + ca * cb
    return {mm: c for mm, c in out.items() if c}


def _ms_sparse(P, names, extra=None):
    """A sparse polynomial as msolve input, expanded, each term times `extra` if given."""
    out = []
    for mm, c in P.items():
        mono = "*".join(names[v] + (f"^{e}" if e > 1 else "") for v, e in mm)
        if extra:
            mono = f"{mono}*{extra}" if mono else extra
        out.append(f"{c}*{mono}" if mono else f"{c}")
    return "+".join(out).replace("+-", "-") or "0"


def _reduce(polys, sat, nv, m0, p):
    """(polys, sat, fixed, gone) of the sparse system after the reductions of symFiberReduce (cpp/kernel.cpp): the
    variables determined by an equation a*v + b are substituted in turn, and the jets from index m0 on that occur in no
    factor and in a single equation, there only as the monomial v, are removed together with this equation; None without
    a solution. Computed modulo p in C++, over Q in Python."""
    if p:
        return _reduce_mod(polys, sat, nv, m0, p)
    return _reduce_q(polys, sat, nv, m0)


def _encode(polys):
    start, coef, tstart, var, ex = [0], [], [0], [], []
    for P in polys:
        for mm, c in P.items():
            coef.append(int(c))
            for v, e in mm:
                var.append(v)
                ex.append(e)
            tstart.append(len(var))
        start.append(len(coef))
    return tuple(np.asarray(x, dtype=np.int32) for x in (start, coef, tstart, var, ex))


def _decode(d):
    start, coef, tstart, var, ex = (list(map(int, d[k])) for k in ("start", "coef", "tstart", "var", "exp"))
    out = []
    for j in range(len(start) - 1):
        P = {}
        for t in range(start[j], start[j + 1]):
            P[tuple(zip(var[tstart[t] : tstart[t + 1]], ex[tstart[t] : tstart[t + 1]]))] = coef[t]
        out.append(P)
    return out


def _reduce_mod(polys, sat, nv, m0, p):
    out = _core.sym_fiber_reduce(_encode(polys), _encode(sat), nv, m0, float(p))
    if not out["ok"]:
        return None
    fixed = dict(zip(map(int, out["fixed_var"]), map(int, out["fixed_val"])))
    return _decode(out["polys"]), _decode(out["sat"]), fixed, set(map(int, out["gone"]))


def _reduce_q(polys, sat, nv, m0, p=0):
    """_reduce() in Python, over Q (p = 0) or GF(p)."""

    def div(a, b):
        return a * pow(b, -1, p) % p if p else Fraction(a) / b

    def subst(P, v, x):
        out, hit = {}, False
        for mm, c in P.items():
            e = dict(mm).get(v)
            if e:
                hit = True
                c = c * pow(x, e, p) % p if p else c * Fraction(x) ** e
                mm = tuple(t for t in mm if t[0] != v)
            out[mm] = (out.get(mm, 0) + c) % p if p else out.get(mm, 0) + c
        return {mm: c for mm, c in out.items() if c} if hit else P

    def linear_var(P):
        vs = {mm[0][0] for mm in P if mm}
        if len(vs) != 1 or any(mm and (len(mm) != 1 or mm[0][1] != 1) for mm in P):
            return None
        return vs.pop()

    polys, sat = [dict(P) for P in polys], [dict(f) for f in sat]
    alive = [bool(P) for P in polys]
    salive = [True] * len(sat)
    occ, socc = {}, {}
    for j, P in enumerate(polys):
        for v in {v for mm in P for v, _ in mm}:
            occ.setdefault(v, []).append(j)
    for j, f in enumerate(sat):
        for v in {v for mm in f for v, _ in mm}:
            socc.setdefault(v, []).append(j)
    fixed, queue = {}, list(range(len(polys)))
    while queue:
        j = queue.pop(0)
        if not alive[j]:
            continue
        v = linear_var(polys[j])
        if v is None or v in fixed:
            continue
        x = div(-polys[j].get((), 0), polys[j][((v, 1),)])
        fixed[v] = x
        for k in occ.get(v, ()):
            if not alive[k]:
                continue
            new = subst(polys[k], v, x)
            if new is polys[k]:
                continue
            polys[k] = new
            if not new:
                alive[k] = False
            elif list(new) == [()]:
                return None
            else:
                queue.append(k)
        for k in socc.get(v, ()):
            if not salive[k]:
                continue
            new = subst(sat[k], v, x)
            if new is sat[k]:
                continue
            sat[k] = new
            if not new:
                return None
            if list(new) == [()]:
                salive[k] = False
    if fixed:
        if any(a and list(P) == [()] for a, P in zip(alive, polys)):
            return None
        if any(a and not f for a, f in zip(salive, sat)):
            return None
        salive = [a and list(f) != [()] for a, f in zip(salive, sat)]
    polys = [P for a, P in zip(alive, polys) if a]
    sat = [f for a, f in zip(salive, sat) if a]
    insat = {v for f in sat for mm in f for v, _ in mm}
    count = {}
    for P in polys:
        for v in {v for mm in P for v, _ in mm}:
            count[v] = count.get(v, 0) + 1
    gone = set()
    while True:
        hit = None
        for j, P in enumerate(polys):
            for mm in P:
                if len(mm) == 1 and mm[0][1] == 1:
                    v = mm[0][0]
                    if (
                        v >= m0
                        and v not in insat
                        and count.get(v) == 1
                        and sum(1 for nn in P if any(w == v for w, _ in nn)) == 1
                    ):
                        hit = (j, v)
                        break
            if hit:
                break
        if hit is None:
            break
        j, v = hit
        gone.add(v)
        for w in {w for mm in polys[j] for w, _ in mm}:
            count[w] -= 1
        polys.pop(j)
    return polys, sat, fixed, gone


def _eval(P, x, zero=Fraction(0)):
    return sum((c * math.prod((xi**e for xi, e in zip(x, m) if e), start=zero + 1) for m, c in P.items()), zero)


# per thread, whether the last call of _msolve() ended at a cap, and at that on the primes of the lift to Q
_LAST_CALL = threading.local()


def lift_capped():
    """Whether the last call of msolve in this thread ended at the cap msolve_primes, which holds for every separating
    form of the same points."""
    return getattr(_LAST_CALL, "lifted", False)


def _msolve(names, p, eqs, flags, sep=()):
    """The parsed output of msolve on `eqs` in `names` + si_w over GF(p) (p = 0: Q), or None on failure or for a system
    past the caps of work.msolve_too_large(). With `sep`, a last variable si_t is defined as a linear form in these
    names with fixed coefficients. This form separates distinct points, which si_w need not do, so that msolve uses it
    for the parametrization without testing other forms."""
    flags = list(flags) + ["-t", str(msolve._MSOLVE_THREADS)]
    names = list(names) + ["si_w"]
    eqs = list(eqs)
    if sep:
        eqs.append("si_t" + "".join(f"-{3 + 2 * i}*{n}" for i, n in enumerate(sep)))
        names.append("si_t")
    _LAST_CALL.lifted = False
    if work.msolve_too_large(names, eqs):
        _failed(kind="size")
        return None
    with tempfile.TemporaryDirectory() as td:
        fi, fo = os.path.join(td, "in.ms"), os.path.join(td, "out.ms")
        with open(fi, "w") as fh:
            fh.write(",".join(names) + "\n" + str(p) + "\n" + ",\n".join(eqs) + "\n")
        r = work.run_msolve([msolve._msolve_binary(), "-f", fi, "-o", fo] + flags)
        _LAST_CALL.capped, _LAST_CALL.lifted = bool(r.capped), getattr(r, "lifted", False)
        txt = ""
        if os.path.exists(fo):
            with open(fo) as fh:
                txt = fh.read()
    if r.returncode != 0 or not txt.strip():
        _failed(r)
        return None
    txt = txt.strip().rstrip(":")
    out = parse_rational(txt) if p == 0 else ast.literal_eval(txt)
    if out and out[0] == 1:
        _failed(kind="dimension")
    return out


def parse_rational(txt):
    """msolve output over Q with every quotient of integers, a / 2^k or a / b, as an exact Fraction."""
    # a match starts only at the first digit of a number: otherwise each start inside a long integer scans the
    # rest of it, quadratic in the number of digits
    txt = re.sub(
        r"(?<!\d)(-?\d+)\s*/\s*(\d+)(?![\d^])",
        r"Fraction(\1, \2)",
        re.sub(r"(?<!\d)(-?\d+)\s*/\s*2\^(\d+)", r"Fraction(\1, 2**\2)", txt),
    )
    # the rational parametrization holds integers past the default limit of int()
    with _AllDigits():
        return eval(txt, {"Fraction": Fraction, "__builtins__": {}})


# ---- counts --------------------------------------------------------------------------------


def real_points(fib, point, precision=64):
    """The real points of the fiber of `point` as boxes [(lo, hi)] per coordinate, None on failure."""
    try:
        sysd = fib.system(point)
    except FiberTooLargeError:
        return None
    if sysd is None:
        return None
    per = []
    for block in sysd["blocks"]:
        for prec in (precision, 4 * precision, 16 * precision):
            data = _solve(fib, 0, block, ["-P", "0", "-p", str(prec)])
            if data is None or data[0] != 0:
                return None
            at = {n: i for i, n in enumerate(block["names"])}
            sols = [{n: tuple(sol[at[n]]) for n in block["sep"]} for sol in data[1][1]]
            # a box that straddles zero is refined
            if all(lo > 0 or hi < 0 for sol in sols for lo, hi in sol.values()):
                break
        per.append(sols)
    boxes = []
    for combo in itertools.product(*per):
        merged = {k: v for sol in combo for k, v in sol.items()}
        # a fixed coordinate takes the fixed value on every point
        boxes.append([(sysd["fixed"][n], sysd["fixed"][n]) if n in sysd["fixed"] else merged[n] for n in fib.names])
    return boxes


def in_domain(fib, box):
    """Whether the box of a real point lies in the declared domain: True, False or None (undecided)."""
    names, exprs = declared(fib.positive)
    for c, (lo, hi) in zip(fib.coords, box):
        if names is not None and c not in names:
            continue
        if hi < 0 or (lo <= 0 <= hi and hi - lo == 0):
            return False
        if lo <= 0:
            return None
    mid = {s: spy.Rational((lo + hi) / 2) for s, (lo, hi) in zip(fib.syms, box)}
    for h in exprs:
        v = spy.sympify(h).xreplace(mid).xreplace(fib.known)
        if not v.is_number:
            return None
        if v <= 0:
            return False
    return True


def _solve(fib, p, block, flags):
    """_msolve() on a block of Fiber.system(), with the separating form si_t only if the first call on the block fails
    without it: msolve may then test several forms if si_w does not separate the points, whereas the dense form
    increases the cost if si_w does."""
    try:
        names, eqs, sep = block["names"], block["eqs"], block["sep"]
    except FiberTooLargeError:
        return None
    key = (p == 0, tuple(names))
    mode = fib.sep_mode.get(key)
    if mode is not None or not sep:
        return _msolve(names, p, eqs, flags, sep if mode else ())
    plain = _msolve(names, p, eqs, flags)
    if plain is None and lift_capped():
        return None
    if plain is not None:
        fib.sep_mode[key] = False
        return plain
    with_sep = _msolve(names, p, eqs, flags, sep)
    fib.sep_mode[key] = with_sep is not None
    return with_sep


def complex_count(fib, point, p, exact=False, dims=None):
    """The number of points of the fiber over the algebraic closure of GF(p) with distinct projected coordinates, the
    product over the blocks (_staged_count()); None on failure or if there is no point. With `exact`, every block is
    counted as a whole by _gb_count(), and `dims` receives the dimension of the quotient of each block."""
    try:
        pt = {s: spy.Integer(_modp_rational(spy.Rational(v), p)) for s, v in point.items()}
        sysd = fib.system(pt, p, eliminate=True)
    except (ZeroDivisionError, FiberTooLargeError):
        return None
    if sysd is None:
        return None
    n = 1
    with work.shared_work():
        for block in sysd["blocks"]:
            try:
                if exact:
                    k = _gb_count(block["names"], p, block["eqs"], block["proj"], dims=dims)
                else:
                    k = _staged_count(fib, block["idx"], block["polys"], block["sat"], p)
            except FiberTooLargeError:
                return None
            if not k:
                return None
            n *= k
    return n


def _vars(P):
    return {v for mm in P for v, _ in mm}


def _first_stage(polys, idx):
    """The variables of a closed stage of the equations: a proper subset A of `idx` such that the equations in the
    variables of A alone match every variable of A, from the block triangular form of the incidence of equations and
    variables (Dulmage and Mendelsohn). The smallest such set that contains a cycle of the matching is returned, None if
    there is none."""
    adj = [sorted(_vars(P)) for P in polys]
    mv, me = {}, {}
    # a maximum matching by augmenting paths, iterative
    for e0 in range(len(adj)):
        stack, seen, path = [(e0, iter(adj[e0]))], set(), []
        while stack:
            e, it = stack[-1]
            v = next((w for w in it if w not in seen), None)
            if v is None:
                stack.pop()
                if path:
                    path.pop()
                continue
            seen.add(v)
            path.append((e, v))
            if v not in mv:
                for e2, v2 in path:
                    mv[v2], me[e2] = e2, v2
                break
            stack.append((mv[v], iter(adj[mv[v]])))
    if len(mv) < len(idx):
        return None
    # the variable of an equation depends on the other variables it reads; strongly connected parts by Tarjan
    succ = {v: [w for w in adj[e] if w != v] for v, e in mv.items()}
    order, low, stack, onst, comps = {}, {}, [], set(), []
    for root in idx:
        if root in order:
            continue
        work = [(root, iter(succ[root]))]
        order[root] = low[root] = len(order)
        stack.append(root)
        onst.add(root)
        while work:
            v, it = work[-1]
            w = next(it, None)
            if w is not None:
                if w not in order:
                    order[w] = low[w] = len(order)
                    stack.append(w)
                    onst.add(w)
                    work.append((w, iter(succ[w])))
                elif w in onst:
                    low[v] = min(low[v], order[w])
                continue
            work.pop()
            if work:
                low[work[-1][0]] = min(low[work[-1][0]], low[v])
            if low[v] == order[v]:
                c = []
                while True:
                    w = stack.pop()
                    onst.discard(w)
                    c.append(w)
                    if w == v:
                        break
                comps.append(c)
    best = None
    for c in comps:
        if len(c) < 2:
            continue
        clos, todo = set(c), list(c)
        while todo:
            for w in succ[todo.pop()]:
                if w not in clos:
                    clos.add(w)
                    todo.append(w)
        if len(clos) < len(idx) and (best is None or len(clos) < len(best)):
            best = clos
    return best


def _stage_points(fib, A, polys, sat, p, memo=False):
    """The points of the equations `polys` in the variables A over the algebraic closure of GF(p) (p = 0: of Q), as
    {variable: value}, from the rational parametrization of msolve; None if the parametrization fails, the saturation
    exceeds the caps or a point is not in GF(p) (in Q)."""
    idx = sorted(A)
    try:
        block = fib._ms_block(idx, polys, sat, p)
    except FiberTooLargeError:
        return None
    if not memo:
        return _stage_solve(fib, idx, block, p)
    # with `memo`, under one meter of work that only falls: msolve is deterministic, an input of the fiber is
    # solved once and a failure is not tried again
    seen = fib.__dict__.setdefault("_stage_memo", {})
    key = (p, tuple(block["names"]), tuple(block["eqs"]))
    if key not in seen:
        seen[key] = _stage_solve(fib, idx, block, p, True)
    return seen[key]


def _stage_solve(fib, idx, block, p, once=False):
    """_stage_points() on the msolve input `block` of the variables `idx`; `once` omits the second call after the F4 cap
    has been reached."""
    data = None
    for sep in ((), block["sep"]):
        _LAST_CALL.capped = False
        data = _msolve(block["names"], p, block["eqs"], ["-P", "1"], sep)
        if data is not None or lift_capped() or (once and _LAST_CALL.capped):
            break
    if data is None or data[0] == -1:
        return [] if data is not None else None
    if data[0] != 0:
        return None
    _, _, deg, vnames, lin, par = data[1]
    if deg <= 0 or par[0] != 1:
        return None
    at = {fib.allnames[i]: i for i in idx}
    if p:
        rur = {
            "elim": [int(c) % p for c in par[1][0][1]],
            "den": [int(c) % p for c in par[1][1][1]],
            "par": [[int(c) % p for c in q[0][1]] for q in par[1][2]],
            "lin": [int(c) % p for c in lin],
            "vnames": list(vnames),
        }
        elim = rur["elim"]
        # every distinct root of the eliminating polynomial is a point; all of them in GF(p), or none is used
        sq = len(elim) - len(_gcd_mod(elim, [(k * elim[k]) % p for k in range(1, len(elim))], p))
        pts = _fiber_points_block(rur, p)
        if len(pts) != sq:
            return None
        return [{at[n]: v for n, v in pt.items() if n in at} for pt in pts]
    return _rational_points(par, lin, list(vnames), at)


def _rational_points(par, lin, vnames, at):
    """The points of a rational parametrization of msolve over Q, each coordinate -q_j(t) / (c_j den(t)) at a root t of
    the eliminating polynomial, provided that every distinct root is rational; None otherwise."""
    T = spy.Symbol("t")
    elim = spy.Poly(list(reversed([int(c) for c in par[1][0][1]])), T)
    sq = spy.sqf_part(elim)
    if sq.degree() > _STAGE_ROOTS:
        return None
    roots = [-f.all_coeffs()[1] / spy.Integer(f.all_coeffs()[0]) for f, _ in spy.factor_list(sq)[1] if f.degree() == 1]
    if len(roots) != sq.degree():
        return None

    def ev(coeffs, x):
        acc = Fraction(0)
        for c in reversed(coeffs):
            acc = acc * x + int(c)
        return acc

    out = []
    for r in roots:
        t = Fraction(int(r.p), int(r.q))
        dv = ev(par[1][1][1], t)
        if dv == 0:
            return None
        vals = {vnames[j]: -ev(q[0][1], t) / (int(q[1]) * dv) for j, q in enumerate(par[1][2])}
        last = len(vnames) - 1
        vals[vnames[last]] = (t - sum(int(lin[j]) * vals[vnames[j]] for j in range(last))) / int(lin[last])
        out.append({at[n]: v for n, v in vals.items() if n in at})
    return out


def _staged_count(fib, idx, polys, sat, p):
    """The count of a block modulo p (p = 0: over Q), as _block_count(), computed stage by stage: the points of a closed
    stage (_first_stage()) are determined, each is substituted into the other equations, and the counts of the remaining
    systems are summed over the points. If a stage exists, the block is first counted as a whole within an eighth of the
    cap msolve_work of work.CAPS; without a stage, or if a stage fails, it is counted as a whole within the full cap."""
    m = len(fib.names)
    A = _first_stage(polys, idx)
    cap = work.cap("msolve_work")
    if A is not None:
        # the block at once first: what is left after a stage is often small
        with work.local_caps(msolve_work=cap / 8):
            k = _block_count(fib, idx, polys, sat, p)
        if k is not None:
            return k
        inA = [P for P in polys if _vars(P) <= A]
        satA = [f for f in sat if _vars(f) <= A]
        # over Q a stage first runs modulo a prime: rational points reduce to points in GF(p), so where the stage
        # has a point outside GF(p), the stage over Q is skipped
        if not p:
            with work.local_caps(msolve_work=cap / 16):
                if _stage_points(fib, A, inA, satA, PRIMES[0]) is None:
                    A = None
    if A is not None:
        pts = _stage_points(fib, A, inA, satA, p)
    if A is None or pts is None:
        return _block_count(fib, idx, polys, sat, p)
    rest = [P for P in polys if not _vars(P) <= A]
    srest = [f for f in sat if not _vars(f) <= A]
    others = [i for i in idx if i not in A]
    total = 0
    for pt in pts:
        lin = [{((v, 1),): 1, (): (-x) % p if p else -x} for v, x in pt.items()]
        red = _reduce(lin + rest, srest, len(fib.allnames), m, p)
        if red is None:
            continue
        rp, rs, fixed, gone = red
        keep = [i for i in others if i not in fixed and i not in gone]
        if not keep:
            total += 1
            continue
        used = set().union(*[_vars(P) for P in rp]) if rp else set()
        if set(keep) - used:
            # a variable left without an equation: no finite count
            return None
        n = 1
        for sub in _components(keep, rp, rs):
            k = _staged_count(
                fib, sub, [P for P in rp if _vars(P) & set(sub)], [f for f in rs if _vars(f) & set(sub)], p
            )
            if k is None:
                return None
            n *= k
        total += n
    return total


def _block_count(fib, idx, polys, sat, p):
    """The count of a block as a whole: _gb_count() modulo p; over Q (p = 0) the number of distinct projected values for
    a projection with few points, else the degree of the rational parametrization of msolve, an upper bound of the
    number of distinct points."""
    b = fib._ms_block(idx, polys, sat, p)
    if p:
        return _gb_count(b["names"], p, b["eqs"], b["proj"])
    data = _solve(fib, 0, b, ["-P", "1"])
    if data is None or data[0] not in (0, -1):
        return None
    if data[0] == -1:
        return 0
    deg = int(data[1][2])
    if (
        len(b["proj"]) < len(b["names"])
        and getattr(fib, "proj", len(fib.names)) < len(fib.names)
        and deg <= _PROJ_POINTS
    ):
        # the count of a projection: the distinct values of the projected coordinates on the points
        k = _projected_count(data, b["proj"])
        return deg if k is None else k
    return deg


def _projected_count(data, proj):
    """The number of distinct values of the variables `proj` on the points of a rational parametrization of msolve
    over Q: the dimension of the subalgebra they generate in Q[t]/(w), w the square-free eliminating polynomial, an
    algebra of the functions on the points. None where the parametrization has another form."""
    _, _, deg, vnames, lin, par = data[1]
    if deg <= 0 or par[0] != 1:
        return None
    if not proj:
        return 1
    T = spy.Symbol("t")

    def poly(cs):
        return spy.Poly(list(reversed([spy.Integer(int(c)) for c in cs])) or [0], T, domain="QQ")

    w = spy.Poly(spy.sqf_part(poly(par[1][0][1]).as_expr()), T, domain="QQ")
    n = w.degree()
    try:
        dinv = poly(par[1][1][1]).invert(w)
    except (spy.polys.polyerrors.NotInvertible, ZeroDivisionError):
        return None
    vals = {vnames[j]: (-poly(q[0][1]) * dinv * spy.Rational(1, int(q[1]))).rem(w) for j, q in enumerate(par[1][2])}
    last = len(vnames) - 1
    if vnames[last] in proj:
        rest = spy.Poly(T, T, domain="QQ")
        for j in range(last):
            rest = rest - vals[vnames[j]] * int(lin[j])
        vals[vnames[last]] = (rest * spy.Rational(1, int(lin[last]))).rem(w)
    gens = [vals[v] for v in proj if v in vals]

    def vec(P):
        c = P.all_coeffs()[::-1]
        return [Fraction(int(x.p), int(x.q)) for x in c] + [Fraction(0)] * (n - len(c))

    # a reduced echelon basis: each row is zero at the pivots of the others
    rows = {}

    def add(P):
        v = vec(P)
        for piv, r in rows.items():
            if v[piv]:
                f = v[piv]
                v = [a - f * b for a, b in zip(v, r)]
        piv = next((i for i, a in enumerate(v) if a), None)
        if piv is None:
            return False
        v = [a / v[piv] for a in v]
        for q, r in rows.items():
            if r[piv]:
                f = r[piv]
                rows[q] = [a - f * b for a, b in zip(r, v)]
        rows[piv] = v
        return True

    basis = [spy.Poly(1, T, domain="QQ")]
    add(basis[0])
    k = 0
    while k < len(basis):
        for g in gens:
            P = (basis[k] * g).rem(w)
            if add(P):
                basis.append(P)
        k += 1
    return len(basis)


def _components(keep, polys, sat):
    """The partition of the variables `keep` into the components connected by the equations and factors."""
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


# an integer literal, not a digit of a name
_INT = re.compile(r"(?<![A-Za-z_\d])\d+")


def _gb_count(names, p, eqs, sep=(), cap=5000, dims=None):
    """The number of points of the ideal of `eqs` in `names` + si_w over the algebraic closure of GF(p) with distinct
    values of the coordinates `sep`; None if it is not finite, the quotient exceeds `cap`, or on failure. It is computed
    from the reduced Gröbner basis of msolve: the standard monomials span the quotient, and the distinct eigenvalues of
    the multiplication by a random linear form in `sep` on the quotient are the distinct values of the form on the
    points. A block without coordinates counts as one point if it has any. `dims` receives the dimension of the
    quotient."""
    names = list(names) + ["si_w"]
    if work.msolve_too_large(names, eqs):
        _failed(kind="size")
        return None
    # the coefficients modulo p: msolve reads integers past the width of a C long wrongly on Windows
    eqs = [_INT.sub(lambda m: str(int(m.group()) % p), e) for e in eqs]
    with tempfile.TemporaryDirectory() as td:
        fi, fo = os.path.join(td, "in.ms"), os.path.join(td, "out.ms")
        with open(fi, "w") as fh:
            fh.write(",".join(names) + "\n" + str(p) + "\n" + ",\n".join(eqs) + "\n")
        r = work.run_msolve(
            [
                msolve._msolve_binary(),
                "-f",
                fi,
                "-o",
                fo,
                "-g",
                "2",
                "-t",
                str(msolve._MSOLVE_THREADS),
            ]
        )
        txt = ""
        if os.path.exists(fo):
            with open(fo) as fh:
                txt = fh.read()
    if r.returncode != 0:
        _failed(r)
        return None
    at = {n: i for i, n in enumerate(names)}
    body = "".join(line for line in txt.splitlines() if not line.startswith("#")).strip().rstrip(":").strip("[]")
    gb = [_gb_poly(t, at, p) for t in body.split(",") if t.strip()]
    if any(list(P) == [()] for P in gb):
        return 0
    lead = [next(iter(P)) for P in gb]
    basis = _standard_monomials([dict(m) for m in lead], len(names), cap)
    if basis is None:
        _failed(
            kind="dimension"
            if _standard_monomials([dict(m) for m in lead], len(names), 0, finite=True) is None
            else "quotient"
        )
        return None
    if dims is not None:
        dims.append(len(basis))
    if not any(n in at for n in sep):
        return 1 if basis else 0
    rng = session.current().rng("discrete form", tuple(names))
    form = {((at[n], 1),): rng.randint(1, p - 1) for n in sep if n in at}
    index = {m: k for k, m in enumerate(basis)}
    M = []
    for b in basis:
        row = [0] * len(basis)
        for m, c in _gb_normal(_smul(form, {b: 1}, p), gb, lead, p).items():
            row[index[m]] = (row[index[m]] + c) % p
        M.append(row)
    return _distinct_eigenvalues(M, p, rng)


def _gb_poly(text, at, p):
    """A polynomial of the msolve output, leading term first, as {sparse monomial: coefficient}."""
    out = {}
    for term in text.strip().split("+"):
        c, mono = 1, {}
        for f in term.split("*"):
            f = f.strip()
            v, _, k = f.partition("^")
            if v in at:
                mono[at[v]] = mono.get(at[v], 0) + int(k or 1)
            else:
                c = c * int(f) % p
        key = tuple(sorted(mono.items()))
        out[key] = (out.get(key, 0) + c) % p
    return {m: c for m, c in out.items() if c}


def _divides(a, b):
    """Whether the sparse monomial a divides b."""
    d = dict(b)
    return all(d.get(v, 0) >= e for v, e in a)


def _gb_normal(P, gb, lead, p):
    """The normal form of P by the reduced Gröbner basis `gb` with leading monomials `lead`, all monic."""
    out = {}
    P = dict(P)
    while P:
        m = max(P, key=lambda mm: (sum(e for _, e in mm), _revlex(mm)))
        c = P.pop(m)
        j = next((j for j, l in enumerate(lead) if _divides(l, m)), None)
        if j is None:
            out[m] = (out.get(m, 0) + c) % p
            continue
        q = dict(m)
        for v, e in lead[j]:
            q[v] -= e
        q = tuple((v, e) for v, e in sorted(q.items()) if e)
        for mm, cc in _smul({q: c}, gb[j], p).items():
            if mm == m:
                continue
            P[mm] = (P.get(mm, 0) - cc) % p
            if not P[mm]:
                del P[mm]
    return {m: c for m, c in out.items() if c}


def _revlex(mm):
    """A sort key that orders monomials of one degree by grevlex, the first variable largest."""
    return tuple(-e for _, e in sorted(mm, key=lambda t: -t[0])) if mm else ()


def _distinct_eigenvalues(M, p, rng):
    """The number of distinct eigenvalues of the matrix M over the algebraic closure of GF(p): the degree of the
    square-free part of the minimal polynomial of M on a random vector."""
    n = len(M)
    v = [rng.randint(0, p - 1) for _ in range(n)]
    krylov, rows, piv = [], [], []
    while True:
        w = list(v)
        coef = [0] * (len(rows) + 1)
        coef[len(rows)] = 1
        for r, c in zip(rows, piv):
            if w[c]:
                f = w[c]
                w = [(x - f * y) % p for x, y in zip(w, r[0])]
                coef = [(x - f * y) % p for x, y in zip(coef, r[1] + [0] * (len(coef) - len(r[1])))]
        c = next((k for k, x in enumerate(w) if x), None)
        if c is None:
            minpoly = coef
            break
        inv = pow(w[c], -1, p)
        rows.append(([x * inv % p for x in w], [x * inv % p for x in coef]))
        piv.append(c)
        krylov.append(v)
        v = [sum(v[i] * M[i][j] for i in range(n)) % p for j in range(n)]
    f = minpoly
    df = [(k * f[k]) % p for k in range(1, len(f))]
    g = _gcd_mod(f, df, p)
    return len(f) - len(g)


def _gcd_mod(a, b, p):
    """The monic gcd of two polynomials mod p, coefficients from the constant term up."""

    def trim(x):
        while x and not x[-1]:
            x = x[:-1]
        return x

    a, b = trim(list(a)), trim(list(b))
    while b:
        inv = pow(b[-1], -1, p)
        while len(a) >= len(b) and a:
            f = a[-1] * inv % p
            off = len(a) - len(b)
            a = trim([(x - f * (b[k - off] if k >= off else 0)) % p for k, x in enumerate(a)])
        a, b = b, a
    inv = pow(a[-1], -1, p)
    return [x * inv % p for x in a]


def _standard_monomials(lead, nv, cap, finite=False):
    """The monomials in nv variables that no monomial of `lead` ({variable: exponent}) divides, sparse; None if there
    are infinitely many or more than `cap`. With `finite`, [] if there are finitely many."""
    pure = {}
    for e in lead:
        if len(e) == 1:
            ((v, k),) = e.items()
            pure[v] = min(pure.get(v, k), k)
    if len(pure) < nv:
        return None
    if finite:
        return []
    free = [v for v in range(nv) if pure[v] > 1]
    lead = [e for e in lead if all(v in free for v in e)]
    seen, todo = {()}, [()]
    while todo:
        m = todo.pop()
        d = dict(m)
        for v in free:
            nxt = dict(d)
            nxt[v] = nxt.get(v, 0) + 1
            if any(all(nxt.get(u, 0) >= k for u, k in e.items()) for e in lead):
                continue
            key = tuple(sorted(nxt.items()))
            if key not in seen:
                seen.add(key)
                todo.append(key)
                if len(seen) > cap:
                    return None
    return sorted(seen)


def _boxes_of_maps(fib, pt, maps, check=True):
    """The points of the fiber at `pt` as exact boxes, namely the point and the images under `maps`; None if these
    points are not distinct or, with `check`, the coefficients at an image differ from those at the point."""
    try:
        imgs = [dict(pt)] + [{s: spy.Rational(sig.get(s, s).xreplace(pt)) for s in fib.syms} for sig in maps]
    except (ZeroDivisionError, TypeError):
        return None
    vals = [tuple(im[s] for s in fib.syms) for im in imgs]
    if len(set(vals)) != len(vals):
        return None
    if not check:
        return [[(v, v) for v in t] for t in vals]
    here = fib.values(pt)
    for im in imgs[1:]:
        there = fib.values(im)
        if (
            here is None
            or there is None
            or [r for k, r in enumerate(here) if k not in fib.series.free_rows]
            != [r for k, r in enumerate(there) if k not in fib.series.free_rows]
        ):
            return None
    return [[(v, v) for v in t] for t in vals]


def domain_point(fib, rng):
    """A random rational point with every declared coordinate positive."""
    return {s: spy.Rational(rng.randint(1, 60), rng.randint(1, 12)) for s in fib.syms}


# ---- the rational univariate representation over GF(p) -------------------------------------


def _rur(fib, point, p):
    """{"deg", "blocks", "fixed"} of the fiber of `point` (integers mod p), each block {"deg", "elim", "den", "par",
    "lin", "vnames"}; None on failure."""
    try:
        pt = {s: spy.Integer(_modp_rational(spy.Rational(v), p)) for s, v in point.items()}
    except ZeroDivisionError:
        return None
    try:
        sysd = fib.system(pt, p)
    except (ZeroDivisionError, FiberTooLargeError):
        return None
    if sysd is None:
        return None
    blocks = []
    for block in sysd["blocks"]:
        data = _solve(fib, p, block, ["-P", "1"])
        if data is None or data[0] != 0:
            return None
        _, _, deg, vnames, lin, par = data[1]
        if deg <= 0 or par[0] != 1:
            return None
        blocks.append(
            {
                "deg": int(deg),
                "elim": [int(c) % p for c in par[1][0][1]],
                "den": [int(c) % p for c in par[1][1][1]],
                "par": [[int(c) % p for c in q[0][1]] for q in par[1][2]],
                "lin": [int(c) % p for c in lin],
                "vnames": list(vnames),
            }
        )
    return {
        "deg": math.prod(b["deg"] for b in blocks),
        "blocks": blocks,
        "fixed": {n: int(v) % p for n, v in sysd["fixed"].items()},
    }


def _pmod(a, f, p):
    """a mod f over GF(p), lowest degree first."""
    a = list(a)
    n = len(f) - 1
    inv = pow(f[-1], p - 2, p)
    while len(a) - 1 >= n and any(a):
        if a[-1] == 0:
            a.pop()
            continue
        c = a[-1] * inv % p
        s = len(a) - 1 - n
        for i in range(n + 1):
            a[s + i] = (a[s + i] - c * f[i]) % p
        a.pop()
    return a + [0] * (n - len(a))


def _plain_mul(a, b, p):
    """The product of two polynomials over GF(p), lowest degree first."""
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] = (out[i + j] + x * y) % p
    return out


def _pmul(a, b, f, p):
    """a * b mod f over GF(p), lowest degree first."""
    return _pmod(_plain_mul(a, b, p), f, p)


def _pinv(a, f, p):
    """The inverse of a modulo f over GF(p), None if a is not invertible."""
    n = len(f) - 1
    # solve a * x = 1 in the n-dimensional algebra as a linear system
    M = np.zeros((n, n + 1), dtype=np.int64)
    e = [1] + [0] * (n - 1)
    for j in range(n):
        col = _pmul(a, e, f, p)
        M[:, j] = col
        e = [0] + e[:-1]
    M[0, n] = 1
    R = rref_modp(M, p)
    if R["rank"] < n or n in list(R["piv"]):
        return None
    x = [0] * n
    for r, c in enumerate(R["piv"]):
        x[int(c)] = int(R["R"][r, n])
    return x


def charpolys(rur, p, names=None):
    """{variable: coefficients c_0..c_{K-1} of the monic characteristic polynomial} over the fiber, the product of
    the fibers of the blocks: a variable of a block of k points has the polynomial over the block to the power
    K/k; a fixed coordinate c has (Z - c)^K. None on failure."""
    K = rur["deg"]
    out = {}
    for b in rur["blocks"]:
        cp = _charpolys_block(b, p, names)
        if cp is None:
            return None
        e = K // b["deg"]
        for nm, cs in cp.items():
            poly = [1]
            for _ in range(e):
                poly = _plain_mul(poly, cs + [1], p)
            out[nm] = poly[:K]
    for nm, c in rur.get("fixed", {}).items():
        out[nm] = [math.comb(K, j) * pow(-c, K - j, p) % p for j in range(K)]
    return out


def _charpolys_block(rur, p, names=None):
    """{variable: coefficients c_0..c_{k-1} of the monic characteristic polynomial} over the points of a block."""
    f, k = rur["elim"], rur["deg"]
    dinv = _pinv(rur["den"], f, p)
    if dinv is None:
        return None
    vn = rur["vnames"]
    elems = {}
    for j, q in enumerate(rur["par"]):
        elems[vn[j]] = [(-c) % p for c in _pmul(q, dinv, f, p)]
    # the last variable from the linear form t = sum lin_j x_j
    last = len(vn) - 1
    if rur["lin"][last] == 0:
        return None
    t = _pmod([0, 1], f, p)
    acc = list(t)
    for j in range(last):
        acc = [(a - rur["lin"][j] * b) % p for a, b in zip(acc, elems[vn[j]])]
    il = pow(rur["lin"][last], p - 2, p)
    elems[vn[last]] = [a * il % p for a in acc]
    out = {}
    for nm, el in elems.items():
        if names is not None and nm not in names:
            # the jets: the maps need the coordinates only
            continue
        # power sums tr(x^j) of multiplication by x, then Newton's identities
        basis = []
        e = [1] + [0] * (k - 1)
        for _ in range(k):
            basis.append(e)
            e = _pmul(e, [0, 1], f, p)
        M = np.array([_pmul(el, b, f, p) for b in basis], dtype=object).T
        P = np.identity(k, dtype=object)
        s = []
        for _ in range(k):
            P = np.array(
                [[sum(int(P[i, l]) * int(M[l, j]) for l in range(k)) % p for j in range(k)] for i in range(k)],
                dtype=object,
            )
            s.append(sum(int(P[i, i]) for i in range(k)) % p)
        e_ = [1]
        for m in range(1, k + 1):
            v = sum(((-1) ** (i - 1)) * e_[m - i] * s[i - 1] for i in range(1, m + 1)) % p
            e_.append(v * pow(m, p - 2, p) % p)
        # Z^k - e1 Z^(k-1) + e2 Z^(k-2) - ...
        out[nm] = [((-1) ** (k - j)) * e_[k - j] % p for j in range(k)]
    return out


def fiber_points(rur, p):
    """The points of the fiber with coordinates in GF(p), as {variable: value}: the products of the points of
    the blocks, with the fixed coordinates."""
    out = []
    for combo in itertools.product(*[_fiber_points_block(b, p) for b in rur["blocks"]]):
        pt = {k: v for d in combo for k, v in d.items()}
        pt.update(rur.get("fixed", {}))
        out.append(pt)
    return out


def _fiber_points_block(rur, p):
    """The points of a block with coordinates in GF(p), as {variable: value}."""
    vn, last = rur["vnames"], len(rur["vnames"]) - 1

    def ev(coeffs, x):
        acc = 0
        for c in reversed(coeffs):
            acc = (acc * x + c) % p
        return acc

    out = []
    for t in _gf_roots(list(reversed(rur["elim"])), p):
        dv = ev(rur["den"], t)
        if dv == 0:
            continue
        dinv = pow(dv, p - 2, p)
        vals = {vn[j]: (-ev(q, t)) * dinv % p for j, q in enumerate(rur["par"])}
        rest = (t - sum(rur["lin"][j] * vals[vn[j]] for j in range(last))) % p
        vals[vn[last]] = rest * pow(rur["lin"][last], p - 2, p) % p
        out.append(vals)
    return out


# ---- interpolation of the coefficients -------------------------------------------------------


class _Sampler:
    """Characteristic polynomials of the fiber at integer points, memoized per point and prime."""

    def __init__(self, fib, meter=None):
        self.fib, self.memo = fib, {}
        self.meter = meter or work.unlimited()
        self.rng = session.current().rng("discrete points", tuple(fib.coords))
        self.k = None
        self.pool, self.moved = [], {}
        self.checks = None

    def point(self):
        return tuple(self.rng.randint(2, 10**6) for _ in self.fib.syms)

    def points(self, n):
        """The first `n` points of one pool, shared by every coefficient."""
        while len(self.pool) < n:
            self.pool.append(self.point())
        return self.pool[:n]

    def moved_point(self, base, i):
        """`base` with coordinate i changed, the same for every coefficient."""
        if i not in self.moved:
            pt = list(base)
            pt[i] = self.rng.randint(2, 10**6)
            self.moved[i] = tuple(pt)
        return self.moved[i]

    def rur(self, pt, p):
        """The representation of the fiber at `pt` modulo p, None if the fiber there has a different size."""
        key = (pt, p)
        if key not in self.memo:
            if self.meter.spend():
                raise CapError()
            point = dict(zip(self.fib.syms, [spy.Integer(v) for v in pt]))
            rur = _rur(self.fib, point, p)
            if rur is not None and self.k is not None and rur["deg"] != self.k:
                rur = None
            self.memo[key] = [rur, None, None]
        return self.memo[key][0]

    def at(self, pt, p):
        """The characteristic polynomials of the coordinates over the fiber at `pt` modulo p."""
        rur = self.rur(pt, p)
        m = self.memo[(pt, p)]
        if rur is not None and m[1] is None:
            m[1] = charpolys(rur, p, set(self.fib.names)) or False
        return m[1] or None

    def points_of(self, pt, p):
        """The points of the fiber at `pt` with coordinates in GF(p)."""
        rur = self.rur(pt, p)
        m = self.memo[(pt, p)]
        if rur is not None and m[2] is None:
            m[2] = fiber_points(rur, p)
        return m[2] or []


def _monomials(nv, d):
    """The exponent tuples in `nv` variables of total degree at most d."""
    return [m for t in range(d + 1) for m in _exps(nv, t)]


def _exps(nv, t):
    """The exponent tuples in `nv` variables of total degree t."""
    if nv == 0:
        return [()] if t == 0 else []
    return [(a,) + r for a in range(t, -1, -1) for r in _exps(nv - 1, t - a)]


def _support(oracle, sam, base, p):
    """The coordinates on which the value of `oracle` depends, determined by changing one coordinate at a time."""
    v0 = oracle(base, p)
    if v0 is None:
        return None
    out = []
    for i in range(len(base)):
        v1 = oracle(sam.moved_point(base, i), p)
        if v1 is None:
            return None
        if v1 != v0:
            out.append(i)
    return out


def interpolate(oracle, sam, base, primes, cap=_DEG_CAP):
    """The rational function of the coordinates that interpolates the values `oracle(point, p)`; None if the degree
    exceeds `cap`."""
    sup = _support(oracle, sam, base, primes[0])
    if sup is None:
        return None
    syms = [sam.fib.syms[i] for i in sup]
    for d in range(cap + 1):
        mons = _monomials(len(sup), d)
        nu = 2 * len(mons)
        pts = sam.points(nu + 4)
        sols = []
        # one prime first, more only where the check at an independent prime fails
        for p in primes[:3]:
            rows = []
            for pt in pts:
                c = oracle(pt, p)
                if c is None:
                    continue
                vals = [math.prod(pow(pt[i] % p, e, p) for i, e in zip(sup, m)) % p for m in mons]
                rows.append(vals + [(-c * v) % p for v in vals])
            if len(rows) < nu + 2:
                break
            R = rref_modp(np.array(rows, dtype=np.int64), p)
            if nu - R["rank"] != 1:
                break
            free = [j for j in range(nu) if j not in set(int(x) for x in R["piv"])]
            vec = [0] * nu
            vec[free[0]] = 1
            for r, c in enumerate(R["piv"]):
                vec[int(c)] = (-int(R["R"][r, free[0]])) % p
            # the first nonzero coefficient of the denominator is one
            j0 = next((j for j in range(len(mons), nu) if vec[j]), None)
            if j0 is None:
                break
            inv = pow(vec[j0], p - 2, p)
            sols.append([x * inv % p for x in vec])
            r = _recon(sols, primes, mons, syms)
            if r is not None and _holds(oracle, sam, r, primes[-1]):
                return r
    return None


def _recon(sols, primes, mons, syms):
    """The rational function reconstructed from the coefficient vectors modulo the first primes; None without a bounded
    reconstruction."""
    rec = rat_recon(np.array(sols, dtype=np.int64).T, primes[: len(sols)])
    if any(dd == "0" for dd in rec["den"]):
        return None
    coef = [spy.Rational(int(n), int(dd)) for n, dd in zip(rec["num"], rec["den"])]
    num = sum((c * spy.Mul(*[s**e for s, e in zip(syms, m)]) for c, m in zip(coef[: len(mons)], mons)), spy.Integer(0))
    den = sum((c * spy.Mul(*[s**e for s, e in zip(syms, m)]) for c, m in zip(coef[len(mons) :], mons)), spy.Integer(0))
    return None if den == 0 else spy.cancel(num / den)


def _holds(oracle, sam, r, p):
    """Whether `r` agrees with `oracle` modulo p at two check points outside the pool."""
    if sam.checks is None:
        sam.checks = [sam.point() for _ in range(2)]
    for pt in sam.checks:
        c = oracle(pt, p)
        if c is None:
            return False
        try:
            v = _modp_rational(r.xreplace(dict(zip(sam.fib.syms, [spy.Integer(x) for x in pt]))), p)
        except ZeroDivisionError:
            return False
        if v != c % p:
            return False
    return True


# ---- the maps ------------------------------------------------------------------------------


def _rational_roots(coeffs, Z):
    """The roots in Q(theta) of Z^k + sum c_j Z^j, without multiplicity."""
    k = len(coeffs)
    poly = Z**k + sum((c * Z**j for j, c in enumerate(coeffs)), spy.Integer(0))
    num = spy.fraction(spy.together(poly))[0]
    out = []
    for fac, _ in factor_list(num, Z)[1]:
        if spy.degree(fac, Z) == 1:
            a, b = spy.Poly(fac, Z).all_coeffs()
            out.append(spy.cancel(-b / a))
    return out


def _labels(sam, roots, pt, p):
    """{label: fiber point} at `pt`: the label contains, per separating coordinate, the index of the root equal to the
    value; a point with a value that equals no root lies on an irrational branch and has no label. None if two roots
    coincide."""
    point = dict(zip(sam.fib.syms, [spy.Integer(v) for v in pt]))
    try:
        vals = {s: [_modp_rational(r.xreplace(point), p) for r in rs] for s, rs in roots.items()}
    except ZeroDivisionError:
        return None
    if any(len(set(v)) < len(v) for v in vals.values()):
        return None
    out = {}
    for fp in sam.points_of(pt, p):
        lab = []
        for s, v in vals.items():
            x = fp[sam.fib.names[sam.fib.syms.index(s)]]
            lab.append(v.index(x) if x in v else None)
        if None not in lab:
            out[tuple(lab)] = fp
    return out


def rational_maps(fib, meter=None):
    """(count, maps) of _rational_maps(); (None, None) if the computation of the fiber points reaches the cap of
    `meter`."""
    try:
        return _rational_maps(fib, meter)
    except CapError:
        return None, None


def _rational_maps(fib, meter):
    """(count, maps): the size of the fiber and the rational maps sigma onto other points of it, None if unknown.

    The coordinates are processed in increasing number of arguments: their characteristic polynomials over the fiber are
    interpolated and factored until the rational roots separate the points; the other coordinates are then interpolated
    on each branch."""
    sam = _Sampler(fib, meter)
    primes = list(PRIMES)
    base = sam.point()
    cp = sam.at(base, primes[0])
    if cp is None:
        return None, None
    k = len(next(iter(cp.values())))
    sam.k = k
    if k == 1:
        return 1, []
    Z = spy.Symbol("si_Z")

    def coeff(nm, j):
        def oracle(pt, p):
            c = sam.at(pt, p)
            return None if c is None else c[nm][j]

        return oracle

    size = {}
    for nm in fib.names:
        sup = set()
        for j in range(k):
            s_ = _support(coeff(nm, j), sam, base, primes[0])
            if s_ is None:
                return k, None
            sup |= set(s_)
        size[nm] = len(sup)
    roots, labels = {}, None
    for nm in sorted(fib.names, key=lambda n: (size[n], fib.names.index(n))):
        coeffs = [interpolate(coeff(nm, j), sam, base, primes) for j in range(k)]
        if any(c is None for c in coeffs):
            continue
        rs = _rational_roots(coeffs, Z)
        if len(rs) < 2:
            continue
        roots[fib.syms[fib.names.index(nm)]] = rs
        lab = _labels(sam, roots, sam.points(1)[0], primes[1])
        # separated: no two points of rational branches share a label
        if lab is not None and len(lab) == sum(
            1
            for fp in sam.points_of(sam.points(1)[0], primes[1])
            if _on_roots(sam, roots, fp, sam.points(1)[0], primes[1])
        ):
            labels = lab
            break
    if labels is None:
        return k, None
    seps = list(roots)
    maps = []
    for lab in labels:
        sig = {s: roots[s][i] for s, i in zip(seps, lab)}
        if all(sig[s] == s for s in seps):
            continue

        def branch(nm, lab=lab):
            def oracle(pt, p):
                ls = _labels(sam, roots, pt, p)
                if not ls or lab not in ls:
                    return None
                return ls[lab][nm]

            return oracle

        for s, nm in zip(fib.syms, fib.names):
            if s in sig:
                continue
            r = interpolate(branch(nm), sam, base, primes)
            if r is None:
                return k, None
            sig[s] = r
        maps.append(sig)
    return k, maps


def _on_roots(sam, roots, fp, pt, p):
    """Whether every separating coordinate of the fiber point `fp` equals one of the root values of that coordinate."""
    point = dict(zip(sam.fib.syms, [spy.Integer(v) for v in pt]))
    for s, rs in roots.items():
        x = fp[sam.fib.names[sam.fib.syms.index(s)]]
        if x not in {_modp_rational(r.xreplace(point), p) for r in rs}:
            return False
    return True


def output_preserved(fib, sig, points=3, deeper=0):
    """Whether the output coefficients at sigma(theta) and theta coincide at random rational points, up to the order of
    the fiber plus `deeper`, in t and after an event in eps."""
    rng = session.current().rng("discrete check", tuple(fib.coords))
    order, gap = fib.order + deeper, (fib.gap + deeper if fib.series.has_events else 0)
    for _ in range(points):
        pt = {s: spy.Rational(rng.randint(1, 97), rng.randint(1, 13)) for s in fib.syms}
        img = {s: e.xreplace(pt) for s, e in sig.items()}
        a, b = fib.series.numeric(pt, order, gap), fib.series.numeric(img, order, gap)
        if a is not None and b is not None:
            # a copy with a free start keeps the output only from the image of the free start, which is no coordinate
            a = [r for k, r in enumerate(a) if k not in fib.series.free_rows]
            b = [r for k, r in enumerate(b) if k not in fib.series.free_rows]
        if a is None or b is None or any(x != y for x, y in zip(a, b)):
            return False
    return True


def patterns(series, order, gap, p):
    """Per coordinate the output coefficients (row, order, order in eps) whose derivative in the coordinate is nonzero
    at the random point of the Jacobian modulo p; None at a pole. A permutation of the coordinates that preserves the
    output maps each coordinate to one with the same set."""
    ys = series.jacobian(order, p, gap)
    if ys is None:
        return None
    out = [set() for _ in series.cs]
    for r, y in enumerate(ys):
        if r in series.free_rows:
            continue
        for k, v in enumerate(y):
            for m, c in enumerate(v):
                for i, d in enumerate(c.d):
                    if d:
                        out[i].add((r, k, m))
    return [frozenset(x) for x in out]


def candidates(series, order, gap, p, meter=None):
    """The permutations of the coordinates that preserve the output coefficients up to `order` (and `gap` in eps) at a
    random point modulo p: the transpositions within a class of equal patterns, then the products of two transpositions
    that individually fail. Each is returned as {symbol: image} over all coordinates; each permutation tested is charged
    as one unit to `meter`, and the search terminates at the cap."""
    meter = meter or work.unlimited()
    pats = patterns(series, order, gap, p)
    if pats is None:
        return []
    groups = {}
    for i, x in enumerate(pats):
        if x:
            groups.setdefault(x, []).append(i)
    rng = session.current().rng("discrete candidates", tuple(series.coords))
    pt = [rng.randint(2, p - 1) for _ in series.cs]

    def vals(v, n):
        out = series.numeric(dict(zip(series.cs, v)), n, gap, p)
        return None if out is None else [r for k, r in enumerate(out) if k not in series.free_rows]

    def swapped(pairs):
        v = list(pt)
        for i, j in pairs:
            v[i], v[j] = v[j], v[i]
        return v

    # the coefficients up to an order are those of every higher order: a permutation is rejected at the least of the
    # doubling orders where they differ
    steps = [] if series.start_powers else [2**e for e in range(order.bit_length()) if 2**e < order]
    steps.append(order)
    bases = [vals(pt, n) for n in steps]
    if bases[-1] is None:
        return []

    def keeps(perms):
        """Per permutation whether it preserves the coefficients at every step, with all points of a step in one
        batch."""
        out = [True] * len(perms)
        alive = list(range(len(perms)))
        for n, b in zip(steps, bases):
            ys = series.numeric_batch([swapped(perms[i]) for i in alive], n, gap, p)
            for i, y in zip(alive, ys):
                out[i] = (None if y is None else [r for k, r in enumerate(y) if k not in series.free_rows]) == b
            alive = [i for i in alive if out[i]]
        return out

    def metered(perms):
        """The permutations of the iterable within the cap of the meter, in order, and whether the cap was reached."""
        out = []
        for x in perms:
            if meter.spend():
                return out, True
            out.append(x)
        return out, False

    trans, stop = metered([(i, j)] for idx in groups.values() for i, j in itertools.combinations(idx, 2))
    found, failed = [], []
    for x, ok in zip(trans, keeps(trans)):
        (found if ok else failed).append(x)
    if stop:
        return _as_maps(series, found)
    pairs, _ = metered(
        a + b
        for a, b in itertools.combinations(failed, 2)
        if not ({*a[0]} & {*b[0]} or any(pats[a[0][0]] == pats[x] for x in b[0]))
    )
    found += [x for x, ok in zip(pairs, keeps(pairs)) if ok]
    return _as_maps(series, found)


def _as_maps(series, found):
    """The transpositions `found` as {symbol: image} over all coordinates."""
    out = []
    for pairs in found:
        sig = {s: s for s in series.cs}
        for i, j in pairs:
            sig[series.cs[i]], sig[series.cs[j]] = series.cs[j], series.cs[i]
        out.append(sig)
    return out


def _not_linear(e, unknowns, rng):
    """Whether the numerator of the rational expression e over any common denominator has a degree above one in
    `unknowns`, shown on a random line in them with the other symbols at random integers: the numerator in lowest terms
    there divides it. False does not decide."""
    t = spy.Dummy("t")
    at = {s: spy.Integer(rng.randint(2, 10**6)) for s in sorted(e.free_symbols, key=str)}
    at.update({u: at[u] + t * rng.randint(2, 10**6) for u in unknowns if u in at})
    try:
        num = spy.fraction(cancel(e.xreplace(at)))[0]
        return num.is_polynomial(t) and spy.degree(num, t) > 1
    except SYMPY_FAILS:
        return False


def _fraction_bound(e):
    """(n, {base: k}): an upper bound n on the terms of the expanded numerator of `e` over the denominator prod base^k,
    which contains the largest power of each denominator of a sum."""
    if e.is_Add:
        parts = [_fraction_bound(a) for a in e.args]
        dens = {}
        for _, d in parts:
            for b, k in d.items():
                dens[b] = max(dens.get(b, 0), k)
        size = {b: _fraction_bound(b)[0] for b in dens}
        return sum(n * math.prod(size[b] ** (k - d.get(b, 0)) for b, k in dens.items()) for n, d in parts), dens
    if e.is_Mul:
        n, dens = 1, {}
        for m, d in map(_fraction_bound, e.args):
            n *= m
            for b, k in d.items():
                dens[b] = dens.get(b, 0) + k
        return n, dens
    if e.is_Pow and e.exp.is_Integer:
        k = abs(int(e.exp))
        n, d = _fraction_bound(e.base)
        if e.exp < 0:
            return math.prod(_fraction_bound(b)[0] ** (j * k) for b, j in d.items()), {e.base: k}
        return n**k, {b: j * k for b, j in d.items()}
    return 1, {}


def _block_map(F, H, X, x0, th):
    """A map phi that is affine in the states of the block affected by sigma and the states on which they depend, and
    the identity elsewhere. The block consists of the states whose right-hand side or start contains a coordinate moved
    by sigma, closed under the states that depend on them. The coefficients solve the invariance of the right-hand
    sides, the outputs and the starts, provided that these are linear in them; None without a solution or past 12
    states."""
    moved = {s for s, e in th.items() if e != s}
    reads = {x: F[x].free_symbols & set(X) for x in X}
    block = {x for x in X if F[x].free_symbols & moved or (x0 and x0[x].free_symbols & moved)}
    while True:
        more = {y for y in X if y not in block and reads[y] & block}
        if not more:
            break
        block |= more
    if not block or len(block) > 12:
        return None
    rng = session.current().rng("block map", tuple(sorted(map(str, block))))
    basis = sorted(block | {y for x in block for y in reads[x]}, key=str)
    a = {}
    phi = {x: x for x in X}
    for x in sorted(block, key=str):
        cs = [spy.Dummy(f"a_{x}_{y}") for y in basis] + [spy.Dummy(f"a_{x}")]
        a[x] = cs
        phi[x] = sum((c * y for c, y in zip(cs, basis)), cs[-1])
    unknowns = [c for cs in a.values() for c in cs]
    both = {**th, **phi}
    eqs, cap = [], work.CAPS["state_map_terms"]

    def coeffs(e):
        num = spy.fraction(spy.together(e))[0]
        return spy.Poly(spy.expand(num), *X).coeffs() if num != 0 else []

    rows = []
    for x in sorted(block, key=str):
        rhs = sum((spy.diff(phi[x], y) * F[y] for y in X), spy.Integer(0))
        rows.append(F[x].xreplace(both) - rhs)
    rows += [h.xreplace(both) - h for h in H]
    if any(_not_linear(e, unknowns, rng) for e in rows):
        return None
    bound = max((_fraction_bound(e)[0] for e in rows), default=0)
    if bound > cap:
        _CAPPED.add(
            f"an affine map of the states was not solved: the equations expand to up to {bound:.3g} terms, past the "
            f"cap state_map_terms of {cap:,}"
        )
        return None
    for e in rows:
        eqs += coeffs(e)
    if x0:
        at0 = {y: x0[y] for y in X}
        eqs += [phi[x].xreplace(at0) - x0[x].xreplace(th) for x in block]
    eqs = [spy.expand(e) for e in eqs if e != 0]
    if any(spy.Poly(e, *unknowns).total_degree() > 1 for e in eqs):
        return None
    sol = spy.linsolve(eqs, unknowns)
    if not sol:
        return None
    vals = dict(zip(unknowns, next(iter(sol))))
    free = {u: 0 for v in vals.values() for u in v.free_symbols & set(unknowns)}
    return {x: spy.cancel(e.xreplace(vals).xreplace(free)) for x, e in phi.items()}


def _state_map(f, g, ic, sig, states):
    """A map phi of the states that maps the model at theta to the model at sigma(theta), over Q(x, theta), or None.
    With the initial values `ic`, a state whose initial value is a separate coordinate, namely the state itself or a
    parameter that occurs nowhere else, is mapped to the image of that coordinate, with every such coordinate replaced
    by the corresponding state. Any other state is mapped to itself or, if that fails, to a power x^c, by an affine map
    (_block_map()), or to the solution of h(phi, sigma) = h(x, theta) for the output h and the Lie derivatives of h if
    these equations are linear in phi; with `ic`, phi must map the initial value at theta to the initial value at
    sigma(theta)."""
    F = {spy.Symbol(k): model_sympify(v) for k, v in f.items()}
    X = [spy.Symbol(x) for x in states]
    H = [model_sympify(h) for h in g.values()]
    used = set().union(*[model_sympify(v).free_symbols for v in list(f.values()) + list(g.values())])
    own = {}
    for x in X if ic is not None else ():
        q = model_sympify(str(ic.get(str(x), x)))
        if q == x or (
            q.is_Symbol
            and q in sig
            and q not in used
            and sum(model_sympify(str(ic.get(str(y), y))) == q for y in X) == 1
        ):
            own[q] = x
    phi = {x: x for x in X}
    for q, x in own.items():
        phi[x] = sig.get(q, q).xreplace(own)
    th = {s: e for s, e in sig.items() if s not in set(X) and s not in own}
    x0 = {x: model_sympify(str(ic.get(str(x), x))) for x in X} if ic is not None else {}
    given = [x for x in X if x not in own.values()]

    def holds(phi):
        both = {**th, **phi}
        for x in X:
            rhs = sum((spy.diff(phi[x], y) * F[y] for y in X), spy.Integer(0))
            if spy.cancel(F[x].xreplace(both) - rhs) != 0:
                return False
        if any(spy.cancel(F[x].xreplace(both) - F[x]) != 0 for x in F if x not in set(X)):
            return False
        if any(spy.cancel(h.xreplace(both) - h) != 0 for h in H):
            return False
        if ic is None:
            return True
        # phi at theta maps x0(theta) to x0(sigma(theta)) for the given initial values
        at0 = {y: x0[y] for y in given}
        return all(spy.cancel(phi[x].xreplace(at0) - x0[x].xreplace(th)) == 0 for x in given)

    try:
        if holds(phi):
            return phi
        # a state that starts at 1 with a rate x*R(x, theta) maps to x^c where R(sigma) = c R for a rational c
        alt = dict(phi)
        for x in given:
            R = spy.cancel(F[x] / x)
            if x0.get(x) != 1 or R.has(x) or R == 0:
                continue
            c = spy.cancel(R.xreplace({**th, **phi}) / R)
            if c.is_Rational and c not in (0, 1):
                alt[x] = x**c
        if alt != phi and holds(alt):
            return alt
        blk = _block_map(F, H, X, x0, th)
        if blk is not None and holds(blk):
            return blk
        if not given or len(given) > _SOLVE_STATES:
            return None
        P = {x: spy.Dummy(str(x)) for x in given}
        img = {**th, **{x: phi[x] for x in X if x not in P}, **P}
        eqs, rows, cap = [], list(H), work.CAPS["state_map_terms"]
        for _ in range(len(given) + 1):
            # the terms of a row bound those of the equation from it, before the row is put over one denominator
            bound = max((_term_bound(h) for h in rows), default=0)
            if bound > cap:
                _CAPPED.add(
                    f"a map of the states was not solved from the outputs: their Lie derivatives expand to "
                    f"up to {bound:.3g} terms, past the cap state_map_terms of {cap:,}"
                )
                return None
            eqs += [spy.fraction(spy.together(h.xreplace(img) - h))[0] for h in rows]
            rows = [sum((spy.diff(h, y) * F[y] for y in F), spy.Integer(0)) for h in rows]
        bound = max((_term_bound(e) for e in eqs), default=0)
        if bound > cap:
            _CAPPED.add(
                f"a map of the states was not solved from the outputs: their equations expand to up to "
                f"{bound:.3g} terms, past the cap state_map_terms of {cap:,}"
            )
            return None
        eqs = [spy.expand(e) for e in eqs]
        if any(e != 0 and spy.Poly(e, *P.values()).total_degree() > 1 for e in eqs):
            return None
        sol = spy.linsolve(eqs, list(P.values()))
        if not sol or len(sol.args) != 1 or sol.args[0].free_symbols & set(P.values()):
            return None
        phi = {**phi, **{x: spy.cancel(e) for x, e in zip(P, sol.args[0])}}
        return phi if holds(phi) else None
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return None


def _term_bound(e, memo=None):
    """An upper bound on the number of terms of the expansion of `e`, computed from the expression tree without
    expansion: sums add, products multiply, a power with integer exponent n raises the bound to the power |n|, since a
    denominator enters the numerator over one denominator, and any other expression counts as one term."""
    memo = {} if memo is None else memo
    if e in memo:
        return memo[e]
    if e.is_Add:
        out = sum(_term_bound(a, memo) for a in e.args)
    elif e.is_Mul:
        out = math.prod(_term_bound(a, memo) for a in e.args)
    elif e.is_Pow and e.exp.is_Integer:
        out = _term_bound(e.base, memo) ** abs(int(e.exp))
    else:
        out = 1
    memo[e] = out
    return out


def state_map_proof(parts, sig, states, positive=True):
    """_state_map_proof(); if it fails for a model with unknown inputs, a map of the states and the inputs
    (uinputs.input_state_map)."""
    out = _state_map_proof(parts, sig, states, positive)
    if out is None and any(seg.get("inputs") for part in parts for seg in part["segments"]):
        from .uinputs import input_state_map

        out = input_state_map(parts, sig, states)
    return out


def _keeps_event(phi, evs, th, X):
    """Whether the map phi of the states maps the event `evs` at theta to the event at sigma(theta)."""
    after = {}
    for e in evs:
        x = spy.Symbol(e["var"])
        v = model_sympify(str(e["value"]))
        cur = after.get(x, x)
        after[x] = v if e["method"] == "replace" else cur + v if e["method"] == "add" else cur * v
    E = {x: after.get(x, x) for x in X}
    return all(spy.cancel(phi[x].xreplace(E) - E[x].xreplace({**th, **{y: phi[y] for y in X}})) == 0 for x in X)


def _state_map_proof(parts, sig, states, positive=True):
    """The maps of the states, one per segment of each condition, that prove sigma a symmetry over Q(x, theta), or None:
    in each segment a map phi of the states (_state_map, with the initial values in the first segment), and at each
    event the image of the event at theta equal to the event at sigma(theta) of the image before it, phi_after(E(x)) =
    E_sigma(phi_before(x)). With switches, such a map exists in each regime and maps every switching surface q = 0 to
    itself: q(phi(x), sigma(theta)) = c q(x, theta) with c positive on the domain and free of the states. A model with
    root events is not proven."""
    X = [spy.Symbol(x) for x in states]
    th = {s: e for s, e in sig.items() if s not in set(X)}
    if any(part.get("roots") for part in parts):
        return None
    maps = []
    try:
        for part in parts:
            qs = [model_sympify(str(q)) for q in part.get("surfaces") or ()]
            prev = None
            for j, seg in enumerate(part["segments"]):
                jets = set(seg.get("inputs") or ())
                given = [v for k, v in (seg.get("ic") or {None: None}).items() if k not in jets]
                ic = seg["ic"] if j == 0 and None not in given else None
                phi = _state_map(seg["f"], seg["g"], ic, sig, states)
                if phi is None:
                    return None
                # the identities take the jets of unknown inputs as constants: phi must not read them
                if jets and any({str(v) for v in e.free_symbols} & jets for e in phi.values()):
                    return None
                for q in qs:
                    c = spy.cancel(q.xreplace({**th, **phi}) / q)
                    if c.free_symbols & set(X) or not is_positive(c, positive):
                        return None
                for evs in part.get("any_events") or ():
                    # an event that may come in any regime: phi(E(x)) = E_sigma(phi(x))
                    if not _keeps_event(phi, evs, th, X):
                        return None
                if j:
                    after = {}
                    for e in seg["events"]:
                        x = spy.Symbol(e["var"])
                        v = model_sympify(str(e["value"]))
                        cur = after.get(x, x)
                        after[x] = v if e["method"] == "replace" else cur + v if e["method"] == "add" else cur * v
                    E = {x: after.get(x, x) for x in X}
                    for x in X:
                        lhs = phi[x].xreplace(E)
                        rhs = E[x].xreplace({**th, **{y: prev[y] for y in X}})
                        if spy.cancel(lhs - rhs) != 0:
                            return None
                prev = phi
                maps.append({str(x): str(e) for x, e in phi.items() if e != x})
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return None
    return maps


def domain_conditions(fib, sig):
    """(preserved, conditions): True if sigma maps the domain into itself, False if it maps no point of the domain into
    the domain, else None with the conditions on theta."""
    names, exprs = declared(fib.positive)
    pos = {s: spy.Symbol(str(s), positive=True) for s in fib.syms if names is None or str(s) in names}
    conds = []
    for s, e in sig.items():
        if e.has(spy.I) and spy.im(e.xreplace(fib.known).xreplace(pos)) != 0:
            # a map over Q(i) whose image is not real at a real point never meets the domain
            return False, [f"{e} is not real"]
        if s not in pos:
            continue
        if is_positive(e.xreplace(fib.known), fib.positive):
            continue
        if (e.xreplace(fib.known).xreplace(pos)).is_nonpositive:
            return False, [f"{e} > 0"]
        conds.append(f"{factor(e)} > 0")
    for h in exprs:
        img = spy.sympify(h).xreplace(sig)
        if not is_positive(img, fib.positive):
            conds.append(f"{img} > 0")
    return (True if not conds else None), conds


def fixed_set(sig):
    """The common factors of the numerators of sigma(theta) - theta: the hypersurfaces that sigma fixes pointwise."""
    out = []
    for s, e in sig.items():
        if e == s:
            continue
        n = spy.fraction(spy.cancel(e - s))[0]
        out.append(n)
    if not out:
        return []
    g = out[0]
    for n in out[1:]:
        g = spy.gcd(g, n)
    return [str(fac) for fac, _ in factor_list(g)[1]] if g.free_symbols else []


def fundamental_domain(coords, states, maps):
    """Per map the inequality theta_c < sigma_c(theta) for the first coordinate c moved by the map in one order of the
    coordinates, parameters with simple images first: theta is the least point of the orbit in that order."""
    syms = [spy.Symbol(c) for c in coords]
    order = sorted(
        syms,
        key=lambda x: (str(x) in set(states), sum(spy.count_ops(sig.get(x, x)) for sig in maps), coords.index(str(x))),
    )
    out = []
    for sig in maps:
        c = next(x for x in order if sig.get(x, x) != x)
        out.append(f"{c} < {sig[c]}")
    return list(dict.fromkeys(out))


def choose_order(series, positive, start, cap, floor=1, proj=None, lowest=True, raises=None):
    """(fiber, stable, count): the fiber at the orders of the observables determined by the rank criterion of SIAN (else
    `start` for each), increased jointly by one until the count over the algebraic closure equals the count one step
    higher, at most to `cap` and at most `raises` times (_ORDER_RAISES by default). A fiber past the caps of msolve
    terminates the search, since a higher order has more terms. A count equal to `floor`, the size of an orbit of proven
    maps, terminates it as well, since a higher order only removes points and the orbit remains. With `proj`, the counts
    are those of the values of the first `proj` coordinates. Each observable starts one order above the order of that
    observable in the rank criterion; without `lowest`, every observable starts one above the highest of these
    orders."""
    raises = _ORDER_RAISES if raises is None else raises
    crit = series.output_orders(cap, PRIMES[0])
    # at the orders of the rank criterion the system is square and has extra solutions; one order higher it is
    # smaller in count and faster to solve, and an observable one order higher adds equations of more jets
    base = (
        ([c + 1 for c in crit] if lowest else [max(crit) + 1] * len(crit))
        if crit
        else [max(1, start)] * len(series.labels)
    )
    rng = session.current().rng("discrete order", tuple(series.coords))
    point = {spy.Symbol(c): spy.Integer(rng.randint(2, 10**6)) for c in series.coords}
    prev = found = None
    for t in range(min(cap, raises) + 1):
        orders = [n + t for n in base]
        if max(orders) > cap:
            break
        # the gap order rises with the Lie order, from zero gaps on
        fib = Fiber(series, orders, positive, gap=t)
        if proj is not None:
            fib.proj = proj
        cc, sized = _sized_count(fib, point)
        if prev is not None and cc is not None and cc == prev[1]:
            return prev[0], True, cc
        if cc == floor:
            # a higher order adds equations, so the fiber there lies in this one and holds the orbit of the point
            return fib, True, cc
        if cc is None and (getattr(fib, "too_large", None) or sized):
            # a higher order has more terms
            return (found[0], False, found[1]) if found is not None else (fib, False, None)
        prev = (fib, cc)
        if cc is not None:
            found = prev
    if found is not None:
        return found[0], False, found[1]
    if prev is None:
        fib = Fiber(series, base, positive)
        if proj is not None:
            fib.proj = proj
        return fib, False, None
    return prev[0], False, None


def _sized_count(fib, point):
    """(count, sized): complex_count() modulo the first prime, and whether one of the systems exceeded the caps of
    msolve."""
    before = set(_FAILURES)
    _FAILURES.discard("size")
    cc = complex_count(fib, point, PRIMES[0])
    sized = "size" in _FAILURES
    _FAILURES.update(before)
    return cc, sized


def pinned_count(series, positive, floor, names=None):
    """{"why", "orders", "count", "cert", "fiber", "functions"}: the count of the fiber of pins of the series, functions
    proven to lie in the field of the output coefficients (`names` their texts), and of the output coefficients up to
    the orders at which their gradients attain the number of coordinates as rank. The orders are increased by one until
    the count modulo a prime at a random point is below twice `floor`, the size of the orbit of the proven maps. The
    count is then computed over Q at a random integer point with the bound of count_certificate(), which is valid if
    that count is below twice `floor` (docs/method/global.rst, "The exact count"). The pins of least degree that
    increase the rank and as many more are used first, then all of them. `cert` is None if the method does not apply or
    no count is below twice the orbit."""
    out = {"why": None, "orders": None, "count": None, "cert": None, "fiber": None, "functions": None}
    cap = 2 * len(series.coords)
    if series.has_events or any(
        seg.get("free") or seg.get("on") is not None for part in series.parts for seg in part["segs"]
    ):
        out["why"] = "the count of the proven functions covers models without events, switches and free starts"
        return out
    crit = series.output_orders(cap, PRIMES[0])
    if crit is None:
        out["why"] = "the output coefficients do not reach the rank of the coordinates"
        return out
    every = list(series.pins)
    try:
        for use in _pin_sets(series, PRIMES[0]):
            series.pins = [every[i] for i in use]
            out = _pinned_once(series, positive, floor, crit, cap)
            out["functions"] = [names[i] for i in use] if names else None
            if (out["cert"] or {}).get("bound") is not None:
                break
    finally:
        series.pins = every
    return out


def _pin_sets(series, p):
    """Index lists of the pins to count: first those of least degree whose gradients increase the rank at the random
    point of Series.jacobian() modulo p with as many more of least degree, then all pins; only the list of all pins if a
    pin has a pole there."""
    every = list(range(len(series.pins)))
    pv = series.pin_values(p)
    if pv is None:
        return [every]
    order = sorted(every, key=lambda i: (_pin_degree(series.pins[i]), sum(len(P) for P in series.pins[i])))
    basis, piv, first = [], [], []
    for i in order:
        row = list(pv[i].d)
        for b, c in zip(basis, piv):
            if row[c]:
                row = [(x - row[c] * y) % p for x, y in zip(row, b)]
        c = next((j for j, x in enumerate(row) if x), None)
        if c is not None:
            inv = pow(row[c], -1, p)
            basis.append([x * inv % p for x in row])
            piv.append(c)
            first.append(i)
    first += [i for i in order if i not in first][: len(first)]
    return [sorted(first), every] if len(first) < len(every) else [every]


def _pinned_once(series, positive, floor, crit, cap):
    """pinned_count() with the pins of the series as they are."""
    out = {"why": None, "orders": None, "count": None, "cert": None, "fiber": None}
    base = series.pinned_orders(cap, PRIMES[0])
    if base is None:
        out["why"] = "the proven functions and the output coefficients do not reach the rank of the coordinates"
        return out
    if max(base) >= max(crit):
        out["why"] = "the proven functions do not lower the orders of the rank criterion"
        return out
    rng = session.current().rng("discrete pinned", tuple(series.coords))
    point = {spy.Symbol(c): spy.Integer(rng.randint(2, 10**6)) for c in series.coords}
    fib = cc = None
    # one order above the criterion first, as in choose_order(): at the criterion the starts often have extra points;
    # at most to the order of the rank criterion of the outputs alone, one below the first count without pins
    for t in range(1, max(crit) + 1 - max(base)):
        fib = Fiber(series, [n + t for n in base], positive)
        cc, sized = _sized_count(fib, point)
        # a higher order has more terms
        if cc is not None and cc < 2 * floor or getattr(fib, "too_large", None) or sized:
            break
    out.update(orders=fib.orders, count=cc, fiber=fib)
    if cc is None or cc >= 2 * floor:
        out["why"] = (
            f"the count of the proven functions is {cc}, not below {2 * floor}"
            if cc is not None
            else "msolve gave no count of the proven functions"
        )
        return out
    out["cert"] = count_certificate(fib, floor, base, within=(floor, 2 * floor))
    if out["cert"]["bound"] is None:
        out["why"] = out["cert"]["why"]
    return out


def _same_map(a, b):
    return all(spy.cancel(a[s] - b.get(s, s)) == 0 for s in a)


def group(maps, syms, cap=64):
    """The elements of the group generated by the maps under composition, the identity first; None past `cap`."""
    ident = {s: s for s in syms}
    group, todo = [ident], [ident]
    while todo:
        g = todo.pop()
        for m in maps:
            h = {s: spy.cancel(m[s].xreplace(g)) for s in syms}
            if not any(_same_map(h, x) for x in group):
                group.append(h)
                todo.append(h)
                if len(group) > cap:
                    return None
    return group


def _candidate_stage(series, parts, states, positive, meter):
    """(maps, info) of the candidates: permutations of coordinates with equal patterns that preserve the output modulo a
    prime, each with the state maps that prove it or None."""
    t0 = time.monotonic()
    crit = series.output_orders(2 * len(series.coords), PRIMES[0])
    if crit is None:
        return [], {"seconds": round(time.monotonic() - t0, 2), "tested": False}
    order = max(crit) + 1 + _DEEPER
    gap = _DEEPER if series.has_events else 0
    found = candidates(series, order, gap, PRIMES[0], meter)
    out = [(sig, None if series.start_powers else state_map_proof(parts, sig, states, positive)) for sig in found]
    return out, {
        "order": order,
        "found": len(found),
        "proven": sum(pf is not None for _, pf in out),
        "seconds": round(time.monotonic() - t0, 2),
        "permutations": meter.spent,
        "complete_search": not meter.over,
    }


def analyze(parts, coords, positive, states, order=None, start=None, points=_POINTS, inputs=(), experiments=None):
    """The discrete symmetries of a locally identifiable model, as a dict; `parts` as in Series, one per condition. The
    first stage determines the candidates, permutations of coordinates whose output coefficients have the same pattern,
    preserved modulo a prime and proven by a map of the states. A short count, the exact count (fieldproof), the count
    with the proven functions, the observer forms and the stage tower follow, each only if the preceding stages leave
    the count open. The last stages are the count of several experiments (multiexp.count()) and the full count, whose
    orders increase from the rank criterion (from `start`, the Lie order of the rank, without it) until the count over
    the algebraic closure is stable; after an event the gap order increases with them from zero. With `experiments` True
    or a number of experiments, the count of several experiments precedes the exact count; with False it is omitted.
    Every stage terminates at the work caps of work.CAPS, and a cap that is reached is named in the limits."""
    series = Series(parts, coords, positive)
    syms = [spy.Symbol(c) for c in coords]
    # a free power of a state at 0 has no state maps and no exact count through the Taylor coefficients alone
    spow = series.start_powers
    timing = {}
    limits = []
    _FAILURES.clear()
    _CAPPED.clear()
    work.clear_reached()
    caps = work.CAPS
    series.meter = work.Meter("the Taylor series of the outputs", caps["series_products"], "term products")
    cmeter = work.Meter("the search of candidates", caps["candidates"], "permutations")
    cand, cinfo = _candidate_stage(series, parts, states, positive, cmeter)
    timing["candidates"] = cinfo["seconds"]
    if cinfo.get("complete_search") is False:
        limits.append(f"the candidates were not all tested: {cmeter.reason()}")
    cc = None
    proven = [sig for sig, pf in cand if pf is not None]
    cgrp = group(proven, syms) if proven else None
    # the exact count first, with the group of the proven candidates: where it holds, the fiber is the orbit and
    # neither the count nor the reconstruction is needed
    from . import fieldproof
    from .fieldproof import ExactSearch, exact_fiber

    proof, tried, early = None, None, None
    # the constants of the model that are no coordinates enter the exact count as known symbols, in the base field
    consts = sorted(str(x) for x in series.known)
    ex = Series(parts, coords + consts, positive) if consts and not spow else series
    ex_syms = syms + [spy.Symbol(c) for c in consts]
    floor = len(cgrp) if cgrp else 1
    quick, me = None, None
    forced = experiments is not None and experiments is not False and not order
    if forced:
        me = _experiments(parts, coords, series, positive, floor, experiments, timing)
    if _final(me, floor, proven, cand):
        pass
    elif not order and len(proven) == len(cand):
        crit = series.output_orders(2 * len(coords), PRIMES[0])
        # a short count first: a count above the orbit of the candidates shows maps the exact count needs
        t2 = time.monotonic()
        with work.quick_msolve():
            quick = choose_order(series, positive, int(start or 1), 2 * len(coords), floor=floor, raises=1)
        timing["count"] = round(time.monotonic() - t2, 2)
        if crit is not None and not spow and (quick[2] is None or quick[2] == floor) and not series.inputs:
            t3 = time.monotonic()
            tried = cgrp or [{s: s for s in syms}]
            args = (ex, [max(crit) + 3] * len(crit), tried, ex_syms, inputs, consts)
            race = quick[2] == floor and fieldproof.exact_fiber is fieldproof.EXACT_FIBER
            threads = max(1, int(msolve._MSOLVE_THREADS))
            # in the race the search and the count over Q share the threads
            with msolve.msolve_threads(max(1, threads // 2) if race else threads):
                # a replaced exact_fiber() runs as it is, without the race
                search = ExactSearch(*args) if fieldproof.exact_fiber is fieldproof.EXACT_FIBER else None
            if search is None:
                proof = fieldproof.exact_fiber(*args)
            elif race:
                # the count over Q while the exact search runs: an exact result is kept, and where the search ends
                # without one, the count is already there
                t4 = time.monotonic()
                with msolve.msolve_threads(max(1, threads - threads // 2)):
                    cb0 = count_certificate(quick[0], quick[2], crit)
                timing["verified"] = round(time.monotonic() - t4, 2)
                if cb0["bound"] is not None:
                    early = cb0
            if search is not None:
                proof = search.result()
            timing["exact"] = round(time.monotonic() - t3, 2)
    pinned = verified = None
    if proof is not None and not proof["exact"]:
        extra = []
        if proof.get("large") and len(proven) == len(cand):
            # a projection past the terms the exact search interpolates: a few of the coefficients, verified
            t3 = time.monotonic()
            verified = _verified(ex, ex_syms, proof["large"])
            extra = verified["functions"]
            timing["relation"] = round(time.monotonic() - t3, 2)
        # the functions proven in the field of the outputs take their value at every point of the fiber
        series.pins, texts = _pins(list(proof.get("proven") or []) + extra, series, names=True)
        if series.pins and len(proven) == len(cand):
            # where the search stops short of the coordinates: the count of the fiber of the proven functions
            t3 = time.monotonic()
            pinned = pinned_count(series, positive, floor, texts)
            timing["pinned"] = round(time.monotonic() - t3, 2)
            _add_relation_bound(pinned, verified)
    certified = pinned is not None and pinned["cert"] is not None and pinned["cert"]["bound"] is not None
    tw, staged, obs = None, False, None
    # the stages take the group of the proven candidates where every candidate is proven
    tgrp = cgrp if cand and len(proven) == len(cand) else None
    if proof is not None and proof["exact"]:
        fib, stable = Fiber(series, [max(crit) + 1] * len(crit), positive), None
    elif certified:
        fib, stable, cc = pinned["fiber"], None, floor
    elif order:
        fib, stable = Fiber(series, int(order), positive, gap=int(order)), None
    elif quick is not None and quick[2] is not None:
        fib, stable, cc = quick
    elif not series.inputs and (obs := observer.run(parts, coords, positive, floor, timing)) and obs["complete"]:
        # the observer forms of the linear units count the fiber at the orbit of the proven maps
        fib, stable, cc = Fiber(series, 1, positive), None, obs["count"]
    elif (tw := _tower(parts, coords, series, positive, cand, limits, timing, tgrp)) is not None and tw["complete"]:
        # every coordinate and invariant pinned by the stages: the fiber at a generic point is the orbit
        fib, stable, cc, staged = Fiber(series, 1, positive), None, tw["orbit"], True
    else:
        if me is None and experiments is not False:
            # one experiment gave no short count: several experiments come first
            me = _experiments(parts, coords, series, positive, floor, None, timing)
        if _final(me, floor, proven, cand):
            # the count is below twice the orbit of the proven maps, which divides the size of the fiber
            crit1 = series.output_orders(2 * len(coords), PRIMES[0])
            fib = Fiber(series, [max(crit1) + 1] * len(crit1) if crit1 else int(start or 1), positive)
            stable, cc, me["final"] = me["stable"], floor, True
        else:
            t2 = time.monotonic()
            # the limit of a count without result names the failures of this count
            _FAILURES.clear()
            fib, stable, cc = choose_order(series, positive, int(start or 1), 2 * len(coords), floor=floor)
            timing["count"] = round(timing.get("count", 0.0) + time.monotonic() - t2, 2)
            if cc is None and me is not None and me.get("count") is not None:
                # the count of the experiments stands for that of one, with no maps to reconstruct
                cc, me["used"] = me["count"], True
    k, maps, false = None, None, []
    if proof is not None and proof["exact"]:
        k, maps = len(tried), []
        timing["maps"] = 0.0
    elif certified:
        # below twice the orbit of the proven candidates, which divides the size of the fiber
        k, maps = floor, []
        timing["maps"] = 0.0
    elif staged:
        k, maps = tw["orbit"], []
        timing["maps"] = 0.0
    elif obs is not None and obs["complete"]:
        k, maps = obs["count"], []
        timing["maps"] = 0.0
    elif me is not None and me.get("used"):
        # one experiment gave no count: the maps of the fiber of one are not reconstructed
        k = cc
        limits.append(
            "the count is that of several experiments; the maps of the fiber of one were not "
            "reconstructed, since msolve gave no count of it"
        )
    elif cc is not None and cgrp is not None and len(cgrp) == cc and len(proven) == len(cand):
        # the proven candidates account for every point counted: the fiber has no other map to reconstruct
        k, maps = cc, []
        timing["maps"] = 0.0
    elif order or cc is not None:
        t2 = time.monotonic()
        mmeter = work.Meter("the reconstruction of the maps", caps["map_points"], "points of the fiber")
        # a map of the fiber that does not keep the coefficients further up shows a fiber too large at this order:
        # the orders rise and the count is taken again
        for _ in range(_RAISES + 1):
            # a count of one has no maps to find
            k, maps = (1, []) if cc == 1 else rational_maps(fib, mmeter)
            k = cc if k is None else k
            if series.inputs:
                from .uinputs import preserved
            else:
                preserved = output_preserved
            false = [sig for sig in maps or [] if not preserved(fib, sig, deeper=_DEEPER)]
            if not false or order or mmeter.over:
                break
            fib, stable, cc = Fiber(series, [n + 2 for n in fib.orders], positive, gap=fib.gap + 2), False, None
        timing["maps"] = round(time.monotonic() - t2, 2)
        if false:
            limits.append(
                f"{len(false)} of the maps of the fiber at order {fib.order} change the coefficients up "
                f"to order {fib.order + _DEEPER}: the count is that of the equations up to order "
                f"{fib.order}, more than the values with the same output"
            )
            maps = [sig for sig in maps if all(sig is not f for f in false)]
        if maps is None and mmeter.over:
            limits.append(f"the closed forms of the maps were not found: {mmeter.reason()}")
    elif getattr(fib, "unknowns", None):
        limits.append(
            f"the equations of the fiber at order {fib.order} have {fib.unknowns} unknowns, more than the "
            f"{_FIBER_UNKNOWNS} a count takes"
        )
        work.reached(limits[-1])
    elif getattr(fib, "too_large", None):
        limits.append(
            f"the equations of the fiber at order {fib.order} have more than {_fiber_terms()} terms, the "
            "most a count takes (switch FIBER_TERMS)"
        )
        work.reached(limits[-1])
    else:
        limits.append(no_count_reason(fib.order))
    # the candidates join the maps of the fiber
    proofs = {}
    every = list(maps or [])
    # numerical monodromy proposes the maps that the reconstruction over Q misses (detection.monodromy)
    from .monodromy import proposals

    t2 = time.monotonic()
    mono, mono_maps = proposals(series, fib, k, every + [sig for sig, _ in cand])
    if mono is not None:
        timing["monodromy"] = round(time.monotonic() - t2, 2)
        if "cap" in str(mono.get("why") or ""):
            limits.append(f"the monodromy stopped: {mono['why']}")
    every += mono_maps
    for sig, pf in cand:
        same = next((m for m in every if _same_map(sig, m)), None)
        if same is None:
            every.append(sig)
            same = sig
        proofs[id(same)] = pf
    out = [_entry(sig, proofs, maps, mono_maps, fib, syms, parts, states, positive, spow) for sig in every]
    exact = [sig for sig, e in zip(every, out) if e["level"] == "exact"]
    grp = group(exact, syms)
    orbit = None if grp is None else len(grp)
    # the proven maps account for every point counted: the reconstruction of the fiber adds nothing
    complete = k is not None and not false and orbit == k and all(e["level"] == "exact" for e in out)
    # the count of several experiments: below twice the orbit of the exact maps, which divides the size of the
    # fiber, it leaves the orbit; `single` is a count of one experiment equal to the orbit
    route, single = None, complete and not (me or {}).get("final") and not (me or {}).get("used")
    if me is not None and (me.get("used") or me.get("final")):
        route = me
    elif (
        me is not None
        and me.get("count")
        and orbit
        and not false
        and orbit <= me["count"] < 2 * orbit
        and all(e["level"] == "exact" for e in out)
        and (forced or not complete)
    ):
        route, complete, k = me, True, orbit
    # the exact count: the field fixed by the exact maps inside the field of the output coefficients
    # again with the group of all exact maps, where the reconstruction found more of them
    if (
        grp is not None
        and not spow
        and not (proof and proof["exact"])
        and (tried is None or len(grp) != len(tried))
        and not (route is not None and complete)
        and not series.inputs
        and not staged
        and not (obs and obs["complete"])
    ):
        t3 = time.monotonic()
        # the functions the first search proved in the field of the outputs hold for any group
        pre = (proof or {}).get("proven", [])
        proof = exact_fiber(ex, fib.orders, grp, ex_syms, inputs, consts, pre)
        timing["exact"] = round(timing.get("exact", 0.0) + time.monotonic() - t3, 2)
        if not proof["exact"]:
            series.pins = _pins(list(pre) + list(proof.get("proven") or []), series)
    if proof is not None and proof["exact"] and grp is not None:
        complete = True
        k = orbit
    counts = []
    if k is not None and not (me or {}).get("used"):
        counts = _domain_counts(fib, maps, k, points, coords, grp[1:] if complete else None)
    if k is None:
        k = next((c["complex"] for c in counts if c.get("complex")), None)
    cb = None
    if certified:
        cb = pinned["cert"]
    elif staged:
        cb = {"bound": tw["bound"], "why": tw["why"], "bits": tw["bits"], "count": tw["orbit"], "bezout": None}
    elif obs is not None and obs["complete"]:
        cb = obs["cert"]
    elif k is not None and not (proof and proof["exact"]):
        t4 = time.monotonic()
        if route is not None:
            # the experiments over Q: below twice the orbit, or at most their count modulo the prime
            cb = count_certificate(
                route["fiber"], route["count"], route["crit"], within=(orbit, 2 * orbit) if complete else None
            )
            if cb["bound"] is None and single:
                # the count of one experiment equals the orbit as well and may verify where the experiments do not
                one = count_certificate(fib, k, series.output_orders(2 * len(coords), PRIMES[0]))
                if one["bound"] is not None:
                    route, cb = None, one
        elif early is not None and quick is not None and fib is quick[0]:
            # the count over Q of the race with the exact search
            cb = early
        else:
            cb = count_certificate(fib, k, series.output_orders(2 * len(coords), PRIMES[0]))
        timing["verified"] = round(timing.get("verified", 0.0) + time.monotonic() - t4, 2)
        if cb["bound"] is None and k == 1 and route is None and str(cb.get("why")).startswith("no finite count over Q"):
            # a count of one modulo the prime without a count over Q: once more with ten times the cap of msolve
            t5 = time.monotonic()
            with work.caps(msolve_work=10 * work.CAPS["msolve_work"]):
                wide = count_certificate(fib, k, series.output_orders(2 * len(coords), PRIMES[0]))
            timing["verified_wide"] = round(time.monotonic() - t5, 2)
            if wide["bound"] is not None:
                cb = wide
            else:
                limits.append(f"the count over Q with ten times the cap msolve_work: {wide['why']}")
        # the group of the proven candidates, or of the exact maps where they account for the count
        sg = tgrp or (grp if complete and grp is not None and len(grp) > 1 else None)
        if cb["bound"] is None and k == (len(sg) if sg else 1) and (tw is None or sg is not tgrp) and (sg or not cand):
            # a count of one, or of the orbit of the exact maps, modulo the prime that the count over Q does not
            # verify: the stages may
            tw = _tower(parts, coords, series, positive, cand, limits, timing, sg)
            if tw is not None and tw["complete"] and tw["bound"] is not None:
                route, staged = None, True
                cb = {"bound": tw["bound"], "why": tw["why"], "bits": tw["bits"], "count": k, "bezout": None}
    if k is not None and orbit is not None and orbit < k:
        for c, g in power_coordinates(series).items():
            limits.append(
                f"{c} enters only as {c}^{g}: the fiber holds {c} -> zeta*{c} with zeta^{g} = 1, maps "
                "over Q(zeta) that the reconstruction over Q does not give"
            )
    relevant = [e for e in out if e.get("preserves_domain") is not False and e["level"] != "open"]
    # the fiber is the orbit of the group: a map that keeps the domain keeps the point inside, one that never does
    # moves it out
    count_domain = None
    if complete and grp is not None and orbit == k:
        keeps = [domain_conditions(fib, g)[0] for g in grp[1:]]
        if all(x is not None for x in keeps):
            count_domain = 1 + sum(keeps)
    limits += sorted(_CAPPED)
    if series.capped is not None:
        limits.append(
            f"the Taylor coefficients of the outputs up to order {series.capped} were not formed: "
            f"{series.meter.reason()}; the stages that need the orders of the rank criterion were skipped"
        )
    info = {
        "order": fib.order,
        "orders": dict(zip(series.labels, fib.orders)),
        "gap_order": fib.gap,
        "order_stable": stable,
        "count": k,
        "count_domain": count_domain,
        "count_bound": cb and cb["bound"],
        "counts": counts,
        "limits": limits,
        "reached": work.reached_caps() + sorted(_CAPPED),
        "failed": sorted(_FAILURES & {"error"}),
        "closed_forms": maps is not None,
        "count_final": complete,
        "fundamental_domain": fundamental_domain(
            coords, states, [{spy.Symbol(s): model_sympify(v) for s, v in e["map"].items()} for e in relevant]
        ),
        "candidates": cinfo,
        "timing": timing,
        "monodromy": mono,
        "certificate": certificate(
            out, orbit, k, counts, complete, cb, proof, route, _pinned_info(pinned), _tower_info(tw) if staged else None
        ),
    }
    if proof is not None and " cap" in str(proof.get("why")):
        # the exact search runs in another process
        info["reached"].append(f"the exact search: {proof['why']}")
    if tw is not None:
        info["certificate"]["tower"] = _tower_info(tw)
    if staged and tw.get("jumps"):
        info["certificate"].setdefault("proven", []).append(
            "the event times "
            + ", ".join(tw["jumps"])
            + " take one value on the fiber: an output coefficient at the start differs before and after the "
            "event, so the output is not analytic exactly at the event time (the lemma of the time of an event)"
        )
    if staged and tw.get("premise"):
        add_premise(info["certificate"], "generic_event_state", _EVENT_PREMISE)
    if staged and tw.get("crossing"):
        add_premise(info["certificate"], "generic_crossing_point", _CROSSING_PREMISE)
    if obs is not None:
        info["observer"] = obs["info"]
        if obs["complete"] and obs["premise"]:
            add_premise(info["certificate"], "generic_event_state", _EVENT_PREMISE)
    if me is not None:
        info["experiments"] = _route_info(me)
    if spow:
        _start_power_info(info, spow)
    return {"symmetries": out, "info": info}


def _entry(sig, proofs, maps, mono_maps, fib, syms, parts, states, positive, spow):
    """The result entry of the map `sig`: the state maps from `proofs` (by id) or proven here, and the stages that
    found it."""
    entry = {
        "map": {str(s): str(e) for s, e in sig.items() if e != s},
        "changes": [str(s) for s in syms if sig[s] != s],
    }
    pf = proofs[id(sig)] if id(sig) in proofs else None if spow else state_map_proof(parts, sig, states, positive)
    entry["level"] = "exact" if pf is not None else "checked"
    entry["found_by"] = [
        w
        for w, hit in (
            ("candidates", id(sig) in proofs),
            ("fiber", any(sig is m for m in maps or [])),
            ("monodromy", any(sig is m for m in mono_maps)),
        )
        if hit
    ]
    entry["state_maps"] = pf
    entry["preserves_domain"], entry["domain_conditions"] = domain_conditions(fib, sig)
    entry["fixed_set"] = fixed_set(sig)
    return entry


def _start_power_info(info, spow):
    """Add the free powers of states at 0 to the info and the certificate: every point of the fiber in the domain has
    the exponent of the given point, proven or under the premises named."""
    cert = info["certificate"]
    info["start_powers"] = []
    premises = []
    for sp in spow:
        pf = sp["proof"]
        premises += pf["premises"]
        info["start_powers"].append(
            {
                "state": sp["state"],
                "exponent": sp["alpha"],
                "order": sp["k"],
                "leading": pf["leading"],
                "observable": pf["observable"],
                "index": pf["index"],
                "coefficient": pf["coefficient"],
                "premises": list(pf["premises"]),
            }
        )
        cert.setdefault("proven", []).append(
            f"every point of the fiber in the domain has the exponent {sp['alpha']} of the point, by the lowest "
            f"exponent other than an integer of {pf['observable']}"
        )
    info["limits"].append(
        "the series of " + ", ".join(f"{sp['state']}^{sp['alpha']}" for sp in spow) + " are in t and in the "
        "layers (t^k)^(m alpha), with the normalized power (x/c_x)^alpha (info['discrete']['start_powers'])"
    )
    for text in premises:
        add_premise(cert, "start_power", text)


def _experiments(parts, coords, series, positive, floor, experiments, timing):
    """The result of multiexp.count(), with the run time recorded in timing."""

    from . import multiexp

    t = time.monotonic()
    me = multiexp.count(parts, coords, series, positive, floor, experiments)
    timing["experiments"] = round(time.monotonic() - t, 2)
    return me


def _final(me, floor, proven, cand):
    """Whether all candidates are proven and the count of the experiments is below twice the size of their orbit: the
    orbit divides the size of the fiber, which the count bounds."""
    return me is not None and bool(me.get("count")) and len(proven) == len(cand) and floor <= me["count"] < 2 * floor


def _verified(series, syms, large):
    """fewcoef.verified_functions() with the threads of msolve for the kernels, within the cap verified_entries of
    work.CAPS on the entries of the matrices reduced."""
    from . import fewcoef, ioproj

    rng = session.current().rng("discrete verified", tuple(series.coords))
    log, threads = [], ioproj.THREADS[0]
    ioproj.THREADS[0] = max(1, int(msolve._MSOLVE_THREADS))
    try:
        out = fewcoef.verified_functions(series, syms, large, work.CAPS["verified_entries"], rng, log)
    finally:
        ioproj.THREADS[0] = threads
    out["log"] = log
    return out


def _add_relation_bound(pinned, verified):
    """Add to the bound of the count the error probabilities of the verified relation if functions of the relation are
    counted: that no relation exists on the support, and per function counted that it is not the coefficient."""
    if verified is None:
        return
    pinned["relation"] = {
        k: verified.get(k)
        for k in ("terms", "reference", "functions", "exist", "checks", "trials", "kernels", "degree", "height", "why")
    }
    cb = pinned["cert"]
    used = [f for f in pinned["functions"] or [] if f in verified["checks"]]
    if cb is None or cb["bound"] is None or not used:
        return
    extra = verified["exist"] + sum(verified["checks"][f] for f in used)
    pinned["relation_bound"] = extra
    cb["count_bound"] = cb["bound"]
    cb["bound"] = cb["bound"] + extra


def _pinned_info(pinned):
    """The part of the result of pinned_count() that the certificate reports, None if this count was not performed."""
    if pinned is None:
        return None
    cb = pinned["cert"] or {}
    fib = pinned["fiber"]
    out = {
        "functions": pinned["functions"],
        "orders": dict(zip(fib.series.labels, fib.orders)) if fib else None,
        "count_modp": pinned["count"],
        "count": cb.get("count"),
        "count_bound": cb.get("bound"),
        "count_bits": cb.get("bits"),
        "bezout": cb.get("bezout"),
        "why": pinned["why"],
    }
    if pinned.get("relation") is not None:
        # the bound of the count over Q alone, and that of the verified relation, whose sum is count_bound
        out.update(
            relation=pinned["relation"],
            relation_bound=pinned.get("relation_bound"),
            count_bound_q=cb.get("count_bound", cb.get("bound")),
        )
    return out


def _tower(parts, coords, series, positive, cand, limits, timing, grp=None):
    """The result of tower.run() under the hypotheses of the stage tower. The entry "complete" states whether the stages
    modulo p pin every coordinate or, with the group `grp` of exact maps, every coordinate fixed by the group and the
    generators of the field fixed by it (the field of the invariants); None if the tower is not run."""
    from . import tower
    from .fieldproof import invariant_generators

    if series.inputs or (cand and grp is None):
        return None
    targets, moved = {}, []
    if grp is not None and len(grp) > 1:
        syms = [spy.Symbol(c) for c in coords]
        got = invariant_generators(grp, syms)
        if got is None:
            return None
        gens, mv = got
        targets = {k: tower.target_polys(g, syms) for k, g in enumerate(gens)}
        moved = [coords.index(str(s_)) for s_ in mv]
    t = time.monotonic()
    # one unit per segment: the coefficients at the start of a condition, and after an event at a known time
    # with the starts not known as new coordinates; a unit outside the hypotheses is left out
    units, ext, exact = tower.segment_units(parts, coords, positive)
    keep = [u for u in units if tower.applies(u) is None]
    if not keep:
        return None
    out = tower.run(keep, ext, positive, limits, need=range(len(coords)), exact=exact, targets=targets, moved=moved)
    out["complete"] = set(range(len(coords))) - set(moved) <= set(out["pinned"]) and set(targets) <= set(out["targets"])
    out["orbit"] = len(grp) if grp is not None else 1
    out["generators"] = [str(g) for g in (gens if targets else [])]
    out["jumps"] = [coords[i] for i in exact]
    read = [keep[c["unit"]] for c in out["claims"] if c.get("accepted") and keep[c["unit"]].free_starts]
    out["premise"] = any(not u.crossing for u in read)
    out["crossing"] = any(u.crossing for u in read)
    timing["tower"] = round(time.monotonic() - t, 2)
    return out


def add_premise(cert, kind, text):
    """Add the premise {"kind", "text"} to certificate["premises"]: the count is valid at the stated level under this
    premise."""
    premises = cert.setdefault("premises", [])
    if not any(p["kind"] == kind and p["text"] == text for p in premises):
        premises.append({"kind": kind, "text": text})


# a stage after an event draws the states there that are not known with the coordinates
_EVENT_PREMISE = (
    "the states at an event that the stages after it read and do not know are a generic point for those "
    "stages: the test over Q draws them with the coordinates, the model starts from their values"
)

_CROSSING_PREMISE = (
    "the point at which a trajectory crosses a switching surface is a generic point of that surface for the "
    "regime it enters: the test over Q draws it with the coordinates, the copy of the regime starts from it"
)


def _tower_info(tw):
    """The part of the result of tower.run() that the certificate reports."""
    if tw is None:
        return None
    claims = tw["claims"]
    return {
        "stages": len(claims),
        "orders": sorted({c["order"] for c in claims}),
        "pinned_modp": len(tw["pinned"]),
        "accepted": len(tw["accepted"]),
        "bits": tw["bits"],
        "count_bound": tw["bound"],
        "largest_system": max((c.get("largest", 0) for c in claims), default=0),
        "free_jets": max(((c.get("structure") or {}).get("free_jets", 0) for c in claims), default=0),
        "seconds": tw.get("seconds"),
        "why": tw["why"],
        "jumps": tw.get("jumps") or [],
        "premise": bool(tw.get("premise")),
        "generators": tw.get("generators") or [],
        "generators_accepted": len(tw.get("accepted_targets") or []),
    }


def _route_info(me):
    """The part of the result of multiexp.count() that info["discrete"]["experiments"] reports."""
    keys = ("why", "experiments", "orders", "count", "failed", "stable", "seconds", "first_integrals")
    return {k: me[k] for k in keys if k in me}


def _monic(P):
    """The polynomial {exponents: Fraction} divided by the coefficient of the largest exponent vector."""
    c = P[max(P)]
    return {m: v / c for m, v in P.items()}


def _pins(proven, series, names=False):
    """(num, den) in the coordinates of each proven function that depends on coordinates, with the known constants at
    the values of the series; with `names`, also the text of each function."""
    out, texts = [], []
    for f in dict.fromkeys(proven):
        e = spy.cancel(model_sympify(str(f)).xreplace(series.known))
        if not e.free_symbols or e.free_symbols - set(series.cs):
            continue
        num, den = spy.fraction(e)
        # f and a constant multiple of f are one equation
        P = tuple(_monic(_dict(x, series.cs)) for x in (num, den))
        if P not in out:
            out.append(P)
            texts.append(str(f))
    return (out, texts) if names else out


def power_coordinates(series):
    """{parameter: g}: the parameters that occur in every right-hand side, observable and start only in powers with
    exponents divisible by g > 2; g = 2 corresponds to the sign map, a rational map."""
    out = {}
    for pi, p in enumerate(series.params):
        exps = []
        for part in series.parts:
            ns = len(part["st"])
            for seg in part["segs"]:
                for N, D in list(seg["F"]) + list(seg["G"]):
                    exps += [m[ns + pi] for P in (N, D) for m in P]
                if "x0" in seg:
                    k = series.cs.index(p)
                    exps += [m[k] for v in seg["x0"] if v[1] is not None for P in v[1:] for m in P]
        g = math.gcd(*[e for e in exps if e]) if any(exps) else 0
        if g > 2:
            out[str(p)] = g
    return out


def _domain_counts(fib, maps, k, points, coords, proven=None):
    """Per point of the domain the count over the algebraic closure and the number of real points in the domain. With
    the elements `proven` of a group of proven maps whose orbit has `k` points, the fiber at a point is the orbit of the
    point."""
    rng = session.current().rng("discrete domain", tuple(coords))
    pts = (
        [domain_point(fib, rng) for _ in range(points)]
        if isinstance(points, int)
        else [{spy.Symbol(str(k_)): spy.Rational(str(v)) for k_, v in dict(pt).items()} for pt in points]
    )

    def count_at(pt):
        if proven is not None:
            boxes = _boxes_of_maps(fib, pt, proven, check=False)
            if boxes is not None:
                return None, boxes
        cc = (
            complex_count(fib, {s: v for s, v in pt.items()}, PRIMES[0])
            if all(v.q % PRIMES[0] for v in pt.values())
            else None
        )
        # where the maps account for every point counted, the point and the images are the fiber, exactly
        boxes = _boxes_of_maps(fib, pt, maps) if maps is not None and cc == k == len(maps) + 1 else None
        return cc, boxes if boxes is not None else real_points(fib, pt)

    # msolve gains little from threads: the points run as processes of one thread each
    workers = max(1, min(int(msolve._MSOLVE_THREADS), len(pts)))
    with msolve.msolve_threads(1):
        if workers > 1:
            with ThreadPoolExecutor(workers) as ex:
                done = list(ex.map(count_at, pts))
        else:
            done = [count_at(pt) for pt in pts]
    counts = []
    for pt, (cc, boxes) in zip(pts, done):
        if boxes is None:
            counts.append(
                {"point": {str(s): str(v) for s, v in pt.items()}, "complex": cc, "real": None, "in_domain": None}
            )
            continue
        dom = [in_domain(fib, b) for b in boxes]
        counts.append(
            {
                "point": {str(s): str(v) for s, v in pt.items()},
                "complex": cc,
                "real": len(boxes),
                "in_domain": sum(d is True for d in dom),
                "undecided": sum(d is None for d in dom),
            }
        )
    return counts


def _sparse_deg(P):
    return max((sum(e for _, e in mm) for mm in P), default=0)


def _fiber_degrees(fib):
    """The total degrees in (theta, u) of the fiber equations of docs/method/global.rst, "The verified count": the
    equations of the model, the saturation, and the output equations with the Taylor coefficients over one denominator,
    whose degrees in theta follow from the recursion of the series applied to degree bounds; None at a pole."""
    A = Atoms()
    try:
        outs = fib.series._outputs([Deg(A, 1) for _ in fib.series.cs], fib.order, 0, Deg.const(A, 1), Deg.const(A, 0))
    except ZeroDivisionError:
        outs = None
    if outs is None:
        return None
    # per Taylor coefficient the coefficients in eps or in the layers of a free power of a state at 0
    vals = [[list(y[k]) for k in range(n + 1)] for y, n in zip(outs, fib.orders)]
    dq, nums = common([v for row in vals for ks in row for v in ks])
    it = iter(nums)
    bnum = [[[next(it) for _ in ks] for ks in row] for row in vals]
    degs = [_sparse_deg(P) for P in fib.static] + [1 + sum(_sparse_deg(f) for f in fib.sat)]
    # a pin num(x) den(theta) - den(x) num(theta)
    degs += [2 * max(_sparse_deg(_sparse(n)), _sparse_deg(_sparse(d))) for n, d in fib.series.pins]
    for (E, M), b, n in zip(fib.outs, bnum, fib.orders):
        for k in range(n + 1):
            for m in range(len(M[k])):
                terms = [
                    _sparse_deg(E[l_][a]) + b[k - l_][m - a]
                    for l_ in range(k + 1)
                    for a in range(m + 1)
                    if a < len(E[l_]) and E[l_][a] and m - a < len(b[k - l_]) and b[k - l_][m - a] is not None
                ]
                if M[k][m]:
                    terms.append(_sparse_deg(M[k][m]) + dq)
                if terms:
                    degs.append(max(terms))
    return degs


class _AllDigits:
    """Context for the conversion of integers of any length to text, since the points of the verified count reach
    thousands of digits."""

    def __enter__(self):
        self.limit = sys.get_int_max_str_digits()
        sys.set_int_max_str_digits(0)

    def __exit__(self, *exc):
        sys.set_int_max_str_digits(self.limit)


def _x_bezout(fib):
    """The Bezout number of n equations c(x) = c(theta) of output coefficients and pins, cleared, whose gradients in x
    are independent, and of w s(x) = 1, s the product of the coordinates and of the denominators at the start; None if
    the rows are not found or a state at 0 has a free power (docs/method/global.rst, "The verified count")."""
    series = fib.series
    if series.start_powers:
        # the leading coefficient of the base of a free power is a factor of the saturation in the jets
        return None
    # a coordinate pinned to the value at the point is the equation x_i = theta_i, of degree one
    pinned = [
        i
        for i in range(len(series.cs))
        for n, d in series.pins
        if d == {(0,) * len(series.cs): 1} and n == {tuple(int(j == i) for j in range(len(series.cs))): 1}
    ]
    # the rows of the outputs, and the rows of the pins before those of the outputs: the smaller product
    got = [_row_degrees(series, series.rank_rows(2 * len(series.cs), PRIMES[0], skip=sorted(set(pinned))))]
    if series.pins:
        got.append(_row_degrees(series, series.rank_rows(2 * len(series.cs), PRIMES[0], pins=True)))
    got = [d for d in got if d is not None]
    if not got:
        return None
    degs = min(got, key=math.prod)
    # the saturation in x alone: the starts substituted into the denominators of the right-hand sides and the
    # observables
    syms = [spy.Symbol(c) for c in series.coords]
    # the total degree of a product is the sum over the factors, each expanded alone
    factors = []
    for part in series.parts:
        seg = part["segs"][0]
        start = [spy.sympify(v[0]) if v[0] is not None else spy.Symbol(str(x)) for x, v in zip(part["st"], seg["x0"])]
        gens = list(part["st"]) + list(series.params)
        vals = dict(zip(gens, start + list(series.params)))

        def ev(Pd):
            return sum(
                (
                    spy.Rational(c.numerator, c.denominator) * spy.prod([g**e for g, e in zip(gens, m)])
                    for m, c in Pd.items()
                ),
                spy.Integer(0),
            ).xreplace(vals)

        dens = (
            [spy.fraction(spy.together(v))[1] for v in start]
            + [ev(D) for _, D in seg["F"]]
            + [ev(E) for _, E in seg["G"]]
        )
        for d in dens:
            factors += list(spy.fraction(spy.together(d)))
    try:
        ds = len(syms) + sum(spy.Poly(spy.expand(f), *syms).total_degree() for f in factors if f != 0)
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return None
    return (1 + ds) * math.prod(degs)


def _pin_degree(pin):
    """The degree of num(x) den(theta) - num(theta) den(x) in (theta, x) for a pin (num, den)."""
    return sum(max((sum(m) for m in P), default=0) for P in pin)


def _row_degrees(series, rows):
    """The degrees in (theta, x) of the equations of the rows of rank_rows(): num(x) den(theta) - num(theta) den(x)
    of an output coefficient or a pin; None without rows."""
    if rows is None:
        return None
    A = Atoms()
    top = max((k for j, k in rows if j != "pin"), default=0)
    try:
        outs = series._outputs([Deg(A, 1) for _ in series.cs], top, 0, Deg.const(A, 1), Deg.const(A, 0))
    except ZeroDivisionError:
        return None
    if outs is None:
        return None
    degs = []
    for j, k in rows:
        if j == "pin":
            degs.append(max(1, _pin_degree(series.pins[k])))
            continue
        v = outs[j][k][0]
        degs.append(max(1, v.dn + A.of(v.den)))
    return degs


def q_count(fib, point):
    with _AllDigits():
        return _q_count(fib, point)


def _q_count(fib, point):
    """The number of points of the fiber over the complex numbers at the rational `point`, from the rational
    parametrization of msolve over Q per block; None on failure or a block of positive dimension."""
    try:
        sysd = fib.system(point, eliminate=True)
    except FiberTooLargeError:
        return None
    if sysd is None:
        return 0
    n = 1
    for block in sysd["blocks"]:
        try:
            k = _staged_count(fib, block["idx"], block["polys"], block["sat"], 0)
        except FiberTooLargeError:
            return None
        if k is None:
            return None
        n *= k
    return n


def count_certificate(fib, k, crit, within=None):
    """{"bound", "why", "bits", "count", "bezout"}: the count repeated over Q at a random integer point, and the
    probability that the fiber at a generic point has more than `k` points (docs/method/global.rst, "The verified
    count"); bound is None if the result does not apply, with the reason. With `within` = (lo, hi), the bound is valid
    for the count over Q if lo <= count < hi, and `count` is that count."""
    out = {"bound": None, "why": None, "bits": None, "count": None, "bezout": None}
    series = fib.series
    if series.has_events or fib.gap:
        out["why"] = "the bound covers models without events"
        return out
    if any(seg.get("free") or seg.get("on") is not None for part in series.parts for seg in part["segs"]):
        out["why"] = "the bound covers models without switches and free starts"
        return out
    if series.inputs:
        from .uinputs import count_certificate as with_inputs

        return with_inputs(fib, k, out)
    if crit is None or any(o < c for o, c in zip(fib.orders, crit)):
        out["why"] = "the orders are below those of the rank criterion"
        return out
    degs = _fiber_degrees(fib)
    if degs is None:
        out["why"] = "the Taylor coefficients have a pole"
        return out
    D = math.prod(max(1, int(d)) for d in degs)
    nu = len(fib.allnames) + 1
    # the variety in the coordinates and w alone, where the Bezout number is smaller
    Dx = _x_bezout(fib)
    if Dx is not None and (len(fib.names) + 1 + 2 * Dx) * Dx < (nu + 2 * D) * D:
        D, nu = Dx, len(fib.names) + 1
    out["bezout"] = D
    deg = (nu + 2 * D) * D
    # logarithms of integers: the Bezout number can pass the range of a float
    bits = max(_MIN_BITS, math.ceil(math.log2(deg) - math.log2(_VERIFIED_AIM)))
    if bits > _VERIFIED_BITS:
        out["why"] = f"the point would need coordinates of {bits} bits for a bound below {_VERIFIED_AIM:g}"
        return out
    out["bits"] = bits
    rng = session.current().rng("verified count", tuple(fib.coords))
    pt = {s: spy.Integer(rng.randint(1, 2**bits)) for s in fib.syms}
    # msolve over Q per block, plain and then with the separating form
    k2 = q_count(fib, pt)
    out["count"] = k2
    if not k2:
        out["why"] = f"no finite count over Q at the random integer point of {bits} bits" + (
            f": {no_count_reason(fib.order)}" if k2 is None and _FAILURES & {"size", "lift"} else ""
        )
        return out
    if within is None and k2 != k:
        out["why"] = f"the count over Q at a random integer point is {k2}, not {k}"
        return out
    if within is not None and not within[0] <= k2 < within[1]:
        out["why"] = f"the count over Q at a random integer point is {k2}, not from {within[0]} to {within[1] - 1}"
        return out
    out["bound"] = 2.0 ** (math.log2(deg) - bits)
    return out


def certificate(entries, orbit, k, counts, complete, cb=None, exact=None, route=None, pinned=None, tower=None):
    """The certificate of the result: the invariance proven per map, the size of the orbit, and the count: exact by the
    field of the outputs (`exact`, of fieldproof.exact_fiber), verified with the error bound `cb` of
    count_certificate(), or checked, i.e. the count modulo the prime without an error bound. With `route`, of
    multiexp.count(), the count is that of several experiments, which bounds the fiber of one experiment if no rational
    first integral exists. With `pinned`, of _pinned_info(), the count is that of the fiber of the functions proven in
    the field of the outputs and the output coefficients at low orders."""
    # a point of the domain whose fiber is read from the orbit has no count over the algebraic closure
    agree = [c["complex"] for c in counts if c.get("complex") is not None]
    cb = cb or {"bound": None, "why": None}
    exact = exact or {"exact": False, "why": None}
    bound = None if exact.get("exact") else cb.get("bound")
    out = {
        "invariance": [
            {"map": e["map"], "proven": e["level"] == "exact", "state_maps": e.get("state_maps")} for e in entries
        ],
        "identities": "f(phi(x), sigma(theta)) = Dphi(x) f(x, theta), h(phi(x), sigma(theta)) = h(x, theta) and "
        "phi(x0(theta)) = x0(sigma(theta)), in every segment and through every event, as identities "
        "of rational functions over Q, or over Q(i) for a map with complex coefficients, checked by "
        "cancellation",
        "orbit": orbit,
        "count": k,
        "prime": PRIMES[0],
        "counts_at_points": agree,
        "proven": [
            "the invariance of every map at level exact",
            f"the orbit of a generic point under the group of the exact maps has {orbit} points",
        ],
        "exact": exact,
        "count_bound": bound,
        "count_bound_why": None if exact.get("exact") else cb.get("why"),
        "count_bits": cb.get("bits"),
        "bezout": cb.get("bezout"),
    }
    if exact.get("exact"):
        out["proven"].append(
            "the field fixed by the exact maps lies in the field of the output coefficients, so "
            f"the fiber at a generic point is the orbit of {orbit} points"
        )
        out["level"] = "exact"
        return out
    if pinned is not None:
        out["pinned"] = pinned
    if tower is not None:
        out["tower"] = tower
        out["proven"].append(
            "a coordinate with one value on the points of a system formed from the equations of one condition, the "
            "pins of the stages before and a cut at rational values, all in the field of the output coefficients, "
            "lies in that field and takes one value on the fiber (the pin by descent of the stage tower)"
        )
        if tower.get("generators"):
            out["proven"].append(
                "a function of the coordinates with one value on such a system lies in the field of the output "
                "coefficients in the same way; where every coordinate the exact maps fix and the generators of the "
                "field they fix (under tower.generators) lie there, that field is the field of the output "
                f"coefficients and the fiber at a generic point is the orbit of {orbit} points"
            )
    used = pinned is not None and pinned["count_bound"] is not None and route is None
    if used:
        out["proven"].append(
            f"the {len(pinned['functions'])} functions under pinned lie in the field of the output coefficients (the "
            "relations and generators under exact"
            + (
                ", and for the functions under pinned.relation the relation of the projection there, verified"
                if pinned.get("relation_bound") is not None
                else ""
            )
            + "), so they take one value on the fiber, which lies in the solutions of these functions and the output "
            "coefficients up to the orders under pinned"
        )
        if complete:
            out["proven"].append(
                f"the orbit of {orbit} point{'' if orbit == 1 else 's'} divides the size of the "
                f"fiber, and a count below {2 * orbit} leaves the orbit"
            )
    if route is not None:
        K, fi = route["experiments"], route["first_integrals"]
        out["route"] = {"experiments": K, "orders": route["orders"], "count": route["count"], "first_integrals": fi}
        out["proven"].append(
            "no nonconstant rational first integral at a generic point: the eigenvalues of the Jacobian at an "
            f"equilibrium over {fi['field']} at one point of the parameters are linearly independent over Z "
            "(Cong, Llibre and Zhang 2011, Theorem 1), and a first integral at a generic point would give one there"
        )
        out["proven"].append(
            f"so the values of the parameters and the starts of the first of {K} experiments with shared parameters "
            "and free starts, over their fiber, are the fiber of one experiment"
        )
        if complete:
            out["proven"].append(
                f"the orbit of {orbit} point{'' if orbit == 1 else 's'} divides the size of the "
                f"fiber, and a count below {2 * orbit} leaves the orbit"
            )
    if bound is None:
        out["unbounded"] = (
            "the number of solutions modulo the prime at a random point stands for the number over the "
            "complex numbers at a generic point; no error bound is proven"
        )
        why = [w for w in (exact.get("why"), cb.get("why")) if w]
        out["count_bound_why"] = "; ".join(why) or None
    elif used:
        n = cb["count"]
        top = max(pinned["orders"].values())
        out["bounded"] = (
            f"the count of the proven functions and the output coefficients up to order {top} over Q "
            f"at a random integer point is {n}, so the fiber at a generic point has at most {n} "
            f"point{'' if n == 1 else 's'}, except with probability at most {bound:.3g}"
            + (
                f", of which {pinned['relation_bound']:.3g} for the verified relation"
                if pinned.get("relation_bound") is not None
                else ""
            )
        )
    elif tower is not None:
        what = (
            "every coordinate the exact maps fix and every generator of the field they fix"
            if tower.get("generators")
            else "every coordinate"
        )
        fiber = f"the orbit of {orbit} points" if orbit and orbit > 1 else "the point"
        out["bounded"] = (
            f"the {tower['stages']} stages modulo the prime pin {what}, and the test over Q at a random "
            f"integer point of {tower['bits']} bits accepts every claim, so the fiber at a generic point is {fiber}, "
            f"except with probability at most {bound:.3g} (the verified pin of the stage tower)"
        )
    elif route is not None:
        n = cb["count"]
        out["bounded"] = (
            f"the count of the {route['experiments']} experiments over Q at a random integer point is "
            f"{n}, at least the number of values of the parameters and the starts of the first there, so "
            f"the fiber of one experiment at a generic point has at most {n} point"
            f"{'' if n == 1 else 's'}, except with probability at most {bound:.3g}"
        )
    else:
        out["bounded"] = (
            f"the fiber at a generic point has at most {k} points, except with probability at most "
            f"{bound:.3g} (the count over Q at a random integer point)"
        )
    out["level"] = (
        ("verified" if bound is not None else "checked")
        if complete
        else ("excess" if k is not None and orbit is not None and orbit < k else "open")
    )
    return out


def observed_states(f, g, events=()):
    """The states on which the observables depend through the right-hand sides and the event values, in the order of
    `f`; no other state affects the output."""
    reads = {x: set(get_symbols([str(e)])) for x, e in f.items()}
    for e in events:
        reads.setdefault(e["var"], set()).update(get_symbols([str(e["value"])]))
    seen, todo = set(), set(get_symbols([str(v) for v in g.values()])) & set(f)
    while todo:
        x = todo.pop()
        seen.add(x)
        todo |= (reads.get(x, set()) & set(f)) - seen
    return [x for x in f if x in seen]


def resting_exchange(conds, inputs, coords, fixed=(), positive=True, texts=(), nonzero=()):
    """([{state: resting value}] per condition, parametrization) for conditions at rest whose balances have no closed
    form: a joint steady-state parametrization (restchart.rest_exchange). The resting value of a state is shared by the
    conditions whose balances at their starts agree on every state on which it depends, and is a new coordinate
    otherwise. The new resting values of a condition form one stage or, if that fails, one stage per block of them that
    depends on the others only through the preceding blocks. An exponential exp(n d), n an integer, of a coordinate d
    that occurs in `texts` only in such exponentials is the power E^n of E = exp(d); the balances may be solved for E in
    exchange, with d = log(E) in the parametrization. A ValueError is raised if no parametrization is found."""
    from .relax import _fresh
    from .restchart import rest_exchange

    zero = {spy.Symbol(u): spy.Integer(0) for u in inputs}
    taken = set(coords) | {str(s) for f, _ in conds for x, e in f.items() for s in model_sympify(str(e)).free_symbols}
    taken |= {x for f, _ in conds for x in f}
    keyR, bal, per, stages, fine = {}, {}, [], [], []
    for f, ic in conds:
        rhs = {spy.Symbol(x): model_sympify(str(e)).xreplace(zero) for x, e in f.items()}
        start = _rest_starts(rhs, ic, inputs, coords, nonzero)
        U = [x for x in rhs if x not in start]
        b = {x: spy.expand(rhs[x].xreplace(start)) for x in U}
        deps = {x: b[x].free_symbols & set(U) for x in U}
        names, new = {}, []
        for x in U:
            seen, todo = {x}, [x]
            while todo:
                for y in deps[todo.pop()] - seen:
                    seen.add(y)
                    todo.append(y)
            key = (x, tuple(sorted((str(y), str(b[y])) for y in seen)))
            if key not in keyR:
                keyR[key] = _fresh(f"si_{x}_rest", taken)
                new.append(keyR[key])
            names[x] = keyR[key]
        for x in U:
            bal.setdefault(names[x], b[x].xreplace(names))
        per.append((start, names))
        if new:
            stages.append(new)
            # the blocks of the new resting values, those they read first
            state = {names[x]: x for x in U}
            edges = [(r, names[y]) for r in new for y in deps[state[r]] if names[y] in new and names[y] != r]
            fine += strongly_connected_components((new, edges))
    cs = {spy.Symbol(c) for c in coords}
    one = _exp_only([model_sympify(str(t)) for t in texts], cs) - {spy.Symbol(c) for c in fixed}
    E = {d: spy.Symbol(f"si_exp_{d}") for d in sorted(one, key=str)}

    def powers(a):
        # exp(n d + r) = E^n exp(r)
        mono, left = spy.Integer(1), []
        for t in spy.Add.make_args(spy.expand(a.args[0])):
            c, d = t.as_coeff_Mul()
            if d in E and c.is_Integer:
                mono *= E[d] ** c
            else:
                left.append(t)
        return mono * spy.exp(spy.Add(*left))

    bal = {r: e.replace(lambda a: isinstance(a, spy.exp) and a.free_symbols <= cs, powers) for r, e in bal.items()}
    # an exponential of coordinates left is one new symbol, the coordinates inside it stay
    exps = sorted({a for e in bal.values() for a in e.atoms(spy.exp) if a.free_symbols <= cs}, key=str)
    to = {a: spy.Dummy(f"e{k}") for k, a in enumerate(exps)}
    back = {v: k for k, v in to.items()}
    inside = [str(c) for a in exps for c in a.free_symbols]
    pos = positive if positive is True else list(positive or ()) + [str(v) for v in E.values()]
    args = ({r: e.xreplace(to) for r, e in bal.items()}, sorted(coords) + [str(v) for v in E.values()])
    args += (list(fixed) + inside, pos)
    try:
        try:
            free, exch, solved = rest_exchange(*args, stages)
        except ValueError:
            if len(fine) == len(stages):
                raise
            free, exch, solved = rest_exchange(*args, fine)
    except ValueError:
        raise ValueError(
            "no coordinates enter the balances of "
            + ", ".join(sorted({str(x) for x, _ in keyR}))
            + " linearly with an invertible coefficient matrix"
        ) from None
    named = {v: d for d, v in E.items()}
    # an exponential not solved stays an exponential
    back.update({v: spy.exp(d) for d, v in E.items()})
    exch = {named.get(c, c): (spy.log(v) if c in named else v).xreplace(back) for c, v in exch.items()}
    solved = {r: v.xreplace(back) for r, v in solved.items()}
    state = {r: x for (x, _), r in keyR.items()}
    rest, count = {}, {}
    for r in free:
        x = str(state[r])
        k = count[x] = count.get(x, -1) + 1
        rest[x if k == 0 else f"{x}@{k}"] = r
    outs = []
    for start, names in per:
        out = {str(x): str(v) for x, v in start.items()}
        out.update({str(x): str(solved.get(r, r)) for x, r in names.items()})
        outs.append(out)
    return outs, {"rest": rest, "exchanged": exch}


def _rest_starts(rhs, ic, inputs, coords, nonzero=()):
    """{state: resting value} of the states whose resting value does not require the solution of the remaining balances;
    the states of `nonzero` (``free_initial``) are not set to zero."""
    from .core import _rest_zeros

    start = {}
    for x, e in rhs.items():
        if str(x) in inputs:
            start[x] = spy.Integer(0)
        elif str(x) in coords:
            start[x] = x
        elif e == 0:
            start[x] = model_sympify(str(ic.get(str(x), x)))
    free = {str(x): str(e.xreplace(start)) for x, e in rhs.items() if x not in start}
    start.update({spy.Symbol(z): spy.Integer(0) for z in _rest_zeros(free, None, [], tuple(nonzero))})
    U = [x for x in rhs if x not in start]
    start.update(_forced_rest([spy.fraction(spy.together(rhs[x].xreplace(start)))[0] for x in U], U))
    return start


def _exp_only(exprs, cs):
    """The coordinates of `cs` that occur in `exprs` only inside exponentials, as integer multiples in the exponent."""
    seen, bad = set(), set()
    for e in exprs:
        for a in e.atoms(spy.exp):
            for t in spy.Add.make_args(spy.expand(a.args[0])):
                c, d = t.as_coeff_Mul()
                if d in cs and c.is_Integer:
                    seen.add(d)
                else:
                    bad |= t.free_symbols & cs
        bad |= e.replace(lambda a: isinstance(a, spy.exp), lambda a: spy.Integer(2)).free_symbols & cs
    return seen - bad


def resting_start(f, ic, inputs, coords, positive=True, nonzero=()):
    """{state: resting value} of a condition at rest, the inputs at zero: a state that is a coordinate has a free
    resting value, a state without dynamics rests at the initial value, the states at zero at rest in the local analysis
    rest at zero (none of `nonzero`, ``free_initial``), and the others solve the balances over Q(theta), provided that
    these have one rational solution with the maximum number of nonzero states and none shown to be negative on the
    declared domain `positive`. A ValueError is raised if there is no such solution, for balances not rational in the
    states, and past the caps rest_terms, rest_bezout and rest_block of work.CAPS."""
    zero = {spy.Symbol(u): spy.Integer(0) for u in inputs}
    rhs = {spy.Symbol(x): model_sympify(str(e)).xreplace(zero) for x, e in f.items()}
    start = _rest_starts(rhs, ic, inputs, coords, nonzero)
    out = {str(x): str(v) for x, v in start.items()}
    out.update({x: str(ic.get(x, x)) for x in f if x not in inputs and x not in coords and rhs[spy.Symbol(x)] == 0})
    U = [x for x in rhs if x not in start]
    if not U:
        return out
    bal = [spy.fraction(spy.together(rhs[x].xreplace(start)))[0] for x in U]
    # a transcendental balance in the states has no rational closed form for sympy to find, only a long search
    odd = [str(x) for x, e in zip(U, bal) if not e.is_polynomial(*U)]
    if odd:
        from .rationalize import NotRationalError

        raise NotRationalError(
            "discrete() under equilibrate needs a resting state with one rational closed form in "
            f"the coordinates; the balances of {', '.join(odd)} are not rational in the states"
        )
    bal = [b for b in bal if b != 0]
    lin = _linear_rest(bal, U)
    if lin is False:
        raise NoClosedRestError(
            f"discrete() under equilibrate does not solve the balances of {', '.join(map(str, U))}: "
            f"the bound on the terms of their elimination is past the cap rest_terms of {work.CAPS['rest_terms']}"
        )
    if lin is not None:
        out.update({str(x): str(v) for x, v in lin.items()})
        return out
    cap = work.CAPS["rest_bezout"]
    bezout = math.prod(max(1, spy.Poly(e, *U).total_degree()) for e in bal if e != 0)
    if bezout > cap:
        raise NoClosedRestError(
            f"discrete() under equilibrate does not solve the balances of {', '.join(map(str, U))}: "
            f"their Bezout number {bezout} in the states is past the cap rest_bezout of {cap}"
        )
    block = _largest_block(bal, U)
    cap = work.CAPS["rest_block"]
    if block > cap:
        raise NoClosedRestError(
            f"discrete() under equilibrate does not solve the balances of {', '.join(map(str, U))}: "
            f"their largest coupled block of {block} states is past the cap rest_block of {cap}"
        )
    sols = _solve_balances(bal, U)
    sols = [
        s for s in sols if set(s) >= set(U) and not any(v.has(spy.I) or v.free_symbols & set(U) for v in s.values())
    ]
    sols = [s for s in sols if not any(_negative(s[x], positive) for x in U)]
    if sols:
        best = max(sum(s[x] != 0 for x in U) for s in sols)
        sols = [s for s in sols if sum(s[x] != 0 for x in U) == best]
    # an exponential of the coordinates is left to the rational form of the fiber (rationalize)
    if len(sols) != 1 or not all(
        _rational(
            sols[0][x].replace(lambda a: isinstance(a, spy.exp) and _rational(a.args[0]), lambda a: spy.Integer(2))
        )
        for x in U
    ):
        raise ValueError(
            "discrete() under equilibrate needs a resting state with one rational closed form in the "
            f"coordinates; the balances of {', '.join(map(str, U))} have {len(sols)} such solutions"
        )
    out.update({str(x): str(spy.cancel(sols[0][x])) for x in U})
    return out


def _negative(v, positive):
    """Whether the signs of the coefficients prove `v` negative on the whole domain declared by `positive`."""
    if positive is False or v == 0:
        return False
    sign = 1
    for part in spy.fraction(spy.cancel(spy.together(v))):
        syms = sorted(part.free_symbols, key=str)
        if positive is not True and not all(is_positive(str(x), positive) for x in syms):
            return False
        try:
            cs = spy.Poly(part, *syms).coeffs() if syms else [part]
        except spy.PolynomialError:
            return False
        if not all(c.is_Rational for c in cs) or len({c > 0 for c in cs}) != 1:
            return False
        sign *= 1 if cs[0] > 0 else -1
    return sign < 0


def _forced_rest(bal, U):
    """{state: value} of the states of `U` that have the same value in every solution of the balances `bal`."""
    sol, todo = {}, dict(zip(U, bal))
    cap = work.CAPS["rest_terms"]
    while True:
        hit = None
        for x, e in todo.items():
            e = e.xreplace(sol)
            if sol and _fraction_bound(e)[0] > _REST_BOUND * cap:
                continue
            num = spy.fraction(spy.together(e))[0] if sol else e
            left = num.free_symbols & set(todo)
            for u in sorted(left, key=str) if len(left) == 1 else ():
                try:
                    P = spy.Poly(num, u)
                except spy.PolynomialError:
                    continue
                if P.degree() == 1:
                    hit = (x, u, P)
        if hit is None:
            return sol
        x, u, P = hit
        v = cancel(-P.coeff_monomial(1) / P.coeff_monomial(u))
        n, d = spy.fraction(v)
        if len(spy.Add.make_args(spy.expand(n))) + len(spy.Add.make_args(spy.expand(d))) > cap:
            return sol
        sol[u] = v
        del todo[x]


def _linear_rest(bal, U):
    """{state: resting value} if every balance has degree at most one in the states `U` and the linear system has one
    solution over Q(theta), solved by sparse elimination over that field (restchart.sparse_solve); None otherwise, and
    False if the bound on the number of terms of the elimination exceeds the cap rest_terms."""
    from .restchart import sparse_solve

    polys = [spy.Poly(e, *U) for e in bal]
    if len(polys) != len(U) or any(P.total_degree() > 1 for P in polys):
        return None
    unit = [tuple(int(i == j) for i in range(len(U))) for j in range(len(U))]
    A = [[P.coeff_monomial(m) for m in unit] for P in polys]
    b = [-P.coeff_monomial((0,) * len(U)) for P in polys]
    others = sorted(set().union(*[e.free_symbols for e in bal]) - set(U), key=str)
    # a nonzero determinant at one integer point shows it nonzero over Q(theta); a zero there leaves the solver
    rng = session.current().rng("linear rest", tuple(map(str, others)))
    at = {s: spy.Integer(rng.randint(2, 10**6)) for s in others}
    if spy.Matrix(A).xreplace(at).rank() < len(U):
        return None
    sol = sparse_solve(spy.Matrix(A), spy.Matrix(b))
    if sol is None:
        return False
    return {u: sol[i] for i, u in enumerate(U)}


def _largest_block(bal, U):
    """The number of states of the largest strongly connected block of the balances `bal`, each assigned to the state at
    the same position in `U`, with an edge to every state that the balance contains."""
    edges = [(x, y) for x, e in zip(U, bal) for y in e.free_symbols & set(U) if y != x]
    return max(len(c) for c in strongly_connected_components((U, edges)))


def _solve_balances(bal, U):
    """The solutions of the balances `bal` in the states `U` computed by SymPy; empty if SymPy fails."""
    try:
        return spy.solve(bal, U, dict=True)
    except (NotImplementedError,) + SYMPY_FAILS as exc:
        sympy_fail(exc)
        return []


def _rational(e):
    """Whether `e` is a rational function, without roots or other functions."""
    return all(p.exp.is_Integer for p in e.atoms(spy.Pow)) and not e.atoms(spy.Function)
