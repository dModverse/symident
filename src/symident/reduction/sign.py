"""Signs and positivity over the declared domain."""

import contextlib
import copy
import math
import pickle
import re
import warnings
from fractions import Fraction

import numpy as np
import sympy as spy

from .. import state
from ..errors import SYMPY_FAILS, LimitError, sympy_fail
from ..sym.factor import cancel, factor, factor_list, size
from ..sym.invariants import SIMPLIFY_NODES, root_fraction
from .expr import RADICAL_NODES, fraction_of, free_syms, red_locals, red_sympify

# term products of the expansion of a square that decides the sign of a sum with one root
SQUARE_WORK = 20000


def entry_class(e):
    """'yes', 'root' (a non-integer rational power) or 'no' for an entry outside rational/exp/log."""
    try:
        fnames = {type(f).__name__ for f in e.atoms(spy.Function)}
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return "no"
    if fnames and not fnames <= {"exp", "log"}:
        return "no"
    root = False
    for pw in e.atoms(spy.Pow):
        if not pw.exp.is_Rational:
            return "no"
        if not pw.exp.is_Integer:
            root = True
    return "root" if root else "yes"


def outside_bounds(entries, real=()):
    """Whether the coordinate values `entries` violate a declared bound at a random point; a preference, not a proof."""
    import random

    if not DOMAIN.get("bounds"):
        return False
    from ..sym.parse import model_sympify

    vals = {k: model_sympify(str(v)) for k, v in entries.items()}
    syms = sorted({x for v in vals.values() for x in v.free_symbols}, key=str)
    rng = random.Random(len(syms))
    for _ in range(5):
        pt = {
            x: spy.Rational(rng.randint(1, 50), rng.randint(1, 50)) * (rng.choice((1, -1)) if str(x) in real else 1)
            for x in syms
        }
        at = {spy.Symbol(k): v.xreplace(pt) for k, v in vals.items()}
        for h in DOMAIN["bounds"]:
            try:
                hv = model_sympify(str(h)).xreplace(at)
            except SYMPY_FAILS as exc:
                sympy_fail(exc)
                continue
            if hv.is_number and hv.is_real and hv <= 0:
                return True
    return False


def inside_bounds(entries, invariants, names, support, tries=40):
    """Whether `entries` yield positive coordinates inside the declared bounds at sampled points; a preference only."""
    import random

    from ..sym.parse import model_sympify

    bounds = [model_sympify(str(h)) for h in DOMAIN.get("bounds") or []]
    vals = {k: model_sympify(str(v)) for k, v in entries.items()}
    rng = random.Random(len(support))
    pos = positive_set()
    seen = 0
    for _ in range(tries):
        pt = {spy.Symbol(v): spy.Rational(rng.randint(1, 99), 100) * (rng.choice((1, 10))) for v in support}
        if not all((h.xreplace(pt).is_positive is True) for h in bounds if h.free_symbols <= set(pt)):
            continue
        at = {spy.Symbol(n): spy.sympify(I).xreplace(pt) for n, I in zip(names, invariants)}
        sol = {k: v.xreplace(at) for k, v in vals.items()}
        if any(not x.is_number for x in sol.values()):
            return False
        for k, x in sol.items():
            if (pos is None or k in set(pos)) and not (x.is_real and x > 0):
                return False
        full = {spy.Symbol(k): x for k, x in sol.items()}
        if any(h.xreplace(full).is_positive is False for h in bounds):
            return False
        seen += 1
    return seen > 0


def _numeric(Is, vals, names):
    """A float test that the entries `need` are positive and finite at a point, None where SymPy yields none."""
    import math

    def fn(e):
        xs = sorted(e.free_symbols, key=str)
        return spy.lambdify(xs, e, "math"), [str(x) for x in xs]

    try:
        fI, fE = [fn(I) for I in Is], {k: fn(e) for k, e in vals.items()}
    except (SyntaxError, TypeError, NameError, *SYMPY_FAILS):
        return None

    def run(pt, need):
        try:
            env = dict(pt)
            for n, (f, a) in zip(names, fI):
                env[n] = f(*[env[x] for x in a])
            for k in need:
                f, a = fE[k]
                v = f(*[env[x] for x in a])
                if not isinstance(v, (int, float)) or not math.isfinite(v) or v <= 0:
                    return False
            return True
        except (ArithmeticError, ValueError, TypeError, KeyError):
            return False

    return run


def positive_somewhere(entries, invariants, names, support, tries=40):
    """A sampled point {coordinate: value} whose orbit has every entry of a positive coordinate positive, else None."""
    import random

    from ..sym.parse import model_sympify

    vals = {k: model_sympify(str(v)) for k, v in entries.items()}
    rng = random.Random(len(support) + len(entries))
    pos = positive_set()
    Is = [spy.sympify(I) for I in invariants]
    need = [k for k in vals if pos is None or k in set(pos)]
    fast = _numeric(Is, vals, names)

    def at(e, values):
        # by name: the symbols of the invariants and of the entries differ in their assumptions
        return e.xreplace({x: values[str(x)] for x in e.free_symbols if str(x) in values})

    # the orbit through a positive point of the coordinates the invariants read
    free = sorted(set(support) | {str(x) for e in Is for x in e.free_symbols})
    for _ in range(tries):
        pt = {x: spy.Rational(rng.randint(1, 99), rng.randint(1, 99)) for x in free}
        # floats screen the samples, the exact rationals decide
        if fast is not None and not fast({k: float(v) for k, v in pt.items()}, need):
            continue
        try:
            sol = {k: at(v, {**pt, **{n: at(I, pt) for n, I in zip(names, Is)}}) for k, v in vals.items()}
            ok = all(
                x.is_number and x.is_finite and x.is_real and (x > 0 or (pos is not None and k not in set(pos)))
                for k, x in sol.items()
            )
        except (ZeroDivisionError, TypeError, *SYMPY_FAILS):
            continue
        if ok:
            return {k: str(x) for k, x in pt.items()}
    return None


def positive_set_of(positive, coords):
    """The positive coordinates among `coords` from `positive`, None for all; a warning is issued for unknown names."""
    DOMAIN["bounds"] = []
    if positive is True:
        return None
    if positive is False:
        return []
    if isinstance(positive, str):
        positive = [positive]
    positive = list(dict.fromkeys(positive))
    # declared expressions such as 1-x bound the domain; the sections prefer to stay inside
    DOMAIN["bounds"] = [p for p in positive if not re.fullmatch(r"[A-Za-z_.][A-Za-z0-9_.]*", str(p))]
    positive = [p for p in positive if p not in DOMAIN["bounds"]]
    unknown = [p for p in positive if p not in set(coords)]
    if unknown:
        warnings.warn(f"no effect: {', '.join(unknown)}: not a coordinate of the analysis.", stacklevel=2)
    return [p for p in positive if p in set(coords)]


# the size of an equation with a radical in the unknown that sympy solves
ROOT_SIZE = 120

DOMAIN: dict = {"positive": None, "real_carriers": [], "no_roots": False, "sgn_cache": None, "bounds": [], "cuts": []}


@contextlib.contextmanager
def carriers_real(names):
    """Signs decided with the carriers `names` over R and every other carrier positive."""
    old = DOMAIN["real_carriers"]
    DOMAIN["real_carriers"] = list(names)
    try:
        yield
    finally:
        DOMAIN["real_carriers"] = old


def positive_set():
    """The declared positive coordinates; None for the positive orthant."""
    return DOMAIN["positive"]


def domain_name():
    """Name of the declared domain for reports."""
    return "positive orthant" if DOMAIN["positive"] is None else "declared domain"


def set_positive(x):
    """Declare the positive coordinates `x` and clear the sign cache; return the previous ones."""
    old = DOMAIN["positive"]
    DOMAIN["positive"] = x
    DOMAIN["sgn_cache"] = {}
    return old


def num_sign(e):
    """The sign of a number, exact for a rational, else by evaluation with guaranteed precision; None if undecided."""
    try:
        e = spy.sympify(e)
        if e.is_Rational:
            return int(spy.sign(e))
        v = e.evalf(30, strict=True)
    except (*SYMPY_FAILS, spy.core.evalf.PrecisionExhausted) as exc:
        if not isinstance(exc, spy.core.evalf.PrecisionExhausted):
            sympy_fail(exc)
        return None
    if not v.is_real or v == 0:
        return None
    return 1 if v > 0 else -1


def _atom_sign(g, depth):
    """+1 for a non-coordinate generator proven positive: exp, a positive number, a power of a positive base; else 0."""
    if isinstance(g, spy.exp):
        return 1
    if g.is_number:
        return 1 if num_sign(g) == 1 else 0
    if g.is_Pow and depth <= 8 and sgn(g.base, depth + 1) == 1:
        return 1
    return 0


def sgn_poly(pp, depth=0):
    """Sign of a radical-free polynomial on the declared domain; 0 when undecided."""
    try:
        ex = spy.expand(pp)
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return 0
    if ex.is_number:
        return num_sign(ex) or 0
    try:
        P = spy.Poly(ex)
        tm = P.terms()
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return 0
    if not tm:
        return 0
    expts = np.array([list(t[0]) for t in tm], dtype=float)
    cf = []
    for t in tm:
        c = t[1]
        # a float coefficient enters by the exact binary value, so that no sign rests on rounding
        if c.is_Float:
            c = spy.Rational(c)
        if c.is_Rational:
            cf.append(Fraction(int(c.p), int(c.q)))
            continue
        # another number enters by the sign alone, which then has to decide
        sc = num_sign(c)
        if sc is None:
            return 0
        cf.append(sc)
    algebraic = not all(isinstance(c, Fraction) for c in cf)
    cf = np.array(cf, dtype=object)
    pos = positive_set()
    real = set(DOMAIN["real_carriers"])
    try:
        gobj = list(P.gens)
        gens = [str(g) for g in gobj]
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return 0
    if len(gens) != expts.shape[1]:
        return 0
    if pos is not None:
        pos_s = set(pos)
        free = [g not in pos_s and not (re.match(r"^si_red_c[0-9]+$", g) and g not in real) for g in gens]
    else:
        free = [g in real for g in gens]
    # a generator such as log(x) is positive only where the sign of the generator is proven, else real
    free = [fr if go.is_Symbol else _atom_sign(go, depth) != 1 for fr, go in zip(free, gobj)]
    for j, fr in enumerate(free):
        if fr and np.any(expts[:, j] % 2 != 0):
            return 0
    fcols = [j for j, fr in enumerate(free) if fr]

    def anchored(c):
        # a real coordinate with even powers only vanishes somewhere: a positive term free of it keeps the sign strict
        return any(c[i] > 0 and not (fcols and np.any(expts[i, fcols])) for i in range(len(c)))

    if np.all(cf > 0):
        return 1 if anchored(cf) else 0
    if np.all(cf < 0):
        return -1 if anchored(-cf) else 0
    if algebraic:
        return 0
    for sg in (1, -1):
        bud = absorb(expts, sg * cf)
        if bud is not None:
            # the AM-GM pairs are only nonnegative: strictness rests on the budget they leave
            return sg if anchored(bud) else 0
    return 0


def absorb(expts, cf):
    """The budget per term that remains after AM-GM absorbs each negative term by two positive ones averaging the
    exponents of that term, or None."""
    return _absorb_exact(expts, cf)


def _sqrt_below(x):
    """A rational at most sqrt(x) for a nonnegative Fraction x, within a part in 10^12."""
    if x <= 0:
        return Fraction(0)
    k = 10**12
    return Fraction(math.isqrt(x.numerator * x.denominator * k * k), x.denominator * k)


def _absorb_exact(expts, cf):
    bud = [c if c > 0 else Fraction(0) for c in cf]
    n = len(cf)
    at = {tuple(e): i for i, e in enumerate(expts.tolist())}
    for i in [i for i in range(n) if cf[i] < 0]:
        need = -cf[i]
        tgt = 2 * expts[i]
        for u in range(n):
            if need == 0:
                break
            # the one term with the exponents that average to the target with those of term u
            v = at.get(tuple((tgt - expts[u]).tolist()), -1)
            bu, bv = bud[u], bud[v]
            if v <= u or bu == 0 or bv == 0:
                continue
            take = need if need * need <= 4 * bu * bv else _sqrt_below(4 * bu * bv)
            if take <= 0:
                continue
            lo, hi = take / (2 * bv), 2 * bu / take
            t = min(hi, max(lo, Fraction(math.sqrt(bu / bv)).limit_denominator(10**6)))
            bud[u], bud[v] = bu - take * t / 2, bv - take / (2 * t)
            need -= take
        if need > 0:
            return None
    return bud


def budget_spent():
    """Whether the work cap of the section search is exhausted, without consuming a unit."""
    cap = DOMAIN.get("work_cap")
    return cap is not None and DOMAIN.get("work", 0) > cap


def charge(nodes, per=100):
    """Spend one unit per full `per` nodes for a step on an expression of that size, before the step; whether the work
    cap is exhausted. A smaller step is covered by the unit of the candidate."""
    if DOMAIN.get("work") is None:
        return False
    DOMAIN["work"] += nodes // per
    return budget_spent()


def work_up():
    """Whether the work cap of the section search is exhausted; each call consumes one unit."""
    return charge(1, 1)


def memoized(name, fn, *args):
    """fn(*args), stored for the session by the arguments and the domain; the alternative reparametrizations of one
    reduction search equal blocks again. The work spent is replayed, and an entry applies where it fits the budget."""
    ses = state.get("session")
    if ses is None:
        return fn(*args)
    domain = [DOMAIN[k] for k in ("positive", "bounds", "no_roots", "real_carriers")] + [state.get("section_charts")]
    try:
        key = pickle.dumps((name, args, domain))
    except (pickle.PicklingError, TypeError, AttributeError):
        return fn(*args)
    start, cap = DOMAIN.get("work") or 0, DOMAIN.get("work_cap")
    memo = ses.__dict__.setdefault("section_memo", {})
    if key in memo:
        res, work, at = memo[key]
        # a search cut off by the budget is the same only from the same start
        if at == (start, cap) or (at is None and (cap is None or start + work <= cap)):
            DOMAIN["work"] = start + work
            return copy.deepcopy(res)
    res = fn(*args)
    memo[key] = (copy.deepcopy(res), (DOMAIN.get("work") or 0) - start, (start, cap) if budget_spent() else None)
    return res


def sgn(pp, depth=0):
    """Sign on the declared domain by structural recursion; memoized per domain."""
    cache = DOMAIN["sgn_cache"]
    if depth > 0 or cache is None:
        return sgn_raw(pp, depth)
    try:
        key = f"{bool(DOMAIN['no_roots'])}:{','.join(sorted(DOMAIN['real_carriers']))}|{spy.srepr(pp)}"
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return sgn_raw(pp, depth)
    if key in cache:
        return cache[key]
    v = sgn_raw(pp, depth)
    cache[key] = v
    return v


def sgn_raw(pp, depth=0):
    """Sign of `pp` on the declared domain by structural recursion, uncached; 0 when undecided."""
    if depth > 8:
        return 0
    try:
        ex = spy.expand(pp)
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return 0
    if ex.is_number:
        return num_sign(ex) or 0
    if ex.is_Function and type(ex).__name__ == "exp":
        return 1
    if ex.is_Pow and ex.exp.is_Rational:
        sb = sgn(ex.base, depth + 1)
        if sb == 1:
            return 1
        if sb == -1 and ex.exp.is_Integer:
            return 1 if int(ex.exp) % 2 == 0 else -1
        return 0
    if ex.is_Mul:
        s = 1
        for arg in spy.Mul.make_args(ex):
            sa = sgn(arg, depth + 1)
            if sa == 0:
                return 0
            s *= sa
        return s
    try:
        rads = [w for w in ex.atoms(spy.Pow) if w.exp.is_Rational and not w.exp.is_Integer and not w.base.is_number]
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        rads = []
    if not rads:
        try:
            fr = fraction_of(ex)
        except SYMPY_FAILS as exc:
            sympy_fail(exc)
            return 0
        s1, s2 = sgn_poly(fr[0], depth), sgn_poly(fr[1], depth)
        if s1 == 0 or s2 == 0:
            return 0
        return s1 * s2
    for s in sorted(rads, key=lambda w: -len(str(w))):
        if not spy.simplify(s.exp - spy.Rational(1, 2)).is_zero:
            continue
        try:
            a, rest = ex.as_independent(s, as_Add=True)
            cc = reduced(rest / s)
        except SYMPY_FAILS as exc:
            sympy_fail(exc)
            continue
        if cc.has(s):
            continue
        if sgn(s.base, depth + 1) != 1:
            continue
        sc = sgn(cc, depth + 1)
        if a.is_zero:
            return sc
        sa = sgn(a, depth + 1)
        if sc == 0:
            continue
        if sa == 0 and DOMAIN["no_roots"]:
            continue
        if sa == 0:
            d2 = _square_gap(cc, s.base, a)
            if d2 is not None and sgn(d2, depth + 1) == 1:
                return sc
            continue
        if sa == sc:
            return sa
        d = _square_gap(cc, s.base, a)
        sdd = 0 if d is None else sgn(-d, depth + 1)
        if sdd == 0:
            continue
        return sa if sdd > 0 else sc
    return 0


def _square_gap(c, z, a):
    """c^2 z - a^2 expanded, None past SQUARE_WORK term products, bounded before the expansion."""

    def terms(e):
        return len(spy.Add.make_args(e))

    if terms(c) ** 2 * terms(z) + terms(a) ** 2 > SQUARE_WORK:
        return None
    try:
        return spy.expand(c**2 * z - a**2)
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return None


def _rooted(e):
    """Whether `e` contains a power with an exponent that is no integer."""
    return any(not w.exp.is_Integer for w in e.atoms(spy.Pow))


def _skipped(e):
    """Whether a step on `e` is not done: the work cap is exhausted by the size, or a radical is in a large `e`, whose
    reduction has no bound on time."""
    n, root = size(e), _rooted(e)
    return charge(n, 100 if root else 400) or (n > RADICAL_NODES and root)


def reduced(e, together=True):
    """`e` as one quotient without a common factor, the generators taken as independent; `e` itself past the work."""
    if _skipped(e):
        return e
    if not _rooted(e):
        return cancel(e)
    return spy.cancel(spy.together(e) if together else e)


def is_zero(e):
    """Whether `e` vanishes identically, None where that is not decided: exact for rational expressions and square roots
    of these, by spy.simplify() for a small expression otherwise."""
    if not _rooted(e) and not e.atoms(spy.Function):
        return cancel(e) == 0
    # a radicand without square factors is no square, and one root of it is no rational function
    e = e.xreplace({a: spy.Pow(factor(a.base), a.exp) for a in e.atoms(spy.Pow) if a.exp.is_Rational and a.exp.q == 2})
    try:
        got = root_fraction(e)
    except LimitError:
        got = None
    if got is not None and got[0].is_zero():
        return True
    if got is not None and not got[3]:
        return False
    if got is not None and len(got[3]) == 1 and _square_free(next(iter(got[3].values())).base):
        return False
    if size(e, cap=SIMPLIFY_NODES) > SIMPLIFY_NODES or charge(size(e)):
        return None
    return spy.simplify(e).is_zero is True


def _square_free(z):
    """Whether the rational function `z` is no square: a factor of it has an odd exponent, or it is a number whose root
    is irrational."""
    if z.is_number:
        return z.is_Rational and not spy.sqrt(z).is_Rational
    return any(k % 2 for part in fraction_of(z) for _, k in factor_list(part)[1])


def shifted_meaning(invariants, nms, tmp_n, sh):
    """Meaning of each invariant name, the shifted meaning where `sh` shifts it."""
    m = dict(zip(nms, invariants))
    if sh is None:
        return m
    for l, nm in enumerate(nms):
        tl = tmp_n[l]
        if sh["shift"].get(tl) is not None:
            m[nm] = str(sh["meaning"][tl]).replace("**", "^")
    return m


def _rads(e, half_only=False, symbol_base=False):
    out = []
    try:
        for w in e.atoms(spy.Pow):
            if not w.exp.is_Rational or w.exp.is_Integer:
                continue
            if symbol_base:
                if not w.base.is_Symbol:
                    continue
            elif w.base.is_number:
                continue
            if half_only and not spy.simplify(w.exp - spy.Rational(1, 2)).is_zero:
                continue
            out.append(w)
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return []
    return out


def rad_norm(e, rounds=3):
    """Radical denominators rationalized by conjugate multiplication."""
    for _ in range(rounds):
        if _skipped(e):
            return e
        try:
            num, den = spy.fraction(reduced(e))
        except SYMPY_FAILS as exc:
            sympy_fail(exc)
            return e
        rads = _rads(den, half_only=True)
        if not rads:
            return reduced(num / den)
        s = sorted(rads, key=lambda w: -len(str(w)))[0]
        try:
            a, b = den.as_independent(s, as_Add=True)
            conj = a - b
            e = spy.cancel(spy.expand(num * conj) / spy.expand(den * conj))
        except SYMPY_FAILS as exc:
            sympy_fail(exc)
            return e
    return e


def half_pow(e):
    """cancel() modulo s^2 = z: symbol radicands substituted by squares of positive symbols."""
    rads = _rads(e, symbol_base=True)
    bases = list(dict.fromkeys(str(w.base) for w in rads))
    bases = [v for v in bases if all((spy.Integer(2) * w.exp).is_Integer for w in rads if str(w.base) == v)]
    if not bases:
        return reduced(e)
    if _skipped(e):
        return e
    ws = [spy.Symbol(f"si_red_h_{v}", positive=True) for v in bases]
    fwd = [(spy.Symbol(v), w * w) for v, w in zip(bases, ws)]
    back = [(w, spy.sqrt(spy.Symbol(v))) for v, w in zip(bases, ws)]
    out = spy.cancel(spy.together(e.subs(fwd)))
    return spy.cancel(out.subs(back))


def _forms(e):
    out = []
    # without a radical the three forms agree
    for fn in (reduced, half_pow, rad_norm) if _rooted(e) else (reduced,):
        try:
            out.append(fn(e))
        except SYMPY_FAILS as exc:
            sympy_fail(exc)
            out.append(None)
    return out


def _pos_key(e):
    return f"pos:{bool(DOMAIN['no_roots'])}:{','.join(sorted(DOMAIN['real_carriers']))}|{spy.srepr(e)}"


def pos_form(e):
    """A form of e certified positive on the domain, or None."""
    cache = DOMAIN["sgn_cache"]
    key = None
    if cache is not None:
        try:
            key = _pos_key(e)
        except SYMPY_FAILS as exc:
            sympy_fail(exc)
            key = None
    if key is not None and key in cache:
        return cache[key]
    f = pos_form_raw(e)
    if key is not None and not budget_spent():
        cache[key] = f
    return f


def pos_form_raw(e):
    """A form of `e` whose numerator and denominator have the same certified sign, or None; uncached."""
    seen = set()
    for f in _forms(e):
        if f is None:
            continue
        k = str(f)
        if k in seen:
            continue
        seen.add(k)
        try:
            num, den = spy.fraction(f)
        except SYMPY_FAILS as exc:
            sympy_fail(exc)
            continue
        s1 = sgn(num)
        if s1 != 0 and s1 == sgn(den):
            return f
    return None


def pos_cert(e):
    """Whether `e` is certified positive on the domain."""
    return pos_form(e) is not None


def shift_fix(es, tmp_n, Ies):
    """Indefinite factors linear in a placeholder, made definite by a certified shift."""
    keys = list(es) if isinstance(es, dict) else None
    es = list(es.values()) if keys is not None else list(es)
    shift = {}
    mean_e = dict(zip(tmp_n, Ies))
    tsym = {t: spy.Symbol(t) for t in tmp_n}
    cache = DOMAIN["sgn_cache"] if DOMAIN["sgn_cache"] is not None else {}

    def fparts(part):
        if _skipped(part):
            return []
        try:
            fl = factor_list(part)
        except SYMPY_FAILS as exc:
            sympy_fail(exc)
            return []
        return [fm[0] for fm in fl[1]]

    def factor_bases(e0):
        try:
            key = "fb:" + spy.srepr(e0)
        except SYMPY_FAILS as exc:
            sympy_fail(exc)
            key = None
        if key is not None and key in cache:
            return cache[key]
        out, seen = [], set()

        def push(f):
            k = str(f)
            if k not in seen:
                seen.add(k)
                out.append(f)

        form_seen = set()
        for e in [e0] + _forms(e0)[1:]:
            if e is None:
                continue
            ek = str(e)
            if ek in form_seen:
                continue
            form_seen.add(ek)
            try:
                fr = spy.fraction(reduced(e))
            except SYMPY_FAILS as exc:
                sympy_fail(exc)
                continue
            lvl1 = fparts(fr[0]) + fparts(fr[1])
            for f in lvl1:
                push(f)
            for f in lvl1:
                for f2 in fparts(f):
                    push(f2)
            for w in _rads(e):
                for f2 in fparts(w.base):
                    push(f2)
        if key is not None and not budget_spent():
            cache[key] = out
        return out

    def root(f, t):
        # the one zero of f in t; an irreducible polynomial of higher degree has several or none
        if f.is_polynomial(t):
            if spy.degree(f, t) != 1:
                return []
            b = f.xreplace({t: spy.Integer(0)})
            return [-b / spy.diff(f, t)]
        return spy.solve(f, t) if size(f) <= ROOT_SIZE else []

    def find_one():
        for e in es:
            if budget_spent():
                return None
            if pos_cert(e):
                continue
            for f in factor_bases(e):
                if sgn(f) != 0:
                    continue
                fs = free_syms(f)
                for tl in [t for t in tmp_n if t not in shift and t in fs]:
                    if set(fs) - {tl}:
                        if not f.is_polynomial(tsym[tl]) or spy.degree(f, tsym[tl]) != 1:
                            continue
                    try:
                        sk = f"sv:{tl}:{spy.srepr(f)}"
                    except SYMPY_FAILS as exc:
                        sympy_fail(exc)
                        sk = None
                    rt = cache.get(sk) if sk is not None else None
                    if rt is None:
                        try:
                            rt = root(f, tsym[tl])
                        except SYMPY_FAILS as exc:
                            sympy_fail(exc)
                            rt = []
                        if sk is not None:
                            cache[sk] = rt
                    if len(rt) != 1:
                        continue
                    s = rad_norm(rt[0])
                    if sgn(s) != 1:
                        continue
                    sub = [(tsym[tj], mean_e[tj]) for tj in tmp_n if tj != tl]
                    try:
                        cov = rad_norm(mean_e[tl] - s.subs(sub))
                    except SYMPY_FAILS as exc:
                        sympy_fail(exc)
                        continue
                    if sgn(cov) != 1:
                        continue
                    return {"tl": tl, "s": s, "cov": cov}
        return None

    def norm(e):
        try:
            return reduced(e)
        except SYMPY_FAILS as exc:
            sympy_fail(exc)
            return e

    es = [norm(e) for e in es]
    for _ in tmp_n:
        hit = find_one()
        if hit is None:
            break
        shift[hit["tl"]] = hit["s"]
        mean_e[hit["tl"]] = hit["cov"]
        pr = [(tsym[hit["tl"]], tsym[hit["tl"]] + hit["s"])]
        es = [norm(e.subs(pr)) for e in es]
    if keys is not None:
        es = dict(zip(keys, es))
    return {"es": es, "shift": shift, "meaning": mean_e}


def sgn_real(pp, real_syms):
    """Sign with `real_syms` ranging over R and the rest over the declared domain."""
    if not real_syms:
        return sgn(pp)
    try:
        ex = spy.expand(pp)
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return 0
    present = [s for s in real_syms if s in set(free_syms(ex))]
    if not present:
        return sgn(ex)
    try:
        sq = [w for w in ex.atoms(spy.Pow) if w.exp == spy.Rational(1, 2) and not w.base.is_number]
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        sq = []
    if len(sq) == 1 and not DOMAIN["no_roots"]:
        w = sq[0]
        try:
            a, rest = ex.as_independent(w, as_Add=True)
            cc = reduced(rest / w)
        except SYMPY_FAILS as exc:
            sympy_fail(exc)
            return 0
        if cc.has(w):
            return 0
        if sgn_real(w.base, real_syms) != 1:
            return 0
        sc = sgn_real(cc, real_syms)
        if sc == 0:
            return 0
        if a.is_zero:
            return sc
        d2 = _square_gap(cc, w.base, a)
        if d2 is not None and sgn_real(d2, real_syms) == 1:
            return sc
        return sc if sgn_real(a, real_syms) == sc else 0
    if len(sq) > 1:
        return 0
    rest = ex
    corr = spy.Integer(0)
    rset = set(real_syms)
    for t in present:
        ts = spy.Symbol(t)
        try:
            A = spy.expand(rest.coeff(ts, 2))
            B = spy.expand(rest.coeff(ts, 1))
            C = spy.expand(rest.coeff(ts, 0))
            chk = str(spy.expand(rest - (A * ts**2 + B * ts + C)))
        except SYMPY_FAILS as exc:
            sympy_fail(exc)
            return 0
        if chk != "0":
            return 0
        if (set(free_syms(A)) | set(free_syms(B))) & rset:
            return 0
        if sgn(A) != 1:
            return 0
        corr = corr + B**2 / (4 * A)
        rest = C
    try:
        red = reduced(rest - corr)
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return 0
    return 1 if sgn(red) == 1 else 0


def pos_form_real(e, real_syms):
    """A form of `e` with numerator and denominator certified positive, `real_syms` over R, or None."""
    if not real_syms:
        return pos_form(e)
    seen = set()
    for f in _forms(e):
        if f is None:
            continue
        k = str(f)
        if k in seen:
            continue
        seen.add(k)
        try:
            num, den = spy.fraction(f)
        except SYMPY_FAILS as exc:
            sympy_fail(exc)
            continue
        if sgn_real(num, real_syms) == 1 and sgn_real(den, real_syms) == 1:
            return f
    return None


def is_real(v):
    """Whether `v` ranges over R, outside the declared positive coordinates."""
    pos = positive_set()
    return pos is not None and v not in set(pos)


def translation_gauge(b, gauge):
    """Whether `gauge` has a real coordinate and block `b` moves each of them at a constant rate."""
    if not b.get("preps") or not any(is_real(v) for v in gauge):
        return False
    for v in gauge:
        if not is_real(v):
            continue
        xs = []
        for pr in b["preps"]:
            cv = pr["comps"].get(v)
            try:
                xs.append(0.0 if cv is None else float(cv))
            except ValueError:
                return False
        if not any(x != 0 for x in xs):
            return False
    return True


def translates(b, v, pinned):
    """Whether a direction of block `b` on real coordinates, free of `pinned` but `v`, translates `v`."""
    for pr in b["preps"]:
        if (
            v not in pr["comps"]
            or not all(is_real(s) for s in pr["support"])
            or (set(pinned) - {v}) & set(pr["support"])
        ):
            continue
        loc = red_locals(list(pr["comps"].values()))
        try:
            ex = {k: red_sympify(x, loc) for k, x in pr["comps"].items()}
            g = None
            for e in ex.values():
                g = e if g is None else spy.gcd(g, e)
            ex = {k: cancel(e / g) for k, e in ex.items()}
        except SYMPY_FAILS as exc:
            sympy_fail(exc)
            continue
        if any(set(free_syms(e)) & set(pr["support"]) for e in ex.values()):
            continue
        if sgn(ex[v]) != 0:
            return True
    return False


def real_form(e, real_syms):
    """`e` canceled if rational or a real root with a denominator of certified sign over `real_syms`, else None."""
    try:
        f = reduced(e)
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return None
    cls = entry_class(f)
    if cls == "root" and DOMAIN["no_roots"]:
        return None
    if cls == "root":
        rads = [w for w in f.atoms(spy.Pow) if not w.exp.is_Integer and not w.base.is_number]
        if not rads or any(sgn_real(w.base, real_syms) != 1 for w in rads):
            return None
    elif cls != "yes":
        return None
    if f.atoms(spy.log):
        return None
    den = spy.fraction(f)[1]
    if sgn_real(den, real_syms) != 1 and sgn_real(-den, real_syms) != 1:
        return None
    return f
