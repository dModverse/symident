"""State-dependent switches: piecewise(), comparisons, logic, Heaviside, sign, abs, max, min."""

import re
import warnings

import sympy as spy

from ..errors import InapplicableError
from ..rexpr import tokens
from .domain import declared, is_positive
from .factor import factor_list
from .parse import model_function, to_r

_SWITCHY = re.compile(r"\b(piecewise|ifelse|Heaviside|max|min|pmax|pmin)\s*\(|[<>!&|=]")
_SIGNY = re.compile(r"\b(abs|sign)\s*\(")
_BIN = {
    "||": 1,
    "|": 1,
    "&&": 2,
    "&": 2,
    "<": 4,
    ">": 4,
    "<=": 4,
    ">=": 4,
    "==": 4,
    "!=": 4,
    "+": 5,
    "-": 5,
    "*": 6,
    "/": 6,
    "^": 8,
}
TIME = spy.Symbol("time")
# pi and Euler's number in a model with switches, as fixed symbols
CONSTS = {spy.pi: spy.Symbol("si_pi"), spy.E: spy.Symbol("si_e")}
BACK = {v: k for k, v in CONSTS.items()}


class _Bool:
    """A truth value as an indicator expression, 1 where true and 0 where false."""

    def __init__(self, e):
        self.e = e


def _val(x):
    return x.e if isinstance(x, _Bool) else x


def _number(t):
    if t == "pi":
        return spy.pi
    if t in ("TRUE", "T"):
        return spy.Integer(1)
    if t in ("FALSE", "F"):
        return spy.Integer(0)
    t = t[:-1] if t.endswith("L") and not t.startswith("0x") else t
    if t.startswith(("0x", "0X")):
        return spy.Integer(int(t, 16))
    try:
        return spy.Rational(t)
    except (TypeError, ValueError):
        raise InapplicableError(f"the number {t} has no finite value") from None


def to_str(e):
    """A sympy expression in the R syntax of the model strings."""
    return to_r(e)


class Switches:
    """Switching functions g_j with indicator symbols H_j = 1 where g_j > 0."""

    def __init__(self, positive, namer=None, states=()):
        names, self.exprs = declared(positive)
        self.positive_decl = positive
        self.positive = positive if positive in (True, False, None) else names
        self.states = {str(x) for x in states}
        self.by_default = []
        self.namer = namer or (lambda k: f"H{k}")
        self.funcs = []
        self.ind = []
        self.consts = {}

    def is_pos(self, name):
        """Whether the coordinate `name` is declared positive."""
        return self.positive is True or (self.positive not in (False, None) and name in self.positive)

    def _assume(self, e):
        rep = {}
        for s in e.free_symbols:
            if s in self.ind:
                continue
            rep[s] = spy.Dummy(s.name, positive=True) if self.is_pos(s.name) else spy.Dummy(s.name, real=True)
        return e.xreplace(rep)

    def sign_of(self, e):
        """+1, -1 or 0 if the declared signs determine the sign of e, else None."""
        e = spy.sympify(e)
        a = self._assume(e)
        if a.is_zero:
            return 0
        if a.is_positive:
            return 1
        if a.is_negative:
            return -1
        # a declared expression: through the substitution of a fresh positive symbol
        if self.exprs and is_positive(e.xreplace({h: 1 for h in self.ind}), self.positive_decl):
            return 1
        if self.exprs and is_positive(-e.xreplace({h: 1 for h in self.ind}), self.positive_decl):
            return -1
        return None

    def match(self, p):
        """(j, +1) if p is the switching function g_j, (j, -1) for -g_j, else None."""
        p = spy.sympify(p).xreplace(self.consts)
        for j, q in enumerate(self.funcs):
            if spy.expand(q - p) == 0:
                return j, 1
            if spy.expand(q + p) == 0:
                return j, -1
        return None

    def _register(self, p):
        p = p.xreplace(self.consts)
        flip = p.could_extract_minus_sign()
        p = -p if flip else p
        hit = self.match(p)
        if hit is not None:
            j, s = hit
            h = self.ind[j] if s > 0 else 1 - self.ind[j]
            return 1 - h if flip else h
        h = spy.Symbol(self.namer(len(self.funcs) + 1))
        self.funcs.append(p)
        self.ind.append(h)
        return 1 - h if flip else h

    def factored(self, e):
        """(sign, factors): the sign of e is that of sign times the product of the odd factors with undecided sign."""
        num, den = spy.fraction(spy.together(e))
        sgn, parts = 1, []
        for q in (num, den):
            try:
                c, facs = factor_list(q)
            except (spy.PolynomialError, NotImplementedError, TypeError):
                c, facs = 1, [(q, 1)]
            sgn *= 1 if spy.sympify(c) > 0 else -1
            for fac, m in facs:
                if m % 2 == 0:
                    continue
                d = self.sign_of(fac)
                if d is None:
                    parts.append(fac)
                elif d < 0:
                    sgn = -sgn
        return sgn, parts

    def indicator(self, e):
        """The indicator of e > 0 in the H_j; the boundary e = 0 has measure zero."""
        e = spy.sympify(e)
        if e.free_symbols & set(self.ind):
            raise InapplicableError(f"a condition on a switched expression ({to_str(e)}) is not supported")
        s = self.sign_of(e)
        if s is not None:
            if self.positive is True and {str(x) for x in e.free_symbols} & self.states:
                self.by_default.append(to_str(e))
            return spy.Integer(1 if s > 0 else 0)
        sgn, parts = self.factored(e)
        # positive exactly when an even number of undecided factors is negative
        prod = spy.Integer(1)
        for p in parts:
            prod *= 2 * self._register(p) - 1
        return spy.expand((1 + sgn * prod) / 2)

    def truth(self, x):
        if isinstance(x, _Bool):
            return x.e
        s = self.sign_of(x)
        if s == 0:
            return spy.Integer(0)
        if s is not None:
            return spy.Integer(1)
        raise InapplicableError(f"the truth value of {to_str(x)} is not a comparison")

    def binary(self, op, a, b):
        if op in ("&&", "&"):
            return _Bool(self.truth(a) * self.truth(b))
        if op in ("||", "|"):
            ta, tb = self.truth(a), self.truth(b)
            return _Bool(ta + tb - ta * tb)
        a, b = _val(a), _val(b)
        if op in ("<", "<="):
            return _Bool(self.indicator(b - a))
        if op in (">", ">="):
            return _Bool(self.indicator(a - b))
        if op in ("==", "!="):
            # unless a - b vanishes identically, equality holds on a set of measure zero
            eq = spy.Integer(1 if self.sign_of(a - b) == 0 else 0)
            return _Bool(eq if op == "==" else 1 - eq)
        return {"+": lambda: a + b, "-": lambda: a - b, "*": lambda: a * b, "/": lambda: a / b, "^": lambda: a**b}[op]()

    def _extreme(self, args, sign):
        args = [_val(a) for a in args]
        out = spy.Integer(0)
        for i, a in enumerate(args):
            w = spy.Integer(1)
            for k, b in enumerate(args):
                if k < i:
                    w *= self.indicator(sign * (a - b))
                elif k > i:
                    w *= 1 - self.indicator(sign * (b - a))
            out += w * a
        return out

    def call(self, name, args):
        if name == "piecewise":
            n = len(args)
            out = _val(args[-1]) if n % 2 else spy.Integer(0)
            for k in range(n // 2 - 1, -1, -1):
                t = self.truth(args[2 * k + 1])
                out = t * _val(args[2 * k]) + (1 - t) * out
            return out
        if name == "ifelse":
            if len(args) != 3:
                raise InapplicableError("ifelse() needs three arguments")
            t = self.truth(args[0])
            return t * _val(args[1]) + (1 - t) * _val(args[2])
        args = [_val(a) for a in args]
        if name == "Heaviside":
            return self.indicator(args[0])
        if name == "sign":
            return 2 * self.indicator(args[0]) - 1
        if name == "abs":
            return (2 * self.indicator(args[0]) - 1) * args[0]
        if name in ("max", "pmax"):
            return self._extreme(args, 1)
        if name in ("min", "pmin"):
            return self._extreme(args, -1)
        if name == "log" and len(args) == 2:
            return spy.log(args[0]) / spy.log(args[1])
        fn = model_function(name)
        return spy.Function(name)(*args) if fn is None else fn(*args)

    def parse(self, text):
        """The parsed expression with the switches expressed in the indicators."""
        return spy.sympify(_val(_Reader(str(text), self).expr())).xreplace(self.consts)


class _Reader:
    """Precedence parser for the R tokens of one expression."""

    def __init__(self, text, sw):
        self.toks = tokens(text)
        self.i = 0
        self.sw = sw
        self.text = text

    def peek(self):
        return self.toks[self.i] if self.i < len(self.toks) else (None, None)

    def take(self, want=None):
        tok = self.peek()
        if tok[0] is None or (want is not None and tok[1] != want):
            raise InapplicableError(f"cannot parse {self.text!r}")
        self.i += 1
        return tok

    def expr(self, rbp=0):
        left = self.prefix()
        while True:
            kind, t = self.peek()
            if kind != "op" or t not in _BIN or _BIN[t] <= rbp:
                break
            self.take()
            right = self.expr(_BIN[t] - 1 if t == "^" else _BIN[t])
            left = self.sw.binary(t, left, right)
        if rbp == 0 and self.i < len(self.toks) and self.peek()[1] not in (",", ")"):
            raise InapplicableError(f"cannot parse {self.text!r}")
        return left

    def prefix(self):
        kind, t = self.take()
        if kind == "num":
            return _number(t)
        if kind == "sym":
            return spy.Symbol(t.strip("`"))
        if kind == "fun":
            self.take("(")
            args = []
            while self.peek()[1] != ")":
                args.append(self.expr())
                if self.peek()[1] == ",":
                    self.take()
            self.take(")")
            return self.sw.call(t, args)
        if t == "(":
            e = self.expr()
            self.take(")")
            return e
        if t == "-":
            return -_val(self.expr(7))
        if t == "+":
            return _val(self.expr(7))
        if t == "!":
            return _Bool(1 - self.sw.truth(self.expr(3)))
        raise InapplicableError(f"cannot parse {self.text!r}")


def _plain(text):
    """A side of a comparison as a sympy expression; switches are not allowed."""
    sw = Switches(False)
    e = sw.parse(text)
    if sw.funcs:
        raise InapplicableError(f"{text!r} holds a switch")
    return e


def comparison(text):
    """The comparison `a < b` or `a > b` as (a - b, side): side +1 for a - b > 0."""
    parts = re.split(r"(<=|>=|<|>)", str(text))
    if len(parts) != 3:
        raise InapplicableError(f"{text!r} is not one comparison a < b or a > b")
    a, op, b = parts
    return spy.expand(_plain(a) - _plain(b)), (1 if op in (">", ">=") else -1)


class Hybrid:
    """A model with undecided switches: right-hand sides and observables in the indicators, surfaces, root events."""

    def __init__(self, sw, f, g, g_list, states, inputs, roots):
        self.sw = sw
        self.f = f
        self.g = g
        self.g_list = g_list
        self.states = states
        self.inputs = inputs
        self.roots = roots
        dyn = {spy.Symbol(x) for x in states if x not in inputs}
        inp = {spy.Symbol(u) for u in inputs}
        self.kind = []
        for q in sw.funcs:
            fs = q.free_symbols
            if fs & dyn:
                self.kind.append("state")
            elif TIME in fs:
                self.kind.append("time")
            elif fs & inp:
                self.kind.append("input")
            else:
                self.kind.append("param")

    @property
    def names(self):
        """The indicator names in the order of the surfaces."""
        return [str(h) for h in self.sw.ind]

    def text(self, j, side):
        """The given side of surface j as a comparison."""
        return f"{to_str(self.sw.funcs[j].xreplace(BACK))} {'>' if side > 0 else '<'} 0"

    def surface(self, j):
        """Surface j as an equation."""
        return f"{to_str(self.sw.funcs[j].xreplace(BACK))} = 0"


def hybrid_model(f, g, positive, events=None, inputs=(), taken=()):
    """None without a switch or root event or if only abs() and sign() occur and the signs decide them,
    {'hybrid': False, 'f', 'g'} if the signs decide every switch, else a Hybrid."""
    obs_list = isinstance(g, (list, tuple))
    gl = [dict(x or {}) for x in g] if obs_list else [dict(g or {})]
    events = list(events or [])
    roots = [e for e in events if e.get("root") is not None]
    exprs = list(f.values()) + [v for x in gl for v in x.values()]
    if not roots and not any(_SWITCHY.search(str(e)) or _SIGNY.search(str(e)) for e in exprs):
        return None
    pos = positive if positive in (True, False) else set(positive or [])
    used = set(taken) | set(f) | {k for x in gl for k in x}
    for e in exprs:
        used |= {t for kind, t in tokens(e) if kind == "sym"}

    def namer(k):
        nm = f"si_sw{k}"
        while nm in used:
            nm += "_"
        used.add(nm)
        return nm

    sw = Switches(pos, namer, states=f)
    F = {k: sw.parse(v) for k, v in f.items()}
    Gs = [{k: sw.parse(v) for k, v in x.items()} for x in gl]
    if sw.by_default:
        warnings.warn(
            "the default positive=True decides the sign of "
            + ", ".join(dict.fromkeys(sw.by_default))
            + ", which holds a state, and removes the switch; pass `positive` without that state to keep "
            "the switch",
            stacklevel=4,
        )
    root_of = []
    for e in roots:
        h = sw.indicator(sw.parse(str(e["root"])))
        hit = [j for j, s in enumerate(sw.ind) if s in h.free_symbols]
        single = len(hit) == 1 and (spy.expand(h - sw.ind[hit[0]]) == 0 or spy.expand(h - 1 + sw.ind[hit[0]]) == 0)
        if not single:
            raise InapplicableError(
                f"the root {e['root']} of an event is not one switching surface; "
                "give the event a root that changes sign on a single surface"
            )
        root_of.append({"event": e, "surface": hit[0]})
    if not sw.funcs:
        if any(_SWITCHY.search(str(e)) for e in exprs):
            return {
                "hybrid": False,
                "f": {k: to_str(v) for k, v in F.items()},
                "g": [{k: to_str(v) for k, v in x.items()} or None for x in Gs]
                if obs_list
                else ({k: to_str(v) for k, v in Gs[0].items()} or None),
            }
        return None
    sw.consts = CONSTS
    sw.funcs = [q.xreplace(CONSTS) for q in sw.funcs]
    F = {k: v.xreplace(CONSTS) for k, v in F.items()}
    Gs = [{k: v.xreplace(CONSTS) for k, v in x.items()} for x in Gs]
    return Hybrid(sw, F, Gs, obs_list, list(F), [u for u in inputs if u in F], root_of)


def surface_ratios(surfaces):
    """Term ratios of each surface function, invariant exactly under the scalings that map g = 0 to itself."""
    out = []
    for q in surfaces:
        terms = spy.Add.make_args(spy.expand(spy.fraction(spy.together(q))[0]))
        out += [to_str(tm / terms[0]) for tm in terms[1:]]
    return out
