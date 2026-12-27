"""Expressions as strings in R syntax: tokens, symbols, substitution, numeric evaluation."""

import functools
import math
import numbers
import re
from fractions import Fraction

from .errors import SYMPY_FAILS, InapplicableError

_TOKEN = re.compile(
    r"""
    (?P<ws>\s+)
  | (?P<num>0[xX][0-9a-fA-F]+L?|(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?L?)
  | (?P<name>[A-Za-z.][A-Za-z0-9._]*|`[^`]*`)
  | (?P<str>"(?:[^"\\]|\\.)*"|'(?:[^'\\]|\\.)*')
  | (?P<op>\*\*|<=|>=|==|!=|&&|\|\||<-|->|%[^%]*%|[-+*/^(),<>!&|=\[\]{}:;~?$@])
""",
    re.VERBOSE,
)

_CONSTS = {"TRUE", "FALSE", "NULL", "NA", "Inf", "NaN", "NA_integer_", "NA_real_", "NA_character_", "pi"}
_KEYWORDS = {"function", "if", "else", "for", "while", "repeat", "in", "next", "break"}


def tokens(expr):
    """Tokens of one expression as (kind, text); kind is num, sym, fun, str or op."""
    s = str(expr)
    return list(_cached(s) if len(s) <= _CACHED_LEN else _scan(s))


def _scan(s):
    out = []
    pos = 0
    n = len(s)
    while pos < n:
        m = _TOKEN.match(s, pos)
        if m is None:
            raise InapplicableError(f"cannot tokenize {s!r} at {pos}")
        pos = m.end()
        kind = m.lastgroup
        text = m.group(kind)
        if kind == "ws":
            continue
        if kind == "name":
            if text.startswith("."):
                if len(text) > 1 and text[1].isdigit():
                    kind = "num"
            if kind == "name":
                if text in _CONSTS:
                    kind = "num"
                elif text in _KEYWORDS:
                    kind = "op"
                else:
                    j = pos
                    while j < n and s[j].isspace():
                        j += 1
                    kind = "fun" if j < n and s[j] == "(" else "sym"
        if kind == "op" and text == "**":
            text = "^"
        out.append((kind, text))
    return tuple(out)


# short expressions recur across conditions and substitutions
_CACHED_LEN = 4096
_cached = functools.lru_cache(maxsize=1 << 16)(_scan)


def _as_list(x):
    if x is None:
        return []
    if isinstance(x, str):
        return [x]
    if isinstance(x, dict):
        return list(x.values())
    return list(x)


def exact_numbers(expr):
    """`expr` with every decimal literal written as the fraction it denotes, so that every parse of the expression is
    exact."""
    s = str(expr)
    if not _DECIMAL.search(s):
        return s
    out, pos = [], 0
    while pos < len(s):
        m = _TOKEN.match(s, pos)
        if m is None:
            return s
        text = m.group(0)
        if m.lastgroup == "num" and not text.lower().startswith("0x") and _DECIMAL.search(text):
            text = fraction_text(Fraction(text.rstrip("L")))
        out.append(text)
        pos = m.end()
    return "".join(out)


def fraction_text(q):
    """A Fraction as an integer or a parenthesized quotient of integers."""
    return str(q.numerator) if q.denominator == 1 else f"({q.numerator}/{q.denominator})"


def exact_number(x):
    """A finite number or numeric string as an int or Fraction, a float by the shortest decimal that represents it;
    other values unchanged."""
    if x is None or isinstance(x, bool):
        return x
    if isinstance(x, numbers.Integral):
        return int(x)
    if isinstance(x, Fraction):
        return x
    if getattr(x, "is_Rational", False):
        return Fraction(int(x.p), int(x.q))
    if isinstance(x, numbers.Real):
        x = float(x)
        return Fraction(repr(x)) if math.isfinite(x) else x
    if isinstance(x, str) and is_number(x) and x.strip() not in ("Inf", "-Inf"):
        s = x.strip()
        q = _ratio(s)
        return Fraction(s) if q is None else q
    return x


def exact_text(x):
    """An expression or number as a string with every decimal literal and float written as the fraction it denotes;
    None and booleans unchanged."""
    if isinstance(x, str):
        return exact_numbers(x)
    q = exact_number(x)
    return fraction_text(Fraction(q)) if isinstance(q, (int, Fraction)) else q


_RATIO = re.compile(r"([+-]?\d+)\s*/\s*([1-9]\d*)")
_DECIMAL = re.compile(r"[\d.][eE.]|\.\d")


def get_symbols(exprs):
    """Symbols of the expressions in order of first appearance (cOde::getSymbols)."""
    seen = {}
    for e in _as_list(exprs):
        if e is None or str(e) == "0":
            continue
        for kind, text in tokens(e):
            if kind == "sym" and text not in seen:
                seen[text] = True
    return list(seen)


def _atomic(text):
    """Whether `text` forms a single operand: a symbol, an unsigned number, a call or a parenthesized group."""
    toks = tokens(text)
    if len(toks) == 1:
        return toks[0][0] in ("sym", "num")
    start = 1 if toks and toks[0][0] == "fun" else 0
    if len(toks) < start + 2 or toks[start] != ("op", "(") or toks[-1] != ("op", ")"):
        return False
    depth = 0
    for i, (k, t) in enumerate(toks[start:], start):
        if k == "op" and t == "(":
            depth += 1
        elif k == "op" and t == ")":
            depth -= 1
            if depth == 0 and i < len(toks) - 1:
                return False
    return True


def _replace_one(expr, table, bare):
    if str(expr) == "0":
        return expr
    toks = tokens(expr)
    # a replacement that is the whole expression needs no parentheses
    sym = bare if len(toks) == 1 else table
    return "".join((bare if k == "fun" else sym).get(t, t) if k in ("sym", "fun", "num") else t for k, t in toks)


def replace_symbols(what, by, x):
    """Replace tokens named in `what` by `by`, a compound replacement in parentheses; the shape is preserved."""
    what = [str(w) for w in _as_list(what)]
    by = [str(b) for b in _as_list(by)]
    if not what:
        return x
    if len(by) != len(what):
        by = [by[i % len(by)] for i in range(len(what))]
    bare = dict(zip(what, by))
    table = {w: b if _atomic(b) else f"({b})" for w, b in bare.items()}
    if isinstance(x, str):
        return _replace_one(x, table, bare)
    if isinstance(x, dict):
        return {k: _replace_one(v, table, bare) for k, v in x.items()}
    return [_replace_one(v, table, bare) for v in x]


def subst(keys, vals):
    """Substitution keys -> vals as a function on a string, list or dict (None passes)."""
    keys = [str(k) for k in _as_list(keys)]
    vals = [str(v) for v in _as_list(vals)]

    def apply(e):
        if e is None or not keys:
            return e
        if isinstance(e, (dict, list, str)) and len(e) == 0:
            return e
        return replace_symbols(keys, vals, e)

    return apply


def eqn_lines(e):
    """`name = rhs` lines from a dict, the form read by the engine entry points."""
    if not e:
        return None
    return [f"{k} = {v}" for k, v in e.items()]


_FREE_EXP = re.compile(r"[A-Za-z_][A-Za-z0-9_]*\s*\^\s*(?![0-9])")


def free_exponent_bases(exprs, states):
    """States that are the base of a free exponent (`C3` in `C3^nhill`), also inside a bracketed base
    (`(C3/v)^nhill`)."""
    exprs = _as_list(exprs)
    if not exprs or not states:
        return []
    bases = []
    for e in exprs:
        text = str(e).replace("**", "^")
        for m in _FREE_EXP.finditer(text):
            b = re.sub(r"\s*\^.*$", "", m.group(0))
            if b not in bases:
                bases.append(b)
        if ")^" in text.replace(" ", ""):
            import sympy as spy

            from .sym.parse import model_sympify

            try:
                pows = model_sympify(text).atoms(spy.Pow)
            except SYMPY_FAILS:
                continue
            for pw in pows:
                if not pw.exp.is_number:
                    bases += sorted({str(x) for x in pw.base.free_symbols} - set(bases))
    st = set(states)
    return [b for b in bases if b in st]


_FUNS = {
    "exp": math.exp,
    "log": lambda x, b=None: math.log(x) if b is None else math.log(x, b),
    "log10": math.log10,
    "log2": math.log2,
    "sqrt": math.sqrt,
    "abs": abs,
    "sin": math.sin,
    "cos": math.cos,
    "tan": math.tan,
    "sinh": math.sinh,
    "cosh": math.cosh,
    "tanh": math.tanh,
    "exp10": lambda x: 10.0**x,
    "max": max,
    "min": min,
    "pmax": max,
    "pmin": min,
    "ifelse": lambda c, a, b: a if c else b,
}


def to_python(expr):
    """The expression as Python source: `^` becomes `**`, R constants map to Python."""
    parts = []
    for kind, text in tokens(expr):
        if kind == "op" and text == "^":
            parts.append("**")
        elif kind == "num":
            t = text.rstrip("L") if text[-1:] == "L" and not text.startswith("0x") else text
            parts.append(
                {"TRUE": "True", "FALSE": "False", "Inf": "inf", "NaN": "nan", "NA": "nan", "NULL": "None"}.get(t, t)
            )
        elif kind == "op" and text in ("&&", "&"):
            parts.append(" and ")
        elif kind == "op" and text in ("||", "|"):
            parts.append(" or ")
        elif kind == "op" and text == "!":
            parts.append(" not ")
        else:
            parts.append(text)
    return "".join(parts)


def eval_numeric(expr, env=None):
    """Numeric value of an R expression with the symbols in `env`; None on failure."""
    names = {"inf": math.inf, "nan": math.nan, "pi": math.pi}
    names.update(_FUNS)
    if env:
        names.update(env)
    try:
        v = eval(compile(to_python(expr), "<expr>", "eval"), {"__builtins__": {}}, names)
        return float(v)
    except (*SYMPY_FAILS, NameError):
        return None


def _ratio(s):
    """The Fraction of a quotient of integers such as ``3/2`` or ``-(3/2)``, else None."""
    t = s[1:].lstrip() if s[:1] in "+-" else s
    if t[:1] == "(" and t[-1:] == ")":
        t = t[1:-1].strip()
    m = _RATIO.fullmatch(t)
    if m is None:
        return None
    q = Fraction(int(m.group(1)), int(m.group(2)))
    return -q if s[:1] == "-" else q


def is_number(x):
    """Whether the string parses as an R number (as.numeric() is not NA) or is a quotient of integers."""
    if isinstance(x, numbers.Real) and not isinstance(x, bool):
        return not math.isnan(x)
    if isinstance(x, str) and _ratio(x.strip()) is not None:
        return True
    try:
        s = str(x).strip()
        if s in ("Inf", "-Inf"):
            return True
        float(s)
        return s.lower() not in ("nan", "inf", "-inf", "infinity", "-infinity")
    except (TypeError, ValueError):
        return False


def as_number(x):
    """The R number of a string or number, None when it is not one."""
    if not is_number(x):
        return None
    s = str(x).strip()
    if s == "Inf":
        return math.inf
    if s == "-Inf":
        return -math.inf
    q = _ratio(s)
    return float(s) if q is None else float(q)


def sym_sort(x):
    """Sort in byte order (R radix sort in the C locale)."""
    return sorted(x, key=lambda s: s.encode())
