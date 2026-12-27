"""Parsing of model lines into sympy expressions with a symbol table free of predefined sympy names."""

import functools
import io
import math
import tokenize

import sympy as spy
from sympy.parsing.sympy_parser import parse_expr, rationalize, standard_transformations
from sympy.printing.str import StrPrinter

from .. import session
from ..errors import BalanceSizeError

# primes below 1518500213, msolve's bound for FGLM
_PRIMES = [1518500183, 1518500173, 1518500171, 1518500143, 1518500141, 1518500131, 1518500101, 1518500077]


def _as_list(x):
    if x is None:
        return []
    if isinstance(x, str):
        return [x]
    return list(x)


def _clean(line):
    return line.replace('"', "").replace("^", "**").strip()


def _build_symbol_table(all_lines):
    """Map every non-function identifier but pi to a sympy Symbol, so E, I, S, N are model variables."""
    syms, funcs = set(), set()
    for raw in all_lines:
        line = _clean(raw)
        if not line:
            continue
        try:
            toks = list(tokenize.generate_tokens(io.StringIO(line).readline))
        except (tokenize.TokenError, IndentationError):
            toks = []
        for i, t in enumerate(toks):
            if t.type == tokenize.NAME:
                nxt = toks[i + 1] if i + 1 < len(toks) else None
                if nxt is not None and nxt.type == tokenize.OP and nxt.string == "(":
                    funcs.add(t.string)
                else:
                    syms.add(t.string)
    syms -= funcs | {"pi"}
    return {s: spy.Symbol(s) for s in syms}


def _function_aliases():
    """Functions of the model language that sympy lacks by name or defines differently, as sympy expressions."""
    # built once: every parse of a line reads them
    if not _ALIASES:
        _ALIASES.update(_build_function_aliases())
    return dict(_ALIASES)


_ALIASES: dict = {}


def _build_function_aliases():
    x = spy.Symbol("_x_")
    return {
        "log10": spy.Lambda(x, spy.log(x) / spy.log(10)),
        "log2": spy.Lambda(x, spy.log(x) / spy.log(2)),
        "exp10": spy.Lambda(x, spy.Integer(10) ** x),
        "exp2": spy.Lambda(x, spy.Integer(2) ** x),
        "ln": spy.log,
        "acot": spy.Lambda(x, spy.atan(1 / x)),
        "asec": spy.Lambda(x, spy.acos(1 / x)),
        "acsc": spy.Lambda(x, spy.asin(1 / x)),
        "acoth": spy.Lambda(x, spy.atanh(1 / x)),
        "asech": spy.Lambda(x, spy.acosh(1 / x)),
        "acsch": spy.Lambda(x, spy.asinh(1 / x)),
        "round": spy.Lambda(x, spy.floor(x + spy.Rational(1, 2))),
    }


# the functions of the model language that are not switches, by name
_MODEL_FUNCTIONS = {
    "exp": spy.exp,
    "log": spy.log,
    "sqrt": spy.sqrt,
    "cbrt": spy.cbrt,
    "root": spy.root,
    "pow": spy.Pow,
    "sin": spy.sin,
    "cos": spy.cos,
    "tan": spy.tan,
    "cot": spy.cot,
    "sec": spy.sec,
    "csc": spy.csc,
    "asin": spy.asin,
    "acos": spy.acos,
    "atan": spy.atan,
    "atan2": spy.atan2,
    "sinh": spy.sinh,
    "cosh": spy.cosh,
    "tanh": spy.tanh,
    "coth": spy.coth,
    "sech": spy.sech,
    "csch": spy.csch,
    "asinh": spy.asinh,
    "acosh": spy.acosh,
    "atanh": spy.atanh,
    "erf": spy.erf,
    "erfc": spy.erfc,
    "floor": spy.floor,
    "ceiling": spy.ceiling,
}


def model_function(name):
    """The sympy callable of a function of the model language, None for an unknown name."""
    return _function_aliases().get(name) or _MODEL_FUNCTIONS.get(name)


class _RPrinter(StrPrinter):
    """Prints Euler's number as exp(1)."""

    def _print_Exp1(self, expr):
        return "exp(1)"


def to_r(e):
    """A sympy expression as a model string, `^` for powers and Euler's number as exp(1); in a string only the powers
    are replaced by `^`."""
    if isinstance(e, str):
        return e.replace("**", "^")
    return _RPrinter().doprint(spy.sympify(e)).replace("**", "^")


# a decimal literal is the rational number it writes, so that 1.4/(7/5) is exactly 1
_TRANSFORMS = standard_transformations + (rationalize,)


def _make_parse(local_dict):
    # memoized per string: conditions and segments repeat the same lines
    memo = {}

    def parse(rhs):
        key = str(rhs)
        e = memo.get(key)
        if e is None:
            e = parse_expr(_clean(rhs), local_dict=local_dict, transformations=_TRANSFORMS, evaluate=True)
            memo[key] = e
        return e

    return parse


def _make_local_parse(all_lines):
    """Symbol table with the model names as symbols and the function aliases, and a parser bound to this table."""
    local = _build_symbol_table(all_lines)
    local.update(_function_aliases())
    return local, _make_parse(local)


def model_sympify(text):
    """`text` (R syntax) as a SymPy expression with every name but pi a Symbol, also S, N, E, I or beta."""
    return _model_sympify(str(text))


# the conditions and copies of a model repeat the same lines; SymPy expressions are immutable
@functools.lru_cache(maxsize=1 << 16)
def _model_sympify(text):
    _, parse = _make_local_parse([text])
    return spy.sympify(parse(text))


def _read_equations(lines, parse):
    variables, functions = [], []
    for raw in lines:
        line = _clean(raw)
        if "=" not in line:
            continue
        lhs, rhs = line.split("=", 1)
        variables.append(spy.Symbol(lhs.strip()))
        functions.append(parse(rhs))
    allsyms = set()
    for f in functions:
        allsyms |= set(spy.sympify(f).free_symbols)
    parameters = sorted(allsyms - set(variables), key=spy.default_sort_key)
    return variables, functions, parameters


# raised when an expression is not a rational function of the coordinates
class _NotRationalError(Exception):
    pass


def _is_rational_expr(e):
    """Whether e is a rational function of the symbols it contains: no transcendental function, no non-integer power."""
    e = spy.sympify(e)
    for a in spy.preorder_traversal(e):
        if a.is_Function:
            return False
        if a.is_Pow and not a.exp.is_Integer:
            return False
    return True


# terms up to which a right-hand side is multiplied out
EXPAND_TERMS = 500
# terms of a numerator up to which the balances of a model are cleared to polynomials
CLEAR_TERMS = 20000


def nodes(e, cap):
    """The number of nodes of the tree `e`, counted up to `cap`: unlike count_ops() it evaluates no assumptions and
    ends on a tree whose shared parts are exponentially many."""
    n, stack = 0, [e]
    while stack:
        n += 1
        if n > cap:
            break
        stack.extend(stack.pop().args)
    return n


def term_count(e):
    """The number of terms of `e` after expansion, before like terms are collected."""
    if e.is_Add:
        return sum(term_count(x) for x in e.args)
    if e.is_Mul:
        return math.prod(term_count(x) for x in e.args)
    if e.is_Pow and e.exp.is_Integer:
        return term_count(e.base) ** min(abs(int(e.exp)), 64)
    return 1


@functools.lru_cache(maxsize=65536)
def numer_denom(e):
    """The numerator and the denominator of `e` over a common denominator, not expanded."""
    return spy.fraction(spy.together(e))


def cleared(e, what):
    """The expanded numerator of `e`, named `what`; raises a BalanceSizeError past CLEAR_TERMS terms."""
    num = spy.fraction(spy.together(spy.sympify(e)))[0]
    if term_count(num) > CLEAR_TERMS:
        why = f"{what} exceeds {CLEAR_TERMS:,} terms over a common denominator"
        session.note("limits", why)
        raise BalanceSizeError(why)
    return spy.expand(num)


def expand_small(e, most=EXPAND_TERMS):
    """`e` expanded if the expansion has at most `most` terms, else unchanged."""
    e = spy.sympify(e)
    return spy.expand(e) if term_count(e) <= most else e
