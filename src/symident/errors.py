"""Expected failures of a route, and the record of every other exception a route absorbs."""

import sys
from tokenize import TokenError

from sympy.polys.polyerrors import BasePolynomialError

from . import session, state


class RouteError(Exception):
    """A route that does not apply or does not yield a result; the message states the reason."""


class InputError(ValueError):
    """An argument or a part of the model with an invalid form; the message names it."""


class InapplicableError(TypeError, ValueError):
    """An expression not supported by a helper; caught where TypeError or ValueError is."""


class LimitError(Exception):
    """A step beyond a cap on size, work or time; the message names the cap."""


class BalanceSizeError(LimitError, ValueError):
    """A balance of the model beyond the cap on the terms."""


# failures of SymPy on a valid expression: no polynomial form, no solution method, a
# value that is not a number, a pole, an expression too deep to traverse or to parse
SYMPY_FAILS = (
    BasePolynomialError,
    NotImplementedError,
    TypeError,
    ValueError,
    ArithmeticError,
    RecursionError,
    SyntaxError,
    TokenError,
)

# failures a route meets on a valid model: SymPy, a route that does not apply, a cap, the memory; every other
# exception is a fault of the code and propagates
ROUTE_FAILS = SYMPY_FAILS + (RouteError, LimitError, MemoryError)


def swallow(exc, where):
    """Record `exc` from the route at `where` in info["errors"]; raise it on DEBUG, missing msolve or a prime rerun."""
    from .gfp import NeedPrimesError
    from .sym.msolve import MsolveMissingError

    if state.env("DEBUG") or isinstance(exc, (NeedPrimesError, MsolveMissingError)):
        raise exc
    session.note("errors", f"{where}: {type(exc).__name__}: {str(exc)[:200]}")


# records beyond this many are dropped; summary() says how many it shows
ERRORS_KEPT = 200


def sympy_fail(exc):
    """Record a failure of SymPy; with DEBUG, raise a TypeError or ValueError that SymPy did not raise."""
    tb, in_sympy = exc.__traceback__, False
    while tb is not None:
        in_sympy = in_sympy or "/sympy/" in tb.tb_frame.f_code.co_filename.replace("\\", "/")
        tb = tb.tb_next
    if (
        state.env("DEBUG")
        and isinstance(exc, (TypeError, ValueError))
        and not isinstance(exc, InapplicableError)
        and not in_sympy
    ):
        raise exc
    s = state.get("session")
    if s is None or len(s.notes["errors"]) >= ERRORS_KEPT:
        return
    f = sys._getframe(1)
    where = f"{f.f_globals.get('__name__', '?').removeprefix('symident.')}.{f.f_code.co_name}"
    session.note("errors", f"{where}: {type(exc).__name__}: {str(exc)[:120]}")
