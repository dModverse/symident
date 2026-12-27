"""Closed-form entries: monomial strings, rational fits from residues, back-substitution."""

import re

import numpy as np

from .. import _core
from ..errors import SYMPY_FAILS, sympy_fail
from ..gfp import rat_recon
from ..sym.charts import recast_backsub_expr
from ..sym.exact import bounded_cancel
from ..sym.modp import eval_rational_mod
from ..sym.parse import _RPrinter, model_sympify


def mono_string(expo, vars_):
    """The monomial with exponents `expo` in `vars_` as a string, "1" for the constant."""
    terms = []
    for k, v in enumerate(vars_):
        e = int(expo[k])
        if e != 0:
            terms.append(v if e == 1 else f"{v}^{e}")
    return "*".join(terms) if terms else "1"


def poly_string(numc, denc, mons, vars_):
    """The polynomial with coefficients `numc`/`denc` on the monomials `mons` as a string."""
    parts = []
    for j in range(mons.shape[0]):
        n, d = numc[j], denc[j]
        if n == "0":
            continue
        coef = n if d == "1" else f"({n}/{d})"
        ms = mono_string(mons[j], vars_)
        parts.append(coef if ms == "1" else f"{coef}*{ms}")
    return " + ".join(parts) if parts else "0"


def reconstruct_entry(sample_u, mons, residues, primes):
    """One nullspace entry as a rational function; None if no fit of bounded degree exists."""
    n_mon = mons.shape[0]
    coef_res = np.zeros((2 * n_mon, len(primes)), dtype=np.int64)
    free_col = None
    for j, p in enumerate(primes):
        fit = _core.sym_fit_rational(sample_u, mons, np.asarray(residues[:, j], dtype=np.int64), p)
        if fit.get("status") != "ok":
            return None
        if free_col is None:
            free_col = fit["free_col"]
        elif fit["free_col"] != free_col:
            return None
        coef_res[:, j] = fit["coeffs"]
    rec = rat_recon(coef_res, list(primes))
    if any(d == "0" for d in rec["den"]):
        return None
    return {
        "num_coef_n": rec["num"][:n_mon],
        "num_coef_d": rec["den"][:n_mon],
        "den_coef_n": rec["num"][n_mon:],
        "den_coef_d": rec["den"][n_mon:],
    }


def simplify(expr):
    """`expr` canceled by SymPy as a string, every name a symbol; `expr` itself on failure."""
    try:
        e = bounded_cancel(model_sympify(str(expr)))
        if e is None:
            return expr
        out = _RPrinter().doprint(e)
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return expr
    return out


def recast_backsub(vector, recast):
    """The entries of `vector` with the recast coordinates substituted back; an entry unchanged on failure."""
    e_n = [str(r["E"]) for r in recast]
    l_n = [str(r["L"]) for r in recast]
    b_n = [str(r["base"]) for r in recast]
    x_n = [str(r["exp"]) for r in recast]
    out = {}
    for k, x in vector.items():
        try:
            v = recast_backsub_expr(str(x), e_n, l_n, b_n, x_n)
            out[k] = v if isinstance(v, str) else str(x)
        except SYMPY_FAILS as exc:
            sympy_fail(exc)
            out[k] = str(x)
    return out


_NAME = re.compile(r"[A-Za-z_][A-Za-z0-9_.]*")


def eval_modq(expr, env, q):
    """The value of a rational expression at the integer point env modulo q; None if the denominator vanishes."""
    # the names the expression holds: a point over many coordinates adds no symbol to the parse
    names = [nm for nm in dict.fromkeys(_NAME.findall(str(expr))) if nm in env]
    try:
        v = eval_rational_mod(str(expr), names, [int(env[nm]) for nm in names], int(q))
    except SYMPY_FAILS as exc:
        sympy_fail(exc)
        return None
    return None if v is None else int(v)


def _strip_name(nm):
    return re.sub(r"\|c[0-9]+$", "", nm)
