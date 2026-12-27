"""Exponentials and trigonometric functions of states as auxiliary coordinates."""

import math

import sympy as spy

from .. import session
from ..errors import RouteError
from .charts import _exp_atom, _has_exp
from .factor import factor, factor_list
from .linalg import _rank_mod
from .modp import _modp_rational
from .parse import _as_list, _is_rational_expr, _make_local_parse, expand_small


class SeriesExp(spy.Function):
    """exp(w) for a w that vanishes at the state of zero gaps, evaluated by the kernel as a series."""

    nargs = 1

    @classmethod
    def eval(cls, w):
        if w.is_zero:
            return spy.Integer(1)

    def fdiff(self, argindex=1):
        return self


class SeriesLog1p(spy.Function):
    """log(1 + w) for a w that vanishes at the state of zero gaps, evaluated by the kernel as a series."""

    nargs = 1

    @classmethod
    def eval(cls, w):
        if w.is_zero:
            return spy.Integer(0)

    def fdiff(self, argindex=1):
        return 1 / (1 + self.args[0])


class SeriesSin(spy.Function):
    """sin(w) for a w that vanishes at the state of zero gaps, evaluated by the kernel as a series."""

    nargs = 1

    @classmethod
    def eval(cls, w):
        if w.is_zero:
            return spy.Integer(0)

    def fdiff(self, argindex=1):
        return SeriesCos(self.args[0])


class SeriesCos(spy.Function):
    """cos(w) for a w that vanishes at the state of zero gaps, evaluated by the kernel as a series."""

    nargs = 1

    @classmethod
    def eval(cls, w):
        if w.is_zero:
            return spy.Integer(1)

    def fdiff(self, argindex=1):
        return -SeriesSin(self.args[0])


def _chains(K, chain_of):
    """The tape indices of each chain, consecutive; one chain per tape without `chain_of`."""
    if chain_of is None:
        return [[c] for c in range(K)]
    out = []
    for c in range(K):
        if c and chain_of[c] == chain_of[c - 1]:
            out[-1].append(c)
        else:
            out.append([c])
    return out


_PRE = "_sx_"


def pre_state(name):
    """The symbol that denotes state `name` immediately before an event in a marked event value."""
    return spy.Symbol(_PRE + str(name))


def pre_state_name(sym):
    """The state that a pre_state() symbol denotes, else None."""
    nm = str(sym)
    return nm[len(_PRE) :] if nm.startswith(_PRE) else None


def _series_events(S, ic, ev, chain_of, ln):
    """`ev` with the states before an event as pre_state() symbols, so that plain names in a value are initial values
    as in `ic`, and every exp, log, non-integer power, sin, cos and tan of them as the value of the term at zero gaps
    multiplied by or added to a series in the _SERIES functions; or {'why': ...}. The value at zero gaps composes the
    events from the start of the chain; `ln(r)` is the logarithm of a positive number r. Values already marked are
    unchanged, and an event flagged `t0` is assigned the value at zero gaps. `plain` stores the original value for the
    symbolic checks."""
    states = set(S)
    sym_of = {str(x): x for x in S}
    out = [list(evs) for evs in ev]

    def compose(cur, method, v):
        return {"replace": v, "add": cur + v, "multiply": cur * v}[method]

    def series_exp(psi, psi0, r):
        # r^psi = r^psi0 * exp(log(r)*(psi - psi0)), psi0 the value at zero gaps
        if r == spy.E:
            return spy.exp(psi0) * SeriesExp(psi - psi0)
        return r**psi0 * SeriesExp(ln(r) * (psi - psi0))

    def series_log(u, u0):
        if u0 == 0:
            raise _NotExpandableError()
        return spy.log(u0) + SeriesLog1p(u / u0 - 1)

    def rewrite(e, x0):
        if not (e.free_symbols & states):
            return e
        if e in states:
            return pre_state(e)
        if e.is_Pow and e.exp.is_Integer:
            return rewrite(e.base, x0) ** e.exp
        be = _exp_atom(e)
        if be is not None:
            return series_exp(rewrite(be[1], x0), be[1].xreplace(x0), be[0])
        if e.is_Pow:
            # b^c = exp(c*log(b)) of a base that reads the states
            b0, c0 = e.base.xreplace(x0), e.exp.xreplace(x0)
            lg = series_log(rewrite(e.base, x0), b0)
            return series_exp(rewrite(e.exp, x0) * lg, c0 * spy.log(b0), spy.E)
        if isinstance(e, spy.log):
            return series_log(rewrite(e.args[0], x0), e.args[0].xreplace(x0))
        if isinstance(e, (spy.sin, spy.cos, spy.tan)):
            # sin(u0 + w) and cos(u0 + w) by the addition theorems, u0 the value at zero gaps
            u0 = e.args[0].xreplace(x0)
            w = rewrite(e.args[0], x0) - u0
            sn = spy.sin(u0) * SeriesCos(w) + spy.cos(u0) * SeriesSin(w)
            cs = spy.cos(u0) * SeriesCos(w) - spy.sin(u0) * SeriesSin(w)
            return {spy.sin: sn, spy.cos: cs, spy.tan: sn / cs}[type(e)]
        if e.is_Add or e.is_Mul:
            return e.func(*[rewrite(a, x0) for a in e.args])
        raise _NotExpandableError()

    for chain in _chains(len(ev), chain_of):
        x0 = {s: spy.sympify(ic[chain[0]].get(str(s), s)) for s in S}
        for c in chain:
            pre = dict(x0)
            new = []
            for e in ev[c]:
                v = spy.sympify(e["value"])
                if e.get("t0"):
                    # an event at a start at rest reads the resting coordinates themselves
                    at_pre = v.xreplace(pre)
                    new.append(dict(e, value=at_pre))
                elif e.get("marked"):
                    at_pre = v.xreplace({pre_state(s): pre[s] for s in S})
                    new.append(e)
                else:
                    at_pre = v.xreplace(pre)
                    try:
                        new.append(dict(e, value=rewrite(v, pre), marked=True, plain=v))
                    except _NotExpandableError:
                        return {
                            "why": "the event value %s for %s is a function of the states that the "
                            "finite-field engine does not expand" % (v, e["var"])
                        }
                var = sym_of.get(str(e["var"]))
                if var is not None:
                    x0[var] = compose(x0[var], str(e["method"]), at_pre)
            out[c] = new
    return out


class _NotExpandableError(RouteError):
    """An event value term without a series representation in _series_events()."""


def _state_events(ev, states, atoms):
    """The first event with an atom of `atoms(value)` that depends on `states`, and this atom, else None."""
    for evs in ev:
        for e in evs:
            for a in atoms(spy.sympify(e["value"])):
                if a.free_symbols & states:
                    return e, a
    return None


def _canon_exp_base(b):
    """(r, k) with b = r^k, r = E or a positive rational that is not a perfect power, else None."""
    if b == spy.E:
        return spy.E, 1
    b = spy.nsimplify(b, rational=True)
    if not (b.is_Rational and b.is_positive) or b == 1:
        return None
    sign = 1
    if b < 1:
        b, sign = 1 / b, -1
    fp, fq = spy.factorint(b.p), spy.factorint(b.q)
    g = 0
    for e in list(fp.values()) + list(fq.values()):
        g = math.gcd(g, int(e))
    num = den = 1
    for pr, e in fp.items():
        num *= pr ** (e // g)
    for pr, e in fq.items():
        den *= pr ** (e // g)
    return spy.Rational(num, den), sign * g


def _exp_terms(b, u):
    """b^u = r^(c0 + sum q*t): (r, c0, {t: q}) with q rational, or None."""
    rk = _canon_exp_base(b)
    if rk is None:
        return None
    r, k = rk
    u = spy.expand(spy.nsimplify(k * u, rational=True))
    terms = dict(u.as_coefficients_dict())
    c0 = terms.pop(spy.Integer(1), spy.Integer(0))
    if not (c0.is_Rational and all(q.is_Rational for q in terms.values())):
        return None
    return r, c0, terms


def _log_basis(r):
    """log(r) as {1: 1} for r = E, else {prime: exponent}."""
    if r == spy.E:
        return {1: 1}
    d = dict(spy.factorint(r.p))
    for pr, e in spy.factorint(r.q).items():
        d[pr] = d.get(pr, 0) - e
    return d


def _terms_independent(atoms):
    """True if 1 and the exponents tau*log(r) of [(r, tau)] are independent over Q; None for non-rational values."""
    if not atoms:
        return True
    comps = [_log_basis(r) for r, _ in atoms]
    basis = sorted({b for d in comps for b in d}, key=str)
    taus = [t for _, t in atoms]
    syms = sorted(set().union(*[t.free_symbols for t in taus]), key=str)
    m, nb = len(atoms), len(basis)
    rng = session.current().rng("recast.independent")
    rows, npts = [], 0
    for _ in range(4 * (m + 3)):
        pt = {s: spy.Integer(rng.randint(2, 996)) for s in syms}
        vals = [t.xreplace(pt) for t in taus]
        vals = [v if v.is_Rational else spy.nsimplify(v) for v in vals]
        if not all(v.is_Rational for v in vals):
            continue
        for bi, b in enumerate(basis):
            rows.append([comps[k].get(b, 0) * vals[k] for k in range(m)] + [1 if j == bi else 0 for j in range(nb)])
        npts += 1
        if npts >= m + 3:
            break
    if npts < m + 1:
        return None
    # full rank over GF(p) implies full rank over Q
    for p in (2147483629, 2147483587):
        if any(spy.Rational(v).q % p == 0 for r in rows for v in r):
            continue
        mod_rows = [[_modp_rational(v, p) for v in r] for r in rows]
        if _rank_mod(mod_rows, p) == m + nb:
            return True
    return spy.Matrix(rows).rank() == m + nb


# the largest integer power of a shared exponential leaf of log leaves; an atom past it gets a separate leaf
_MAX_POWER = 1 << 12


def _beyond_power(terms, den, key):
    """Whether a term q*t of `terms` yields a power above _MAX_POWER of the leaf with denominator den[key(t)]."""
    return any(key(t) in den and abs(q * den[key(t)]) > _MAX_POWER for t, q in terms.items())


def _symbol_logs(u, states):
    """Whether `u` contains the logarithm of an expression in symbols other than `states`."""
    return any(not (L.args[0].is_number or L.args[0].free_symbols & states) for L in spy.sympify(u).atoms(spy.log))


class _ExpCtx:
    """Fresh symbols and constant leaves of one rewrite: e^(1/L0) as `ec`, log(p) as one leaf per prime."""

    def __init__(self, taken):
        self.taken = set(taken)
        self.ec = self.fresh("_e_", positive=True)
        self.ln_sym = {}
        # leaves V = log(p) of exponents, shared by the dynamics and the leaf level
        self.logs, self.log_of = [], {}

    def fresh(self, stem, **kw):
        """A new symbol from `stem`, with underscores appended until the name is unused; the name is then reserved."""
        nm = stem
        while nm in self.taken:
            nm += "_"
        self.taken.add(nm)
        return spy.Symbol(nm, **kw)

    def ln_of(self, r):
        """log(r) as a combination of one leaf per prime."""
        out = spy.Integer(0)
        for pr, e in _log_basis(r).items():
            if pr == 1:
                out += e
                continue
            if pr not in self.ln_sym:
                self.ln_sym[pr] = self.fresh("_ln%d_" % pr, positive=True)
            out += e * self.ln_sym[pr]
        return out

    @staticmethod
    def rpow(r, e):
        """`r` to the power `e`, as exp(e) for the base E."""
        return spy.exp(e) if r == spy.E else r**e

    def const(self, r, c0):
        """r^c0, None if it is irrational and not a power of e."""
        if c0 == 0:
            return spy.Integer(1)
        if r == spy.E:
            return self.ec**c0
        return r**c0 if c0.is_Integer else None

    def numbers(self, e):
        """E as the leaf ec, log(b) of a number as a multiple of a log leaf."""
        e = spy.sympify(e).xreplace({spy.E: self.ec})
        rep = {}
        for L in e.atoms(spy.log):
            if L.args[0].is_number:
                rk = _canon_exp_base(L.args[0])
                if rk is not None:
                    rep[L] = rk[1] * self.ln_of(rk[0])
        return e.xreplace(rep) if rep else e


def _term_basis(ts):
    """{t: (c0, {b: q})}: each exponent term as an exact rational combination of 1 and earlier ones, or itself."""
    ts = sorted(ts, key=lambda t: (spy.count_ops(t), str(t)))
    syms = sorted(set().union(*[t.free_symbols for t in ts]), key=str) if ts else []
    rng = session.current().rng("recast.basis")
    pts = []
    for _ in range(4 * (len(ts) + 3)):
        pt = {x: spy.Integer(rng.randint(2, 996)) for x in syms}
        vals = [t.xreplace(pt) for t in ts]
        if all(v.is_Rational for v in vals):
            pts.append(vals)
        if len(pts) >= len(ts) + 3:
            break
    out, basis = {}, []
    for j, t in enumerate(ts):
        out[t] = (spy.Integer(0), {t: spy.Integer(1)})
        if len(pts) < len(basis) + 2:
            basis.append(j)
            continue
        A = spy.Matrix([[1] + [v[k] for k in basis] for v in pts])
        bv = spy.Matrix([v[j] for v in pts])
        try:
            sol, par = A.gauss_jordan_solve(bv)
        except ValueError:
            basis.append(j)
            continue
        sol = sol.xreplace({x: 0 for x in par})
        comb = sol[0] + sum((sol[i + 1] * ts[k] for i, k in enumerate(basis)), spy.Integer(0))
        if spy.cancel(comb - t) != 0:
            basis.append(j)
            continue
        out[t] = (sol[0], {ts[k]: sol[i + 1] for i, k in enumerate(basis) if sol[i + 1] != 0})
    return out


def _by_base(r, terms):
    """The terms of r^(sum q t) as {(base, t): q} over the primes of r, or E."""
    if r == spy.E:
        return {(spy.E, t): q for t, q in terms.items()}
    return {(spy.Integer(pr), t): q * e for pr, e in _log_basis(r).items() for t, q in terms.items()}


def _exp_leaf_canon(exprs, ctx, held=None):
    """{'exprs', 'atoms', 'logs'} over leaves W = r^(tau/L) and V = log(p), or {'why': ...}."""
    exprs = [ctx.numbers(e) for e in exprs]
    held = held if held is not None else [set()] * len(exprs)
    atoms, logs, log_of = [], ctx.logs, ctx.log_of
    for e, hs in zip(exprs, held):
        if any((be := _exp_atom(a)) is not None and be[1].free_symbols & hs for a in e.atoms(spy.exp, spy.Pow)):
            return {"why": "an event value with the exponential of a state is not supported"}
    while True:
        exprs = _exponent_logs(exprs, ctx, held, logs, log_of)
        found = {}
        for e in exprs:
            for at in e.atoms(spy.exp, spy.Pow):
                if at in found or _exp_atom(at) is None:
                    continue
                if any(_exp_atom(a) is not None for a in _exp_atom(at)[1].atoms(spy.exp, spy.Pow)):
                    continue
                dec = _exp_terms(*_exp_atom(at))
                if dec is None or ctx.const(dec[0], dec[1]) is None:
                    return {
                        "why": 'the exponential %s is not supported by engine="modular"; try engine="symbolic"' % at
                    }
                found[at] = dec
        if not found:
            break
        # one leaf per prime (or e) and exponent term, the terms reduced to a rational basis per base
        split = {at: _by_base(r, terms) for at, (r, _c0, terms) in found.items()}
        rel = {}
        for B in {B for sp in split.values() for B, _ in sp}:
            rel[B] = _term_basis({t for sp in split.values() for (b, t) in sp if b == B})
        pieces = {}
        for at, sp in split.items():
            pc, cst = {}, {}
            for (B, t), q in sp.items():
                c0t, comb = rel[B][t]
                cst[B] = cst.get(B, 0) + q * c0t
                for tb, qb in comb.items():
                    pc[(B, tb)] = pc.get((B, tb), 0) + q * qb
            if any(ctx.const(B, c) is None for B, c in cst.items()):
                return {
                    "why": "exponents that are linearly dependent over the rationals "
                    "up to a constant that is not an integer power are not supported"
                }
            pieces[at] = ({k: v for k, v in pc.items() if v != 0}, cst)
        den = {}
        for pc, _ in pieces.values():
            for key, q in pc.items():
                den[key] = spy.ilcm(den.get(key, 1), spy.Rational(q).q)
        vs = {lf["V"] for lf in logs}
        whole = {
            at
            for at, (pc, _) in pieces.items()
            if _beyond_power(pc, den, lambda k: k) and any(k[1].free_symbols & vs for k in pc)
        }
        den = {}
        for at, (pc, _) in pieces.items():
            for key, q in pc.items():
                if at not in whole:
                    den[key] = spy.ilcm(den.get(key, 1), spy.Rational(q).q)
        key_w = {}
        for (r, t), L in sorted(den.items(), key=lambda kv: (str(kv[0][0]), str(kv[0][1]))):
            W = ctx.fresh("_ew%d_" % (len(atoms) + 1), positive=True)
            key_w[(r, t)] = W
            atoms.append({"W": W, "r": r, "tau": t, "L": L})
        repl = {}
        for at in sorted(whole, key=str):
            r, c0, terms = found.pop(at)
            W = ctx.fresh("_ew%d_" % (len(atoms) + 1), positive=True)
            atoms.append({"W": W, "r": r, "tau": c0 + sum((q * t for t, q in terms.items()), spy.Integer(0)), "L": 1})
            repl[at] = W
        for at, (r, c0, _terms) in found.items():
            v = ctx.const(r, c0)
            pc, cst = pieces[at]
            for B, c in cst.items():
                v = v * ctx.const(B, c)
            for key, q in pc.items():
                v = v * key_w[key] ** int(q * den[key])
            repl[at] = v
        exprs = [e.xreplace(repl) for e in exprs]
    # e^c as integer powers of the leaf e^(1/L0)
    L0 = 1
    for e in exprs + [w["tau"] for w in atoms]:
        for pw in e.atoms(spy.Pow):
            if pw.base == ctx.ec:
                L0 = spy.ilcm(L0, spy.Rational(pw.exp).q)
    ec_sub = {ctx.ec: ctx.ec**L0}
    exprs = [e.xreplace(ec_sub) for e in exprs]
    for w in atoms:
        w["tau"] = w["tau"].xreplace(ec_sub)
    ctx.L0 = L0
    ind = _terms_independent([(w["r"], w["tau"]) for w in atoms])
    if ind is None:
        return {
            "why": "an exponent is not a rational function of the coordinates (a logarithm of an initial "
            "value in an exponent); give that initial value as a parameter"
        }
    if not ind:
        return {"why": "exponents that are linearly dependent over the rationals are not supported"}
    return {"exprs": exprs, "atoms": atoms, "logs": logs}


def _exponent_logs(vals, ctx, held, leaves, leaf_of):
    """The values with each logarithm in an exponent expressed in leaves V = log(p), one per irreducible factor p,
    which are added to `leaves`."""

    def as_logs(u):
        num, den = spy.fraction(spy.together(u))
        out = spy.Integer(0)
        for part, sgn in ((num, 1), (den, -1)):
            c, facs = factor_list(part)
            # a negative content is absorbed by negating a factor of odd multiplicity
            odd = next((i for i, (_, m) in enumerate(facs) if m % 2), None)
            if c < 0 and odd is not None:
                c, facs[odd] = -c, (-facs[odd][0], facs[odd][1])
            if c <= 0:
                return None
            out += sgn * ctx.numbers(spy.log(c))
            for p, m in facs:
                if p not in leaf_of:
                    leaf_of[p] = ctx.fresh("_el%d_" % (len(leaves) + 1), real=True)
                    leaves.append({"V": leaf_of[p], "p": p})
                out += sgn * m * leaf_of[p]
        return out

    out = []
    for e, states in zip(vals, held):
        rep = {}
        for at in spy.sympify(e).atoms(spy.exp, spy.Pow):
            be = _exp_atom(at)
            if be is None:
                continue
            for L in be[1].atoms(spy.log):
                u = L.args[0]
                if (
                    u.is_number
                    or u.free_symbols & states
                    or L in rep
                    or any(_exp_atom(a) is not None for a in u.atoms(spy.exp, spy.Pow))
                ):
                    continue
                v = as_logs(u)
                if v is not None:
                    rep[L] = v
        out.append(spy.sympify(e).xreplace(rep) if rep else e)
    return out


def _exp_back(atoms, ctx, used):
    """Back-substitution map {name: value string} for the leaves and constants."""
    back = {str(w["W"]): str(ctx.rpow(w["r"], w["tau"] / w["L"])) for w in atoms}
    if ctx.ec in used:
        back[str(ctx.ec)] = str(spy.exp(spy.Rational(1, ctx.L0)))
    for r, s in ctx.ln_sym.items():
        back[str(s)] = "log(%s)" % r
    return back


def _apply_exp_recast(S, per_cond, ev_per, tm_per, taken, chain_of=None, at_rest=False):
    """The model with exponentials as auxiliary states and generic leaves, or {'why': ...} if unsupported."""
    ctx = _ExpCtx(taken)
    rpow, const = ctx.rpow, ctx.const
    S = list(S)
    K = len(per_cond)
    f = [[ctx.numbers(e) for e in p[0]] for p in per_cond]
    g = [[ctx.numbers(e) for e in p[1]] for p in per_cond]
    ic = [{k: ctx.numbers(v) for k, v in p[2].items()} for p in per_cond]
    fss = [list(p[3]) for p in per_cond]
    ev = [[dict(e, value=ctx.numbers(e["value"])) for e in evs] for evs in ev_per]
    tm = [None if t is None else ctx.numbers(t) for t in tm_per]

    # ---- dynamics: auxiliary states, innermost exponential first
    aux = []  # {'X', 'r', 'phi'}
    n_real = len(S)
    while True:
        states = set(S)

        def state_atom(a):
            be = _exp_atom(a)
            return be is not None and bool(be[1].free_symbols & states)

        found = {}
        for c in range(K):
            for e in f[c] + g[c]:
                for at in e.atoms(spy.exp, spy.Pow):
                    if at in found or not state_atom(at):
                        continue
                    if any(state_atom(a) for a in _exp_atom(at)[1].atoms(spy.exp, spy.Pow)):
                        continue
                    dec = _exp_terms(*_exp_atom(at))
                    if dec is None or const(dec[0], dec[1]) is None:
                        return {
                            "why": 'the exponential %s is not supported by engine="modular"; try engine="symbolic"' % at
                        }
                    found[at] = dec
        if not found:
            break
        # an exponent with logarithms of symbols gets one auxiliary state r^u for the whole exponent u,
        # the logarithms of state-free factors in u as leaves
        n_old = len(aux)
        repl = {}
        for at in sorted(found, key=str):
            if not _symbol_logs(_exp_atom(at)[1], states):
                continue
            r, c0, terms = found.pop(at)
            u = c0 + sum((q * t for t, q in terms.items()), spy.Integer(0))
            e = _exponent_logs([spy.exp(u, evaluate=False)], ctx, [states], ctx.logs, ctx.log_of)[0]
            X = ctx.fresh("_ex%d_" % (len(aux) + 1))
            aux.append({"X": X, "r": r, "phi": e.args[0] if isinstance(e, spy.exp) else u})
            repl[at] = X
        den = {}
        for r, _c0, terms in found.values():
            for t, q in terms.items():
                if t.free_symbols & states:
                    den[(r, t)] = spy.ilcm(den.get((r, t), 1), q.q)
        key_x = {}
        for (r, t), D in sorted(den.items(), key=lambda kv: (str(kv[0][0]), str(kv[0][1]))):
            X = ctx.fresh("_ex%d_" % (len(aux) + 1))
            key_x[(r, t)] = X
            aux.append({"X": X, "r": r, "phi": t / D})
        for at, (r, c0, terms) in found.items():
            v = const(r, c0)
            for t, q in terms.items():
                if (r, t) in key_x:
                    v = v * key_x[(r, t)] ** int(q * den[(r, t)])
                else:
                    v = v * rpow(r, q * t)
            repl[at] = v
        f = [[e.xreplace(repl) for e in fc] for fc in f]
        g = [[e.xreplace(repl) for e in gc] for gc in g]
        new_aux = aux[n_old:]
        for c in range(K):
            rhs_of = dict(zip(S, f[c]))
            for a in new_aux:
                phi = a["phi"]
                dphi = sum(spy.diff(phi, s) * rhs_of[s] for s in phi.free_symbols & states)
                f[c].append(expand_small(a["X"] * ctx.ln_of(a["r"]) * dphi))
                ic_sub = {s: ic[c][str(s)] for s in phi.free_symbols & states}
                ic[c][str(a["X"])] = rpow(a["r"], phi.xreplace(ic_sub))
                fss[c].append(spy.Integer(0))
        S += [a["X"] for a in new_aux]

    # an auxiliary state no observable depends on stays at 1 in that condition
    idx = {X: i for i, X in enumerate(S)}
    for c in range(K):
        used = set()
        front = set()
        for e in f[c][:n_real] + g[c]:
            front |= e.free_symbols
        while front:
            nxt = set()
            for a in aux:
                if a["X"] in front and a["X"] not in used:
                    used.add(a["X"])
                    nxt |= f[c][idx[a["X"]]].free_symbols
            front = nxt - used
        for a in aux:
            if a["X"] not in used:
                f[c][idx[a["X"]]] = spy.Integer(0)
                ic[c][str(a["X"])] = spy.Integer(1)

    # later events on a state inside an exponent move the auxiliary states with it
    Sset = set(S)
    for c in range(K):
        out = []
        for e in ev[c]:
            out.append(e)
            queue = [e]
            while queue:
                cur = queue.pop(0)
                for a in aux:
                    phi = a["phi"]
                    vs = [s for s in phi.free_symbols if str(s) == str(cur["var"])]
                    if not vs or f[c][idx[a["X"]]] == 0:
                        continue
                    vsym = vs[0]
                    d1 = spy.diff(phi, vsym)
                    v = spy.sympify(cur["value"])
                    if (
                        cur["method"] == "add"
                        and spy.diff(d1, vsym) == 0
                        and not ((d1.free_symbols | v.free_symbols) & Sset)
                    ):
                        new = {"var": str(a["X"]), "method": "multiply", "value": rpow(a["r"], v * d1)}
                    else:
                        # the exponent at the state after the event; values read the states before it
                        after = {"replace": v, "add": vsym + v, "multiply": vsym * v}[cur["method"]]
                        new = {
                            "var": str(a["X"]),
                            "method": "replace",
                            "value": rpow(a["r"], phi.xreplace({vsym: after})),
                        }
                    if cur.get("t0"):
                        new["t0"] = True
                    out.append(new)
                    queue.append(new)
        ev[c] = out
    ev = _series_events(S, ic, ev, chain_of, lambda r: ctx.numbers(spy.log(r)))
    if "why" in ev:
        return ev

    # ---- leaf level: generic exponential leaves W
    refs = (
        [("f", c, i) for c in range(K) for i in range(len(f[c]))]
        + [("g", c, i) for c in range(K) for i in range(len(g[c]))]
        + [("ic", c, k) for c in range(K) for k in ic[c]]
        + [("ev", c, i) for c in range(K) for i in range(len(ev[c]))]
        + [("tm", c, None) for c in range(K) if tm[c] is not None]
        +
        # a start at rest: the resting model in the same leaves
        ([("fss", c, i) for c in range(K) for i in range(len(fss[c]))] if at_rest else [])
    )
    store = {"f": f, "g": g, "ic": ic, "fss": fss}
    vals = []
    for kind, c, i in refs:
        vals.append(ev[c][i]["value"] if kind == "ev" else tm[c] if kind == "tm" else store[kind][c][i])
    # in event values the states at the event are pre_state() symbols; plain state names are initial values
    held = {pre_state(s) for s in S}
    lc = _exp_leaf_canon(vals, ctx, [held if kind == "ev" else set() for kind, _, _ in refs])
    if "why" in lc:
        return lc
    logleaves = lc["logs"]
    for (kind, c, i), v in zip(refs, lc["exprs"]):
        if kind == "ev":
            ev[c][i]["value"] = v
        elif kind == "tm":
            tm[c] = v
        else:
            store[kind][c][i] = v
    w_atoms = lc["atoms"]
    for w in w_atoms:
        ctx.ln_of(w["r"])
    const_syms = set(ctx.ln_sym.values())
    used = set()
    for v in lc["exprs"] + [w["tau"] for w in w_atoms]:
        used |= v.free_symbols
    if ctx.ec in used:
        const_syms.add(ctx.ec)
    rel = []
    for w in w_atoms:
        phi = w["tau"] / w["L"]
        for z in sorted(phi.free_symbols - const_syms, key=str):
            rel.append((str(w["W"]), str(z), spy.together(w["W"] * ctx.ln_of(w["r"]) * spy.diff(phi, z))))
    back = _exp_back(w_atoms, ctx, used)
    for lf in logleaves:
        for z in sorted(lf["p"].free_symbols - const_syms, key=str):
            rel.append((str(lf["V"]), str(z), spy.together(spy.diff(lf["p"], z) / lf["p"])))
        back[str(lf["V"])] = str(spy.log(lf["p"]))
    per_cond = [(f[c], g[c], ic[c], fss[c]) for c in range(K)]
    return {
        "S": S,
        "per_cond": per_cond,
        "ev_per": ev,
        "tm_per": tm,
        "rel": rel,
        "consts": sorted(str(s) for s in const_syms),
        "atoms": [str(w["W"]) for w in w_atoms] + [str(lf["V"]) for lf in logleaves],
        "back": back,
        "n_aux": len(aux),
        "codim": len(aux) + len(w_atoms) + len(logleaves),
    }


_TRIG = (spy.sin, spy.cos, spy.tan)


_TRIG_RECIPROCAL = {
    spy.cot: lambda a: spy.cos(a) / spy.sin(a),
    spy.sec: lambda a: 1 / spy.cos(a),
    spy.csc: lambda a: 1 / spy.sin(a),
}


def _has_trig(e):
    e = spy.sympify(e)
    return e.has(*_TRIG) or e.has(*_TRIG_RECIPROCAL)


def _trig_basic(e):
    """cot, sec and csc through sin and cos."""
    return spy.sympify(e).replace(lambda x: type(x) in _TRIG_RECIPROCAL, lambda x: _TRIG_RECIPROCAL[type(x)](x.args[0]))


def _trig_terms(fn, u):
    """(c0, cp, {t: q}) of u = c0 + cp*pi + sum q*t, rational, doubled for tan; None for another form."""
    if fn is spy.tan:
        u = 2 * u
    u = spy.expand(spy.nsimplify(u, rational=True))
    terms = dict(u.as_coefficients_dict())
    c0 = terms.pop(spy.Integer(1), spy.Integer(0))
    cp = terms.pop(spy.pi, spy.Integer(0))
    if not (c0.is_Rational and cp.is_Rational and (2 * cp).is_Integer and all(q.is_Rational for q in terms.values())):
        return None
    # an inner trig atom left in a term is one the later leaf pass resolves
    if any(
        _has_exp(t)
        or not _is_rational_expr(t.replace(lambda x: isinstance(x, _TRIG), lambda x: spy.Dummy()).xreplace({spy.pi: 1}))
        for t in terms
    ):
        return None
    return c0, cp, terms


def _trig_value(fn, factors, k, rest):
    """fn(u) for e^(i*v) = i^k e^(i*rest) prod ((1 + i*T)/(1 - i*T))^m, v = u, or 2u for tan."""
    I = spy.I
    reps, A, n = {}, spy.Integer(1), spy.Integer(1)
    for T, m in factors:
        d = spy.Dummy(real=True)
        reps[d] = T
        A *= (1 + I * d) ** m if m > 0 else (1 - I * d) ** (-m)
        n *= (1 + T**2) ** abs(m)
    Z = I ** (int(k) % 4) * spy.expand(A**2)
    if rest != 0:
        C, Sn = spy.Dummy(real=True), spy.Dummy(real=True)
        reps[C], reps[Sn] = spy.cos(rest), spy.sin(rest)
        Z = Z * (C + I * Sn)
    re, im = spy.expand(Z).as_real_imag()
    re, im = re.xreplace(reps), im.xreplace(reps)
    if fn is spy.tan:
        return spy.cancel(im / (n + re))
    return spy.cancel((im if fn is spy.sin else re) / n)


def _shared(fn):
    """`fn` memoized on the argument, so that equal expressions yield the same result object, which the
    subsequent scans visit once."""
    memo = {}

    def g(e):
        r = memo.get(e)
        if r is None:
            r = memo[e] = fn(e)
        return r

    return g


def _once(exprs):
    """The expressions without repeated objects, in the original order."""
    seen = set()
    for e in exprs:
        if id(e) not in seen:
            seen.add(id(e))
            yield e


def _trig_find(exprs, in_scope, why):
    """Innermost trig atoms accepted by `in_scope` with their decomposition, or {'why': ...}."""
    found = {}
    for e in _once(exprs):
        for at in e.atoms(*_TRIG):
            if at in found or not in_scope(at):
                continue
            if any(in_scope(a) for a in at.args[0].atoms(*_TRIG)):
                continue
            dec = _trig_terms(type(at), at.args[0])
            if dec is None:
                return {"why": why % at}
            found[at] = dec
    return found


def _trig_den(found, keep):
    """Per term t accepted by `keep` the least D with q*D integer over all atoms."""
    den = {}
    for _c0, _cp, terms in found.values():
        for t, q in terms.items():
            if keep(t):
                den[t] = spy.ilcm(den.get(t, 1), q.q)
    return den


def _apply_trig_recast(S, per_cond, ev_per, tm_per, taken, chain_of=None, at_rest=False):
    """The model with trigonometric functions as half-angle states and leaves, as _apply_exp_recast."""
    ctx = _ExpCtx(taken)
    pis = ctx.fresh("_pi_", positive=True)
    S = list(S)
    K = len(per_cond)
    basic = _shared(_trig_basic)
    basic_pi = _shared(lambda e: basic(e).xreplace({spy.pi: pis}))
    f = [[basic(e) for e in p[0]] for p in per_cond]
    g = [[basic(e) for e in p[1]] for p in per_cond]
    ic = [{k: basic(v) for k, v in p[2].items()} for p in per_cond]
    fss = [[basic_pi(e) for e in p[3]] for p in per_cond]
    ev = [[dict(e, value=basic(e["value"])) for e in evs] for evs in ev_per]
    tm = [None if t is None else basic(t) for t in tm_per]
    free = _shared(lambda e: e.free_symbols)
    unsupported = 'the argument of %s is not supported by engine="modular"; try engine="symbolic"'

    # ---- dynamics: auxiliary half-angle states, innermost first
    aux = []  # {'X', 'phi'}
    while True:
        states = set(S)

        def state_atom(a):
            return bool(a.args[0].free_symbols & states)

        found = _trig_find([e for c in range(K) for e in f[c] + g[c]], state_atom, unsupported)
        if "why" in found:
            return found
        if not found:
            break
        den = _trig_den(found, lambda t: bool(t.free_symbols & states))
        key_x = {}
        for t, D in sorted(den.items(), key=lambda kv: str(kv[0])):
            X = ctx.fresh("_tx%d_" % (len(aux) + 1))
            key_x[t] = X
            aux.append({"X": X, "phi": t / D})
        repl = {}
        for at, (c0, cp, terms) in found.items():
            factors = [(key_x[t], int(q * den[t])) for t, q in terms.items() if t in key_x]
            rest = c0 + sum((q * t for t, q in terms.items() if t not in key_x), spy.Integer(0))
            repl[at] = _trig_value(type(at), factors, 2 * cp, rest)
        xr = _shared(lambda e, repl=repl: e.xreplace(repl))
        f = [[xr(e) for e in fc] for fc in f]
        g = [[xr(e) for e in gc] for gc in g]
        new_aux = aux[len(aux) - len(key_x) :]
        dmemo = {}
        for c in range(K):
            rhs_of = dict(zip(S, f[c]))
            for a in new_aux:
                phi = a["phi"]
                inside = sorted(phi.free_symbols & states, key=str)
                key = (a["X"], tuple(rhs_of[s] for s in inside))
                if key not in dmemo:
                    dphi = sum(spy.diff(phi, s) * rhs_of[s] for s in inside)
                    dmemo[key] = expand_small((1 + a["X"] ** 2) * dphi / 2)
                f[c].append(dmemo[key])
                ic_sub = {s: ic[c][str(s)] for s in phi.free_symbols & states}
                ic[c][str(a["X"])] = spy.tan(phi.xreplace(ic_sub) / 2)
                fss[c].append(spy.Integer(0))
        S += [a["X"] for a in new_aux]

    # an auxiliary state no observable depends on stays at 0 in that condition
    n_real = len(S) - len(aux)
    idx = {X: i for i, X in enumerate(S)}
    for c in range(K):
        used, front = set(), set()
        for e in _once(f[c][:n_real] + g[c]):
            front |= free(e)
        while front:
            nxt = set()
            for a in aux:
                if a["X"] in front and a["X"] not in used:
                    used.add(a["X"])
                    nxt |= free(f[c][idx[a["X"]]])
            front = nxt - used
        for a in aux:
            if a["X"] not in used:
                f[c][idx[a["X"]]] = spy.Integer(0)
                ic[c][str(a["X"])] = spy.Integer(0)

    # a later event on a state inside an argument resets the auxiliary state
    for c in range(K):
        out = []
        for e in ev[c]:
            out.append(e)
            for a in aux:
                phi = a["phi"]
                vs = [s for s in phi.free_symbols if str(s) == str(e["var"])]
                if not vs or f[c][idx[a["X"]]] == 0:
                    continue
                # the half angle at the state after the event; values read the states before it
                v = spy.sympify(e["value"])
                after = {"replace": v, "add": vs[0] + v, "multiply": vs[0] * v}[e["method"]]
                new = {"var": str(a["X"]), "method": "replace", "value": spy.tan(phi.xreplace({vs[0]: after}) / 2)}
                if e.get("t0"):
                    new["t0"] = True
                out.append(new)
        ev[c] = out
    ev = _series_events(S, ic, ev, chain_of, spy.log)
    if "why" in ev:
        return ev
    hit = _state_events(ev, {pre_state(s) for s in S}, lambda e: e.atoms(*_TRIG))
    if hit is not None:
        return {
            "why": "the event value %s for %s reads the state through %s, which is not "
            "supported" % (hit[0]["value"], hit[0]["var"], hit[1])
        }

    # ---- leaf level: generic half-angle leaves V and the constant leaves
    refs = (
        [("f", c, i) for c in range(K) for i in range(len(f[c]))]
        + [("g", c, i) for c in range(K) for i in range(len(g[c]))]
        + [("ic", c, k) for c in range(K) for k in ic[c]]
        + [("ev", c, i) for c in range(K) for i in range(len(ev[c]))]
        + [("tm", c, None) for c in range(K) if tm[c] is not None]
        +
        # a start at rest: the resting model in the same leaves
        ([("fss", c, i) for c in range(K) for i in range(len(fss[c]))] if at_rest else [])
    )
    store = {"f": f, "g": g, "ic": ic, "fss": fss}
    vals = [ev[c][i]["value"] if kind == "ev" else tm[c] if kind == "tm" else store[kind][c][i] for kind, c, i in refs]
    # rational offsets c0 as powers of e^(i/M0), M0 over all arguments
    atoms, M0 = [], 1
    for e in _once(vals):
        for at in e.atoms(*_TRIG):
            dec = _trig_terms(type(at), at.args[0])
            if dec is not None:
                M0 = spy.ilcm(M0, dec[0].q)
    tc = ctx.fresh("_tc_", positive=True)
    while True:
        found = _trig_find(vals, lambda a: True, unsupported)
        if "why" in found:
            return found
        if not found:
            break
        den = _trig_den(found, lambda t: True)
        key_v = {}
        for t, D in sorted(den.items(), key=lambda kv: str(kv[0])):
            V = ctx.fresh("_tw%d_" % (len(atoms) + 1))
            key_v[t] = V
            atoms.append({"V": V, "phi": t / D})
        repl = {}
        for at, (c0, cp, terms) in found.items():
            factors = [(key_v[t], int(q * den[t])) for t, q in terms.items()]
            if c0 != 0:
                if not (c0 * M0).is_Integer:
                    return {"why": unsupported % at}
                factors.append((tc, int(c0 * M0)))
            repl[at] = _trig_value(type(at), factors, 2 * cp, spy.Integer(0))
        xr = _shared(lambda e, repl=repl: e.xreplace(repl))
        vals = [xr(e) for e in vals]
    if not _terms_independent([(spy.E, a["phi"].xreplace({spy.pi: spy.Symbol("_pi_")})) for a in atoms]):
        return {
            "why": "arguments of trigonometric functions that are linearly "
            "dependent over the rationals are not supported"
        }

    xr = _shared(lambda e: e.xreplace({spy.pi: pis}))
    vals = [xr(e) for e in vals]
    for a in atoms:
        a["phi"] = a["phi"].xreplace({spy.pi: pis})
    for (kind, c, i), v in zip(refs, vals):
        if kind == "ev":
            ev[c][i]["value"] = v
        elif kind == "tm":
            tm[c] = v
        else:
            store[kind][c][i] = v

    used = set()
    for v in _once(vals + [a["phi"] for a in atoms] + [e for fc in fss for e in fc]):
        used |= free(v)
    consts = {pis, tc} & used
    rel = []
    for a in atoms:
        for z in sorted(a["phi"].free_symbols - consts, key=str):
            rel.append((str(a["V"]), str(z), spy.together((1 + a["V"] ** 2) * spy.diff(a["phi"], z) / 2)))
    back = {str(a["V"]): str(spy.tan(a["phi"].xreplace({pis: spy.pi}) / 2)) for a in atoms}
    if pis in consts:
        back[str(pis)] = "pi"
    if tc in consts:
        back[str(tc)] = str(spy.tan(spy.Rational(1, 2 * M0)))
    per_cond = [(f[c], g[c], ic[c], fss[c]) for c in range(K)]
    return {
        "S": S,
        "per_cond": per_cond,
        "ev_per": ev,
        "tm_per": tm,
        "rel": rel,
        "consts": sorted(str(s) for s in consts),
        "atoms": [str(a["V"]) for a in atoms],
        "back": back,
        "n_aux": len(aux),
        "codim": len(aux) + len(atoms),
    }


def _apply_const_recast(S, per_cond, ev_per, tm_per, taken):
    """pi and Euler's number as fixed generic leaves; arguments and return as _apply_exp_recast."""
    ctx = _ExpCtx(taken)
    leaves = {spy.pi: ctx.fresh("_pi_", positive=True), spy.E: ctx.ec}

    def sub(e):
        return spy.sympify(e).xreplace(leaves)

    per_cond = [
        ([sub(e) for e in f], [sub(e) for e in g], {k: sub(v) for k, v in ic.items()}, [sub(e) for e in fss])
        for f, g, ic, fss in per_cond
    ]
    ev = [[dict(e, value=sub(e["value"])) for e in evs] for evs in ev_per]
    tm = [None if t is None else sub(t) for t in tm_per]
    exprs = [e for p in per_cond for e in list(p[0]) + list(p[1]) + list(p[2].values()) + list(p[3])]
    exprs += [e["value"] for evs in ev for e in evs] + [t for t in tm if t is not None]
    used = set().union(*[e.free_symbols for e in exprs]) & set(leaves.values())
    back = {str(v): "pi" if k == spy.pi else "exp(1)" for k, v in leaves.items() if v in used}
    return {
        "S": list(S),
        "per_cond": per_cond,
        "ev_per": ev,
        "tm_per": tm,
        "rel": [],
        "consts": sorted(back),
        "atoms": [],
        "back": back,
        "n_aux": 0,
        "codim": 0,
    }


def _merge_recast(a, b):
    """The composition of two recast results: b applied after a."""
    if a is None or b is None:
        return b if a is None else a
    back = dict(a["back"])
    back.update(b["back"])
    return dict(
        b,
        rel=a["rel"] + b["rel"],
        atoms=a["atoms"] + b["atoms"],
        back=back,
        consts=sorted(set(a["consts"]) | set(b["consts"])),
        n_aux=a["n_aux"] + b["n_aux"],
        codim=a["codim"] + b["codim"],
    )


def _tidy_logs(e):
    """`e` with common factors extracted and each numeric sum of logarithms combined into one logarithm."""
    e = spy.factor_terms(spy.cancel(e))
    return e.replace(lambda x: x.is_Add and x.is_number and x.has(spy.log), lambda x: spy.logcombine(x, force=True))


def drop_monomial_content(vector, skip=None):
    """The same direction with denominators and common monomials cleared, first component positive."""
    skip = set(_as_list(skip)) if skip is not None else set()
    items = [(str(k), str(v)) for k, v in dict(vector).items()]
    _, parse = _make_local_parse([v for _, v in items])
    es = [spy.cancel(parse(v)) for _, v in items]
    L = spy.Integer(1)
    for (k, _), e in zip(items, es):
        if k not in skip:
            L = spy.lcm(L, spy.fraction(e)[1])
    es = [spy.factor_terms(spy.cancel(e * L)) for e in es]
    first = [e for (k, _), e in sorted(zip(items, es)) if e != 0 and k not in skip]
    if first and first[0].could_extract_minus_sign():
        es = [-e for e in es]
    common = None
    for (k, _), e in zip(items, es):
        if k in skip:
            continue
        pw = {}
        num, den = spy.fraction(e)
        for sgn, part in ((1, num), (-1, den)):
            for f in spy.Mul.make_args(part):
                b, x = f.as_base_exp()
                if b.is_Symbol and x.is_Integer:
                    pw[b] = pw.get(b, 0) + sgn * int(x)
        common = (
            pw
            if common is None
            else {
                b: (min(x, common[b]) if x > 0 else max(x, common[b]))
                for b, x in pw.items()
                if b in common and (x > 0) == (common[b] > 0)
            }
        )
    m = spy.Integer(1)
    for b, x in (common or {}).items():
        m *= b**x
    return {k: str(spy.cancel(e / m)) for (k, _), e in zip(items, es)}


def exp_backsub_expr(expr, names, values):
    """A component in the exponential leaves, expressed in the model symbols."""

    def as_list(v):
        return list(v) if isinstance(v, (list, tuple)) else [v]

    names, values = as_list(names), as_list(values)
    _, parse = _make_local_parse([str(expr)] + [str(v) for v in values] + [str(n) for n in names])
    e = parse(str(expr))
    sub = {parse(str(n)): parse(str(v)) for n, v in zip(names, values)}
    for _ in range(len(sub) + 1):
        e2 = e.xreplace(sub)
        if e2 == e:
            break
        e = e2
    return str(_tidy_logs(spy.powsimp(spy.cancel(e))))


def trig_full_angle(vector, skip=None):
    """A direction over leaves V = tan(u/2) as the same direction polynomial in sin(u) and cos(u)."""
    skip = set(_as_list(skip)) if skip is not None else set()
    items = [(str(k), str(v)) for k, v in dict(vector).items()]
    _, parse = _make_local_parse([v for _, v in items])
    es = [spy.sympify(parse(v)) for _, v in items]
    halves = sorted(set().union(*[e.atoms(spy.tan) for e in es]), key=str)
    if not halves:
        return dict(items)
    Vs = [spy.Dummy("V") for _ in halves]
    es = [spy.cancel(e.xreplace(dict(zip(halves, Vs)))) for e in es]
    keep = [k not in skip for k, _ in items]
    L = spy.Integer(1)
    for e, kp in zip(es, keep):
        if kp:
            L = spy.lcm(L, spy.fraction(e)[1])
    es = [spy.cancel(e * L) for e in es]
    G = spy.Integer(0)
    for e, kp in zip(es, keep):
        if kp and e != 0:
            G = spy.gcd(G, e)
    if G != 0:
        es = [spy.cancel(e / G) for e in es]
    # sin(u) = 2V/(1 + V^2), cos(u) = (1 - V^2)/(1 + V^2), 1 + V^2 = 2/(1 + cos(u))
    rels, sub = [], {}
    for h, V in zip(halves, Vs):
        deg = max((spy.degree(e, V) for e, kp in zip(es, keep) if kp and e != 0), default=0)
        es = [e / (1 + V**2) ** ((deg + 1) // 2) for e in es]
        sn, cs = spy.sin(2 * h.args[0]), spy.cos(2 * h.args[0])
        sub[V] = sn / (1 + cs)
        rels.append((sn, cs))
    out = {}
    for (k, _), e in zip(items, es):
        v = spy.cancel(spy.together(e.xreplace(sub)))
        num, den = spy.fraction(v)
        for sn, cs in rels:
            num = spy.expand(num).subs(sn**2, 1 - cs**2)
            den = spy.expand(den).subs(sn**2, 1 - cs**2)
        v = factor(spy.cancel(num / den))
        if spy.count_ops(v) < 200:
            v = factor(spy.trigsimp(v))
        out[k] = str(v)
    return out


# ---- elementary functions of states ----
# log, inverse trigonometric and hyperbolic functions and non-integer powers of sums become
# auxiliary states with d phi(u)/dt = phi'(u)*du/dt; a transcendental function of leaves
# only becomes a generic leaf tied by relation rows, an algebraic one is left to log coordinates.
_FUNCS = (spy.log, spy.atan, spy.atanh, spy.asin, spy.acos, spy.asinh, spy.acosh)


def _func_pow(a):
    return a.is_Pow and not a.base.is_Symbol and not a.base.is_number and a.exp.is_Rational and not a.exp.is_Integer


def _func_atoms(e):
    e = spy.sympify(e)
    return [a for a in e.atoms(*_FUNCS) | e.atoms(spy.Pow) if not isinstance(a, spy.Pow) or _func_pow(a)]


def _has_func(e):
    return bool(_func_atoms(e))


def _func_derivative(a, u):
    """phi'(u) of the atom a = phi(u); None for a power, which has the right-hand side c*W*u'/u."""
    t = type(a)
    if t is spy.log:
        return 1 / u
    if t is spy.atan:
        return 1 / (1 + u**2)
    if t is spy.atanh:
        return 1 / (1 - u**2)
    if t is spy.asin:
        return 1 / spy.sqrt(1 - u**2)
    if t is spy.acos:
        return -1 / spy.sqrt(1 - u**2)
    if t is spy.asinh:
        return 1 / spy.sqrt(1 + u**2)
    if t is spy.acosh:
        return 1 / spy.sqrt(u**2 - 1)
    return None


def _engine_holds(constants=(), degrees=()):
    """True if the roots and denominators exist modulo every prime, else raises NeedPrimesError."""
    from ..gfp import NeedPrimesError, all_primes, holds_roots

    if not all(holds_roots(constants, q, degrees) for q in all_primes()):
        raise NeedPrimesError(constants, degrees)
    return True


def _is_sqrt_rational(e):
    """Whether e is rational in the symbols it contains and in roots that exist modulo the primes of the engine."""
    e = spy.sympify(e)
    roots = [a for a in e.atoms(spy.Pow) if a.exp.is_Rational and not a.exp.is_Integer]
    for a in roots:
        q, k = int(a.exp.q), 0
        while q % 2 == 0:
            q, k = q // 2, k + 1
        if a.base.is_Rational:
            if a.base <= 0:
                return False
            _engine_holds([(a.base, k)] if k else [], [q] if q > 1 else [])
        else:
            if not _is_sqrt_rational(a.base):
                return False
            if q > 1:
                _engine_holds([], [q])
    return _is_rational_expr(e.xreplace({a: spy.Dummy() for a in roots}))


def _func_arg(a):
    return a.base if isinstance(a, spy.Pow) else a.args[0]


def _apply_func_recast(S, per_cond, ev_per, tm_per, taken, chain_of=None, at_rest=False):
    """The model with elementary functions as auxiliary states and leaves, as _apply_exp_recast."""
    ctx = _ExpCtx(taken)
    S = list(S)
    K = len(per_cond)
    f = [[spy.sympify(e) for e in p[0]] for p in per_cond]
    g = [[spy.sympify(e) for e in p[1]] for p in per_cond]
    ic = [{k: spy.sympify(v) for k, v in p[2].items()} for p in per_cond]
    fss = [list(p[3]) for p in per_cond]
    ev = [[dict(e, value=spy.sympify(e["value"])) for e in evs] for evs in ev_per]
    tm = [None if t is None else spy.sympify(t) for t in tm_per]
    ev = _series_events(S, ic, ev, chain_of, spy.log)
    if "why" in ev:
        return ev

    # ---- dynamics: auxiliary states, innermost function first
    aux = []
    while True:
        states = set(S)
        found = []
        for c in range(K):
            for e in f[c] + g[c]:
                for a in _func_atoms(e):
                    u = _func_arg(a)
                    if a in found or not (u.free_symbols & states):
                        continue
                    if any(_func_atoms(x) and (_func_arg(x).free_symbols & states) for x in _func_atoms(u)):
                        continue
                    found.append(a)
        if not found:
            break
        found.sort(key=spy.default_sort_key)
        key = {a: ctx.fresh("_fx%d_" % (len(aux) + i + 1)) for i, a in enumerate(found)}
        f = [[e.xreplace(key) for e in fc] for fc in f]
        g = [[e.xreplace(key) for e in gc] for gc in g]
        for a in found:
            aux.append({"X": key[a], "atom": a})
        for c in range(K):
            rhs_of = dict(zip(S, f[c]))
            for a in found:
                u = _func_arg(a).xreplace(key)
                du = sum((spy.diff(u, s) * rhs_of[s] for s in u.free_symbols & states), spy.Integer(0))
                dphi = _func_derivative(a, u)
                W = key[a]
                f[c].append(a.exp * W * du / u if dphi is None else dphi * du)
                ic_sub = {s: ic[c][str(s)] for s in _func_arg(a).free_symbols & states}
                u0 = _func_arg(a).xreplace(ic_sub)
                if isinstance(a, (spy.Pow, spy.log)) and u0.is_number and u0.is_positive is not True:
                    # the auxiliary state of a power or logarithm divides by the argument, which must not
                    # start at zero or below
                    return {
                        "why": "the argument of %s starts at %s, but a logarithm, fractional power or "
                        "base of a free exponent must be positive; give that initial value as a positive "
                        "parameter" % (str(a).replace("**", "^"), u0)
                    }
                ic[c][str(W)] = a.xreplace(ic_sub)
                fss[c].append(spy.Integer(0))
        for c in range(K):
            for e in ev[c]:
                if any(str(e["var"]) in {str(s) for s in _func_arg(a).free_symbols} for a in found):
                    return {
                        "why": "an event on %s, which enters the argument of %s, is not "
                        "supported"
                        % (
                            e["var"],
                            next(a for a in found if str(e["var"]) in {str(s) for s in _func_arg(a).free_symbols}),
                        )
                    }
        S += [key[a] for a in found]
    hit = _state_events(ev, {pre_state(s) for s in S}, _func_atoms)
    if hit is not None:
        return {
            "why": "the event value %s for %s reads the state through %s, which is not "
            "supported" % (hit[0]["value"], hit[0]["var"], hit[1])
        }

    # ---- leaf level: transcendental functions of leaves as generic leaves
    refs = (
        [("f", c, i) for c in range(K) for i in range(len(f[c]))]
        + [("g", c, i) for c in range(K) for i in range(len(g[c]))]
        + [("ic", c, k) for c in range(K) for k in ic[c]]
        + [("ev", c, i) for c in range(K) for i in range(len(ev[c]))]
        + [("tm", c, None) for c in range(K) if tm[c] is not None]
        +
        # a start at rest: the resting model in the same leaves
        ([("fss", c, i) for c in range(K) for i in range(len(fss[c]))] if at_rest else [])
    )
    store = {"f": f, "g": g, "ic": ic, "fss": fss}
    vals = [ev[c][i]["value"] if kind == "ev" else tm[c] if kind == "tm" else store[kind][c][i] for kind, c, i in refs]
    atoms, consts, back = [], [], {}
    leaf_of = {}

    def log_leaf(p):
        # one generic leaf per irreducible factor: logs of distinct irreducibles are independent
        if p not in leaf_of:
            V = ctx.fresh("_fl%d_" % (len(atoms) + 1))
            leaf_of[p] = V
            atoms.append({"V": V, "phi": p, "kind": "log", "atom": spy.log(p), "dphi": 1 / p})
        return leaf_of[p]

    def const_leaf(a):
        if a not in leaf_of:
            C = ctx.fresh("_fc%d_" % (len(consts) + 1), positive=bool(a.is_positive))
            leaf_of[a] = C
            consts.append(C)
            back[str(C)] = str(a)
        return leaf_of[a]

    def as_logs(u):
        num, den = spy.fraction(spy.together(u))
        out = spy.Integer(0)
        for part, sgn in ((num, 1), (den, -1)):
            c, facs = factor_list(part)
            # a negative content is absorbed by negating a factor of odd multiplicity
            odd = next((i for i, (_, m) in enumerate(facs) if m % 2), None)
            if c < 0 and odd is not None:
                c, facs[odd] = -c, (-facs[odd][0], facs[odd][1])
            if c <= 0:
                return None
            if c != 1:
                out += sgn * const_leaf(spy.log(c))
            for p, m in facs:
                out += sgn * m * log_leaf(p)
        return out

    def leaf_value(a):
        u = _func_arg(a)
        if not u.free_symbols:
            v = spy.simplify(a)
            return v if v.is_Rational else const_leaf(a)
        t = type(a)
        if t is spy.log:
            return as_logs(u)
        if t is spy.atanh:
            lo, hi = as_logs(1 + u), as_logs(1 - u)
            return None if lo is None or hi is None else (lo - hi) / 2
        if t in (spy.atan, spy.asin, spy.acos, spy.asinh, spy.acosh):
            if a not in leaf_of:
                V = ctx.fresh("_fa%d_" % (len(atoms) + 1))
                leaf_of[a] = V
                atoms.append({"V": V, "phi": u, "kind": "inv", "atom": a, "dphi": _func_derivative(a, u)})
            return leaf_of[a]
        return None

    while True:
        found = {}
        for e in vals:
            for a in _func_atoms(e):
                if a in found or any(_func_atoms(x) for x in _func_atoms(_func_arg(a))):
                    continue
                v = leaf_value(a)
                if v is not None:
                    found[a] = v
        if not found:
            break
        vals = [e.xreplace(found) for e in vals]
    # a leaf that cancels from every value is no coordinate
    used = set().union(*(spy.sympify(e).free_symbols for e in vals))
    atoms = [a for a in atoms if a["V"] in used]
    # pi and e left by an evaluated function value are transcendental constants
    vals = [e.xreplace({c: const_leaf(c) for c in e.atoms(spy.NumberSymbol) if c in (spy.pi, spy.E)}) for e in vals]
    for a in aux:
        for (kind, _c, k), v in zip(refs, vals):
            if kind == "ic" and k == str(a["X"]) and not _is_sqrt_rational(v):
                return {
                    "why": "the term %s starts at %s, which the finite-field engine "
                    'cannot evaluate exactly; use engine="symbolic"'
                    % (str(a["atom"]).replace("**", "^"), str(v).replace("**", "^"))
                }
    inv_args = [a["phi"] for a in atoms if a["kind"] == "inv"]
    for i, u in enumerate(inv_args):
        if any(u.free_symbols & v.free_symbols for v in inv_args[i + 1 :]):
            return {
                "why": "inverse trigonometric or hyperbolic functions of leaves that share "
                "a coordinate (%s) are not supported" % u
            }
    for (kind, c, i), v in zip(refs, vals):
        if kind == "ev":
            ev[c][i]["value"] = v
        elif kind == "tm":
            tm[c] = v
        else:
            store[kind][c][i] = v

    cset = set(consts)
    rel = []
    for a in atoms:
        u = a["phi"]
        for z in sorted(u.free_symbols - cset, key=str):
            rel.append((str(a["V"]), str(z), spy.together(a["dphi"] * spy.diff(u, z))))
        back[str(a["V"])] = str(a["atom"])
    per_cond = [(f[c], g[c], ic[c], fss[c]) for c in range(K)]
    return {
        "S": S,
        "per_cond": per_cond,
        "ev_per": ev,
        "tm_per": tm,
        "rel": rel,
        "consts": sorted(str(s) for s in consts),
        "atoms": [str(a["V"]) for a in atoms],
        "back": back,
        "n_aux": len(aux),
        "codim": len(aux) + len(atoms),
    }
