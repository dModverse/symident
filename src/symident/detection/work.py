"""Work limits: every search and count ends at a cap on a number of steps, points, terms or unknowns, so that a result
is the same on every machine. No computation of the package is limited by a clock."""

import contextlib
import copy
import hashlib
import math
import os
import re
import signal
import subprocess
import sys
import threading

from ..errors import LimitError


def _prctl():
    """prctl() of the C library, loaded before a fork; None where there is none."""
    if not sys.platform.startswith("linux"):
        return None
    try:
        import ctypes

        return ctypes.CDLL(None).prctl
    except (ImportError, OSError, AttributeError):
        return None


_PRCTL = _prctl()

# the address space of one call of msolve: past it the call fails instead of the process that waits for it
MSOLVE_MEMORY = 8 << 30


# the reasons of the caps reached since the last call of clear_reached(), in the order of the first time
_REACHED: dict = {}


def reached(why):
    """Record that a cap ended a step, `why` the reason that names the cap."""
    _REACHED.setdefault(str(why))


def clear_reached():
    """Forget the caps recorded by reached()."""
    _REACHED.clear()


def reached_caps():
    """The reasons recorded by reached()."""
    return list(_REACHED)


class Meter:
    """Units of work spent against a cap; `what` names the stage, `unit` the units. A meter created by share() also
    charges the parent and is over if either of them is."""

    def __init__(self, what, cap, unit, parent=None):
        self.what, self.cap, self.unit, self.parent = what, cap, unit, parent
        self.spent = 0

    def spend(self, n=1):
        """Add n units and return whether the meter is over the cap afterwards."""
        below = self.spent <= self.cap
        self.spent += n
        # the meters of shared_work() and budget() are reported where a call or a step ends at them
        if below and self.spent > self.cap and self.unit != "units of work":
            reached(f"{self.what} reached the cap of {_num(self.cap)} {self.unit}")
        if self.parent is not None:
            self.parent.spend(n)
        return self.over

    @property
    def over(self):
        return self.spent > self.cap or (self.parent is not None and self.parent.over)

    def share(self, what, cap, unit=None):
        """A meter of at most `cap` units of this one."""
        return Meter(what, cap, unit or self.unit, self)

    def reason(self):
        """The cap that ended the stage, as text."""
        m = self
        while m.parent is not None and not m.spent > m.cap:
            m = m.parent
        return f"{m.what} reached the cap of {_num(m.cap)} {m.unit}"


def unlimited(what="", unit="units"):
    return Meter(what, math.inf, unit)


def _num(x):
    return "infinitely many" if x == math.inf else f"{int(x):,}" if float(x).is_integer() else f"{x:g}"


@contextlib.contextmanager
def msolve_memory(gib):
    """The address space of one call of msolve within the block, in GiB; None selects the switch MSOLVE_GB, or the
    current value without this switch."""
    global MSOLVE_MEMORY
    old = MSOLVE_MEMORY
    if gib is None:
        from .. import state

        gib = state.env_value("MSOLVE_GB") or None
    if gib is not None:
        MSOLVE_MEMORY = int(float(gib) * (1 << 30))
    try:
        yield
    finally:
        MSOLVE_MEMORY = old


def address_space_low(share=0.9):
    """Whether this process uses more than `share` of the address space limit; False without a limit. FLINT aborts the
    process on a failed allocation, so a stage that would exceed the limit is ended by this test instead."""
    try:
        import resource

        limit = resource.getrlimit(resource.RLIMIT_AS)[0]
        if limit == resource.RLIM_INFINITY:
            return False
        with open("/proc/self/statm") as fh:
            used = int(fh.read().split()[0]) * os.sysconf("SC_PAGE_SIZE")
    except (ImportError, OSError, ValueError):
        return False
    return used > share * limit


def _limiter(memory):
    """A function that sets the address space `memory` in a child process before the command is executed, at most the
    hard limit of this process, and ties the process to this one (die_with_parent()); None without `memory` or if the
    platform has no such limit."""
    try:
        import resource
    except ImportError:
        return None
    if not memory or not hasattr(resource, "RLIMIT_AS"):
        return None

    def apply():
        die_with_parent()
        try:
            top = resource.getrlimit(resource.RLIMIT_AS)[1]
            lim = int(memory) if top == resource.RLIM_INFINITY else min(int(memory), top)
            resource.setrlimit(resource.RLIMIT_AS, (lim, lim))
        except (OSError, ValueError):
            pass

    return apply


def run(cmd, input=None, text=False, memory=None):
    """subprocess.run(cmd, capture_output=True), with at most `memory` bytes of address space for the process."""
    return subprocess.run(cmd, input=input, capture_output=True, text=text, preexec_fn=_limiter(memory))


# ---- the caps ---------------------------------------------------------------------------------

# the work caps of the global analysis; discrete() sets the public ones for one call (caps())
CAPS = {
    # the work of the F4 rounds of one call of msolve (f4_work()), and the unknowns and terms of the input
    "msolve_work": 10**10,
    # the primes used in one call of msolve over Q (lift_primes()), which grow with the digits of the result; the call
    # ends at the first step of the lift past the cap, each step doubling the primes
    "msolve_primes": 10**4,
    # the critical pairs of one call of msolve, whose update takes the time where the matrices are small
    "msolve_pairs": 2 * 10**7,
    # the work of F4 of all calls of msolve of one global analysis, without those of the exact search
    "global_work": 10**11,
    "msolve_unknowns": 400,
    "msolve_terms": 100000,
    # the same for the short counts: the first count of discrete(), the size of a square subsystem, the check of a
    # resting state
    "quick_work": 15 * 10**8,
    "quick_unknowns": 400,
    "quick_terms": 100000,
    # entries of the matrices over GF(p) that the exact search reduces, and the verified functions past it
    "search_entries": 2 * 10**9,
    "verified_entries": 2 * 10**8,
    # the other work of the exact search: the products modulo p of the Lie derivatives at points, and the work of
    # F4 of all calls of msolve of the search together
    "search_work": 2 * 10**11,
    "search_msolve_work": 2 * 10**10,
    # the standard monomials of the leading ideal of a count of the exact search, checked before the parametrization
    "search_quotient": 20000,
    # terms of a polynomial of the elimination of the states, and the term products of all products of one elimination
    "elimination_terms": 3 * 10**6,
    "elimination_products": 2 * 10**9,
    # products of terms that the Taylor series of the outputs may take, (k + 1)^2 per order k and term
    "series_products": 10**10,
    # permutations of coordinates tested as candidates
    "candidates": 20000,
    # entries of the arrays of one pass of the output coefficients over a batch of points, and of the arrays of
    # the series kept between the orders of output_orders() to be extended
    "batch_entries": 2**25,
    "series_keep": 2**28,
    # points of the fiber that the reconstruction of the maps solves
    "map_points": 200,
    # stages of the stage tower, one unit at one order each, and the work of F4 of all calls of msolve of the tower,
    # each at most a quarter of msolve_work
    "tower_stages": 2000,
    "tower_work": 10**10,
    # the products and terms formed by the stage tower: the equations of the units, their elimination and the kernels
    "tower_products": 10**9,
    # the terms of the polynomials of an observer form, and the work of F4 of all calls of msolve of the form together
    "observer_terms": 2 * 10**6,
    "observer_work": 15 * 10**10,
    # the products of terms in the forms of all cascades of one count, substitutions included
    "observer_products": 10**7,
    # the states of a unit that an observer form takes, the states known as data not counted
    "observer_states": 30,
    # the terms bounded before one substitution of an auxiliary constant of an observer form
    "observer_step": 2 * 10**5,
    # the bits of the integer point of the count of a cascade over Q, and the bits of the numbers of the runs over Q
    # estimated before them (the terms of the runs modulo p times the bits of a constant of the largest weight)
    "observer_q_bits": 4096,
    "observer_q_size": 2 * 10**10,
    # products of terms in the Taylor series that the steps of the paths of the monodromy evaluate
    "monodromy_products": 10**9,
    # products of terms in the product of the factors that must not vanish on the fiber, one block of a count
    "saturation_products": 5 * 10**5,
    # the terms of the expansion of the equations of a map of the states solved from the Lie derivatives of the outputs
    "state_map_terms": 10**5,
    # the Bezout number of the resting balances that SymPy is given, and the states of their largest coupled block
    "rest_bezout": 4,
    "rest_block": 8,
    # the terms of a balance at rest or of a value solved from it, and the bound on the terms of an entry before a
    # step of the elimination
    "rest_terms": 10**4,
    # products of terms in all eliminations of the balances at rest
    "rest_products": 10**8,
}


@contextlib.contextmanager
def caps(**kw):
    """The caps `kw` (keys of CAPS) within the block; None leaves a cap unchanged."""
    bad = sorted(set(kw) - set(CAPS))
    if bad:
        raise KeyError(bad[0])
    old = dict(CAPS)
    CAPS.update({k: v for k, v in kw.items() if v is not None})
    try:
        yield
    finally:
        CAPS.clear()
        CAPS.update(old)


_LOCAL = threading.local()


def cap(name):
    """The cap `name` in force in this thread: an override of local_caps(), else CAPS."""
    return getattr(_LOCAL, "caps", {}).get(name, CAPS[name])


@contextlib.contextmanager
def local_caps(**kw):
    """The caps `kw` within the block in this thread only, since threads of one count share CAPS."""
    old = dict(getattr(_LOCAL, "caps", {}))
    _LOCAL.caps = {**old, **kw}
    try:
        yield
    finally:
        _LOCAL.caps = old


@contextlib.contextmanager
def quick_msolve():
    """The short caps of msolve (quick_work, quick_unknowns, quick_terms) within the block, at most those in
    force."""
    with local_caps(
        **{k: min(cap(k), cap("quick" + k[6:])) for k in ("msolve_work", "msolve_unknowns", "msolve_terms")}
    ):
        yield


def msolve_size(names, eqs):
    """(unknowns, terms) of the msolve input `eqs` (texts) in `names`."""
    terms = 0
    for e in eqs:
        s = str(e).replace(" ", "")
        terms += 1 + sum(1 for i, ch in enumerate(s) if ch in "+-" and i and s[i - 1] not in "^*eE")
    return len(names), terms


def msolve_too_large(names, eqs):
    """The reason why the system `eqs` in `names` exceeds the caps of msolve on the size of the input, None if it does
    not exceed them."""
    n, t = msolve_size(names, eqs)
    nu, nt = cap("msolve_unknowns"), cap("msolve_terms")
    why = None
    if n > nu:
        why = f"a system of {n} unknowns, past the cap msolve_unknowns of {nu}"
    elif t > nt:
        why = f"a system of {t:,} terms, past the cap msolve_terms of {nt:,}"
    if why is not None:
        reached(why)
    return why


@contextlib.contextmanager
def shared_work(factor=2, most=None, what=None):
    """The calls of msolve within the block in this thread are also charged to one meter of `factor` times the cap
    msolve_work, or of `most` units. Each call is limited to the remainder of this meter and of every meter of an
    enclosing block, so that the calls of one count share one limit."""
    old = getattr(_LOCAL, "shared", None)
    most = factor * cap("msolve_work") if most is None else most
    what = what or f"of {_num(most)} units of work of F4 together"
    _LOCAL.shared = Meter(what, most, "units of work", old)
    try:
        yield _LOCAL.shared
    finally:
        _LOCAL.shared = old


# the pieces of a round of F4 in the output of msolve -v 2, printed as they are reached: the header "degree, pairs
# selected, pairs" before the symbolic preprocessing, the matrix "rows x columns density%" before the linear algebra,
# then the new elements; a matrix without header is one of the normal forms
_F4 = re.compile(
    rb"(?m)^[ \t]*(\d+)[ \t]+(\d+)[ \t]+(\d+)(?:[ \t]+(\d+) x (\d+)[ \t]+[\d.]+%(?:[ \t]+(\d+) new)?)?"
    rb"|^[ \t]+(\d+) x (\d+)[ \t]+[\d.]+%"
)


def f4_work(text):
    """The peak of the work of the F4 rounds in the output `text` of msolve -v 2, in the order of the output: a round
    with s pairs selected, B elements of the basis before it and c columns costs c (s + B) for the preprocessing and the
    linear algebra, charged at the header with the widest matrix so far and at the matrix with the columns of that
    matrix, and the update of the pairs after the round the new elements times the pairs of the next header. The peak
    depends on the output alone, not on when it is read."""
    work = peak = 0
    basis = widest = new = 0
    for m in _F4.finditer(text):
        if m.group(7):
            work += int(m.group(7)) * int(m.group(8))
            peak = max(peak, work)
            continue
        sel, pairs = int(m.group(2)), int(m.group(3))
        peak = max(peak, work + (sel + basis) * widest)
        if not m.group(5):
            break
        cols = int(m.group(5))
        work += new * pairs + cols * (sel + basis)
        widest = max(widest, cols)
        peak = max(peak, work)
        if not m.group(6):
            break
        new = int(m.group(6))
        basis += new
    return peak


def f4_pairs(text):
    """The critical pairs formed in the output `text` of msolve -v 2: each new element with every element of the basis
    before it, whatever the criteria discard."""
    pairs = basis = 0
    for m in _F4.finditer(text):
        if m.group(6):
            pairs += int(m.group(6)) * basis
            basis += int(m.group(6))
    return pairs


# the start of a lift and the primes used at a step of it in the output of msolve -v 2 over Q
_LIFT = re.compile(rb"(?m)^(multi-modular steps)|\{(\d+)\}")


def lift_primes(text):
    """The number of primes that the lifts from GF(p) to Q have used in the output `text` of msolve -v 2. Zero modulo a
    prime."""
    total = last = 0
    lifting = False
    for m in _LIFT.finditer(text):
        if m.group(1):
            total, last, lifting = total + last, 0, True
        elif lifting:
            last = int(m.group(2))
    return total + last


class ExhaustedError(LimitError):
    """Raised if the meter of budget() has too few units left for the next step."""


@contextlib.contextmanager
def budget(most, what):
    """A meter of `most` units in this thread charged by charge() within the block."""
    old = getattr(_LOCAL, "budget", None)
    _LOCAL.budget = Meter(what, most, "units of work", old)
    try:
        yield _LOCAL.budget
    finally:
        _LOCAL.budget = old


def budgeted():
    """Whether a meter of budget() is in force in this thread."""
    return getattr(_LOCAL, "budget", None) is not None


def charge(n=0):
    """Charge n units to the current meter of budget() before the corresponding work is done; raises an ExhaustedError
    if fewer than n units or none are left. Without budget() nothing is counted."""
    m = getattr(_LOCAL, "budget", None)
    if m is None:
        return
    left, n = remaining(), int(n)
    if left <= 0 or n > left:
        reached(f"the cap {m.what} was reached")
        raise ExhaustedError(f"the cap {m.what} was reached")
    m.spend(n)


def power_terms(n, e):
    """An upper bound on the terms of the e-th power of a polynomial of n terms: the monomials of degree e in them."""
    return math.comb(n + e - 1, e) if e else 1


def substitution_products(exponents, n):
    """An upper bound on the term products of replacing a variable by a polynomial of n terms, `exponents` those of the
    variable in the terms that have it, the powers of the polynomial included."""
    exponents = list(exponents)
    powers = sum(power_terms(n, e - 1) * n for e in range(2, max(exponents, default=0) + 1))
    return powers + sum(power_terms(n, e) for e in exponents)


def die_with_parent():
    """Let the kernel end this process when the process that started it ends; no effect outside of Linux."""
    if _PRCTL is not None:
        _PRCTL(1, signal.SIGKILL, 0, 0, 0)


def remaining():
    """The units left of the meter of budget() in force and of the parent meters; infinite without one."""
    left, m = math.inf, getattr(_LOCAL, "budget", None)
    while m is not None:
        left = min(left, m.cap - m.spent)
        m = m.parent
    return left


# the matrix of a round of F4 or of the normal forms, rows x columns and density
_MATRIX = re.compile(rb"(\d+) x (\d+)\s+([\d.]+)%")


def f4_entries(text):
    """The nonzero entries of the matrices in the output `text` of msolve -v 2, computed as rows times columns times
    density."""
    return sum(int(m.group(1)) * int(m.group(2)) * float(m.group(3)) / 100 for m in _MATRIX.finditer(text))


# the meter of the calls of msolve of the global analysis in progress, and the calls that ended at a cap or without
# memory in it: {signature: (units of work the call had, the result)}
_ANALYSIS: list = [None]
_ENDED: dict = {}


@contextlib.contextmanager
def analysis():
    """The calls of msolve within the block, in every thread, share the cap global_work; a block inside another one
    shares the meter of the outer one."""
    if _ANALYSIS[0] is not None:
        yield
        return
    _ENDED.clear()
    most = cap("global_work")
    _ANALYSIS[0] = Meter(f"global_work of {_num(most)} units of work of F4", most, "units of work")
    try:
        yield
    finally:
        _ANALYSIS[0] = None
        _ENDED.clear()


# a coefficient or the characteristic in the input of msolve, no exponent and no part of a name
_NUMBER = re.compile(rb"(?<![\w^])\d+(?:/\d+)?")


def _signature(cmd):
    """The options and the monomials of the input of an msolve command: calls that differ in the values of the
    coefficients only have the same rounds of F4 for generic values."""
    cmd = [str(c) for c in cmd]
    with open(cmd[cmd.index("-f") + 1], "rb") as fh:
        text = fh.read()
    over_q = text.split(b"\n", 2)[1].strip() == b"0"
    keep = [c for i, c in enumerate(cmd) if c not in ("-f", "-o") and cmd[i - 1] not in ("-f", "-o")]
    return tuple(keep), over_q, hashlib.blake2b(_NUMBER.sub(b"#", text), digest_size=16).digest()


def run_msolve(cmd, text=True):
    """_run_msolve_once(), where a call that ended at a cap or without memory in the global analysis in progress stands
    for the later calls of the same signature with at most the same work."""
    if _ANALYSIS[0] is None:
        return _run_msolve_once(cmd, text)
    key = (_signature(cmd), text)
    had = _allowed()[0]
    if key in _ENDED and had <= _ENDED[key][0]:
        r = copy.copy(_ENDED[key][1])
        r.work, r.entries = 0, 0
        return r
    r = _run_msolve_once(cmd, text)
    if r.capped or r.returncode < 0:
        _ENDED[key] = (math.inf if r.returncode < 0 else had, r)
    return r


def _allowed():
    """(units, meter): the units of work of the next call of msolve, and the meter that limits it below the cap
    msolve_work, else None."""
    most, end = cap("msolve_work"), None
    for m in (getattr(_LOCAL, "shared", None), _ANALYSIS[0]):
        while m is not None:
            if m.cap - m.spent < most:
                most, end = m.cap - m.spent, m
            m = m.parent
    return most, end


def _run_msolve_once(cmd, text=True):
    """work.run() of an msolve command, with the address space MSOLVE_MEMORY. The work of the F4 rounds (f4_work())
    counts against the cap msolve_work, and against what is left of the meters of shared_work() and analysis(): the
    process is terminated at the first piece of the output above it, and the result has returncode 1 and the reason in
    `capped`. Over Q the primes of the lift (lift_primes()) are limited by the cap msolve_primes in the same way, with
    `lifted` True, and the critical pairs (f4_pairs()) by the cap msolve_pairs. The whole output is decisive, so that
    the outcome does not depend on when the output is read. `work` is the work and `entries` the nonzero entries of the
    matrices (f4_entries()), counted by the searches over GF(p)."""
    shared = getattr(_LOCAL, "shared", None)
    most, shared_end = _allowed()
    if most <= 0:
        r = subprocess.CompletedProcess(cmd, 1, "" if text else b"", "" if text else b"")
        r.capped, r.work, r.entries, r.shared = f"the calls of msolve reached the cap {shared_end.what}", 0, 0, True
        r.lifted = False
        reached(r.capped)
        return r
    out = []
    total, buf = 0, b""
    lifted, lift_most = False, cap("msolve_primes")
    paired, pair_most = False, cap("msolve_pairs")
    # leaving the block closes both pipes and waits for the process
    with subprocess.Popen(
        list(cmd) + ["-v", "2"], stdout=subprocess.PIPE, stderr=subprocess.PIPE, preexec_fn=_limiter(MSOLVE_MEMORY)
    ) as proc:
        reader = threading.Thread(target=lambda: out.append(proc.stdout.read()))
        reader.start()
        try:
            fd = proc.stderr.fileno()
            while True:
                chunk = os.read(fd, 1 << 16)
                if not chunk:
                    break
                buf += chunk
                total = f4_work(buf)
                lifted = lift_primes(buf) > lift_most
                paired = f4_pairs(buf) > pair_most
                if total > most or lifted or paired:
                    proc.kill()
                    break
        except BaseException:
            proc.kill()
            raise
        finally:
            reader.join()
    stdout, stderr = out[0] if out else b"", buf
    if text:
        stdout, stderr = stdout.decode(errors="replace"), stderr.decode(errors="replace")
    if shared is not None:
        shared.spend(total)
    if _ANALYSIS[0] is not None:
        _ANALYSIS[0].spend(total)
    r = subprocess.CompletedProcess(cmd, 1 if total > most or lifted or paired else proc.returncode, stdout, stderr)
    r.capped, r.shared, r.lifted = None, False, lifted
    if lifted:
        r.capped = f"msolve reached the cap msolve_primes of {int(lift_most):,} primes of the lift to Q"
    if paired:
        r.capped = f"msolve reached the cap msolve_pairs of {int(pair_most):,} critical pairs"
    if total > most:
        # the shared meter ended the call where what was left of it was below the cap of one call
        r.shared = most < cap("msolve_work")
        r.capped = (
            f"the calls of msolve reached the cap {shared_end.what}"
            if r.shared
            else f"msolve reached the cap msolve_work of {int(most):,} units of work of F4"
        )
    if r.capped:
        reached(r.capped)
    r.work, r.entries = total, f4_entries(buf)
    return r


# ---- the work counter of the searches over GF(p) -----------------------------------------------

# entries of the matrices whose kernels or echelon forms the searches compute, since the start of the process
_TICKS = [0]


def ticks():
    """The entries of the matrices over GF(p) reduced so far in this process, the clock of the searches."""
    return _TICKS[0]


def tick(shape):
    """Count the entries of a matrix of the given shape, or a number of entries."""
    _TICKS[0] += int(shape[0]) * int(shape[1]) if isinstance(shape, tuple) else int(shape)
