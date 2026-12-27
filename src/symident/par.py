"""Parallel maps: threads for kernel calls, which release the GIL, forked processes for Python-heavy tasks."""

import itertools
import multiprocessing as mp
import sys
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from concurrent.futures.process import BrokenProcessPool

from . import session, state
from .errors import ROUTE_FAILS, swallow


def thread_map(fn, xs, n):
    """`fn` mapped over `xs` on up to `n` threads, in order."""
    xs = list(xs)
    n = max(1, min(int(n), len(xs)))
    if n == 1:
        return [fn(x) for x in xs]
    with ThreadPoolExecutor(max_workers=n) as ex:
        return list(ex.map(fn, xs))


_JOBS: dict = {}
_TOKENS = itertools.count()
# the workers a forked worker may start in turn: a share of the cores of the map that forked the worker
_CAP: list = [None]


def _call(token, i):
    fn, xs, cap = _JOBS[token]
    old, _CAP[0] = _CAP[0], cap
    m, c = session.marks(), session.cache_marks()
    try:
        return ("ok", fn(xs[i]), session.notes_since(m), session.caches_since(c))
    except ROUTE_FAILS as e:
        return ("err", repr(e), session.notes_since(m), session.caches_since(c))
    finally:
        _CAP[0] = old


def process_map(fn, xs, n, on_error=None):
    """The values of fn over xs in forked workers, serial with n = 1 or on Windows; errors as on the serial path."""
    # a map inside a worker shares the cores of the map that forked it
    xs = list(xs)
    want = max(1, int(n) if _CAP[0] is None else min(int(n), _CAP[0]))
    n = min(want, len(xs))
    if n <= 1 or sys.platform == "win32":
        return [_serial(fn, x, on_error) for x in xs]
    token = next(_TOKENS)
    _JOBS[token] = (fn, xs, max(1, want // n))
    try:
        with ProcessPoolExecutor(max_workers=n, mp_context=mp.get_context("fork")) as ex:
            res = list(ex.map(_call, [token] * len(xs), range(len(xs))))
    except BrokenProcessPool as e:
        raise RuntimeError("a worker process died, possibly out of memory") from e
    finally:
        _JOBS.pop(token, None)
    out = []
    for x, (st, v, notes, added) in zip(xs, res):
        session.merge_notes(notes)
        session.merge_caches(added)
        if st == "ok":
            out.append(v)
        elif on_error is None or state.env("DEBUG"):
            out.append(fn(x))
        else:
            session.note("errors", f"worker: {v[:200]}")
            out.append(on_error(x))
    return out


def _serial(fn, x, on_error):
    if on_error is None:
        return fn(x)
    try:
        return fn(x)
    except ROUTE_FAILS as exc:
        swallow(exc, "worker")
        return on_error(x)
