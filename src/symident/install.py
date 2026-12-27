"""External programs: msolve built from source into a per-user cache, and the lookup of msolve."""

import functools
import glob
import os
import shutil
import subprocess
import sys
import tempfile
from importlib import resources

from . import state

MSOLVE_VERSION = "0.11.0"
_TESTED = "0.11."
_EXE = "msolve.exe" if sys.platform == "win32" else "msolve"


def cache_dir():
    """Return the per-user cache directory of symident.

    Returns
    -------
    str
        ``SYMIDENT_CACHE`` if set, else the platform's cache directory.
    """
    if state.env_value("CACHE"):
        return state.env_value("CACHE")
    if sys.platform == "darwin":
        return os.path.join(os.path.expanduser("~"), "Library", "Caches", "symident")
    if sys.platform == "win32":
        return os.path.join(os.environ.get("LOCALAPPDATA", os.path.expanduser("~")), "symident", "cache")
    return os.path.join(os.environ.get("XDG_CACHE_HOME", os.path.expanduser("~/.cache")), "symident")


@functools.cache
def msolve_check(path):
    """The version of the msolve at `path` if it solves a test system correctly, else None."""
    if not path or not os.path.isfile(path):
        return None
    with tempfile.TemporaryDirectory() as td:
        fi, fo = os.path.join(td, "in.ms"), os.path.join(td, "out.ms")
        with open(fi, "w") as fh:
            fh.write("x, y\n65521\nx^2+y-7,\nx*y-6\n")
        try:
            r = subprocess.run([path, "-f", fi, "-o", fo, "-P", "1", "-t", "1"], capture_output=True)
        except (OSError, subprocess.SubprocessError):
            return None
        if r.returncode != 0 or not os.path.exists(fo):
            return None
        with open(fo) as fh:
            out = fh.read().replace(" ", "").replace("\n", "")
    if not out.startswith("[0,[65521,2,3,") or "[36,0,65514,1]" not in out:
        return None
    try:
        v = subprocess.run([path, "-V"], capture_output=True, text=True).stdout.strip()
    except (OSError, subprocess.SubprocessError):
        v = ""
    return v or "unknown"


def _cache_bins():
    dirs = [
        d
        for d in glob.glob(os.path.join(cache_dir(), "deps-msolve-*"))
        if os.path.exists(os.path.join(d, ".msolve-complete"))
    ]

    def key(d):
        return tuple(int(x) if x.isdigit() else 0 for x in os.path.basename(d)[12:].split("."))

    return [os.path.join(d, "bin", _EXE) for d in sorted(dirs, key=key, reverse=True)]


def find_msolve():
    """Locate the msolve executable and return (path, source), or (None, None).

    The search order is `SYMIDENT_MSOLVE`, the builds in the cache, each
    ``deps-msolve-<version>/bin/msolve`` (``msolve.exe`` on Windows) with an empty file
    ``deps-msolve-<version>/.msolve-complete``, then `msolve` on the `PATH` if it is a tested
    version. Each candidate must solve a test system correctly.

    Returns
    -------
    tuple
        ``(path, source)`` with source ``"SYMIDENT_MSOLVE"``, ``"cache"`` or ``"PATH"``, or
        ``(None, None)``.
    """
    p = state.env_value("MSOLVE", "")
    if p and msolve_check(p):
        return p, "SYMIDENT_MSOLVE"
    for p in _cache_bins():
        if msolve_check(p):
            return p, "cache"
    p = shutil.which("msolve")
    if p:
        v = msolve_check(p)
        if v and v.startswith(_TESTED):
            return p, "PATH"
    return None, None


def install_msolve(dir=None, version=None, jobs=None, quiet=False, ask=None):
    """Build msolve from source into a per-user cache.

    msolve is used to solve the coupled resting-state systems of ``detect(..., equilibrate=True)``
    and the systems of the global analysis (``mode="global"``,
    :meth:`~symident.Symmetries.discrete`, :meth:`~symident.Symmetries.solution_count`). It is built with static GMP,
    MPFR and FLINT; the build requires a C compiler, ``make``, ``m4`` and ``curl`` or ``wget``,
    network access and a few minutes. The function is not available on Windows. A build in the
    default ``dir`` is found without further settings; for another ``dir``, ``SYMIDENT_CACHE`` must
    be set to that directory.

    Parameters
    ----------
    dir : str, optional
        Cache directory; defaults to :func:`~symident.install.cache_dir`.
    version : str, optional
        msolve release; defaults to ``SYMIDENT_MSOLVE_VERSION``, else the tested release.
    jobs : int, optional
        Parallel ``make`` jobs; defaults to ``SYMIDENT_JOBS``, else the available cores, at
        most 8.
    quiet : bool
        Suppress the build output.
    ask : bool, optional
        Request confirmation before the download; defaults to whether the session is interactive.

    Returns
    -------
    str or None
        Path of the msolve executable, None if the user declined.

    Raises
    ------
    RuntimeError
        On Windows, without ``curl``/``wget``, ``make`` or ``m4``, or when the build fails.
    """
    version = version or state.env_value("MSOLVE_VERSION") or MSOLVE_VERSION
    jobs = jobs or state.env_value("JOBS")
    if jobs is None:
        jobs = max(
            1, min(8, len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else (os.cpu_count() or 2))
        )
    if sys.platform == "win32":
        raise RuntimeError(
            "install_msolve() does not build on Windows; set SYMIDENT_MSOLVE to "
            "an msolve.exe, or place one in the cache, see find_msolve()."
        )
    if not (shutil.which("curl") or shutil.which("wget")):
        raise RuntimeError("install_msolve() needs curl or wget to download the sources.")
    missing = [t for t in ("make", "m4") if not shutil.which(t)]
    if missing:
        raise RuntimeError(f"install_msolve() needs {' and '.join(missing)} for the build.")
    dir = os.path.abspath(dir or cache_dir())
    if ask is None:
        ask = sys.stdin is not None and sys.stdin.isatty()
    if ask:
        reply = (
            input(
                f"This downloads and builds msolve {version} with GMP, MPFR and FLINT\n"
                f"into: {dir}\nIt requires network access and takes a few minutes. "
                "Proceed? [Y/n] "
            )
            .strip()
            .lower()
        )
        if reply not in ("", "y", "yes"):
            print("Aborted; nothing was downloaded or written.")
            return None
    os.makedirs(dir, exist_ok=True)
    script = resources.files("symident").joinpath("tools", "build-msolve.sh")
    with resources.as_file(script) as sp:
        env = dict(
            os.environ,
            **{
                "SYMIDENT_" + k: state.env_value(k)
                for k in ("GMP_VERSION", "MPFR_VERSION", "FLINT_VERSION")
                if state.env_value(k)
            },
            SYMIDENT_LIBS_CACHE=dir,
            SYMIDENT_MSOLVE_VERSION=str(version),
            SYMIDENT_JOBS=str(int(jobs)),
            CC=os.environ.get("CC", "cc"),
        )
        r = subprocess.run(
            ["sh", str(sp)], env=env, stdout=subprocess.PIPE, text=True, stderr=subprocess.DEVNULL if quiet else None
        )
    if r.returncode != 0:
        raise RuntimeError("the msolve build failed; see the messages above.")
    lines = [line for line in r.stdout.splitlines() if line.strip()]
    path = os.path.join(lines[-1], "bin", "msolve") if lines else ""
    msolve_check.cache_clear()
    if not msolve_check(path):
        raise RuntimeError("the build reported success but produced no working msolve.")
    if not quiet:
        print(f"msolve installed in {path}")
    return path
