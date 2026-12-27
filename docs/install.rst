Installation
============

.. code-block:: sh

   pip install symident

pip installs a prebuilt wheel together with NumPy, SciPy, SymPy and python-flint. Wheels are
available for Python 3.10 to 3.15 on

- Linux (x86_64, aarch64) with glibc 2.28 or newer, tested on Debian and Fedora,
- macOS (arm64),
- Windows (x86_64).

On other systems, such as Intel Macs, pip builds symident from source, which requires a C++17
compiler and CMake. The kernel is multithreaded if the compiler supports OpenMP.

The development version is installed with
``pip install git+https://github.com/dModverse/symident``.

PEtab support
-------------

:func:`symident.read_petab` requires python-libsbml and PyYAML:

.. code-block:: sh

   pip install "symident[petab]"

The msolve solver
-----------------

`msolve <https://msolve.lip6.fr>`_ solves systems of polynomial equations. It is required for

- the global analysis (``detect(mode="global")``, :meth:`~symident.Symmetries.discrete`),
- :meth:`~symident.Symmetries.solution_count`,
- analyses that start at a steady state (``equilibrate=True``), if the steady state is the solution
  of coupled nonlinear polynomial equations.

Without msolve these analyses raise :class:`~symident.sym.msolve.MsolveMissingError`. All other
analyses are available without it.

On Linux and macOS, the following call downloads and builds msolve with GMP, MPFR and FLINT within a
few minutes:

.. code-block:: python

   import symident
   symident.install_msolve()

The build requires a C compiler, ``make``, ``m4``, ``curl`` or ``wget`` and network access. The
result is stored in the cache directory of the user:

- Linux: ``~/.cache/symident``, or ``$XDG_CACHE_HOME/symident``,
- macOS: ``~/Library/Caches/symident``,
- Windows: ``%LOCALAPPDATA%\symident\cache``.

A different directory can be specified by the environment variable ``SYMIDENT_CACHE``.

On Windows, :func:`symident.install_msolve` does not build msolve. Either set ``SYMIDENT_MSOLVE`` to
an ``msolve.exe``, or place the file in the cache as ``deps-msolve-<version>\bin\msolve.exe`` and
create an empty file ``deps-msolve-<version>\.msolve-complete``.

The msolve executable is searched for in ``SYMIDENT_MSOLVE``, then among the builds in the cache,
and then for msolve 0.11 on the ``PATH``. The first executable that solves a test system is used.

Use from R
----------

`dMod2 <https://dmodverse.github.io/dMod2/>`_ provides symident through the functions
`symmetryDetection() <https://dmodverse.github.io/dMod2/reference/symmetryDetection.html>`_ and
`symmetryReduction() <https://dmodverse.github.io/dMod2/reference/symmetryReduction.html>`_. The
analysis from R is described in the
`guide chapter on symmetries <https://dmodverse.github.io/dMod2/articles/guide-symmetries.html>`_
of dMod2.

The calls are made through ``reticulate`` and the JSON functions of ``symident.rjson``. On first
use, reticulate installs symident from PyPI into the Python environment of the R session. If an
analysis requires msolve, dMod2 offers to build it into the cache, on Windows with Rtools.

Switches (:doc:`guide/settings`) are set as environment variables ``SYMIDENT_<NAME>`` of the R
session. Variables set with ``Sys.setenv()`` during the session also take effect.
