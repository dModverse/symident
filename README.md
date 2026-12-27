# symident

[![CI](https://github.com/dModverse/symident/actions/workflows/ci.yml/badge.svg)](https://github.com/dModverse/symident/actions/workflows/ci.yml)
[![PyPI](https://img.shields.io/pypi/v/symident?cacheSeconds=3600)](https://pypi.org/project/symident/)
[![docs](https://github.com/dModverse/symident/actions/workflows/docs.yml/badge.svg)](https://dmodverse.github.io/symident/)
[![License: MIT](https://img.shields.io/badge/license-MIT-green)](LICENSE)

<!-- description-start -->

symident analyzes the structural identifiability of ODE models by Lie symmetries, in exact
arithmetic.

- **Local:** the locally identifiable parameters and initial values, the non-identifiable directions
  in closed form, and a reparametrization in locally identifiable parameters.
- **Global:** how many values of these parameters give the same output, and the maps between them
  where these are rational, such as an exchange of two rates.

Every result is reported with a level of certainty: proven over ℚ, verified with an error bound,
checked at random points, or open. Models may have several conditions, events, switches, known and
unknown inputs and steady-state constraints, and PEtab problems are read directly. From R, use
`symmetryDetection()` and `symmetryReduction()` in [dMod2](https://dmodverse.github.io/dMod2/).

<!-- description-end -->

The [documentation](https://dmodverse.github.io/symident/) starts with a
[quickstart](https://dmodverse.github.io/symident/quickstart.html) and has the guide, the method
with the work it builds on, the API reference, and a
[benchmark](https://dmodverse.github.io/symident/benchmark.html) on the PEtab collection, the
cases of a tool comparison, ion channels and spintronics.

## Installation

```sh
pip install symident
```

Wheels exist for Linux, macOS on Apple silicon and Windows and Python 3.10 to 3.15; they depend
on NumPy, SciPy, SymPy and python-flint. The global analysis and steady states with coupled
balances need [msolve](https://msolve.lip6.fr), which `symident.install_msolve()` builds. The
[installation page](https://dmodverse.github.io/symident/install.html) covers the build from
source, the PEtab extra, msolve and the use from R.

## Contact

Simon Beyer, simon.beyer@fdm.uni-freiburg.de. Requests for further functions in model
equations, questions and bug reports are welcome by e-mail or as an
[issue](https://github.com/dModverse/symident/issues); the supported functions are listed
in the [guide](https://dmodverse.github.io/symident/guide/models.html#expressions).

## License

MIT
