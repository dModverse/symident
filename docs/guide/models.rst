Models
======

A model consists of ordinary differential equations and observables, together with the experimental
conditions, events and inputs under which the system is observed. This page describes the definition
of a model.

The running example of the guide describes a precursor ``x1`` that is produced at a basal rate and
at an additional rate in response to a stimulus ``u``. The precursor is either degraded or converted
into the product ``x2``, which is observed. The system is initially at rest, and ``u`` is switched
on at :math:`t = 0` with one of two doses:

.. math::

   \dot x_1 = k_b + k_{in}\, u - (k_1 + k_l)\, x_1, \qquad
   \dot x_2 = k_1 x_1 - k_2 x_2, \qquad \dot u = 0, \qquad y = s\, x_2 .

.. index:: free initial values

The analysis determines which combinations of the *coordinates* of the model are identifiable. The
coordinates are

- the estimated parameters, here ``kb``, ``kin``, ``k1``, ``kl``, ``k2`` and ``s``,
- the *free initial values*, i.e., the initial values that neither the model nor ``trafo`` fixes.

Symbols listed in ``fixed`` are known and are not coordinates. They are assigned *generic values*,
i.e., values outside a set of measure zero, which are drawn at random in the computation.

Reaction networks and ODEs
--------------------------

:class:`symident.Model` accepts either a reaction network or the ODEs. A reaction network is
specified by the species, a stoichiometry with one row per reaction, and the rate expressions:

.. code-block:: python

   import symident as si

   m = si.Model(reactions={"species": ["x1", "x2", "u"],
                           "stoichiometry": [[1, 0, 0], [1, 0, 0], [-1, 1, 0],
                                             [-1, 0, 0], [0, -1, 0]],
                           "rates": ["kb", "kin*u", "k1*x1", "kl*x1", "k2*x2"]},
                observables={"y": "s*x2"},
                inputs=["u"],
                events=[{"var": "u", "time": 0, "value": "dose", "method": "replace"}],
                conditions={"rows": ["low", "high"], "cols": {"dose": [1, 10]}})

The input ``u`` is zero at rest until it is set by the event. The equivalent definition by ODEs is

.. code-block:: python

   m = si.Model({"x1": "kb + kin*u - (k1 + kl)*x1", "x2": "k1*x1 - k2*x2", "u": "0"},
                {"y": "s*x2"},
                inputs=["u"],
                events=[{"var": "u", "time": 0, "value": "dose", "method": "replace"}],
                conditions={"rows": ["low", "high"], "cols": {"dose": [1, 10]}})

Arguments
---------

The other arguments of :class:`~symident.Model` specify the experiments and the prior knowledge
about the parameters:

.. index:: condition grid

``inputs``
   input states, i.e., inputs that are set by events, such as ``u`` above. They are zero at the
   start and at rest.
``unknown_inputs``, ``known_inputs``
   inputs that are functions of time without an assumed form, either unknown or recorded
   (:doc:`inputs`).
``events``
   a list of dicts with ``var``, ``time``, ``value`` and ``method`` (``replace``, ``add`` or
   ``multiply``). If ``root`` is given in place of ``time``, the event occurs where an expression
   changes sign. ``cond`` lists the conditions in which the event occurs, by the index starting at
   zero. By default the event occurs in all conditions.
``conditions``
   the *condition grid* with one row per condition, i.e., per experiment, given as a data frame or
   as ``{"rows": [...], "cols": {name: [values]}}``. A number fixes a symbol, and a string replaces
   it by an expression or another name. A column named like a state specifies the initial value of
   that state. Free initial values are shared between conditions unless they are set by the grid or
   by ``trafo``.
``trafo``
   a parameter transformation, i.e., a dict with an expression per symbol. An entry named like a
   state sets the initial value of that state. A list specifies one dict per condition, and the
   length must equal the number of rows of the grid.
``fixed``
   known symbols, which are assigned generic values and are not coordinates.
``parameters``
   further symbols treated as parameters. The coordinates are not affected.
``totals``
   conserved totals, name to expression. They must be conserved by the right-hand sides. The
   coefficients may contain parameters, such as the volumes in ``V1*A + V2*B``.

   The totals can usually be omitted. They are then computed from the linear conservation laws,
   based on the stoichiometry of ``reactions`` or the right-hand sides of the ODEs, and named
   ``total1``, ``total2``, .... The computed totals are nonnegative combinations of the species
   where such combinations span the laws, and they do not depend on the order of the states.
   ``reduce_cq`` eliminates one species per total (:doc:`detection`).
``equilibrate``, ``positive``, ``reduce_cq``
   defaults for the options of :func:`~symident.detect`, which can be overridden in a call. If they
   are not specified, they are ``False``, ``True`` and ``False``.

.. _expressions:

Expression language
-------------------

Expressions are composed of ``+``, ``-``, ``*``, ``/``, powers (``^`` or ``**``) and the following
functions:

==============================  ===========================================================
Exponential and logarithm       ``exp``, ``exp2``, ``exp10``, ``b^x`` with a positive
                                rational ``b``, ``log``, ``ln``, ``log2``, ``log10``,
                                ``log(x, b)``
Roots and powers                ``sqrt``, ``cbrt``, ``root(x, n)``, ``pow(x, y)``, rational
                                powers such as ``x^(1/2)``, free exponents ``x^n`` with
                                ``n`` a polynomial in the parameters with rational
                                coefficients
Trigonometric                   ``sin``, ``cos``, ``tan``, ``cot``, ``sec``, ``csc``,
                                ``asin``, ``acos``, ``atan``, ``acot``, ``asec``, ``acsc``,
                                ``atan2``
Hyperbolic                      ``sinh``, ``cosh``, ``tanh``, ``coth``, ``sech``, ``csch``,
                                ``asinh``, ``acosh``, ``atanh``, ``acoth``, ``asech``,
                                ``acsch``
Switches                        ``piecewise``, ``ifelse``, ``Heaviside``, ``sign``,
                                ``abs``, ``max``, ``min``, comparisons and logical
                                operators (:doc:`switches`)
==============================  ===========================================================

The language is identical to that of cppDE (``?cppDE::expressions``). The following conventions
apply:

- ``pi`` denotes π and cannot be used as a name of a symbol. ``E`` is an ordinary name, and Euler's
  number is written as ``exp(1)``. ``time`` denotes the time of the model.
- A rational power is written as a fraction, ``x^(1/2)``, not as ``x^0.5``.
- Logarithms, roots, fractional powers and bases of free exponents are real for a positive argument.
  The detection uses generic values and does not require the sign. If positivity of an argument does
  not follow from the ``positive`` coordinates, the argument is listed in ``info["limits"]``.
- ``acot(x)`` is defined as ``atan(1/x)``, and the other inverse reciprocal functions are defined
  analogously.
- ``floor``, ``ceiling`` and ``round`` are rejected. The steps of these functions can be
  expressed by ``piecewise()``.
- Other functions, such as ``erf`` and ``erfc``, require ``engine="symbolic"``. This engine accepts
  every SymPy function but is suited for small models only. Requests for further functions can be
  submitted at https://github.com/dModverse/symident/issues.
