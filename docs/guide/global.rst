Global analysis
===============

A locally identifiable model can have several isolated parameter values with identical output.
Parameter estimation can then yield multiple optima with identical objective value. The global
analysis addresses two questions:

- How many parameter values have the same output as a given one? The set of these values is the
  *fiber*. It is counted at a generic point, i.e., outside a set of measure zero.
- Which maps transform these values into each other? These maps are the *discrete symmetries*.

The mathematics is described in :doc:`../method/global`.

Calling the global analysis
---------------------------

``detect(model, mode="global")`` performs the local analysis, reduces the detected directions
(:doc:`reduction`) and analyzes the reduced model globally. ``res.discrete()`` applies the last step
to an existing result of a local detection. Both require msolve (:doc:`../install`).

The example is a linear compartment model, the classical case of structural identifiability
:cite:p:`Bellman1970`. The model has two compartments. An input :math:`u` enters the first
compartment, and the second one is observed:

.. code-block:: python

   import symident as si

   m = si.Model({"x1": "-(k21 + k01)*x1 + k12*x2 + u", "x2": "k21*x1 - k12*x2"},
                {"y": "x2"}, known_inputs=["u"])
   res = si.detect(m, mode="global")
   print(res)

.. code-block:: text

   Result:  structurally locally identifiable (rank 5 / 5)

   Global: values with the output of a generic one, counted at random points
     2 over the algebraic closure, 1 or 2 in the domain (order 5, stable)
     exactly 2 values at a generic point, proven
     sigma1 (exact): k01 -> k12, x1 -> (k01*x2 - k12*x2 + k21*x1)/k21, k12 ->
     k01; in the domain where (k01*x2 - k12*x2 + k21*x1)/k21 > 0
     fundamental domain: k01 < k12

The model is locally identifiable, but two parameter values have the same output. The map ``sigma1``
exchanges the elimination rate :math:`k_{01}` and the return rate :math:`k_{12}` and changes the
initial value of :math:`x_1`. The count of two is proven, since the fiber at a generic point
consists of the point and the image under the exact map.

The image lies in the domain only if the image of :math:`x_1(0)` is positive. For a random point of
the domain, the number of values in the domain is therefore one or two.

The fundamental domain ``k01 < k12`` contains one of the two values, so parameter estimation
restricted to this domain cannot converge to the other one. The fundamental domain is also returned
by ``reduce()`` in ``Reduction.discrete``.

.. code-block:: python

   s, = res.discrete_symmetries
   s["map"], s["level"], s["fixed_set"]
   res.info["discrete"]["certificate"]["level"]

.. code-block:: text

   ({'k01': 'k12', 'x1': '(k01*x2 - k12*x2 + k21*x1)/k21', 'k12': 'k01'}, 'exact', ['k01 - k12'])
   'exact'

Options
-------

``global_options`` passes the arguments of :meth:`~symident.Symmetries.discrete`:

- ``order``: the highest Taylor coefficient of the observables,
- ``points``: the number of random points in the domain at which the values are counted,
- ``memory``: the address space of one call of msolve (on Linux),
- ``experiments``: the count of several experiments.

The computation has no time limit but is bounded by limits on counted work. With the defaults, a
global analysis typically ends within 30 minutes, for large models within an hour, in addition to the
local analysis. Four of the limits can be set, with the defaults in parentheses:

- ``msolve_work``: the work of the F4 rounds of one msolve call (1e10),
- ``msolve_terms``: the number of terms of one system passed to msolve (1e5),
- ``search_entries``: the number of entries of the matrices over :math:`\mathbb{F}_p` that are
  reduced in the exact search (2e9),
- ``elimination_terms``: the number of terms of a polynomial of the elimination (3e6).

A stage that reaches a work limit is terminated, and the limit is named in the result. If the number
of solutions remains open for this reason, ``res.status`` is 3 (:ref:`status`).

The result
----------

``res.discrete_symmetries`` contains the maps :math:`\sigma`. Each map is a dict with

``map``, ``changes``
   the images of the coordinates changed by :math:`\sigma`;
``level``
   ``exact`` if :math:`\sigma` is proven over :math:`\mathbb{Q}` by a map of the states
   (``state_maps``), or ``checked`` if the output coefficients agree at random points;
``found_by``
   a list of ``candidates`` for permutations of coordinates on which the output depends in the same
   way, ``fiber`` for maps reconstructed from the points of the fiber, and ``monodromy`` for maps
   determined from numerically computed points;
``preserves_domain``, ``domain_conditions``
   whether :math:`\sigma(\theta)` lies in the domain: True, False, or None with the conditions under
   which it does. A map whose image never lies in the domain, for example one that only changes
   signs of positive parameters, is not a symmetry of the model on the domain;
``fixed_set``
   the factors on whose zero set :math:`\theta` is invariant under :math:`\sigma`.

``res.info["discrete"]`` contains the count. The first entries specify the number of values:

``count``, ``count_bound``
   the number of points of the fiber over the algebraic closure, counted at a random point modulo a
   prime, and the probability that the fiber of a generic point has more points. The probability is
   None if the count is exact or has no bound;
``counts``, ``count_domain``
   ``counts`` lists, for each random point of the domain, the number of values over the complex
   numbers, over the reals and in the domain. The number in the domain can differ between regions.
   ``count_domain`` is the number at a generic point of the domain. It is given if the count is
   final and each map either preserves the domain or maps it entirely outside;
``count_final``
   whether every point of the count is the image of a proven map;
``fundamental_domain``
   inequalities that select one point of each orbit. If a map preserves the domain only under
   conditions, the selected point may lie outside the domain;
``certificate``
   the evidence for the count, summarized in ``level`` (see below).

The other entries describe the computation:

``reduced``, ``rewrites``, ``relaxed``, ``rest_exchange``, ``start_powers``, ``experiments``
   the reduction that was analyzed, and the changes that transform the model into rational form.
   ``rest_exchange`` names the resting values or the start that replace coordinates of the model; if
   it is given, the maps refer to these coordinates. For a relaxed model it is an entry of
   ``relaxed``;
``order``, ``gap_order``, ``order_stable``
   the highest Taylor coefficient of the count, the order of the series in the time between events,
   and whether the count is the same at a higher order;
``eliminated``
   the species eliminated by means of the conserved totals, for a result detected with
   ``reduce_cq``. The values are then counted at given totals, which are coordinates or set by the
   ``trafo``;
``limits``
   the work limits that stopped part of the analysis, and the premises that qualify the result.

The certificate
---------------

``level`` specifies the degree of certainty of the count and takes one of five values:

``"exact"``
   The fiber at a generic point is the orbit of the exact maps, i.e., the point and the images under
   these maps. This is proven over :math:`\mathbb{Q}` without random points.
   ``certificate["exact"]`` lists the functions of the coordinates that are proven to be rational in
   the output coefficients.
``"verified"``
   The fiber is the orbit of the exact maps, up to the error probability ``count_bound`` that a
   generic point has more points. Either a count over :math:`\mathbb{Q}` at a random integer point
   yields only the orbit, or the stage tower pins the coordinates and generators that the exact maps
   leave fixed. The probability is computed from ``count_bits`` and ``bezout``.
``"checked"``
   The count modulo a prime at a random point is used as the count at a generic point, without an
   error bound. ``count_bound_why`` states the reason.
``"excess"``
   The count exceeds the orbit of the exact maps. The equations have further solutions, and no maps
   to these solutions are proven.
``"open"``
   No count or no orbit was obtained.

``certificate["tower"]`` contains the report of the stage tower (:ref:`stage-tower`), if it was
applied: the stages, the orders, the coordinates pinned modulo a prime and those accepted over
:math:`\mathbb{Q}`, the bits of the random point of the test, ``count_bound``, the event times pinned
by a jump, and whether a step assumes a generic state at an event or a generic crossing point of a
switch.

In some cases the count requires a property of the model that is not established by the analysis,
such as a generic state at an event or a generic point at which a trajectory crosses a switching
surface. ``certificate["premises"]`` lists these properties, each with ``kind`` and ``text``. The
count is valid at the stated level if the properties are satisfied.

Unsupported models and open results
-----------------------------------

If a model is not supported by the global analysis, a warning is issued and the reason is given in
``info["discrete"]["unsupported"]``. The local result remains valid. Typical reasons are

- a direction that is not removed by the reduction, so the reduced model retains a continuous
  symmetry;
- unknown inputs together with events, switches, ``equilibrate`` or more than one condition;
- switches or known inputs under ``equilibrate``;
- under ``equilibrate``, steady-state equations without a rational closed form and without
  coordinates that enter them linearly in every condition;
- a term that cannot be rewritten in rational form, such as a root of a state.

A result can also be ``open`` or ``checked``. In this case ``limits`` names the step at which the
analysis ended. The reason is one of the following:

- the count over the algebraic closure or over :math:`\mathbb{Q}` exceeds the work limits of msolve;
- the maps are not rational functions of the coordinates;
- neither the search of the exact count nor the stage tower determines every coordinate.

The stage tower is applied if the fiber is too large to be counted. It processes one segment of a
condition at a time at increasing orders and establishes successively for each coordinate that it
has only one value on the fiber (:ref:`stage-tower`).

The counts in the domain are valid at the sample points only. The number of points in the domain
changes where two points coincide or a point leaves the domain, which occurs on hypersurfaces.

If only the number of values is required, ``res.solution_count()`` computes the count over the
algebraic closure at one random point, without the maps.
