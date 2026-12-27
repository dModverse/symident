Detection
=========

:func:`symident.detect` performs the structural identifiability analysis of a model. It computes the
rank of the observability-identifiability matrix (OIM, :doc:`../method/local`) and returns the
generators of the non-identifiable directions, along which the coordinates change while the
observables remain invariant. The result is a :class:`~symident.Symmetries` object.

For the running example of :doc:`models` two options are set. With ``equilibrate=True`` every
condition starts at a steady state with the inputs at zero, and with ``reconstruct=True`` the
directions are computed in closed form:

.. code-block:: python

   import symident as si

   m = si.Model({"x1": "kb + kin*u - (k1 + kl)*x1", "x2": "k1*x1 - k2*x2", "u": "0"},
                {"y": "s*x2"},
                inputs=["u"],
                events=[{"var": "u", "time": 0, "value": "dose", "method": "replace"}],
                conditions={"rows": ["low", "high"], "cols": {"dose": [1, 10]}})
   res = si.detect(m, equilibrate=True, reconstruct=True)
   print(res)

.. code-block:: text

   Result:  rank 4 / 6  |  2 non-identifiable directions

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(kb)  :  + kb
         ξ(kin) :  + kin
         ξ(s)   :  - s

   Curved:
     X₂  (exact)
         ξ(k1)  :  + k1
         ξ(kb)  :  - kb
         ξ(kin) :  - kin
         ξ(kl)  :  - k1

   exact = proven over Q.

The first line reports the rank of the OIM and the number of coordinates (:doc:`models`). The
difference is the number of non-identifiable directions, which is two in this example.

Each direction is represented by a generator :math:`X = \sum_i \xi_i \partial_{\theta_i}`. The
component ``ξ(θ)`` is the rate of change of the coordinate ``θ`` along the direction. Coordinates
that are not listed remain constant. In the example,

- :math:`X_1` increases ``kb`` and ``kin`` and decreases ``s``, so only the products ``kb*s`` and
  ``kin*s`` are identifiable;
- :math:`X_2` changes ``k1``, ``kl``, ``kb`` and ``kin`` jointly. The outflow ``k1 + kl`` and the
  flux into ``x2`` are invariant, and the four parameters affect ``x2`` only through these
  quantities. The flux is ``k1*kb/(k1 + kl)`` at rest and ``k1*kin/(k1 + kl)`` per dose.

In the printed result the directions are grouped by the shape of the orbits (``Symmetry.kind``). The
orbit is the curve along which the coordinates move under the direction, and an invariant is a
combination of coordinates that is constant on the orbit.

- A *scaling* multiplies the coordinates by powers of a common factor. The components are
  ``ξ(θ) = w θ`` with integer weights ``w``. The orbits are lines in logarithmic coordinates, and
  the invariants are monomials.
- A *translation* shifts the coordinates and has constant components. The orbits are lines in linear
  coordinates that end on the boundary of the positive orthant, and the invariants are linear.
- Every other direction is *curved*.

A common factor of all components is disregarded in this classification.

Levels and rank status
----------------------

The ``level`` of a direction specifies the degree of certainty of the closed form:

``exact``
   proven over Q;
``verified``
   tested at random points, with the error probability in ``info["closed_form_bound"]``;
``checked``
   the same test without an error bound, or for part of the entries only;
``open``
   no closed form determined.

``res.unproven`` lists the verified and checked directions.

The rank also has a status, which is given together with the reason in ``info["rank_status"]``. The
status is printed if the rank is not proven.

- ``proven``: the rank and the number of non-identifiable directions are proven.
- ``verified``: the rank is established up to an error probability. No probability is given if the
  rank is proven for one resting state and it is not established that the preequilibration reaches
  this state.
- ``lower bound``: the true rank may be higher, in which case the model has fewer non-identifiable
  directions.

The criteria for each level and status are stated in :ref:`levels`.

.. index:: status; of a result

.. _status:

Status of a result
------------------

``res.status`` summarizes the levels of all statements in one integer, and ``res.message`` states
the reason. The status is 0 if every statement of the result is exact or verified.

======  =============  ======================================================================
Status  Meaning        Description
======  =============  ======================================================================
-1      error          A step ended with an error, for example because of insufficient
                       memory, and part of the result is missing.
0       success        Every statement is exact or verified. If a statement depends on a
                       premise, the message states the premise.
1       checked        The result is complete, but a statement is tested at random points
                       without an error bound.
2       undecided      The computation is finished, but the method does not decide part of
                       the result. A higher limit has no effect.
3       limit reached  Part of the result remains open after a work limit was reached. The
                       message names the limit, and a higher value can close the result.
4       not supported  The global analysis does not support the model. The local result is
                       valid.
======  =============  ======================================================================

An error takes precedence. Otherwise the status is the highest one that applies. A limit that has no
effect on the result does not change the status, nor does a closed form that was not requested
(``reconstruct=False``). For every status except 0 a warning with the message is issued. The result of
:func:`~symident.reduce` has the same attributes; the status is 0 if every direction is removed.

An invalid argument or model raises an ``InputError``, and a missing msolve a
``MsolveMissingError``.

Contents of the result
----------------------

``res.symmetries`` contains the directions as :class:`~symident.Symmetry` objects. Besides the
generator, the ``level`` and the ``kind``, each object has the ``support``, i.e., the coordinates
changed by the direction, and the ``route``, i.e., the method by which the closed form was determined (:ref:`general-directions`).

``res.summary()`` additionally prints

- the Lie order, i.e., the highest order of time derivatives of the observables used,
- the proof of the rank,
- a suggested gauge (see the option below),
- the limits that stopped part of the detection.

``res.info`` contains the details of the computation, with the keys documented under
:class:`~symident.Symmetries`. Two entries are relevant for the interpretation of every result:

- ``info["limits"]``: if this entry is not empty, a closed form may exist for a direction reported
  without one.
- ``info["assumptions"]``: the declared domain, the switch starts and the error probability of a
  verified result.

``to_dict()`` returns the raw result.

Options
-------

The most frequently used options of :func:`~symident.detect` are described below. The complete list
is given in the docstring.

``reconstruct``
   returns general directions as exact rational functions. Without this option only the support of
   these directions is returned.
``equilibrate``
   starts every condition at a steady state, with the inputs at zero. The option applies to
   experiments in which the system is at rest before the stimulus.

   The steady state is not determined uniquely in the presence of conserved totals, since each total
   adds a free resting value. This value is assigned to one species of the total, the pivot.

   States at rest may enter exponentials, logarithms, trigonometric and hyperbolic functions and
   their inverses, as without ``equilibrate``, under the conditions given in :ref:`non-rational`. An
   ``InputError`` names a state whose resting value is not affected by any coordinate outside these
   terms.

   Before the analysis, the steady-state equations are solved at random parameter values, for up to
   12 states without such terms. An ``InputError`` is raised if no solution exists over the complex
   numbers. A warning is issued if the resting states lie outside the declared domain, i.e., are not
   real or not positive where declared positive. ``info["resting"]`` contains the counts. This is a
   check at random points and not a proof, and stability is not considered.
``reduce_cq``
   eliminates one species per conserved total, the pivot, by means of the totals, which become
   coordinates. Unobserved species are eliminated first. The rank and the span of the directions are
   the same as without ``reduce_cq``. The eliminated species are listed in
   ``info["settings"]["eliminated"]``.

   An event on a species of a total changes the total by the coefficient of the species times the
   change of the species, evaluated before the event. An event on an eliminated species changes only
   the totals.

   A species with a given initial value is avoided as pivot. If an eliminated species
   nevertheless has one, ``reduce_cq`` is switched off with a warning.
``free_initial``
   specifies the pivots, i.e., the states whose resting value is free, under ``equilibrate`` without
   ``reduce_cq``. The list contains one state per total, with independent coefficients. The option
   is usually not required. It is relevant if a state can rest either at zero or away from zero
   (``info["branches"]``), since a state named here rests away from zero.

   An ``InputError`` is raised for a name that is not a state, is not contained in a total or is
   given twice, for an input, for the base of a free power, for states that are not left independent
   by the totals, and for a state that is zero at every resting state.

   Without ``free_initial``, the pivots are selected according to the structure of the model.
   Preferred pivots do not rest at zero, have a coefficient without parameters, occur in the fewest
   totals and are observed. If several choices are equivalent, :func:`~symident.detect` analyzes up
   to six and retains the result with the best rank status, rank and levels. The result therefore
   does not depend on the names or the order of the states and totals. If directions remain open,
   further pivots are tested. ``info["settings"]["free_initial"]`` contains the pivots of the
   result.
``positive``
   specifies the coordinates known to be positive, by default all. Logarithms, roots and switch
   conditions are resolved on this domain. An entry may be an expression, such as ``"1-x"`` for a
   fraction ``x`` below one. :func:`~symident.reduce` then prefers sections (:doc:`reduction`)
   inside this domain.
``gauge``
   controls whether coordinates are fixed before the general directions are reconstructed, which can
   simplify the general directions of a model with scalings.

   - ``None``, the default, reconstructs every direction without fixing a coordinate.
   - ``"auto"`` fixes one coordinate per scaling, chosen such that the general directions involve few
     coordinates.
   - A list specifies the coordinates to fix in order of priority.

   Without a gauge, ``info["gauge_suggestion"]`` lists the coordinates that ``"auto"`` would fix.
``verify``
   checks the rank if the Lie order is not proven sufficient. The rank is recomputed a few orders
   further (``SYMIDENT_VERIFY_MARGIN``). If it increases, the detection is repeated from the order
   of the increase. If the rank increases again, it is reported as a lower bound, and the order is
   given in ``info["verification"]``.

   In this case :func:`~symident.reduce` issues a warning, since a direction may disappear at a
   higher order, and raises an error with ``allow_checked=False``. ``verify=False`` omits the check.
``scalings_only``
   computes the scaling symmetries only, from an exact integer kernel.
``engine``
   selects the computation. The default ``"modular"`` is compiled and operates over finite fields.
   ``"symbolic"`` uses exact rational functions and is intended for small models and for functions
   that the modular engine does not support.
``cores``
   the number of threads and worker processes.

Global analysis
---------------

The detection described above is local and determines continuous families of parameter values with
identical output. ``detect(model, mode="global")`` additionally determines isolated parameter values
with the same output as a generic one, counts them, and returns the discrete symmetries between
them. The call and the result are described in :doc:`global`.
