Reduction
=========

The reduction reparametrizes a non-identifiable model in terms of the invariants of the
non-identifiable directions, i.e., the combinations of the coordinates that are constant along these
directions. :func:`symident.reduce`, or ``res.reduce()``, is applied to the result of a detection.
The invariants become new parameters ``q_1, q_2, ...``, the identifiable combinations. The
expressions of the coordinates in the new parameters are the *reparametrization*.

For the result of the running example in :doc:`detection`:

.. code-block:: python

   red = res.reduce()
   print(red)

.. code-block:: text

   Reduced 2 of 2 directions.

   Trafo (non-identity entries)
     k1  = q_1
     kb  = q_2
     kin = q_3
     kl  = 0
     s   = 1

   Invariants:
     q_1 = k1 + kl
     q_2 = k1*kb/(k1 + kl)
     q_3 = k1*kin/(k1 + kl)

   Sections:
     {X₁}  s = 1
     {X₂}  kl = 0
     summary(detailed=True) explains each section.

``q_1`` is the outflow rate of ``x1``. ``q_2`` and ``q_3`` are the basal and the stimulated flux
into ``x2`` in units of the signal. ``k2`` is unchanged.

How directions are removed
--------------------------

The method by which a direction is removed depends on ``Symmetry.kind`` (:doc:`detection`):

- For a scaling, one of the coordinates it changes is fixed to one.
- For a translation, the linear invariants become new parameters, and a coordinate is fixed to zero
  on a face of the positive orthant.
- For a curved direction, the invariants become new parameters.

.. index:: block, section

Along a direction, the coordinates move on a curve of constant prediction, the *orbit*. A *section*
selects one point of each orbit, in the example by ``s = 1`` and ``kl = 0``. The trafo is this
section, expressed in the new parameters. Directions that have to be reduced jointly form a *block*,
and each line under ``Sections`` corresponds to one block. ``red.summary(detailed=True)`` states the
reason why each section meets every orbit once.

A reparametrization is returned only if it is valid on the declared domain, by default the positive
orthant. The value ``kl = 0`` lies on the boundary of the domain and is attained by the orbits only
in a limit. Since the model is continuous at this boundary, the limit yields the output of the
orbit.

Two types of directions are treated separately:

- A *linear flow* shifts some coordinates and rescales positive ones, at rates that depend only on
  coordinates that the flow leaves unchanged (:ref:`red-linear`). An example is an unknown offset of
  a measurement that also shifts other coordinates. The number of fixed coordinates equals the
  number of directions of the block, and linear coordinates are fixed to 0 and positive ones to 1.
  Coordinates that enter only the observables are fixed first. The other affected coordinates become
  new parameters ``q_<k>``, listed under ``Invariants``.
- If a model is observed only at rest, the rate constants are reduced by balanced fluxes
  (:ref:`red-resting`). The new parameters are ratios of resting values.

Using the transformation
------------------------

``red.trafo`` contains the transformation as a dict of strings:

.. code-block:: python

   red.trafo
   # {'k1': 'q_1', 'k2': 'k2', 'kb': 'q_2', 'kin': 'q_3', 'kl': '0', 's': '1'}

The transformation is applied to a model according to the following rules:

- An entry for a symbol of the condition grid is written into the cells of the grid.
- Under ``equilibrate``, an entry named like a state specifies the resting value of the state, and
  the state is added to ``fixed`` if the entry is a number.

With ``check=True``, the default, the trafo is applied in this way and the detection is repeated on
the reduced model.

Levels and unproven directions
------------------------------

``red.level`` specifies the degree of certainty of the reduction:

- ``exact``: every step is proven.
- ``verified`` or ``checked``: a direction was reduced with a closed form of this level.
- ``open``: a property of a section is not proven. The property is named in the printed result.

Directions that are not proven are treated as follows:

- ``open``: the direction remains in the model as an unresolved block, with a warning.
- ``checked``: the reduction uses the closed form, with a warning. The same applies if the check of
  the detection established that the rank still increases (``verify`` in :doc:`detection`).
- ``verified``: the reduction uses the closed form, with a warning.

With ``allow_open=False`` the first case raises an error, with ``allow_checked=False`` the second.

Options
-------

``fixed``
   coordinates that remain fixed, by default the ``gauge`` of the detection. A scaling that changes
   a fixed coordinate is thereby removed.
``positive``
   the domain of the sections, by default that of the detection.
``check``
   repeats the detection on the reduced model (``red.checks["loop"]``). This is the default.
``alternatives``
   additionally returns the reparametrizations of the other valid choices of the fixed coordinates
   in ``red.alternatives``, with the best one as the result. The option is intended for cases in
   which other parameters are to be retained in the model. This search is always performed if the
   first reparametrization contains a square root or a fractional power outside blocks with sign
   conditions.
``branch``
   selects one of several values with the same output, for a detection with ``mode="global"`` that
   yielded a discrete symmetry (:doc:`global`). The option specifies a side of the fixed set of the
   symmetry, such as ``"k01 > k12"``. The trafo then maps free values in the positive orthant one to
   one onto this side, e.g. ``k01 = delta + k12`` with ``delta > 0``. It is combined with the
   section of the continuous symmetries. Without ``branch`` the trafo consists of the section alone,
   and ``red.alternatives`` lists every branch.
``zero_limits``
   determines for each block whether coordinates can be set to zero in a limit. The result is
   printed under ``Zero limits`` and returned in ``to_dict()["zero_compatibility"]``.
``d_poly``, ``d_darboux``, ``d_exp``, ``separable``
   the search for invariants: the highest degrees of the polynomial, Darboux and exponential
   invariants (3, 2, 2), and whether invariants are computed by separable quadrature. ``d_exp=0``
   omits the exponential factors and integrating factors.
``work_cap``
   the limit on the work of the searches for a section in one call, for all blocks and alternative
   reparametrizations together, and separately on the work of the zero limits. If the limit is
   reached, it is named in ``red.limits``, and the blocks without a section remain unreduced.

The result
----------

:class:`~symident.Reduction` contains the transformation and the properties established for it:

``trafo``
   the transformation, which is the identity on every unchanged coordinate.
``remaining``
   the directions that were not reduced.
``partial``
   the removed directions whose reparametrization covers only part of the domain. It covers the
   orbits on which the ``sign_conditions``, inequalities in the new parameters, hold.
``blocks``
   one entry per block, with the ``status`` (``reduced``, ``fixed``, ``invariant_only``,
   ``unresolved``), the ``level``, the section and the properties of the section:

   - ``reach``: every set of equal invariants is one orbit,
   - ``injective``: every orbit meets the section at most once,
   - ``coverage``: ``total`` if every orbit meets the section,
   - ``unproven``: the properties that are not proven.
``checks``
   the verification of the transformation over Q (``pins``, ``invariants``) and, with
   ``check=True``, the detection on the reduced model (``loop``). ``ok`` of ``loop`` is None if this
   detection could not be performed.
``discrete``
   the discrete symmetries of the detection and the fundamental domain. ``branches`` describes each
   side of the fixed set by the name of the side, the ``trafo``, the coordinate it ``solved``, the
   new parameter, the ``boundary``, ``injective``, ``reach`` and ``unproven``. ``branch`` is the
   chosen side.
``alternatives``
   the reparametrizations of the other valid choices of the fixed coordinates.
``status``, ``message``
   the status of the reduction and the reason for it (:ref:`status`).
``limits``
   the limits that stopped part of the search.
``assumptions``
   the assumptions of the detection with the domain of the reduction.
