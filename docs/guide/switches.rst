Switches and regimes
====================

Many models switch between different dynamics, e.g., if a degradation is active only above a
threshold. Such switches are supported in the right-hand sides and observables. This page describes
the syntax, the interpretation of the result, and the specification of the regimes that are visited
in an experiment.

Writing switches
----------------

The switch functions are listed in the expression table (:ref:`expressions`). Conditions are
composed of the comparisons ``<``, ``>``, ``<=``, ``>=`` and the operators ``&&``, ``||``, ``!``.

- ``piecewise(v1, c1, v2, c2, ..., otherwise)`` follows the SBML order. The value is ``0`` if no
  condition is satisfied and no ``otherwise`` is given.
- ``ifelse(c, a, b)`` is the special case with two values.
- ``x == c`` is false and ``x != c`` is true, unless both sides are identically equal.

Conditions that are determined by the ``positive`` coordinates are resolved. For a positive ``x``,
``abs(x)`` is ``x`` and ``x > 0`` is true.

Each comparison that remains undetermined defines a *switching function*. The zero set of this
function is the *switching surface*. A *regime* is the smooth model on one side of every surface, so
each sign pattern of the switching functions corresponds to one regime. The *declared signs* are the
signs specified by the user through the domain given by ``positive`` and the start sides given by
``regimes``.

Reading the result
------------------

In the following variant of the running example of :doc:`models`, the loss of ``x1`` with rate
``kl`` is active only above a threshold ``thr``:

.. code-block:: python

   import symident as si

   odes = {"x1": "kb + kin*u - k1*x1 - piecewise(kl*x1, x1 > thr, 0)",
           "x2": "k1*x1 - k2*x2", "u": "0"}
   ms = si.Model(odes, {"y": "s*x2"},
                 inputs=["u"],
                 events=[{"var": "u", "time": 0, "value": "dose", "method": "replace"}],
                 conditions={"rows": ["low", "high"], "cols": {"dose": [1, 10]}})
   print(si.detect(ms, equilibrate=True, reconstruct=True))

.. code-block:: text

   Result:  rank 6 / 7  |  1 non-identifiable direction

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(kb)  :  + kb
         ξ(kin) :  + kin
         ξ(s)   :  - s
         ξ(thr) :  + thr

   exact = proven over Q.

The second, general direction of the model without threshold (:doc:`detection`) is absent here. At
the threshold the outflow changes from ``k1`` to ``k1 + kl``. This change is visible in the
observable, so ``k1`` and ``kl`` are separately identifiable. The scaling remains and now also
changes ``thr``. With ``fixed=["thr"]`` the scaling is absent as well.

A reported direction leaves the observables of every regime invariant. It also preserves the visible
switching surfaces, the events and the given initial values. By default all regimes that are
compatible with the declared signs are considered, regardless of whether they are reached in the
experiment. This has three consequences:

- A coordinate is non-identifiable only if it is non-identifiable in every allowed regime.
- A parameter of a regime that is never entered is reported as identifiable, unless the regime is
  excluded by ``regimes``.
- A parameter that occurs only in an excluded regime is reported as non-identifiable.

The state at a switch can be any point of the surface. The rule is stated in :ref:`switching`,
together with the exception for states that remain at zero (``info["zero_states"]``).

Visited regimes
---------------

``regimes`` lists the regimes that are visited in an experiment. It is one list for every condition
or a dict by condition name. An entry is a comparison or a list of comparisons, and the first entry
is the regime at the start. Only the listed regimes and the surfaces between them are taken into
account. An experiment that remains below the threshold contains no information on ``kl``:

.. code-block:: python

   ms.regimes = ["x1 < thr"]
   print(si.detect(ms, equilibrate=True, reconstruct=True))

.. code-block:: text

   Result:  rank 4 / 7  |  3 non-identifiable directions

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(kb)  :  + kb
         ξ(kin) :  + kin
         ξ(s)   :  - s

   Translations:
     X₂  (exact)
         ξ(kl) :  + 1

     X₃  (exact)
         ξ(thr) :  + 1

   exact = proven over Q.

``kl`` and ``thr`` are now non-identifiable independently of each other.

The start side is declared by the user and not derived, so the result applies to this experiment. It
is listed in ``info["assumptions"]["starts"]``. A start that contradicts the initial values raises
an error, as does ``regimes`` for a model without a switch that the declared signs leave
undetermined.

Visibility
----------

``info["switching"]["conditions"]`` specifies for each condition whether the switch is visible in
the observables:

- *Visible*: the observables differ between the two sides on the surface, as in the example above.
- *Invisible*: the observables agree on both sides, and every state they depend on has the same
  right-hand side on both sides. This is the case if the switch affects only states that never
  affect the observables. The surface may then change along a direction.
- *Undecided*: neither of the two is established.

.. code-block:: python

   m2 = si.Model({"x": "-k*x", "z": "piecewise(-a*z, z > c, -b*z)"}, {"y": "s*x"})
   r2 = si.detect(m2, reconstruct=True)
   r2.info["switching"]["conditions"][0]["visibility"]
   # {'c - z = 0': 'invisible'}

In this model ``a``, ``b``, ``c`` and the initial value of ``z`` are non-identifiable, since ``z``
does not affect the observable. ``s`` and the initial value of ``x`` enter only as the product
``s*x``.

Switches in time and events
---------------------------

A switch that depends on time alone, such as ``time > tau``, defines a surface like any other
switch. An event with ``root`` resets ``var`` each time the root expression changes sign.

Unproven directions
-------------------

For some models the rule for switches is not proven for every direction. The rank is then a lower
bound, and ``info["switching"]["uncertified"]`` states the reason. The open directions are reported
as candidates (``info["switching"]["candidates"]``) and not as symmetries.

The options and models that are not supported in combination with switches are listed in
:ref:`switching`.
