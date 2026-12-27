Unknown and known inputs
========================

Many models are driven by a quantity outside the model, e.g., a stimulus or an intake. The treatment
in the analysis depends on the available information about this quantity:

- The form of the input is known, such as dosing steps, a physical law or the spline used in the
  parameter estimation. The input is then part of the model, with the coefficients as parameters.
  The result applies to this form only.
- The input was recorded, but no form is assumed. It is then listed in ``known_inputs``, and the
  result applies to a generic recorded course.
- The input was not measured, and the time course is not known. It is then listed in
  ``unknown_inputs``, and the result applies to every course of the input.

A parameter can be identifiable with an assumed form of the input and non-identifiable without it,
since the assumed form is treated as exact. The converse does not occur: a direction that is
non-identifiable with an unknown input is also non-identifiable with every sufficiently flexible
parametrization of the input.

Unknown inputs
--------------

An *unknown input* is a function of time without an assumed form. It is a symbol without an
equation, listed in ``unknown_inputs``. A non-identifiable direction may change the input together
with the parameters. The input itself is not included in ``rank`` and ``dim``, the rank and the
number of coordinates.

In the following example, a readout ``x`` responds to an unmeasured stimulus ``u`` with gain ``k``
on the time scale ``tau``:

.. code-block:: python

   import symident as si

   m = si.Model({"x": "(k*u - x)/tau"}, {"y": "x"}, unknown_inputs=["u"])
   res = si.detect(m, reconstruct=True)
   print(res)

.. code-block:: text

   Result:  rank 1 / 3  |  2 non-identifiable directions

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(k) :  + k
         input change:
         ξ(u) :  - u

     X₂  (exact)
         ξ(tau) :  + tau
         input change:
         ξ(u) :  + (k*u - x)/k

   exact = proven over Q.

Only the initial value of ``x`` is identifiable. An increase of ``k`` is compensated by a decrease
of ``u``, and every ``tau`` is compatible with the output for the input ``u = (tau*x' + x)/k``. The
change of the input is printed below each direction. ``Symmetry.input_change`` contains it as the
component :math:`\xi(u)` for each exact direction.

The result differs for an assumed form of ``u``. If ``u`` is a cubic polynomial in time with free
coefficients, ``tau`` becomes identifiable, since ``u`` is then specified by four numbers that are
determined by the output, in place of a function of time. The same applies to a spline.

Reduction with unknown inputs
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The type of a direction and the reduction refer to parameters and initial values only. In the
example ``res.reduce()`` fixes ``k = 1`` and ``tau = 1`` and leaves ``u`` free.

If a direction changes the input, values may be fixed only if the change can be compensated by the
input. This is proven for each such direction in one of two ways (:ref:`red-inputs`): either the
derivative of the observable is solved for the input, as in the example, or a change of states and
input that preserves the output is determined. A direction without either proof remains in the
model.

The reduced model reproduces the output of a point if the changed input remains in the domain of the
input, which is positive by default. This condition is satisfied near every point. It is listed in
the report under "Unknown inputs:".

In ``discrete()`` the values and time derivatives of the inputs are treated as further unknowns when
the values of the coordinates are counted.

Rules for unknown inputs
~~~~~~~~~~~~~~~~~~~~~~~~

- All conditions share the input. A string in ``conditions`` renames it, which defines a separate
  input if the new name is in ``unknown_inputs``. A number fixes the input.
- The input is analytic across an event. A jump of a state can therefore separate parameters whose
  change is otherwise compensated by the input.
- Under ``equilibrate`` the input is zero at rest and arbitrary from the start on.
- With switches each condition requires a separate input (:ref:`switching`).
- An event or a ``trafo`` entry for the input is rejected, as is ``engine="symbolic"``.

Diagnostics
~~~~~~~~~~~

An input is represented by the value and the time derivatives at the start, the *jets*
(:ref:`inputs`). The number of jets is chosen according to the model and can be set by
``reconst_control(input_jet_order=)``. ``info["unknown_inputs"]`` lists for each input the jets, the
Lie order up to which they are exact, and whether the analysis exceeded this order. If the number of
jets is not sufficient, the rank is a lower bound (``info["limits"]``).

.. index:: lift

A direction is proven by a *lift*, i.e., by components on states and input as functions of states,
parameters and input (:ref:`proofs-over-q`). A direction without a lift has the level ``checked``
and no input change.

Known inputs
------------

A *known input* is a recorded function of time without an assumed form. It is listed in
``known_inputs``. The values and time derivatives of the input at the start are treated as known
symbols, up to the order required by the Lie order, and are reported in ``info["known_inputs"]``.
The result applies to a generic recorded course of the input.
