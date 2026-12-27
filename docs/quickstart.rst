Quickstart
==========

This page demonstrates the detection of a non-identifiable direction and the subsequent reduction to
an identifiable model. The model has two states, and ``B`` is measured up to an unknown scale ``s``:

.. code-block:: python

   import symident as si

   m = si.Model({"A": "-k1*A", "B": "k1*A - k2*B"}, {"y": "s*B"})
   res = si.detect(m, reconstruct=True)
   print(res)

.. code-block:: text

   Result:  rank 4 / 5  |  1 non-identifiable direction

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(A) :  + A
         ξ(B) :  + B
         ξ(s) :  - s

   exact = proven over Q.

The parameters ``k1``, ``k2`` and ``s`` and the initial values of ``A`` and ``B`` are treated as
unknown. They are the five *coordinates* of the analysis. The rank of four means that four
combinations of the coordinates are identifiable. The remaining direction is non-identifiable: a
change of the coordinates along it leaves the output unchanged.

The lines below ``X₁`` specify this direction. The component ``ξ(A) = A`` is the rate of change of
``A`` along the direction. ``A`` and ``B`` are multiplied by a common factor, ``s`` is divided by
the same factor, and ``y`` is invariant. The notation is explained in the :doc:`guide`.

:meth:`~symident.Symmetries.reduce` eliminates the direction from the model:

.. code-block:: python

   print(res.reduce())

.. code-block:: text

   Reduced 1 of 1 direction.

   Trafo (non-identity entries)
     A = 1

   Sections:
     {X₁}  A = 1
     summary(detailed=True) explains each section.

The initial value of ``A`` is fixed at one. This does not restrict the output of the model, since
every set of positive values can be rescaled to ``A = 1`` in exactly one way without a change of
``y``. The model with ``A = 1`` is identifiable.
