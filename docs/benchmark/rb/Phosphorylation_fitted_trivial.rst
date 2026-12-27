:orphan:

Phosphorylation fitted_trivial
==============================

:doc:`Benchmark <../../benchmark>`, Cases

Phosphorylation, as fitted, with the starts as given. Source: Two-site phosphorylation cycle.

Model
-----

:download:`Script <../files/Phosphorylation_fitted_trivial.py>`

.. literalinclude:: ../files/Phosphorylation_fitted_trivial.py
   :language: python

Result
------

.. code-block:: text

   Result:  rank 11 / 12  |  1 non-identifiable direction

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(k1) :  + k1
         ξ(k6) :  + k6
         ξ(s1) :  + s1
         ξ(s2) :  + s2
         ξ(x1) :  - x1
         ξ(x2) :  - x2
         ξ(x3) :  - x3
         ξ(x5) :  - x5

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 1 of 1 direction.

   Trafo (non-identity entries)
     k1 = 1

   Sections:
     {X₁}  k1 = 1
     summary(detailed=True) explains each section.
