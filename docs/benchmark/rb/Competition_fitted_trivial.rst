:orphan:

Competition fitted_trivial
==========================

:doc:`Benchmark <../../benchmark>`, Cases

Competition, as fitted, with the starts as given. Source: Gompertz-type competition model of two species.

Model
-----

:download:`Script <../files/Competition_fitted_trivial.py>`

.. literalinclude:: ../files/Competition_fitted_trivial.py
   :language: python

Result
------

.. code-block:: text

   Result:  rank 5 / 6  |  1 non-identifiable direction

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Curved:
     X₁  (exact)
         ξ(a2)  :  + a1
         ξ(b11) :  - b12
         ξ(b21) :  + b11 - b22
         ξ(b22) :  + b12

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 1 of 1 direction; the section of X₁ covers only part of the positive orthant.

   Trafo (non-identity entries)
     a2  = 1
     b11 = (-b12 + q_2)/a1
     b21 = (-a1^2*q_1^2 + a1^2*q_3 - 2*a1*b12*q_1 + 2*a1*q_1*q_2 - 2*b12^2 +
           4*b12*q_2 - 2*q_2^2)/(2*a1^2*b12)
     b22 = (a1*q_1 + b12 - q_2)/a1

   Invariants:
     q_1 = b22 + b11
     q_2 = a1*b11 + a2*b12
     q_3 = b11^2 + 2*b12*b21 + b22^2

   Sections:
     {X₁}  a2 = 1
     summary(detailed=True) explains each section.
