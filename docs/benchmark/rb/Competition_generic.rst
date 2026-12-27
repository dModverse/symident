:orphan:

Competition generic
===================

:doc:`Benchmark <../../benchmark>`, Cases

Competition, all initial values unknown. Source: Gompertz-type competition model of two species.

Model
-----

:download:`Script <../files/Competition_generic.py>`

.. literalinclude:: ../files/Competition_generic.py
   :language: python

Result
------

.. code-block:: text

   Result:  rank 5 / 8  |  3 non-identifiable directions

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Curved:
     X₁  (exact)
         ξ(a2)  :  + a2
         ξ(b12) :  - b12
         ξ(b21) :  + b21
         ξ(x2)  :  + x2*log(x2)

     X₂  (exact)
         ξ(a1) :  + b12
         ξ(a2) :  + b22
         ξ(x2) :  + x2

     X₃  (exact)
         ξ(a2)  :  + a1*b21 - a2*b11 + a2*b22
         ξ(b11) :  - b12*b21
         ξ(b12) :  + b12*(b11 - b22)
         ξ(b22) :  + b12*b21
         ξ(x2)  :  + x2*(-b11*log(x2) + b21*log(x1) + b22*log(x2))

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 3 of 3 directions; the section of X₁, X₂, X₃ covers only part of the declared domain.
   {X₁, X₂, X₃} leaves unproven: every level set of the invariants is one orbit.

   Trafo (non-identity entries)
     x2  = exp(1)
     a1  = (q_1*log(x1) + q_3 + q_4 - log(x1))/(q_1 - 2)
     a2  = 1
     b11 = 1
     b12 = (q_1^2*log(x1) + q_1*q_4 - 2*q_1*log(x1) + q_3 - q_4 + log(x1))/(q_1 -
           2)
     b21 = (-q_1^3 + 4*q_1^2 + q_1*q_2 - 6*q_1 - 2*q_2 + 4)/(2*q_1^2*log(x1) +
           2*q_1*q_4 - 4*q_1*log(x1) + 2*q_3 - 2*q_4 + 2*log(x1))
     b22 = q_1 - 1

   Invariants:
     q_1 = b11 + b22
     q_2 = b11^2 + 2*b12*b21 + b22^2
     q_3 = a1*b22 - a2*b12        [real-valued]
     q_4 = -a1 + b12*log(x2) - b22*log(x1)        [real-valued]
     [real-valued] takes both signs on the declared domain; fit it linearly, not on a log scale

   Sections:
     {X₁, X₂, X₃}  a2 = 1, b11 = 1, x2 = exp(1)
     summary(detailed=True) explains each section.
