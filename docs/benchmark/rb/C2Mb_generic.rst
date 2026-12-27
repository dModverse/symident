:orphan:

C2Mb generic
============

:doc:`Benchmark <../../benchmark>`, Cases

C2M b, all initial values unknown. Source: Villaverde et al. 2019, IEEE Control Syst. Lett. 3, 272.

Model
-----

:download:`Script <../files/C2Mb_generic.py>`

.. literalinclude:: ../files/C2Mb_generic.py
   :language: python

Result
------

.. code-block:: text

   Result:  rank 5 / 7  |  2 non-identifiable directions

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(b) :  + b
         ξ(u) :  - u

   Curved:
     X₂  (exact)
         ξ(b)   :  + b*k21
         ξ(k12) :  - k1e*k21 + k21^2
         ξ(k1e) :  + k1e*k21
         ξ(k21) :  - k21^2
         ξ(x2)  :  - b*u + k21*x1 + k21*x2

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 2 of 2 directions; the section of X₂ covers only part of the positive orthant.

   Trafo (non-identity entries)
     x2  = (-q_1*x1 + q_3 - 1)/q_1
     b   = 1
     k12 = (-q_1^2 + q_1*q_4 - q_2)/q_1
     k1e = q_2/q_1
     k21 = q_1
     u   = 1

   Invariants:
     q_1 = b*k21
     q_2 = k1e*k21
     q_3 = b + k21*x1 + k21*x2
     q_4 = k12 + k1e + k21

   Sections:
     {X₁}  u = 1
     {X₂}  b = 1
     summary(detailed=True) explains each section.
