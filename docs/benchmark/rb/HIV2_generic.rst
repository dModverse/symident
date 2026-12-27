:orphan:

HIV2 generic
============

:doc:`Benchmark <../../benchmark>`, Cases

HIV 2, all initial values unknown. Source: Perelson and Nelson 1999, SIAM Rev. 41, 3.

Model
-----

:download:`Script <../files/HIV2_generic.py>`

.. literalinclude:: ../files/HIV2_generic.py
   :language: python

Result
------

.. code-block:: text

   Result:  rank 12 / 14  |  2 non-identifiable directions

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(k2) :  + k2
         ξ(q1) :  - q1
         ξ(q2) :  - q2
         ξ(x2) :  - x2
         ξ(x3) :  - x3

   Curved:
     X₂  (exact)
         ξ(k1) :  + k1
         ξ(q1) :  - q1
         ξ(w1) :  - k1
         ξ(x2) :  - x2

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 2 of 2 directions.

   Trafo (non-identity entries)
     x2 = q_3
     k1 = q_1
     k2 = 1
     q1 = q_2
     w1 = 0

   Invariants:
     q_1 = k1 + w1
     q_2 = k1*q1/(k1 + w1)
     q_3 = k1*x2/(k1 + w1)

   Sections:
     {X₁}  k2 = 1
     {X₂}  w1 = 0
     summary(detailed=True) explains each section.
