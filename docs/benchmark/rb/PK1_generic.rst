:orphan:

PK1 generic
===========

:doc:`Benchmark <../../benchmark>`, Cases

PK 1, all initial values unknown. Source: Merkt et al. 2015, Phys. Rev. E 92, 012920.

Model
-----

:download:`Script <../files/PK1_generic.py>`

.. literalinclude:: ../files/PK1_generic.py
   :language: python

Result
------

.. code-block:: text

   Result:  rank 12 / 13  |  1 non-identifiable direction

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Curved:
     X₁  (exact)
         ξ(k1) :  + k1*k2
         ξ(k2) :  - k1*k2
         ξ(k3) :  - k3*(k1 + k2)
         ξ(k7) :  + k3*(k1 + k2)
         ξ(s2) :  - k2*s2
         ξ(s3) :  + k1*s3
         ξ(x2) :  + k2*x2
         ξ(x3) :  - k1*x3
         ξ(x4) :  + k2*x4

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 1 of 1 direction.

   Trafo (non-identity entries)
     x2 = q_6
     x3 = q_7
     x4 = q_8
     k1 = q_1
     k2 = q_2
     k3 = q_3
     k7 = 0
     s2 = q_4
     s3 = q_5

   Invariants:
     q_1 = k1*k3*(k1 + k2)/(k1*k3 + k2*k3 + k2*k7)
     q_2 = k2*(k1 + k2)*(k3 + k7)/(k1*k3 + k2*k3 + k2*k7)
     q_3 = k3 + k7
     q_4 = s2*(k1*k3 + k2*k3 + k2*k7)/(k3*(k1 + k2))
     q_5 = s3*(k1*k3 + k2*k3 + k2*k7)/((k1 + k2)*(k3 + k7))
     q_6 = k3*x2*(k1 + k2)/(k1*k3 + k2*k3 + k2*k7)
     q_7 = x3*(k1 + k2)*(k3 + k7)/(k1*k3 + k2*k3 + k2*k7)
     q_8 = k3*x4*(k1 + k2)/(k1*k3 + k2*k3 + k2*k7)

   Sections:
     {X₁}  k7 = 0
     summary(detailed=True) explains each section.
