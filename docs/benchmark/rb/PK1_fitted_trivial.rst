:orphan:

PK1 fitted_trivial
==================

:doc:`Benchmark <../../benchmark>`, Cases

PK 1, as fitted, with the starts as given. Source: Merkt et al. 2015, Phys. Rev. E 92, 012920.

Model
-----

:download:`Script <../files/PK1_fitted_trivial.py>`

.. literalinclude:: ../files/PK1_fitted_trivial.py
   :language: python

Result
------

.. code-block:: text

   Result:  rank 8 / 9  |  1 non-identifiable direction

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Curved:
     X₁  (exact)
         ξ(k1) :  + k1*k2
         ξ(k2) :  - k1*k2
         ξ(k3) :  - k3*(k1 + k2)
         ξ(k7) :  + k3*(k1 + k2)
         ξ(s2) :  - k2*s2
         ξ(s3) :  + k1*s3

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 1 of 1 direction.

   Trafo (non-identity entries)
     k1 = 2*q_4*q_5/(q_2*q_3 + 2*q_5)
     k2 = q_2*q_3*q_4/(q_2*q_3 + 2*q_5)
     k3 = q_3/2
     k7 = q_3/2
     s2 = (q_1*q_2*q_3 + 2*q_1*q_5)/(2*q_4*q_5)
     s3 = (q_2*q_3 + 2*q_5)/(q_3*q_4)

   Invariants:
     q_1 = k1*s2
     q_2 = k2*s3
     q_3 = k7 + k3
     q_4 = k2 + k1
     q_5 = k1*k3*s3

   Sections:
     {X₁}  k3 = k7
     summary(detailed=True) explains each section.
