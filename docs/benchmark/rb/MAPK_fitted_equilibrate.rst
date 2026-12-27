:orphan:

MAPK fitted_equilibrate
=======================

:doc:`Benchmark <../../benchmark>`, Cases

MAPK, as fitted, resting before the experiment. Source: Nguyen et al. 2015, Sci. Rep. 5, 12569.

Model
-----

:download:`Script <../files/MAPK_fitted_equilibrate.py>`

.. literalinclude:: ../files/MAPK_fitted_equilibrate.py
   :language: python

Result
------

.. code-block:: text

   Result:  rank 15 / 18  |  3 non-identifiable directions

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(k3)  :  + k3
         ξ(s1t) :  - s1t
         ξ(sc1) :  + sc1

     X₂  (exact)
         ξ(k5)  :  + k5
         ξ(s2t) :  - s2t
         ξ(sc2) :  + sc2

     X₃  (exact)
         ξ(KK1) :  + KK1
         ξ(KK2) :  + KK2
         ξ(s3t) :  + s3t
         ξ(sc3) :  - sc3

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 3 of 3 directions.

   Trafo (non-identity entries)
     KK1 = 1
     k3  = 1
     k5  = 1

   Sections:
     {X₁}  k3 = 1
     {X₂}  k5 = 1
     {X₃}  KK1 = 1
     summary(detailed=True) explains each section.
