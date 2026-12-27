:orphan:

JAKSTAT1 fitted_trivial
=======================

:doc:`Benchmark <../../benchmark>`, Cases

JAK-STAT 1, as fitted, with the starts as given. Source: Raia et al. 2011, Cancer Res. 71, 693.

Model
-----

:download:`Script <../files/JAKSTAT1_fitted_trivial.py>`

.. literalinclude:: ../files/JAKSTAT1_fitted_trivial.py
   :language: python

Result
------

.. code-block:: text

   Result:  rank 21 / 23  |  2 non-identifiable directions

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(t11) :  + t11
         ξ(t15) :  + t15
         ξ(t21) :  - t21

     X₂  (exact)
         ξ(t17) :  + t17
         ξ(t22) :  - t22

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 2 of 2 directions.

   Trafo (non-identity entries)
     t11 = 1
     t17 = 1

   Sections:
     {X₁}  t11 = 1
     {X₂}  t17 = 1
     summary(detailed=True) explains each section.
