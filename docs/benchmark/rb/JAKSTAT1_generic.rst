:orphan:

JAKSTAT1 generic
================

:doc:`Benchmark <../../benchmark>`, Cases

JAK-STAT 1, all initial values unknown. Source: Raia et al. 2011, Cancer Res. 71, 693.

Model
-----

:download:`Script <../files/JAKSTAT1_generic.py>`

.. literalinclude:: ../files/JAKSTAT1_generic.py
   :language: python

Result
------

.. code-block:: text

   Result:  rank 30 / 32  |  2 non-identifiable directions

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(t11) :  + t11
         ξ(t15) :  + t15
         ξ(t21) :  - t21
         ξ(x10) :  + x10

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
