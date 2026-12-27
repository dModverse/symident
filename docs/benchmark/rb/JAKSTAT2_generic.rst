:orphan:

JAKSTAT2 generic
================

:doc:`Benchmark <../../benchmark>`, Cases

JAK-STAT 2, all initial values unknown. Source: Bachmann et al. 2011, Mol. Syst. Biol. 7, 516.

Model
-----

:download:`Script <../files/JAKSTAT2_generic.py>`

.. literalinclude:: ../files/JAKSTAT2_generic.py
   :language: python

Result
------

.. code-block:: text

   Result:  rank 49 / 52  |  3 non-identifiable directions

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(EpoRJAK2)      :  + EpoRJAK2
         ξ(EpoRpJAK2)     :  + EpoRpJAK2
         ξ(init_EpoRJAK2) :  + init_EpoRJAK2
         ξ(p12EpoRpJAK2)  :  + p12EpoRpJAK2
         ξ(p1EpoRpJAK2)   :  + p1EpoRpJAK2
         ξ(p2EpoRpJAK2)   :  + p2EpoRpJAK2

     X₂  (exact)
         ξ(EpoRCISInh)   :  + EpoRCISInh
         ξ(EpoRJAK2_CIS) :  - EpoRJAK2_CIS

   Translations:
     X₃  (exact)
         ξ(p12EpoRpJAK2) :  + 1
         ξ(p1EpoRpJAK2)  :  - 1

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 3 of 3 directions.

   Trafo (non-identity entries)
     EpoRJAK2     = 1
     p1EpoRpJAK2  = 0
     p12EpoRpJAK2 = q_1
     EpoRCISInh   = 1

   Invariants:
     q_1 = p12EpoRpJAK2 + p1EpoRpJAK2

   Sections:
     {X₁}  EpoRJAK2 = 1
     {X₂}  EpoRCISInh = 1
     {X₃}  p1EpoRpJAK2 = 0
     summary(detailed=True) explains each section.
