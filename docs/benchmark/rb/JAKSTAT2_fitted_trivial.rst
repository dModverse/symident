:orphan:

JAKSTAT2 fitted_trivial
=======================

:doc:`Benchmark <../../benchmark>`, Cases

JAK-STAT 2, as fitted, with the starts as given. Source: Bachmann et al. 2011, Mol. Syst. Biol. 7, 516.

Model
-----

:download:`Script <../files/JAKSTAT2_fitted_trivial.py>`

.. literalinclude:: ../files/JAKSTAT2_fitted_trivial.py
   :language: python

Result
------

.. code-block:: text

   Result:  rank 24 / 27  |  3 non-identifiable directions

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(init_EpoRJAK2) :  + init_EpoRJAK2

     X₂  (exact)
         ξ(EpoRCISInh) :  + EpoRCISInh

     X₃  (exact)
         ξ(EpoRCISRemove) :  + EpoRCISRemove

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 3 of 3 directions.

   Trafo (non-identity entries)
     EpoRCISInh    = 1
     EpoRCISRemove = 1
     init_EpoRJAK2 = 1

   Sections:
     {X₁}  init_EpoRJAK2 = 1
     {X₂}  EpoRCISInh = 1
     {X₃}  EpoRCISRemove = 1
     summary(detailed=True) explains each section.
