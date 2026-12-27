:orphan:

PK2 fitted_trivial
==================

:doc:`Benchmark <../../benchmark>`, Cases

PK 2, as fitted, with the starts as given. Source: Pharmacokinetic model with saturable elimination.

Model
-----

:download:`Script <../files/PK2_fitted_trivial.py>`

.. literalinclude:: ../files/PK2_fitted_trivial.py
   :language: python

Result
------

.. code-block:: text

   Result:  rank 4 / 7  |  3 non-identifiable directions

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(b1) :  + b1

     X₂  (exact)
         ξ(b2) :  + b2

     X₃  (exact)
         ξ(ka) :  + ka

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 3 of 3 directions.

   Trafo (non-identity entries)
     b1 = 1
     b2 = 1
     ka = 1

   Sections:
     {X₁}  b1 = 1
     {X₂}  b2 = 1
     {X₃}  ka = 1
     summary(detailed=True) explains each section.
