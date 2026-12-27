:orphan:

BIG fitted_equilibrate
======================

:doc:`Benchmark <../../benchmark>`, Cases

βIG, as fitted, resting before the experiment. Source: Karin et al. 2016, Mol. Syst. Biol. 12, 894.

Model
-----

:download:`Script <../files/BIG_fitted_equilibrate.py>`

.. literalinclude:: ../files/BIG_fitted_equilibrate.py
   :language: python

Result
------

.. code-block:: text

   Result:  rank 2 / 6  |  4 non-identifiable directions

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(p1) :  + p1

     X₂  (exact)
         ξ(p1) :  + p1
         ξ(si) :  - si

     X₃  (exact)
         ξ(alpha) :  + alpha

     X₄  (exact)
         ξ(gm) :  + gm

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 4 of 4 directions.

   Trafo (non-identity entries)
     alpha = 1
     gm    = 1
     p1    = 1
     si    = 1

   Sections:
     {X₁, X₂}  p1 = 1, si = 1
     {X₃}      alpha = 1
     {X₄}      gm = 1
     summary(detailed=True) explains each section.
