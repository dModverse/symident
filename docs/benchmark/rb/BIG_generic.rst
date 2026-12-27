:orphan:

BIG generic
===========

:doc:`Benchmark <../../benchmark>`, Cases

βIG, all initial values unknown. Source: Karin et al. 2016, Mol. Syst. Biol. 12, 894.

Model
-----

:download:`Script <../files/BIG_generic.py>`

.. literalinclude:: ../files/BIG_generic.py
   :language: python

Result
------

.. code-block:: text

   Result:  rank 6 / 8  |  2 non-identifiable directions

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(beta) :  + beta
         ξ(p1)   :  - p1

     X₂  (exact)
         ξ(II) :  + II
         ξ(p1) :  + p1
         ξ(si) :  - si

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 2 of 2 directions.

   Trafo (non-identity entries)
     beta = 1
     p1   = 1

   Sections:
     {X₁, X₂}  beta = 1, p1 = 1
     summary(detailed=True) explains each section.
