:orphan:

NFKB1 ics
=========

:doc:`Benchmark <../../benchmark>`, Cases

NFkB 1, the initial values of the case known. Source: Lipniacki et al. 2004, J. Theor. Biol. 228, 195.

Model
-----

:download:`Script <../files/NFKB1_ics.py>`

.. literalinclude:: ../files/NFKB1_ics.py
   :language: python

Result
------

.. code-block:: text

   Result:  rank 26 / 29  |  3 non-identifiable directions

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(c1c) :  + c1c
         ξ(c2c) :  + c2c

     X₂  (exact)
         ξ(c1c) :  + c1c

     X₃  (exact)
         ξ(c3c) :  + c3c

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 3 of 3 directions.

   Trafo (non-identity entries)
     c1c = 1
     c2c = 1
     c3c = 1

   Sections:
     {X₁, X₂}  c1c = 1, c2c = 1
     {X₃}      c3c = 1
     summary(detailed=True) explains each section.
