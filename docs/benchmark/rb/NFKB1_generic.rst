:orphan:

NFKB1 generic
=============

:doc:`Benchmark <../../benchmark>`, Cases

NFkB 1, all initial values unknown. Source: Lipniacki et al. 2004, J. Theor. Biol. 228, 195.

Model
-----

:download:`Script <../files/NFKB1_generic.py>`

.. literalinclude:: ../files/NFKB1_generic.py
   :language: python

Result
------

.. code-block:: text

   Result:  rank 39 / 44  |  5 non-identifiable directions

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(c4) :  + c4
         ξ(k2) :  - k2
         ξ(x8) :  + x8

     X₂  (exact)
         ξ(c1c) :  + c1c
         ξ(c2c) :  + c2c
         ξ(x15) :  + x15

     X₃  (exact)
         ξ(x15) :  + x15

     X₄  (exact)
         ξ(c1c) :  + c1c

     X₅  (exact)
         ξ(c3c) :  + c3c

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 5 of 5 directions.

   Trafo (non-identity entries)
     x15 = 1
     c1c = 1
     c2c = 1
     c3c = 1
     c4  = 1

   Sections:
     {X₁}          c4 = 1
     {X₂, X₃, X₄}  c1c = 1, c2c = 1, x15 = 1
     {X₅}          c3c = 1
     summary(detailed=True) explains each section.
