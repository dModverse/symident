:orphan:

NFKB1 fitted_equilibrate
========================

:doc:`Benchmark <../../benchmark>`, Cases

NFkB 1, as fitted, resting before the experiment. Source: Lipniacki et al. 2004, J. Theor. Biol. 228, 195.

Model
-----

:download:`Script <../files/NFKB1_fitted_equilibrate.py>`

.. literalinclude:: ../files/NFKB1_fitted_equilibrate.py
   :language: python

Result
------

.. code-block:: text

   Result:  rank 30 / 37  |  7 non-identifiable directions

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(NFkB)  :  + NFkB
         ξ(a1)    :  - a1
         ξ(a2)    :  - a2
         ξ(a3)    :  - a3
         ξ(c1)    :  - c1
         ξ(c1a)   :  - c1a
         ξ(c1c)   :  - c1c
         ξ(c4a)   :  + c4a
         ξ(kprod) :  + kprod
         ξ(s1)    :  - s1
         ξ(s2)    :  - s2
         ξ(s4)    :  - s4
         ξ(s5)    :  - s5

     X₂  (exact)
         ξ(c4) :  + c4
         ξ(k2) :  - k2

     X₃  (exact)
         ξ(c1) :  + c1
         ξ(c2) :  + c2
         ξ(c4) :  - c4
         ξ(s3) :  - s3

     X₄  (exact)
         ξ(c1a) :  + c1a
         ξ(c2a) :  + c2a
         ξ(c4a) :  - c4a
         ξ(s6)  :  - s6

     X₅  (exact)
         ξ(c1c) :  + c1c
         ξ(c2c) :  + c2c

     X₆  (exact)
         ξ(c1c) :  + c1c

     X₇  (exact)
         ξ(c3c) :  + c3c

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 7 of 7 directions.

   Trafo (non-identity entries)
     NFkB = 1
     c1c  = 1
     c2   = 1
     c2a  = 1
     c2c  = 1
     c3c  = 1
     k2   = 1

   Sections:
     {X₁, X₂, X₃, X₄, X₅, X₆}  NFkB = 1, k2 = 1, c2 = 1, c2a = 1, c2c = 1, c1c = 1
     {X₇}                      c3c = 1
     summary(detailed=True) explains each section.
