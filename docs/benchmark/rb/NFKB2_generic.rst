:orphan:

NFKB2 generic
=============

:doc:`Benchmark <../../benchmark>`, Cases

NFkB 2, all initial values unknown. Source: Lipniacki et al. 2004, J. Theor. Biol. 228, 195.

Model
-----

:download:`Script <../files/NFKB2_generic.py>`

.. literalinclude:: ../files/NFKB2_generic.py
   :language: python

Result
------

.. code-block:: text

   Result:  rank 27 / 28  |  1 non-identifiable direction

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(x15) :  + x15

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 1 of 1 direction.

   Trafo (non-identity entries)
     x15 = 1

   Sections:
     {X₁}  x15 = 1
     summary(detailed=True) explains each section.
