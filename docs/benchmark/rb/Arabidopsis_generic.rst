:orphan:

Arabidopsis generic
===================

:doc:`Benchmark <../../benchmark>`, Cases

A. thaliana, all initial values unknown. Source: Locke et al. 2005, J. Theor. Biol. 234, 383.

Model
-----

:download:`Script <../files/Arabidopsis_generic.py>`

.. literalinclude:: ../files/Arabidopsis_generic.py
   :language: python

Result
------

.. code-block:: text

   Result:  rank 32 / 35  |  3 non-identifiable directions

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(g2) :  + g2
         ξ(k2) :  + k2
         ξ(k3) :  + k3
         ξ(m2) :  + m2
         ξ(m3) :  + m3
         ξ(p1) :  + p1
         ξ(x2) :  + x2
         ξ(x3) :  + x3

     X₂  (exact)
         ξ(k7) :  + k7
         ξ(m7) :  + m7
         ξ(p3) :  + p3
         ξ(q1) :  - q1
         ξ(x7) :  + x7

     X₃  (exact)
         ξ(g1) :  + g1
         ξ(k5) :  + k5
         ξ(k6) :  + k6
         ξ(m5) :  + m5
         ξ(m6) :  + m6
         ξ(p2) :  + p2
         ξ(x5) :  + x5
         ξ(x6) :  + x6

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 3 of 3 directions.

   Trafo (non-identity entries)
     g1 = 1
     g2 = 1
     k7 = 1

   Sections:
     {X₁}  g2 = 1
     {X₂}  k7 = 1
     {X₃}  g1 = 1
     summary(detailed=True) explains each section.
