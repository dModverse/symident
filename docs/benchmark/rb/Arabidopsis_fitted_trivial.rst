:orphan:

Arabidopsis fitted_trivial
==========================

:doc:`Benchmark <../../benchmark>`, Cases

A. thaliana, as fitted, with the starts as given. Source: Locke et al. 2005, J. Theor. Biol. 234, 383.

Model
-----

:download:`Script <../files/Arabidopsis_fitted_trivial.py>`

.. literalinclude:: ../files/Arabidopsis_fitted_trivial.py
   :language: python

Result
------

.. code-block:: text

   Result:  rank 32 / 37  |  5 non-identifiable directions

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(k1) :  + k1
         ξ(m1) :  + m1
         ξ(n1) :  + n1
         ξ(p1) :  - p1
         ξ(q1) :  + q1
         ξ(s1) :  - s1
         ξ(x1) :  + x1

     X₂  (exact)
         ξ(g2) :  + g2
         ξ(k2) :  + k2
         ξ(k3) :  + k3
         ξ(m2) :  + m2
         ξ(m3) :  + m3
         ξ(p1) :  + p1
         ξ(x2) :  + x2
         ξ(x3) :  + x3

     X₃  (exact)
         ξ(k4) :  + k4
         ξ(m4) :  + m4
         ξ(n2) :  + n2
         ξ(p2) :  - p2
         ξ(s2) :  - s2
         ξ(x4) :  + x4

     X₄  (exact)
         ξ(k7) :  + k7
         ξ(m7) :  + m7
         ξ(p3) :  + p3
         ξ(q1) :  - q1
         ξ(x7) :  + x7

     X₅  (exact)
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

   Reduced 5 of 5 directions.

   Trafo (non-identity entries)
     g2 = 1
     k1 = 1
     k4 = 1
     k7 = 1
     p2 = 1

   Sections:
     {X₁, X₂, X₄}  k1 = 1, g2 = 1, k7 = 1
     {X₃, X₅}      k4 = 1, p2 = 1
     summary(detailed=True) explains each section.
