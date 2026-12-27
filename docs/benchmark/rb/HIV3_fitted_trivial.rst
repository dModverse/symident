:orphan:

HIV3 fitted_trivial
===================

:doc:`Benchmark <../../benchmark>`, Cases

HIV 3, as fitted, with the starts as given. Source: Miao et al. 2011, SIAM Rev. 53, 3.

Model
-----

:download:`Script <../files/HIV3_fitted_trivial.py>`

.. literalinclude:: ../files/HIV3_fitted_trivial.py
   :language: python

Result
------

.. code-block:: text

   Result:  rank 12 / 15  |  3 non-identifiable directions

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(c)  :  + 2*c
         ξ(k)  :  + k
         ξ(lm) :  - lm
         ξ(q)  :  - q
         ξ(x)  :  - x
         ξ(y)  :  - y

     X₂  (exact)
         ξ(beta) :  + beta
         ξ(k)    :  - k
         ξ(v)    :  - v

   Curved:
     X₃  (exact)
         ξ(beta) :  + beta
         ξ(eff)  :  + 1 - eff

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 3 of 3 directions.

   Trafo (non-identity entries)
     beta = 1 + q_1^2
     eff  = (q_1^2 + q_1 + 1)/(q_1^2 + 1)
     k    = 1
     lm   = 1

   Invariants:
     q_1 = beta*(eff - 1)        [real-valued]
     [real-valued] takes both signs on the positive orthant; fit it linearly, not on a log scale

   Sections:
     {X₁, X₂}  k = 1, lm = 1
     {X₃}      beta = 1 + q_1^2
     summary(detailed=True) explains each section.
