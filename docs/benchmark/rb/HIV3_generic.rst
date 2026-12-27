:orphan:

HIV3 generic
============

:doc:`Benchmark <../../benchmark>`, Cases

HIV 3, all initial values unknown. Source: Miao et al. 2011, SIAM Rev. 53, 3.

Model
-----

:download:`Script <../files/HIV3_generic.py>`

.. literalinclude:: ../files/HIV3_generic.py
   :language: python

Result
------

.. code-block:: text

   Result:  rank 13 / 15  |  2 non-identifiable directions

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

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 2 of 2 directions.

   Trafo (non-identity entries)
     k  = 1
     lm = 1

   Sections:
     {X₁, X₂}  k = 1, lm = 1
     summary(detailed=True) explains each section.
