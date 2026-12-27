:orphan:

SIRS generic
============

:doc:`Benchmark <../../benchmark>`, Cases

SIRS with forcing, all initial values unknown. Source: Capistrán et al. 2009, Bull. Math. Biol. 71, 1890.

Model
-----

:download:`Script <../files/SIRS_generic.py>`

.. literalinclude:: ../files/SIRS_generic.py
   :language: python

Result
------

.. code-block:: text

   Result:  rank 10 / 11  |  1 non-identifiable direction

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(b1) :  + b1
         ξ(x1) :  - x1
         ξ(x2) :  - x2

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 1 of 1 direction.

   Trafo (non-identity entries)
     b1 = 1

   Sections:
     {X₁}  b1 = 1
     summary(detailed=True) explains each section.
