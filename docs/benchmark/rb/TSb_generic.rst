:orphan:

TSb generic
===========

:doc:`Benchmark <../../benchmark>`, Cases

Toggle switch b, all initial values unknown. Source: Lugagne et al. 2017, Nat. Commun. 8, 1671.

Model
-----

:download:`Script <../files/TSb_generic.py>`

.. literalinclude:: ../files/TSb_generic.py
   :language: python

Result
------

.. code-block:: text

   Result:  rank 2 / 8  |  6 non-identifiable directions

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(k01) :  + k01

     X₂  (exact)
         ξ(k02) :  + k02

     X₃  (exact)
         ξ(k1) :  + k1

     X₄  (exact)
         ξ(k2) :  + k2

     X₅  (exact)
         ξ(nlaci) :  + nlaci

     X₆  (exact)
         ξ(ntetr) :  + ntetr

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 6 of 6 directions.

   Trafo (non-identity entries)
     k01   = 1
     k02   = 1
     k1    = 1
     k2    = 1
     nlaci = 1
     ntetr = 1

   Sections:
     {X₁}  k01 = 1
     {X₂}  k02 = 1
     {X₃}  k1 = 1
     {X₄}  k2 = 1
     {X₅}  nlaci = 1
     {X₆}  ntetr = 1
     summary(detailed=True) explains each section.

   Unknown inputs:
     {X₁, X₂, X₃, X₄, X₅, X₆}  w1, w2 solved from the derivatives of the
     observables: every point with the output at the start gives the output of
     the data with the inputs solved from the first derivatives of the
     observables, where these inputs stay in their domain (w1, w2 positive) and
     the states exist on the time interval of the data; near every point they do.
