:orphan:

HH generic
==========

:doc:`Benchmark <../../benchmark>`, Ion channels

Hodgkin-Huxley, all initial values unknown. Source: Hodgkin and Huxley 1952, J. Physiol. 117, 500.

The rates of the gates are exponentials of the potential with free slopes. The potential is
recorded with an unknown liquid junction offset Vlj. In fitted the cell rests before a current
step from t = 1 to t = 6.

Model
-----

:download:`Script <../files/HH_generic.py>`

.. literalinclude:: ../files/HH_generic.py
   :language: python

Result
------

.. code-block:: text

   Result:  rank 23 / 24  |  1 non-identifiable direction

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Curved:
     X₁  (exact)
         ξ(EK)  :  + kah*kam*kan*kbh*kbm*kbn
         ξ(EL)  :  + kah*kam*kan*kbh*kbm*kbn
         ξ(ENa) :  + kah*kam*kan*kbh*kbm*kbn
         ξ(V)   :  + kah*kam*kan*kbh*kbm*kbn
         ξ(Vlj) :  - kah*kam*kan*kbh*kbm*kbn
         ξ(ah)  :  + ah*kam*kan*kbh*kbm*kbn
         ξ(am)  :  - am*kah*kan*kbh*kbm*kbn
         ξ(an)  :  - an*kah*kam*kbh*kbm*kbn
         ξ(bh)  :  - bh*kah*kam*kan*kbm*kbn
         ξ(bm)  :  + bm*kah*kam*kan*kbh*kbn
         ξ(bn)  :  + bn*kah*kam*kan*kbh*kbm

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 1 of 1 direction.

   Trafo (non-identity entries)
     V   = q_4
     EK  = q_1
     EL  = q_2
     ENa = q_3
     Vlj = 0
     ah  = q_5
     am  = q_6
     an  = q_7
     bh  = q_8
     bm  = q_9
     bn  = q_10

   Invariants:
     q_1  = EK + Vlj        [real-valued]
     q_2  = EL + Vlj        [real-valued]
     q_3  = ENa + Vlj        [real-valued]
     q_4  = V + Vlj        [real-valued]
     q_5  = ah*exp(Vlj/kah)
     q_6  = am*exp(-Vlj/kam)
     q_7  = an*exp(-Vlj/kan)
     q_8  = bh*exp(-Vlj/kbh)
     q_9  = bm*exp(Vlj/kbm)
     q_10 = bn*exp(Vlj/kbn)
     [real-valued] takes both signs on the declared domain; fit it linearly, not on a log scale

   Sections:
     {X₁}  Vlj = 0
     summary(detailed=True) explains each section.
