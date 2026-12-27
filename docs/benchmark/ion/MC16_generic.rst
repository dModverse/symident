:orphan:

MC16 generic
============

:doc:`Benchmark <../../benchmark>`, Ion channels

Neuron, 16 dendritic compartments, all initial values unknown. Source: Hodgkin-Huxley soma with a passive cable (Rall 1967) and dendritic potassium channels.

A soma with the sodium, potassium and leak currents of Hodgkin and Huxley and a cable of
dendritic compartments, each with a potassium and a leak conductance of its own. The soma is
patched, with the liquid junction offset Vlj; the dendrites are read by a voltage-sensitive dye
with one gain sd and one offset od. In fitted the cell rests before a current step into the
soma.

Model
-----

:download:`Script <../files/MC16_generic.py>`

.. literalinclude:: ../files/MC16_generic.py
   :language: python

Result
------

.. code-block:: text

   Result:  rank 94 / 95  |  1 non-identifiable direction

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Curved:
     X₁  (exact)
         ξ(EK)  :  + kaD*kah*kam*kan*kbD*kbh*kbm*kbn
         ξ(EL)  :  + kaD*kah*kam*kan*kbD*kbh*kbm*kbn
         ξ(ENa) :  + kaD*kah*kam*kan*kbD*kbh*kbm*kbn
         ξ(V0)  :  + kaD*kah*kam*kan*kbD*kbh*kbm*kbn
         ξ(V1)  :  + kaD*kah*kam*kan*kbD*kbh*kbm*kbn
         ξ(V10) :  + kaD*kah*kam*kan*kbD*kbh*kbm*kbn
         ξ(V11) :  + kaD*kah*kam*kan*kbD*kbh*kbm*kbn
         ξ(V12) :  + kaD*kah*kam*kan*kbD*kbh*kbm*kbn
         ξ(V13) :  + kaD*kah*kam*kan*kbD*kbh*kbm*kbn
         ξ(V14) :  + kaD*kah*kam*kan*kbD*kbh*kbm*kbn
         ξ(V15) :  + kaD*kah*kam*kan*kbD*kbh*kbm*kbn
         ξ(V16) :  + kaD*kah*kam*kan*kbD*kbh*kbm*kbn
         ξ(V2)  :  + kaD*kah*kam*kan*kbD*kbh*kbm*kbn
         ξ(V3)  :  + kaD*kah*kam*kan*kbD*kbh*kbm*kbn
         ξ(V4)  :  + kaD*kah*kam*kan*kbD*kbh*kbm*kbn
         ξ(V5)  :  + kaD*kah*kam*kan*kbD*kbh*kbm*kbn
         ξ(V6)  :  + kaD*kah*kam*kan*kbD*kbh*kbm*kbn
         ξ(V7)  :  + kaD*kah*kam*kan*kbD*kbh*kbm*kbn
         ξ(V8)  :  + kaD*kah*kam*kan*kbD*kbh*kbm*kbn
         ξ(V9)  :  + kaD*kah*kam*kan*kbD*kbh*kbm*kbn
         ξ(Vlj) :  - kaD*kah*kam*kan*kbD*kbh*kbm*kbn
         ξ(aD)  :  - aD*kah*kam*kan*kbD*kbh*kbm*kbn
         ξ(ah)  :  + ah*kaD*kam*kan*kbD*kbh*kbm*kbn
         ξ(am)  :  - am*kaD*kah*kan*kbD*kbh*kbm*kbn
         ξ(an)  :  - an*kaD*kah*kam*kbD*kbh*kbm*kbn
         ξ(bD)  :  + bD*kaD*kah*kam*kan*kbh*kbm*kbn
         ξ(bh)  :  - bh*kaD*kah*kam*kan*kbD*kbm*kbn
         ξ(bm)  :  + bm*kaD*kah*kam*kan*kbD*kbh*kbn
         ξ(bn)  :  + bn*kaD*kah*kam*kan*kbD*kbh*kbm
         ξ(od)  :  - kaD*kah*kam*kan*kbD*kbh*kbm*kbn*sd

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 1 of 1 direction.

   Trafo (non-identity entries)
     V0  = q_4
     V1  = q_5
     V2  = q_13
     V3  = q_14
     V4  = q_15
     V5  = q_16
     V6  = q_17
     V7  = q_18
     V8  = q_19
     V9  = q_20
     V10 = q_6
     V11 = q_7
     V12 = q_8
     V13 = q_9
     V14 = q_10
     V15 = q_11
     V16 = q_12
     EK  = q_1
     EL  = q_2
     ENa = q_3
     Vlj = 0
     aD  = q_21
     ah  = q_22
     am  = q_23
     an  = q_24
     bD  = q_25
     bh  = q_26
     bm  = q_27
     bn  = q_28
     od  = q_29

   Invariants:
     q_1  = EK + Vlj        [real-valued]
     q_2  = EL + Vlj        [real-valued]
     q_3  = ENa + Vlj        [real-valued]
     q_4  = V0 + Vlj        [real-valued]
     q_5  = V1 + Vlj        [real-valued]
     q_6  = V10 + Vlj        [real-valued]
     q_7  = V11 + Vlj        [real-valued]
     q_8  = V12 + Vlj        [real-valued]
     q_9  = V13 + Vlj        [real-valued]
     q_10 = V14 + Vlj        [real-valued]
     q_11 = V15 + Vlj        [real-valued]
     q_12 = V16 + Vlj        [real-valued]
     q_13 = V2 + Vlj        [real-valued]
     q_14 = V3 + Vlj        [real-valued]
     q_15 = V4 + Vlj        [real-valued]
     q_16 = V5 + Vlj        [real-valued]
     q_17 = V6 + Vlj        [real-valued]
     q_18 = V7 + Vlj        [real-valued]
     q_19 = V8 + Vlj        [real-valued]
     q_20 = V9 + Vlj        [real-valued]
     q_21 = aD*exp(-Vlj/kaD)
     q_22 = ah*exp(Vlj/kah)
     q_23 = am*exp(-Vlj/kam)
     q_24 = an*exp(-Vlj/kan)
     q_25 = bD*exp(Vlj/kbD)
     q_26 = bh*exp(-Vlj/kbh)
     q_27 = bm*exp(Vlj/kbm)
     q_28 = bn*exp(Vlj/kbn)
     q_29 = -Vlj*sd + od        [real-valued]
     [real-valued] takes both signs on the declared domain; fit it linearly, not on a log scale

   Sections:
     {X₁}  Vlj = 0
     summary(detailed=True) explains each section.
