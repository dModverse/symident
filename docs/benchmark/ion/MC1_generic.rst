:orphan:

MC1 generic
===========

:doc:`Benchmark <../../benchmark>`, Ion channels

Neuron, 1 dendritic compartments, all initial values unknown. Source: Hodgkin-Huxley soma with a passive cable (Rall 1967) and dendritic potassium channels.

A soma with the sodium, potassium and leak currents of Hodgkin and Huxley and a cable of
dendritic compartments, each with a potassium and a leak conductance of its own. The soma is
patched, with the liquid junction offset Vlj; the dendrites are read by a voltage-sensitive dye
with one gain sd and one offset od. In fitted the cell rests before a current step into the
soma.

Model
-----

:download:`Script <../files/MC1_generic.py>`

.. literalinclude:: ../files/MC1_generic.py
   :language: python

Result
------

.. code-block:: text

   Result:  rank 34 / 35  |  1 non-identifiable direction

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Curved:
     X₁  (exact)
         ξ(EK)  :  + kaD*kah*kam*kan*kbD*kbh*kbm*kbn
         ξ(EL)  :  + kaD*kah*kam*kan*kbD*kbh*kbm*kbn
         ξ(ENa) :  + kaD*kah*kam*kan*kbD*kbh*kbm*kbn
         ξ(V0)  :  + kaD*kah*kam*kan*kbD*kbh*kbm*kbn
         ξ(V1)  :  + kaD*kah*kam*kan*kbD*kbh*kbm*kbn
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
     EK  = q_1
     EL  = q_2
     ENa = q_3
     Vlj = 0
     aD  = q_6
     ah  = q_7
     am  = q_8
     an  = q_9
     bD  = q_10
     bh  = q_11
     bm  = q_12
     bn  = q_13
     od  = q_14

   Invariants:
     q_1  = EK + Vlj        [real-valued]
     q_2  = EL + Vlj        [real-valued]
     q_3  = ENa + Vlj        [real-valued]
     q_4  = V0 + Vlj        [real-valued]
     q_5  = V1 + Vlj        [real-valued]
     q_6  = aD*exp(-Vlj/kaD)
     q_7  = ah*exp(Vlj/kah)
     q_8  = am*exp(-Vlj/kam)
     q_9  = an*exp(-Vlj/kan)
     q_10 = bD*exp(Vlj/kbD)
     q_11 = bh*exp(-Vlj/kbh)
     q_12 = bm*exp(Vlj/kbm)
     q_13 = bn*exp(Vlj/kbn)
     q_14 = -Vlj*sd + od        [real-valued]
     [real-valued] takes both signs on the declared domain; fit it linearly, not on a log scale

   Sections:
     {X₁}  Vlj = 0
     summary(detailed=True) explains each section.
