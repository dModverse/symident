:orphan:

MC16 fitted
===========

:doc:`Benchmark <../../benchmark>`, Ion channels

Neuron, 16 dendritic compartments, as fitted. Source: Hodgkin-Huxley soma with a passive cable (Rall 1967) and dendritic potassium channels.

A soma with the sodium, potassium and leak currents of Hodgkin and Huxley and a cable of
dendritic compartments, each with a potassium and a leak conductance of its own. The soma is
patched, with the liquid junction offset Vlj; the dendrites are read by a voltage-sensitive dye
with one gain sd and one offset od. In fitted the cell rests before a current step into the
soma.

Model
-----

:download:`Script <../files/MC16_fitted.py>`

.. literalinclude:: ../files/MC16_fitted.py
   :language: python

Result
------

.. code-block:: text

   Result:  rank 58 / 59  |  1 non-identifiable direction

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Curved:
     X₁  (exact)
         ξ(EK)  :  + kaD*kah*kam*kan*kbD*kbh*kbm*kbn
         ξ(EL)  :  + kaD*kah*kam*kan*kbD*kbh*kbm*kbn
         ξ(ENa) :  + kaD*kah*kam*kan*kbD*kbh*kbm*kbn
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
     EK  = q_1
     EL  = q_2
     ENa = q_3
     Vlj = 0
     aD  = q_4
     ah  = q_5
     am  = q_6
     an  = q_7
     bD  = q_8
     bh  = q_9
     bm  = q_10
     bn  = q_11
     od  = q_12

   Invariants:
     q_1  = EK + Vlj        [real-valued]
     q_2  = EL + Vlj        [real-valued]
     q_3  = ENa + Vlj        [real-valued]
     q_4  = aD*exp(-Vlj/kaD)
     q_5  = ah*exp(Vlj/kah)
     q_6  = am*exp(-Vlj/kam)
     q_7  = an*exp(-Vlj/kan)
     q_8  = bD*exp(Vlj/kbD)
     q_9  = bh*exp(-Vlj/kbh)
     q_10 = bm*exp(Vlj/kbm)
     q_11 = bn*exp(Vlj/kbn)
     q_12 = -Vlj*sd + od        [real-valued]
     [real-valued] takes both signs on the declared domain; fit it linearly, not on a log scale

   Sections:
     {X₁}  Vlj = 0
     summary(detailed=True) explains each section.
