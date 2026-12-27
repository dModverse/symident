:orphan:

MC16 fitted_unreduced
=====================

:doc:`Benchmark <../../benchmark>`, Ion channels

Neuron, 16 dendritic compartments, as fitted, with the constants behind the fitted parameters estimated. Source: Hodgkin-Huxley soma with a passive cable (Rall 1967) and dendritic potassium channels.

A soma with the sodium, potassium and leak currents of Hodgkin and Huxley and a cable of
dendritic compartments, each with a potassium and a leak conductance of its own. The soma is
patched, with the liquid junction offset Vlj; the dendrites are read by a voltage-sensitive dye
with one gain sd and one offset od. In fitted the cell rests before a current step into the
soma.

Changes to the model ``fitted``
-------------------------------

.. list-table::
   :header-rows: 1
   :widths: 40 30 30

   * - Parameters
     - In fitted
     - Here
   * - area
     - current per membrane area
     - membrane area that the injected current spreads over
   * - Vm, Vh, Vn, Vd
     - part of the rate constants
     - reference potential of the rates of each gate
   * - Nao, Nai, Ko, Ki
     - reversal potentials ENa, EK
     - ion concentrations, with the potentials of Nernst
   * - dia, Ri
     - one coupling gc
     - diameter and axial resistivity of the cable
   * - phi
     - part of the rate constants
     - temperature factor of the gates

Model
-----

:download:`Script <../files/MC16_fitted_unreduced.py>`

.. literalinclude:: ../files/MC16_fitted_unreduced.py
   :language: python

Result
------

.. code-block:: text

   Result:  rank 58 / 68  |  10 non-identifiable directions

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁   (exact)
          ξ(C)     :  + C
          ξ(area)  :  - area
          ξ(dia)   :  + dia
          ξ(gK)    :  + gK
          ξ(gKd1)  :  + gKd1
          ξ(gKd10) :  + gKd10
          ξ(gKd11) :  + gKd11
          ξ(gKd12) :  + gKd12
          ξ(gKd13) :  + gKd13
          ξ(gKd14) :  + gKd14
          ξ(gKd15) :  + gKd15
          ξ(gKd16) :  + gKd16
          ξ(gKd2)  :  + gKd2
          ξ(gKd3)  :  + gKd3
          ξ(gKd4)  :  + gKd4
          ξ(gKd5)  :  + gKd5
          ξ(gKd6)  :  + gKd6
          ξ(gKd7)  :  + gKd7
          ξ(gKd8)  :  + gKd8
          ξ(gKd9)  :  + gKd9
          ξ(gL)    :  + gL
          ξ(gLd1)  :  + gLd1
          ξ(gLd10) :  + gLd10
          ξ(gLd11) :  + gLd11
          ξ(gLd12) :  + gLd12
          ξ(gLd13) :  + gLd13
          ξ(gLd14) :  + gLd14
          ξ(gLd15) :  + gLd15
          ξ(gLd16) :  + gLd16
          ξ(gLd2)  :  + gLd2
          ξ(gLd3)  :  + gLd3
          ξ(gLd4)  :  + gLd4
          ξ(gLd5)  :  + gLd5
          ξ(gLd6)  :  + gLd6
          ξ(gLd7)  :  + gLd7
          ξ(gLd8)  :  + gLd8
          ξ(gLd9)  :  + gLd9
          ξ(gNa)   :  + gNa

     X₂   (exact)
          ξ(Ri)  :  + Ri
          ξ(dia) :  + dia

     X₃   (exact)
          ξ(aD)  :  + aD
          ξ(ah)  :  + ah
          ξ(am)  :  + am
          ξ(an)  :  + an
          ξ(bD)  :  + bD
          ξ(bh)  :  + bh
          ξ(bm)  :  + bm
          ξ(bn)  :  + bn
          ξ(phi) :  - phi

     X₄   (exact)
          ξ(Ki) :  + Ki
          ξ(Ko) :  + Ko

     X₅   (exact)
          ξ(Nai) :  + Nai
          ξ(Nao) :  + Nao

   Curved:
     X₆   (exact)
          ξ(EL)  :  + 602*kaD*kah*kam*kan*kbD*kbh*kbm*kbn
          ξ(Vlj) :  - 602*kaD*kah*kam*kan*kbD*kbh*kbm*kbn
          ξ(ah)  :  + 602*ah*kam*kan*kbD*kbh*kbm*kbn*(kaD + kah)
          ξ(am)  :  + 602*am*kah*kan*kbD*kbh*kbm*kbn*(-kaD + kam)
          ξ(an)  :  + 602*an*kah*kam*kbD*kbh*kbm*kbn*(-kaD + kan)
          ξ(bD)  :  + 602*bD*kah*kam*kan*kbh*kbm*kbn*(kaD + kbD)
          ξ(bh)  :  + 602*bh*kah*kam*kan*kbD*kbm*kbn*(-kaD + kbh)
          ξ(bm)  :  + 602*bm*kah*kam*kan*kbD*kbh*kbn*(kaD + kbm)
          ξ(bn)  :  + 602*bn*kah*kam*kan*kbD*kbh*kbm*(kaD + kbn)
          ξ(od)  :  - 602*kaD*kah*kam*kan*kbD*kbh*kbm*kbn*sd
          ξ(phi) :  - 602*kah*kam*kan*kbD*kbh*kbm*kbn*phi
          ξ(Ko)  :  + 25*Ko*kaD*kah*kam*kan*kbD*kbh*kbm*kbn
          ξ(Nao) :  + 25*Nao*kaD*kah*kam*kan*kbD*kbh*kbm*kbn

     X₇   (exact)
          ξ(Vd)  :  + kaD*kbD
          ξ(ah)  :  - ah*kbD
          ξ(am)  :  - am*kbD
          ξ(an)  :  - an*kbD
          ξ(bD)  :  - bD*(kaD + kbD)
          ξ(bh)  :  - bh*kbD
          ξ(bm)  :  - bm*kbD
          ξ(bn)  :  - bn*kbD
          ξ(phi) :  + kbD*phi

     X₈   (exact)
          ξ(Vh) :  + kah*kbh
          ξ(ah) :  - ah*kbh
          ξ(bh) :  + bh*kah

     X₉   (exact)
          ξ(Vm) :  + kam*kbm
          ξ(am) :  + am*kbm
          ξ(bm) :  - bm*kam

     X₁₀  (exact)
          ξ(Vn) :  + kan*kbn
          ξ(an) :  + an*kbn
          ξ(bn) :  - bn*kan

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 10 of 10 directions.

   Trafo (non-identity entries)
     C   = 1
     EL  = q_1
     Ri  = 1
     Vd  = 0
     Vh  = 0
     Vlj = 0
     Vm  = 0
     Vn  = 0
     aD  = 1
     ah  = q_4
     am  = q_5
     an  = q_6
     bD  = q_7
     bh  = q_8
     bm  = q_9
     bn  = q_10
     Ki  = 1
     Ko  = q_2
     Nai = 1
     Nao = q_3
     od  = q_11
     phi = q_12

   Invariants:
     q_1  = EL + Vlj        [real-valued]
     q_2  = Ko*exp(25*Vlj/602)
     q_3  = Nao*exp(25*Vlj/602)
     q_4  = ah*exp(Vd/kaD + Vh/kah + Vlj/kah + Vlj/kaD)
     q_5  = am*exp(Vd/kaD - Vlj/kam + Vlj/kaD - Vm/kam)
     q_6  = an*exp(Vd/kaD - Vlj/kan + Vlj/kaD - Vn/kan)
     q_7  = bD*exp(Vd/kbD + Vd/kaD + Vlj/kbD + Vlj/kaD)
     q_8  = bh*exp(Vd/kaD - Vh/kbh - Vlj/kbh + Vlj/kaD)
     q_9  = bm*exp(Vd/kaD + Vlj/kbm + Vlj/kaD + Vm/kbm)
     q_10 = bn*exp(Vd/kaD + Vlj/kbn + Vlj/kaD + Vn/kbn)
     q_11 = -Vlj*sd + od        [real-valued]
     q_12 = phi*exp(-(Vd + Vlj)/kaD)
     [real-valued] takes both signs on the declared domain; fit it linearly, not on a log scale

   Sections:
     {X₁, X₂}               C = 1, Ri = 1
     {X₃}                   aD = 1
     {X₄}                   Ki = 1
     {X₅}                   Nai = 1
     {X₁₀, X₆, X₇, X₈, X₉}  Vlj = 0, Vd = 0, Vh = 0, Vm = 0, Vn = 0
     summary(detailed=True) explains each section.
