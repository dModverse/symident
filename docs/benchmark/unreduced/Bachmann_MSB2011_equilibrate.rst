:orphan:

Bachmann_MSB2011_equilibrate
============================

:doc:`Benchmark <../../benchmark>`, PEtab, before reduction

Reaction network model of Epo-induced JAK2/STAT5 signaling with two negative feedback
regulators (SOCS3, CIS) in murine erythroid progenitor cells.

:download:`PEtab problem <../files/unreduced_Bachmann_MSB2011_equilibrate.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("unreduced_Bachmann_MSB2011_equilibrate/Bachmann_MSB2011_equilibrate.yaml")
   res = si.detect(m, reconstruct=True)
   print(res)
   if not res.identifiable:
       print(res.reduce())

Changes to the published model
------------------------------

.. list-table::
   :header-rows: 1
   :widths: 40 30 30

   * - Parameter
     - Published
     - Here
   * - CISRNAEqc, SOCS3RNAEqc
     - fixed at 1
     - estimated
   * - CISEqc, SOCS3Eqc, CISEqcOE, SOCS3EqcOE, CISInh, SOCS3Inh
     - scaled by CISRNAEqc, SOCS3RNAEqc, CISEqc or SOCS3Eqc
     - estimated without the scaling
   * - EpoRCISRemove, JAK2EpoRDeaSHP1, SHP1ActEpoR, STAT5ActJAK2, STAT5ActEpoR
     - divided by initial amounts
     - estimated without the scaling
   * - scale\_\*
     - divided by initial amounts or by the equilibrium constants above
     - estimated without the scaling
   * - JAK2ActBasal
     - not in the model
     - basal activation of JAK2 without Epo, estimated
   * - offsets of the observables
     - estimated
     - removed

Result
------

Open: rank verified. The resting balances have several interior solutions modulo the primes.
The rank is that of the solution taken, and it is not shown that the preequilibration reaches a
solution of this rank. No cap is involved.

.. code-block:: text

   Result:  rank 70 / 73  |  3 non-identifiable directions
            The rank is verified, not proven: proven symmetries, on the resting
            branch taken; the branch the preequilibration reaches is not shown to
            have this rank (resting states CIS, CISRNA, CISnRNA1, CISnRNA2,
            CISnRNA3, CISnRNA4, CISnRNA5, EpoRpJAK2, SHP1Act, SOCS3, SOCS3RNA,
            SOCS3nRNA1, SOCS3nRNA2, SOCS3nRNA3, SOCS3nRNA4, SOCS3nRNA5, STAT5,
            p12EpoRpJAK2, p1EpoRpJAK2, p2EpoRpJAK2, pSTAT5: several interior
            roots modulo p, the first is taken; the factor over Q is not
            determined).

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(EpoRCISRemove)           :  + EpoRCISRemove
         ξ(SHP1ActEpoR)             :  + SHP1ActEpoR
         ξ(STAT5ActEpoR)            :  + 2*STAT5ActEpoR
         ξ(STAT5ActJAK2)            :  + STAT5ActJAK2
         ξ(init_EpoRJAK2)           :  - init_EpoRJAK2
         ξ(scale_pEpoR_actd)        :  + scale_pEpoR_actd
         ξ(scale_pEpoR_cisoe)       :  + scale_pEpoR_cisoe
         ξ(scale_pEpoR_cisoe_pepor) :  + scale_pEpoR_cisoe_pepor
         ξ(scale_pEpoR_dr30)        :  + scale_pEpoR_dr30
         ξ(scale_pEpoR_dr7)         :  + scale_pEpoR_dr7
         ξ(scale_pEpoR_fine)        :  + scale_pEpoR_fine
         ξ(scale_pEpoR_long)        :  + scale_pEpoR_long
         ξ(scale_pEpoR_shp1oe)      :  + scale_pEpoR_shp1oe
         ξ(scale_pEpoR_socs3oe)     :  + scale_pEpoR_socs3oe
         ξ(scale_pJAK2_actd)        :  + scale_pJAK2_actd
         ξ(scale_pJAK2_cisoe)       :  + scale_pJAK2_cisoe
         ξ(scale_pJAK2_dr30)        :  + scale_pJAK2_dr30
         ξ(scale_pJAK2_dr7)         :  + scale_pJAK2_dr7
         ξ(scale_pJAK2_fine)        :  + scale_pJAK2_fine
         ξ(scale_pJAK2_long)        :  + scale_pJAK2_long
         ξ(scale_pJAK2_shp1oe)      :  + scale_pJAK2_shp1oe
         ξ(scale_pJAK2_socs3oe)     :  + scale_pJAK2_socs3oe

     X₂  (exact)
         ξ(CISEqc)             :  + CISEqc
         ξ(CISRNAEqc)          :  - CISRNAEqc
         ξ(scale_CISRNA_foldA) :  + scale_CISRNA_foldA
         ξ(scale_CISRNA_foldB) :  + scale_CISRNA_foldB
         ξ(scale_CISRNA_foldC) :  + scale_CISRNA_foldC

     X₃  (exact)
         ξ(SOCS3Eqc)             :  + SOCS3Eqc
         ξ(SOCS3RNAEqc)          :  - SOCS3RNAEqc
         ξ(scale_SOCS3RNA_foldA) :  + scale_SOCS3RNA_foldA
         ξ(scale_SOCS3RNA_foldB) :  + scale_SOCS3RNA_foldB
         ξ(scale_SOCS3RNA_foldC) :  + scale_SOCS3RNA_foldC

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 3 of 3 directions.

   Trafo (non-identity entries)
     CISEqc        = 1
     EpoRCISRemove = 1
     SOCS3Eqc      = 1

   Sections:
     {X₁}  EpoRCISRemove = 1
     {X₂}  CISEqc = 1
     {X₃}  SOCS3Eqc = 1
     summary(detailed=True) explains each section.

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt EpoRJAK2 = -EpoRJAK2*(JAK2ActBasal + JAK2ActEpo*epo_level_si_input)/(SOCS3*SOCS3Inh + 1) + EpoRpJAK2*JAK2EpoRDeaSHP1*SHP1Act + JAK2EpoRDeaSHP1*SHP1Act*p12EpoRpJAK2 + JAK2EpoRDeaSHP1*SHP1Act*p1EpoRpJAK2 + JAK2EpoRDeaSHP1*SHP1Act*p2EpoRpJAK2
   d/dt EpoRpJAK2 = -EpoRActJAK2*EpoRpJAK2/(SOCS3*SOCS3Inh + 1) - 3*EpoRActJAK2*EpoRpJAK2/((EpoRCISInh*EpoRJAK2_CIS + 1)*(SOCS3*SOCS3Inh + 1)) + EpoRJAK2*(JAK2ActBasal + JAK2ActEpo*epo_level_si_input)/(SOCS3*SOCS3Inh + 1) - EpoRpJAK2*JAK2EpoRDeaSHP1*SHP1Act
   d/dt p1EpoRpJAK2 = EpoRActJAK2*EpoRpJAK2/(SOCS3*SOCS3Inh + 1) - 3*EpoRActJAK2*p1EpoRpJAK2/((EpoRCISInh*EpoRJAK2_CIS + 1)*(SOCS3*SOCS3Inh + 1)) - JAK2EpoRDeaSHP1*SHP1Act*p1EpoRpJAK2
   d/dt p2EpoRpJAK2 = 3*EpoRActJAK2*EpoRpJAK2/((EpoRCISInh*EpoRJAK2_CIS + 1)*(SOCS3*SOCS3Inh + 1)) - EpoRActJAK2*p2EpoRpJAK2/(SOCS3*SOCS3Inh + 1) - JAK2EpoRDeaSHP1*SHP1Act*p2EpoRpJAK2
   d/dt p12EpoRpJAK2 = 3*EpoRActJAK2*p1EpoRpJAK2/((EpoRCISInh*EpoRJAK2_CIS + 1)*(SOCS3*SOCS3Inh + 1)) + EpoRActJAK2*p2EpoRpJAK2/(SOCS3*SOCS3Inh + 1) - JAK2EpoRDeaSHP1*SHP1Act*p12EpoRpJAK2
   d/dt EpoRJAK2_CIS = -EpoRCISRemove*EpoRJAK2_CIS*(p12EpoRpJAK2 + p1EpoRpJAK2)
   d/dt SHP1 = -SHP1*SHP1ActEpoR*(EpoRpJAK2 + p12EpoRpJAK2 + p1EpoRpJAK2 + p2EpoRpJAK2) + SHP1Act*SHP1Dea
   d/dt SHP1Act = SHP1*SHP1ActEpoR*(EpoRpJAK2 + p12EpoRpJAK2 + p1EpoRpJAK2 + p2EpoRpJAK2) - SHP1Act*SHP1Dea
   d/dt STAT5 = -STAT5*STAT5ActEpoR*(p12EpoRpJAK2 + p1EpoRpJAK2)^2/((CIS*CISInh + 1)*(SOCS3*SOCS3Inh + 1)) - STAT5*STAT5ActJAK2*(EpoRpJAK2 + p12EpoRpJAK2 + p1EpoRpJAK2 + p2EpoRpJAK2)/(SOCS3*SOCS3Inh + 1) + 11*STAT5Exp*npSTAT5/16
   d/dt pSTAT5 = STAT5*STAT5ActEpoR*(p12EpoRpJAK2 + p1EpoRpJAK2)^2/((CIS*CISInh + 1)*(SOCS3*SOCS3Inh + 1)) + STAT5*STAT5ActJAK2*(EpoRpJAK2 + p12EpoRpJAK2 + p1EpoRpJAK2 + p2EpoRpJAK2)/(SOCS3*SOCS3Inh + 1) - STAT5Imp*pSTAT5
   d/dt npSTAT5 = -STAT5Exp*npSTAT5 + 16*STAT5Imp*pSTAT5/11
   d/dt CISnRNA1 = -CISRNADelay*CISnRNA1 + CISRNAEqc*CISRNATurn*npSTAT5*(noActD_si_input + 1)
   d/dt CISnRNA2 = CISRNADelay*CISnRNA1 - CISRNADelay*CISnRNA2
   d/dt CISnRNA3 = CISRNADelay*CISnRNA2 - CISRNADelay*CISnRNA3
   d/dt CISnRNA4 = CISRNADelay*CISnRNA3 - CISRNADelay*CISnRNA4
   d/dt CISnRNA5 = CISRNADelay*CISnRNA4 - CISRNADelay*CISnRNA5
   d/dt CISRNA = -CISRNA*CISRNATurn + 11*CISRNADelay*CISnRNA5/16
   d/dt CIS = -CIS*CISTurn + CISEqc*CISRNA*CISTurn + CISEqcOE*CISTurn*CISoe
   d/dt SOCS3nRNA1 = -SOCS3RNADelay*SOCS3nRNA1 + SOCS3RNAEqc*SOCS3RNATurn*npSTAT5*(noActD_si_input + 1)
   d/dt SOCS3nRNA2 = SOCS3RNADelay*SOCS3nRNA1 - SOCS3RNADelay*SOCS3nRNA2
   d/dt SOCS3nRNA3 = SOCS3RNADelay*SOCS3nRNA2 - SOCS3RNADelay*SOCS3nRNA3
   d/dt SOCS3nRNA4 = SOCS3RNADelay*SOCS3nRNA3 - SOCS3RNADelay*SOCS3nRNA4
   d/dt SOCS3nRNA5 = SOCS3RNADelay*SOCS3nRNA4 - SOCS3RNADelay*SOCS3nRNA5
   d/dt SOCS3RNA = -SOCS3RNA*SOCS3RNATurn + 11*SOCS3RNADelay*SOCS3nRNA5/16
   d/dt SOCS3 = -SOCS3*SOCS3Turn + SOCS3Eqc*SOCS3RNA*SOCS3Turn + SOCS3EqcOE*SOCS3Turn*SOCS3oe
   d/dt epo_level_si_input = 0
   d/dt noActD_si_input = 0

Observables
-----------

.. code-block:: text

   [preeq_Long__Long]
   pJAK2_au = 2*scale_pJAK2_long*(EpoRpJAK2 + p12EpoRpJAK2 + p1EpoRpJAK2 + p2EpoRpJAK2)
   pEpoR_au = 16*scale_pEpoR_long*(p12EpoRpJAK2 + p1EpoRpJAK2 + p2EpoRpJAK2)
   CIS_au = CIS*scale_CIS_long
   SOCS3_au = SOCS3*scale_SOCS3_long
   tSTAT5_au = scale_tSTAT5_long*(STAT5 + pSTAT5)
   pSTAT5_au = pSTAT5*scale_pSTAT5_long

   [preeq_Concentrations__Concentrations]
   STAT5_abs = STAT5
   SHP1_abs = SHP1 + SHP1Act
   CIS_abs = CIS
   SOCS3_abs = SOCS3
   pSTAT5B_rel = 100*pSTAT5/(STAT5 + pSTAT5)

   [preeq_RNA__RNA]
   SOCS3RNA_foldA = SOCS3RNA*scale_SOCS3RNA_foldA + 1
   SOCS3RNA_foldB = SOCS3RNA*scale_SOCS3RNA_foldB + 1
   SOCS3RNA_foldC = SOCS3RNA*scale_SOCS3RNA_foldC + 1
   CISRNA_foldA = CISRNA*scale_CISRNA_foldA + 1
   CISRNA_foldB = CISRNA*scale_CISRNA_foldB + 1
   CISRNA_foldC = CISRNA*scale_CISRNA_foldC + 1

   [preeq_ActD_0__ActD_0, preeq_ActD_1__ActD_1]
   pJAK2_au = 2*scale_pJAK2_actd*(EpoRpJAK2 + p12EpoRpJAK2 + p1EpoRpJAK2 + p2EpoRpJAK2)
   pEpoR_au = 16*scale_pEpoR_actd*(p12EpoRpJAK2 + p1EpoRpJAK2 + p2EpoRpJAK2)
   tSTAT5_au = scale_tSTAT5_actd*(STAT5 + pSTAT5)
   pSTAT5_au = pSTAT5*scale_pSTAT5_actd
   CIS_au = CIS*scale_CIS_actd

   [preeq_Fine__Fine]
   pJAK2_au = 2*scale_pJAK2_fine*(EpoRpJAK2 + p12EpoRpJAK2 + p1EpoRpJAK2 + p2EpoRpJAK2)
   pEpoR_au = 16*scale_pEpoR_fine*(p12EpoRpJAK2 + p1EpoRpJAK2 + p2EpoRpJAK2)

   [preeq_CISoe_0__CISoe_0, preeq_CISoe_1__CISoe_1]
   pJAK2_au = 2*scale_pJAK2_cisoe*(EpoRpJAK2 + p12EpoRpJAK2 + p1EpoRpJAK2 + p2EpoRpJAK2)
   pEpoR_au = 16*scale_pEpoR_cisoe*(p12EpoRpJAK2 + p1EpoRpJAK2 + p2EpoRpJAK2)
   CIS_au = CIS*scale_CIS_cisoe
   SOCS3_au = SOCS3*scale_SOCS3_cisoe
   pSTAT5_au = pSTAT5*scale_pSTAT5_cisoe

   [preeq_CISoe_pEpoR_0__CISoe_pEpoR_0, preeq_CISoe_pEpoR_1__CISoe_pEpoR_1]
   pEpoR_au = 16*scale_pEpoR_cisoe_pepor*(p12EpoRpJAK2 + p1EpoRpJAK2 + p2EpoRpJAK2)

   [preeq_SOCS3oe_0__SOCS3oe_0, preeq_SOCS3oe_1__SOCS3oe_1]
   pJAK2_au = 2*scale_pJAK2_socs3oe*(EpoRpJAK2 + p12EpoRpJAK2 + p1EpoRpJAK2 + p2EpoRpJAK2)
   pEpoR_au = 16*scale_pEpoR_socs3oe*(p12EpoRpJAK2 + p1EpoRpJAK2 + p2EpoRpJAK2)
   CIS_au = CIS*scale_CIS_socs3oe
   SOCS3_au = SOCS3*scale_SOCS3_socs3oe
   pSTAT5_au = pSTAT5*scale_pSTAT5_socs3oe

   [preeq_SHP1oe_0__SHP1oe_0, preeq_SHP1oe_1__SHP1oe_1]
   pJAK2_au = 2*scale_pJAK2_shp1oe*(EpoRpJAK2 + p12EpoRpJAK2 + p1EpoRpJAK2 + p2EpoRpJAK2)
   pEpoR_au = 16*scale_pEpoR_shp1oe*(p12EpoRpJAK2 + p1EpoRpJAK2 + p2EpoRpJAK2)
   CIS_au = CIS*scale_CIS_shp1oe
   tSTAT5_au = scale_tSTAT5_shp1oe*(STAT5 + pSTAT5)
   pSTAT5_au = pSTAT5*scale_pSTAT5_shp1oe
   tSHP1_au = scale_SHP1_shp1oe*(SHP1 + SHP1Act)

   [preeq_DoseResp_7min_2_5e_05__DoseResp_7min_2_5e_05, preeq_DoseResp_7min_2_5e_06__DoseResp_7min_2_5e_06, preeq_DoseResp_7min_2_5e_07__DoseResp_7min_2_5e_07, preeq_DoseResp_7min_2_5e_08__DoseResp_7min_2_5e_08, preeq_DoseResp_7min_2_5e_09__DoseResp_7min_2_5e_09]
   pJAK2_au = 2*scale_pJAK2_dr7*(EpoRpJAK2 + p12EpoRpJAK2 + p1EpoRpJAK2 + p2EpoRpJAK2)
   pEpoR_au = 16*scale_pEpoR_dr7*(p12EpoRpJAK2 + p1EpoRpJAK2 + p2EpoRpJAK2)

   [preeq_DoseResp_30min_1_25e_06__DoseResp_30min_1_25e_06, preeq_DoseResp_30min_1_25e_07__DoseResp_30min_1_25e_07, preeq_DoseResp_30min_2_5e_06__DoseResp_30min_2_5e_06, preeq_DoseResp_30min_2_5e_07__DoseResp_30min_2_5e_07, preeq_DoseResp_30min_2_5e_08__DoseResp_30min_2_5e_08, preeq_DoseResp_30min_2_5e_09__DoseResp_30min_2_5e_09]
   pJAK2_au = 2*scale_pJAK2_dr30*(EpoRpJAK2 + p12EpoRpJAK2 + p1EpoRpJAK2 + p2EpoRpJAK2)
   pEpoR_au = 16*scale_pEpoR_dr30*(p12EpoRpJAK2 + p1EpoRpJAK2 + p2EpoRpJAK2)

   [preeq_DoseResp_pSTAT5_10min_fine_1_25e_07__DoseResp_pSTAT5_10min_fine_1_25e_07, preeq_DoseResp_pSTAT5_10min_fine_1_25e_08__DoseResp_pSTAT5_10min_fine_1_25e_08, preeq_DoseResp_pSTAT5_10min_fine_2_5e_06__DoseResp_pSTAT5_10min_fine_2_5e_06, preeq_DoseResp_pSTAT5_10min_fine_2_5e_07__DoseResp_pSTAT5_10min_fine_2_5e_07, preeq_DoseResp_pSTAT5_10min_fine_2_5e_08__DoseResp_pSTAT5_10min_fine_2_5e_08, preeq_DoseResp_pSTAT5_10min_fine_2_5e_09__DoseResp_pSTAT5_10min_fine_2_5e_09]
   pSTAT5_au = pSTAT5*scale_pSTAT5_dr10

   [preeq_DoseResp_CIS_90min_1_25e_07__DoseResp_CIS_90min_1_25e_07, preeq_DoseResp_CIS_90min_2_5e_06__DoseResp_CIS_90min_2_5e_06, preeq_DoseResp_CIS_90min_2_5e_07__DoseResp_CIS_90min_2_5e_07, preeq_DoseResp_CIS_90min_2_5e_08__DoseResp_CIS_90min_2_5e_08, preeq_DoseResp_CIS_90min_2_5e_09__DoseResp_CIS_90min_2_5e_09]
   CIS_au1 = CIS*scale1_CIS_dr90
   CIS_au2 = CIS*scale2_CIS_dr90

Conserved totals
----------------

.. code-block:: text

   total1 = EpoRJAK2 + EpoRpJAK2 + p12EpoRpJAK2 + p1EpoRpJAK2 + p2EpoRpJAK2
   total2 = SHP1 + SHP1Act
   total3 = 16*STAT5 + 11*npSTAT5 + 16*pSTAT5

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state, one named like a conserved total
the value of the total; any other entry replaces a symbol of the equations.

.. code-block:: text

   total1 = init_EpoRJAK2
   total3 = 16*init_STAT5
   epo_level_si_input = 0
   noActD_si_input = 0

   [preeq_Long__Long, preeq_Concentrations__Concentrations, preeq_RNA__RNA, preeq_ActD_0__ActD_0, preeq_ActD_1__ActD_1, preeq_Fine__Fine, preeq_CISoe_0__CISoe_0, preeq_CISoe_pEpoR_0__CISoe_pEpoR_0, preeq_SOCS3oe_0__SOCS3oe_0, preeq_SHP1oe_0__SHP1oe_0, preeq_DoseResp_7min_2_5e_05__DoseResp_7min_2_5e_05, preeq_DoseResp_7min_2_5e_06__DoseResp_7min_2_5e_06, preeq_DoseResp_7min_2_5e_07__DoseResp_7min_2_5e_07, preeq_DoseResp_7min_2_5e_08__DoseResp_7min_2_5e_08, preeq_DoseResp_7min_2_5e_09__DoseResp_7min_2_5e_09, preeq_DoseResp_30min_1_25e_06__DoseResp_30min_1_25e_06, preeq_DoseResp_30min_1_25e_07__DoseResp_30min_1_25e_07, preeq_DoseResp_30min_2_5e_06__DoseResp_30min_2_5e_06, preeq_DoseResp_30min_2_5e_07__DoseResp_30min_2_5e_07, preeq_DoseResp_30min_2_5e_08__DoseResp_30min_2_5e_08, preeq_DoseResp_30min_2_5e_09__DoseResp_30min_2_5e_09, preeq_DoseResp_pSTAT5_10min_fine_1_25e_07__DoseResp_pSTAT5_10min_fine_1_25e_07, preeq_DoseResp_pSTAT5_10min_fine_1_25e_08__DoseResp_pSTAT5_10min_fine_1_25e_08, preeq_DoseResp_pSTAT5_10min_fine_2_5e_06__DoseResp_pSTAT5_10min_fine_2_5e_06, preeq_DoseResp_pSTAT5_10min_fine_2_5e_07__DoseResp_pSTAT5_10min_fine_2_5e_07, preeq_DoseResp_pSTAT5_10min_fine_2_5e_08__DoseResp_pSTAT5_10min_fine_2_5e_08, preeq_DoseResp_pSTAT5_10min_fine_2_5e_09__DoseResp_pSTAT5_10min_fine_2_5e_09, preeq_DoseResp_CIS_90min_1_25e_07__DoseResp_CIS_90min_1_25e_07, preeq_DoseResp_CIS_90min_2_5e_06__DoseResp_CIS_90min_2_5e_06, preeq_DoseResp_CIS_90min_2_5e_07__DoseResp_CIS_90min_2_5e_07, preeq_DoseResp_CIS_90min_2_5e_08__DoseResp_CIS_90min_2_5e_08, preeq_DoseResp_CIS_90min_2_5e_09__DoseResp_CIS_90min_2_5e_09]
   CISoe = 0
   SOCS3oe = 0
   total2 = init_SHP1

   [preeq_CISoe_1__CISoe_1, preeq_CISoe_pEpoR_1__CISoe_pEpoR_1]
   CISoe = 1
   SOCS3oe = 0
   total2 = init_SHP1

   [preeq_SOCS3oe_1__SOCS3oe_1]
   CISoe = 0
   SOCS3oe = 1
   total2 = init_SHP1

   [preeq_SHP1oe_1__SHP1oe_1]
   CISoe = 0
   SOCS3oe = 0
   total2 = init_SHP1*(SHP1ProOE + 1)

Conditions
----------

.. code-block:: text

   preeq_Long__Long
   preeq_Concentrations__Concentrations
   preeq_RNA__RNA
   preeq_ActD_0__ActD_0
   preeq_ActD_1__ActD_1
   preeq_Fine__Fine
   preeq_CISoe_0__CISoe_0
   preeq_CISoe_1__CISoe_1
   preeq_CISoe_pEpoR_0__CISoe_pEpoR_0
   preeq_CISoe_pEpoR_1__CISoe_pEpoR_1
   preeq_SOCS3oe_0__SOCS3oe_0
   preeq_SOCS3oe_1__SOCS3oe_1
   preeq_SHP1oe_0__SHP1oe_0
   preeq_SHP1oe_1__SHP1oe_1
   preeq_DoseResp_7min_2_5e_05__DoseResp_7min_2_5e_05
   preeq_DoseResp_7min_2_5e_06__DoseResp_7min_2_5e_06
   preeq_DoseResp_7min_2_5e_07__DoseResp_7min_2_5e_07
   preeq_DoseResp_7min_2_5e_08__DoseResp_7min_2_5e_08
   preeq_DoseResp_7min_2_5e_09__DoseResp_7min_2_5e_09
   preeq_DoseResp_30min_1_25e_06__DoseResp_30min_1_25e_06
   preeq_DoseResp_30min_1_25e_07__DoseResp_30min_1_25e_07
   preeq_DoseResp_30min_2_5e_06__DoseResp_30min_2_5e_06
   preeq_DoseResp_30min_2_5e_07__DoseResp_30min_2_5e_07
   preeq_DoseResp_30min_2_5e_08__DoseResp_30min_2_5e_08
   preeq_DoseResp_30min_2_5e_09__DoseResp_30min_2_5e_09
   preeq_DoseResp_pSTAT5_10min_fine_1_25e_07__DoseResp_pSTAT5_10min_fine_1_25e_07
   preeq_DoseResp_pSTAT5_10min_fine_1_25e_08__DoseResp_pSTAT5_10min_fine_1_25e_08
   preeq_DoseResp_pSTAT5_10min_fine_2_5e_06__DoseResp_pSTAT5_10min_fine_2_5e_06
   preeq_DoseResp_pSTAT5_10min_fine_2_5e_07__DoseResp_pSTAT5_10min_fine_2_5e_07
   preeq_DoseResp_pSTAT5_10min_fine_2_5e_08__DoseResp_pSTAT5_10min_fine_2_5e_08
   preeq_DoseResp_pSTAT5_10min_fine_2_5e_09__DoseResp_pSTAT5_10min_fine_2_5e_09
   preeq_DoseResp_CIS_90min_1_25e_07__DoseResp_CIS_90min_1_25e_07
   preeq_DoseResp_CIS_90min_2_5e_06__DoseResp_CIS_90min_2_5e_06
   preeq_DoseResp_CIS_90min_2_5e_07__DoseResp_CIS_90min_2_5e_07
   preeq_DoseResp_CIS_90min_2_5e_08__DoseResp_CIS_90min_2_5e_08
   preeq_DoseResp_CIS_90min_2_5e_09__DoseResp_CIS_90min_2_5e_09

Events
------

.. code-block:: text

   t = 0: EpoRJAK2_CIS = 0   [preeq_Long__Long]
   t = 0: epo_level_si_input = 1/8000000   [preeq_Long__Long]
   t = 0: noActD_si_input = 0   [preeq_Long__Long]
   t = 0: EpoRJAK2_CIS = 0   [preeq_Concentrations__Concentrations]
   t = 0: epo_level_si_input = 1/8000000   [preeq_Concentrations__Concentrations]
   t = 0: noActD_si_input = 0   [preeq_Concentrations__Concentrations]
   t = 0: EpoRJAK2_CIS = 0   [preeq_RNA__RNA]
   t = 0: epo_level_si_input = 1/8000000   [preeq_RNA__RNA]
   t = 0: noActD_si_input = 0   [preeq_RNA__RNA]
   t = 0: EpoRJAK2_CIS = 0   [preeq_ActD_0__ActD_0]
   t = 0: epo_level_si_input = 1/8000000   [preeq_ActD_0__ActD_0]
   t = 0: noActD_si_input = 0   [preeq_ActD_0__ActD_0]
   t = 0: EpoRJAK2_CIS = 0   [preeq_ActD_1__ActD_1]
   t = 0: epo_level_si_input = 1/8000000   [preeq_ActD_1__ActD_1]
   t = 0: noActD_si_input = -1   [preeq_ActD_1__ActD_1]
   t = 0: EpoRJAK2_CIS = 0   [preeq_Fine__Fine]
   t = 0: epo_level_si_input = 1/800000   [preeq_Fine__Fine]
   t = 0: noActD_si_input = 0   [preeq_Fine__Fine]
   t = 0: EpoRJAK2_CIS = 0   [preeq_CISoe_0__CISoe_0]
   t = 0: epo_level_si_input = 1/8000000   [preeq_CISoe_0__CISoe_0]
   t = 0: noActD_si_input = 0   [preeq_CISoe_0__CISoe_0]
   t = 0: EpoRJAK2_CIS = 1   [preeq_CISoe_1__CISoe_1]
   t = 0: epo_level_si_input = 1/8000000   [preeq_CISoe_1__CISoe_1]
   t = 0: noActD_si_input = 0   [preeq_CISoe_1__CISoe_1]
   t = 0: EpoRJAK2_CIS = 0   [preeq_CISoe_pEpoR_0__CISoe_pEpoR_0]
   t = 0: epo_level_si_input = 1/8000000   [preeq_CISoe_pEpoR_0__CISoe_pEpoR_0]
   t = 0: noActD_si_input = 0   [preeq_CISoe_pEpoR_0__CISoe_pEpoR_0]
   t = 0: EpoRJAK2_CIS = 1   [preeq_CISoe_pEpoR_1__CISoe_pEpoR_1]
   t = 0: epo_level_si_input = 1/8000000   [preeq_CISoe_pEpoR_1__CISoe_pEpoR_1]
   t = 0: noActD_si_input = 0   [preeq_CISoe_pEpoR_1__CISoe_pEpoR_1]
   t = 0: EpoRJAK2_CIS = 0   [preeq_SOCS3oe_0__SOCS3oe_0]
   t = 0: epo_level_si_input = 1/8000000   [preeq_SOCS3oe_0__SOCS3oe_0]
   t = 0: noActD_si_input = 0   [preeq_SOCS3oe_0__SOCS3oe_0]
   t = 0: EpoRJAK2_CIS = 0   [preeq_SOCS3oe_1__SOCS3oe_1]
   t = 0: epo_level_si_input = 1/8000000   [preeq_SOCS3oe_1__SOCS3oe_1]
   t = 0: noActD_si_input = 0   [preeq_SOCS3oe_1__SOCS3oe_1]
   t = 0: EpoRJAK2_CIS = 0   [preeq_SHP1oe_0__SHP1oe_0]
   t = 0: epo_level_si_input = 1/8000000   [preeq_SHP1oe_0__SHP1oe_0]
   t = 0: noActD_si_input = 0   [preeq_SHP1oe_0__SHP1oe_0]
   t = 0: EpoRJAK2_CIS = 0   [preeq_SHP1oe_1__SHP1oe_1]
   t = 0: epo_level_si_input = 1/8000000   [preeq_SHP1oe_1__SHP1oe_1]
   t = 0: noActD_si_input = 0   [preeq_SHP1oe_1__SHP1oe_1]
   t = 0: EpoRJAK2_CIS = 0   [preeq_DoseResp_7min_2_5e_05__DoseResp_7min_2_5e_05]
   t = 0: epo_level_si_input = 1/40000   [preeq_DoseResp_7min_2_5e_05__DoseResp_7min_2_5e_05]
   t = 0: noActD_si_input = 0   [preeq_DoseResp_7min_2_5e_05__DoseResp_7min_2_5e_05]
   t = 0: EpoRJAK2_CIS = 0   [preeq_DoseResp_7min_2_5e_06__DoseResp_7min_2_5e_06]
   t = 0: epo_level_si_input = 1/400000   [preeq_DoseResp_7min_2_5e_06__DoseResp_7min_2_5e_06]
   t = 0: noActD_si_input = 0   [preeq_DoseResp_7min_2_5e_06__DoseResp_7min_2_5e_06]
   t = 0: EpoRJAK2_CIS = 0   [preeq_DoseResp_7min_2_5e_07__DoseResp_7min_2_5e_07]
   t = 0: epo_level_si_input = 1/4000000   [preeq_DoseResp_7min_2_5e_07__DoseResp_7min_2_5e_07]
   t = 0: noActD_si_input = 0   [preeq_DoseResp_7min_2_5e_07__DoseResp_7min_2_5e_07]
   t = 0: EpoRJAK2_CIS = 0   [preeq_DoseResp_7min_2_5e_08__DoseResp_7min_2_5e_08]
   t = 0: epo_level_si_input = 1/40000000   [preeq_DoseResp_7min_2_5e_08__DoseResp_7min_2_5e_08]
   t = 0: noActD_si_input = 0   [preeq_DoseResp_7min_2_5e_08__DoseResp_7min_2_5e_08]
   t = 0: EpoRJAK2_CIS = 0   [preeq_DoseResp_7min_2_5e_09__DoseResp_7min_2_5e_09]
   t = 0: epo_level_si_input = 1/400000000   [preeq_DoseResp_7min_2_5e_09__DoseResp_7min_2_5e_09]
   t = 0: noActD_si_input = 0   [preeq_DoseResp_7min_2_5e_09__DoseResp_7min_2_5e_09]
   t = 0: EpoRJAK2_CIS = 0   [preeq_DoseResp_30min_1_25e_06__DoseResp_30min_1_25e_06]
   t = 0: epo_level_si_input = 1/800000   [preeq_DoseResp_30min_1_25e_06__DoseResp_30min_1_25e_06]
   t = 0: noActD_si_input = 0   [preeq_DoseResp_30min_1_25e_06__DoseResp_30min_1_25e_06]
   t = 0: EpoRJAK2_CIS = 0   [preeq_DoseResp_30min_1_25e_07__DoseResp_30min_1_25e_07]
   t = 0: epo_level_si_input = 1/8000000   [preeq_DoseResp_30min_1_25e_07__DoseResp_30min_1_25e_07]
   t = 0: noActD_si_input = 0   [preeq_DoseResp_30min_1_25e_07__DoseResp_30min_1_25e_07]
   t = 0: EpoRJAK2_CIS = 0   [preeq_DoseResp_30min_2_5e_06__DoseResp_30min_2_5e_06]
   t = 0: epo_level_si_input = 1/400000   [preeq_DoseResp_30min_2_5e_06__DoseResp_30min_2_5e_06]
   t = 0: noActD_si_input = 0   [preeq_DoseResp_30min_2_5e_06__DoseResp_30min_2_5e_06]
   t = 0: EpoRJAK2_CIS = 0   [preeq_DoseResp_30min_2_5e_07__DoseResp_30min_2_5e_07]
   t = 0: epo_level_si_input = 1/4000000   [preeq_DoseResp_30min_2_5e_07__DoseResp_30min_2_5e_07]
   t = 0: noActD_si_input = 0   [preeq_DoseResp_30min_2_5e_07__DoseResp_30min_2_5e_07]
   t = 0: EpoRJAK2_CIS = 0   [preeq_DoseResp_30min_2_5e_08__DoseResp_30min_2_5e_08]
   t = 0: epo_level_si_input = 1/40000000   [preeq_DoseResp_30min_2_5e_08__DoseResp_30min_2_5e_08]
   t = 0: noActD_si_input = 0   [preeq_DoseResp_30min_2_5e_08__DoseResp_30min_2_5e_08]
   t = 0: EpoRJAK2_CIS = 0   [preeq_DoseResp_30min_2_5e_09__DoseResp_30min_2_5e_09]
   t = 0: epo_level_si_input = 1/400000000   [preeq_DoseResp_30min_2_5e_09__DoseResp_30min_2_5e_09]
   t = 0: noActD_si_input = 0   [preeq_DoseResp_30min_2_5e_09__DoseResp_30min_2_5e_09]
   t = 0: EpoRJAK2_CIS = 0   [preeq_DoseResp_pSTAT5_10min_fine_1_25e_07__DoseResp_pSTAT5_10min_fine_1_25e_07]
   t = 0: epo_level_si_input = 1/8000000   [preeq_DoseResp_pSTAT5_10min_fine_1_25e_07__DoseResp_pSTAT5_10min_fine_1_25e_07]
   t = 0: noActD_si_input = 0   [preeq_DoseResp_pSTAT5_10min_fine_1_25e_07__DoseResp_pSTAT5_10min_fine_1_25e_07]
   t = 0: EpoRJAK2_CIS = 0   [preeq_DoseResp_pSTAT5_10min_fine_1_25e_08__DoseResp_pSTAT5_10min_fine_1_25e_08]
   t = 0: epo_level_si_input = 1/80000000   [preeq_DoseResp_pSTAT5_10min_fine_1_25e_08__DoseResp_pSTAT5_10min_fine_1_25e_08]
   t = 0: noActD_si_input = 0   [preeq_DoseResp_pSTAT5_10min_fine_1_25e_08__DoseResp_pSTAT5_10min_fine_1_25e_08]
   t = 0: EpoRJAK2_CIS = 0   [preeq_DoseResp_pSTAT5_10min_fine_2_5e_06__DoseResp_pSTAT5_10min_fine_2_5e_06]
   t = 0: epo_level_si_input = 1/400000   [preeq_DoseResp_pSTAT5_10min_fine_2_5e_06__DoseResp_pSTAT5_10min_fine_2_5e_06]
   t = 0: noActD_si_input = 0   [preeq_DoseResp_pSTAT5_10min_fine_2_5e_06__DoseResp_pSTAT5_10min_fine_2_5e_06]
   t = 0: EpoRJAK2_CIS = 0   [preeq_DoseResp_pSTAT5_10min_fine_2_5e_07__DoseResp_pSTAT5_10min_fine_2_5e_07]
   t = 0: epo_level_si_input = 1/4000000   [preeq_DoseResp_pSTAT5_10min_fine_2_5e_07__DoseResp_pSTAT5_10min_fine_2_5e_07]
   t = 0: noActD_si_input = 0   [preeq_DoseResp_pSTAT5_10min_fine_2_5e_07__DoseResp_pSTAT5_10min_fine_2_5e_07]
   t = 0: EpoRJAK2_CIS = 0   [preeq_DoseResp_pSTAT5_10min_fine_2_5e_08__DoseResp_pSTAT5_10min_fine_2_5e_08]
   t = 0: epo_level_si_input = 1/40000000   [preeq_DoseResp_pSTAT5_10min_fine_2_5e_08__DoseResp_pSTAT5_10min_fine_2_5e_08]
   t = 0: noActD_si_input = 0   [preeq_DoseResp_pSTAT5_10min_fine_2_5e_08__DoseResp_pSTAT5_10min_fine_2_5e_08]
   t = 0: EpoRJAK2_CIS = 0   [preeq_DoseResp_pSTAT5_10min_fine_2_5e_09__DoseResp_pSTAT5_10min_fine_2_5e_09]
   t = 0: epo_level_si_input = 1/400000000   [preeq_DoseResp_pSTAT5_10min_fine_2_5e_09__DoseResp_pSTAT5_10min_fine_2_5e_09]
   t = 0: noActD_si_input = 0   [preeq_DoseResp_pSTAT5_10min_fine_2_5e_09__DoseResp_pSTAT5_10min_fine_2_5e_09]
   t = 0: EpoRJAK2_CIS = 0   [preeq_DoseResp_CIS_90min_1_25e_07__DoseResp_CIS_90min_1_25e_07]
   t = 0: epo_level_si_input = 1/8000000   [preeq_DoseResp_CIS_90min_1_25e_07__DoseResp_CIS_90min_1_25e_07]
   t = 0: noActD_si_input = 0   [preeq_DoseResp_CIS_90min_1_25e_07__DoseResp_CIS_90min_1_25e_07]
   t = 0: EpoRJAK2_CIS = 0   [preeq_DoseResp_CIS_90min_2_5e_06__DoseResp_CIS_90min_2_5e_06]
   t = 0: epo_level_si_input = 1/400000   [preeq_DoseResp_CIS_90min_2_5e_06__DoseResp_CIS_90min_2_5e_06]
   t = 0: noActD_si_input = 0   [preeq_DoseResp_CIS_90min_2_5e_06__DoseResp_CIS_90min_2_5e_06]
   t = 0: EpoRJAK2_CIS = 0   [preeq_DoseResp_CIS_90min_2_5e_07__DoseResp_CIS_90min_2_5e_07]
   t = 0: epo_level_si_input = 1/4000000   [preeq_DoseResp_CIS_90min_2_5e_07__DoseResp_CIS_90min_2_5e_07]
   t = 0: noActD_si_input = 0   [preeq_DoseResp_CIS_90min_2_5e_07__DoseResp_CIS_90min_2_5e_07]
   t = 0: EpoRJAK2_CIS = 0   [preeq_DoseResp_CIS_90min_2_5e_08__DoseResp_CIS_90min_2_5e_08]
   t = 0: epo_level_si_input = 1/40000000   [preeq_DoseResp_CIS_90min_2_5e_08__DoseResp_CIS_90min_2_5e_08]
   t = 0: noActD_si_input = 0   [preeq_DoseResp_CIS_90min_2_5e_08__DoseResp_CIS_90min_2_5e_08]
   t = 0: EpoRJAK2_CIS = 0   [preeq_DoseResp_CIS_90min_2_5e_09__DoseResp_CIS_90min_2_5e_09]
   t = 0: epo_level_si_input = 1/400000000   [preeq_DoseResp_CIS_90min_2_5e_09__DoseResp_CIS_90min_2_5e_09]
   t = 0: noActD_si_input = 0   [preeq_DoseResp_CIS_90min_2_5e_09__DoseResp_CIS_90min_2_5e_09]

Settings
--------

Input states
   ``epo_level_si_input, noActD_si_input``
Start
   at rest (``equilibrate``)
Totals
   one species per conserved total eliminated (``reduce_cq``)
