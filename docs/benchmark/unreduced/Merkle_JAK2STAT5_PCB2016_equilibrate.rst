:orphan:

Merkle_JAK2STAT5_PCB2016_equilibrate
====================================

:doc:`Benchmark <../../benchmark>`, PEtab, before reduction

:download:`PEtab problem <../files/unreduced_Merkle_JAK2STAT5_PCB2016_equilibrate.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("unreduced_Merkle_JAK2STAT5_PCB2016_equilibrate/Merkle_JAK2STAT5_PCB2016_equilibrate.yaml")
   res = si.detect(m, reconstruct=True)
   print(res)
   if not res.identifiable:
       print(res.reduce())

The download does not contain the measured values: placeholders stand in for them, which the
structural analysis does not read.

Changes to the published model
------------------------------

.. list-table::
   :header-rows: 1
   :widths: 40 30 30

   * - Parameter
     - Published
     - Here
   * - Relto\_CFUE\_\* (ratios between the cell types)
     - many set to 1 by an L1 selection
     - estimated, one per kinetic parameter and for init\_PTP and init\_STAT5
   * - CISHRNAeqm, SOCS3RNAeqm
     - fixed at 1
     - estimated
   * - CISHRNAbasal, CISeqm, CISinh, SOCS3RNAbasal, SOCS3eqm, SOCS3inh
     - scaled by the equilibrium constants
     - estimated without the scaling
   * - JAK2EPORdeactPTP, PTPactEPOR, STAT5actEPOR, STAT5actJAK2
     - divided by initial amounts
     - estimated without the scaling
   * - scale\_\*
     - divided by totals and equilibrium constants
     - estimated without the scaling
   * - scale\_SOCS3\_ib\_10
     - equal to offset\_SOCS3\_ib\_10
     - estimated separately
   * - JAK2actBasal, Relto\_CFUE\_JAK2actBasal
     - not in the model
     - basal activation of JAK2 without Epo, estimated
   * - offsets of the observables
     - estimated
     - removed

In the model a parameter that differs between conditions has the suffix ``_outer``.

Result
------

Open: rank verified. The resting balances have several interior solutions modulo the primes.
The rank is that of the solution taken, and it is not shown that the preequilibration reaches a
solution of this rank. No cap is involved.

.. code-block:: text

   Result:  rank 129 / 139  |  10 non-identifiable directions
            The rank is verified, not proven: proven symmetries, on the resting
            branch taken; the branch the preequilibration reaches is not shown to
            have this rank (resting states CIS, CISHRNA, CISHnRNA1, CISHnRNA2,
            CISHnRNA3, CISHnRNA4, CISHnRNA5, EpoRpJAK2, PTPAct, SOCS3, SOCS3RNA,
            SOCS3nRNA1, SOCS3nRNA2, SOCS3nRNA3, SOCS3nRNA4, SOCS3nRNA5, STAT5,
            npSTAT5, pEpoRpJAK2, pSTAT5: several interior roots modulo p, the
            first is taken; the factor over Q is not determined).

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁   (exact)
          ξ(PTPactEPOR_outer)     :  + PTPactEPOR_outer
          ξ(STAT5actEPOR_outer)   :  + 2*STAT5actEPOR_outer
          ξ(STAT5actJAK2_outer)   :  + STAT5actJAK2_outer
          ξ(init_EpoRJAK2)        :  - init_EpoRJAK2
          ξ(init_EpoRJAK2_H838)   :  - init_EpoRJAK2_H838
          ξ(scale_pEpoR_actd)     :  + scale_pEpoR_actd
          ξ(scale_pEpoR_dr30)     :  + scale_pEpoR_dr30
          ξ(scale_pEpoR_dr7)      :  + scale_pEpoR_dr7
          ξ(scale_pEpoR_fine)     :  + scale_pEpoR_fine
          ξ(scale_pEpoR_ib_1)     :  + scale_pEpoR_ib_1
          ξ(scale_pEpoR_ib_11)    :  + scale_pEpoR_ib_11
          ξ(scale_pEpoR_ib_12)    :  + scale_pEpoR_ib_12
          ξ(scale_pEpoR_ib_2)     :  + scale_pEpoR_ib_2
          ξ(scale_pEpoR_ib_5)     :  + scale_pEpoR_ib_5
          ξ(scale_pEpoR_ib_6)     :  + scale_pEpoR_ib_6
          ξ(scale_pEpoR_ib_7)     :  + scale_pEpoR_ib_7
          ξ(scale_pEpoR_ib_cera1) :  + scale_pEpoR_ib_cera1
          ξ(scale_pEpoR_ib_cera2) :  + scale_pEpoR_ib_cera2
          ξ(scale_pEpoR_long)     :  + scale_pEpoR_long
          ξ(scale_pEpoR_shp1oe)   :  + scale_pEpoR_shp1oe
          ξ(scale_pEpoR_socs3oe)  :  + scale_pEpoR_socs3oe
          ξ(scale_pJAK2_actd)     :  + scale_pJAK2_actd
          ξ(scale_pJAK2_dr30)     :  + scale_pJAK2_dr30
          ξ(scale_pJAK2_dr7)      :  + scale_pJAK2_dr7
          ξ(scale_pJAK2_fine)     :  + scale_pJAK2_fine
          ξ(scale_pJAK2_ib_11)    :  + scale_pJAK2_ib_11
          ξ(scale_pJAK2_ib_12)    :  + scale_pJAK2_ib_12
          ξ(scale_pJAK2_ib_2)     :  + scale_pJAK2_ib_2
          ξ(scale_pJAK2_ib_3)     :  + scale_pJAK2_ib_3
          ξ(scale_pJAK2_ib_5)     :  + scale_pJAK2_ib_5
          ξ(scale_pJAK2_ib_7)     :  + scale_pJAK2_ib_7
          ξ(scale_pJAK2_ib_cera1) :  + scale_pJAK2_ib_cera1
          ξ(scale_pJAK2_ib_cera2) :  + scale_pJAK2_ib_cera2
          ξ(scale_pJAK2_long)     :  + scale_pJAK2_long
          ξ(scale_pJAK2_shp1oe)   :  + scale_pJAK2_shp1oe
          ξ(scale_pJAK2_socs3oe)  :  + scale_pJAK2_socs3oe
          ξ(scale_tEpoR_ib_12)    :  + scale_tEpoR_ib_12

     X₂   (exact)
          ξ(CISHRNAbasal_outer)      :  + CISHRNAbasal_outer
          ξ(CISHRNAeqm_outer)        :  + CISHRNAeqm_outer
          ξ(CISeqm_outer)            :  - CISeqm_outer
          ξ(scale_CISRNA_H838)       :  - scale_CISRNA_H838
          ξ(scale_CISRNA_foldA)      :  - scale_CISRNA_foldA
          ξ(scale_CISRNA_foldA_H838) :  - scale_CISRNA_foldA_H838
          ξ(scale_CISRNA_foldB)      :  - scale_CISRNA_foldB
          ξ(scale_CISRNA_foldB_H838) :  - scale_CISRNA_foldB_H838
          ξ(scale_CISRNA_foldC)      :  - scale_CISRNA_foldC
          ξ(scale_CISRNA_foldC_H838) :  - scale_CISRNA_foldC_H838
          ξ(scale_CishRNA_onlyActD)  :  - scale_CishRNA_onlyActD

     X₃   (exact)
          ξ(SOCS3RNAbasal_outer)     :  + SOCS3RNAbasal_outer
          ξ(SOCS3RNAeqm_outer)       :  + SOCS3RNAeqm_outer
          ξ(SOCS3eqm_outer)          :  - SOCS3eqm_outer
          ξ(scale_SOCS3RNA_H838)     :  - scale_SOCS3RNA_H838
          ξ(scale_SOCS3RNA_foldA)    :  - scale_SOCS3RNA_foldA
          ξ(scale_SOCS3RNA_foldB)    :  - scale_SOCS3RNA_foldB
          ξ(scale_SOCS3RNA_foldC)    :  - scale_SOCS3RNA_foldC
          ξ(scale_SOCS3RNA_onlyActD) :  - scale_SOCS3RNA_onlyActD

     X₄   (exact)
          ξ(Relto_CFUE_CISeqm) :  + Relto_CFUE_CISeqm
          ξ(Relto_CFUE_CISinh) :  - Relto_CFUE_CISinh

     X₅   (exact)
          ξ(Relto_CFUE_JAK2EPORdeactPTP) :  + Relto_CFUE_JAK2EPORdeactPTP
          ξ(Relto_CFUE_init_PTP)         :  - Relto_CFUE_init_PTP

     X₆   (exact)
          ξ(Relto_CFUE_PTPactEPOR)   :  + Relto_CFUE_PTPactEPOR
          ξ(Relto_CFUE_STAT5actEPOR) :  + 2*Relto_CFUE_STAT5actEPOR
          ξ(Relto_CFUE_STAT5actJAK2) :  + Relto_CFUE_STAT5actJAK2
          ξ(init_EpoRJAK2_H838)      :  - init_EpoRJAK2_H838
          ξ(scale_pEpoR_ib_1)        :  + scale_pEpoR_ib_1
          ξ(scale_pEpoR_ib_11)       :  + scale_pEpoR_ib_11
          ξ(scale_pEpoR_ib_12)       :  + scale_pEpoR_ib_12
          ξ(scale_pEpoR_ib_2)        :  + scale_pEpoR_ib_2
          ξ(scale_pEpoR_ib_5)        :  + scale_pEpoR_ib_5
          ξ(scale_pEpoR_ib_6)        :  + scale_pEpoR_ib_6
          ξ(scale_pEpoR_ib_7)        :  + scale_pEpoR_ib_7
          ξ(scale_pEpoR_ib_cera1)    :  + scale_pEpoR_ib_cera1
          ξ(scale_pEpoR_ib_cera2)    :  + scale_pEpoR_ib_cera2
          ξ(scale_pJAK2_ib_11)       :  + scale_pJAK2_ib_11
          ξ(scale_pJAK2_ib_12)       :  + scale_pJAK2_ib_12
          ξ(scale_pJAK2_ib_2)        :  + scale_pJAK2_ib_2
          ξ(scale_pJAK2_ib_3)        :  + scale_pJAK2_ib_3
          ξ(scale_pJAK2_ib_5)        :  + scale_pJAK2_ib_5
          ξ(scale_pJAK2_ib_7)        :  + scale_pJAK2_ib_7
          ξ(scale_pJAK2_ib_cera1)    :  + scale_pJAK2_ib_cera1
          ξ(scale_pJAK2_ib_cera2)    :  + scale_pJAK2_ib_cera2
          ξ(scale_tEpoR_ib_12)       :  + scale_tEpoR_ib_12

     X₇   (exact)
          ξ(Relto_CFUE_SOCS3eqm) :  + Relto_CFUE_SOCS3eqm
          ξ(Relto_CFUE_SOCS3inh) :  - Relto_CFUE_SOCS3inh
          ξ(scale_SOCS3_ib_10)   :  - scale_SOCS3_ib_10
          ξ(scale_SOCS3_ib_13)   :  - scale_SOCS3_ib_13

     X₈   (exact)
          ξ(CISHRNAbasal_outer)      :  + CISHRNAbasal_outer
          ξ(CISHRNAeqm_outer)        :  + CISHRNAeqm_outer
          ξ(CISeqm_outer)            :  - CISeqm_outer
          ξ(Relto_CFUE_CISHRNAbasal) :  - Relto_CFUE_CISHRNAbasal
          ξ(Relto_CFUE_CISHRNAeqm)   :  - Relto_CFUE_CISHRNAeqm
          ξ(Relto_CFUE_CISeqm)       :  + Relto_CFUE_CISeqm
          ξ(scale_CISRNA_foldA)      :  - scale_CISRNA_foldA
          ξ(scale_CISRNA_foldB)      :  - scale_CISRNA_foldB
          ξ(scale_CISRNA_foldC)      :  - scale_CISRNA_foldC
          ξ(scale_CishRNA_onlyActD)  :  - scale_CishRNA_onlyActD

     X₉   (exact)
          ξ(Relto_CFUE_SOCS3RNAbasal) :  + Relto_CFUE_SOCS3RNAbasal
          ξ(Relto_CFUE_SOCS3RNAeqm)   :  + Relto_CFUE_SOCS3RNAeqm
          ξ(Relto_CFUE_SOCS3eqm)      :  - Relto_CFUE_SOCS3eqm
          ξ(SOCS3RNAbasal_outer)      :  - SOCS3RNAbasal_outer
          ξ(SOCS3RNAeqm_outer)        :  - SOCS3RNAeqm_outer
          ξ(SOCS3eqm_outer)           :  + SOCS3eqm_outer
          ξ(scale_SOCS3RNA_foldA)     :  + scale_SOCS3RNA_foldA
          ξ(scale_SOCS3RNA_foldB)     :  + scale_SOCS3RNA_foldB
          ξ(scale_SOCS3RNA_foldC)     :  + scale_SOCS3RNA_foldC
          ξ(scale_SOCS3RNA_onlyActD)  :  + scale_SOCS3RNA_onlyActD

   Curved:
     X₁₀  (exact)
          ξ(Relto_CFUE_CISHRNAeqm)  :  + Relto_CFUE_CISHRNAeqm
          ξ(Relto_CFUE_SOCS3RNAeqm) :  + Relto_CFUE_SOCS3RNAeqm*Relto_CFUE_SOCS3prom*SOCS3prom_outer
          ξ(Relto_CFUE_init_STAT5)  :  - Relto_CFUE_init_STAT5
          ξ(scale_pSTAT5_ib_1)      :  + scale_pSTAT5_ib_1
          ξ(scale_pSTAT5_ib_3)      :  + scale_pSTAT5_ib_3
          ξ(scale_pSTAT5_ib_4)      :  + scale_pSTAT5_ib_4
          ξ(scale_pSTAT5_ib_5)      :  + scale_pSTAT5_ib_5
          ξ(scale_pSTAT5_ib_6)      :  + scale_pSTAT5_ib_6
          ξ(scale_pSTAT5_ib_8)      :  + scale_pSTAT5_ib_8
          ξ(scale_pSTAT5_ib_9)      :  + scale_pSTAT5_ib_9
          ξ(scale_pSTAT5_ib_cera1)  :  + scale_pSTAT5_ib_cera1
          ξ(scale_pSTAT5_ib_cera2)  :  + scale_pSTAT5_ib_cera2
          ξ(scale_tSTAT5_ib_8)      :  + scale_tSTAT5_ib_8
          ξ(scale_tSTAT5_ib_9)      :  + scale_tSTAT5_ib_9

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 10 of 10 directions.

   Trafo (non-identity entries)
     CISHRNAbasal_outer          = q_1
     CISHRNAeqm_outer            = q_2
     CISeqm_outer                = q_3
     PTPactEPOR_outer            = 1
     Relto_CFUE_CISHRNAbasal     = q_4
     Relto_CFUE_CISHRNAeqm       = 1
     Relto_CFUE_CISeqm           = q_5
     Relto_CFUE_CISinh           = 1
     Relto_CFUE_JAK2EPORdeactPTP = 1
     Relto_CFUE_PTPactEPOR       = 1
     Relto_CFUE_SOCS3RNAbasal    = q_6
     Relto_CFUE_SOCS3RNAeqm      = 1
     Relto_CFUE_SOCS3eqm         = q_7
     Relto_CFUE_SOCS3inh         = 1
     Relto_CFUE_init_STAT5       = q_11
     SOCS3RNAbasal_outer         = q_8
     SOCS3RNAeqm_outer           = q_9
     SOCS3eqm_outer              = q_10
     scale_CISRNA_H838           = 1
     scale_CISRNA_foldA          = q_22
     scale_CISRNA_foldB          = q_23
     scale_CISRNA_foldC          = q_24
     scale_CishRNA_onlyActD      = q_25
     scale_SOCS3RNA_H838         = 1
     scale_SOCS3RNA_foldA        = q_26
     scale_SOCS3RNA_foldB        = q_27
     scale_SOCS3RNA_foldC        = q_28
     scale_SOCS3RNA_onlyActD     = q_29
     scale_pSTAT5_ib_1           = 1
     scale_pSTAT5_ib_3           = q_12
     scale_pSTAT5_ib_4           = q_13
     scale_pSTAT5_ib_5           = q_14
     scale_pSTAT5_ib_6           = q_15
     scale_pSTAT5_ib_8           = q_16
     scale_pSTAT5_ib_9           = q_17
     scale_pSTAT5_ib_cera1       = q_18
     scale_pSTAT5_ib_cera2       = q_19
     scale_tSTAT5_ib_8           = q_20
     scale_tSTAT5_ib_9           = q_21

   Invariants:
     q_1  = CISHRNAbasal_outer*Relto_CFUE_CISHRNAeqm/scale_pSTAT5_ib_1
     q_2  = CISHRNAeqm_outer*Relto_CFUE_CISHRNAeqm/scale_pSTAT5_ib_1
     q_3  = CISeqm_outer*scale_pSTAT5_ib_1/Relto_CFUE_CISHRNAeqm
     q_4  = Relto_CFUE_CISHRNAbasal*scale_pSTAT5_ib_1/Relto_CFUE_CISHRNAeqm
     q_5  = Relto_CFUE_CISHRNAeqm*Relto_CFUE_CISeqm/scale_pSTAT5_ib_1
     q_6  = Relto_CFUE_SOCS3RNAbasal*exp(Relto_CFUE_SOCS3prom*SOCS3prom_outer*log(s
            cale_pSTAT5_ib_1))/Relto_CFUE_SOCS3RNAeqm
     q_7  = Relto_CFUE_SOCS3RNAeqm*Relto_CFUE_SOCS3eqm*exp(-
            Relto_CFUE_SOCS3prom*SOCS3prom_outer*log(scale_pSTAT5_ib_1))
     q_8  = Relto_CFUE_SOCS3RNAeqm*SOCS3RNAbasal_outer*exp(-
            Relto_CFUE_SOCS3prom*SOCS3prom_outer*log(scale_pSTAT5_ib_1))
     q_9  = Relto_CFUE_SOCS3RNAeqm*SOCS3RNAeqm_outer*exp(-
            Relto_CFUE_SOCS3prom*SOCS3prom_outer*log(scale_pSTAT5_ib_1))
     q_10 = SOCS3eqm_outer*exp(Relto_CFUE_SOCS3prom*SOCS3prom_outer*log(scale_pSTAT
            5_ib_1))/Relto_CFUE_SOCS3RNAeqm
     q_11 = Relto_CFUE_init_STAT5*scale_pSTAT5_ib_1
     q_12 = scale_pSTAT5_ib_3/scale_pSTAT5_ib_1
     q_13 = scale_pSTAT5_ib_4/scale_pSTAT5_ib_1
     q_14 = scale_pSTAT5_ib_5/scale_pSTAT5_ib_1
     q_15 = scale_pSTAT5_ib_6/scale_pSTAT5_ib_1
     q_16 = scale_pSTAT5_ib_8/scale_pSTAT5_ib_1
     q_17 = scale_pSTAT5_ib_9/scale_pSTAT5_ib_1
     q_18 = scale_pSTAT5_ib_cera1/scale_pSTAT5_ib_1
     q_19 = scale_pSTAT5_ib_cera2/scale_pSTAT5_ib_1
     q_20 = scale_tSTAT5_ib_8/scale_pSTAT5_ib_1
     q_21 = scale_tSTAT5_ib_9/scale_pSTAT5_ib_1
     q_22 = scale_CISRNA_foldA*scale_pSTAT5_ib_1/Relto_CFUE_CISHRNAeqm
     q_23 = scale_CISRNA_foldB*scale_pSTAT5_ib_1/Relto_CFUE_CISHRNAeqm
     q_24 = scale_CISRNA_foldC*scale_pSTAT5_ib_1/Relto_CFUE_CISHRNAeqm
     q_25 = scale_CishRNA_onlyActD*scale_pSTAT5_ib_1/Relto_CFUE_CISHRNAeqm
     q_26 = scale_SOCS3RNA_foldA*exp(Relto_CFUE_SOCS3prom*SOCS3prom_outer*log(scale
            _pSTAT5_ib_1))/Relto_CFUE_SOCS3RNAeqm
     q_27 = scale_SOCS3RNA_foldB*exp(Relto_CFUE_SOCS3prom*SOCS3prom_outer*log(scale
            _pSTAT5_ib_1))/Relto_CFUE_SOCS3RNAeqm
     q_28 = scale_SOCS3RNA_foldC*exp(Relto_CFUE_SOCS3prom*SOCS3prom_outer*log(scale
            _pSTAT5_ib_1))/Relto_CFUE_SOCS3RNAeqm
     q_29 = scale_SOCS3RNA_onlyActD*exp(Relto_CFUE_SOCS3prom*SOCS3prom_outer*log(sc
            ale_pSTAT5_ib_1))/Relto_CFUE_SOCS3RNAeqm

   Sections:
     {X₁, X₆}       PTPactEPOR_outer = 1, Relto_CFUE_PTPactEPOR = 1
     {X₂}           scale_CISRNA_H838 = 1
     {X₃}           scale_SOCS3RNA_H838 = 1
     {X₄}           Relto_CFUE_CISinh = 1
     {X₅}           Relto_CFUE_JAK2EPORdeactPTP = 1
     {X₇}           Relto_CFUE_SOCS3inh = 1
     {X₁₀, X₈, X₉}  scale_pSTAT5_ib_1 = 1, Relto_CFUE_CISHRNAeqm = 1, Relto_CFUE_SOCS3RNAeqm = 1
     summary(detailed=True) explains each section.

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt EpoRJAK2 = -EpoRJAK2*(JAK2actBasal + JAK2actEPO*epo_level_si_input)/(SOCS3*SOCS3inh + 1) + EpoRpJAK2*JAK2EPORdeactPTP*PTPAct + JAK2EPORdeactPTP*PTPAct*pEpoRpJAK2
   d/dt EpoRpJAK2 = -EPORactJAK2*EpoRpJAK2/(SOCS3*SOCS3inh + 1) + EpoRJAK2*(JAK2actBasal + JAK2actEPO*epo_level_si_input)/(SOCS3*SOCS3inh + 1) - EpoRpJAK2*JAK2EPORdeactPTP*PTPAct
   d/dt pEpoRpJAK2 = EPORactJAK2*EpoRpJAK2/(SOCS3*SOCS3inh + 1) - JAK2EPORdeactPTP*PTPAct*pEpoRpJAK2
   d/dt PTP = -PTP*PTPactEPOR*(EpoRpJAK2 + pEpoRpJAK2) + PTPAct*PTPdeact
   d/dt PTPAct = PTP*PTPactEPOR*(EpoRpJAK2 + pEpoRpJAK2) - PTPAct*PTPdeact
   d/dt STAT5 = -STAT5*STAT5actEPOR*pEpoRpJAK2^2/((CIS*CISinh + 1)*(SOCS3*SOCS3inh + 1)) - STAT5*STAT5actJAK2*(EpoRpJAK2 + pEpoRpJAK2)/(SOCS3*SOCS3inh + 1) + STAT5exp*nSTAT5
   d/dt pSTAT5 = STAT5*STAT5actEPOR*pEpoRpJAK2^2/((CIS*CISinh + 1)*(SOCS3*SOCS3inh + 1)) + STAT5*STAT5actJAK2*(EpoRpJAK2 + pEpoRpJAK2)/(SOCS3*SOCS3inh + 1) - STAT5imp*pSTAT5
   d/dt npSTAT5 = STAT5imp*pSTAT5 - nSTAT5deact*npSTAT5
   d/dt nSTAT5 = -STAT5exp*nSTAT5 + nSTAT5deact*npSTAT5
   d/dt CISHnRNA1 = CISHRNAbasal*(fActD_si_input + 1) - CISHRNAdelay*CISHnRNA1 + CISHRNAeqm*CISHRNAturn*npSTAT5*(fActD_si_input + 1)/vr
   d/dt CISHnRNA2 = CISHRNAdelay*CISHnRNA1 - CISHRNAdelay*CISHnRNA2
   d/dt CISHnRNA3 = CISHRNAdelay*CISHnRNA2 - CISHRNAdelay*CISHnRNA3
   d/dt CISHnRNA4 = CISHRNAdelay*CISHnRNA3 - CISHRNAdelay*CISHnRNA4
   d/dt CISHnRNA5 = CISHRNAdelay*CISHnRNA4 - CISHRNAdelay*CISHnRNA5
   d/dt CISHRNA = -CISHRNA*CISHRNAturn + CISHRNAdelay*CISHnRNA5*vr
   d/dt CIS = -CIS*CISturn + CISHRNA*CISeqm*CISturn
   d/dt SOCS3nRNA1 = SOCS3RNAbasal*(fActD_si_input + 1) - SOCS3RNAdelay*SOCS3nRNA1 + SOCS3RNAeqm*SOCS3RNAturn*(npSTAT5/vr)^SOCS3prom*(fActD_si_input + 1)
   d/dt SOCS3nRNA2 = SOCS3RNAdelay*SOCS3nRNA1 - SOCS3RNAdelay*SOCS3nRNA2
   d/dt SOCS3nRNA3 = SOCS3RNAdelay*SOCS3nRNA2 - SOCS3RNAdelay*SOCS3nRNA3
   d/dt SOCS3nRNA4 = SOCS3RNAdelay*SOCS3nRNA3 - SOCS3RNAdelay*SOCS3nRNA4
   d/dt SOCS3nRNA5 = SOCS3RNAdelay*SOCS3nRNA4 - SOCS3RNAdelay*SOCS3nRNA5
   d/dt SOCS3RNA = -SOCS3RNA*SOCS3RNAturn + SOCS3RNAdelay*SOCS3nRNA5*vr
   d/dt SOCS3 = -SOCS3*SOCS3turn + SOCS3RNA*SOCS3eqm*SOCS3turn + SOCS3eqmOE*SOCS3oe*SOCS3turn
   d/dt epo_level_si_input = 0
   d/dt fActD_si_input = 0

Observables
-----------

.. code-block:: text

   [preeq_CFUE_Long_1__CFUE_Long_1]
   pJAK2_au__CFUE_Long = scale_pJAK2_long*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__CFUE_Long = 16*pEpoRpJAK2*scale_pEpoR_long
   CIS_au__CFUE_Long = CIS*scale_CIS_long
   SOCS3_au__CFUE_Long = SOCS3*scale_SOCS3_long
   tSTAT5_au__CFUE_Long = scale_tSTAT5_long*(STAT5 + pSTAT5)
   pSTAT5_au__CFUE_Long = pSTAT5*scale_pSTAT5_long
   STAT5_abs__CFUE_Concentrations = STAT5
   SHP1_abs__CFUE_Concentrations = PTP + PTPAct
   CIS_abs__CFUE_Concentrations = CIS
   SOCS3_abs__CFUE_Concentrations = SOCS3
   pSTAT5B_rel__CFUE_Concentrations = 100*pSTAT5/(STAT5 + pSTAT5)
   SOCS3RNA_foldA__CFUE_RNA = SOCS3RNA*scale_SOCS3RNA_foldA
   SOCS3RNA_foldB__CFUE_RNA = SOCS3RNA*scale_SOCS3RNA_foldB
   SOCS3RNA_foldC__CFUE_RNA = SOCS3RNA*scale_SOCS3RNA_foldC
   CISHRNA_foldA__CFUE_RNA = CISHRNA*scale_CISRNA_foldA
   CISHRNA_foldB__CFUE_RNA = CISHRNA*scale_CISRNA_foldB
   CISHRNA_foldC__CFUE_RNA = CISHRNA*scale_CISRNA_foldC
   pJAK2_au__CFUE_ActD = scale_pJAK2_actd*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__CFUE_ActD = 16*pEpoRpJAK2*scale_pEpoR_actd
   tSTAT5_au__CFUE_ActD = scale_tSTAT5_actd*(STAT5 + pSTAT5)
   pSTAT5_au__CFUE_ActD = pSTAT5*scale_pSTAT5_actd
   CIS_au__CFUE_ActD = CIS*scale_CIS_actd
   pJAK2_au__CFUE_SOCS3oe = scale_pJAK2_socs3oe*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__CFUE_SOCS3oe = 16*pEpoRpJAK2*scale_pEpoR_socs3oe
   CIS_au__CFUE_SOCS3oe = CIS*scale_CIS_socs3oe
   SOCS3_au__CFUE_SOCS3oe = SOCS3*scale_SOCS3_socs3oe
   pSTAT5_au__CFUE_SOCS3oe = pSTAT5*scale_pSTAT5_socs3oe
   pJAK2_au__CFUE_SHP1oe = scale_pJAK2_shp1oe*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__CFUE_SHP1oe = 16*pEpoRpJAK2*scale_pEpoR_shp1oe
   CIS_au__CFUE_SHP1oe = CIS*scale_CIS_shp1oe
   tSTAT5_au__CFUE_SHP1oe = scale_tSTAT5_shp1oe*(STAT5 + pSTAT5)
   pSTAT5_au__CFUE_SHP1oe = pSTAT5*scale_pSTAT5_shp1oe
   tSHP1_au__CFUE_SHP1oe = scale_SHP1_shp1oe*(PTP + PTPAct)
   pJAK2_au__CFUE_DoseResp_30min = scale_pJAK2_dr30*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__CFUE_DoseResp_30min = 16*pEpoRpJAK2*scale_pEpoR_dr30
   pSTAT5_au__CFUE_DoseResp_pSTAT5_10min_fine = pSTAT5*scale_pSTAT5_dr10
   CIS_au1__CFUE_DoseResp_CIS_90min = CIS*scale1_CIS_dr90
   CIS_au2__CFUE_DoseResp_CIS_90min = CIS*scale2_CIS_dr90

   [preeq_CFUE_ActD_2__CFUE_ActD_2]
   pJAK2_au__CFUE_ActD = scale_pJAK2_actd*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__CFUE_ActD = 16*pEpoRpJAK2*scale_pEpoR_actd
   tSTAT5_au__CFUE_ActD = scale_tSTAT5_actd*(STAT5 + pSTAT5)
   pSTAT5_au__CFUE_ActD = pSTAT5*scale_pSTAT5_actd
   CIS_au__CFUE_ActD = CIS*scale_CIS_actd

   [preeq_CFUE_Fine_3__CFUE_Fine_3]
   pJAK2_au__CFUE_Fine = scale_pJAK2_fine*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__CFUE_Fine = 16*pEpoRpJAK2*scale_pEpoR_fine
   pJAK2_au__CFUE_DoseResp_30min = scale_pJAK2_dr30*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__CFUE_DoseResp_30min = 16*pEpoRpJAK2*scale_pEpoR_dr30

   [preeq_CFUE_SOCS3oe_4__CFUE_SOCS3oe_4]
   pJAK2_au__CFUE_SOCS3oe = scale_pJAK2_socs3oe*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__CFUE_SOCS3oe = 16*pEpoRpJAK2*scale_pEpoR_socs3oe
   CIS_au__CFUE_SOCS3oe = CIS*scale_CIS_socs3oe
   SOCS3_au__CFUE_SOCS3oe = SOCS3*scale_SOCS3_socs3oe
   pSTAT5_au__CFUE_SOCS3oe = pSTAT5*scale_pSTAT5_socs3oe

   [preeq_CFUE_SHP1oe_5__CFUE_SHP1oe_5]
   pJAK2_au__CFUE_SHP1oe = scale_pJAK2_shp1oe*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__CFUE_SHP1oe = 16*pEpoRpJAK2*scale_pEpoR_shp1oe
   CIS_au__CFUE_SHP1oe = CIS*scale_CIS_shp1oe
   tSTAT5_au__CFUE_SHP1oe = scale_tSTAT5_shp1oe*(STAT5 + pSTAT5)
   pSTAT5_au__CFUE_SHP1oe = pSTAT5*scale_pSTAT5_shp1oe
   tSHP1_au__CFUE_SHP1oe = scale_SHP1_shp1oe*(PTP + PTPAct)

   [preeq_CFUE_DoseResp_7min_6__CFUE_DoseResp_7min_6]
   pJAK2_au__CFUE_DoseResp_7min = scale_pJAK2_dr7*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__CFUE_DoseResp_7min = 16*pEpoRpJAK2*scale_pEpoR_dr7

   [preeq_CFUE_DoseResp_7min_7__CFUE_DoseResp_7min_7, preeq_CFUE_DoseResp_7min_8__CFUE_DoseResp_7min_8, preeq_CFUE_DoseResp_7min_9__CFUE_DoseResp_7min_9, preeq_CFUE_DoseResp_7min_10__CFUE_DoseResp_7min_10]
   pJAK2_au__CFUE_DoseResp_7min = scale_pJAK2_dr7*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__CFUE_DoseResp_7min = 16*pEpoRpJAK2*scale_pEpoR_dr7
   pJAK2_au__CFUE_DoseResp_30min = scale_pJAK2_dr30*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__CFUE_DoseResp_30min = 16*pEpoRpJAK2*scale_pEpoR_dr30
   pSTAT5_au__CFUE_DoseResp_pSTAT5_10min_fine = pSTAT5*scale_pSTAT5_dr10
   CIS_au1__CFUE_DoseResp_CIS_90min = CIS*scale1_CIS_dr90
   CIS_au2__CFUE_DoseResp_CIS_90min = CIS*scale2_CIS_dr90

   [preeq_CFUE_DoseResp_pSTAT5_10min_fine_11__CFUE_DoseResp_pSTAT5_10min_fine_11]
   pSTAT5_au__CFUE_DoseResp_pSTAT5_10min_fine = pSTAT5*scale_pSTAT5_dr10

   [preeq_CFUE_RNA_ActD_noEpo_12__CFUE_RNA_ActD_noEpo_12]
   SOCS3RNA_au__CFUE_RNA_ActD_noEpo = SOCS3RNA*scale_SOCS3RNA_onlyActD
   CishRNA_au__CFUE_RNA_ActD_noEpo = CISHRNA*scale_CishRNA_onlyActD

   [preeq_H838_L1_IB_TC_pEpoR_pSTAT5_13__H838_L1_IB_TC_pEpoR_pSTAT5_13]
   pEpoR_au__H838_L1_IB_TC_pEpoR_pSTAT5 = 16*pEpoRpJAK2*scale_pEpoR_ib_1
   pSTAT5_au__H838_L1_IB_TC_pEpoR_pSTAT5 = pSTAT5*scale_pSTAT5_ib_1
   pJAK2_au__H838_L1_IB_TC_pJAK2_pEpoR = scale_pJAK2_ib_2*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__H838_L1_IB_TC_pJAK2_pEpoR = 16*pEpoRpJAK2*scale_pEpoR_ib_2
   pJAK2_au__H838_L1_IB_TC_pJAK2_pSTAT5 = scale_pJAK2_ib_3*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pSTAT5_au__H838_L1_IB_TC_pJAK2_pSTAT5 = pSTAT5*scale_pSTAT5_ib_3
   pSTAT5_au__H838_L1_IB_TC_pSTAT5 = pSTAT5*scale_pSTAT5_ib_4
   pJAK2_au__H838_L1_IB_TC_pJAK2_pEpoR_pSTAT5 = scale_pJAK2_ib_5*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__H838_L1_IB_TC_pJAK2_pEpoR_pSTAT5 = 16*pEpoRpJAK2*scale_pEpoR_ib_5
   pSTAT5_au__H838_L1_IB_TC_pJAK2_pEpoR_pSTAT5 = pSTAT5*scale_pSTAT5_ib_5

   [preeq_H838_L1_MS_TC_pSTAT5_14__H838_L1_MS_TC_pSTAT5_14]
   pSTAT5_rel__H838_L1_MS_TC_pSTAT5 = 100*pSTAT5/(STAT5 + pSTAT5)

   [preeq_H838_L1_MS_DR_pSTAT5_15__H838_L1_MS_DR_pSTAT5_15, preeq_H838_L1_MS_DR_pSTAT5_16__H838_L1_MS_DR_pSTAT5_16, preeq_H838_L1_MS_DR_pSTAT5_17__H838_L1_MS_DR_pSTAT5_17, preeq_H838_L1_MS_DR_pSTAT5_18__H838_L1_MS_DR_pSTAT5_18, preeq_H838_L1_MS_DR_pSTAT5_19__H838_L1_MS_DR_pSTAT5_19, preeq_H838_L1_MS_DR_pSTAT5_20__H838_L1_MS_DR_pSTAT5_20, preeq_H838_L1_MS_DR_pSTAT5_21__H838_L1_MS_DR_pSTAT5_21]
   pSTAT5_rel__H838_L1_MS_DR_pSTAT5 = 100*pSTAT5/(STAT5 + pSTAT5)

   [preeq_H838_L1_qRTPCR_TC_CISHRNA_22__H838_L1_qRTPCR_TC_CISHRNA_22]
   CISRNA_foldA__H838_L1_qRTPCR_TC_CISHRNA = CISHRNA*scale_CISRNA_foldA_H838
   CISRNA_foldB__H838_L1_qRTPCR_TC_CISHRNA = CISHRNA*scale_CISRNA_foldB_H838
   CISRNA_foldC__H838_L1_qRTPCR_TC_CISHRNA = CISHRNA*scale_CISRNA_foldC_H838

   [preeq_H838EpoR_L1_IB_TC_pSTAT5_pEpoR_23__H838EpoR_L1_IB_TC_pSTAT5_pEpoR_23]
   pSTAT5_au__H838EpoR_L1_IB_TC_pSTAT5_pEpoR = pSTAT5*scale_pSTAT5_ib_6
   pEpoR_au__H838EpoR_L1_IB_TC_pSTAT5_pEpoR = 16*pEpoRpJAK2*scale_pEpoR_ib_6
   pJAK2_au__H838EpoR_L1_IB_TC_pJAK2_pEpoR = scale_pJAK2_ib_7*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__H838EpoR_L1_IB_TC_pJAK2_pEpoR = 16*pEpoRpJAK2*scale_pEpoR_ib_7
   pSTAT5_au__H838EpoR_L1_IB_TC_STAT5_1 = pSTAT5*scale_pSTAT5_ib_8
   tSTAT5_au__H838EpoR_L1_IB_TC_STAT5_1 = scale_tSTAT5_ib_8*(STAT5 + pSTAT5)
   pSTAT5_au__H838EpoR_L1_IB_TC_STAT5_2 = pSTAT5*scale_pSTAT5_ib_9
   tSTAT5_au__H838EpoR_L1_IB_TC_STAT5_2 = scale_tSTAT5_ib_9*(STAT5 + pSTAT5)
   SOCS3_au__H838EpoR_L1_IB_TC_SOCS3 = SOCS3*scale_SOCS3_ib_10
   pJAK2_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo = scale_pJAK2_ib_cera1*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo = 16*pEpoRpJAK2*scale_pEpoR_ib_cera1
   pSTAT5_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo = pSTAT5*scale_pSTAT5_ib_cera1
   pJAK2_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_2_epo = scale_pJAK2_ib_cera2*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_2_epo = 16*pEpoRpJAK2*scale_pEpoR_ib_cera2
   pSTAT5_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_2_epo = pSTAT5*scale_pSTAT5_ib_cera2

   [preeq_H838EpoR_L1_IB_DR_pJAK2_EpoR_24__H838EpoR_L1_IB_DR_pJAK2_EpoR_24]
   pJAK2_au__H838EpoR_L1_IB_DR_pJAK2_EpoR = scale_pJAK2_ib_12*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__H838EpoR_L1_IB_DR_pJAK2_EpoR = 16*pEpoRpJAK2*scale_pEpoR_ib_12
   tEpoR_au__H838EpoR_L1_IB_DR_pJAK2_EpoR = scale_tEpoR_ib_12*(EpoRJAK2 + EpoRpJAK2 + pEpoRpJAK2)
   SOCS3_au__H838EpoR_L1_IB_DR_SOCS3 = SOCS3*scale_SOCS3_ib_13
   pSTAT5_rel__H838EpoR_L1_MS_DR_pSTAT5 = 100*pSTAT5/(STAT5 + pSTAT5)
   pJAK2_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo = scale_pJAK2_ib_cera1*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo = 16*pEpoRpJAK2*scale_pEpoR_ib_cera1
   pSTAT5_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo = pSTAT5*scale_pSTAT5_ib_cera1
   pJAK2_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_2_epo = scale_pJAK2_ib_cera2*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_2_epo = 16*pEpoRpJAK2*scale_pEpoR_ib_cera2
   pSTAT5_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_2_epo = pSTAT5*scale_pSTAT5_ib_cera2
   CishRNA_rep1_au__H838EpoR_L1_qRTPCR_TC_Cish_SOCS3 = CISHRNA*scale_CISRNA_H838
   CishRNA_rep2_au__H838EpoR_L1_qRTPCR_TC_Cish_SOCS3 = CISHRNA*scale_CISRNA_H838
   CishRNA_rep3_au__H838EpoR_L1_qRTPCR_TC_Cish_SOCS3 = CISHRNA*scale_CISRNA_H838
   SOCS3RNA_rep1_au__H838EpoR_L1_qRTPCR_TC_Cish_SOCS3 = SOCS3RNA*scale_SOCS3RNA_H838
   SOCS3RNA_rep2_au__H838EpoR_L1_qRTPCR_TC_Cish_SOCS3 = SOCS3RNA*scale_SOCS3RNA_H838
   SOCS3RNA_rep3_au__H838EpoR_L1_qRTPCR_TC_Cish_SOCS3 = SOCS3RNA*scale_SOCS3RNA_H838
   pJAK2_au__H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR = scale_pJAK2_ib_11*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR = 16*pEpoRpJAK2*scale_pEpoR_ib_11

   [preeq_H838EpoR_L1_IB_DR_pJAK2_EpoR_25__H838EpoR_L1_IB_DR_pJAK2_EpoR_25, preeq_H838EpoR_L1_IB_DR_pJAK2_EpoR_26__H838EpoR_L1_IB_DR_pJAK2_EpoR_26, preeq_H838EpoR_L1_IB_DR_pJAK2_EpoR_27__H838EpoR_L1_IB_DR_pJAK2_EpoR_27, preeq_H838EpoR_L1_IB_DR_pJAK2_EpoR_28__H838EpoR_L1_IB_DR_pJAK2_EpoR_28, preeq_H838EpoR_L1_IB_DR_pJAK2_EpoR_29__H838EpoR_L1_IB_DR_pJAK2_EpoR_29, preeq_H838EpoR_L1_IB_DR_pJAK2_EpoR_30__H838EpoR_L1_IB_DR_pJAK2_EpoR_30, preeq_H838EpoR_L1_IB_DR_pJAK2_EpoR_31__H838EpoR_L1_IB_DR_pJAK2_EpoR_31, preeq_H838EpoR_L1_IB_DR_pJAK2_EpoR_32__H838EpoR_L1_IB_DR_pJAK2_EpoR_32]
   pJAK2_au__H838EpoR_L1_IB_DR_pJAK2_EpoR = scale_pJAK2_ib_12*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__H838EpoR_L1_IB_DR_pJAK2_EpoR = 16*pEpoRpJAK2*scale_pEpoR_ib_12
   tEpoR_au__H838EpoR_L1_IB_DR_pJAK2_EpoR = scale_tEpoR_ib_12*(EpoRJAK2 + EpoRpJAK2 + pEpoRpJAK2)
   SOCS3_au__H838EpoR_L1_IB_DR_SOCS3 = SOCS3*scale_SOCS3_ib_13
   pSTAT5_rel__H838EpoR_L1_MS_DR_pSTAT5 = 100*pSTAT5/(STAT5 + pSTAT5)

   [preeq_H838EpoR_L1_IB_TC_SOCS3_33__H838EpoR_L1_IB_TC_SOCS3_33]
   SOCS3_au__H838EpoR_L1_IB_TC_SOCS3 = SOCS3*scale_SOCS3_ib_10

   [preeq_H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_34__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_34, preeq_H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_35__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_35]
   pJAK2_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo = scale_pJAK2_ib_cera1*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo = 16*pEpoRpJAK2*scale_pEpoR_ib_cera1
   pSTAT5_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo = pSTAT5*scale_pSTAT5_ib_cera1
   pJAK2_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_2_epo = scale_pJAK2_ib_cera2*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_2_epo = 16*pEpoRpJAK2*scale_pEpoR_ib_cera2
   pSTAT5_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_2_epo = pSTAT5*scale_pSTAT5_ib_cera2
   pJAK2_au__H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR = scale_pJAK2_ib_11*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR = 16*pEpoRpJAK2*scale_pEpoR_ib_11

   [preeq_H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_36__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_36, preeq_H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_37__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_37, preeq_H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_38__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_38, preeq_H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_39__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_39]
   pJAK2_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo = scale_pJAK2_ib_cera1*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo = 16*pEpoRpJAK2*scale_pEpoR_ib_cera1
   pSTAT5_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo = pSTAT5*scale_pSTAT5_ib_cera1
   pJAK2_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_2_epo = scale_pJAK2_ib_cera2*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_2_epo = 16*pEpoRpJAK2*scale_pEpoR_ib_cera2
   pSTAT5_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_2_epo = pSTAT5*scale_pSTAT5_ib_cera2

   [preeq_H838EpoR_L1_qRTPCR_TC_Cish_SOCS3_40__H838EpoR_L1_qRTPCR_TC_Cish_SOCS3_40, preeq_H838EpoR_L1_qRTPCR_TC_Cish_SOCS3_41__H838EpoR_L1_qRTPCR_TC_Cish_SOCS3_41]
   CishRNA_rep1_au__H838EpoR_L1_qRTPCR_TC_Cish_SOCS3 = CISHRNA*scale_CISRNA_H838
   CishRNA_rep2_au__H838EpoR_L1_qRTPCR_TC_Cish_SOCS3 = CISHRNA*scale_CISRNA_H838
   CishRNA_rep3_au__H838EpoR_L1_qRTPCR_TC_Cish_SOCS3 = CISHRNA*scale_CISRNA_H838
   SOCS3RNA_rep1_au__H838EpoR_L1_qRTPCR_TC_Cish_SOCS3 = SOCS3RNA*scale_SOCS3RNA_H838
   SOCS3RNA_rep2_au__H838EpoR_L1_qRTPCR_TC_Cish_SOCS3 = SOCS3RNA*scale_SOCS3RNA_H838
   SOCS3RNA_rep3_au__H838EpoR_L1_qRTPCR_TC_Cish_SOCS3 = SOCS3RNA*scale_SOCS3RNA_H838

   [preeq_H838EpoR_L1_qRTPCR_ActD_noEpo_42__H838EpoR_L1_qRTPCR_ActD_noEpo_42]
   SOCS3RNA_au__H838EpoR_L1_qRTPCR_ActD_noEpo = SOCS3RNA*scale_SOCS3RNA_H838
   CishRNA_au__H838EpoR_L1_qRTPCR_ActD_noEpo = CISHRNA*scale_CISRNA_H838

   [preeq_H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_43__H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_43, preeq_H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_44__H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_44, preeq_H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_45__H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_45]
   pJAK2_au__H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR = scale_pJAK2_ib_11*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR = 16*pEpoRpJAK2*scale_pEpoR_ib_11

Conserved totals
----------------

.. code-block:: text

   total1 = EpoRJAK2 + EpoRpJAK2 + pEpoRpJAK2
   total2 = PTP + PTPAct
   total3 = STAT5 + nSTAT5 + npSTAT5 + pSTAT5

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state, one named like a conserved total
the value of the total; any other entry replaces a symbol of the equations.

.. code-block:: text

   epo_level_si_input = 0
   fActD_si_input = 0

   [preeq_CFUE_Long_1__CFUE_Long_1, preeq_CFUE_ActD_2__CFUE_ActD_2, preeq_CFUE_Fine_3__CFUE_Fine_3, preeq_CFUE_DoseResp_7min_6__CFUE_DoseResp_7min_6, preeq_CFUE_DoseResp_7min_7__CFUE_DoseResp_7min_7, preeq_CFUE_DoseResp_7min_8__CFUE_DoseResp_7min_8, preeq_CFUE_DoseResp_7min_9__CFUE_DoseResp_7min_9, preeq_CFUE_DoseResp_7min_10__CFUE_DoseResp_7min_10, preeq_CFUE_DoseResp_pSTAT5_10min_fine_11__CFUE_DoseResp_pSTAT5_10min_fine_11, preeq_CFUE_RNA_ActD_noEpo_12__CFUE_RNA_ActD_noEpo_12]
   JAK2actBasal = JAK2actBasal_outer
   JAK2actEPO = JAK2actEPO_outer
   SOCS3inh = SOCS3inh_outer
   JAK2EPORdeactPTP = JAK2EPORdeactPTP_outer
   EPORactJAK2 = EPORactJAK2_outer
   PTPactEPOR = PTPactEPOR_outer
   PTPdeact = PTPdeact_outer
   STAT5actJAK2 = STAT5actJAK2_outer
   STAT5actEPOR = STAT5actEPOR_outer
   CISinh = CISinh_outer
   STAT5imp = STAT5imp_outer
   nSTAT5deact = nSTAT5deact_outer
   STAT5exp = STAT5exp_outer
   CISHRNAbasal = CISHRNAbasal_outer
   CISHRNAeqm = CISHRNAeqm_outer
   CISHRNAturn = CISHRNAturn_outer
   vr = 11/16
   CISHRNAdelay = CISHRNAdelay_outer
   CISeqm = CISeqm_outer
   CISturn = CISturn_outer
   SOCS3RNAbasal = SOCS3RNAbasal_outer
   SOCS3RNAeqm = SOCS3RNAeqm_outer
   SOCS3RNAturn = SOCS3RNAturn_outer
   SOCS3prom = SOCS3prom_outer
   SOCS3RNAdelay = SOCS3RNAdelay_outer
   SOCS3eqm = SOCS3eqm_outer
   SOCS3turn = SOCS3turn_outer
   SOCS3oe = 0
   total1 = init_EpoRJAK2
   total2 = init_PTP
   total3 = init_STAT5

   [preeq_CFUE_SOCS3oe_4__CFUE_SOCS3oe_4]
   JAK2actBasal = JAK2actBasal_outer
   JAK2actEPO = JAK2actEPO_outer
   SOCS3inh = SOCS3inh_outer
   JAK2EPORdeactPTP = JAK2EPORdeactPTP_outer
   EPORactJAK2 = EPORactJAK2_outer
   PTPactEPOR = PTPactEPOR_outer
   PTPdeact = PTPdeact_outer
   STAT5actJAK2 = STAT5actJAK2_outer
   STAT5actEPOR = STAT5actEPOR_outer
   CISinh = CISinh_outer
   STAT5imp = STAT5imp_outer
   nSTAT5deact = nSTAT5deact_outer
   STAT5exp = STAT5exp_outer
   CISHRNAbasal = CISHRNAbasal_outer
   CISHRNAeqm = CISHRNAeqm_outer
   CISHRNAturn = CISHRNAturn_outer
   vr = 11/16
   CISHRNAdelay = CISHRNAdelay_outer
   CISeqm = CISeqm_outer
   CISturn = CISturn_outer
   SOCS3RNAbasal = SOCS3RNAbasal_outer
   SOCS3RNAeqm = SOCS3RNAeqm_outer
   SOCS3RNAturn = SOCS3RNAturn_outer
   SOCS3prom = SOCS3prom_outer
   SOCS3RNAdelay = SOCS3RNAdelay_outer
   SOCS3eqm = SOCS3eqm_outer
   SOCS3turn = SOCS3turn_outer
   SOCS3oe = 1
   total1 = init_EpoRJAK2
   total2 = init_PTP
   total3 = init_STAT5

   [preeq_CFUE_SHP1oe_5__CFUE_SHP1oe_5]
   JAK2actBasal = JAK2actBasal_outer
   JAK2actEPO = JAK2actEPO_outer
   SOCS3inh = SOCS3inh_outer
   JAK2EPORdeactPTP = JAK2EPORdeactPTP_outer
   EPORactJAK2 = EPORactJAK2_outer
   PTPactEPOR = PTPactEPOR_outer
   PTPdeact = PTPdeact_outer
   STAT5actJAK2 = STAT5actJAK2_outer
   STAT5actEPOR = STAT5actEPOR_outer
   CISinh = CISinh_outer
   STAT5imp = STAT5imp_outer
   nSTAT5deact = nSTAT5deact_outer
   STAT5exp = STAT5exp_outer
   CISHRNAbasal = CISHRNAbasal_outer
   CISHRNAeqm = CISHRNAeqm_outer
   CISHRNAturn = CISHRNAturn_outer
   vr = 11/16
   CISHRNAdelay = CISHRNAdelay_outer
   CISeqm = CISeqm_outer
   CISturn = CISturn_outer
   SOCS3RNAbasal = SOCS3RNAbasal_outer
   SOCS3RNAeqm = SOCS3RNAeqm_outer
   SOCS3RNAturn = SOCS3RNAturn_outer
   SOCS3prom = SOCS3prom_outer
   SOCS3RNAdelay = SOCS3RNAdelay_outer
   SOCS3eqm = SOCS3eqm_outer
   SOCS3turn = SOCS3turn_outer
   SOCS3oe = 0
   total1 = init_EpoRJAK2
   total2 = init_PTP*(SHP1proOE + 1)
   total3 = init_STAT5

   [preeq_H838_L1_IB_TC_pEpoR_pSTAT5_13__H838_L1_IB_TC_pEpoR_pSTAT5_13, preeq_H838_L1_MS_TC_pSTAT5_14__H838_L1_MS_TC_pSTAT5_14, preeq_H838_L1_MS_DR_pSTAT5_15__H838_L1_MS_DR_pSTAT5_15, preeq_H838_L1_MS_DR_pSTAT5_16__H838_L1_MS_DR_pSTAT5_16, preeq_H838_L1_MS_DR_pSTAT5_17__H838_L1_MS_DR_pSTAT5_17, preeq_H838_L1_MS_DR_pSTAT5_18__H838_L1_MS_DR_pSTAT5_18, preeq_H838_L1_MS_DR_pSTAT5_19__H838_L1_MS_DR_pSTAT5_19, preeq_H838_L1_MS_DR_pSTAT5_20__H838_L1_MS_DR_pSTAT5_20, preeq_H838_L1_MS_DR_pSTAT5_21__H838_L1_MS_DR_pSTAT5_21, preeq_H838_L1_qRTPCR_TC_CISHRNA_22__H838_L1_qRTPCR_TC_CISHRNA_22, preeq_H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_43__H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_43, preeq_H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_44__H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_44]
   JAK2actBasal = JAK2actBasal_outer*Relto_CFUE_JAK2actBasal
   JAK2actEPO = JAK2actEPO_outer*Relto_CFUE_JAK2actEPO
   SOCS3inh = Relto_CFUE_SOCS3inh*SOCS3inh_outer
   JAK2EPORdeactPTP = JAK2EPORdeactPTP_outer*Relto_CFUE_JAK2EPORdeactPTP
   EPORactJAK2 = EPORactJAK2_outer*Relto_CFUE_EPORactJAK2
   PTPactEPOR = PTPactEPOR_outer*Relto_CFUE_PTPactEPOR
   PTPdeact = PTPdeact_outer*Relto_CFUE_PTPdeact
   STAT5actJAK2 = Relto_CFUE_STAT5actJAK2*STAT5actJAK2_outer
   STAT5actEPOR = Relto_CFUE_STAT5actEPOR*STAT5actEPOR_outer
   CISinh = CISinh_outer*Relto_CFUE_CISinh
   STAT5imp = Relto_CFUE_STAT5imp*STAT5imp_outer
   nSTAT5deact = Relto_CFUE_nSTAT5deact*nSTAT5deact_outer
   STAT5exp = Relto_CFUE_STAT5exp*STAT5exp_outer
   CISHRNAbasal = CISHRNAbasal_outer*Relto_CFUE_CISHRNAbasal
   CISHRNAeqm = CISHRNAeqm_outer*Relto_CFUE_CISHRNAeqm
   CISHRNAturn = CISHRNAturn_outer*Relto_CFUE_CISHRNAturn
   vr = 3719723183391/20000000000000
   CISHRNAdelay = CISHRNAdelay_outer*Relto_CFUE_CISHRNAdelay
   CISeqm = CISeqm_outer*Relto_CFUE_CISeqm
   CISturn = CISturn_outer*Relto_CFUE_CISturn
   SOCS3RNAbasal = Relto_CFUE_SOCS3RNAbasal*SOCS3RNAbasal_outer
   SOCS3RNAeqm = Relto_CFUE_SOCS3RNAeqm*SOCS3RNAeqm_outer
   SOCS3RNAturn = Relto_CFUE_SOCS3RNAturn*SOCS3RNAturn_outer
   SOCS3prom = Relto_CFUE_SOCS3prom*SOCS3prom_outer
   SOCS3RNAdelay = Relto_CFUE_SOCS3RNAdelay*SOCS3RNAdelay_outer
   SOCS3eqm = Relto_CFUE_SOCS3eqm*SOCS3eqm_outer
   SOCS3turn = Relto_CFUE_SOCS3turn*SOCS3turn_outer
   SOCS3oe = 0
   total1 = init_EpoRJAK2_H838
   total2 = Relto_CFUE_init_PTP*init_PTP
   total3 = Relto_CFUE_init_STAT5*init_STAT5

   [preeq_H838EpoR_L1_IB_TC_pSTAT5_pEpoR_23__H838EpoR_L1_IB_TC_pSTAT5_pEpoR_23, preeq_H838EpoR_L1_IB_DR_pJAK2_EpoR_24__H838EpoR_L1_IB_DR_pJAK2_EpoR_24, preeq_H838EpoR_L1_IB_DR_pJAK2_EpoR_25__H838EpoR_L1_IB_DR_pJAK2_EpoR_25, preeq_H838EpoR_L1_IB_DR_pJAK2_EpoR_26__H838EpoR_L1_IB_DR_pJAK2_EpoR_26, preeq_H838EpoR_L1_IB_DR_pJAK2_EpoR_27__H838EpoR_L1_IB_DR_pJAK2_EpoR_27, preeq_H838EpoR_L1_IB_DR_pJAK2_EpoR_28__H838EpoR_L1_IB_DR_pJAK2_EpoR_28, preeq_H838EpoR_L1_IB_DR_pJAK2_EpoR_29__H838EpoR_L1_IB_DR_pJAK2_EpoR_29, preeq_H838EpoR_L1_IB_DR_pJAK2_EpoR_30__H838EpoR_L1_IB_DR_pJAK2_EpoR_30, preeq_H838EpoR_L1_IB_DR_pJAK2_EpoR_31__H838EpoR_L1_IB_DR_pJAK2_EpoR_31, preeq_H838EpoR_L1_IB_DR_pJAK2_EpoR_32__H838EpoR_L1_IB_DR_pJAK2_EpoR_32, preeq_H838EpoR_L1_IB_TC_SOCS3_33__H838EpoR_L1_IB_TC_SOCS3_33, preeq_H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_34__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_34, preeq_H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_35__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_35, preeq_H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_36__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_36, preeq_H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_37__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_37, preeq_H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_38__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_38, preeq_H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_39__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_39, preeq_H838EpoR_L1_qRTPCR_TC_Cish_SOCS3_40__H838EpoR_L1_qRTPCR_TC_Cish_SOCS3_40, preeq_H838EpoR_L1_qRTPCR_TC_Cish_SOCS3_41__H838EpoR_L1_qRTPCR_TC_Cish_SOCS3_41, preeq_H838EpoR_L1_qRTPCR_ActD_noEpo_42__H838EpoR_L1_qRTPCR_ActD_noEpo_42, preeq_H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_45__H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_45]
   JAK2actBasal = JAK2actBasal_outer*Relto_CFUE_JAK2actBasal
   JAK2actEPO = JAK2actEPO_outer*Relto_CFUE_JAK2actEPO
   SOCS3inh = Relto_CFUE_SOCS3inh*SOCS3inh_outer
   JAK2EPORdeactPTP = JAK2EPORdeactPTP_outer*Relto_CFUE_JAK2EPORdeactPTP
   EPORactJAK2 = EPORactJAK2_outer*Relto_CFUE_EPORactJAK2
   PTPactEPOR = PTPactEPOR_outer*Relto_CFUE_PTPactEPOR
   PTPdeact = PTPdeact_outer*Relto_CFUE_PTPdeact
   STAT5actJAK2 = Relto_CFUE_STAT5actJAK2*STAT5actJAK2_outer
   STAT5actEPOR = Relto_CFUE_STAT5actEPOR*STAT5actEPOR_outer
   CISinh = CISinh_outer*Relto_CFUE_CISinh
   STAT5imp = Relto_CFUE_STAT5imp*STAT5imp_outer
   nSTAT5deact = Relto_CFUE_nSTAT5deact*nSTAT5deact_outer
   STAT5exp = Relto_CFUE_STAT5exp*STAT5exp_outer
   CISHRNAbasal = CISHRNAbasal_outer*Relto_CFUE_CISHRNAbasal
   CISHRNAeqm = CISHRNAeqm_outer*Relto_CFUE_CISHRNAeqm
   CISHRNAturn = CISHRNAturn_outer*Relto_CFUE_CISHRNAturn
   vr = 3719723183391/20000000000000
   CISHRNAdelay = CISHRNAdelay_outer*Relto_CFUE_CISHRNAdelay
   CISeqm = CISeqm_outer*Relto_CFUE_CISeqm
   CISturn = CISturn_outer*Relto_CFUE_CISturn
   SOCS3RNAbasal = Relto_CFUE_SOCS3RNAbasal*SOCS3RNAbasal_outer
   SOCS3RNAeqm = Relto_CFUE_SOCS3RNAeqm*SOCS3RNAeqm_outer
   SOCS3RNAturn = Relto_CFUE_SOCS3RNAturn*SOCS3RNAturn_outer
   SOCS3prom = Relto_CFUE_SOCS3prom*SOCS3prom_outer
   SOCS3RNAdelay = Relto_CFUE_SOCS3RNAdelay*SOCS3RNAdelay_outer
   SOCS3eqm = Relto_CFUE_SOCS3eqm*SOCS3eqm_outer
   SOCS3turn = Relto_CFUE_SOCS3turn*SOCS3turn_outer
   SOCS3oe = 0
   total1 = ReltoH838_init_EpoRJAK2_H838*init_EpoRJAK2_H838
   total2 = Relto_CFUE_init_PTP*Relto_H838WT_init_PTP*init_PTP
   total3 = Relto_CFUE_init_STAT5*init_STAT5

Conditions
----------

.. code-block:: text

   preeq_CFUE_Long_1__CFUE_Long_1
   preeq_CFUE_ActD_2__CFUE_ActD_2
   preeq_CFUE_Fine_3__CFUE_Fine_3
   preeq_CFUE_SOCS3oe_4__CFUE_SOCS3oe_4
   preeq_CFUE_SHP1oe_5__CFUE_SHP1oe_5
   preeq_CFUE_DoseResp_7min_6__CFUE_DoseResp_7min_6
   preeq_CFUE_DoseResp_7min_7__CFUE_DoseResp_7min_7
   preeq_CFUE_DoseResp_7min_8__CFUE_DoseResp_7min_8
   preeq_CFUE_DoseResp_7min_9__CFUE_DoseResp_7min_9
   preeq_CFUE_DoseResp_7min_10__CFUE_DoseResp_7min_10
   preeq_CFUE_DoseResp_pSTAT5_10min_fine_11__CFUE_DoseResp_pSTAT5_10min_fine_11
   preeq_CFUE_RNA_ActD_noEpo_12__CFUE_RNA_ActD_noEpo_12
   preeq_H838_L1_IB_TC_pEpoR_pSTAT5_13__H838_L1_IB_TC_pEpoR_pSTAT5_13
   preeq_H838_L1_MS_TC_pSTAT5_14__H838_L1_MS_TC_pSTAT5_14
   preeq_H838_L1_MS_DR_pSTAT5_15__H838_L1_MS_DR_pSTAT5_15
   preeq_H838_L1_MS_DR_pSTAT5_16__H838_L1_MS_DR_pSTAT5_16
   preeq_H838_L1_MS_DR_pSTAT5_17__H838_L1_MS_DR_pSTAT5_17
   preeq_H838_L1_MS_DR_pSTAT5_18__H838_L1_MS_DR_pSTAT5_18
   preeq_H838_L1_MS_DR_pSTAT5_19__H838_L1_MS_DR_pSTAT5_19
   preeq_H838_L1_MS_DR_pSTAT5_20__H838_L1_MS_DR_pSTAT5_20
   preeq_H838_L1_MS_DR_pSTAT5_21__H838_L1_MS_DR_pSTAT5_21
   preeq_H838_L1_qRTPCR_TC_CISHRNA_22__H838_L1_qRTPCR_TC_CISHRNA_22
   preeq_H838EpoR_L1_IB_TC_pSTAT5_pEpoR_23__H838EpoR_L1_IB_TC_pSTAT5_pEpoR_23
   preeq_H838EpoR_L1_IB_DR_pJAK2_EpoR_24__H838EpoR_L1_IB_DR_pJAK2_EpoR_24
   preeq_H838EpoR_L1_IB_DR_pJAK2_EpoR_25__H838EpoR_L1_IB_DR_pJAK2_EpoR_25
   preeq_H838EpoR_L1_IB_DR_pJAK2_EpoR_26__H838EpoR_L1_IB_DR_pJAK2_EpoR_26
   preeq_H838EpoR_L1_IB_DR_pJAK2_EpoR_27__H838EpoR_L1_IB_DR_pJAK2_EpoR_27
   preeq_H838EpoR_L1_IB_DR_pJAK2_EpoR_28__H838EpoR_L1_IB_DR_pJAK2_EpoR_28
   preeq_H838EpoR_L1_IB_DR_pJAK2_EpoR_29__H838EpoR_L1_IB_DR_pJAK2_EpoR_29
   preeq_H838EpoR_L1_IB_DR_pJAK2_EpoR_30__H838EpoR_L1_IB_DR_pJAK2_EpoR_30
   preeq_H838EpoR_L1_IB_DR_pJAK2_EpoR_31__H838EpoR_L1_IB_DR_pJAK2_EpoR_31
   preeq_H838EpoR_L1_IB_DR_pJAK2_EpoR_32__H838EpoR_L1_IB_DR_pJAK2_EpoR_32
   preeq_H838EpoR_L1_IB_TC_SOCS3_33__H838EpoR_L1_IB_TC_SOCS3_33
   preeq_H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_34__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_34
   preeq_H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_35__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_35
   preeq_H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_36__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_36
   preeq_H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_37__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_37
   preeq_H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_38__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_38
   preeq_H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_39__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_39
   preeq_H838EpoR_L1_qRTPCR_TC_Cish_SOCS3_40__H838EpoR_L1_qRTPCR_TC_Cish_SOCS3_40
   preeq_H838EpoR_L1_qRTPCR_TC_Cish_SOCS3_41__H838EpoR_L1_qRTPCR_TC_Cish_SOCS3_41
   preeq_H838EpoR_L1_qRTPCR_ActD_noEpo_42__H838EpoR_L1_qRTPCR_ActD_noEpo_42
   preeq_H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_43__H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_43
   preeq_H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_44__H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_44
   preeq_H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_45__H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_45

Events
------

.. code-block:: text

   t = 0: epo_level_si_input = 1/8000000   [preeq_CFUE_Long_1__CFUE_Long_1]
   t = 0: fActD_si_input = 0   [preeq_CFUE_Long_1__CFUE_Long_1]
   t = 0: epo_level_si_input = 1/8000000   [preeq_CFUE_ActD_2__CFUE_ActD_2]
   t = 0: fActD_si_input = ActDres - 1   [preeq_CFUE_ActD_2__CFUE_ActD_2]
   t = 0: epo_level_si_input = 1/800000   [preeq_CFUE_Fine_3__CFUE_Fine_3]
   t = 0: fActD_si_input = 0   [preeq_CFUE_Fine_3__CFUE_Fine_3]
   t = 0: epo_level_si_input = 1/8000000   [preeq_CFUE_SOCS3oe_4__CFUE_SOCS3oe_4]
   t = 0: fActD_si_input = 0   [preeq_CFUE_SOCS3oe_4__CFUE_SOCS3oe_4]
   t = 0: epo_level_si_input = 1/8000000   [preeq_CFUE_SHP1oe_5__CFUE_SHP1oe_5]
   t = 0: fActD_si_input = 0   [preeq_CFUE_SHP1oe_5__CFUE_SHP1oe_5]
   t = 0: epo_level_si_input = 1/40000   [preeq_CFUE_DoseResp_7min_6__CFUE_DoseResp_7min_6]
   t = 0: fActD_si_input = 0   [preeq_CFUE_DoseResp_7min_6__CFUE_DoseResp_7min_6]
   t = 0: epo_level_si_input = 1/400000   [preeq_CFUE_DoseResp_7min_7__CFUE_DoseResp_7min_7]
   t = 0: fActD_si_input = 0   [preeq_CFUE_DoseResp_7min_7__CFUE_DoseResp_7min_7]
   t = 0: epo_level_si_input = 1/4000000   [preeq_CFUE_DoseResp_7min_8__CFUE_DoseResp_7min_8]
   t = 0: fActD_si_input = 0   [preeq_CFUE_DoseResp_7min_8__CFUE_DoseResp_7min_8]
   t = 0: epo_level_si_input = 1/40000000   [preeq_CFUE_DoseResp_7min_9__CFUE_DoseResp_7min_9]
   t = 0: fActD_si_input = 0   [preeq_CFUE_DoseResp_7min_9__CFUE_DoseResp_7min_9]
   t = 0: epo_level_si_input = 1/400000000   [preeq_CFUE_DoseResp_7min_10__CFUE_DoseResp_7min_10]
   t = 0: fActD_si_input = 0   [preeq_CFUE_DoseResp_7min_10__CFUE_DoseResp_7min_10]
   t = 0: epo_level_si_input = 1/80000000   [preeq_CFUE_DoseResp_pSTAT5_10min_fine_11__CFUE_DoseResp_pSTAT5_10min_fine_11]
   t = 0: fActD_si_input = 0   [preeq_CFUE_DoseResp_pSTAT5_10min_fine_11__CFUE_DoseResp_pSTAT5_10min_fine_11]
   t = 0: epo_level_si_input = 0   [preeq_CFUE_RNA_ActD_noEpo_12__CFUE_RNA_ActD_noEpo_12]
   t = 0: fActD_si_input = ActDres - 1   [preeq_CFUE_RNA_ActD_noEpo_12__CFUE_RNA_ActD_noEpo_12]
   t = 0: epo_level_si_input = 1/50000   [preeq_H838_L1_IB_TC_pEpoR_pSTAT5_13__H838_L1_IB_TC_pEpoR_pSTAT5_13]
   t = 0: fActD_si_input = 0   [preeq_H838_L1_IB_TC_pEpoR_pSTAT5_13__H838_L1_IB_TC_pEpoR_pSTAT5_13]
   t = 0: epo_level_si_input = 33333/1000000000   [preeq_H838_L1_MS_TC_pSTAT5_14__H838_L1_MS_TC_pSTAT5_14]
   t = 0: fActD_si_input = 0   [preeq_H838_L1_MS_TC_pSTAT5_14__H838_L1_MS_TC_pSTAT5_14]
   t = 0: epo_level_si_input = 10667/1000000000   [preeq_H838_L1_MS_DR_pSTAT5_15__H838_L1_MS_DR_pSTAT5_15]
   t = 0: fActD_si_input = 0   [preeq_H838_L1_MS_DR_pSTAT5_15__H838_L1_MS_DR_pSTAT5_15]
   t = 0: epo_level_si_input = 13333/10000000000   [preeq_H838_L1_MS_DR_pSTAT5_16__H838_L1_MS_DR_pSTAT5_16]
   t = 0: fActD_si_input = 0   [preeq_H838_L1_MS_DR_pSTAT5_16__H838_L1_MS_DR_pSTAT5_16]
   t = 0: epo_level_si_input = 21333/1000000000   [preeq_H838_L1_MS_DR_pSTAT5_17__H838_L1_MS_DR_pSTAT5_17]
   t = 0: fActD_si_input = 0   [preeq_H838_L1_MS_DR_pSTAT5_17__H838_L1_MS_DR_pSTAT5_17]
   t = 0: epo_level_si_input = 26667/10000000000   [preeq_H838_L1_MS_DR_pSTAT5_18__H838_L1_MS_DR_pSTAT5_18]
   t = 0: fActD_si_input = 0   [preeq_H838_L1_MS_DR_pSTAT5_18__H838_L1_MS_DR_pSTAT5_18]
   t = 0: epo_level_si_input = 42667/1000000000   [preeq_H838_L1_MS_DR_pSTAT5_19__H838_L1_MS_DR_pSTAT5_19]
   t = 0: fActD_si_input = 0   [preeq_H838_L1_MS_DR_pSTAT5_19__H838_L1_MS_DR_pSTAT5_19]
   t = 0: epo_level_si_input = 53333/10000000000   [preeq_H838_L1_MS_DR_pSTAT5_20__H838_L1_MS_DR_pSTAT5_20]
   t = 0: fActD_si_input = 0   [preeq_H838_L1_MS_DR_pSTAT5_20__H838_L1_MS_DR_pSTAT5_20]
   t = 0: epo_level_si_input = 66667/100000000000   [preeq_H838_L1_MS_DR_pSTAT5_21__H838_L1_MS_DR_pSTAT5_21]
   t = 0: fActD_si_input = 0   [preeq_H838_L1_MS_DR_pSTAT5_21__H838_L1_MS_DR_pSTAT5_21]
   t = 0: epo_level_si_input = 7143/500000000   [preeq_H838_L1_qRTPCR_TC_CISHRNA_22__H838_L1_qRTPCR_TC_CISHRNA_22]
   t = 0: fActD_si_input = 0   [preeq_H838_L1_qRTPCR_TC_CISHRNA_22__H838_L1_qRTPCR_TC_CISHRNA_22]
   t = 0: epo_level_si_input = 7143/500000000   [preeq_H838EpoR_L1_IB_TC_pSTAT5_pEpoR_23__H838EpoR_L1_IB_TC_pSTAT5_pEpoR_23]
   t = 0: fActD_si_input = 0   [preeq_H838EpoR_L1_IB_TC_pSTAT5_pEpoR_23__H838EpoR_L1_IB_TC_pSTAT5_pEpoR_23]
   t = 0: epo_level_si_input = 0   [preeq_H838EpoR_L1_IB_DR_pJAK2_EpoR_24__H838EpoR_L1_IB_DR_pJAK2_EpoR_24]
   t = 0: fActD_si_input = 0   [preeq_H838EpoR_L1_IB_DR_pJAK2_EpoR_24__H838EpoR_L1_IB_DR_pJAK2_EpoR_24]
   t = 0: epo_level_si_input = 13333/100000000   [preeq_H838EpoR_L1_IB_DR_pJAK2_EpoR_25__H838EpoR_L1_IB_DR_pJAK2_EpoR_25]
   t = 0: fActD_si_input = 0   [preeq_H838EpoR_L1_IB_DR_pJAK2_EpoR_25__H838EpoR_L1_IB_DR_pJAK2_EpoR_25]
   t = 0: epo_level_si_input = 66667/100000000   [preeq_H838EpoR_L1_IB_DR_pJAK2_EpoR_26__H838EpoR_L1_IB_DR_pJAK2_EpoR_26]
   t = 0: fActD_si_input = 0   [preeq_H838EpoR_L1_IB_DR_pJAK2_EpoR_26__H838EpoR_L1_IB_DR_pJAK2_EpoR_26]
   t = 0: epo_level_si_input = 13333/1000000000   [preeq_H838EpoR_L1_IB_DR_pJAK2_EpoR_27__H838EpoR_L1_IB_DR_pJAK2_EpoR_27]
   t = 0: fActD_si_input = 0   [preeq_H838EpoR_L1_IB_DR_pJAK2_EpoR_27__H838EpoR_L1_IB_DR_pJAK2_EpoR_27]
   t = 0: epo_level_si_input = 13333/10000000000   [preeq_H838EpoR_L1_IB_DR_pJAK2_EpoR_28__H838EpoR_L1_IB_DR_pJAK2_EpoR_28]
   t = 0: fActD_si_input = 0   [preeq_H838EpoR_L1_IB_DR_pJAK2_EpoR_28__H838EpoR_L1_IB_DR_pJAK2_EpoR_28]
   t = 0: epo_level_si_input = 13333/100000000000   [preeq_H838EpoR_L1_IB_DR_pJAK2_EpoR_29__H838EpoR_L1_IB_DR_pJAK2_EpoR_29]
   t = 0: fActD_si_input = 0   [preeq_H838EpoR_L1_IB_DR_pJAK2_EpoR_29__H838EpoR_L1_IB_DR_pJAK2_EpoR_29]
   t = 0: epo_level_si_input = 13333/1000000000000   [preeq_H838EpoR_L1_IB_DR_pJAK2_EpoR_30__H838EpoR_L1_IB_DR_pJAK2_EpoR_30]
   t = 0: fActD_si_input = 0   [preeq_H838EpoR_L1_IB_DR_pJAK2_EpoR_30__H838EpoR_L1_IB_DR_pJAK2_EpoR_30]
   t = 0: epo_level_si_input = 1/2500000   [preeq_H838EpoR_L1_IB_DR_pJAK2_EpoR_31__H838EpoR_L1_IB_DR_pJAK2_EpoR_31]
   t = 0: fActD_si_input = 0   [preeq_H838EpoR_L1_IB_DR_pJAK2_EpoR_31__H838EpoR_L1_IB_DR_pJAK2_EpoR_31]
   t = 0: epo_level_si_input = 1/25000000   [preeq_H838EpoR_L1_IB_DR_pJAK2_EpoR_32__H838EpoR_L1_IB_DR_pJAK2_EpoR_32]
   t = 0: fActD_si_input = 0   [preeq_H838EpoR_L1_IB_DR_pJAK2_EpoR_32__H838EpoR_L1_IB_DR_pJAK2_EpoR_32]
   t = 0: epo_level_si_input = 71429/1000000000   [preeq_H838EpoR_L1_IB_TC_SOCS3_33__H838EpoR_L1_IB_TC_SOCS3_33]
   t = 0: fActD_si_input = 0   [preeq_H838EpoR_L1_IB_TC_SOCS3_33__H838EpoR_L1_IB_TC_SOCS3_33]
   t = 0: epo_level_si_input = 7143/5000000000   [preeq_H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_34__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_34]
   t = 0: fActD_si_input = 0   [preeq_H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_34__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_34]
   t = 0: epo_level_si_input = 7143/50000000000   [preeq_H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_35__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_35]
   t = 0: fActD_si_input = 0   [preeq_H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_35__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_35]
   t = 0: epo_level_si_input = 42857/1000000000   [preeq_H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_36__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_36]
   t = 0: fActD_si_input = 0   [preeq_H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_36__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_36]
   t = 0: epo_level_si_input = 42857/10000000000   [preeq_H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_37__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_37]
   t = 0: fActD_si_input = 0   [preeq_H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_37__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_37]
   t = 0: epo_level_si_input = 42857/100000000000   [preeq_H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_38__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_38]
   t = 0: fActD_si_input = 0   [preeq_H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_38__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_38]
   t = 0: epo_level_si_input = 42857/1000000000000   [preeq_H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_39__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_39]
   t = 0: fActD_si_input = 0   [preeq_H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_39__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_39]
   t = 0: epo_level_si_input = 18421/20000000   [preeq_H838EpoR_L1_qRTPCR_TC_Cish_SOCS3_40__H838EpoR_L1_qRTPCR_TC_Cish_SOCS3_40]
   t = 0: fActD_si_input = 0   [preeq_H838EpoR_L1_qRTPCR_TC_Cish_SOCS3_40__H838EpoR_L1_qRTPCR_TC_Cish_SOCS3_40]
   t = 0: epo_level_si_input = 18421/1000000000   [preeq_H838EpoR_L1_qRTPCR_TC_Cish_SOCS3_41__H838EpoR_L1_qRTPCR_TC_Cish_SOCS3_41]
   t = 0: fActD_si_input = 0   [preeq_H838EpoR_L1_qRTPCR_TC_Cish_SOCS3_41__H838EpoR_L1_qRTPCR_TC_Cish_SOCS3_41]
   t = 0: epo_level_si_input = 0   [preeq_H838EpoR_L1_qRTPCR_ActD_noEpo_42__H838EpoR_L1_qRTPCR_ActD_noEpo_42]
   t = 0: fActD_si_input = ActDres*Relto_CFUE_ActDres - 1   [preeq_H838EpoR_L1_qRTPCR_ActD_noEpo_42__H838EpoR_L1_qRTPCR_ActD_noEpo_42]
   t = 0: epo_level_si_input = 0   [preeq_H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_43__H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_43]
   t = 0: fActD_si_input = 0   [preeq_H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_43__H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_43]
   t = 0: epo_level_si_input = 7143/50000000   [preeq_H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_44__H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_44]
   t = 0: fActD_si_input = 0   [preeq_H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_44__H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_44]
   t = 0: epo_level_si_input = 7143/50000000   [preeq_H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_45__H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_45]
   t = 0: fActD_si_input = 0   [preeq_H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_45__H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_45]

Settings
--------

Input states
   ``epo_level_si_input, fActD_si_input``
Start
   at rest (``equilibrate``)
Totals
   one species per conserved total eliminated (``reduce_cq``)
