:orphan:

Merkle_JAK2STAT5_PCB2016_trivial
================================

:doc:`Benchmark <../../benchmark>`, PEtab, before reduction

:download:`PEtab problem <../files/unreduced_Merkle_JAK2STAT5_PCB2016_trivial.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("unreduced_Merkle_JAK2STAT5_PCB2016_trivial/Merkle_JAK2STAT5_PCB2016_trivial.yaml")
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

In the model a parameter that differs between conditions has the suffix ``_outer``.

Result
------

.. code-block:: text

   Result:  rank 187 / 198  |  11 non-identifiable directions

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
          ξ(Relto_CFUE_SOCS3RNAbasal) :  + Relto_CFUE_SOCS3RNAbasal
          ξ(Relto_CFUE_SOCS3RNAeqm)   :  + Relto_CFUE_SOCS3RNAeqm
          ξ(Relto_CFUE_SOCS3eqm)      :  - Relto_CFUE_SOCS3eqm
          ξ(scale_SOCS3RNA_H838)      :  - scale_SOCS3RNA_H838

     X₇   (exact)
          ξ(Relto_CFUE_SOCS3eqm) :  + Relto_CFUE_SOCS3eqm
          ξ(Relto_CFUE_SOCS3inh) :  - Relto_CFUE_SOCS3inh
          ξ(scale_SOCS3_ib_10)   :  - scale_SOCS3_ib_10
          ξ(scale_SOCS3_ib_13)   :  - scale_SOCS3_ib_13

     X₈   (exact)
          ξ(Relto_CFUE_CISHRNAbasal) :  + Relto_CFUE_CISHRNAbasal
          ξ(Relto_CFUE_CISHRNAeqm)   :  + Relto_CFUE_CISHRNAeqm
          ξ(Relto_CFUE_CISeqm)       :  - Relto_CFUE_CISeqm
          ξ(scale_CISRNA_H838)       :  - scale_CISRNA_H838
          ξ(scale_CISRNA_foldA_H838) :  - scale_CISRNA_foldA_H838
          ξ(scale_CISRNA_foldB_H838) :  - scale_CISRNA_foldB_H838
          ξ(scale_CISRNA_foldC_H838) :  - scale_CISRNA_foldC_H838

     X₉   (exact)
          ξ(PTPactEPOR_outer)        :  + PTPactEPOR_outer
          ξ(Relto_CFUE_PTPactEPOR)   :  - Relto_CFUE_PTPactEPOR
          ξ(Relto_CFUE_STAT5actEPOR) :  - 2*Relto_CFUE_STAT5actEPOR
          ξ(Relto_CFUE_STAT5actJAK2) :  - Relto_CFUE_STAT5actJAK2
          ξ(STAT5actEPOR_outer)      :  + 2*STAT5actEPOR_outer
          ξ(STAT5actJAK2_outer)      :  + STAT5actJAK2_outer
          ξ(init_EpoRJAK2)           :  - init_EpoRJAK2
          ξ(scale_pEpoR_actd)        :  + scale_pEpoR_actd
          ξ(scale_pEpoR_dr30)        :  + scale_pEpoR_dr30
          ξ(scale_pEpoR_dr7)         :  + scale_pEpoR_dr7
          ξ(scale_pEpoR_fine)        :  + scale_pEpoR_fine
          ξ(scale_pEpoR_long)        :  + scale_pEpoR_long
          ξ(scale_pEpoR_shp1oe)      :  + scale_pEpoR_shp1oe
          ξ(scale_pEpoR_socs3oe)     :  + scale_pEpoR_socs3oe
          ξ(scale_pJAK2_actd)        :  + scale_pJAK2_actd
          ξ(scale_pJAK2_dr30)        :  + scale_pJAK2_dr30
          ξ(scale_pJAK2_dr7)         :  + scale_pJAK2_dr7
          ξ(scale_pJAK2_fine)        :  + scale_pJAK2_fine
          ξ(scale_pJAK2_long)        :  + scale_pJAK2_long
          ξ(scale_pJAK2_shp1oe)      :  + scale_pJAK2_shp1oe
          ξ(scale_pJAK2_socs3oe)     :  + scale_pJAK2_socs3oe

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

     X₁₁  (exact)
          ξ(Relto_CFUE_PTPactEPOR)   :  + Relto_CFUE_PTPactEPOR
          ξ(Relto_CFUE_STAT5actEPOR) :  + 2*Relto_CFUE_STAT5actEPOR
          ξ(Relto_CFUE_STAT5actJAK2) :  + Relto_CFUE_STAT5actJAK2
          ξ(init_EpoRJAK2_H838)      :  - init_EpoRJAK2_H838
          ξ(offset_tEpoR_ib_12)      :  + ReltoH838_init_EpoRJAK2_H838*init_EpoRJAK2_H838*scale_tEpoR_ib_12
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

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 11 of 11 directions.
   {X₁₁} leaves unproven: every level set of the invariants is one orbit; the
   section offset_tEpoR_ib_12 = 0 lies on a face and gives the output of every
   orbit in the limit (the model is not checked at the face in log or exponential
   coordinates).

   Trafo (non-identity entries)
     CISHRNAbasal_outer          = 1
     PTPactEPOR_outer            = 1
     Relto_CFUE_CISHRNAbasal     = q_22
     Relto_CFUE_CISHRNAeqm       = 1
     Relto_CFUE_CISeqm           = q_23
     Relto_CFUE_CISinh           = 1
     Relto_CFUE_JAK2EPORdeactPTP = 1
     Relto_CFUE_PTPactEPOR       = q_1
     Relto_CFUE_SOCS3RNAbasal    = q_24
     Relto_CFUE_SOCS3RNAeqm      = 1
     Relto_CFUE_SOCS3eqm         = q_25
     Relto_CFUE_SOCS3inh         = 1
     Relto_CFUE_STAT5actEPOR     = q_2
     Relto_CFUE_STAT5actJAK2     = q_3
     Relto_CFUE_init_STAT5       = q_26
     SOCS3RNAbasal_outer         = 1
     init_EpoRJAK2_H838          = q_4
     offset_tEpoR_ib_12          = 0
     scale_CISRNA_H838           = q_37
     scale_CISRNA_foldA_H838     = q_38
     scale_CISRNA_foldB_H838     = q_39
     scale_CISRNA_foldC_H838     = q_40
     scale_SOCS3RNA_H838         = q_41
     scale_pEpoR_ib_1            = q_5
     scale_pEpoR_ib_11           = q_6
     scale_pEpoR_ib_12           = q_7
     scale_pEpoR_ib_2            = q_8
     scale_pEpoR_ib_5            = q_9
     scale_pEpoR_ib_6            = q_10
     scale_pEpoR_ib_7            = q_11
     scale_pEpoR_ib_cera1        = q_12
     scale_pEpoR_ib_cera2        = q_13
     scale_pJAK2_ib_11           = q_14
     scale_pJAK2_ib_12           = q_15
     scale_pJAK2_ib_2            = q_16
     scale_pJAK2_ib_3            = q_17
     scale_pJAK2_ib_5            = q_18
     scale_pJAK2_ib_7            = q_19
     scale_pJAK2_ib_cera1        = q_20
     scale_pJAK2_ib_cera2        = q_21
     scale_pSTAT5_ib_1           = 1
     scale_pSTAT5_ib_3           = q_27
     scale_pSTAT5_ib_4           = q_28
     scale_pSTAT5_ib_5           = q_29
     scale_pSTAT5_ib_6           = q_30
     scale_pSTAT5_ib_8           = q_31
     scale_pSTAT5_ib_9           = q_32
     scale_pSTAT5_ib_cera1       = q_33
     scale_pSTAT5_ib_cera2       = q_34
     scale_tEpoR_ib_12           = 1
     scale_tSTAT5_ib_8           = q_35
     scale_tSTAT5_ib_9           = q_36

   Invariants:
     q_22 = Relto_CFUE_CISHRNAbasal*scale_pSTAT5_ib_1/Relto_CFUE_CISHRNAeqm
     q_23 = Relto_CFUE_CISHRNAeqm*Relto_CFUE_CISeqm/scale_pSTAT5_ib_1
     q_24 = Relto_CFUE_SOCS3RNAbasal*exp(Relto_CFUE_SOCS3prom*SOCS3prom_outer*log(s
            cale_pSTAT5_ib_1))/Relto_CFUE_SOCS3RNAeqm
     q_25 = Relto_CFUE_SOCS3RNAeqm*Relto_CFUE_SOCS3eqm*exp(-
            Relto_CFUE_SOCS3prom*SOCS3prom_outer*log(scale_pSTAT5_ib_1))
     q_26 = Relto_CFUE_init_STAT5*scale_pSTAT5_ib_1
     q_27 = scale_pSTAT5_ib_3/scale_pSTAT5_ib_1
     q_28 = scale_pSTAT5_ib_4/scale_pSTAT5_ib_1
     q_29 = scale_pSTAT5_ib_5/scale_pSTAT5_ib_1
     q_30 = scale_pSTAT5_ib_6/scale_pSTAT5_ib_1
     q_31 = scale_pSTAT5_ib_8/scale_pSTAT5_ib_1
     q_32 = scale_pSTAT5_ib_9/scale_pSTAT5_ib_1
     q_33 = scale_pSTAT5_ib_cera1/scale_pSTAT5_ib_1
     q_34 = scale_pSTAT5_ib_cera2/scale_pSTAT5_ib_1
     q_35 = scale_tSTAT5_ib_8/scale_pSTAT5_ib_1
     q_36 = scale_tSTAT5_ib_9/scale_pSTAT5_ib_1
     q_37 = Relto_CFUE_CISHRNAeqm*scale_CISRNA_H838/scale_pSTAT5_ib_1
     q_38 = Relto_CFUE_CISHRNAeqm*scale_CISRNA_foldA_H838/scale_pSTAT5_ib_1
     q_39 = Relto_CFUE_CISHRNAeqm*scale_CISRNA_foldB_H838/scale_pSTAT5_ib_1
     q_40 = Relto_CFUE_CISHRNAeqm*scale_CISRNA_foldC_H838/scale_pSTAT5_ib_1
     q_41 = Relto_CFUE_SOCS3RNAeqm*scale_SOCS3RNA_H838*exp(-
            Relto_CFUE_SOCS3prom*SOCS3prom_outer*log(scale_pSTAT5_ib_1))
     q_1  = ReltoH838_init_EpoRJAK2_H838*Relto_CFUE_PTPactEPOR*init_EpoRJAK2_H838/(
            ReltoH838_init_EpoRJAK2_H838*init_EpoRJAK2_H838 + offset_tEpoR_ib_12)
     q_2  = ReltoH838_init_EpoRJAK2_H838^2*Relto_CFUE_STAT5actEPOR*init_EpoRJAK2_H8
            38^2/(ReltoH838_init_EpoRJAK2_H838*init_EpoRJAK2_H838 +
            offset_tEpoR_ib_12)^2
     q_3  = ReltoH838_init_EpoRJAK2_H838*Relto_CFUE_STAT5actJAK2*init_EpoRJAK2_H838
            /(ReltoH838_init_EpoRJAK2_H838*init_EpoRJAK2_H838 + offset_tEpoR_ib_12)
     q_4  = (ReltoH838_init_EpoRJAK2_H838*init_EpoRJAK2_H838 +
            offset_tEpoR_ib_12)/ReltoH838_init_EpoRJAK2_H838
     q_5  = ReltoH838_init_EpoRJAK2_H838*init_EpoRJAK2_H838*scale_pEpoR_ib_1/(Relto
            H838_init_EpoRJAK2_H838*init_EpoRJAK2_H838 + offset_tEpoR_ib_12)
     q_6  = ReltoH838_init_EpoRJAK2_H838*init_EpoRJAK2_H838*scale_pEpoR_ib_11/(Relt
            oH838_init_EpoRJAK2_H838*init_EpoRJAK2_H838 + offset_tEpoR_ib_12)
     q_7  = ReltoH838_init_EpoRJAK2_H838*init_EpoRJAK2_H838*scale_pEpoR_ib_12/(Relt
            oH838_init_EpoRJAK2_H838*init_EpoRJAK2_H838 + offset_tEpoR_ib_12)
     q_8  = ReltoH838_init_EpoRJAK2_H838*init_EpoRJAK2_H838*scale_pEpoR_ib_2/(Relto
            H838_init_EpoRJAK2_H838*init_EpoRJAK2_H838 + offset_tEpoR_ib_12)
     q_9  = ReltoH838_init_EpoRJAK2_H838*init_EpoRJAK2_H838*scale_pEpoR_ib_5/(Relto
            H838_init_EpoRJAK2_H838*init_EpoRJAK2_H838 + offset_tEpoR_ib_12)
     q_10 = ReltoH838_init_EpoRJAK2_H838*init_EpoRJAK2_H838*scale_pEpoR_ib_6/(Relto
            H838_init_EpoRJAK2_H838*init_EpoRJAK2_H838 + offset_tEpoR_ib_12)
     q_11 = ReltoH838_init_EpoRJAK2_H838*init_EpoRJAK2_H838*scale_pEpoR_ib_7/(Relto
            H838_init_EpoRJAK2_H838*init_EpoRJAK2_H838 + offset_tEpoR_ib_12)
     q_12 = ReltoH838_init_EpoRJAK2_H838*init_EpoRJAK2_H838*scale_pEpoR_ib_cera1/(R
            eltoH838_init_EpoRJAK2_H838*init_EpoRJAK2_H838 + offset_tEpoR_ib_12)
     q_13 = ReltoH838_init_EpoRJAK2_H838*init_EpoRJAK2_H838*scale_pEpoR_ib_cera2/(R
            eltoH838_init_EpoRJAK2_H838*init_EpoRJAK2_H838 + offset_tEpoR_ib_12)
     q_14 = ReltoH838_init_EpoRJAK2_H838*init_EpoRJAK2_H838*scale_pJAK2_ib_11/(Relt
            oH838_init_EpoRJAK2_H838*init_EpoRJAK2_H838 + offset_tEpoR_ib_12)
     q_15 = ReltoH838_init_EpoRJAK2_H838*init_EpoRJAK2_H838*scale_pJAK2_ib_12/(Relt
            oH838_init_EpoRJAK2_H838*init_EpoRJAK2_H838 + offset_tEpoR_ib_12)
     q_16 = ReltoH838_init_EpoRJAK2_H838*init_EpoRJAK2_H838*scale_pJAK2_ib_2/(Relto
            H838_init_EpoRJAK2_H838*init_EpoRJAK2_H838 + offset_tEpoR_ib_12)
     q_17 = ReltoH838_init_EpoRJAK2_H838*init_EpoRJAK2_H838*scale_pJAK2_ib_3/(Relto
            H838_init_EpoRJAK2_H838*init_EpoRJAK2_H838 + offset_tEpoR_ib_12)
     q_18 = ReltoH838_init_EpoRJAK2_H838*init_EpoRJAK2_H838*scale_pJAK2_ib_5/(Relto
            H838_init_EpoRJAK2_H838*init_EpoRJAK2_H838 + offset_tEpoR_ib_12)
     q_19 = ReltoH838_init_EpoRJAK2_H838*init_EpoRJAK2_H838*scale_pJAK2_ib_7/(Relto
            H838_init_EpoRJAK2_H838*init_EpoRJAK2_H838 + offset_tEpoR_ib_12)
     q_20 = ReltoH838_init_EpoRJAK2_H838*init_EpoRJAK2_H838*scale_pJAK2_ib_cera1/(R
            eltoH838_init_EpoRJAK2_H838*init_EpoRJAK2_H838 + offset_tEpoR_ib_12)
     q_21 = ReltoH838_init_EpoRJAK2_H838*init_EpoRJAK2_H838*scale_pJAK2_ib_cera2/(R
            eltoH838_init_EpoRJAK2_H838*init_EpoRJAK2_H838 + offset_tEpoR_ib_12)

   Sections:
     {X₁, X₉}       PTPactEPOR_outer = 1, scale_tEpoR_ib_12 = 1
     {X₂}           CISHRNAbasal_outer = 1
     {X₃}           SOCS3RNAbasal_outer = 1
     {X₄}           Relto_CFUE_CISinh = 1
     {X₅}           Relto_CFUE_JAK2EPORdeactPTP = 1
     {X₇}           Relto_CFUE_SOCS3inh = 1
     {X₁₀, X₆, X₈}  Relto_CFUE_CISHRNAeqm = 1, scale_pSTAT5_ib_1 = 1, Relto_CFUE_SOCS3RNAeqm = 1
     {X₁₁}          offset_tEpoR_ib_12 = 0
     summary(detailed=True) explains each section.

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt EpoRJAK2 = -EpoRJAK2*JAK2actEPO*epo_level/(SOCS3*SOCS3inh + 1) + EpoRpJAK2*JAK2EPORdeactPTP*PTPAct + JAK2EPORdeactPTP*PTPAct*pEpoRpJAK2
   d/dt EpoRpJAK2 = -EPORactJAK2*EpoRpJAK2/(SOCS3*SOCS3inh + 1) + EpoRJAK2*JAK2actEPO*epo_level/(SOCS3*SOCS3inh + 1) - EpoRpJAK2*JAK2EPORdeactPTP*PTPAct
   d/dt pEpoRpJAK2 = EPORactJAK2*EpoRpJAK2/(SOCS3*SOCS3inh + 1) - JAK2EPORdeactPTP*PTPAct*pEpoRpJAK2
   d/dt PTP = -PTP*PTPactEPOR*(EpoRpJAK2 + pEpoRpJAK2) + PTPAct*PTPdeact
   d/dt PTPAct = PTP*PTPactEPOR*(EpoRpJAK2 + pEpoRpJAK2) - PTPAct*PTPdeact
   d/dt STAT5 = -STAT5*STAT5actEPOR*pEpoRpJAK2^2/((CIS*CISinh + 1)*(SOCS3*SOCS3inh + 1)) - STAT5*STAT5actJAK2*(EpoRpJAK2 + pEpoRpJAK2)/(SOCS3*SOCS3inh + 1) + STAT5exp*nSTAT5
   d/dt pSTAT5 = STAT5*STAT5actEPOR*pEpoRpJAK2^2/((CIS*CISinh + 1)*(SOCS3*SOCS3inh + 1)) + STAT5*STAT5actJAK2*(EpoRpJAK2 + pEpoRpJAK2)/(SOCS3*SOCS3inh + 1) - STAT5imp*pSTAT5
   d/dt npSTAT5 = STAT5imp*pSTAT5 - nSTAT5deact*npSTAT5
   d/dt nSTAT5 = -STAT5exp*nSTAT5 + nSTAT5deact*npSTAT5
   d/dt CISHnRNA1 = CISHRNAbasal*fActD - CISHRNAdelay*CISHnRNA1 + CISHRNAeqm*CISHRNAturn*fActD*npSTAT5/vr
   d/dt CISHnRNA2 = CISHRNAdelay*CISHnRNA1 - CISHRNAdelay*CISHnRNA2
   d/dt CISHnRNA3 = CISHRNAdelay*CISHnRNA2 - CISHRNAdelay*CISHnRNA3
   d/dt CISHnRNA4 = CISHRNAdelay*CISHnRNA3 - CISHRNAdelay*CISHnRNA4
   d/dt CISHnRNA5 = CISHRNAdelay*CISHnRNA4 - CISHRNAdelay*CISHnRNA5
   d/dt CISHRNA = -CISHRNA*CISHRNAturn + CISHRNAdelay*CISHnRNA5*vr
   d/dt CIS = -CIS*CISturn + CISHRNA*CISeqm*CISturn
   d/dt SOCS3nRNA1 = SOCS3RNAbasal*fActD - SOCS3RNAdelay*SOCS3nRNA1 + SOCS3RNAeqm*SOCS3RNAturn*fActD*(npSTAT5/vr)^SOCS3prom
   d/dt SOCS3nRNA2 = SOCS3RNAdelay*SOCS3nRNA1 - SOCS3RNAdelay*SOCS3nRNA2
   d/dt SOCS3nRNA3 = SOCS3RNAdelay*SOCS3nRNA2 - SOCS3RNAdelay*SOCS3nRNA3
   d/dt SOCS3nRNA4 = SOCS3RNAdelay*SOCS3nRNA3 - SOCS3RNAdelay*SOCS3nRNA4
   d/dt SOCS3nRNA5 = SOCS3RNAdelay*SOCS3nRNA4 - SOCS3RNAdelay*SOCS3nRNA5
   d/dt SOCS3RNA = -SOCS3RNA*SOCS3RNAturn + SOCS3RNAdelay*SOCS3nRNA5*vr
   d/dt SOCS3 = -SOCS3*SOCS3turn + SOCS3RNA*SOCS3eqm*SOCS3turn + SOCS3eqmOE*SOCS3oe*SOCS3turn

Observables
-----------

.. code-block:: text

   [CFUE_Long_1]
   pJAK2_au__CFUE_Long = offset_pJAK2_long + scale_pJAK2_long*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__CFUE_Long = offset_pEpoR_long + 16*pEpoRpJAK2*scale_pEpoR_long
   CIS_au__CFUE_Long = CIS*scale_CIS_long + offset_CIS_long
   SOCS3_au__CFUE_Long = SOCS3*scale_SOCS3_long + offset_SOCS3_long
   tSTAT5_au__CFUE_Long = scale_tSTAT5_long*(STAT5 + pSTAT5)
   pSTAT5_au__CFUE_Long = offset_pSTAT5_long + pSTAT5*scale_pSTAT5_long
   STAT5_abs__CFUE_Concentrations = STAT5
   SHP1_abs__CFUE_Concentrations = PTP + PTPAct
   CIS_abs__CFUE_Concentrations = CIS
   SOCS3_abs__CFUE_Concentrations = SOCS3
   pSTAT5B_rel__CFUE_Concentrations = 100*pSTAT5/(STAT5 + pSTAT5)
   SOCS3RNA_foldA__CFUE_RNA = SOCS3RNA*scale_SOCS3RNA_foldA + offset_SOCS3RNA_CFUE
   SOCS3RNA_foldB__CFUE_RNA = SOCS3RNA*scale_SOCS3RNA_foldB + offset_SOCS3RNA_CFUE
   SOCS3RNA_foldC__CFUE_RNA = SOCS3RNA*scale_SOCS3RNA_foldC + offset_SOCS3RNA_CFUE
   CISHRNA_foldA__CFUE_RNA = CISHRNA*scale_CISRNA_foldA + offset_CISRNA_CFUE
   CISHRNA_foldB__CFUE_RNA = CISHRNA*scale_CISRNA_foldB + offset_CISRNA_CFUE
   CISHRNA_foldC__CFUE_RNA = CISHRNA*scale_CISRNA_foldC + offset_CISRNA_CFUE
   pJAK2_au__CFUE_ActD = offset_pJAK2_actd + scale_pJAK2_actd*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__CFUE_ActD = offset_pEpoR_actd + 16*pEpoRpJAK2*scale_pEpoR_actd
   tSTAT5_au__CFUE_ActD = scale_tSTAT5_actd*(STAT5 + pSTAT5)
   pSTAT5_au__CFUE_ActD = offset_pSTAT5_actd + pSTAT5*scale_pSTAT5_actd
   CIS_au__CFUE_ActD = CIS*scale_CIS_actd + offset_CIS_actd
   pJAK2_au__CFUE_SOCS3oe = offset_pJAK2_socs3oe + scale_pJAK2_socs3oe*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__CFUE_SOCS3oe = offset_pEpoR_socs3oe + 16*pEpoRpJAK2*scale_pEpoR_socs3oe
   CIS_au__CFUE_SOCS3oe = CIS*scale_CIS_socs3oe + offset_CIS_socs3oe
   SOCS3_au__CFUE_SOCS3oe = SOCS3*scale_SOCS3_socs3oe + offset_SOCS3_socs3oe
   pSTAT5_au__CFUE_SOCS3oe = offset_pSTAT5_socs3oe + pSTAT5*scale_pSTAT5_socs3oe
   pJAK2_au__CFUE_SHP1oe = offset_pJAK2_shp1oe + scale_pJAK2_shp1oe*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__CFUE_SHP1oe = offset_pEpoR_shp1oe + 16*pEpoRpJAK2*scale_pEpoR_shp1oe
   CIS_au__CFUE_SHP1oe = CIS*scale_CIS_shp1oe + offset_CIS_shp1oe
   tSTAT5_au__CFUE_SHP1oe = scale_tSTAT5_shp1oe*(STAT5 + pSTAT5)
   pSTAT5_au__CFUE_SHP1oe = offset_pSTAT5_shp1oe + pSTAT5*scale_pSTAT5_shp1oe
   tSHP1_au__CFUE_SHP1oe = scale_SHP1_shp1oe*(PTP + PTPAct)
   pJAK2_au__CFUE_DoseResp_30min = offset_pJAK2_dr30 + scale_pJAK2_dr30*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__CFUE_DoseResp_30min = offset_pEpoR_dr30 + 16*pEpoRpJAK2*scale_pEpoR_dr30
   pSTAT5_au__CFUE_DoseResp_pSTAT5_10min_fine = pSTAT5*scale_pSTAT5_dr10
   CIS_au1__CFUE_DoseResp_CIS_90min = CIS*scale1_CIS_dr90
   CIS_au2__CFUE_DoseResp_CIS_90min = CIS*scale2_CIS_dr90

   [CFUE_ActD_2]
   pJAK2_au__CFUE_ActD = offset_pJAK2_actd + scale_pJAK2_actd*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__CFUE_ActD = offset_pEpoR_actd + 16*pEpoRpJAK2*scale_pEpoR_actd
   tSTAT5_au__CFUE_ActD = scale_tSTAT5_actd*(STAT5 + pSTAT5)
   pSTAT5_au__CFUE_ActD = offset_pSTAT5_actd + pSTAT5*scale_pSTAT5_actd
   CIS_au__CFUE_ActD = CIS*scale_CIS_actd + offset_CIS_actd

   [CFUE_Fine_3]
   pJAK2_au__CFUE_Fine = offset_pJAK2_fine + scale_pJAK2_fine*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__CFUE_Fine = offset_pEpoR_fine + 16*pEpoRpJAK2*scale_pEpoR_fine
   pJAK2_au__CFUE_DoseResp_30min = offset_pJAK2_dr30 + scale_pJAK2_dr30*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__CFUE_DoseResp_30min = offset_pEpoR_dr30 + 16*pEpoRpJAK2*scale_pEpoR_dr30

   [CFUE_SOCS3oe_4]
   pJAK2_au__CFUE_SOCS3oe = offset_pJAK2_socs3oe + scale_pJAK2_socs3oe*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__CFUE_SOCS3oe = offset_pEpoR_socs3oe + 16*pEpoRpJAK2*scale_pEpoR_socs3oe
   CIS_au__CFUE_SOCS3oe = CIS*scale_CIS_socs3oe + offset_CIS_socs3oe
   SOCS3_au__CFUE_SOCS3oe = SOCS3*scale_SOCS3_socs3oe + offset_SOCS3_socs3oe
   pSTAT5_au__CFUE_SOCS3oe = offset_pSTAT5_socs3oe + pSTAT5*scale_pSTAT5_socs3oe

   [CFUE_SHP1oe_5]
   pJAK2_au__CFUE_SHP1oe = offset_pJAK2_shp1oe + scale_pJAK2_shp1oe*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__CFUE_SHP1oe = offset_pEpoR_shp1oe + 16*pEpoRpJAK2*scale_pEpoR_shp1oe
   CIS_au__CFUE_SHP1oe = CIS*scale_CIS_shp1oe + offset_CIS_shp1oe
   tSTAT5_au__CFUE_SHP1oe = scale_tSTAT5_shp1oe*(STAT5 + pSTAT5)
   pSTAT5_au__CFUE_SHP1oe = offset_pSTAT5_shp1oe + pSTAT5*scale_pSTAT5_shp1oe
   tSHP1_au__CFUE_SHP1oe = scale_SHP1_shp1oe*(PTP + PTPAct)

   [CFUE_DoseResp_7min_6]
   pJAK2_au__CFUE_DoseResp_7min = offset_pJAK2_dr7 + scale_pJAK2_dr7*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__CFUE_DoseResp_7min = offset_pEpoR_dr7 + 16*pEpoRpJAK2*scale_pEpoR_dr7

   [CFUE_DoseResp_7min_7, CFUE_DoseResp_7min_8, CFUE_DoseResp_7min_9, CFUE_DoseResp_7min_10]
   pJAK2_au__CFUE_DoseResp_7min = offset_pJAK2_dr7 + scale_pJAK2_dr7*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__CFUE_DoseResp_7min = offset_pEpoR_dr7 + 16*pEpoRpJAK2*scale_pEpoR_dr7
   pJAK2_au__CFUE_DoseResp_30min = offset_pJAK2_dr30 + scale_pJAK2_dr30*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__CFUE_DoseResp_30min = offset_pEpoR_dr30 + 16*pEpoRpJAK2*scale_pEpoR_dr30
   pSTAT5_au__CFUE_DoseResp_pSTAT5_10min_fine = pSTAT5*scale_pSTAT5_dr10
   CIS_au1__CFUE_DoseResp_CIS_90min = CIS*scale1_CIS_dr90
   CIS_au2__CFUE_DoseResp_CIS_90min = CIS*scale2_CIS_dr90

   [CFUE_DoseResp_pSTAT5_10min_fine_11]
   pSTAT5_au__CFUE_DoseResp_pSTAT5_10min_fine = pSTAT5*scale_pSTAT5_dr10

   [CFUE_RNA_ActD_noEpo_12]
   SOCS3RNA_au__CFUE_RNA_ActD_noEpo = SOCS3RNA*scale_SOCS3RNA_onlyActD + offset_SOCS3RNA_onlyActD
   CishRNA_au__CFUE_RNA_ActD_noEpo = CISHRNA*scale_CishRNA_onlyActD + offset_CishRNA_onlyActD

   [H838_L1_IB_TC_pEpoR_pSTAT5_13]
   pEpoR_au__H838_L1_IB_TC_pEpoR_pSTAT5 = offset_pEpoR_ib_1 + 16*pEpoRpJAK2*scale_pEpoR_ib_1
   pSTAT5_au__H838_L1_IB_TC_pEpoR_pSTAT5 = offset_pSTAT5_ib_1 + pSTAT5*scale_pSTAT5_ib_1
   pJAK2_au__H838_L1_IB_TC_pJAK2_pEpoR = offset_pJAK2_ib_2 + scale_pJAK2_ib_2*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__H838_L1_IB_TC_pJAK2_pEpoR = offset_pEpoR_ib_2 + 16*pEpoRpJAK2*scale_pEpoR_ib_2
   pJAK2_au__H838_L1_IB_TC_pJAK2_pSTAT5 = offset_pJAK2_ib_3 + scale_pJAK2_ib_3*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pSTAT5_au__H838_L1_IB_TC_pJAK2_pSTAT5 = offset_pSTAT5_ib_3 + pSTAT5*scale_pSTAT5_ib_3
   pSTAT5_au__H838_L1_IB_TC_pSTAT5 = offset_pSTAT5_ib_4 + pSTAT5*scale_pSTAT5_ib_4
   pJAK2_au__H838_L1_IB_TC_pJAK2_pEpoR_pSTAT5 = offset_pJAK2_ib_5 + scale_pJAK2_ib_5*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__H838_L1_IB_TC_pJAK2_pEpoR_pSTAT5 = offset_pEpoR_ib_5 + 16*pEpoRpJAK2*scale_pEpoR_ib_5
   pSTAT5_au__H838_L1_IB_TC_pJAK2_pEpoR_pSTAT5 = offset_pSTAT5_ib_5 + pSTAT5*scale_pSTAT5_ib_5

   [H838_L1_MS_TC_pSTAT5_14]
   pSTAT5_rel__H838_L1_MS_TC_pSTAT5 = 100*pSTAT5/(STAT5 + pSTAT5)

   [H838_L1_MS_DR_pSTAT5_15, H838_L1_MS_DR_pSTAT5_16, H838_L1_MS_DR_pSTAT5_17, H838_L1_MS_DR_pSTAT5_18, H838_L1_MS_DR_pSTAT5_19, H838_L1_MS_DR_pSTAT5_20, H838_L1_MS_DR_pSTAT5_21]
   pSTAT5_rel__H838_L1_MS_DR_pSTAT5 = 100*pSTAT5/(STAT5 + pSTAT5)

   [H838_L1_qRTPCR_TC_CISHRNA_22]
   CISRNA_foldA__H838_L1_qRTPCR_TC_CISHRNA = CISHRNA*scale_CISRNA_foldA_H838 + offset_CISRNA_H838
   CISRNA_foldB__H838_L1_qRTPCR_TC_CISHRNA = CISHRNA*scale_CISRNA_foldB_H838 + offset_CISRNA_H838
   CISRNA_foldC__H838_L1_qRTPCR_TC_CISHRNA = CISHRNA*scale_CISRNA_foldC_H838 + offset_CISRNA_H838

   [H838EpoR_L1_IB_TC_pSTAT5_pEpoR_23]
   pSTAT5_au__H838EpoR_L1_IB_TC_pSTAT5_pEpoR = offset_pSTAT5_ib_6 + pSTAT5*scale_pSTAT5_ib_6
   pEpoR_au__H838EpoR_L1_IB_TC_pSTAT5_pEpoR = offset_pEpoR_ib_6 + 16*pEpoRpJAK2*scale_pEpoR_ib_6
   pJAK2_au__H838EpoR_L1_IB_TC_pJAK2_pEpoR = offset_pJAK2_ib_7 + scale_pJAK2_ib_7*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__H838EpoR_L1_IB_TC_pJAK2_pEpoR = offset_pEpoR_ib_7 + 16*pEpoRpJAK2*scale_pEpoR_ib_7
   pSTAT5_au__H838EpoR_L1_IB_TC_STAT5_1 = offset_pSTAT5_ib_8 + pSTAT5*scale_pSTAT5_ib_8
   tSTAT5_au__H838EpoR_L1_IB_TC_STAT5_1 = offset_tSTAT5_ib_8 + scale_tSTAT5_ib_8*(STAT5 + pSTAT5)
   pSTAT5_au__H838EpoR_L1_IB_TC_STAT5_2 = offset_pSTAT5_ib_9 + pSTAT5*scale_pSTAT5_ib_9
   tSTAT5_au__H838EpoR_L1_IB_TC_STAT5_2 = offset_tSTAT5_ib_9 + scale_tSTAT5_ib_9*(STAT5 + pSTAT5)
   SOCS3_au__H838EpoR_L1_IB_TC_SOCS3 = SOCS3*scale_SOCS3_ib_10 + offset_SOCS3_ib_10
   pJAK2_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo = offset_pJAK2_ib_cera1 + scale_pJAK2_ib_cera1*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo = offset_pEpoR_ib_cera1 + 16*pEpoRpJAK2*scale_pEpoR_ib_cera1
   pSTAT5_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo = offset_pSTAT5_ib_cera1 + pSTAT5*scale_pSTAT5_ib_cera1
   pJAK2_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_2_epo = offset_pJAK2_ib_cera2 + scale_pJAK2_ib_cera2*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_2_epo = offset_pEpoR_ib_cera2 + 16*pEpoRpJAK2*scale_pEpoR_ib_cera2
   pSTAT5_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_2_epo = offset_pSTAT5_ib_cera2 + pSTAT5*scale_pSTAT5_ib_cera2

   [H838EpoR_L1_IB_DR_pJAK2_EpoR_24]
   pJAK2_au__H838EpoR_L1_IB_DR_pJAK2_EpoR = offset_pJAK2_ib_12 + scale_pJAK2_ib_12*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__H838EpoR_L1_IB_DR_pJAK2_EpoR = offset_pEpoR_ib_12 + 16*pEpoRpJAK2*scale_pEpoR_ib_12
   tEpoR_au__H838EpoR_L1_IB_DR_pJAK2_EpoR = offset_tEpoR_ib_12 + scale_tEpoR_ib_12*(EpoRJAK2 + EpoRpJAK2 + pEpoRpJAK2)
   SOCS3_au__H838EpoR_L1_IB_DR_SOCS3 = SOCS3*scale_SOCS3_ib_13 + offset_SOCS3_ib_13
   pSTAT5_rel__H838EpoR_L1_MS_DR_pSTAT5 = 100*pSTAT5/(STAT5 + pSTAT5)
   pJAK2_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo = offset_pJAK2_ib_cera1 + scale_pJAK2_ib_cera1*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo = offset_pEpoR_ib_cera1 + 16*pEpoRpJAK2*scale_pEpoR_ib_cera1
   pSTAT5_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo = offset_pSTAT5_ib_cera1 + pSTAT5*scale_pSTAT5_ib_cera1
   pJAK2_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_2_epo = offset_pJAK2_ib_cera2 + scale_pJAK2_ib_cera2*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_2_epo = offset_pEpoR_ib_cera2 + 16*pEpoRpJAK2*scale_pEpoR_ib_cera2
   pSTAT5_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_2_epo = offset_pSTAT5_ib_cera2 + pSTAT5*scale_pSTAT5_ib_cera2
   CishRNA_rep1_au__H838EpoR_L1_qRTPCR_TC_Cish_SOCS3 = CISHRNA*scale_CISRNA_H838 + offset_CISRNA_H838
   CishRNA_rep2_au__H838EpoR_L1_qRTPCR_TC_Cish_SOCS3 = CISHRNA*scale_CISRNA_H838 + offset_CISRNA_H838
   CishRNA_rep3_au__H838EpoR_L1_qRTPCR_TC_Cish_SOCS3 = CISHRNA*scale_CISRNA_H838 + offset_CISRNA_H838
   SOCS3RNA_rep1_au__H838EpoR_L1_qRTPCR_TC_Cish_SOCS3 = SOCS3RNA*scale_SOCS3RNA_H838 + offset_SOCS3RNA_H838
   SOCS3RNA_rep2_au__H838EpoR_L1_qRTPCR_TC_Cish_SOCS3 = SOCS3RNA*scale_SOCS3RNA_H838 + offset_SOCS3RNA_H838
   SOCS3RNA_rep3_au__H838EpoR_L1_qRTPCR_TC_Cish_SOCS3 = SOCS3RNA*scale_SOCS3RNA_H838 + offset_SOCS3RNA_H838
   pJAK2_au__H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR = offset_pJAK2_ib_11 + scale_pJAK2_ib_11*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR = offset_pEpoR_ib_11 + 16*pEpoRpJAK2*scale_pEpoR_ib_11

   [H838EpoR_L1_IB_DR_pJAK2_EpoR_25, H838EpoR_L1_IB_DR_pJAK2_EpoR_26, H838EpoR_L1_IB_DR_pJAK2_EpoR_27, H838EpoR_L1_IB_DR_pJAK2_EpoR_28, H838EpoR_L1_IB_DR_pJAK2_EpoR_29, H838EpoR_L1_IB_DR_pJAK2_EpoR_30, H838EpoR_L1_IB_DR_pJAK2_EpoR_31, H838EpoR_L1_IB_DR_pJAK2_EpoR_32]
   pJAK2_au__H838EpoR_L1_IB_DR_pJAK2_EpoR = offset_pJAK2_ib_12 + scale_pJAK2_ib_12*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__H838EpoR_L1_IB_DR_pJAK2_EpoR = offset_pEpoR_ib_12 + 16*pEpoRpJAK2*scale_pEpoR_ib_12
   tEpoR_au__H838EpoR_L1_IB_DR_pJAK2_EpoR = offset_tEpoR_ib_12 + scale_tEpoR_ib_12*(EpoRJAK2 + EpoRpJAK2 + pEpoRpJAK2)
   SOCS3_au__H838EpoR_L1_IB_DR_SOCS3 = SOCS3*scale_SOCS3_ib_13 + offset_SOCS3_ib_13
   pSTAT5_rel__H838EpoR_L1_MS_DR_pSTAT5 = 100*pSTAT5/(STAT5 + pSTAT5)

   [H838EpoR_L1_IB_TC_SOCS3_33]
   SOCS3_au__H838EpoR_L1_IB_TC_SOCS3 = SOCS3*scale_SOCS3_ib_10 + offset_SOCS3_ib_10

   [H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_34, H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_35]
   pJAK2_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo = offset_pJAK2_ib_cera1 + scale_pJAK2_ib_cera1*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo = offset_pEpoR_ib_cera1 + 16*pEpoRpJAK2*scale_pEpoR_ib_cera1
   pSTAT5_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo = offset_pSTAT5_ib_cera1 + pSTAT5*scale_pSTAT5_ib_cera1
   pJAK2_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_2_epo = offset_pJAK2_ib_cera2 + scale_pJAK2_ib_cera2*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_2_epo = offset_pEpoR_ib_cera2 + 16*pEpoRpJAK2*scale_pEpoR_ib_cera2
   pSTAT5_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_2_epo = offset_pSTAT5_ib_cera2 + pSTAT5*scale_pSTAT5_ib_cera2
   pJAK2_au__H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR = offset_pJAK2_ib_11 + scale_pJAK2_ib_11*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR = offset_pEpoR_ib_11 + 16*pEpoRpJAK2*scale_pEpoR_ib_11

   [H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_36, H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_37, H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_38, H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_39]
   pJAK2_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo = offset_pJAK2_ib_cera1 + scale_pJAK2_ib_cera1*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo = offset_pEpoR_ib_cera1 + 16*pEpoRpJAK2*scale_pEpoR_ib_cera1
   pSTAT5_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo = offset_pSTAT5_ib_cera1 + pSTAT5*scale_pSTAT5_ib_cera1
   pJAK2_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_2_epo = offset_pJAK2_ib_cera2 + scale_pJAK2_ib_cera2*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_2_epo = offset_pEpoR_ib_cera2 + 16*pEpoRpJAK2*scale_pEpoR_ib_cera2
   pSTAT5_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_2_epo = offset_pSTAT5_ib_cera2 + pSTAT5*scale_pSTAT5_ib_cera2

   [H838EpoR_L1_qRTPCR_TC_Cish_SOCS3_40, H838EpoR_L1_qRTPCR_TC_Cish_SOCS3_41]
   CishRNA_rep1_au__H838EpoR_L1_qRTPCR_TC_Cish_SOCS3 = CISHRNA*scale_CISRNA_H838 + offset_CISRNA_H838
   CishRNA_rep2_au__H838EpoR_L1_qRTPCR_TC_Cish_SOCS3 = CISHRNA*scale_CISRNA_H838 + offset_CISRNA_H838
   CishRNA_rep3_au__H838EpoR_L1_qRTPCR_TC_Cish_SOCS3 = CISHRNA*scale_CISRNA_H838 + offset_CISRNA_H838
   SOCS3RNA_rep1_au__H838EpoR_L1_qRTPCR_TC_Cish_SOCS3 = SOCS3RNA*scale_SOCS3RNA_H838 + offset_SOCS3RNA_H838
   SOCS3RNA_rep2_au__H838EpoR_L1_qRTPCR_TC_Cish_SOCS3 = SOCS3RNA*scale_SOCS3RNA_H838 + offset_SOCS3RNA_H838
   SOCS3RNA_rep3_au__H838EpoR_L1_qRTPCR_TC_Cish_SOCS3 = SOCS3RNA*scale_SOCS3RNA_H838 + offset_SOCS3RNA_H838

   [H838EpoR_L1_qRTPCR_ActD_noEpo_42]
   SOCS3RNA_au__H838EpoR_L1_qRTPCR_ActD_noEpo = SOCS3RNA*scale_SOCS3RNA_H838 + offset_SOCS3RNA_H838
   CishRNA_au__H838EpoR_L1_qRTPCR_ActD_noEpo = CISHRNA*scale_CISRNA_H838 + offset_CISRNA_H838

   [H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_43, H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_44, H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_45]
   pJAK2_au__H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR = offset_pJAK2_ib_11 + scale_pJAK2_ib_11*(2*EpoRpJAK2 + 2*pEpoRpJAK2)
   pEpoR_au__H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR = offset_pEpoR_ib_11 + 16*pEpoRpJAK2*scale_pEpoR_ib_11

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   EpoRpJAK2 = 0
   pEpoRpJAK2 = 0
   PTPAct = 0
   pSTAT5 = 0
   npSTAT5 = 0
   nSTAT5 = 0

   [CFUE_Long_1]
   JAK2actEPO = JAK2actEPO_outer
   epo_level = 1/8000000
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
   fActD = 1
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
   EpoRJAK2 = init_EpoRJAK2
   PTP = init_PTP
   STAT5 = init_STAT5
   CISHnRNA1 = CISHRNAbasal_outer/CISHRNAdelay_outer
   CISHnRNA2 = CISHRNAbasal_outer/CISHRNAdelay_outer
   CISHnRNA3 = CISHRNAbasal_outer/CISHRNAdelay_outer
   CISHnRNA4 = CISHRNAbasal_outer/CISHRNAdelay_outer
   CISHnRNA5 = CISHRNAbasal_outer/CISHRNAdelay_outer
   CISHRNA = 11*CISHRNAbasal_outer/(16*CISHRNAturn_outer)
   CIS = 11*CISHRNAbasal_outer*CISeqm_outer/(16*CISHRNAturn_outer)
   SOCS3nRNA1 = SOCS3RNAbasal_outer/SOCS3RNAdelay_outer
   SOCS3nRNA2 = SOCS3RNAbasal_outer/SOCS3RNAdelay_outer
   SOCS3nRNA3 = SOCS3RNAbasal_outer/SOCS3RNAdelay_outer
   SOCS3nRNA4 = SOCS3RNAbasal_outer/SOCS3RNAdelay_outer
   SOCS3nRNA5 = SOCS3RNAbasal_outer/SOCS3RNAdelay_outer
   SOCS3RNA = 11*SOCS3RNAbasal_outer/(16*SOCS3RNAturn_outer)
   SOCS3 = 11*SOCS3RNAbasal_outer*SOCS3eqm_outer/(16*SOCS3RNAturn_outer)

   [CFUE_ActD_2]
   JAK2actEPO = JAK2actEPO_outer
   epo_level = 1/8000000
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
   fActD = ActDres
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
   EpoRJAK2 = init_EpoRJAK2
   PTP = init_PTP
   STAT5 = init_STAT5
   CISHnRNA1 = ActDres*CISHRNAbasal_outer/CISHRNAdelay_outer
   CISHnRNA2 = ActDres*CISHRNAbasal_outer/CISHRNAdelay_outer
   CISHnRNA3 = ActDres*CISHRNAbasal_outer/CISHRNAdelay_outer
   CISHnRNA4 = ActDres*CISHRNAbasal_outer/CISHRNAdelay_outer
   CISHnRNA5 = ActDres*CISHRNAbasal_outer/CISHRNAdelay_outer
   CISHRNA = 11*ActDres*CISHRNAbasal_outer/(16*CISHRNAturn_outer)
   CIS = 11*ActDres*CISHRNAbasal_outer*CISeqm_outer/(16*CISHRNAturn_outer)
   SOCS3nRNA1 = ActDres*SOCS3RNAbasal_outer/SOCS3RNAdelay_outer
   SOCS3nRNA2 = ActDres*SOCS3RNAbasal_outer/SOCS3RNAdelay_outer
   SOCS3nRNA3 = ActDres*SOCS3RNAbasal_outer/SOCS3RNAdelay_outer
   SOCS3nRNA4 = ActDres*SOCS3RNAbasal_outer/SOCS3RNAdelay_outer
   SOCS3nRNA5 = ActDres*SOCS3RNAbasal_outer/SOCS3RNAdelay_outer
   SOCS3RNA = 11*ActDres*SOCS3RNAbasal_outer/(16*SOCS3RNAturn_outer)
   SOCS3 = 11*ActDres*SOCS3RNAbasal_outer*SOCS3eqm_outer/(16*SOCS3RNAturn_outer)

   [CFUE_Fine_3]
   JAK2actEPO = JAK2actEPO_outer
   epo_level = 1/800000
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
   fActD = 1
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
   EpoRJAK2 = init_EpoRJAK2
   PTP = init_PTP
   STAT5 = init_STAT5
   CISHnRNA1 = CISHRNAbasal_outer/CISHRNAdelay_outer
   CISHnRNA2 = CISHRNAbasal_outer/CISHRNAdelay_outer
   CISHnRNA3 = CISHRNAbasal_outer/CISHRNAdelay_outer
   CISHnRNA4 = CISHRNAbasal_outer/CISHRNAdelay_outer
   CISHnRNA5 = CISHRNAbasal_outer/CISHRNAdelay_outer
   CISHRNA = 11*CISHRNAbasal_outer/(16*CISHRNAturn_outer)
   CIS = 11*CISHRNAbasal_outer*CISeqm_outer/(16*CISHRNAturn_outer)
   SOCS3nRNA1 = SOCS3RNAbasal_outer/SOCS3RNAdelay_outer
   SOCS3nRNA2 = SOCS3RNAbasal_outer/SOCS3RNAdelay_outer
   SOCS3nRNA3 = SOCS3RNAbasal_outer/SOCS3RNAdelay_outer
   SOCS3nRNA4 = SOCS3RNAbasal_outer/SOCS3RNAdelay_outer
   SOCS3nRNA5 = SOCS3RNAbasal_outer/SOCS3RNAdelay_outer
   SOCS3RNA = 11*SOCS3RNAbasal_outer/(16*SOCS3RNAturn_outer)
   SOCS3 = 11*SOCS3RNAbasal_outer*SOCS3eqm_outer/(16*SOCS3RNAturn_outer)

   [CFUE_SOCS3oe_4]
   JAK2actEPO = JAK2actEPO_outer
   epo_level = 1/8000000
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
   fActD = 1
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
   EpoRJAK2 = init_EpoRJAK2
   PTP = init_PTP
   STAT5 = init_STAT5
   CISHnRNA1 = CISHRNAbasal_outer/CISHRNAdelay_outer
   CISHnRNA2 = CISHRNAbasal_outer/CISHRNAdelay_outer
   CISHnRNA3 = CISHRNAbasal_outer/CISHRNAdelay_outer
   CISHnRNA4 = CISHRNAbasal_outer/CISHRNAdelay_outer
   CISHnRNA5 = CISHRNAbasal_outer/CISHRNAdelay_outer
   CISHRNA = 11*CISHRNAbasal_outer/(16*CISHRNAturn_outer)
   CIS = 11*CISHRNAbasal_outer*CISeqm_outer/(16*CISHRNAturn_outer)
   SOCS3nRNA1 = SOCS3RNAbasal_outer/SOCS3RNAdelay_outer
   SOCS3nRNA2 = SOCS3RNAbasal_outer/SOCS3RNAdelay_outer
   SOCS3nRNA3 = SOCS3RNAbasal_outer/SOCS3RNAdelay_outer
   SOCS3nRNA4 = SOCS3RNAbasal_outer/SOCS3RNAdelay_outer
   SOCS3nRNA5 = SOCS3RNAbasal_outer/SOCS3RNAdelay_outer
   SOCS3RNA = 11*SOCS3RNAbasal_outer/(16*SOCS3RNAturn_outer)
   SOCS3 = 11*SOCS3RNAbasal_outer*SOCS3eqm_outer/(16*SOCS3RNAturn_outer) + SOCS3eqmOE

   [CFUE_SHP1oe_5]
   JAK2actEPO = JAK2actEPO_outer
   epo_level = 1/8000000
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
   fActD = 1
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
   EpoRJAK2 = init_EpoRJAK2
   PTP = init_PTP*(SHP1proOE + 1)
   STAT5 = init_STAT5
   CISHnRNA1 = CISHRNAbasal_outer/CISHRNAdelay_outer
   CISHnRNA2 = CISHRNAbasal_outer/CISHRNAdelay_outer
   CISHnRNA3 = CISHRNAbasal_outer/CISHRNAdelay_outer
   CISHnRNA4 = CISHRNAbasal_outer/CISHRNAdelay_outer
   CISHnRNA5 = CISHRNAbasal_outer/CISHRNAdelay_outer
   CISHRNA = 11*CISHRNAbasal_outer/(16*CISHRNAturn_outer)
   CIS = 11*CISHRNAbasal_outer*CISeqm_outer/(16*CISHRNAturn_outer)
   SOCS3nRNA1 = SOCS3RNAbasal_outer/SOCS3RNAdelay_outer
   SOCS3nRNA2 = SOCS3RNAbasal_outer/SOCS3RNAdelay_outer
   SOCS3nRNA3 = SOCS3RNAbasal_outer/SOCS3RNAdelay_outer
   SOCS3nRNA4 = SOCS3RNAbasal_outer/SOCS3RNAdelay_outer
   SOCS3nRNA5 = SOCS3RNAbasal_outer/SOCS3RNAdelay_outer
   SOCS3RNA = 11*SOCS3RNAbasal_outer/(16*SOCS3RNAturn_outer)
   SOCS3 = 11*SOCS3RNAbasal_outer*SOCS3eqm_outer/(16*SOCS3RNAturn_outer)

   [CFUE_DoseResp_7min_6]
   JAK2actEPO = JAK2actEPO_outer
   epo_level = 1/40000

   ... 1916 more lines, see the download

Conditions
----------

.. code-block:: text

   CFUE_Long_1
   CFUE_ActD_2
   CFUE_Fine_3
   CFUE_SOCS3oe_4
   CFUE_SHP1oe_5
   CFUE_DoseResp_7min_6
   CFUE_DoseResp_7min_7
   CFUE_DoseResp_7min_8
   CFUE_DoseResp_7min_9
   CFUE_DoseResp_7min_10
   CFUE_DoseResp_pSTAT5_10min_fine_11
   CFUE_RNA_ActD_noEpo_12
   H838_L1_IB_TC_pEpoR_pSTAT5_13
   H838_L1_MS_TC_pSTAT5_14
   H838_L1_MS_DR_pSTAT5_15
   H838_L1_MS_DR_pSTAT5_16
   H838_L1_MS_DR_pSTAT5_17
   H838_L1_MS_DR_pSTAT5_18
   H838_L1_MS_DR_pSTAT5_19
   H838_L1_MS_DR_pSTAT5_20
   H838_L1_MS_DR_pSTAT5_21
   H838_L1_qRTPCR_TC_CISHRNA_22
   H838EpoR_L1_IB_TC_pSTAT5_pEpoR_23
   H838EpoR_L1_IB_DR_pJAK2_EpoR_24
   H838EpoR_L1_IB_DR_pJAK2_EpoR_25
   H838EpoR_L1_IB_DR_pJAK2_EpoR_26
   H838EpoR_L1_IB_DR_pJAK2_EpoR_27
   H838EpoR_L1_IB_DR_pJAK2_EpoR_28
   H838EpoR_L1_IB_DR_pJAK2_EpoR_29
   H838EpoR_L1_IB_DR_pJAK2_EpoR_30
   H838EpoR_L1_IB_DR_pJAK2_EpoR_31
   H838EpoR_L1_IB_DR_pJAK2_EpoR_32
   H838EpoR_L1_IB_TC_SOCS3_33
   H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_34
   H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_35
   H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_36
   H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_37
   H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_38
   H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_39
   H838EpoR_L1_qRTPCR_TC_Cish_SOCS3_40
   H838EpoR_L1_qRTPCR_TC_Cish_SOCS3_41
   H838EpoR_L1_qRTPCR_ActD_noEpo_42
   H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_43
   H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_44
   H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_45
