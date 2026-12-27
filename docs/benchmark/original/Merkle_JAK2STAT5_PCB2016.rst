:orphan:

Merkle_JAK2STAT5_PCB2016
========================

:doc:`Benchmark <../../benchmark>`, PEtab, as published

The problem is not part of the PEtab benchmark collection. It is the Data2Dynamics example of this name, exported to PEtab.

:download:`PEtab problem <../files/original_Merkle_JAK2STAT5_PCB2016.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("original_Merkle_JAK2STAT5_PCB2016/Merkle_JAK2STAT5_PCB2016.yaml")
   res = si.detect(m, reconstruct=True)
   print(res)
   if not res.identifiable:
       print(res.reduce())

The download does not contain the measured values: placeholders stand in for them, which the
structural analysis does not read.

Result
------

.. code-block:: text

   Result:  rank 174 / 176  |  2 non-identifiable directions

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(init_EpoRJAK2_H838_outer) :  + init_EpoRJAK2_H838_outer
         ξ(init_EpoRJAK2_outer)      :  + init_EpoRJAK2_outer

   Translations:
     X₂  (exact)
         ξ(offset_tEpoR_ib_12_outer) :  + 1
         ξ(scale_tEpoR_ib_12_outer)  :  - 1

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 2 of 2 directions.

   Trafo (non-identity entries)
     init_EpoRJAK2_H838_outer = 1
     offset_tEpoR_ib_12_outer = q_1
     scale_tEpoR_ib_12_outer  = 0

   Invariants:
     q_1 = offset_tEpoR_ib_12_outer + scale_tEpoR_ib_12_outer

   Sections:
     {X₁}  init_EpoRJAK2_H838_outer = 1
     {X₂}  scale_tEpoR_ib_12_outer = 0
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
   pJAK2_au__CFUE_Long = offset_pJAK2_long_outer + scale_pJAK2_long_outer*(2*EpoRpJAK2 + 2*pEpoRpJAK2)/init_EpoRJAK2_outer
   pEpoR_au__CFUE_Long = offset_pEpoR_long_outer + 16*pEpoRpJAK2*scale_pEpoR_long_outer/init_EpoRJAK2_outer
   CIS_au__CFUE_Long = CIS*scale_CIS_long_outer/CISeqm_outer + offset_CIS_long_outer
   SOCS3_au__CFUE_Long = SOCS3*scale_SOCS3_long_outer/SOCS3eqm_outer + offset_SOCS3_long_outer
   tSTAT5_au__CFUE_Long = scale_tSTAT5_long_outer*(STAT5 + pSTAT5)/init_STAT5_outer
   pSTAT5_au__CFUE_Long = offset_pSTAT5_long_outer + pSTAT5*scale_pSTAT5_long_outer/init_STAT5_outer

   [CFUE_Concentrations_2]
   STAT5_abs__CFUE_Concentrations = STAT5
   SHP1_abs__CFUE_Concentrations = PTP + PTPAct
   CIS_abs__CFUE_Concentrations = CIS
   SOCS3_abs__CFUE_Concentrations = SOCS3
   pSTAT5B_rel__CFUE_Concentrations = 100*pSTAT5/(STAT5 + pSTAT5)

   [CFUE_RNA_3]
   SOCS3RNA_foldA__CFUE_RNA = SOCS3RNA*scale_SOCS3RNA_foldA_outer + offset_SOCS3RNA_CFUE_outer
   SOCS3RNA_foldB__CFUE_RNA = SOCS3RNA*scale_SOCS3RNA_foldB_outer + offset_SOCS3RNA_CFUE_outer
   SOCS3RNA_foldC__CFUE_RNA = SOCS3RNA*scale_SOCS3RNA_foldC_outer + offset_SOCS3RNA_CFUE_outer
   CISHRNA_foldA__CFUE_RNA = CISHRNA*scale_CISRNA_foldA_outer + offset_CISRNA_CFUE_outer
   CISHRNA_foldB__CFUE_RNA = CISHRNA*scale_CISRNA_foldB_outer + offset_CISRNA_CFUE_outer
   CISHRNA_foldC__CFUE_RNA = CISHRNA*scale_CISRNA_foldC_outer + offset_CISRNA_CFUE_outer

   [CFUE_ActD_4, CFUE_ActD_5]
   pJAK2_au__CFUE_ActD = offset_pJAK2_actd_outer + scale_pJAK2_actd_outer*(2*EpoRpJAK2 + 2*pEpoRpJAK2)/init_EpoRJAK2_outer
   pEpoR_au__CFUE_ActD = offset_pEpoR_actd_outer + 16*pEpoRpJAK2*scale_pEpoR_actd_outer/init_EpoRJAK2_outer
   tSTAT5_au__CFUE_ActD = scale_tSTAT5_actd_outer*(STAT5 + pSTAT5)/init_STAT5_outer
   pSTAT5_au__CFUE_ActD = offset_pSTAT5_actd_outer + pSTAT5*scale_pSTAT5_actd_outer/init_STAT5_outer
   CIS_au__CFUE_ActD = CIS*scale_CIS_actd_outer/CISeqm_outer + offset_CIS_actd_outer

   [CFUE_Fine_6]
   pJAK2_au__CFUE_Fine = offset_pJAK2_fine_outer + scale_pJAK2_fine_outer*(2*EpoRpJAK2 + 2*pEpoRpJAK2)/init_EpoRJAK2_outer
   pEpoR_au__CFUE_Fine = offset_pEpoR_fine_outer + 16*pEpoRpJAK2*scale_pEpoR_fine_outer/init_EpoRJAK2_outer

   [CFUE_SOCS3oe_7, CFUE_SOCS3oe_8]
   pJAK2_au__CFUE_SOCS3oe = offset_pJAK2_socs3oe_outer + scale_pJAK2_socs3oe_outer*(2*EpoRpJAK2 + 2*pEpoRpJAK2)/init_EpoRJAK2_outer
   pEpoR_au__CFUE_SOCS3oe = offset_pEpoR_socs3oe_outer + 16*pEpoRpJAK2*scale_pEpoR_socs3oe_outer/init_EpoRJAK2_outer
   CIS_au__CFUE_SOCS3oe = CIS*scale_CIS_socs3oe_outer/CISeqm_outer + offset_CIS_socs3oe_outer
   SOCS3_au__CFUE_SOCS3oe = SOCS3*scale_SOCS3_socs3oe_outer/SOCS3eqm_outer + offset_SOCS3_socs3oe_outer
   pSTAT5_au__CFUE_SOCS3oe = offset_pSTAT5_socs3oe_outer + pSTAT5*scale_pSTAT5_socs3oe_outer/init_STAT5_outer

   [CFUE_SHP1oe_9]
   pJAK2_au__CFUE_SHP1oe = offset_pJAK2_shp1oe_outer + scale_pJAK2_shp1oe_outer*(2*EpoRpJAK2 + 2*pEpoRpJAK2)/init_EpoRJAK2_outer
   pEpoR_au__CFUE_SHP1oe = offset_pEpoR_shp1oe_outer + 16*pEpoRpJAK2*scale_pEpoR_shp1oe_outer/init_EpoRJAK2_outer
   CIS_au__CFUE_SHP1oe = CIS*scale_CIS_shp1oe_outer/CISeqm_outer + offset_CIS_shp1oe_outer
   tSTAT5_au__CFUE_SHP1oe = scale_tSTAT5_shp1oe_outer*(STAT5 + pSTAT5)/init_STAT5_outer
   pSTAT5_au__CFUE_SHP1oe = offset_pSTAT5_shp1oe_outer + pSTAT5*scale_pSTAT5_shp1oe_outer/init_STAT5_outer
   tSHP1_au__CFUE_SHP1oe = scale_SHP1_shp1oe_outer*(PTP + PTPAct)/init_PTP_outer

   [CFUE_SHP1oe_10]
   pJAK2_au__CFUE_SHP1oe = offset_pJAK2_shp1oe_outer + scale_pJAK2_shp1oe_outer*(2*EpoRpJAK2 + 2*pEpoRpJAK2)/init_EpoRJAK2_outer
   pEpoR_au__CFUE_SHP1oe = offset_pEpoR_shp1oe_outer + 16*pEpoRpJAK2*scale_pEpoR_shp1oe_outer/init_EpoRJAK2_outer
   CIS_au__CFUE_SHP1oe = CIS*scale_CIS_shp1oe_outer/CISeqm_outer + offset_CIS_shp1oe_outer
   tSTAT5_au__CFUE_SHP1oe = scale_tSTAT5_shp1oe_outer*(STAT5 + pSTAT5)/init_STAT5_outer
   pSTAT5_au__CFUE_SHP1oe = offset_pSTAT5_shp1oe_outer + pSTAT5*scale_pSTAT5_shp1oe_outer/init_STAT5_outer
   tSHP1_au__CFUE_SHP1oe = scale_SHP1_shp1oe_outer*(PTP + PTPAct)/init_PTP_outer

   [CFUE_DoseResp_7min_11, CFUE_DoseResp_7min_12, CFUE_DoseResp_7min_13, CFUE_DoseResp_7min_14, CFUE_DoseResp_7min_15]
   pJAK2_au__CFUE_DoseResp_7min = offset_pJAK2_dr7_outer + scale_pJAK2_dr7_outer*(2*EpoRpJAK2 + 2*pEpoRpJAK2)/init_EpoRJAK2_outer
   pEpoR_au__CFUE_DoseResp_7min = offset_pEpoR_dr7_outer + 16*pEpoRpJAK2*scale_pEpoR_dr7_outer/init_EpoRJAK2_outer

   [CFUE_DoseResp_30min_16, CFUE_DoseResp_30min_17, CFUE_DoseResp_30min_18, CFUE_DoseResp_30min_19, CFUE_DoseResp_30min_20, CFUE_DoseResp_30min_21]
   pJAK2_au__CFUE_DoseResp_30min = offset_pJAK2_dr30_outer + scale_pJAK2_dr30_outer*(2*EpoRpJAK2 + 2*pEpoRpJAK2)/init_EpoRJAK2_outer
   pEpoR_au__CFUE_DoseResp_30min = offset_pEpoR_dr30_outer + 16*pEpoRpJAK2*scale_pEpoR_dr30_outer/init_EpoRJAK2_outer

   [CFUE_DoseResp_pSTAT5_10min_fine_22, CFUE_DoseResp_pSTAT5_10min_fine_23, CFUE_DoseResp_pSTAT5_10min_fine_24, CFUE_DoseResp_pSTAT5_10min_fine_25, CFUE_DoseResp_pSTAT5_10min_fine_26, CFUE_DoseResp_pSTAT5_10min_fine_27]
   pSTAT5_au__CFUE_DoseResp_pSTAT5_10min_fine = pSTAT5*scale_pSTAT5_dr10_outer/init_STAT5_outer

   [CFUE_DoseResp_CIS_90min_28, CFUE_DoseResp_CIS_90min_29, CFUE_DoseResp_CIS_90min_30, CFUE_DoseResp_CIS_90min_31, CFUE_DoseResp_CIS_90min_32]
   CIS_au1__CFUE_DoseResp_CIS_90min = CIS*scale1_CIS_dr90_outer/CISeqm_outer
   CIS_au2__CFUE_DoseResp_CIS_90min = CIS*scale2_CIS_dr90_outer/CISeqm_outer

   [CFUE_RNA_ActD_noEpo_33]
   SOCS3RNA_au__CFUE_RNA_ActD_noEpo = SOCS3RNA*scale_SOCS3RNA_onlyActD_outer + offset_SOCS3RNA_onlyActD_outer
   CishRNA_au__CFUE_RNA_ActD_noEpo = CISHRNA*scale_CishRNA_onlyActD_outer + offset_CishRNA_onlyActD_outer

   [H838_L1_IB_TC_pEpoR_pSTAT5_34]
   pEpoR_au__H838_L1_IB_TC_pEpoR_pSTAT5 = offset_pEpoR_ib_1_outer + 16*pEpoRpJAK2*scale_pEpoR_ib_1_outer/init_EpoRJAK2_H838_outer
   pSTAT5_au__H838_L1_IB_TC_pEpoR_pSTAT5 = offset_pSTAT5_ib_1_outer + pSTAT5*scale_pSTAT5_ib_1_outer/(Relto_CFUE_init_STAT5*init_STAT5_outer)

   [H838_L1_IB_TC_pJAK2_pEpoR_35]
   pJAK2_au__H838_L1_IB_TC_pJAK2_pEpoR = offset_pJAK2_ib_2_outer + scale_pJAK2_ib_2_outer*(2*EpoRpJAK2 + 2*pEpoRpJAK2)/init_EpoRJAK2_H838_outer
   pEpoR_au__H838_L1_IB_TC_pJAK2_pEpoR = offset_pEpoR_ib_2_outer + 16*pEpoRpJAK2*scale_pEpoR_ib_2_outer/init_EpoRJAK2_H838_outer

   [H838_L1_IB_TC_pJAK2_pSTAT5_36]
   pJAK2_au__H838_L1_IB_TC_pJAK2_pSTAT5 = offset_pJAK2_ib_3_outer + scale_pJAK2_ib_3_outer*(2*EpoRpJAK2 + 2*pEpoRpJAK2)/init_EpoRJAK2_H838_outer
   pSTAT5_au__H838_L1_IB_TC_pJAK2_pSTAT5 = offset_pSTAT5_ib_3_outer + pSTAT5*scale_pSTAT5_ib_3_outer/(Relto_CFUE_init_STAT5*init_STAT5_outer)

   [H838_L1_IB_TC_pSTAT5_37]
   pSTAT5_au__H838_L1_IB_TC_pSTAT5 = offset_pSTAT5_ib_4_outer + pSTAT5*scale_pSTAT5_ib_4_outer/(Relto_CFUE_init_STAT5*init_STAT5_outer)

   [H838_L1_IB_TC_pJAK2_pEpoR_pSTAT5_38]
   pJAK2_au__H838_L1_IB_TC_pJAK2_pEpoR_pSTAT5 = offset_pJAK2_ib_5_outer + scale_pJAK2_ib_5_outer*(2*EpoRpJAK2 + 2*pEpoRpJAK2)/init_EpoRJAK2_H838_outer
   pEpoR_au__H838_L1_IB_TC_pJAK2_pEpoR_pSTAT5 = offset_pEpoR_ib_5_outer + 16*pEpoRpJAK2*scale_pEpoR_ib_5_outer/init_EpoRJAK2_H838_outer
   pSTAT5_au__H838_L1_IB_TC_pJAK2_pEpoR_pSTAT5 = offset_pSTAT5_ib_5_outer + pSTAT5*scale_pSTAT5_ib_5_outer/(Relto_CFUE_init_STAT5*init_STAT5_outer)

   [H838_L1_MS_TC_pSTAT5_39]
   pSTAT5_rel__H838_L1_MS_TC_pSTAT5 = 100*pSTAT5/(STAT5 + pSTAT5)

   [H838_L1_MS_DR_pSTAT5_40, H838_L1_MS_DR_pSTAT5_41, H838_L1_MS_DR_pSTAT5_42, H838_L1_MS_DR_pSTAT5_43, H838_L1_MS_DR_pSTAT5_44, H838_L1_MS_DR_pSTAT5_45, H838_L1_MS_DR_pSTAT5_46]
   pSTAT5_rel__H838_L1_MS_DR_pSTAT5 = 100*pSTAT5/(STAT5 + pSTAT5)

   [H838_L1_qRTPCR_TC_CISHRNA_47]
   CISRNA_foldA__H838_L1_qRTPCR_TC_CISHRNA = CISHRNA*scale_CISRNA_foldA_H838_outer/Relto_CFUE_init_STAT5 + offset_CISRNA_H838_outer
   CISRNA_foldB__H838_L1_qRTPCR_TC_CISHRNA = CISHRNA*scale_CISRNA_foldB_H838_outer/Relto_CFUE_init_STAT5 + offset_CISRNA_H838_outer
   CISRNA_foldC__H838_L1_qRTPCR_TC_CISHRNA = CISHRNA*scale_CISRNA_foldC_H838_outer/Relto_CFUE_init_STAT5 + offset_CISRNA_H838_outer

   [H838EpoR_L1_IB_TC_pSTAT5_pEpoR_48]
   pSTAT5_au__H838EpoR_L1_IB_TC_pSTAT5_pEpoR = offset_pSTAT5_ib_6_outer + pSTAT5*scale_pSTAT5_ib_6_outer/(Relto_CFUE_init_STAT5*init_STAT5_outer)
   pEpoR_au__H838EpoR_L1_IB_TC_pSTAT5_pEpoR = offset_pEpoR_ib_6_outer + 16*pEpoRpJAK2*scale_pEpoR_ib_6_outer/(ReltoH838_init_EpoRJAK2_H838*init_EpoRJAK2_H838_outer)

   [H838EpoR_L1_IB_TC_pJAK2_pEpoR_49]
   pJAK2_au__H838EpoR_L1_IB_TC_pJAK2_pEpoR = offset_pJAK2_ib_7_outer + scale_pJAK2_ib_7_outer*(2*EpoRpJAK2 + 2*pEpoRpJAK2)/(ReltoH838_init_EpoRJAK2_H838*init_EpoRJAK2_H838_outer)
   pEpoR_au__H838EpoR_L1_IB_TC_pJAK2_pEpoR = offset_pEpoR_ib_7_outer + 16*pEpoRpJAK2*scale_pEpoR_ib_7_outer/(ReltoH838_init_EpoRJAK2_H838*init_EpoRJAK2_H838_outer)

   [H838EpoR_L1_IB_TC_STAT5_1_50]
   pSTAT5_au__H838EpoR_L1_IB_TC_STAT5_1 = offset_pSTAT5_ib_8_outer + pSTAT5*scale_pSTAT5_ib_8_outer/(Relto_CFUE_init_STAT5*init_STAT5_outer)
   tSTAT5_au__H838EpoR_L1_IB_TC_STAT5_1 = offset_tSTAT5_ib_8_outer + scale_tSTAT5_ib_8_outer*(STAT5 + pSTAT5)/(Relto_CFUE_init_STAT5*init_STAT5_outer)

   [H838EpoR_L1_IB_TC_STAT5_2_51]
   pSTAT5_au__H838EpoR_L1_IB_TC_STAT5_2 = offset_pSTAT5_ib_9_outer + pSTAT5*scale_pSTAT5_ib_9_outer/(Relto_CFUE_init_STAT5*init_STAT5_outer)
   tSTAT5_au__H838EpoR_L1_IB_TC_STAT5_2 = offset_tSTAT5_ib_9_outer + scale_tSTAT5_ib_9_outer*(STAT5 + pSTAT5)/(Relto_CFUE_init_STAT5*init_STAT5_outer)

   [H838EpoR_L1_IB_DR_pJAK2_EpoR_52, H838EpoR_L1_IB_DR_pJAK2_EpoR_53, H838EpoR_L1_IB_DR_pJAK2_EpoR_54, H838EpoR_L1_IB_DR_pJAK2_EpoR_55, H838EpoR_L1_IB_DR_pJAK2_EpoR_56, H838EpoR_L1_IB_DR_pJAK2_EpoR_57, H838EpoR_L1_IB_DR_pJAK2_EpoR_58, H838EpoR_L1_IB_DR_pJAK2_EpoR_59, H838EpoR_L1_IB_DR_pJAK2_EpoR_60]
   pJAK2_au__H838EpoR_L1_IB_DR_pJAK2_EpoR = offset_pJAK2_ib_12_outer + scale_pJAK2_ib_12_outer*(2*EpoRpJAK2 + 2*pEpoRpJAK2)/(ReltoH838_init_EpoRJAK2_H838*init_EpoRJAK2_H838_outer)
   pEpoR_au__H838EpoR_L1_IB_DR_pJAK2_EpoR = offset_pEpoR_ib_12_outer + 16*pEpoRpJAK2*scale_pEpoR_ib_12_outer/(ReltoH838_init_EpoRJAK2_H838*init_EpoRJAK2_H838_outer)
   tEpoR_au__H838EpoR_L1_IB_DR_pJAK2_EpoR = offset_tEpoR_ib_12_outer + scale_tEpoR_ib_12_outer*(EpoRJAK2 + EpoRpJAK2 + pEpoRpJAK2)/(ReltoH838_init_EpoRJAK2_H838*init_EpoRJAK2_H838_outer)

   [H838EpoR_L1_IB_TC_SOCS3_61, H838EpoR_L1_IB_TC_SOCS3_62]
   SOCS3_au__H838EpoR_L1_IB_TC_SOCS3 = SOCS3*init_STAT5_outer^SOCS3prom_outer*offset_SOCS3_ib_10_outer/(SOCS3eqm_outer*(Relto_CFUE_init_STAT5*init_STAT5_outer)^(Relto_CFUE_SOCS3prom*SOCS3prom_outer)) + offset_SOCS3_ib_10_outer

   [H838EpoR_L1_IB_DR_SOCS3_63, H838EpoR_L1_IB_DR_SOCS3_64, H838EpoR_L1_IB_DR_SOCS3_65, H838EpoR_L1_IB_DR_SOCS3_66, H838EpoR_L1_IB_DR_SOCS3_67, H838EpoR_L1_IB_DR_SOCS3_68, H838EpoR_L1_IB_DR_SOCS3_69, H838EpoR_L1_IB_DR_SOCS3_70, H838EpoR_L1_IB_DR_SOCS3_71]
   SOCS3_au__H838EpoR_L1_IB_DR_SOCS3 = SOCS3*init_STAT5_outer^SOCS3prom_outer*scale_SOCS3_ib_13_outer/(SOCS3eqm_outer*(Relto_CFUE_init_STAT5*init_STAT5_outer)^(Relto_CFUE_SOCS3prom*SOCS3prom_outer)) + offset_SOCS3_ib_13_outer

   [H838EpoR_L1_MS_DR_pSTAT5_72, H838EpoR_L1_MS_DR_pSTAT5_73, H838EpoR_L1_MS_DR_pSTAT5_74, H838EpoR_L1_MS_DR_pSTAT5_75, H838EpoR_L1_MS_DR_pSTAT5_76, H838EpoR_L1_MS_DR_pSTAT5_77, H838EpoR_L1_MS_DR_pSTAT5_78, H838EpoR_L1_MS_DR_pSTAT5_79, H838EpoR_L1_MS_DR_pSTAT5_80]
   pSTAT5_rel__H838EpoR_L1_MS_DR_pSTAT5 = 100*pSTAT5/(STAT5 + pSTAT5)

   [H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_81, H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_82, H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_83, H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_84, H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_85, H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_86, H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_87, H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_88]
   pJAK2_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo = offset_pJAK2_ib_cera1_outer + scale_pJAK2_ib_cera1_outer*(2*EpoRpJAK2 + 2*pEpoRpJAK2)/(ReltoH838_init_EpoRJAK2_H838*init_EpoRJAK2_H838_outer)
   pEpoR_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo = offset_pEpoR_ib_cera1_outer + 16*pEpoRpJAK2*scale_pEpoR_ib_cera1_outer/(ReltoH838_init_EpoRJAK2_H838*init_EpoRJAK2_H838_outer)
   pSTAT5_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo = offset_pSTAT5_ib_cera1_outer + pSTAT5*scale_pSTAT5_ib_cera1_outer/(Relto_CFUE_init_STAT5*init_STAT5_outer)

   [H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_2_epo_89, H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_2_epo_90, H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_2_epo_91, H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_2_epo_92, H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_2_epo_93, H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_2_epo_94, H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_2_epo_95, H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_2_epo_96]
   pJAK2_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_2_epo = offset_pJAK2_ib_cera2_outer + scale_pJAK2_ib_cera2_outer*(2*EpoRpJAK2 + 2*pEpoRpJAK2)/(ReltoH838_init_EpoRJAK2_H838*init_EpoRJAK2_H838_outer)
   pEpoR_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_2_epo = offset_pEpoR_ib_cera2_outer + 16*pEpoRpJAK2*scale_pEpoR_ib_cera2_outer/(ReltoH838_init_EpoRJAK2_H838*init_EpoRJAK2_H838_outer)
   pSTAT5_au__H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_2_epo = offset_pSTAT5_ib_cera2_outer + pSTAT5*scale_pSTAT5_ib_cera2_outer/(Relto_CFUE_init_STAT5*init_STAT5_outer)

   [H838EpoR_L1_qRTPCR_TC_Cish_SOCS3_97, H838EpoR_L1_qRTPCR_TC_Cish_SOCS3_98, H838EpoR_L1_qRTPCR_TC_Cish_SOCS3_99]
   CishRNA_rep1_au__H838EpoR_L1_qRTPCR_TC_Cish_SOCS3 = CISHRNA*scale_CISRNA_H838_outer/Relto_CFUE_init_STAT5 + offset_CISRNA_H838_outer
   CishRNA_rep2_au__H838EpoR_L1_qRTPCR_TC_Cish_SOCS3 = CISHRNA*scale_CISRNA_H838_outer/Relto_CFUE_init_STAT5 + offset_CISRNA_H838_outer
   CishRNA_rep3_au__H838EpoR_L1_qRTPCR_TC_Cish_SOCS3 = CISHRNA*scale_CISRNA_H838_outer/Relto_CFUE_init_STAT5 + offset_CISRNA_H838_outer
   SOCS3RNA_rep1_au__H838EpoR_L1_qRTPCR_TC_Cish_SOCS3 = SOCS3RNA*init_STAT5_outer^SOCS3prom_outer*scale_SOCS3RNA_H838_outer/(Relto_CFUE_init_STAT5*init_STAT5_outer)^(Relto_CFUE_SOCS3prom*SOCS3prom_outer) + offset_SOCS3RNA_H838_outer
   SOCS3RNA_rep2_au__H838EpoR_L1_qRTPCR_TC_Cish_SOCS3 = SOCS3RNA*init_STAT5_outer^SOCS3prom_outer*scale_SOCS3RNA_H838_outer/(Relto_CFUE_init_STAT5*init_STAT5_outer)^(Relto_CFUE_SOCS3prom*SOCS3prom_outer) + offset_SOCS3RNA_H838_outer
   SOCS3RNA_rep3_au__H838EpoR_L1_qRTPCR_TC_Cish_SOCS3 = SOCS3RNA*init_STAT5_outer^SOCS3prom_outer*scale_SOCS3RNA_H838_outer/(Relto_CFUE_init_STAT5*init_STAT5_outer)^(Relto_CFUE_SOCS3prom*SOCS3prom_outer) + offset_SOCS3RNA_H838_outer

   [H838EpoR_L1_qRTPCR_ActD_noEpo_100]
   SOCS3RNA_au__H838EpoR_L1_qRTPCR_ActD_noEpo = SOCS3RNA*init_STAT5_outer^SOCS3prom_outer*scale_SOCS3RNA_H838_outer/(Relto_CFUE_init_STAT5*init_STAT5_outer)^(Relto_CFUE_SOCS3prom*SOCS3prom_outer) + offset_SOCS3RNA_H838_outer
   CishRNA_au__H838EpoR_L1_qRTPCR_ActD_noEpo = CISHRNA*scale_CISRNA_H838_outer/Relto_CFUE_init_STAT5 + offset_CISRNA_H838_outer

   [H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_101, H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_102, H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_103, H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_104, H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_105, H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_106]
   pJAK2_au__H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR = offset_pJAK2_ib_11_outer + scale_pJAK2_ib_11_outer*(2*EpoRpJAK2 + 2*pEpoRpJAK2)/init_EpoRJAK2_H838_outer
   pEpoR_au__H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR = offset_pEpoR_ib_11_outer + 16*pEpoRpJAK2*scale_pEpoR_ib_11_outer/init_EpoRJAK2_H838_outer

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   SOCS3inh = SOCS3inh_outer/SOCS3eqm_outer
   JAK2EPORdeactPTP = JAK2EPORdeactPTP_outer/init_PTP_outer
   PTPactEPOR = PTPactEPOR_outer/init_EpoRJAK2_outer
   STAT5actJAK2 = STAT5actJAK2_outer/init_EpoRJAK2_outer
   STAT5actEPOR = STAT5actEPOR_outer/init_EpoRJAK2_outer^2
   CISinh = CISinh_outer/CISeqm_outer
   CISHRNAbasal = CISHRNAbasal_outer
   CISHRNAeqm = 1/init_STAT5_outer
   CISeqm = CISeqm_outer
   SOCS3RNAbasal = SOCS3RNAbasal_outer
   SOCS3RNAeqm = init_STAT5_outer^(-SOCS3prom_outer)
   SOCS3eqm = SOCS3eqm_outer
   SOCS3eqmOE = SOCS3eqmOE_outer*SOCS3eqm_outer
   EpoRpJAK2 = 0
   pEpoRpJAK2 = 0
   PTPAct = 0
   pSTAT5 = 0
   npSTAT5 = 0
   nSTAT5 = 0

   [CFUE_Long_1, CFUE_Concentrations_2, CFUE_RNA_3, CFUE_DoseResp_30min_17, CFUE_DoseResp_pSTAT5_10min_fine_22, CFUE_DoseResp_CIS_90min_28]
   JAK2actEPO = JAK2actEPO_outer
   epo_level = 1/8000000
   EPORactJAK2 = EPORactJAK2_outer
   PTPdeact = PTPdeact_outer
   STAT5imp = STAT5imp_outer
   nSTAT5deact = nSTAT5deact_outer
   STAT5exp = STAT5exp_outer
   fActD = 1
   CISHRNAturn = CISHRNAturn_outer
   vr = 11/16
   CISHRNAdelay = CISHRNAdelay_outer
   CISturn = CISturn_outer
   SOCS3RNAturn = SOCS3RNAturn_outer
   SOCS3prom = SOCS3prom_outer
   SOCS3RNAdelay = SOCS3RNAdelay_outer
   SOCS3turn = SOCS3turn_outer
   SOCS3oe = 0
   EpoRJAK2 = init_EpoRJAK2_outer
   PTP = init_PTP_outer
   STAT5 = init_STAT5_outer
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

   [CFUE_ActD_4]
   JAK2actEPO = JAK2actEPO_outer
   epo_level = 1/8000000
   EPORactJAK2 = EPORactJAK2_outer
   PTPdeact = PTPdeact_outer
   STAT5imp = STAT5imp_outer
   nSTAT5deact = nSTAT5deact_outer
   STAT5exp = STAT5exp_outer
   fActD = 1
   CISHRNAturn = CISHRNAturn_outer
   vr = 11/16
   CISHRNAdelay = CISHRNAdelay_outer
   CISturn = CISturn_outer
   SOCS3RNAturn = SOCS3RNAturn_outer
   SOCS3prom = SOCS3prom_outer
   SOCS3RNAdelay = SOCS3RNAdelay_outer
   SOCS3turn = SOCS3turn_outer
   SOCS3oe = 0
   EpoRJAK2 = init_EpoRJAK2_outer
   PTP = init_PTP_outer
   STAT5 = init_STAT5_outer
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

   [CFUE_ActD_5]
   JAK2actEPO = JAK2actEPO_outer
   epo_level = 1/8000000
   EPORactJAK2 = EPORactJAK2_outer
   PTPdeact = PTPdeact_outer
   STAT5imp = STAT5imp_outer
   nSTAT5deact = nSTAT5deact_outer
   STAT5exp = STAT5exp_outer
   fActD = 1 - ActDstrength
   CISHRNAturn = CISHRNAturn_outer
   vr = 11/16
   CISHRNAdelay = CISHRNAdelay_outer
   CISturn = CISturn_outer
   SOCS3RNAturn = SOCS3RNAturn_outer
   SOCS3prom = SOCS3prom_outer
   SOCS3RNAdelay = SOCS3RNAdelay_outer
   SOCS3turn = SOCS3turn_outer
   SOCS3oe = 0
   EpoRJAK2 = init_EpoRJAK2_outer
   PTP = init_PTP_outer
   STAT5 = init_STAT5_outer
   CISHnRNA1 = CISHRNAbasal_outer*(1 - ActDstrength)/CISHRNAdelay_outer
   CISHnRNA2 = CISHRNAbasal_outer*(1 - ActDstrength)/CISHRNAdelay_outer
   CISHnRNA3 = CISHRNAbasal_outer*(1 - ActDstrength)/CISHRNAdelay_outer
   CISHnRNA4 = CISHRNAbasal_outer*(1 - ActDstrength)/CISHRNAdelay_outer
   CISHnRNA5 = CISHRNAbasal_outer*(1 - ActDstrength)/CISHRNAdelay_outer
   CISHRNA = 11*CISHRNAbasal_outer*(1 - ActDstrength)/(16*CISHRNAturn_outer)
   CIS = 11*CISHRNAbasal_outer*CISeqm_outer*(1 - ActDstrength)/(16*CISHRNAturn_outer)
   SOCS3nRNA1 = SOCS3RNAbasal_outer*(1 - ActDstrength)/SOCS3RNAdelay_outer
   SOCS3nRNA2 = SOCS3RNAbasal_outer*(1 - ActDstrength)/SOCS3RNAdelay_outer
   SOCS3nRNA3 = SOCS3RNAbasal_outer*(1 - ActDstrength)/SOCS3RNAdelay_outer
   SOCS3nRNA4 = SOCS3RNAbasal_outer*(1 - ActDstrength)/SOCS3RNAdelay_outer
   SOCS3nRNA5 = SOCS3RNAbasal_outer*(1 - ActDstrength)/SOCS3RNAdelay_outer
   SOCS3RNA = 11*SOCS3RNAbasal_outer*(1 - ActDstrength)/(16*SOCS3RNAturn_outer)
   SOCS3 = 11*SOCS3RNAbasal_outer*SOCS3eqm_outer*(1 - ActDstrength)/(16*SOCS3RNAturn_outer)

   [CFUE_Fine_6, CFUE_DoseResp_30min_16]
   JAK2actEPO = JAK2actEPO_outer
   epo_level = 1/800000
   EPORactJAK2 = EPORactJAK2_outer
   PTPdeact = PTPdeact_outer
   STAT5imp = STAT5imp_outer
   nSTAT5deact = nSTAT5deact_outer
   STAT5exp = STAT5exp_outer
   fActD = 1
   CISHRNAturn = CISHRNAturn_outer
   vr = 11/16
   CISHRNAdelay = CISHRNAdelay_outer
   CISturn = CISturn_outer
   SOCS3RNAturn = SOCS3RNAturn_outer
   SOCS3prom = SOCS3prom_outer
   SOCS3RNAdelay = SOCS3RNAdelay_outer
   SOCS3turn = SOCS3turn_outer
   SOCS3oe = 0
   EpoRJAK2 = init_EpoRJAK2_outer
   PTP = init_PTP_outer
   STAT5 = init_STAT5_outer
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

   [CFUE_SOCS3oe_7]
   JAK2actEPO = JAK2actEPO_outer
   epo_level = 1/8000000
   EPORactJAK2 = EPORactJAK2_outer
   PTPdeact = PTPdeact_outer
   STAT5imp = STAT5imp_outer
   nSTAT5deact = nSTAT5deact_outer
   STAT5exp = STAT5exp_outer
   fActD = 1
   CISHRNAturn = CISHRNAturn_outer
   vr = 11/16
   CISHRNAdelay = CISHRNAdelay_outer
   CISturn = CISturn_outer
   SOCS3RNAturn = SOCS3RNAturn_outer
   SOCS3prom = SOCS3prom_outer
   SOCS3RNAdelay = SOCS3RNAdelay_outer
   SOCS3turn = SOCS3turn_outer
   SOCS3oe = 0
   EpoRJAK2 = init_EpoRJAK2_outer
   PTP = init_PTP_outer
   STAT5 = init_STAT5_outer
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

   [CFUE_SOCS3oe_8]
   JAK2actEPO = JAK2actEPO_outer
   epo_level = 1/8000000
   EPORactJAK2 = EPORactJAK2_outer
   PTPdeact = PTPdeact_outer
   STAT5imp = STAT5imp_outer
   nSTAT5deact = nSTAT5deact_outer
   STAT5exp = STAT5exp_outer
   fActD = 1
   CISHRNAturn = CISHRNAturn_outer
   vr = 11/16
   CISHRNAdelay = CISHRNAdelay_outer
   CISturn = CISturn_outer
   SOCS3RNAturn = SOCS3RNAturn_outer
   SOCS3prom = SOCS3prom_outer
   SOCS3RNAdelay = SOCS3RNAdelay_outer
   SOCS3turn = SOCS3turn_outer
   SOCS3oe = 1
   EpoRJAK2 = init_EpoRJAK2_outer
   PTP = init_PTP_outer
   STAT5 = init_STAT5_outer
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
   SOCS3 = 11*SOCS3RNAbasal_outer*SOCS3eqm_outer/(16*SOCS3RNAturn_outer) + SOCS3eqmOE_outer*SOCS3eqm_outer

   [CFUE_SHP1oe_9]
   JAK2actEPO = JAK2actEPO_outer
   epo_level = 1/8000000
   EPORactJAK2 = EPORactJAK2_outer
   PTPdeact = PTPdeact_outer
   STAT5imp = STAT5imp_outer
   nSTAT5deact = nSTAT5deact_outer
   STAT5exp = STAT5exp_outer
   fActD = 1
   CISHRNAturn = CISHRNAturn_outer
   vr = 11/16
   CISHRNAdelay = CISHRNAdelay_outer
   CISturn = CISturn_outer
   SOCS3RNAturn = SOCS3RNAturn_outer

   ... 1605 more lines, see the download

Conditions
----------

.. code-block:: text

   CFUE_Long_1
   CFUE_Concentrations_2
   CFUE_RNA_3
   CFUE_ActD_4
   CFUE_ActD_5
   CFUE_Fine_6
   CFUE_SOCS3oe_7
   CFUE_SOCS3oe_8
   CFUE_SHP1oe_9
   CFUE_SHP1oe_10
   CFUE_DoseResp_7min_11
   CFUE_DoseResp_7min_12
   CFUE_DoseResp_7min_13
   CFUE_DoseResp_7min_14
   CFUE_DoseResp_7min_15
   CFUE_DoseResp_30min_16
   CFUE_DoseResp_30min_17
   CFUE_DoseResp_30min_18
   CFUE_DoseResp_30min_19
   CFUE_DoseResp_30min_20
   CFUE_DoseResp_30min_21
   CFUE_DoseResp_pSTAT5_10min_fine_22
   CFUE_DoseResp_pSTAT5_10min_fine_23
   CFUE_DoseResp_pSTAT5_10min_fine_24
   CFUE_DoseResp_pSTAT5_10min_fine_25
   CFUE_DoseResp_pSTAT5_10min_fine_26
   CFUE_DoseResp_pSTAT5_10min_fine_27
   CFUE_DoseResp_CIS_90min_28
   CFUE_DoseResp_CIS_90min_29
   CFUE_DoseResp_CIS_90min_30
   CFUE_DoseResp_CIS_90min_31
   CFUE_DoseResp_CIS_90min_32
   CFUE_RNA_ActD_noEpo_33
   H838_L1_IB_TC_pEpoR_pSTAT5_34
   H838_L1_IB_TC_pJAK2_pEpoR_35
   H838_L1_IB_TC_pJAK2_pSTAT5_36
   H838_L1_IB_TC_pSTAT5_37
   H838_L1_IB_TC_pJAK2_pEpoR_pSTAT5_38
   H838_L1_MS_TC_pSTAT5_39
   H838_L1_MS_DR_pSTAT5_40
   H838_L1_MS_DR_pSTAT5_41
   H838_L1_MS_DR_pSTAT5_42
   H838_L1_MS_DR_pSTAT5_43
   H838_L1_MS_DR_pSTAT5_44
   H838_L1_MS_DR_pSTAT5_45
   H838_L1_MS_DR_pSTAT5_46
   H838_L1_qRTPCR_TC_CISHRNA_47
   H838EpoR_L1_IB_TC_pSTAT5_pEpoR_48
   H838EpoR_L1_IB_TC_pJAK2_pEpoR_49
   H838EpoR_L1_IB_TC_STAT5_1_50
   H838EpoR_L1_IB_TC_STAT5_2_51
   H838EpoR_L1_IB_DR_pJAK2_EpoR_52
   H838EpoR_L1_IB_DR_pJAK2_EpoR_53
   H838EpoR_L1_IB_DR_pJAK2_EpoR_54
   H838EpoR_L1_IB_DR_pJAK2_EpoR_55
   H838EpoR_L1_IB_DR_pJAK2_EpoR_56
   H838EpoR_L1_IB_DR_pJAK2_EpoR_57
   H838EpoR_L1_IB_DR_pJAK2_EpoR_58
   H838EpoR_L1_IB_DR_pJAK2_EpoR_59
   H838EpoR_L1_IB_DR_pJAK2_EpoR_60
   H838EpoR_L1_IB_TC_SOCS3_61
   H838EpoR_L1_IB_TC_SOCS3_62
   H838EpoR_L1_IB_DR_SOCS3_63
   H838EpoR_L1_IB_DR_SOCS3_64
   H838EpoR_L1_IB_DR_SOCS3_65
   H838EpoR_L1_IB_DR_SOCS3_66
   H838EpoR_L1_IB_DR_SOCS3_67
   H838EpoR_L1_IB_DR_SOCS3_68
   H838EpoR_L1_IB_DR_SOCS3_69
   H838EpoR_L1_IB_DR_SOCS3_70
   H838EpoR_L1_IB_DR_SOCS3_71
   H838EpoR_L1_MS_DR_pSTAT5_72
   H838EpoR_L1_MS_DR_pSTAT5_73
   H838EpoR_L1_MS_DR_pSTAT5_74
   H838EpoR_L1_MS_DR_pSTAT5_75
   H838EpoR_L1_MS_DR_pSTAT5_76
   H838EpoR_L1_MS_DR_pSTAT5_77
   H838EpoR_L1_MS_DR_pSTAT5_78
   H838EpoR_L1_MS_DR_pSTAT5_79
   H838EpoR_L1_MS_DR_pSTAT5_80
   H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_81
   H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_82
   H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_83
   H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_84
   H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_85
   H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_86
   H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_87
   H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_1_epo_88
   H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_2_epo_89
   H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_2_epo_90
   H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_2_epo_91
   H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_2_epo_92
   H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_2_epo_93
   H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_2_epo_94
   H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_2_epo_95
   H838EpoR_L1_IB_DR_pJAK2_pEpoR_pSTAT5_2_epo_96
   H838EpoR_L1_qRTPCR_TC_Cish_SOCS3_97
   H838EpoR_L1_qRTPCR_TC_Cish_SOCS3_98
   H838EpoR_L1_qRTPCR_TC_Cish_SOCS3_99
   H838EpoR_L1_qRTPCR_ActD_noEpo_100
   H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_101
   H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_102
   H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_103
   H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_104
   H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_105
   H838_H838EpoR_L1_IB_DR_pJAK2_pEpoR_106
