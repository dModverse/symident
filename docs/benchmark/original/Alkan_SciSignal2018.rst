:orphan:

Alkan_SciSignal2018
===================

:doc:`Benchmark <../../benchmark>`, PEtab, as published

Reaction network model of the DNA damage response and cell fate in cancer cells treated with
chemotherapeutics, fitted to signaling and cell count data.

The problem is `Alkan_SciSignal2018 <https://github.com/Benchmarking-Initiative/Benchmark-Models-PEtab/tree/master/problems/Alkan_SciSignal2018>`__ of the PEtab benchmark collection,
unchanged.

:download:`PEtab problem <../files/original_Alkan_SciSignal2018.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("original_Alkan_SciSignal2018/problem.yaml")
   res = si.detect(m, reconstruct=True)
   print(res)
   if not res.identifiable:
       print(res.reduce())

Result
------

.. code-block:: text

   Result:  structurally locally identifiable (rank 44 / 44)

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt Space = -Cells*Space*kt/100 + 10*Cells_Dead
   d/dt Cells = -Cells*Dox_level^6*k_dox_apo/(Dox_level^6 + 2051162178825567919621075688894773499947721297019749086755079662637258811952829566758672422249/1000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000) - Cells*Space*kt/100 + 30*Cells_Cycle_G2*kt/17
   d/dt Cells_Cycle_S = Cells*Space*kt/100 - Cells_Cycle_S*Dox_level^6*k_dox_apo/(Dox_level^6 + 2051162178825567919621075688894773499947721297019749086755079662637258811952829566758672422249/1000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000) - Cells_Cycle_S*Gem_level*k_damage_gem_ssb - Cells_Cycle_S*SN38_level*k_damage_sn38_ssb - 36*Cells_Cycle_S*kt/85 + Cells_DSBDamage_S*k_rep_nhej*pDNAPK_S/(Cells_DSBDamage_S + k_rep_nhej_sat) + Cells_SSBDamage_S*k_rep_s*pATR_S
   d/dt Cells_Cycle_G2 = -Cells_Cycle_G2*Dox_level^6*k_dox_apo/(Dox_level^6 + 2051162178825567919621075688894773499947721297019749086755079662637258811952829566758672422249/1000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000) - Cells_Cycle_G2*Dox_level*k_damage_dox_dsb - 15*Cells_Cycle_G2*kt/17 + 36*Cells_Cycle_S*kt/85 + Cells_DSBDamage_G2*k_rep_hr*pATM_G2*pATR_G2 + Cells_DSBDamage_G2*k_rep_nhej*pDNAPK_G2/(Cells_DSBDamage_G2 + k_rep_nhej_sat)
   d/dt Cells_SSBDamage_S = Cells_Cycle_S*Gem_level*k_damage_gem_ssb + Cells_Cycle_S*SN38_level*k_damage_sn38_ssb - Cells_SSBDamage_S*Dox_level^6*k_dox_apo/(Dox_level^6 + 2051162178825567919621075688894773499947721297019749086755079662637258811952829566758672422249/1000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000) - Cells_SSBDamage_S*k_rep_s*pATR_S - Cells_SSBDamage_S*pp53_S/100000 - Cells_SSBDamage_S*(k_ssb_to_dsb + k_ssb_to_dsb_sn38*si_switch1) - 6175078472232659*Cells_SSBDamage_S/(50000000000000000*(4999999999999657*pChk1_S/5000000000000 + 1))
   d/dt Cells_DSBDamage_S = -Cells_DSBDamage_S*Dox_level^6*k_dox_apo/(Dox_level^6 + 2051162178825567919621075688894773499947721297019749086755079662637258811952829566758672422249/1000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000) - Cells_DSBDamage_S*k_rep_nhej*pDNAPK_S/(Cells_DSBDamage_S + k_rep_nhej_sat) - Cells_DSBDamage_S*pp53_S/100000 - 6175078472232659*Cells_DSBDamage_S/(50000000000000000*(4999999999999657*pChk1_S/5000000000000 + 1)) + Cells_SSBDamage_S*(k_ssb_to_dsb + k_ssb_to_dsb_sn38*si_switch1)
   d/dt Cells_DSBDamage_G2 = Cells_Cycle_G2*Dox_level*k_damage_dox_dsb - Cells_DSBDamage_G2*Dox_level^6*k_dox_apo/(Dox_level^6 + 2051162178825567919621075688894773499947721297019749086755079662637258811952829566758672422249/1000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000) - Cells_DSBDamage_G2*k_rep_hr*pATM_G2*pATR_G2 - Cells_DSBDamage_G2*k_rep_nhej*pDNAPK_G2/(Cells_DSBDamage_G2 + k_rep_nhej_sat) - Cells_DSBDamage_G2*pp53_G2/100000 - 6175078472232659*Cells_DSBDamage_G2/(50000000000000000*(1000*pChk2_G2 + 1))
   d/dt Cells_Apo = -Cells_Apo*Dox_level^6*k_dox_apo/(Dox_level^6 + 2051162178825567919621075688894773499947721297019749086755079662637258811952829566758672422249/1000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000) - 1763020152582603*Cells_Apo/12500000000000000 + Cells_DSBDamage_G2*pp53_G2/100000 + 6175078472232659*Cells_DSBDamage_G2/(25000000000000000*(1000*pChk2_G2 + 1)) + Cells_DSBDamage_S*pp53_S/100000 + 6175078472232659*Cells_DSBDamage_S/(25000000000000000*(4999999999999657*pChk1_S/5000000000000 + 1)) + Cells_SSBDamage_S*pp53_S/100000 + 6175078472232659*Cells_SSBDamage_S/(25000000000000000*(4999999999999657*pChk1_S/5000000000000 + 1))
   d/dt Cells_Apo1 = 1763020152582603*Cells_Apo/12500000000000000 - Cells_Apo1*Dox_level^6*k_dox_apo/(Dox_level^6 + 2051162178825567919621075688894773499947721297019749086755079662637258811952829566758672422249/1000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000) - 1763020152582603*Cells_Apo1/12500000000000000
   d/dt Cells_Apo2 = 1763020152582603*Cells_Apo1/12500000000000000 - Cells_Apo2*Dox_level^6*k_dox_apo/(Dox_level^6 + 2051162178825567919621075688894773499947721297019749086755079662637258811952829566758672422249/1000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000) - 1763020152582603*Cells_Apo2/12500000000000000
   d/dt Cells_Apo3 = 1763020152582603*Cells_Apo2/12500000000000000 - Cells_Apo3*Dox_level^6*k_dox_apo/(Dox_level^6 + 2051162178825567919621075688894773499947721297019749086755079662637258811952829566758672422249/1000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000) - 1763020152582603*Cells_Apo3/12500000000000000
   d/dt Cells_Apo4 = 1763020152582603*Cells_Apo3/12500000000000000 - Cells_Apo4*Dox_level^6*k_dox_apo/(Dox_level^6 + 2051162178825567919621075688894773499947721297019749086755079662637258811952829566758672422249/1000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000) - 1259495149697*Cells_Apo4/12207031250000
   d/dt Cells_Apo_ReOx = Cells*Dox_level^6*k_dox_apo/(Dox_level^6 + 2051162178825567919621075688894773499947721297019749086755079662637258811952829566758672422249/1000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000) + Cells_Apo*Dox_level^6*k_dox_apo/(Dox_level^6 + 2051162178825567919621075688894773499947721297019749086755079662637258811952829566758672422249/1000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000) + Cells_Apo1*Dox_level^6*k_dox_apo/(Dox_level^6 + 2051162178825567919621075688894773499947721297019749086755079662637258811952829566758672422249/1000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000) + Cells_Apo2*Dox_level^6*k_dox_apo/(Dox_level^6 + 2051162178825567919621075688894773499947721297019749086755079662637258811952829566758672422249/1000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000) + Cells_Apo3*Dox_level^6*k_dox_apo/(Dox_level^6 + 2051162178825567919621075688894773499947721297019749086755079662637258811952829566758672422249/1000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000) + Cells_Apo4*Dox_level^6*k_dox_apo/(Dox_level^6 + 2051162178825567919621075688894773499947721297019749086755079662637258811952829566758672422249/1000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000) - Cells_Apo_ReOx*k_death_reox + Cells_Cycle_G2*Dox_level^6*k_dox_apo/(Dox_level^6 + 2051162178825567919621075688894773499947721297019749086755079662637258811952829566758672422249/1000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000) + Cells_Cycle_S*Dox_level^6*k_dox_apo/(Dox_level^6 + 2051162178825567919621075688894773499947721297019749086755079662637258811952829566758672422249/1000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000) + Cells_DSBDamage_G2*Dox_level^6*k_dox_apo/(Dox_level^6 + 2051162178825567919621075688894773499947721297019749086755079662637258811952829566758672422249/1000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000) + Cells_DSBDamage_S*Dox_level^6*k_dox_apo/(Dox_level^6 + 2051162178825567919621075688894773499947721297019749086755079662637258811952829566758672422249/1000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000) + Cells_SSBDamage_S*Dox_level^6*k_dox_apo/(Dox_level^6 + 2051162178825567919621075688894773499947721297019749086755079662637258811952829566758672422249/1000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000)
   d/dt Cells_Dead = 1259495149697*Cells_Apo4/12207031250000 + Cells_Apo_ReOx*k_death_reox - 10*Cells_Dead
   d/dt pATR_S = -Cells_SSBDamage_S*p_atr_act_ssb*(pATR_S - 1)/(Cells + Cells_Apo + Cells_Apo1 + Cells_Apo2 + Cells_Apo3 + Cells_Apo4 + Cells_Apo_ReOx + Cells_Cycle_G2 + Cells_Cycle_S + Cells_DSBDamage_G2 + Cells_DSBDamage_S + Cells_SSBDamage_S) - pATM_S*p_atr_act_atm*(pATR_S - 1) - pATR_S/24
   d/dt pATR_G2 = -pATM_G2*p_atr_act_atm*(pATR_G2 - 1) - pATR_G2/24
   d/dt pChk1_S = -Wip1_S*pChk1_S*p_chk1_dea_wip1 - pATR_S*p_chk1_act*(pChk1_S - 1) - pChk1_S/24
   d/dt pChk1_G2 = -Wip1_G2*pChk1_G2*p_chk1_dea_wip1 - pATR_G2*p_chk1_act*(pChk1_G2 - 1) - pChk1_G2/24
   d/dt pATM_S = -Cells_DSBDamage_S*p_atm_act_dsb*(pATM_S - 1)/(Cells + Cells_Apo + Cells_Apo1 + Cells_Apo2 + Cells_Apo3 + Cells_Apo4 + Cells_Apo_ReOx + Cells_Cycle_G2 + Cells_Cycle_S + Cells_DSBDamage_G2 + Cells_DSBDamage_S + Cells_SSBDamage_S) - pATM_S/24
   d/dt pATM_G2 = -Cells_DSBDamage_G2*p_atm_act_dsb*(pATM_G2 - 1)/(Cells + Cells_Apo + Cells_Apo1 + Cells_Apo2 + Cells_Apo3 + Cells_Apo4 + Cells_Apo_ReOx + 2*Cells_Cycle_G2 + Cells_DSBDamage_G2 + Cells_DSBDamage_S + Cells_SSBDamage_S) - pATM_G2/24
   d/dt pChk2_S = -Wip1_S*pChk2_S*p_chk2_dea_wip1 - pATM_S*p_chk2_act*(pChk2_S - 1) - pChk2_S/24
   d/dt pChk2_G2 = -Wip1_G2*pChk2_G2*p_chk2_dea_wip1 - pATM_G2*p_chk2_act*(pChk2_G2 - 1) - pChk2_G2/24
   d/dt pDNAPK_S = -Cells_DSBDamage_S*p_dnapk_act*(pDNAPK_S - 1)/(Cells + Cells_Apo + Cells_Apo1 + Cells_Apo2 + Cells_Apo3 + Cells_Apo4 + Cells_Apo_ReOx + Cells_Cycle_G2 + Cells_Cycle_S + Cells_DSBDamage_G2 + Cells_DSBDamage_S + Cells_SSBDamage_S) - Wip1_S*pDNAPK_S*p_dnapk_dea_wip1 - pDNAPK_S/24
   d/dt pDNAPK_G2 = -Cells_DSBDamage_G2*p_dnapk_act*(pDNAPK_G2 - 1)/(Cells + Cells_Apo + Cells_Apo1 + Cells_Apo2 + Cells_Apo3 + Cells_Apo4 + Cells_Apo_ReOx + 2*Cells_Cycle_G2 + Cells_DSBDamage_G2 + Cells_DSBDamage_S + Cells_SSBDamage_S) - Wip1_G2*pDNAPK_G2*p_dnapk_dea_wip1 - pDNAPK_G2/24
   d/dt pp53_S = -pATM_S*p_p53_act_atm*(pp53_S - 1) - pATR_S*p_p53_act_atr*(pp53_S - 1) - pChk1_S*p_p53_act_chk1*(pp53_S - 1) - pChk2_S*p_p53_act_chk2*(pp53_S - 1) - pp53_S/24
   d/dt pp53_G2 = -pATM_G2*p_p53_act_atm*(pp53_G2 - 1) - pATR_G2*p_p53_act_atr*(pp53_G2 - 1) - pChk1_G2*p_p53_act_chk1*(pp53_G2 - 1) - pChk2_G2*p_p53_act_chk2*(pp53_G2 - 1) - pp53_G2/24
   d/dt yH2AX_S = -pATM_S*p_h2ax_act_atm*(yH2AX_S - 1) - pATR_S*p_h2ax_act_atr*(yH2AX_S - 1) - pDNAPK_S*p_h2ax_act_dnapk*(yH2AX_S - 1) - p_h2ax_dea*yH2AX_S
   d/dt yH2AX_G2 = -pATM_G2*p_h2ax_act_atm*(yH2AX_G2 - 1) - pATR_G2*p_h2ax_act_atr*(yH2AX_G2 - 1) - pDNAPK_G2*p_h2ax_act_dnapk*(yH2AX_G2 - 1) - p_h2ax_dea*yH2AX_G2
   d/dt p21_mRNA_S = -p21_mRNA_S*p_p21_mrna_turn + p_p21_mrna_turn*pp53_S/(Dox_level^6*p_mrna_exp_inh_dox/(Dox_level^6 + 2051163769506115126650927009010577325914962052624822655988331564170754539234110412483304878689/1000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000) + 1)
   d/dt p21_S = -p21_S*p_p21_turn + p21_mRNA_S*p_p21_turn
   d/dt p21_mRNA_G2 = -p21_mRNA_G2*p_p21_mrna_turn + p_p21_mrna_turn*pp53_G2/(Dox_level^6*p_mrna_exp_inh_dox/(Dox_level^6 + 2051163769506115126650927009010577325914962052624822655988331564170754539234110412483304878689/1000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000) + 1)
   d/dt p21_G2 = -p21_G2*p_p21_turn + p21_mRNA_G2*p_p21_turn
   d/dt Wip1_mRNA_S = -Wip1_mRNA_S*p_wip1_mrna_turn + p_wip1_mrna_turn*pp53_S/(Dox_level^6*p_mrna_exp_inh_dox/(Dox_level^6 + 2051163769506115126650927009010577325914962052624822655988331564170754539234110412483304878689/1000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000) + 1)
   d/dt Wip1_S = -Wip1_S*p_wip1_turn + Wip1_mRNA_S*p_wip1_turn
   d/dt Wip1_mRNA_G2 = -Wip1_mRNA_G2*p_wip1_mrna_turn + p_wip1_mrna_turn*pp53_G2/(Dox_level^6*p_mrna_exp_inh_dox/(Dox_level^6 + 2051163769506115126650927009010577325914962052624822655988331564170754539234110412483304878689/1000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000) + 1)
   d/dt Wip1_G2 = -Wip1_G2*p_wip1_turn + Wip1_mRNA_G2*p_wip1_turn

Observables
-----------

.. code-block:: text

   [model1_data1]
   Cells_count = Cells + Cells_Apo + Cells_Apo1 + Cells_Apo2 + Cells_Apo3 + Cells_Apo4 + Cells_Apo_ReOx + Cells_Cycle_G2 + Cells_Cycle_S + Cells_DSBDamage_G2 + Cells_DSBDamage_S + Cells_SSBDamage_S
   CellsCasp_count = Cells_Apo4 + Cells_Apo_ReOx
   pATM_au = scale_patm_au*(pATM_G2 + pATM_S)
   pDNAPK_au = scale_pdnapk_au*(pDNAPK_G2 + pDNAPK_S)
   pChk1_au = scale_pchk1_au*(pChk1_G2 + pChk1_S)
   pChk2_au = scale_pchk2_au*(pChk2_G2 + pChk2_S)
   tp53_au = scale_tp53_au*(pp53_G2 + pp53_S)
   pp53_au = scale_pp53_au*(pp53_G2 + pp53_S)
   tp21_au = scale_tp21_au*(p21_G2 + p21_S)
   yH2AX_au = scale_yh2ax_au*(yH2AX_G2 + yH2AX_S)

   [model1_data2, model1_data3, model1_data5, model1_data6, model1_data8, model1_data9, model1_data10, model1_data11, model1_data14, model1_data15, model1_data17, model1_data18]
   Cells_count = Cells + Cells_Apo + Cells_Apo1 + Cells_Apo2 + Cells_Apo3 + Cells_Apo4 + Cells_Apo_ReOx + Cells_Cycle_G2 + Cells_Cycle_S + Cells_DSBDamage_G2 + Cells_DSBDamage_S + Cells_SSBDamage_S
   CellsCasp_count = Cells_Apo4 + Cells_Apo_ReOx

   [model1_data4, model1_data16]
   Cells_count = Cells + Cells_Apo + Cells_Apo1 + Cells_Apo2 + Cells_Apo3 + Cells_Apo4 + Cells_Apo_ReOx + Cells_Cycle_G2 + Cells_Cycle_S + Cells_DSBDamage_G2 + Cells_DSBDamage_S + Cells_SSBDamage_S
   CellsCasp_count = Cells_Apo4 + Cells_Apo_ReOx
   pATM_au = scale_patm_au*(pATM_G2 + pATM_S)
   pDNAPK_au = scale_pdnapk_au*(pDNAPK_G2 + pDNAPK_S)
   pChk1_au = scale_pchk1_au*(pChk1_G2 + pChk1_S)
   pChk2_au = scale_pchk2_au*(pChk2_G2 + pChk2_S)
   tp53_au = scale_tp53_au*(pp53_G2 + pp53_S)
   pp53_au = scale_pp53_au*(pp53_G2 + pp53_S)
   tp21_au = scale_tp21_au*(p21_G2 + p21_S)

   [model1_data12]
   Cells_count = Cells + Cells_Apo + Cells_Apo1 + Cells_Apo2 + Cells_Apo3 + Cells_Apo4 + Cells_Apo_ReOx + Cells_Cycle_G2 + Cells_Cycle_S + Cells_DSBDamage_G2 + Cells_DSBDamage_S + Cells_SSBDamage_S
   CellsCasp_count = Cells_Apo4 + Cells_Apo_ReOx
   p21_mRNA_fold = scale_p21_mRNA_fold*(p21_mRNA_G2 + p21_mRNA_S) + 1
   Wip1_mRNA_fold = scale_wip1_mRNA_fold*(Wip1_mRNA_G2 + Wip1_mRNA_S) + 1

   [model1_data20]
   pATM_au = scale_patm_au*(pATM_G2 + pATM_S)
   pDNAPK_au = scale_pdnapk_au*(pDNAPK_G2 + pDNAPK_S)
   pChk1_au = scale_pchk1_au*(pChk1_G2 + pChk1_S)
   pChk2_au = scale_pchk2_au*(pChk2_G2 + pChk2_S)
   tp53_au = scale_tp53_au*(pp53_G2 + pp53_S)
   pp53_au = scale_pp53_au*(pp53_G2 + pp53_S)
   tp21_au = scale_tp21_au*(p21_G2 + p21_S)

   [model1_data21, model1_data22, model1_data25, model1_data26, model1_data29, model1_data30]
   pATM_au = scale_patm_au*(pATM_G2 + pATM_S)
   pDNAPK_au = scale_pdnapk_au*(pDNAPK_G2 + pDNAPK_S)
   pChk1_au = scale_pchk1_au*(pChk1_G2 + pChk1_S)
   pChk2_au = scale_pchk2_au*(pChk2_G2 + pChk2_S)
   tp53_au = scale_tp53_au*(pp53_G2 + pp53_S)
   pp53_au = scale_pp53_au*(pp53_G2 + pp53_S)
   tp21_au = scale_tp21_au*(p21_G2 + p21_S)
   yH2AX_au = scale_yh2ax_au*(yH2AX_G2 + yH2AX_S)

   [model1_data32, model1_data34, model1_data35, model1_data37, model1_data39, model1_data40, model1_data46, model1_data48, model1_data49, model1_data51, model1_data53, model1_data54, model1_data60, model1_data62, model1_data63, model1_data65, model1_data67, model1_data68]
   pATM_au = scale_patm_au*(pATM_G2 + pATM_S)
   pChk1_au = scale_pchk1_au*(pChk1_G2 + pChk1_S)
   pChk2_au = scale_pchk2_au*(pChk2_G2 + pChk2_S)
   tp53_au = scale_tp53_au*(pp53_G2 + pp53_S)
   pp53_au = scale_pp53_au*(pp53_G2 + pp53_S)
   tp21_au = scale_tp21_au*(p21_G2 + p21_S)
   yH2AX_au = scale_yh2ax_au*(yH2AX_G2 + yH2AX_S)

   [model1_data33, model1_data36, model1_data38, model1_data41, model1_data47, model1_data50, model1_data52, model1_data55, model1_data58, model1_data61, model1_data64, model1_data66, model1_data69, model1_data72]
   pATM_au = scale_patm_au*(pATM_G2 + pATM_S)
   pDNAPK_au = scale_pdnapk_au*(pDNAPK_G2 + pDNAPK_S)
   pChk1_au = scale_pchk1_au*(pChk1_G2 + pChk1_S)
   pChk2_au = scale_pchk2_au*(pChk2_G2 + pChk2_S)
   tp21_au = scale_tp21_au*(p21_G2 + p21_S)
   yH2AX_au = scale_yh2ax_au*(yH2AX_G2 + yH2AX_S)

   [model1_data44]
   pATM_au = scale_patm_au*(pATM_G2 + pATM_S)
   pChk1_au = scale_pchk1_au*(pChk1_G2 + pChk1_S)
   pChk2_au = scale_pchk2_au*(pChk2_G2 + pChk2_S)
   tp21_au = scale_tp21_au*(p21_G2 + p21_S)
   yH2AX_au = scale_yh2ax_au*(yH2AX_G2 + yH2AX_S)

   [model1_data73, model1_data74, model1_data75, model1_data76, model1_data77, model1_data78, model1_data79, model1_data80, model1_data81, model1_data82, model1_data83, model1_data85, model1_data86, model1_data87, model1_data88, model1_data89, model1_data90]
   p21_mRNA_fold = scale_p21_mRNA_fold*(p21_mRNA_G2 + p21_mRNA_S) + 1
   Wip1_mRNA_fold = scale_wip1_mRNA_fold*(Wip1_mRNA_G2 + Wip1_mRNA_S) + 1

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   Space = 100
   Cells = 3/10
   Cells_Cycle_S = 1/2
   Cells_Cycle_G2 = 1/5
   Cells_SSBDamage_S = 0
   Cells_DSBDamage_S = 0
   Cells_DSBDamage_G2 = 0
   Cells_Apo = 0
   Cells_Apo1 = 0
   Cells_Apo2 = 0
   Cells_Apo3 = 0
   Cells_Apo4 = 0
   Cells_Apo_ReOx = 0
   Cells_Dead = 0
   pATR_S = 0
   pATR_G2 = 0
   pChk1_S = 0
   pChk1_G2 = 0
   pATM_S = 0
   pATM_G2 = 0
   pChk2_S = 0
   pChk2_G2 = 0
   pDNAPK_S = 0
   pDNAPK_G2 = 0
   pp53_S = 0
   pp53_G2 = 0
   yH2AX_S = 0
   yH2AX_G2 = 0
   p21_mRNA_S = 0
   p21_S = 0
   p21_mRNA_G2 = 0
   p21_G2 = 0
   Wip1_mRNA_S = 0
   Wip1_S = 0
   Wip1_mRNA_G2 = 0
   Wip1_G2 = 0

   [model1_data1]
   Gem_level = 0
   Dox_level = 0
   SN38_level = 0
   si_switch1 = 0

   [model1_data2]
   Gem_level = 3/10000
   Dox_level = 0
   SN38_level = 0
   si_switch1 = 0

   [model1_data3]
   Gem_level = 1/500
   Dox_level = 0
   SN38_level = 0
   si_switch1 = 0

   [model1_data4]
   Gem_level = 1/100
   Dox_level = 0
   SN38_level = 0
   si_switch1 = 0

   [model1_data5]
   Gem_level = 1/25
   Dox_level = 0
   SN38_level = 0
   si_switch1 = 0

   [model1_data6]
   Gem_level = 3/50000
   Dox_level = 0
   SN38_level = 0
   si_switch1 = 0

   [model1_data8]
   Gem_level = 0
   Dox_level = 1/625
   SN38_level = 0
   si_switch1 = 0

   [model1_data9]
   Gem_level = 0
   Dox_level = 1/125
   SN38_level = 0
   si_switch1 = 0

   [model1_data10]
   Gem_level = 0
   Dox_level = 1/25
   SN38_level = 0
   si_switch1 = 0

   [model1_data11]
   Gem_level = 0
   Dox_level = 1/5
   SN38_level = 0
   si_switch1 = 0

   [model1_data12]
   Gem_level = 0
   Dox_level = 1
   SN38_level = 0
   si_switch1 = 0

   [model1_data14]
   Gem_level = 0
   Dox_level = 0
   SN38_level = 3/10000
   si_switch1 = 1

   [model1_data15]
   Gem_level = 0
   Dox_level = 0
   SN38_level = 1/500
   si_switch1 = 1

   [model1_data16]
   Gem_level = 0
   Dox_level = 0
   SN38_level = 1/100
   si_switch1 = 1

   [model1_data17]
   Gem_level = 0
   Dox_level = 0
   SN38_level = 1/25
   si_switch1 = 1

   [model1_data18]
   Gem_level = 0
   Dox_level = 0
   SN38_level = 3/50000
   si_switch1 = 1

   [model1_data20]
   Gem_level = 0
   Dox_level = 1/100
   SN38_level = 0
   si_switch1 = 0

   [model1_data21]
   Gem_level = 0
   Dox_level = 1/20
   SN38_level = 0
   si_switch1 = 0

   [model1_data22]
   Gem_level = 0
   Dox_level = 1/10
   SN38_level = 0
   si_switch1 = 0

   [model1_data25]
   Gem_level = 0
   Dox_level = 0
   SN38_level = 1/20
   si_switch1 = 1

   [model1_data26]
   Gem_level = 0
   Dox_level = 0
   SN38_level = 1/10
   si_switch1 = 1

   [model1_data29]
   Gem_level = 1/20
   Dox_level = 0
   SN38_level = 0
   si_switch1 = 0

   [model1_data30]
   Gem_level = 1/10
   Dox_level = 0
   SN38_level = 0
   si_switch1 = 0

   [model1_data32]
   Gem_level = 0
   Dox_level = 1/1280
   SN38_level = 0
   si_switch1 = 0

   [model1_data33]
   Gem_level = 0
   Dox_level = 6173/5000000
   SN38_level = 0
   si_switch1 = 0

   [model1_data34]
   Gem_level = 0
   Dox_level = 1/640
   SN38_level = 0
   si_switch1 = 0

   [model1_data35]
   Gem_level = 0
   Dox_level = 1/320
   SN38_level = 0
   si_switch1 = 0

   [model1_data36]
   Gem_level = 0
   Dox_level = 37037/10000000
   SN38_level = 0
   si_switch1 = 0

   [model1_data37]
   Gem_level = 0
   Dox_level = 1/160
   SN38_level = 0
   si_switch1 = 0

   [model1_data38]
   Gem_level = 0
   Dox_level = 11111/1000000
   SN38_level = 0
   si_switch1 = 0

   [model1_data39]
   Gem_level = 0
   Dox_level = 1/80
   SN38_level = 0
   si_switch1 = 0

   [model1_data40]
   Gem_level = 0
   Dox_level = 1/40
   SN38_level = 0
   si_switch1 = 0

   [model1_data41]
   Gem_level = 0
   Dox_level = 33333/1000000
   SN38_level = 0
   si_switch1 = 0

   [model1_data44]
   Gem_level = 0
   Dox_level = 3/10
   SN38_level = 0
   si_switch1 = 0

   [model1_data46]
   Gem_level = 0
   Dox_level = 0
   SN38_level = 1/1280
   si_switch1 = 1

   [model1_data47]
   Gem_level = 0
   Dox_level = 0

   ... 224 more lines, see the download

Conditions
----------

.. code-block:: text

   model1_data1
   model1_data2
   model1_data3
   model1_data4
   model1_data5
   model1_data6
   model1_data8
   model1_data9
   model1_data10
   model1_data11
   model1_data12
   model1_data14
   model1_data15
   model1_data16
   model1_data17
   model1_data18
   model1_data20
   model1_data21
   model1_data22
   model1_data25
   model1_data26
   model1_data29
   model1_data30
   model1_data32
   model1_data33
   model1_data34
   model1_data35
   model1_data36
   model1_data37
   model1_data38
   model1_data39
   model1_data40
   model1_data41
   model1_data44
   model1_data46
   model1_data47
   model1_data48
   model1_data49
   model1_data50
   model1_data51
   model1_data52
   model1_data53
   model1_data54
   model1_data55
   model1_data58
   model1_data60
   model1_data61
   model1_data62
   model1_data63
   model1_data64
   model1_data65
   model1_data66
   model1_data67
   model1_data68
   model1_data69
   model1_data72
   model1_data73
   model1_data74
   model1_data75
   model1_data76
   model1_data77
   model1_data78
   model1_data79
   model1_data80
   model1_data81
   model1_data82
   model1_data83
   model1_data85
   model1_data86
   model1_data87
   model1_data88
   model1_data89
   model1_data90
