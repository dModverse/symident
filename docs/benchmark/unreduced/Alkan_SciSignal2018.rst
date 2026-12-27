:orphan:

Alkan_SciSignal2018
===================

:doc:`Benchmark <../../benchmark>`, PEtab, before reduction

Reaction network model of the DNA damage response and cell fate in cancer cells treated with
chemotherapeutics, fitted to signaling and cell count data.

:download:`PEtab problem <../files/unreduced_Alkan_SciSignal2018.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("unreduced_Alkan_SciSignal2018/Alkan_SciSignal2018.yaml")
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
   * - k\_apo\_dsb\_g2, k\_apo\_dsb\_s, k\_apo\_ssb, k\_cyc\_arr\_chk1, k\_cyc\_arr\_chk2
     - fixed at a bound
     - estimated
   * - k\_death, k\_death\_delay, kt\_apo
     - fixed at fitted values
     - estimated
   * - k\_dox\_kd, p\_mrna\_exp\_inh\_dox\_kd
     - fixed at one common value
     - estimated separately
   * - k\_lyse, init\_Space
     - fixed at 10, 100
     - estimated
   * - init\_Cells\_Cycle\_S\_rel, init\_Cells\_Cycle\_G2\_rel
     - fixed at 0.5, 0.4
     - estimated
   * - cc\_s\_g2\_rel, cc\_g2\_g1\_rel
     - derived from the initial phase fractions
     - estimated
   * - k\_pro
     - kt / init\_Space
     - estimated
   * - init\_ATR, init\_Chk1, init\_ATM, init\_Chk2, init\_DNAPK, init\_p53, init\_H2AX
     - totals tATR, tChk1, ..., fixed at 1
     - estimated
   * - p\_p21\_mrna\_exp, p\_p21\_exp, p\_wip1\_mrna\_exp, p\_wip1\_exp
     - fixed at 1
     - estimated
   * - p\_atm\_dea, p\_atr\_dea, p\_chk1\_dea, p\_chk2\_dea, p\_dnapk\_dea, p\_p53\_dea
     - fixed at 1/24
     - estimated
   * - k\_dox\_hill, p\_mrna\_exp\_inh\_dox\_hill
     - fixed at 6
     - estimated
   * - inhibitor parameters (k\_pro\_inh\_\*, p\_inh\_\*, k\_sur\_inh\_\*)
     - without effect, the inhibitor levels are 0
     - left out

Result
------

.. code-block:: text

   Result:  rank 68 / 80  |  12 non-identifiable directions

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁   (exact)
          ξ(init_ATR)       :  + init_ATR
          ξ(k_rep_hr)       :  - k_rep_hr
          ξ(k_rep_s)        :  - k_rep_s
          ξ(p_chk1_act)     :  - p_chk1_act
          ξ(p_h2ax_act_atr) :  - p_h2ax_act_atr
          ξ(p_p53_act_atr)  :  - p_p53_act_atr

     X₂   (exact)
          ξ(init_Chk1)      :  + init_Chk1
          ξ(k_cyc_arr_chk1) :  - k_cyc_arr_chk1
          ξ(p_p53_act_chk1) :  - p_p53_act_chk1
          ξ(scale_pchk1_au) :  - scale_pchk1_au

     X₃   (exact)
          ξ(init_ATM)       :  + init_ATM
          ξ(k_rep_hr)       :  - k_rep_hr
          ξ(p_atr_act_atm)  :  - p_atr_act_atm
          ξ(p_chk2_act)     :  - p_chk2_act
          ξ(p_h2ax_act_atm) :  - p_h2ax_act_atm
          ξ(p_p53_act_atm)  :  - p_p53_act_atm
          ξ(scale_patm_au)  :  - scale_patm_au

     X₄   (exact)
          ξ(init_Chk2)      :  + init_Chk2
          ξ(k_cyc_arr_chk2) :  - k_cyc_arr_chk2
          ξ(p_p53_act_chk2) :  - p_p53_act_chk2
          ξ(scale_pchk2_au) :  - scale_pchk2_au

     X₅   (exact)
          ξ(init_DNAPK)       :  + init_DNAPK
          ξ(k_rep_nhej)       :  - k_rep_nhej
          ξ(p_h2ax_act_dnapk) :  - p_h2ax_act_dnapk
          ξ(scale_pdnapk_au)  :  - scale_pdnapk_au

     X₆   (exact)
          ξ(init_p53)        :  + init_p53
          ξ(k_apo_dsb_g2)    :  - k_apo_dsb_g2
          ξ(k_apo_dsb_s)     :  - k_apo_dsb_s
          ξ(k_apo_ssb)       :  - k_apo_ssb
          ξ(p_p21_mrna_exp)  :  - p_p21_mrna_exp
          ξ(p_wip1_mrna_exp) :  - p_wip1_mrna_exp
          ξ(scale_pp53_au)   :  - scale_pp53_au
          ξ(scale_tp53_au)   :  - scale_tp53_au

     X₇   (exact)
          ξ(p_p21_exp)           :  + p_p21_exp
          ξ(p_p21_mrna_exp)      :  - p_p21_mrna_exp
          ξ(scale_p21_mRNA_fold) :  + scale_p21_mRNA_fold

     X₈   (exact)
          ξ(p_p21_exp)     :  + p_p21_exp
          ξ(scale_tp21_au) :  - scale_tp21_au

     X₉   (exact)
          ξ(p_wip1_exp)           :  + p_wip1_exp
          ξ(p_wip1_mrna_exp)      :  - p_wip1_mrna_exp
          ξ(scale_wip1_mRNA_fold) :  + scale_wip1_mRNA_fold

     X₁₀  (exact)
          ξ(p_chk1_dea_wip1)  :  + p_chk1_dea_wip1
          ξ(p_chk2_dea_wip1)  :  + p_chk2_dea_wip1
          ξ(p_dnapk_dea_wip1) :  + p_dnapk_dea_wip1
          ξ(p_wip1_exp)       :  - p_wip1_exp

     X₁₁  (exact)
          ξ(init_H2AX)      :  + init_H2AX
          ξ(scale_yh2ax_au) :  - scale_yh2ax_au

     X₁₂  (exact)
          ξ(cc_g2_g1_rel) :  + cc_g2_g1_rel
          ξ(cc_s_g2_rel)  :  + cc_s_g2_rel
          ξ(kt)           :  - kt

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 12 of 12 directions.

   Trafo (non-identity entries)
     cc_g2_g1_rel         = 1
     init_ATR             = 1
     init_Chk1            = 1
     init_Chk2            = 1
     init_DNAPK           = 1
     init_H2AX            = 1
     init_p53             = 1
     k_rep_hr             = 1
     p_chk1_dea_wip1      = 1
     scale_p21_mRNA_fold  = 1
     scale_tp21_au        = 1
     scale_wip1_mRNA_fold = 1

   Sections:
     {X₁, X₃}               init_ATR = 1, k_rep_hr = 1
     {X₂}                   init_Chk1 = 1
     {X₄}                   init_Chk2 = 1
     {X₅}                   init_DNAPK = 1
     {X₆, X₇, X₈, X₉, X₁₀}  init_p53 = 1, scale_p21_mRNA_fold = 1, scale_tp21_au = 1, scale_wip1_mRNA_fold = 1, p_chk1_dea_wip1 = 1
     {X₁₁}                  init_H2AX = 1
     {X₁₂}                  cc_g2_g1_rel = 1
     summary(detailed=True) explains each section.

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt Cells = -Cells*Dox_level^k_dox_hill*Dox_on*k_dox_apo/(Dox_level^k_dox_hill + k_dox_kd^k_dox_hill) - Cells*Space*k_pro + 2*Cells_Cycle_G2*cc_g2_g1_rel*kt
   d/dt Space = -Cells*Space*k_pro + Cells_Dead*k_lyse
   d/dt Cells_Cycle_S = Cells*Space*k_pro - Cells_Cycle_S*Dox_level^k_dox_hill*Dox_on*k_dox_apo/(Dox_level^k_dox_hill + k_dox_kd^k_dox_hill) - Cells_Cycle_S*Gem_level*k_damage_gem_ssb - Cells_Cycle_S*SN38_level*k_damage_sn38_ssb - Cells_Cycle_S*cc_s_g2_rel*kt + Cells_DSBDamage_S*k_rep_nhej*pDNAPK_S/(Cells_DSBDamage_S + k_rep_nhej_sat) + Cells_SSBDamage_S*k_rep_s*pATR_S
   d/dt Cells_Cycle_G2 = -Cells_Cycle_G2*Dox_level*k_damage_dox_dsb - Cells_Cycle_G2*Dox_level^k_dox_hill*Dox_on*k_dox_apo/(Dox_level^k_dox_hill + k_dox_kd^k_dox_hill) - Cells_Cycle_G2*cc_g2_g1_rel*kt + Cells_Cycle_S*cc_s_g2_rel*kt + Cells_DSBDamage_G2*k_rep_hr*pATM_G2*pATR_G2 + Cells_DSBDamage_G2*k_rep_nhej*pDNAPK_G2/(Cells_DSBDamage_G2 + k_rep_nhej_sat)
   d/dt Cells_Apo = -Cells_Apo*Dox_level^k_dox_hill*Dox_on*k_dox_apo/(Dox_level^k_dox_hill + k_dox_kd^k_dox_hill) - Cells_Apo*k_death_delay + Cells_DSBDamage_G2*k_apo_dsb_g2*pp53_G2 + 2*Cells_DSBDamage_G2*kt_apo/(k_cyc_arr_chk2*pChk2_G2 + 1) + Cells_DSBDamage_S*k_apo_dsb_s*pp53_S + 2*Cells_DSBDamage_S*kt_apo/(k_cyc_arr_chk1*pChk1_S + 1) + Cells_SSBDamage_S*k_apo_ssb*pp53_S + 2*Cells_SSBDamage_S*kt_apo/(k_cyc_arr_chk1*pChk1_S + 1)
   d/dt Cells_Apo1 = Cells_Apo*k_death_delay - Cells_Apo1*Dox_level^k_dox_hill*Dox_on*k_dox_apo/(Dox_level^k_dox_hill + k_dox_kd^k_dox_hill) - Cells_Apo1*k_death_delay
   d/dt Cells_Apo2 = Cells_Apo1*k_death_delay - Cells_Apo2*Dox_level^k_dox_hill*Dox_on*k_dox_apo/(Dox_level^k_dox_hill + k_dox_kd^k_dox_hill) - Cells_Apo2*k_death_delay
   d/dt Cells_Apo3 = Cells_Apo2*k_death_delay - Cells_Apo3*Dox_level^k_dox_hill*Dox_on*k_dox_apo/(Dox_level^k_dox_hill + k_dox_kd^k_dox_hill) - Cells_Apo3*k_death_delay
   d/dt Cells_Apo4 = Cells_Apo3*k_death_delay - Cells_Apo4*Dox_level^k_dox_hill*Dox_on*k_dox_apo/(Dox_level^k_dox_hill + k_dox_kd^k_dox_hill) - Cells_Apo4*k_death
   d/dt Cells_Dead = Cells_Apo4*k_death + Cells_Apo_ReOx*k_death_reox - Cells_Dead*k_lyse
   d/dt Cells_Apo_ReOx = Cells*Dox_level^k_dox_hill*Dox_on*k_dox_apo/(Dox_level^k_dox_hill + k_dox_kd^k_dox_hill) + Cells_Apo*Dox_level^k_dox_hill*Dox_on*k_dox_apo/(Dox_level^k_dox_hill + k_dox_kd^k_dox_hill) + Cells_Apo1*Dox_level^k_dox_hill*Dox_on*k_dox_apo/(Dox_level^k_dox_hill + k_dox_kd^k_dox_hill) + Cells_Apo2*Dox_level^k_dox_hill*Dox_on*k_dox_apo/(Dox_level^k_dox_hill + k_dox_kd^k_dox_hill) + Cells_Apo3*Dox_level^k_dox_hill*Dox_on*k_dox_apo/(Dox_level^k_dox_hill + k_dox_kd^k_dox_hill) + Cells_Apo4*Dox_level^k_dox_hill*Dox_on*k_dox_apo/(Dox_level^k_dox_hill + k_dox_kd^k_dox_hill) - Cells_Apo_ReOx*k_death_reox + Cells_Cycle_G2*Dox_level^k_dox_hill*Dox_on*k_dox_apo/(Dox_level^k_dox_hill + k_dox_kd^k_dox_hill) + Cells_Cycle_S*Dox_level^k_dox_hill*Dox_on*k_dox_apo/(Dox_level^k_dox_hill + k_dox_kd^k_dox_hill) + Cells_DSBDamage_G2*Dox_level^k_dox_hill*Dox_on*k_dox_apo/(Dox_level^k_dox_hill + k_dox_kd^k_dox_hill) + Cells_DSBDamage_S*Dox_level^k_dox_hill*Dox_on*k_dox_apo/(Dox_level^k_dox_hill + k_dox_kd^k_dox_hill) + Cells_SSBDamage_S*Dox_level^k_dox_hill*Dox_on*k_dox_apo/(Dox_level^k_dox_hill + k_dox_kd^k_dox_hill)
   d/dt Cells_SSBDamage_S = Cells_Cycle_S*Gem_level*k_damage_gem_ssb + Cells_Cycle_S*SN38_level*k_damage_sn38_ssb - Cells_SSBDamage_S*Dox_level^k_dox_hill*Dox_on*k_dox_apo/(Dox_level^k_dox_hill + k_dox_kd^k_dox_hill) - Cells_SSBDamage_S*k_apo_ssb*pp53_S - Cells_SSBDamage_S*k_rep_s*pATR_S - Cells_SSBDamage_S*kt_apo/(k_cyc_arr_chk1*pChk1_S + 1) - Cells_SSBDamage_S*(SN38_on*k_ssb_to_dsb_sn38 + k_ssb_to_dsb)
   d/dt Cells_DSBDamage_S = -Cells_DSBDamage_S*Dox_level^k_dox_hill*Dox_on*k_dox_apo/(Dox_level^k_dox_hill + k_dox_kd^k_dox_hill) - Cells_DSBDamage_S*k_apo_dsb_s*pp53_S - Cells_DSBDamage_S*k_rep_nhej*pDNAPK_S/(Cells_DSBDamage_S + k_rep_nhej_sat) - Cells_DSBDamage_S*kt_apo/(k_cyc_arr_chk1*pChk1_S + 1) + Cells_SSBDamage_S*(SN38_on*k_ssb_to_dsb_sn38 + k_ssb_to_dsb)
   d/dt Cells_DSBDamage_G2 = Cells_Cycle_G2*Dox_level*k_damage_dox_dsb - Cells_DSBDamage_G2*Dox_level^k_dox_hill*Dox_on*k_dox_apo/(Dox_level^k_dox_hill + k_dox_kd^k_dox_hill) - Cells_DSBDamage_G2*k_apo_dsb_g2*pp53_G2 - Cells_DSBDamage_G2*k_rep_hr*pATM_G2*pATR_G2 - Cells_DSBDamage_G2*k_rep_nhej*pDNAPK_G2/(Cells_DSBDamage_G2 + k_rep_nhej_sat) - Cells_DSBDamage_G2*kt_apo/(k_cyc_arr_chk2*pChk2_G2 + 1)
   d/dt ATR_S = -ATR_S*Cells_SSBDamage_S*p_atr_act_ssb/(Cells + Cells_Apo + Cells_Apo1 + Cells_Apo2 + Cells_Apo3 + Cells_Apo4 + Cells_Apo_ReOx + Cells_Cycle_G2 + Cells_Cycle_S + Cells_DSBDamage_G2 + Cells_DSBDamage_S + Cells_SSBDamage_S) - ATR_S*pATM_S*p_atr_act_atm + pATR_S*p_atr_dea
   d/dt pATR_S = ATR_S*Cells_SSBDamage_S*p_atr_act_ssb/(Cells + Cells_Apo + Cells_Apo1 + Cells_Apo2 + Cells_Apo3 + Cells_Apo4 + Cells_Apo_ReOx + Cells_Cycle_G2 + Cells_Cycle_S + Cells_DSBDamage_G2 + Cells_DSBDamage_S + Cells_SSBDamage_S) + ATR_S*pATM_S*p_atr_act_atm - pATR_S*p_atr_dea
   d/dt Chk1_S = -Chk1_S*pATR_S*p_chk1_act + Wip1_S*pChk1_S*p_chk1_dea_wip1 + pChk1_S*p_chk1_dea
   d/dt pChk1_S = Chk1_S*pATR_S*p_chk1_act - Wip1_S*pChk1_S*p_chk1_dea_wip1 - pChk1_S*p_chk1_dea
   d/dt ATM_S = -ATM_S*Cells_DSBDamage_S*p_atm_act_dsb/(Cells + Cells_Apo + Cells_Apo1 + Cells_Apo2 + Cells_Apo3 + Cells_Apo4 + Cells_Apo_ReOx + Cells_Cycle_G2 + Cells_Cycle_S + Cells_DSBDamage_G2 + Cells_DSBDamage_S + Cells_SSBDamage_S) + pATM_S*p_atm_dea
   d/dt pATM_S = ATM_S*Cells_DSBDamage_S*p_atm_act_dsb/(Cells + Cells_Apo + Cells_Apo1 + Cells_Apo2 + Cells_Apo3 + Cells_Apo4 + Cells_Apo_ReOx + Cells_Cycle_G2 + Cells_Cycle_S + Cells_DSBDamage_G2 + Cells_DSBDamage_S + Cells_SSBDamage_S) - pATM_S*p_atm_dea
   d/dt Chk2_S = -Chk2_S*pATM_S*p_chk2_act + Wip1_S*pChk2_S*p_chk2_dea_wip1 + pChk2_S*p_chk2_dea
   d/dt pChk2_S = Chk2_S*pATM_S*p_chk2_act - Wip1_S*pChk2_S*p_chk2_dea_wip1 - pChk2_S*p_chk2_dea
   d/dt DNAPK_S = -Cells_DSBDamage_S*DNAPK_S*p_dnapk_act/(Cells + Cells_Apo + Cells_Apo1 + Cells_Apo2 + Cells_Apo3 + Cells_Apo4 + Cells_Apo_ReOx + Cells_Cycle_G2 + Cells_Cycle_S + Cells_DSBDamage_G2 + Cells_DSBDamage_S + Cells_SSBDamage_S) + Wip1_S*pDNAPK_S*p_dnapk_dea_wip1 + pDNAPK_S*p_dnapk_dea
   d/dt pDNAPK_S = Cells_DSBDamage_S*DNAPK_S*p_dnapk_act/(Cells + Cells_Apo + Cells_Apo1 + Cells_Apo2 + Cells_Apo3 + Cells_Apo4 + Cells_Apo_ReOx + Cells_Cycle_G2 + Cells_Cycle_S + Cells_DSBDamage_G2 + Cells_DSBDamage_S + Cells_SSBDamage_S) - Wip1_S*pDNAPK_S*p_dnapk_dea_wip1 - pDNAPK_S*p_dnapk_dea
   d/dt p53_S = -p53_S*pATM_S*p_p53_act_atm - p53_S*pATR_S*p_p53_act_atr - p53_S*pChk1_S*p_p53_act_chk1 - p53_S*pChk2_S*p_p53_act_chk2 + p_p53_dea*pp53_S
   d/dt pp53_S = p53_S*pATM_S*p_p53_act_atm + p53_S*pATR_S*p_p53_act_atr + p53_S*pChk1_S*p_p53_act_chk1 + p53_S*pChk2_S*p_p53_act_chk2 - p_p53_dea*pp53_S
   d/dt p21_mRNA_S = -p21_mRNA_S*p_p21_mrna_turn + p_p21_mrna_exp*p_p21_mrna_turn*pp53_S/(Dox_level^p_mrna_exp_inh_dox_hill*Dox_on*p_mrna_exp_inh_dox/(Dox_level^p_mrna_exp_inh_dox_hill + p_mrna_exp_inh_dox_kd^p_mrna_exp_inh_dox_hill) + 1)
   d/dt p21_S = -p21_S*p_p21_turn + p21_mRNA_S*p_p21_exp*p_p21_turn
   d/dt Wip1_mRNA_S = -Wip1_mRNA_S*p_wip1_mrna_turn + p_wip1_mrna_exp*p_wip1_mrna_turn*pp53_S/(Dox_level^p_mrna_exp_inh_dox_hill*Dox_on*p_mrna_exp_inh_dox/(Dox_level^p_mrna_exp_inh_dox_hill + p_mrna_exp_inh_dox_kd^p_mrna_exp_inh_dox_hill) + 1)
   d/dt Wip1_S = -Wip1_S*p_wip1_turn + Wip1_mRNA_S*p_wip1_exp*p_wip1_turn
   d/dt H2AX_S = -H2AX_S*pATM_S*p_h2ax_act_atm - H2AX_S*pATR_S*p_h2ax_act_atr - H2AX_S*pDNAPK_S*p_h2ax_act_dnapk + p_h2ax_dea*yH2AX_S
   d/dt yH2AX_S = H2AX_S*pATM_S*p_h2ax_act_atm + H2AX_S*pATR_S*p_h2ax_act_atr + H2AX_S*pDNAPK_S*p_h2ax_act_dnapk - p_h2ax_dea*yH2AX_S
   d/dt ATR_G2 = -ATR_G2*pATM_G2*p_atr_act_atm + pATR_G2*p_atr_dea
   d/dt pATR_G2 = ATR_G2*pATM_G2*p_atr_act_atm - pATR_G2*p_atr_dea
   d/dt Chk1_G2 = -Chk1_G2*pATR_G2*p_chk1_act + Wip1_G2*pChk1_G2*p_chk1_dea_wip1 + pChk1_G2*p_chk1_dea
   d/dt pChk1_G2 = Chk1_G2*pATR_G2*p_chk1_act - Wip1_G2*pChk1_G2*p_chk1_dea_wip1 - pChk1_G2*p_chk1_dea
   d/dt ATM_G2 = -ATM_G2*Cells_DSBDamage_G2*p_atm_act_dsb/(Cells + Cells_Apo + Cells_Apo1 + Cells_Apo2 + Cells_Apo3 + Cells_Apo4 + Cells_Apo_ReOx + 2*Cells_Cycle_G2 + Cells_DSBDamage_G2 + Cells_DSBDamage_S + Cells_SSBDamage_S) + pATM_G2*p_atm_dea
   d/dt pATM_G2 = ATM_G2*Cells_DSBDamage_G2*p_atm_act_dsb/(Cells + Cells_Apo + Cells_Apo1 + Cells_Apo2 + Cells_Apo3 + Cells_Apo4 + Cells_Apo_ReOx + 2*Cells_Cycle_G2 + Cells_DSBDamage_G2 + Cells_DSBDamage_S + Cells_SSBDamage_S) - pATM_G2*p_atm_dea
   d/dt Chk2_G2 = -Chk2_G2*pATM_G2*p_chk2_act + Wip1_G2*pChk2_G2*p_chk2_dea_wip1 + pChk2_G2*p_chk2_dea
   d/dt pChk2_G2 = Chk2_G2*pATM_G2*p_chk2_act - Wip1_G2*pChk2_G2*p_chk2_dea_wip1 - pChk2_G2*p_chk2_dea
   d/dt DNAPK_G2 = -Cells_DSBDamage_G2*DNAPK_G2*p_dnapk_act/(Cells + Cells_Apo + Cells_Apo1 + Cells_Apo2 + Cells_Apo3 + Cells_Apo4 + Cells_Apo_ReOx + 2*Cells_Cycle_G2 + Cells_DSBDamage_G2 + Cells_DSBDamage_S + Cells_SSBDamage_S) + Wip1_G2*pDNAPK_G2*p_dnapk_dea_wip1 + pDNAPK_G2*p_dnapk_dea
   d/dt pDNAPK_G2 = Cells_DSBDamage_G2*DNAPK_G2*p_dnapk_act/(Cells + Cells_Apo + Cells_Apo1 + Cells_Apo2 + Cells_Apo3 + Cells_Apo4 + Cells_Apo_ReOx + 2*Cells_Cycle_G2 + Cells_DSBDamage_G2 + Cells_DSBDamage_S + Cells_SSBDamage_S) - Wip1_G2*pDNAPK_G2*p_dnapk_dea_wip1 - pDNAPK_G2*p_dnapk_dea
   d/dt p53_G2 = -p53_G2*pATM_G2*p_p53_act_atm - p53_G2*pATR_G2*p_p53_act_atr - p53_G2*pChk1_G2*p_p53_act_chk1 - p53_G2*pChk2_G2*p_p53_act_chk2 + p_p53_dea*pp53_G2
   d/dt pp53_G2 = p53_G2*pATM_G2*p_p53_act_atm + p53_G2*pATR_G2*p_p53_act_atr + p53_G2*pChk1_G2*p_p53_act_chk1 + p53_G2*pChk2_G2*p_p53_act_chk2 - p_p53_dea*pp53_G2
   d/dt p21_mRNA_G2 = -p21_mRNA_G2*p_p21_mrna_turn + p_p21_mrna_exp*p_p21_mrna_turn*pp53_G2/(Dox_level^p_mrna_exp_inh_dox_hill*Dox_on*p_mrna_exp_inh_dox/(Dox_level^p_mrna_exp_inh_dox_hill + p_mrna_exp_inh_dox_kd^p_mrna_exp_inh_dox_hill) + 1)
   d/dt p21_G2 = -p21_G2*p_p21_turn + p21_mRNA_G2*p_p21_exp*p_p21_turn
   d/dt Wip1_mRNA_G2 = -Wip1_mRNA_G2*p_wip1_mrna_turn + p_wip1_mrna_exp*p_wip1_mrna_turn*pp53_G2/(Dox_level^p_mrna_exp_inh_dox_hill*Dox_on*p_mrna_exp_inh_dox/(Dox_level^p_mrna_exp_inh_dox_hill + p_mrna_exp_inh_dox_kd^p_mrna_exp_inh_dox_hill) + 1)
   d/dt Wip1_G2 = -Wip1_G2*p_wip1_turn + Wip1_mRNA_G2*p_wip1_exp*p_wip1_turn
   d/dt H2AX_G2 = -H2AX_G2*pATM_G2*p_h2ax_act_atm - H2AX_G2*pATR_G2*p_h2ax_act_atr - H2AX_G2*pDNAPK_G2*p_h2ax_act_dnapk + p_h2ax_dea*yH2AX_G2
   d/dt yH2AX_G2 = H2AX_G2*pATM_G2*p_h2ax_act_atm + H2AX_G2*pATR_G2*p_h2ax_act_atr + H2AX_G2*pDNAPK_G2*p_h2ax_act_dnapk - p_h2ax_dea*yH2AX_G2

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

   [model1_data10, model1_data11, model1_data14, model1_data15, model1_data17, model1_data18, model1_data2, model1_data3, model1_data5, model1_data6, model1_data8, model1_data9]
   Cells_count = Cells + Cells_Apo + Cells_Apo1 + Cells_Apo2 + Cells_Apo3 + Cells_Apo4 + Cells_Apo_ReOx + Cells_Cycle_G2 + Cells_Cycle_S + Cells_DSBDamage_G2 + Cells_DSBDamage_S + Cells_SSBDamage_S
   CellsCasp_count = Cells_Apo4 + Cells_Apo_ReOx

   [model1_data12]
   Cells_count = Cells + Cells_Apo + Cells_Apo1 + Cells_Apo2 + Cells_Apo3 + Cells_Apo4 + Cells_Apo_ReOx + Cells_Cycle_G2 + Cells_Cycle_S + Cells_DSBDamage_G2 + Cells_DSBDamage_S + Cells_SSBDamage_S
   CellsCasp_count = Cells_Apo4 + Cells_Apo_ReOx
   p21_mRNA_fold = scale_p21_mRNA_fold*(p21_mRNA_G2 + p21_mRNA_S) + 1
   Wip1_mRNA_fold = scale_wip1_mRNA_fold*(Wip1_mRNA_G2 + Wip1_mRNA_S) + 1

   [model1_data16, model1_data4]
   Cells_count = Cells + Cells_Apo + Cells_Apo1 + Cells_Apo2 + Cells_Apo3 + Cells_Apo4 + Cells_Apo_ReOx + Cells_Cycle_G2 + Cells_Cycle_S + Cells_DSBDamage_G2 + Cells_DSBDamage_S + Cells_SSBDamage_S
   CellsCasp_count = Cells_Apo4 + Cells_Apo_ReOx
   pATM_au = scale_patm_au*(pATM_G2 + pATM_S)
   pDNAPK_au = scale_pdnapk_au*(pDNAPK_G2 + pDNAPK_S)
   pChk1_au = scale_pchk1_au*(pChk1_G2 + pChk1_S)
   pChk2_au = scale_pchk2_au*(pChk2_G2 + pChk2_S)
   tp53_au = scale_tp53_au*(pp53_G2 + pp53_S)
   pp53_au = scale_pp53_au*(pp53_G2 + pp53_S)
   tp21_au = scale_tp21_au*(p21_G2 + p21_S)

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

   Cells = (1 - init_Cells_Cycle_G2_rel)*(1 - init_Cells_Cycle_S_rel)
   Space = init_Space
   Cells_Cycle_S = init_Cells_Cycle_S_rel
   Cells_Cycle_G2 = init_Cells_Cycle_G2_rel*(1 - init_Cells_Cycle_S_rel)
   Cells_Apo = 0
   Cells_Apo1 = 0
   Cells_Apo2 = 0
   Cells_Apo3 = 0
   Cells_Apo4 = 0
   Cells_Dead = 0
   Cells_Apo_ReOx = 0
   Cells_SSBDamage_S = 0
   Cells_DSBDamage_S = 0
   Cells_DSBDamage_G2 = 0
   ATR_S = init_ATR
   pATR_S = 0
   Chk1_S = init_Chk1
   pChk1_S = 0
   ATM_S = init_ATM
   pATM_S = 0
   Chk2_S = init_Chk2
   pChk2_S = 0
   DNAPK_S = init_DNAPK
   pDNAPK_S = 0
   p53_S = init_p53
   pp53_S = 0
   p21_mRNA_S = 0
   p21_S = 0
   Wip1_mRNA_S = 0
   Wip1_S = 0
   H2AX_S = init_H2AX
   yH2AX_S = 0
   ATR_G2 = init_ATR
   pATR_G2 = 0
   Chk1_G2 = init_Chk1
   pChk1_G2 = 0
   ATM_G2 = init_ATM
   pATM_G2 = 0
   Chk2_G2 = init_Chk2
   pChk2_G2 = 0
   DNAPK_G2 = init_DNAPK
   pDNAPK_G2 = 0
   p53_G2 = init_p53
   pp53_G2 = 0
   p21_mRNA_G2 = 0
   p21_G2 = 0
   Wip1_mRNA_G2 = 0
   Wip1_G2 = 0
   H2AX_G2 = init_H2AX
   yH2AX_G2 = 0

   [model1_data1]
   Dox_on = 0
   Dox_level = 0
   Gem_level = 0
   SN38_level = 0
   SN38_on = 0

   [model1_data10]
   Dox_on = 1
   Dox_level = 1/25
   Gem_level = 0
   SN38_level = 0
   SN38_on = 0

   [model1_data11]
   Dox_on = 1
   Dox_level = 1/5
   Gem_level = 0
   SN38_level = 0
   SN38_on = 0

   [model1_data12]
   Dox_on = 1
   Dox_level = 1
   Gem_level = 0
   SN38_level = 0
   SN38_on = 0

   [model1_data14]
   Dox_on = 0
   Dox_level = 0
   Gem_level = 0
   SN38_level = 3/10000
   SN38_on = 1

   [model1_data15]
   Dox_on = 0
   Dox_level = 0
   Gem_level = 0
   SN38_level = 1/500
   SN38_on = 1

   [model1_data16]
   Dox_on = 0
   Dox_level = 0
   Gem_level = 0
   SN38_level = 1/100
   SN38_on = 1

   [model1_data17]
   Dox_on = 0
   Dox_level = 0
   Gem_level = 0
   SN38_level = 1/25
   SN38_on = 1

   [model1_data18]
   Dox_on = 0
   Dox_level = 0
   Gem_level = 0
   SN38_level = 3/50000
   SN38_on = 1

   [model1_data2]
   Dox_on = 0
   Dox_level = 0
   Gem_level = 3/10000
   SN38_level = 0
   SN38_on = 0

   [model1_data20]
   Dox_on = 1
   Dox_level = 1/100
   Gem_level = 0
   SN38_level = 0
   SN38_on = 0

   [model1_data21]
   Dox_on = 1
   Dox_level = 1/20
   Gem_level = 0
   SN38_level = 0
   SN38_on = 0

   [model1_data22]
   Dox_on = 1
   Dox_level = 1/10
   Gem_level = 0
   SN38_level = 0
   SN38_on = 0

   [model1_data25]
   Dox_on = 0
   Dox_level = 0
   Gem_level = 0
   SN38_level = 1/20
   SN38_on = 1

   [model1_data26]
   Dox_on = 0
   Dox_level = 0
   Gem_level = 0
   SN38_level = 1/10
   SN38_on = 1

   [model1_data29]
   Dox_on = 0
   Dox_level = 0
   Gem_level = 1/20
   SN38_level = 0
   SN38_on = 0

   [model1_data3]
   Dox_on = 0
   Dox_level = 0
   Gem_level = 1/500
   SN38_level = 0
   SN38_on = 0

   [model1_data30]
   Dox_on = 0
   Dox_level = 0
   Gem_level = 1/10
   SN38_level = 0
   SN38_on = 0

   [model1_data32]
   Dox_on = 1
   Dox_level = 1/1280
   Gem_level = 0
   SN38_level = 0
   SN38_on = 0

   [model1_data33]
   Dox_on = 1
   Dox_level = 6173/5000000
   Gem_level = 0
   SN38_level = 0
   SN38_on = 0

   [model1_data34]
   Dox_on = 1
   Dox_level = 1/640
   Gem_level = 0
   SN38_level = 0
   SN38_on = 0

   [model1_data35]
   Dox_on = 1
   Dox_level = 1/320
   Gem_level = 0
   SN38_level = 0
   SN38_on = 0

   [model1_data36]
   Dox_on = 1
   Dox_level = 37037/10000000
   Gem_level = 0
   SN38_level = 0
   SN38_on = 0

   [model1_data37]
   Dox_on = 1
   Dox_level = 1/160
   Gem_level = 0
   SN38_level = 0
   SN38_on = 0

   [model1_data38]
   Dox_on = 1
   Dox_level = 11111/1000000
   Gem_level = 0
   SN38_level = 0
   SN38_on = 0

   [model1_data39]
   Dox_on = 1
   Dox_level = 1/80
   Gem_level = 0
   SN38_level = 0
   SN38_on = 0

   [model1_data4]
   Dox_on = 0
   Dox_level = 0
   Gem_level = 1/100
   SN38_level = 0
   SN38_on = 0

   [model1_data40]
   Dox_on = 1
   Dox_level = 1/40
   Gem_level = 0
   SN38_level = 0
   SN38_on = 0

   [model1_data41]
   Dox_on = 1
   Dox_level = 33333/1000000

   ... 311 more lines, see the download

Conditions
----------

.. code-block:: text

   model1_data1
   model1_data10
   model1_data11
   model1_data12
   model1_data14
   model1_data15
   model1_data16
   model1_data17
   model1_data18
   model1_data2
   model1_data20
   model1_data21
   model1_data22
   model1_data25
   model1_data26
   model1_data29
   model1_data3
   model1_data30
   model1_data32
   model1_data33
   model1_data34
   model1_data35
   model1_data36
   model1_data37
   model1_data38
   model1_data39
   model1_data4
   model1_data40
   model1_data41
   model1_data44
   model1_data46
   model1_data47
   model1_data48
   model1_data49
   model1_data5
   model1_data50
   model1_data51
   model1_data52
   model1_data53
   model1_data54
   model1_data55
   model1_data58
   model1_data6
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
   model1_data8
   model1_data80
   model1_data81
   model1_data82
   model1_data83
   model1_data85
   model1_data86
   model1_data87
   model1_data88
   model1_data89
   model1_data9
   model1_data90
