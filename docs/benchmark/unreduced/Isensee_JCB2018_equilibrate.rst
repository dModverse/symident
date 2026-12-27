:orphan:

Isensee_JCB2018_equilibrate
===========================

:doc:`Benchmark <../../benchmark>`, PEtab, before reduction

Reaction network model of cAMP-induced PKA activation and phosphorylation of its regulatory
subunit in rat sensory neurons under pharmacological perturbations.

:download:`PEtab problem <../files/unreduced_Isensee_JCB2018_equilibrate.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("unreduced_Isensee_JCB2018_equilibrate/Isensee_JCB2018_equilibrate.yaml")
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
   * - init\_AC, init\_RIIp\_C\_2, init\_PDE
     - AC\_total, RII2\_total, PDE\_total, fixed at 1
     - estimated
   * - s\_Calpha\_JI09\_160201\_Drg453\_452\_CycNuc
     - fixed at 1
     - estimated
   * - xi\_pAC, xi\_pPDE, xi\_i\_Rp8\_Br\_cAMPS\_pAB, xi\_i\_Rp8\_pCPT\_cAMPS\_pAB, xi\_i\_Rp\_cAMPS\_pAB, xi\_i\_Sp8\_Br\_cAMPS\_AM
     - fixed at 1 after model selection
     - estimated
   * - kp\_AC, kdp\_AC, kf\_PDE\_Csub, KD\_PDE\_Csub
     - fixed at 0 after model selection
     - estimated
   * - b\_pRII\_global, b\_Calpha\_global
     - estimated offsets of the observables
     - removed

Result
------

.. code-block:: text

   Result:  rank 45 / 55  |  10 non-identifiable directions

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁   (exact)
          ξ(xi_KD_Sp8_Br_cAMPS)   :  + xi_KD_Sp8_Br_cAMPS
          ξ(xi_b_Sp8_Br_cAMPS)    :  - xi_b_Sp8_Br_cAMPS
          ξ(xi_i_Sp8_Br_cAMPS_AM) :  + xi_i_Sp8_Br_cAMPS_AM

     X₂   (exact)
          ξ(xi_KD_Rp8_Br_cAMPS)    :  + xi_KD_Rp8_Br_cAMPS
          ξ(xi_b_Rp8_Br_cAMPS)     :  - xi_b_Rp8_Br_cAMPS
          ξ(xi_i_Rp8_Br_cAMPS_pAB) :  + xi_i_Rp8_Br_cAMPS_pAB

     X₃   (exact)
          ξ(xi_KD_Rp8_pCPT_cAMPS)    :  + xi_KD_Rp8_pCPT_cAMPS
          ξ(xi_b_Rp8_pCPT_cAMPS)     :  - xi_b_Rp8_pCPT_cAMPS
          ξ(xi_i_Rp8_pCPT_cAMPS_pAB) :  + xi_i_Rp8_pCPT_cAMPS_pAB

     X₄   (exact)
          ξ(xi_KD_Rp_cAMPS)    :  + xi_KD_Rp_cAMPS
          ξ(xi_b_Rp_cAMPS)     :  - xi_b_Rp_cAMPS
          ξ(xi_i_Rp_cAMPS_pAB) :  + xi_i_Rp_cAMPS_pAB

     X₅   (exact)
          ξ(init_AC)    :  + init_AC
          ξ(ks_AC_cAMP) :  - ks_AC_cAMP

     X₆   (exact)
          ξ(KD_cAMP)              :  + KD_cAMP
          ξ(kf_cAMP)              :  - kf_cAMP
          ξ(ks_AC_cAMP)           :  + ks_AC_cAMP
          ξ(xi_KD_Rp8_Br_cAMPS)   :  - xi_KD_Rp8_Br_cAMPS
          ξ(xi_KD_Rp8_pCPT_cAMPS) :  - xi_KD_Rp8_pCPT_cAMPS
          ξ(xi_KD_Rp_cAMPS)       :  - xi_KD_Rp_cAMPS
          ξ(xi_KD_Sp8_Br_cAMPS)   :  - xi_KD_Sp8_Br_cAMPS
          ξ(xi_b_Rp8_Br_cAMPS)    :  + xi_b_Rp8_Br_cAMPS
          ξ(xi_b_Rp8_pCPT_cAMPS)  :  + xi_b_Rp8_pCPT_cAMPS
          ξ(xi_b_Rp_cAMPS)        :  + xi_b_Rp_cAMPS
          ξ(xi_b_Sp8_Br_cAMPS)    :  + xi_b_Sp8_Br_cAMPS

     X₇   (exact)
          ξ(KD_PDE_Csub)       :  + KD_PDE_Csub
          ξ(init_RIIp_C_2)     :  + init_RIIp_C_2
          ξ(kf_PDE_Csub)       :  - kf_PDE_Csub
          ξ(kf_RII_2__RII_C_2) :  - kf_RII_2__RII_C_2
          ξ(kp_AC)             :  - kp_AC
          ξ(s_Calpha_global)   :  - s_Calpha_global
          ξ(s_pRII_Western)    :  - s_pRII_Western
          ξ(s_pRII_global)     :  - s_pRII_global

     X₈   (exact)
          ξ(init_PDE)       :  + init_PDE
          ξ(kdeg_cAMP)      :  - kdeg_cAMP
          ξ(kdeg_cAMP_free) :  - kdeg_cAMP_free

     X₉   (exact)
          ξ(s_Calpha_JI09_160201_Drg453_452_CycNuc) :  + s_Calpha_JI09_160201_Drg453_452_CycNuc
          ξ(s_Calpha_global)                        :  - s_Calpha_global

     X₁₀  (exact)
          ξ(s_pRII_JI09_150302_Drg345_343_CycNuc) :  + s_pRII_JI09_150302_Drg345_343_CycNuc
          ξ(s_pRII_JI09_150330_Drg350_348_CycNuc) :  + s_pRII_JI09_150330_Drg350_348_CycNuc
          ξ(s_pRII_JI09_150330_Drg353_351_CycNuc) :  + s_pRII_JI09_150330_Drg353_351_CycNuc
          ξ(s_pRII_JI09_151102_Drg421_418_Age)    :  + s_pRII_JI09_151102_Drg421_418_Age
          ξ(s_pRII_global)                        :  - s_pRII_global

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 10 of 10 directions.

   Trafo (non-identity entries)
     KD_cAMP                                = 1
     init_AC                                = 1
     init_PDE                               = 1
     init_RIIp_C_2                          = 1
     s_Calpha_JI09_160201_Drg453_452_CycNuc = 1
     s_pRII_JI09_150302_Drg345_343_CycNuc   = 1
     xi_i_Rp8_Br_cAMPS_pAB                  = 1
     xi_i_Rp8_pCPT_cAMPS_pAB                = 1
     xi_i_Rp_cAMPS_pAB                      = 1
     xi_i_Sp8_Br_cAMPS_AM                   = 1

   Sections:
     {X₁, X₂, X₃, X₄, X₅, X₆}  xi_i_Sp8_Br_cAMPS_AM = 1, xi_i_Rp8_Br_cAMPS_pAB = 1, xi_i_Rp8_pCPT_cAMPS_pAB = 1, xi_i_Rp_cAMPS_pAB = 1, init_AC = 1, KD_cAMP = 1
     {X₇, X₉, X₁₀}             init_RIIp_C_2 = 1, s_Calpha_JI09_160201_Drg453_452_CycNuc = 1, s_pRII_JI09_150302_Drg345_343_CycNuc = 1
     {X₈}                      init_PDE = 1
     summary(detailed=True) explains each section.

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt Sp8_Br_cAMPS = -Sp8_Br_cAMPS*ki_Sp8_Br_cAMPS_AM + Sp8_Br_cAMPS_AM_level_si_input*ki_Sp8_Br_cAMPS_AM*si_step1*xi_i_Sp8_Br_cAMPS_AM
   d/dt Rp8_Br_cAMPS = -Rp8_Br_cAMPS*ki_Rp8_Br_cAMPS_pAB + Rp8_Br_cAMPS_pAB_level_si_input*ki_Rp8_Br_cAMPS_pAB*si_step2*xi_i_Rp8_Br_cAMPS_pAB
   d/dt Rp8_pCPT_cAMPS = -Rp8_pCPT_cAMPS*ki_Rp8_pCPT_cAMPS_pAB + Rp8_pCPT_cAMPS_pAB_level_si_input*ki_Rp8_pCPT_cAMPS_pAB*si_step3*xi_i_Rp8_pCPT_cAMPS_pAB
   d/dt Rp_cAMPS = -Rp_cAMPS*ki_Rp_cAMPS_pAB + Rp_cAMPS_pAB_level_si_input*ki_Rp_cAMPS_pAB*si_step4*xi_i_Rp_cAMPS_pAB
   d/dt IBMX = -IBMX*ki_IBMX + IBMX_level_si_input*ki_IBMX*si_step5
   d/dt AC = -AC*Csub*kp_AC - AC*Fsk_level_si_input*kf_Fsk*si_step6 + AC_Fsk*KD_Fsk*kf_Fsk + kdp_AC*pAC
   d/dt AC_Fsk = AC*Fsk_level_si_input*kf_Fsk*si_step6 - AC_Fsk*Csub*kp_AC - AC_Fsk*KD_Fsk*kf_Fsk + kdp_AC*pAC_Fsk
   d/dt pAC = AC*Csub*kp_AC - Fsk_level_si_input*kf_Fsk*pAC*si_step6 + KD_Fsk*kf_Fsk*pAC_Fsk - kdp_AC*pAC
   d/dt pAC_Fsk = AC_Fsk*Csub*kp_AC + Fsk_level_si_input*kf_Fsk*pAC*si_step6 - KD_Fsk*kf_Fsk*pAC_Fsk - kdp_AC*pAC_Fsk
   d/dt cAMP = -KD_IBMX*cAMP*kdeg_cAMP_free*(PDE + pPDE*xi_pPDE)/(IBMX + KD_IBMX) + ks_AC_cAMP*xi_AC_cAMP_Fsk*(AC_Fsk + pAC_Fsk*xi_pAC) + ks_AC_cAMP*(AC + pAC*xi_pAC)
   d/dt RII_C_2 = Csub*RII_2*kf_RII_2__RII_C_2 - RII_C_2*kf_RII_C_2__RII_2 - RII_C_2*kf_RII_C_2__RIIp_C_2 + RIIp_C_2*kf_RIIp_C_2__RII_C_2
   d/dt RII_2 = -Csub*RII_2*kf_RII_2__RII_C_2 + RII_C_2*kf_RII_C_2__RII_2 + RIIp_2*kf_RIIp_2__RII_2
   d/dt Csub = -Csub*H89_level_si_input*kf_H89*si_step7 - Csub*RII_2*kf_RII_2__RII_C_2 - Csub*RIIp_2*kf_RII_2__RII_C_2*xi_kf_RII_2__RII_C_2 + Csub_H89*KD_H89*kf_H89 + RII_C_2*kf_RII_C_2__RII_2 + RIIp_C_2*kf_RII_C_2__RII_2*xi_kf_RII_C_2__RII_2 + RIIp_Sp8_Br_cAMPS_C_2*kf_RIIp_cAMP_C_2__RIIp_2 + RIIp_cAMP_C_2*kf_RIIp_cAMP_C_2__RIIp_2
   d/dt RIIp_C_2 = Csub*RIIp_2*kf_RII_2__RII_C_2*xi_kf_RII_2__RII_C_2 + KD_IBMX*RIIp_cAMP_C_2*kdeg_cAMP*(PDE + pPDE*xi_pPDE)/(IBMX + KD_IBMX) + KD_cAMP*RIIp_Rp8_Br_cAMPS_C_2*kf_cAMP*xi_KD_Rp8_Br_cAMPS*xi_b_Rp8_Br_cAMPS + KD_cAMP*RIIp_Rp8_pCPT_cAMPS_C_2*kf_cAMP*xi_KD_Rp8_pCPT_cAMPS*xi_b_Rp8_pCPT_cAMPS + KD_cAMP*RIIp_Rp_cAMPS_C_2*kf_cAMP*xi_KD_Rp_cAMPS*xi_b_Rp_cAMPS + KD_cAMP*RIIp_Sp8_Br_cAMPS_C_2*kf_cAMP*xi_KD_Sp8_Br_cAMPS*xi_b_Sp8_Br_cAMPS + KD_cAMP*RIIp_cAMP_C_2*kf_cAMP + RII_C_2*kf_RII_C_2__RIIp_C_2 - RIIp_C_2*Rp8_Br_cAMPS*kf_cAMP*xi_b_Rp8_Br_cAMPS - RIIp_C_2*Rp8_pCPT_cAMPS*kf_cAMP*xi_b_Rp8_pCPT_cAMPS - RIIp_C_2*Rp_cAMPS*kf_cAMP*xi_b_Rp_cAMPS - RIIp_C_2*Sp8_Br_cAMPS*kf_cAMP*xi_b_Sp8_Br_cAMPS - RIIp_C_2*cAMP*kf_cAMP - RIIp_C_2*kf_RII_C_2__RII_2*xi_kf_RII_C_2__RII_2 - RIIp_C_2*kf_RIIp_C_2__RII_C_2
   d/dt RIIp_2 = -Csub*RIIp_2*kf_RII_2__RII_C_2*xi_kf_RII_2__RII_C_2 + KD_IBMX*RIIp_cAMP_2*kdeg_cAMP*(PDE + pPDE*xi_pPDE)/(IBMX + KD_IBMX) + KD_cAMP*RIIp_Sp8_Br_cAMPS_2*kf_cAMP*xi_KD_Sp8_Br_cAMPS*xi_b_Sp8_Br_cAMPS + KD_cAMP*RIIp_cAMP_2*kf_cAMP - RIIp_2*kf_RIIp_2__RII_2 + RIIp_C_2*kf_RII_C_2__RII_2*xi_kf_RII_C_2__RII_2
   d/dt RIIp_cAMP_C_2 = -KD_IBMX*RIIp_cAMP_C_2*kdeg_cAMP*(PDE + pPDE*xi_pPDE)/(IBMX + KD_IBMX) - KD_cAMP*RIIp_cAMP_C_2*kf_cAMP + RIIp_C_2*cAMP*kf_cAMP - RIIp_cAMP_C_2*kf_RIIp_cAMP_C_2__RIIp_2
   d/dt RIIp_cAMP_2 = -KD_IBMX*RIIp_cAMP_2*kdeg_cAMP*(PDE + pPDE*xi_pPDE)/(IBMX + KD_IBMX) - KD_cAMP*RIIp_cAMP_2*kf_cAMP + RIIp_cAMP_C_2*kf_RIIp_cAMP_C_2__RIIp_2
   d/dt RIIp_Rp8_Br_cAMPS_C_2 = -KD_cAMP*RIIp_Rp8_Br_cAMPS_C_2*kf_cAMP*xi_KD_Rp8_Br_cAMPS*xi_b_Rp8_Br_cAMPS + RIIp_C_2*Rp8_Br_cAMPS*kf_cAMP*xi_b_Rp8_Br_cAMPS
   d/dt RIIp_Rp8_pCPT_cAMPS_C_2 = -KD_cAMP*RIIp_Rp8_pCPT_cAMPS_C_2*kf_cAMP*xi_KD_Rp8_pCPT_cAMPS*xi_b_Rp8_pCPT_cAMPS + RIIp_C_2*Rp8_pCPT_cAMPS*kf_cAMP*xi_b_Rp8_pCPT_cAMPS
   d/dt RIIp_Rp_cAMPS_C_2 = -KD_cAMP*RIIp_Rp_cAMPS_C_2*kf_cAMP*xi_KD_Rp_cAMPS*xi_b_Rp_cAMPS + RIIp_C_2*Rp_cAMPS*kf_cAMP*xi_b_Rp_cAMPS
   d/dt RIIp_Sp8_Br_cAMPS_C_2 = -KD_cAMP*RIIp_Sp8_Br_cAMPS_C_2*kf_cAMP*xi_KD_Sp8_Br_cAMPS*xi_b_Sp8_Br_cAMPS + RIIp_C_2*Sp8_Br_cAMPS*kf_cAMP*xi_b_Sp8_Br_cAMPS - RIIp_Sp8_Br_cAMPS_C_2*kf_RIIp_cAMP_C_2__RIIp_2
   d/dt RIIp_Sp8_Br_cAMPS_2 = -KD_cAMP*RIIp_Sp8_Br_cAMPS_2*kf_cAMP*xi_KD_Sp8_Br_cAMPS*xi_b_Sp8_Br_cAMPS + RIIp_Sp8_Br_cAMPS_C_2*kf_RIIp_cAMP_C_2__RIIp_2
   d/dt Csub_H89 = Csub*H89_level_si_input*kf_H89*si_step7 - Csub_H89*KD_H89*kf_H89
   d/dt PDE = -Csub*PDE*kf_PDE_Csub + KD_PDE_Csub*kf_PDE_Csub*pPDE
   d/dt pPDE = Csub*PDE*kf_PDE_Csub - KD_PDE_Csub*kf_PDE_Csub*pPDE
   d/dt si_step1 = 0
   d/dt si_step2 = 0
   d/dt si_step3 = 0
   d/dt si_step4 = 0
   d/dt si_step5 = 0
   d/dt si_step6 = 0
   d/dt si_step7 = 0
   d/dt Fsk_level_si_input = 0
   d/dt H89_level_si_input = 0
   d/dt IBMX_level_si_input = 0
   d/dt Rp8_Br_cAMPS_pAB_level_si_input = 0
   d/dt Rp8_pCPT_cAMPS_pAB_level_si_input = 0
   d/dt Rp_cAMPS_pAB_level_si_input = 0
   d/dt Sp8_Br_cAMPS_AM_level_si_input = 0

Observables
-----------

.. code-block:: text

   [preeq_ctrl__model1_data1, preeq_ctrl__model1_data2, preeq_ctrl__model1_data3, preeq_ctrl__model1_data4, preeq_ctrl__model1_data5, preeq_ctrl__model1_data6, preeq_ctrl__model1_data7, preeq_ctrl__model1_data8, preeq_ctrl__model1_data9, preeq_ctrl__model1_data10, preeq_ctrl__model1_data11, preeq_ctrl__model1_data12, preeq_ctrl__model1_data13, preeq_ctrl__model1_data14, preeq_ctrl__model1_data15, preeq_ctrl__model1_data16, preeq_ctrl__model1_data17, preeq_ctrl__model1_data18, preeq_ctrl__model1_data19, preeq_ctrl__model1_data20, preeq_ctrl__model1_data21, preeq_ctrl__model1_data22, preeq_ctrl__model1_data23, preeq_ctrl__model1_data24, preeq_ctrl__model1_data25, preeq_ctrl__model1_data26, preeq_ctrl__model1_data27, preeq_ctrl__model1_data28, preeq_ctrl__model1_data29, preeq_ctrl__model1_data30, preeq_ctrl__model1_data31, preeq_ctrl__model1_data32, preeq_ctrl__model1_data33, preeq_ctrl__model1_data34, preeq_ctrl__model1_data35, preeq_ctrl__model1_data36, preeq_ctrl__model1_data37, preeq_ctrl__model1_data38, preeq_ctrl__model1_data39, preeq_ctrl__model1_data40, preeq_ctrl__model1_data41, preeq_ctrl__model1_data42, preeq_ctrl__model1_data43, preeq_ctrl__model1_data44, preeq_ctrl__model1_data45, preeq_ctrl__model1_data46, preeq_ctrl__model1_data47, preeq_ctrl__model1_data48]
   pRII_JI09_150302_Drg345_343_CycNuc = s_pRII_JI09_150302_Drg345_343_CycNuc*s_pRII_global*(2*RIIp_2 + 2*RIIp_Sp8_Br_cAMPS_2 + 2*RIIp_cAMP_2 + 2*rel_open*(RIIp_C_2 + RIIp_Rp8_Br_cAMPS_C_2 + RIIp_Rp8_pCPT_cAMPS_C_2 + RIIp_Rp_cAMPS_C_2) + (RIIp_Sp8_Br_cAMPS_C_2 + RIIp_cAMP_C_2)*(2*rel_open + 2*xi_rel_open*(1 - rel_open)))

   [preeq_ctrl__model1_data49, preeq_ctrl__model1_data50, preeq_ctrl__model1_data51, preeq_ctrl__model1_data52, preeq_ctrl__model1_data53]
   pRII_JI09_150330_Drg350_348_CycNuc = s_pRII_JI09_150330_Drg350_348_CycNuc*s_pRII_global*(2*RIIp_2 + 2*RIIp_Sp8_Br_cAMPS_2 + 2*RIIp_cAMP_2 + 2*rel_open*(RIIp_C_2 + RIIp_Rp8_Br_cAMPS_C_2 + RIIp_Rp8_pCPT_cAMPS_C_2 + RIIp_Rp_cAMPS_C_2) + (RIIp_Sp8_Br_cAMPS_C_2 + RIIp_cAMP_C_2)*(2*rel_open + 2*xi_rel_open*(1 - rel_open)))

   [preeq_ctrl__model1_data54, preeq_ctrl__model1_data55, preeq_ctrl__model1_data56, preeq_ctrl__model1_data57, preeq_ctrl__model1_data58, preeq_ctrl__model1_data59, preeq_ctrl__model1_data60, preeq_ctrl__model1_data61, preeq_ctrl__model1_data62, preeq_ctrl__model1_data63, preeq_ctrl__model1_data64, preeq_ctrl__model1_data65, preeq_ctrl__model1_data66, preeq_ctrl__model1_data67, preeq_ctrl__model1_data68, preeq_ctrl__model1_data69, preeq_ctrl__model1_data70, preeq_ctrl__model1_data71, preeq_ctrl__model1_data72, preeq_ctrl__model1_data73, preeq_ctrl__model1_data74, preeq_ctrl__model1_data75, preeq_ctrl__model1_data76, preeq_ctrl__model1_data77, preeq_ctrl__model1_data78, preeq_ctrl__model1_data79, preeq_ctrl__model1_data80, preeq_ctrl__model1_data81, preeq_ctrl__model1_data82, preeq_ctrl__model1_data83, preeq_ctrl__model1_data84, preeq_ctrl__model1_data85, preeq_ctrl__model1_data86, preeq_ctrl__model1_data87, preeq_ctrl__model1_data88, preeq_ctrl__model1_data89, preeq_ctrl__model1_data90, preeq_ctrl__model1_data91, preeq_ctrl__model1_data92, preeq_ctrl__model1_data93, preeq_ctrl__model1_data94, preeq_ctrl__model1_data95, preeq_ctrl__model1_data96, preeq_ctrl__model1_data97, preeq_ctrl__model1_data98, preeq_ctrl__model1_data99, preeq_ctrl__model1_data100, preeq_ctrl__model1_data101, preeq_ctrl__model1_data102, preeq_ctrl__model1_data103, preeq_ctrl__model1_data104, preeq_ctrl__model1_data105, preeq_ctrl__model1_data106, preeq_ctrl__model1_data107, preeq_ctrl__model1_data108, preeq_ctrl__model1_data109]
   pRII_JI09_150330_Drg353_351_CycNuc = s_pRII_JI09_150330_Drg353_351_CycNuc*s_pRII_global*(2*RIIp_2 + 2*RIIp_Sp8_Br_cAMPS_2 + 2*RIIp_cAMP_2 + 2*rel_open*(RIIp_C_2 + RIIp_Rp8_Br_cAMPS_C_2 + RIIp_Rp8_pCPT_cAMPS_C_2 + RIIp_Rp_cAMPS_C_2) + (RIIp_Sp8_Br_cAMPS_C_2 + RIIp_cAMP_C_2)*(2*rel_open + 2*xi_rel_open*(1 - rel_open)))

   [preeq_ctrl__model1_data110, preeq_ctrl__model1_data111, preeq_ctrl__model1_data112, preeq_ctrl__model1_data113, preeq_ctrl__model1_data114, preeq_ctrl__model1_data115, preeq_ctrl__model1_data116, preeq_ctrl__model1_data117]
   pRII_JI09_151102_Drg421_418_Age = s_pRII_JI09_151102_Drg421_418_Age*s_pRII_global*(2*RIIp_2 + 2*RIIp_Sp8_Br_cAMPS_2 + 2*RIIp_cAMP_2 + 2*rel_open*(RIIp_C_2 + RIIp_Rp8_Br_cAMPS_C_2 + RIIp_Rp8_pCPT_cAMPS_C_2 + RIIp_Rp_cAMPS_C_2) + (RIIp_Sp8_Br_cAMPS_C_2 + RIIp_cAMP_C_2)*(2*rel_open + 2*xi_rel_open*(1 - rel_open)))

   [preeq_ctrl__model1_data118, preeq_ctrl__model1_data119, preeq_ctrl__model1_data120]
   Calpha_JI09_160201_Drg453_452_CycNuc = s_Calpha_JI09_160201_Drg453_452_CycNuc*s_Calpha_global*(2*Csub + 2*Csub_H89 + 2*rel_open*(RIIp_C_2 + RIIp_Rp8_Br_cAMPS_C_2 + RIIp_Rp8_pCPT_cAMPS_C_2 + RIIp_Rp_cAMPS_C_2) + (RIIp_Sp8_Br_cAMPS_C_2 + RIIp_cAMP_C_2)*(2*rel_open + 2*xi_rel_open*(1 - rel_open)))

   [preeq_ctrl__model1_data121, preeq_ctrl__model1_data122, preeq_ctrl__model1_data123]
   pRII_Western = s_pRII_Western*(2*RIIp_2 + 2*RIIp_C_2 + 2*RIIp_Rp8_Br_cAMPS_C_2 + 2*RIIp_Rp8_pCPT_cAMPS_C_2 + 2*RIIp_Rp_cAMPS_C_2 + 2*RIIp_Sp8_Br_cAMPS_2 + 2*RIIp_Sp8_Br_cAMPS_C_2 + 2*RIIp_cAMP_2 + 2*RIIp_cAMP_C_2)

Conserved totals
----------------

.. code-block:: text

   total1 = AC + AC_Fsk + pAC + pAC_Fsk
   total2 = RII_2 + RII_C_2 + RIIp_2 + RIIp_C_2 + RIIp_Rp8_Br_cAMPS_C_2 + RIIp_Rp8_pCPT_cAMPS_C_2 + RIIp_Rp_cAMPS_C_2 + RIIp_Sp8_Br_cAMPS_2 + RIIp_Sp8_Br_cAMPS_C_2 + RIIp_cAMP_2 + RIIp_cAMP_C_2
   total3 = Csub + Csub_H89 + RII_C_2 + RIIp_C_2 + RIIp_Rp8_Br_cAMPS_C_2 + RIIp_Rp8_pCPT_cAMPS_C_2 + RIIp_Rp_cAMPS_C_2 + RIIp_Sp8_Br_cAMPS_C_2 + RIIp_cAMP_C_2
   total4 = PDE + pPDE

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state, one named like a conserved total
the value of the total; any other entry replaces a symbol of the equations.

.. code-block:: text

   total1 = init_AC
   total2 = init_RIIp_C_2
   total3 = init_RIIp_C_2
   total4 = init_PDE
   Fsk_level_si_input = 0
   H89_level_si_input = 0
   IBMX_level_si_input = 0
   Rp8_Br_cAMPS_pAB_level_si_input = 0
   Rp8_pCPT_cAMPS_pAB_level_si_input = 0
   Rp_cAMPS_pAB_level_si_input = 0
   Sp8_Br_cAMPS_AM_level_si_input = 0
   si_step1 = 0
   si_step2 = 0
   si_step3 = 0
   si_step4 = 0
   si_step5 = 0
   si_step6 = 0
   si_step7 = 0

Conditions
----------

.. code-block:: text

   preeq_ctrl__model1_data1
   preeq_ctrl__model1_data2
   preeq_ctrl__model1_data3
   preeq_ctrl__model1_data4
   preeq_ctrl__model1_data5
   preeq_ctrl__model1_data6
   preeq_ctrl__model1_data7
   preeq_ctrl__model1_data8
   preeq_ctrl__model1_data9
   preeq_ctrl__model1_data10
   preeq_ctrl__model1_data11
   preeq_ctrl__model1_data12
   preeq_ctrl__model1_data13
   preeq_ctrl__model1_data14
   preeq_ctrl__model1_data15
   preeq_ctrl__model1_data16
   preeq_ctrl__model1_data17
   preeq_ctrl__model1_data18
   preeq_ctrl__model1_data19
   preeq_ctrl__model1_data20
   preeq_ctrl__model1_data21
   preeq_ctrl__model1_data22
   preeq_ctrl__model1_data23
   preeq_ctrl__model1_data24
   preeq_ctrl__model1_data25
   preeq_ctrl__model1_data26
   preeq_ctrl__model1_data27
   preeq_ctrl__model1_data28
   preeq_ctrl__model1_data29
   preeq_ctrl__model1_data30
   preeq_ctrl__model1_data31
   preeq_ctrl__model1_data32
   preeq_ctrl__model1_data33
   preeq_ctrl__model1_data34
   preeq_ctrl__model1_data35
   preeq_ctrl__model1_data36
   preeq_ctrl__model1_data37
   preeq_ctrl__model1_data38
   preeq_ctrl__model1_data39
   preeq_ctrl__model1_data40
   preeq_ctrl__model1_data41
   preeq_ctrl__model1_data42
   preeq_ctrl__model1_data43
   preeq_ctrl__model1_data44
   preeq_ctrl__model1_data45
   preeq_ctrl__model1_data46
   preeq_ctrl__model1_data47
   preeq_ctrl__model1_data48
   preeq_ctrl__model1_data49
   preeq_ctrl__model1_data50
   preeq_ctrl__model1_data51
   preeq_ctrl__model1_data52
   preeq_ctrl__model1_data53
   preeq_ctrl__model1_data54
   preeq_ctrl__model1_data55
   preeq_ctrl__model1_data56
   preeq_ctrl__model1_data57
   preeq_ctrl__model1_data58
   preeq_ctrl__model1_data59
   preeq_ctrl__model1_data60
   preeq_ctrl__model1_data61
   preeq_ctrl__model1_data62
   preeq_ctrl__model1_data63
   preeq_ctrl__model1_data64
   preeq_ctrl__model1_data65
   preeq_ctrl__model1_data66
   preeq_ctrl__model1_data67
   preeq_ctrl__model1_data68
   preeq_ctrl__model1_data69
   preeq_ctrl__model1_data70
   preeq_ctrl__model1_data71
   preeq_ctrl__model1_data72
   preeq_ctrl__model1_data73
   preeq_ctrl__model1_data74
   preeq_ctrl__model1_data75
   preeq_ctrl__model1_data76
   preeq_ctrl__model1_data77
   preeq_ctrl__model1_data78
   preeq_ctrl__model1_data79
   preeq_ctrl__model1_data80
   preeq_ctrl__model1_data81
   preeq_ctrl__model1_data82
   preeq_ctrl__model1_data83
   preeq_ctrl__model1_data84
   preeq_ctrl__model1_data85
   preeq_ctrl__model1_data86
   preeq_ctrl__model1_data87
   preeq_ctrl__model1_data88
   preeq_ctrl__model1_data89
   preeq_ctrl__model1_data90
   preeq_ctrl__model1_data91
   preeq_ctrl__model1_data92
   preeq_ctrl__model1_data93
   preeq_ctrl__model1_data94
   preeq_ctrl__model1_data95
   preeq_ctrl__model1_data96
   preeq_ctrl__model1_data97
   preeq_ctrl__model1_data98
   preeq_ctrl__model1_data99
   preeq_ctrl__model1_data100
   preeq_ctrl__model1_data101
   preeq_ctrl__model1_data102
   preeq_ctrl__model1_data103
   preeq_ctrl__model1_data104
   preeq_ctrl__model1_data105
   preeq_ctrl__model1_data106
   preeq_ctrl__model1_data107
   preeq_ctrl__model1_data108
   preeq_ctrl__model1_data109
   preeq_ctrl__model1_data110
   preeq_ctrl__model1_data111
   preeq_ctrl__model1_data112
   preeq_ctrl__model1_data113
   preeq_ctrl__model1_data114
   preeq_ctrl__model1_data115
   preeq_ctrl__model1_data116
   preeq_ctrl__model1_data117
   preeq_ctrl__model1_data118
   preeq_ctrl__model1_data119
   preeq_ctrl__model1_data120
   preeq_ctrl__model1_data121
   preeq_ctrl__model1_data122
   preeq_ctrl__model1_data123

Events
------

.. code-block:: text

   t = 0: si_step1 = 1   [preeq_ctrl__model1_data1]
   t = 0: si_step2 = 1   [preeq_ctrl__model1_data1]
   t = 0: si_step3 = 1   [preeq_ctrl__model1_data1]
   t = 0: si_step4 = 1   [preeq_ctrl__model1_data1]
   t = 0: si_step5 = 1   [preeq_ctrl__model1_data1]
   t = 0: si_step6 = 1   [preeq_ctrl__model1_data1]
   t = 0: si_step7 = 1   [preeq_ctrl__model1_data1]
   t = 0: Sp8_Br_cAMPS_AM_level_si_input = 0   [preeq_ctrl__model1_data1]
   t = 0: Rp8_Br_cAMPS_pAB_level_si_input = 0   [preeq_ctrl__model1_data1]
   t = 0: Rp8_pCPT_cAMPS_pAB_level_si_input = 0   [preeq_ctrl__model1_data1]
   t = 0: Rp_cAMPS_pAB_level_si_input = 0   [preeq_ctrl__model1_data1]
   t = 0: IBMX_level_si_input = 0   [preeq_ctrl__model1_data1]
   t = 0: Fsk_level_si_input = 0   [preeq_ctrl__model1_data1]
   t = 0: H89_level_si_input = 0   [preeq_ctrl__model1_data1]
   t = 0: si_step1 = 1   [preeq_ctrl__model1_data2]
   t = 0: si_step2 = 1   [preeq_ctrl__model1_data2]
   t = 0: si_step3 = 1   [preeq_ctrl__model1_data2]
   t = 0: si_step4 = 1   [preeq_ctrl__model1_data2]
   t = 0: si_step5 = 1   [preeq_ctrl__model1_data2]
   t = 0: si_step6 = 1   [preeq_ctrl__model1_data2]
   t = 0: si_step7 = 1   [preeq_ctrl__model1_data2]
   t = 0: Sp8_Br_cAMPS_AM_level_si_input = 0   [preeq_ctrl__model1_data2]
   t = 0: Rp8_Br_cAMPS_pAB_level_si_input = 0   [preeq_ctrl__model1_data2]
   t = 0: Rp8_pCPT_cAMPS_pAB_level_si_input = 0   [preeq_ctrl__model1_data2]
   t = 0: Rp_cAMPS_pAB_level_si_input = 0   [preeq_ctrl__model1_data2]
   t = 0: IBMX_level_si_input = 0   [preeq_ctrl__model1_data2]
   t = 0: Fsk_level_si_input = 0   [preeq_ctrl__model1_data2]
   t = 0: H89_level_si_input = 0   [preeq_ctrl__model1_data2]
   t = 0: si_step1 = 1   [preeq_ctrl__model1_data3]
   t = 0: si_step2 = 1   [preeq_ctrl__model1_data3]
   t = 0: si_step3 = 1   [preeq_ctrl__model1_data3]
   t = 0: si_step4 = 1   [preeq_ctrl__model1_data3]
   t = 0: si_step5 = 1   [preeq_ctrl__model1_data3]
   t = 0: si_step6 = 1   [preeq_ctrl__model1_data3]
   t = 0: si_step7 = 1   [preeq_ctrl__model1_data3]
   t = 0: Sp8_Br_cAMPS_AM_level_si_input = 0   [preeq_ctrl__model1_data3]
   t = 0: Rp8_Br_cAMPS_pAB_level_si_input = 0   [preeq_ctrl__model1_data3]
   t = 0: Rp8_pCPT_cAMPS_pAB_level_si_input = 0   [preeq_ctrl__model1_data3]
   t = 0: Rp_cAMPS_pAB_level_si_input = 0   [preeq_ctrl__model1_data3]
   t = 0: IBMX_level_si_input = 0   [preeq_ctrl__model1_data3]
   t = 0: Fsk_level_si_input = 0   [preeq_ctrl__model1_data3]
   t = 0: H89_level_si_input = 0   [preeq_ctrl__model1_data3]
   t = 0: si_step1 = 1   [preeq_ctrl__model1_data4]
   t = 0: si_step2 = 1   [preeq_ctrl__model1_data4]
   t = 0: si_step3 = 1   [preeq_ctrl__model1_data4]
   t = 0: si_step4 = 1   [preeq_ctrl__model1_data4]
   t = 0: si_step5 = 1   [preeq_ctrl__model1_data4]
   t = 0: si_step6 = 1   [preeq_ctrl__model1_data4]
   t = 0: si_step7 = 1   [preeq_ctrl__model1_data4]
   t = 0: Sp8_Br_cAMPS_AM_level_si_input = 0   [preeq_ctrl__model1_data4]
   t = 0: Rp8_Br_cAMPS_pAB_level_si_input = 0   [preeq_ctrl__model1_data4]
   t = 0: Rp8_pCPT_cAMPS_pAB_level_si_input = 0   [preeq_ctrl__model1_data4]
   t = 0: Rp_cAMPS_pAB_level_si_input = 0   [preeq_ctrl__model1_data4]
   t = 0: IBMX_level_si_input = 0   [preeq_ctrl__model1_data4]
   t = 0: Fsk_level_si_input = 0   [preeq_ctrl__model1_data4]
   t = 0: H89_level_si_input = 0   [preeq_ctrl__model1_data4]
   t = 0: si_step1 = 1   [preeq_ctrl__model1_data5]
   t = 0: si_step2 = 1   [preeq_ctrl__model1_data5]
   t = 0: si_step3 = 1   [preeq_ctrl__model1_data5]
   t = 0: si_step4 = 1   [preeq_ctrl__model1_data5]
   t = 0: si_step5 = 1   [preeq_ctrl__model1_data5]
   t = 0: si_step6 = 1   [preeq_ctrl__model1_data5]
   t = 0: si_step7 = 1   [preeq_ctrl__model1_data5]
   t = 0: Sp8_Br_cAMPS_AM_level_si_input = 0   [preeq_ctrl__model1_data5]
   t = 0: Rp8_Br_cAMPS_pAB_level_si_input = 0   [preeq_ctrl__model1_data5]
   t = 0: Rp8_pCPT_cAMPS_pAB_level_si_input = 0   [preeq_ctrl__model1_data5]
   t = 0: Rp_cAMPS_pAB_level_si_input = 0   [preeq_ctrl__model1_data5]
   t = 0: IBMX_level_si_input = 0   [preeq_ctrl__model1_data5]
   t = 0: Fsk_level_si_input = 0   [preeq_ctrl__model1_data5]
   t = 0: H89_level_si_input = 0   [preeq_ctrl__model1_data5]
   t = 0: si_step1 = 1   [preeq_ctrl__model1_data6]
   t = 0: si_step2 = 1   [preeq_ctrl__model1_data6]
   t = 0: si_step3 = 1   [preeq_ctrl__model1_data6]
   t = 0: si_step4 = 1   [preeq_ctrl__model1_data6]
   t = 0: si_step5 = 1   [preeq_ctrl__model1_data6]
   t = 0: si_step6 = 1   [preeq_ctrl__model1_data6]
   t = 0: si_step7 = 1   [preeq_ctrl__model1_data6]
   t = 0: Sp8_Br_cAMPS_AM_level_si_input = 0   [preeq_ctrl__model1_data6]
   t = 0: Rp8_Br_cAMPS_pAB_level_si_input = 0   [preeq_ctrl__model1_data6]
   t = 0: Rp8_pCPT_cAMPS_pAB_level_si_input = 0   [preeq_ctrl__model1_data6]
   t = 0: Rp_cAMPS_pAB_level_si_input = 0   [preeq_ctrl__model1_data6]
   t = 0: IBMX_level_si_input = 0   [preeq_ctrl__model1_data6]
   t = 0: Fsk_level_si_input = 0   [preeq_ctrl__model1_data6]
   t = 0: H89_level_si_input = 0   [preeq_ctrl__model1_data6]
   t = 0: si_step1 = 1   [preeq_ctrl__model1_data7]
   t = 0: si_step2 = 1   [preeq_ctrl__model1_data7]
   t = 0: si_step3 = 1   [preeq_ctrl__model1_data7]
   t = 0: si_step4 = 1   [preeq_ctrl__model1_data7]
   t = 0: si_step5 = 1   [preeq_ctrl__model1_data7]
   t = 0: si_step6 = 1   [preeq_ctrl__model1_data7]
   t = 0: si_step7 = 1   [preeq_ctrl__model1_data7]
   t = 0: Sp8_Br_cAMPS_AM_level_si_input = 0   [preeq_ctrl__model1_data7]
   t = 0: Rp8_Br_cAMPS_pAB_level_si_input = 10   [preeq_ctrl__model1_data7]
   t = 0: Rp8_pCPT_cAMPS_pAB_level_si_input = 0   [preeq_ctrl__model1_data7]
   t = 0: Rp_cAMPS_pAB_level_si_input = 0   [preeq_ctrl__model1_data7]
   t = 0: IBMX_level_si_input = 0   [preeq_ctrl__model1_data7]
   t = 0: Fsk_level_si_input = 0   [preeq_ctrl__model1_data7]
   t = 0: H89_level_si_input = 0   [preeq_ctrl__model1_data7]
   t = 0: si_step1 = 1   [preeq_ctrl__model1_data8]
   t = 30: si_step2 = 1   [preeq_ctrl__model1_data8]
   t = 0: si_step3 = 1   [preeq_ctrl__model1_data8]
   t = 0: si_step4 = 1   [preeq_ctrl__model1_data8]
   t = 0: si_step5 = 1   [preeq_ctrl__model1_data8]
   t = 0: si_step6 = 1   [preeq_ctrl__model1_data8]
   t = 0: si_step7 = 1   [preeq_ctrl__model1_data8]
   t = 0: Sp8_Br_cAMPS_AM_level_si_input = 0   [preeq_ctrl__model1_data8]
   t = 0: Rp8_Br_cAMPS_pAB_level_si_input = 10   [preeq_ctrl__model1_data8]
   t = 0: Rp8_pCPT_cAMPS_pAB_level_si_input = 0   [preeq_ctrl__model1_data8]
   t = 0: Rp_cAMPS_pAB_level_si_input = 0   [preeq_ctrl__model1_data8]
   t = 0: IBMX_level_si_input = 0   [preeq_ctrl__model1_data8]
   t = 0: Fsk_level_si_input = 0   [preeq_ctrl__model1_data8]
   t = 0: H89_level_si_input = 0   [preeq_ctrl__model1_data8]
   t = 0: si_step1 = 1   [preeq_ctrl__model1_data9]
   t = 45: si_step2 = 1   [preeq_ctrl__model1_data9]
   t = 0: si_step3 = 1   [preeq_ctrl__model1_data9]
   t = 0: si_step4 = 1   [preeq_ctrl__model1_data9]
   t = 0: si_step5 = 1   [preeq_ctrl__model1_data9]
   t = 0: si_step6 = 1   [preeq_ctrl__model1_data9]
   t = 0: si_step7 = 1   [preeq_ctrl__model1_data9]
   t = 0: Sp8_Br_cAMPS_AM_level_si_input = 0   [preeq_ctrl__model1_data9]
   t = 0: Rp8_Br_cAMPS_pAB_level_si_input = 10   [preeq_ctrl__model1_data9]
   t = 0: Rp8_pCPT_cAMPS_pAB_level_si_input = 0   [preeq_ctrl__model1_data9]
   t = 0: Rp_cAMPS_pAB_level_si_input = 0   [preeq_ctrl__model1_data9]
   t = 0: IBMX_level_si_input = 0   [preeq_ctrl__model1_data9]
   t = 0: Fsk_level_si_input = 0   [preeq_ctrl__model1_data9]
   t = 0: H89_level_si_input = 0   [preeq_ctrl__model1_data9]
   t = 0: si_step1 = 1   [preeq_ctrl__model1_data10]
   t = 55: si_step2 = 1   [preeq_ctrl__model1_data10]
   t = 0: si_step3 = 1   [preeq_ctrl__model1_data10]
   t = 0: si_step4 = 1   [preeq_ctrl__model1_data10]
   t = 0: si_step5 = 1   [preeq_ctrl__model1_data10]
   t = 0: si_step6 = 1   [preeq_ctrl__model1_data10]
   t = 0: si_step7 = 1   [preeq_ctrl__model1_data10]
   t = 0: Sp8_Br_cAMPS_AM_level_si_input = 0   [preeq_ctrl__model1_data10]
   t = 0: Rp8_Br_cAMPS_pAB_level_si_input = 10   [preeq_ctrl__model1_data10]
   t = 0: Rp8_pCPT_cAMPS_pAB_level_si_input = 0   [preeq_ctrl__model1_data10]
   t = 0: Rp_cAMPS_pAB_level_si_input = 0   [preeq_ctrl__model1_data10]
   t = 0: IBMX_level_si_input = 0   [preeq_ctrl__model1_data10]
   t = 0: Fsk_level_si_input = 0   [preeq_ctrl__model1_data10]
   t = 0: H89_level_si_input = 0   [preeq_ctrl__model1_data10]
   t = 0: si_step1 = 1   [preeq_ctrl__model1_data11]
   t = 59: si_step2 = 1   [preeq_ctrl__model1_data11]
   t = 0: si_step3 = 1   [preeq_ctrl__model1_data11]
   t = 0: si_step4 = 1   [preeq_ctrl__model1_data11]
   t = 0: si_step5 = 1   [preeq_ctrl__model1_data11]
   t = 0: si_step6 = 1   [preeq_ctrl__model1_data11]
   t = 0: si_step7 = 1   [preeq_ctrl__model1_data11]
   t = 0: Sp8_Br_cAMPS_AM_level_si_input = 0   [preeq_ctrl__model1_data11]
   t = 0: Rp8_Br_cAMPS_pAB_level_si_input = 10   [preeq_ctrl__model1_data11]
   t = 0: Rp8_pCPT_cAMPS_pAB_level_si_input = 0   [preeq_ctrl__model1_data11]
   t = 0: Rp_cAMPS_pAB_level_si_input = 0   [preeq_ctrl__model1_data11]
   t = 0: IBMX_level_si_input = 0   [preeq_ctrl__model1_data11]
   t = 0: Fsk_level_si_input = 0   [preeq_ctrl__model1_data11]
   t = 0: H89_level_si_input = 0   [preeq_ctrl__model1_data11]
   t = 0: si_step1 = 1   [preeq_ctrl__model1_data12]
   t = 60: si_step2 = 1   [preeq_ctrl__model1_data12]
   t = 0: si_step3 = 1   [preeq_ctrl__model1_data12]
   t = 0: si_step4 = 1   [preeq_ctrl__model1_data12]
   t = 0: si_step5 = 1   [preeq_ctrl__model1_data12]
   t = 0: si_step6 = 1   [preeq_ctrl__model1_data12]
   t = 0: si_step7 = 1   [preeq_ctrl__model1_data12]
   t = 0: Sp8_Br_cAMPS_AM_level_si_input = 0   [preeq_ctrl__model1_data12]
   t = 0: Rp8_Br_cAMPS_pAB_level_si_input = 10   [preeq_ctrl__model1_data12]
   t = 0: Rp8_pCPT_cAMPS_pAB_level_si_input = 0   [preeq_ctrl__model1_data12]
   t = 0: Rp_cAMPS_pAB_level_si_input = 0   [preeq_ctrl__model1_data12]
   t = 0: IBMX_level_si_input = 0   [preeq_ctrl__model1_data12]
   t = 0: Fsk_level_si_input = 0   [preeq_ctrl__model1_data12]
   t = 0: H89_level_si_input = 0   [preeq_ctrl__model1_data12]
   t = 0: si_step1 = 1   [preeq_ctrl__model1_data13]
   t = 0: si_step2 = 1   [preeq_ctrl__model1_data13]
   t = 0: si_step3 = 1   [preeq_ctrl__model1_data13]
   t = 0: si_step4 = 1   [preeq_ctrl__model1_data13]
   t = 0: si_step5 = 1   [preeq_ctrl__model1_data13]
   t = 0: si_step6 = 1   [preeq_ctrl__model1_data13]
   t = 0: si_step7 = 1   [preeq_ctrl__model1_data13]
   t = 0: Sp8_Br_cAMPS_AM_level_si_input = 0   [preeq_ctrl__model1_data13]
   t = 0: Rp8_Br_cAMPS_pAB_level_si_input = 0   [preeq_ctrl__model1_data13]
   t = 0: Rp8_pCPT_cAMPS_pAB_level_si_input = 10   [preeq_ctrl__model1_data13]
   t = 0: Rp_cAMPS_pAB_level_si_input = 0   [preeq_ctrl__model1_data13]
   t = 0: IBMX_level_si_input = 0   [preeq_ctrl__model1_data13]
   t = 0: Fsk_level_si_input = 0   [preeq_ctrl__model1_data13]
   t = 0: H89_level_si_input = 0   [preeq_ctrl__model1_data13]
   t = 0: si_step1 = 1   [preeq_ctrl__model1_data14]
   t = 0: si_step2 = 1   [preeq_ctrl__model1_data14]
   t = 30: si_step3 = 1   [preeq_ctrl__model1_data14]
   t = 0: si_step4 = 1   [preeq_ctrl__model1_data14]
   t = 0: si_step5 = 1   [preeq_ctrl__model1_data14]
   t = 0: si_step6 = 1   [preeq_ctrl__model1_data14]
   t = 0: si_step7 = 1   [preeq_ctrl__model1_data14]
   t = 0: Sp8_Br_cAMPS_AM_level_si_input = 0   [preeq_ctrl__model1_data14]
   t = 0: Rp8_Br_cAMPS_pAB_level_si_input = 0   [preeq_ctrl__model1_data14]
   t = 0: Rp8_pCPT_cAMPS_pAB_level_si_input = 10   [preeq_ctrl__model1_data14]
   t = 0: Rp_cAMPS_pAB_level_si_input = 0   [preeq_ctrl__model1_data14]
   t = 0: IBMX_level_si_input = 0   [preeq_ctrl__model1_data14]
   t = 0: Fsk_level_si_input = 0   [preeq_ctrl__model1_data14]
   t = 0: H89_level_si_input = 0   [preeq_ctrl__model1_data14]
   t = 0: si_step1 = 1   [preeq_ctrl__model1_data15]
   t = 0: si_step2 = 1   [preeq_ctrl__model1_data15]
   t = 45: si_step3 = 1   [preeq_ctrl__model1_data15]
   t = 0: si_step4 = 1   [preeq_ctrl__model1_data15]
   t = 0: si_step5 = 1   [preeq_ctrl__model1_data15]
   t = 0: si_step6 = 1   [preeq_ctrl__model1_data15]
   t = 0: si_step7 = 1   [preeq_ctrl__model1_data15]
   t = 0: Sp8_Br_cAMPS_AM_level_si_input = 0   [preeq_ctrl__model1_data15]
   t = 0: Rp8_Br_cAMPS_pAB_level_si_input = 0   [preeq_ctrl__model1_data15]
   t = 0: Rp8_pCPT_cAMPS_pAB_level_si_input = 10   [preeq_ctrl__model1_data15]
   t = 0: Rp_cAMPS_pAB_level_si_input = 0   [preeq_ctrl__model1_data15]
   t = 0: IBMX_level_si_input = 0   [preeq_ctrl__model1_data15]
   t = 0: Fsk_level_si_input = 0   [preeq_ctrl__model1_data15]
   t = 0: H89_level_si_input = 0   [preeq_ctrl__model1_data15]
   t = 0: si_step1 = 1   [preeq_ctrl__model1_data16]
   t = 0: si_step2 = 1   [preeq_ctrl__model1_data16]
   t = 55: si_step3 = 1   [preeq_ctrl__model1_data16]
   t = 0: si_step4 = 1   [preeq_ctrl__model1_data16]
   t = 0: si_step5 = 1   [preeq_ctrl__model1_data16]
   t = 0: si_step6 = 1   [preeq_ctrl__model1_data16]
   t = 0: si_step7 = 1   [preeq_ctrl__model1_data16]
   t = 0: Sp8_Br_cAMPS_AM_level_si_input = 0   [preeq_ctrl__model1_data16]
   t = 0: Rp8_Br_cAMPS_pAB_level_si_input = 0   [preeq_ctrl__model1_data16]
   t = 0: Rp8_pCPT_cAMPS_pAB_level_si_input = 10   [preeq_ctrl__model1_data16]
   t = 0: Rp_cAMPS_pAB_level_si_input = 0   [preeq_ctrl__model1_data16]
   t = 0: IBMX_level_si_input = 0   [preeq_ctrl__model1_data16]
   t = 0: Fsk_level_si_input = 0   [preeq_ctrl__model1_data16]
   t = 0: H89_level_si_input = 0   [preeq_ctrl__model1_data16]
   t = 0: si_step1 = 1   [preeq_ctrl__model1_data17]
   t = 0: si_step2 = 1   [preeq_ctrl__model1_data17]
   t = 59: si_step3 = 1   [preeq_ctrl__model1_data17]
   t = 0: si_step4 = 1   [preeq_ctrl__model1_data17]
   t = 0: si_step5 = 1   [preeq_ctrl__model1_data17]
   t = 0: si_step6 = 1   [preeq_ctrl__model1_data17]
   t = 0: si_step7 = 1   [preeq_ctrl__model1_data17]
   t = 0: Sp8_Br_cAMPS_AM_level_si_input = 0   [preeq_ctrl__model1_data17]
   t = 0: Rp8_Br_cAMPS_pAB_level_si_input = 0   [preeq_ctrl__model1_data17]
   t = 0: Rp8_pCPT_cAMPS_pAB_level_si_input = 10   [preeq_ctrl__model1_data17]
   t = 0: Rp_cAMPS_pAB_level_si_input = 0   [preeq_ctrl__model1_data17]
   t = 0: IBMX_level_si_input = 0   [preeq_ctrl__model1_data17]
   t = 0: Fsk_level_si_input = 0   [preeq_ctrl__model1_data17]
   t = 0: H89_level_si_input = 0   [preeq_ctrl__model1_data17]
   t = 0: si_step1 = 1   [preeq_ctrl__model1_data18]
   t = 0: si_step2 = 1   [preeq_ctrl__model1_data18]
   t = 60: si_step3 = 1   [preeq_ctrl__model1_data18]
   t = 0: si_step4 = 1   [preeq_ctrl__model1_data18]
   t = 0: si_step5 = 1   [preeq_ctrl__model1_data18]
   t = 0: si_step6 = 1   [preeq_ctrl__model1_data18]
   t = 0: si_step7 = 1   [preeq_ctrl__model1_data18]
   t = 0: Sp8_Br_cAMPS_AM_level_si_input = 0   [preeq_ctrl__model1_data18]
   t = 0: Rp8_Br_cAMPS_pAB_level_si_input = 0   [preeq_ctrl__model1_data18]
   t = 0: Rp8_pCPT_cAMPS_pAB_level_si_input = 10   [preeq_ctrl__model1_data18]
   t = 0: Rp_cAMPS_pAB_level_si_input = 0   [preeq_ctrl__model1_data18]
   t = 0: IBMX_level_si_input = 0   [preeq_ctrl__model1_data18]

   ... 1472 more lines, see the download

Settings
--------

Input states
   ``Fsk_level_si_input, H89_level_si_input, IBMX_level_si_input, Rp8_Br_cAMPS_pAB_level_si_input, Rp8_pCPT_cAMPS_pAB_level_si_input, Rp_cAMPS_pAB_level_si_input, Sp8_Br_cAMPS_AM_level_si_input, si_step1, si_step2, si_step3, si_step4, si_step5, si_step6, si_step7``
Start
   at rest (``equilibrate``)
Totals
   one species per conserved total eliminated (``reduce_cq``)
