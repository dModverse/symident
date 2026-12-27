:orphan:

Isensee_JCB2018_analytic
========================

:doc:`Benchmark <../../benchmark>`, PEtab, before reduction

Reaction network model of cAMP-induced PKA activation and phosphorylation of its regulatory
subunit in rat sensory neurons under pharmacological perturbations.

:download:`PEtab problem <../files/unreduced_Isensee_JCB2018_analytic.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("unreduced_Isensee_JCB2018_analytic/Isensee_JCB2018_analytic.yaml")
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
   * - AC\_total, RII2\_total, PDE\_total
     - fixed at 1
     - replaced by init\_AC, init\_Csub, init\_RIIp\_C\_2 and init\_PDE, the initial values of AC, Csub, RIIp\_C\_2 and PDE, estimated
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

   Result:  rank 46 / 56  |  10 non-identifiable directions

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
          ξ(init_Csub)         :  + init_Csub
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
     init_Csub                              = 1
     init_PDE                               = 1
     s_Calpha_JI09_160201_Drg453_452_CycNuc = 1
     s_pRII_JI09_150302_Drg345_343_CycNuc   = 1
     xi_i_Rp8_Br_cAMPS_pAB                  = 1
     xi_i_Rp8_pCPT_cAMPS_pAB                = 1
     xi_i_Rp_cAMPS_pAB                      = 1
     xi_i_Sp8_Br_cAMPS_AM                   = 1

   Sections:
     {X₁, X₂, X₃, X₄, X₅, X₆}  xi_i_Sp8_Br_cAMPS_AM = 1, xi_i_Rp8_Br_cAMPS_pAB = 1, xi_i_Rp8_pCPT_cAMPS_pAB = 1, xi_i_Rp_cAMPS_pAB = 1, init_AC = 1, KD_cAMP = 1
     {X₇, X₉, X₁₀}             init_Csub = 1, s_Calpha_JI09_160201_Drg453_452_CycNuc = 1, s_pRII_JI09_150302_Drg345_343_CycNuc = 1
     {X₈}                      init_PDE = 1
     summary(detailed=True) explains each section.

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt Sp8_Br_cAMPS = -Sp8_Br_cAMPS*ki_Sp8_Br_cAMPS_AM + Sp8_Br_cAMPS_AM_level*ki_Sp8_Br_cAMPS_AM*si_step1*xi_i_Sp8_Br_cAMPS_AM
   d/dt Rp8_Br_cAMPS = -Rp8_Br_cAMPS*ki_Rp8_Br_cAMPS_pAB + Rp8_Br_cAMPS_pAB_level*ki_Rp8_Br_cAMPS_pAB*si_step2*xi_i_Rp8_Br_cAMPS_pAB
   d/dt Rp8_pCPT_cAMPS = -Rp8_pCPT_cAMPS*ki_Rp8_pCPT_cAMPS_pAB + Rp8_pCPT_cAMPS_pAB_level*ki_Rp8_pCPT_cAMPS_pAB*si_step3*xi_i_Rp8_pCPT_cAMPS_pAB
   d/dt Rp_cAMPS = -Rp_cAMPS*ki_Rp_cAMPS_pAB + Rp_cAMPS_pAB_level*ki_Rp_cAMPS_pAB*si_step4*xi_i_Rp_cAMPS_pAB
   d/dt IBMX = -IBMX*ki_IBMX + IBMX_level*ki_IBMX*si_step5
   d/dt AC = -AC*Csub*kp_AC - AC*Fsk_level*kf_Fsk*si_step6 + AC_Fsk*KD_Fsk*kf_Fsk + kdp_AC*pAC
   d/dt AC_Fsk = AC*Fsk_level*kf_Fsk*si_step6 - AC_Fsk*Csub*kp_AC - AC_Fsk*KD_Fsk*kf_Fsk + kdp_AC*pAC_Fsk
   d/dt pAC = AC*Csub*kp_AC - Fsk_level*kf_Fsk*pAC*si_step6 + KD_Fsk*kf_Fsk*pAC_Fsk - kdp_AC*pAC
   d/dt pAC_Fsk = AC_Fsk*Csub*kp_AC + Fsk_level*kf_Fsk*pAC*si_step6 - KD_Fsk*kf_Fsk*pAC_Fsk - kdp_AC*pAC_Fsk
   d/dt cAMP = -KD_IBMX*cAMP*kdeg_cAMP_free*(PDE + pPDE*xi_pPDE)/(IBMX + KD_IBMX) + ks_AC_cAMP*xi_AC_cAMP_Fsk*(AC_Fsk + pAC_Fsk*xi_pAC) + ks_AC_cAMP*(AC + pAC*xi_pAC)
   d/dt RII_C_2 = Csub*RII_2*kf_RII_2__RII_C_2 - RII_C_2*kf_RII_C_2__RII_2 - RII_C_2*kf_RII_C_2__RIIp_C_2 + RIIp_C_2*kf_RIIp_C_2__RII_C_2
   d/dt RII_2 = -Csub*RII_2*kf_RII_2__RII_C_2 + RII_C_2*kf_RII_C_2__RII_2 + RIIp_2*kf_RIIp_2__RII_2
   d/dt Csub = -Csub*H89_level*kf_H89*si_step7 - Csub*RII_2*kf_RII_2__RII_C_2 - Csub*RIIp_2*kf_RII_2__RII_C_2*xi_kf_RII_2__RII_C_2 + Csub_H89*KD_H89*kf_H89 + RII_C_2*kf_RII_C_2__RII_2 + RIIp_C_2*kf_RII_C_2__RII_2*xi_kf_RII_C_2__RII_2 + RIIp_Sp8_Br_cAMPS_C_2*kf_RIIp_cAMP_C_2__RIIp_2 + RIIp_cAMP_C_2*kf_RIIp_cAMP_C_2__RIIp_2
   d/dt RIIp_C_2 = Csub*RIIp_2*kf_RII_2__RII_C_2*xi_kf_RII_2__RII_C_2 + KD_IBMX*RIIp_cAMP_C_2*kdeg_cAMP*(PDE + pPDE*xi_pPDE)/(IBMX + KD_IBMX) + KD_cAMP*RIIp_Rp8_Br_cAMPS_C_2*kf_cAMP*xi_KD_Rp8_Br_cAMPS*xi_b_Rp8_Br_cAMPS + KD_cAMP*RIIp_Rp8_pCPT_cAMPS_C_2*kf_cAMP*xi_KD_Rp8_pCPT_cAMPS*xi_b_Rp8_pCPT_cAMPS + KD_cAMP*RIIp_Rp_cAMPS_C_2*kf_cAMP*xi_KD_Rp_cAMPS*xi_b_Rp_cAMPS + KD_cAMP*RIIp_Sp8_Br_cAMPS_C_2*kf_cAMP*xi_KD_Sp8_Br_cAMPS*xi_b_Sp8_Br_cAMPS + KD_cAMP*RIIp_cAMP_C_2*kf_cAMP + RII_C_2*kf_RII_C_2__RIIp_C_2 - RIIp_C_2*Rp8_Br_cAMPS*kf_cAMP*xi_b_Rp8_Br_cAMPS - RIIp_C_2*Rp8_pCPT_cAMPS*kf_cAMP*xi_b_Rp8_pCPT_cAMPS - RIIp_C_2*Rp_cAMPS*kf_cAMP*xi_b_Rp_cAMPS - RIIp_C_2*Sp8_Br_cAMPS*kf_cAMP*xi_b_Sp8_Br_cAMPS - RIIp_C_2*cAMP*kf_cAMP - RIIp_C_2*kf_RII_C_2__RII_2*xi_kf_RII_C_2__RII_2 - RIIp_C_2*kf_RIIp_C_2__RII_C_2
   d/dt RIIp_2 = -Csub*RIIp_2*kf_RII_2__RII_C_2*xi_kf_RII_2__RII_C_2 + KD_IBMX*RIIp_cAMP_2*kdeg_cAMP*(PDE + pPDE*xi_pPDE)/(IBMX + KD_IBMX) + KD_cAMP*RIIp_Sp8_Br_cAMPS_2*kf_cAMP*xi_KD_Sp8_Br_cAMPS*xi_b_Sp8_Br_cAMPS + KD_cAMP*RIIp_cAMP_2*kf_cAMP - RIIp_2*kf_RIIp_2__RII_2 + RIIp_C_2*kf_RII_C_2__RII_2*xi_kf_RII_C_2__RII_2
   d/dt RIIp_cAMP_C_2 = -KD_IBMX*RIIp_cAMP_C_2*kdeg_cAMP*(PDE + pPDE*xi_pPDE)/(IBMX + KD_IBMX) - KD_cAMP*RIIp_cAMP_C_2*kf_cAMP + RIIp_C_2*cAMP*kf_cAMP - RIIp_cAMP_C_2*kf_RIIp_cAMP_C_2__RIIp_2
   d/dt RIIp_cAMP_2 = -KD_IBMX*RIIp_cAMP_2*kdeg_cAMP*(PDE + pPDE*xi_pPDE)/(IBMX + KD_IBMX) - KD_cAMP*RIIp_cAMP_2*kf_cAMP + RIIp_cAMP_C_2*kf_RIIp_cAMP_C_2__RIIp_2
   d/dt RIIp_Rp8_Br_cAMPS_C_2 = -KD_cAMP*RIIp_Rp8_Br_cAMPS_C_2*kf_cAMP*xi_KD_Rp8_Br_cAMPS*xi_b_Rp8_Br_cAMPS + RIIp_C_2*Rp8_Br_cAMPS*kf_cAMP*xi_b_Rp8_Br_cAMPS
   d/dt RIIp_Rp8_pCPT_cAMPS_C_2 = -KD_cAMP*RIIp_Rp8_pCPT_cAMPS_C_2*kf_cAMP*xi_KD_Rp8_pCPT_cAMPS*xi_b_Rp8_pCPT_cAMPS + RIIp_C_2*Rp8_pCPT_cAMPS*kf_cAMP*xi_b_Rp8_pCPT_cAMPS
   d/dt RIIp_Rp_cAMPS_C_2 = -KD_cAMP*RIIp_Rp_cAMPS_C_2*kf_cAMP*xi_KD_Rp_cAMPS*xi_b_Rp_cAMPS + RIIp_C_2*Rp_cAMPS*kf_cAMP*xi_b_Rp_cAMPS
   d/dt RIIp_Sp8_Br_cAMPS_C_2 = -KD_cAMP*RIIp_Sp8_Br_cAMPS_C_2*kf_cAMP*xi_KD_Sp8_Br_cAMPS*xi_b_Sp8_Br_cAMPS + RIIp_C_2*Sp8_Br_cAMPS*kf_cAMP*xi_b_Sp8_Br_cAMPS - RIIp_Sp8_Br_cAMPS_C_2*kf_RIIp_cAMP_C_2__RIIp_2
   d/dt RIIp_Sp8_Br_cAMPS_2 = -KD_cAMP*RIIp_Sp8_Br_cAMPS_2*kf_cAMP*xi_KD_Sp8_Br_cAMPS*xi_b_Sp8_Br_cAMPS + RIIp_Sp8_Br_cAMPS_C_2*kf_RIIp_cAMP_C_2__RIIp_2
   d/dt Csub_H89 = Csub*H89_level*kf_H89*si_step7 - Csub_H89*KD_H89*kf_H89
   d/dt PDE = -Csub*PDE*kf_PDE_Csub + KD_PDE_Csub*kf_PDE_Csub*pPDE
   d/dt pPDE = Csub*PDE*kf_PDE_Csub - KD_PDE_Csub*kf_PDE_Csub*pPDE
   d/dt si_step1 = 0
   d/dt si_step2 = 0
   d/dt si_step3 = 0
   d/dt si_step4 = 0
   d/dt si_step5 = 0
   d/dt si_step6 = 0
   d/dt si_step7 = 0

Observables
-----------

.. code-block:: text

   [model1_data1, model1_data2, model1_data3, model1_data4, model1_data5, model1_data6, model1_data7, model1_data8, model1_data9, model1_data10, model1_data11, model1_data12, model1_data13, model1_data14, model1_data15, model1_data16, model1_data17, model1_data18, model1_data19, model1_data20, model1_data21, model1_data22, model1_data23, model1_data24, model1_data25, model1_data26, model1_data27, model1_data28, model1_data29, model1_data30, model1_data31, model1_data32, model1_data33, model1_data34, model1_data35, model1_data36, model1_data37, model1_data38, model1_data39, model1_data40, model1_data41, model1_data42, model1_data43, model1_data44, model1_data45, model1_data46, model1_data47, model1_data48]
   pRII_JI09_150302_Drg345_343_CycNuc = s_pRII_JI09_150302_Drg345_343_CycNuc*s_pRII_global*(2*RIIp_2 + 2*RIIp_Sp8_Br_cAMPS_2 + 2*RIIp_cAMP_2 + 2*rel_open*(RIIp_C_2 + RIIp_Rp8_Br_cAMPS_C_2 + RIIp_Rp8_pCPT_cAMPS_C_2 + RIIp_Rp_cAMPS_C_2) + (RIIp_Sp8_Br_cAMPS_C_2 + RIIp_cAMP_C_2)*(2*rel_open + 2*xi_rel_open*(1 - rel_open)))

   [model1_data49, model1_data50, model1_data51, model1_data52, model1_data53]
   pRII_JI09_150330_Drg350_348_CycNuc = s_pRII_JI09_150330_Drg350_348_CycNuc*s_pRII_global*(2*RIIp_2 + 2*RIIp_Sp8_Br_cAMPS_2 + 2*RIIp_cAMP_2 + 2*rel_open*(RIIp_C_2 + RIIp_Rp8_Br_cAMPS_C_2 + RIIp_Rp8_pCPT_cAMPS_C_2 + RIIp_Rp_cAMPS_C_2) + (RIIp_Sp8_Br_cAMPS_C_2 + RIIp_cAMP_C_2)*(2*rel_open + 2*xi_rel_open*(1 - rel_open)))

   [model1_data54, model1_data55, model1_data56, model1_data57, model1_data58, model1_data59, model1_data60, model1_data61, model1_data62, model1_data63, model1_data64, model1_data65, model1_data66, model1_data67, model1_data68, model1_data69, model1_data70, model1_data71, model1_data72, model1_data73, model1_data74, model1_data75, model1_data76, model1_data77, model1_data78, model1_data79, model1_data80, model1_data81, model1_data82, model1_data83, model1_data84, model1_data85, model1_data86, model1_data87, model1_data88, model1_data89, model1_data90, model1_data91, model1_data92, model1_data93, model1_data94, model1_data95, model1_data96, model1_data97, model1_data98, model1_data99, model1_data100, model1_data101, model1_data102, model1_data103, model1_data104, model1_data105, model1_data106, model1_data107, model1_data108, model1_data109]
   pRII_JI09_150330_Drg353_351_CycNuc = s_pRII_JI09_150330_Drg353_351_CycNuc*s_pRII_global*(2*RIIp_2 + 2*RIIp_Sp8_Br_cAMPS_2 + 2*RIIp_cAMP_2 + 2*rel_open*(RIIp_C_2 + RIIp_Rp8_Br_cAMPS_C_2 + RIIp_Rp8_pCPT_cAMPS_C_2 + RIIp_Rp_cAMPS_C_2) + (RIIp_Sp8_Br_cAMPS_C_2 + RIIp_cAMP_C_2)*(2*rel_open + 2*xi_rel_open*(1 - rel_open)))

   [model1_data110, model1_data111, model1_data112, model1_data113, model1_data114, model1_data115, model1_data116, model1_data117]
   pRII_JI09_151102_Drg421_418_Age = s_pRII_JI09_151102_Drg421_418_Age*s_pRII_global*(2*RIIp_2 + 2*RIIp_Sp8_Br_cAMPS_2 + 2*RIIp_cAMP_2 + 2*rel_open*(RIIp_C_2 + RIIp_Rp8_Br_cAMPS_C_2 + RIIp_Rp8_pCPT_cAMPS_C_2 + RIIp_Rp_cAMPS_C_2) + (RIIp_Sp8_Br_cAMPS_C_2 + RIIp_cAMP_C_2)*(2*rel_open + 2*xi_rel_open*(1 - rel_open)))

   [model1_data118, model1_data119, model1_data120]
   Calpha_JI09_160201_Drg453_452_CycNuc = s_Calpha_JI09_160201_Drg453_452_CycNuc*s_Calpha_global*(2*Csub + 2*Csub_H89 + 2*rel_open*(RIIp_C_2 + RIIp_Rp8_Br_cAMPS_C_2 + RIIp_Rp8_pCPT_cAMPS_C_2 + RIIp_Rp_cAMPS_C_2) + (RIIp_Sp8_Br_cAMPS_C_2 + RIIp_cAMP_C_2)*(2*rel_open + 2*xi_rel_open*(1 - rel_open)))

   [model1_data121, model1_data122, model1_data123]
   pRII_Western = s_pRII_Western*(2*RIIp_2 + 2*RIIp_C_2 + 2*RIIp_Rp8_Br_cAMPS_C_2 + 2*RIIp_Rp8_pCPT_cAMPS_C_2 + 2*RIIp_Rp_cAMPS_C_2 + 2*RIIp_Sp8_Br_cAMPS_2 + 2*RIIp_Sp8_Br_cAMPS_C_2 + 2*RIIp_cAMP_2 + 2*RIIp_cAMP_C_2)

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   Sp8_Br_cAMPS = 0
   Rp8_Br_cAMPS = 0
   Rp8_pCPT_cAMPS = 0
   Rp_cAMPS = 0
   IBMX = 0
   AC = init_AC
   AC_Fsk = 0
   pAC = init_AC*init_Csub*kp_AC/kdp_AC
   pAC_Fsk = 0
   cAMP = init_AC*ks_AC_cAMP*(init_Csub*kp_AC*xi_pAC/kdp_AC + 1)/(init_PDE*kdeg_cAMP_free*(1 + init_Csub*xi_pPDE/KD_PDE_Csub))
   RII_C_2 = init_RIIp_C_2*(kf_RIIp_2__RII_2*(KD_cAMP*init_AC*kf_RIIp_cAMP_C_2__RIIp_2*kf_cAMP^2*ks_AC_cAMP*(init_Csub*kp_AC*xi_pAC/kdp_AC + 1)/(init_PDE*kdeg_cAMP_free*(1 + init_Csub*xi_pPDE/KD_PDE_Csub)*(KD_cAMP*kf_cAMP + init_PDE*kdeg_cAMP + init_Csub*init_PDE*kdeg_cAMP*xi_pPDE/KD_PDE_Csub)*(KD_cAMP*kf_cAMP + init_PDE*kdeg_cAMP + kf_RIIp_cAMP_C_2__RIIp_2 + init_Csub*init_PDE*kdeg_cAMP*xi_pPDE/KD_PDE_Csub)) + init_AC*kdeg_cAMP*kf_RIIp_cAMP_C_2__RIIp_2*kf_cAMP*ks_AC_cAMP*(init_Csub*kp_AC*xi_pAC/kdp_AC + 1)/(kdeg_cAMP_free*(1 + init_Csub*xi_pPDE/KD_PDE_Csub)*(KD_cAMP*kf_cAMP + init_PDE*kdeg_cAMP + init_Csub*init_PDE*kdeg_cAMP*xi_pPDE/KD_PDE_Csub)*(KD_cAMP*kf_cAMP + init_PDE*kdeg_cAMP + kf_RIIp_cAMP_C_2__RIIp_2 + init_Csub*init_PDE*kdeg_cAMP*xi_pPDE/KD_PDE_Csub)) + kf_RII_C_2__RII_2*xi_kf_RII_C_2__RII_2 + init_AC*init_Csub*kdeg_cAMP*kf_RIIp_cAMP_C_2__RIIp_2*kf_cAMP*ks_AC_cAMP*xi_pPDE*(init_Csub*kp_AC*xi_pAC/kdp_AC + 1)/(KD_PDE_Csub*kdeg_cAMP_free*(1 + init_Csub*xi_pPDE/KD_PDE_Csub)*(KD_cAMP*kf_cAMP + init_PDE*kdeg_cAMP + init_Csub*init_PDE*kdeg_cAMP*xi_pPDE/KD_PDE_Csub)*(KD_cAMP*kf_cAMP + init_PDE*kdeg_cAMP + kf_RIIp_cAMP_C_2__RIIp_2 + init_Csub*init_PDE*kdeg_cAMP*xi_pPDE/KD_PDE_Csub)))/(init_Csub*kf_RII_2__RII_C_2*xi_kf_RII_2__RII_C_2 + kf_RIIp_2__RII_2) + kf_RIIp_C_2__RII_C_2)/kf_RII_C_2__RIIp_C_2
   RII_2 = init_RIIp_C_2*(kf_RII_C_2__RII_2*(kf_RIIp_2__RII_2*(KD_cAMP*init_AC*kf_RIIp_cAMP_C_2__RIIp_2*kf_cAMP^2*ks_AC_cAMP*(init_Csub*kp_AC*xi_pAC/kdp_AC + 1)/(init_PDE*kdeg_cAMP_free*(1 + init_Csub*xi_pPDE/KD_PDE_Csub)*(KD_cAMP*kf_cAMP + init_PDE*kdeg_cAMP + init_Csub*init_PDE*kdeg_cAMP*xi_pPDE/KD_PDE_Csub)*(KD_cAMP*kf_cAMP + init_PDE*kdeg_cAMP + kf_RIIp_cAMP_C_2__RIIp_2 + init_Csub*init_PDE*kdeg_cAMP*xi_pPDE/KD_PDE_Csub)) + init_AC*kdeg_cAMP*kf_RIIp_cAMP_C_2__RIIp_2*kf_cAMP*ks_AC_cAMP*(init_Csub*kp_AC*xi_pAC/kdp_AC + 1)/(kdeg_cAMP_free*(1 + init_Csub*xi_pPDE/KD_PDE_Csub)*(KD_cAMP*kf_cAMP + init_PDE*kdeg_cAMP + init_Csub*init_PDE*kdeg_cAMP*xi_pPDE/KD_PDE_Csub)*(KD_cAMP*kf_cAMP + init_PDE*kdeg_cAMP + kf_RIIp_cAMP_C_2__RIIp_2 + init_Csub*init_PDE*kdeg_cAMP*xi_pPDE/KD_PDE_Csub)) + kf_RII_C_2__RII_2*xi_kf_RII_C_2__RII_2 + init_AC*init_Csub*kdeg_cAMP*kf_RIIp_cAMP_C_2__RIIp_2*kf_cAMP*ks_AC_cAMP*xi_pPDE*(init_Csub*kp_AC*xi_pAC/kdp_AC + 1)/(KD_PDE_Csub*kdeg_cAMP_free*(1 + init_Csub*xi_pPDE/KD_PDE_Csub)*(KD_cAMP*kf_cAMP + init_PDE*kdeg_cAMP + init_Csub*init_PDE*kdeg_cAMP*xi_pPDE/KD_PDE_Csub)*(KD_cAMP*kf_cAMP + init_PDE*kdeg_cAMP + kf_RIIp_cAMP_C_2__RIIp_2 + init_Csub*init_PDE*kdeg_cAMP*xi_pPDE/KD_PDE_Csub)))/(init_Csub*kf_RII_2__RII_C_2*xi_kf_RII_2__RII_C_2 + kf_RIIp_2__RII_2) + kf_RIIp_C_2__RII_C_2)/kf_RII_C_2__RIIp_C_2 + kf_RIIp_2__RII_2*(KD_cAMP*init_AC*kf_RIIp_cAMP_C_2__RIIp_2*kf_cAMP^2*ks_AC_cAMP*(init_Csub*kp_AC*xi_pAC/kdp_AC + 1)/(init_PDE*kdeg_cAMP_free*(1 + init_Csub*xi_pPDE/KD_PDE_Csub)*(KD_cAMP*kf_cAMP + init_PDE*kdeg_cAMP + init_Csub*init_PDE*kdeg_cAMP*xi_pPDE/KD_PDE_Csub)*(KD_cAMP*kf_cAMP + init_PDE*kdeg_cAMP + kf_RIIp_cAMP_C_2__RIIp_2 + init_Csub*init_PDE*kdeg_cAMP*xi_pPDE/KD_PDE_Csub)) + init_AC*kdeg_cAMP*kf_RIIp_cAMP_C_2__RIIp_2*kf_cAMP*ks_AC_cAMP*(init_Csub*kp_AC*xi_pAC/kdp_AC + 1)/(kdeg_cAMP_free*(1 + init_Csub*xi_pPDE/KD_PDE_Csub)*(KD_cAMP*kf_cAMP + init_PDE*kdeg_cAMP + init_Csub*init_PDE*kdeg_cAMP*xi_pPDE/KD_PDE_Csub)*(KD_cAMP*kf_cAMP + init_PDE*kdeg_cAMP + kf_RIIp_cAMP_C_2__RIIp_2 + init_Csub*init_PDE*kdeg_cAMP*xi_pPDE/KD_PDE_Csub)) + kf_RII_C_2__RII_2*xi_kf_RII_C_2__RII_2 + init_AC*init_Csub*kdeg_cAMP*kf_RIIp_cAMP_C_2__RIIp_2*kf_cAMP*ks_AC_cAMP*xi_pPDE*(init_Csub*kp_AC*xi_pAC/kdp_AC + 1)/(KD_PDE_Csub*kdeg_cAMP_free*(1 + init_Csub*xi_pPDE/KD_PDE_Csub)*(KD_cAMP*kf_cAMP + init_PDE*kdeg_cAMP + init_Csub*init_PDE*kdeg_cAMP*xi_pPDE/KD_PDE_Csub)*(KD_cAMP*kf_cAMP + init_PDE*kdeg_cAMP + kf_RIIp_cAMP_C_2__RIIp_2 + init_Csub*init_PDE*kdeg_cAMP*xi_pPDE/KD_PDE_Csub)))/(init_Csub*kf_RII_2__RII_C_2*xi_kf_RII_2__RII_C_2 + kf_RIIp_2__RII_2))/(init_Csub*kf_RII_2__RII_C_2)
   Csub = init_Csub
   RIIp_C_2 = init_RIIp_C_2
   RIIp_2 = init_RIIp_C_2*(KD_cAMP*init_AC*kf_RIIp_cAMP_C_2__RIIp_2*kf_cAMP^2*ks_AC_cAMP*(init_Csub*kp_AC*xi_pAC/kdp_AC + 1)/(init_PDE*kdeg_cAMP_free*(1 + init_Csub*xi_pPDE/KD_PDE_Csub)*(KD_cAMP*kf_cAMP + init_PDE*kdeg_cAMP + init_Csub*init_PDE*kdeg_cAMP*xi_pPDE/KD_PDE_Csub)*(KD_cAMP*kf_cAMP + init_PDE*kdeg_cAMP + kf_RIIp_cAMP_C_2__RIIp_2 + init_Csub*init_PDE*kdeg_cAMP*xi_pPDE/KD_PDE_Csub)) + init_AC*kdeg_cAMP*kf_RIIp_cAMP_C_2__RIIp_2*kf_cAMP*ks_AC_cAMP*(init_Csub*kp_AC*xi_pAC/kdp_AC + 1)/(kdeg_cAMP_free*(1 + init_Csub*xi_pPDE/KD_PDE_Csub)*(KD_cAMP*kf_cAMP + init_PDE*kdeg_cAMP + init_Csub*init_PDE*kdeg_cAMP*xi_pPDE/KD_PDE_Csub)*(KD_cAMP*kf_cAMP + init_PDE*kdeg_cAMP + kf_RIIp_cAMP_C_2__RIIp_2 + init_Csub*init_PDE*kdeg_cAMP*xi_pPDE/KD_PDE_Csub)) + kf_RII_C_2__RII_2*xi_kf_RII_C_2__RII_2 + init_AC*init_Csub*kdeg_cAMP*kf_RIIp_cAMP_C_2__RIIp_2*kf_cAMP*ks_AC_cAMP*xi_pPDE*(init_Csub*kp_AC*xi_pAC/kdp_AC + 1)/(KD_PDE_Csub*kdeg_cAMP_free*(1 + init_Csub*xi_pPDE/KD_PDE_Csub)*(KD_cAMP*kf_cAMP + init_PDE*kdeg_cAMP + init_Csub*init_PDE*kdeg_cAMP*xi_pPDE/KD_PDE_Csub)*(KD_cAMP*kf_cAMP + init_PDE*kdeg_cAMP + kf_RIIp_cAMP_C_2__RIIp_2 + init_Csub*init_PDE*kdeg_cAMP*xi_pPDE/KD_PDE_Csub)))/(init_Csub*kf_RII_2__RII_C_2*xi_kf_RII_2__RII_C_2 + kf_RIIp_2__RII_2)
   RIIp_cAMP_C_2 = init_AC*init_RIIp_C_2*kf_cAMP*ks_AC_cAMP*(init_Csub*kp_AC*xi_pAC/kdp_AC + 1)/(init_PDE*kdeg_cAMP_free*(1 + init_Csub*xi_pPDE/KD_PDE_Csub)*(KD_cAMP*kf_cAMP + init_PDE*kdeg_cAMP + kf_RIIp_cAMP_C_2__RIIp_2 + init_Csub*init_PDE*kdeg_cAMP*xi_pPDE/KD_PDE_Csub))
   RIIp_cAMP_2 = init_AC*init_RIIp_C_2*kf_RIIp_cAMP_C_2__RIIp_2*kf_cAMP*ks_AC_cAMP*(init_Csub*kp_AC*xi_pAC/kdp_AC + 1)/(init_PDE*kdeg_cAMP_free*(1 + init_Csub*xi_pPDE/KD_PDE_Csub)*(KD_cAMP*kf_cAMP + init_PDE*kdeg_cAMP + init_Csub*init_PDE*kdeg_cAMP*xi_pPDE/KD_PDE_Csub)*(KD_cAMP*kf_cAMP + init_PDE*kdeg_cAMP + kf_RIIp_cAMP_C_2__RIIp_2 + init_Csub*init_PDE*kdeg_cAMP*xi_pPDE/KD_PDE_Csub))
   RIIp_Rp8_Br_cAMPS_C_2 = 0
   RIIp_Rp8_pCPT_cAMPS_C_2 = 0
   RIIp_Rp_cAMPS_C_2 = 0
   RIIp_Sp8_Br_cAMPS_C_2 = 0
   RIIp_Sp8_Br_cAMPS_2 = 0
   Csub_H89 = 0
   PDE = init_PDE
   pPDE = init_Csub*init_PDE/KD_PDE_Csub
   si_step5 = 1
   si_step7 = 1

   [model1_data1, model1_data2, model1_data3, model1_data4, model1_data5, model1_data6, model1_data49, model1_data54, model1_data55, model1_data56, model1_data57, model1_data58, model1_data59, model1_data60, model1_data61, model1_data68, model1_data75, model1_data110, model1_data118, model1_data121]
   Sp8_Br_cAMPS_AM_level = 0
   Rp8_Br_cAMPS_pAB_level = 0
   Rp8_pCPT_cAMPS_pAB_level = 0
   Rp_cAMPS_pAB_level = 0
   IBMX_level = 0
   Fsk_level = 0
   H89_level = 0
   si_step1 = 1
   si_step2 = 1
   si_step3 = 1
   si_step4 = 1
   si_step6 = 1

   [model1_data7, model1_data65]
   Sp8_Br_cAMPS_AM_level = 0
   Rp8_Br_cAMPS_pAB_level = 10
   Rp8_pCPT_cAMPS_pAB_level = 0
   Rp_cAMPS_pAB_level = 0
   IBMX_level = 0
   Fsk_level = 0
   H89_level = 0
   si_step1 = 1
   si_step2 = 1
   si_step3 = 1
   si_step4 = 1
   si_step6 = 1

   [model1_data8, model1_data9, model1_data10, model1_data11, model1_data12]
   Sp8_Br_cAMPS_AM_level = 0
   Rp8_Br_cAMPS_pAB_level = 10
   Rp8_pCPT_cAMPS_pAB_level = 0
   Rp_cAMPS_pAB_level = 0
   IBMX_level = 0
   Fsk_level = 0
   H89_level = 0
   si_step1 = 1
   si_step2 = 0
   si_step3 = 1
   si_step4 = 1
   si_step6 = 1

   [model1_data13, model1_data72]
   Sp8_Br_cAMPS_AM_level = 0
   Rp8_Br_cAMPS_pAB_level = 0
   Rp8_pCPT_cAMPS_pAB_level = 10
   Rp_cAMPS_pAB_level = 0
   IBMX_level = 0
   Fsk_level = 0
   H89_level = 0
   si_step1 = 1
   si_step2 = 1
   si_step3 = 1
   si_step4 = 1
   si_step6 = 1

   [model1_data14, model1_data15, model1_data16, model1_data17, model1_data18]
   Sp8_Br_cAMPS_AM_level = 0
   Rp8_Br_cAMPS_pAB_level = 0
   Rp8_pCPT_cAMPS_pAB_level = 10
   Rp_cAMPS_pAB_level = 0
   IBMX_level = 0
   Fsk_level = 0
   H89_level = 0
   si_step1 = 1
   si_step2 = 1
   si_step3 = 0
   si_step4 = 1
   si_step6 = 1

   [model1_data19, model1_data79]
   Sp8_Br_cAMPS_AM_level = 0
   Rp8_Br_cAMPS_pAB_level = 0
   Rp8_pCPT_cAMPS_pAB_level = 0
   Rp_cAMPS_pAB_level = 10
   IBMX_level = 0
   Fsk_level = 0
   H89_level = 0
   si_step1 = 1
   si_step2 = 1
   si_step3 = 1
   si_step4 = 1
   si_step6 = 1

   [model1_data20, model1_data21, model1_data22, model1_data23, model1_data24]
   Sp8_Br_cAMPS_AM_level = 0
   Rp8_Br_cAMPS_pAB_level = 0
   Rp8_pCPT_cAMPS_pAB_level = 0
   Rp_cAMPS_pAB_level = 10
   IBMX_level = 0
   Fsk_level = 0
   H89_level = 0
   si_step1 = 1
   si_step2 = 1
   si_step3 = 1
   si_step4 = 0
   si_step6 = 1

   [model1_data25, model1_data26, model1_data27, model1_data28, model1_data29, model1_data30, model1_data51, model1_data82, model1_data83, model1_data84, model1_data85, model1_data86, model1_data87, model1_data88, model1_data89, model1_data96, model1_data103, model1_data113]
   Sp8_Br_cAMPS_AM_level = 0
   Rp8_Br_cAMPS_pAB_level = 0
   Rp8_pCPT_cAMPS_pAB_level = 0
   Rp_cAMPS_pAB_level = 0
   IBMX_level = 0
   Fsk_level = 10
   H89_level = 0
   si_step1 = 1
   si_step2 = 1
   si_step3 = 1
   si_step4 = 1
   si_step6 = 0

   [model1_data31, model1_data93]
   Sp8_Br_cAMPS_AM_level = 0
   Rp8_Br_cAMPS_pAB_level = 10
   Rp8_pCPT_cAMPS_pAB_level = 0
   Rp_cAMPS_pAB_level = 0
   IBMX_level = 0
   Fsk_level = 10
   H89_level = 0
   si_step1 = 1
   si_step2 = 1
   si_step3 = 1
   si_step4 = 1
   si_step6 = 0

   [model1_data32, model1_data33, model1_data34, model1_data35, model1_data36]
   Sp8_Br_cAMPS_AM_level = 0
   Rp8_Br_cAMPS_pAB_level = 10
   Rp8_pCPT_cAMPS_pAB_level = 0
   Rp_cAMPS_pAB_level = 0
   IBMX_level = 0
   Fsk_level = 10
   H89_level = 0
   si_step1 = 1
   si_step2 = 0
   si_step3 = 1
   si_step4 = 1
   si_step6 = 0

   [model1_data37, model1_data100]
   Sp8_Br_cAMPS_AM_level = 0
   Rp8_Br_cAMPS_pAB_level = 0
   Rp8_pCPT_cAMPS_pAB_level = 10
   Rp_cAMPS_pAB_level = 0
   IBMX_level = 0
   Fsk_level = 10
   H89_level = 0
   si_step1 = 1
   si_step2 = 1
   si_step3 = 1
   si_step4 = 1
   si_step6 = 0

   [model1_data38, model1_data39, model1_data40, model1_data41, model1_data42]
   Sp8_Br_cAMPS_AM_level = 0
   Rp8_Br_cAMPS_pAB_level = 0
   Rp8_pCPT_cAMPS_pAB_level = 10
   Rp_cAMPS_pAB_level = 0
   IBMX_level = 0
   Fsk_level = 10
   H89_level = 0
   si_step1 = 1
   si_step2 = 1
   si_step3 = 0
   si_step4 = 1
   si_step6 = 0

   [model1_data43, model1_data107]
   Sp8_Br_cAMPS_AM_level = 0
   Rp8_Br_cAMPS_pAB_level = 0
   Rp8_pCPT_cAMPS_pAB_level = 0
   Rp_cAMPS_pAB_level = 10
   IBMX_level = 0
   Fsk_level = 10
   H89_level = 0
   si_step1 = 1
   si_step2 = 1
   si_step3 = 1
   si_step4 = 1
   si_step6 = 0

   [model1_data44, model1_data45, model1_data46, model1_data47, model1_data48]
   Sp8_Br_cAMPS_AM_level = 0
   Rp8_Br_cAMPS_pAB_level = 0
   Rp8_pCPT_cAMPS_pAB_level = 0
   Rp_cAMPS_pAB_level = 10
   IBMX_level = 0
   Fsk_level = 10
   H89_level = 0
   si_step1 = 1
   si_step2 = 1
   si_step3 = 1
   si_step4 = 0
   si_step6 = 0

   [model1_data50]
   Sp8_Br_cAMPS_AM_level = 0
   Rp8_Br_cAMPS_pAB_level = 0
   Rp8_pCPT_cAMPS_pAB_level = 0
   Rp_cAMPS_pAB_level = 0
   IBMX_level = 100
   Fsk_level = 0
   H89_level = 0
   si_step1 = 1
   si_step2 = 1
   si_step3 = 1
   si_step4 = 1
   si_step6 = 1

   [model1_data52]
   Sp8_Br_cAMPS_AM_level = 0
   Rp8_Br_cAMPS_pAB_level = 0
   Rp8_pCPT_cAMPS_pAB_level = 0
   Rp_cAMPS_pAB_level = 0
   IBMX_level = 100
   Fsk_level = 10
   H89_level = 0
   si_step1 = 1
   si_step2 = 1
   si_step3 = 1
   si_step4 = 1

   ... 561 more lines, see the download

Conditions
----------

.. code-block:: text

   model1_data1
   model1_data2
   model1_data3
   model1_data4
   model1_data5
   model1_data6
   model1_data7
   model1_data8
   model1_data9
   model1_data10
   model1_data11
   model1_data12
   model1_data13
   model1_data14
   model1_data15
   model1_data16
   model1_data17
   model1_data18
   model1_data19
   model1_data20
   model1_data21
   model1_data22
   model1_data23
   model1_data24
   model1_data25
   model1_data26
   model1_data27
   model1_data28
   model1_data29
   model1_data30
   model1_data31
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
   model1_data42
   model1_data43
   model1_data44
   model1_data45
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
   model1_data56
   model1_data57
   model1_data58
   model1_data59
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
   model1_data70
   model1_data71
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
   model1_data84
   model1_data85
   model1_data86
   model1_data87
   model1_data88
   model1_data89
   model1_data90
   model1_data91
   model1_data92
   model1_data93
   model1_data94
   model1_data95
   model1_data96
   model1_data97
   model1_data98
   model1_data99
   model1_data100
   model1_data101
   model1_data102
   model1_data103
   model1_data104
   model1_data105
   model1_data106
   model1_data107
   model1_data108
   model1_data109
   model1_data110
   model1_data111
   model1_data112
   model1_data113
   model1_data114
   model1_data115
   model1_data116
   model1_data117
   model1_data118
   model1_data119
   model1_data120
   model1_data121
   model1_data122
   model1_data123

Events
------

.. code-block:: text

   t = 30: si_step2 = 1   [model1_data8]
   t = 45: si_step2 = 1   [model1_data9]
   t = 55: si_step2 = 1   [model1_data10]
   t = 59: si_step2 = 1   [model1_data11]
   t = 60: si_step2 = 1   [model1_data12]
   t = 30: si_step3 = 1   [model1_data14]
   t = 45: si_step3 = 1   [model1_data15]
   t = 55: si_step3 = 1   [model1_data16]
   t = 59: si_step3 = 1   [model1_data17]
   t = 60: si_step3 = 1   [model1_data18]
   t = 30: si_step4 = 1   [model1_data20]
   t = 45: si_step4 = 1   [model1_data21]
   t = 55: si_step4 = 1   [model1_data22]
   t = 59: si_step4 = 1   [model1_data23]
   t = 60: si_step4 = 1   [model1_data24]
   t = 60: si_step6 = 1   [model1_data25]
   t = 60: si_step6 = 1   [model1_data26]
   t = 60: si_step6 = 1   [model1_data27]
   t = 60: si_step6 = 1   [model1_data28]
   t = 60: si_step6 = 1   [model1_data29]
   t = 60: si_step6 = 1   [model1_data30]
   t = 60: si_step6 = 1   [model1_data31]
   t = 30: si_step2 = 1   [model1_data32]
   t = 60: si_step6 = 1   [model1_data32]
   t = 45: si_step2 = 1   [model1_data33]
   t = 60: si_step6 = 1   [model1_data33]
   t = 55: si_step2 = 1   [model1_data34]
   t = 60: si_step6 = 1   [model1_data34]
   t = 59: si_step2 = 1   [model1_data35]
   t = 60: si_step6 = 1   [model1_data35]
   t = 60: si_step2 = 1   [model1_data36]
   t = 60: si_step6 = 1   [model1_data36]
   t = 60: si_step6 = 1   [model1_data37]
   t = 30: si_step3 = 1   [model1_data38]
   t = 60: si_step6 = 1   [model1_data38]
   t = 45: si_step3 = 1   [model1_data39]
   t = 60: si_step6 = 1   [model1_data39]
   t = 55: si_step3 = 1   [model1_data40]
   t = 60: si_step6 = 1   [model1_data40]
   t = 59: si_step3 = 1   [model1_data41]
   t = 60: si_step6 = 1   [model1_data41]
   t = 60: si_step3 = 1   [model1_data42]
   t = 60: si_step6 = 1   [model1_data42]
   t = 60: si_step6 = 1   [model1_data43]
   t = 30: si_step4 = 1   [model1_data44]
   t = 60: si_step6 = 1   [model1_data44]
   t = 45: si_step4 = 1   [model1_data45]
   t = 60: si_step6 = 1   [model1_data45]
   t = 55: si_step4 = 1   [model1_data46]
   t = 60: si_step6 = 1   [model1_data46]
   t = 59: si_step4 = 1   [model1_data47]
   t = 60: si_step6 = 1   [model1_data47]
   t = 60: si_step4 = 1   [model1_data48]
   t = 60: si_step6 = 1   [model1_data48]
   t = 10: si_step6 = 1   [model1_data51]
   t = 10: si_step6 = 1   [model1_data52]
   t = 10: si_step1 = 1   [model1_data53]
   t = 30: si_step6 = 1   [model1_data82]
   t = 30: si_step6 = 1   [model1_data83]
   t = 30: si_step6 = 1   [model1_data84]
   t = 30: si_step6 = 1   [model1_data85]
   t = 30: si_step6 = 1   [model1_data86]
   t = 30: si_step6 = 1   [model1_data87]
   t = 30: si_step6 = 1   [model1_data88]
   t = 30: si_step6 = 1   [model1_data89]
   t = 30: si_step6 = 1   [model1_data90]
   t = 30: si_step6 = 1   [model1_data91]
   t = 30: si_step6 = 1   [model1_data92]
   t = 30: si_step6 = 1   [model1_data93]
   t = 30: si_step6 = 1   [model1_data94]
   t = 30: si_step6 = 1   [model1_data95]
   t = 30: si_step6 = 1   [model1_data96]
   t = 30: si_step6 = 1   [model1_data97]
   t = 30: si_step6 = 1   [model1_data98]
   t = 30: si_step6 = 1   [model1_data99]
   t = 30: si_step6 = 1   [model1_data100]
   t = 30: si_step6 = 1   [model1_data101]
   t = 30: si_step6 = 1   [model1_data102]
   t = 30: si_step6 = 1   [model1_data103]
   t = 30: si_step6 = 1   [model1_data104]
   t = 30: si_step6 = 1   [model1_data105]
   t = 30: si_step6 = 1   [model1_data106]
   t = 30: si_step6 = 1   [model1_data107]
   t = 30: si_step6 = 1   [model1_data108]
   t = 30: si_step6 = 1   [model1_data109]
   t = 60: si_step6 = 1   [model1_data111]
   t = 60: si_step6 = 1   [model1_data112]
   t = 60: si_step6 = 1   [model1_data113]
   t = 60: si_step6 = 1   [model1_data115]
   t = 60: si_step6 = 1   [model1_data116]
   t = 60: si_step6 = 1   [model1_data117]
