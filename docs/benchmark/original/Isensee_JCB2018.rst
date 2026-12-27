:orphan:

Isensee_JCB2018
===============

:doc:`Benchmark <../../benchmark>`, PEtab, as published

Reaction network model of cAMP-induced PKA activation and phosphorylation of its regulatory
subunit in rat sensory neurons under pharmacological perturbations.

The problem is `Isensee_JCB2018 <https://github.com/Benchmarking-Initiative/Benchmark-Models-PEtab/tree/master/problems/Isensee_JCB2018>`__ of the PEtab benchmark collection,
unchanged.

:download:`PEtab problem <../files/original_Isensee_JCB2018.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("original_Isensee_JCB2018/problem.yaml")
   res = si.detect(m, reconstruct=True)
   print(res)
   if not res.identifiable:
       print(res.reduce())

Result
------

.. code-block:: text

   Result:  rank 41 / 43  |  2 non-identifiable directions

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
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

     X₂  (exact)
         ξ(b_pRII_global)                        :  + b_pRII_global
         ξ(s_pRII_JI09_150302_Drg345_343_CycNuc) :  - s_pRII_JI09_150302_Drg345_343_CycNuc
         ξ(s_pRII_JI09_150330_Drg350_348_CycNuc) :  - s_pRII_JI09_150330_Drg350_348_CycNuc
         ξ(s_pRII_JI09_150330_Drg353_351_CycNuc) :  - s_pRII_JI09_150330_Drg353_351_CycNuc
         ξ(s_pRII_JI09_151102_Drg421_418_Age)    :  - s_pRII_JI09_151102_Drg421_418_Age
         ξ(s_pRII_global)                        :  + s_pRII_global

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 2 of 2 directions.

   Trafo (non-identity entries)
     KD_cAMP       = 1
     b_pRII_global = 1

   Sections:
     {X₁}  KD_cAMP = 1
     {X₂}  b_pRII_global = 1
     summary(detailed=True) explains each section.

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt AC = -AC*Fsk_level_si_input*kf_Fsk*si_step1 + AC_Fsk*KD_Fsk*kf_Fsk
   d/dt AC_Fsk = AC*Fsk_level_si_input*kf_Fsk*si_step1 - AC_Fsk*KD_Fsk*kf_Fsk
   d/dt cAMP = AC*ks_AC_cAMP + AC_Fsk*ks_AC_cAMP*xi_AC_cAMP_Fsk - KD_IBMX*cAMP*kdeg_cAMP_free/(IBMX + KD_IBMX)
   d/dt Csub = -Csub*H89_level_si_input*kf_H89*si_step2 - Csub*RII_2*kf_RII_2__RII_C_2 - Csub*RIIp_2*kf_RII_2__RII_C_2*xi_kf_RII_2__RII_C_2 + Csub_H89*KD_H89*kf_H89 + RII_C_2*kf_RII_C_2__RII_2 + RIIp_C_2*kf_RII_C_2__RII_2*xi_kf_RII_C_2__RII_2 + RIIp_Sp8_Br_cAMPS_C_2*kf_RIIp_cAMP_C_2__RIIp_2 + RIIp_cAMP_C_2*kf_RIIp_cAMP_C_2__RIIp_2
   d/dt Csub_H89 = Csub*H89_level_si_input*kf_H89*si_step2 - Csub_H89*KD_H89*kf_H89
   d/dt RII_C_2 = Csub*RII_2*kf_RII_2__RII_C_2 - RII_C_2*kf_RII_C_2__RII_2 - RII_C_2*kf_RII_C_2__RIIp_C_2 + RIIp_C_2*kf_RIIp_C_2__RII_C_2
   d/dt RIIp_C_2 = Csub*RIIp_2*kf_RII_2__RII_C_2*xi_kf_RII_2__RII_C_2 + KD_IBMX*RIIp_cAMP_C_2*kdeg_cAMP/(IBMX + KD_IBMX) + KD_cAMP*RIIp_Rp8_Br_cAMPS_C_2*kf_cAMP*xi_KD_Rp8_Br_cAMPS*xi_b_Rp8_Br_cAMPS + KD_cAMP*RIIp_Rp8_pCPT_cAMPS_C_2*kf_cAMP*xi_KD_Rp8_pCPT_cAMPS*xi_b_Rp8_pCPT_cAMPS + KD_cAMP*RIIp_Rp_cAMPS_C_2*kf_cAMP*xi_KD_Rp_cAMPS*xi_b_Rp_cAMPS + KD_cAMP*RIIp_Sp8_Br_cAMPS_C_2*kf_cAMP*xi_KD_Sp8_Br_cAMPS*xi_b_Sp8_Br_cAMPS + KD_cAMP*RIIp_cAMP_C_2*kf_cAMP + RII_C_2*kf_RII_C_2__RIIp_C_2 - RIIp_C_2*Rp8_Br_cAMPS*kf_cAMP*xi_b_Rp8_Br_cAMPS - RIIp_C_2*Rp8_pCPT_cAMPS*kf_cAMP*xi_b_Rp8_pCPT_cAMPS - RIIp_C_2*Rp_cAMPS*kf_cAMP*xi_b_Rp_cAMPS - RIIp_C_2*Sp8_Br_cAMPS*kf_cAMP*xi_b_Sp8_Br_cAMPS - RIIp_C_2*cAMP*kf_cAMP - RIIp_C_2*kf_RII_C_2__RII_2*xi_kf_RII_C_2__RII_2 - RIIp_C_2*kf_RIIp_C_2__RII_C_2
   d/dt RIIp_cAMP_C_2 = -KD_IBMX*RIIp_cAMP_C_2*kdeg_cAMP/(IBMX + KD_IBMX) - KD_cAMP*RIIp_cAMP_C_2*kf_cAMP + RIIp_C_2*cAMP*kf_cAMP - RIIp_cAMP_C_2*kf_RIIp_cAMP_C_2__RIIp_2
   d/dt RIIp_cAMP_2 = -KD_IBMX*RIIp_cAMP_2*kdeg_cAMP/(IBMX + KD_IBMX) - KD_cAMP*RIIp_cAMP_2*kf_cAMP + RIIp_cAMP_C_2*kf_RIIp_cAMP_C_2__RIIp_2
   d/dt Sp8_Br_cAMPS = -ki_Sp8_Br_cAMPS_AM*(Sp8_Br_cAMPS - Sp8_Br_cAMPS_AM_level_si_input*si_step3)
   d/dt Rp8_Br_cAMPS = -ki_Rp8_Br_cAMPS_pAB*(Rp8_Br_cAMPS - Rp8_Br_cAMPS_pAB_level_si_input*si_step4)
   d/dt Rp8_pCPT_cAMPS = -ki_Rp8_pCPT_cAMPS_pAB*(Rp8_pCPT_cAMPS - Rp8_pCPT_cAMPS_pAB_level_si_input*si_step5)
   d/dt Rp_cAMPS = -ki_Rp_cAMPS_pAB*(Rp_cAMPS - Rp_cAMPS_pAB_level_si_input*si_step6)
   d/dt RIIp_Rp8_Br_cAMPS_C_2 = -KD_cAMP*RIIp_Rp8_Br_cAMPS_C_2*kf_cAMP*xi_KD_Rp8_Br_cAMPS*xi_b_Rp8_Br_cAMPS + RIIp_C_2*Rp8_Br_cAMPS*kf_cAMP*xi_b_Rp8_Br_cAMPS
   d/dt RIIp_Rp8_pCPT_cAMPS_C_2 = -KD_cAMP*RIIp_Rp8_pCPT_cAMPS_C_2*kf_cAMP*xi_KD_Rp8_pCPT_cAMPS*xi_b_Rp8_pCPT_cAMPS + RIIp_C_2*Rp8_pCPT_cAMPS*kf_cAMP*xi_b_Rp8_pCPT_cAMPS
   d/dt RIIp_Rp_cAMPS_C_2 = -KD_cAMP*RIIp_Rp_cAMPS_C_2*kf_cAMP*xi_KD_Rp_cAMPS*xi_b_Rp_cAMPS + RIIp_C_2*Rp_cAMPS*kf_cAMP*xi_b_Rp_cAMPS
   d/dt RIIp_Sp8_Br_cAMPS_C_2 = -KD_cAMP*RIIp_Sp8_Br_cAMPS_C_2*kf_cAMP*xi_KD_Sp8_Br_cAMPS*xi_b_Sp8_Br_cAMPS + RIIp_C_2*Sp8_Br_cAMPS*kf_cAMP*xi_b_Sp8_Br_cAMPS - RIIp_Sp8_Br_cAMPS_C_2*kf_RIIp_cAMP_C_2__RIIp_2
   d/dt RIIp_Sp8_Br_cAMPS_2 = -KD_cAMP*RIIp_Sp8_Br_cAMPS_2*kf_cAMP*xi_KD_Sp8_Br_cAMPS*xi_b_Sp8_Br_cAMPS + RIIp_Sp8_Br_cAMPS_C_2*kf_RIIp_cAMP_C_2__RIIp_2
   d/dt RIIp_2 = -Csub*RIIp_2*kf_RII_2__RII_C_2*xi_kf_RII_2__RII_C_2 + KD_IBMX*RIIp_cAMP_2*kdeg_cAMP/(IBMX + KD_IBMX) + KD_cAMP*RIIp_Sp8_Br_cAMPS_2*kf_cAMP*xi_KD_Sp8_Br_cAMPS*xi_b_Sp8_Br_cAMPS + KD_cAMP*RIIp_cAMP_2*kf_cAMP - RIIp_2*kf_RIIp_2__RII_2 + RIIp_C_2*kf_RII_C_2__RII_2*xi_kf_RII_C_2__RII_2
   d/dt RII_2 = -Csub*RII_2*kf_RII_2__RII_C_2 + RII_C_2*kf_RII_C_2__RII_2 + RIIp_2*kf_RIIp_2__RII_2
   d/dt IBMX = -ki_IBMX*(IBMX - IBMX_level_si_input*si_step7)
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

   [model1_data49__model1_data1, model1_data49__model1_data2, model1_data49__model1_data3, model1_data49__model1_data4, model1_data49__model1_data5, model1_data49__model1_data6, model1_data49__model1_data7, model1_data49__model1_data8, model1_data49__model1_data9, model1_data49__model1_data10, model1_data49__model1_data11, model1_data49__model1_data12, model1_data49__model1_data13, model1_data49__model1_data14, model1_data49__model1_data15, model1_data49__model1_data16, model1_data49__model1_data17, model1_data49__model1_data18, model1_data49__model1_data19, model1_data49__model1_data20, model1_data49__model1_data21, model1_data49__model1_data22, model1_data49__model1_data23, model1_data49__model1_data24, model1_data49__model1_data25, model1_data49__model1_data26, model1_data49__model1_data27, model1_data49__model1_data28, model1_data49__model1_data29, model1_data49__model1_data30, model1_data49__model1_data31, model1_data49__model1_data32, model1_data49__model1_data33, model1_data49__model1_data34, model1_data49__model1_data35, model1_data49__model1_data36, model1_data49__model1_data37, model1_data49__model1_data38, model1_data49__model1_data39, model1_data49__model1_data40, model1_data49__model1_data41, model1_data49__model1_data42, model1_data49__model1_data43, model1_data49__model1_data44, model1_data49__model1_data45, model1_data49__model1_data46, model1_data49__model1_data47, model1_data49__model1_data48]
   pRII_Microscopy = s_pRII_JI09_150302_Drg345_343_CycNuc*(b_pRII_global + s_pRII_global*(2*RIIp_2 + 2*RIIp_Sp8_Br_cAMPS_2 + 2*RIIp_cAMP_2 + 2*rel_open*(RIIp_C_2 + RIIp_Rp8_Br_cAMPS_C_2 + RIIp_Rp8_pCPT_cAMPS_C_2 + RIIp_Rp_cAMPS_C_2) + (2*RIIp_Sp8_Br_cAMPS_C_2 + 2*RIIp_cAMP_C_2)*(rel_open - xi_rel_open*(rel_open - 1))))

   [model1_data49__model1_data49, model1_data49__model1_data50, model1_data49__model1_data51, model1_data49__model1_data52, model1_data49__model1_data53]
   pRII_Microscopy = s_pRII_JI09_150330_Drg350_348_CycNuc*(b_pRII_global + s_pRII_global*(2*RIIp_2 + 2*RIIp_Sp8_Br_cAMPS_2 + 2*RIIp_cAMP_2 + 2*rel_open*(RIIp_C_2 + RIIp_Rp8_Br_cAMPS_C_2 + RIIp_Rp8_pCPT_cAMPS_C_2 + RIIp_Rp_cAMPS_C_2) + (2*RIIp_Sp8_Br_cAMPS_C_2 + 2*RIIp_cAMP_C_2)*(rel_open - xi_rel_open*(rel_open - 1))))

   [model1_data49__model1_data54, model1_data49__model1_data55, model1_data49__model1_data56, model1_data49__model1_data57, model1_data49__model1_data58, model1_data49__model1_data59, model1_data49__model1_data60, model1_data49__model1_data61, model1_data49__model1_data62, model1_data49__model1_data63, model1_data49__model1_data64, model1_data49__model1_data65, model1_data49__model1_data66, model1_data49__model1_data67, model1_data49__model1_data68, model1_data49__model1_data69, model1_data49__model1_data70, model1_data49__model1_data71, model1_data49__model1_data72, model1_data49__model1_data73, model1_data49__model1_data74, model1_data49__model1_data75, model1_data49__model1_data76, model1_data49__model1_data77, model1_data49__model1_data78, model1_data49__model1_data79, model1_data49__model1_data80, model1_data49__model1_data81, model1_data49__model1_data82, model1_data49__model1_data83, model1_data49__model1_data84, model1_data49__model1_data85, model1_data49__model1_data86, model1_data49__model1_data87, model1_data49__model1_data88, model1_data49__model1_data89, model1_data49__model1_data90, model1_data49__model1_data91, model1_data49__model1_data92, model1_data49__model1_data93, model1_data49__model1_data94, model1_data49__model1_data95, model1_data49__model1_data96, model1_data49__model1_data97, model1_data49__model1_data98, model1_data49__model1_data99, model1_data49__model1_data100, model1_data49__model1_data101, model1_data49__model1_data102, model1_data49__model1_data103, model1_data49__model1_data104, model1_data49__model1_data105, model1_data49__model1_data106, model1_data49__model1_data107, model1_data49__model1_data108, model1_data49__model1_data109]
   pRII_Microscopy = s_pRII_JI09_150330_Drg353_351_CycNuc*(b_pRII_global + s_pRII_global*(2*RIIp_2 + 2*RIIp_Sp8_Br_cAMPS_2 + 2*RIIp_cAMP_2 + 2*rel_open*(RIIp_C_2 + RIIp_Rp8_Br_cAMPS_C_2 + RIIp_Rp8_pCPT_cAMPS_C_2 + RIIp_Rp_cAMPS_C_2) + (2*RIIp_Sp8_Br_cAMPS_C_2 + 2*RIIp_cAMP_C_2)*(rel_open - xi_rel_open*(rel_open - 1))))

   [model1_data49__model1_data110, model1_data49__model1_data111, model1_data49__model1_data112, model1_data49__model1_data113, model1_data49__model1_data114, model1_data49__model1_data115, model1_data49__model1_data116, model1_data49__model1_data117]
   pRII_Microscopy = s_pRII_JI09_151102_Drg421_418_Age*(b_pRII_global + s_pRII_global*(2*RIIp_2 + 2*RIIp_Sp8_Br_cAMPS_2 + 2*RIIp_cAMP_2 + 2*rel_open*(RIIp_C_2 + RIIp_Rp8_Br_cAMPS_C_2 + RIIp_Rp8_pCPT_cAMPS_C_2 + RIIp_Rp_cAMPS_C_2) + (2*RIIp_Sp8_Br_cAMPS_C_2 + 2*RIIp_cAMP_C_2)*(rel_open - xi_rel_open*(rel_open - 1))))

   [model1_data49__model1_data118, model1_data49__model1_data119, model1_data49__model1_data120]
   Calpha_Microscopy = b_Calpha_global + s_Calpha_global*(2*Csub + 2*Csub_H89 + 2*rel_open*(RIIp_C_2 + RIIp_Rp8_Br_cAMPS_C_2 + RIIp_Rp8_pCPT_cAMPS_C_2 + RIIp_Rp_cAMPS_C_2) + (2*RIIp_Sp8_Br_cAMPS_C_2 + 2*RIIp_cAMP_C_2)*(rel_open - xi_rel_open*(rel_open - 1)))

   [model1_data49__model1_data121, model1_data49__model1_data122, model1_data49__model1_data123]
   pRII_Western = s_pRII_Western*(2*RIIp_2 + 2*RIIp_C_2 + 2*RIIp_Rp8_Br_cAMPS_C_2 + 2*RIIp_Rp8_pCPT_cAMPS_C_2 + 2*RIIp_Rp_cAMPS_C_2 + 2*RIIp_Sp8_Br_cAMPS_2 + 2*RIIp_Sp8_Br_cAMPS_C_2 + 2*RIIp_cAMP_2 + 2*RIIp_cAMP_C_2)

Conserved totals
----------------

.. code-block:: text

   total1 = AC + AC_Fsk
   total2 = Csub + Csub_H89 + RII_C_2 + RIIp_C_2 + RIIp_Rp8_Br_cAMPS_C_2 + RIIp_Rp8_pCPT_cAMPS_C_2 + RIIp_Rp_cAMPS_C_2 + RIIp_Sp8_Br_cAMPS_C_2 + RIIp_cAMP_C_2
   total3 = RII_2 + RII_C_2 + RIIp_2 + RIIp_C_2 + RIIp_Rp8_Br_cAMPS_C_2 + RIIp_Rp8_pCPT_cAMPS_C_2 + RIIp_Rp_cAMPS_C_2 + RIIp_Sp8_Br_cAMPS_2 + RIIp_Sp8_Br_cAMPS_C_2 + RIIp_cAMP_2 + RIIp_cAMP_C_2

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state, one named like a conserved total
the value of the total; any other entry replaces a symbol of the equations.

.. code-block:: text

   total1 = 1
   total2 = 100000000000000029/100000000000000000
   total3 = 1000000000000000349/1000000000000000000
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

   model1_data49__model1_data1
   model1_data49__model1_data2
   model1_data49__model1_data3
   model1_data49__model1_data4
   model1_data49__model1_data5
   model1_data49__model1_data6
   model1_data49__model1_data7
   model1_data49__model1_data8
   model1_data49__model1_data9
   model1_data49__model1_data10
   model1_data49__model1_data11
   model1_data49__model1_data12
   model1_data49__model1_data13
   model1_data49__model1_data14
   model1_data49__model1_data15
   model1_data49__model1_data16
   model1_data49__model1_data17
   model1_data49__model1_data18
   model1_data49__model1_data19
   model1_data49__model1_data20
   model1_data49__model1_data21
   model1_data49__model1_data22
   model1_data49__model1_data23
   model1_data49__model1_data24
   model1_data49__model1_data25
   model1_data49__model1_data26
   model1_data49__model1_data27
   model1_data49__model1_data28
   model1_data49__model1_data29
   model1_data49__model1_data30
   model1_data49__model1_data31
   model1_data49__model1_data32
   model1_data49__model1_data33
   model1_data49__model1_data34
   model1_data49__model1_data35
   model1_data49__model1_data36
   model1_data49__model1_data37
   model1_data49__model1_data38
   model1_data49__model1_data39
   model1_data49__model1_data40
   model1_data49__model1_data41
   model1_data49__model1_data42
   model1_data49__model1_data43
   model1_data49__model1_data44
   model1_data49__model1_data45
   model1_data49__model1_data46
   model1_data49__model1_data47
   model1_data49__model1_data48
   model1_data49__model1_data49
   model1_data49__model1_data50
   model1_data49__model1_data51
   model1_data49__model1_data52
   model1_data49__model1_data53
   model1_data49__model1_data54
   model1_data49__model1_data55
   model1_data49__model1_data56
   model1_data49__model1_data57
   model1_data49__model1_data58
   model1_data49__model1_data59
   model1_data49__model1_data60
   model1_data49__model1_data61
   model1_data49__model1_data62
   model1_data49__model1_data63
   model1_data49__model1_data64
   model1_data49__model1_data65
   model1_data49__model1_data66
   model1_data49__model1_data67
   model1_data49__model1_data68
   model1_data49__model1_data69
   model1_data49__model1_data70
   model1_data49__model1_data71
   model1_data49__model1_data72
   model1_data49__model1_data73
   model1_data49__model1_data74
   model1_data49__model1_data75
   model1_data49__model1_data76
   model1_data49__model1_data77
   model1_data49__model1_data78
   model1_data49__model1_data79
   model1_data49__model1_data80
   model1_data49__model1_data81
   model1_data49__model1_data82
   model1_data49__model1_data83
   model1_data49__model1_data84
   model1_data49__model1_data85
   model1_data49__model1_data86
   model1_data49__model1_data87
   model1_data49__model1_data88
   model1_data49__model1_data89
   model1_data49__model1_data90
   model1_data49__model1_data91
   model1_data49__model1_data92
   model1_data49__model1_data93
   model1_data49__model1_data94
   model1_data49__model1_data95
   model1_data49__model1_data96
   model1_data49__model1_data97
   model1_data49__model1_data98
   model1_data49__model1_data99
   model1_data49__model1_data100
   model1_data49__model1_data101
   model1_data49__model1_data102
   model1_data49__model1_data103
   model1_data49__model1_data104
   model1_data49__model1_data105
   model1_data49__model1_data106
   model1_data49__model1_data107
   model1_data49__model1_data108
   model1_data49__model1_data109
   model1_data49__model1_data110
   model1_data49__model1_data111
   model1_data49__model1_data112
   model1_data49__model1_data113
   model1_data49__model1_data114
   model1_data49__model1_data115
   model1_data49__model1_data116
   model1_data49__model1_data117
   model1_data49__model1_data118
   model1_data49__model1_data119
   model1_data49__model1_data120
   model1_data49__model1_data121
   model1_data49__model1_data122
   model1_data49__model1_data123

Events
------

.. code-block:: text

   t = 0: si_step1 = 1   [model1_data49__model1_data1]
   t = 0: si_step2 = 1   [model1_data49__model1_data1]
   t = 0: si_step3 = 1   [model1_data49__model1_data1]
   t = 0: si_step4 = 1   [model1_data49__model1_data1]
   t = 0: si_step5 = 1   [model1_data49__model1_data1]
   t = 0: si_step6 = 1   [model1_data49__model1_data1]
   t = 0: si_step7 = 1   [model1_data49__model1_data1]
   t = 0: Fsk_level_si_input = 0   [model1_data49__model1_data1]
   t = 0: H89_level_si_input = 0   [model1_data49__model1_data1]
   t = 0: IBMX_level_si_input = 0   [model1_data49__model1_data1]
   t = 0: Rp8_Br_cAMPS_pAB_level_si_input = 0   [model1_data49__model1_data1]
   t = 0: Rp8_pCPT_cAMPS_pAB_level_si_input = 0   [model1_data49__model1_data1]
   t = 0: Rp_cAMPS_pAB_level_si_input = 0   [model1_data49__model1_data1]
   t = 0: Sp8_Br_cAMPS_AM_level_si_input = 0   [model1_data49__model1_data1]
   t = 0: si_step1 = 1   [model1_data49__model1_data2]
   t = 0: si_step2 = 1   [model1_data49__model1_data2]
   t = 0: si_step3 = 1   [model1_data49__model1_data2]
   t = 0: si_step4 = 1   [model1_data49__model1_data2]
   t = 0: si_step5 = 1   [model1_data49__model1_data2]
   t = 0: si_step6 = 1   [model1_data49__model1_data2]
   t = 0: si_step7 = 1   [model1_data49__model1_data2]
   t = 0: Fsk_level_si_input = 0   [model1_data49__model1_data2]
   t = 0: H89_level_si_input = 0   [model1_data49__model1_data2]
   t = 0: IBMX_level_si_input = 0   [model1_data49__model1_data2]
   t = 0: Rp8_Br_cAMPS_pAB_level_si_input = 0   [model1_data49__model1_data2]
   t = 0: Rp8_pCPT_cAMPS_pAB_level_si_input = 0   [model1_data49__model1_data2]
   t = 0: Rp_cAMPS_pAB_level_si_input = 0   [model1_data49__model1_data2]
   t = 0: Sp8_Br_cAMPS_AM_level_si_input = 0   [model1_data49__model1_data2]
   t = 0: si_step1 = 1   [model1_data49__model1_data3]
   t = 0: si_step2 = 1   [model1_data49__model1_data3]
   t = 0: si_step3 = 1   [model1_data49__model1_data3]
   t = 0: si_step4 = 1   [model1_data49__model1_data3]
   t = 0: si_step5 = 1   [model1_data49__model1_data3]
   t = 0: si_step6 = 1   [model1_data49__model1_data3]
   t = 0: si_step7 = 1   [model1_data49__model1_data3]
   t = 0: Fsk_level_si_input = 0   [model1_data49__model1_data3]
   t = 0: H89_level_si_input = 0   [model1_data49__model1_data3]
   t = 0: IBMX_level_si_input = 0   [model1_data49__model1_data3]
   t = 0: Rp8_Br_cAMPS_pAB_level_si_input = 0   [model1_data49__model1_data3]
   t = 0: Rp8_pCPT_cAMPS_pAB_level_si_input = 0   [model1_data49__model1_data3]
   t = 0: Rp_cAMPS_pAB_level_si_input = 0   [model1_data49__model1_data3]
   t = 0: Sp8_Br_cAMPS_AM_level_si_input = 0   [model1_data49__model1_data3]
   t = 0: si_step1 = 1   [model1_data49__model1_data4]
   t = 0: si_step2 = 1   [model1_data49__model1_data4]
   t = 0: si_step3 = 1   [model1_data49__model1_data4]
   t = 0: si_step4 = 1   [model1_data49__model1_data4]
   t = 0: si_step5 = 1   [model1_data49__model1_data4]
   t = 0: si_step6 = 1   [model1_data49__model1_data4]
   t = 0: si_step7 = 1   [model1_data49__model1_data4]
   t = 0: Fsk_level_si_input = 0   [model1_data49__model1_data4]
   t = 0: H89_level_si_input = 0   [model1_data49__model1_data4]
   t = 0: IBMX_level_si_input = 0   [model1_data49__model1_data4]
   t = 0: Rp8_Br_cAMPS_pAB_level_si_input = 0   [model1_data49__model1_data4]
   t = 0: Rp8_pCPT_cAMPS_pAB_level_si_input = 0   [model1_data49__model1_data4]
   t = 0: Rp_cAMPS_pAB_level_si_input = 0   [model1_data49__model1_data4]
   t = 0: Sp8_Br_cAMPS_AM_level_si_input = 0   [model1_data49__model1_data4]
   t = 0: si_step1 = 1   [model1_data49__model1_data5]
   t = 0: si_step2 = 1   [model1_data49__model1_data5]
   t = 0: si_step3 = 1   [model1_data49__model1_data5]
   t = 0: si_step4 = 1   [model1_data49__model1_data5]
   t = 0: si_step5 = 1   [model1_data49__model1_data5]
   t = 0: si_step6 = 1   [model1_data49__model1_data5]
   t = 0: si_step7 = 1   [model1_data49__model1_data5]
   t = 0: Fsk_level_si_input = 0   [model1_data49__model1_data5]
   t = 0: H89_level_si_input = 0   [model1_data49__model1_data5]
   t = 0: IBMX_level_si_input = 0   [model1_data49__model1_data5]
   t = 0: Rp8_Br_cAMPS_pAB_level_si_input = 0   [model1_data49__model1_data5]
   t = 0: Rp8_pCPT_cAMPS_pAB_level_si_input = 0   [model1_data49__model1_data5]
   t = 0: Rp_cAMPS_pAB_level_si_input = 0   [model1_data49__model1_data5]
   t = 0: Sp8_Br_cAMPS_AM_level_si_input = 0   [model1_data49__model1_data5]
   t = 0: si_step1 = 1   [model1_data49__model1_data6]
   t = 0: si_step2 = 1   [model1_data49__model1_data6]
   t = 0: si_step3 = 1   [model1_data49__model1_data6]
   t = 0: si_step4 = 1   [model1_data49__model1_data6]
   t = 0: si_step5 = 1   [model1_data49__model1_data6]
   t = 0: si_step6 = 1   [model1_data49__model1_data6]
   t = 0: si_step7 = 1   [model1_data49__model1_data6]
   t = 0: Fsk_level_si_input = 0   [model1_data49__model1_data6]
   t = 0: H89_level_si_input = 0   [model1_data49__model1_data6]
   t = 0: IBMX_level_si_input = 0   [model1_data49__model1_data6]
   t = 0: Rp8_Br_cAMPS_pAB_level_si_input = 0   [model1_data49__model1_data6]
   t = 0: Rp8_pCPT_cAMPS_pAB_level_si_input = 0   [model1_data49__model1_data6]
   t = 0: Rp_cAMPS_pAB_level_si_input = 0   [model1_data49__model1_data6]
   t = 0: Sp8_Br_cAMPS_AM_level_si_input = 0   [model1_data49__model1_data6]
   t = 0: si_step1 = 1   [model1_data49__model1_data7]
   t = 0: si_step2 = 1   [model1_data49__model1_data7]
   t = 0: si_step3 = 1   [model1_data49__model1_data7]
   t = 0: si_step4 = 1   [model1_data49__model1_data7]
   t = 0: si_step5 = 1   [model1_data49__model1_data7]
   t = 0: si_step6 = 1   [model1_data49__model1_data7]
   t = 0: si_step7 = 1   [model1_data49__model1_data7]
   t = 0: Fsk_level_si_input = 0   [model1_data49__model1_data7]
   t = 0: H89_level_si_input = 0   [model1_data49__model1_data7]
   t = 0: IBMX_level_si_input = 0   [model1_data49__model1_data7]
   t = 0: Rp8_Br_cAMPS_pAB_level_si_input = 10   [model1_data49__model1_data7]
   t = 0: Rp8_pCPT_cAMPS_pAB_level_si_input = 0   [model1_data49__model1_data7]
   t = 0: Rp_cAMPS_pAB_level_si_input = 0   [model1_data49__model1_data7]
   t = 0: Sp8_Br_cAMPS_AM_level_si_input = 0   [model1_data49__model1_data7]
   t = 0: si_step1 = 1   [model1_data49__model1_data8]
   t = 0: si_step2 = 1   [model1_data49__model1_data8]
   t = 0: si_step3 = 1   [model1_data49__model1_data8]
   t = 30: si_step4 = 1   [model1_data49__model1_data8]
   t = 0: si_step5 = 1   [model1_data49__model1_data8]
   t = 0: si_step6 = 1   [model1_data49__model1_data8]
   t = 0: si_step7 = 1   [model1_data49__model1_data8]
   t = 0: Fsk_level_si_input = 0   [model1_data49__model1_data8]
   t = 0: H89_level_si_input = 0   [model1_data49__model1_data8]
   t = 0: IBMX_level_si_input = 0   [model1_data49__model1_data8]
   t = 0: Rp8_Br_cAMPS_pAB_level_si_input = 10   [model1_data49__model1_data8]
   t = 0: Rp8_pCPT_cAMPS_pAB_level_si_input = 0   [model1_data49__model1_data8]
   t = 0: Rp_cAMPS_pAB_level_si_input = 0   [model1_data49__model1_data8]
   t = 0: Sp8_Br_cAMPS_AM_level_si_input = 0   [model1_data49__model1_data8]
   t = 0: si_step1 = 1   [model1_data49__model1_data9]
   t = 0: si_step2 = 1   [model1_data49__model1_data9]
   t = 0: si_step3 = 1   [model1_data49__model1_data9]
   t = 45: si_step4 = 1   [model1_data49__model1_data9]
   t = 0: si_step5 = 1   [model1_data49__model1_data9]
   t = 0: si_step6 = 1   [model1_data49__model1_data9]
   t = 0: si_step7 = 1   [model1_data49__model1_data9]
   t = 0: Fsk_level_si_input = 0   [model1_data49__model1_data9]
   t = 0: H89_level_si_input = 0   [model1_data49__model1_data9]
   t = 0: IBMX_level_si_input = 0   [model1_data49__model1_data9]
   t = 0: Rp8_Br_cAMPS_pAB_level_si_input = 10   [model1_data49__model1_data9]
   t = 0: Rp8_pCPT_cAMPS_pAB_level_si_input = 0   [model1_data49__model1_data9]
   t = 0: Rp_cAMPS_pAB_level_si_input = 0   [model1_data49__model1_data9]
   t = 0: Sp8_Br_cAMPS_AM_level_si_input = 0   [model1_data49__model1_data9]
   t = 0: si_step1 = 1   [model1_data49__model1_data10]
   t = 0: si_step2 = 1   [model1_data49__model1_data10]
   t = 0: si_step3 = 1   [model1_data49__model1_data10]
   t = 55: si_step4 = 1   [model1_data49__model1_data10]
   t = 0: si_step5 = 1   [model1_data49__model1_data10]
   t = 0: si_step6 = 1   [model1_data49__model1_data10]
   t = 0: si_step7 = 1   [model1_data49__model1_data10]
   t = 0: Fsk_level_si_input = 0   [model1_data49__model1_data10]
   t = 0: H89_level_si_input = 0   [model1_data49__model1_data10]
   t = 0: IBMX_level_si_input = 0   [model1_data49__model1_data10]
   t = 0: Rp8_Br_cAMPS_pAB_level_si_input = 10   [model1_data49__model1_data10]
   t = 0: Rp8_pCPT_cAMPS_pAB_level_si_input = 0   [model1_data49__model1_data10]
   t = 0: Rp_cAMPS_pAB_level_si_input = 0   [model1_data49__model1_data10]
   t = 0: Sp8_Br_cAMPS_AM_level_si_input = 0   [model1_data49__model1_data10]
   t = 0: si_step1 = 1   [model1_data49__model1_data11]
   t = 0: si_step2 = 1   [model1_data49__model1_data11]
   t = 0: si_step3 = 1   [model1_data49__model1_data11]
   t = 59: si_step4 = 1   [model1_data49__model1_data11]
   t = 0: si_step5 = 1   [model1_data49__model1_data11]
   t = 0: si_step6 = 1   [model1_data49__model1_data11]
   t = 0: si_step7 = 1   [model1_data49__model1_data11]
   t = 0: Fsk_level_si_input = 0   [model1_data49__model1_data11]
   t = 0: H89_level_si_input = 0   [model1_data49__model1_data11]
   t = 0: IBMX_level_si_input = 0   [model1_data49__model1_data11]
   t = 0: Rp8_Br_cAMPS_pAB_level_si_input = 10   [model1_data49__model1_data11]
   t = 0: Rp8_pCPT_cAMPS_pAB_level_si_input = 0   [model1_data49__model1_data11]
   t = 0: Rp_cAMPS_pAB_level_si_input = 0   [model1_data49__model1_data11]
   t = 0: Sp8_Br_cAMPS_AM_level_si_input = 0   [model1_data49__model1_data11]
   t = 0: si_step1 = 1   [model1_data49__model1_data12]
   t = 0: si_step2 = 1   [model1_data49__model1_data12]
   t = 0: si_step3 = 1   [model1_data49__model1_data12]
   t = 60: si_step4 = 1   [model1_data49__model1_data12]
   t = 0: si_step5 = 1   [model1_data49__model1_data12]
   t = 0: si_step6 = 1   [model1_data49__model1_data12]
   t = 0: si_step7 = 1   [model1_data49__model1_data12]
   t = 0: Fsk_level_si_input = 0   [model1_data49__model1_data12]
   t = 0: H89_level_si_input = 0   [model1_data49__model1_data12]
   t = 0: IBMX_level_si_input = 0   [model1_data49__model1_data12]
   t = 0: Rp8_Br_cAMPS_pAB_level_si_input = 10   [model1_data49__model1_data12]
   t = 0: Rp8_pCPT_cAMPS_pAB_level_si_input = 0   [model1_data49__model1_data12]
   t = 0: Rp_cAMPS_pAB_level_si_input = 0   [model1_data49__model1_data12]
   t = 0: Sp8_Br_cAMPS_AM_level_si_input = 0   [model1_data49__model1_data12]
   t = 0: si_step1 = 1   [model1_data49__model1_data13]
   t = 0: si_step2 = 1   [model1_data49__model1_data13]
   t = 0: si_step3 = 1   [model1_data49__model1_data13]
   t = 0: si_step4 = 1   [model1_data49__model1_data13]
   t = 0: si_step5 = 1   [model1_data49__model1_data13]
   t = 0: si_step6 = 1   [model1_data49__model1_data13]
   t = 0: si_step7 = 1   [model1_data49__model1_data13]
   t = 0: Fsk_level_si_input = 0   [model1_data49__model1_data13]
   t = 0: H89_level_si_input = 0   [model1_data49__model1_data13]
   t = 0: IBMX_level_si_input = 0   [model1_data49__model1_data13]
   t = 0: Rp8_Br_cAMPS_pAB_level_si_input = 0   [model1_data49__model1_data13]
   t = 0: Rp8_pCPT_cAMPS_pAB_level_si_input = 10   [model1_data49__model1_data13]
   t = 0: Rp_cAMPS_pAB_level_si_input = 0   [model1_data49__model1_data13]
   t = 0: Sp8_Br_cAMPS_AM_level_si_input = 0   [model1_data49__model1_data13]
   t = 0: si_step1 = 1   [model1_data49__model1_data14]
   t = 0: si_step2 = 1   [model1_data49__model1_data14]
   t = 0: si_step3 = 1   [model1_data49__model1_data14]
   t = 0: si_step4 = 1   [model1_data49__model1_data14]
   t = 30: si_step5 = 1   [model1_data49__model1_data14]
   t = 0: si_step6 = 1   [model1_data49__model1_data14]
   t = 0: si_step7 = 1   [model1_data49__model1_data14]
   t = 0: Fsk_level_si_input = 0   [model1_data49__model1_data14]
   t = 0: H89_level_si_input = 0   [model1_data49__model1_data14]
   t = 0: IBMX_level_si_input = 0   [model1_data49__model1_data14]
   t = 0: Rp8_Br_cAMPS_pAB_level_si_input = 0   [model1_data49__model1_data14]
   t = 0: Rp8_pCPT_cAMPS_pAB_level_si_input = 10   [model1_data49__model1_data14]
   t = 0: Rp_cAMPS_pAB_level_si_input = 0   [model1_data49__model1_data14]
   t = 0: Sp8_Br_cAMPS_AM_level_si_input = 0   [model1_data49__model1_data14]
   t = 0: si_step1 = 1   [model1_data49__model1_data15]
   t = 0: si_step2 = 1   [model1_data49__model1_data15]
   t = 0: si_step3 = 1   [model1_data49__model1_data15]
   t = 0: si_step4 = 1   [model1_data49__model1_data15]
   t = 45: si_step5 = 1   [model1_data49__model1_data15]
   t = 0: si_step6 = 1   [model1_data49__model1_data15]
   t = 0: si_step7 = 1   [model1_data49__model1_data15]
   t = 0: Fsk_level_si_input = 0   [model1_data49__model1_data15]
   t = 0: H89_level_si_input = 0   [model1_data49__model1_data15]
   t = 0: IBMX_level_si_input = 0   [model1_data49__model1_data15]
   t = 0: Rp8_Br_cAMPS_pAB_level_si_input = 0   [model1_data49__model1_data15]
   t = 0: Rp8_pCPT_cAMPS_pAB_level_si_input = 10   [model1_data49__model1_data15]
   t = 0: Rp_cAMPS_pAB_level_si_input = 0   [model1_data49__model1_data15]
   t = 0: Sp8_Br_cAMPS_AM_level_si_input = 0   [model1_data49__model1_data15]
   t = 0: si_step1 = 1   [model1_data49__model1_data16]
   t = 0: si_step2 = 1   [model1_data49__model1_data16]
   t = 0: si_step3 = 1   [model1_data49__model1_data16]
   t = 0: si_step4 = 1   [model1_data49__model1_data16]
   t = 55: si_step5 = 1   [model1_data49__model1_data16]
   t = 0: si_step6 = 1   [model1_data49__model1_data16]
   t = 0: si_step7 = 1   [model1_data49__model1_data16]
   t = 0: Fsk_level_si_input = 0   [model1_data49__model1_data16]
   t = 0: H89_level_si_input = 0   [model1_data49__model1_data16]
   t = 0: IBMX_level_si_input = 0   [model1_data49__model1_data16]
   t = 0: Rp8_Br_cAMPS_pAB_level_si_input = 0   [model1_data49__model1_data16]
   t = 0: Rp8_pCPT_cAMPS_pAB_level_si_input = 10   [model1_data49__model1_data16]
   t = 0: Rp_cAMPS_pAB_level_si_input = 0   [model1_data49__model1_data16]
   t = 0: Sp8_Br_cAMPS_AM_level_si_input = 0   [model1_data49__model1_data16]
   t = 0: si_step1 = 1   [model1_data49__model1_data17]
   t = 0: si_step2 = 1   [model1_data49__model1_data17]
   t = 0: si_step3 = 1   [model1_data49__model1_data17]
   t = 0: si_step4 = 1   [model1_data49__model1_data17]
   t = 59: si_step5 = 1   [model1_data49__model1_data17]
   t = 0: si_step6 = 1   [model1_data49__model1_data17]
   t = 0: si_step7 = 1   [model1_data49__model1_data17]
   t = 0: Fsk_level_si_input = 0   [model1_data49__model1_data17]
   t = 0: H89_level_si_input = 0   [model1_data49__model1_data17]
   t = 0: IBMX_level_si_input = 0   [model1_data49__model1_data17]
   t = 0: Rp8_Br_cAMPS_pAB_level_si_input = 0   [model1_data49__model1_data17]
   t = 0: Rp8_pCPT_cAMPS_pAB_level_si_input = 10   [model1_data49__model1_data17]
   t = 0: Rp_cAMPS_pAB_level_si_input = 0   [model1_data49__model1_data17]
   t = 0: Sp8_Br_cAMPS_AM_level_si_input = 0   [model1_data49__model1_data17]
   t = 0: si_step1 = 1   [model1_data49__model1_data18]
   t = 0: si_step2 = 1   [model1_data49__model1_data18]
   t = 0: si_step3 = 1   [model1_data49__model1_data18]
   t = 0: si_step4 = 1   [model1_data49__model1_data18]
   t = 60: si_step5 = 1   [model1_data49__model1_data18]
   t = 0: si_step6 = 1   [model1_data49__model1_data18]
   t = 0: si_step7 = 1   [model1_data49__model1_data18]
   t = 0: Fsk_level_si_input = 0   [model1_data49__model1_data18]
   t = 0: H89_level_si_input = 0   [model1_data49__model1_data18]
   t = 0: IBMX_level_si_input = 0   [model1_data49__model1_data18]
   t = 0: Rp8_Br_cAMPS_pAB_level_si_input = 0   [model1_data49__model1_data18]
   t = 0: Rp8_pCPT_cAMPS_pAB_level_si_input = 10   [model1_data49__model1_data18]

   ... 1472 more lines, see the download

Settings
--------

Input states
   ``Fsk_level_si_input, H89_level_si_input, IBMX_level_si_input, Rp8_Br_cAMPS_pAB_level_si_input, Rp8_pCPT_cAMPS_pAB_level_si_input, Rp_cAMPS_pAB_level_si_input, Sp8_Br_cAMPS_AM_level_si_input, si_step1, si_step2, si_step3, si_step4, si_step5, si_step6, si_step7``
Start
   at rest (``equilibrate``)
Totals
   one species per conserved total eliminated (``reduce_cq``)
