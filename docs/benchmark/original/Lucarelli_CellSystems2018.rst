:orphan:

Lucarelli_CellSystems2018
=========================

:doc:`Benchmark <../../benchmark>`, PEtab, as published

Reaction network model of TGF-beta-induced SMAD complex formation and target gene expression.

The problem is `Lucarelli_CellSystems2018 <https://github.com/Benchmarking-Initiative/Benchmark-Models-PEtab/tree/master/problems/Lucarelli_CellSystems2018>`__ of the PEtab benchmark collection,
unchanged.

:download:`PEtab problem <../files/original_Lucarelli_CellSystems2018.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("original_Lucarelli_CellSystems2018/problem.yaml")
   res = si.detect(m, reconstruct=True)
   print(res)
   if not res.identifiable:
       print(res.reduce())

Result
------

.. code-block:: text

   Result:  structurally locally identifiable (rank 72 / 72)

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt TGFb = -Rec*Rec_act*TGFb
   d/dt Rec = -Rec*Rec_act*TGFb
   d/dt TGFb_pRec = Rec*Rec_act*TGFb - TGFb_pRec*pRec_degind
   d/dt S2 = -S2*S_phos*TGFb_pRec + S_dephos*pS2
   d/dt S3 = -S3*S_phos*TGFb_pRec + S_dephos*pS3
   d/dt S4 = -2*S4^2*k_244*ppS2 - S4*k_234*ppS2*ppS3 + 2*S_dephosphos*ppS2_S4_S4 + 2*S_dephosphos*ppS2_ppS3_S4
   d/dt pS2 = -S_dephos*pS2 + S_dephosphos*ppS2 + S_dephosphos*ppS2_S4_S4 + S_dephosphos*ppS2_ppS3_S4 + S_dephosphos*ppS2_ppS3_ppS3
   d/dt pS3 = -S_dephos*pS3 + S_dephosphos*ppS2_ppS3_S4 + 2*S_dephosphos*ppS2_ppS3_ppS3 + S_dephosphos*ppS3
   d/dt ppS2 = S2*S_phos*TGFb_pRec - S4^2*k_244*ppS2 - S4*k_234*ppS2*ppS3 - S_dephosphos*ppS2 + S_dephosphos*ppS2_ppS3_S4 + 2*S_dephosphos*ppS2_ppS3_ppS3 - k_233*ppS2*ppS3^2
   d/dt ppS3 = S3*S_phos*TGFb_pRec - S4*k_234*ppS2*ppS3 + S_dephosphos*ppS2_ppS3_S4 + 4*S_dephosphos*ppS2_ppS3_ppS3 - S_dephosphos*ppS3 - 2*k_233*ppS2*ppS3^2
   d/dt ppS2_ppS3_ppS3 = -3*S_dephosphos*ppS2_ppS3_ppS3 + k_233*ppS2*ppS3^2
   d/dt ppS2_ppS3_S4 = S4*k_234*ppS2*ppS3 - 2*S_dephosphos*ppS2_ppS3_S4
   d/dt ppS2_S4_S4 = S4^2*k_244*ppS2 - S_dephosphos*ppS2_S4_S4
   d/dt geneA = -geneA*geneA_turn + (geneA_act1*ppS2_ppS3_S4 + geneA_act2*ppS2_S4_S4 + geneA_turn)/(geneA_inh2*ppS2_S4_S4 + geneA_inh3*ppS2_ppS3_ppS3 + 1)
   d/dt geneB = -geneB*geneB_turn + (geneB_act1*ppS2_ppS3_S4 + geneB_act2*ppS2_S4_S4 + geneB_act3*ppS2_ppS3_ppS3 + geneB_turn)/(geneB_inh2*ppS2_S4_S4 + geneB_inh3*ppS2_ppS3_ppS3 + 1)
   d/dt geneC = -geneC*geneC_turn + (geneC_act1*ppS2_ppS3_S4 + geneC_turn)/(geneC_inh2*ppS2_S4_S4 + geneC_inh3*ppS2_ppS3_ppS3 + 1)
   d/dt geneD = -geneD*geneD_turn + (geneD_act1*ppS2_ppS3_S4 + geneD_act2*ppS2_S4_S4 + geneD_turn)/(geneD_inh2*ppS2_S4_S4 + geneD_inh3*ppS2_ppS3_ppS3 + 1)
   d/dt geneE = -geneE*geneE_turn + (geneE_act2*ppS2_S4_S4 + geneE_act3*ppS2_ppS3_ppS3 + geneE_turn)/(geneE_inh1*ppS2_ppS3_S4 + geneE_inh2*ppS2_S4_S4 + geneE_inh3*ppS2_ppS3_ppS3 + 1)
   d/dt geneF = -geneF*geneF_turn + (geneF_act1*ppS2_ppS3_S4 + geneF_act2*ppS2_S4_S4 + geneF_act3*ppS2_ppS3_ppS3 + geneF_turn)/(geneF_inh1*ppS2_ppS3_S4 + 1)
   d/dt geneG = -geneG*geneG_turn + (geneG_act1*ppS2_ppS3_S4 + geneG_act2*ppS2_S4_S4 + geneG_turn)/(geneG_inh2*ppS2_S4_S4 + geneG_inh3*ppS2_ppS3_ppS3 + 1)
   d/dt geneH = -geneH*geneH_turn + (geneH_act2*ppS2_S4_S4 + geneH_act3*ppS2_ppS3_ppS3 + geneH_turn)/(geneH_inh1*ppS2_ppS3_S4 + geneH_inh2*ppS2_S4_S4 + geneH_inh3*ppS2_ppS3_ppS3 + 1)
   d/dt geneI = -geneI*geneI_turn + (geneI_act1*ppS2_ppS3_S4 + geneI_turn)/(geneI_inh2*ppS2_S4_S4 + geneI_inh3*ppS2_ppS3_ppS3 + 1)
   d/dt geneJ = -geneJ*geneJ_turn + geneJ_turn/(geneJ_inh1*ppS2_ppS3_S4 + geneJ_inh2*ppS2_S4_S4 + geneJ_inh3*ppS2_ppS3_ppS3 + 1)
   d/dt geneK = -geneK*geneK_turn + (geneK_act1*ppS2_ppS3_S4 + geneK_act2*ppS2_S4_S4 + geneK_turn)/(geneK_inh2*ppS2_S4_S4 + geneK_inh3*ppS2_ppS3_ppS3 + 1)
   d/dt geneL = -geneL*geneL_turn + (geneL_act2*ppS2_S4_S4 + geneL_turn)/(geneL_inh1*ppS2_ppS3_S4 + geneL_inh2*ppS2_S4_S4 + geneL_inh3*ppS2_ppS3_ppS3 + 1)

Observables
-----------

.. code-block:: text

   [model1_data1, model1_data2]
   S2IP_tS2_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = (100*S2 + 100*pS2 + 100*ppS2 + 100*ppS2_S4_S4 + 100*ppS2_ppS3_S4 + 100*ppS2_ppS3_ppS3)/(S2 + pS2 + ppS2 + 3*ppS2_S4_S4 + 3*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3)
   S2IP_tS3_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = (100*ppS2_ppS3_S4 + 200*ppS2_ppS3_ppS3)/(S2 + pS2 + ppS2 + 3*ppS2_S4_S4 + 3*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3)
   S2IP_tS4_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = (200*ppS2_S4_S4 + 100*ppS2_ppS3_S4)/(S2 + pS2 + ppS2 + 3*ppS2_S4_S4 + 3*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3)
   S3IP_tS2_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = (100*ppS2_ppS3_S4 + 100*ppS2_ppS3_ppS3)/(S3 + pS3 + 3*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3 + ppS3)
   S3IP_tS3_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = (100*S3 + 100*pS3 + 100*ppS2_ppS3_S4 + 200*ppS2_ppS3_ppS3 + 100*ppS3)/(S3 + pS3 + 3*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3 + ppS3)
   S3IP_tS4_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = 100*ppS2_ppS3_S4/(S3 + pS3 + 3*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3 + ppS3)
   S4IP_tS2_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = (100*ppS2_S4_S4 + 100*ppS2_ppS3_S4)/(S4 + 3*ppS2_S4_S4 + 3*ppS2_ppS3_S4)
   S4IP_tS3_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = 100*ppS2_ppS3_S4/(S4 + 3*ppS2_S4_S4 + 3*ppS2_ppS3_S4)
   S4IP_tS4_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = (100*S4 + 200*ppS2_S4_S4 + 100*ppS2_ppS3_S4)/(S4 + 3*ppS2_S4_S4 + 3*ppS2_ppS3_S4)
   S23IP_tS2_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = (100*S2 + 100*pS2 + 100*ppS2 + 100*ppS2_S4_S4 + 100*ppS2_ppS3_S4 + 100*ppS2_ppS3_ppS3)/(S2 + S3 + pS2 + pS3 + ppS2 + 3*ppS2_S4_S4 + 4*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3 + ppS3)
   S23IP_tS3_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = (100*S3 + 100*pS3 + 100*ppS2_ppS3_S4 + 200*ppS2_ppS3_ppS3 + 100*ppS3)/(S2 + S3 + pS2 + pS3 + ppS2 + 3*ppS2_S4_S4 + 4*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3 + ppS3)
   S23IP_tS4_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = (200*ppS2_S4_S4 + 200*ppS2_ppS3_S4)/(S2 + S3 + pS2 + pS3 + ppS2 + 3*ppS2_S4_S4 + 4*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3 + ppS3)
   S2IP_S2_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = 100*S2/(S2 + pS2 + ppS2 + ppS2_S4_S4 + ppS2_ppS3_S4 + ppS2_ppS3_ppS3)
   S2IP_pS2_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = 100*pS2/(S2 + pS2 + ppS2 + ppS2_S4_S4 + ppS2_ppS3_S4 + ppS2_ppS3_ppS3)
   S2IP_ppS2_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = (100*ppS2 + 100*ppS2_S4_S4 + 100*ppS2_ppS3_S4 + 100*ppS2_ppS3_ppS3)/(S2 + pS2 + ppS2 + ppS2_S4_S4 + ppS2_ppS3_S4 + ppS2_ppS3_ppS3)
   S23IP_S2_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = 100*S2/(S2 + pS2 + ppS2 + ppS2_S4_S4 + ppS2_ppS3_S4 + ppS2_ppS3_ppS3)
   S23IP_pS2_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = 100*pS2/(S2 + pS2 + ppS2 + ppS2_S4_S4 + ppS2_ppS3_S4 + ppS2_ppS3_ppS3)
   S23IP_ppS2_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = (100*ppS2 + 100*ppS2_S4_S4 + 100*ppS2_ppS3_S4 + 100*ppS2_ppS3_ppS3)/(S2 + pS2 + ppS2 + ppS2_S4_S4 + ppS2_ppS3_S4 + ppS2_ppS3_ppS3)
   S3IP_S3_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = 100*S3/(S3 + pS3 + ppS2_ppS3_S4 + 2*ppS2_ppS3_ppS3 + ppS3)
   S3IP_pS3_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = 100*pS3/(S3 + pS3 + ppS2_ppS3_S4 + 2*ppS2_ppS3_ppS3 + ppS3)
   S3IP_ppS3_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = (100*ppS2_ppS3_S4 + 200*ppS2_ppS3_ppS3 + 100*ppS3)/(S3 + pS3 + ppS2_ppS3_S4 + 2*ppS2_ppS3_ppS3 + ppS3)
   S23IP_S3_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = 100*S3/(S3 + pS3 + ppS2_ppS3_S4 + 2*ppS2_ppS3_ppS3 + ppS3)
   S23IP_pS3_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = 100*pS3/(S3 + pS3 + ppS2_ppS3_S4 + 2*ppS2_ppS3_ppS3 + ppS3)
   S23IP_ppS3_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = (100*ppS2_ppS3_S4 + 200*ppS2_ppS3_ppS3 + 100*ppS3)/(S3 + pS3 + ppS2_ppS3_S4 + 2*ppS2_ppS3_ppS3 + ppS3)

   [model1_data3]
   S2IP_tS2_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = (100*S2 + 100*pS2 + 100*ppS2 + 100*ppS2_S4_S4 + 100*ppS2_ppS3_S4 + 100*ppS2_ppS3_ppS3)/(S2 + pS2 + ppS2 + 3*ppS2_S4_S4 + 3*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3)
   S2IP_tS3_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = (100*ppS2_ppS3_S4 + 200*ppS2_ppS3_ppS3)/(S2 + pS2 + ppS2 + 3*ppS2_S4_S4 + 3*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3)
   S2IP_tS4_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = (200*ppS2_S4_S4 + 100*ppS2_ppS3_S4)/(S2 + pS2 + ppS2 + 3*ppS2_S4_S4 + 3*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3)
   S3IP_tS2_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = (100*ppS2_ppS3_S4 + 100*ppS2_ppS3_ppS3)/(S3 + pS3 + 3*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3 + ppS3)
   S3IP_tS3_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = (100*S3 + 100*pS3 + 100*ppS2_ppS3_S4 + 200*ppS2_ppS3_ppS3 + 100*ppS3)/(S3 + pS3 + 3*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3 + ppS3)
   S3IP_tS4_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = 100*ppS2_ppS3_S4/(S3 + pS3 + 3*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3 + ppS3)
   S4IP_tS2_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = (100*ppS2_S4_S4 + 100*ppS2_ppS3_S4)/(S4 + 3*ppS2_S4_S4 + 3*ppS2_ppS3_S4)
   S4IP_tS3_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = 100*ppS2_ppS3_S4/(S4 + 3*ppS2_S4_S4 + 3*ppS2_ppS3_S4)
   S4IP_tS4_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = (100*S4 + 200*ppS2_S4_S4 + 100*ppS2_ppS3_S4)/(S4 + 3*ppS2_S4_S4 + 3*ppS2_ppS3_S4)
   S23IP_tS2_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = (100*S2 + 100*pS2 + 100*ppS2 + 100*ppS2_S4_S4 + 100*ppS2_ppS3_S4 + 100*ppS2_ppS3_ppS3)/(S2 + S3 + pS2 + pS3 + ppS2 + 3*ppS2_S4_S4 + 4*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3 + ppS3)
   S23IP_tS3_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = (100*S3 + 100*pS3 + 100*ppS2_ppS3_S4 + 200*ppS2_ppS3_ppS3 + 100*ppS3)/(S2 + S3 + pS2 + pS3 + ppS2 + 3*ppS2_S4_S4 + 4*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3 + ppS3)
   S23IP_tS4_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = (200*ppS2_S4_S4 + 200*ppS2_ppS3_S4)/(S2 + S3 + pS2 + pS3 + ppS2 + 3*ppS2_S4_S4 + 4*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3 + ppS3)
   S2IP_S2_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = 100*S2/(S2 + pS2 + ppS2 + ppS2_S4_S4 + ppS2_ppS3_S4 + ppS2_ppS3_ppS3)
   S2IP_pS2_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = 100*pS2/(S2 + pS2 + ppS2 + ppS2_S4_S4 + ppS2_ppS3_S4 + ppS2_ppS3_ppS3)
   S2IP_ppS2_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = (100*ppS2 + 100*ppS2_S4_S4 + 100*ppS2_ppS3_S4 + 100*ppS2_ppS3_ppS3)/(S2 + pS2 + ppS2 + ppS2_S4_S4 + ppS2_ppS3_S4 + ppS2_ppS3_ppS3)
   S3IP_S2_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = 0
   S3IP_pS2_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = 0
   S3IP_ppS2_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = 100
   S23IP_S2_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = 100*S2/(S2 + pS2 + ppS2 + ppS2_S4_S4 + ppS2_ppS3_S4 + ppS2_ppS3_ppS3)
   S23IP_pS2_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = 100*pS2/(S2 + pS2 + ppS2 + ppS2_S4_S4 + ppS2_ppS3_S4 + ppS2_ppS3_ppS3)
   S23IP_ppS2_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = (100*ppS2 + 100*ppS2_S4_S4 + 100*ppS2_ppS3_S4 + 100*ppS2_ppS3_ppS3)/(S2 + pS2 + ppS2 + ppS2_S4_S4 + ppS2_ppS3_S4 + ppS2_ppS3_ppS3)
   S2IP_S3_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = 0
   S2IP_pS3_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = 0
   S2IP_ppS3_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = 100
   S3IP_S3_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = 100*S3/(S3 + pS3 + ppS2_ppS3_S4 + 2*ppS2_ppS3_ppS3 + ppS3)
   S3IP_pS3_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = 100*pS3/(S3 + pS3 + ppS2_ppS3_S4 + 2*ppS2_ppS3_ppS3 + ppS3)
   S3IP_ppS3_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = (100*ppS2_ppS3_S4 + 200*ppS2_ppS3_ppS3 + 100*ppS3)/(S3 + pS3 + ppS2_ppS3_S4 + 2*ppS2_ppS3_ppS3 + ppS3)
   S23IP_S3_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = 100*S3/(S3 + pS3 + ppS2_ppS3_S4 + 2*ppS2_ppS3_ppS3 + ppS3)
   S23IP_pS3_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = 100*pS3/(S3 + pS3 + ppS2_ppS3_S4 + 2*ppS2_ppS3_ppS3 + ppS3)
   S23IP_ppS3_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2 = (100*ppS2_ppS3_S4 + 200*ppS2_ppS3_ppS3 + 100*ppS3)/(S3 + pS3 + ppS2_ppS3_S4 + 2*ppS2_ppS3_ppS3 + ppS3)

   [model1_data4]
   S23IP_S2_MSPL2_PL_hepa16_pS2_pS3_time_course_nExpID5 = 100*S2/(S2 + pS2 + ppS2 + ppS2_S4_S4 + ppS2_ppS3_S4 + ppS2_ppS3_ppS3)
   S23IP_pS2_MSPL2_PL_hepa16_pS2_pS3_time_course_nExpID5 = 100*pS2/(S2 + pS2 + ppS2 + ppS2_S4_S4 + ppS2_ppS3_S4 + ppS2_ppS3_ppS3)
   S23IP_ppS2_MSPL2_PL_hepa16_pS2_pS3_time_course_nExpID5 = (100*ppS2 + 100*ppS2_S4_S4 + 100*ppS2_ppS3_S4 + 100*ppS2_ppS3_ppS3)/(S2 + pS2 + ppS2 + ppS2_S4_S4 + ppS2_ppS3_S4 + ppS2_ppS3_ppS3)
   S23IP_S3_MSPL2_PL_hepa16_pS2_pS3_time_course_nExpID5 = 100*S3/(S3 + pS3 + ppS2_ppS3_S4 + 2*ppS2_ppS3_ppS3 + ppS3)
   S23IP_pS3_MSPL2_PL_hepa16_pS2_pS3_time_course_nExpID5 = 100*pS3/(S3 + pS3 + ppS2_ppS3_S4 + 2*ppS2_ppS3_ppS3 + ppS3)
   S23IP_ppS3_MSPL2_PL_hepa16_pS2_pS3_time_course_nExpID5 = (100*ppS2_ppS3_S4 + 200*ppS2_ppS3_ppS3 + 100*ppS3)/(S3 + pS3 + ppS2_ppS3_S4 + 2*ppS2_ppS3_ppS3 + ppS3)

   [model1_data5]
   S23IP_tS2_MSPL2_PL_PN_molecules_per_cell_hepa16_nExpID1 = S2 + pS2 + ppS2 + ppS2_S4_S4 + ppS2_ppS3_S4 + ppS2_ppS3_ppS3
   S4IP_tS4_MSPL2_PL_PN_molecules_per_cell_hepa16_nExpID1 = S4 + 2*ppS2_S4_S4 + ppS2_ppS3_S4

   [model1_data6]
   S23IP_tS2_MSPL2_PL_PN_molecules_per_cell_hepa16_ratios_nExpID10 = (100*S2 + 100*pS2 + 100*ppS2 + 100*ppS2_S4_S4 + 100*ppS2_ppS3_S4 + 100*ppS2_ppS3_ppS3)/(S2 + S3 + pS2 + pS3 + ppS2 + ppS2_S4_S4 + 2*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3 + ppS3)
   S23IP_tS3_MSPL2_PL_PN_molecules_per_cell_hepa16_ratios_nExpID10 = (100*S3 + 100*pS3 + 100*ppS2_ppS3_S4 + 200*ppS2_ppS3_ppS3 + 100*ppS3)/(S2 + S3 + pS2 + pS3 + ppS2 + ppS2_S4_S4 + 2*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3 + ppS3)

   [model1_data7]
   TGFbR_PL_PN_TGFbR_hepa16_nExpID11 = Rec + TGFb_pRec

   [model1_data8, model1_data9, model1_data10, model1_data11, model1_data12, model1_data13, model1_data14, model1_data15]
   Ski_gene_expression_OE_nExpID100 = geneA + 1/1000000
   Skil_gene_expression_OE_nExpID100 = geneB + 1/1000000
   Dnmt3a_gene_expression_OE_nExpID100 = geneC + 1/1000000
   Sox4_gene_expression_OE_nExpID100 = geneD + 1/1000000
   Jun_gene_expression_OE_nExpID100 = geneE + 1/1000000
   Smad7_gene_expression_OE_nExpID100 = geneF + 1/1000000
   Klf10_gene_expression_OE_nExpID100 = geneG + 1/1000000
   Bmp4_gene_expression_OE_nExpID100 = geneH + 1/1000000
   Cxcl15_gene_expression_OE_nExpID100 = geneI + 1/1000000
   Dusp5_gene_expression_OE_nExpID100 = geneJ + 1/1000000
   Tgfa_gene_expression_OE_nExpID100 = geneK + 1/1000000
   Pdk4_gene_expression_OE_nExpID100 = geneL + 1/1000000

   [model1_data16]
   S2IP_tS2_MSPL2_complexes_all_hepa16_time_course_nExpID6 = (100*S2 + 100*pS2 + 100*ppS2 + 100*ppS2_S4_S4 + 100*ppS2_ppS3_S4 + 100*ppS2_ppS3_ppS3)/(S2 + pS2 + ppS2 + 3*ppS2_S4_S4 + 3*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3)
   S2IP_tS3_MSPL2_complexes_all_hepa16_time_course_nExpID6 = (100*ppS2_ppS3_S4 + 200*ppS2_ppS3_ppS3)/(S2 + pS2 + ppS2 + 3*ppS2_S4_S4 + 3*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3)
   S2IP_tS4_MSPL2_complexes_all_hepa16_time_course_nExpID6 = (200*ppS2_S4_S4 + 100*ppS2_ppS3_S4)/(S2 + pS2 + ppS2 + 3*ppS2_S4_S4 + 3*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3)
   S3IP_tS2_MSPL2_complexes_all_hepa16_time_course_nExpID6 = (100*ppS2_ppS3_S4 + 100*ppS2_ppS3_ppS3)/(S3 + pS3 + 3*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3 + ppS3)
   S3IP_tS3_MSPL2_complexes_all_hepa16_time_course_nExpID6 = (100*S3 + 100*pS3 + 100*ppS2_ppS3_S4 + 200*ppS2_ppS3_ppS3 + 100*ppS3)/(S3 + pS3 + 3*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3 + ppS3)
   S3IP_tS4_MSPL2_complexes_all_hepa16_time_course_nExpID6 = 100*ppS2_ppS3_S4/(S3 + pS3 + 3*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3 + ppS3)
   S4IP_tS2_MSPL2_complexes_all_hepa16_time_course_nExpID6 = (100*ppS2_S4_S4 + 100*ppS2_ppS3_S4)/(S4 + 3*ppS2_S4_S4 + 3*ppS2_ppS3_S4)
   S4IP_tS3_MSPL2_complexes_all_hepa16_time_course_nExpID6 = 100*ppS2_ppS3_S4/(S4 + 3*ppS2_S4_S4 + 3*ppS2_ppS3_S4)
   S4IP_tS4_MSPL2_complexes_all_hepa16_time_course_nExpID6 = (100*S4 + 200*ppS2_S4_S4 + 100*ppS2_ppS3_S4)/(S4 + 3*ppS2_S4_S4 + 3*ppS2_ppS3_S4)
   S2IP_S2_MSPL2_complexes_all_hepa16_time_course_nExpID6 = 100*S2/(S2 + pS2 + ppS2 + ppS2_S4_S4 + ppS2_ppS3_S4 + ppS2_ppS3_ppS3)
   S2IP_pS2_MSPL2_complexes_all_hepa16_time_course_nExpID6 = 100*pS2/(S2 + pS2 + ppS2 + ppS2_S4_S4 + ppS2_ppS3_S4 + ppS2_ppS3_ppS3)
   S2IP_ppS2_MSPL2_complexes_all_hepa16_time_course_nExpID6 = (100*ppS2 + 100*ppS2_S4_S4 + 100*ppS2_ppS3_S4 + 100*ppS2_ppS3_ppS3)/(S2 + pS2 + ppS2 + ppS2_S4_S4 + ppS2_ppS3_S4 + ppS2_ppS3_ppS3)

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   Rec = init_Rec
   TGFb_pRec = 0
   pS2 = 0
   pS3 = 0
   ppS2 = 0
   ppS3 = 0
   ppS2_ppS3_ppS3 = 0
   ppS2_ppS3_S4 = 0
   ppS2_S4_S4 = 0
   geneA = 1
   geneB = 1
   geneC = 1
   geneD = 1
   geneE = 1
   geneF = 1
   geneG = 1
   geneH = 1
   geneI = 1
   geneJ = 1
   geneK = 1
   geneL = 1

   [model1_data1, model1_data5, model1_data7]
   TGFb = 0
   S2 = S2tot
   S3 = S3tot
   S4 = S4tot

   [model1_data2]
   TGFb = 1/10
   S2 = S2tot
   S3 = S3tot
   S4 = S4tot

   [model1_data3, model1_data4, model1_data6]
   TGFb = 1
   S2 = S2tot
   S3 = S3tot
   S4 = S4tot

   [model1_data8]
   TGFb = 0
   S2 = 7117/50
   S3 = 7117/500
   S4 = 20841/100

   [model1_data9]
   TGFb = 0
   S2 = 7117/50
   S3 = 7117/500
   S4 = 6947/100

   [model1_data10]
   TGFb = 0
   S2 = 7117/50
   S3 = 28468/125
   S4 = 6947/100

   [model1_data11]
   TGFb = 0
   S2 = 7117/25
   S3 = 7117/500
   S4 = 6947/100

   [model1_data12]
   TGFb = 1
   S2 = 7117/50
   S3 = 7117/500
   S4 = 20841/100

   [model1_data13]
   TGFb = 1
   S2 = 7117/50
   S3 = 7117/500
   S4 = 6947/100

   [model1_data14]
   TGFb = 1
   S2 = 7117/50
   S3 = 28468/125
   S4 = 6947/100

   [model1_data15]
   TGFb = 1
   S2 = 7117/25
   S3 = 7117/500
   S4 = 6947/100

   [model1_data16]
   TGFb = 1
   S2 = 7117/50
   S3 = S3tot
   S4 = 6947/100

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
