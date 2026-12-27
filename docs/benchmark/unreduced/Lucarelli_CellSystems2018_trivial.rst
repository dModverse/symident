:orphan:

Lucarelli_CellSystems2018_trivial
=================================

:doc:`Benchmark <../../benchmark>`, PEtab, before reduction

Reaction network model of TGF-beta-induced SMAD complex formation and target gene expression.

:download:`PEtab problem <../files/unreduced_Lucarelli_CellSystems2018_trivial.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("unreduced_Lucarelli_CellSystems2018_trivial/Lucarelli_CellSystems2018_trivial.yaml")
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
   * - init\_S2, init\_S3, init\_S4
     - S2tot, S3tot, S4tot
     - renamed after the states
   * - k\_223, k\_224, k\_334, k\_344, k\_on\_u, kdiss\_SS, khomo2, khomo3, khomo4
     - fixed at 0
     - estimated
   * - geneA\_act3, geneA\_inh1, geneB\_inh1, geneC\_act2, geneC\_act3, geneC\_inh1, geneD\_act3, geneD\_inh1, geneE\_act1, geneF\_inh2, geneF\_inh3, geneG\_act3, geneG\_inh1, geneH\_act1, geneI\_act2, geneI\_act3, geneI\_inh1, geneJ\_act1, geneJ\_act2, geneJ\_act3, geneK\_act3, geneK\_inh1, geneL\_act1, geneL\_act3
     - fixed at 0 in the reduced model
     - estimated

Result
------

.. code-block:: text

   Result:  structurally locally identifiable (rank 105 / 105)

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt TGFb = -Rec*Rec_act*TGFb
   d/dt Rec = -Rec*Rec_act*TGFb
   d/dt TGFb_pRec = Rec*Rec_act*TGFb - TGFb_pRec*pRec_degind
   d/dt S2 = -S2*S4^2*k_on_u - S2*S_phos*TGFb_pRec + S2_S4_S4*kdiss_SS + S_dephos*pS2
   d/dt S4 = -2*S2*S4^2*k_on_u + 2*S2_S4_S4*kdiss_SS - 3*S4^3*khomo4 - 2*S4^2*k_244*ppS2 - 2*S4^2*k_344*ppS3 - S4*k_224*ppS2^2 - S4*k_234*ppS2*ppS3 - S4*k_334*ppS3^2 + 3*S4_S4_S4*kdiss_SS + 2*S_dephosphos*ppS2_S4_S4 + 2*S_dephosphos*ppS2_ppS2_S4 + 2*S_dephosphos*ppS2_ppS3_S4 + 2*S_dephosphos*ppS3_S4_S4 + 2*S_dephosphos*ppS3_ppS3_S4
   d/dt S2_S4_S4 = S2*S4^2*k_on_u - S2_S4_S4*kdiss_SS
   d/dt ppS2 = S2*S_phos*TGFb_pRec - S4^2*k_244*ppS2 - 2*S4*k_224*ppS2^2 - S4*k_234*ppS2*ppS3 - S_dephosphos*ppS2 + 2*S_dephosphos*ppS2_ppS2_S4 + 6*S_dephosphos*ppS2_ppS2_ppS2 + 4*S_dephosphos*ppS2_ppS2_ppS3 + S_dephosphos*ppS2_ppS3_S4 + 2*S_dephosphos*ppS2_ppS3_ppS3 - 2*k_223*ppS2^2*ppS3 - k_233*ppS2*ppS3^2 - 3*khomo2*ppS2^3
   d/dt ppS2_ppS2_ppS2 = -3*S_dephosphos*ppS2_ppS2_ppS2 + khomo2*ppS2^3
   d/dt pS2 = -S_dephos*pS2 + S_dephosphos*ppS2 + S_dephosphos*ppS2_S4_S4 + 2*S_dephosphos*ppS2_ppS2_S4 + 3*S_dephosphos*ppS2_ppS2_ppS2 + 2*S_dephosphos*ppS2_ppS2_ppS3 + S_dephosphos*ppS2_ppS3_S4 + S_dephosphos*ppS2_ppS3_ppS3
   d/dt ppS3 = S3*S_phos*TGFb_pRec - S4^2*k_344*ppS3 - S4*k_234*ppS2*ppS3 - 2*S4*k_334*ppS3^2 + 2*S_dephosphos*ppS2_ppS2_ppS3 + S_dephosphos*ppS2_ppS3_S4 + 4*S_dephosphos*ppS2_ppS3_ppS3 - S_dephosphos*ppS3 + 2*S_dephosphos*ppS3_ppS3_S4 + 6*S_dephosphos*ppS3_ppS3_ppS3 - k_223*ppS2^2*ppS3 - 2*k_233*ppS2*ppS3^2 - 3*khomo3*ppS3^3
   d/dt ppS3_ppS3_ppS3 = -3*S_dephosphos*ppS3_ppS3_ppS3 + khomo3*ppS3^3
   d/dt pS3 = -S_dephos*pS3 + S_dephosphos*ppS2_ppS2_ppS3 + S_dephosphos*ppS2_ppS3_S4 + 2*S_dephosphos*ppS2_ppS3_ppS3 + S_dephosphos*ppS3 + S_dephosphos*ppS3_S4_S4 + 2*S_dephosphos*ppS3_ppS3_S4 + 3*S_dephosphos*ppS3_ppS3_ppS3
   d/dt S4_S4_S4 = S4^3*khomo4 - S4_S4_S4*kdiss_SS
   d/dt S3 = -S3*S_phos*TGFb_pRec + S_dephos*pS3
   d/dt ppS2_ppS2_ppS3 = -3*S_dephosphos*ppS2_ppS2_ppS3 + k_223*ppS2^2*ppS3
   d/dt ppS2_ppS2_S4 = S4*k_224*ppS2^2 - 2*S_dephosphos*ppS2_ppS2_S4
   d/dt ppS2_ppS3_ppS3 = -3*S_dephosphos*ppS2_ppS3_ppS3 + k_233*ppS2*ppS3^2
   d/dt ppS3_ppS3_S4 = S4*k_334*ppS3^2 - 2*S_dephosphos*ppS3_ppS3_S4
   d/dt ppS2_S4_S4 = S4^2*k_244*ppS2 - S_dephosphos*ppS2_S4_S4
   d/dt ppS3_S4_S4 = S4^2*k_344*ppS3 - S_dephosphos*ppS3_S4_S4
   d/dt ppS2_ppS3_S4 = S4*k_234*ppS2*ppS3 - 2*S_dephosphos*ppS2_ppS3_S4
   d/dt geneA = -geneA*geneA_turn + (geneA_act1*ppS2_ppS3_S4 + geneA_act2*ppS2_S4_S4 + geneA_act3*ppS2_ppS3_ppS3 + geneA_turn)/(geneA_inh1*ppS2_ppS3_S4 + geneA_inh2*ppS2_S4_S4 + geneA_inh3*ppS2_ppS3_ppS3 + 1)
   d/dt geneB = -geneB*geneB_turn + (geneB_act1*ppS2_ppS3_S4 + geneB_act2*ppS2_S4_S4 + geneB_act3*ppS2_ppS3_ppS3 + geneB_turn)/(geneB_inh1*ppS2_ppS3_S4 + geneB_inh2*ppS2_S4_S4 + geneB_inh3*ppS2_ppS3_ppS3 + 1)
   d/dt geneC = -geneC*geneC_turn + (geneC_act1*ppS2_ppS3_S4 + geneC_act2*ppS2_S4_S4 + geneC_act3*ppS2_ppS3_ppS3 + geneC_turn)/(geneC_inh1*ppS2_ppS3_S4 + geneC_inh2*ppS2_S4_S4 + geneC_inh3*ppS2_ppS3_ppS3 + 1)
   d/dt geneD = -geneD*geneD_turn + (geneD_act1*ppS2_ppS3_S4 + geneD_act2*ppS2_S4_S4 + geneD_act3*ppS2_ppS3_ppS3 + geneD_turn)/(geneD_inh1*ppS2_ppS3_S4 + geneD_inh2*ppS2_S4_S4 + geneD_inh3*ppS2_ppS3_ppS3 + 1)
   d/dt geneE = -geneE*geneE_turn + (geneE_act1*ppS2_ppS3_S4 + geneE_act2*ppS2_S4_S4 + geneE_act3*ppS2_ppS3_ppS3 + geneE_turn)/(geneE_inh1*ppS2_ppS3_S4 + geneE_inh2*ppS2_S4_S4 + geneE_inh3*ppS2_ppS3_ppS3 + 1)
   d/dt geneF = -geneF*geneF_turn + (geneF_act1*ppS2_ppS3_S4 + geneF_act2*ppS2_S4_S4 + geneF_act3*ppS2_ppS3_ppS3 + geneF_turn)/(geneF_inh1*ppS2_ppS3_S4 + geneF_inh2*ppS2_S4_S4 + geneF_inh3*ppS2_ppS3_ppS3 + 1)
   d/dt geneG = -geneG*geneG_turn + (geneG_act1*ppS2_ppS3_S4 + geneG_act2*ppS2_S4_S4 + geneG_act3*ppS2_ppS3_ppS3 + geneG_turn)/(geneG_inh1*ppS2_ppS3_S4 + geneG_inh2*ppS2_S4_S4 + geneG_inh3*ppS2_ppS3_ppS3 + 1)
   d/dt geneH = -geneH*geneH_turn + (geneH_act1*ppS2_ppS3_S4 + geneH_act2*ppS2_S4_S4 + geneH_act3*ppS2_ppS3_ppS3 + geneH_turn)/(geneH_inh1*ppS2_ppS3_S4 + geneH_inh2*ppS2_S4_S4 + geneH_inh3*ppS2_ppS3_ppS3 + 1)
   d/dt geneI = -geneI*geneI_turn + (geneI_act1*ppS2_ppS3_S4 + geneI_act2*ppS2_S4_S4 + geneI_act3*ppS2_ppS3_ppS3 + geneI_turn)/(geneI_inh1*ppS2_ppS3_S4 + geneI_inh2*ppS2_S4_S4 + geneI_inh3*ppS2_ppS3_ppS3 + 1)
   d/dt geneJ = -geneJ*geneJ_turn + (geneJ_act1*ppS2_ppS3_S4 + geneJ_act2*ppS2_S4_S4 + geneJ_act3*ppS2_ppS3_ppS3 + geneJ_turn)/(geneJ_inh1*ppS2_ppS3_S4 + geneJ_inh2*ppS2_S4_S4 + geneJ_inh3*ppS2_ppS3_ppS3 + 1)
   d/dt geneK = -geneK*geneK_turn + (geneK_act1*ppS2_ppS3_S4 + geneK_act2*ppS2_S4_S4 + geneK_act3*ppS2_ppS3_ppS3 + geneK_turn)/(geneK_inh1*ppS2_ppS3_S4 + geneK_inh2*ppS2_S4_S4 + geneK_inh3*ppS2_ppS3_ppS3 + 1)
   d/dt geneL = -geneL*geneL_turn + (geneL_act1*ppS2_ppS3_S4 + geneL_act2*ppS2_S4_S4 + geneL_act3*ppS2_ppS3_ppS3 + geneL_turn)/(geneL_inh1*ppS2_ppS3_S4 + geneL_inh2*ppS2_S4_S4 + geneL_inh3*ppS2_ppS3_ppS3 + 1)

Observables
-----------

.. code-block:: text

   [model1_data1, model1_data2]
   S2IP_tS2 = (100*S2 + 100*S2_S4_S4 + 100*pS2 + 100*ppS2 + 100*ppS2_S4_S4 + 200*ppS2_ppS2_S4 + 300*ppS2_ppS2_ppS2 + 200*ppS2_ppS2_ppS3 + 100*ppS2_ppS3_S4 + 100*ppS2_ppS3_ppS3)/(S2 + 3*S2_S4_S4 + pS2 + ppS2 + 3*ppS2_S4_S4 + 3*ppS2_ppS2_S4 + 3*ppS2_ppS2_ppS2 + 3*ppS2_ppS2_ppS3 + 3*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3)
   S2IP_tS3 = (100*ppS2_ppS2_ppS3 + 100*ppS2_ppS3_S4 + 200*ppS2_ppS3_ppS3)/(S2 + 3*S2_S4_S4 + pS2 + ppS2 + 3*ppS2_S4_S4 + 3*ppS2_ppS2_S4 + 3*ppS2_ppS2_ppS2 + 3*ppS2_ppS2_ppS3 + 3*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3)
   S2IP_tS4 = (200*S2_S4_S4 + 200*ppS2_S4_S4 + 100*ppS2_ppS2_S4 + 100*ppS2_ppS3_S4)/(S2 + 3*S2_S4_S4 + pS2 + ppS2 + 3*ppS2_S4_S4 + 3*ppS2_ppS2_S4 + 3*ppS2_ppS2_ppS2 + 3*ppS2_ppS2_ppS3 + 3*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3)
   S3IP_tS2 = (200*ppS2_ppS2_ppS3 + 100*ppS2_ppS3_S4 + 100*ppS2_ppS3_ppS3)/(S3 + pS3 + 3*ppS2_ppS2_ppS3 + 3*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3 + ppS3 + 3*ppS3_S4_S4 + 3*ppS3_ppS3_S4 + 3*ppS3_ppS3_ppS3)
   S3IP_tS3 = (100*S3 + 100*pS3 + 100*ppS2_ppS2_ppS3 + 100*ppS2_ppS3_S4 + 200*ppS2_ppS3_ppS3 + 100*ppS3 + 100*ppS3_S4_S4 + 200*ppS3_ppS3_S4 + 300*ppS3_ppS3_ppS3)/(S3 + pS3 + 3*ppS2_ppS2_ppS3 + 3*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3 + ppS3 + 3*ppS3_S4_S4 + 3*ppS3_ppS3_S4 + 3*ppS3_ppS3_ppS3)
   S3IP_tS4 = (100*ppS2_ppS3_S4 + 200*ppS3_S4_S4 + 100*ppS3_ppS3_S4)/(S3 + pS3 + 3*ppS2_ppS2_ppS3 + 3*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3 + ppS3 + 3*ppS3_S4_S4 + 3*ppS3_ppS3_S4 + 3*ppS3_ppS3_ppS3)
   S4IP_tS2 = (100*S2_S4_S4 + 100*ppS2_S4_S4 + 200*ppS2_ppS2_S4 + 100*ppS2_ppS3_S4)/(3*S2_S4_S4 + S4 + 3*S4_S4_S4 + 3*ppS2_S4_S4 + 3*ppS2_ppS2_S4 + 3*ppS2_ppS3_S4 + 3*ppS3_S4_S4 + 3*ppS3_ppS3_S4)
   S4IP_tS3 = (100*ppS2_ppS3_S4 + 100*ppS3_S4_S4 + 200*ppS3_ppS3_S4)/(3*S2_S4_S4 + S4 + 3*S4_S4_S4 + 3*ppS2_S4_S4 + 3*ppS2_ppS2_S4 + 3*ppS2_ppS3_S4 + 3*ppS3_S4_S4 + 3*ppS3_ppS3_S4)
   S4IP_tS4 = (200*S2_S4_S4 + 100*S4 + 300*S4_S4_S4 + 200*ppS2_S4_S4 + 100*ppS2_ppS2_S4 + 100*ppS2_ppS3_S4 + 200*ppS3_S4_S4 + 100*ppS3_ppS3_S4)/(3*S2_S4_S4 + S4 + 3*S4_S4_S4 + 3*ppS2_S4_S4 + 3*ppS2_ppS2_S4 + 3*ppS2_ppS3_S4 + 3*ppS3_S4_S4 + 3*ppS3_ppS3_S4)
   S23IP_tS2 = (100*S2 + 100*S2_S4_S4 + 100*pS2 + 100*ppS2 + 100*ppS2_S4_S4 + 200*ppS2_ppS2_S4 + 300*ppS2_ppS2_ppS2 + 200*ppS2_ppS2_ppS3 + 100*ppS2_ppS3_S4 + 100*ppS2_ppS3_ppS3)/(S2 + 3*S2_S4_S4 + S3 + pS2 + pS3 + ppS2 + 3*ppS2_S4_S4 + 3*ppS2_ppS2_S4 + 3*ppS2_ppS2_ppS2 + 3*ppS2_ppS2_ppS3 + 4*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3 + ppS3 + 3*ppS3_S4_S4 + 3*ppS3_ppS3_S4 + 3*ppS3_ppS3_ppS3)
   S23IP_tS3 = (100*S3 + 100*pS3 + 100*ppS2_ppS2_ppS3 + 100*ppS2_ppS3_S4 + 200*ppS2_ppS3_ppS3 + 100*ppS3 + 100*ppS3_S4_S4 + 200*ppS3_ppS3_S4 + 300*ppS3_ppS3_ppS3)/(S2 + 3*S2_S4_S4 + S3 + pS2 + pS3 + ppS2 + 3*ppS2_S4_S4 + 3*ppS2_ppS2_S4 + 3*ppS2_ppS2_ppS2 + 3*ppS2_ppS2_ppS3 + 4*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3 + ppS3 + 3*ppS3_S4_S4 + 3*ppS3_ppS3_S4 + 3*ppS3_ppS3_ppS3)
   S23IP_tS4 = (200*S2_S4_S4 + 200*ppS2_S4_S4 + 100*ppS2_ppS2_S4 + 200*ppS2_ppS3_S4 + 200*ppS3_S4_S4 + 100*ppS3_ppS3_S4)/(S2 + 3*S2_S4_S4 + S3 + pS2 + pS3 + ppS2 + 3*ppS2_S4_S4 + 3*ppS2_ppS2_S4 + 3*ppS2_ppS2_ppS2 + 3*ppS2_ppS2_ppS3 + 4*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3 + ppS3 + 3*ppS3_S4_S4 + 3*ppS3_ppS3_S4 + 3*ppS3_ppS3_ppS3)
   S2IP_S2 = (100*S2 + 100*S2_S4_S4)/(S2 + S2_S4_S4 + pS2 + ppS2 + ppS2_S4_S4 + 2*ppS2_ppS2_S4 + 3*ppS2_ppS2_ppS2 + 2*ppS2_ppS2_ppS3 + ppS2_ppS3_S4 + ppS2_ppS3_ppS3)
   S2IP_pS2 = 100*pS2/(S2 + S2_S4_S4 + pS2 + ppS2 + ppS2_S4_S4 + 2*ppS2_ppS2_S4 + 3*ppS2_ppS2_ppS2 + 2*ppS2_ppS2_ppS3 + ppS2_ppS3_S4 + ppS2_ppS3_ppS3)
   S2IP_ppS2 = (100*ppS2 + 100*ppS2_S4_S4 + 200*ppS2_ppS2_S4 + 300*ppS2_ppS2_ppS2 + 200*ppS2_ppS2_ppS3 + 100*ppS2_ppS3_S4 + 100*ppS2_ppS3_ppS3)/(S2 + S2_S4_S4 + pS2 + ppS2 + ppS2_S4_S4 + 2*ppS2_ppS2_S4 + 3*ppS2_ppS2_ppS2 + 2*ppS2_ppS2_ppS3 + ppS2_ppS3_S4 + ppS2_ppS3_ppS3)
   S23IP_S2 = (100*S2 + 100*S2_S4_S4)/(S2 + S2_S4_S4 + pS2 + ppS2 + ppS2_S4_S4 + 2*ppS2_ppS2_S4 + 3*ppS2_ppS2_ppS2 + 2*ppS2_ppS2_ppS3 + ppS2_ppS3_S4 + ppS2_ppS3_ppS3)
   S23IP_pS2 = 100*pS2/(S2 + S2_S4_S4 + pS2 + ppS2 + ppS2_S4_S4 + 2*ppS2_ppS2_S4 + 3*ppS2_ppS2_ppS2 + 2*ppS2_ppS2_ppS3 + ppS2_ppS3_S4 + ppS2_ppS3_ppS3)
   S23IP_ppS2 = (100*ppS2 + 100*ppS2_S4_S4 + 200*ppS2_ppS2_S4 + 300*ppS2_ppS2_ppS2 + 200*ppS2_ppS2_ppS3 + 100*ppS2_ppS3_S4 + 100*ppS2_ppS3_ppS3)/(S2 + S2_S4_S4 + pS2 + ppS2 + ppS2_S4_S4 + 2*ppS2_ppS2_S4 + 3*ppS2_ppS2_ppS2 + 2*ppS2_ppS2_ppS3 + ppS2_ppS3_S4 + ppS2_ppS3_ppS3)
   S3IP_S3 = 100*S3/(S3 + pS3 + ppS2_ppS2_ppS3 + ppS2_ppS3_S4 + 2*ppS2_ppS3_ppS3 + ppS3 + ppS3_S4_S4 + 2*ppS3_ppS3_S4 + 3*ppS3_ppS3_ppS3)
   S3IP_pS3 = 100*pS3/(S3 + pS3 + ppS2_ppS2_ppS3 + ppS2_ppS3_S4 + 2*ppS2_ppS3_ppS3 + ppS3 + ppS3_S4_S4 + 2*ppS3_ppS3_S4 + 3*ppS3_ppS3_ppS3)
   S3IP_ppS3 = (100*ppS2_ppS2_ppS3 + 100*ppS2_ppS3_S4 + 200*ppS2_ppS3_ppS3 + 100*ppS3 + 100*ppS3_S4_S4 + 200*ppS3_ppS3_S4 + 300*ppS3_ppS3_ppS3)/(S3 + pS3 + ppS2_ppS2_ppS3 + ppS2_ppS3_S4 + 2*ppS2_ppS3_ppS3 + ppS3 + ppS3_S4_S4 + 2*ppS3_ppS3_S4 + 3*ppS3_ppS3_ppS3)
   S23IP_S3 = 100*S3/(S3 + pS3 + ppS2_ppS2_ppS3 + ppS2_ppS3_S4 + 2*ppS2_ppS3_ppS3 + ppS3 + ppS3_S4_S4 + 2*ppS3_ppS3_S4 + 3*ppS3_ppS3_ppS3)
   S23IP_pS3 = 100*pS3/(S3 + pS3 + ppS2_ppS2_ppS3 + ppS2_ppS3_S4 + 2*ppS2_ppS3_ppS3 + ppS3 + ppS3_S4_S4 + 2*ppS3_ppS3_S4 + 3*ppS3_ppS3_ppS3)
   S23IP_ppS3 = (100*ppS2_ppS2_ppS3 + 100*ppS2_ppS3_S4 + 200*ppS2_ppS3_ppS3 + 100*ppS3 + 100*ppS3_S4_S4 + 200*ppS3_ppS3_S4 + 300*ppS3_ppS3_ppS3)/(S3 + pS3 + ppS2_ppS2_ppS3 + ppS2_ppS3_S4 + 2*ppS2_ppS3_ppS3 + ppS3 + ppS3_S4_S4 + 2*ppS3_ppS3_S4 + 3*ppS3_ppS3_ppS3)

   [model1_data3]
   S2IP_tS2 = (100*S2 + 100*S2_S4_S4 + 100*pS2 + 100*ppS2 + 100*ppS2_S4_S4 + 200*ppS2_ppS2_S4 + 300*ppS2_ppS2_ppS2 + 200*ppS2_ppS2_ppS3 + 100*ppS2_ppS3_S4 + 100*ppS2_ppS3_ppS3)/(S2 + 3*S2_S4_S4 + pS2 + ppS2 + 3*ppS2_S4_S4 + 3*ppS2_ppS2_S4 + 3*ppS2_ppS2_ppS2 + 3*ppS2_ppS2_ppS3 + 3*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3)
   S2IP_tS3 = (100*ppS2_ppS2_ppS3 + 100*ppS2_ppS3_S4 + 200*ppS2_ppS3_ppS3)/(S2 + 3*S2_S4_S4 + pS2 + ppS2 + 3*ppS2_S4_S4 + 3*ppS2_ppS2_S4 + 3*ppS2_ppS2_ppS2 + 3*ppS2_ppS2_ppS3 + 3*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3)
   S2IP_tS4 = (200*S2_S4_S4 + 200*ppS2_S4_S4 + 100*ppS2_ppS2_S4 + 100*ppS2_ppS3_S4)/(S2 + 3*S2_S4_S4 + pS2 + ppS2 + 3*ppS2_S4_S4 + 3*ppS2_ppS2_S4 + 3*ppS2_ppS2_ppS2 + 3*ppS2_ppS2_ppS3 + 3*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3)
   S3IP_tS2 = (200*ppS2_ppS2_ppS3 + 100*ppS2_ppS3_S4 + 100*ppS2_ppS3_ppS3)/(S3 + pS3 + 3*ppS2_ppS2_ppS3 + 3*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3 + ppS3 + 3*ppS3_S4_S4 + 3*ppS3_ppS3_S4 + 3*ppS3_ppS3_ppS3)
   S3IP_tS3 = (100*S3 + 100*pS3 + 100*ppS2_ppS2_ppS3 + 100*ppS2_ppS3_S4 + 200*ppS2_ppS3_ppS3 + 100*ppS3 + 100*ppS3_S4_S4 + 200*ppS3_ppS3_S4 + 300*ppS3_ppS3_ppS3)/(S3 + pS3 + 3*ppS2_ppS2_ppS3 + 3*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3 + ppS3 + 3*ppS3_S4_S4 + 3*ppS3_ppS3_S4 + 3*ppS3_ppS3_ppS3)
   S3IP_tS4 = (100*ppS2_ppS3_S4 + 200*ppS3_S4_S4 + 100*ppS3_ppS3_S4)/(S3 + pS3 + 3*ppS2_ppS2_ppS3 + 3*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3 + ppS3 + 3*ppS3_S4_S4 + 3*ppS3_ppS3_S4 + 3*ppS3_ppS3_ppS3)
   S4IP_tS2 = (100*S2_S4_S4 + 100*ppS2_S4_S4 + 200*ppS2_ppS2_S4 + 100*ppS2_ppS3_S4)/(3*S2_S4_S4 + S4 + 3*S4_S4_S4 + 3*ppS2_S4_S4 + 3*ppS2_ppS2_S4 + 3*ppS2_ppS3_S4 + 3*ppS3_S4_S4 + 3*ppS3_ppS3_S4)
   S4IP_tS3 = (100*ppS2_ppS3_S4 + 100*ppS3_S4_S4 + 200*ppS3_ppS3_S4)/(3*S2_S4_S4 + S4 + 3*S4_S4_S4 + 3*ppS2_S4_S4 + 3*ppS2_ppS2_S4 + 3*ppS2_ppS3_S4 + 3*ppS3_S4_S4 + 3*ppS3_ppS3_S4)
   S4IP_tS4 = (200*S2_S4_S4 + 100*S4 + 300*S4_S4_S4 + 200*ppS2_S4_S4 + 100*ppS2_ppS2_S4 + 100*ppS2_ppS3_S4 + 200*ppS3_S4_S4 + 100*ppS3_ppS3_S4)/(3*S2_S4_S4 + S4 + 3*S4_S4_S4 + 3*ppS2_S4_S4 + 3*ppS2_ppS2_S4 + 3*ppS2_ppS3_S4 + 3*ppS3_S4_S4 + 3*ppS3_ppS3_S4)
   S23IP_tS2 = (100*S2 + 100*S2_S4_S4 + 100*pS2 + 100*ppS2 + 100*ppS2_S4_S4 + 200*ppS2_ppS2_S4 + 300*ppS2_ppS2_ppS2 + 200*ppS2_ppS2_ppS3 + 100*ppS2_ppS3_S4 + 100*ppS2_ppS3_ppS3)/(S2 + 3*S2_S4_S4 + S3 + pS2 + pS3 + ppS2 + 3*ppS2_S4_S4 + 3*ppS2_ppS2_S4 + 3*ppS2_ppS2_ppS2 + 3*ppS2_ppS2_ppS3 + 4*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3 + ppS3 + 3*ppS3_S4_S4 + 3*ppS3_ppS3_S4 + 3*ppS3_ppS3_ppS3)
   S23IP_tS3 = (100*S3 + 100*pS3 + 100*ppS2_ppS2_ppS3 + 100*ppS2_ppS3_S4 + 200*ppS2_ppS3_ppS3 + 100*ppS3 + 100*ppS3_S4_S4 + 200*ppS3_ppS3_S4 + 300*ppS3_ppS3_ppS3)/(S2 + 3*S2_S4_S4 + S3 + pS2 + pS3 + ppS2 + 3*ppS2_S4_S4 + 3*ppS2_ppS2_S4 + 3*ppS2_ppS2_ppS2 + 3*ppS2_ppS2_ppS3 + 4*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3 + ppS3 + 3*ppS3_S4_S4 + 3*ppS3_ppS3_S4 + 3*ppS3_ppS3_ppS3)
   S23IP_tS4 = (200*S2_S4_S4 + 200*ppS2_S4_S4 + 100*ppS2_ppS2_S4 + 200*ppS2_ppS3_S4 + 200*ppS3_S4_S4 + 100*ppS3_ppS3_S4)/(S2 + 3*S2_S4_S4 + S3 + pS2 + pS3 + ppS2 + 3*ppS2_S4_S4 + 3*ppS2_ppS2_S4 + 3*ppS2_ppS2_ppS2 + 3*ppS2_ppS2_ppS3 + 4*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3 + ppS3 + 3*ppS3_S4_S4 + 3*ppS3_ppS3_S4 + 3*ppS3_ppS3_ppS3)
   S2IP_S2 = (100*S2 + 100*S2_S4_S4)/(S2 + S2_S4_S4 + pS2 + ppS2 + ppS2_S4_S4 + 2*ppS2_ppS2_S4 + 3*ppS2_ppS2_ppS2 + 2*ppS2_ppS2_ppS3 + ppS2_ppS3_S4 + ppS2_ppS3_ppS3)
   S2IP_pS2 = 100*pS2/(S2 + S2_S4_S4 + pS2 + ppS2 + ppS2_S4_S4 + 2*ppS2_ppS2_S4 + 3*ppS2_ppS2_ppS2 + 2*ppS2_ppS2_ppS3 + ppS2_ppS3_S4 + ppS2_ppS3_ppS3)
   S2IP_ppS2 = (100*ppS2 + 100*ppS2_S4_S4 + 200*ppS2_ppS2_S4 + 300*ppS2_ppS2_ppS2 + 200*ppS2_ppS2_ppS3 + 100*ppS2_ppS3_S4 + 100*ppS2_ppS3_ppS3)/(S2 + S2_S4_S4 + pS2 + ppS2 + ppS2_S4_S4 + 2*ppS2_ppS2_S4 + 3*ppS2_ppS2_ppS2 + 2*ppS2_ppS2_ppS3 + ppS2_ppS3_S4 + ppS2_ppS3_ppS3)
   S3IP_S2 = 0
   S3IP_pS2 = 0
   S3IP_ppS2 = 100
   S23IP_S2 = (100*S2 + 100*S2_S4_S4)/(S2 + S2_S4_S4 + pS2 + ppS2 + ppS2_S4_S4 + 2*ppS2_ppS2_S4 + 3*ppS2_ppS2_ppS2 + 2*ppS2_ppS2_ppS3 + ppS2_ppS3_S4 + ppS2_ppS3_ppS3)
   S23IP_pS2 = 100*pS2/(S2 + S2_S4_S4 + pS2 + ppS2 + ppS2_S4_S4 + 2*ppS2_ppS2_S4 + 3*ppS2_ppS2_ppS2 + 2*ppS2_ppS2_ppS3 + ppS2_ppS3_S4 + ppS2_ppS3_ppS3)
   S23IP_ppS2 = (100*ppS2 + 100*ppS2_S4_S4 + 200*ppS2_ppS2_S4 + 300*ppS2_ppS2_ppS2 + 200*ppS2_ppS2_ppS3 + 100*ppS2_ppS3_S4 + 100*ppS2_ppS3_ppS3)/(S2 + S2_S4_S4 + pS2 + ppS2 + ppS2_S4_S4 + 2*ppS2_ppS2_S4 + 3*ppS2_ppS2_ppS2 + 2*ppS2_ppS2_ppS3 + ppS2_ppS3_S4 + ppS2_ppS3_ppS3)
   S2IP_S3 = 0
   S2IP_pS3 = 0
   S2IP_ppS3 = 100
   S3IP_S3 = 100*S3/(S3 + pS3 + ppS2_ppS2_ppS3 + ppS2_ppS3_S4 + 2*ppS2_ppS3_ppS3 + ppS3 + ppS3_S4_S4 + 2*ppS3_ppS3_S4 + 3*ppS3_ppS3_ppS3)
   S3IP_pS3 = 100*pS3/(S3 + pS3 + ppS2_ppS2_ppS3 + ppS2_ppS3_S4 + 2*ppS2_ppS3_ppS3 + ppS3 + ppS3_S4_S4 + 2*ppS3_ppS3_S4 + 3*ppS3_ppS3_ppS3)
   S3IP_ppS3 = (100*ppS2_ppS2_ppS3 + 100*ppS2_ppS3_S4 + 200*ppS2_ppS3_ppS3 + 100*ppS3 + 100*ppS3_S4_S4 + 200*ppS3_ppS3_S4 + 300*ppS3_ppS3_ppS3)/(S3 + pS3 + ppS2_ppS2_ppS3 + ppS2_ppS3_S4 + 2*ppS2_ppS3_ppS3 + ppS3 + ppS3_S4_S4 + 2*ppS3_ppS3_S4 + 3*ppS3_ppS3_ppS3)
   S23IP_S3 = 100*S3/(S3 + pS3 + ppS2_ppS2_ppS3 + ppS2_ppS3_S4 + 2*ppS2_ppS3_ppS3 + ppS3 + ppS3_S4_S4 + 2*ppS3_ppS3_S4 + 3*ppS3_ppS3_ppS3)
   S23IP_pS3 = 100*pS3/(S3 + pS3 + ppS2_ppS2_ppS3 + ppS2_ppS3_S4 + 2*ppS2_ppS3_ppS3 + ppS3 + ppS3_S4_S4 + 2*ppS3_ppS3_S4 + 3*ppS3_ppS3_ppS3)
   S23IP_ppS3 = (100*ppS2_ppS2_ppS3 + 100*ppS2_ppS3_S4 + 200*ppS2_ppS3_ppS3 + 100*ppS3 + 100*ppS3_S4_S4 + 200*ppS3_ppS3_S4 + 300*ppS3_ppS3_ppS3)/(S3 + pS3 + ppS2_ppS2_ppS3 + ppS2_ppS3_S4 + 2*ppS2_ppS3_ppS3 + ppS3 + ppS3_S4_S4 + 2*ppS3_ppS3_S4 + 3*ppS3_ppS3_ppS3)

   [model1_data4]
   S23IP_S2 = (100*S2 + 100*S2_S4_S4)/(S2 + S2_S4_S4 + pS2 + ppS2 + ppS2_S4_S4 + 2*ppS2_ppS2_S4 + 3*ppS2_ppS2_ppS2 + 2*ppS2_ppS2_ppS3 + ppS2_ppS3_S4 + ppS2_ppS3_ppS3)
   S23IP_pS2 = 100*pS2/(S2 + S2_S4_S4 + pS2 + ppS2 + ppS2_S4_S4 + 2*ppS2_ppS2_S4 + 3*ppS2_ppS2_ppS2 + 2*ppS2_ppS2_ppS3 + ppS2_ppS3_S4 + ppS2_ppS3_ppS3)
   S23IP_ppS2 = (100*ppS2 + 100*ppS2_S4_S4 + 200*ppS2_ppS2_S4 + 300*ppS2_ppS2_ppS2 + 200*ppS2_ppS2_ppS3 + 100*ppS2_ppS3_S4 + 100*ppS2_ppS3_ppS3)/(S2 + S2_S4_S4 + pS2 + ppS2 + ppS2_S4_S4 + 2*ppS2_ppS2_S4 + 3*ppS2_ppS2_ppS2 + 2*ppS2_ppS2_ppS3 + ppS2_ppS3_S4 + ppS2_ppS3_ppS3)
   S23IP_S3 = 100*S3/(S3 + pS3 + ppS2_ppS2_ppS3 + ppS2_ppS3_S4 + 2*ppS2_ppS3_ppS3 + ppS3 + ppS3_S4_S4 + 2*ppS3_ppS3_S4 + 3*ppS3_ppS3_ppS3)
   S23IP_pS3 = 100*pS3/(S3 + pS3 + ppS2_ppS2_ppS3 + ppS2_ppS3_S4 + 2*ppS2_ppS3_ppS3 + ppS3 + ppS3_S4_S4 + 2*ppS3_ppS3_S4 + 3*ppS3_ppS3_ppS3)
   S23IP_ppS3 = (100*ppS2_ppS2_ppS3 + 100*ppS2_ppS3_S4 + 200*ppS2_ppS3_ppS3 + 100*ppS3 + 100*ppS3_S4_S4 + 200*ppS3_ppS3_S4 + 300*ppS3_ppS3_ppS3)/(S3 + pS3 + ppS2_ppS2_ppS3 + ppS2_ppS3_S4 + 2*ppS2_ppS3_ppS3 + ppS3 + ppS3_S4_S4 + 2*ppS3_ppS3_S4 + 3*ppS3_ppS3_ppS3)

   [model1_data5]
   S23IP_tS2_abs = S2 + S2_S4_S4 + pS2 + ppS2 + ppS2_S4_S4 + 2*ppS2_ppS2_S4 + 3*ppS2_ppS2_ppS2 + 2*ppS2_ppS2_ppS3 + ppS2_ppS3_S4 + ppS2_ppS3_ppS3
   S4IP_tS4_abs = 2*S2_S4_S4 + S4 + 3*S4_S4_S4 + 2*ppS2_S4_S4 + ppS2_ppS2_S4 + ppS2_ppS3_S4 + 2*ppS3_S4_S4 + ppS3_ppS3_S4

   [model1_data6]
   S23IP_tS2_ratio = (100*S2 + 100*S2_S4_S4 + 100*pS2 + 100*ppS2 + 100*ppS2_S4_S4 + 200*ppS2_ppS2_S4 + 300*ppS2_ppS2_ppS2 + 200*ppS2_ppS2_ppS3 + 100*ppS2_ppS3_S4 + 100*ppS2_ppS3_ppS3)/(S2 + S2_S4_S4 + S3 + pS2 + pS3 + ppS2 + ppS2_S4_S4 + 2*ppS2_ppS2_S4 + 3*ppS2_ppS2_ppS2 + 3*ppS2_ppS2_ppS3 + 2*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3 + ppS3 + ppS3_S4_S4 + 2*ppS3_ppS3_S4 + 3*ppS3_ppS3_ppS3)
   S23IP_tS3_ratio = (100*S3 + 100*pS3 + 100*ppS2_ppS2_ppS3 + 100*ppS2_ppS3_S4 + 200*ppS2_ppS3_ppS3 + 100*ppS3 + 100*ppS3_S4_S4 + 200*ppS3_ppS3_S4 + 300*ppS3_ppS3_ppS3)/(S2 + S2_S4_S4 + S3 + pS2 + pS3 + ppS2 + ppS2_S4_S4 + 2*ppS2_ppS2_S4 + 3*ppS2_ppS2_ppS2 + 3*ppS2_ppS2_ppS3 + 2*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3 + ppS3 + ppS3_S4_S4 + 2*ppS3_ppS3_S4 + 3*ppS3_ppS3_ppS3)

   [model1_data7]
   TGFbR = Rec + TGFb_pRec

   [model1_data8, model1_data9, model1_data10, model1_data11, model1_data12, model1_data13, model1_data14, model1_data15]
   Ski = geneA + 1/1000000
   Skil = geneB + 1/1000000
   Dnmt3a = geneC + 1/1000000
   Sox4 = geneD + 1/1000000
   Jun = geneE + 1/1000000
   Smad7 = geneF + 1/1000000
   Klf10 = geneG + 1/1000000
   Bmp4 = geneH + 1/1000000
   Cxcl15 = geneI + 1/1000000
   Dusp5 = geneJ + 1/1000000
   Tgfa = geneK + 1/1000000
   Pdk4 = geneL + 1/1000000

   [model1_data16]
   S2IP_tS2 = (100*S2 + 100*S2_S4_S4 + 100*pS2 + 100*ppS2 + 100*ppS2_S4_S4 + 200*ppS2_ppS2_S4 + 300*ppS2_ppS2_ppS2 + 200*ppS2_ppS2_ppS3 + 100*ppS2_ppS3_S4 + 100*ppS2_ppS3_ppS3)/(S2 + 3*S2_S4_S4 + pS2 + ppS2 + 3*ppS2_S4_S4 + 3*ppS2_ppS2_S4 + 3*ppS2_ppS2_ppS2 + 3*ppS2_ppS2_ppS3 + 3*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3)
   S2IP_tS3 = (100*ppS2_ppS2_ppS3 + 100*ppS2_ppS3_S4 + 200*ppS2_ppS3_ppS3)/(S2 + 3*S2_S4_S4 + pS2 + ppS2 + 3*ppS2_S4_S4 + 3*ppS2_ppS2_S4 + 3*ppS2_ppS2_ppS2 + 3*ppS2_ppS2_ppS3 + 3*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3)
   S2IP_tS4 = (200*S2_S4_S4 + 200*ppS2_S4_S4 + 100*ppS2_ppS2_S4 + 100*ppS2_ppS3_S4)/(S2 + 3*S2_S4_S4 + pS2 + ppS2 + 3*ppS2_S4_S4 + 3*ppS2_ppS2_S4 + 3*ppS2_ppS2_ppS2 + 3*ppS2_ppS2_ppS3 + 3*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3)
   S3IP_tS2 = (200*ppS2_ppS2_ppS3 + 100*ppS2_ppS3_S4 + 100*ppS2_ppS3_ppS3)/(S3 + pS3 + 3*ppS2_ppS2_ppS3 + 3*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3 + ppS3 + 3*ppS3_S4_S4 + 3*ppS3_ppS3_S4 + 3*ppS3_ppS3_ppS3)
   S3IP_tS3 = (100*S3 + 100*pS3 + 100*ppS2_ppS2_ppS3 + 100*ppS2_ppS3_S4 + 200*ppS2_ppS3_ppS3 + 100*ppS3 + 100*ppS3_S4_S4 + 200*ppS3_ppS3_S4 + 300*ppS3_ppS3_ppS3)/(S3 + pS3 + 3*ppS2_ppS2_ppS3 + 3*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3 + ppS3 + 3*ppS3_S4_S4 + 3*ppS3_ppS3_S4 + 3*ppS3_ppS3_ppS3)
   S3IP_tS4 = (100*ppS2_ppS3_S4 + 200*ppS3_S4_S4 + 100*ppS3_ppS3_S4)/(S3 + pS3 + 3*ppS2_ppS2_ppS3 + 3*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3 + ppS3 + 3*ppS3_S4_S4 + 3*ppS3_ppS3_S4 + 3*ppS3_ppS3_ppS3)
   S4IP_tS2 = (100*S2_S4_S4 + 100*ppS2_S4_S4 + 200*ppS2_ppS2_S4 + 100*ppS2_ppS3_S4)/(3*S2_S4_S4 + S4 + 3*S4_S4_S4 + 3*ppS2_S4_S4 + 3*ppS2_ppS2_S4 + 3*ppS2_ppS3_S4 + 3*ppS3_S4_S4 + 3*ppS3_ppS3_S4)
   S4IP_tS3 = (100*ppS2_ppS3_S4 + 100*ppS3_S4_S4 + 200*ppS3_ppS3_S4)/(3*S2_S4_S4 + S4 + 3*S4_S4_S4 + 3*ppS2_S4_S4 + 3*ppS2_ppS2_S4 + 3*ppS2_ppS3_S4 + 3*ppS3_S4_S4 + 3*ppS3_ppS3_S4)
   S4IP_tS4 = (200*S2_S4_S4 + 100*S4 + 300*S4_S4_S4 + 200*ppS2_S4_S4 + 100*ppS2_ppS2_S4 + 100*ppS2_ppS3_S4 + 200*ppS3_S4_S4 + 100*ppS3_ppS3_S4)/(3*S2_S4_S4 + S4 + 3*S4_S4_S4 + 3*ppS2_S4_S4 + 3*ppS2_ppS2_S4 + 3*ppS2_ppS3_S4 + 3*ppS3_S4_S4 + 3*ppS3_ppS3_S4)
   S2IP_S2 = (100*S2 + 100*S2_S4_S4)/(S2 + S2_S4_S4 + pS2 + ppS2 + ppS2_S4_S4 + 2*ppS2_ppS2_S4 + 3*ppS2_ppS2_ppS2 + 2*ppS2_ppS2_ppS3 + ppS2_ppS3_S4 + ppS2_ppS3_ppS3)
   S2IP_pS2 = 100*pS2/(S2 + S2_S4_S4 + pS2 + ppS2 + ppS2_S4_S4 + 2*ppS2_ppS2_S4 + 3*ppS2_ppS2_ppS2 + 2*ppS2_ppS2_ppS3 + ppS2_ppS3_S4 + ppS2_ppS3_ppS3)
   S2IP_ppS2 = (100*ppS2 + 100*ppS2_S4_S4 + 200*ppS2_ppS2_S4 + 300*ppS2_ppS2_ppS2 + 200*ppS2_ppS2_ppS3 + 100*ppS2_ppS3_S4 + 100*ppS2_ppS3_ppS3)/(S2 + S2_S4_S4 + pS2 + ppS2 + ppS2_S4_S4 + 2*ppS2_ppS2_S4 + 3*ppS2_ppS2_ppS2 + 2*ppS2_ppS2_ppS3 + ppS2_ppS3_S4 + ppS2_ppS3_ppS3)

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   Rec = init_Rec
   TGFb_pRec = 0
   S2_S4_S4 = 0
   ppS2 = 0
   ppS2_ppS2_ppS2 = 0
   pS2 = 0
   ppS3 = 0
   ppS3_ppS3_ppS3 = 0
   pS3 = 0
   S4_S4_S4 = 0
   ppS2_ppS2_ppS3 = 0
   ppS2_ppS2_S4 = 0
   ppS2_ppS3_ppS3 = 0
   ppS3_ppS3_S4 = 0
   ppS2_S4_S4 = 0
   ppS3_S4_S4 = 0
   ppS2_ppS3_S4 = 0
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
   S2 = init_S2
   S4 = init_S4
   S3 = init_S3

   [model1_data2]
   TGFb = 1/10
   S2 = init_S2
   S4 = init_S4
   S3 = init_S3

   [model1_data3, model1_data4, model1_data6]
   TGFb = 1
   S2 = init_S2
   S4 = init_S4
   S3 = init_S3

   [model1_data8]
   TGFb = 0
   S2 = 7117/50
   S4 = 20841/100
   S3 = 7117/500

   [model1_data9]
   TGFb = 0
   S2 = 7117/50
   S4 = 6947/100
   S3 = 7117/500

   [model1_data10]
   TGFb = 0
   S2 = 7117/50
   S4 = 6947/100
   S3 = 28468/125

   [model1_data11]
   TGFb = 0
   S2 = 7117/25
   S4 = 6947/100
   S3 = 7117/500

   [model1_data12]
   TGFb = 1
   S2 = 7117/50
   S4 = 20841/100
   S3 = 7117/500

   [model1_data13]
   TGFb = 1
   S2 = 7117/50
   S4 = 6947/100
   S3 = 7117/500

   [model1_data14]
   TGFb = 1
   S2 = 7117/50
   S4 = 6947/100
   S3 = 28468/125

   [model1_data15]
   TGFb = 1
   S2 = 7117/25
   S4 = 6947/100
   S3 = 7117/500

   [model1_data16]
   TGFb = 1
   S2 = 7117/50
   S4 = 6947/100
   S3 = init_S3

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
