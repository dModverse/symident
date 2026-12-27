:orphan:

Lucarelli_CellSystems2018_equilibrate
=====================================

:doc:`Benchmark <../../benchmark>`, PEtab, before reduction

Reaction network model of TGF-beta-induced SMAD complex formation and target gene expression.

:download:`PEtab problem <../files/unreduced_Lucarelli_CellSystems2018_equilibrate.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("unreduced_Lucarelli_CellSystems2018_equilibrate/Lucarelli_CellSystems2018_equilibrate.yaml")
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
   * - S\_phos\_basal
     - not in the model
     - basal phosphorylation of S2 and S3 without TGFb, estimated
   * - constant 1e-6 in the gene observables
     - in the model
     - removed

Result
------

Open: rank verified. The resting balances have several interior solutions modulo the primes.
The rank is that of the solution taken, and it is not shown that the preequilibration reaches a
solution of this rank. No cap is involved.

.. code-block:: text

   Result:  structurally locally identifiable (rank 106 / 106)
            The rank is verified, not proven: full rank at a point, on the
            resting branch taken; the branch the preequilibration reaches is not
            shown to have this rank (resting states S2_S4_S4, S3, S4_S4_S4,
            geneA, geneB, geneC, geneD, geneE, geneF, geneG, geneH, geneI, geneJ,
            geneK, geneL, pS2, pS3, ppS2, ppS2_S4_S4, ppS2_ppS2_S4,
            ppS2_ppS2_ppS2, ppS2_ppS2_ppS3, ppS2_ppS3_S4, ppS2_ppS3_ppS3,
            ppS3_S4_S4, ppS3_ppS3_S4, ppS3_ppS3_ppS3: several interior roots
            modulo p, the first is taken; the factor over Q is not determined).

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt TGFb = -Rec*Rec_act*TGFb
   d/dt Rec = -Rec*Rec_act*TGFb
   d/dt TGFb_pRec = Rec*Rec_act*TGFb - TGFb_pRec*pRec_degind
   d/dt S2 = -S2*S4^2*k_on_u - S2*(S_phos*TGFb_pRec + S_phos_basal) + S2_S4_S4*kdiss_SS + S_dephos*pS2
   d/dt S4 = -2*S2*S4^2*k_on_u + 2*S2_S4_S4*kdiss_SS - 3*S4^3*khomo4 - 2*S4^2*k_244*ppS2 - 2*S4^2*k_344*ppS3 - S4*k_224*ppS2^2 - S4*k_234*ppS2*ppS3 - S4*k_334*ppS3^2 + 3*S4_S4_S4*kdiss_SS + 2*S_dephosphos*ppS2_S4_S4 + 2*S_dephosphos*ppS2_ppS2_S4 + 2*S_dephosphos*ppS2_ppS3_S4 + 2*S_dephosphos*ppS3_S4_S4 + 2*S_dephosphos*ppS3_ppS3_S4
   d/dt S2_S4_S4 = S2*S4^2*k_on_u - S2_S4_S4*kdiss_SS
   d/dt ppS2 = S2*(S_phos*TGFb_pRec + S_phos_basal) - S4^2*k_244*ppS2 - 2*S4*k_224*ppS2^2 - S4*k_234*ppS2*ppS3 - S_dephosphos*ppS2 + 2*S_dephosphos*ppS2_ppS2_S4 + 6*S_dephosphos*ppS2_ppS2_ppS2 + 4*S_dephosphos*ppS2_ppS2_ppS3 + S_dephosphos*ppS2_ppS3_S4 + 2*S_dephosphos*ppS2_ppS3_ppS3 - 2*k_223*ppS2^2*ppS3 - k_233*ppS2*ppS3^2 - 3*khomo2*ppS2^3
   d/dt ppS2_ppS2_ppS2 = -3*S_dephosphos*ppS2_ppS2_ppS2 + khomo2*ppS2^3
   d/dt pS2 = -S_dephos*pS2 + S_dephosphos*ppS2 + S_dephosphos*ppS2_S4_S4 + 2*S_dephosphos*ppS2_ppS2_S4 + 3*S_dephosphos*ppS2_ppS2_ppS2 + 2*S_dephosphos*ppS2_ppS2_ppS3 + S_dephosphos*ppS2_ppS3_S4 + S_dephosphos*ppS2_ppS3_ppS3
   d/dt ppS3 = S3*(S_phos*TGFb_pRec + S_phos_basal) - S4^2*k_344*ppS3 - S4*k_234*ppS2*ppS3 - 2*S4*k_334*ppS3^2 + 2*S_dephosphos*ppS2_ppS2_ppS3 + S_dephosphos*ppS2_ppS3_S4 + 4*S_dephosphos*ppS2_ppS3_ppS3 - S_dephosphos*ppS3 + 2*S_dephosphos*ppS3_ppS3_S4 + 6*S_dephosphos*ppS3_ppS3_ppS3 - k_223*ppS2^2*ppS3 - 2*k_233*ppS2*ppS3^2 - 3*khomo3*ppS3^3
   d/dt ppS3_ppS3_ppS3 = -3*S_dephosphos*ppS3_ppS3_ppS3 + khomo3*ppS3^3
   d/dt pS3 = -S_dephos*pS3 + S_dephosphos*ppS2_ppS2_ppS3 + S_dephosphos*ppS2_ppS3_S4 + 2*S_dephosphos*ppS2_ppS3_ppS3 + S_dephosphos*ppS3 + S_dephosphos*ppS3_S4_S4 + 2*S_dephosphos*ppS3_ppS3_S4 + 3*S_dephosphos*ppS3_ppS3_ppS3
   d/dt S4_S4_S4 = S4^3*khomo4 - S4_S4_S4*kdiss_SS
   d/dt S3 = -S3*(S_phos*TGFb_pRec + S_phos_basal) + S_dephos*pS3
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

   [preeq_noTGFb_1__model1_data1, preeq_noTGFb_1__model1_data2]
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

   [preeq_noTGFb_1__model1_data3]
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

   [preeq_noTGFb_1__model1_data4]
   S23IP_S2 = (100*S2 + 100*S2_S4_S4)/(S2 + S2_S4_S4 + pS2 + ppS2 + ppS2_S4_S4 + 2*ppS2_ppS2_S4 + 3*ppS2_ppS2_ppS2 + 2*ppS2_ppS2_ppS3 + ppS2_ppS3_S4 + ppS2_ppS3_ppS3)
   S23IP_pS2 = 100*pS2/(S2 + S2_S4_S4 + pS2 + ppS2 + ppS2_S4_S4 + 2*ppS2_ppS2_S4 + 3*ppS2_ppS2_ppS2 + 2*ppS2_ppS2_ppS3 + ppS2_ppS3_S4 + ppS2_ppS3_ppS3)
   S23IP_ppS2 = (100*ppS2 + 100*ppS2_S4_S4 + 200*ppS2_ppS2_S4 + 300*ppS2_ppS2_ppS2 + 200*ppS2_ppS2_ppS3 + 100*ppS2_ppS3_S4 + 100*ppS2_ppS3_ppS3)/(S2 + S2_S4_S4 + pS2 + ppS2 + ppS2_S4_S4 + 2*ppS2_ppS2_S4 + 3*ppS2_ppS2_ppS2 + 2*ppS2_ppS2_ppS3 + ppS2_ppS3_S4 + ppS2_ppS3_ppS3)
   S23IP_S3 = 100*S3/(S3 + pS3 + ppS2_ppS2_ppS3 + ppS2_ppS3_S4 + 2*ppS2_ppS3_ppS3 + ppS3 + ppS3_S4_S4 + 2*ppS3_ppS3_S4 + 3*ppS3_ppS3_ppS3)
   S23IP_pS3 = 100*pS3/(S3 + pS3 + ppS2_ppS2_ppS3 + ppS2_ppS3_S4 + 2*ppS2_ppS3_ppS3 + ppS3 + ppS3_S4_S4 + 2*ppS3_ppS3_S4 + 3*ppS3_ppS3_ppS3)
   S23IP_ppS3 = (100*ppS2_ppS2_ppS3 + 100*ppS2_ppS3_S4 + 200*ppS2_ppS3_ppS3 + 100*ppS3 + 100*ppS3_S4_S4 + 200*ppS3_ppS3_S4 + 300*ppS3_ppS3_ppS3)/(S3 + pS3 + ppS2_ppS2_ppS3 + ppS2_ppS3_S4 + 2*ppS2_ppS3_ppS3 + ppS3 + ppS3_S4_S4 + 2*ppS3_ppS3_S4 + 3*ppS3_ppS3_ppS3)

   [preeq_noTGFb_1__model1_data5]
   S23IP_tS2_abs = S2 + S2_S4_S4 + pS2 + ppS2 + ppS2_S4_S4 + 2*ppS2_ppS2_S4 + 3*ppS2_ppS2_ppS2 + 2*ppS2_ppS2_ppS3 + ppS2_ppS3_S4 + ppS2_ppS3_ppS3
   S4IP_tS4_abs = 2*S2_S4_S4 + S4 + 3*S4_S4_S4 + 2*ppS2_S4_S4 + ppS2_ppS2_S4 + ppS2_ppS3_S4 + 2*ppS3_S4_S4 + ppS3_ppS3_S4

   [preeq_noTGFb_1__model1_data6]
   S23IP_tS2_ratio = (100*S2 + 100*S2_S4_S4 + 100*pS2 + 100*ppS2 + 100*ppS2_S4_S4 + 200*ppS2_ppS2_S4 + 300*ppS2_ppS2_ppS2 + 200*ppS2_ppS2_ppS3 + 100*ppS2_ppS3_S4 + 100*ppS2_ppS3_ppS3)/(S2 + S2_S4_S4 + S3 + pS2 + pS3 + ppS2 + ppS2_S4_S4 + 2*ppS2_ppS2_S4 + 3*ppS2_ppS2_ppS2 + 3*ppS2_ppS2_ppS3 + 2*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3 + ppS3 + ppS3_S4_S4 + 2*ppS3_ppS3_S4 + 3*ppS3_ppS3_ppS3)
   S23IP_tS3_ratio = (100*S3 + 100*pS3 + 100*ppS2_ppS2_ppS3 + 100*ppS2_ppS3_S4 + 200*ppS2_ppS3_ppS3 + 100*ppS3 + 100*ppS3_S4_S4 + 200*ppS3_ppS3_S4 + 300*ppS3_ppS3_ppS3)/(S2 + S2_S4_S4 + S3 + pS2 + pS3 + ppS2 + ppS2_S4_S4 + 2*ppS2_ppS2_S4 + 3*ppS2_ppS2_ppS2 + 3*ppS2_ppS2_ppS3 + 2*ppS2_ppS3_S4 + 3*ppS2_ppS3_ppS3 + ppS3 + ppS3_S4_S4 + 2*ppS3_ppS3_S4 + 3*ppS3_ppS3_ppS3)

   [preeq_noTGFb_1__model1_data7]
   TGFbR = Rec + TGFb_pRec

   [preeq_noTGFb_2__model1_data8, preeq_noTGFb_3__model1_data9, preeq_noTGFb_4__model1_data10, preeq_noTGFb_5__model1_data11, preeq_noTGFb_2__model1_data12, preeq_noTGFb_3__model1_data13, preeq_noTGFb_4__model1_data14, preeq_noTGFb_5__model1_data15]
   Ski = geneA
   Skil = geneB
   Dnmt3a = geneC
   Sox4 = geneD
   Jun = geneE
   Smad7 = geneF
   Klf10 = geneG
   Bmp4 = geneH
   Cxcl15 = geneI
   Dusp5 = geneJ
   Tgfa = geneK
   Pdk4 = geneL

   [preeq_noTGFb_6__model1_data16]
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

Conserved totals
----------------

.. code-block:: text

   total1 = -Rec + TGFb
   total2 = S2 + S2_S4_S4 + pS2 + ppS2 + ppS2_S4_S4 + 2*ppS2_ppS2_S4 + 3*ppS2_ppS2_ppS2 + 2*ppS2_ppS2_ppS3 + ppS2_ppS3_S4 + ppS2_ppS3_ppS3
   total3 = 2*S2_S4_S4 + S4 + 3*S4_S4_S4 + 2*ppS2_S4_S4 + ppS2_ppS2_S4 + ppS2_ppS3_S4 + 2*ppS3_S4_S4 + ppS3_ppS3_S4
   total4 = S3 + pS3 + ppS2_ppS2_ppS3 + ppS2_ppS3_S4 + 2*ppS2_ppS3_ppS3 + ppS3 + ppS3_S4_S4 + 2*ppS3_ppS3_S4 + 3*ppS3_ppS3_ppS3

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state, one named like a conserved total
the value of the total; any other entry replaces a symbol of the equations.

.. code-block:: text

   total1 = -init_Rec

   [preeq_noTGFb_1__model1_data1, preeq_noTGFb_1__model1_data2, preeq_noTGFb_1__model1_data3, preeq_noTGFb_1__model1_data4, preeq_noTGFb_1__model1_data5, preeq_noTGFb_1__model1_data6, preeq_noTGFb_1__model1_data7]
   total2 = init_S2
   total3 = init_S4
   total4 = init_S3

   [preeq_noTGFb_2__model1_data8, preeq_noTGFb_2__model1_data12]
   total2 = 7117/50
   total3 = 20841/100
   total4 = 7117/500

   [preeq_noTGFb_3__model1_data9, preeq_noTGFb_3__model1_data13]
   total2 = 7117/50
   total3 = 6947/100
   total4 = 7117/500

   [preeq_noTGFb_4__model1_data10, preeq_noTGFb_4__model1_data14]
   total2 = 7117/50
   total3 = 6947/100
   total4 = 28468/125

   [preeq_noTGFb_5__model1_data11, preeq_noTGFb_5__model1_data15]
   total2 = 7117/25
   total3 = 6947/100
   total4 = 7117/500

   [preeq_noTGFb_6__model1_data16]
   total2 = 7117/50
   total3 = 6947/100
   total4 = init_S3

Conditions
----------

.. code-block:: text

   preeq_noTGFb_1__model1_data1
   preeq_noTGFb_1__model1_data2
   preeq_noTGFb_1__model1_data3
   preeq_noTGFb_1__model1_data4
   preeq_noTGFb_1__model1_data5
   preeq_noTGFb_1__model1_data6
   preeq_noTGFb_1__model1_data7
   preeq_noTGFb_2__model1_data8
   preeq_noTGFb_3__model1_data9
   preeq_noTGFb_4__model1_data10
   preeq_noTGFb_5__model1_data11
   preeq_noTGFb_2__model1_data12
   preeq_noTGFb_3__model1_data13
   preeq_noTGFb_4__model1_data14
   preeq_noTGFb_5__model1_data15
   preeq_noTGFb_6__model1_data16

Events
------

.. code-block:: text

   t = 0: TGFb = 0   [preeq_noTGFb_1__model1_data1]
   t = 0: TGFb = 1/10   [preeq_noTGFb_1__model1_data2]
   t = 0: TGFb = 1   [preeq_noTGFb_1__model1_data3]
   t = 0: TGFb = 1   [preeq_noTGFb_1__model1_data4]
   t = 0: TGFb = 0   [preeq_noTGFb_1__model1_data5]
   t = 0: TGFb = 1   [preeq_noTGFb_1__model1_data6]
   t = 0: TGFb = 0   [preeq_noTGFb_1__model1_data7]
   t = 0: TGFb = 0   [preeq_noTGFb_2__model1_data8]
   t = 0: TGFb = 0   [preeq_noTGFb_3__model1_data9]
   t = 0: TGFb = 0   [preeq_noTGFb_4__model1_data10]
   t = 0: TGFb = 0   [preeq_noTGFb_5__model1_data11]
   t = 0: TGFb = 1   [preeq_noTGFb_2__model1_data12]
   t = 0: TGFb = 1   [preeq_noTGFb_3__model1_data13]
   t = 0: TGFb = 1   [preeq_noTGFb_4__model1_data14]
   t = 0: TGFb = 1   [preeq_noTGFb_5__model1_data15]
   t = 0: TGFb = 1   [preeq_noTGFb_6__model1_data16]

Settings
--------

Start
   at rest (``equilibrate``)
Totals
   one species per conserved total eliminated (``reduce_cq``)
