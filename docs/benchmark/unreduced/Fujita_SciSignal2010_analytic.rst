:orphan:

Fujita_SciSignal2010_analytic
=============================

:doc:`Benchmark <../../benchmark>`, PEtab, before reduction

Reaction network model of EGF-induced EGFR, Akt and S6 phosphorylation in PC12 cells under
different EGF stimulation profiles.

:download:`PEtab problem <../files/unreduced_Fujita_SciSignal2010_analytic.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("unreduced_Fujita_SciSignal2010_analytic/Fujita_SciSignal2010_analytic.yaml")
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
   * - pro\_EGFR
     - fixed at 68190
     - estimated
   * - init\_EGFR
     - estimated
     - removed, EGFR starts at rest
   * - reaction\_1\_basal
     - not in the model
     - basal activation of EGFR without EGF, estimated
   * - init\_Akt, init\_S6
     - total amounts, estimated
     - initial values of Akt and S6 at rest, estimated

Result
------

.. code-block:: text

   Result:  rank 19 / 20  |  1 non-identifiable direction

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(init_Akt)          :  + init_Akt
         ξ(init_S6)           :  + init_S6
         ξ(pro_EGFR)          :  + pro_EGFR
         ξ(reaction_2_k1)     :  - reaction_2_k1
         ξ(reaction_5_k1)     :  - reaction_5_k1
         ξ(scaleFactor_pAkt)  :  - scaleFactor_pAkt
         ξ(scaleFactor_pEGFR) :  - scaleFactor_pEGFR
         ξ(scaleFactor_pS6)   :  - scaleFactor_pS6

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 1 of 1 direction.

   Trafo (non-identity entries)
     init_Akt = 1

   Sections:
     {X₁}  init_Akt = 1
     summary(detailed=True) explains each section.

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt EGFR = -EGFR*EGFR_turnover - EGFR*(EGF*reaction_1_k1 + reaction_1_basal) + EGFR_turnover*pro_EGFR + EGF_EGFR*reaction_1_k2
   d/dt EGF_EGFR = EGFR*(EGF*reaction_1_k1 + reaction_1_basal) - EGF_EGFR*reaction_1_k2 - EGF_EGFR*reaction_9_k1
   d/dt pEGFR = -Akt*pEGFR*reaction_2_k1 + EGF_EGFR*reaction_9_k1 - pEGFR*reaction_4_k1 + pEGFR_Akt*reaction_2_k2 + pEGFR_Akt*reaction_3_k1
   d/dt Akt = -Akt*pEGFR*reaction_2_k1 + pAkt*reaction_7_k1 + pEGFR_Akt*reaction_2_k2
   d/dt pEGFR_Akt = Akt*pEGFR*reaction_2_k1 - pEGFR_Akt*reaction_2_k2 - pEGFR_Akt*reaction_3_k1
   d/dt pAkt = -S6*pAkt*reaction_5_k1 - pAkt*reaction_7_k1 + pAkt_S6*reaction_5_k2 + pAkt_S6*reaction_6_k1 + pEGFR_Akt*reaction_3_k1
   d/dt S6 = -S6*pAkt*reaction_5_k1 + pAkt_S6*reaction_5_k2 + pS6*reaction_8_k1
   d/dt pAkt_S6 = S6*pAkt*reaction_5_k1 - pAkt_S6*reaction_5_k2 - pAkt_S6*reaction_6_k1
   d/dt pS6 = pAkt_S6*reaction_6_k1 - pS6*reaction_8_k1

Observables
-----------

.. code-block:: text

   pEGFR_tot = scaleFactor_pEGFR*(pEGFR + pEGFR_Akt)
   pAkt_tot = scaleFactor_pAkt*(pAkt + pAkt_S6)
   pS6_tot = pS6*scaleFactor_pS6

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   EGFR = EGFR_turnover*pro_EGFR*(reaction_1_k2 + reaction_9_k1)/(EGFR_turnover*(reaction_1_k2 + reaction_9_k1) + reaction_1_basal*reaction_9_k1)
   EGF_EGFR = EGFR_turnover*pro_EGFR*reaction_1_basal/(EGFR_turnover*(reaction_1_k2 + reaction_9_k1) + reaction_1_basal*reaction_9_k1)
   pEGFR = EGFR_turnover*pro_EGFR*reaction_1_basal*reaction_9_k1/(reaction_4_k1*(EGFR_turnover*(reaction_1_k2 + reaction_9_k1) + reaction_1_basal*reaction_9_k1))
   Akt = init_Akt
   pEGFR_Akt = EGFR_turnover*init_Akt*pro_EGFR*reaction_1_basal*reaction_2_k1*reaction_9_k1/(reaction_4_k1*(reaction_2_k2 + reaction_3_k1)*(EGFR_turnover*(reaction_1_k2 + reaction_9_k1) + reaction_1_basal*reaction_9_k1))
   pAkt = EGFR_turnover*init_Akt*pro_EGFR*reaction_1_basal*reaction_2_k1*reaction_3_k1*reaction_9_k1/(reaction_4_k1*reaction_7_k1*(reaction_2_k2 + reaction_3_k1)*(EGFR_turnover*(reaction_1_k2 + reaction_9_k1) + reaction_1_basal*reaction_9_k1))
   S6 = init_S6
   pAkt_S6 = EGFR_turnover*init_Akt*init_S6*pro_EGFR*reaction_1_basal*reaction_2_k1*reaction_3_k1*reaction_5_k1*reaction_9_k1/(reaction_4_k1*reaction_7_k1*(reaction_2_k2 + reaction_3_k1)*(reaction_5_k2 + reaction_6_k1)*(EGFR_turnover*(reaction_1_k2 + reaction_9_k1) + reaction_1_basal*reaction_9_k1))
   pS6 = EGFR_turnover*init_Akt*init_S6*pro_EGFR*reaction_1_basal*reaction_2_k1*reaction_3_k1*reaction_5_k1*reaction_6_k1*reaction_9_k1/(reaction_4_k1*reaction_7_k1*reaction_8_k1*(reaction_2_k2 + reaction_3_k1)*(reaction_5_k2 + reaction_6_k1)*(EGFR_turnover*(reaction_1_k2 + reaction_9_k1) + reaction_1_basal*reaction_9_k1))

   [experimentaldata1]
   EGF = 1/10

   [experimentaldata2]
   EGF = 3/10

   [experimentaldata3]
   EGF = 1

   [experimentaldata4]
   EGF = 3

   [experimentaldata5]
   EGF = 10

   [experimentaldata6]
   EGF = 30

Conditions
----------

.. code-block:: text

   experimentaldata1
   experimentaldata2
   experimentaldata3
   experimentaldata4
   experimentaldata5
   experimentaldata6
