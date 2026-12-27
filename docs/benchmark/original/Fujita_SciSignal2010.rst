:orphan:

Fujita_SciSignal2010
====================

:doc:`Benchmark <../../benchmark>`, PEtab, as published

Reaction network model of EGF-induced EGFR, Akt and S6 phosphorylation in PC12 cells under
different EGF stimulation profiles.

The problem is `Fujita_SciSignal2010 <https://github.com/Benchmarking-Initiative/Benchmark-Models-PEtab/tree/master/problems/Fujita_SciSignal2010>`__ of the PEtab benchmark collection,
unchanged.

:download:`PEtab problem <../files/original_Fujita_SciSignal2010.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("original_Fujita_SciSignal2010/problem.yaml")
   res = si.detect(m, reconstruct=True)
   print(res)
   if not res.identifiable:
       print(res.reduce())

Result
------

.. code-block:: text

   Result:  structurally locally identifiable (rank 19 / 19)

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt EGFR = -EGFR*EGFR_turnover - EGFR*reaction_1_k1*(-EGF_0*si_step1 + EGF_0) + 68190*EGFR_turnover + EGF_EGFR*reaction_1_k2
   d/dt pEGFR = -Akt*pEGFR*reaction_2_k1 + EGF_EGFR*reaction_9_k1 - pEGFR*reaction_4_k1 + pEGFR_Akt*reaction_2_k2 + pEGFR_Akt*reaction_3_k1
   d/dt pEGFR_Akt = Akt*pEGFR*reaction_2_k1 - pEGFR_Akt*reaction_2_k2 - pEGFR_Akt*reaction_3_k1
   d/dt Akt = -Akt*pEGFR*reaction_2_k1 + pAkt*reaction_7_k1 + pEGFR_Akt*reaction_2_k2
   d/dt pAkt = -S6*pAkt*reaction_5_k1 - pAkt*reaction_7_k1 + pAkt_S6*reaction_5_k2 + pAkt_S6*reaction_6_k1 + pEGFR_Akt*reaction_3_k1
   d/dt S6 = -S6*pAkt*reaction_5_k1 + pAkt_S6*reaction_5_k2 + pS6*reaction_8_k1
   d/dt pAkt_S6 = S6*pAkt*reaction_5_k1 - pAkt_S6*reaction_5_k2 - pAkt_S6*reaction_6_k1
   d/dt pS6 = pAkt_S6*reaction_6_k1 - pS6*reaction_8_k1
   d/dt EGF_EGFR = EGFR*reaction_1_k1*(-EGF_0*si_step1 + EGF_0) - EGF_EGFR*reaction_1_k2 - EGF_EGFR*reaction_9_k1
   d/dt si_step1 = 0

Observables
-----------

.. code-block:: text

   pEGFR_tot = scaling_pEGFR_tot*(pEGFR + pEGFR_Akt)
   pAkt_tot = scaling_pAkt_tot*(pAkt + pAkt_S6)
   pS6_tot = pS6*scaling_pS6_tot

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   EGFR = init_EGFR
   pEGFR = 0
   pEGFR_Akt = 0
   Akt = init_AKT
   pAkt = 0
   S6 = init_S6
   pAkt_S6 = 0
   pS6 = 0
   EGF_EGFR = 0
   si_step1 = 0

   [condition_step_00_1]
   EGF_0 = 1/10

   [condition_step_00_3]
   EGF_0 = 3/10

   [condition_step_01_0]
   EGF_0 = 1

   [condition_step_03_0]
   EGF_0 = 3

   [condition_step_10_0]
   EGF_0 = 10

   [condition_step_30_0]
   EGF_0 = 30

Conditions
----------

.. code-block:: text

   condition_step_00_1
   condition_step_00_3
   condition_step_01_0
   condition_step_03_0
   condition_step_10_0
   condition_step_30_0

Events
------

.. code-block:: text

   t = 3600: si_step1 = 1   [condition_step_00_1]
   t = 3600: si_step1 = 1   [condition_step_00_3]
   t = 3600: si_step1 = 1   [condition_step_01_0]
   t = 3600: si_step1 = 1   [condition_step_03_0]
   t = 3600: si_step1 = 1   [condition_step_10_0]
   t = 3600: si_step1 = 1   [condition_step_30_0]
