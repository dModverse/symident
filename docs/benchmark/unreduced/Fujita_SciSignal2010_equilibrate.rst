:orphan:

Fujita_SciSignal2010_equilibrate
================================

:doc:`Benchmark <../../benchmark>`, PEtab, before reduction

Reaction network model of EGF-induced EGFR, Akt and S6 phosphorylation in PC12 cells under
different EGF stimulation profiles.

:download:`PEtab problem <../files/unreduced_Fujita_SciSignal2010_equilibrate.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("unreduced_Fujita_SciSignal2010_equilibrate/Fujita_SciSignal2010_equilibrate.yaml")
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

   d/dt EGFR = -EGFR*EGFR_turnover - EGFR*(EGF_si_input*reaction_1_k1 + reaction_1_basal) + EGFR_turnover*pro_EGFR + EGF_EGFR*reaction_1_k2
   d/dt EGF_EGFR = EGFR*(EGF_si_input*reaction_1_k1 + reaction_1_basal) - EGF_EGFR*reaction_1_k2 - EGF_EGFR*reaction_9_k1
   d/dt pEGFR = -Akt*pEGFR*reaction_2_k1 + EGF_EGFR*reaction_9_k1 - pEGFR*reaction_4_k1 + pEGFR_Akt*reaction_2_k2 + pEGFR_Akt*reaction_3_k1
   d/dt Akt = -Akt*pEGFR*reaction_2_k1 + pAkt*reaction_7_k1 + pEGFR_Akt*reaction_2_k2
   d/dt pEGFR_Akt = Akt*pEGFR*reaction_2_k1 - pEGFR_Akt*reaction_2_k2 - pEGFR_Akt*reaction_3_k1
   d/dt pAkt = -S6*pAkt*reaction_5_k1 - pAkt*reaction_7_k1 + pAkt_S6*reaction_5_k2 + pAkt_S6*reaction_6_k1 + pEGFR_Akt*reaction_3_k1
   d/dt S6 = -S6*pAkt*reaction_5_k1 + pAkt_S6*reaction_5_k2 + pS6*reaction_8_k1
   d/dt pAkt_S6 = S6*pAkt*reaction_5_k1 - pAkt_S6*reaction_5_k2 - pAkt_S6*reaction_6_k1
   d/dt pS6 = pAkt_S6*reaction_6_k1 - pS6*reaction_8_k1
   d/dt EGF_si_input = 0

Observables
-----------

.. code-block:: text

   pEGFR_tot = scaleFactor_pEGFR*(pEGFR + pEGFR_Akt)
   pAkt_tot = scaleFactor_pAkt*(pAkt + pAkt_S6)
   pS6_tot = pS6*scaleFactor_pS6

Conserved totals
----------------

.. code-block:: text

   total1 = Akt + pAkt + pAkt_S6 + pEGFR_Akt
   total2 = S6 + pAkt_S6 + pS6

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state, one named like a conserved total
the value of the total; any other entry replaces a symbol of the equations.

.. code-block:: text

   total1 = init_Akt
   total2 = init_S6
   EGF_si_input = 0

Conditions
----------

.. code-block:: text

   preeq_noEGF__experimentaldata1
   preeq_noEGF__experimentaldata2
   preeq_noEGF__experimentaldata3
   preeq_noEGF__experimentaldata4
   preeq_noEGF__experimentaldata5
   preeq_noEGF__experimentaldata6

Events
------

.. code-block:: text

   t = 0: EGF_si_input = 1/10   [preeq_noEGF__experimentaldata1]
   t = 0: EGF_si_input = 3/10   [preeq_noEGF__experimentaldata2]
   t = 0: EGF_si_input = 1   [preeq_noEGF__experimentaldata3]
   t = 0: EGF_si_input = 3   [preeq_noEGF__experimentaldata4]
   t = 0: EGF_si_input = 10   [preeq_noEGF__experimentaldata5]
   t = 0: EGF_si_input = 30   [preeq_noEGF__experimentaldata6]

Settings
--------

Input states
   ``EGF_si_input``
Start
   at rest (``equilibrate``)
Totals
   one species per conserved total eliminated (``reduce_cq``)
