:orphan:

Boehm_JProteomeRes2014_equilibrate
==================================

:doc:`Benchmark <../../benchmark>`, PEtab, before reduction

Reaction network model of Epo-induced STAT5A/STAT5B phosphorylation and homo- and
heterodimerization, fitted to quantitative mass spectrometry data.

:download:`PEtab problem <../files/unreduced_Boehm_JProteomeRes2014_equilibrate.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("unreduced_Boehm_JProteomeRes2014_equilibrate/Boehm_JProteomeRes2014_equilibrate.yaml")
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
   * - ratio
     - fixed at 0.693
     - estimated
   * - specC17
     - fixed at 0.107
     - estimated
   * - k\_basal
     - not in the model
     - basal phosphorylation without Epo, estimated

Result
------

Open: rank verified. The resting balances have several interior solutions modulo the primes.
The rank is that of the solution taken, and it is not shown that the preequilibration reaches a
solution of this rank. No cap is involved.

.. code-block:: text

   Result:  structurally locally identifiable (rank 9 / 9)
            The rank is verified, not proven: full rank at a point, on the
            resting branch taken; the branch the preequilibration reaches is not
            shown to have this rank (resting states STAT5A, STAT5B, nucpApB,
            pApA, pApB, pBpB: several interior roots modulo p, all conjugate over
            Q(theta) provided the eliminant over Q(theta) has the largest degree
            seen (the degree hypothesis), so the one taken has the rank of each).

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt STAT5A = -2*STAT5A^2*(epo_level_si_input*k_phos*exp(-Epo_degradation_BaF3*time) + k_basal) - STAT5A*STAT5B*(epo_level_si_input*k_phos*exp(-Epo_degradation_BaF3*time) + k_basal) + k_exp_hetero*nucpApB + 2*k_exp_homo*nucpApA
   d/dt pApA = STAT5A^2*(epo_level_si_input*k_phos*exp(-Epo_degradation_BaF3*time) + k_basal) - k_imp_homo*pApA
   d/dt STAT5B = -STAT5A*STAT5B*(epo_level_si_input*k_phos*exp(-Epo_degradation_BaF3*time) + k_basal) - 2*STAT5B^2*(epo_level_si_input*k_phos*exp(-Epo_degradation_BaF3*time) + k_basal) + k_exp_hetero*nucpApB + 2*k_exp_homo*nucpBpB
   d/dt pApB = STAT5A*STAT5B*(epo_level_si_input*k_phos*exp(-Epo_degradation_BaF3*time) + k_basal) - k_imp_hetero*pApB
   d/dt pBpB = STAT5B^2*(epo_level_si_input*k_phos*exp(-Epo_degradation_BaF3*time) + k_basal) - k_imp_homo*pBpB
   d/dt nucpApA = -k_exp_homo*nucpApA + k_imp_homo*pApA
   d/dt nucpApB = -k_exp_hetero*nucpApB + k_imp_hetero*pApB
   d/dt nucpBpB = -k_exp_homo*nucpBpB + k_imp_homo*pBpB
   d/dt epo_level_si_input = 0

Observables
-----------

.. code-block:: text

   pSTAT5A_rel = (200*pApA*specC17 + 100*pApB)/(STAT5A*specC17 + 2*pApA*specC17 + pApB)
   pSTAT5B_rel = (100*pApB + 100*pBpB*(2 - 2*specC17))/(STAT5B*(1 - specC17) + pApB + pBpB*(2 - 2*specC17))
   rSTAT5A_rel = (100*STAT5A*specC17 + 200*pApA*specC17 + 100*pApB)/(STAT5A*specC17 + STAT5B*(1 - specC17) + 2*pApA*specC17 + 2*pApB + pBpB*(2 - 2*specC17))

Conserved totals
----------------

.. code-block:: text

   total1 = STAT5A + 2*nucpApA + nucpApB + 2*pApA + pApB
   total2 = STAT5B + nucpApB + 2*nucpBpB + pApB + 2*pBpB

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state, one named like a conserved total
the value of the total; any other entry replaces a symbol of the equations.

.. code-block:: text

   total1 = 1038*ratio/5
   total2 = 1038/5 - 1038*ratio/5
   epo_level_si_input = 0

Events
------

.. code-block:: text

   t = 0: epo_level_si_input = 1/8000000

Settings
--------

Input states
   ``epo_level_si_input``
Start
   at rest (``equilibrate``)
Totals
   one species per conserved total eliminated (``reduce_cq``)
