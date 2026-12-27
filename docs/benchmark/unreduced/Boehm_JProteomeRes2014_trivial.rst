:orphan:

Boehm_JProteomeRes2014_trivial
==============================

:doc:`Benchmark <../../benchmark>`, PEtab, before reduction

Reaction network model of Epo-induced STAT5A/STAT5B phosphorylation and homo- and
heterodimerization, fitted to quantitative mass spectrometry data.

:download:`PEtab problem <../files/unreduced_Boehm_JProteomeRes2014_trivial.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("unreduced_Boehm_JProteomeRes2014_trivial/Boehm_JProteomeRes2014_trivial.yaml")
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

Result
------

.. code-block:: text

   Result:  structurally locally identifiable (rank 8 / 8)

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt STAT5A = -STAT5A^2*k_phos*exp(-Epo_degradation_BaF3*time)/4000000 - STAT5A*STAT5B*k_phos*exp(-Epo_degradation_BaF3*time)/8000000 + k_exp_hetero*nucpApB + 2*k_exp_homo*nucpApA
   d/dt pApA = STAT5A^2*k_phos*exp(-Epo_degradation_BaF3*time)/8000000 - k_imp_homo*pApA
   d/dt STAT5B = -STAT5A*STAT5B*k_phos*exp(-Epo_degradation_BaF3*time)/8000000 - STAT5B^2*k_phos*exp(-Epo_degradation_BaF3*time)/4000000 + k_exp_hetero*nucpApB + 2*k_exp_homo*nucpBpB
   d/dt pApB = STAT5A*STAT5B*k_phos*exp(-Epo_degradation_BaF3*time)/8000000 - k_imp_hetero*pApB
   d/dt pBpB = STAT5B^2*k_phos*exp(-Epo_degradation_BaF3*time)/8000000 - k_imp_homo*pBpB
   d/dt nucpApA = -k_exp_homo*nucpApA + k_imp_homo*pApA
   d/dt nucpApB = -k_exp_hetero*nucpApB + k_imp_hetero*pApB
   d/dt nucpBpB = -k_exp_homo*nucpBpB + k_imp_homo*pBpB

Observables
-----------

.. code-block:: text

   pSTAT5A_rel = (200*pApA*specC17 + 100*pApB)/(STAT5A*specC17 + 2*pApA*specC17 + pApB)
   pSTAT5B_rel = (100*pApB + 100*pBpB*(2 - 2*specC17))/(STAT5B*(1 - specC17) + pApB + pBpB*(2 - 2*specC17))
   rSTAT5A_rel = (100*STAT5A*specC17 + 200*pApA*specC17 + 100*pApB)/(STAT5A*specC17 + STAT5B*(1 - specC17) + 2*pApA*specC17 + 2*pApB + pBpB*(2 - 2*specC17))

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   STAT5A = 1038*ratio/5
   pApA = 0
   STAT5B = 1038/5 - 1038*ratio/5
   pApB = 0
   pBpB = 0
   nucpApA = 0
   nucpApB = 0
   nucpBpB = 0
