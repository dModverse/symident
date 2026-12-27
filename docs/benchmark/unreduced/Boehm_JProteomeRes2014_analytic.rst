:orphan:

Boehm_JProteomeRes2014_analytic
===============================

:doc:`Benchmark <../../benchmark>`, PEtab, before reduction

Reaction network model of Epo-induced STAT5A/STAT5B phosphorylation and homo- and
heterodimerization, fitted to quantitative mass spectrometry data.

:download:`PEtab problem <../files/unreduced_Boehm_JProteomeRes2014_analytic.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("unreduced_Boehm_JProteomeRes2014_analytic/Boehm_JProteomeRes2014_analytic.yaml")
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
   * - ratio, total STAT5
     - fixed at 0.693 and 207.6
     - replaced by init\_STAT5A and init\_STAT5B, the initial values of STAT5A and STAT5B, estimated
   * - specC17
     - fixed at 0.107
     - estimated
   * - k\_basal
     - not in the model
     - basal phosphorylation without Epo, estimated

Result
------

.. code-block:: text

   Result:  rank 9 / 10  |  1 non-identifiable direction

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(init_STAT5A) :  + init_STAT5A
         ξ(init_STAT5B) :  + init_STAT5B
         ξ(k_basal)     :  - k_basal
         ξ(k_phos)      :  - k_phos

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 1 of 1 direction.

   Trafo (non-identity entries)
     init_STAT5A = 1

   Sections:
     {X₁}  init_STAT5A = 1
     summary(detailed=True) explains each section.

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt STAT5A = -2*STAT5A^2*(k_basal + k_phos*exp(-Epo_degradation_BaF3*time)/8000000) - STAT5A*STAT5B*(k_basal + k_phos*exp(-Epo_degradation_BaF3*time)/8000000) + k_exp_hetero*nucpApB + 2*k_exp_homo*nucpApA
   d/dt pApA = STAT5A^2*(k_basal + k_phos*exp(-Epo_degradation_BaF3*time)/8000000) - k_imp_homo*pApA
   d/dt STAT5B = -STAT5A*STAT5B*(k_basal + k_phos*exp(-Epo_degradation_BaF3*time)/8000000) - 2*STAT5B^2*(k_basal + k_phos*exp(-Epo_degradation_BaF3*time)/8000000) + k_exp_hetero*nucpApB + 2*k_exp_homo*nucpBpB
   d/dt pApB = STAT5A*STAT5B*(k_basal + k_phos*exp(-Epo_degradation_BaF3*time)/8000000) - k_imp_hetero*pApB
   d/dt pBpB = STAT5B^2*(k_basal + k_phos*exp(-Epo_degradation_BaF3*time)/8000000) - k_imp_homo*pBpB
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

   STAT5A = init_STAT5A
   pApA = init_STAT5A^2*k_basal/k_imp_homo
   STAT5B = init_STAT5B
   pApB = init_STAT5A*init_STAT5B*k_basal/k_imp_hetero
   pBpB = init_STAT5B^2*k_basal/k_imp_homo
   nucpApA = init_STAT5A^2*k_basal/k_exp_homo
   nucpApB = init_STAT5A*init_STAT5B*k_basal/k_exp_hetero
   nucpBpB = init_STAT5B^2*k_basal/k_exp_homo
