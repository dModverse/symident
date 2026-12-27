:orphan:

Boehm_JProteomeRes2014
======================

:doc:`Benchmark <../../benchmark>`, PEtab, as published

Reaction network model of Epo-induced STAT5A/STAT5B phosphorylation and homo- and
heterodimerization, fitted to quantitative mass spectrometry data.

The problem is `Boehm_JProteomeRes2014 <https://github.com/Benchmarking-Initiative/Benchmark-Models-PEtab/tree/master/problems/Boehm_JProteomeRes2014>`__ of the PEtab benchmark collection,
unchanged.

:download:`PEtab problem <../files/original_Boehm_JProteomeRes2014.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("original_Boehm_JProteomeRes2014/problem.yaml")
   res = si.detect(m, reconstruct=True)
   print(res)
   if not res.identifiable:
       print(res.reduce())

Result
------

.. code-block:: text

   Result:  structurally locally identifiable (rank 6 / 6)

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt STAT5A = -STAT5A^2*k_phos*exp(-Epo_degradation_BaF3*time)/4000000 - STAT5A*STAT5B*k_phos*exp(-Epo_degradation_BaF3*time)/8000000 + 9*k_exp_hetero*nucpApB/28 + 9*k_exp_homo*nucpApA/14
   d/dt STAT5B = -STAT5A*STAT5B*k_phos*exp(-Epo_degradation_BaF3*time)/8000000 - STAT5B^2*k_phos*exp(-Epo_degradation_BaF3*time)/4000000 + 9*k_exp_hetero*nucpApB/28 + 9*k_exp_homo*nucpBpB/14
   d/dt pApB = STAT5A*STAT5B*k_phos*exp(-Epo_degradation_BaF3*time)/8000000 - k_imp_hetero*pApB
   d/dt pApA = STAT5A^2*k_phos*exp(-Epo_degradation_BaF3*time)/8000000 - k_imp_homo*pApA
   d/dt pBpB = STAT5B^2*k_phos*exp(-Epo_degradation_BaF3*time)/8000000 - k_imp_homo*pBpB
   d/dt nucpApA = -k_exp_homo*nucpApA + 28*k_imp_homo*pApA/9
   d/dt nucpApB = -k_exp_hetero*nucpApB + 28*k_imp_hetero*pApB/9
   d/dt nucpBpB = -k_exp_homo*nucpBpB + 28*k_imp_homo*pBpB/9

Observables
-----------

.. code-block:: text

   pSTAT5A_rel = (107*pApA/5 + 100*pApB)/(107*STAT5A/1000 + 107*pApA/500 + pApB)
   pSTAT5B_rel = (-100*pApB - 893*pBpB/5)/(-893*STAT5B/1000 - pApB - 893*pBpB/500)
   rSTAT5A_rel = (107*STAT5A/10 + 107*pApA/5 + 100*pApB)/(107*STAT5A/1000 + 893*STAT5B/1000 + 107*pApA/500 + 2*pApB + 893*pBpB/500)

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   STAT5A = 359667/2500
   STAT5B = 159333/2500
   pApB = 0
   pApA = 0
   pBpB = 0
   nucpApA = 0
   nucpApB = 0
   nucpBpB = 0
