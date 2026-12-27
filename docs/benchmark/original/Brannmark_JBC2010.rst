:orphan:

Brannmark_JBC2010
=================

:doc:`Benchmark <../../benchmark>`, PEtab, as published

Reaction network model of insulin receptor and IRS1 phosphorylation with receptor endocytosis
and feedback in primary human adipocytes.

The problem is `Brannmark_JBC2010 <https://github.com/Benchmarking-Initiative/Benchmark-Models-PEtab/tree/master/problems/Brannmark_JBC2010>`__ of the PEtab benchmark collection,
unchanged.

:download:`PEtab problem <../files/original_Brannmark_JBC2010.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("original_Brannmark_JBC2010/problem.yaml")
   res = si.detect(m, reconstruct=True)
   print(res)
   if not res.identifiable:
       print(res.reduce())

Result
------

.. code-block:: text

   Result:  structurally locally identifiable (rank 18 / 18)

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt IR = -IR*k1a*(insulin_dose_1_si_input*si_step2 + insulin_dose_2_si_input*si_step1) - IR*k1aBasic + IRi*k1r + IRins*k1b + IRp*k1g
   d/dt IRins = IR*k1a*(insulin_dose_1_si_input*si_step2 + insulin_dose_2_si_input*si_step1) + IR*k1aBasic - IRins*k1b - IRins*k1c
   d/dt IRp = IRins*k1c - IRp*k1d - IRp*k1g
   d/dt IRiP = -IRiP*(Xp*k1f/(Xp + 1) + k1e) + IRp*k1d
   d/dt IRi = -IRi*k1r + IRiP*(Xp*k1f/(Xp + 1) + k1e)
   d/dt IRS = -IRS*k21*(IRiP*k22 + IRp) + IRSiP*km2
   d/dt IRSiP = IRS*k21*(IRiP*k22 + IRp) - IRSiP*km2
   d/dt X = -IRSiP*X*k3 + Xp*km3
   d/dt Xp = IRSiP*X*k3 - Xp*km3
   d/dt si_step1 = 0
   d/dt si_step2 = 0
   d/dt insulin_dose_1_si_input = 0
   d/dt insulin_dose_2_si_input = 0

Observables
-----------

.. code-block:: text

   [Dose_0__Dose_0, Dose_0__Dose_001, Dose_0__Dose_01, Dose_0__Dose_1, Dose_0__Dose_3, Dose_0__Dose_10]
   IRS1_P_DosR = IRSiP*k_IRSiP_DosR

   [Dose_0__Dose_100]
   IRS1_P_DosR = IRSiP*k_IRSiP_DosR
   IR1_P = k_IRP_1Step*(IRiP + IRp)
   IRS1_P = IRSiP*k_IRSiP_1Step

   [Dose_0__TwoSteps]
   IRS1_P = IRSiP*k_IRSiP_2Step

Conserved totals
----------------

.. code-block:: text

   total1 = IR + IRi + IRiP + IRins + IRp
   total2 = IRS + IRSiP
   total3 = X + Xp

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state, one named like a conserved total
the value of the total; any other entry replaces a symbol of the equations.

.. code-block:: text

   total1 = 100000000000000136916181/10000000000000000000000
   total2 = 5000000000000003/500000000000000
   total3 = 625000000000000493/62500000000000000
   insulin_dose_1_si_input = 0
   insulin_dose_2_si_input = 0
   si_step1 = 0
   si_step2 = 0

Conditions
----------

.. code-block:: text

   Dose_0__Dose_0
   Dose_0__Dose_001
   Dose_0__Dose_01
   Dose_0__Dose_1
   Dose_0__Dose_3
   Dose_0__Dose_10
   Dose_0__Dose_100
   Dose_0__TwoSteps

Events
------

.. code-block:: text

   t = 0: si_step1 = 1   [Dose_0__Dose_0]
   t = 0: si_step2 = 1   [Dose_0__Dose_0]
   t = 0: insulin_dose_1_si_input = 0   [Dose_0__Dose_0]
   t = 0: insulin_dose_2_si_input = 0   [Dose_0__Dose_0]
   t = 0: si_step1 = 1   [Dose_0__Dose_001]
   t = 0: si_step2 = 1   [Dose_0__Dose_001]
   t = 0: insulin_dose_1_si_input = 1/100   [Dose_0__Dose_001]
   t = 0: insulin_dose_2_si_input = 0   [Dose_0__Dose_001]
   t = 0: si_step1 = 1   [Dose_0__Dose_01]
   t = 0: si_step2 = 1   [Dose_0__Dose_01]
   t = 0: insulin_dose_1_si_input = 1/10   [Dose_0__Dose_01]
   t = 0: insulin_dose_2_si_input = 0   [Dose_0__Dose_01]
   t = 0: si_step1 = 1   [Dose_0__Dose_1]
   t = 0: si_step2 = 1   [Dose_0__Dose_1]
   t = 0: insulin_dose_1_si_input = 3/10   [Dose_0__Dose_1]
   t = 0: insulin_dose_2_si_input = 0   [Dose_0__Dose_1]
   t = 0: si_step1 = 1   [Dose_0__Dose_3]
   t = 0: si_step2 = 1   [Dose_0__Dose_3]
   t = 0: insulin_dose_1_si_input = 1   [Dose_0__Dose_3]
   t = 0: insulin_dose_2_si_input = 0   [Dose_0__Dose_3]
   t = 0: si_step1 = 1   [Dose_0__Dose_10]
   t = 0: si_step2 = 1   [Dose_0__Dose_10]
   t = 0: insulin_dose_1_si_input = 10   [Dose_0__Dose_10]
   t = 0: insulin_dose_2_si_input = 0   [Dose_0__Dose_10]
   t = 0: si_step1 = 1   [Dose_0__Dose_100]
   t = 0: si_step2 = 1   [Dose_0__Dose_100]
   t = 0: insulin_dose_1_si_input = 100   [Dose_0__Dose_100]
   t = 0: insulin_dose_2_si_input = 0   [Dose_0__Dose_100]
   t = 4: si_step1 = 1   [Dose_0__TwoSteps]
   t = 0: si_step2 = 1   [Dose_0__TwoSteps]
   t = 0: insulin_dose_1_si_input = 6/5   [Dose_0__TwoSteps]
   t = 0: insulin_dose_2_si_input = 44/5   [Dose_0__TwoSteps]

Settings
--------

Input states
   ``insulin_dose_1_si_input, insulin_dose_2_si_input, si_step1, si_step2``
Start
   at rest (``equilibrate``)
Totals
   one species per conserved total eliminated (``reduce_cq``)
