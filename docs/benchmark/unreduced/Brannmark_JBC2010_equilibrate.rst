:orphan:

Brannmark_JBC2010_equilibrate
=============================

:doc:`Benchmark <../../benchmark>`, PEtab, before reduction

Reaction network model of insulin receptor and IRS1 phosphorylation with receptor endocytosis
and feedback in primary human adipocytes.

:download:`PEtab problem <../files/unreduced_Brannmark_JBC2010_equilibrate.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("unreduced_Brannmark_JBC2010_equilibrate/Brannmark_JBC2010_equilibrate.yaml")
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
   * - init\_IR, init\_IRS, init\_XX
     - fixed at 10
     - estimated

Result
------

Open: rank verified. The resting balances have several interior solutions modulo the primes.
The rank is that of the solution taken, and it is not shown that the preequilibration reaches a
solution of this rank. No cap is involved.

.. code-block:: text

   Result:  rank 19 / 21  |  2 non-identifiable directions
            The rank is verified, not proven: proven symmetries, on the resting
            branch taken; the branch the preequilibration reaches is not shown to
            have this rank (resting states IRSiP, IRi, IRiP, IRins, IRp, XXp:
            several interior roots modulo p, the first is taken; the factor over
            Q is not determined).

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(init_IR)     :  + init_IR
         ξ(k21)         :  - k21
         ξ(k_IRP_1Step) :  - k_IRP_1Step

     X₂  (exact)
         ξ(init_IRS)      :  + init_IRS
         ξ(k3)            :  - k3
         ξ(k_IRSiP_1Step) :  - k_IRSiP_1Step
         ξ(k_IRSiP_2Step) :  - k_IRSiP_2Step
         ξ(k_IRSiP_DosR)  :  - k_IRSiP_DosR

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 2 of 2 directions.

   Trafo (non-identity entries)
     init_IR  = 1
     init_IRS = 1

   Sections:
     {X₁}  init_IR = 1
     {X₂}  init_IRS = 1
     summary(detailed=True) explains each section.

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt IR = -IR*k1a*(insulin_dose_1_si_input*si_step2 + insulin_dose_2_si_input*si_step1) - IR*k1aBasic + IRi*k1r + IRins*k1b + IRp*k1g
   d/dt IRins = IR*k1a*(insulin_dose_1_si_input*si_step2 + insulin_dose_2_si_input*si_step1) + IR*k1aBasic - IRins*k1b - IRins*k1c
   d/dt IRp = IRins*k1c - IRp*k1d - IRp*k1g
   d/dt IRiP = -IRiP*(XXp*k1f/(XXp + 1) + k1e) + IRp*k1d
   d/dt IRi = -IRi*k1r + IRiP*(XXp*k1f/(XXp + 1) + k1e)
   d/dt IRS = -IRS*k21*(IRiP*k22 + IRp) + IRSiP*km2
   d/dt IRSiP = IRS*k21*(IRiP*k22 + IRp) - IRSiP*km2
   d/dt XX = -IRSiP*XX*k3 + XXp*km3
   d/dt XXp = IRSiP*XX*k3 - XXp*km3
   d/dt si_step1 = 0
   d/dt si_step2 = 0
   d/dt insulin_dose_1_si_input = 0
   d/dt insulin_dose_2_si_input = 0

Observables
-----------

.. code-block:: text

   [preeq_noInsulin__Dose_0, preeq_noInsulin__Dose_001, preeq_noInsulin__Dose_01, preeq_noInsulin__Dose_1, preeq_noInsulin__Dose_3, preeq_noInsulin__Dose_10]
   IRS1_P_DosR = IRSiP*k_IRSiP_DosR

   [preeq_noInsulin__Dose_100]
   IRS1_P_DosR = IRSiP*k_IRSiP_DosR
   IR1_P = k_IRP_1Step*(IRiP + IRp)
   IRS1_P = IRSiP*k_IRSiP_1Step

   [preeq_noInsulin__TwoSteps]
   IRS1_P_2Step = IRSiP*k_IRSiP_2Step

Conserved totals
----------------

.. code-block:: text

   total1 = IR + IRi + IRiP + IRins + IRp
   total2 = IRS + IRSiP
   total3 = XX + XXp

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state, one named like a conserved total
the value of the total; any other entry replaces a symbol of the equations.

.. code-block:: text

   total1 = init_IR
   total2 = init_IRS
   total3 = init_XX
   insulin_dose_1_si_input = 0
   insulin_dose_2_si_input = 0
   si_step1 = 0
   si_step2 = 0

Conditions
----------

.. code-block:: text

   preeq_noInsulin__Dose_0
   preeq_noInsulin__Dose_001
   preeq_noInsulin__Dose_01
   preeq_noInsulin__Dose_1
   preeq_noInsulin__Dose_3
   preeq_noInsulin__Dose_10
   preeq_noInsulin__Dose_100
   preeq_noInsulin__TwoSteps

Events
------

.. code-block:: text

   t = 0: si_step1 = 1   [preeq_noInsulin__Dose_0]
   t = 0: si_step2 = 1   [preeq_noInsulin__Dose_0]
   t = 0: insulin_dose_1_si_input = 0   [preeq_noInsulin__Dose_0]
   t = 0: insulin_dose_2_si_input = 0   [preeq_noInsulin__Dose_0]
   t = 0: si_step1 = 1   [preeq_noInsulin__Dose_001]
   t = 0: si_step2 = 1   [preeq_noInsulin__Dose_001]
   t = 0: insulin_dose_1_si_input = 1/100   [preeq_noInsulin__Dose_001]
   t = 0: insulin_dose_2_si_input = 0   [preeq_noInsulin__Dose_001]
   t = 0: si_step1 = 1   [preeq_noInsulin__Dose_01]
   t = 0: si_step2 = 1   [preeq_noInsulin__Dose_01]
   t = 0: insulin_dose_1_si_input = 1/10   [preeq_noInsulin__Dose_01]
   t = 0: insulin_dose_2_si_input = 0   [preeq_noInsulin__Dose_01]
   t = 0: si_step1 = 1   [preeq_noInsulin__Dose_1]
   t = 0: si_step2 = 1   [preeq_noInsulin__Dose_1]
   t = 0: insulin_dose_1_si_input = 3/10   [preeq_noInsulin__Dose_1]
   t = 0: insulin_dose_2_si_input = 0   [preeq_noInsulin__Dose_1]
   t = 0: si_step1 = 1   [preeq_noInsulin__Dose_3]
   t = 0: si_step2 = 1   [preeq_noInsulin__Dose_3]
   t = 0: insulin_dose_1_si_input = 1   [preeq_noInsulin__Dose_3]
   t = 0: insulin_dose_2_si_input = 0   [preeq_noInsulin__Dose_3]
   t = 0: si_step1 = 1   [preeq_noInsulin__Dose_10]
   t = 0: si_step2 = 1   [preeq_noInsulin__Dose_10]
   t = 0: insulin_dose_1_si_input = 10   [preeq_noInsulin__Dose_10]
   t = 0: insulin_dose_2_si_input = 0   [preeq_noInsulin__Dose_10]
   t = 0: si_step1 = 1   [preeq_noInsulin__Dose_100]
   t = 0: si_step2 = 1   [preeq_noInsulin__Dose_100]
   t = 0: insulin_dose_1_si_input = 100   [preeq_noInsulin__Dose_100]
   t = 0: insulin_dose_2_si_input = 0   [preeq_noInsulin__Dose_100]
   t = 4: si_step1 = 1   [preeq_noInsulin__TwoSteps]
   t = 0: si_step2 = 1   [preeq_noInsulin__TwoSteps]
   t = 0: insulin_dose_1_si_input = 6/5   [preeq_noInsulin__TwoSteps]
   t = 0: insulin_dose_2_si_input = 44/5   [preeq_noInsulin__TwoSteps]

Settings
--------

Input states
   ``insulin_dose_1_si_input, insulin_dose_2_si_input, si_step1, si_step2``
Start
   at rest (``equilibrate``)
Totals
   one species per conserved total eliminated (``reduce_cq``)
