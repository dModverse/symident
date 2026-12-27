:orphan:

Brannmark_JBC2010_analytic
==========================

:doc:`Benchmark <../../benchmark>`, PEtab, before reduction

Reaction network model of insulin receptor and IRS1 phosphorylation with receptor endocytosis
and feedback in primary human adipocytes.

:download:`PEtab problem <../files/unreduced_Brannmark_JBC2010_analytic.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("unreduced_Brannmark_JBC2010_analytic/Brannmark_JBC2010_analytic.yaml")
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
     - total amounts, fixed at 10
     - replaced by init\_IR, init\_IRSiP and init\_XX, the initial values of IR, IRSiP and XX at rest, estimated

Result
------

.. code-block:: text

   Result:  rank 19 / 21  |  2 non-identifiable directions

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(init_IR)     :  + init_IR
         ξ(k21)         :  - k21
         ξ(k_IRP_1Step) :  - k_IRP_1Step

     X₂  (exact)
         ξ(init_IRSiP)    :  + init_IRSiP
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
     init_IR    = 1
     init_IRSiP = 1

   Sections:
     {X₁}  init_IR = 1
     {X₂}  init_IRSiP = 1
     summary(detailed=True) explains each section.

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt IR = -IR*k1a*(insulin_dose_1*si_step2 + insulin_dose_2*si_step1) - IR*k1aBasic + IRi*k1r + IRins*k1b + IRp*k1g
   d/dt IRins = IR*k1a*(insulin_dose_1*si_step2 + insulin_dose_2*si_step1) + IR*k1aBasic - IRins*k1b - IRins*k1c
   d/dt IRp = IRins*k1c - IRp*k1d - IRp*k1g
   d/dt IRiP = -IRiP*(XXp*k1f/(XXp + 1) + k1e) + IRp*k1d
   d/dt IRi = -IRi*k1r + IRiP*(XXp*k1f/(XXp + 1) + k1e)
   d/dt IRS = -IRS*k21*(IRiP*k22 + IRp) + IRSiP*km2
   d/dt IRSiP = IRS*k21*(IRiP*k22 + IRp) - IRSiP*km2
   d/dt XX = -IRSiP*XX*k3 + XXp*km3
   d/dt XXp = IRSiP*XX*k3 - XXp*km3
   d/dt si_step1 = 0
   d/dt si_step2 = 0

Observables
-----------

.. code-block:: text

   [Dose_0, Dose_001, Dose_01, Dose_1, Dose_3, Dose_10]
   IRS1_P_DosR = IRSiP*k_IRSiP_DosR

   [Dose_100]
   IRS1_P_DosR = IRSiP*k_IRSiP_DosR
   IR1_P = k_IRP_1Step*(IRiP + IRp)
   IRS1_P = IRSiP*k_IRSiP_1Step

   [TwoSteps]
   IRS1_P_2Step = IRSiP*k_IRSiP_2Step

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   IR = init_IR
   IRins = init_IR*k1aBasic/(k1b + k1c)
   IRp = init_IR*k1aBasic*k1c/((k1b + k1c)*(k1d + k1g))
   IRiP = init_IR*k1aBasic*k1c*k1d*(init_IRSiP*init_XX*k3/km3 + 1)/((k1b + k1c)*(k1d + k1g)*(init_IRSiP*init_XX*k1f*k3/km3 + k1e*(init_IRSiP*init_XX*k3/km3 + 1)))
   IRi = init_IR*k1aBasic*k1c*k1d/(k1r*(k1b + k1c)*(k1d + k1g))
   IRS = init_IRSiP*km2*(k1b + k1c)*(k1d + k1g)/(init_IR*k1aBasic*k1c*k21*(k1d*k22*(init_IRSiP*init_XX*k3/km3 + 1)/(init_IRSiP*init_XX*k1f*k3/km3 + k1e*(init_IRSiP*init_XX*k3/km3 + 1)) + 1))
   IRSiP = init_IRSiP
   XX = init_XX
   XXp = init_IRSiP*init_XX*k3/km3
   si_step2 = 1

   [Dose_0]
   insulin_dose_1 = 0
   insulin_dose_2 = 0
   si_step1 = 1

   [Dose_001]
   insulin_dose_1 = 1/100
   insulin_dose_2 = 0
   si_step1 = 1

   [Dose_01]
   insulin_dose_1 = 1/10
   insulin_dose_2 = 0
   si_step1 = 1

   [Dose_1]
   insulin_dose_1 = 3/10
   insulin_dose_2 = 0
   si_step1 = 1

   [Dose_3]
   insulin_dose_1 = 1
   insulin_dose_2 = 0
   si_step1 = 1

   [Dose_10]
   insulin_dose_1 = 10
   insulin_dose_2 = 0
   si_step1 = 1

   [Dose_100]
   insulin_dose_1 = 100
   insulin_dose_2 = 0
   si_step1 = 1

   [TwoSteps]
   insulin_dose_1 = 6/5
   insulin_dose_2 = 44/5
   si_step1 = 0

Conditions
----------

.. code-block:: text

   Dose_0
   Dose_001
   Dose_01
   Dose_1
   Dose_3
   Dose_10
   Dose_100
   TwoSteps

Events
------

.. code-block:: text

   t = 4: si_step1 = 1   [TwoSteps]
