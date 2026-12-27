:orphan:

Schwen_PONE2014_trivial
=======================

:doc:`Benchmark <../../benchmark>`, PEtab, before reduction

Reaction network model of insulin binding, internalization and degradation in two
subpopulations of isolated hepatocytes with low and high insulin binding.

:download:`PEtab problem <../files/unreduced_Schwen_PONE2014_trivial.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("unreduced_Schwen_PONE2014_trivial/Schwen_PONE2014_trivial.yaml")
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
   * - init\_Rec1, init\_Rec2
     - ini\_R1 and the ratio ini\_R2fold, estimated
     - estimated
   * - share\_IR1
     - fixed at 0.605
     - estimated

Result
------

.. code-block:: text

   Result:  structurally locally identifiable (rank 29 / 29)

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt Ins = BoundUnspec*koff_unspec + IR1*kd1 + IR2*kd1*kd2fold - Ins*Rec1*ka1 - Ins*Rec2*ka1*ka2fold - Ins*kon_unspec
   d/dt Rec1 = IR1*kd1 + IR1in*kout_frag - Ins*Rec1*ka1
   d/dt IR1 = -IR1*kd1 - IR1*kin + IR1in*kout + Ins*Rec1*ka1
   d/dt Rec2 = IR2*kd1*kd2fold + IR2in*kout_frag - Ins*Rec2*ka1*ka2fold
   d/dt IR2 = -IR2*kd1*kd2fold - IR2*kin2 + IR2in*kout2 + Ins*Rec2*ka1*ka2fold
   d/dt BoundUnspec = -BoundUnspec*koff_unspec + Ins*kon_unspec
   d/dt IR1in = IR1*kin - IR1in*kout - IR1in*kout_frag
   d/dt IR2in = IR2*kin2 - IR2in*kout2 - IR2in*kout_frag
   d/dt InsulinFragments = IR1in*kout_frag + IR2in*kout_frag
   d/dt Uptake1 = -IR1*kd1 + Ins*Rec1*ka1
   d/dt Uptake2 = -IR2*kd1*kd2fold + Ins*Rec2*ka1*ka2fold

Observables
-----------

.. code-block:: text

   [elisa1_Ins0, elisa1_Ins10, elisa1_Ins10000]
   Insulin_obs1 = offset_nExpID1 + scaleElisa_nExpID1*(Ins + InsulinFragments*fragments)/(1 + (Ins + InsulinFragments*fragments)/km_nExpID1)

   [elisa2_Ins0, elisa2_Ins10, elisa2_Ins100]
   Insulin_obs2 = offset_nExpID2 + scaleElisa_nExpID2*(Ins + InsulinFragments*fragments)/(1 + (Ins + InsulinFragments*fragments)/km_nExpID2)

   [elisa3_Ins0, elisa3_Ins10, elisa3_Ins100]
   Insulin_obs3 = offset_nExpID3 + scaleElisa_nExpID3*(Ins + InsulinFragments*fragments)/(1 + (Ins + InsulinFragments*fragments)/km_nExpID3)

   [elisa4_Ins0, elisa4_Ins100, elisa4_Ins10000]
   Insulin_obs4 = offset_nExpID4 + scaleElisa_nExpID4*(Ins + InsulinFragments*fragments)/(1 + (Ins + InsulinFragments*fragments)/km_nExpID4)

   [facs_Ins0, facs_Ins0.1, facs_Ins1, facs_Ins10]
   IRsum_obs = scale*(offset + share_IR1*(IR1 + IR1in) + (1 - share_IR1)*(IR2 + IR2in))

   [facs_Ins100, facs_Ins1000, facs_Ins10000]
   IR1_obs = scale*(IR1 + IR1in + offset)
   IR2_obs = scale*(IR2 + IR2in + offset)

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   Rec1 = init_Rec1
   IR1 = 0
   Rec2 = init_Rec2
   IR2 = 0
   BoundUnspec = 0
   IR1in = 0
   IR2in = 0
   InsulinFragments = 0
   Uptake1 = 0
   Uptake2 = 0

   [elisa1_Ins0, elisa2_Ins0, elisa3_Ins0, elisa4_Ins0, facs_Ins0]
   Ins = 0

   [elisa1_Ins10, elisa2_Ins10, elisa3_Ins10, facs_Ins10]
   Ins = 10

   [elisa1_Ins10000, elisa4_Ins10000, facs_Ins10000]
   Ins = 10000

   [elisa2_Ins100, elisa3_Ins100, elisa4_Ins100, facs_Ins100]
   Ins = 100

   [facs_Ins0.1]
   Ins = 1/10

   [facs_Ins1]
   Ins = 1

   [facs_Ins1000]
   Ins = 1000

Conditions
----------

.. code-block:: text

   elisa1_Ins0
   elisa1_Ins10
   elisa1_Ins10000
   elisa2_Ins0
   elisa2_Ins10
   elisa2_Ins100
   elisa3_Ins0
   elisa3_Ins10
   elisa3_Ins100
   elisa4_Ins0
   elisa4_Ins100
   elisa4_Ins10000
   facs_Ins0
   facs_Ins0.1
   facs_Ins1
   facs_Ins10
   facs_Ins100
   facs_Ins1000
   facs_Ins10000
