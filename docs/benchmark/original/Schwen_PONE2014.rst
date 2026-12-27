:orphan:

Schwen_PONE2014
===============

:doc:`Benchmark <../../benchmark>`, PEtab, as published

Reaction network model of insulin binding, internalization and degradation in two
subpopulations of isolated hepatocytes with low and high insulin binding.

The problem is `Schwen_PONE2014 <https://github.com/Benchmarking-Initiative/Benchmark-Models-PEtab/tree/master/problems/Schwen_PONE2014>`__ of the PEtab benchmark collection,
unchanged.

:download:`PEtab problem <../files/original_Schwen_PONE2014.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("original_Schwen_PONE2014/problem.yaml")
   res = si.detect(m, reconstruct=True)
   print(res)
   if not res.identifiable:
       print(res.reduce())

Result
------

.. code-block:: text

   Result:  structurally locally identifiable (rank 28 / 28)

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt Ins = BoundUnspec*koff_unspec + IR1*kd1 + IR2*kd1*kd2fold - Ins*Rec1*ka1 - Ins*Rec2*ka1*ka2fold - Ins*kon_unspec
   d/dt Rec1 = IR1*kd1 + IR1in*kout_frag - Ins*Rec1*ka1
   d/dt Rec2 = IR2*kd1*kd2fold + IR2in*kout_frag - Ins*Rec2*ka1*ka2fold
   d/dt IR1 = -IR1*kd1 - IR1*kin + IR1in*kout + Ins*Rec1*ka1
   d/dt IR2 = -IR2*kd1*kd2fold - IR2*kin2 + IR2in*kout2 + Ins*Rec2*ka1*ka2fold
   d/dt IR1in = IR1*kin - IR1in*kout - IR1in*kout_frag
   d/dt IR2in = IR2*kin2 - IR2in*kout2 - IR2in*kout_frag
   d/dt Uptake1 = -IR1*kd1 + Ins*Rec1*ka1
   d/dt Uptake2 = -IR2*kd1*kd2fold + Ins*Rec2*ka1*ka2fold
   d/dt InsulinFragments = IR1in*kout_frag + IR2in*kout_frag
   d/dt BoundUnspec = -BoundUnspec*koff_unspec + Ins*kon_unspec

Observables
-----------

.. code-block:: text

   [model1_data1, model1_data2, model1_data3, model1_data4]
   observable_IRsum = scale*(121*IR1/200 + 121*IR1in/200 + 79*IR2/200 + 79*IR2in/200 + offset)

   [model1_data10, model1_data8, model1_data9]
   observable_Insulin = offset_nExpID1 + scaleElisa_nExpID1*(Ins + InsulinFragments*fragments)/(1 + (Ins + InsulinFragments*fragments)/km_nExpID1)

   [model1_data11, model1_data12, model1_data13]
   observable_Insulin = offset_nExpID2 + scaleElisa_nExpID2*(Ins + InsulinFragments*fragments)/(1 + (Ins + InsulinFragments*fragments)/km_nExpID2)

   [model1_data14, model1_data15, model1_data16]
   observable_Insulin = offset_nExpID3 + scaleElisa_nExpID3*(Ins + InsulinFragments*fragments)/(1 + (Ins + InsulinFragments*fragments)/km_nExpID3)

   [model1_data17, model1_data18, model1_data19]
   observable_Insulin = offset_nExpID4 + scaleElisa_nExpID4*(Ins + InsulinFragments*fragments)/(1 + (Ins + InsulinFragments*fragments)/km_nExpID4)

   [model1_data5, model1_data6, model1_data7]
   observable_IR1 = scale*(IR1 + IR1in + offset)
   observable_IR2 = scale*(IR2 + IR2in + offset)

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   Rec1 = ini_R1
   Rec2 = ini_R1*ini_R2fold
   IR1 = 0
   IR2 = 0
   IR1in = 0
   IR2in = 0
   Uptake1 = 0
   Uptake2 = 0
   InsulinFragments = 0
   BoundUnspec = 0

   [model1_data1, model1_data11, model1_data14, model1_data17, model1_data8]
   Ins = 0

   [model1_data10, model1_data19, model1_data7]
   Ins = 10000

   [model1_data12, model1_data15, model1_data4, model1_data9]
   Ins = 10

   [model1_data13, model1_data16, model1_data18, model1_data5]
   Ins = 100

   [model1_data2]
   Ins = 1/10

   [model1_data3]
   Ins = 1

   [model1_data6]
   Ins = 1000

Conditions
----------

.. code-block:: text

   model1_data1
   model1_data10
   model1_data11
   model1_data12
   model1_data13
   model1_data14
   model1_data15
   model1_data16
   model1_data17
   model1_data18
   model1_data19
   model1_data2
   model1_data3
   model1_data4
   model1_data5
   model1_data6
   model1_data7
   model1_data8
   model1_data9
