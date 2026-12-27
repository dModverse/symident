:orphan:

Weber_BMC2015
=============

:doc:`Benchmark <../../benchmark>`, PEtab, as published

Reaction network model of interactions of protein kinase D, a lipid kinase (PI4KIIIbeta) and a
ceramide transfer protein (CERT) at the trans-Golgi network.

The problem is `Weber_BMC2015 <https://github.com/Benchmarking-Initiative/Benchmark-Models-PEtab/tree/master/problems/Weber_BMC2015>`__ of the PEtab benchmark collection,
unchanged.

:download:`PEtab problem <../files/original_Weber_BMC2015.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("original_Weber_BMC2015/problem.yaml")
   res = si.detect(m, reconstruct=True)
   print(res)
   if not res.identifiable:
       print(res.reduce())

Result
------

.. code-block:: text

   Result:  structurally locally identifiable (rank 31 / 31)

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt PKD = -CERTERa*PI4K3Ba*PKD*p11*p31/((PI4K3Ba + m31)*(CERTERa*PI4K3Ba*p31/(PI4K3Ba + m31) + m11)) - PKD*a11 - PKD*p12*(PdBu_dose_si_input*pu5*si_step2 + 1) + PKDDAGa*p13*(kb_NB142_70_dose_si_input*pu6*si_step1 + 1) + s12
   d/dt PKDDAGa = CERTERa*PI4K3Ba*PKD*p11*p31/((PI4K3Ba + m31)*(CERTERa*PI4K3Ba*p31/(PI4K3Ba + m31) + m11)) + PKD*p12*(PdBu_dose_si_input*pu5*si_step2 + 1) - PKDDAGa*a12 - PKDDAGa*p13*(kb_NB142_70_dose_si_input*pu6*si_step1 + 1)
   d/dt PI4K3B = Ect_Expr_PI4K3beta_flag_si_input*pu3*si_step3 - PI4K3B*PKDDAGa*p22/(PKDDAGa + m22) - PI4K3B*a21 + PI4K3Ba*p21 + s21
   d/dt PI4K3Ba = PI4K3B*PKDDAGa*p22/(PKDDAGa + m22) - PI4K3Ba*a22 - PI4K3Ba*p21
   d/dt CERTERa = CERT*p32 - CERTERa*PI4K3Ba*p31/(PI4K3Ba + m31) - CERTERa*a31 + Ect_Expr_CERT_flag_si_input*pu4*si_step4 + s31
   d/dt CERT = -CERT*a32 - CERT*p32 + CERTTGNa*PKDDAGa*p33/(PKDDAGa + m33)
   d/dt CERTTGNa = CERTERa*PI4K3Ba*p31/(PI4K3Ba + m31) - CERTTGNa*PKDDAGa*p33/(PKDDAGa + m33) - CERTTGNa*a33
   d/dt si_step1 = 0
   d/dt si_step2 = 0
   d/dt si_step3 = 0
   d/dt si_step4 = 0
   d/dt Ect_Expr_CERT_flag_si_input = 0
   d/dt Ect_Expr_PI4K3beta_flag_si_input = 0
   d/dt PdBu_dose_si_input = 0
   d/dt kb_NB142_70_dose_si_input = 0

Observables
-----------

.. code-block:: text

   yPKDpN0 = PKDDAGa*scale_yPKDpN0
   yPI4K3Bt = PI4K3B + PI4K3Ba
   yCERTt = CERT + CERTERa + CERTTGNa

   [model1_data1__model1_data2]
   yPKDpN24 = PKDDAGa*scale_yPKDpN24
   yPKDpN25 = PKDDAGa*scale_yPKDpN25
   yPI4K3BpRN24 = PI4K3Ba*scale_yPI4K3BpRN24/(PI4K3B + PI4K3Ba)

   [model1_data1__model1_data3]
   yCERTpRN24 = CERT*scale_yCERTpRN24/(CERT + CERTERa + CERTTGNa)
   yPKDt = PKD + PKDDAGa

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   Ect_Expr_CERT_flag_si_input = 0
   Ect_Expr_PI4K3beta_flag_si_input = 0
   PdBu_dose_si_input = 0
   kb_NB142_70_dose_si_input = 0
   si_step1 = 0
   si_step2 = 0
   si_step3 = 0
   si_step4 = 0

Conditions
----------

.. code-block:: text

   model1_data1__model1_data2
   model1_data1__model1_data3

Events
------

.. code-block:: text

   t = 0: si_step1 = 1   [model1_data1__model1_data2]
   t = 24: si_step2 = 1   [model1_data1__model1_data2]
   t = 0: si_step3 = 1   [model1_data1__model1_data2]
   t = 0: si_step4 = 1   [model1_data1__model1_data2]
   t = 0: Ect_Expr_CERT_flag_si_input = 0   [model1_data1__model1_data2]
   t = 0: Ect_Expr_PI4K3beta_flag_si_input = 1   [model1_data1__model1_data2]
   t = 0: PdBu_dose_si_input = 1   [model1_data1__model1_data2]
   t = 0: kb_NB142_70_dose_si_input = 0   [model1_data1__model1_data2]
   t = 24: si_step1 = 1   [model1_data1__model1_data3]
   t = 0: si_step2 = 1   [model1_data1__model1_data3]
   t = 0: si_step3 = 1   [model1_data1__model1_data3]
   t = 0: si_step4 = 1   [model1_data1__model1_data3]
   t = 0: Ect_Expr_CERT_flag_si_input = 1   [model1_data1__model1_data3]
   t = 0: Ect_Expr_PI4K3beta_flag_si_input = 0   [model1_data1__model1_data3]
   t = 0: PdBu_dose_si_input = 0   [model1_data1__model1_data3]
   t = 0: kb_NB142_70_dose_si_input = 10   [model1_data1__model1_data3]

Settings
--------

Input states
   ``Ect_Expr_CERT_flag_si_input, Ect_Expr_PI4K3beta_flag_si_input, PdBu_dose_si_input, kb_NB142_70_dose_si_input, si_step1, si_step2, si_step3, si_step4``
Start
   at rest (``equilibrate``)
