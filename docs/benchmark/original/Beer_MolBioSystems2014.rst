:orphan:

Beer_MolBioSystems2014
======================

:doc:`Benchmark <../../benchmark>`, PEtab, as published

Small kinetic model of bacterial growth and production of the blue pigment indigoidine by
engineered variants of a non-ribosomal peptide synthetase.

The problem is `Beer_MolBioSystems2014 <https://github.com/Benchmarking-Initiative/Benchmark-Models-PEtab/tree/master/problems/Beer_MolBioSystems2014>`__ of the PEtab benchmark collection,
unchanged.

:download:`PEtab problem <../files/original_Beer_MolBioSystems2014.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("original_Beer_MolBioSystems2014/problem.yaml")
   res = si.detect(m, reconstruct=True)
   print(res)
   if not res.identifiable:
       print(res.reduce())

Result
------

.. code-block:: text

   Result:  structurally locally identifiable (rank 70 / 70)

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt Bac = Bac*beta*(-Bac + Bacmax)*piecewise(0, -tau + time < 0, 1)/Bacmax
   d/dt Glu = -Bac*Glu*ksyn
   d/dt cGlu = Bac*Glu*ksyn - cGlu^2*kdim
   d/dt Ind = -Ind*kdegi + cGlu^2*kdim

Observables
-----------

.. code-block:: text

   Bacnorm = Bac
   IndconcNormRange = Ind

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   Bac = init_Bac
   Glu = 10
   cGlu = 0
   Ind = 0

   [typeIDwt_ExpID4]
   Bacmax = Bacmax_typeIDwt_ExpID4
   beta = beta_typeIDwt_ExpID4
   kdegi = kdegi_typeIDwt
   kdim = kdim_typeIDwt
   ksyn = ksyn_typeIDwt
   tau = tau_typeIDwt_ExpID4

   [typeIDT3_ExpID3]
   Bacmax = Bacmax_typeIDT3_ExpID3
   beta = beta_typeIDT3_ExpID3
   kdegi = kdegi_typeIDT3
   kdim = kdim_typeIDT3
   ksyn = ksyn_typeIDT3
   tau = tau_typeIDT3_ExpID3

   [typeIDT3_ExpID4]
   Bacmax = Bacmax_typeIDT3_ExpID4
   beta = beta_typeIDT3_ExpID4
   kdegi = kdegi_typeIDT3
   kdim = kdim_typeIDT3
   ksyn = ksyn_typeIDT3
   tau = tau_typeIDT3_ExpID4

   [typeIDT3_ExpID5]
   Bacmax = Bacmax_typeIDT3_ExpID5
   beta = beta_typeIDT3_ExpID5
   kdegi = kdegi_typeIDT3
   kdim = kdim_typeIDT3
   ksyn = ksyn_typeIDT3
   tau = tau_typeIDT3_ExpID5

   [typeIDT3_ExpID6]
   Bacmax = Bacmax_typeIDT3_ExpID6
   beta = beta_typeIDT3_ExpID6
   kdegi = kdegi_typeIDT3
   kdim = kdim_typeIDT3
   ksyn = ksyn_typeIDT3
   tau = tau_typeIDT3_ExpID6

   [typeIDT5_ExpID1]
   Bacmax = Bacmax_typeIDT5_ExpID1
   beta = beta_typeIDT5_ExpID1
   kdegi = kdegi_typeIDT5
   kdim = kdim_typeIDT5
   ksyn = ksyn_typeIDT5
   tau = tau_typeIDT5_ExpID1

   [typeIDT5_ExpID2]
   Bacmax = Bacmax_typeIDT5_ExpID2
   beta = beta_typeIDT5_ExpID2
   kdegi = kdegi_typeIDT5
   kdim = kdim_typeIDT5
   ksyn = ksyn_typeIDT5
   tau = tau_typeIDT5_ExpID2

   [typeIDT5_ExpID3]
   Bacmax = Bacmax_typeIDT5_ExpID3
   beta = beta_typeIDT5_ExpID3
   kdegi = kdegi_typeIDT5
   kdim = kdim_typeIDT5
   ksyn = ksyn_typeIDT5
   tau = tau_typeIDT5_ExpID3

   [typeIDT5_ExpID4]
   Bacmax = Bacmax_typeIDT5_ExpID4
   beta = beta_typeIDT5_ExpID4
   kdegi = kdegi_typeIDT5
   kdim = kdim_typeIDT5
   ksyn = ksyn_typeIDT5
   tau = tau_typeIDT5_ExpID4

   [typeIDT5_ExpID5]
   Bacmax = Bacmax_typeIDT5_ExpID5
   beta = beta_typeIDT5_ExpID5
   kdegi = kdegi_typeIDT5
   kdim = kdim_typeIDT5
   ksyn = ksyn_typeIDT5
   tau = tau_typeIDT5_ExpID5

   [typeIDT5_ExpID6]
   Bacmax = Bacmax_typeIDT5_ExpID6
   beta = beta_typeIDT5_ExpID6
   kdegi = kdegi_typeIDT5
   kdim = kdim_typeIDT5
   ksyn = ksyn_typeIDT5
   tau = tau_typeIDT5_ExpID6

   [typeIDT1_ExpID1]
   Bacmax = Bacmax_typeIDT1_ExpID1
   beta = beta_typeIDT1_ExpID1
   kdegi = kdegi_typeIDT1
   kdim = kdim_typeIDT1
   ksyn = ksyn_typeIDT1
   tau = tau_typeIDT1_ExpID1

   [typeIDT1_ExpID2]
   Bacmax = Bacmax_typeIDT1_ExpID2
   beta = beta_typeIDT1_ExpID2
   kdegi = kdegi_typeIDT1
   kdim = kdim_typeIDT1
   ksyn = ksyn_typeIDT1
   tau = tau_typeIDT1_ExpID2

   [typeIDT1_ExpID3]
   Bacmax = Bacmax_typeIDT1_ExpID3
   beta = beta_typeIDT1_ExpID3
   kdegi = kdegi_typeIDT1
   kdim = kdim_typeIDT1
   ksyn = ksyn_typeIDT1
   tau = tau_typeIDT1_ExpID3

   [typeIDT1_ExpID4]
   Bacmax = Bacmax_typeIDT1_ExpID4
   beta = beta_typeIDT1_ExpID4
   kdegi = kdegi_typeIDT1
   kdim = kdim_typeIDT1
   ksyn = ksyn_typeIDT1
   tau = tau_typeIDT1_ExpID4

   [typeIDT1_ExpID5]
   Bacmax = Bacmax_typeIDT1_ExpID5
   beta = beta_typeIDT1_ExpID5
   kdegi = kdegi_typeIDT1
   kdim = kdim_typeIDT1
   ksyn = ksyn_typeIDT1
   tau = tau_typeIDT1_ExpID5

   [typeIDT1_ExpID6]
   Bacmax = Bacmax_typeIDT1_ExpID6
   beta = beta_typeIDT1_ExpID6
   kdegi = kdegi_typeIDT1
   kdim = kdim_typeIDT1
   ksyn = ksyn_typeIDT1
   tau = tau_typeIDT1_ExpID6

   [typeIDT3_ExpID1]
   Bacmax = Bacmax_typeIDT3_ExpID1
   beta = beta_typeIDT3_ExpID1
   kdegi = kdegi_typeIDT3
   kdim = kdim_typeIDT3
   ksyn = ksyn_typeIDT3
   tau = tau_typeIDT3_ExpID1

   [typeIDT3_ExpID2]
   Bacmax = Bacmax_typeIDT3_ExpID2
   beta = beta_typeIDT3_ExpID2
   kdegi = kdegi_typeIDT3
   kdim = kdim_typeIDT3
   ksyn = ksyn_typeIDT3
   tau = tau_typeIDT3_ExpID2

Conditions
----------

.. code-block:: text

   typeIDwt_ExpID4
   typeIDT3_ExpID3
   typeIDT3_ExpID4
   typeIDT3_ExpID5
   typeIDT3_ExpID6
   typeIDT5_ExpID1
   typeIDT5_ExpID2
   typeIDT5_ExpID3
   typeIDT5_ExpID4
   typeIDT5_ExpID5
   typeIDT5_ExpID6
   typeIDT1_ExpID1
   typeIDT1_ExpID2
   typeIDT1_ExpID3
   typeIDT1_ExpID4
   typeIDT1_ExpID5
   typeIDT1_ExpID6
   typeIDT3_ExpID1
   typeIDT3_ExpID2
