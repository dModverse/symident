:orphan:

Beer_MolBioSystems2014
======================

:doc:`Benchmark <../../benchmark>`, PEtab, before reduction

Small kinetic model of bacterial growth and production of the blue pigment indigoidine by
engineered variants of a non-ribosomal peptide synthetase.

:download:`PEtab problem <../files/unreduced_Beer_MolBioSystems2014.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("unreduced_Beer_MolBioSystems2014/Beer_MolBioSystems2014.yaml")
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
   * - init\_Glu
     - fixed at 10
     - estimated

Result
------

.. code-block:: text

   Result:  structurally locally identifiable (rank 71 / 71)

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt Bac = -Bac^2*Beta*piecewise(0, time < tau, 1)/Bacmax + Bac*Beta*piecewise(0, time < tau, 1)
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
   Glu = init_Glu
   cGlu = 0
   Ind = 0

   [typeIDwt_ExpID4]
   tau = tau_typeIDwt_ExpID4
   Beta = beta_typeIDwt_ExpID4
   Bacmax = Bacmax_typeIDwt_ExpID4
   ksyn = ksyn_typeIDwt
   kdim = kdim_typeIDwt
   kdegi = kdegi_typeIDwt

   [typeIDT1_ExpID1]
   tau = tau_typeIDT1_ExpID1
   Beta = beta_typeIDT1_ExpID1
   Bacmax = Bacmax_typeIDT1_ExpID1
   ksyn = ksyn_typeIDT1
   kdim = kdim_typeIDT1
   kdegi = kdegi_typeIDT1

   [typeIDT1_ExpID2]
   tau = tau_typeIDT1_ExpID2
   Beta = beta_typeIDT1_ExpID2
   Bacmax = Bacmax_typeIDT1_ExpID2
   ksyn = ksyn_typeIDT1
   kdim = kdim_typeIDT1
   kdegi = kdegi_typeIDT1

   [typeIDT1_ExpID3]
   tau = tau_typeIDT1_ExpID3
   Beta = beta_typeIDT1_ExpID3
   Bacmax = Bacmax_typeIDT1_ExpID3
   ksyn = ksyn_typeIDT1
   kdim = kdim_typeIDT1
   kdegi = kdegi_typeIDT1

   [typeIDT1_ExpID4]
   tau = tau_typeIDT1_ExpID4
   Beta = beta_typeIDT1_ExpID4
   Bacmax = Bacmax_typeIDT1_ExpID4
   ksyn = ksyn_typeIDT1
   kdim = kdim_typeIDT1
   kdegi = kdegi_typeIDT1

   [typeIDT1_ExpID5]
   tau = tau_typeIDT1_ExpID5
   Beta = beta_typeIDT1_ExpID5
   Bacmax = Bacmax_typeIDT1_ExpID5
   ksyn = ksyn_typeIDT1
   kdim = kdim_typeIDT1
   kdegi = kdegi_typeIDT1

   [typeIDT1_ExpID6]
   tau = tau_typeIDT1_ExpID6
   Beta = beta_typeIDT1_ExpID6
   Bacmax = Bacmax_typeIDT1_ExpID6
   ksyn = ksyn_typeIDT1
   kdim = kdim_typeIDT1
   kdegi = kdegi_typeIDT1

   [typeIDT3_ExpID1]
   tau = tau_typeIDT3_ExpID1
   Beta = beta_typeIDT3_ExpID1
   Bacmax = Bacmax_typeIDT3_ExpID1
   ksyn = ksyn_typeIDT3
   kdim = kdim_typeIDT3
   kdegi = kdegi_typeIDT3

   [typeIDT3_ExpID2]
   tau = tau_typeIDT3_ExpID2
   Beta = beta_typeIDT3_ExpID2
   Bacmax = Bacmax_typeIDT3_ExpID2
   ksyn = ksyn_typeIDT3
   kdim = kdim_typeIDT3
   kdegi = kdegi_typeIDT3

   [typeIDT3_ExpID3]
   tau = tau_typeIDT3_ExpID3
   Beta = beta_typeIDT3_ExpID3
   Bacmax = Bacmax_typeIDT3_ExpID3
   ksyn = ksyn_typeIDT3
   kdim = kdim_typeIDT3
   kdegi = kdegi_typeIDT3

   [typeIDT3_ExpID4]
   tau = tau_typeIDT3_ExpID4
   Beta = beta_typeIDT3_ExpID4
   Bacmax = Bacmax_typeIDT3_ExpID4
   ksyn = ksyn_typeIDT3
   kdim = kdim_typeIDT3
   kdegi = kdegi_typeIDT3

   [typeIDT3_ExpID5]
   tau = tau_typeIDT3_ExpID5
   Beta = beta_typeIDT3_ExpID5
   Bacmax = Bacmax_typeIDT3_ExpID5
   ksyn = ksyn_typeIDT3
   kdim = kdim_typeIDT3
   kdegi = kdegi_typeIDT3

   [typeIDT3_ExpID6]
   tau = tau_typeIDT3_ExpID6
   Beta = beta_typeIDT3_ExpID6
   Bacmax = Bacmax_typeIDT3_ExpID6
   ksyn = ksyn_typeIDT3
   kdim = kdim_typeIDT3
   kdegi = kdegi_typeIDT3

   [typeIDT5_ExpID1]
   tau = tau_typeIDT5_ExpID1
   Beta = beta_typeIDT5_ExpID1
   Bacmax = Bacmax_typeIDT5_ExpID1
   ksyn = ksyn_typeIDT5
   kdim = kdim_typeIDT5
   kdegi = kdegi_typeIDT5

   [typeIDT5_ExpID2]
   tau = tau_typeIDT5_ExpID2
   Beta = beta_typeIDT5_ExpID2
   Bacmax = Bacmax_typeIDT5_ExpID2
   ksyn = ksyn_typeIDT5
   kdim = kdim_typeIDT5
   kdegi = kdegi_typeIDT5

   [typeIDT5_ExpID3]
   tau = tau_typeIDT5_ExpID3
   Beta = beta_typeIDT5_ExpID3
   Bacmax = Bacmax_typeIDT5_ExpID3
   ksyn = ksyn_typeIDT5
   kdim = kdim_typeIDT5
   kdegi = kdegi_typeIDT5

   [typeIDT5_ExpID4]
   tau = tau_typeIDT5_ExpID4
   Beta = beta_typeIDT5_ExpID4
   Bacmax = Bacmax_typeIDT5_ExpID4
   ksyn = ksyn_typeIDT5
   kdim = kdim_typeIDT5
   kdegi = kdegi_typeIDT5

   [typeIDT5_ExpID5]
   tau = tau_typeIDT5_ExpID5
   Beta = beta_typeIDT5_ExpID5
   Bacmax = Bacmax_typeIDT5_ExpID5
   ksyn = ksyn_typeIDT5
   kdim = kdim_typeIDT5
   kdegi = kdegi_typeIDT5

   [typeIDT5_ExpID6]
   tau = tau_typeIDT5_ExpID6
   Beta = beta_typeIDT5_ExpID6
   Bacmax = Bacmax_typeIDT5_ExpID6
   ksyn = ksyn_typeIDT5
   kdim = kdim_typeIDT5
   kdegi = kdegi_typeIDT5

Conditions
----------

.. code-block:: text

   typeIDwt_ExpID4
   typeIDT1_ExpID1
   typeIDT1_ExpID2
   typeIDT1_ExpID3
   typeIDT1_ExpID4
   typeIDT1_ExpID5
   typeIDT1_ExpID6
   typeIDT3_ExpID1
   typeIDT3_ExpID2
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
