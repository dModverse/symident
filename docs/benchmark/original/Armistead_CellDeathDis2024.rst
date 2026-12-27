:orphan:

Armistead_CellDeathDis2024
==========================

:doc:`Benchmark <../../benchmark>`, PEtab, as published

Small reaction network model of sphingolipid metabolism with ceramide feedback, fitted to
lipidomics data of wild-type and mutant zebrafish embryos.

The problem is `Armistead_CellDeathDis2024 <https://github.com/Benchmarking-Initiative/Benchmark-Models-PEtab/tree/master/problems/Armistead_CellDeathDis2024>`__ of the PEtab benchmark collection,
unchanged.

:download:`PEtab problem <../files/original_Armistead_CellDeathDis2024.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("original_Armistead_CellDeathDis2024/problem.yaml")
   res = si.detect(m, reconstruct=True)
   print(res)
   if not res.identifiable:
       print(res.reduce())

Result
------

.. code-block:: text

   Result:  structurally locally identifiable (rank 10 / 10)

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt Cer = -Cer*k1 - Cer*k_d + Sphinga*k0 + Sphingo*k2
   d/dt Sphingo = Cer*k1 + S1P*k4 - Sphingo*k2 - Sphingo*k3*(-S_on*alpha_hai1a + 1)
   d/dt S1P = -S1P*k4 - S1P*k5 + Sphingo*k3*(-S_on*alpha_hai1a + 1)
   d/dt Sphinga = -Sphinga*k0 + k00*(S_on*alpha_cer + 1)

Observables
-----------

.. code-block:: text

   Sphinga_obs = Sphinga
   Cer_obs = Cer
   Sphingo_obs = Sphingo
   S1P_obs = S1P

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   [wild_type]
   S_on = 1
   Cer = 247/250
   Sphingo = 79/200000
   S1P = 1551/1000
   Sphinga = 183/250000

   [mutant]
   S_on = 0
   Cer = 411/500
   Sphingo = 91/250000
   S1P = 207/100
   Sphinga = 159/200000

Conditions
----------

.. code-block:: text

   wild_type
   mutant
