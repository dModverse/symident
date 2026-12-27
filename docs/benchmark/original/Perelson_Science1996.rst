:orphan:

Perelson_Science1996
====================

:doc:`Benchmark <../../benchmark>`, PEtab, as published

Within-host model of HIV-1 viral dynamics, fitted to plasma HIV-1 RNA levels after treatment
with the protease inhibitor ritonavir.

The problem is `Perelson_Science1996 <https://github.com/Benchmarking-Initiative/Benchmark-Models-PEtab/tree/master/problems/Perelson_Science1996>`__ of the PEtab benchmark collection,
unchanged.

:download:`PEtab problem <../files/original_Perelson_Science1996.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("original_Perelson_Science1996/problem.yaml")
   res = si.detect(m, reconstruct=True)
   print(res)
   if not res.identifiable:
       print(res.reduce())

Result
------

.. code-block:: text

   Result:  structurally locally identifiable (rank 2 / 2)

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt Tstar = -Tstar*delta + 10725000000377257499937053631*Vin/2500000000000000000000000000000
   d/dt V = 240000000013491*Tstar*delta/500000000000 - Vin*c - Vni*c
   d/dt Vin = -Vin*c
   d/dt Vni = 240000000013491*Tstar*delta/500000000000 - Vni*c

Observables
-----------

.. code-block:: text

   task0_model0_perelson1_V = V

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   Tstar = 60245283/4000
   V = 1860000
   Vin = 1860000
   Vni = 0
