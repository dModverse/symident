:orphan:

Zheng_PNAS2012
==============

:doc:`Benchmark <../../benchmark>`, PEtab, as published

Reaction network model of the combinatorial methylation of lysines 27 and 36 on histone H3.

The problem is `Zheng_PNAS2012 <https://github.com/Benchmarking-Initiative/Benchmark-Models-PEtab/tree/master/problems/Zheng_PNAS2012>`__ of the PEtab benchmark collection,
unchanged.

:download:`PEtab problem <../files/original_Zheng_PNAS2012.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("original_Zheng_PNAS2012/problem.yaml")
   res = si.detect(m, reconstruct=True)
   print(res)
   if not res.identifiable:
       print(res.reduce())

Result
------

.. code-block:: text

   Result:  structurally locally identifiable (rank 45 / 45)

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt K27me0K36me0 = -K27me0K36me0*inflowp*(dilution_si_input + 1) - K27me0K36me0*k00_01 - K27me0K36me0*k00_10 + K27me0K36me1*k01_00 + K27me1K36me0*k10_00 + inflowp*(dilution_si_input + 1)
   d/dt K27me0K36me1 = K27me0K36me0*k00_01 - K27me0K36me1*inflowp*(dilution_si_input + 1) - K27me0K36me1*k01_00 - K27me0K36me1*k01_02 - K27me0K36me1*k01_11 + K27me0K36me2*k02_01 + K27me1K36me1*k11_01
   d/dt K27me1K36me0 = K27me0K36me0*k00_10 - K27me1K36me0*inflowp*(dilution_si_input + 1) - K27me1K36me0*k10_00 - K27me1K36me0*k10_11 - K27me1K36me0*k10_20 + K27me1K36me1*k11_10 + K27me2K36me0*k20_10
   d/dt K27me0K36me2 = K27me0K36me1*k01_02 - K27me0K36me2*inflowp*(dilution_si_input + 1) - K27me0K36me2*k02_01 - K27me0K36me2*k02_03 - K27me0K36me2*k02_12 + K27me0K36me3*k03_02 + K27me1K36me2*k12_02
   d/dt K27me1K36me1 = K27me0K36me1*k01_11 + K27me1K36me0*k10_11 - K27me1K36me1*inflowp*(dilution_si_input + 1) - K27me1K36me1*k11_01 - K27me1K36me1*k11_10 - K27me1K36me1*k11_12 - K27me1K36me1*k11_21 + K27me1K36me2*k12_11 + K27me2K36me1*k21_11
   d/dt K27me2K36me0 = K27me1K36me0*k10_20 - K27me2K36me0*inflowp*(dilution_si_input + 1) - K27me2K36me0*k20_10 - K27me2K36me0*k20_21 - K27me2K36me0*k20_30 + K27me2K36me1*k21_20 + K27me3K36me0*k30_20
   d/dt K27me0K36me3 = K27me0K36me2*k02_03 - K27me0K36me3*inflowp*(dilution_si_input + 1) - K27me0K36me3*k03_02 - K27me0K36me3*k03_13 + K27me1K36me3*k13_03
   d/dt K27me1K36me2 = K27me0K36me2*k02_12 + K27me1K36me1*k11_12 - K27me1K36me2*inflowp*(dilution_si_input + 1) - K27me1K36me2*k12_02 - K27me1K36me2*k12_11 - K27me1K36me2*k12_13 - K27me1K36me2*k12_22 + K27me1K36me3*k13_12 + K27me2K36me2*k22_12
   d/dt K27me2K36me1 = K27me1K36me1*k11_21 + K27me2K36me0*k20_21 - K27me2K36me1*inflowp*(dilution_si_input + 1) - K27me2K36me1*k21_11 - K27me2K36me1*k21_20 - K27me2K36me1*k21_22 - K27me2K36me1*k21_31 + K27me2K36me2*k22_21 + K27me3K36me1*k31_21
   d/dt K27me3K36me0 = K27me2K36me0*k20_30 - K27me3K36me0*inflowp*(dilution_si_input + 1) - K27me3K36me0*k30_20 - K27me3K36me0*k30_31 + K27me3K36me1*k31_30
   d/dt K27me1K36me3 = K27me0K36me3*k03_13 + K27me1K36me2*k12_13 - K27me1K36me3*inflowp*(dilution_si_input + 1) - K27me1K36me3*k13_03 - K27me1K36me3*k13_12 - K27me1K36me3*k13_23 + K27me2K36me3*k23_13
   d/dt K27me2K36me2 = K27me1K36me2*k12_22 + K27me2K36me1*k21_22 - K27me2K36me2*inflowp*(dilution_si_input + 1) - K27me2K36me2*k22_12 - K27me2K36me2*k22_21 - K27me2K36me2*k22_23 - K27me2K36me2*k22_32 + K27me2K36me3*k23_22 + K27me3K36me2*k32_22
   d/dt K27me3K36me1 = K27me2K36me1*k21_31 + K27me3K36me0*k30_31 - K27me3K36me1*inflowp*(dilution_si_input + 1) - K27me3K36me1*k31_21 - K27me3K36me1*k31_30 - K27me3K36me1*k31_32 + K27me3K36me2*k32_31
   d/dt K27me2K36me3 = K27me1K36me3*k13_23 + K27me2K36me2*k22_23 - K27me2K36me3*inflowp*(dilution_si_input + 1) - K27me2K36me3*k23_13 - K27me2K36me3*k23_22
   d/dt K27me3K36me2 = K27me2K36me2*k22_32 + K27me3K36me1*k31_32 - K27me3K36me2*inflowp*(dilution_si_input + 1) - K27me3K36me2*k32_22 - K27me3K36me2*k32_31
   d/dt dilution_si_input = 0

Observables
-----------

.. code-block:: text

   observable_K27me0K36me0 = K27me0K36me0/(K27me0K36me0 + K27me0K36me1 + K27me0K36me2 + K27me0K36me3 + K27me1K36me0 + K27me1K36me1 + K27me1K36me2 + K27me1K36me3 + K27me2K36me0 + K27me2K36me1 + K27me2K36me2 + K27me2K36me3 + K27me3K36me0 + K27me3K36me1 + K27me3K36me2)
   observable_K27me0K36me1 = K27me0K36me1/(K27me0K36me0 + K27me0K36me1 + K27me0K36me2 + K27me0K36me3 + K27me1K36me0 + K27me1K36me1 + K27me1K36me2 + K27me1K36me3 + K27me2K36me0 + K27me2K36me1 + K27me2K36me2 + K27me2K36me3 + K27me3K36me0 + K27me3K36me1 + K27me3K36me2)
   observable_K27me1K36me0 = K27me1K36me0/(K27me0K36me0 + K27me0K36me1 + K27me0K36me2 + K27me0K36me3 + K27me1K36me0 + K27me1K36me1 + K27me1K36me2 + K27me1K36me3 + K27me2K36me0 + K27me2K36me1 + K27me2K36me2 + K27me2K36me3 + K27me3K36me0 + K27me3K36me1 + K27me3K36me2)
   observable_K27me0K36me2 = K27me0K36me2/(K27me0K36me0 + K27me0K36me1 + K27me0K36me2 + K27me0K36me3 + K27me1K36me0 + K27me1K36me1 + K27me1K36me2 + K27me1K36me3 + K27me2K36me0 + K27me2K36me1 + K27me2K36me2 + K27me2K36me3 + K27me3K36me0 + K27me3K36me1 + K27me3K36me2)
   observable_K27me1K36me1 = K27me1K36me1/(K27me0K36me0 + K27me0K36me1 + K27me0K36me2 + K27me0K36me3 + K27me1K36me0 + K27me1K36me1 + K27me1K36me2 + K27me1K36me3 + K27me2K36me0 + K27me2K36me1 + K27me2K36me2 + K27me2K36me3 + K27me3K36me0 + K27me3K36me1 + K27me3K36me2)
   observable_K27me2K36me0 = K27me2K36me0/(K27me0K36me0 + K27me0K36me1 + K27me0K36me2 + K27me0K36me3 + K27me1K36me0 + K27me1K36me1 + K27me1K36me2 + K27me1K36me3 + K27me2K36me0 + K27me2K36me1 + K27me2K36me2 + K27me2K36me3 + K27me3K36me0 + K27me3K36me1 + K27me3K36me2)
   observable_K27me0K36me3 = K27me0K36me3/(K27me0K36me0 + K27me0K36me1 + K27me0K36me2 + K27me0K36me3 + K27me1K36me0 + K27me1K36me1 + K27me1K36me2 + K27me1K36me3 + K27me2K36me0 + K27me2K36me1 + K27me2K36me2 + K27me2K36me3 + K27me3K36me0 + K27me3K36me1 + K27me3K36me2)
   observable_K27me1K36me2 = K27me1K36me2/(K27me0K36me0 + K27me0K36me1 + K27me0K36me2 + K27me0K36me3 + K27me1K36me0 + K27me1K36me1 + K27me1K36me2 + K27me1K36me3 + K27me2K36me0 + K27me2K36me1 + K27me2K36me2 + K27me2K36me3 + K27me3K36me0 + K27me3K36me1 + K27me3K36me2)
   observable_K27me2K36me1 = K27me2K36me1/(K27me0K36me0 + K27me0K36me1 + K27me0K36me2 + K27me0K36me3 + K27me1K36me0 + K27me1K36me1 + K27me1K36me2 + K27me1K36me3 + K27me2K36me0 + K27me2K36me1 + K27me2K36me2 + K27me2K36me3 + K27me3K36me0 + K27me3K36me1 + K27me3K36me2)
   observable_K27me3K36me0 = K27me3K36me0/(K27me0K36me0 + K27me0K36me1 + K27me0K36me2 + K27me0K36me3 + K27me1K36me0 + K27me1K36me1 + K27me1K36me2 + K27me1K36me3 + K27me2K36me0 + K27me2K36me1 + K27me2K36me2 + K27me2K36me3 + K27me3K36me0 + K27me3K36me1 + K27me3K36me2)
   observable_K27me1K36me3 = K27me1K36me3/(K27me0K36me0 + K27me0K36me1 + K27me0K36me2 + K27me0K36me3 + K27me1K36me0 + K27me1K36me1 + K27me1K36me2 + K27me1K36me3 + K27me2K36me0 + K27me2K36me1 + K27me2K36me2 + K27me2K36me3 + K27me3K36me0 + K27me3K36me1 + K27me3K36me2)
   observable_K27me2K36me2 = K27me2K36me2/(K27me0K36me0 + K27me0K36me1 + K27me0K36me2 + K27me0K36me3 + K27me1K36me0 + K27me1K36me1 + K27me1K36me2 + K27me1K36me3 + K27me2K36me0 + K27me2K36me1 + K27me2K36me2 + K27me2K36me3 + K27me3K36me0 + K27me3K36me1 + K27me3K36me2)
   observable_K27me3K36me1 = K27me3K36me1/(K27me0K36me0 + K27me0K36me1 + K27me0K36me2 + K27me0K36me3 + K27me1K36me0 + K27me1K36me1 + K27me1K36me2 + K27me1K36me3 + K27me2K36me0 + K27me2K36me1 + K27me2K36me2 + K27me2K36me3 + K27me3K36me0 + K27me3K36me1 + K27me3K36me2)
   observable_K27me2K36me3 = K27me2K36me3/(K27me0K36me0 + K27me0K36me1 + K27me0K36me2 + K27me0K36me3 + K27me1K36me0 + K27me1K36me1 + K27me1K36me2 + K27me1K36me3 + K27me2K36me0 + K27me2K36me1 + K27me2K36me2 + K27me2K36me3 + K27me3K36me0 + K27me3K36me1 + K27me3K36me2)
   observable_K27me3K36me2 = K27me3K36me2/(K27me0K36me0 + K27me0K36me1 + K27me0K36me2 + K27me0K36me3 + K27me1K36me0 + K27me1K36me1 + K27me1K36me2 + K27me1K36me3 + K27me2K36me0 + K27me2K36me1 + K27me2K36me2 + K27me2K36me3 + K27me3K36me0 + K27me3K36me1 + K27me3K36me2)

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   dilution_si_input = 0

Events
------

.. code-block:: text

   t = 0: dilution_si_input = -1

Settings
--------

Input states
   ``dilution_si_input``
Start
   at rest (``equilibrate``)
