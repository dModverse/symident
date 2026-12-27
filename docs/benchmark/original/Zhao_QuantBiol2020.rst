:orphan:

Zhao_QuantBiol2020
==================

:doc:`Benchmark <../../benchmark>`, PEtab, as published

Compartmental epidemiological model of COVID-19 in Wuhan, Hubei and the rest of China, with
quarantined and unquarantined infected individuals.

The problem is `Zhao_QuantBiol2020 <https://github.com/Benchmarking-Initiative/Benchmark-Models-PEtab/tree/master/problems/Zhao_QuantBiol2020>`__ of the PEtab benchmark collection,
unchanged.

:download:`PEtab problem <../files/original_Zhao_QuantBiol2020.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("original_Zhao_QuantBiol2020/problem.yaml")
   res = si.detect(m, reconstruct=True)
   print(res)
   if not res.identifiable:
       print(res.reduce())

Result
------

.. code-block:: text

   Result:  structurally locally identifiable (rank 21 / 21)

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt Susceptible = -Susceptible*Unquarantined_Infected*(Trigger_China*(R_Stage_II_China*Trigger_Stage_II + R_Stage_I_China*Trigger_Stage_I) + Trigger_Hubei*(R_Stage_II_Hubei*Trigger_Stage_II + R_Stage_I_Hubei*Trigger_Stage_I) + Trigger_Wuhan*(R_Stage_III_Wuhan*Trigger_Stage_III + R_Stage_II_Wuhan*Trigger_Stage_II + R_Stage_I_Wuhan*Trigger_Stage_I))*(Trigger_China*(Trigger_Stage_I*gamma_1_Stage_I_China + Trigger_Stage_II*gamma_1_Stage_II_China) + Trigger_Hubei*(Trigger_Stage_I*gamma_1_Stage_I_Hubei + Trigger_Stage_II*gamma_1_Stage_II_Hubei) + Trigger_Wuhan*(Trigger_Stage_I*gamma_1_Stage_I_Wuhan + Trigger_Stage_II*gamma_1_Stage_II_Wuhan + Trigger_Stage_III*gamma_1_Stage_III_Wuhan))/(1335000000*Trigger_China + 48000000*Trigger_Hubei + 9010000*Trigger_Wuhan)
   d/dt Unquarantined_Infected = Susceptible*Unquarantined_Infected*(Trigger_China*(R_Stage_II_China*Trigger_Stage_II + R_Stage_I_China*Trigger_Stage_I) + Trigger_Hubei*(R_Stage_II_Hubei*Trigger_Stage_II + R_Stage_I_Hubei*Trigger_Stage_I) + Trigger_Wuhan*(R_Stage_III_Wuhan*Trigger_Stage_III + R_Stage_II_Wuhan*Trigger_Stage_II + R_Stage_I_Wuhan*Trigger_Stage_I))*(Trigger_China*(Trigger_Stage_I*gamma_1_Stage_I_China + Trigger_Stage_II*gamma_1_Stage_II_China) + Trigger_Hubei*(Trigger_Stage_I*gamma_1_Stage_I_Hubei + Trigger_Stage_II*gamma_1_Stage_II_Hubei) + Trigger_Wuhan*(Trigger_Stage_I*gamma_1_Stage_I_Wuhan + Trigger_Stage_II*gamma_1_Stage_II_Wuhan + Trigger_Stage_III*gamma_1_Stage_III_Wuhan))/(1335000000*Trigger_China + 48000000*Trigger_Hubei + 9010000*Trigger_Wuhan) - Unquarantined_Infected*(Trigger_China*(Trigger_Stage_I*gamma_1_Stage_I_China + Trigger_Stage_II*gamma_1_Stage_II_China) + Trigger_Hubei*(Trigger_Stage_I*gamma_1_Stage_I_Hubei + Trigger_Stage_II*gamma_1_Stage_II_Hubei) + Trigger_Wuhan*(Trigger_Stage_I*gamma_1_Stage_I_Wuhan + Trigger_Stage_II*gamma_1_Stage_II_Wuhan + Trigger_Stage_III*gamma_1_Stage_III_Wuhan))
   d/dt Quarantined_Infected = -Quarantined_Infected*(Trigger_China*(Trigger_Stage_I*gamma_2_Stage_I_China + Trigger_Stage_II*gamma_2_Stage_II_China) + Trigger_Hubei*(Trigger_Stage_I*gamma_2_Stage_I_Hubei + Trigger_Stage_II*gamma_2_Stage_II_Hubei) + Trigger_Wuhan*(Trigger_Stage_I*gamma_2_Stage_I_Wuhan + Trigger_Stage_II*gamma_2_Stage_II_Wuhan + Trigger_Stage_III*gamma_2_Stage_III_Wuhan)) + Unquarantined_Infected*(Trigger_China*(Trigger_Stage_I*gamma_1_Stage_I_China + Trigger_Stage_II*gamma_1_Stage_II_China) + Trigger_Hubei*(Trigger_Stage_I*gamma_1_Stage_I_Hubei + Trigger_Stage_II*gamma_1_Stage_II_Hubei) + Trigger_Wuhan*(Trigger_Stage_I*gamma_1_Stage_I_Wuhan + Trigger_Stage_II*gamma_1_Stage_II_Wuhan + Trigger_Stage_III*gamma_1_Stage_III_Wuhan))
   d/dt Confirmed_Infected = Quarantined_Infected*(Trigger_China*(Trigger_Stage_I*gamma_2_Stage_I_China + Trigger_Stage_II*gamma_2_Stage_II_China) + Trigger_Hubei*(Trigger_Stage_I*gamma_2_Stage_I_Hubei + Trigger_Stage_II*gamma_2_Stage_II_Hubei) + Trigger_Wuhan*(Trigger_Stage_I*gamma_2_Stage_I_Wuhan + Trigger_Stage_II*gamma_2_Stage_II_Wuhan + Trigger_Stage_III*gamma_2_Stage_III_Wuhan))

Observables
-----------

.. code-block:: text

   observable_confirmed_infected = Confirmed_Infected

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   [model1_Wuhan_Stage_I]
   Trigger_Stage_I = 1
   Trigger_Stage_II = 0
   Trigger_Stage_III = 0
   Trigger_Wuhan = 1
   Trigger_Hubei = 0
   Trigger_China = 0
   Susceptible = 9010000
   Unquarantined_Infected = 258
   Quarantined_Infected = 0
   Confirmed_Infected = 258

   [model1_Wuhan_Stage_II]
   Trigger_Stage_I = 0
   Trigger_Stage_II = 1
   Trigger_Stage_III = 0
   Trigger_Wuhan = 1
   Trigger_Hubei = 0
   Trigger_China = 0
   Susceptible = 9010000
   Unquarantined_Infected = 15270
   Quarantined_Infected = 0
   Confirmed_Infected = 2000

   [model1_Wuhan_Stage_III]
   Trigger_Stage_I = 0
   Trigger_Stage_II = 0
   Trigger_Stage_III = 1
   Trigger_Wuhan = 1
   Trigger_Hubei = 0
   Trigger_China = 0
   Susceptible = 9010000
   Unquarantined_Infected = 4000
   Quarantined_Infected = 5000
   Confirmed_Infected = 36000

   [model1_Hubei_Stage_I]
   Trigger_Stage_I = 1
   Trigger_Stage_II = 0
   Trigger_Stage_III = 0
   Trigger_Wuhan = 0
   Trigger_Hubei = 1
   Trigger_China = 0
   Susceptible = 48000000
   Unquarantined_Infected = 270
   Quarantined_Infected = 0
   Confirmed_Infected = 0

   [model1_Hubei_Stage_II]
   Trigger_Stage_I = 0
   Trigger_Stage_II = 1
   Trigger_Stage_III = 0
   Trigger_Wuhan = 0
   Trigger_Hubei = 1
   Trigger_China = 0
   Susceptible = 48000000
   Unquarantined_Infected = 5700
   Quarantined_Infected = 1500
   Confirmed_Infected = 1600

   [model1_China_Stage_I]
   Trigger_Stage_I = 1
   Trigger_Stage_II = 0
   Trigger_Stage_III = 0
   Trigger_Wuhan = 0
   Trigger_Hubei = 0
   Trigger_China = 1
   Susceptible = 1335000000
   Unquarantined_Infected = 291
   Quarantined_Infected = 0
   Confirmed_Infected = 0

   [model1_China_Stage_II]
   Trigger_Stage_I = 0
   Trigger_Stage_II = 1
   Trigger_Stage_III = 0
   Trigger_Wuhan = 0
   Trigger_Hubei = 0
   Trigger_China = 1
   Susceptible = 1335000000
   Unquarantined_Infected = 2800
   Quarantined_Infected = 2000
   Confirmed_Infected = 4000

Conditions
----------

.. code-block:: text

   model1_Wuhan_Stage_I
   model1_Wuhan_Stage_II
   model1_Wuhan_Stage_III
   model1_Hubei_Stage_I
   model1_Hubei_Stage_II
   model1_China_Stage_I
   model1_China_Stage_II
