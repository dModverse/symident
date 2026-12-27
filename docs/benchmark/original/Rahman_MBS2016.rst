:orphan:

Rahman_MBS2016
==============

:doc:`Benchmark <../../benchmark>`, PEtab, as published

Compartmental epidemiological model of HIV transmission with CD4+ T cell count-based infection
stages and treatment, fitted to HIV prevalence in South Africa.

The problem is `Rahman_MBS2016 <https://github.com/Benchmarking-Initiative/Benchmark-Models-PEtab/tree/master/problems/Rahman_MBS2016>`__ of the PEtab benchmark collection,
unchanged.

:download:`PEtab problem <../files/original_Rahman_MBS2016.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("original_Rahman_MBS2016/problem.yaml")
   res = si.detect(m, reconstruct=True)
   print(res)
   if not res.identifiable:
       print(res.reduce())

Result
------

.. code-block:: text

   Result:  structurally locally identifiable (rank 9 / 9)

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt susceptible = -susceptible*(infected_moderate*infected_moderate_transmission_rate + infected_moderate_transmission_rate*infected_normal*infected_normal_transmission_rate_relative + infected_moderate_transmission_rate*infected_weak*infected_weak_transmission_rate_relative + infected_moderate_transmission_rate*(treated_moderate + treated_normal + treated_weak)/25)*exp(-behavioural_change_rate*(infected_moderate + infected_normal + infected_weak + treated_moderate + treated_normal + treated_weak))/(infected_moderate + infected_normal + infected_weak + susceptible + treated_moderate + treated_normal + treated_weak) - 18*susceptible/625 + 1032672
   d/dt infected_normal = -infected_normal*infected_normal_worsen_rate - 111*infected_normal/1250 + susceptible*(infected_moderate*infected_moderate_transmission_rate + infected_moderate_transmission_rate*infected_normal*infected_normal_transmission_rate_relative + infected_moderate_transmission_rate*infected_weak*infected_weak_transmission_rate_relative + infected_moderate_transmission_rate*(treated_moderate + treated_normal + treated_weak)/25)*exp(-behavioural_change_rate*(infected_moderate + infected_normal + infected_weak + treated_moderate + treated_normal + treated_weak))/(infected_moderate + infected_normal + infected_weak + susceptible + treated_moderate + treated_normal + treated_weak)
   d/dt infected_moderate = -infected_moderate*infected_moderate_worsen_rate - 171*infected_moderate/1250 + infected_normal*infected_normal_worsen_rate
   d/dt infected_weak = infected_moderate*infected_moderate_worsen_rate - infected_weak*infected_weak_treatment_rate - 777*infected_weak/2500
   d/dt treated_normal = treated_moderate*treated_moderate_improve_rate - 51*treated_normal/1250
   d/dt treated_moderate = -treated_moderate*treated_moderate_improve_rate - 33*treated_moderate/625 + treated_weak*treated_weak_improve_rate
   d/dt treated_weak = infected_weak*infected_weak_treatment_rate - treated_weak*treated_weak_improve_rate - 219*treated_weak/1250

Observables
-----------

.. code-block:: text

   observable_prevalence = -100*susceptible/(infected_moderate + infected_normal + infected_weak + susceptible + treated_moderate + treated_normal + treated_weak) + 100

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   susceptible = 17940000
   infected_normal = 16300
   infected_moderate = 9000
   infected_weak = 11000
   treated_normal = 0
   treated_moderate = 0
   treated_weak = 0
