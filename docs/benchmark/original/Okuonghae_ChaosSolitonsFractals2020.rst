:orphan:

Okuonghae_ChaosSolitonsFractals2020
===================================

:doc:`Benchmark <../../benchmark>`, PEtab, as published

Compartmental epidemiological model of COVID-19 in Lagos, Nigeria, including asymptomatic and
detected infections.

The problem is `Okuonghae_ChaosSolitonsFractals2020 <https://github.com/Benchmarking-Initiative/Benchmark-Models-PEtab/tree/master/problems/Okuonghae_ChaosSolitonsFractals2020>`__ of the PEtab benchmark collection,
unchanged.

:download:`PEtab problem <../files/original_Okuonghae_ChaosSolitonsFractals2020.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("original_Okuonghae_ChaosSolitonsFractals2020/problem.yaml")
   res = si.detect(m, reconstruct=True)
   print(res)
   if not res.identifiable:
       print(res.reduce())

Result
------

.. code-block:: text

   Result:  structurally locally identifiable (rank 14 / 14)

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt susceptible = -susceptible*transmission_rate_effective*(alpha*asymptomatic + symptomatic)/(asymptomatic + exposed + recovered + susceptible + symptomatic)
   d/dt exposed = -exposed*nu*sigma - exposed*sigma*(1 - nu) + susceptible*transmission_rate_effective*(alpha*asymptomatic + symptomatic)/(asymptomatic + exposed + recovered + susceptible + symptomatic)
   d/dt asymptomatic = -asymptomatic*gamma_a - asymptomatic*theta + exposed*nu*sigma
   d/dt symptomatic = -d_0*symptomatic + exposed*sigma*(1 - nu) - gamma_0*symptomatic - psi*symptomatic
   d/dt detected = asymptomatic*theta - d_D*detected - detected*gamma_i + psi*symptomatic
   d/dt recovered = asymptomatic*gamma_a + detected*gamma_i + gamma_0*symptomatic
   d/dt deceased = d_0*symptomatic + d_D*detected
   d/dt detected_cumulative = asymptomatic*theta + psi*symptomatic

Observables
-----------

.. code-block:: text

   observable_ActiveCases = detected
   observable_Cumulative = detected_cumulative

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   susceptible = 14367982
   exposed = exposed_start
   asymptomatic = asymptomatic_start
   symptomatic = symptomatic_start
   detected = 1
   recovered = 0
   deceased = 0
   detected_cumulative = 1
