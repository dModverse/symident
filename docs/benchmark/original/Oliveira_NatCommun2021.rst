:orphan:

Oliveira_NatCommun2021
======================

:doc:`Benchmark <../../benchmark>`, PEtab, as published

Compartmental epidemiological model of COVID-19 in Bahia, Brazil (state excluding the capital
Salvador), with non-detected cases, hospitalization and deaths.

The problem is `Oliveira_NatCommun2021 <https://github.com/Benchmarking-Initiative/Benchmark-Models-PEtab/tree/master/problems/Oliveira_NatCommun2021>`__ of the PEtab benchmark collection,
unchanged.

:download:`PEtab problem <../files/original_Oliveira_NatCommun2021.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("original_Oliveira_NatCommun2021/problem.yaml")
   res = si.detect(m, reconstruct=True)
   print(res)
   if not res.identifiable:
       print(res.reduce())

Result
------

.. code-block:: text

   Result:  rank 10 / 11  |  1 non-identifiable direction

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Translations:
     X₁  (exact)
         ξ(t_2) :  + 1

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 1 of 1 direction.

   Trafo (non-identity entries)
     t_2 = 1

   Sections:
     {X₁}  t_2 = 1
     summary(detailed=True) explains each section.

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt Exposed = -Exposed/4 + Susceptible*(Asymptomatic*delta_ + Symptomatic)*piecewise(beta_0, time < t_1, piecewise(beta_1, time < t_2, beta_1))/12098867
   d/dt Susceptible = -Susceptible*(Asymptomatic*delta_ + Symptomatic)*piecewise(beta_0, time < t_1, piecewise(beta_1, time < t_2, beta_1))/12098867
   d/dt Asymptomatic = -28571429*Asymptomatic/100000000 + Exposed/5
   d/dt Symptomatic = Exposed/20 - Symptomatic*h_hosp_rate/4 - Symptomatic*(1/4 - h_hosp_rate/4)
   d/dt Recovered = 28571429*Asymptomatic/100000000 + 731*Hospital*gamma_h/1000 + Symptomatic*(1/4 - h_hosp_rate/4)
   d/dt Hospital = -Hospital*gamma_h + 179*ICU*gamma_u/250 + 53*Symptomatic*h_hosp_rate/400
   d/dt ICU = 7*Hospital*gamma_h/50 - ICU*gamma_u + 47*Symptomatic*h_hosp_rate/400
   d/dt Deaths = 129*Hospital*gamma_h/1000 + 71*ICU*gamma_u/250
   d/dt Cumulative_cases = Exposed/20

Observables
-----------

.. code-block:: text

   cumulative_cases = Cumulative_cases
   cumulative_deaths = Deaths

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   Exposed = 12098867*exposed_init_concentration
   Susceptible = -12098867*asymptomatic_init_concentration - 12098867*exposed_init_concentration - 12098867*symptomatic_init_concentration + 12098867
   Asymptomatic = 12098867*asymptomatic_init_concentration
   Symptomatic = 12098867*symptomatic_init_concentration
   Recovered = 0
   Hospital = 0
   ICU = 0
   Deaths = 0
   Cumulative_cases = 12098867*symptomatic_init_concentration
