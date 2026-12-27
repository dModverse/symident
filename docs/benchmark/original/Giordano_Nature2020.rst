:orphan:

Giordano_Nature2020
===================

:doc:`Benchmark <../../benchmark>`, PEtab, as published

Compartmental epidemiological model (SIDARTHE, distinguishing detected/undetected and symptom
severity) of the COVID-19 epidemic in Italy.

The problem is `Giordano_Nature2020 <https://github.com/Benchmarking-Initiative/Benchmark-Models-PEtab/tree/master/problems/Giordano_Nature2020>`__ of the PEtab benchmark collection,
unchanged.

:download:`PEtab problem <../files/original_Giordano_Nature2020.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("original_Giordano_Nature2020/problem.yaml")
   res = si.detect(m, reconstruct=True)
   print(res)
   if not res.identifiable:
       print(res.reduce())

Result
------

.. code-block:: text

   Result:  structurally locally identifiable (rank 43 / 43)

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt Susceptible = -Susceptible*(Ailing*(-gamma_0*si_step4 + gamma_0 + 11*si_step3/100 + piecewise(gamma_22, (time <= 28) & (time > 22), 0) + piecewise(gamma_28, (time <= 50) & (time > 28), 0) + piecewise(gamma_4, (time <= 22) & (time > 4), 0)) + Diagnosed*(-beta_0*si_step6 + beta_0 + si_step5/200 + piecewise(beta_22, (time <= 50) & (time > 22), 0) + piecewise(beta_4, (time <= 22) & (time > 4), 0)) + Infected*(-alpha_0*si_step8 + alpha_0 + 21*si_step7/100 + piecewise(alpha_22, (time <= 28) & (time > 22), 0) + piecewise(alpha_28, (time <= 50) & (time > 28), 0) + piecewise(alpha_4, (time <= 22) & (time > 4), 0)) + Recognized*(-delta_0*si_step2 + delta_0 + si_step1/200 + piecewise(delta_22, (time <= 50) & (time > 22), 0) + piecewise(delta_4, (time <= 22) & (time > 4), 0)))
   d/dt Infected = -Infected*(-lam_0*si_step10 + lam_0 + 2*si_step9/25 + piecewise(lam_22, (time <= 50) & (time > 22), 0)) - Infected*(si_step11/40 - si_step12*zeta_0 + zeta_0 + piecewise(zeta_22, (time <= 38) & (time > 22), 0) + piecewise(zeta_38, (time <= 50) & (time > 38), 0)) - Infected*(-epsilon_0*si_step14 + epsilon_0 + si_step13/5 + piecewise(epsilon_12, (time <= 38) & (time > 12), 0) + piecewise(epsilon_38, (time <= 50) & (time > 38), 0)) + Susceptible*(Ailing*(-gamma_0*si_step4 + gamma_0 + 11*si_step3/100 + piecewise(gamma_22, (time <= 28) & (time > 22), 0) + piecewise(gamma_28, (time <= 50) & (time > 28), 0) + piecewise(gamma_4, (time <= 22) & (time > 4), 0)) + Diagnosed*(-beta_0*si_step6 + beta_0 + si_step5/200 + piecewise(beta_22, (time <= 50) & (time > 22), 0) + piecewise(beta_4, (time <= 22) & (time > 4), 0)) + Infected*(-alpha_0*si_step8 + alpha_0 + 21*si_step7/100 + piecewise(alpha_22, (time <= 28) & (time > 22), 0) + piecewise(alpha_28, (time <= 50) & (time > 28), 0) + piecewise(alpha_4, (time <= 22) & (time > 4), 0)) + Recognized*(-delta_0*si_step2 + delta_0 + si_step1/200 + piecewise(delta_22, (time <= 50) & (time > 22), 0) + piecewise(delta_4, (time <= 22) & (time > 4), 0)))
   d/dt Diagnosed = -Diagnosed*(-eta_0*si_step18 + eta_0 + si_step17/40 + piecewise(eta_22, (time <= 38) & (time > 22), 0) + piecewise(eta_38, (time <= 50) & (time > 38), 0)) - Diagnosed*(-rho_0*si_step16 + rho_0 + si_step15/50 + piecewise(rho_22, (time <= 38) & (time > 22), 0) + piecewise(rho_38, (time <= 50) & (time > 38), 0)) + Infected*(-epsilon_0*si_step14 + epsilon_0 + si_step13/5 + piecewise(epsilon_12, (time <= 38) & (time > 12), 0) + piecewise(epsilon_38, (time <= 50) & (time > 38), 0))
   d/dt Ailing = -Ailing*theta - Ailing*(-mu_0*si_step20 + mu_0 + 2*si_step19/25 + piecewise(mu_22, (time <= 50) & (time > 22), 0)) - Ailing*(-kappa_0*si_step22 + kappa_0 + si_step21/50 + piecewise(kappa_22, (time <= 38) & (time > 22), 0) + piecewise(kappa_38, (time <= 50) & (time > 38), 0)) + Infected*(si_step11/40 - si_step12*zeta_0 + zeta_0 + piecewise(zeta_22, (time <= 38) & (time > 22), 0) + piecewise(zeta_38, (time <= 50) & (time > 38), 0))
   d/dt Recognized = Ailing*theta + Diagnosed*(-eta_0*si_step18 + eta_0 + si_step17/40 + piecewise(eta_22, (time <= 38) & (time > 22), 0) + piecewise(eta_38, (time <= 50) & (time > 38), 0)) - Recognized*(-nu_0*si_step26 + nu_0 + 3*si_step25/200 + piecewise(nu_22, (time <= 50) & (time > 22), 0)) - Recognized*(si_step23/50 - si_step24*xi_0 + xi_0 + piecewise(xi_22, (time <= 38) & (time > 22), 0) + piecewise(xi_38, (time <= 50) & (time > 38), 0))
   d/dt Threatened = Ailing*(-mu_0*si_step20 + mu_0 + 2*si_step19/25 + piecewise(mu_22, (time <= 50) & (time > 22), 0)) + Recognized*(-nu_0*si_step26 + nu_0 + 3*si_step25/200 + piecewise(nu_22, (time <= 50) & (time > 22), 0)) - Threatened*tau - Threatened*(si_step27/100 - si_step28*sigma_0 + sigma_0 + piecewise(sigma_22, (time <= 38) & (time > 22), 0) + piecewise(sigma_38, (time <= 50) & (time > 38), 0))
   d/dt Healed = Ailing*(-kappa_0*si_step22 + kappa_0 + si_step21/50 + piecewise(kappa_22, (time <= 38) & (time > 22), 0) + piecewise(kappa_38, (time <= 50) & (time > 38), 0)) + Diagnosed*(-rho_0*si_step16 + rho_0 + si_step15/50 + piecewise(rho_22, (time <= 38) & (time > 22), 0) + piecewise(rho_38, (time <= 50) & (time > 38), 0)) + Infected*(-lam_0*si_step10 + lam_0 + 2*si_step9/25 + piecewise(lam_22, (time <= 50) & (time > 22), 0)) + Recognized*(si_step23/50 - si_step24*xi_0 + xi_0 + piecewise(xi_22, (time <= 38) & (time > 22), 0) + piecewise(xi_38, (time <= 50) & (time > 38), 0)) + Threatened*(si_step27/100 - si_step28*sigma_0 + sigma_0 + piecewise(sigma_22, (time <= 38) & (time > 22), 0) + piecewise(sigma_38, (time <= 50) & (time > 38), 0))
   d/dt Extinct = Threatened*tau
   d/dt CumulativeDiagnosed = Ailing*theta + Ailing*(-mu_0*si_step20 + mu_0 + 2*si_step19/25 + piecewise(mu_22, (time <= 50) & (time > 22), 0)) + Infected*(-epsilon_0*si_step14 + epsilon_0 + si_step13/5 + piecewise(epsilon_12, (time <= 38) & (time > 12), 0) + piecewise(epsilon_38, (time <= 50) & (time > 38), 0))
   d/dt DiagnosedHealed = Diagnosed*(-rho_0*si_step16 + rho_0 + si_step15/50 + piecewise(rho_22, (time <= 38) & (time > 22), 0) + piecewise(rho_38, (time <= 50) & (time > 38), 0)) + Recognized*(si_step23/50 - si_step24*xi_0 + xi_0 + piecewise(xi_22, (time <= 38) & (time > 22), 0) + piecewise(xi_38, (time <= 50) & (time > 38), 0)) + Threatened*(si_step27/100 - si_step28*sigma_0 + sigma_0 + piecewise(sigma_22, (time <= 38) & (time > 22), 0) + piecewise(sigma_38, (time <= 50) & (time > 38), 0))
   d/dt si_step1 = 0
   d/dt si_step2 = 0
   d/dt si_step3 = 0
   d/dt si_step4 = 0
   d/dt si_step5 = 0
   d/dt si_step6 = 0
   d/dt si_step7 = 0
   d/dt si_step8 = 0
   d/dt si_step9 = 0
   d/dt si_step10 = 0
   d/dt si_step11 = 0
   d/dt si_step12 = 0
   d/dt si_step13 = 0
   d/dt si_step14 = 0
   d/dt si_step15 = 0
   d/dt si_step16 = 0
   d/dt si_step17 = 0
   d/dt si_step18 = 0
   d/dt si_step19 = 0
   d/dt si_step20 = 0
   d/dt si_step21 = 0
   d/dt si_step22 = 0
   d/dt si_step23 = 0
   d/dt si_step24 = 0
   d/dt si_step25 = 0
   d/dt si_step26 = 0
   d/dt si_step27 = 0
   d/dt si_step28 = 0

Observables
-----------

.. code-block:: text

   observable_TotalCases = CumulativeDiagnosed
   observable_Deaths = Extinct
   observable_Recovered = DiagnosedHealed
   observable_CurrentCases = Diagnosed + Recognized + Threatened
   observable_DiagHome = Diagnosed
   observable_Hospit = Recognized
   observable_ICU = Threatened

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   Susceptible = 9999963/10000000
   Infected = 333333333/100000000000000
   Diagnosed = 333333333/1000000000000000
   Ailing = 83333333/5000000000000000
   Recognized = 333333333/10000000000000000
   Threatened = 0
   Healed = 0
   Extinct = 0
   CumulativeDiagnosed = 3666666663/10000000000000000
   DiagnosedHealed = 0
   si_step1 = 0
   si_step2 = 0
   si_step3 = 0
   si_step4 = 0
   si_step5 = 0
   si_step6 = 0
   si_step7 = 0
   si_step8 = 0
   si_step9 = 0
   si_step10 = 0
   si_step11 = 0
   si_step12 = 0
   si_step13 = 0
   si_step14 = 0
   si_step15 = 0
   si_step16 = 0
   si_step17 = 0
   si_step18 = 0
   si_step19 = 0
   si_step20 = 0
   si_step21 = 0
   si_step22 = 0
   si_step23 = 0
   si_step24 = 0
   si_step25 = 0
   si_step26 = 0
   si_step27 = 0
   si_step28 = 0

Events
------

.. code-block:: text

   t = 50: si_step1 = 1
   t = 4: si_step2 = 1
   t = 50: si_step3 = 1
   t = 4: si_step4 = 1
   t = 50: si_step5 = 1
   t = 4: si_step6 = 1
   t = 50: si_step7 = 1
   t = 4: si_step8 = 1
   t = 50: si_step9 = 1
   t = 22: si_step10 = 1
   t = 50: si_step11 = 1
   t = 22: si_step12 = 1
   t = 50: si_step13 = 1
   t = 12: si_step14 = 1
   t = 50: si_step15 = 1
   t = 22: si_step16 = 1
   t = 50: si_step17 = 1
   t = 22: si_step18 = 1
   t = 50: si_step19 = 1
   t = 22: si_step20 = 1
   t = 50: si_step21 = 1
   t = 22: si_step22 = 1
   t = 50: si_step23 = 1
   t = 22: si_step24 = 1
   t = 50: si_step25 = 1
   t = 22: si_step26 = 1
   t = 50: si_step27 = 1
   t = 22: si_step28 = 1
