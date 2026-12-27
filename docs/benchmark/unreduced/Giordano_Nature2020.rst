:orphan:

Giordano_Nature2020
===================

:doc:`Benchmark <../../benchmark>`, PEtab, before reduction

Compartmental epidemiological model (SIDARTHE, distinguishing detected/undetected and symptom
severity) of the COVID-19 epidemic in Italy.

:download:`PEtab problem <../files/unreduced_Giordano_Nature2020.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("unreduced_Giordano_Nature2020/Giordano_Nature2020.yaml")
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
   * - init\_I, init\_D, init\_A, init\_R
     - fixed
     - estimated
   * - initial value of S
     - fixed number
     - 1 - init\_I - init\_D - init\_A - init\_R

Result
------

.. code-block:: text

   Result:  structurally locally identifiable (rank 47 / 47)

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt S = -S*(A*piecewise(gamma_0, time <= 4, gamma_4, time <= 22, gamma_22, time <= 28, gamma_28) + D*piecewise(beta_0, time <= 4, beta_4, time <= 22, beta_22) + I*piecewise(alpha_0, time <= 4, alpha_4, time <= 22, alpha_22, time <= 28, alpha_28) + R*piecewise(delta_0, time <= 4, delta_4, time <= 22, delta_22))
   d/dt I = -I*(lam_0 + si_step1*(-lam_0 + lam_22)) - I*piecewise(epsilon_0, time <= 12, epsilon_12, time <= 38, epsilon_38) - I*piecewise(zeta_0, time <= 22, zeta_22, time <= 38, zeta_38) + S*(A*piecewise(gamma_0, time <= 4, gamma_4, time <= 22, gamma_22, time <= 28, gamma_28) + D*piecewise(beta_0, time <= 4, beta_4, time <= 22, beta_22) + I*piecewise(alpha_0, time <= 4, alpha_4, time <= 22, alpha_22, time <= 28, alpha_28) + R*piecewise(delta_0, time <= 4, delta_4, time <= 22, delta_22))
   d/dt D = -D*piecewise(eta_0, time <= 22, eta_22, time <= 38, eta_38) - D*piecewise(rho_0, time <= 22, rho_22, time <= 38, rho_38) + I*piecewise(epsilon_0, time <= 12, epsilon_12, time <= 38, epsilon_38)
   d/dt CumDiag = A*theta + A*(mu_0 + si_step2*(-mu_0 + mu_22)) + I*piecewise(epsilon_0, time <= 12, epsilon_12, time <= 38, epsilon_38)
   d/dt A = -A*theta - A*(mu_0 + si_step2*(-mu_0 + mu_22)) - A*piecewise(kappa_0, time <= 22, kappa_22, time <= 38, kappa_38) + I*piecewise(zeta_0, time <= 22, zeta_22, time <= 38, zeta_38)
   d/dt H = A*piecewise(kappa_0, time <= 22, kappa_22, time <= 38, kappa_38) + D*piecewise(rho_0, time <= 22, rho_22, time <= 38, rho_38) + I*(lam_0 + si_step1*(-lam_0 + lam_22)) + R*piecewise(xi_0, time <= 22, xi_22, time <= 38, xi_38) + T*piecewise(sigma_0, time <= 22, sigma_22, time <= 38, sigma_38)
   d/dt R = A*theta + D*piecewise(eta_0, time <= 22, eta_22, time <= 38, eta_38) - R*(nu_0 + si_step3*(-nu_0 + nu_22)) - R*piecewise(xi_0, time <= 22, xi_22, time <= 38, xi_38)
   d/dt DiagHealed = D*piecewise(rho_0, time <= 22, rho_22, time <= 38, rho_38) + R*piecewise(xi_0, time <= 22, xi_22, time <= 38, xi_38) + T*piecewise(sigma_0, time <= 22, sigma_22, time <= 38, sigma_38)
   d/dt T = A*(mu_0 + si_step2*(-mu_0 + mu_22)) + R*(nu_0 + si_step3*(-nu_0 + nu_22)) - T*tau - T*piecewise(sigma_0, time <= 22, sigma_22, time <= 38, sigma_38)
   d/dt E = T*tau
   d/dt si_step1 = 0
   d/dt si_step2 = 0
   d/dt si_step3 = 0

Observables
-----------

.. code-block:: text

   observable_TotalCases = CumDiag
   observable_Deaths = E
   observable_Recovered = DiagHealed
   observable_CurrentCases = D + R + T
   observable_DiagHome = D
   observable_Hospit = R
   observable_ICU = T

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   S = -init_A - init_D - init_I - init_R + 1
   I = init_I
   D = init_D
   CumDiag = init_D + init_R
   A = init_A
   H = 0
   R = init_R
   DiagHealed = 0
   T = 0
   E = 0
   si_step1 = 0
   si_step2 = 0
   si_step3 = 0

Events
------

.. code-block:: text

   t = 22: si_step1 = 1
   t = 22: si_step2 = 1
   t = 22: si_step3 = 1
