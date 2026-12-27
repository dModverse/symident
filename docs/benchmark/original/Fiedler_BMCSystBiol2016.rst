:orphan:

Fiedler_BMCSystBiol2016
=======================

:doc:`Benchmark <../../benchmark>`, PEtab, as published

Reaction network model of RAF/MEK/ERK signaling with ERK feedback in HeLa cells, fitted to
phospho-MEK/ERK data without and with RAF or MEK inhibitors.

The problem is `Fiedler_BMCSystBiol2016 <https://github.com/Benchmarking-Initiative/Benchmark-Models-PEtab/tree/master/problems/Fiedler_BMCSystBiol2016>`__ of the PEtab benchmark collection,
unchanged.

:download:`PEtab problem <../files/original_Fiedler_BMCSystBiol2016.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("original_Fiedler_BMCSystBiol2016/problem.yaml")
   res = si.detect(m, reconstruct=True)
   print(res)
   if not res.identifiable:
       print(res.reduce())

Result
------

.. code-block:: text

   Result:  structurally locally identifiable (rank 20 / 20)

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt RAF = -K_1*RAF*(k10 - k11*(-1 + exp(-time/tau1))*exp(-time/tau2))/(K_1 + pERK) + k2*pRAF
   d/dt pRAF = K_1*RAF*(k10 - k11*(-1 + exp(-time/tau1))*exp(-time/tau2))/(K_1 + pERK) - k2*pRAF
   d/dt MEK = -K_2*MEK*k3*pRAF/(K_2 + Sorafenib) + k4*pMEK
   d/dt pMEK = K_2*MEK*k3*pRAF/(K_2 + Sorafenib) - k4*pMEK
   d/dt ERK = -ERK*K_3*k5*pMEK/(K_3 + UO126) + k6*pERK
   d/dt pERK = ERK*K_3*k5*pMEK/(K_3 + UO126) - k6*pERK

Observables
-----------

.. code-block:: text

   [model1_data1]
   pErk = pERK*s_pErk_20140430_gel1
   pErk_2 = pERK*s_pErk_20140505_gel1
   pMek = pMEK*s_pMek_20140430_gel1
   pMek_2 = pMEK*s_pMek_20140505_gel1

   [model1_data2, model1_data3]
   pErk = pERK*s_pErk_20140430_gel2
   pErk_2 = pERK*s_pErk_20140505_gel2
   pMek = pMEK*s_pMek_20140430_gel2
   pMek_2 = pMEK*s_pMek_20140505_gel2

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   RAF = -(K_1*k10*k3*k5 + K_1*k10*k3*k6 - K_1*k10*k4*k6 - K_1*k2*k4*k6 + sqrt(K_1*(K_1*k10^2*k3^2*k5^2 + 2*K_1*k10^2*k3^2*k5*k6 + K_1*k10^2*k3^2*k6^2 + 2*K_1*k10^2*k3*k4*k5*k6 + 2*K_1*k10^2*k3*k4*k6^2 + K_1*k10^2*k4^2*k6^2 + 2*K_1*k10*k2*k3*k4*k5*k6 + 2*K_1*k10*k2*k3*k4*k6^2 + 2*K_1*k10*k2*k4^2*k6^2 + K_1*k2^2*k4^2*k6^2 + 4*k10*k2*k3*k4*k5*k6)))/(2*K_1*k10*k3*k5 + 2*K_1*k10*k3*k6 + 2*K_1*k2*k3*k5 + 2*K_1*k2*k3*k6 + 2*k2*k3*k5) + 1
   pRAF = (K_1*k10*k3*k5 + K_1*k10*k3*k6 - K_1*k10*k4*k6 - K_1*k2*k4*k6 + sqrt(K_1*(K_1*k10^2*k3^2*k5^2 + 2*K_1*k10^2*k3^2*k5*k6 + K_1*k10^2*k3^2*k6^2 + 2*K_1*k10^2*k3*k4*k5*k6 + 2*K_1*k10^2*k3*k4*k6^2 + K_1*k10^2*k4^2*k6^2 + 2*K_1*k10*k2*k3*k4*k5*k6 + 2*K_1*k10*k2*k3*k4*k6^2 + 2*K_1*k10*k2*k4^2*k6^2 + K_1*k2^2*k4^2*k6^2 + 4*k10*k2*k3*k4*k5*k6)))/(2*K_1*k10*k3*k5 + 2*K_1*k10*k3*k6 + 2*K_1*k2*k3*k5 + 2*K_1*k2*k3*k6 + 2*k2*k3*k5)
   MEK = -(K_1*k10*k3*k5 + K_1*k10*k3*k6 - K_1*k10*k4*k6 - K_1*k2*k4*k6 + sqrt(K_1^2*k10^2*k3^2*k5^2 + 2*K_1^2*k10^2*k3^2*k5*k6 + K_1^2*k10^2*k3^2*k6^2 + 2*K_1^2*k10^2*k3*k4*k5*k6 + 2*K_1^2*k10^2*k3*k4*k6^2 + K_1^2*k10^2*k4^2*k6^2 + 2*K_1^2*k10*k2*k3*k4*k5*k6 + 2*K_1^2*k10*k2*k3*k4*k6^2 + 2*K_1^2*k10*k2*k4^2*k6^2 + K_1^2*k2^2*k4^2*k6^2 + 4*K_1*k10*k2*k3*k4*k5*k6))/(K_1*k10*k3*k6 + K_1*k10*k4*k6 + K_1*k2*k4*k6 + k5*(K_1*k10*k3 + 2*K_1*k10*k4 + k2*k4*(2*K_1 + 2)) + sqrt(K_1^2*k10^2*k3^2*k5^2 + 2*K_1^2*k10^2*k3^2*k5*k6 + K_1^2*k10^2*k3^2*k6^2 + 2*K_1^2*k10^2*k3*k4*k5*k6 + 2*K_1^2*k10^2*k3*k4*k6^2 + K_1^2*k10^2*k4^2*k6^2 + 2*K_1^2*k10*k2*k3*k4*k5*k6 + 2*K_1^2*k10*k2*k3*k4*k6^2 + 2*K_1^2*k10*k2*k4^2*k6^2 + K_1^2*k2^2*k4^2*k6^2 + 4*K_1*k10*k2*k3*k4*k5*k6)) + 1
   pMEK = (K_1*k10*k3*k5 + K_1*k10*k3*k6 - K_1*k10*k4*k6 - K_1*k2*k4*k6 + sqrt(K_1^2*k10^2*k3^2*k5^2 + 2*K_1^2*k10^2*k3^2*k5*k6 + K_1^2*k10^2*k3^2*k6^2 + 2*K_1^2*k10^2*k3*k4*k5*k6 + 2*K_1^2*k10^2*k3*k4*k6^2 + K_1^2*k10^2*k4^2*k6^2 + 2*K_1^2*k10*k2*k3*k4*k5*k6 + 2*K_1^2*k10*k2*k3*k4*k6^2 + 2*K_1^2*k10*k2*k4^2*k6^2 + K_1^2*k2^2*k4^2*k6^2 + 4*K_1*k10*k2*k3*k4*k5*k6))/(K_1*k10*k3*k6 + K_1*k10*k4*k6 + K_1*k2*k4*k6 + k5*(K_1*k10*k3 + 2*K_1*k10*k4 + k2*k4*(2*K_1 + 2)) + sqrt(K_1^2*k10^2*k3^2*k5^2 + 2*K_1^2*k10^2*k3^2*k5*k6 + K_1^2*k10^2*k3^2*k6^2 + 2*K_1^2*k10^2*k3*k4*k5*k6 + 2*K_1^2*k10^2*k3*k4*k6^2 + K_1^2*k10^2*k4^2*k6^2 + 2*K_1^2*k10*k2*k3*k4*k5*k6 + 2*K_1^2*k10*k2*k3*k4*k6^2 + 2*K_1^2*k10*k2*k4^2*k6^2 + K_1^2*k2^2*k4^2*k6^2 + 4*K_1*k10*k2*k3*k4*k5*k6))
   ERK = 1 - (K_1*k10*k3*k5^2 + K_1*k10*k3*k5*k6 - K_1*k10*k4*k5*k6 - K_1*k2*k4*k5*k6 + k5*sqrt(K_1^2*k10^2*k3^2*k5^2 + 2*K_1^2*k10^2*k3^2*k5*k6 + K_1^2*k10^2*k3^2*k6^2 + 2*K_1^2*k10^2*k3*k4*k5*k6 + 2*K_1^2*k10^2*k3*k4*k6^2 + K_1^2*k10^2*k4^2*k6^2 + 2*K_1^2*k10*k2*k3*k4*k5*k6 + 2*K_1^2*k10*k2*k3*k4*k6^2 + 2*K_1^2*k10*k2*k4^2*k6^2 + K_1^2*k2^2*k4^2*k6^2 + 4*K_1*k10*k2*k3*k4*k5*k6))/(K_1*k10*k3*(k5^2 + 2*k5*k6 + k6^2) + K_1*k10*k4*(k5*k6 + k6^2) + k2*k4*(K_1*(k5*k6 + k6^2) + 2*k5*k6) + (k5 + k6)*sqrt(K_1^2*k10^2*k3^2*k5^2 + 2*K_1^2*k10^2*k3^2*k5*k6 + K_1^2*k10^2*k3^2*k6^2 + 2*K_1^2*k10^2*k3*k4*k5*k6 + 2*K_1^2*k10^2*k3*k4*k6^2 + K_1^2*k10^2*k4^2*k6^2 + 2*K_1^2*k10*k2*k3*k4*k5*k6 + 2*K_1^2*k10*k2*k3*k4*k6^2 + 2*K_1^2*k10*k2*k4^2*k6^2 + K_1^2*k2^2*k4^2*k6^2 + 4*K_1*k10*k2*k3*k4*k5*k6))
   pERK = (K_1*k10*k3*k5^2 + K_1*k10*k3*k5*k6 - K_1*k10*k4*k5*k6 - K_1*k2*k4*k5*k6 + k5*sqrt(K_1^2*k10^2*k3^2*k5^2 + 2*K_1^2*k10^2*k3^2*k5*k6 + K_1^2*k10^2*k3^2*k6^2 + 2*K_1^2*k10^2*k3*k4*k5*k6 + 2*K_1^2*k10^2*k3*k4*k6^2 + K_1^2*k10^2*k4^2*k6^2 + 2*K_1^2*k10*k2*k3*k4*k5*k6 + 2*K_1^2*k10*k2*k3*k4*k6^2 + 2*K_1^2*k10*k2*k4^2*k6^2 + K_1^2*k2^2*k4^2*k6^2 + 4*K_1*k10*k2*k3*k4*k5*k6))/(K_1*k10*k3*(k5^2 + 2*k5*k6 + k6^2) + K_1*k10*k4*(k5*k6 + k6^2) + k2*k4*(K_1*(k5*k6 + k6^2) + 2*k5*k6) + (k5 + k6)*sqrt(K_1^2*k10^2*k3^2*k5^2 + 2*K_1^2*k10^2*k3^2*k5*k6 + K_1^2*k10^2*k3^2*k6^2 + 2*K_1^2*k10^2*k3*k4*k5*k6 + 2*K_1^2*k10^2*k3*k4*k6^2 + K_1^2*k10^2*k4^2*k6^2 + 2*K_1^2*k10*k2*k3*k4*k5*k6 + 2*K_1^2*k10*k2*k3*k4*k6^2 + 2*K_1^2*k10*k2*k4^2*k6^2 + K_1^2*k2^2*k4^2*k6^2 + 4*K_1*k10*k2*k3*k4*k5*k6))

   [model1_data1]
   Sorafenib = 0
   UO126 = 0

   [model1_data2]
   Sorafenib = 5
   UO126 = 0

   [model1_data3]
   Sorafenib = 0
   UO126 = 30

Conditions
----------

.. code-block:: text

   model1_data1
   model1_data2
   model1_data3
