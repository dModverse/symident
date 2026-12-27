:orphan:

Zhao_QuantBiol2020
==================

:doc:`Benchmark <../../benchmark>`, PEtab, before reduction

Compartmental epidemiological model of COVID-19 in Wuhan, Hubei and the rest of China, with
quarantined and unquarantined infected individuals.

:download:`PEtab problem <../files/unreduced_Zhao_QuantBiol2020.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("unreduced_Zhao_QuantBiol2020/Zhao_QuantBiol2020.yaml")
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
   * - alpha\_Stage\_\*
     - R\_Stage\_\* times gamma\_1, with R\_Stage\_\* estimated
     - estimated
   * - init\_U\_Stage\_\*, init\_Q\_Stage\_\*
     - fixed numbers per stage
     - estimated
   * - sigma
     - fixed at 0
     - removed

Result
------

.. code-block:: text

   Result:  structurally locally identifiable (rank 35 / 35)

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt S = -S*U*alpha/N
   d/dt U = -U*gamma_1 + S*U*alpha/N
   d/dt Q = -Q*gamma_2 + U*gamma_1
   d/dt C = Q*gamma_2

Observables
-----------

.. code-block:: text

   confirmed_infected = C

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   [Wuhan_Stage_I]
   alpha = alpha_Stage_I_Wuhan
   N = 9010000
   gamma_1 = gamma_1_Stage_I_Wuhan
   gamma_2 = gamma_2_Stage_I_Wuhan
   S = 9010000
   U = init_U_Stage_I_Wuhan
   Q = init_Q_Stage_I_Wuhan
   C = 258

   [Wuhan_Stage_II]
   alpha = alpha_Stage_II_Wuhan
   N = 9010000
   gamma_1 = gamma_1_Stage_II_Wuhan
   gamma_2 = gamma_2_Stage_II_Wuhan
   S = 9010000
   U = init_U_Stage_II_Wuhan
   Q = init_Q_Stage_II_Wuhan
   C = 2000

   [Wuhan_Stage_III]
   alpha = alpha_Stage_III_Wuhan
   N = 9010000
   gamma_1 = gamma_1_Stage_III_Wuhan
   gamma_2 = gamma_2_Stage_III_Wuhan
   S = 9010000
   U = init_U_Stage_III_Wuhan
   Q = init_Q_Stage_III_Wuhan
   C = 36000

   [Hubei_Stage_I]
   alpha = alpha_Stage_I_Hubei
   N = 48000000
   gamma_1 = gamma_1_Stage_I_Hubei
   gamma_2 = gamma_2_Stage_I_Hubei
   S = 48000000
   U = init_U_Stage_I_Hubei
   Q = init_Q_Stage_I_Hubei
   C = 0

   [Hubei_Stage_II]
   alpha = alpha_Stage_II_Hubei
   N = 48000000
   gamma_1 = gamma_1_Stage_II_Hubei
   gamma_2 = gamma_2_Stage_II_Hubei
   S = 48000000
   U = init_U_Stage_II_Hubei
   Q = init_Q_Stage_II_Hubei
   C = 1600

   [China_Stage_I]
   alpha = alpha_Stage_I_China
   N = 1335000000
   gamma_1 = gamma_1_Stage_I_China
   gamma_2 = gamma_2_Stage_I_China
   S = 1335000000
   U = init_U_Stage_I_China
   Q = init_Q_Stage_I_China
   C = 0

   [China_Stage_II]
   alpha = alpha_Stage_II_China
   N = 1335000000
   gamma_1 = gamma_1_Stage_II_China
   gamma_2 = gamma_2_Stage_II_China
   S = 1335000000
   U = init_U_Stage_II_China
   Q = init_Q_Stage_II_China
   C = 4000

Conditions
----------

.. code-block:: text

   Wuhan_Stage_I
   Wuhan_Stage_II
   Wuhan_Stage_III
   Hubei_Stage_I
   Hubei_Stage_II
   China_Stage_I
   China_Stage_II
