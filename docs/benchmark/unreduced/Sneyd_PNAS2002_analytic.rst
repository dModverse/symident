:orphan:

Sneyd_PNAS2002_analytic
=======================

:doc:`Benchmark <../../benchmark>`, PEtab, before reduction

Kinetic model of the type-2 IP3 receptor, fitted to time courses of calcium release from liver
microsomes at varying IP3 and calcium concentrations.

:download:`PEtab problem <../files/unreduced_Sneyd_PNAS2002_analytic.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("unreduced_Sneyd_PNAS2002_analytic/Sneyd_PNAS2002_analytic.yaml")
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
   * - kb\_RO
     - not in the model
     - basal rate, estimated
   * - initial values
     - all receptors in IPR\_R, sum 1
     - closed form from init\_IPR\_O, the initial value of IPR\_O, estimated

Result
------

.. code-block:: text

   Result:  rank 14 / 16  |  2 non-identifiable directions

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Curved:
     X₁  (exact)
         ξ(k1)  :  + k1*l_2
         ξ(k_1) :  + k_1*l_2
         ξ(l2)  :  - k_1*l2
         ξ(l_2) :  - k_1*l_2

     X₂  (exact)
         ξ(k4)  :  + k4*l_6
         ξ(k_4) :  + k_4*l_6
         ξ(l6)  :  - k_4*l6
         ξ(l_6) :  - k_4*l_6

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 2 of 2 directions.

   Trafo (non-identity entries)
     k1  = q_3/(2*q_1)
     k4  = q_6/(2*q_4)
     k_1 = q_3/2
     k_4 = q_6/2
     l2  = q_3/(2*q_2)
     l6  = q_6/(2*q_5)
     l_2 = q_3/2
     l_6 = q_6/2

   Invariants:
     q_1 = k1^-1*k_1
     q_2 = l2^-1*l_2
     q_3 = l_2 + k_1
     q_4 = k4^-1*k_4
     q_5 = l6^-1*l_6
     q_6 = l_6 + k_4

   Sections:
     {X₁}  k_1 = l_2
     {X₂}  k_4 = l_6
     summary(detailed=True) explains each section.

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt IPR_O = -Ca*IPR_O*(k_4*l6/l_6 + l6)/(Ca + k_4*l6/(k4*l_6)) + IP3*IPR_R*(Ca*l4 + k_2*l4/l_4)/(Ca*(k1*k_2*l4*l_2/(k2*k_1*l2*l_4) + 1) + k_2*l4/(k2*l_4)) + IPR_A*k_1*l2*(k_4 + l_6)/(k1*l_2*(Ca + k_1*l2/(k1*l_2))) - IPR_O*k3*k_4*l6/(k4*l_6*(Ca + k_4*l6/(k4*l_6))) - IPR_O*(Ca*l_4 + k_2)/(Ca*k4*l_6/(k_4*l6) + 1) + IPR_R*kb_RO + IPR_S*k_3
   d/dt IPR_R = -Ca*IPR_R*(k_1*l2/l_2 + l2)/(Ca*(1 + k2*k_1*l2*l_4/(k1*k_2*l4*l_2)) + k_1*l2/(k1*l_2)) - IP3*IPR_R*(Ca*l4 + k_2*l4/l_4)/(Ca*(k1*k_2*l4*l_2/(k2*k_1*l2*l_4) + 1) + k_2*l4/(k2*l_4)) + IPR_I1*(k_1 + l_2) + IPR_O*(Ca*l_4 + k_2)/(Ca*k4*l_6/(k_4*l6) + 1) - IPR_R*kb_RO
   d/dt IPR_I1 = Ca*IPR_R*(k_1*l2/l_2 + l2)/(Ca*(1 + k2*k_1*l2*l_4/(k1*k_2*l4*l_2)) + k_1*l2/(k1*l_2)) - IPR_I1*(k_1 + l_2)
   d/dt IPR_A = -Ca*IPR_A*(k_1*l2/l_2 + l2)/(Ca + k_1*l2/(k1*l_2)) + Ca*IPR_O*(k_4*l6/l_6 + l6)/(Ca + k_4*l6/(k4*l_6)) - IPR_A*k_1*l2*(k_4 + l_6)/(k1*l_2*(Ca + k_1*l2/(k1*l_2))) + IPR_I2*(k_1 + l_2)
   d/dt IPR_I2 = Ca*IPR_A*(k_1*l2/l_2 + l2)/(Ca + k_1*l2/(k1*l_2)) - IPR_I2*(k_1 + l_2)
   d/dt IPR_S = IPR_O*k3*k_4*l6/(k4*l_6*(Ca + k_4*l6/(k4*l_6))) - IPR_S*k_3

Observables
-----------

.. code-block:: text

   open_probability = (9*IPR_A/10 + IPR_O/10)^4

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   IPR_O = init_IPR_O
   IPR_R = init_IPR_O*k_2/kb_RO
   IPR_I1 = 0
   IPR_A = 0
   IPR_I2 = 0
   IPR_S = init_IPR_O*k3/k_3

   [Ca_dose_response__1]
   Ca = 1/10
   IP3 = 10

   [Ca_dose_response__2]
   Ca = 1/5
   IP3 = 10

   [Ca_dose_response__3, IP3_dose_response__3]
   Ca = 2/5
   IP3 = 10

   [Ca_dose_response__4]
   Ca = 1
   IP3 = 10

   [Ca_dose_response__5]
   Ca = 3
   IP3 = 10

   [Ca_dose_response__6]
   Ca = 10
   IP3 = 10

   [IP3_dose_response__1]
   Ca = 2/5
   IP3 = 3

   [IP3_dose_response__2]
   Ca = 2/5
   IP3 = 5

Conditions
----------

.. code-block:: text

   Ca_dose_response__1
   Ca_dose_response__2
   Ca_dose_response__3
   Ca_dose_response__4
   Ca_dose_response__5
   Ca_dose_response__6
   IP3_dose_response__1
   IP3_dose_response__2
   IP3_dose_response__3
