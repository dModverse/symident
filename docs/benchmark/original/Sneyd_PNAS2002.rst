:orphan:

Sneyd_PNAS2002
==============

:doc:`Benchmark <../../benchmark>`, PEtab, as published

Kinetic model of the type-2 IP3 receptor, fitted to time courses of calcium release from liver
microsomes at varying IP3 and calcium concentrations.

The problem is `Sneyd_PNAS2002 <https://github.com/Benchmarking-Initiative/Benchmark-Models-PEtab/tree/master/problems/Sneyd_PNAS2002>`__ of the PEtab benchmark collection,
unchanged.

:download:`PEtab problem <../files/original_Sneyd_PNAS2002.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("original_Sneyd_PNAS2002/problem.yaml")
   res = si.detect(m, reconstruct=True)
   print(res)
   if not res.identifiable:
       print(res.reduce())

Result
------

.. code-block:: text

   Result:  rank 12 / 14  |  2 non-identifiable directions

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

   d/dt IPR_O = -Ca*IPR_O*(k_4*l6/l_6 + l6)/(Ca + k_4*l6/(k4*l_6)) + IP3*IPR_R*(Ca*l4 + k_2*l4/l_4)/(Ca*(k1*k_2*l4*l_2/(k2*k_1*l2*l_4) + 1) + k_2*l4/(k2*l_4)) + IPR_A*k_1*l2*(k_4 + l_6)/(k1*l_2*(Ca + k_1*l2/(k1*l_2))) - IPR_O*k3*k_4*l6/(k4*l_6*(Ca + k_4*l6/(k4*l_6))) - IPR_O*(Ca*l_4 + k_2)/(Ca*k4*l_6/(k_4*l6) + 1) + IPR_S*k_3
   d/dt IPR_R = -Ca*IPR_R*(k_1*l2/l_2 + l2)/(Ca*(1 + k2*k_1*l2*l_4/(k1*k_2*l4*l_2)) + k_1*l2/(k1*l_2)) - IP3*IPR_R*(Ca*l4 + k_2*l4/l_4)/(Ca*(k1*k_2*l4*l_2/(k2*k_1*l2*l_4) + 1) + k_2*l4/(k2*l_4)) + IPR_I1*(k_1 + l_2) + IPR_O*(Ca*l_4 + k_2)/(Ca*k4*l_6/(k_4*l6) + 1)
   d/dt IPR_I1 = Ca*IPR_R*(k_1*l2/l_2 + l2)/(Ca*(1 + k2*k_1*l2*l_4/(k1*k_2*l4*l_2)) + k_1*l2/(k1*l_2)) - IPR_I1*(k_1 + l_2)
   d/dt IPR_S = IPR_O*k3*k_4*l6/(k4*l_6*(Ca + k_4*l6/(k4*l_6))) - IPR_S*k_3
   d/dt IPR_A = -Ca*IPR_A*(k_1*l2/l_2 + l2)/(Ca + k_1*l2/(k1*l_2)) + Ca*IPR_O*(k_4*l6/l_6 + l6)/(Ca + k_4*l6/(k4*l_6)) - IPR_A*k_1*l2*(k_4 + l_6)/(k1*l_2*(Ca + k_1*l2/(k1*l_2))) + IPR_I2*(k_1 + l_2)
   d/dt IPR_I2 = Ca*IPR_A*(k_1*l2/l_2 + l2)/(Ca + k_1*l2/(k1*l_2)) - IPR_I2*(k_1 + l_2)

Observables
-----------

.. code-block:: text

   open_probability = (9*IPR_A/10 + IPR_O/10)^4

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   IPR_O = 0
   IPR_R = 1
   IPR_I1 = 0
   IPR_S = 0
   IPR_A = 0
   IPR_I2 = 0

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
