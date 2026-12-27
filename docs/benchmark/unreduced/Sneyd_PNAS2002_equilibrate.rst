:orphan:

Sneyd_PNAS2002_equilibrate
==========================

:doc:`Benchmark <../../benchmark>`, PEtab, before reduction

Kinetic model of the type-2 IP3 receptor, fitted to time courses of calcium release from liver
microsomes at varying IP3 and calcium concentrations.

:download:`PEtab problem <../files/unreduced_Sneyd_PNAS2002_equilibrate.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("unreduced_Sneyd_PNAS2002_equilibrate/Sneyd_PNAS2002_equilibrate.yaml")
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

Result
------

.. code-block:: text

   Result:  rank 13 / 15  |  2 non-identifiable directions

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

   d/dt IPR_O = -Ca_si_input*IPR_O*(k_4*l6/l_6 + l6)/(Ca_si_input + k_4*l6/(k4*l_6)) + IP3_si_input*IPR_R*(Ca_si_input*l4 + k_2*l4/l_4)/(Ca_si_input*(k1*k_2*l4*l_2/(k2*k_1*l2*l_4) + 1) + k_2*l4/(k2*l_4)) + IPR_A*k_1*l2*(k_4 + l_6)/(k1*l_2*(Ca_si_input + k_1*l2/(k1*l_2))) - IPR_O*k3*k_4*l6/(k4*l_6*(Ca_si_input + k_4*l6/(k4*l_6))) - IPR_O*(Ca_si_input*l_4 + k_2)/(Ca_si_input*k4*l_6/(k_4*l6) + 1) + IPR_R*kb_RO + IPR_S*k_3
   d/dt IPR_R = -Ca_si_input*IPR_R*(k_1*l2/l_2 + l2)/(Ca_si_input*(1 + k2*k_1*l2*l_4/(k1*k_2*l4*l_2)) + k_1*l2/(k1*l_2)) - IP3_si_input*IPR_R*(Ca_si_input*l4 + k_2*l4/l_4)/(Ca_si_input*(k1*k_2*l4*l_2/(k2*k_1*l2*l_4) + 1) + k_2*l4/(k2*l_4)) + IPR_I1*(k_1 + l_2) + IPR_O*(Ca_si_input*l_4 + k_2)/(Ca_si_input*k4*l_6/(k_4*l6) + 1) - IPR_R*kb_RO
   d/dt IPR_I1 = Ca_si_input*IPR_R*(k_1*l2/l_2 + l2)/(Ca_si_input*(1 + k2*k_1*l2*l_4/(k1*k_2*l4*l_2)) + k_1*l2/(k1*l_2)) - IPR_I1*(k_1 + l_2)
   d/dt IPR_A = -Ca_si_input*IPR_A*(k_1*l2/l_2 + l2)/(Ca_si_input + k_1*l2/(k1*l_2)) + Ca_si_input*IPR_O*(k_4*l6/l_6 + l6)/(Ca_si_input + k_4*l6/(k4*l_6)) - IPR_A*k_1*l2*(k_4 + l_6)/(k1*l_2*(Ca_si_input + k_1*l2/(k1*l_2))) + IPR_I2*(k_1 + l_2)
   d/dt IPR_I2 = Ca_si_input*IPR_A*(k_1*l2/l_2 + l2)/(Ca_si_input + k_1*l2/(k1*l_2)) - IPR_I2*(k_1 + l_2)
   d/dt IPR_S = IPR_O*k3*k_4*l6/(k4*l_6*(Ca_si_input + k_4*l6/(k4*l_6))) - IPR_S*k_3
   d/dt Ca_si_input = 0
   d/dt IP3_si_input = 0

Observables
-----------

.. code-block:: text

   open_probability = (9*IPR_A/10 + IPR_O/10)^4

Conserved totals
----------------

.. code-block:: text

   total1 = IPR_A + IPR_I1 + IPR_I2 + IPR_O + IPR_R + IPR_S

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state, one named like a conserved total
the value of the total; any other entry replaces a symbol of the equations.

.. code-block:: text

   total1 = 1
   Ca_si_input = 0
   IP3_si_input = 0

Conditions
----------

.. code-block:: text

   rest__Ca_dose_response__1
   rest__Ca_dose_response__2
   rest__Ca_dose_response__3
   rest__Ca_dose_response__4
   rest__Ca_dose_response__5
   rest__Ca_dose_response__6
   rest__IP3_dose_response__1
   rest__IP3_dose_response__2
   rest__IP3_dose_response__3

Events
------

.. code-block:: text

   t = 0: Ca_si_input = 1/10   [rest__Ca_dose_response__1]
   t = 0: IP3_si_input = 10   [rest__Ca_dose_response__1]
   t = 0: Ca_si_input = 1/5   [rest__Ca_dose_response__2]
   t = 0: IP3_si_input = 10   [rest__Ca_dose_response__2]
   t = 0: Ca_si_input = 2/5   [rest__Ca_dose_response__3]
   t = 0: IP3_si_input = 10   [rest__Ca_dose_response__3]
   t = 0: Ca_si_input = 1   [rest__Ca_dose_response__4]
   t = 0: IP3_si_input = 10   [rest__Ca_dose_response__4]
   t = 0: Ca_si_input = 3   [rest__Ca_dose_response__5]
   t = 0: IP3_si_input = 10   [rest__Ca_dose_response__5]
   t = 0: Ca_si_input = 10   [rest__Ca_dose_response__6]
   t = 0: IP3_si_input = 10   [rest__Ca_dose_response__6]
   t = 0: Ca_si_input = 2/5   [rest__IP3_dose_response__1]
   t = 0: IP3_si_input = 3   [rest__IP3_dose_response__1]
   t = 0: Ca_si_input = 2/5   [rest__IP3_dose_response__2]
   t = 0: IP3_si_input = 5   [rest__IP3_dose_response__2]
   t = 0: Ca_si_input = 2/5   [rest__IP3_dose_response__3]
   t = 0: IP3_si_input = 10   [rest__IP3_dose_response__3]

Settings
--------

Input states
   ``Ca_si_input, IP3_si_input``
Start
   at rest (``equilibrate``)
Totals
   one species per conserved total eliminated (``reduce_cq``)
