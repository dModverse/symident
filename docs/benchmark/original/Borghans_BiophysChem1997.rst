:orphan:

Borghans_BiophysChem1997
========================

:doc:`Benchmark <../../benchmark>`, PEtab, as published

Three-variable ODE model of complex calcium oscillations with Ca2+-activated IP3 degradation,
fitted to measured calcium bursting in a single hepatocyte.

The problem is `Borghans_BiophysChem1997 <https://github.com/Benchmarking-Initiative/Benchmark-Models-PEtab/tree/master/problems/Borghans_BiophysChem1997>`__ of the PEtab benchmark collection,
unchanged.

:download:`PEtab problem <../files/original_Borghans_BiophysChem1997.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("original_Borghans_BiophysChem1997/problem.yaml")
   res = si.detect(m, reconstruct=True)
   print(res)
   if not res.identifiable:
       print(res.reduce())

Result
------

.. code-block:: text

   Result:  rank 18 / 22  |  4 non-identifiable directions

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(Ka)           :  + Ka
         ξ(Kp)           :  + Kp
         ξ(Vd)           :  + Vd
         ξ(beta_par)     :  + beta_par
         ξ(init_A_state) :  + init_A_state
         ξ(v1)           :  - v1

     X₂  (exact)
         ξ(Vp)       :  + Vp
         ξ(beta_par) :  - beta_par
         ξ(v1)       :  + v1

   Curved:
     X₃  (exact)
         ξ(Vp)       :  + Vp
         ξ(beta_par) :  - beta_par
         ξ(v0)       :  + beta_par*v1

     X₄  (exact)
         ξ(K2)           :  + K2*beta_par*v1
         ξ(Kd)           :  + Kd*beta_par*v1
         ξ(Ky)           :  + Ky*beta_par*v1
         ξ(Kz)           :  + Kz*beta_par*v1
         ξ(Vm2)          :  + Vm2*beta_par*v1
         ξ(Vm3)          :  + Vm3*beta_par*v1
         ξ(Vp)           :  - Vp*(beta_par*v1 + v0)
         ξ(beta_par)     :  + beta_par*(beta_par*v1 + v0)
         ξ(init_Y_state) :  + beta_par*init_Y_state*v1
         ξ(init_Z_state) :  + beta_par*init_Z_state*v1
         ξ(scale)        :  - beta_par*scale*v1

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 4 of 4 directions.
   Closed loop: not run, the reduced model is not rational for the observability
   engine.

   Trafo (non-identity entries)
     K2           = (q_7 + 1)/q_8
     Ka           = 1
     Kd           = (q_3*q_7 + q_3)/q_8
     Ky           = (q_2*q_7 + q_2)/q_8
     Kz           = (q_1*q_7 + q_1)/q_8
     Vm2          = (q_5*q_7 + q_5)/q_8
     Vm3          = (q_4*q_7 + q_4)/q_8
     Vp           = 1
     beta_par     = q_7
     init_Y_state = (q_10*q_7 + q_10)/q_8
     init_Z_state = (q_7*q_9 + q_9)/q_8
     scale        = q_6*q_8/(q_7 + 1)
     v0           = 1
     v1           = 1

   Invariants:
     q_1  = Kz/K2
     q_2  = Ky/K2
     q_3  = Kd/K2
     q_4  = Vm3/K2
     q_5  = Vm2/K2
     q_6  = K2*scale
     q_7  = Vp*beta_par
     q_8  = (beta_par + v0)/K2
     q_9  = init_Z_state/K2        [real-valued]
     q_10 = init_Y_state/K2        [real-valued]
     [real-valued] takes both signs on the declared domain; fit it linearly, not on a log scale

   Sections:
     {X₁, X₂}  Ka = 1, v1 = 1
     {X₃, X₄}  Vp = 1, v0 = 1
     summary(detailed=True) explains each section.

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt Z_state = A_state^4*Vm3*Y_state^2*Z_state^4/((A_state^4 + Ka^4)*(Ky^2 + Y_state^2)*(Kz^4 + Z_state^4)) - K_par*Z_state + Kf*Y_state - Vm2*Z_state^2/(K2^2 + Z_state^2) + beta_par*v1 + v0
   d/dt Y_state = -A_state^4*Vm3*Y_state^2*Z_state^4/((A_state^4 + Ka^4)*(Ky^2 + Y_state^2)*(Kz^4 + Z_state^4)) - Kf*Y_state + Vm2*Z_state^2/(K2^2 + Z_state^2)
   d/dt A_state = -A_state^2*Vd*Z_state^n_par/((A_state^2 + Kp^2)*(Kd^n_par + Z_state^n_par)) - A_state*epsilon_par + Vp*beta_par

Observables
-----------

.. code-block:: text

   Ca = Z_state*scale + offset

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   Z_state = init_Z_state
   Y_state = init_Y_state
   A_state = init_A_state
