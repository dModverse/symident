:orphan:

Crauste_CellSystems2017
=======================

:doc:`Benchmark <../../benchmark>`, PEtab, before reduction

Cell population model of CD8 T cell differentiation (naive, early/late effector, memory),
fitted to cell counts in mice after vaccinia virus infection.

:download:`PEtab problem <../files/unreduced_Crauste_CellSystems2017.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("unreduced_Crauste_CellSystems2017/Crauste_CellSystems2017.yaml")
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
   * - init\_Pathogen
     - fixed at 1
     - estimated

Result
------

.. code-block:: text

   Result:  rank 12 / 13  |  1 non-identifiable direction

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(delta_NE)      :  + delta_NE
         ξ(init_Pathogen) :  - init_Pathogen
         ξ(rho_E)         :  + rho_E
         ξ(rho_P)         :  + rho_P

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 1 of 1 direction.

   Trafo (non-identity entries)
     delta_NE = 1

   Sections:
     {X₁}  delta_NE = 1
     summary(detailed=True) explains each section.

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt Naive = -Naive*Pathogen*delta_NE - Naive*mu_N
   d/dt EarlyEffector = -EarlyEffector^2*mu_EE + EarlyEffector*Pathogen*rho_E - EarlyEffector*delta_EL + Naive*Pathogen*delta_NE
   d/dt LateEffector = -EarlyEffector*LateEffector*mu_LE + EarlyEffector*delta_EL - LateEffector^2*mu_LL - LateEffector*delta_LM
   d/dt Memory = LateEffector*delta_LM
   d/dt Pathogen = -EarlyEffector*Pathogen*mu_PE - LateEffector*Pathogen*mu_PL + Pathogen^2*rho_P - Pathogen*mu_P

Observables
-----------

.. code-block:: text

   Naive_obs = Naive
   EarlyEffector_obs = EarlyEffector
   LateEffector_obs = LateEffector
   Memory_obs = Memory

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   Naive = 8090
   EarlyEffector = 0
   LateEffector = 0
   Memory = 0
   Pathogen = init_Pathogen
