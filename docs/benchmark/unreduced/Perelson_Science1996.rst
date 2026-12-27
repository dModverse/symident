:orphan:

Perelson_Science1996
====================

:doc:`Benchmark <../../benchmark>`, PEtab, before reduction

Within-host model of HIV-1 viral dynamics, fitted to plasma HIV-1 RNA levels after treatment
with the protease inhibitor ritonavir.

:download:`PEtab problem <../files/unreduced_Perelson_Science1996.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("unreduced_Perelson_Science1996/Perelson_Science1996.yaml")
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
   * - init\_Vin, init\_Tstar
     - fixed
     - estimated
   * - K0, T0, NN
     - fixed
     - estimated

Result
------

.. code-block:: text

   Result:  rank 5 / 7  |  2 non-identifiable directions

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(NN)         :  + NN
         ξ(T0)         :  - T0
         ξ(init_Tstar) :  - init_Tstar

     X₂  (exact)
         ξ(K0) :  + K0
         ξ(T0) :  - T0

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 2 of 2 directions.

   Trafo (non-identity entries)
     NN = 1
     T0 = 1

   Sections:
     {X₁, X₂}  NN = 1, T0 = 1
     summary(detailed=True) explains each section.

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt Tstar = K0*T0*Vin - Tstar*delta
   d/dt Vin = -Vin*c
   d/dt Vni = NN*Tstar*delta - Vni*c

Observables
-----------

.. code-block:: text

   V = Vin + Vni

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   Tstar = init_Tstar
   Vin = init_Vin
   Vni = 0
