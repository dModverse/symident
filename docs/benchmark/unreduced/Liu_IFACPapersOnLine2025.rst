:orphan:

Liu_IFACPapersOnLine2025
========================

:doc:`Benchmark <../../benchmark>`, PEtab, before reduction

Population model of oncolytic virus therapy with uninfected and infected tumor cells and virus,
fitted to tumor size data in zebrafish.

:download:`PEtab problem <../files/unreduced_Liu_IFACPapersOnLine2025.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("unreduced_Liu_IFACPapersOnLine2025/Liu_IFACPapersOnLine2025.yaml")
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
   * - s (volume per cell)
     - fixed, the data divided by it
     - estimated, observable s\*(U + I)
   * - event that sets U to 0 below 1e-8
     - in the model
     - left out

Result
------

.. code-block:: text

   Result:  structurally locally identifiable (rank 8 / 8)

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt U = -U*V*psi + U*rho - U*rho*(I_1 + I_2 + I_3 + I_4 + I_5 + U)/kappa
   d/dt I_1 = -I_1*phi + I_1*rho - I_1*rho*(I_1 + I_2 + I_3 + I_4 + I_5 + U)/kappa + U*V*psi
   d/dt I_2 = I_1*phi - I_2*phi + I_2*rho - I_2*rho*(I_1 + I_2 + I_3 + I_4 + I_5 + U)/kappa
   d/dt I_3 = I_2*phi - I_3*phi + I_3*rho - I_3*rho*(I_1 + I_2 + I_3 + I_4 + I_5 + U)/kappa
   d/dt I_4 = I_3*phi - I_4*phi + I_4*rho - I_4*rho*(I_1 + I_2 + I_3 + I_4 + I_5 + U)/kappa
   d/dt I_5 = I_4*phi - I_5*alpha + I_5*rho - I_5*rho*(I_1 + I_2 + I_3 + I_4 + I_5 + U)/kappa
   d/dt V = I_5*alpha*beta - U*V*psi - V*delta

Observables
-----------

.. code-block:: text

   tumor_vol = s*(I_1 + I_2 + I_3 + I_4 + I_5 + U)

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   U = kappa/((kappa/400 - 1)*exp(-rho) + 1)
   I_1 = 0
   I_2 = 0
   I_3 = 0
   I_4 = 0
   I_5 = 0

   [vvDD]
   V = 1000000000

   [ctrl]
   V = 0

Conditions
----------

.. code-block:: text

   vvDD
   ctrl
