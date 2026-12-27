:orphan:

Fiedler_BMCSystBiol2016_analytic
================================

:doc:`Benchmark <../../benchmark>`, PEtab, before reduction

Reaction network model of RAF/MEK/ERK signaling with ERK feedback in HeLa cells, fitted to
phospho-MEK/ERK data without and with RAF or MEK inhibitors.

:download:`PEtab problem <../files/unreduced_Fiedler_BMCSystBiol2016_analytic.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("unreduced_Fiedler_BMCSystBiol2016_analytic/Fiedler_BMCSystBiol2016_analytic.yaml")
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
   * - RAF\_total, MEK\_total, ERK\_total
     - fixed at 1
     - replaced by init\_RAF, init\_MEK and init\_pERK, the initial values of RAF, MEK and pERK, estimated
   * - initial values
     - closed form of the resting state without inhibitor, from the totals
     - closed form from the initial values of RAF, MEK and pERK

Result
------

.. code-block:: text

   Result:  rank 20 / 23  |  3 non-identifiable directions

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(init_RAF) :  + init_RAF
         ξ(k3)       :  - k3

     X₂  (exact)
         ξ(init_MEK)             :  + init_MEK
         ξ(k5)                   :  - k5
         ξ(s_pMek_20140430_gel1) :  - s_pMek_20140430_gel1
         ξ(s_pMek_20140430_gel2) :  - s_pMek_20140430_gel2
         ξ(s_pMek_20140505_gel1) :  - s_pMek_20140505_gel1
         ξ(s_pMek_20140505_gel2) :  - s_pMek_20140505_gel2

     X₃  (exact)
         ξ(K_1)                  :  + K_1
         ξ(init_pERK)            :  + init_pERK
         ξ(s_pErk_20140430_gel1) :  - s_pErk_20140430_gel1
         ξ(s_pErk_20140430_gel2) :  - s_pErk_20140430_gel2
         ξ(s_pErk_20140505_gel1) :  - s_pErk_20140505_gel1
         ξ(s_pErk_20140505_gel2) :  - s_pErk_20140505_gel2

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 3 of 3 directions.

   Trafo (non-identity entries)
     K_1      = 1
     init_MEK = 1
     init_RAF = 1

   Sections:
     {X₁}  init_RAF = 1
     {X₂}  init_MEK = 1
     {X₃}  K_1 = 1
     summary(detailed=True) explains each section.

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt z = -z/tau2 - z/tau1
   d/dt w = -w/tau2 + z/tau1
   d/dt RAF = -K_1*RAF*(k10 + k11*w)/(K_1 + pERK) + k2*pRAF
   d/dt pRAF = K_1*RAF*(k10 + k11*w)/(K_1 + pERK) - k2*pRAF
   d/dt MEK = -K_2*MEK*k3*pRAF/(K_2 + Sorafenib) + k4*pMEK
   d/dt pMEK = K_2*MEK*k3*pRAF/(K_2 + Sorafenib) - k4*pMEK
   d/dt ERK = -ERK*K_3*k5*pMEK/(K_3 + UO126) + k6*pERK
   d/dt pERK = ERK*K_3*k5*pMEK/(K_3 + UO126) - k6*pERK

Observables
-----------

.. code-block:: text

   [Ctrl]
   pMek_20140430_gel1 = pMEK*s_pMek_20140430_gel1
   pErk_20140430_gel1 = pERK*s_pErk_20140430_gel1
   pMek_20140505_gel1 = pMEK*s_pMek_20140505_gel1
   pErk_20140505_gel1 = pERK*s_pErk_20140505_gel1

   [Sorafenib_5_muM, UO126_30_muM]
   pMek_20140430_gel2 = pMEK*s_pMek_20140430_gel2
   pErk_20140430_gel2 = pERK*s_pErk_20140430_gel2
   pMek_20140505_gel2 = pMEK*s_pMek_20140505_gel2
   pErk_20140505_gel2 = pERK*s_pErk_20140505_gel2

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   z = 1
   w = 0
   RAF = init_RAF
   pRAF = K_1*init_RAF*k10/(k2*(K_1 + init_pERK))
   MEK = init_MEK
   pMEK = K_1*init_MEK*init_RAF*k10*k3/(k2*k4*(K_1 + init_pERK))
   ERK = init_pERK*k2*k4*k6*(K_1 + init_pERK)/(K_1*init_MEK*init_RAF*k10*k3*k5)
   pERK = init_pERK

   [Ctrl]
   Sorafenib = 0
   UO126 = 0

   [Sorafenib_5_muM]
   Sorafenib = 5
   UO126 = 0

   [UO126_30_muM]
   Sorafenib = 0
   UO126 = 30

Conditions
----------

.. code-block:: text

   Ctrl
   Sorafenib_5_muM
   UO126_30_muM
