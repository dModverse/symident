:orphan:

Fiedler_BMCSystBiol2016_equilibrate
===================================

:doc:`Benchmark <../../benchmark>`, PEtab, before reduction

Reaction network model of RAF/MEK/ERK signaling with ERK feedback in HeLa cells, fitted to
phospho-MEK/ERK data without and with RAF or MEK inhibitors.

:download:`PEtab problem <../files/unreduced_Fiedler_BMCSystBiol2016_equilibrate.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("unreduced_Fiedler_BMCSystBiol2016_equilibrate/Fiedler_BMCSystBiol2016_equilibrate.yaml")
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
   * - init\_RAF, init\_MEK, init\_ERK
     - RAF\_total, MEK\_total, ERK\_total, fixed at 1
     - estimated
   * - initial values
     - closed form of the resting state without inhibitor
     - preequilibration without inhibitor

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
         ξ(init_ERK)             :  + init_ERK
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
   d/dt MEK = -K_2*MEK*k3*pRAF/(K_2 + Sorafenib_si_input) + k4*pMEK
   d/dt pMEK = K_2*MEK*k3*pRAF/(K_2 + Sorafenib_si_input) - k4*pMEK
   d/dt ERK = -ERK*K_3*k5*pMEK/(K_3 + UO126_si_input) + k6*pERK
   d/dt pERK = ERK*K_3*k5*pMEK/(K_3 + UO126_si_input) - k6*pERK
   d/dt Sorafenib_si_input = 0
   d/dt UO126_si_input = 0

Observables
-----------

.. code-block:: text

   [preeq_basal__Ctrl]
   pMek_20140430_gel1 = pMEK*s_pMek_20140430_gel1
   pErk_20140430_gel1 = pERK*s_pErk_20140430_gel1
   pMek_20140505_gel1 = pMEK*s_pMek_20140505_gel1
   pErk_20140505_gel1 = pERK*s_pErk_20140505_gel1

   [preeq_basal__Sorafenib_5_muM, preeq_basal__UO126_30_muM]
   pMek_20140430_gel2 = pMEK*s_pMek_20140430_gel2
   pErk_20140430_gel2 = pERK*s_pErk_20140430_gel2
   pMek_20140505_gel2 = pMEK*s_pMek_20140505_gel2
   pErk_20140505_gel2 = pERK*s_pErk_20140505_gel2

Conserved totals
----------------

.. code-block:: text

   total1 = RAF + pRAF
   total2 = MEK + pMEK
   total3 = ERK + pERK

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state, one named like a conserved total
the value of the total; any other entry replaces a symbol of the equations.

.. code-block:: text

   total1 = init_RAF
   total2 = init_MEK
   total3 = init_ERK
   Sorafenib_si_input = 0
   UO126_si_input = 0

Conditions
----------

.. code-block:: text

   preeq_basal__Ctrl
   preeq_basal__Sorafenib_5_muM
   preeq_basal__UO126_30_muM

Events
------

.. code-block:: text

   t = 0: z = 1   [preeq_basal__Ctrl]
   t = 0: w = 0   [preeq_basal__Ctrl]
   t = 0: Sorafenib_si_input = 0   [preeq_basal__Ctrl]
   t = 0: UO126_si_input = 0   [preeq_basal__Ctrl]
   t = 0: z = 1   [preeq_basal__Sorafenib_5_muM]
   t = 0: w = 0   [preeq_basal__Sorafenib_5_muM]
   t = 0: Sorafenib_si_input = 5   [preeq_basal__Sorafenib_5_muM]
   t = 0: UO126_si_input = 0   [preeq_basal__Sorafenib_5_muM]
   t = 0: z = 1   [preeq_basal__UO126_30_muM]
   t = 0: w = 0   [preeq_basal__UO126_30_muM]
   t = 0: Sorafenib_si_input = 0   [preeq_basal__UO126_30_muM]
   t = 0: UO126_si_input = 30   [preeq_basal__UO126_30_muM]

Settings
--------

Input states
   ``Sorafenib_si_input, UO126_si_input``
Start
   at rest (``equilibrate``)
Totals
   one species per conserved total eliminated (``reduce_cq``)
