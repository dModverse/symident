:orphan:

Swameye_PNAS2003_input_equilibrate
==================================

:doc:`Benchmark <../../benchmark>`, PEtab, before reduction

:download:`PEtab problem <../files/unreduced_Swameye_PNAS2003_input_equilibrate.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("unreduced_Swameye_PNAS2003_input_equilibrate/Swameye_PNAS2003_input_equilibrate.yaml")
   res = si.detect(m, reconstruct=True)
   print(res)
   if not res.identifiable:
       print(res.reduce())

The download does not contain the measured values: placeholders stand in for them, which the
structural analysis does not read.

Changes to the published model
------------------------------

.. list-table::
   :header-rows: 1
   :widths: 40 30 30

   * - Parameter
     - Published
     - Here
   * - init\_STAT
     - fixed at 1
     - estimated
   * - p2, scale\_tSTAT, scale\_pSTAT
     - divided by init\_STAT
     - estimated without the scaling
   * - p1basal
     - not in the model
     - basal phosphorylation without active receptor, estimated
   * - offset\_tSTAT, offset\_pSTAT
     - estimated
     - removed
   * - pEpoR
     - spline with the estimated values sp1 to sp5, observed
     - known input

Result
------

.. code-block:: text

   Result:  rank 7 / 8  |  1 non-identifiable direction

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(init_STAT)   :  + init_STAT
         ξ(p2)          :  - p2
         ξ(scale_pSTAT) :  - scale_pSTAT
         ξ(scale_tSTAT) :  - scale_tSTAT

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 1 of 1 direction.

   Trafo (non-identity entries)
     init_STAT = 1

   Sections:
     {X₁}  init_STAT = 1
     summary(detailed=True) explains each section.

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt STAT = -5*STAT*(7*p1*pEpoR*stim_si_input/5 + 7*p1basal/5)/7 + 9*nSTAT5*p4/28
   d/dt pSTAT = 5*STAT*(7*p1*pEpoR*stim_si_input/5 + 7*p1basal/5)/7 - 2*p2*pSTAT^2
   d/dt pSTAT_pSTAT = p2*pSTAT^2 - p3*pSTAT_pSTAT
   d/dt npSTAT_npSTAT = -npSTAT_npSTAT*p4 + 28*p3*pSTAT_pSTAT/9
   d/dt nSTAT1 = -nSTAT1*p4 + 2*npSTAT_npSTAT*p4
   d/dt nSTAT2 = nSTAT1*p4 - nSTAT2*p4
   d/dt nSTAT3 = nSTAT2*p4 - nSTAT3*p4
   d/dt nSTAT4 = nSTAT3*p4 - nSTAT4*p4
   d/dt nSTAT5 = nSTAT4*p4 - nSTAT5*p4
   d/dt stim_si_input = 0

Observables
-----------

.. code-block:: text

   tSTAT_au = scale_tSTAT*(STAT + pSTAT + 2*pSTAT_pSTAT)
   pSTAT_au = scale_pSTAT*(pSTAT + 2*pSTAT_pSTAT)

Conserved totals
----------------

.. code-block:: text

   total1 = 28*STAT + 9*nSTAT1 + 9*nSTAT2 + 9*nSTAT3 + 9*nSTAT4 + 9*nSTAT5 + 18*npSTAT_npSTAT + 28*pSTAT + 56*pSTAT_pSTAT

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state, one named like a conserved total
the value of the total; any other entry replaces a symbol of the equations.

.. code-block:: text

   total1 = 28*init_STAT
   stim_si_input = 0

Events
------

.. code-block:: text

   t = 0: stim_si_input = 1

Settings
--------

Input states
   ``stim_si_input``
Known inputs
   ``pEpoR``
Start
   at rest (``equilibrate``)
Totals
   one species per conserved total eliminated (``reduce_cq``)
