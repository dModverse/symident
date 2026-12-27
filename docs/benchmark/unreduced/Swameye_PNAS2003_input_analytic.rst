:orphan:

Swameye_PNAS2003_input_analytic
===============================

:doc:`Benchmark <../../benchmark>`, PEtab, before reduction

:download:`PEtab problem <../files/unreduced_Swameye_PNAS2003_input_analytic.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("unreduced_Swameye_PNAS2003_input_analytic/Swameye_PNAS2003_input_analytic.yaml")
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
     - replaced by init\_pSTAT, the initial value of pSTAT, estimated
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
         ξ(init_pSTAT)  :  + init_pSTAT
         ξ(p2)          :  - p2
         ξ(scale_pSTAT) :  - scale_pSTAT
         ξ(scale_tSTAT) :  - scale_tSTAT

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 1 of 1 direction.

   Trafo (non-identity entries)
     init_pSTAT = 1

   Sections:
     {X₁}  init_pSTAT = 1
     summary(detailed=True) explains each section.

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt STAT = -5*STAT*(7*p1*pEpoR/5 + 7*p1basal/5)/7 + 9*nSTAT5*p4/28
   d/dt pSTAT = 5*STAT*(7*p1*pEpoR/5 + 7*p1basal/5)/7 - 2*p2*pSTAT^2
   d/dt pSTAT_pSTAT = p2*pSTAT^2 - p3*pSTAT_pSTAT
   d/dt npSTAT_npSTAT = -npSTAT_npSTAT*p4 + 28*p3*pSTAT_pSTAT/9
   d/dt nSTAT1 = -nSTAT1*p4 + 2*npSTAT_npSTAT*p4
   d/dt nSTAT2 = nSTAT1*p4 - nSTAT2*p4
   d/dt nSTAT3 = nSTAT2*p4 - nSTAT3*p4
   d/dt nSTAT4 = nSTAT3*p4 - nSTAT4*p4
   d/dt nSTAT5 = nSTAT4*p4 - nSTAT5*p4

Observables
-----------

.. code-block:: text

   tSTAT_au = scale_tSTAT*(STAT + pSTAT + 2*pSTAT_pSTAT)
   pSTAT_au = scale_pSTAT*(pSTAT + 2*pSTAT_pSTAT)

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   STAT = 2*init_pSTAT^2*p2/p1basal
   pSTAT = init_pSTAT
   pSTAT_pSTAT = init_pSTAT^2*p2/p3
   npSTAT_npSTAT = 28*init_pSTAT^2*p2/(9*p4)
   nSTAT1 = 56*init_pSTAT^2*p2/(9*p4)
   nSTAT2 = 56*init_pSTAT^2*p2/(9*p4)
   nSTAT3 = 56*init_pSTAT^2*p2/(9*p4)
   nSTAT4 = 56*init_pSTAT^2*p2/(9*p4)
   nSTAT5 = 56*init_pSTAT^2*p2/(9*p4)

Settings
--------

Known inputs
   ``pEpoR``
