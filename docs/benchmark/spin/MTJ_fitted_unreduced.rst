:orphan:

MTJ fitted_unreduced
====================

:doc:`Benchmark <../../benchmark>`, Spintronics

Tunnel junction oscillator, as fitted, with the constants behind the fitted parameters estimated. Source: Kowalska et al. 2019, Sci. Rep. 9, 9541, doi 10.1038/s41598-019-45984-5.

The free layer of a magnetic tunnel junction as a macrospin with perpendicular anisotropy, a
small in-plane anisotropy, and the damping-like and the field-like torque of the voltage. The
voltage is recorded for four currents at two fields, from a tilted start.

Changes to the model ``fitted``
-------------------------------

.. list-table::
   :header-rows: 1
   :widths: 40 30 30

   * - Parameters
     - In fitted
     - Here
   * - eta, etaF, Ms, vol
     - torques apar, aperp
     - torque efficiencies over magnetization and volume
   * - Ku, Ms
     - anisotropy field Bk
     - anisotropy constant and shape anisotropy
   * - G
     - 1
     - gain of the voltage recording

Model
-----

:download:`Script <../files/MTJ_fitted_unreduced.py>`

.. literalinclude:: ../files/MTJ_fitted_unreduced.py
   :language: python

Result
------

.. code-block:: text

   Result:  rank 9 / 12  |  3 non-identifiable directions

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(G)    :  + G
         ξ(RP)   :  - RP
         ξ(dR)   :  - dR
         ξ(etaF) :  + etaF
         ξ(vol)  :  - vol

     X₂  (exact)
         ξ(eta)  :  + eta
         ξ(etaF) :  + etaF
         ξ(vol)  :  + vol

   Curved:
     X₃  (exact)
         ξ(G)   :  + 250000*G
         ξ(Ku)  :  - 500000*Ku - 314159*Ms^2
         ξ(Ms)  :  - 500000*Ms
         ξ(RP)  :  - 250000*RP
         ξ(dR)  :  - 250000*dR
         ξ(eta) :  - 250000*eta

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 3 of 3 directions.
   Closed loop: not run, the reduced model is not rational for the observability
   engine.

   Trafo (non-identity entries)
     G    = 1
     Ku   = 1
     Ms   = -q_3/628318 + sqrt(q_3^2 + 628318000000)/628318
     eta  = -q_1*q_3/628318 + q_1*sqrt(q_3^2 + 628318000000)/628318
     etaF = -q_2*q_3/628318 + q_2*sqrt(q_3^2 + 628318000000)/628318
     vol  = 1

   Invariants:
     q_1 = eta/Ms
     q_2 = etaF/Ms        [real-valued]
     q_3 = (500000*Ku - 314159*Ms^2)/Ms        [real-valued]
     [real-valued] takes both signs on the declared domain; fit it linearly, not on a log scale

   Sections:
     {X₁, X₂}  G = 1, vol = 1
     {X₃}      Ku = 1
     summary(detailed=True) explains each section.
