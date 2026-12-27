:orphan:

SOT fitted_unreduced
====================

:doc:`Benchmark <../../benchmark>`, Spintronics

Pt/Co bilayer, spin-orbit torques, as fitted, with the constants behind the fitted parameters estimated. Source: Garello et al. 2013, Nat. Nanotechnol. 8, 587, doi 10.1038/nnano.2013.145.

A perpendicular macrospin with spin-orbit torques, read by the anomalous and the planar Hall
resistance. The conditions are current steps of both signs in fields along and across the
current.

Changes to the model ``fitted``
-------------------------------

.. list-table::
   :header-rows: 1
   :widths: 40 30 30

   * - Parameters
     - In fitted
     - Here
   * - thSH, thSH2, thFL, Ms, tF
     - fields BDL, BDL2, BFL
     - torque efficiencies over magnetization and thickness
   * - Ku, Ms
     - anisotropy field Bk
     - anisotropy constant and shape anisotropy
   * - G, offs
     - 1, 0
     - gain and offset of the Hall voltage

Model
-----

:download:`Script <../files/SOT_fitted_unreduced.py>`

.. literalinclude:: ../files/SOT_fitted_unreduced.py
   :language: python

Result
------

.. code-block:: text

   Result:  rank 8 / 11  |  3 non-identifiable directions

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(G)    :  + G
         ξ(RAHE) :  - RAHE
         ξ(RPHE) :  - RPHE

     X₂  (exact)
         ξ(tF)    :  + tF
         ξ(thFL)  :  + thFL
         ξ(thSH)  :  + thSH
         ξ(thSH2) :  + thSH2

   Curved:
     X₃  (exact)
         ξ(Ku) :  + 500000*Ku + 314159*Ms^2
         ξ(Ms) :  + 500000*Ms
         ξ(tF) :  - 500000*tF

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 3 of 3 directions.
   Closed loop: not run, the reduced model is not rational for the observability
   engine.

   Trafo (non-identity entries)
     G     = 1
     Ku    = 1
     Ms    = -q_4/628318 + sqrt(q_4^2 + 628318000000)/628318
     tF    = 1
     thFL  = -q_2*q_4/628318 + q_2*sqrt(q_4^2 + 628318000000)/628318
     thSH  = -q_1*q_4/628318 + q_1*sqrt(q_4^2 + 628318000000)/628318
     thSH2 = -q_3*q_4/628318 + q_3*sqrt(q_4^2 + 628318000000)/628318

   Invariants:
     q_1 = thSH/Ms        [real-valued]
     q_2 = thFL/Ms        [real-valued]
     q_3 = thSH2/Ms        [real-valued]
     q_4 = (500000*Ku - 314159*Ms^2)/Ms        [real-valued]
     [real-valued] takes both signs on the declared domain; fit it linearly, not on a log scale

   Sections:
     {X₁}  G = 1
     {X₂}  tF = 1
     {X₃}  Ku = 1
     summary(detailed=True) explains each section.
