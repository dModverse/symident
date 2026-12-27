:orphan:

Track8 fitted_unreduced
=======================

:doc:`Benchmark <../../benchmark>`, Spintronics

Racetrack, 8 cells, as fitted, with the constants behind the fitted parameters estimated. Source: Emori et al. 2013, Nat. Mater. 12, 611; the wall as a chain of cells.

A racetrack as a chain of cells with exchange, interfacial Dzyaloshinskii-Moriya interaction,
spin-orbit torques and an anisotropy per cell, read by Hall crosses of four cells each. A
domain wall is moved by a field and by currents of both signs.

Changes to the model ``fitted``
-------------------------------

.. list-table::
   :header-rows: 1
   :widths: 40 30 30

   * - Parameters
     - In fitted
     - Here
   * - A, D, Ms, dx
     - fields BA, BDM
     - exchange and Dzyaloshinskii-Moriya constant over magnetization and cell length
   * - thSH, thFL, Ms, tF
     - fields BDL, BFL
     - torque efficiencies over magnetization and thickness
   * - K1, K2, ...
     - fields BK1, BK2, ...
     - anisotropy constants of the cells

Model
-----

:download:`Script <../files/Track8_fitted_unreduced.py>`

.. literalinclude:: ../files/Track8_fitted_unreduced.py
   :language: python

Result
------

.. code-block:: text

   Result:  rank 14 / 17  |  3 non-identifiable directions

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(A)    :  + A
         ξ(K1)   :  - K1
         ξ(K2)   :  - K2
         ξ(K3)   :  - K3
         ξ(K4)   :  - K4
         ξ(K5)   :  - K5
         ξ(K6)   :  - K6
         ξ(K7)   :  - K7
         ξ(K8)   :  - K8
         ξ(Ms)   :  - Ms
         ξ(dx)   :  + dx
         ξ(thFL) :  - thFL
         ξ(thSH) :  - thSH

     X₂  (exact)
         ξ(D)    :  + D
         ξ(K1)   :  + 2*K1
         ξ(K2)   :  + 2*K2
         ξ(K3)   :  + 2*K3
         ξ(K4)   :  + 2*K4
         ξ(K5)   :  + 2*K5
         ξ(K6)   :  + 2*K6
         ξ(K7)   :  + 2*K7
         ξ(K8)   :  + 2*K8
         ξ(Ms)   :  + 2*Ms
         ξ(dx)   :  - dx
         ξ(thFL) :  + 2*thFL
         ξ(thSH) :  + 2*thSH

     X₃  (exact)
         ξ(tF)   :  + tF
         ξ(thFL) :  + thFL
         ξ(thSH) :  + thSH

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 3 of 3 directions.

   Trafo (non-identity entries)
     A  = 1
     dx = 1
     tF = 1

   Sections:
     {X₁, X₂, X₃}  A = 1, tF = 1, dx = 1
     summary(detailed=True) explains each section.
