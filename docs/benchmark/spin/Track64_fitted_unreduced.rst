:orphan:

Track64 fitted_unreduced
========================

:doc:`Benchmark <../../benchmark>`, Spintronics

Racetrack, 64 cells, as fitted, with the constants behind the fitted parameters estimated. Source: Emori et al. 2013, Nat. Mater. 12, 611; the wall as a chain of cells.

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

:download:`Script <../files/Track64_fitted_unreduced.py>`

.. literalinclude:: ../files/Track64_fitted_unreduced.py
   :language: python

Result
------

.. code-block:: text

   Result:  rank 70 / 73  |  3 non-identifiable directions

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(A)    :  + A
         ξ(K1)   :  - K1
         ξ(K10)  :  - K10
         ξ(K11)  :  - K11
         ξ(K12)  :  - K12
         ξ(K13)  :  - K13
         ξ(K14)  :  - K14
         ξ(K15)  :  - K15
         ξ(K16)  :  - K16
         ξ(K17)  :  - K17
         ξ(K18)  :  - K18
         ξ(K19)  :  - K19
         ξ(K2)   :  - K2
         ξ(K20)  :  - K20
         ξ(K21)  :  - K21
         ξ(K22)  :  - K22
         ξ(K23)  :  - K23
         ξ(K24)  :  - K24
         ξ(K25)  :  - K25
         ξ(K26)  :  - K26
         ξ(K27)  :  - K27
         ξ(K28)  :  - K28
         ξ(K29)  :  - K29
         ξ(K3)   :  - K3
         ξ(K30)  :  - K30
         ξ(K31)  :  - K31
         ξ(K32)  :  - K32
         ξ(K33)  :  - K33
         ξ(K34)  :  - K34
         ξ(K35)  :  - K35
         ξ(K36)  :  - K36
         ξ(K37)  :  - K37
         ξ(K38)  :  - K38
         ξ(K39)  :  - K39
         ξ(K4)   :  - K4
         ξ(K40)  :  - K40
         ξ(K41)  :  - K41
         ξ(K42)  :  - K42
         ξ(K43)  :  - K43
         ξ(K44)  :  - K44
         ξ(K45)  :  - K45
         ξ(K46)  :  - K46
         ξ(K47)  :  - K47
         ξ(K48)  :  - K48
         ξ(K49)  :  - K49
         ξ(K5)   :  - K5
         ξ(K50)  :  - K50
         ξ(K51)  :  - K51
         ξ(K52)  :  - K52
         ξ(K53)  :  - K53
         ξ(K54)  :  - K54
         ξ(K55)  :  - K55
         ξ(K56)  :  - K56
         ξ(K57)  :  - K57
         ξ(K58)  :  - K58
         ξ(K59)  :  - K59
         ξ(K6)   :  - K6
         ξ(K60)  :  - K60
         ξ(K61)  :  - K61
         ξ(K62)  :  - K62
         ξ(K63)  :  - K63
         ξ(K64)  :  - K64
         ξ(K7)   :  - K7
         ξ(K8)   :  - K8
         ξ(K9)   :  - K9
         ξ(Ms)   :  - Ms
         ξ(dx)   :  + dx
         ξ(thFL) :  - thFL
         ξ(thSH) :  - thSH

     X₂  (exact)
         ξ(D)    :  + D
         ξ(K1)   :  + 2*K1
         ξ(K10)  :  + 2*K10
         ξ(K11)  :  + 2*K11
         ξ(K12)  :  + 2*K12
         ξ(K13)  :  + 2*K13
         ξ(K14)  :  + 2*K14
         ξ(K15)  :  + 2*K15
         ξ(K16)  :  + 2*K16
         ξ(K17)  :  + 2*K17
         ξ(K18)  :  + 2*K18
         ξ(K19)  :  + 2*K19
         ξ(K2)   :  + 2*K2
         ξ(K20)  :  + 2*K20
         ξ(K21)  :  + 2*K21
         ξ(K22)  :  + 2*K22
         ξ(K23)  :  + 2*K23
         ξ(K24)  :  + 2*K24
         ξ(K25)  :  + 2*K25
         ξ(K26)  :  + 2*K26
         ξ(K27)  :  + 2*K27
         ξ(K28)  :  + 2*K28
         ξ(K29)  :  + 2*K29
         ξ(K3)   :  + 2*K3
         ξ(K30)  :  + 2*K30
         ξ(K31)  :  + 2*K31
         ξ(K32)  :  + 2*K32
         ξ(K33)  :  + 2*K33
         ξ(K34)  :  + 2*K34
         ξ(K35)  :  + 2*K35
         ξ(K36)  :  + 2*K36
         ξ(K37)  :  + 2*K37
         ξ(K38)  :  + 2*K38
         ξ(K39)  :  + 2*K39
         ξ(K4)   :  + 2*K4
         ξ(K40)  :  + 2*K40
         ξ(K41)  :  + 2*K41
         ξ(K42)  :  + 2*K42
         ξ(K43)  :  + 2*K43
         ξ(K44)  :  + 2*K44
         ξ(K45)  :  + 2*K45
         ξ(K46)  :  + 2*K46
         ξ(K47)  :  + 2*K47
         ξ(K48)  :  + 2*K48
         ξ(K49)  :  + 2*K49
         ξ(K5)   :  + 2*K5
         ξ(K50)  :  + 2*K50
         ξ(K51)  :  + 2*K51
         ξ(K52)  :  + 2*K52
         ξ(K53)  :  + 2*K53
         ξ(K54)  :  + 2*K54
         ξ(K55)  :  + 2*K55
         ξ(K56)  :  + 2*K56
         ξ(K57)  :  + 2*K57
         ξ(K58)  :  + 2*K58
         ξ(K59)  :  + 2*K59
         ξ(K6)   :  + 2*K6
         ξ(K60)  :  + 2*K60
         ξ(K61)  :  + 2*K61
         ξ(K62)  :  + 2*K62
         ξ(K63)  :  + 2*K63
         ξ(K64)  :  + 2*K64
         ξ(K7)   :  + 2*K7
         ξ(K8)   :  + 2*K8
         ξ(K9)   :  + 2*K9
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
