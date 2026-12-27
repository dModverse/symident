:orphan:

DW fitted_unreduced
===================

:doc:`Benchmark <../../benchmark>`, Spintronics

Domain wall with DMI, as fitted, with the constants behind the fitted parameters estimated. Source: Thiaville et al. 2012, EPL 100, 57002; Nasseri, Martinez and Durin 2018, arXiv 1804.00569.

Position and angle of a domain wall of constant width with Dzyaloshinskii-Moriya interaction in
a perpendicular track, driven by a field and by the spin Hall torque of a current, with and
without an in-plane field. The position is recorded.

Changes to the model ``fitted``
-------------------------------

.. list-table::
   :header-rows: 1
   :widths: 40 30 30

   * - Parameters
     - In fitted
     - Here
   * - A, Ke
     - wall width Delta
     - exchange and anisotropy constant
   * - KD, D, Ms
     - fields BK, BD
     - shape anisotropy and Dzyaloshinskii-Moriya constant over the magnetization
   * - thSH, tF, Ms
     - field BSL
     - spin Hall angle over magnetization and thickness
   * - cal
     - 1
     - calibration of the image

Model
-----

:download:`Script <../files/DW_fitted_unreduced.py>`

.. literalinclude:: ../files/DW_fitted_unreduced.py
   :language: python

Result
------

.. code-block:: text

   Result:  rank 5 / 9  |  4 non-identifiable directions

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(KD)   :  + KD
         ξ(Ms)   :  + Ms
         ξ(cal)  :  + cal
         ξ(thSH) :  + thSH
         ξ(Ke)   :  + 2*Ke

     X₂  (exact)
         ξ(D)    :  + D
         ξ(KD)   :  + KD
         ξ(Ms)   :  + Ms
         ξ(thSH) :  + thSH

     X₃  (exact)
         ξ(A)  :  + A
         ξ(Ke) :  + Ke

     X₄  (exact)
         ξ(tF)   :  + tF
         ξ(thSH) :  + thSH

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 4 of 4 directions.

   Trafo (non-identity entries)
     Ms  = 1
     cal = 1
     Ke  = 1
     tF  = 1

   Sections:
     {X₁, X₂, X₃, X₄}  Ms = 1, cal = 1, Ke = 1, tF = 1
     summary(detailed=True) explains each section.
