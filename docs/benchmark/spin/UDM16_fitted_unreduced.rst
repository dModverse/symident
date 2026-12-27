:orphan:

UDM16 fitted_unreduced
======================

:doc:`Benchmark <../../benchmark>`, Spintronics

Ultrafast demagnetization, 48 cells, as fitted, with the constants behind the fitted parameters estimated. Source: Beens, Duine and Koopmans 2020, Phys. Rev. B 102, 054442, arXiv 2005.03905; Koopmans et al. 2010, Nat. Mater. 9, 259.

Ultrafast demagnetization of a ferromagnet / normal metal / ferromagnet stack in the s-d model
of the paper: electron and lattice temperature, magnetization and spin accumulation per cell,
with diffusion of heat and spin. The laser pulse has the shape sech^2 in place of the Gaussian
one of the paper. The Kerr signal from both sides and the reflectivity are recorded for three
fluences, with the layers parallel and antiparallel.

Changes to the model ``fitted``
-------------------------------

.. list-table::
   :header-rows: 1
   :widths: 40 30 30

   * - Parameters
     - In fitted
     - Here
   * - dz
     - 1 nm
     - thickness of a cell
   * - P0
     - 10
     - absorbed fluence of the weakest pulse

Model
-----

:download:`Script <../files/UDM16_fitted_unreduced.py>`

.. literalinclude:: ../files/UDM16_fitted_unreduced.py
   :language: python

Result
------

.. code-block:: text

   Result:  rank 31 / 33  |  2 non-identifiable directions

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(Cpa)  :  + Cpa
         ξ(Cpb)  :  + Cpb
         ξ(Cpn)  :  + Cpn
         ξ(P0)   :  + P0
         ξ(gea)  :  + gea
         ξ(geb)  :  + geb
         ξ(gen)  :  + gen
         ξ(gepa) :  + gepa
         ξ(gepb) :  + gepb
         ξ(gepn) :  + gepn
         ξ(kapa) :  + kapa
         ξ(kapb) :  + kapb
         ξ(kapn) :  + kapn

     X₂  (exact)
         ξ(dz)  :  + dz
         ξ(lam) :  + lam
         ξ(lk)  :  + lk

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 2 of 2 directions.

   Trafo (non-identity entries)
     Cpa = 1
     dz  = 1

   Sections:
     {X₁}  Cpa = 1
     {X₂}  dz = 1
     summary(detailed=True) explains each section.
