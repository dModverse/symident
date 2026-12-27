:orphan:

SAF fitted_unreduced
====================

:doc:`Benchmark <../../benchmark>`, Spintronics

Synthetic antiferromagnet, as fitted, with the constants behind the fitted parameters estimated. Source: Sud et al. 2020, Phys. Rev. B 102, 100403, arXiv 2006.11633; McKinnon et al. 2021, arXiv 2211.02497.

Two layers with bilinear and biquadratic exchange through the spacer and mutual spin pumping,
read by the magnetoresistance and by the Kerr signal. The conditions are field steps from a
canted state.

Changes to the model ``fitted``
-------------------------------

.. list-table::
   :header-rows: 1
   :widths: 40 30 30

   * - Parameters
     - In fitted
     - Here
   * - J1, J2, Ms1, Ms2, t1, t2
     - fields BE1, BE2, BQ1, BQ2
     - exchange energies over magnetization and thickness
   * - K1, K2, Ms1, Ms2
     - fields BA1, BA2
     - anisotropy constants and magnetizations

Model
-----

:download:`Script <../files/SAF_fitted_unreduced.py>`

.. literalinclude:: ../files/SAF_fitted_unreduced.py
   :language: python

Result
------

.. code-block:: text

   Result:  rank 12 / 15  |  3 non-identifiable directions

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(J1) :  + J1
         ξ(J2) :  + J2
         ξ(t1) :  + t1
         ξ(t2) :  + t2

   Curved:
     X₂  (exact)
         ξ(K1)  :  + 2*K1 + Ms1^2
         ξ(Ms1) :  + 2*Ms1
         ξ(t1)  :  - 2*t1

     X₃  (exact)
         ξ(J1)  :  + 2*J1
         ξ(J2)  :  + 2*J2
         ξ(K2)  :  + 2*K2 + Ms2^2
         ξ(Ms2) :  + 2*Ms2
         ξ(t1)  :  + 2*t1

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 3 of 3 directions; the section of X₂, X₃ covers only part of the declared domain.
   {X₂, X₃} leaves unproven: every level set of the invariants is one orbit; each
   orbit meets K2 = 1 at most once; each orbit meets Ms1 = 1 at most once.
   Closed loop: not run, the reduced model is not rational for the observability
   engine.

   Trafo (non-identity entries)
     J1  = (q_4 + sqrt(8*q_3^2 + q_4^2))/(2*q_3^2)
     J2  = (q_2*q_4 + q_2*sqrt(8*q_3^2 + q_4^2))/(2*q_3^2)
     K1  = q_5/2 + 1/2
     K2  = 1
     Ms1 = 1
     Ms2 = (q_4 + sqrt(8*q_3^2 + q_4^2))/(2*q_3)
     t1  = (q_1*q_4 + q_1*sqrt(8*q_3^2 + q_4^2))/(2*q_3)
     t2  = 1

   Invariants:
     q_1 = Ms1*t1/Ms2
     q_2 = J2/J1        [real-valued]
     q_3 = Ms2/J1        [real-valued]
     q_4 = (-2*K2 + Ms2^2)/J1        [real-valued]
     q_5 = (2*K1 - Ms1^2)/Ms1        [real-valued]
     [real-valued] takes both signs on the declared domain; fit it linearly, not on a log scale

   Sections:
     {X₁}      t2 = 1
     {X₂, X₃}  K2 = 1, Ms1 = 1
     summary(detailed=True) explains each section.
