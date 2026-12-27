:orphan:

p53 fitted_equilibrate
======================

:doc:`Benchmark <../../benchmark>`, Cases

Gene p53, as fitted, resting before the experiment. Source: p53 model of the Rey Barreiro and Villaverde benchmark.

Model
-----

:download:`Script <../files/p53_fitted_equilibrate.py>`

.. literalinclude:: ../files/p53_fitted_equilibrate.py
   :language: python

Result
------

Open: rank a lower bound, 1 of 2 directions without a closed form. The cap ``degree_cap_max=8``
of :func:`~symident.reconst_control`: the direction has entries of a higher degree. With 16
both directions are exact, the rank is proven, in 3528 s, and the reduction removes both.

.. code-block:: text

   Result:  rank 25 / 27  |  2 non-identifiable directions
            The rank is a lower bound (a direction has no closed form): there may
            be fewer non-identifiable directions.

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Curved:
     X₁  (exact)
         ξ(p1)  :  + p1*p25*(p24 - 1)
         ξ(p10) :  - p10*(2*p24*p25 - p24 - p25)
         ξ(p11) :  - p11*p24*(p25 - 1)
         ξ(p16) :  - p16*p25*(p24 - 1)
         ξ(p24) :  - p24*p25*(p24 - 1)
         ξ(p25) :  + p24*p25*(p25 - 1)
         ξ(p5)  :  + p25*p5*(p24 - 1)
         ξ(p8)  :  - p24*p8*(p25 - 1)
         ξ(sc1) :  - p25*sc1*(p24 - 1)
         ξ(sc2) :  + p24*sc2*(p25 - 1)

   Open:
     X₂  support only
         p1, p10, p14, p16, p17, p21, p22, p24, p5, sc1, sc3, sc4

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 1 of 2 directions  (X₂ remaining); the section of X₁ covers only part of the positive orthant.
   {X₁} leaves unproven: every level set of the invariants is one orbit.

   Trafo (non-identity entries)
     p1  = q_3/(q_9^2 + 1)
     p10 = (q_6*q_8*q_9^3 + q_6*q_8*q_9)/(q_1*q_3*q_9 + q_1*q_3)
     p11 = q_6*q_9/(q_7*q_9 + q_7)
     p16 = (q_2*q_9^2 + q_2)/q_3
     p24 = 1 + q_9^2
     p25 = (q_9 + 1)/q_9
     p5  = q_1*q_3/(q_9^2 + 1)
     p8  = q_6*q_9/(q_9 + 1)
     sc1 = (q_4*q_9^2 + q_4)/q_3
     sc2 = (q_5*q_9 + q_5)/(q_6*q_9)

   Invariants:
     q_1 = p5/p1
     q_2 = p1*p16
     q_3 = p1*p24
     q_4 = p1*sc1
     q_5 = p8*sc2
     q_6 = p25*p8
     q_7 = p8/p11
     q_8 = p10*p5/p8
     q_9 = (p24 - 1)*(p25 - 1)        [real-valued]
     [real-valued] takes both signs on the positive orthant; fit it linearly, not on a log scale

   Sections:
     {X₁}  p24 = 1 + q_9^2
     summary(detailed=True) explains each section.

   Not reduced: X₂
     no closed-form generator: the reconstruction of the detection found none
     (level open).
