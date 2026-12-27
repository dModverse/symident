:orphan:

Chen_MSB2009_trivial
====================

:doc:`Benchmark <../../benchmark>`, PEtab, before reduction

Large mass-action reaction network model of ErbB receptor signaling to ERK and AKT in response
to EGF and heregulin.

:download:`PEtab problem <../files/unreduced_Chen_MSB2009_trivial.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("unreduced_Chen_MSB2009_trivial/Chen_MSB2009_trivial.yaml")
   res = si.detect(m, reconstruct=True)
   print(res)
   if not res.identifiable:
       print(res.reduce())

Changes to the published model
------------------------------

.. list-table::
   :header-rows: 1
   :widths: 40 30 30

   * - Parameter
     - Published
     - Here
   * - AKT\_t, EGFR\_t, ERK\_t
     - fixed
     - estimated
   * - initial amounts of 26 species
     - fixed numbers
     - estimated
   * - 34 rates fixed at 0
     - in the model
     - removed with their reactions
   * - 63 species that stay 0
     - in the model
     - removed with their reactions

Result
------

.. code-block:: text

   Result:  rank 170 / 171  |  1 non-identifiable direction

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Translations:
     X₁  (exact)
         ξ(init_c279) :  + 1
         ξ(init_c461) :  - 1

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 1 of 1 direction.

   Trafo (non-identity entries)
     init_c279 = q_1
     init_c461 = 0

   Invariants:
     q_1 = init_c279 + init_c461

   Sections:
     {X₁}  init_c461 = 0
     summary(detailed=True) explains each section.

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt c2 = -10000000*c1*c2*si_step5 + 1169*c105*c531*si_step2/62500000000 - c142*c2*k120b - c144*c2*k120b - c2*k6 - c2*si_step1 + 33*c3*si_step4/10000 + c516*kd120 + c517*kd120 + c6*si_step3/20000
   d/dt c3 = 10000000*c1*c2*si_step5 - c140*c3*k2b - c141*c3*k2b - c143*c3*k2b + c145*kd2b + c146*kd2b + c147*kd2b - 2*c3^2*k2 - c3*c529*k2 - 33*c3*si_step4/10000 + 2*c4*kd2 + c550*kd2
   d/dt c288 = c140*c141*k103 - c288*kd103
   d/dt c335 = -c14*c335*k8 + c168*kd123 + c331*c87*k103 - c335*k7 - c335*kd103 + c337*kd7 + c341*kd8
   d/dt c117 = -c1*c117*k1d - c117*kd103 + c141*c143*k103
   d/dt c336 = c1*c117*k1d + c139*kd123 - c14*c336*k8 + c332*c87*k103 - c336*k7 - c336*kd103 + c338*kd7 + c344*kd8
   d/dt c4 = -1169*c105*c4*si_step2/62500000000 + c116*si_step1 + c3^2*k2 - c4*kd2
   d/dt c10 = -2*c10^2*k2 - c10*c154*k2b - c10*c155*k2b - c10*c156*k2b - 2*c10*kd10 + 2*c11*kd2 + c159*kd2b + c16*c530*k10b + c16*c6*k10b + c160*kd2b + c161*kd2b
   d/dt c11 = c10^2*k2 - 1169*c105*c11*si_step2/62500000000 - c11*k60 - c11*kd2 + c126*si_step1 + c415*kd95
   d/dt c141 = c117*kd103 - c140*c141*k103 - c141*c142*k120 - c141*c143*k103 - c141*c144*k120 - c141*c3*k2b - c141*c87*k103 + c145*kd2b + c284*kd103 + c288*kd103 + c345*kd120 + c355*kd120
   d/dt c145 = -1169*c105*c145*si_step2/62500000000 + c122*si_step1 + c141*c3*k2b - c145*kd2b
   d/dt c140 = -c140*c141*k103 - c140*c3*k2b - 10000000*c140*c514*si_step5 + c142*kd119 + c146*kd2b + c288*kd103
   d/dt c146 = -1169*c105*c146*si_step2/62500000000 + c127*si_step1 + c140*c3*k2b - c146*kd2b
   d/dt c143 = c117*kd103 - c141*c143*k103 - c143*c3*k2b - 10000000*c143*c514*si_step5 + c144*kd119 + c147*kd2b
   d/dt c147 = -1169*c105*c147*si_step2/62500000000 + c128*si_step1 + c143*c3*k2b - c147*kd2b
   d/dt c155 = -c10*c155*k2b - c155*k60b + c159*kd2b
   d/dt c159 = c10*c155*k2b - 1169*c105*c159*si_step2/62500000000 + c123*si_step1 - c159*k62b - c159*kd2b + c416*kd95
   d/dt c154 = -c10*c154*k2b - c154*k60b + c160*kd2b
   d/dt c160 = c10*c154*k2b - 1169*c105*c160*si_step2/62500000000 + c124*si_step1 - c160*k62b - c160*kd2b + c281*kd95
   d/dt c156 = -c10*c156*k2b - c156*k60b + c161*kd2b
   d/dt c161 = c10*c156*k2b - 1169*c105*c161*si_step2/62500000000 + c125*si_step1 - c161*k62b - c161*kd2b + c282*kd95
   d/dt c105 = -1169*c105*c11*si_step2/62500000000 - 1169*c105*c145*si_step2/62500000000 - 1169*c105*c146*si_step2/62500000000 - 1169*c105*c147*si_step2/62500000000 - 1169*c105*c159*si_step2/62500000000 - 1169*c105*c160*si_step2/62500000000 - 1169*c105*c161*si_step2/62500000000 - 1169*c105*c284*si_step2/62500000000 - 1169*c105*c345*si_step2/62500000000 - 1169*c105*c355*si_step2/62500000000 - 1169*c105*c4*si_step2/62500000000 - 1169*c105*c427*si_step2/62500000000 - 1169*c105*c428*si_step2/62500000000 - 1169*c105*c429*si_step2/62500000000 - 1169*c105*c436*si_step2/62500000000 - 1169*c105*c439*si_step2/62500000000 - 1169*c105*c442*si_step2/62500000000 - 1169*c105*c483*si_step2/62500000000 - 1169*c105*c516*si_step2/62500000000 - 1169*c105*c517*si_step2/62500000000 - 1169*c105*c531*si_step2/62500000000 - 1169*c105*c532*si_step2/62500000000 - 1169*c105*c550*si_step2/62500000000 - 1169*c105*c552*si_step2/62500000000 + c116*kd123 + c116*si_step1 + c122*kd123 + c122*si_step1 + c123*kd123 + c123*si_step1 + c124*kd123 + c124*si_step1 + c125*kd123 + c125*si_step1 + c126*kd123 + c126*si_step1 + c127*kd123 + c127*si_step1 + c128*kd123 + c128*si_step1 + c129*kd123 + c129*si_step1 + c130*kd123 + c130*si_step1 + c131*kd123 + c131*si_step1 + c132*kd123 + c132*si_step1 + c133*kd123 + c133*si_step1 + c134*kd123 + c134*si_step1 + c135*kd123 + c135*si_step1 + c136*kd123 + c136*si_step1 + c137*kd123 + c137*si_step1 + c138*kd123 + c138*si_step1 + c139*kd123 + c139*si_step1 + c168*kd123 + c168*si_step1 + c2*si_step1 + c524*si_step1 + c555*kd123 + c555*si_step1 + c557*kd123 + c557*si_step1
   d/dt c123 = 1169*c105*c159*si_step2/62500000000 - c123*kd123 - c123*si_step1
   d/dt c124 = 1169*c105*c160*si_step2/62500000000 - c124*kd123 - c124*si_step1
   d/dt c125 = 1169*c105*c161*si_step2/62500000000 - c125*kd123 - c125*si_step1
   d/dt c126 = 1169*c105*c11*si_step2/62500000000 - c126*kd123 - c126*si_step1
   d/dt c116 = 1169*c105*c4*si_step2/62500000000 - c116*kd123 - c116*si_step1
   d/dt c122 = 1169*c105*c145*si_step2/62500000000 - c122*kd123 - c122*si_step1
   d/dt c127 = 1169*c105*c146*si_step2/62500000000 - c127*kd123 - c127*si_step1
   d/dt c128 = 1169*c105*c147*si_step2/62500000000 - c128*kd123 - c128*si_step1
   d/dt c284 = -1169*c105*c284*si_step2/62500000000 + c129*si_step1 + c141*c87*k103 - c284*kd103
   d/dt c129 = 1169*c105*c284*si_step2/62500000000 - c129*kd123 - c129*si_step1
   d/dt c427 = -1169*c105*c427*si_step2/62500000000 + c130*si_step1 + c225*c426*k105 - c427*kd105 + c464*kd108
   d/dt c130 = 1169*c105*c427*si_step2/62500000000 - c130*kd123 - c130*si_step1
   d/dt c428 = -1169*c105*c428*si_step2/62500000000 + c131*si_step1 + c226*c426*k105 - c428*kd105 + c465*kd108
   d/dt c131 = 1169*c105*c428*si_step2/62500000000 - c131*kd123 - c131*si_step1
   d/dt c429 = -1169*c105*c429*si_step2/62500000000 + c132*si_step1 + c227*c426*k105 - c429*kd105 + c466*kd108
   d/dt c132 = 1169*c105*c429*si_step2/62500000000 - c132*kd123 - c132*si_step1
   d/dt c436 = -1169*c105*c436*si_step2/62500000000 + c133*si_step1 + c312*c426*k105 - c436*kd105 + c473*kd108
   d/dt c133 = 1169*c105*c436*si_step2/62500000000 - c133*kd123 - c133*si_step1
   d/dt c439 = -1169*c105*c439*si_step2/62500000000 + c134*si_step1 + c381*c426*k105 - c439*kd105 + c476*kd108
   d/dt c134 = 1169*c105*c439*si_step2/62500000000 - c134*kd123 - c134*si_step1
   d/dt c442 = -1169*c105*c442*si_step2/62500000000 + c135*si_step1 + c384*c426*k105 - c442*kd105 + c479*kd108
   d/dt c135 = 1169*c105*c442*si_step2/62500000000 - c135*kd123 - c135*si_step1
   d/dt c483 = -1169*c105*c483*si_step2/62500000000 + c136*si_step1 + c23*c426*k105 - c483*kd105 + c489*kd108
   d/dt c136 = 1169*c105*c483*si_step2/62500000000 - c136*kd123 - c136*si_step1
   d/dt c516 = -1169*c105*c516*si_step2/62500000000 + c137*si_step1 + c142*c2*k120b - c516*kd120
   d/dt c137 = 1169*c105*c516*si_step2/62500000000 - c137*kd123 - c137*si_step1
   d/dt c517 = -1169*c105*c517*si_step2/62500000000 + c138*si_step1 + c144*c2*k120b - c517*kd120
   d/dt c138 = 1169*c105*c517*si_step2/62500000000 - c138*kd123 - c138*si_step1
   d/dt c345 = -1169*c105*c345*si_step2/62500000000 + c139*si_step1 + c141*c144*k120 - c345*kd120
   d/dt c139 = 1169*c105*c345*si_step2/62500000000 - c139*kd123 - c139*si_step1
   d/dt c355 = -1169*c105*c355*si_step2/62500000000 + c141*c142*k120 + c168*si_step1 - c355*kd120
   d/dt c168 = 1169*c105*c355*si_step2/62500000000 - c168*kd123 - c168*si_step1
   d/dt c12 = -c12*c23*k4 - c12*c25*k4 - c12*c252*k4 - c12*c253*k4 - c12*c254*k4 - c12*c27*k4 - c12*c29*k4 - c12*c34*k4 - c12*c35*k4 - c12*c36*k4 - c12*c37*k4 + c258*kd4 + c259*kd4 + c260*kd4 + c7*kd4 + c88*kd4 + c89*kd4 + c9*k15 + c90*kd4 + c91*kd4 + c92*kd4 + c93*kd4 + c94*kd4
   d/dt c23 = -c103*c23*k101 - c12*c23*k4 + c15*c22*k16 + c18*si_step3/20000 - c23*c24*k17 - c23*c426*k105 - c23*k6 - c23*kd63 + c25*kd17 + c483*kd105 + c7*kd4 + c99*kd101
   d/dt c7 = c12*c23*k4 - c7*kd4 - c7*kd5
   d/dt c25 = -c12*c25*k4 + c15*c30*k34 + c19*si_step3/20000 + c23*c24*k17 - c25*c26*k18 - c25*c26*k21 - c25*c28*k19 - c25*c43*k20 - c25*c59*k64 - c25*k6 - c25*kd17 - c25*kd34 + c27*kd18 + c27*kd19 + c29*kd20 + c29*kd21 + c88*kd4 + c95*kd64
   d/dt c88 = c12*c25*k4 - c88*kd4 - c88*kd5
   d/dt c27 = -c12*c27*k4 + c20*si_step3/20000 + c25*c26*k18 + c25*c28*k19 - c27*k6 - c27*kd18 - c27*kd19 + c89*kd4
   d/dt c89 = c12*c27*k4 - c89*kd4 - c89*kd5
   d/dt c29 = -c12*c29*k4 + c21*si_step3/20000 + c25*c26*k21 + c25*c43*k20 - c29*k6 - c29*kd20 - c29*kd21 + c90*kd4
   d/dt c90 = c12*c29*k4 - c90*kd4 - c90*kd5
   d/dt c34 = -c103*c34*k101 - c12*c34*k4 + c15*c39*k37 + c22*c33*k16 - c24*c34*k25 - c34*k6 - c34*kd24 - c34*kd37 + c35*kd25 + c419*kd101 + c65*si_step3/20000 + c91*kd4
   d/dt c91 = c12*c34*k4 - c91*kd4 - c91*kd5
   d/dt c35 = -c12*c35*k4 + c15*c38*k32 + c24*c34*k25 - c26*c35*k18 - c26*c35*k21 - c28*c35*k19 + c30*c33*k41 - c35*c43*k20 - c35*c59*k64 - c35*k6 - c35*kd25 - c35*kd32 - c35*kd41 + c36*kd18 + c36*kd19 + c37*kd20 + c37*kd21 + c66*si_step3/20000 + c92*kd4 + c97*kd64
   d/dt c92 = c12*c35*k4 - c92*kd4 - c92*kd5
   d/dt c36 = -c12*c36*k4 + c26*c35*k18 + c28*c35*k19 - c36*k6 - c36*kd18 - c36*kd19 + c67*si_step3/20000 + c93*kd4
   d/dt c93 = c12*c36*k4 - c93*kd4 - c93*kd5
   d/dt c37 = -c12*c37*k4 + c26*c35*k21 + c35*c43*k20 - c37*k6 - c37*kd20 - c37*kd21 + c68*si_step3/20000 + c94*kd4
   d/dt c94 = c12*c37*k4 - c94*kd4 - c94*kd5
   d/dt c189 = c151*c39*k37 + c180*c22*k16 - c189*c24*k25 - c189*kd24 - c189*kd37 + c198*kd25
   d/dt c190 = c152*c39*k37 + c181*c22*k16 - c190*c24*k25 - c190*kd24 - c190*kd37 + c199*kd25
   d/dt c191 = c153*c39*k37 + c182*c22*k16 - c191*c24*k25 - c191*kd24 - c191*kd37 + c200*kd25
   d/dt c198 = c151*c38*k32 + c180*c30*k41 + c189*c24*k25 - c198*c26*k18 - c198*c26*k21 - c198*c28*k19 - c198*c43*k20 - c198*kd25 - c198*kd32 - c198*kd41 + c207*kd18 + c207*kd19 + c216*kd20 + c216*kd21
   d/dt c199 = c152*c38*k32 + c181*c30*k41 + c190*c24*k25 - c199*c26*k18 - c199*c26*k21 - c199*c28*k19 - c199*c43*k20 - c199*kd25 - c199*kd32 - c199*kd41 + c208*kd18 + c208*kd19 + c217*kd20 + c217*kd21
   d/dt c200 = c153*c38*k32 + c182*c30*k41 + c191*c24*k25 - c200*c26*k18 - c200*c26*k21 - c200*c28*k19 - c200*c43*k20 - c200*kd25 - c200*kd32 - c200*kd41 + c209*kd18 + c209*kd19 + c218*kd20 + c218*kd21
   d/dt c207 = c198*c26*k18 + c198*c28*k19 - c207*kd18 - c207*kd19
   d/dt c208 = c199*c26*k18 + c199*c28*k19 - c208*kd18 - c208*kd19
   d/dt c209 = c200*c26*k18 + c200*c28*k19 - c209*kd18 - c209*kd19
   d/dt c216 = c198*c26*k21 + c198*c43*k20 - c216*kd20 - c216*kd21
   d/dt c217 = c199*c26*k21 + c199*c43*k20 - c217*kd20 - c217*kd21
   d/dt c218 = c200*c26*k21 + c200*c43*k20 - c218*kd20 - c218*kd21
   d/dt c225 = c151*c22*k16 - c225*c24*k17 - c225*c426*k105 - c225*kd24 + c234*kd17 + c427*kd105
   d/dt c226 = c152*c22*k16 - c226*c24*k17 - c226*c426*k105 - c226*kd24 + c235*kd17 + c428*kd105
   d/dt c227 = c153*c22*k16 - c227*c24*k17 - c227*c426*k105 - c227*kd24 + c236*kd17 + c429*kd105
   d/dt c243 = c234*c26*k18 + c234*c28*k19 - c243*kd18 - c243*kd19
   d/dt c244 = c235*c26*k18 + c235*c28*k19 - c244*kd18 - c244*kd19
   d/dt c245 = c236*c26*k18 + c236*c28*k19 - c245*kd18 - c245*kd19
   d/dt c252 = -c12*c252*k4 + c234*c26*k21 + c234*c43*k20 - c252*kd20 - c252*kd21 + c258*kd4
   d/dt c258 = c12*c252*k4 - c258*kd4 - c258*kd5b
   d/dt c253 = -c12*c253*k4 + c235*c26*k21 + c235*c43*k20 - c253*kd20 - c253*kd21 + c259*kd4
   d/dt c259 = c12*c253*k4 - c259*kd4 - c259*kd5b
   d/dt c254 = -c12*c254*k4 + c236*c26*k21 + c236*c43*k20 - c254*kd20 - c254*kd21 + c260*kd4
   d/dt c260 = c12*c254*k4 - c260*kd4 - c260*kd5b
   d/dt c234 = c151*c30*k34 + c225*c24*k17 - c234*c26*k18 - c234*c26*k21 - c234*c28*k19 - c234*c43*k20 - c234*kd17 - c234*kd34 + c243*kd18 + c243*kd19 + c252*kd20 + c252*kd21
   d/dt c235 = c152*c30*k34 + c226*c24*k17 - c235*c26*k18 - c235*c26*k21 - c235*c28*k19 - c235*c43*k20 - c235*kd17 - c235*kd34 + c244*kd18 + c244*kd19 + c253*kd20 + c253*kd21
   d/dt c236 = c153*c30*k34 + c227*c24*k17 - c236*c26*k18 - c236*c26*k21 - c236*c28*k19 - c236*c43*k20 - c236*kd17 - c236*kd34 + c245*kd18 + c245*kd19 + c254*kd20 + c254*kd21
   d/dt c239 = c167*c30*k34 + c230*c24*k17 - c239*c26*k18 - c239*c26*k21 - c239*c69*k19 - c239*c71*k20 - c239*k60b - c239*kd17 - c239*kd34 + c248*kd18 + c248*kd19 + c257*kd20 + c257*kd21
   d/dt c9 = c258*kd5b + c259*kd5b + c260*kd5b + c7*kd5 + c88*kd5 + c89*kd5 - c9*k15 + c90*kd5 + c91*kd5 + c92*kd5 + c93*kd5 + c94*kd5
   d/dt c238 = c166*c30*k34 + c229*c24*k17 - c238*c26*k18 - c238*c26*k21 - c238*c69*k19 - c238*c71*k20 - c238*k60b - c238*kd17 - c238*kd34 + c247*kd18 + c247*kd19 + c256*kd20 + c256*kd21
   d/dt c237 = c165*c30*k34 + c228*c24*k17 - c237*c26*k18 - c237*c26*k21 - c237*c69*k19 - c237*c71*k20 - c237*k60b - c237*kd17 - c237*kd34 + c246*kd18 + c246*kd19 + c255*kd20 + c255*kd21
   d/dt c257 = c239*c26*k21 + c239*c71*k20 - c257*k60b - c257*kd20 - c257*kd21 + c260*kd5b
   d/dt c256 = c238*c26*k21 + c238*c71*k20 - c256*k60b - c256*kd20 - c256*kd21 + c259*kd5b
   d/dt c255 = c237*c26*k21 + c237*c71*k20 - c255*k60b - c255*kd20 - c255*kd21 + c258*kd5b
   d/dt c248 = c239*c26*k18 + c239*c69*k19 - c248*k60b - c248*kd18 - c248*kd19
   d/dt c247 = c238*c26*k18 + c238*c69*k19 - c247*k60b - c247*kd18 - c247*kd19
   d/dt c246 = c237*c26*k18 + c237*c69*k19 - c246*k60b - c246*kd18 - c246*kd19
   d/dt c230 = c167*c22*k16 - c230*c24*k17 - c230*k60b - c230*kd24 + c239*kd17
   d/dt c229 = c166*c22*k16 - c229*c24*k17 - c229*k60b - c229*kd24 + c238*kd17
   d/dt c228 = c165*c22*k16 - c228*c24*k17 - c228*k60b - c228*kd24 + c237*kd17
   d/dt c221 = c203*c26*k21 + c203*c71*k20 - c221*k60b - c221*kd20 - c221*kd21
   d/dt c220 = c202*c26*k21 + c202*c71*k20 - c220*k60b - c220*kd20 - c220*kd21
   d/dt c219 = c201*c26*k21 + c201*c71*k20 - c219*k60b - c219*kd20 - c219*kd21
   d/dt c212 = c203*c26*k18 + c203*c69*k19 - c212*k60b - c212*kd18 - c212*kd19
   d/dt c211 = c202*c26*k18 + c202*c69*k19 - c211*k60b - c211*kd18 - c211*kd19
   d/dt c210 = c201*c26*k18 + c201*c69*k19 - c210*k60b - c210*kd18 - c210*kd19
   d/dt c203 = c167*c38*k32 + c185*c30*k41 + c194*c24*k25 - c203*c26*k18 - c203*c26*k21 - c203*c69*k19 - c203*c71*k20 - c203*k60b - c203*kd25 - c203*kd32 - c203*kd41 + c212*kd18 + c212*kd19 + c221*kd20 + c221*kd21
   d/dt c202 = c166*c38*k32 + c184*c30*k41 + c193*c24*k25 - c202*c26*k18 - c202*c26*k21 - c202*c69*k19 - c202*c71*k20 - c202*k60b - c202*kd25 - c202*kd32 - c202*kd41 + c211*kd18 + c211*kd19 + c220*kd20 + c220*kd21
   d/dt c201 = c165*c38*k32 + c183*c30*k41 + c192*c24*k25 - c201*c26*k18 - c201*c26*k21 - c201*c69*k19 - c201*c71*k20 - c201*k60b - c201*kd25 - c201*kd32 - c201*kd41 + c210*kd18 + c210*kd19 + c219*kd20 + c219*kd21
   d/dt c194 = c167*c39*k37 + c185*c22*k16 - c194*c24*k25 - c194*k60b - c194*kd24 - c194*kd37 + c203*kd25
   d/dt c193 = c166*c39*k37 + c184*c22*k16 - c193*c24*k25 - c193*k60b - c193*kd24 - c193*kd37 + c202*kd25
   d/dt c192 = c165*c39*k37 + c183*c22*k16 - c192*c24*k25 - c192*k60b - c192*kd24 - c192*kd37 + c201*kd25
   d/dt c68 = c26*c66*k21 + c37*k6 + c66*c71*k20 - c68*k60 - c68*kd20 - c68*kd21 - c68*si_step3/20000 + c94*kd5
   d/dt c67 = c26*c66*k18 + c36*k6 + c66*c69*k19 - c67*k60 - c67*kd18 - c67*kd19 - c67*si_step3/20000 + c93*kd5
   d/dt c66 = c17*c38*k32 + c24*c65*k25 - c26*c66*k18 - c26*c66*k21 + c30*c64*k41 + c35*k6 - c66*c69*k19 - c66*c71*k20 - c66*c83*k64 - c66*k60 - c66*kd25 - c66*kd32 - c66*kd41 - c66*si_step3/20000 + c67*kd18 + c67*kd19 + c68*kd20 + c68*kd21 + c92*kd5 + c98*kd64
   d/dt c65 = -c103*c65*k101 + c17*c39*k37 + c22*c64*k16 - c24*c65*k25 + c34*k6 + c420*kd101 - c65*k60 - c65*kd24 - c65*kd37 - c65*si_step3/20000 + c66*kd25 + c91*kd5
   d/dt c21 = c19*c26*k21 + c19*c71*k20 - c21*k60 - c21*kd20 - c21*kd21 - c21*si_step3/20000 + c29*k6 + c90*kd5
   d/dt c20 = c19*c26*k18 + c19*c69*k19 - c20*k60 - c20*kd18 - c20*kd19 - c20*si_step3/20000 + c27*k6 + c89*kd5
   d/dt c18 = c100*kd101 - c103*c18*k101 + c17*c22*k16 - c18*c24*k17 - c18*k60 - c18*kd63 - c18*si_step3/20000 + c19*kd17 + c23*k6 + c7*kd5
   d/dt c19 = c17*c30*k34 + c18*c24*k17 - c19*c26*k18 - c19*c26*k21 - c19*c69*k19 - c19*c71*k20 - c19*c83*k64 - c19*k60 - c19*kd17 - c19*kd34 - c19*si_step3/20000 + c20*kd18 + c20*kd19 + c21*kd20 + c21*kd21 + c25*k6 + c88*kd5 + c96*kd64
   d/dt c6 = c10*kd10 - c16*c6*k10b + c2*k6 - c6*k60 - c6*si_step3/20000
   d/dt c5 = c116*kd123 - c14*c5*k8 + c15*kd8 + c330^2*k102 - c5*k6 - c5*kd102 + c555*kd123 + c557*kd123 + c8*si_step3/20000
   d/dt c8 = c126*kd123 - c14*c8*k8 + c17*kd8 - c280*c8*k94 + c415*kd94 + c5*k6 - c8*si_step3/20000
   d/dt c15 = c14*c5*k8 - c15*c22*k16 - c15*c30*k34 - c15*c31*k22 - c15*c38*k32 - c15*c39*k37 - c15*c40*k37 - c15*k6 - c15*kd8 + c17*si_step3/20000 + c23*kd63 + c25*kd34 + c32*kd22 + c33*kd37 + c34*kd37 + c35*kd32
   d/dt c17 = c14*c8*k8 + c15*k6 - c17*c22*k16 - c17*c30*k34 - c17*c31*k22 - c17*c38*k32 - c17*c39*k37 - c17*c40*k37 - c17*k60 - c17*kd8 - c17*si_step3/20000 + c18*kd63 + c19*kd34 + c63*kd22 + c64*kd37 + c65*kd37 + c66*kd32
   d/dt c32 = c15*c31*k22 - c32*k23 - c32*k6 - c32*kd22 + c33*kd23 + c63*si_step3/20000
   d/dt c63 = c17*c31*k22 + c32*k6 - c63*k23 - c63*k60 - c63*kd22 - c63*si_step3/20000 + c64*kd23
   d/dt c33 = c15*c40*k37 - c22*c33*k16 - c30*c33*k41 + c32*k23 - c33*k6 - c33*kd23 - c33*kd37 + c34*kd24 + c35*kd41 + c64*si_step3/20000
   d/dt c64 = c17*c40*k37 - c22*c64*k16 - c30*c64*k41 + c33*k6 + c63*k23 - c64*k60 - c64*kd23 - c64*kd37 - c64*si_step3/20000 + c65*kd24 + c66*kd41
   d/dt c348 = c31*c344*k22 - c348*k23 - c348*k6 - c348*kd22 + c350*si_step3/20000 + c354*kd23
   d/dt c350 = c31*c346*k22 + c348*k6 - c350*k23 - c350*k60c - c350*kd22 - c350*si_step3/20000 + c356*kd23
   d/dt c148 = c122*kd123 - c14*c148*k8 - c148*k7 - c148*kd102 + c151*kd8 + c162*kd7 + c330*c87*k102
   d/dt c162 = c123*kd123 - c14*c162*k8b + c148*k7 - c162*c280*k94 - c162*kd7 + c165*kd8b + c416*kd94
   d/dt c149 = c127*kd123 + c137*kd123 - c14*c149*k8b - c149*k7 - c149*kd102 + c152*kd8b + c163*kd7 + c330*c331*k102
   d/dt c163 = c124*kd123 - c14*c163*k8b + c149*k7 - c163*c280*k94b - c163*kd7 + c166*kd8b + c281*kd94
   d/dt c150 = c128*kd123 + c138*kd123 - c14*c150*k8b - c150*k7 - c150*kd102 + c153*kd8b + c164*kd7 + c330*c332*k102
   d/dt c164 = c125*kd123 - c14*c164*k8b + c150*k7 - c164*c280*k94b - c164*kd7 + c167*kd8b + c282*kd94
   d/dt c289 = c129*kd123 - c14*c289*k8 - c289*k7 - c289*kd96 + c290*kd7 + c291*kd8 + c87^2*k96
   d/dt c290 = -c14*c290*k8 - c280*c290*k94 + c283*kd94 + c289*k7 - c290*kd7 + c293*kd8
   d/dt c337 = -c14*c337*k8 - c280*c337*k94 + c335*k7 - c337*kd7 + c343*kd8 + c417*kd94
   d/dt c338 = -c14*c338*k8 - c280*c338*k94 + c336*k7 - c338*kd7 + c346*kd8 + c418*kd94
   d/dt c291 = c14*c289*k8 - c22*c291*k16 - c291*c30*k34 - c291*c31*k22 - c291*c38*k32 - c291*c39*k37 - c291*c40*k37 - c291*k7 - c291*kd8 + c293*kd7 + c294*kd22b + c297*kd37 + c300*kd37 + c303*kd32 + c312*kd63 + c315*kd34
   d/dt c293 = c14*c290*k8 - c22*c293*k16 + c291*k7 - c293*c30*k34 - c293*c31*k22 - c293*c38*k32 - c293*c39*k37 - c293*c40*k37 - c293*k60b - c293*kd7 - c293*kd8 + c296*kd22b + c299*kd37 + c302*kd37 + c305*kd32 + c314*kd63 + c317*kd34
   d/dt c294 = c291*c31*k22 - c294*k23 - c294*k7 - c294*kd22b + c296*kd7 + c297*kd23
   d/dt c296 = c293*c31*k22 + c294*k7 - c296*k23 - c296*k60b - c296*kd22b - c296*kd7 + c299*kd23
   d/dt c297 = -c22*c297*k16 + c291*c40*k37 + c294*k23 - c297*c30*k41 - c297*k7 - c297*kd23 - c297*kd37 + c299*kd7 + c300*kd24 + c303*kd41
   d/dt c299 = -c22*c299*k16 + c293*c40*k37 + c296*k23 + c297*k7 - c299*c30*k41 - c299*k60b - c299*kd23 - c299*kd37 - c299*kd7 + c302*kd24 + c305*kd41
   d/dt c14 = -c14*c148*k8 - c14*c149*k8b - c14*c150*k8b - c14*c162*k8b - c14*c163*k8b - c14*c164*k8b - c14*c289*k8 - c14*c290*k8 - c14*c335*k8 - c14*c336*k8 - c14*c337*k8 - c14*c338*k8 - c14*c5*k8 - c14*c8*k8 + c15*kd8 + c151*kd8 + c152*kd8b + c153*kd8b + c165*kd8b + c166*kd8b + c167*kd8b + c17*kd8 + c291*kd8 + c293*kd8 + c341*kd8 + c343*kd8 + c344*kd8 + c346*kd8
   d/dt c165 = c14*c162*k8b - c165*c22*k16 - c165*c30*k34 - c165*c31*k22 - c165*c38*k32 - c165*c39*k37 - c165*c40*k37 - c165*kd8b + c174*kd22b + c183*kd37 + c192*kd37 + c201*kd32 + c228*kd24 + c237*kd34
   d/dt c166 = c14*c163*k8b - c166*c22*k16 - c166*c30*k34 - c166*c31*k22 - c166*c38*k32 - c166*c39*k37 - c166*c40*k37 - c166*kd8b + c175*kd22b + c184*kd37 + c193*kd37 + c202*kd32 + c229*kd24 + c238*kd34
   d/dt c167 = c14*c164*k8b - c167*c22*k16 - c167*c30*k34 - c167*c31*k22 - c167*c38*k32 - c167*c39*k37 - c167*c40*k37 - c167*kd8b + c176*kd22b + c185*kd37 + c194*kd37 + c203*kd32 + c230*kd24 + c239*kd34
   d/dt c151 = c14*c148*k8 - c151*c22*k16 - c151*c30*k34 - c151*c31*k22 - c151*c38*k32 - c151*c39*k37 - c151*c40*k37 - c151*kd8 + c171*kd22b + c180*kd37 + c189*kd37 + c198*kd32 + c225*kd24 + c234*kd34
   d/dt c152 = c14*c149*k8b - c152*c22*k16 - c152*c30*k34 - c152*c31*k22 - c152*c38*k32 - c152*c39*k37 - c152*c40*k37 - c152*kd8b + c172*kd22b + c181*kd37 + c190*kd37 + c199*kd32 + c226*kd24 + c235*kd34
   d/dt c153 = c14*c150*k8b - c153*c22*k16 - c153*c30*k34 - c153*c31*k22 - c153*c38*k32 - c153*c39*k37 - c153*c40*k37 - c153*kd8b + c173*kd22b + c182*kd37 + c191*kd37 + c200*kd32 + c227*kd24 + c236*kd34
   d/dt c341 = c14*c335*k8 - c22*c341*k16 - c30*c341*k34 - c31*c341*k22 - c341*c38*k32 - c341*c39*k37 - c341*c40*k37 - c341*kd8 + c347*kd22b + c351*kd37 + c357*kd37 + c363*kd32 + c381*kd63 + c387*kd34
   d/dt c344 = c14*c336*k8 - c22*c344*k16 - c30*c344*k34 - c31*c344*k22 - c344*c38*k32 - c344*c39*k37 - c344*c40*k37 - c344*kd8 + c348*kd22 + c354*kd37 + c360*kd37 + c366*kd32 + c384*kd24 + c390*kd34
   d/dt c343 = c14*c337*k8 - c22*c343*k16 - c30*c343*k34 - c31*c343*k22 - c343*c38*k32 - c343*c39*k37 - c343*c40*k37 - c343*kd8 + c349*kd22b + c353*kd37 + c359*kd37 + c365*kd32 + c383*kd24 + c389*kd34
   d/dt c346 = c14*c338*k8 - c22*c346*k16 - c30*c346*k34 - c31*c346*k22 - c346*c38*k32 - c346*c39*k37 - c346*c40*k37 - c346*kd8 + c350*kd22 + c356*kd37 + c362*kd37 + c368*kd32 + c386*kd63 + c392*kd34
   d/dt c16 = 2*c10*kd10 - c16*c530*k10b - c16*c6*k10b - c16*k61
   d/dt c22 = -c15*c22*k16 - c151*c22*k16 - c152*c22*k16 - c153*c22*k16 - c165*c22*k16 - c166*c22*k16 - c167*c22*k16 - c17*c22*k16 + c18*kd63 - c180*c22*k16 - c181*c22*k16 - c182*c22*k16 - c183*c22*k16 - c184*c22*k16 - c185*c22*k16 + c189*kd24 + c190*kd24 + c191*kd24 + c192*kd24 + c193*kd24 + c194*kd24 - c22*c24*k35 - c22*c291*k16 - c22*c293*k16 - c22*c297*k16 - c22*c299*k16 - c22*c33*k16 - c22*c341*k16 - c22*c343*k16 - c22*c344*k16 - c22*c346*k16 - c22*c351*k16 - c22*c353*k16 - c22*c354*k16 - c22*c356*k16 - c22*c40*k16 - c22*c64*k16 + c225*kd24 + c226*kd24 + c227*kd24 + c228*kd24 + c229*kd24 + c23*kd63 + c230*kd24 + c30*kd35 + c300*kd24 + c302*kd24 + c312*kd63 + c314*kd63 + c34*kd24 + c357*kd24 + c359*kd24 + c360*kd24 + c362*kd24 + c381*kd63 + c383*kd24 + c384*kd24 + c386*kd63 + c39*kd24 + c65*kd24
   d/dt c40 = -c15*c40*k37 - c151*c40*k37 - c152*c40*k37 - c153*c40*k37 - c165*c40*k37 - c166*c40*k37 - c167*c40*k37 - c17*c40*k37 + c180*kd37 + c181*kd37 + c182*kd37 + c183*kd37 + c184*kd37 + c185*kd37 - c22*c40*k16 - c291*c40*k37 - c293*c40*k37 + c297*kd37 + c299*kd37 - c30*c40*k33 + c33*kd37 - c341*c40*k37 - c343*c40*k37 - c344*c40*k37 - c346*c40*k37 + c351*kd37 + c353*kd37 + c354*kd37 + c356*kd37 + c38*kd33 + c39*kd24 - c40*k36 + c64*kd37
   d/dt c39 = -c15*c39*k37 - c151*c39*k37 - c152*c39*k37 - c153*c39*k37 - c165*c39*k37 - c166*c39*k37 - c167*c39*k37 - c17*c39*k37 + c189*kd37 + c190*kd37 + c191*kd37 + c192*kd37 + c193*kd37 + c194*kd37 + c22*c40*k16 - c24*c39*k40 - c291*c39*k37 - c293*c39*k37 + c300*kd37 + c302*kd37 + c34*kd37 - c341*c39*k37 - c343*c39*k37 - c344*c39*k37 - c346*c39*k37 + c357*kd37 + c359*kd37 + c360*kd37 + c362*kd37 + c38*kd40 - c39*kd24 + c65*kd37
   d/dt c180 = c151*c40*k37 + c171*k23 - c180*c22*k16 - c180*c30*k41 - c180*kd23 - c180*kd37 + c189*kd24 + c198*kd41
   d/dt c181 = c152*c40*k37 + c172*k23 - c181*c22*k16 - c181*c30*k41 - c181*kd23 - c181*kd37 + c190*kd24 + c199*kd41
   d/dt c182 = c153*c40*k37 + c173*k23 - c182*c22*k16 - c182*c30*k41 - c182*kd23 - c182*kd37 + c191*kd24 + c200*kd41
   d/dt c183 = c165*c40*k37 + c174*k23 - c183*c22*k16 - c183*c30*k41 - c183*kd23 - c183*kd37 + c192*kd24 + c201*kd41
   d/dt c184 = c166*c40*k37 + c175*k23 - c184*c22*k16 - c184*c30*k41 - c184*kd23 - c184*kd37 + c193*kd24 + c202*kd41
   d/dt c185 = c167*c40*k37 + c176*k23 - c185*c22*k16 - c185*c30*k41 - c185*kd23 - c185*kd37 + c194*kd24 + c203*kd41
   d/dt c300 = c22*c297*k16 - c24*c300*k25 + c291*c39*k37 - c300*kd24 - c300*kd37 + c303*kd25
   d/dt c302 = c22*c299*k16 - c24*c302*k25 + c293*c39*k37 - c302*k60b - c302*kd24 - c302*kd37 + c305*kd25
   d/dt c312 = c22*c291*k16 - c24*c312*k17 - c312*c426*k105 - c312*kd63 + c315*kd17 + c436*kd105
   d/dt c314 = c22*c293*k16 - c24*c314*k17 - c314*k60b - c314*kd63 + c317*kd17
   d/dt c351 = -c22*c351*k16 - c30*c351*k41 + c341*c40*k37 + c347*k23 - c351*kd23 - c351*kd37 + c357*kd24 + c363*kd41
   d/dt c357 = c22*c351*k16 - c24*c357*k25 + c341*c39*k37 - c357*kd24 - c357*kd37 + c363*kd25
   d/dt c353 = -c22*c353*k16 - c30*c353*k41 + c343*c40*k37 + c349*k23 - c353*k60c - c353*kd23 - c353*kd37 + c359*kd24 + c365*kd41
   d/dt c359 = c22*c353*k16 - c24*c359*k25 + c343*c39*k37 - c359*k60c - c359*kd24 - c359*kd37 + c365*kd25
   d/dt c354 = -c22*c354*k16 - c30*c354*k41 + c344*c40*k37 + c348*k23 - c354*kd23 - c354*kd37 + c360*kd24 + c366*kd41
   d/dt c360 = c22*c354*k16 - c24*c360*k25 + c344*c39*k37 - c360*kd24 - c360*kd37 + c366*kd25
   d/dt c356 = -c22*c356*k16 - c30*c356*k41 + c346*c40*k37 + c350*k23 - c356*k60c - c356*kd23 - c356*kd37 + c362*kd24 + c368*kd41
   d/dt c362 = c22*c356*k16 - c24*c362*k25 + c346*c39*k37 - c362*k60c - c362*kd24 - c362*kd37 + c368*kd25
   d/dt c381 = c22*c341*k16 - c24*c381*k17 - c381*c426*k105 - c381*kd63 + c387*kd17 + c439*kd105
   d/dt c383 = c22*c343*k16 - c24*c383*k17 - c383*k60c - c383*kd24 + c389*kd17
   d/dt c384 = c22*c344*k16 - c24*c384*k17 - c384*c426*k105 - c384*kd24 + c390*kd17 + c442*kd105
   d/dt c386 = c22*c346*k16 - c24*c386*k17 - c386*k60c - c386*kd63 + c392*kd17
   d/dt c24 = c101*kd64 + c102*kd64 - c18*c24*k17 - c189*c24*k25 + c19*kd17 - c190*c24*k25 - c191*c24*k25 - c192*c24*k25 - c193*c24*k25 - c194*c24*k25 + c198*kd25 + c199*kd25 + c200*kd25 + c201*kd25 + c202*kd25 + c203*kd25 - c22*c24*k35 - c225*c24*k17 - c226*c24*k17 - c227*c24*k17 - c228*c24*k17 - c229*c24*k17 - c23*c24*k17 - c230*c24*k17 + c234*kd17 + c235*kd17 + c236*kd17 + c237*kd17 + c238*kd17 + c239*kd17 - c24*c300*k25 - c24*c302*k25 - c24*c312*k17 - c24*c314*k17 - c24*c34*k25 - c24*c357*k25 - c24*c359*k25 - c24*c360*k25 - c24*c362*k25 - c24*c381*k17 - c24*c383*k17 - c24*c384*k17 - c24*c386*k17 - c24*c39*k40 - c24*c59*k64 - c24*c65*k25 - c24*c83*k64 + c25*kd17 + c30*kd35 + c303*kd25 + c305*kd25 + c315*kd17 + c317*kd17 + c35*kd25 + c363*kd25 + c365*kd25 + c366*kd25 + c368*kd25 + c38*kd40 + c387*kd17 + c389*kd17 + c390*kd17 + c392*kd17 + c66*kd25
   d/dt c387 = c24*c381*k17 - c26*c387*k18 - c26*c387*k21 - c28*c387*k19 + c30*c341*k34 - c387*c43*k20 - c387*kd17 - c387*kd34 + c393*kd18 + c393*kd19 + c399*kd20 + c399*kd21
   d/dt c389 = c24*c383*k17 - c26*c389*k18 - c26*c389*k21 + c30*c343*k34 - c389*c69*k19 - c389*c71*k20 - c389*k60c - c389*kd17 - c389*kd34 + c395*kd18 + c395*kd19 + c401*kd20 + c401*kd21
   d/dt c390 = c24*c384*k17 - c26*c390*k18 - c26*c390*k21 - c28*c390*k19 + c30*c344*k34 - c390*c43*k20 - c390*kd17 - c390*kd34 + c396*kd18 + c396*kd19 + c402*kd20 + c402*kd21
   d/dt c392 = c24*c386*k17 - c26*c392*k18 - c26*c392*k21 + c30*c346*k34 - c392*c69*k19 - c392*c71*k20 - c392*k60c - c392*kd17 - c392*kd34 + c398*kd18 + c398*kd19 + c404*kd20 + c404*kd21
   d/dt c315 = c24*c312*k17 - c26*c315*k18 - c26*c315*k21 - c28*c315*k19 + c291*c30*k34 - c315*c43*k20 - c315*kd17 - c315*kd34 + c318*kd18 + c318*kd19 + c321*kd20 + c321*kd21
   d/dt c317 = c24*c314*k17 - c26*c317*k18 - c26*c317*k21 + c293*c30*k34 - c317*c69*k19 - c317*c71*k20 - c317*k60b - c317*kd17 - c317*kd34 + c320*kd18 + c320*kd19 + c323*kd20 + c323*kd21
   d/dt c26 = -c104*c26*k112 - c19*c26*k18 - c19*c26*k21 - c198*c26*k18 - c198*c26*k21 - c199*c26*k18 - c199*c26*k21 + c20*kd18 - c200*c26*k18 - c200*c26*k21 - c201*c26*k18 - c201*c26*k21 - c202*c26*k18 - c202*c26*k21 - c203*c26*k18 - c203*c26*k21 + c207*kd18 + c208*kd18 + c209*kd18 + c21*kd21 + c210*kd18 + c211*kd18 + c212*kd18 + c216*kd21 + c217*kd21 + c218*kd21 + c219*kd21 + c220*kd21 + c221*kd21 - c234*c26*k18 - c234*c26*k21 - c235*c26*k18 - c235*c26*k21 - c236*c26*k18 - c236*c26*k21 - c237*c26*k18 - c237*c26*k21 - c238*c26*k18 - c238*c26*k21 - c239*c26*k18 - c239*c26*k21 + c243*kd18 + c244*kd18 + c245*kd18 + c246*kd18 + c247*kd18 + c248*kd18 - c25*c26*k18 - c25*c26*k21 + c252*kd21 + c253*kd21 + c254*kd21 + c255*kd21 + c256*kd21 + c257*kd21 - c26*c261*k112 - c26*c262*k112 - c26*c263*k112 - c26*c303*k18 - c26*c303*k21 - c26*c305*k18 - c26*c305*k21 - c26*c315*k18 - c26*c315*k21 - c26*c317*k18 - c26*c317*k21 - c26*c324*k112 - c26*c35*k18 - c26*c35*k21 - c26*c363*k18 - c26*c363*k21 - c26*c365*k18 - c26*c365*k21 - c26*c366*k18 - c26*c366*k21 - c26*c368*k18 - c26*c368*k21 - c26*c387*k18 - c26*c387*k21 - c26*c389*k18 - c26*c389*k21 - c26*c390*k18 - c26*c390*k21 - c26*c392*k18 - c26*c392*k21 - c26*c405*k112 - c26*c408*k112 - c26*c66*k18 - c26*c66*k21 + c264*kd112 + c265*kd112 + c266*kd112 + c267*kd112 + c268*kd112 + c269*kd112 + c27*kd18 + c29*kd21 + c306*kd18 + c308*kd18 + c309*kd21 + c311*kd21 + c318*kd18 + c320*kd18 + c321*kd21 + c323*kd21 + c325*kd112 + c36*kd18 + c369*kd18 + c37*kd21 + c371*kd18 + c372*kd18 + c374*kd18 + c375*kd21 + c377*kd21 + c378*kd21 + c380*kd21 + c393*kd18 + c395*kd18 + c396*kd18 + c398*kd18 + c399*kd21 + c401*kd21 + c402*kd21 + c404*kd21 + c67*kd18 + c68*kd21
   d/dt c303 = c24*c300*k25 - c26*c303*k18 - c26*c303*k21 - c28*c303*k19 + c291*c38*k32 + c297*c30*k41 - c303*c43*k20 - c303*kd25 - c303*kd32 - c303*kd41 + c306*kd18 + c306*kd19 + c309*kd20 + c309*kd21
   d/dt c306 = c26*c303*k18 + c28*c303*k19 - c306*kd18 - c306*kd19
   d/dt c305 = c24*c302*k25 - c26*c305*k18 - c26*c305*k21 + c293*c38*k32 + c299*c30*k41 - c305*c69*k19 - c305*c71*k20 - c305*kd25 - c305*kd32 - c305*kd41 + c308*kd18 + c308*kd19 + c311*kd20 + c311*kd21
   d/dt c308 = c26*c305*k18 + c305*c69*k19 - c308*k60b - c308*kd18 - c308*kd19
   d/dt c318 = c26*c315*k18 + c28*c315*k19 - c318*kd18 - c318*kd19
   d/dt c320 = c26*c317*k18 + c317*c69*k19 - c320*k60b - c320*kd18 - c320*kd19
   d/dt c366 = c24*c360*k25 - c26*c366*k18 - c26*c366*k21 - c28*c366*k19 + c30*c354*k41 + c344*c38*k32 - c366*c43*k20 - c366*kd25 - c366*kd32 - c366*kd41 + c372*kd18 + c372*kd19 + c378*kd20 + c378*kd21
   d/dt c372 = c26*c366*k18 + c28*c366*k19 - c372*kd18 - c372*kd19
   d/dt c368 = c24*c362*k25 - c26*c368*k18 - c26*c368*k21 + c30*c356*k41 + c346*c38*k32 - c368*c69*k19 - c368*c71*k20 - c368*k60c - c368*kd25 - c368*kd32 - c368*kd41 + c374*kd18 + c374*kd19 + c380*kd20 + c380*kd21
   d/dt c374 = c26*c368*k18 + c368*c69*k19 - c374*k60c - c374*kd18 - c374*kd19
   d/dt c363 = c24*c357*k25 - c26*c363*k18 - c26*c363*k21 - c28*c363*k19 + c30*c351*k41 + c341*c38*k32 - c363*c43*k20 - c363*kd25 - c363*kd32 - c363*kd41 + c369*kd18 + c369*kd19 + c375*kd20 + c375*kd21
   d/dt c369 = c26*c363*k18 + c28*c363*k19 - c369*kd18 - c369*kd19
   d/dt c365 = c24*c359*k25 - c26*c365*k18 - c26*c365*k21 + c30*c353*k41 + c343*c38*k32 - c365*c69*k19 - c365*c71*k20 - c365*k60c - c365*kd25 - c365*kd32 - c365*kd41 + c371*kd18 + c371*kd19 + c377*kd20 + c377*kd21
   d/dt c371 = c26*c365*k18 + c365*c69*k19 - c371*k60c - c371*kd18 - c371*kd19

   ... 198 more lines, see the download

Observables
-----------

.. code-block:: text

   ERB_B1_P_tot = (2*c100 + 2*c104 + c130 + c131 + c132 + 2*c136 + c148 + c149 + 2*c15 + c150 + c151 + c152 + c153 + c162 + c163 + c164 + c165 + c166 + c167 + 2*c17 + c171 + c172 + c173 + c174 + c175 + c176 + 2*c18 + c180 + c181 + c182 + c183 + c184 + c185 + c189 + 2*c19 + c190 + c191 + c192 + c193 + c194 + c198 + c199 + 2*c20 + c200 + c201 + c202 + c203 + c207 + c208 + c209 + 2*c21 + c210 + c211 + c212 + c216 + c217 + c218 + c219 + c220 + c221 + c225 + c226 + c227 + c228 + c229 + 2*c23 + c230 + c234 + c235 + c236 + c237 + c238 + c239 + c243 + c244 + c245 + c246 + c247 + c248 + 2*c25 + c252 + c253 + c254 + c255 + c256 + c257 + c258 + c259 + c260 + c261 + c262 + c263 + 2*c264 + c265 + c266 + c267 + 2*c27 + c281 + c282 + 2*c29 + 2*c32 + 2*c33 + 2*c34 + 2*c35 + 2*c36 + 2*c37 + c409 + c410 + 2*c415 + c416 + 2*c419 + 2*c420 + c427 + c428 + c429 + 2*c431 + 2*c432 + c433 + c434 + c435 + c437 + c438 + c440 + c445 + c446 + c447 + 2*c448 + c449 + c450 + c451 + c464 + c465 + c466 + 2*c483 + 2*c486 + 2*c489 + 2*c5 + 2*c63 + 2*c64 + 2*c65 + 2*c66 + 2*c67 + 2*c68 + 2*c7 + 2*c8 + 2*c88 + 2*c89 + 2*c90 + 2*c91 + 2*c92 + 2*c93 + 2*c94 + 2*c95 + 2*c96 + 2*c97 + 2*c98 + 2*c99)/EGFR_t
   ERK_PP = (c101 + c102 + c431 + c432 + c433 + c434 + c435 + c437 + c438 + c440 + c474 + c475 + c477 + c478 + c480 + c481 + c59 + c61 + c83 + c84 + c95 + c96 + c97 + c98)/ERK_t
   AKT_PP = (c472 + c484 + c497 + c498)/AKT_t

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   c2 = 0
   c3 = 0
   c288 = 0
   c335 = 0
   c117 = 0
   c336 = 0
   c4 = 0
   c10 = 0
   c11 = 0
   c141 = init_c141
   c145 = 0
   c140 = init_c140
   c146 = 0
   c143 = init_c143
   c147 = 0
   c155 = 0
   c159 = 0
   c154 = 0
   c160 = 0
   c156 = 0
   c161 = 0
   c105 = 1200000000
   c123 = 0
   c124 = 0
   c125 = 0
   c126 = 0
   c116 = 0
   c122 = 0
   c127 = 0
   c128 = 0
   c284 = 0
   c129 = 0
   c427 = 0
   c130 = 0
   c428 = 0
   c131 = 0
   c429 = 0
   c132 = 0
   c436 = 0
   c133 = 0
   c439 = 0
   c134 = 0
   c442 = 0
   c135 = 0
   c483 = 0
   c136 = 0
   c516 = 0
   c137 = 0
   c517 = 0
   c138 = 0
   c345 = 0
   c139 = 0
   c355 = 0
   c168 = 0
   c12 = init_c12
   c23 = 0
   c7 = 0
   c25 = 0
   c88 = 0
   c27 = 0
   c89 = 0
   c29 = 0
   c90 = 0
   c34 = 0
   c91 = 0
   c35 = 0
   c92 = 0
   c36 = 0
   c93 = 0
   c37 = 0
   c94 = 0
   c189 = 0
   c190 = 0
   c191 = 0
   c198 = 0
   c199 = 0
   c200 = 0
   c207 = 0
   c208 = 0
   c209 = 0
   c216 = 0
   c217 = 0
   c218 = 0
   c225 = 0
   c226 = 0
   c227 = 0
   c243 = 0
   c244 = 0
   c245 = 0
   c252 = 0
   c258 = 0
   c253 = 0
   c259 = 0
   c254 = 0
   c260 = 0
   c234 = 0
   c235 = 0
   c236 = 0
   c239 = 0
   c9 = 0
   c238 = 0
   c237 = 0
   c257 = 0
   c256 = 0
   c255 = 0
   c248 = 0
   c247 = 0
   c246 = 0
   c230 = 0
   c229 = 0
   c228 = 0
   c221 = 0
   c220 = 0
   c219 = 0
   c212 = 0
   c211 = 0
   c210 = 0
   c203 = 0
   c202 = 0
   c201 = 0
   c194 = 0
   c193 = 0
   c192 = 0
   c68 = 0
   c67 = 0
   c66 = 0
   c65 = 0
   c21 = 0
   c20 = 0
   c18 = 0
   c19 = 0
   c6 = 0
   c5 = 0
   c8 = 0
   c15 = 0
   c17 = 0
   c32 = 0
   c63 = 0
   c33 = 0
   c64 = 0
   c348 = 0
   c350 = 0
   c148 = 0
   c162 = 0
   c149 = 0
   c163 = 0
   c150 = 0
   c164 = 0
   c289 = 0
   c290 = 0
   c337 = 0
   c338 = 0
   c291 = 0
   c293 = 0
   c294 = 0
   c296 = 0
   c297 = 0
   c299 = 0
   c14 = init_c14
   c165 = 0
   c166 = 0
   c167 = 0
   c151 = 0
   c152 = 0
   c153 = 0
   c341 = 0
   c344 = 0
   c343 = 0
   c346 = 0
   c16 = 0
   c22 = init_c22
   c40 = 0
   c39 = 0
   c180 = 0
   c181 = 0
   c182 = 0
   c183 = 0
   c184 = 0
   c185 = 0
   c300 = 0
   c302 = 0
   c312 = 0
   c314 = 0
   c351 = 0
   c357 = 0
   c353 = 0
   c359 = 0
   c354 = 0
   c360 = 0
   c356 = 0
   c362 = 0
   c381 = 0
   c383 = 0
   c384 = 0
   c386 = 0
   c24 = 0
   c387 = 0
   c389 = 0
   c390 = 0
   c392 = 0
   c315 = 0
   c317 = 0
   c26 = init_c26
   c303 = 0
   c306 = 0
   c305 = 0
   c308 = 0
   c318 = 0
   c320 = 0
   c366 = 0
   c372 = 0
   c368 = 0
   c374 = 0
   c363 = 0
   c369 = 0
   c365 = 0
   c371 = 0
   c396 = 0
   c398 = 0
   c393 = 0
   c395 = 0
   c28 = 0
   c69 = 0
   c43 = 0
   c378 = 0
   c71 = 0
   c380 = 0
   c375 = 0
   c377 = 0
   c309 = 0
   c311 = 0
   c321 = 0
   c323 = 0
   c402 = 0
   c404 = 0
   c399 = 0
   c401 = 0
   c31 = init_c31
   c171 = 0
   c172 = 0
   c173 = 0
   c174 = 0
   c175 = 0
   c176 = 0
   c347 = 0
   c349 = 0
   c41 = init_c41
   c42 = 0
   c70 = 0
   c72 = 0

   ... 181 more lines, see the download

Conditions
----------

.. code-block:: text

   experiment1
   experiment2
   experiment3
   experiment4

Events
------

.. code-block:: text

   t = 1800: si_step1 = 1   [experiment1]
   t = 1800: si_step2 = 1   [experiment1]
   t = 1800: si_step3 = 1   [experiment1]
   t = 1800: si_step4 = 1   [experiment1]
   t = 1800: si_step5 = 1   [experiment1]
   t = 1800: si_step6 = 1   [experiment1]
   t = 2660: si_step7 = 1   [experiment1]
   t = 1800: si_step1 = 1   [experiment2]
   t = 1800: si_step2 = 1   [experiment2]
   t = 1800: si_step3 = 1   [experiment2]
   t = 1800: si_step4 = 1   [experiment2]
   t = 1800: si_step5 = 1   [experiment2]
   t = 1800: si_step6 = 1   [experiment2]
   t = 2660: si_step7 = 1   [experiment2]
   t = 1800: si_step1 = 1   [experiment3]
   t = 1800: si_step2 = 1   [experiment3]
   t = 1800: si_step3 = 1   [experiment3]
   t = 1800: si_step4 = 1   [experiment3]
   t = 1800: si_step5 = 1   [experiment3]
   t = 1800: si_step6 = 1   [experiment3]
   t = 2660: si_step7 = 1   [experiment3]
   t = 1800: si_step1 = 1   [experiment4]
   t = 1800: si_step2 = 1   [experiment4]
   t = 1800: si_step3 = 1   [experiment4]
   t = 1800: si_step4 = 1   [experiment4]
   t = 1800: si_step5 = 1   [experiment4]
   t = 1800: si_step6 = 1   [experiment4]
   t = 2660: si_step7 = 1   [experiment4]
