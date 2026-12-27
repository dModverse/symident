:orphan:

Bachmann_MSB2011
================

:doc:`Benchmark <../../benchmark>`, PEtab, as published

Reaction network model of Epo-induced JAK2/STAT5 signaling with two negative feedback
regulators (SOCS3, CIS) in murine erythroid progenitor cells.

The problem is `Bachmann_MSB2011 <https://github.com/Benchmarking-Initiative/Benchmark-Models-PEtab/tree/master/problems/Bachmann_MSB2011>`__ of the PEtab benchmark collection,
unchanged.

:download:`PEtab problem <../files/original_Bachmann_MSB2011.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("original_Bachmann_MSB2011/problem.yaml")
   res = si.detect(m, reconstruct=True)
   print(res)
   if not res.identifiable:
       print(res.reduce())

Result
------

.. code-block:: text

   Result:  rank 100 / 101  |  1 non-identifiable direction

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(init_EpoRJAK2) :  + init_EpoRJAK2

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 1 of 1 direction.

   Trafo (non-identity entries)
     init_EpoRJAK2 = 1

   Sections:
     {X₁}  init_EpoRJAK2 = 1
     summary(detailed=True) explains each section.

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt EpoRJAK2 = -Epo*EpoRJAK2*JAK2ActEpo/(SOCS3*SOCS3Inh/SOCS3Eqc + 1) + EpoRpJAK2*JAK2EpoRDeaSHP1*SHP1Act/init_SHP1 + JAK2EpoRDeaSHP1*SHP1Act*p12EpoRpJAK2/init_SHP1 + JAK2EpoRDeaSHP1*SHP1Act*p1EpoRpJAK2/init_SHP1 + JAK2EpoRDeaSHP1*SHP1Act*p2EpoRpJAK2/init_SHP1
   d/dt EpoRpJAK2 = Epo*EpoRJAK2*JAK2ActEpo/(SOCS3*SOCS3Inh/SOCS3Eqc + 1) - EpoRActJAK2*EpoRpJAK2/(SOCS3*SOCS3Inh/SOCS3Eqc + 1) - 3*EpoRActJAK2*EpoRpJAK2/((EpoRCISInh*EpoRJAK2_CIS + 1)*(SOCS3*SOCS3Inh/SOCS3Eqc + 1)) - EpoRpJAK2*JAK2EpoRDeaSHP1*SHP1Act/init_SHP1
   d/dt p1EpoRpJAK2 = EpoRActJAK2*EpoRpJAK2/(SOCS3*SOCS3Inh/SOCS3Eqc + 1) - 3*EpoRActJAK2*p1EpoRpJAK2/((EpoRCISInh*EpoRJAK2_CIS + 1)*(SOCS3*SOCS3Inh/SOCS3Eqc + 1)) - JAK2EpoRDeaSHP1*SHP1Act*p1EpoRpJAK2/init_SHP1
   d/dt p2EpoRpJAK2 = 3*EpoRActJAK2*EpoRpJAK2/((EpoRCISInh*EpoRJAK2_CIS + 1)*(SOCS3*SOCS3Inh/SOCS3Eqc + 1)) - EpoRActJAK2*p2EpoRpJAK2/(SOCS3*SOCS3Inh/SOCS3Eqc + 1) - JAK2EpoRDeaSHP1*SHP1Act*p2EpoRpJAK2/init_SHP1
   d/dt p12EpoRpJAK2 = 3*EpoRActJAK2*p1EpoRpJAK2/((EpoRCISInh*EpoRJAK2_CIS + 1)*(SOCS3*SOCS3Inh/SOCS3Eqc + 1)) + EpoRActJAK2*p2EpoRpJAK2/(SOCS3*SOCS3Inh/SOCS3Eqc + 1) - JAK2EpoRDeaSHP1*SHP1Act*p12EpoRpJAK2/init_SHP1
   d/dt EpoRJAK2_CIS = -EpoRCISRemove*EpoRJAK2_CIS*(p12EpoRpJAK2 + p1EpoRpJAK2)/init_EpoRJAK2
   d/dt SHP1 = -SHP1*SHP1ActEpoR*(EpoRpJAK2 + p12EpoRpJAK2 + p1EpoRpJAK2 + p2EpoRpJAK2)/init_EpoRJAK2 + SHP1Act*SHP1Dea
   d/dt SHP1Act = SHP1*SHP1ActEpoR*(EpoRpJAK2 + p12EpoRpJAK2 + p1EpoRpJAK2 + p2EpoRpJAK2)/init_EpoRJAK2 - SHP1Act*SHP1Dea
   d/dt STAT5 = -STAT5*STAT5ActEpoR*(p12EpoRpJAK2 + p1EpoRpJAK2)^2/(init_EpoRJAK2^2*(CIS*CISInh/CISEqc + 1)*(SOCS3*SOCS3Inh/SOCS3Eqc + 1)) - STAT5*STAT5ActJAK2*(EpoRpJAK2 + p12EpoRpJAK2 + p1EpoRpJAK2 + p2EpoRpJAK2)/(init_EpoRJAK2*(SOCS3*SOCS3Inh/SOCS3Eqc + 1)) + 11*STAT5Exp*npSTAT5/16
   d/dt pSTAT5 = STAT5*STAT5ActEpoR*(p12EpoRpJAK2 + p1EpoRpJAK2)^2/(init_EpoRJAK2^2*(CIS*CISInh/CISEqc + 1)*(SOCS3*SOCS3Inh/SOCS3Eqc + 1)) + STAT5*STAT5ActJAK2*(EpoRpJAK2 + p12EpoRpJAK2 + p1EpoRpJAK2 + p2EpoRpJAK2)/(init_EpoRJAK2*(SOCS3*SOCS3Inh/SOCS3Eqc + 1)) - STAT5Imp*pSTAT5
   d/dt npSTAT5 = -STAT5Exp*npSTAT5 + 16*STAT5Imp*pSTAT5/11
   d/dt CISnRNA1 = ActD*CISRNATurn*npSTAT5/init_STAT5 - CISRNADelay*CISnRNA1
   d/dt CISnRNA2 = CISRNADelay*CISnRNA1 - CISRNADelay*CISnRNA2
   d/dt CISnRNA3 = CISRNADelay*CISnRNA2 - CISRNADelay*CISnRNA3
   d/dt CISnRNA4 = CISRNADelay*CISnRNA3 - CISRNADelay*CISnRNA4
   d/dt CISnRNA5 = CISRNADelay*CISnRNA4 - CISRNADelay*CISnRNA5
   d/dt CISRNA = -CISRNA*CISRNATurn + 11*CISRNADelay*CISnRNA5/16
   d/dt CIS = -CIS*CISTurn + CISEqc*CISEqcOE*CISTurn*CISoe + CISEqc*CISRNA*CISTurn
   d/dt SOCS3nRNA1 = ActD*SOCS3RNATurn*npSTAT5/init_STAT5 - SOCS3RNADelay*SOCS3nRNA1
   d/dt SOCS3nRNA2 = SOCS3RNADelay*SOCS3nRNA1 - SOCS3RNADelay*SOCS3nRNA2
   d/dt SOCS3nRNA3 = SOCS3RNADelay*SOCS3nRNA2 - SOCS3RNADelay*SOCS3nRNA3
   d/dt SOCS3nRNA4 = SOCS3RNADelay*SOCS3nRNA3 - SOCS3RNADelay*SOCS3nRNA4
   d/dt SOCS3nRNA5 = SOCS3RNADelay*SOCS3nRNA4 - SOCS3RNADelay*SOCS3nRNA5
   d/dt SOCS3RNA = -SOCS3RNA*SOCS3RNATurn + 11*SOCS3RNADelay*SOCS3nRNA5/16
   d/dt SOCS3 = -SOCS3*SOCS3Turn + SOCS3Eqc*SOCS3EqcOE*SOCS3Turn*SOCS3oe + SOCS3Eqc*SOCS3RNA*SOCS3Turn

Observables
-----------

.. code-block:: text

   [model1_data2]
   observable_CIS_abs = CIS
   observable_pSTAT5B_rel = offset_pSTAT5_conc + 100*pSTAT5/(STAT5 + pSTAT5)
   observable_SHP1_abs = SHP1 + SHP1Act
   observable_SOCS3_abs = SOCS3
   observable_STAT5_abs = STAT5

   [model1_data1]
   observable_CIS_au = CIS*scale_CIS_long/CISEqc + offset_CIS_long
   observable_pEpoR_au = offset_pEpoR_long + scale_pEpoR_long*(16*p12EpoRpJAK2 + 16*p1EpoRpJAK2 + 16*p2EpoRpJAK2)/init_EpoRJAK2
   observable_pJAK2_au = offset_pJAK2_long + scale_pJAK2_long*(2*EpoRpJAK2 + 2*p12EpoRpJAK2 + 2*p1EpoRpJAK2 + 2*p2EpoRpJAK2)/init_EpoRJAK2
   observable_pSTAT5_au = offset_pSTAT5_long + pSTAT5*scale_pSTAT5_long/init_STAT5
   observable_SOCS3_au = SOCS3*scale_SOCS3_long/SOCS3Eqc + offset_SOCS3_long
   observable_tSTAT5_au = scale_tSTAT5_long*(STAT5 + pSTAT5)/init_STAT5

   [model1_data11, model1_data12]
   observable_CIS_au = CIS*scale_CIS_socs3oe/CISEqc + offset_CIS_socs3oe
   observable_pEpoR_au = offset_pEpoR_socs3oe + scale_pEpoR_socs3oe*(16*p12EpoRpJAK2 + 16*p1EpoRpJAK2 + 16*p2EpoRpJAK2)/init_EpoRJAK2
   observable_pJAK2_au = offset_pJAK2_socs3oe + scale_pJAK2_socs3oe*(2*EpoRpJAK2 + 2*p12EpoRpJAK2 + 2*p1EpoRpJAK2 + 2*p2EpoRpJAK2)/init_EpoRJAK2
   observable_pSTAT5_au = offset_pSTAT5_socs3oe + pSTAT5*scale_pSTAT5_socs3oe/init_STAT5
   observable_SOCS3_au = SOCS3*scale_SOCS3_socs3oe/SOCS3Eqc + offset_SOCS3_socs3oe

   [model1_data13, model1_data14]
   observable_CIS_au = CIS*scale_CIS_shp1oe/CISEqc + offset_CIS_shp1oe
   observable_pEpoR_au = offset_pEpoR_shp1oe + scale_pEpoR_shp1oe*(16*p12EpoRpJAK2 + 16*p1EpoRpJAK2 + 16*p2EpoRpJAK2)/init_EpoRJAK2
   observable_pJAK2_au = offset_pJAK2_shp1oe + scale_pJAK2_shp1oe*(2*EpoRpJAK2 + 2*p12EpoRpJAK2 + 2*p1EpoRpJAK2 + 2*p2EpoRpJAK2)/init_EpoRJAK2
   observable_pSTAT5_au = offset_pSTAT5_shp1oe + pSTAT5*scale_pSTAT5_shp1oe/init_STAT5
   observable_tSHP1_au = scale_SHP1_shp1oe*(SHP1 + SHP1Act)/init_SHP1
   observable_tSTAT5_au = scale_tSTAT5_shp1oe*(STAT5 + pSTAT5)/init_STAT5

   [model1_data4, model1_data5]
   observable_CIS_au = CIS*scale_CIS_actd/CISEqc + offset_CIS_actd
   observable_pEpoR_au = offset_pEpoR_actd + scale_pEpoR_actd*(16*p12EpoRpJAK2 + 16*p1EpoRpJAK2 + 16*p2EpoRpJAK2)/init_EpoRJAK2
   observable_pJAK2_au = offset_pJAK2_actd + scale_pJAK2_actd*(2*EpoRpJAK2 + 2*p12EpoRpJAK2 + 2*p1EpoRpJAK2 + 2*p2EpoRpJAK2)/init_EpoRJAK2
   observable_pSTAT5_au = offset_pSTAT5_actd + pSTAT5*scale_pSTAT5_actd/init_STAT5
   observable_tSTAT5_au = scale_tSTAT5_actd*(STAT5 + pSTAT5)/init_STAT5

   [model1_data7, model1_data8]
   observable_CIS_au = CIS*scale_CIS_cisoe/CISEqc + offset_CIS_cisoe
   observable_pEpoR_au = offset_pEpoR_cisoe + scale_pEpoR_cisoe*(16*p12EpoRpJAK2 + 16*p1EpoRpJAK2 + 16*p2EpoRpJAK2)/init_EpoRJAK2
   observable_pJAK2_au = offset_pJAK2_cisoe + scale_pJAK2_cisoe*(2*EpoRpJAK2 + 2*p12EpoRpJAK2 + 2*p1EpoRpJAK2 + 2*p2EpoRpJAK2)/init_EpoRJAK2
   observable_pSTAT5_au = offset_pSTAT5_cisoe + pSTAT5*scale_pSTAT5_cisoe/init_STAT5
   observable_SOCS3_au = SOCS3*scale_SOCS3_cisoe/SOCS3Eqc + offset_SOCS3_cisoe

   [model1_data38, model1_data39, model1_data40, model1_data41, model1_data42]
   observable_CIS_au1 = CIS*scale1_CIS_dr90/CISEqc
   observable_CIS_au2 = CIS*scale2_CIS_dr90/CISEqc

   [model1_data3]
   observable_CISRNA_foldA = CISRNA*scale_CISRNA_foldA + 1
   observable_CISRNA_foldB = CISRNA*scale_CISRNA_foldB + 1
   observable_CISRNA_foldC = CISRNA*scale_CISRNA_foldC + 1
   observable_SOCS3RNA_foldA = SOCS3RNA*scale_SOCS3RNA_foldA + 1
   observable_SOCS3RNA_foldB = SOCS3RNA*scale_SOCS3RNA_foldB + 1
   observable_SOCS3RNA_foldC = SOCS3RNA*scale_SOCS3RNA_foldC + 1

   [model1_data10, model1_data9]
   observable_pEpoR_au = offset_pEpoR_cisoe_pepor + scale_pEpoR_cisoe_pepor*(16*p12EpoRpJAK2 + 16*p1EpoRpJAK2 + 16*p2EpoRpJAK2)/init_EpoRJAK2

   [model1_data15, model1_data16, model1_data17, model1_data18, model1_data19]
   observable_pEpoR_au = offset_pEpoR_dr7 + scale_pEpoR_dr7*(16*p12EpoRpJAK2 + 16*p1EpoRpJAK2 + 16*p2EpoRpJAK2)/init_EpoRJAK2
   observable_pJAK2_au = offset_pJAK2_dr7 + scale_pJAK2_dr7*(2*EpoRpJAK2 + 2*p12EpoRpJAK2 + 2*p1EpoRpJAK2 + 2*p2EpoRpJAK2)/init_EpoRJAK2

   [model1_data20, model1_data21, model1_data22, model1_data23, model1_data24, model1_data25]
   observable_pEpoR_au = offset_pEpoR_dr30 + scale_pEpoR_dr30*(16*p12EpoRpJAK2 + 16*p1EpoRpJAK2 + 16*p2EpoRpJAK2)/init_EpoRJAK2
   observable_pJAK2_au = offset_pJAK2_dr30 + scale_pJAK2_dr30*(2*EpoRpJAK2 + 2*p12EpoRpJAK2 + 2*p1EpoRpJAK2 + 2*p2EpoRpJAK2)/init_EpoRJAK2

   [model1_data6]
   observable_pEpoR_au = offset_pEpoR_fine + scale_pEpoR_fine*(16*p12EpoRpJAK2 + 16*p1EpoRpJAK2 + 16*p2EpoRpJAK2)/init_EpoRJAK2
   observable_pJAK2_au = offset_pJAK2_fine + scale_pJAK2_fine*(2*EpoRpJAK2 + 2*p12EpoRpJAK2 + 2*p1EpoRpJAK2 + 2*p2EpoRpJAK2)/init_EpoRJAK2

   [model1_data26, model1_data27, model1_data30, model1_data31, model1_data32, model1_data33]
   observable_pSTAT5_au = pSTAT5*scale_pSTAT5_dr10/init_STAT5

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   EpoRJAK2 = init_EpoRJAK2
   EpoRpJAK2 = 0
   p1EpoRpJAK2 = 0
   p2EpoRpJAK2 = 0
   p12EpoRpJAK2 = 0
   SHP1Act = 0
   STAT5 = init_STAT5
   pSTAT5 = 0
   npSTAT5 = 0
   CISnRNA1 = 0
   CISnRNA2 = 0
   CISnRNA3 = 0
   CISnRNA4 = 0
   CISnRNA5 = 0
   CISRNA = 0
   SOCS3nRNA1 = 0
   SOCS3nRNA2 = 0
   SOCS3nRNA3 = 0
   SOCS3nRNA4 = 0
   SOCS3nRNA5 = 0
   SOCS3RNA = 0

   [model1_data2, model1_data1, model1_data11, model1_data13, model1_data4, model1_data7, model1_data38, model1_data3, model1_data21, model1_data9, model1_data26]
   Epo = 1/8000000
   ActD = 1
   CISoe = 0
   SOCS3oe = 0
   EpoRJAK2_CIS = 0
   SHP1 = init_SHP1
   CIS = 0
   SOCS3 = 0

   [model1_data12]
   Epo = 1/8000000
   ActD = 1
   CISoe = 0
   SOCS3oe = 1
   EpoRJAK2_CIS = 0
   SHP1 = init_SHP1
   CIS = 0
   SOCS3 = SOCS3Eqc*SOCS3EqcOE

   [model1_data14]
   Epo = 1/8000000
   ActD = 1
   CISoe = 0
   SOCS3oe = 0
   EpoRJAK2_CIS = 0
   SHP1 = init_SHP1*(SHP1ProOE + 1)
   CIS = 0
   SOCS3 = 0

   [model1_data5]
   Epo = 1/8000000
   ActD = 0
   CISoe = 0
   SOCS3oe = 0
   EpoRJAK2_CIS = 0
   SHP1 = init_SHP1
   CIS = 0
   SOCS3 = 0

   [model1_data8, model1_data10]
   Epo = 1/8000000
   ActD = 1
   CISoe = 1
   SOCS3oe = 0
   EpoRJAK2_CIS = 1
   SHP1 = init_SHP1
   CIS = CISEqc*CISEqcOE
   SOCS3 = 0

   [model1_data39, model1_data16, model1_data22, model1_data30]
   Epo = 1/400000
   ActD = 1
   CISoe = 0
   SOCS3oe = 0
   EpoRJAK2_CIS = 0
   SHP1 = init_SHP1
   CIS = 0
   SOCS3 = 0

   [model1_data40, model1_data17, model1_data23, model1_data31]
   Epo = 1/4000000
   ActD = 1
   CISoe = 0
   SOCS3oe = 0
   EpoRJAK2_CIS = 0
   SHP1 = init_SHP1
   CIS = 0
   SOCS3 = 0

   [model1_data41, model1_data18, model1_data24, model1_data32]
   Epo = 1/40000000
   ActD = 1
   CISoe = 0
   SOCS3oe = 0
   EpoRJAK2_CIS = 0
   SHP1 = init_SHP1
   CIS = 0
   SOCS3 = 0

   [model1_data42, model1_data19, model1_data25, model1_data33]
   Epo = 1/400000000
   ActD = 1
   CISoe = 0
   SOCS3oe = 0
   EpoRJAK2_CIS = 0
   SHP1 = init_SHP1
   CIS = 0
   SOCS3 = 0

   [model1_data15]
   Epo = 1/40000
   ActD = 1
   CISoe = 0
   SOCS3oe = 0
   EpoRJAK2_CIS = 0
   SHP1 = init_SHP1
   CIS = 0
   SOCS3 = 0

   [model1_data20, model1_data6]
   Epo = 1/800000
   ActD = 1
   CISoe = 0
   SOCS3oe = 0
   EpoRJAK2_CIS = 0
   SHP1 = init_SHP1
   CIS = 0
   SOCS3 = 0

   [model1_data27]
   Epo = 1/80000000
   ActD = 1
   CISoe = 0
   SOCS3oe = 0
   EpoRJAK2_CIS = 0
   SHP1 = init_SHP1
   CIS = 0
   SOCS3 = 0

Conditions
----------

.. code-block:: text

   model1_data2
   model1_data1
   model1_data11
   model1_data12
   model1_data13
   model1_data14
   model1_data4
   model1_data5
   model1_data7
   model1_data8
   model1_data38
   model1_data39
   model1_data40
   model1_data41
   model1_data42
   model1_data3
   model1_data10
   model1_data15
   model1_data16
   model1_data17
   model1_data18
   model1_data19
   model1_data20
   model1_data21
   model1_data22
   model1_data23
   model1_data24
   model1_data25
   model1_data6
   model1_data9
   model1_data26
   model1_data27
   model1_data30
   model1_data31
   model1_data32
   model1_data33
