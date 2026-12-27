:orphan:

Raia_CancerResearch2011
=======================

:doc:`Benchmark <../../benchmark>`, PEtab, as published

Reaction network model of IL-13-induced JAK2/STAT5 signaling in the primary mediastinal B-cell
lymphoma cell line MedB-1.

The problem is `Raia_CancerResearch2011 <https://github.com/Benchmarking-Initiative/Benchmark-Models-PEtab/tree/master/problems/Raia_CancerResearch2011>`__ of the PEtab benchmark collection,
unchanged.

:download:`PEtab problem <../files/original_Raia_CancerResearch2011.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("original_Raia_CancerResearch2011/problem.yaml")
   res = si.detect(m, reconstruct=True)
   print(res)
   if not res.identifiable:
       print(res.reduce())

Result
------

.. code-block:: text

   Result:  rank 21 / 23  |  2 non-identifiable directions

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(SOCS3_accumulation)   :  + SOCS3_accumulation
         ξ(SOCS3mRNA_production) :  + SOCS3mRNA_production
         ξ(scaling_SOCS3mRNA)    :  - scaling_SOCS3mRNA

     X₂  (exact)
         ξ(CD274mRNA_production) :  + CD274mRNA_production
         ξ(scaling_CD274mRNA)    :  - scaling_CD274mRNA

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 2 of 2 directions.

   Trafo (non-identity entries)
     CD274mRNA_production = 1
     SOCS3_accumulation   = 1

   Sections:
     {X₁}  SOCS3_accumulation = 1
     {X₂}  CD274mRNA_production = 1
     summary(detailed=True) explains each section.

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt Rec = -453*Kon_IL13Rec*Rec*il13_level/200 - Rec*Rec_intern + Rec_i*Rec_recycle
   d/dt Rec_i = Rec*Rec_intern - Rec_i*Rec_recycle
   d/dt IL13_Rec = -IL13_Rec*Rec_phosphorylation*pJAK2 + 453*Kon_IL13Rec*Rec*il13_level/200
   d/dt p_IL13_Rec = IL13_Rec*Rec_phosphorylation*pJAK2 - pRec_intern*p_IL13_Rec
   d/dt p_IL13_Rec_i = -pRec_degradation*p_IL13_Rec_i + pRec_intern*p_IL13_Rec
   d/dt JAK2 = -IL13_Rec*JAK2*JAK2_phosphorylation/(JAK2_p_inhibition*SOCS3 + 1) - JAK2*JAK2_phosphorylation*p_IL13_Rec/(JAK2_p_inhibition*SOCS3 + 1) + 91*pJAK2*pJAK2_dephosphorylation
   d/dt pJAK2 = IL13_Rec*JAK2*JAK2_phosphorylation/(JAK2_p_inhibition*SOCS3 + 1) + JAK2*JAK2_phosphorylation*p_IL13_Rec/(JAK2_p_inhibition*SOCS3 + 1) - 91*pJAK2*pJAK2_dephosphorylation
   d/dt STAT5 = -STAT5*STAT5_phosphorylation*pJAK2 + 91*pSTAT5*pSTAT5_dephosphorylation
   d/dt pSTAT5 = STAT5*STAT5_phosphorylation*pJAK2 - 91*pSTAT5*pSTAT5_dephosphorylation
   d/dt SOCS3mRNA = SOCS3mRNA_production*pSTAT5
   d/dt DecoyR = -453*DecoyR*DecoyR_binding*il13_level/200
   d/dt IL13_DecoyR = 453*DecoyR*DecoyR_binding*il13_level/200
   d/dt SOCS3 = -SOCS3*SOCS3_degradation + SOCS3_translation*SOCS3mRNA/(SOCS3_accumulation + SOCS3mRNA)
   d/dt CD274mRNA = CD274mRNA_production*pSTAT5

Observables
-----------

.. code-block:: text

   observable_IL13_cell = scaling_IL13_cell*(IL13_DecoyR + IL13_Rec + p_IL13_Rec + p_IL13_Rec_i)

   [model1_data1]
   observable_RecSurf = IL13_Rec + Rec + p_IL13_Rec
   observable_SOCS3mRNA = SOCS3mRNA*scaling_SOCS3mRNA
   observable_CD274mRNA = CD274mRNA*scaling_CD274mRNA
   observable_SOCS3 = SOCS3

   [model1_data2]
   observable_pIL4Ra = scaling_pIL4Ra*(p_IL13_Rec + p_IL13_Rec_i)
   observable_pJAK2 = pJAK2*scaling_pJAK2
   observable_SOCS3mRNA = SOCS3mRNA*scaling_SOCS3mRNA
   observable_CD274mRNA = CD274mRNA*scaling_CD274mRNA
   observable_SOCS3 = SOCS3
   observable_pSTAT5 = pSTAT5

   [model1_data3]
   observable_RecSurf = IL13_Rec + Rec + p_IL13_Rec
   observable_pIL4Ra = scaling_pIL4Ra*(p_IL13_Rec + p_IL13_Rec_i)
   observable_pJAK2 = pJAK2*scaling_pJAK2
   observable_pSTAT5 = pSTAT5

   [model1_data4]
   observable_RecSurf = IL13_Rec + Rec + p_IL13_Rec
   observable_SOCS3 = SOCS3

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   Rec = 13/10
   Rec_i = init_Rec_i
   IL13_Rec = 0
   p_IL13_Rec = 0
   p_IL13_Rec_i = 0
   JAK2 = 14/5
   pJAK2 = 0
   STAT5 = 165
   pSTAT5 = 0
   SOCS3mRNA = 0
   DecoyR = 17/50
   IL13_DecoyR = 0
   SOCS3 = 0
   CD274mRNA = 0

   [model1_data1]
   il13_level = 0

   [model1_data2]
   il13_level = 20

   [model1_data3]
   il13_level = 4

   [model1_data4]
   il13_level = 80

Conditions
----------

.. code-block:: text

   model1_data1
   model1_data2
   model1_data3
   model1_data4
