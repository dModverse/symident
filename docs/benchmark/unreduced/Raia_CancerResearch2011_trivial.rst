:orphan:

Raia_CancerResearch2011_trivial
===============================

:doc:`Benchmark <../../benchmark>`, PEtab, before reduction

Reaction network model of IL-13-induced JAK2/STAT5 signaling in the primary mediastinal B-cell
lymphoma cell line MedB-1.

:download:`PEtab problem <../files/unreduced_Raia_CancerResearch2011_trivial.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("unreduced_Raia_CancerResearch2011_trivial/Raia_CancerResearch2011_trivial.yaml")
   res = si.detect(m, reconstruct=True)
   print(res)
   if not res.identifiable:
       print(res.reduce())

Changes to the published model
------------------------------

None: the parameters are those of the published model.

Result
------

.. code-block:: text

   Result:  rank 21 / 23  |  2 non-identifiable directions

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(SOCS3_accumulation)   :  + SOCS3_accumulation
         ξ(SOCS3mRNA_production) :  + SOCS3mRNA_production
         ξ(scale_SOCS3mRNA_obs)  :  - scale_SOCS3mRNA_obs

     X₂  (exact)
         ξ(CD274mRNA_production) :  + CD274mRNA_production
         ξ(scale_CD274mRNA_obs)  :  - scale_CD274mRNA_obs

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
   d/dt IL13_Rec = -IL13_Rec*Rec_phosphorylation*pJAK2 + 453*Kon_IL13Rec*Rec*il13_level/200
   d/dt Rec_i = Rec*Rec_intern - Rec_i*Rec_recycle
   d/dt p_IL13_Rec = IL13_Rec*Rec_phosphorylation*pJAK2 - pRec_intern*p_IL13_Rec
   d/dt JAK2 = -IL13_Rec*JAK2*JAK2_phosphorylation/(JAK2_p_inhibition*SOCS3 + 1) - JAK2*JAK2_phosphorylation*p_IL13_Rec/(JAK2_p_inhibition*SOCS3 + 1) + 91*pJAK2*pJAK2_dephosphorylation
   d/dt pJAK2 = IL13_Rec*JAK2*JAK2_phosphorylation/(JAK2_p_inhibition*SOCS3 + 1) + JAK2*JAK2_phosphorylation*p_IL13_Rec/(JAK2_p_inhibition*SOCS3 + 1) - 91*pJAK2*pJAK2_dephosphorylation
   d/dt p_IL13_Rec_i = -pRec_degradation*p_IL13_Rec_i + pRec_intern*p_IL13_Rec
   d/dt STAT5 = -STAT5*STAT5_phosphorylation*pJAK2 + 91*pSTAT5*pSTAT5_dephosphorylation
   d/dt pSTAT5 = STAT5*STAT5_phosphorylation*pJAK2 - 91*pSTAT5*pSTAT5_dephosphorylation
   d/dt DecoyR = -453*DecoyR*DecoyR_binding*il13_level/200
   d/dt IL13_DecoyR = 453*DecoyR*DecoyR_binding*il13_level/200
   d/dt SOCS3mRNA = SOCS3mRNA_production*pSTAT5
   d/dt SOCS3 = -SOCS3*SOCS3_degradation + SOCS3_translation*SOCS3mRNA/(SOCS3_accumulation + SOCS3mRNA)
   d/dt CD274mRNA = CD274mRNA_production*pSTAT5

Observables
-----------

.. code-block:: text

   IL13_cell_obs = scale_IL13_cell_obs*(IL13_DecoyR + IL13_Rec + p_IL13_Rec + p_IL13_Rec_i)

   [IL13_0]
   RecSurf_obs = IL13_Rec + Rec + p_IL13_Rec
   SOCS3mRNA_obs = SOCS3mRNA*scale_SOCS3mRNA_obs
   CD274mRNA_obs = CD274mRNA*scale_CD274mRNA_obs
   SOCS3_obs = SOCS3

   [IL13_20]
   pIL4Ra_obs = scale_pIL4Ra_obs*(p_IL13_Rec + p_IL13_Rec_i)
   pJAK2_obs = pJAK2*scale_pJAK2_obs
   SOCS3mRNA_obs = SOCS3mRNA*scale_SOCS3mRNA_obs
   CD274mRNA_obs = CD274mRNA*scale_CD274mRNA_obs
   SOCS3_obs = SOCS3
   pSTAT5_obs = pSTAT5

   [IL13_4]
   RecSurf_obs = IL13_Rec + Rec + p_IL13_Rec
   pIL4Ra_obs = scale_pIL4Ra_obs*(p_IL13_Rec + p_IL13_Rec_i)
   pJAK2_obs = pJAK2*scale_pJAK2_obs
   pSTAT5_obs = pSTAT5

   [IL13_80]
   RecSurf_obs = IL13_Rec + Rec + p_IL13_Rec
   SOCS3_obs = SOCS3

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   Rec = 13/10
   IL13_Rec = 0
   Rec_i = init_Rec_i
   p_IL13_Rec = 0
   JAK2 = 14/5
   pJAK2 = 0
   p_IL13_Rec_i = 0
   STAT5 = 165
   pSTAT5 = 0
   DecoyR = 17/50
   IL13_DecoyR = 0
   SOCS3mRNA = 0
   SOCS3 = 0
   CD274mRNA = 0

   [IL13_0]
   il13_level = 0

   [IL13_20]
   il13_level = 20

   [IL13_4]
   il13_level = 4

   [IL13_80]
   il13_level = 80

Conditions
----------

.. code-block:: text

   IL13_0
   IL13_20
   IL13_4
   IL13_80
