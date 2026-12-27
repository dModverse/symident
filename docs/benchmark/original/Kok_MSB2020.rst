:orphan:

Kok_MSB2020
===========

:doc:`Benchmark <../../benchmark>`, PEtab, as published

The problem is not part of the PEtab benchmark collection. It is the published dMod model with the published parameter transformation, exported to PEtab.

:download:`PEtab problem <../files/original_Kok_MSB2020.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("original_Kok_MSB2020/Kok_MSB2020.yaml")
   res = si.detect(m, reconstruct=True)
   print(res)
   if not res.identifiable:
       print(res.reduce())

The download does not contain the measured values: placeholders stand in for them, which the
structural analysis does not read.

Result
------

.. code-block:: text

   Result:  structurally locally identifiable (rank 85 / 85)

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt Rec = -BindIFN*IFN*Rec/(SOCS3*(SOCS1*kinhBySOCS + 1)*(USP18*kinhByUSP18 + 1)) - Rec*SOCS1*degRecBySOCS - Rec*degRec + prodRec
   d/dt IFN = -BindIFN*IFN*Rec/(SOCS3*(SOCS1*kinhBySOCS + 1)*(USP18*kinhByUSP18 + 1))
   d/dt aRecIFN = BindIFN*IFN*Rec/(SOCS3*(SOCS1*kinhBySOCS + 1)*(USP18*kinhByUSP18 + 1)) - SOCS1*USP18*aRecIFN*degBySOCSandUSP18 - SOCS1*aRecIFN*degaRecIFNBySOCS - USP18*aRecIFN*degByUSP18 - aRecIFN*degaRecIFN
   d/dt STAT1c = -ComplFormSTAT1STAT2c*STAT1c*STAT2c*aRecIFN - 2*ComplFormSTAT1dimc*STAT1c^2*aRecIFN + STAT1_LC_3*delaySTAT1 - STAT1c*TrLocSTAT1c - STAT1c*degSTAT1 + STAT1n*TrLocSTAT1n
   d/dt STAT2c = -ComplFormSTAT1STAT2c*STAT1c*STAT2c*aRecIFN + STAT2_LC_5*delaySTAT2 - STAT2c*TrLocSTAT2c - STAT2c*degSTAT2 + STAT2n*TrLocSTAT2n
   d/dt pSTAT1pSTAT2c = -BindIRF9c*IRF9c*pSTAT1pSTAT2c + ComplFormSTAT1STAT2c*STAT1c*STAT2c*aRecIFN - TrLocSTAT1STAT2c*pSTAT1pSTAT2c
   d/dt pSTAT1pSTAT2n = TrLocSTAT1STAT2c*pSTAT1pSTAT2c - decaySTAT1STAT2n*pSTAT1pSTAT2n
   d/dt STAT1n = ISGF3n*decayISGF3n + STAT1c*TrLocSTAT1c - STAT1n*TrLocSTAT1n + decaySTAT1STAT2n*pSTAT1pSTAT2n + 2*decaySTAT1dimn*pSTAT1dimn
   d/dt STAT2n = ISGF3n*decayISGF3n + STAT2c*TrLocSTAT2c - STAT2n*TrLocSTAT2n + decaySTAT1STAT2n*pSTAT1pSTAT2n
   d/dt IRF9c = -BindIRF9c*IRF9c*pSTAT1pSTAT2c + IRF9_LC_2*delayIRF9 - IRF9c*degIRF9 - 298095798704173*IRF9c/1000000000000 + 298095798704173*IRF9n/100000000000
   d/dt ISGF3c = BindIRF9c*IRF9c*pSTAT1pSTAT2c - ISGF3c*TrLocISGF3c
   d/dt ISGF3n = ISGF3c*TrLocISGF3c - ISGF3n*decayISGF3n
   d/dt IRF9n = 298095798704173*IRF9c/1000000000000 - 298095798704173*IRF9n/100000000000 + ISGF3n*decayISGF3n
   d/dt pSTAT1dimc = ComplFormSTAT1dimc*STAT1c^2*aRecIFN - TrLocSTAT1dimc*pSTAT1dimc
   d/dt pSTAT1dimn = TrLocSTAT1dimc*pSTAT1dimc - decaySTAT1dimn*pSTAT1dimn
   d/dt OccISREbs = ISGF3n*genOccISREbsByISGF3n - OccISREbs*hlOccISREbs + genOccISREbsBySTAT1STAT2n*pSTAT1pSTAT2n
   d/dt OccGASbs = -OccGASbs*hlOccGASbs + genOccGASbsBySTAT1dimn*pSTAT1dimn
   d/dt STAT1mRNA = OccISREbs*synthSTAT1mRNA/(OccISREbs + kmSTAT1) - STAT1mRNA*hlSTAT1mRNA + synthSTAT1mRNAbasal
   d/dt STAT2mRNA = OccISREbs*synthSTAT2mRNA - STAT2mRNA*hlSTAT2mRNA + synthSTAT2mRNAbasal
   d/dt IRF9mRNA = -IRF9mRNA*hlIRF9mRNA + OccISREbs*synthIRF9mRNA/(OccISREbs + kmIRF9) + synthIRF9mRNAbasal
   d/dt USP18mRNA = OccISREbs*synthUSP18mRNA - USP18mRNA*hlUSP18mRNA + synthUSP18mRNAbasal
   d/dt SOCS1mRNA = OccISREbs*synthSOCS1mRNA - SOCS1mRNA*hlSOCS1mRNA*(IRF2 + 1) + synthSOCS1mRNAbasal
   d/dt SOCS3mRNA = OccGASbs*synthSOCS3mRNA - SOCS3mRNA*hlSOCS3mRNA + synthSOCS3mRNAbasal
   d/dt IRF2mRNA = -IRF2mRNA*delayIRF2 + OccISREbs*synthIRF2mRNA + synthIRF2mRNAbasal
   d/dt IRF2 = -IRF2*degIRF2 + IRF2mRNA*delayIRF2
   d/dt STAT1_LC_1 = -STAT1_LC_1*delaySTAT1 + STAT1mRNA*synthSTAT1/(STAT1mRNA + kmsynthSTAT1)
   d/dt STAT1_LC_2 = STAT1_LC_1*delaySTAT1 - STAT1_LC_2*delaySTAT1
   d/dt STAT1_LC_3 = STAT1_LC_2*delaySTAT1 - STAT1_LC_3*delaySTAT1
   d/dt STAT2_LC_1 = -STAT2_LC_1*delaySTAT2 + STAT2mRNA*synthSTAT2
   d/dt STAT2_LC_2 = STAT2_LC_1*delaySTAT2 - STAT2_LC_2*delaySTAT2
   d/dt STAT2_LC_3 = STAT2_LC_2*delaySTAT2 - STAT2_LC_3*delaySTAT2
   d/dt STAT2_LC_4 = STAT2_LC_3*delaySTAT2 - STAT2_LC_4*delaySTAT2
   d/dt STAT2_LC_5 = STAT2_LC_4*delaySTAT2 - STAT2_LC_5*delaySTAT2
   d/dt IRF9_LC_1 = -IRF9_LC_1*delayIRF9 + IRF9mRNA*synthIRF9
   d/dt IRF9_LC_2 = IRF9_LC_1*delayIRF9 - IRF9_LC_2*delayIRF9
   d/dt USP18_LC_1 = -USP18_LC_1*delayUSP18 + USP18mRNA*synthUSP18
   d/dt USP18_LC_2 = USP18_LC_1*delayUSP18 - USP18_LC_2*delayUSP18
   d/dt USP18 = -USP18*degUSP18 + USP18_LC_2*delayUSP18
   d/dt SOCS1_LC_1 = -SOCS1_LC_1*delaySOCS1 + SOCS1mRNA*synthSOCS1
   d/dt SOCS1 = -SOCS1*degSOCS1 + SOCS1_LC_1*delaySOCS1
   d/dt SOCS3 = -SOCS3*degSOCS3 + SOCS3mRNA*synthSOCS3

Observables
-----------

.. code-block:: text

   IRF9_Cyt = log(scale_IRF9_Cyt_outer*(IRF9c + ISGF3c)/(500*totIRF9 + 500))
   pSTAT1_Cyt = log(off_pSTAT1_Cyt + scale_pSTAT1_Cyt_outer*(ISGF3c + 2*pSTAT1dimc + pSTAT1pSTAT2c)/(500*totIRF9 + 500))
   pSTAT2_Cyt = log(off_pSTAT2_Cyt + scale_pSTAT2_Cyt_outer*(ISGF3c + pSTAT1pSTAT2c)/(500*totIRF9 + 500))
   tSTAT1_Cyt = log(off_tSTAT1_Cyt + scale_tSTAT1_Cyt_outer*(ISGF3c + STAT1c + 2*pSTAT1dimc + pSTAT1pSTAT2c)/(400000*totSTAT1))
   tSTAT2_Cyt = log(off_tSTAT2_Cyt + scale_tSTAT2_Cyt_outer*(ISGF3c + STAT2c + pSTAT1pSTAT2c)/(25000*totSTAT2 + 25000))
   USP18_Cyt = log(USP18*scale_USP18)

   [USP18oe_0_5000, WT_1_0, WT_1_5000, WT_3_0, WT_3_5000, WT_100_5000, WT_500_0, WT_500_5000, WT_1000_0, WT_1000_5000, WT_5000_10000, WT_10000_0]
   IRF9_Nuc = log(scale_IRF9_Nuc_outer*(IRF9n + ISGF3n)/(500*totIRF9 + 500))
   pSTAT1_Nuc = log(off_pSTAT1_Nuc + scale_pSTAT1_Nuc_outer*(ISGF3n + 2*pSTAT1dimn + pSTAT1pSTAT2n)/(500*totIRF9 + 500))
   pSTAT2_Nuc = log(off_pSTAT2_Nuc + scale_pSTAT2_Nuc_outer*(ISGF3n + pSTAT1pSTAT2n)/(500*totIRF9 + 500))
   tSTAT1_Nuc = log(scale_tSTAT1_Nuc_outer*(ISGF3n + STAT1n + 2*pSTAT1dimn + pSTAT1pSTAT2n)/(400000*totSTAT1))
   tSTAT2_Nuc = log(scale_tSTAT2_Nuc_outer*(ISGF3n + STAT2n + pSTAT1pSTAT2n)/(25000*totSTAT2 + 25000))

   [USP18kd_5000_0, USP18kd_5000_5000, WT_10_5000, WT_5000_5000]
   IRF2_mRNA = log(IRF2mRNA)
   IRF9_mRNA = log(IRF9mRNA)
   IRF9_Nuc = log(scale_IRF9_Nuc_outer*(IRF9n + ISGF3n)/(500*totIRF9 + 500))
   pSTAT1_Nuc = log(off_pSTAT1_Nuc + scale_pSTAT1_Nuc_outer*(ISGF3n + 2*pSTAT1dimn + pSTAT1pSTAT2n)/(500*totIRF9 + 500))
   pSTAT2_Nuc = log(off_pSTAT2_Nuc + scale_pSTAT2_Nuc_outer*(ISGF3n + pSTAT1pSTAT2n)/(500*totIRF9 + 500))
   SOCS1_mRNA = log(SOCS1mRNA)
   SOCS3_mRNA = log(SOCS3mRNA)
   STAT1_mRNA = log(STAT1mRNA)
   STAT2_mRNA = log(STAT2mRNA)
   tSTAT1_Nuc = log(scale_tSTAT1_Nuc_outer*(ISGF3n + STAT1n + 2*pSTAT1dimn + pSTAT1pSTAT2n)/(400000*totSTAT1))
   tSTAT2_Nuc = log(scale_tSTAT2_Nuc_outer*(ISGF3n + STAT2n + pSTAT1pSTAT2n)/(25000*totSTAT2 + 25000))
   USP18_mRNA = log(USP18mRNA)

   [WT_0_0, WT_10_0, WT_5000_0]
   IRF2_mRNA = log(IRF2mRNA)
   IRF9_mRNA = log(IRF9mRNA)
   IRF9_Nuc = log(scale_IRF9_Nuc_outer*(IRF9n + ISGF3n)/(500*totIRF9 + 500))
   mc_IRF9 = IRF9c + IRF9n + ISGF3c + ISGF3n
   mc_STAT1 = ISGF3c + ISGF3n + STAT1c + STAT1n + 2*pSTAT1dimc + 2*pSTAT1dimn + pSTAT1pSTAT2c + pSTAT1pSTAT2n
   mc_STAT2 = ISGF3c + ISGF3n + STAT2c + STAT2n + pSTAT1pSTAT2c + pSTAT1pSTAT2n
   mc_USP18 = USP18
   pSTAT1_Nuc = log(off_pSTAT1_Nuc + scale_pSTAT1_Nuc_outer*(ISGF3n + 2*pSTAT1dimn + pSTAT1pSTAT2n)/(500*totIRF9 + 500))
   pSTAT2_Nuc = log(off_pSTAT2_Nuc + scale_pSTAT2_Nuc_outer*(ISGF3n + pSTAT1pSTAT2n)/(500*totIRF9 + 500))
   SOCS1_mRNA = log(SOCS1mRNA)
   SOCS3_mRNA = log(SOCS3mRNA)
   STAT1_mRNA = log(STAT1mRNA)
   STAT2_mRNA = log(STAT2mRNA)
   tSTAT1_Nuc = log(scale_tSTAT1_Nuc_outer*(ISGF3n + STAT1n + 2*pSTAT1dimn + pSTAT1pSTAT2n)/(400000*totSTAT1))
   tSTAT2_Nuc = log(scale_tSTAT2_Nuc_outer*(ISGF3n + STAT2n + pSTAT1pSTAT2n)/(25000*totSTAT2 + 25000))
   USP18_mRNA = log(USP18mRNA)

   [WT_30_0]
   IRF9_mRNA = log(IRF9mRNA)
   IRF9_Nuc = log(scale_IRF9_Nuc_outer*(IRF9n + ISGF3n)/(500*totIRF9 + 500))
   pSTAT1_Nuc = log(off_pSTAT1_Nuc + scale_pSTAT1_Nuc_outer*(ISGF3n + 2*pSTAT1dimn + pSTAT1pSTAT2n)/(500*totIRF9 + 500))
   pSTAT2_Nuc = log(off_pSTAT2_Nuc + scale_pSTAT2_Nuc_outer*(ISGF3n + pSTAT1pSTAT2n)/(500*totIRF9 + 500))
   SOCS1_mRNA = log(SOCS1mRNA)
   SOCS3_mRNA = log(SOCS3mRNA)
   STAT1_mRNA = log(STAT1mRNA)
   STAT2_mRNA = log(STAT2mRNA)
   tSTAT1_Nuc = log(scale_tSTAT1_Nuc_outer*(ISGF3n + STAT1n + 2*pSTAT1dimn + pSTAT1pSTAT2n)/(400000*totSTAT1))
   tSTAT2_Nuc = log(scale_tSTAT2_Nuc_outer*(ISGF3n + STAT2n + pSTAT1pSTAT2n)/(25000*totSTAT2 + 25000))
   USP18_mRNA = log(USP18mRNA)

   [WT_100_0]
   IRF9_mRNA = log(IRF9mRNA)
   IRF9_Nuc = log(scale_IRF9_Nuc_outer*(IRF9n + ISGF3n)/(500*totIRF9 + 500))
   mc_IRF9 = IRF9c + IRF9n + ISGF3c + ISGF3n
   mc_STAT1 = ISGF3c + ISGF3n + STAT1c + STAT1n + 2*pSTAT1dimc + 2*pSTAT1dimn + pSTAT1pSTAT2c + pSTAT1pSTAT2n
   mc_STAT2 = ISGF3c + ISGF3n + STAT2c + STAT2n + pSTAT1pSTAT2c + pSTAT1pSTAT2n
   mc_USP18 = USP18
   pSTAT1_Nuc = log(off_pSTAT1_Nuc + scale_pSTAT1_Nuc_outer*(ISGF3n + 2*pSTAT1dimn + pSTAT1pSTAT2n)/(500*totIRF9 + 500))
   pSTAT2_Nuc = log(off_pSTAT2_Nuc + scale_pSTAT2_Nuc_outer*(ISGF3n + pSTAT1pSTAT2n)/(500*totIRF9 + 500))
   SOCS1_mRNA = log(SOCS1mRNA)
   SOCS3_mRNA = log(SOCS3mRNA)
   STAT1_mRNA = log(STAT1mRNA)
   STAT2_mRNA = log(STAT2mRNA)
   tSTAT1_Nuc = log(scale_tSTAT1_Nuc_outer*(ISGF3n + STAT1n + 2*pSTAT1dimn + pSTAT1pSTAT2n)/(400000*totSTAT1))
   tSTAT2_Nuc = log(scale_tSTAT2_Nuc_outer*(ISGF3n + STAT2n + pSTAT1pSTAT2n)/(25000*totSTAT2 + 25000))
   USP18_mRNA = log(USP18mRNA)

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   prodRec = 100*init_Rec*(degRec + degRecBySOCS*synthSOCS1mRNAbasal/(hlSOCS1mRNA*(init_IRF2 + 1)))
   ComplFormSTAT1dimc = ComplFormSTAT1dimc_outer/(25000*totSTAT2 + 25000)
   genOccISREbsByISGF3n = hlOccISREbs/(500*totIRF9 + 500)
   genOccGASbsBySTAT1dimn = hlOccGASbs
   TrLocSTAT1c = TrLocSTAT1n/10
   TrLocSTAT2c = TrLocSTAT2n/10
   degIRF2 = synthIRF2mRNAbasal/init_IRF2
   synthSTAT1 = 4000000*degSTAT1*hlSTAT1mRNA*totSTAT1*(kmsynthSTAT1 + synthSTAT1mRNAbasal/hlSTAT1mRNA)/(11*synthSTAT1mRNAbasal)
   synthSTAT2 = degSTAT2*hlSTAT2mRNA*(250000*totSTAT2/11 + 250000/11)/synthSTAT2mRNAbasal
   synthIRF9 = degIRF9*hlIRF9mRNA*(5000*totIRF9/11 + 5000/11)/synthIRF9mRNAbasal
   synthSOCS1 = degSOCS1
   synthSOCS3 = degSOCS3
   Rec = 100*init_Rec
   aRecIFN = 0
   STAT1c = 4000000*totSTAT1/11
   STAT2c = 250000*totSTAT2/11 + 250000/11
   pSTAT1pSTAT2c = 0
   pSTAT1pSTAT2n = 0
   STAT1n = 400000*totSTAT1/11
   STAT2n = 25000*totSTAT2/11 + 25000/11
   IRF9c = 5000*totIRF9/11 + 5000/11
   ISGF3c = 0
   ISGF3n = 0
   IRF9n = 500*totIRF9/11 + 500/11
   pSTAT1dimc = 0
   pSTAT1dimn = 0
   OccISREbs = 0
   OccGASbs = 0
   STAT1mRNA = synthSTAT1mRNAbasal/hlSTAT1mRNA
   STAT2mRNA = synthSTAT2mRNAbasal/hlSTAT2mRNA
   IRF9mRNA = synthIRF9mRNAbasal/hlIRF9mRNA
   SOCS1mRNA = synthSOCS1mRNAbasal/(hlSOCS1mRNA*(init_IRF2 + 1))
   SOCS3mRNA = synthSOCS3mRNAbasal/hlSOCS3mRNA
   IRF2mRNA = synthIRF2mRNAbasal/delayIRF2
   IRF2 = init_IRF2
   STAT1_LC_1 = 4000000*degSTAT1*totSTAT1/(11*delaySTAT1)
   STAT1_LC_2 = 4000000*degSTAT1*totSTAT1/(11*delaySTAT1)
   STAT1_LC_3 = 4000000*degSTAT1*totSTAT1/(11*delaySTAT1)
   STAT2_LC_1 = degSTAT2*(250000*totSTAT2/11 + 250000/11)/delaySTAT2
   STAT2_LC_2 = degSTAT2*(250000*totSTAT2/11 + 250000/11)/delaySTAT2
   STAT2_LC_3 = degSTAT2*(250000*totSTAT2/11 + 250000/11)/delaySTAT2
   STAT2_LC_4 = degSTAT2*(250000*totSTAT2/11 + 250000/11)/delaySTAT2
   STAT2_LC_5 = degSTAT2*(250000*totSTAT2/11 + 250000/11)/delaySTAT2
   IRF9_LC_1 = degIRF9*(5000*totIRF9/11 + 5000/11)/delayIRF9
   IRF9_LC_2 = degIRF9*(5000*totIRF9/11 + 5000/11)/delayIRF9
   SOCS1_LC_1 = degSOCS1*synthSOCS1mRNAbasal/(delaySOCS1*hlSOCS1mRNA*(init_IRF2 + 1))
   SOCS1 = synthSOCS1mRNAbasal/(hlSOCS1mRNA*(init_IRF2 + 1))
   SOCS3 = synthSOCS3mRNAbasal/hlSOCS3mRNA

   [USP18oe_0_5000]
   synthUSP18mRNAbasal = synthUSP18mRNAbasal_OE*synthUSP18mRNAbasal_outer
   synthUSP18mRNA = synthUSP18mRNA_outer
   synthUSP18 = 1000*synthUSP18_outer
   IFN = 0
   USP18mRNA = synthUSP18mRNAbasal_OE*synthUSP18mRNAbasal_outer/hlUSP18mRNA
   USP18_LC_1 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_OE*synthUSP18mRNAbasal_outer/(delayUSP18*hlUSP18mRNA)
   USP18_LC_2 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_OE*synthUSP18mRNAbasal_outer/(delayUSP18*hlUSP18mRNA)
   USP18 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_OE*synthUSP18mRNAbasal_outer/(degUSP18*hlUSP18mRNA)

   [USP18kd_5000_0, USP18kd_5000_5000]
   synthUSP18mRNAbasal = synthUSP18mRNAbasal_outer/synthUSP18mRNAbasal_inh
   synthUSP18mRNA = synthUSP18mRNA_outer/synthUSP18mRNA_inh
   synthUSP18 = 1000*synthUSP18_outer/synthUSP18_inh
   IFN = 50000
   USP18mRNA = synthUSP18mRNAbasal_outer/(hlUSP18mRNA*synthUSP18mRNAbasal_inh)
   USP18_LC_1 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_outer/(delayUSP18*hlUSP18mRNA*synthUSP18_inh*synthUSP18mRNAbasal_inh)
   USP18_LC_2 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_outer/(delayUSP18*hlUSP18mRNA*synthUSP18_inh*synthUSP18mRNAbasal_inh)
   USP18 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_outer/(degUSP18*hlUSP18mRNA*synthUSP18_inh*synthUSP18mRNAbasal_inh)

   [WT_0_0]
   synthUSP18mRNAbasal = synthUSP18mRNAbasal_outer
   synthUSP18mRNA = synthUSP18mRNA_outer
   synthUSP18 = 1000*synthUSP18_outer
   IFN = 0
   USP18mRNA = synthUSP18mRNAbasal_outer/hlUSP18mRNA
   USP18_LC_1 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_outer/(delayUSP18*hlUSP18mRNA)
   USP18_LC_2 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_outer/(delayUSP18*hlUSP18mRNA)
   USP18 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_outer/(degUSP18*hlUSP18mRNA)

   [WT_0.1_0]
   synthUSP18mRNAbasal = synthUSP18mRNAbasal_outer
   synthUSP18mRNA = synthUSP18mRNA_outer
   synthUSP18 = 1000*synthUSP18_outer
   IFN = 1
   USP18mRNA = synthUSP18mRNAbasal_outer/hlUSP18mRNA
   USP18_LC_1 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_outer/(delayUSP18*hlUSP18mRNA)
   USP18_LC_2 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_outer/(delayUSP18*hlUSP18mRNA)
   USP18 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_outer/(degUSP18*hlUSP18mRNA)

   [WT_1_0, WT_1_5000]
   synthUSP18mRNAbasal = synthUSP18mRNAbasal_outer
   synthUSP18mRNA = synthUSP18mRNA_outer
   synthUSP18 = 1000*synthUSP18_outer
   IFN = 10
   USP18mRNA = synthUSP18mRNAbasal_outer/hlUSP18mRNA
   USP18_LC_1 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_outer/(delayUSP18*hlUSP18mRNA)
   USP18_LC_2 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_outer/(delayUSP18*hlUSP18mRNA)
   USP18 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_outer/(degUSP18*hlUSP18mRNA)

   [WT_3_0, WT_3_5000]
   synthUSP18mRNAbasal = synthUSP18mRNAbasal_outer
   synthUSP18mRNA = synthUSP18mRNA_outer
   synthUSP18 = 1000*synthUSP18_outer
   IFN = 30
   USP18mRNA = synthUSP18mRNAbasal_outer/hlUSP18mRNA
   USP18_LC_1 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_outer/(delayUSP18*hlUSP18mRNA)
   USP18_LC_2 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_outer/(delayUSP18*hlUSP18mRNA)
   USP18 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_outer/(degUSP18*hlUSP18mRNA)

   [WT_10_0, WT_10_5000]
   synthUSP18mRNAbasal = synthUSP18mRNAbasal_outer
   synthUSP18mRNA = synthUSP18mRNA_outer
   synthUSP18 = 1000*synthUSP18_outer
   IFN = 100
   USP18mRNA = synthUSP18mRNAbasal_outer/hlUSP18mRNA
   USP18_LC_1 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_outer/(delayUSP18*hlUSP18mRNA)
   USP18_LC_2 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_outer/(delayUSP18*hlUSP18mRNA)
   USP18 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_outer/(degUSP18*hlUSP18mRNA)

   [WT_30_0]
   synthUSP18mRNAbasal = synthUSP18mRNAbasal_outer
   synthUSP18mRNA = synthUSP18mRNA_outer
   synthUSP18 = 1000*synthUSP18_outer
   IFN = 300
   USP18mRNA = synthUSP18mRNAbasal_outer/hlUSP18mRNA
   USP18_LC_1 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_outer/(delayUSP18*hlUSP18mRNA)
   USP18_LC_2 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_outer/(delayUSP18*hlUSP18mRNA)
   USP18 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_outer/(degUSP18*hlUSP18mRNA)

   [WT_50_0]
   synthUSP18mRNAbasal = synthUSP18mRNAbasal_outer
   synthUSP18mRNA = synthUSP18mRNA_outer
   synthUSP18 = 1000*synthUSP18_outer
   IFN = 500
   USP18mRNA = synthUSP18mRNAbasal_outer/hlUSP18mRNA
   USP18_LC_1 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_outer/(delayUSP18*hlUSP18mRNA)
   USP18_LC_2 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_outer/(delayUSP18*hlUSP18mRNA)
   USP18 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_outer/(degUSP18*hlUSP18mRNA)

   [WT_100_0, WT_100_5000]
   synthUSP18mRNAbasal = synthUSP18mRNAbasal_outer
   synthUSP18mRNA = synthUSP18mRNA_outer
   synthUSP18 = 1000*synthUSP18_outer
   IFN = 1000
   USP18mRNA = synthUSP18mRNAbasal_outer/hlUSP18mRNA
   USP18_LC_1 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_outer/(delayUSP18*hlUSP18mRNA)
   USP18_LC_2 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_outer/(delayUSP18*hlUSP18mRNA)
   USP18 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_outer/(degUSP18*hlUSP18mRNA)

   [WT_500_0, WT_500_5000]
   synthUSP18mRNAbasal = synthUSP18mRNAbasal_outer
   synthUSP18mRNA = synthUSP18mRNA_outer
   synthUSP18 = 1000*synthUSP18_outer
   IFN = 5000
   USP18mRNA = synthUSP18mRNAbasal_outer/hlUSP18mRNA
   USP18_LC_1 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_outer/(delayUSP18*hlUSP18mRNA)
   USP18_LC_2 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_outer/(delayUSP18*hlUSP18mRNA)
   USP18 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_outer/(degUSP18*hlUSP18mRNA)

   [WT_1000_0, WT_1000_5000]
   synthUSP18mRNAbasal = synthUSP18mRNAbasal_outer
   synthUSP18mRNA = synthUSP18mRNA_outer
   synthUSP18 = 1000*synthUSP18_outer
   IFN = 10000
   USP18mRNA = synthUSP18mRNAbasal_outer/hlUSP18mRNA
   USP18_LC_1 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_outer/(delayUSP18*hlUSP18mRNA)
   USP18_LC_2 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_outer/(delayUSP18*hlUSP18mRNA)
   USP18 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_outer/(degUSP18*hlUSP18mRNA)

   [WT_2500_0]
   synthUSP18mRNAbasal = synthUSP18mRNAbasal_outer
   synthUSP18mRNA = synthUSP18mRNA_outer
   synthUSP18 = 1000*synthUSP18_outer
   IFN = 25000
   USP18mRNA = synthUSP18mRNAbasal_outer/hlUSP18mRNA
   USP18_LC_1 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_outer/(delayUSP18*hlUSP18mRNA)
   USP18_LC_2 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_outer/(delayUSP18*hlUSP18mRNA)
   USP18 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_outer/(degUSP18*hlUSP18mRNA)

   [WT_5000_0, WT_5000_5000, WT_5000_10000]
   synthUSP18mRNAbasal = synthUSP18mRNAbasal_outer
   synthUSP18mRNA = synthUSP18mRNA_outer
   synthUSP18 = 1000*synthUSP18_outer
   IFN = 50000
   USP18mRNA = synthUSP18mRNAbasal_outer/hlUSP18mRNA
   USP18_LC_1 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_outer/(delayUSP18*hlUSP18mRNA)
   USP18_LC_2 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_outer/(delayUSP18*hlUSP18mRNA)
   USP18 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_outer/(degUSP18*hlUSP18mRNA)

   [WT_10000_0]
   synthUSP18mRNAbasal = synthUSP18mRNAbasal_outer
   synthUSP18mRNA = synthUSP18mRNA_outer
   synthUSP18 = 1000*synthUSP18_outer
   IFN = 100000
   USP18mRNA = synthUSP18mRNAbasal_outer/hlUSP18mRNA
   USP18_LC_1 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_outer/(delayUSP18*hlUSP18mRNA)
   USP18_LC_2 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_outer/(delayUSP18*hlUSP18mRNA)
   USP18 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_outer/(degUSP18*hlUSP18mRNA)

   [WT_50000_0]
   synthUSP18mRNAbasal = synthUSP18mRNAbasal_outer
   synthUSP18mRNA = synthUSP18mRNA_outer
   synthUSP18 = 1000*synthUSP18_outer
   IFN = 500000
   USP18mRNA = synthUSP18mRNAbasal_outer/hlUSP18mRNA
   USP18_LC_1 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_outer/(delayUSP18*hlUSP18mRNA)
   USP18_LC_2 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_outer/(delayUSP18*hlUSP18mRNA)
   USP18 = 1000*synthUSP18_outer*synthUSP18mRNAbasal_outer/(degUSP18*hlUSP18mRNA)

Conditions
----------

.. code-block:: text

   USP18oe_0_5000
   USP18kd_5000_0
   USP18kd_5000_5000
   WT_0_0
   WT_0.1_0
   WT_1_0
   WT_1_5000
   WT_3_0
   WT_3_5000
   WT_10_0
   WT_10_5000
   WT_30_0
   WT_50_0
   WT_100_0
   WT_100_5000
   WT_500_0
   WT_500_5000
   WT_1000_0
   WT_1000_5000
   WT_2500_0
   WT_5000_0
   WT_5000_5000
   WT_5000_10000
   WT_10000_0
   WT_50000_0

Events
------

.. code-block:: text

   t = 24: IFN = IFN + 50000   [USP18oe_0_5000]
   t = 24: IFN = IFN   [USP18kd_5000_0]
   t = 24: IFN = IFN + 50000   [USP18kd_5000_5000]
   t = 24: IFN = IFN   [WT_0_0]
   t = 24: IFN = IFN   [WT_0.1_0]
   t = 24: IFN = IFN   [WT_1_0]
   t = 24: IFN = IFN + 50000   [WT_1_5000]
   t = 24: IFN = IFN   [WT_3_0]
   t = 24: IFN = IFN + 50000   [WT_3_5000]
   t = 24: IFN = IFN   [WT_10_0]
   t = 24: IFN = IFN + 50000   [WT_10_5000]
   t = 24: IFN = IFN   [WT_30_0]
   t = 24: IFN = IFN   [WT_50_0]
   t = 24: IFN = IFN   [WT_100_0]
   t = 24: IFN = IFN + 50000   [WT_100_5000]
   t = 24: IFN = IFN   [WT_500_0]
   t = 24: IFN = IFN + 50000   [WT_500_5000]
   t = 24: IFN = IFN   [WT_1000_0]
   t = 24: IFN = IFN + 50000   [WT_1000_5000]
   t = 24: IFN = IFN   [WT_2500_0]
   t = 24: IFN = IFN   [WT_5000_0]
   t = 24: IFN = IFN + 50000   [WT_5000_5000]
   t = 24: IFN = IFN + 100000   [WT_5000_10000]
   t = 24: IFN = IFN   [WT_10000_0]
   t = 24: IFN = IFN   [WT_50000_0]
