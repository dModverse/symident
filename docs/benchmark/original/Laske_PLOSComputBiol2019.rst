:orphan:

Laske_PLOSComputBiol2019
========================

:doc:`Benchmark <../../benchmark>`, PEtab, as published

Reaction network model of intracellular influenza A virus replication, fitted to viral RNA,
genome import and virus release data in human A549 cells.

The problem is `Laske_PLOSComputBiol2019 <https://github.com/Benchmarking-Initiative/Benchmark-Models-PEtab/tree/master/problems/Laske_PLOSComputBiol2019>`__ of the PEtab benchmark collection,
unchanged.

:download:`PEtab problem <../files/original_Laske_PLOSComputBiol2019.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("original_Laske_PLOSComputBiol2019/problem.yaml")
   res = si.detect(m, reconstruct=True)
   print(res)
   if not res.identifiable:
       print(res.reduce())

Result
------

.. code-block:: text

   Result:  structurally locally identifiable (rank 8 / 8)

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt V_ex = -809*B_att_Hi*V_ex/10000 - 91*B_att_Lo*V_ex/200000 + 809*V_att_Hi/113 + 650*V_att_Lo/119
   d/dt V_end = 24*V_att_Hi/5 + 24*V_att_Lo/5 - 107*V_end/17
   d/dt Vp_cyt = 642*V_end/25 - Vp_cyt*k_imp
   d/dt Vp_nuc = -P_M1*Vp_nuc*k_bind_M1 + 301*P_NP*R_V_RdRp/1000000 + Vp_cyt*k_imp - 9*Vp_nuc/100
   d/dt R_C = -P_RdRp*R_C - 909*R_C/25 + Vp_nuc*k_syn_R_C
   d/dt R_C_RdRp = -301*P_NP*R_C_RdRp/1000000 + P_RdRp*R_C - 17*R_C_RdRp/4
   d/dt R_V = Cp*k_syn_R_V - P_RdRp*R_V - 909*R_V/25
   d/dt R_V_RdRp = -301*P_NP*R_V_RdRp/1000000 + P_RdRp*R_V - 17*R_V_RdRp/4
   d/dt R_M1 = ModelValue_79*Vp_nuc/18560 - 33*R_M1/100
   d/dt R_M2 = ModelValue_79*Vp_nuc/18560 - 33*R_M2/100
   d/dt R_M3 = ModelValue_79*Vp_nuc/17688 - 33*R_M3/100
   d/dt R_M4 = ModelValue_79*Vp_nuc/14056 - 33*R_M4/100
   d/dt R_M5 = ModelValue_79*Vp_nuc/12320 - 33*R_M5/100
   d/dt R_M6 = ModelValue_79*Vp_nuc/11136 - 33*R_M6/100
   d/dt R_M7 = ModelValue_79*Vp_nuc/8040 - 33*R_M7/100
   d/dt R_M8 = ModelValue_79*Vp_nuc/6944 - 33*R_M8/100
   d/dt P_B1 = ModelValue_80*R_M2/160 - P_B1*P_B2*P_PA
   d/dt P_B2 = ModelValue_80*R_M1/160 - P_B1*P_B2*P_PA
   d/dt P_PA = ModelValue_80*R_M3/160 - P_B1*P_B2*P_PA
   d/dt P_HA = ModelValue_80*R_M4/160 - 500*P_HA*P_M1*P_M2*P_NA*P_NEP*P_NP*P_RdRp*Vp_cyt_M1*k_rel/((P_HA + 5000)*(P_M1 + 30000)*(P_M2 + 400)*(P_NA + 1000)*(P_NEP + 1650)*(P_NP + 10000)*(P_RdRp + 450))
   d/dt P_NP = ModelValue_80*R_M5/160 - 433*P_HA*P_M1*P_M2*P_NA*P_NEP*P_NP*P_RdRp*Vp_cyt_M1*k_rel/((P_HA + 5000)*(P_M1 + 30000)*(P_M2 + 400)*(P_NA + 1000)*(P_NEP + 1650)*(P_NP + 10000)*(P_RdRp + 450)) - 21371*P_NP*R_C_RdRp/1000000 - 21371*P_NP*R_V_RdRp/1000000
   d/dt P_NA = ModelValue_80*R_M6/160 - 100*P_HA*P_M1*P_M2*P_NA*P_NEP*P_NP*P_RdRp*Vp_cyt_M1*k_rel/((P_HA + 5000)*(P_M1 + 30000)*(P_M2 + 400)*(P_NA + 1000)*(P_NEP + 1650)*(P_NP + 10000)*(P_RdRp + 450))
   d/dt P_M1 = 49*ModelValue_80*R_M7/8000 - 2932*P_HA*P_M1*P_M2*P_NA*P_NEP*P_NP*P_RdRp*Vp_cyt_M1*k_rel/((P_HA + 5000)*(P_M1 + 30000)*(P_M2 + 400)*(P_NA + 1000)*(P_NEP + 1650)*(P_NP + 10000)*(P_RdRp + 450)) - 17*P_M1*Vp_nuc*k_bind_M1/2
   d/dt P_NEP = ModelValue_80*R_M8/1280 - 157*P_HA*P_M1*P_M2*P_NA*P_NEP*P_NP*P_RdRp*Vp_cyt_M1*k_rel/((P_HA + 5000)*(P_M1 + 30000)*(P_M2 + 400)*(P_NA + 1000)*(P_NEP + 1650)*(P_NP + 10000)*(P_RdRp + 450)) - P_NEP*Vp_nuc_M1/1000000
   d/dt Vp_nuc_M1 = P_M1*Vp_nuc*k_bind_M1 - P_NEP*Vp_nuc_M1/1000000 - 9*Vp_nuc_M1/100
   d/dt Vp_cyt_M1 = -8*P_HA*P_M1*P_M2*P_NA*P_NEP*P_NP*P_RdRp*Vp_cyt_M1*k_rel/((P_HA + 5000)*(P_M1 + 30000)*(P_M2 + 400)*(P_NA + 1000)*(P_NEP + 1650)*(P_NP + 10000)*(P_RdRp + 450)) + P_NEP*Vp_nuc_M1/1000000 - 9*Vp_cyt_M1/100
   d/dt V_rel = P_HA*P_M1*P_M2*P_NA*P_NEP*P_NP*P_RdRp*Vp_cyt_M1*k_rel/((P_HA + 5000)*(P_M1 + 30000)*(P_M2 + 400)*(P_NA + 1000)*(P_NEP + 1650)*(P_NP + 10000)*(P_RdRp + 450))
   d/dt P_RdRp = P_B1*P_B2*P_PA - 37*P_HA*P_M1*P_M2*P_NA*P_NEP*P_NP*P_RdRp*Vp_cyt_M1*k_rel/((P_HA + 5000)*(P_M1 + 30000)*(P_M2 + 400)*(P_NA + 1000)*(P_NEP + 1650)*(P_NP + 10000)*(P_RdRp + 450)) - P_RdRp*R_C - P_RdRp*R_V
   d/dt Cp = -9*Cp/100 + 301*P_NP*R_C_RdRp/1000000
   d/dt V_att_Hi = 809*B_att_Hi*V_ex/10000 - 6757*V_att_Hi/565
   d/dt V_att_Lo = 91*B_att_Lo*V_ex/200000 - 6106*V_att_Lo/595
   d/dt P_M2 = ModelValue_80*R_M7/8000 - 40*P_HA*P_M1*P_M2*P_NA*P_NEP*P_NP*P_RdRp*Vp_cyt_M1*k_rel/((P_HA + 5000)*(P_M1 + 30000)*(P_M2 + 400)*(P_NA + 1000)*(P_NEP + 1650)*(P_NP + 10000)*(P_RdRp + 450))
   d/dt B_att_Lo = -91*B_att_Lo*V_ex/200000 + 6106*V_att_Lo/595
   d/dt B_att_Hi = -809*B_att_Hi*V_ex/10000 + 6757*V_att_Hi/565

Observables
-----------

.. code-block:: text

   [virus_infection]
   RM5 = R_M5
   RVSegTot = R_V/8 + V_att_Hi + V_att_Lo + V_end + Vp_cyt/8 + Vp_cyt_M1/8 + Vp_nuc/8 + Vp_nuc_M1/8 + vRNA_offset
   RCSegTot = Cp/8 + R_C/8 + R_C_RdRp/8

   [virus_infection_2]
   Vrel = V_rel

   [virus_infection_3]
   IntNucOffset = Int_nuc_off
   FracNucInt_1 = Int_nuc_off + 100*(Vp_nuc + Vp_nuc_M1)/(8*V_end + Vp_cyt + Vp_cyt_M1 + Vp_nuc + Vp_nuc_M1)
   FracNucInt_2 = Int_nuc_off + 100*(Vp_nuc + Vp_nuc_M1)/(8*V_end + Vp_cyt + Vp_cyt_M1 + Vp_nuc + Vp_nuc_M1)
   FracNucInt_3 = Int_nuc_off + 100*(Vp_nuc + Vp_nuc_M1)/(8*V_end + Vp_cyt + Vp_cyt_M1 + Vp_nuc + Vp_nuc_M1)
   FracNucInt_4 = Int_nuc_off + 100*(Vp_nuc + Vp_nuc_M1)/(8*V_end + Vp_cyt + Vp_cyt_M1 + Vp_nuc + Vp_nuc_M1)
   FracNucInt_5 = Int_nuc_off + 100*(Vp_nuc + Vp_nuc_M1)/(8*V_end + Vp_cyt + Vp_cyt_M1 + Vp_nuc + Vp_nuc_M1)
   FracNucInt_6 = Int_nuc_off + 100*(Vp_nuc + Vp_nuc_M1)/(8*V_end + Vp_cyt + Vp_cyt_M1 + Vp_nuc + Vp_nuc_M1)
   FracNucInt_7 = Int_nuc_off + 100*(Vp_nuc + Vp_nuc_M1)/(8*V_end + Vp_cyt + Vp_cyt_M1 + Vp_nuc + Vp_nuc_M1)
   FracNucInt_8 = Int_nuc_off + 100*(Vp_nuc + Vp_nuc_M1)/(8*V_end + Vp_cyt + Vp_cyt_M1 + Vp_nuc + Vp_nuc_M1)

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   ModelValue_79 = k_syn_R_M
   V_end = 0
   Vp_cyt = 0
   Vp_nuc = 0
   R_C = 0
   R_C_RdRp = 0
   R_V = 0
   R_V_RdRp = 0
   R_M1 = 0
   R_M2 = 0
   R_M3 = 0
   R_M4 = 0
   R_M5 = 0
   R_M6 = 0
   R_M7 = 0
   R_M8 = 0
   P_B1 = 0
   P_B2 = 0
   P_PA = 0
   P_HA = 0
   P_NP = 0
   P_NA = 0
   P_M1 = 0
   P_NEP = 0
   Vp_nuc_M1 = 0
   Vp_cyt_M1 = 0
   V_rel = 0
   P_RdRp = 0
   Cp = 0
   V_att_Hi = 0
   V_att_Lo = 0
   P_M2 = 0
   B_att_Lo = 1000
   B_att_Hi = 150

   [virus_infection]
   ModelValue_80 = 64800
   V_ex = 50

   [virus_infection_2]
   ModelValue_80 = 64800
   V_ex = 1

   [virus_infection_3]
   ModelValue_80 = 0
   V_ex = 50

Conditions
----------

.. code-block:: text

   virus_infection
   virus_infection_2
   virus_infection_3
