:orphan:

Laske_PLOSComputBiol2019_trivial
================================

:doc:`Benchmark <../../benchmark>`, PEtab, before reduction

Reaction network model of intracellular influenza A virus replication, fitted to viral RNA,
genome import and virus release data in human A549 cells.

:download:`PEtab problem <../files/unreduced_Laske_PLOSComputBiol2019_trivial.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("unreduced_Laske_PLOSComputBiol2019_trivial/Laske_PLOSComputBiol2019_trivial.yaml")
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
   * - k\_att\_Hi, k\_att\_Lo, k\_end, k\_fus, F\_fus, k\_deg\_Rnp, k\_bind\_RdRp, k\_bind\_NP, k\_exp\_Vp\_nuc\_M1, k\_deg\_R, k\_deg\_R\_RdRp, k\_deg\_R\_M, k\_RdRp, K\_V\_rel, F\_Spl7
     - fixed at values of an earlier model of another cell line
     - estimated

Result
------

.. code-block:: text

   Result:  structurally locally identifiable (rank 23 / 23)

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt V_ex = -B_att_Hi*V_ex*k_att_Hi - B_att_Lo*V_ex*k_att_Lo + 10000*V_att_Hi*k_att_Hi/113 + 10000000*V_att_Lo*k_att_Lo/833
   d/dt B_att_Hi = -B_att_Hi*V_ex*k_att_Hi + 10000*V_att_Hi*k_att_Hi/113 + V_att_Hi*k_end
   d/dt V_att_Hi = B_att_Hi*V_ex*k_att_Hi - 10000*V_att_Hi*k_att_Hi/113 - V_att_Hi*k_end
   d/dt V_end = V_att_Hi*k_end + V_att_Lo*k_end - V_end*k_deg_end - V_end*k_fus
   d/dt B_att_Lo = -B_att_Lo*V_ex*k_att_Lo + 10000000*V_att_Lo*k_att_Lo/833 + V_att_Lo*k_end
   d/dt V_att_Lo = B_att_Lo*V_ex*k_att_Lo - 10000000*V_att_Lo*k_att_Lo/833 - V_att_Lo*k_end
   d/dt Vp_cyt = 8*V_end*k_fus - Vp_cyt*k_imp
   d/dt Vp_nuc = -P_M1*Vp_nuc*k_bind_M1 + P_NP*R_V_RdRp*k_bind_NP + Vp_cyt*k_imp - Vp_nuc*k_deg_Rnp
   d/dt R_C = -P_RdRp*R_C*k_bind_RdRp - R_C*k_deg_R + Vp_nuc*k_syn_R_C
   d/dt P_RdRp = P_B1*P_B2*P_PA*k_RdRp - 37*P_HA*P_M1*P_M2*P_NA*P_NEP*P_NP*P_RdRp*Vp_cyt_M1*k_rel/((40*K_V_rel + P_M2)*(45*K_V_rel + P_RdRp)*(100*K_V_rel + P_NA)*(165*K_V_rel + P_NEP)*(500*K_V_rel + P_HA)*(1000*K_V_rel + P_NP)*(3000*K_V_rel + P_M1)) - P_RdRp*R_C*k_bind_RdRp - P_RdRp*R_V*k_bind_RdRp
   d/dt R_C_RdRp = -P_NP*R_C_RdRp*k_bind_NP + P_RdRp*R_C*k_bind_RdRp - R_C_RdRp*k_deg_R_RdRp
   d/dt P_NP = -433*P_HA*P_M1*P_M2*P_NA*P_NEP*P_NP*P_RdRp*Vp_cyt_M1*k_rel/((40*K_V_rel + P_M2)*(45*K_V_rel + P_RdRp)*(100*K_V_rel + P_NA)*(165*K_V_rel + P_NEP)*(500*K_V_rel + P_HA)*(1000*K_V_rel + P_NP)*(3000*K_V_rel + P_M1)) - 71*P_NP*R_C_RdRp*k_bind_NP - 71*P_NP*R_V_RdRp*k_bind_NP + R_M5*k_syn_P/160
   d/dt Cp = -Cp*k_deg_Rnp + P_NP*R_C_RdRp*k_bind_NP
   d/dt R_V = Cp*k_syn_R_V - P_RdRp*R_V*k_bind_RdRp - R_V*k_deg_R
   d/dt R_V_RdRp = -P_NP*R_V_RdRp*k_bind_NP + P_RdRp*R_V*k_bind_RdRp - R_V_RdRp*k_deg_R_RdRp
   d/dt R_M1 = -R_M1*k_deg_R_M + Vp_nuc*k_syn_R_M/18560
   d/dt R_M2 = -R_M2*k_deg_R_M + Vp_nuc*k_syn_R_M/18560
   d/dt R_M3 = -R_M3*k_deg_R_M + Vp_nuc*k_syn_R_M/17688
   d/dt R_M4 = -R_M4*k_deg_R_M + Vp_nuc*k_syn_R_M/14056
   d/dt R_M5 = -R_M5*k_deg_R_M + Vp_nuc*k_syn_R_M/12320
   d/dt R_M6 = -R_M6*k_deg_R_M + Vp_nuc*k_syn_R_M/11136
   d/dt R_M7 = -R_M7*k_deg_R_M + Vp_nuc*k_syn_R_M/8040
   d/dt R_M8 = -R_M8*k_deg_R_M + Vp_nuc*k_syn_R_M/6944
   d/dt P_B2 = -P_B1*P_B2*P_PA*k_RdRp + R_M1*k_syn_P/160
   d/dt P_B1 = -P_B1*P_B2*P_PA*k_RdRp + R_M2*k_syn_P/160
   d/dt P_PA = -P_B1*P_B2*P_PA*k_RdRp + R_M3*k_syn_P/160
   d/dt P_HA = -500*P_HA*P_M1*P_M2*P_NA*P_NEP*P_NP*P_RdRp*Vp_cyt_M1*k_rel/((40*K_V_rel + P_M2)*(45*K_V_rel + P_RdRp)*(100*K_V_rel + P_NA)*(165*K_V_rel + P_NEP)*(500*K_V_rel + P_HA)*(1000*K_V_rel + P_NP)*(3000*K_V_rel + P_M1)) + R_M4*k_syn_P/160
   d/dt P_NA = -100*P_HA*P_M1*P_M2*P_NA*P_NEP*P_NP*P_RdRp*Vp_cyt_M1*k_rel/((40*K_V_rel + P_M2)*(45*K_V_rel + P_RdRp)*(100*K_V_rel + P_NA)*(165*K_V_rel + P_NEP)*(500*K_V_rel + P_HA)*(1000*K_V_rel + P_NP)*(3000*K_V_rel + P_M1)) + R_M6*k_syn_P/160
   d/dt P_M1 = F_M1*R_M7*k_syn_P/160 - 2932*P_HA*P_M1*P_M2*P_NA*P_NEP*P_NP*P_RdRp*Vp_cyt_M1*k_rel/((40*K_V_rel + P_M2)*(45*K_V_rel + P_RdRp)*(100*K_V_rel + P_NA)*(165*K_V_rel + P_NEP)*(500*K_V_rel + P_HA)*(1000*K_V_rel + P_NP)*(3000*K_V_rel + P_M1)) - 17*P_M1*Vp_nuc*k_bind_M1/2
   d/dt P_M2 = F_Spl7*R_M7*k_syn_P/160 - 40*P_HA*P_M1*P_M2*P_NA*P_NEP*P_NP*P_RdRp*Vp_cyt_M1*k_rel/((40*K_V_rel + P_M2)*(45*K_V_rel + P_RdRp)*(100*K_V_rel + P_NA)*(165*K_V_rel + P_NEP)*(500*K_V_rel + P_HA)*(1000*K_V_rel + P_NP)*(3000*K_V_rel + P_M1))
   d/dt P_NEP = -157*P_HA*P_M1*P_M2*P_NA*P_NEP*P_NP*P_RdRp*Vp_cyt_M1*k_rel/((40*K_V_rel + P_M2)*(45*K_V_rel + P_RdRp)*(100*K_V_rel + P_NA)*(165*K_V_rel + P_NEP)*(500*K_V_rel + P_HA)*(1000*K_V_rel + P_NP)*(3000*K_V_rel + P_M1)) - P_NEP*Vp_nuc_M1*k_exp_Vp_nuc_M1 + R_M8*k_syn_P/1280
   d/dt Vp_nuc_M1 = P_M1*Vp_nuc*k_bind_M1 - P_NEP*Vp_nuc_M1*k_exp_Vp_nuc_M1 - Vp_nuc_M1*k_deg_Rnp
   d/dt Vp_cyt_M1 = -8*P_HA*P_M1*P_M2*P_NA*P_NEP*P_NP*P_RdRp*Vp_cyt_M1*k_rel/((40*K_V_rel + P_M2)*(45*K_V_rel + P_RdRp)*(100*K_V_rel + P_NA)*(165*K_V_rel + P_NEP)*(500*K_V_rel + P_HA)*(1000*K_V_rel + P_NP)*(3000*K_V_rel + P_M1)) + P_NEP*Vp_nuc_M1*k_exp_Vp_nuc_M1 - Vp_cyt_M1*k_deg_Rnp
   d/dt V_rel = P_HA*P_M1*P_M2*P_NA*P_NEP*P_NP*P_RdRp*Vp_cyt_M1*k_rel/((40*K_V_rel + P_M2)*(45*K_V_rel + P_RdRp)*(100*K_V_rel + P_NA)*(165*K_V_rel + P_NEP)*(500*K_V_rel + P_HA)*(1000*K_V_rel + P_NP)*(3000*K_V_rel + P_M1))

Observables
-----------

.. code-block:: text

   [rna]
   RM5 = R_M5
   RVSegTot = R_V/8 + V_att_Hi + V_att_Lo + V_end + Vp_cyt/8 + Vp_cyt_M1/8 + Vp_nuc/8 + Vp_nuc_M1/8 + vRNA_offset
   RCSegTot = Cp/8 + R_C/8 + R_C_RdRp/8

   [release]
   Vrel = V_rel

   [import]
   IntNucOffset = Int_nuc_off
   FracNucInt_1 = Int_nuc_off + (100*Vp_nuc + 100*Vp_nuc_M1)/(8*V_end + Vp_cyt + Vp_cyt_M1 + Vp_nuc + Vp_nuc_M1)
   FracNucInt_2 = Int_nuc_off + (100*Vp_nuc + 100*Vp_nuc_M1)/(8*V_end + Vp_cyt + Vp_cyt_M1 + Vp_nuc + Vp_nuc_M1)
   FracNucInt_3 = Int_nuc_off + (100*Vp_nuc + 100*Vp_nuc_M1)/(8*V_end + Vp_cyt + Vp_cyt_M1 + Vp_nuc + Vp_nuc_M1)
   FracNucInt_4 = Int_nuc_off + (100*Vp_nuc + 100*Vp_nuc_M1)/(8*V_end + Vp_cyt + Vp_cyt_M1 + Vp_nuc + Vp_nuc_M1)
   FracNucInt_5 = Int_nuc_off + (100*Vp_nuc + 100*Vp_nuc_M1)/(8*V_end + Vp_cyt + Vp_cyt_M1 + Vp_nuc + Vp_nuc_M1)
   FracNucInt_6 = Int_nuc_off + (100*Vp_nuc + 100*Vp_nuc_M1)/(8*V_end + Vp_cyt + Vp_cyt_M1 + Vp_nuc + Vp_nuc_M1)
   FracNucInt_7 = Int_nuc_off + (100*Vp_nuc + 100*Vp_nuc_M1)/(8*V_end + Vp_cyt + Vp_cyt_M1 + Vp_nuc + Vp_nuc_M1)
   FracNucInt_8 = Int_nuc_off + (100*Vp_nuc + 100*Vp_nuc_M1)/(8*V_end + Vp_cyt + Vp_cyt_M1 + Vp_nuc + Vp_nuc_M1)

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   k_deg_end = k_fus*(1 - F_fus)/F_fus
   F_M1 = 1 - F_Spl7
   B_att_Hi = 150
   V_att_Hi = 0
   V_end = 0
   B_att_Lo = 1000
   V_att_Lo = 0
   Vp_cyt = 0
   Vp_nuc = 0
   R_C = 0
   P_RdRp = 0
   R_C_RdRp = 0
   P_NP = 0
   Cp = 0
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
   P_B2 = 0
   P_B1 = 0
   P_PA = 0
   P_HA = 0
   P_NA = 0
   P_M1 = 0
   P_M2 = 0
   P_NEP = 0
   Vp_nuc_M1 = 0
   Vp_cyt_M1 = 0
   V_rel = 0

   [rna]
   k_syn_P = 64800
   V_ex = 50

   [release]
   k_syn_P = 64800
   V_ex = 1

   [import]
   k_syn_P = 0
   V_ex = 50

Conditions
----------

.. code-block:: text

   rna
   release
   import
