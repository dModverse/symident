:orphan:

Raimundez_PCB2020_equilibrate
=============================

:doc:`Benchmark <../../benchmark>`, PEtab, before reduction

Reaction network model of EGFR and MET signaling to ERK and AKT in two gastric cancer cell
lines in response to EGF and the anti-EGFR antibody cetuximab.

:download:`PEtab problem <../files/unreduced_Raimundez_PCB2020_equilibrate.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("unreduced_Raimundez_PCB2020_equilibrate/Raimundez_PCB2020_equilibrate.yaml")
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
   * - d\_ka\_AKT, d\_ka\_MAPK, d\_ka\_RAS\_\_basal, d\_ka\_RAS\_\_pEGFR\_EGF\_2, d\_ki\_AKT, d\_ki\_PI3K, d\_ki\_RAS (each \_\_MKN1\_2\_HS746T)
     - fixed at 0 after an L1 selection
     - estimated
   * - AKTtotal\_\_MKN1\_fm, MAPKtotal\_\_MKN1\_fm, MPI3Ktotal\_\_MKN1\_fm, PI3Ktotal\_\_HS746T\_fm, RAStotal\_\_MKN1\_fm, ksyn\_EGFR\_\_MKN1\_fm
     - fixed at 1
     - estimated
   * - KD\_METinh, kdim\_MMETinh
     - without effect, the dose of the MET inhibitor is 0
     - removed with the inhibitor-bound states

Result
------

Open: rank verified. The resting balances have several interior solutions modulo the primes.
The rank is that of the solution taken, and it is not shown that the preequilibration reaches a
solution of this rank. No cap is involved.

.. code-block:: text

   Result:  rank 133 / 147  |  14 non-identifiable directions
            The rank is verified, not proven: proven symmetries, on the resting
            branch taken; the branch the preequilibration reaches is not shown to
            have this rank (resting states EGFR, MMET, MMET_2, MMET_EGFR,
            RAS_GTP, pAKT, pMAPK, pMMET_2, pMMET_2_i, pMMET_pEGFR, pMMET_pEGFR_i,
            pPI3K: several interior roots modulo p, the first is taken; the
            factor over Q is not determined).

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁   (exact)
          ξ(ka_PI3K__pEGFR_EGF_2)           :  + ka_PI3K__pEGFR_EGF_2
          ξ(ka_RAS__pEGFR_EGF_2__MKN1)      :  + ka_RAS__pEGFR_EGF_2__MKN1
          ξ(kdim_EGFR_EGF)                  :  + kdim_EGFR_EGF
          ξ(ksyn_EGFR__MKN1_fm)             :  - ksyn_EGFR__MKN1_fm
          ξ(ksyn_MMET__HS746T_fm)           :  - ksyn_MMET__HS746T_fm
          ξ(s_EGFR_ID10_HS746T_FM_EGF)      :  + s_EGFR_ID10_HS746T_FM_EGF
          ξ(s_EGFR_ID10_HS746T_FM_EGF_CET)  :  + s_EGFR_ID10_HS746T_FM_EGF_CET
          ξ(s_EGFR_ID12_MKN1_FM_HM)         :  + s_EGFR_ID12_MKN1_FM_HM
          ξ(s_EGFR_ID3_HS746T_FM)           :  + s_EGFR_ID3_HS746T_FM
          ξ(s_EGFR_ID3_MKN1_FM)             :  + s_EGFR_ID3_MKN1_FM
          ξ(s_EGFR_ID4_HS746T_HM_3min)      :  + s_EGFR_ID4_HS746T_HM_3min
          ξ(s_EGFR_ID4_MKN1_HM_3min)        :  + s_EGFR_ID4_MKN1_HM_3min
          ξ(s_MMET_ID10_HS746T_FM_EGF)      :  + s_MMET_ID10_HS746T_FM_EGF
          ξ(s_MMET_ID10_HS746T_FM_EGF_CET)  :  + s_MMET_ID10_HS746T_FM_EGF_CET
          ξ(s_pEGFR_ID10_HS746T_FM_EGF)     :  + s_pEGFR_ID10_HS746T_FM_EGF
          ξ(s_pEGFR_ID10_HS746T_FM_EGF_CET) :  + s_pEGFR_ID10_HS746T_FM_EGF_CET
          ξ(s_pEGFR_ID12_MKN1_FM_HM)        :  + s_pEGFR_ID12_MKN1_FM_HM
          ξ(s_pEGFR_ID2_HS746T_HM)          :  + s_pEGFR_ID2_HS746T_HM
          ξ(s_pEGFR_ID2_MKN1_HM)            :  + s_pEGFR_ID2_MKN1_HM
          ξ(s_pEGFR_ID3_HS746T_FM)          :  + s_pEGFR_ID3_HS746T_FM
          ξ(s_pEGFR_ID3_MKN1_FM)            :  + s_pEGFR_ID3_MKN1_FM
          ξ(s_pEGFR_ID4_HS746T_HM_3min)     :  + s_pEGFR_ID4_HS746T_HM_3min
          ξ(s_pEGFR_ID4_MKN1_HM_3min)       :  + s_pEGFR_ID4_MKN1_HM_3min
          ξ(s_pEGFR_ID5_MKN1_FM_15min)      :  + s_pEGFR_ID5_MKN1_FM_15min
          ξ(s_pEGFR_ID5_MKN1_FM_1min)       :  + s_pEGFR_ID5_MKN1_FM_1min
          ξ(s_pEGFR_ID5_MKN1_FM_240min)     :  + s_pEGFR_ID5_MKN1_FM_240min
          ξ(s_pEGFR_ID5_MKN1_FM_3min)       :  + s_pEGFR_ID5_MKN1_FM_3min
          ξ(s_pEGFR_ID6_MKN1_HM_15min)      :  + s_pEGFR_ID6_MKN1_HM_15min
          ξ(s_pEGFR_ID6_MKN1_HM_1min)       :  + s_pEGFR_ID6_MKN1_HM_1min
          ξ(s_pEGFR_ID6_MKN1_HM_240min)     :  + s_pEGFR_ID6_MKN1_HM_240min
          ξ(s_pEGFR_ID6_MKN1_HM_3min)       :  + s_pEGFR_ID6_MKN1_HM_3min
          ξ(s_pEGFR_ID7_HS746T_FM_15min)    :  + s_pEGFR_ID7_HS746T_FM_15min
          ξ(s_pEGFR_ID7_HS746T_FM_1min)     :  + s_pEGFR_ID7_HS746T_FM_1min
          ξ(s_pEGFR_ID7_HS746T_FM_240min)   :  + s_pEGFR_ID7_HS746T_FM_240min
          ξ(s_pEGFR_ID7_HS746T_FM_3min)     :  + s_pEGFR_ID7_HS746T_FM_3min
          ξ(s_pEGFR_ID8_HS746T_HM_15min)    :  + s_pEGFR_ID8_HS746T_HM_15min
          ξ(s_pEGFR_ID8_HS746T_HM_1min)     :  + s_pEGFR_ID8_HS746T_HM_1min
          ξ(s_pEGFR_ID8_HS746T_HM_240min)   :  + s_pEGFR_ID8_HS746T_HM_240min
          ξ(s_pEGFR_ID8_HS746T_HM_3min)     :  + s_pEGFR_ID8_HS746T_HM_3min
          ξ(s_pEGFR_ID9_HS746T_FM)          :  + s_pEGFR_ID9_HS746T_FM
          ξ(s_pEGFR_ID9_HS746T_HM_30EGF)    :  + s_pEGFR_ID9_HS746T_HM_30EGF
          ξ(s_pEGFR_ID9_HS746T_HM_5EGF)     :  + s_pEGFR_ID9_HS746T_HM_5EGF
          ξ(s_pEGFR_ID9b_MKN1_HM_1EGF)      :  + s_pEGFR_ID9b_MKN1_HM_1EGF
          ξ(s_pEGFR_ID9b_MKN1_HM_5EGF)      :  + s_pEGFR_ID9b_MKN1_HM_5EGF
          ξ(xi_kdim_MMET)                   :  + xi_kdim_MMET
          ξ(xi_kdim_MMET_EGFR)              :  + xi_kdim_MMET_EGFR

     X₂   (exact)
          ξ(RAStotal__MKN1_fm) :  + RAStotal__MKN1_fm
          ξ(ka_MAPK__MKN1)     :  - ka_MAPK__MKN1

     X₃   (exact)
          ξ(MAPKtotal__MKN1_fm)             :  + MAPKtotal__MKN1_fm
          ξ(s_pMAPK_ID10_HS746T_FM_EGF)     :  - s_pMAPK_ID10_HS746T_FM_EGF
          ξ(s_pMAPK_ID10_HS746T_FM_EGF_CET) :  - s_pMAPK_ID10_HS746T_FM_EGF_CET
          ξ(s_pMAPK_ID12_MKN1_FM_HM)        :  - s_pMAPK_ID12_MKN1_FM_HM
          ξ(s_pMAPK_ID2_HS746T_HM)          :  - s_pMAPK_ID2_HS746T_HM
          ξ(s_pMAPK_ID2_MKN1_HM)            :  - s_pMAPK_ID2_MKN1_HM
          ξ(s_pMAPK_ID5_MKN1_FM_15min)      :  - s_pMAPK_ID5_MKN1_FM_15min
          ξ(s_pMAPK_ID5_MKN1_FM_1min)       :  - s_pMAPK_ID5_MKN1_FM_1min
          ξ(s_pMAPK_ID5_MKN1_FM_240min)     :  - s_pMAPK_ID5_MKN1_FM_240min
          ξ(s_pMAPK_ID5_MKN1_FM_3min)       :  - s_pMAPK_ID5_MKN1_FM_3min
          ξ(s_pMAPK_ID7_HS746T_FM_15min)    :  - s_pMAPK_ID7_HS746T_FM_15min
          ξ(s_pMAPK_ID7_HS746T_FM_1min)     :  - s_pMAPK_ID7_HS746T_FM_1min
          ξ(s_pMAPK_ID7_HS746T_FM_240min)   :  - s_pMAPK_ID7_HS746T_FM_240min
          ξ(s_pMAPK_ID7_HS746T_FM_3min)     :  - s_pMAPK_ID7_HS746T_FM_3min
          ξ(s_pMAPK_ID8_HS746T_HM_15min)    :  - s_pMAPK_ID8_HS746T_HM_15min
          ξ(s_pMAPK_ID8_HS746T_HM_1min)     :  - s_pMAPK_ID8_HS746T_HM_1min
          ξ(s_pMAPK_ID8_HS746T_HM_240min)   :  - s_pMAPK_ID8_HS746T_HM_240min
          ξ(s_pMAPK_ID8_HS746T_HM_3min)     :  - s_pMAPK_ID8_HS746T_HM_3min
          ξ(s_pMAPK_ID9_HS746T_FM)          :  - s_pMAPK_ID9_HS746T_FM
          ξ(s_pMAPK_ID9_HS746T_HM_30EGF)    :  - s_pMAPK_ID9_HS746T_HM_30EGF
          ξ(s_pMAPK_ID9_HS746T_HM_5EGF)     :  - s_pMAPK_ID9_HS746T_HM_5EGF
          ξ(s_pMAPK_ID9b_MKN1_HM_1EGF)      :  - s_pMAPK_ID9b_MKN1_HM_1EGF
          ξ(s_pMAPK_ID9b_MKN1_HM_5EGF)      :  - s_pMAPK_ID9b_MKN1_HM_5EGF

     X₄   (exact)
          ξ(MPI3Ktotal__MKN1_fm)  :  + MPI3Ktotal__MKN1_fm
          ξ(PI3Ktotal__HS746T_fm) :  + PI3Ktotal__HS746T_fm
          ξ(ka_AKT__MKN1)         :  - ka_AKT__MKN1

     X₅   (exact)
          ξ(AKTtotal__MKN1_fm)           :  + AKTtotal__MKN1_fm
          ξ(s_pAKT_ID12_MKN1_FM_HM)      :  - s_pAKT_ID12_MKN1_FM_HM
          ξ(s_pAKT_ID2_HS746T_HM)        :  - s_pAKT_ID2_HS746T_HM
          ξ(s_pAKT_ID2_MKN1_HM)          :  - s_pAKT_ID2_MKN1_HM
          ξ(s_pAKT_ID5_MKN1_FM_15min)    :  - s_pAKT_ID5_MKN1_FM_15min
          ξ(s_pAKT_ID5_MKN1_FM_1min)     :  - s_pAKT_ID5_MKN1_FM_1min
          ξ(s_pAKT_ID5_MKN1_FM_240min)   :  - s_pAKT_ID5_MKN1_FM_240min
          ξ(s_pAKT_ID5_MKN1_FM_3min)     :  - s_pAKT_ID5_MKN1_FM_3min
          ξ(s_pAKT_ID7_HS746T_FM_15min)  :  - s_pAKT_ID7_HS746T_FM_15min
          ξ(s_pAKT_ID7_HS746T_FM_1min)   :  - s_pAKT_ID7_HS746T_FM_1min
          ξ(s_pAKT_ID7_HS746T_FM_240min) :  - s_pAKT_ID7_HS746T_FM_240min
          ξ(s_pAKT_ID7_HS746T_FM_3min)   :  - s_pAKT_ID7_HS746T_FM_3min
          ξ(s_pAKT_ID8_HS746T_HM_15min)  :  - s_pAKT_ID8_HS746T_HM_15min
          ξ(s_pAKT_ID8_HS746T_HM_1min)   :  - s_pAKT_ID8_HS746T_HM_1min
          ξ(s_pAKT_ID8_HS746T_HM_240min) :  - s_pAKT_ID8_HS746T_HM_240min
          ξ(s_pAKT_ID8_HS746T_HM_3min)   :  - s_pAKT_ID8_HS746T_HM_3min
          ξ(s_pAKT_ID9_HS746T_FM)        :  - s_pAKT_ID9_HS746T_FM
          ξ(s_pAKT_ID9_HS746T_HM_30EGF)  :  - s_pAKT_ID9_HS746T_HM_30EGF
          ξ(s_pAKT_ID9_HS746T_HM_5EGF)   :  - s_pAKT_ID9_HS746T_HM_5EGF

     X₆   (exact)
          ξ(kdim_MMET)    :  + kdim_MMET
          ξ(xi_kdim_MMET) :  - xi_kdim_MMET

     X₇   (exact)
          ξ(kdim_MMET_EGFR)    :  + kdim_MMET_EGFR
          ξ(xi_kdim_MMET_EGFR) :  - xi_kdim_MMET_EGFR

     X₈   (exact)
          ξ(kpho_MMET)    :  + kpho_MMET
          ξ(xi_kpho_MMET) :  - xi_kpho_MMET

     X₉   (exact)
          ξ(kpho_MMET_EGFR)    :  + kpho_MMET_EGFR
          ξ(xi_kpho_MMET_EGFR) :  - xi_kpho_MMET_EGFR

   Translations:
     X₁₀  (exact)
          ξ(d_RAStotal__MKN1_2_HS746T) :  + 1
          ξ(d_ka_MAPK__MKN1_2_HS746T)  :  - 1

   Curved:
     X₁₁  (exact)
          ξ(MPI3Ktotal__MKN1_fm)     :  + MPI3Ktotal__MKN1_fm
          ξ(d_ka_AKT__MKN1_2_HS746T) :  + 1
          ξ(ka_AKT__MKN1)            :  - ka_AKT__MKN1

     X₁₂  (exact)
          ξ(d_AKTtotal__MKN1_2_HS746T)   :  + 1
          ξ(s_pAKT_ID2_HS746T_HM)        :  - s_pAKT_ID2_HS746T_HM
          ξ(s_pAKT_ID7_HS746T_FM_15min)  :  - s_pAKT_ID7_HS746T_FM_15min
          ξ(s_pAKT_ID7_HS746T_FM_1min)   :  - s_pAKT_ID7_HS746T_FM_1min
          ξ(s_pAKT_ID7_HS746T_FM_240min) :  - s_pAKT_ID7_HS746T_FM_240min
          ξ(s_pAKT_ID7_HS746T_FM_3min)   :  - s_pAKT_ID7_HS746T_FM_3min
          ξ(s_pAKT_ID8_HS746T_HM_15min)  :  - s_pAKT_ID8_HS746T_HM_15min
          ξ(s_pAKT_ID8_HS746T_HM_1min)   :  - s_pAKT_ID8_HS746T_HM_1min
          ξ(s_pAKT_ID8_HS746T_HM_240min) :  - s_pAKT_ID8_HS746T_HM_240min
          ξ(s_pAKT_ID8_HS746T_HM_3min)   :  - s_pAKT_ID8_HS746T_HM_3min
          ξ(s_pAKT_ID9_HS746T_FM)        :  - s_pAKT_ID9_HS746T_FM
          ξ(s_pAKT_ID9_HS746T_HM_30EGF)  :  - s_pAKT_ID9_HS746T_HM_30EGF
          ξ(s_pAKT_ID9_HS746T_HM_5EGF)   :  - s_pAKT_ID9_HS746T_HM_5EGF

     X₁₃  (exact)
          ξ(d_MAPKtotal__MKN1_2_HS746T)     :  + 1
          ξ(s_pMAPK_ID10_HS746T_FM_EGF)     :  - s_pMAPK_ID10_HS746T_FM_EGF
          ξ(s_pMAPK_ID10_HS746T_FM_EGF_CET) :  - s_pMAPK_ID10_HS746T_FM_EGF_CET
          ξ(s_pMAPK_ID2_HS746T_HM)          :  - s_pMAPK_ID2_HS746T_HM
          ξ(s_pMAPK_ID7_HS746T_FM_15min)    :  - s_pMAPK_ID7_HS746T_FM_15min
          ξ(s_pMAPK_ID7_HS746T_FM_1min)     :  - s_pMAPK_ID7_HS746T_FM_1min
          ξ(s_pMAPK_ID7_HS746T_FM_240min)   :  - s_pMAPK_ID7_HS746T_FM_240min
          ξ(s_pMAPK_ID7_HS746T_FM_3min)     :  - s_pMAPK_ID7_HS746T_FM_3min
          ξ(s_pMAPK_ID8_HS746T_HM_15min)    :  - s_pMAPK_ID8_HS746T_HM_15min
          ξ(s_pMAPK_ID8_HS746T_HM_1min)     :  - s_pMAPK_ID8_HS746T_HM_1min
          ξ(s_pMAPK_ID8_HS746T_HM_240min)   :  - s_pMAPK_ID8_HS746T_HM_240min
          ξ(s_pMAPK_ID8_HS746T_HM_3min)     :  - s_pMAPK_ID8_HS746T_HM_3min
          ξ(s_pMAPK_ID9_HS746T_FM)          :  - s_pMAPK_ID9_HS746T_FM
          ξ(s_pMAPK_ID9_HS746T_HM_30EGF)    :  - s_pMAPK_ID9_HS746T_HM_30EGF
          ξ(s_pMAPK_ID9_HS746T_HM_5EGF)     :  - s_pMAPK_ID9_HS746T_HM_5EGF

     X₁₄  (exact)
          ξ(d_ki_PI3K__MKN1_2_HS746T) :  + 1
          ξ(ki_PI3K__MKN1)            :  - ki_PI3K__MKN1
          ξ(xi_ki_MPI3K)              :  + xi_ki_MPI3K

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 14 of 14 directions.

   Trafo (non-identity entries)
     AKTtotal__MKN1_fm              = 1
     MAPKtotal__MKN1_fm             = 1
     MPI3Ktotal__MKN1_fm            = q_2
     PI3Ktotal__HS746T_fm           = 1
     RAStotal__MKN1_fm              = 1
     d_AKTtotal__MKN1_2_HS746T      = q_4
     d_MAPKtotal__MKN1_2_HS746T     = q_16
     d_RAStotal__MKN1_2_HS746T      = 0
     d_ka_AKT__MKN1_2_HS746T        = 0
     d_ka_MAPK__MKN1_2_HS746T       = q_1
     d_ki_PI3K__MKN1_2_HS746T       = 0
     ka_AKT__MKN1                   = q_3
     ka_PI3K__pEGFR_EGF_2           = 1
     kdim_MMET                      = 1
     kdim_MMET_EGFR                 = 1
     ki_PI3K__MKN1                  = q_30
     kpho_MMET                      = 1
     kpho_MMET_EGFR                 = 1
     s_pAKT_ID2_HS746T_HM           = 1
     s_pAKT_ID7_HS746T_FM_15min     = q_5
     s_pAKT_ID7_HS746T_FM_1min      = q_6
     s_pAKT_ID7_HS746T_FM_240min    = q_7
     s_pAKT_ID7_HS746T_FM_3min      = q_8
     s_pAKT_ID8_HS746T_HM_15min     = q_9
     s_pAKT_ID8_HS746T_HM_1min      = q_10
     s_pAKT_ID8_HS746T_HM_240min    = q_11
     s_pAKT_ID8_HS746T_HM_3min      = q_12
     s_pAKT_ID9_HS746T_FM           = q_13
     s_pAKT_ID9_HS746T_HM_30EGF     = q_14
     s_pAKT_ID9_HS746T_HM_5EGF      = q_15
     s_pMAPK_ID10_HS746T_FM_EGF     = 1
     s_pMAPK_ID10_HS746T_FM_EGF_CET = q_17
     s_pMAPK_ID2_HS746T_HM          = q_18
     s_pMAPK_ID7_HS746T_FM_15min    = q_19
     s_pMAPK_ID7_HS746T_FM_1min     = q_20
     s_pMAPK_ID7_HS746T_FM_240min   = q_21
     s_pMAPK_ID7_HS746T_FM_3min     = q_22
     s_pMAPK_ID8_HS746T_HM_15min    = q_23
     s_pMAPK_ID8_HS746T_HM_1min     = q_24
     s_pMAPK_ID8_HS746T_HM_240min   = q_25
     s_pMAPK_ID8_HS746T_HM_3min     = q_26
     s_pMAPK_ID9_HS746T_FM          = q_27
     s_pMAPK_ID9_HS746T_HM_30EGF    = q_28
     s_pMAPK_ID9_HS746T_HM_5EGF     = q_29
     xi_ki_MPI3K                    = q_31

   Invariants:
     q_1  = d_RAStotal__MKN1_2_HS746T + d_ka_MAPK__MKN1_2_HS746T        [real-
            valued]
     q_2  = MPI3Ktotal__MKN1_fm*exp(-d_ka_AKT__MKN1_2_HS746T)
     q_3  = ka_AKT__MKN1*exp(d_ka_AKT__MKN1_2_HS746T)
     q_4  = d_AKTtotal__MKN1_2_HS746T + log(s_pAKT_ID2_HS746T_HM)        [real-
            valued]
     q_5  = s_pAKT_ID7_HS746T_FM_15min/s_pAKT_ID2_HS746T_HM
     q_6  = s_pAKT_ID7_HS746T_FM_1min/s_pAKT_ID2_HS746T_HM
     q_7  = s_pAKT_ID7_HS746T_FM_240min/s_pAKT_ID2_HS746T_HM
     q_8  = s_pAKT_ID7_HS746T_FM_3min/s_pAKT_ID2_HS746T_HM
     q_9  = s_pAKT_ID8_HS746T_HM_15min/s_pAKT_ID2_HS746T_HM
     q_10 = s_pAKT_ID8_HS746T_HM_1min/s_pAKT_ID2_HS746T_HM
     q_11 = s_pAKT_ID8_HS746T_HM_240min/s_pAKT_ID2_HS746T_HM
     q_12 = s_pAKT_ID8_HS746T_HM_3min/s_pAKT_ID2_HS746T_HM
     q_13 = s_pAKT_ID9_HS746T_FM/s_pAKT_ID2_HS746T_HM
     q_14 = s_pAKT_ID9_HS746T_HM_30EGF/s_pAKT_ID2_HS746T_HM
     q_15 = s_pAKT_ID9_HS746T_HM_5EGF/s_pAKT_ID2_HS746T_HM
     q_16 = d_MAPKtotal__MKN1_2_HS746T + log(s_pMAPK_ID10_HS746T_FM_EGF)
            [real-valued]
     q_17 = s_pMAPK_ID10_HS746T_FM_EGF_CET/s_pMAPK_ID10_HS746T_FM_EGF
     q_18 = s_pMAPK_ID2_HS746T_HM/s_pMAPK_ID10_HS746T_FM_EGF
     q_19 = s_pMAPK_ID7_HS746T_FM_15min/s_pMAPK_ID10_HS746T_FM_EGF
     q_20 = s_pMAPK_ID7_HS746T_FM_1min/s_pMAPK_ID10_HS746T_FM_EGF
     q_21 = s_pMAPK_ID7_HS746T_FM_240min/s_pMAPK_ID10_HS746T_FM_EGF
     q_22 = s_pMAPK_ID7_HS746T_FM_3min/s_pMAPK_ID10_HS746T_FM_EGF
     q_23 = s_pMAPK_ID8_HS746T_HM_15min/s_pMAPK_ID10_HS746T_FM_EGF
     q_24 = s_pMAPK_ID8_HS746T_HM_1min/s_pMAPK_ID10_HS746T_FM_EGF
     q_25 = s_pMAPK_ID8_HS746T_HM_240min/s_pMAPK_ID10_HS746T_FM_EGF
     q_26 = s_pMAPK_ID8_HS746T_HM_3min/s_pMAPK_ID10_HS746T_FM_EGF
     q_27 = s_pMAPK_ID9_HS746T_FM/s_pMAPK_ID10_HS746T_FM_EGF
     q_28 = s_pMAPK_ID9_HS746T_HM_30EGF/s_pMAPK_ID10_HS746T_FM_EGF
     q_29 = s_pMAPK_ID9_HS746T_HM_5EGF/s_pMAPK_ID10_HS746T_FM_EGF
     q_30 = ki_PI3K__MKN1*exp(d_ki_PI3K__MKN1_2_HS746T)
     q_31 = xi_ki_MPI3K*exp(-d_ki_PI3K__MKN1_2_HS746T)
     [real-valued] takes both signs on the declared domain; fit it linearly, not on a log scale

   Sections:
     {X₁, X₆, X₇}  ka_PI3K__pEGFR_EGF_2 = 1, kdim_MMET = 1, kdim_MMET_EGFR = 1
     {X₂}          RAStotal__MKN1_fm = 1
     {X₃}          MAPKtotal__MKN1_fm = 1
     {X₄}          PI3Ktotal__HS746T_fm = 1
     {X₅}          AKTtotal__MKN1_fm = 1
     {X₈}          kpho_MMET = 1
     {X₉}          kpho_MMET_EGFR = 1
     {X₁₀}         d_RAStotal__MKN1_2_HS746T = 0
     {X₁₁}         d_ka_AKT__MKN1_2_HS746T = 0
     {X₁₂}         s_pAKT_ID2_HS746T_HM = 1
     {X₁₃}         s_pMAPK_ID10_HS746T_FM_EGF = 1
     {X₁₄}         d_ki_PI3K__MKN1_2_HS746T = 0
     summary(detailed=True) explains each section.

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt EGFR = -343*CET_level_si_input*EGFR*kbin_EGFR_CET/50 - 161*EGFR*EGF_level_si_input*kbin_EGFR_EGF/1000 - EGFR*MMET*kdim_MMET_EGFR*xi_kdim_MMET_EGFR - EGFR*kdeg_membran__MKN1*exp(HS746T*d_kdeg_membran__MKN1_2_HS746T) + EGFR_CET*KD_EGFR_CET*kbin_EGFR_CET + EGFR_EGF*KD_EGFR_EGF*kbin_EGFR_EGF + 2*kexp_pEGFR_EGF_2_i__MKN1*pEGFR_EGF_2_i*exp(HS746T*d_kexp_pEGFR_EGF_2_i__MKN1_2_HS746T) + kexp_pEGFR_EGF_2_i__MKN1*pMMET_pEGFR_i*xi_kexp_pMMET_pEGFR_i*exp(HS746T*d_kexp_pEGFR_EGF_2_i__MKN1_2_HS746T) + ksyn_EGFR__MKN1_fm*exp(HS746T*d_ksyn_EGFR__MKN1_2_HS746T + d_ksyn_EGFR__fm_2_hm*hunger_medium)
   d/dt EGFR_CET = 343*CET_level_si_input*EGFR*kbin_EGFR_CET/50 - EGFR_CET*KD_EGFR_CET*kbin_EGFR_CET - EGFR_CET*kdeg_membran__MKN1*exp(HS746T*d_kdeg_membran__MKN1_2_HS746T)
   d/dt EGFR_EGF = 161*EGFR*EGF_level_si_input*kbin_EGFR_EGF/1000 - 2*EGFR_EGF^2*kdim_EGFR_EGF - EGFR_EGF*KD_EGFR_EGF*kbin_EGFR_EGF - EGFR_EGF*kdeg_membran__MKN1*exp(HS746T*d_kdeg_membran__MKN1_2_HS746T)
   d/dt EGFR_EGF_2 = EGFR_EGF^2*kdim_EGFR_EGF - EGFR_EGF_2*kdeg_membran__MKN1*exp(HS746T*d_kdeg_membran__MKN1_2_HS746T) - EGFR_EGF_2*kpho_EGFR_EGF
   d/dt pEGFR_EGF_2 = EGFR_EGF_2*kpho_EGFR_EGF - kimp_pEGFR_EGF_2__MKN1*pEGFR_EGF_2*exp(HS746T*d_kimp_pEGFR_EGF_2__MKN1_2_HS746T)
   d/dt pEGFR_EGF_2_i = -kdeg_pEGFR_EGF_2_i__MKN1*pEGFR_EGF_2_i*exp(HS746T*d_kdeg_pEGFR_EGF_2_i__MKN1_2_HS746T) - kexp_pEGFR_EGF_2_i__MKN1*pEGFR_EGF_2_i*exp(HS746T*d_kexp_pEGFR_EGF_2_i__MKN1_2_HS746T) + kimp_pEGFR_EGF_2__MKN1*pEGFR_EGF_2*exp(HS746T*d_kimp_pEGFR_EGF_2__MKN1_2_HS746T)
   d/dt MMET = -EGFR*MMET*kdim_MMET_EGFR*xi_kdim_MMET_EGFR + HS746T*ksyn_MMET__HS746T_fm*exp(d_ksyn_MMET__fm_2_hm*hunger_medium) - 2*MMET^2*kdim_MMET*xi_kdim_MMET - MMET*kdeg_membran__MKN1*exp(HS746T*d_kdeg_membran__MKN1_2_HS746T) + 2*kexp_pEGFR_EGF_2_i__MKN1*pMMET_2_i*xi_kexp_pMMET_2_i*exp(HS746T*d_kexp_pEGFR_EGF_2_i__MKN1_2_HS746T) + kexp_pEGFR_EGF_2_i__MKN1*pMMET_pEGFR_i*xi_kexp_pMMET_pEGFR_i*exp(HS746T*d_kexp_pEGFR_EGF_2_i__MKN1_2_HS746T)
   d/dt MMET_2 = MMET^2*kdim_MMET*xi_kdim_MMET - MMET_2*kdeg_membran__MKN1*exp(HS746T*d_kdeg_membran__MKN1_2_HS746T) - MMET_2*kpho_MMET*xi_kpho_MMET
   d/dt pMMET_2 = MMET_2*kpho_MMET*xi_kpho_MMET - kimp_pEGFR_EGF_2__MKN1*pMMET_2*xi_kimp_pMMET_2*exp(HS746T*d_kimp_pEGFR_EGF_2__MKN1_2_HS746T)
   d/dt pMMET_2_i = -kdeg_pEGFR_EGF_2_i__MKN1*pMMET_2_i*xi_kdeg_pMMET_2_i*exp(HS746T*d_kdeg_pEGFR_EGF_2_i__MKN1_2_HS746T) - kexp_pEGFR_EGF_2_i__MKN1*pMMET_2_i*xi_kexp_pMMET_2_i*exp(HS746T*d_kexp_pEGFR_EGF_2_i__MKN1_2_HS746T) + kimp_pEGFR_EGF_2__MKN1*pMMET_2*xi_kimp_pMMET_2*exp(HS746T*d_kimp_pEGFR_EGF_2__MKN1_2_HS746T)
   d/dt MMET_EGFR = EGFR*MMET*kdim_MMET_EGFR*xi_kdim_MMET_EGFR - MMET_EGFR*kdeg_membran__MKN1*exp(HS746T*d_kdeg_membran__MKN1_2_HS746T) - MMET_EGFR*kpho_MMET_EGFR*xi_kpho_MMET_EGFR
   d/dt pMMET_pEGFR = MMET_EGFR*kpho_MMET_EGFR*xi_kpho_MMET_EGFR - kimp_pEGFR_EGF_2__MKN1*pMMET_pEGFR*xi_kimp_pMMET_pEGFR*exp(HS746T*d_kimp_pEGFR_EGF_2__MKN1_2_HS746T)
   d/dt pMMET_pEGFR_i = -kdeg_pEGFR_EGF_2_i__MKN1*pMMET_pEGFR_i*xi_kdeg_pMMET_pEGFR_i*exp(HS746T*d_kdeg_pEGFR_EGF_2_i__MKN1_2_HS746T) - kexp_pEGFR_EGF_2_i__MKN1*pMMET_pEGFR_i*xi_kexp_pMMET_pEGFR_i*exp(HS746T*d_kexp_pEGFR_EGF_2_i__MKN1_2_HS746T) + kimp_pEGFR_EGF_2__MKN1*pMMET_pEGFR*xi_kimp_pMMET_pEGFR*exp(HS746T*d_kimp_pEGFR_EGF_2__MKN1_2_HS746T)
   d/dt RAS_GTP = -RAS_GTP*ka_RAS__basal__MKN1*exp(HS746T*d_ka_RAS__basal__MKN1_2_HS746T) - RAS_GTP*ka_RAS__pEGFR_EGF_2__MKN1*pEGFR_EGF_2*exp(HS746T*d_ka_RAS__pEGFR_EGF_2__MKN1_2_HS746T) - RAS_GTP*ka_RAS__pEGFR_EGF_2__MKN1*pEGFR_EGF_2_i*exp(HS746T*d_ka_RAS__pEGFR_EGF_2__MKN1_2_HS746T) - RAS_GTP*ka_RAS__pEGFR_EGF_2__MKN1*pMMET_2*xi_ka_RAS_pMMET_2*exp(HS746T*d_ka_RAS__pEGFR_EGF_2__MKN1_2_HS746T) - RAS_GTP*ka_RAS__pEGFR_EGF_2__MKN1*pMMET_2_i*xi_ka_RAS_pMMET_2*exp(HS746T*d_ka_RAS__pEGFR_EGF_2__MKN1_2_HS746T) - RAS_GTP*ka_RAS__pEGFR_EGF_2__MKN1*pMMET_pEGFR*xi_ka_RAS_pMMET_pEGFR*exp(HS746T*d_ka_RAS__pEGFR_EGF_2__MKN1_2_HS746T) - RAS_GTP*ka_RAS__pEGFR_EGF_2__MKN1*pMMET_pEGFR_i*xi_ka_RAS_pMMET_pEGFR*exp(HS746T*d_ka_RAS__pEGFR_EGF_2__MKN1_2_HS746T) - RAS_GTP*ki_RAS__MKN1*exp(HS746T*d_ki_RAS__MKN1_2_HS746T) + RAStotal__MKN1_fm*ka_RAS__basal__MKN1*exp(HS746T*d_ka_RAS__basal__MKN1_2_HS746T)*exp(HS746T*d_RAStotal__MKN1_2_HS746T + d_RAStotal__fm_2_hm*hunger_medium) + RAStotal__MKN1_fm*ka_RAS__pEGFR_EGF_2__MKN1*pEGFR_EGF_2*exp(HS746T*d_ka_RAS__pEGFR_EGF_2__MKN1_2_HS746T)*exp(HS746T*d_RAStotal__MKN1_2_HS746T + d_RAStotal__fm_2_hm*hunger_medium) + RAStotal__MKN1_fm*ka_RAS__pEGFR_EGF_2__MKN1*pEGFR_EGF_2_i*exp(HS746T*d_ka_RAS__pEGFR_EGF_2__MKN1_2_HS746T)*exp(HS746T*d_RAStotal__MKN1_2_HS746T + d_RAStotal__fm_2_hm*hunger_medium) + RAStotal__MKN1_fm*ka_RAS__pEGFR_EGF_2__MKN1*pMMET_2*xi_ka_RAS_pMMET_2*exp(HS746T*d_ka_RAS__pEGFR_EGF_2__MKN1_2_HS746T)*exp(HS746T*d_RAStotal__MKN1_2_HS746T + d_RAStotal__fm_2_hm*hunger_medium) + RAStotal__MKN1_fm*ka_RAS__pEGFR_EGF_2__MKN1*pMMET_2_i*xi_ka_RAS_pMMET_2*exp(HS746T*d_ka_RAS__pEGFR_EGF_2__MKN1_2_HS746T)*exp(HS746T*d_RAStotal__MKN1_2_HS746T + d_RAStotal__fm_2_hm*hunger_medium) + RAStotal__MKN1_fm*ka_RAS__pEGFR_EGF_2__MKN1*pMMET_pEGFR*xi_ka_RAS_pMMET_pEGFR*exp(HS746T*d_ka_RAS__pEGFR_EGF_2__MKN1_2_HS746T)*exp(HS746T*d_RAStotal__MKN1_2_HS746T + d_RAStotal__fm_2_hm*hunger_medium) + RAStotal__MKN1_fm*ka_RAS__pEGFR_EGF_2__MKN1*pMMET_pEGFR_i*xi_ka_RAS_pMMET_pEGFR*exp(HS746T*d_ka_RAS__pEGFR_EGF_2__MKN1_2_HS746T)*exp(HS746T*d_RAStotal__MKN1_2_HS746T + d_RAStotal__fm_2_hm*hunger_medium)
   d/dt pMAPK = MAPKtotal__MKN1_fm*RAS_GTP*ka_MAPK__MKN1*exp(HS746T*d_ka_MAPK__MKN1_2_HS746T)*exp(HS746T*d_MAPKtotal__MKN1_2_HS746T + d_MAPKtotal__fm_2_hm*hunger_medium) - RAS_GTP*ka_MAPK__MKN1*pMAPK*exp(HS746T*d_ka_MAPK__MKN1_2_HS746T) - ki_MAPK*pMAPK
   d/dt pPI3K = HS746T*PI3Ktotal__HS746T_fm*ka_PI3K__basal*exp(d_PI3Ktotal__fm_2_hm*hunger_medium) + HS746T*PI3Ktotal__HS746T_fm*ka_PI3K__pEGFR_EGF_2*pEGFR_EGF_2*exp(d_PI3Ktotal__fm_2_hm*hunger_medium) + HS746T*PI3Ktotal__HS746T_fm*ka_PI3K__pEGFR_EGF_2*pEGFR_EGF_2_i*exp(d_PI3Ktotal__fm_2_hm*hunger_medium) + HS746T*PI3Ktotal__HS746T_fm*ka_PI3K__pEGFR_EGF_2*pMMET_2*xi_ka_PI3K_pMMET_2*exp(d_PI3Ktotal__fm_2_hm*hunger_medium) + HS746T*PI3Ktotal__HS746T_fm*ka_PI3K__pEGFR_EGF_2*pMMET_2_i*xi_ka_PI3K_pMMET_2*exp(d_PI3Ktotal__fm_2_hm*hunger_medium) + HS746T*PI3Ktotal__HS746T_fm*ka_PI3K__pEGFR_EGF_2*pMMET_pEGFR*xi_ka_PI3K_pMMET_pEGFR*exp(d_PI3Ktotal__fm_2_hm*hunger_medium) + HS746T*PI3Ktotal__HS746T_fm*ka_PI3K__pEGFR_EGF_2*pMMET_pEGFR_i*xi_ka_PI3K_pMMET_pEGFR*exp(d_PI3Ktotal__fm_2_hm*hunger_medium) - ka_PI3K__basal*pPI3K - ka_PI3K__pEGFR_EGF_2*pEGFR_EGF_2*pPI3K - ka_PI3K__pEGFR_EGF_2*pEGFR_EGF_2_i*pPI3K - ka_PI3K__pEGFR_EGF_2*pMMET_2*pPI3K*xi_ka_PI3K_pMMET_2 - ka_PI3K__pEGFR_EGF_2*pMMET_2_i*pPI3K*xi_ka_PI3K_pMMET_2 - ka_PI3K__pEGFR_EGF_2*pMMET_pEGFR*pPI3K*xi_ka_PI3K_pMMET_pEGFR - ka_PI3K__pEGFR_EGF_2*pMMET_pEGFR_i*pPI3K*xi_ka_PI3K_pMMET_pEGFR - ki_PI3K__MKN1*pPI3K*exp(HS746T*d_ki_PI3K__MKN1_2_HS746T)
   d/dt pMPI3K = MKN1*MPI3Ktotal__MKN1_fm*ka_PI3K__basal*exp(d_MPI3Ktotal__fm_2_hm*hunger_medium) + MKN1*MPI3Ktotal__MKN1_fm*ka_PI3K__pEGFR_EGF_2*pEGFR_EGF_2*exp(d_MPI3Ktotal__fm_2_hm*hunger_medium) + MKN1*MPI3Ktotal__MKN1_fm*ka_PI3K__pEGFR_EGF_2*pEGFR_EGF_2_i*exp(d_MPI3Ktotal__fm_2_hm*hunger_medium) + MKN1*MPI3Ktotal__MKN1_fm*ka_PI3K__pEGFR_EGF_2*pMMET_2*xi_ka_PI3K_pMMET_2*exp(d_MPI3Ktotal__fm_2_hm*hunger_medium) + MKN1*MPI3Ktotal__MKN1_fm*ka_PI3K__pEGFR_EGF_2*pMMET_2_i*xi_ka_PI3K_pMMET_2*exp(d_MPI3Ktotal__fm_2_hm*hunger_medium) + MKN1*MPI3Ktotal__MKN1_fm*ka_PI3K__pEGFR_EGF_2*pMMET_pEGFR*xi_ka_PI3K_pMMET_pEGFR*exp(d_MPI3Ktotal__fm_2_hm*hunger_medium) + MKN1*MPI3Ktotal__MKN1_fm*ka_PI3K__pEGFR_EGF_2*pMMET_pEGFR_i*xi_ka_PI3K_pMMET_pEGFR*exp(d_MPI3Ktotal__fm_2_hm*hunger_medium) - ka_PI3K__basal*pMPI3K - ka_PI3K__pEGFR_EGF_2*pEGFR_EGF_2*pMPI3K - ka_PI3K__pEGFR_EGF_2*pEGFR_EGF_2_i*pMPI3K - ka_PI3K__pEGFR_EGF_2*pMMET_2*pMPI3K*xi_ka_PI3K_pMMET_2 - ka_PI3K__pEGFR_EGF_2*pMMET_2_i*pMPI3K*xi_ka_PI3K_pMMET_2 - ka_PI3K__pEGFR_EGF_2*pMMET_pEGFR*pMPI3K*xi_ka_PI3K_pMMET_pEGFR - ka_PI3K__pEGFR_EGF_2*pMMET_pEGFR_i*pMPI3K*xi_ka_PI3K_pMMET_pEGFR - ki_PI3K__MKN1*pMPI3K*xi_ki_MPI3K*exp(HS746T*d_ki_PI3K__MKN1_2_HS746T)
   d/dt pAKT = AKTtotal__MKN1_fm*ka_AKT__MKN1*pMPI3K*exp(HS746T*d_ka_AKT__MKN1_2_HS746T)*exp(HS746T*d_AKTtotal__MKN1_2_HS746T + d_AKTtotal__fm_2_hm*hunger_medium) + AKTtotal__MKN1_fm*ka_AKT__MKN1*pPI3K*exp(HS746T*d_ka_AKT__MKN1_2_HS746T)*exp(HS746T*d_AKTtotal__MKN1_2_HS746T + d_AKTtotal__fm_2_hm*hunger_medium) - ka_AKT__MKN1*pAKT*pMPI3K*exp(HS746T*d_ka_AKT__MKN1_2_HS746T) - ka_AKT__MKN1*pAKT*pPI3K*exp(HS746T*d_ka_AKT__MKN1_2_HS746T) - ki_AKT__MKN1*pAKT*exp(HS746T*d_ki_AKT__MKN1_2_HS746T)
   d/dt CET_level_si_input = 0
   d/dt EGF_level_si_input = 0

Observables
-----------

.. code-block:: text

   [model1_data1__model1_data10, model1_data1__model1_data11, model1_data1__model1_data12, model1_data1__model1_data7, model1_data1__model1_data8, model1_data1__model1_data9]
   EGFR_ID3_HS746T_FM = s_EGFR_ID3_HS746T_FM*(EGFR + EGFR_CET + EGFR_EGF + 2*EGFR_EGF_2 + MMET_EGFR + 2*pEGFR_EGF_2 + 2*pEGFR_EGF_2_i + pMMET_pEGFR + pMMET_pEGFR_i)
   pEGFR_ID3_HS746T_FM = s_pEGFR_ID3_HS746T_FM*(2*pEGFR_EGF_2 + 2*pEGFR_EGF_2_i + pMMET_pEGFR + pMMET_pEGFR_i)

   [model1_data4__model1_data100, model1_data4__model1_data91, model1_data4__model1_data92, model1_data4__model1_data93, model1_data4__model1_data94, model1_data4__model1_data95, model1_data4__model1_data96, model1_data4__model1_data97, model1_data4__model1_data98, model1_data4__model1_data99]
   pEGFR_ID6_MKN1_HM_15min = s_pEGFR_ID6_MKN1_HM_15min*(2*pEGFR_EGF_2 + 2*pEGFR_EGF_2_i + pMMET_pEGFR + pMMET_pEGFR_i)

   [model1_data4__model1_data101, model1_data4__model1_data102, model1_data4__model1_data103, model1_data4__model1_data104, model1_data4__model1_data105, model1_data4__model1_data106, model1_data4__model1_data107, model1_data4__model1_data108, model1_data4__model1_data109, model1_data4__model1_data110]
   pEGFR_ID6_MKN1_HM_240min = s_pEGFR_ID6_MKN1_HM_240min*(2*pEGFR_EGF_2 + 2*pEGFR_EGF_2_i + pMMET_pEGFR + pMMET_pEGFR_i)

   [model1_data1__model1_data111, model1_data1__model1_data112, model1_data1__model1_data113, model1_data1__model1_data114, model1_data1__model1_data115, model1_data1__model1_data116]
   pAKT_ID7_HS746T_FM_1min = pAKT*s_pAKT_ID7_HS746T_FM_1min
   pEGFR_ID7_HS746T_FM_1min = s_pEGFR_ID7_HS746T_FM_1min*(2*pEGFR_EGF_2 + 2*pEGFR_EGF_2_i + pMMET_pEGFR + pMMET_pEGFR_i)
   pMAPK_ID7_HS746T_FM_1min = pMAPK*s_pMAPK_ID7_HS746T_FM_1min

   [model1_data1__model1_data117, model1_data1__model1_data118, model1_data1__model1_data119, model1_data1__model1_data120, model1_data1__model1_data121, model1_data1__model1_data122]
   pAKT_ID7_HS746T_FM_3min = pAKT*s_pAKT_ID7_HS746T_FM_3min
   pEGFR_ID7_HS746T_FM_3min = s_pEGFR_ID7_HS746T_FM_3min*(2*pEGFR_EGF_2 + 2*pEGFR_EGF_2_i + pMMET_pEGFR + pMMET_pEGFR_i)
   pMAPK_ID7_HS746T_FM_3min = pMAPK*s_pMAPK_ID7_HS746T_FM_3min

   [model1_data1__model1_data123, model1_data1__model1_data124, model1_data1__model1_data125, model1_data1__model1_data126, model1_data1__model1_data127, model1_data1__model1_data128]
   pAKT_ID7_HS746T_FM_15min = pAKT*s_pAKT_ID7_HS746T_FM_15min
   pEGFR_ID7_HS746T_FM_15min = s_pEGFR_ID7_HS746T_FM_15min*(2*pEGFR_EGF_2 + 2*pEGFR_EGF_2_i + pMMET_pEGFR + pMMET_pEGFR_i)
   pMAPK_ID7_HS746T_FM_15min = pMAPK*s_pMAPK_ID7_HS746T_FM_15min

   [model1_data1__model1_data129, model1_data1__model1_data130, model1_data1__model1_data131, model1_data1__model1_data132, model1_data1__model1_data133, model1_data1__model1_data134]
   pAKT_ID7_HS746T_FM_240min = pAKT*s_pAKT_ID7_HS746T_FM_240min
   pEGFR_ID7_HS746T_FM_240min = s_pEGFR_ID7_HS746T_FM_240min*(2*pEGFR_EGF_2 + 2*pEGFR_EGF_2_i + pMMET_pEGFR + pMMET_pEGFR_i)
   pMAPK_ID7_HS746T_FM_240min = pMAPK*s_pMAPK_ID7_HS746T_FM_240min

   [model1_data3__model1_data13, model1_data3__model1_data14, model1_data3__model1_data15, model1_data3__model1_data16, model1_data3__model1_data17, model1_data3__model1_data18]
   EGFR_ID3_MKN1_FM = s_EGFR_ID3_MKN1_FM*(EGFR + EGFR_CET + EGFR_EGF + 2*EGFR_EGF_2 + MMET_EGFR + 2*pEGFR_EGF_2 + 2*pEGFR_EGF_2_i + pMMET_pEGFR + pMMET_pEGFR_i)
   pEGFR_ID3_MKN1_FM = s_pEGFR_ID3_MKN1_FM*(2*pEGFR_EGF_2 + 2*pEGFR_EGF_2_i + pMMET_pEGFR + pMMET_pEGFR_i)

   [model1_data2__model1_data135, model1_data2__model1_data136, model1_data2__model1_data137, model1_data2__model1_data138, model1_data2__model1_data139, model1_data2__model1_data140]
   pAKT_ID8_HS746T_HM_1min = pAKT*s_pAKT_ID8_HS746T_HM_1min
   pEGFR_ID8_HS746T_HM_1min = s_pEGFR_ID8_HS746T_HM_1min*(2*pEGFR_EGF_2 + 2*pEGFR_EGF_2_i + pMMET_pEGFR + pMMET_pEGFR_i)
   pMAPK_ID8_HS746T_HM_1min = pMAPK*s_pMAPK_ID8_HS746T_HM_1min

   [model1_data2__model1_data141, model1_data2__model1_data142, model1_data2__model1_data143, model1_data2__model1_data144, model1_data2__model1_data145, model1_data2__model1_data146]
   pAKT_ID8_HS746T_HM_3min = pAKT*s_pAKT_ID8_HS746T_HM_3min
   pEGFR_ID8_HS746T_HM_3min = s_pEGFR_ID8_HS746T_HM_3min*(2*pEGFR_EGF_2 + 2*pEGFR_EGF_2_i + pMMET_pEGFR + pMMET_pEGFR_i)
   pMAPK_ID8_HS746T_HM_3min = pMAPK*s_pMAPK_ID8_HS746T_HM_3min

   [model1_data2__model1_data147, model1_data2__model1_data148, model1_data2__model1_data149, model1_data2__model1_data150, model1_data2__model1_data151, model1_data2__model1_data152]
   pAKT_ID8_HS746T_HM_15min = pAKT*s_pAKT_ID8_HS746T_HM_15min
   pEGFR_ID8_HS746T_HM_15min = s_pEGFR_ID8_HS746T_HM_15min*(2*pEGFR_EGF_2 + 2*pEGFR_EGF_2_i + pMMET_pEGFR + pMMET_pEGFR_i)
   pMAPK_ID8_HS746T_HM_15min = pMAPK*s_pMAPK_ID8_HS746T_HM_15min

   [model1_data2__model1_data153, model1_data2__model1_data154, model1_data2__model1_data155, model1_data2__model1_data156, model1_data2__model1_data157, model1_data2__model1_data158]
   pAKT_ID8_HS746T_HM_240min = pAKT*s_pAKT_ID8_HS746T_HM_240min
   pEGFR_ID8_HS746T_HM_240min = s_pEGFR_ID8_HS746T_HM_240min*(2*pEGFR_EGF_2 + 2*pEGFR_EGF_2_i + pMMET_pEGFR + pMMET_pEGFR_i)
   pMAPK_ID8_HS746T_HM_240min = pMAPK*s_pMAPK_ID8_HS746T_HM_240min

   [model1_data1__model1_data159]
   pAKT_ID9_HS746T_FM = pAKT*s_pAKT_ID9_HS746T_FM
   pEGFR_ID9_HS746T_FM = s_pEGFR_ID9_HS746T_FM*(2*pEGFR_EGF_2 + 2*pEGFR_EGF_2_i + pMMET_pEGFR + pMMET_pEGFR_i)
   pMAPK_ID9_HS746T_FM = pMAPK*s_pMAPK_ID9_HS746T_FM

   [model1_data2__model1_data160]
   pAKT_ID9_HS746T_HM_5EGF = pAKT*s_pAKT_ID9_HS746T_HM_5EGF
   pEGFR_ID9_HS746T_HM_5EGF = s_pEGFR_ID9_HS746T_HM_5EGF*(2*pEGFR_EGF_2 + 2*pEGFR_EGF_2_i + pMMET_pEGFR + pMMET_pEGFR_i)
   pMAPK_ID9_HS746T_HM_5EGF = pMAPK*s_pMAPK_ID9_HS746T_HM_5EGF

   [model1_data2__model1_data161]
   pAKT_ID9_HS746T_HM_30EGF = pAKT*s_pAKT_ID9_HS746T_HM_30EGF
   pEGFR_ID9_HS746T_HM_30EGF = s_pEGFR_ID9_HS746T_HM_30EGF*(2*pEGFR_EGF_2 + 2*pEGFR_EGF_2_i + pMMET_pEGFR + pMMET_pEGFR_i)
   pMAPK_ID9_HS746T_HM_30EGF = pMAPK*s_pMAPK_ID9_HS746T_HM_30EGF

   [model1_data4__model1_data162]
   pEGFR_ID9b_MKN1_HM_1EGF = s_pEGFR_ID9b_MKN1_HM_1EGF*(2*pEGFR_EGF_2 + 2*pEGFR_EGF_2_i + pMMET_pEGFR + pMMET_pEGFR_i)
   pMAPK_ID9b_MKN1_HM_1EGF = pMAPK*s_pMAPK_ID9b_MKN1_HM_1EGF

   [model1_data4__model1_data163]
   pEGFR_ID9b_MKN1_HM_5EGF = s_pEGFR_ID9b_MKN1_HM_5EGF*(2*pEGFR_EGF_2 + 2*pEGFR_EGF_2_i + pMMET_pEGFR + pMMET_pEGFR_i)
   pMAPK_ID9b_MKN1_HM_5EGF = pMAPK*s_pMAPK_ID9b_MKN1_HM_5EGF

   [model1_data1__model1_data164]
   EGFR_ID10_HS746T_FM_EGF = s_EGFR_ID10_HS746T_FM_EGF*(EGFR + EGFR_CET + EGFR_EGF + 2*EGFR_EGF_2 + MMET_EGFR + 2*pEGFR_EGF_2 + 2*pEGFR_EGF_2_i + pMMET_pEGFR + pMMET_pEGFR_i)
   MMET_ID10_HS746T_FM_EGF = s_MMET_ID10_HS746T_FM_EGF*(MMET + 2*MMET_2 + MMET_EGFR + 2*pMMET_2 + 2*pMMET_2_i + pMMET_pEGFR + pMMET_pEGFR_i)
   pEGFR_ID10_HS746T_FM_EGF = s_pEGFR_ID10_HS746T_FM_EGF*(2*pEGFR_EGF_2 + 2*pEGFR_EGF_2_i + pMMET_pEGFR + pMMET_pEGFR_i)
   pMAPK_ID10_HS746T_FM_EGF = pMAPK*s_pMAPK_ID10_HS746T_FM_EGF

   [model1_data1__model1_data165]
   EGFR_ID10_HS746T_FM_EGF_CET = s_EGFR_ID10_HS746T_FM_EGF_CET*(EGFR + EGFR_CET + EGFR_EGF + 2*EGFR_EGF_2 + MMET_EGFR + 2*pEGFR_EGF_2 + 2*pEGFR_EGF_2_i + pMMET_pEGFR + pMMET_pEGFR_i)
   MMET_ID10_HS746T_FM_EGF_CET = s_MMET_ID10_HS746T_FM_EGF_CET*(MMET + 2*MMET_2 + MMET_EGFR + 2*pMMET_2 + 2*pMMET_2_i + pMMET_pEGFR + pMMET_pEGFR_i)
   pEGFR_ID10_HS746T_FM_EGF_CET = s_pEGFR_ID10_HS746T_FM_EGF_CET*(2*pEGFR_EGF_2 + 2*pEGFR_EGF_2_i + pMMET_pEGFR + pMMET_pEGFR_i)
   pMAPK_ID10_HS746T_FM_EGF_CET = pMAPK*s_pMAPK_ID10_HS746T_FM_EGF_CET

   [model1_data4__model1_data166, model1_data4__model1_data167, model1_data4__model1_data168, model1_data4__model1_data169, model1_data4__model1_data170, model1_data3__model1_data171, model1_data3__model1_data172, model1_data3__model1_data173, model1_data3__model1_data174]
   EGFR_ID12_MKN1_FM_HM = s_EGFR_ID12_MKN1_FM_HM*(EGFR + EGFR_CET + EGFR_EGF + 2*EGFR_EGF_2 + MMET_EGFR + 2*pEGFR_EGF_2 + 2*pEGFR_EGF_2_i + pMMET_pEGFR + pMMET_pEGFR_i)
   pAKT_ID12_MKN1_FM_HM = pAKT*s_pAKT_ID12_MKN1_FM_HM
   pEGFR_ID12_MKN1_FM_HM = s_pEGFR_ID12_MKN1_FM_HM*(2*pEGFR_EGF_2 + 2*pEGFR_EGF_2_i + pMMET_pEGFR + pMMET_pEGFR_i)
   pMAPK_ID12_MKN1_FM_HM = pMAPK*s_pMAPK_ID12_MKN1_FM_HM

   [model1_data2__model1_data19, model1_data2__model1_data20, model1_data2__model1_data21, model1_data2__model1_data22, model1_data2__model1_data23, model1_data2__model1_data24]
   EGFR_ID4_HS746T_HM_3min = s_EGFR_ID4_HS746T_HM_3min*(EGFR + EGFR_CET + EGFR_EGF + 2*EGFR_EGF_2 + MMET_EGFR + 2*pEGFR_EGF_2 + 2*pEGFR_EGF_2_i + pMMET_pEGFR + pMMET_pEGFR_i)
   pEGFR_ID4_HS746T_HM_3min = s_pEGFR_ID4_HS746T_HM_3min*(2*pEGFR_EGF_2 + 2*pEGFR_EGF_2_i + pMMET_pEGFR + pMMET_pEGFR_i)

   [model1_data4__model1_data25, model1_data4__model1_data26, model1_data4__model1_data27, model1_data4__model1_data28, model1_data4__model1_data29, model1_data4__model1_data30]
   EGFR_ID4_MKN1_HM_3min = s_EGFR_ID4_MKN1_HM_3min*(EGFR + EGFR_CET + EGFR_EGF + 2*EGFR_EGF_2 + MMET_EGFR + 2*pEGFR_EGF_2 + 2*pEGFR_EGF_2_i + pMMET_pEGFR + pMMET_pEGFR_i)
   pEGFR_ID4_MKN1_HM_3min = s_pEGFR_ID4_MKN1_HM_3min*(2*pEGFR_EGF_2 + 2*pEGFR_EGF_2_i + pMMET_pEGFR + pMMET_pEGFR_i)

   [model1_data3__model1_data31, model1_data3__model1_data32, model1_data3__model1_data33, model1_data3__model1_data34, model1_data3__model1_data35, model1_data3__model1_data36, model1_data3__model1_data37, model1_data3__model1_data38, model1_data3__model1_data39, model1_data3__model1_data40]
   pAKT_ID5_MKN1_FM_1min = pAKT*s_pAKT_ID5_MKN1_FM_1min
   pEGFR_ID5_MKN1_FM_1min = s_pEGFR_ID5_MKN1_FM_1min*(2*pEGFR_EGF_2 + 2*pEGFR_EGF_2_i + pMMET_pEGFR + pMMET_pEGFR_i)
   pMAPK_ID5_MKN1_FM_1min = pMAPK*s_pMAPK_ID5_MKN1_FM_1min

   [model1_data3__model1_data41, model1_data3__model1_data42, model1_data3__model1_data43, model1_data3__model1_data44, model1_data3__model1_data45, model1_data3__model1_data46, model1_data3__model1_data47, model1_data3__model1_data48, model1_data3__model1_data49, model1_data3__model1_data50]
   pAKT_ID5_MKN1_FM_3min = pAKT*s_pAKT_ID5_MKN1_FM_3min
   pEGFR_ID5_MKN1_FM_3min = s_pEGFR_ID5_MKN1_FM_3min*(2*pEGFR_EGF_2 + 2*pEGFR_EGF_2_i + pMMET_pEGFR + pMMET_pEGFR_i)
   pMAPK_ID5_MKN1_FM_3min = pMAPK*s_pMAPK_ID5_MKN1_FM_3min

   [model1_data2__model1_data5]
   pAKT_ID2_HS746T_HM = pAKT*s_pAKT_ID2_HS746T_HM
   pEGFR_ID2_HS746T_HM = s_pEGFR_ID2_HS746T_HM*(2*pEGFR_EGF_2 + 2*pEGFR_EGF_2_i + pMMET_pEGFR + pMMET_pEGFR_i)
   pMAPK_ID2_HS746T_HM = pMAPK*s_pMAPK_ID2_HS746T_HM

   [model1_data3__model1_data51, model1_data3__model1_data52, model1_data3__model1_data53, model1_data3__model1_data54, model1_data3__model1_data55, model1_data3__model1_data56, model1_data3__model1_data57, model1_data3__model1_data58, model1_data3__model1_data59, model1_data3__model1_data60]
   pAKT_ID5_MKN1_FM_15min = pAKT*s_pAKT_ID5_MKN1_FM_15min
   pEGFR_ID5_MKN1_FM_15min = s_pEGFR_ID5_MKN1_FM_15min*(2*pEGFR_EGF_2 + 2*pEGFR_EGF_2_i + pMMET_pEGFR + pMMET_pEGFR_i)
   pMAPK_ID5_MKN1_FM_15min = pMAPK*s_pMAPK_ID5_MKN1_FM_15min

   [model1_data4__model1_data6]
   pAKT_ID2_MKN1_HM = pAKT*s_pAKT_ID2_MKN1_HM
   pEGFR_ID2_MKN1_HM = s_pEGFR_ID2_MKN1_HM*(2*pEGFR_EGF_2 + 2*pEGFR_EGF_2_i + pMMET_pEGFR + pMMET_pEGFR_i)
   pMAPK_ID2_MKN1_HM = pMAPK*s_pMAPK_ID2_MKN1_HM

   [model1_data3__model1_data61, model1_data3__model1_data62, model1_data3__model1_data63, model1_data3__model1_data64, model1_data3__model1_data65, model1_data3__model1_data66, model1_data3__model1_data67, model1_data3__model1_data68, model1_data3__model1_data69, model1_data3__model1_data70]
   pAKT_ID5_MKN1_FM_240min = pAKT*s_pAKT_ID5_MKN1_FM_240min
   pEGFR_ID5_MKN1_FM_240min = s_pEGFR_ID5_MKN1_FM_240min*(2*pEGFR_EGF_2 + 2*pEGFR_EGF_2_i + pMMET_pEGFR + pMMET_pEGFR_i)
   pMAPK_ID5_MKN1_FM_240min = pMAPK*s_pMAPK_ID5_MKN1_FM_240min

   [model1_data4__model1_data71, model1_data4__model1_data72, model1_data4__model1_data73, model1_data4__model1_data74, model1_data4__model1_data75, model1_data4__model1_data76, model1_data4__model1_data77, model1_data4__model1_data78, model1_data4__model1_data79, model1_data4__model1_data80]
   pEGFR_ID6_MKN1_HM_1min = s_pEGFR_ID6_MKN1_HM_1min*(2*pEGFR_EGF_2 + 2*pEGFR_EGF_2_i + pMMET_pEGFR + pMMET_pEGFR_i)

   [model1_data4__model1_data81, model1_data4__model1_data82, model1_data4__model1_data83, model1_data4__model1_data84, model1_data4__model1_data85, model1_data4__model1_data86, model1_data4__model1_data87, model1_data4__model1_data88, model1_data4__model1_data89, model1_data4__model1_data90]
   pEGFR_ID6_MKN1_HM_3min = s_pEGFR_ID6_MKN1_HM_3min*(2*pEGFR_EGF_2 + 2*pEGFR_EGF_2_i + pMMET_pEGFR + pMMET_pEGFR_i)

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   CET_level_si_input = 0
   EGF_level_si_input = 0

   [model1_data1__model1_data10, model1_data1__model1_data11, model1_data1__model1_data111, model1_data1__model1_data112, model1_data1__model1_data113, model1_data1__model1_data114, model1_data1__model1_data115, model1_data1__model1_data116, model1_data1__model1_data117, model1_data1__model1_data118, model1_data1__model1_data119, model1_data1__model1_data12, model1_data1__model1_data120, model1_data1__model1_data121, model1_data1__model1_data122, model1_data1__model1_data123, model1_data1__model1_data124, model1_data1__model1_data125, model1_data1__model1_data126, model1_data1__model1_data127, model1_data1__model1_data128, model1_data1__model1_data129, model1_data1__model1_data130, model1_data1__model1_data131, model1_data1__model1_data132, model1_data1__model1_data133, model1_data1__model1_data134, model1_data1__model1_data159, model1_data1__model1_data164, model1_data1__model1_data165, model1_data1__model1_data7, model1_data1__model1_data8, model1_data1__model1_data9]
   HS746T = 1
   hunger_medium = 0
   MKN1 = 0

   [model1_data4__model1_data100, model1_data4__model1_data101, model1_data4__model1_data102, model1_data4__model1_data103, model1_data4__model1_data104, model1_data4__model1_data105, model1_data4__model1_data106, model1_data4__model1_data107, model1_data4__model1_data108, model1_data4__model1_data109, model1_data4__model1_data110, model1_data4__model1_data162, model1_data4__model1_data163, model1_data4__model1_data166, model1_data4__model1_data167, model1_data4__model1_data168, model1_data4__model1_data169, model1_data4__model1_data170, model1_data4__model1_data25, model1_data4__model1_data26, model1_data4__model1_data27, model1_data4__model1_data28, model1_data4__model1_data29, model1_data4__model1_data30, model1_data4__model1_data6, model1_data4__model1_data71, model1_data4__model1_data72, model1_data4__model1_data73, model1_data4__model1_data74, model1_data4__model1_data75, model1_data4__model1_data76, model1_data4__model1_data77, model1_data4__model1_data78, model1_data4__model1_data79, model1_data4__model1_data80, model1_data4__model1_data81, model1_data4__model1_data82, model1_data4__model1_data83, model1_data4__model1_data84, model1_data4__model1_data85, model1_data4__model1_data86, model1_data4__model1_data87, model1_data4__model1_data88, model1_data4__model1_data89, model1_data4__model1_data90, model1_data4__model1_data91, model1_data4__model1_data92, model1_data4__model1_data93, model1_data4__model1_data94, model1_data4__model1_data95, model1_data4__model1_data96, model1_data4__model1_data97, model1_data4__model1_data98, model1_data4__model1_data99]
   HS746T = 0
   hunger_medium = 1
   MKN1 = 1

   [model1_data3__model1_data13, model1_data3__model1_data14, model1_data3__model1_data15, model1_data3__model1_data16, model1_data3__model1_data17, model1_data3__model1_data171, model1_data3__model1_data172, model1_data3__model1_data173, model1_data3__model1_data174, model1_data3__model1_data18, model1_data3__model1_data31, model1_data3__model1_data32, model1_data3__model1_data33, model1_data3__model1_data34, model1_data3__model1_data35, model1_data3__model1_data36, model1_data3__model1_data37, model1_data3__model1_data38, model1_data3__model1_data39, model1_data3__model1_data40, model1_data3__model1_data41, model1_data3__model1_data42, model1_data3__model1_data43, model1_data3__model1_data44, model1_data3__model1_data45, model1_data3__model1_data46, model1_data3__model1_data47, model1_data3__model1_data48, model1_data3__model1_data49, model1_data3__model1_data50, model1_data3__model1_data51, model1_data3__model1_data52, model1_data3__model1_data53, model1_data3__model1_data54, model1_data3__model1_data55, model1_data3__model1_data56, model1_data3__model1_data57, model1_data3__model1_data58, model1_data3__model1_data59, model1_data3__model1_data60, model1_data3__model1_data61, model1_data3__model1_data62, model1_data3__model1_data63, model1_data3__model1_data64, model1_data3__model1_data65, model1_data3__model1_data66, model1_data3__model1_data67, model1_data3__model1_data68, model1_data3__model1_data69, model1_data3__model1_data70]
   HS746T = 0
   hunger_medium = 0
   MKN1 = 1

   [model1_data2__model1_data135, model1_data2__model1_data136, model1_data2__model1_data137, model1_data2__model1_data138, model1_data2__model1_data139, model1_data2__model1_data140, model1_data2__model1_data141, model1_data2__model1_data142, model1_data2__model1_data143, model1_data2__model1_data144, model1_data2__model1_data145, model1_data2__model1_data146, model1_data2__model1_data147, model1_data2__model1_data148, model1_data2__model1_data149, model1_data2__model1_data150, model1_data2__model1_data151, model1_data2__model1_data152, model1_data2__model1_data153, model1_data2__model1_data154, model1_data2__model1_data155, model1_data2__model1_data156, model1_data2__model1_data157, model1_data2__model1_data158, model1_data2__model1_data160, model1_data2__model1_data161, model1_data2__model1_data19, model1_data2__model1_data20, model1_data2__model1_data21, model1_data2__model1_data22, model1_data2__model1_data23, model1_data2__model1_data24, model1_data2__model1_data5]
   HS746T = 1
   hunger_medium = 1
   MKN1 = 0

Conditions
----------

.. code-block:: text

   model1_data1__model1_data10
   model1_data4__model1_data100
   model1_data4__model1_data101
   model1_data4__model1_data102
   model1_data4__model1_data103
   model1_data4__model1_data104
   model1_data4__model1_data105
   model1_data4__model1_data106
   model1_data4__model1_data107
   model1_data4__model1_data108
   model1_data4__model1_data109
   model1_data1__model1_data11
   model1_data4__model1_data110
   model1_data1__model1_data111
   model1_data1__model1_data112
   model1_data1__model1_data113
   model1_data1__model1_data114
   model1_data1__model1_data115
   model1_data1__model1_data116
   model1_data1__model1_data117
   model1_data1__model1_data118
   model1_data1__model1_data119
   model1_data1__model1_data12
   model1_data1__model1_data120
   model1_data1__model1_data121
   model1_data1__model1_data122
   model1_data1__model1_data123
   model1_data1__model1_data124
   model1_data1__model1_data125
   model1_data1__model1_data126
   model1_data1__model1_data127
   model1_data1__model1_data128
   model1_data1__model1_data129
   model1_data3__model1_data13
   model1_data1__model1_data130
   model1_data1__model1_data131
   model1_data1__model1_data132
   model1_data1__model1_data133
   model1_data1__model1_data134
   model1_data2__model1_data135
   model1_data2__model1_data136
   model1_data2__model1_data137
   model1_data2__model1_data138
   model1_data2__model1_data139
   model1_data3__model1_data14
   model1_data2__model1_data140
   model1_data2__model1_data141
   model1_data2__model1_data142
   model1_data2__model1_data143
   model1_data2__model1_data144
   model1_data2__model1_data145
   model1_data2__model1_data146
   model1_data2__model1_data147
   model1_data2__model1_data148
   model1_data2__model1_data149
   model1_data3__model1_data15
   model1_data2__model1_data150
   model1_data2__model1_data151
   model1_data2__model1_data152
   model1_data2__model1_data153
   model1_data2__model1_data154
   model1_data2__model1_data155
   model1_data2__model1_data156
   model1_data2__model1_data157
   model1_data2__model1_data158
   model1_data1__model1_data159
   model1_data3__model1_data16
   model1_data2__model1_data160
   model1_data2__model1_data161
   model1_data4__model1_data162
   model1_data4__model1_data163
   model1_data1__model1_data164
   model1_data1__model1_data165
   model1_data4__model1_data166
   model1_data4__model1_data167
   model1_data4__model1_data168
   model1_data4__model1_data169
   model1_data3__model1_data17
   model1_data4__model1_data170
   model1_data3__model1_data171
   model1_data3__model1_data172
   model1_data3__model1_data173
   model1_data3__model1_data174
   model1_data3__model1_data18
   model1_data2__model1_data19
   model1_data2__model1_data20
   model1_data2__model1_data21
   model1_data2__model1_data22
   model1_data2__model1_data23
   model1_data2__model1_data24
   model1_data4__model1_data25
   model1_data4__model1_data26
   model1_data4__model1_data27
   model1_data4__model1_data28
   model1_data4__model1_data29
   model1_data4__model1_data30
   model1_data3__model1_data31
   model1_data3__model1_data32
   model1_data3__model1_data33
   model1_data3__model1_data34
   model1_data3__model1_data35
   model1_data3__model1_data36
   model1_data3__model1_data37
   model1_data3__model1_data38
   model1_data3__model1_data39
   model1_data3__model1_data40
   model1_data3__model1_data41
   model1_data3__model1_data42
   model1_data3__model1_data43
   model1_data3__model1_data44
   model1_data3__model1_data45
   model1_data3__model1_data46
   model1_data3__model1_data47
   model1_data3__model1_data48
   model1_data3__model1_data49
   model1_data2__model1_data5
   model1_data3__model1_data50
   model1_data3__model1_data51
   model1_data3__model1_data52
   model1_data3__model1_data53
   model1_data3__model1_data54
   model1_data3__model1_data55
   model1_data3__model1_data56
   model1_data3__model1_data57
   model1_data3__model1_data58
   model1_data3__model1_data59
   model1_data4__model1_data6
   model1_data3__model1_data60
   model1_data3__model1_data61
   model1_data3__model1_data62
   model1_data3__model1_data63
   model1_data3__model1_data64
   model1_data3__model1_data65
   model1_data3__model1_data66
   model1_data3__model1_data67
   model1_data3__model1_data68
   model1_data3__model1_data69
   model1_data1__model1_data7
   model1_data3__model1_data70
   model1_data4__model1_data71
   model1_data4__model1_data72
   model1_data4__model1_data73
   model1_data4__model1_data74
   model1_data4__model1_data75
   model1_data4__model1_data76
   model1_data4__model1_data77
   model1_data4__model1_data78
   model1_data4__model1_data79
   model1_data1__model1_data8
   model1_data4__model1_data80
   model1_data4__model1_data81
   model1_data4__model1_data82
   model1_data4__model1_data83
   model1_data4__model1_data84
   model1_data4__model1_data85
   model1_data4__model1_data86
   model1_data4__model1_data87
   model1_data4__model1_data88
   model1_data4__model1_data89
   model1_data1__model1_data9
   model1_data4__model1_data90
   model1_data4__model1_data91
   model1_data4__model1_data92
   model1_data4__model1_data93
   model1_data4__model1_data94
   model1_data4__model1_data95
   model1_data4__model1_data96
   model1_data4__model1_data97
   model1_data4__model1_data98
   model1_data4__model1_data99

Events
------

.. code-block:: text

   t = 0: CET_level_si_input = 0   [model1_data1__model1_data10]
   t = 0: EGF_level_si_input = 5   [model1_data1__model1_data10]
   t = 0: CET_level_si_input = 10   [model1_data4__model1_data100]
   t = 0: EGF_level_si_input = 30   [model1_data4__model1_data100]
   t = 0: CET_level_si_input = 0   [model1_data4__model1_data101]
   t = 0: EGF_level_si_input = 0   [model1_data4__model1_data101]
   t = 0: CET_level_si_input = 1/20   [model1_data4__model1_data102]
   t = 0: EGF_level_si_input = 0   [model1_data4__model1_data102]
   t = 0: CET_level_si_input = 1/10   [model1_data4__model1_data103]
   t = 0: EGF_level_si_input = 0   [model1_data4__model1_data103]
   t = 0: CET_level_si_input = 1   [model1_data4__model1_data104]
   t = 0: EGF_level_si_input = 0   [model1_data4__model1_data104]
   t = 0: CET_level_si_input = 10   [model1_data4__model1_data105]
   t = 0: EGF_level_si_input = 0   [model1_data4__model1_data105]
   t = 0: CET_level_si_input = 0   [model1_data4__model1_data106]
   t = 0: EGF_level_si_input = 30   [model1_data4__model1_data106]
   t = 0: CET_level_si_input = 1/20   [model1_data4__model1_data107]
   t = 0: EGF_level_si_input = 30   [model1_data4__model1_data107]
   t = 0: CET_level_si_input = 1/10   [model1_data4__model1_data108]
   t = 0: EGF_level_si_input = 30   [model1_data4__model1_data108]
   t = 0: CET_level_si_input = 1   [model1_data4__model1_data109]
   t = 0: EGF_level_si_input = 30   [model1_data4__model1_data109]
   t = 0: CET_level_si_input = 1   [model1_data1__model1_data11]
   t = 0: EGF_level_si_input = 5   [model1_data1__model1_data11]
   t = 0: CET_level_si_input = 10   [model1_data4__model1_data110]
   t = 0: EGF_level_si_input = 30   [model1_data4__model1_data110]
   t = 0: CET_level_si_input = 0   [model1_data1__model1_data111]
   t = 0: EGF_level_si_input = 0   [model1_data1__model1_data111]
   t = 0: CET_level_si_input = 1   [model1_data1__model1_data112]
   t = 0: EGF_level_si_input = 0   [model1_data1__model1_data112]
   t = 0: CET_level_si_input = 50   [model1_data1__model1_data113]
   t = 0: EGF_level_si_input = 0   [model1_data1__model1_data113]
   t = 0: CET_level_si_input = 0   [model1_data1__model1_data114]
   t = 0: EGF_level_si_input = 5   [model1_data1__model1_data114]
   t = 0: CET_level_si_input = 1   [model1_data1__model1_data115]
   t = 0: EGF_level_si_input = 5   [model1_data1__model1_data115]
   t = 0: CET_level_si_input = 50   [model1_data1__model1_data116]
   t = 0: EGF_level_si_input = 5   [model1_data1__model1_data116]
   t = 0: CET_level_si_input = 0   [model1_data1__model1_data117]
   t = 0: EGF_level_si_input = 0   [model1_data1__model1_data117]
   t = 0: CET_level_si_input = 1   [model1_data1__model1_data118]
   t = 0: EGF_level_si_input = 0   [model1_data1__model1_data118]
   t = 0: CET_level_si_input = 50   [model1_data1__model1_data119]
   t = 0: EGF_level_si_input = 0   [model1_data1__model1_data119]
   t = 0: CET_level_si_input = 50   [model1_data1__model1_data12]
   t = 0: EGF_level_si_input = 5   [model1_data1__model1_data12]
   t = 0: CET_level_si_input = 0   [model1_data1__model1_data120]
   t = 0: EGF_level_si_input = 5   [model1_data1__model1_data120]
   t = 0: CET_level_si_input = 1   [model1_data1__model1_data121]
   t = 0: EGF_level_si_input = 5   [model1_data1__model1_data121]
   t = 0: CET_level_si_input = 50   [model1_data1__model1_data122]
   t = 0: EGF_level_si_input = 5   [model1_data1__model1_data122]
   t = 0: CET_level_si_input = 0   [model1_data1__model1_data123]
   t = 0: EGF_level_si_input = 0   [model1_data1__model1_data123]
   t = 0: CET_level_si_input = 1   [model1_data1__model1_data124]
   t = 0: EGF_level_si_input = 0   [model1_data1__model1_data124]
   t = 0: CET_level_si_input = 50   [model1_data1__model1_data125]
   t = 0: EGF_level_si_input = 0   [model1_data1__model1_data125]
   t = 0: CET_level_si_input = 0   [model1_data1__model1_data126]
   t = 0: EGF_level_si_input = 5   [model1_data1__model1_data126]
   t = 0: CET_level_si_input = 1   [model1_data1__model1_data127]
   t = 0: EGF_level_si_input = 5   [model1_data1__model1_data127]
   t = 0: CET_level_si_input = 50   [model1_data1__model1_data128]
   t = 0: EGF_level_si_input = 5   [model1_data1__model1_data128]
   t = 0: CET_level_si_input = 0   [model1_data1__model1_data129]
   t = 0: EGF_level_si_input = 0   [model1_data1__model1_data129]
   t = 0: CET_level_si_input = 0   [model1_data3__model1_data13]
   t = 0: EGF_level_si_input = 0   [model1_data3__model1_data13]
   t = 0: CET_level_si_input = 1   [model1_data1__model1_data130]
   t = 0: EGF_level_si_input = 0   [model1_data1__model1_data130]
   t = 0: CET_level_si_input = 50   [model1_data1__model1_data131]
   t = 0: EGF_level_si_input = 0   [model1_data1__model1_data131]
   t = 0: CET_level_si_input = 0   [model1_data1__model1_data132]
   t = 0: EGF_level_si_input = 5   [model1_data1__model1_data132]
   t = 0: CET_level_si_input = 1   [model1_data1__model1_data133]
   t = 0: EGF_level_si_input = 5   [model1_data1__model1_data133]
   t = 0: CET_level_si_input = 50   [model1_data1__model1_data134]
   t = 0: EGF_level_si_input = 5   [model1_data1__model1_data134]
   t = 0: CET_level_si_input = 0   [model1_data2__model1_data135]
   t = 0: EGF_level_si_input = 0   [model1_data2__model1_data135]
   t = 0: CET_level_si_input = 1   [model1_data2__model1_data136]
   t = 0: EGF_level_si_input = 0   [model1_data2__model1_data136]
   t = 0: CET_level_si_input = 50   [model1_data2__model1_data137]
   t = 0: EGF_level_si_input = 0   [model1_data2__model1_data137]
   t = 0: CET_level_si_input = 0   [model1_data2__model1_data138]
   t = 0: EGF_level_si_input = 30   [model1_data2__model1_data138]
   t = 0: CET_level_si_input = 1   [model1_data2__model1_data139]
   t = 0: EGF_level_si_input = 30   [model1_data2__model1_data139]
   t = 0: CET_level_si_input = 1/10   [model1_data3__model1_data14]
   t = 0: EGF_level_si_input = 0   [model1_data3__model1_data14]
   t = 0: CET_level_si_input = 50   [model1_data2__model1_data140]
   t = 0: EGF_level_si_input = 30   [model1_data2__model1_data140]
   t = 0: CET_level_si_input = 0   [model1_data2__model1_data141]
   t = 0: EGF_level_si_input = 0   [model1_data2__model1_data141]
   t = 0: CET_level_si_input = 1   [model1_data2__model1_data142]
   t = 0: EGF_level_si_input = 0   [model1_data2__model1_data142]
   t = 0: CET_level_si_input = 50   [model1_data2__model1_data143]
   t = 0: EGF_level_si_input = 0   [model1_data2__model1_data143]
   t = 0: CET_level_si_input = 0   [model1_data2__model1_data144]
   t = 0: EGF_level_si_input = 30   [model1_data2__model1_data144]
   t = 0: CET_level_si_input = 1   [model1_data2__model1_data145]
   t = 0: EGF_level_si_input = 30   [model1_data2__model1_data145]
   t = 0: CET_level_si_input = 50   [model1_data2__model1_data146]
   t = 0: EGF_level_si_input = 30   [model1_data2__model1_data146]
   t = 0: CET_level_si_input = 0   [model1_data2__model1_data147]
   t = 0: EGF_level_si_input = 0   [model1_data2__model1_data147]
   t = 0: CET_level_si_input = 1   [model1_data2__model1_data148]
   t = 0: EGF_level_si_input = 0   [model1_data2__model1_data148]
   t = 0: CET_level_si_input = 50   [model1_data2__model1_data149]
   t = 0: EGF_level_si_input = 0   [model1_data2__model1_data149]
   t = 0: CET_level_si_input = 1   [model1_data3__model1_data15]
   t = 0: EGF_level_si_input = 0   [model1_data3__model1_data15]
   t = 0: CET_level_si_input = 0   [model1_data2__model1_data150]
   t = 0: EGF_level_si_input = 30   [model1_data2__model1_data150]
   t = 0: CET_level_si_input = 1   [model1_data2__model1_data151]
   t = 0: EGF_level_si_input = 30   [model1_data2__model1_data151]
   t = 0: CET_level_si_input = 50   [model1_data2__model1_data152]
   t = 0: EGF_level_si_input = 30   [model1_data2__model1_data152]
   t = 0: CET_level_si_input = 0   [model1_data2__model1_data153]
   t = 0: EGF_level_si_input = 0   [model1_data2__model1_data153]
   t = 0: CET_level_si_input = 1   [model1_data2__model1_data154]
   t = 0: EGF_level_si_input = 0   [model1_data2__model1_data154]
   t = 0: CET_level_si_input = 50   [model1_data2__model1_data155]
   t = 0: EGF_level_si_input = 0   [model1_data2__model1_data155]
   t = 0: CET_level_si_input = 0   [model1_data2__model1_data156]
   t = 0: EGF_level_si_input = 30   [model1_data2__model1_data156]
   t = 0: CET_level_si_input = 1   [model1_data2__model1_data157]
   t = 0: EGF_level_si_input = 30   [model1_data2__model1_data157]
   t = 0: CET_level_si_input = 50   [model1_data2__model1_data158]
   t = 0: EGF_level_si_input = 30   [model1_data2__model1_data158]
   t = 0: CET_level_si_input = 0   [model1_data1__model1_data159]
   t = 0: EGF_level_si_input = 5   [model1_data1__model1_data159]
   t = 0: CET_level_si_input = 0   [model1_data3__model1_data16]
   t = 0: EGF_level_si_input = 5   [model1_data3__model1_data16]
   t = 0: CET_level_si_input = 0   [model1_data2__model1_data160]
   t = 0: EGF_level_si_input = 5   [model1_data2__model1_data160]
   t = 0: CET_level_si_input = 0   [model1_data2__model1_data161]
   t = 0: EGF_level_si_input = 30   [model1_data2__model1_data161]
   t = 0: CET_level_si_input = 0   [model1_data4__model1_data162]
   t = 0: EGF_level_si_input = 1   [model1_data4__model1_data162]
   t = 0: CET_level_si_input = 0   [model1_data4__model1_data163]
   t = 0: EGF_level_si_input = 5   [model1_data4__model1_data163]
   t = 0: CET_level_si_input = 0   [model1_data1__model1_data164]
   t = 0: EGF_level_si_input = 5   [model1_data1__model1_data164]
   t = 0: CET_level_si_input = 1   [model1_data1__model1_data165]
   t = 0: EGF_level_si_input = 5   [model1_data1__model1_data165]
   t = 0: CET_level_si_input = 0   [model1_data4__model1_data166]
   t = 0: EGF_level_si_input = 0   [model1_data4__model1_data166]
   t = 0: CET_level_si_input = 1   [model1_data4__model1_data167]
   t = 0: EGF_level_si_input = 0   [model1_data4__model1_data167]
   t = 0: CET_level_si_input = 0   [model1_data4__model1_data168]
   t = 0: EGF_level_si_input = 100   [model1_data4__model1_data168]
   t = 0: CET_level_si_input = 0   [model1_data4__model1_data169]
   t = 0: EGF_level_si_input = 30   [model1_data4__model1_data169]
   t = 0: CET_level_si_input = 1/10   [model1_data3__model1_data17]
   t = 0: EGF_level_si_input = 5   [model1_data3__model1_data17]
   t = 0: CET_level_si_input = 1   [model1_data4__model1_data170]
   t = 0: EGF_level_si_input = 30   [model1_data4__model1_data170]
   t = 0: CET_level_si_input = 0   [model1_data3__model1_data171]
   t = 0: EGF_level_si_input = 0   [model1_data3__model1_data171]
   t = 0: CET_level_si_input = 1   [model1_data3__model1_data172]
   t = 0: EGF_level_si_input = 0   [model1_data3__model1_data172]
   t = 0: CET_level_si_input = 0   [model1_data3__model1_data173]
   t = 0: EGF_level_si_input = 5   [model1_data3__model1_data173]
   t = 0: CET_level_si_input = 1   [model1_data3__model1_data174]
   t = 0: EGF_level_si_input = 5   [model1_data3__model1_data174]
   t = 0: CET_level_si_input = 1   [model1_data3__model1_data18]
   t = 0: EGF_level_si_input = 5   [model1_data3__model1_data18]
   t = 0: CET_level_si_input = 0   [model1_data2__model1_data19]
   t = 0: EGF_level_si_input = 0   [model1_data2__model1_data19]
   t = 0: CET_level_si_input = 1   [model1_data2__model1_data20]
   t = 0: EGF_level_si_input = 0   [model1_data2__model1_data20]
   t = 0: CET_level_si_input = 50   [model1_data2__model1_data21]
   t = 0: EGF_level_si_input = 0   [model1_data2__model1_data21]
   t = 0: CET_level_si_input = 0   [model1_data2__model1_data22]
   t = 0: EGF_level_si_input = 30   [model1_data2__model1_data22]
   t = 0: CET_level_si_input = 1   [model1_data2__model1_data23]
   t = 0: EGF_level_si_input = 30   [model1_data2__model1_data23]
   t = 0: CET_level_si_input = 50   [model1_data2__model1_data24]
   t = 0: EGF_level_si_input = 30   [model1_data2__model1_data24]
   t = 0: CET_level_si_input = 0   [model1_data4__model1_data25]
   t = 0: EGF_level_si_input = 0   [model1_data4__model1_data25]
   t = 0: CET_level_si_input = 1/10   [model1_data4__model1_data26]
   t = 0: EGF_level_si_input = 0   [model1_data4__model1_data26]
   t = 0: CET_level_si_input = 1   [model1_data4__model1_data27]
   t = 0: EGF_level_si_input = 0   [model1_data4__model1_data27]
   t = 0: CET_level_si_input = 0   [model1_data4__model1_data28]
   t = 0: EGF_level_si_input = 30   [model1_data4__model1_data28]
   t = 0: CET_level_si_input = 1/10   [model1_data4__model1_data29]
   t = 0: EGF_level_si_input = 30   [model1_data4__model1_data29]
   t = 0: CET_level_si_input = 1   [model1_data4__model1_data30]
   t = 0: EGF_level_si_input = 30   [model1_data4__model1_data30]
   t = 0: CET_level_si_input = 0   [model1_data3__model1_data31]
   t = 0: EGF_level_si_input = 0   [model1_data3__model1_data31]
   t = 0: CET_level_si_input = 1/20   [model1_data3__model1_data32]
   t = 0: EGF_level_si_input = 0   [model1_data3__model1_data32]
   t = 0: CET_level_si_input = 1/10   [model1_data3__model1_data33]
   t = 0: EGF_level_si_input = 0   [model1_data3__model1_data33]
   t = 0: CET_level_si_input = 1   [model1_data3__model1_data34]
   t = 0: EGF_level_si_input = 0   [model1_data3__model1_data34]
   t = 0: CET_level_si_input = 10   [model1_data3__model1_data35]
   t = 0: EGF_level_si_input = 0   [model1_data3__model1_data35]
   t = 0: CET_level_si_input = 0   [model1_data3__model1_data36]
   t = 0: EGF_level_si_input = 5   [model1_data3__model1_data36]
   t = 0: CET_level_si_input = 1/20   [model1_data3__model1_data37]
   t = 0: EGF_level_si_input = 5   [model1_data3__model1_data37]
   t = 0: CET_level_si_input = 1/10   [model1_data3__model1_data38]
   t = 0: EGF_level_si_input = 5   [model1_data3__model1_data38]
   t = 0: CET_level_si_input = 1   [model1_data3__model1_data39]
   t = 0: EGF_level_si_input = 5   [model1_data3__model1_data39]
   t = 0: CET_level_si_input = 10   [model1_data3__model1_data40]
   t = 0: EGF_level_si_input = 5   [model1_data3__model1_data40]
   t = 0: CET_level_si_input = 0   [model1_data3__model1_data41]
   t = 0: EGF_level_si_input = 0   [model1_data3__model1_data41]
   t = 0: CET_level_si_input = 1/20   [model1_data3__model1_data42]
   t = 0: EGF_level_si_input = 0   [model1_data3__model1_data42]
   t = 0: CET_level_si_input = 1/10   [model1_data3__model1_data43]
   t = 0: EGF_level_si_input = 0   [model1_data3__model1_data43]
   t = 0: CET_level_si_input = 1   [model1_data3__model1_data44]
   t = 0: EGF_level_si_input = 0   [model1_data3__model1_data44]
   t = 0: CET_level_si_input = 10   [model1_data3__model1_data45]
   t = 0: EGF_level_si_input = 0   [model1_data3__model1_data45]
   t = 0: CET_level_si_input = 0   [model1_data3__model1_data46]
   t = 0: EGF_level_si_input = 5   [model1_data3__model1_data46]
   t = 0: CET_level_si_input = 1/20   [model1_data3__model1_data47]
   t = 0: EGF_level_si_input = 5   [model1_data3__model1_data47]
   t = 0: CET_level_si_input = 1/10   [model1_data3__model1_data48]
   t = 0: EGF_level_si_input = 5   [model1_data3__model1_data48]
   t = 0: CET_level_si_input = 1   [model1_data3__model1_data49]
   t = 0: EGF_level_si_input = 5   [model1_data3__model1_data49]
   t = 0: CET_level_si_input = 0   [model1_data2__model1_data5]
   t = 0: EGF_level_si_input = 100   [model1_data2__model1_data5]
   t = 0: CET_level_si_input = 10   [model1_data3__model1_data50]
   t = 0: EGF_level_si_input = 5   [model1_data3__model1_data50]
   t = 0: CET_level_si_input = 0   [model1_data3__model1_data51]
   t = 0: EGF_level_si_input = 0   [model1_data3__model1_data51]
   t = 0: CET_level_si_input = 1/20   [model1_data3__model1_data52]
   t = 0: EGF_level_si_input = 0   [model1_data3__model1_data52]
   t = 0: CET_level_si_input = 1/10   [model1_data3__model1_data53]
   t = 0: EGF_level_si_input = 0   [model1_data3__model1_data53]
   t = 0: CET_level_si_input = 1   [model1_data3__model1_data54]
   t = 0: EGF_level_si_input = 0   [model1_data3__model1_data54]
   t = 0: CET_level_si_input = 10   [model1_data3__model1_data55]
   t = 0: EGF_level_si_input = 0   [model1_data3__model1_data55]
   t = 0: CET_level_si_input = 0   [model1_data3__model1_data56]
   t = 0: EGF_level_si_input = 5   [model1_data3__model1_data56]
   t = 0: CET_level_si_input = 1/20   [model1_data3__model1_data57]
   t = 0: EGF_level_si_input = 5   [model1_data3__model1_data57]
   t = 0: CET_level_si_input = 1/10   [model1_data3__model1_data58]
   t = 0: EGF_level_si_input = 5   [model1_data3__model1_data58]

   ... 90 more lines, see the download

Settings
--------

Input states
   ``CET_level_si_input, EGF_level_si_input``
Start
   at rest (``equilibrate``)
