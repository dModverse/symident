:orphan:

Lang_PLOSComputBiol2024
=======================

:doc:`Benchmark <../../benchmark>`, PEtab, before reduction

Reaction network model of the human cell cycle, generated from a rule-based model and fitted to
compartment-resolved single-cell imaging data of RPE-1 cells.

:download:`PEtab problem <../files/unreduced_Lang_PLOSComputBiol2024.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("unreduced_Lang_PLOSComputBiol2024/Lang_PLOSComputBiol2024.yaml")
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
   * - 50 shuttling rates kExIm\*\_1
     - fixed at one number
     - estimated
   * - init\_X\_Cyt\_\_CCND, init\_X\_Nuc\_\_CCND
     - ic\_wt\_Cyt\_\_CCND, ic\_wt\_Nuc\_\_CCND, fixed
     - estimated
   * - init\_\*
     - ic\_wt\_\*
     - renamed after the states
   * - initial amounts of the promoters and promoter complexes
     - fixed
     - estimated, except those of TP53
   * - X\_rateLaw1
     - fixed at 0
     - removed with the 6 reactions it multiplies

Result
------

.. code-block:: text

   Result:  rank 330 / 346  |  16 non-identifiable directions

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁   (exact)
          ξ(init_X_Cyt__CCND) :  + init_X_Cyt__CCND
          ξ(init_X_Nuc__CCND) :  + init_X_Nuc__CCND
          ξ(kPhRbD)           :  - kPhRbD

     X₂   (exact)
          ξ(init_X_Cyt__CCNA_CDKN1A_B_)                                              :  + init_X_Cyt__CCNA_CDKN1A_B_
          ξ(init_X_Cyt__CCNA_CDKN1A_B_1__CDKN1A_CCNE_A_B_1_Ser130u_)                 :  + init_X_Cyt__CCNA_CDKN1A_B_1__CDKN1A_CCNE_A_B_1_Ser130u_
          ξ(init_X_Cyt__CCNA_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187p_)                   :  + init_X_Cyt__CCNA_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187p_
          ξ(init_X_Cyt__CCNA_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187u_)                   :  + init_X_Cyt__CCNA_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187u_
          ξ(init_X_Cyt__CCNB_CDK1_Thr14_Tyr15p_CDKN1A_)                              :  + init_X_Cyt__CCNB_CDK1_Thr14_Tyr15p_CDKN1A_
          ξ(init_X_Cyt__CCNB_CDK1_Thr14_Tyr15p_CDKN1A_1__CDKN1A_CCNE_A_B_1_Ser130u_) :  + init_X_Cyt__CCNB_CDK1_Thr14_Tyr15p_CDKN1A_1__CDKN1A_CCNE_A_B_1_Ser130u_
          ξ(init_X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_)                              :  + init_X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_
          ξ(init_X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_1__CDKN1A_CCNE_A_B_1_Ser130u_) :  + init_X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_1__CDKN1A_CCNE_A_B_1_Ser130u_
          ξ(init_X_Cyt__CCNE_CDKN1A_B_)                                              :  + init_X_Cyt__CCNE_CDKN1A_B_
          ξ(init_X_Cyt__CCNE_CDKN1A_B_1__CDKN1A_CCNE_A_B_1_Ser130u_)                 :  + init_X_Cyt__CCNE_CDKN1A_B_1__CDKN1A_CCNE_A_B_1_Ser130u_
          ξ(init_X_Cyt__CCNE_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187p_)                   :  + init_X_Cyt__CCNE_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187p_
          ξ(init_X_Cyt__CCNE_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187u_)                   :  + init_X_Cyt__CCNE_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187u_
          ξ(init_X_Cyt__CDKN1A_CCNE_A_B_Ser130p_)                                    :  + init_X_Cyt__CDKN1A_CCNE_A_B_Ser130p_
          ξ(init_X_Cyt__CDKN1A_CCNE_A_B_Ser130u_)                                    :  + init_X_Cyt__CDKN1A_CCNE_A_B_Ser130u_
          ξ(init_X_Cyt__CDKN1B_CCNE_A_Thr187p_)                                      :  + init_X_Cyt__CDKN1B_CCNE_A_Thr187p_
          ξ(init_X_Cyt__CDKN1B_CCNE_A_Thr187u_)                                      :  + init_X_Cyt__CDKN1B_CCNE_A_Thr187u_
          ξ(init_X_Nuc__CCNA_CDKN1A_B_)                                              :  + init_X_Nuc__CCNA_CDKN1A_B_
          ξ(init_X_Nuc__CCNA_CDKN1A_B_1__CDKN1A_CCNE_A_B_1_Ser130u_)                 :  + init_X_Nuc__CCNA_CDKN1A_B_1__CDKN1A_CCNE_A_B_1_Ser130u_
          ξ(init_X_Nuc__CCNA_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187p_)                   :  + init_X_Nuc__CCNA_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187p_
          ξ(init_X_Nuc__CCNA_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187u_)                   :  + init_X_Nuc__CCNA_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187u_
          ξ(init_X_Nuc__CCNB_CDK1_Thr14_Tyr15p_CDKN1A_)                              :  + init_X_Nuc__CCNB_CDK1_Thr14_Tyr15p_CDKN1A_
          ξ(init_X_Nuc__CCNB_CDK1_Thr14_Tyr15p_CDKN1A_1__CDKN1A_CCNE_A_B_1_Ser130u_) :  + init_X_Nuc__CCNB_CDK1_Thr14_Tyr15p_CDKN1A_1__CDKN1A_CCNE_A_B_1_Ser130u_
          ξ(init_X_Nuc__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_)                              :  + init_X_Nuc__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_
          ξ(init_X_Nuc__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_1__CDKN1A_CCNE_A_B_1_Ser130u_) :  + init_X_Nuc__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_1__CDKN1A_CCNE_A_B_1_Ser130u_
          ξ(init_X_Nuc__CCNE_CDKN1A_B_)                                              :  + init_X_Nuc__CCNE_CDKN1A_B_
          ξ(init_X_Nuc__CCNE_CDKN1A_B_1__CDKN1A_CCNE_A_B_1_Ser130u_)                 :  + init_X_Nuc__CCNE_CDKN1A_B_1__CDKN1A_CCNE_A_B_1_Ser130u_
          ξ(init_X_Nuc__CCNE_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187p_)                   :  + init_X_Nuc__CCNE_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187p_
          ξ(init_X_Nuc__CCNE_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187u_)                   :  + init_X_Nuc__CCNE_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187u_
          ξ(init_X_Nuc__CDKN1A_CCNE_A_B_Ser130p_)                                    :  + init_X_Nuc__CDKN1A_CCNE_A_B_Ser130p_
          ξ(init_X_Nuc__CDKN1A_CCNE_A_B_Ser130u_)                                    :  + init_X_Nuc__CDKN1A_CCNE_A_B_Ser130u_
          ξ(init_X_Nuc__CDKN1B_CCNE_A_Thr187p_)                                      :  + init_X_Nuc__CDKN1B_CCNE_A_Thr187p_
          ξ(init_X_Nuc__CDKN1B_CCNE_A_Thr187u_)                                      :  + init_X_Nuc__CDKN1B_CCNE_A_Thr187u_
          ξ(kAsCdkn1aC)                                                              :  - kAsCdkn1aC
          ξ(kAsCdkn1bC)                                                              :  - kAsCdkn1bC
          ξ(kPhApcA)                                                                 :  - kPhApcA
          ξ(kPhC25A)                                                                 :  - kPhC25A
          ξ(kPhC25B)                                                                 :  - kPhC25B
          ξ(kPhCAEA)                                                                 :  - kPhCAEA
          ξ(kPhCAEB)                                                                 :  - kPhCAEB
          ξ(kPhCAEE)                                                                 :  - kPhCAEE
          ξ(kPhCDKN1AByCa)                                                           :  - kPhCDKN1AByCa
          ξ(kPhCDKN1AByCb)                                                           :  - kPhCDKN1AByCb
          ξ(kPhCDKN1AByCe)                                                           :  - kPhCDKN1AByCe
          ξ(kPhCDKN1BByCa)                                                           :  - kPhCDKN1BByCa
          ξ(kPhCDKN1BByCb)                                                           :  - kPhCDKN1BByCb
          ξ(kPhCDKN1BByCe)                                                           :  - kPhCDKN1BByCe
          ξ(kPhCdhA)                                                                 :  - kPhCdhA
          ξ(kPhCdhB)                                                                 :  - kPhCdhB
          ξ(kPhCdhE)                                                                 :  - kPhCdhE
          ξ(kPhCeA)                                                                  :  - kPhCeA
          ξ(kPhCeE)                                                                  :  - kPhCeE
          ξ(kPhE2f)                                                                  :  - kPhE2f
          ξ(kPhEmiA)                                                                 :  - kPhEmiA
          ξ(kPhEmiB)                                                                 :  - kPhEmiB
          ξ(kPhFoxA)                                                                 :  - kPhFoxA
          ξ(kPhFoxB)                                                                 :  - kPhFoxB
          ξ(kPhFoxE)                                                                 :  - kPhFoxE
          ξ(kPhGw)                                                                   :  - kPhGw
          ξ(kPhRb)                                                                   :  - kPhRb
          ξ(kPhRbE)                                                                  :  - kPhRbE
          ξ(kPhWeeA)                                                                 :  - kPhWeeA
          ξ(kPhWeeB)                                                                 :  - kPhWeeB
          ξ(kSyCDKN1A_1)                                                             :  + kSyCDKN1A_1
          ξ(kSyCDKN1B_1)                                                             :  + kSyCDKN1B_1
          ξ(kSyCDKN1B_2)                                                             :  + kSyCDKN1B_2
          ξ(kSyCa1)                                                                  :  + kSyCa1
          ξ(kSyCa2)                                                                  :  + kSyCa2
          ξ(kSyCb1)                                                                  :  + kSyCb1
          ξ(kSyCb2)                                                                  :  + kSyCb2
          ξ(kSyCe1)                                                                  :  + kSyCe1
          ξ(kSyCe2)                                                                  :  + kSyCe2
          ξ(sCCNA)                                                                   :  - sCCNA
          ξ(sCCNB)                                                                   :  - sCCNB
          ξ(sCCNE)                                                                   :  - sCCNE
          ξ(sCDKN1A)                                                                 :  - sCDKN1A
          ξ(sCDKN1B)                                                                 :  - sCDKN1B

     X₃   (exact)
          ξ(init_X_Cyt__E2F_DBD_RB1_1_Ser332p__RB1_E2F_1_Ser807_Ser811u_) :  + init_X_Cyt__E2F_DBD_RB1_1_Ser332p__RB1_E2F_1_Ser807_Ser811u_
          ξ(init_X_Cyt__E2F_DBD_RB1_1_Ser332u__RB1_E2F_1_Ser807_Ser811u_) :  + init_X_Cyt__E2F_DBD_RB1_1_Ser332u__RB1_E2F_1_Ser807_Ser811u_
          ξ(init_X_Cyt__E2F_DBD_RB1_Ser332p_)                             :  + init_X_Cyt__E2F_DBD_RB1_Ser332p_
          ξ(init_X_Cyt__E2F_DBD_RB1_Ser332u_)                             :  + init_X_Cyt__E2F_DBD_RB1_Ser332u_
          ξ(init_X_Cyt__RB1_E2F_Ser807_Ser811p_)                          :  + init_X_Cyt__RB1_E2F_Ser807_Ser811p_
          ξ(init_X_Cyt__RB1_E2F_Ser807_Ser811u_)                          :  + init_X_Cyt__RB1_E2F_Ser807_Ser811u_
          ξ(init_X_Nuc__CCNA_promoter_E2F_)                               :  + init_X_Nuc__CCNA_promoter_E2F_
          ξ(init_X_Nuc__CCNA_promoter_E2F_1__E2F_DBD_1_RB1_Ser332p_)      :  + init_X_Nuc__CCNA_promoter_E2F_1__E2F_DBD_1_RB1_Ser332p_
          ξ(init_X_Nuc__CCNA_promoter_E2F_1__E2F_DBD_1_RB1_Ser332u_)      :  + init_X_Nuc__CCNA_promoter_E2F_1__E2F_DBD_1_RB1_Ser332u_
          ξ(init_X_Nuc__CCNE_promoter_E2F_)                               :  + init_X_Nuc__CCNE_promoter_E2F_
          ξ(init_X_Nuc__CCNE_promoter_E2F_1__E2F_DBD_1_RB1_Ser332p_)      :  + init_X_Nuc__CCNE_promoter_E2F_1__E2F_DBD_1_RB1_Ser332p_
          ξ(init_X_Nuc__CCNE_promoter_E2F_1__E2F_DBD_1_RB1_Ser332u_)      :  + init_X_Nuc__CCNE_promoter_E2F_1__E2F_DBD_1_RB1_Ser332u_
          ξ(init_X_Nuc__E2F_DBD_1_RB1_Ser332p__E2F_promoter_E2F_1_)       :  + init_X_Nuc__E2F_DBD_1_RB1_Ser332p__E2F_promoter_E2F_1_
          ξ(init_X_Nuc__E2F_DBD_1_RB1_Ser332p__FBXO5_promoter_E2F_1_)     :  + init_X_Nuc__E2F_DBD_1_RB1_Ser332p__FBXO5_promoter_E2F_1_
          ξ(init_X_Nuc__E2F_DBD_1_RB1_Ser332p__FOXM1_promoter_E2F_1_)     :  + init_X_Nuc__E2F_DBD_1_RB1_Ser332p__FOXM1_promoter_E2F_1_
          ξ(init_X_Nuc__E2F_DBD_1_RB1_Ser332u__E2F_promoter_E2F_1_)       :  + init_X_Nuc__E2F_DBD_1_RB1_Ser332u__E2F_promoter_E2F_1_
          ξ(init_X_Nuc__E2F_DBD_1_RB1_Ser332u__FBXO5_promoter_E2F_1_)     :  + init_X_Nuc__E2F_DBD_1_RB1_Ser332u__FBXO5_promoter_E2F_1_
          ξ(init_X_Nuc__E2F_DBD_1_RB1_Ser332u__FOXM1_promoter_E2F_1_)     :  + init_X_Nuc__E2F_DBD_1_RB1_Ser332u__FOXM1_promoter_E2F_1_
          ξ(init_X_Nuc__E2F_DBD_RB1_1_Ser332p__RB1_E2F_1_Ser807_Ser811u_) :  + init_X_Nuc__E2F_DBD_RB1_1_Ser332p__RB1_E2F_1_Ser807_Ser811u_
          ξ(init_X_Nuc__E2F_DBD_RB1_1_Ser332u__RB1_E2F_1_Ser807_Ser811u_) :  + init_X_Nuc__E2F_DBD_RB1_1_Ser332u__RB1_E2F_1_Ser807_Ser811u_
          ξ(init_X_Nuc__E2F_DBD_RB1_Ser332p_)                             :  + init_X_Nuc__E2F_DBD_RB1_Ser332p_
          ξ(init_X_Nuc__E2F_DBD_RB1_Ser332u_)                             :  + init_X_Nuc__E2F_DBD_RB1_Ser332u_
          ξ(init_X_Nuc__E2F_promoter_E2F_)                                :  + init_X_Nuc__E2F_promoter_E2F_
          ξ(init_X_Nuc__FBXO5_promoter_E2F_)                              :  + init_X_Nuc__FBXO5_promoter_E2F_
          ξ(init_X_Nuc__FOXM1_promoter_E2F_)                              :  + init_X_Nuc__FOXM1_promoter_E2F_
          ξ(init_X_Nuc__RB1_E2F_Ser807_Ser811p_)                          :  + init_X_Nuc__RB1_E2F_Ser807_Ser811p_
          ξ(init_X_Nuc__RB1_E2F_Ser807_Ser811u_)                          :  + init_X_Nuc__RB1_E2F_Ser807_Ser811u_
          ξ(kAsE2fRb)                                                     :  - kAsE2fRb
          ξ(kAsEPx)                                                       :  - kAsEPx
          ξ(kSyCa2)                                                       :  - kSyCa2
          ξ(kSyCe2)                                                       :  - kSyCe2
          ξ(kSyE2f1)                                                      :  + kSyE2f1
          ξ(kSyEmi2)                                                      :  - kSyEmi2
          ξ(kSyFox2)                                                      :  - kSyFox2
          ξ(sE2F)                                                         :  - sE2F
          ξ(sRB1_pSer807Ser811)                                           :  - sRB1_pSer807Ser811

     X₄   (exact)
          ξ(init_X_Cyt__ENSA_ARPP19_PPP2R2B_1_Ser62_Ser67p__PPP2R2B_ENSA_ARPP19_1_) :  + init_X_Cyt__ENSA_ARPP19_PPP2R2B_1_Ser62_Ser67p__PPP2R2B_ENSA_ARPP19_1_
          ξ(init_X_Cyt__ENSA_ARPP19_PPP2R2B_Ser62_Ser67p_)                          :  + init_X_Cyt__ENSA_ARPP19_PPP2R2B_Ser62_Ser67p_
          ξ(init_X_Cyt__ENSA_ARPP19_PPP2R2B_Ser62_Ser67u_)                          :  + init_X_Cyt__ENSA_ARPP19_PPP2R2B_Ser62_Ser67u_
          ξ(init_X_Cyt__PPP2R2B_ENSA_ARPP19_)                                       :  + init_X_Cyt__PPP2R2B_ENSA_ARPP19_
          ξ(init_X_Nuc__ENSA_ARPP19_PPP2R2B_1_Ser62_Ser67p__PPP2R2B_ENSA_ARPP19_1_) :  + init_X_Nuc__ENSA_ARPP19_PPP2R2B_1_Ser62_Ser67p__PPP2R2B_ENSA_ARPP19_1_
          ξ(init_X_Nuc__ENSA_ARPP19_PPP2R2B_Ser62_Ser67p_)                          :  + init_X_Nuc__ENSA_ARPP19_PPP2R2B_Ser62_Ser67p_
          ξ(init_X_Nuc__ENSA_ARPP19_PPP2R2B_Ser62_Ser67u_)                          :  + init_X_Nuc__ENSA_ARPP19_PPP2R2B_Ser62_Ser67u_
          ξ(init_X_Nuc__PPP2R2B_ENSA_ARPP19_)                                       :  + init_X_Nuc__PPP2R2B_ENSA_ARPP19_
          ξ(kAspEB55)                                                               :  - kAspEB55
          ξ(kDpApc_2)                                                               :  - kDpApc_2
          ξ(kDpCdc25)                                                               :  - kDpCdc25
          ξ(kDpE2f2)                                                                :  - kDpE2f2
          ξ(kDpGw2)                                                                 :  - kDpGw2
          ξ(kDpWee)                                                                 :  - kDpWee

     X₅   (exact)
          ξ(init_X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355p__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_) :  + init_X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355p__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_
          ξ(init_X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355u__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_) :  + init_X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355u__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_
          ξ(init_X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__CDC20_APC_1_)                                             :  + init_X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__CDC20_APC_1_
          ξ(init_X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__FZR1_APC_1_FBXO5_nTermu_)                                 :  + init_X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__FZR1_APC_1_FBXO5_nTermu_
          ξ(init_X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355u__FZR1_APC_1_FBXO5_nTermu_)                                 :  + init_X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355u__FZR1_APC_1_FBXO5_nTermu_
          ξ(init_X_Cyt__APC_FBXO5_FZR1_CDC20_Ser355p_)                                                            :  + init_X_Cyt__APC_FBXO5_FZR1_CDC20_Ser355p_
          ξ(init_X_Cyt__APC_FBXO5_FZR1_CDC20_Ser355u_)                                                            :  + init_X_Cyt__APC_FBXO5_FZR1_CDC20_Ser355u_
          ξ(init_X_Cyt__CDC20_APC_)                                                                               :  + init_X_Cyt__CDC20_APC_
          ξ(init_X_Cyt__FBXO5_APC_FZR1_Ser182p_)                                                                  :  + init_X_Cyt__FBXO5_APC_FZR1_Ser182p_
          ξ(init_X_Cyt__FBXO5_APC_FZR1_Ser182u_)                                                                  :  + init_X_Cyt__FBXO5_APC_FZR1_Ser182u_
          ξ(init_X_Cyt__FZR1_APC_FBXO5_nTermp_)                                                                   :  + init_X_Cyt__FZR1_APC_FBXO5_nTermp_
          ξ(init_X_Cyt__FZR1_APC_FBXO5_nTermu_)                                                                   :  + init_X_Cyt__FZR1_APC_FBXO5_nTermu_
          ξ(init_X_Nuc__APC_FBXO5_1_FZR1_CDC20_2_Ser355p__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_) :  + init_X_Nuc__APC_FBXO5_1_FZR1_CDC20_2_Ser355p__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_
          ξ(init_X_Nuc__APC_FBXO5_1_FZR1_CDC20_2_Ser355u__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_) :  + init_X_Nuc__APC_FBXO5_1_FZR1_CDC20_2_Ser355u__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_
          ξ(init_X_Nuc__APC_FBXO5_FZR1_CDC20_1_Ser355p__CDC20_APC_1_)                                             :  + init_X_Nuc__APC_FBXO5_FZR1_CDC20_1_Ser355p__CDC20_APC_1_
          ξ(init_X_Nuc__APC_FBXO5_FZR1_CDC20_1_Ser355p__FZR1_APC_1_FBXO5_nTermu_)                                 :  + init_X_Nuc__APC_FBXO5_FZR1_CDC20_1_Ser355p__FZR1_APC_1_FBXO5_nTermu_
          ξ(init_X_Nuc__APC_FBXO5_FZR1_CDC20_1_Ser355u__FZR1_APC_1_FBXO5_nTermu_)                                 :  + init_X_Nuc__APC_FBXO5_FZR1_CDC20_1_Ser355u__FZR1_APC_1_FBXO5_nTermu_
          ξ(init_X_Nuc__APC_FBXO5_FZR1_CDC20_Ser355p_)                                                            :  + init_X_Nuc__APC_FBXO5_FZR1_CDC20_Ser355p_
          ξ(init_X_Nuc__APC_FBXO5_FZR1_CDC20_Ser355u_)                                                            :  + init_X_Nuc__APC_FBXO5_FZR1_CDC20_Ser355u_
          ξ(init_X_Nuc__CDC20_APC_)                                                                               :  + init_X_Nuc__CDC20_APC_
          ξ(init_X_Nuc__FBXO5_APC_FZR1_Ser182p_)                                                                  :  + init_X_Nuc__FBXO5_APC_FZR1_Ser182p_
          ξ(init_X_Nuc__FBXO5_APC_FZR1_Ser182u_)                                                                  :  + init_X_Nuc__FBXO5_APC_FZR1_Ser182u_
          ξ(init_X_Nuc__FZR1_APC_FBXO5_nTermp_)                                                                   :  + init_X_Nuc__FZR1_APC_FBXO5_nTermp_
          ξ(init_X_Nuc__FZR1_APC_FBXO5_nTermu_)                                                                   :  + init_X_Nuc__FZR1_APC_FBXO5_nTermu_
          ξ(kAsACE)                                                                                               :  - kAsACE
          ξ(kAsACdh)                                                                                              :  - kAsACdh
          ξ(kAspACdc)                                                                                             :  - kAspACdc
          ξ(kDeCa2)                                                                                               :  - kDeCa2
          ξ(kDeCa3)                                                                                               :  - kDeCa3
          ξ(kDeCb2)                                                                                               :  - kDeCb2
          ξ(kDeCb3)                                                                                               :  - kDeCb3
          ξ(kDeCdc_2)                                                                                             :  - kDeCdc_2
          ξ(kDeFox2)                                                                                              :  - kDeFox2
          ξ(kDeSkp2_2)                                                                                            :  - kDeSkp2_2
          ξ(kSyCdc_1)                                                                                             :  + kSyCdc_1
          ξ(kSyCdc_2)                                                                                             :  + kSyCdc_2
          ξ(kSyEmi1)                                                                                              :  + kSyEmi1
          ξ(kSyEmi2)                                                                                              :  + kSyEmi2

     X₆   (exact)
          ξ(init_X_Cyt__FOXM1_DBD_Thr600p_)                           :  + init_X_Cyt__FOXM1_DBD_Thr600p_
          ξ(init_X_Cyt__FOXM1_DBD_Thr600u_)                           :  + init_X_Cyt__FOXM1_DBD_Thr600u_
          ξ(init_X_Nuc__CCNB_promoter_FOXM1_)                         :  + init_X_Nuc__CCNB_promoter_FOXM1_
          ξ(init_X_Nuc__CCNB_promoter_FOXM1_1__FOXM1_DBD_1_Thr600p_)  :  + init_X_Nuc__CCNB_promoter_FOXM1_1__FOXM1_DBD_1_Thr600p_
          ξ(init_X_Nuc__CDC20_promoter_FOXM1_)                        :  + init_X_Nuc__CDC20_promoter_FOXM1_
          ξ(init_X_Nuc__CDC20_promoter_FOXM1_1__FOXM1_DBD_1_Thr600p_) :  + init_X_Nuc__CDC20_promoter_FOXM1_1__FOXM1_DBD_1_Thr600p_
          ξ(init_X_Nuc__FOXM1_DBD_Thr600p_)                           :  + init_X_Nuc__FOXM1_DBD_Thr600p_
          ξ(init_X_Nuc__FOXM1_DBD_Thr600u_)                           :  + init_X_Nuc__FOXM1_DBD_Thr600u_
          ξ(kAsFPcb)                                                  :  - kAsFPcb
          ξ(kAsFPcdc)                                                 :  - kAsFPcdc
          ξ(kSyCb2)                                                   :  - kSyCb2
          ξ(kSyCdc_2)                                                 :  - kSyCdc_2
          ξ(kSyFox1)                                                  :  + kSyFox1
          ξ(kSyFox2)                                                  :  + kSyFox2

     X₇   (exact)
          ξ(init_X_Cyt__WEE1_Ser123p_) :  + init_X_Cyt__WEE1_Ser123p_
          ξ(init_X_Cyt__WEE1_Ser123u_) :  + init_X_Cyt__WEE1_Ser123u_
          ξ(init_X_Nuc__WEE1_Ser123p_) :  + init_X_Nuc__WEE1_Ser123p_
          ξ(init_X_Nuc__WEE1_Ser123u_) :  + init_X_Nuc__WEE1_Ser123u_
          ξ(kWee1)                     :  - kWee1
          ξ(kWee2)                     :  - kWee2

     X₈   (exact)
          ξ(init_X_Cyt__CDC25_pSitesp_) :  + init_X_Cyt__CDC25_pSitesp_
          ξ(init_X_Cyt__CDC25_pSitesu_) :  + init_X_Cyt__CDC25_pSitesu_
          ξ(init_X_Nuc__CDC25_pSitesp_) :  + init_X_Nuc__CDC25_pSitesp_
          ξ(init_X_Nuc__CDC25_pSitesu_) :  + init_X_Nuc__CDC25_pSitesu_
          ξ(kCdc25_1)                   :  - kCdc25_1
          ξ(kCdc25_2)                   :  - kCdc25_2

     X₉   (exact)
          ξ(init_X_Cyt__MASTL_Thr198p_) :  + init_X_Cyt__MASTL_Thr198p_
          ξ(init_X_Cyt__MASTL_Thr198u_) :  + init_X_Cyt__MASTL_Thr198u_
          ξ(init_X_Nuc__MASTL_Thr198p_) :  + init_X_Nuc__MASTL_Thr198p_
          ξ(init_X_Nuc__MASTL_Thr198u_) :  + init_X_Nuc__MASTL_Thr198u_
          ξ(kPhEnsa)                    :  - kPhEnsa

     X₁₀  (exact)
          ξ(init_X_Cyt__SKP2) :  + init_X_Cyt__SKP2
          ξ(init_X_Nuc__SKP2) :  + init_X_Nuc__SKP2
          ξ(kDeCDKN1A_2)      :  - kDeCDKN1A_2
          ξ(kDeCDKN1B_2)      :  - kDeCDKN1B_2
          ξ(kDeE2f2)          :  - kDeE2f2
          ξ(kSySkp2)          :  + kSySkp2
          ξ(sSKP2)            :  - sSKP2

     X₁₁  (exact)
          ξ(init_X_Cyt__FOXO_DBD_)                           :  + init_X_Cyt__FOXO_DBD_
          ξ(init_X_Nuc__CDKN1B_promoter_FOXO_)               :  + init_X_Nuc__CDKN1B_promoter_FOXO_
          ξ(init_X_Nuc__CDKN1B_promoter_FOXO_1__FOXO_DBD_1_) :  + init_X_Nuc__CDKN1B_promoter_FOXO_1__FOXO_DBD_1_
          ξ(init_X_Nuc__FOXO_DBD_)                           :  + init_X_Nuc__FOXO_DBD_
          ξ(kAsFOXOPCDKN1B)                                  :  - kAsFOXOPCDKN1B
          ξ(kSyCDKN1B_2)                                     :  - kSyCDKN1B_2

     X₁₂  (exact)
          ξ(init_X_Nuc__CDKN1A_promoter_TP53_) :  + init_X_Nuc__CDKN1A_promoter_TP53_

     X₁₃  (exact)
          ξ(init_X_Num__NUP_pSitesu_)                                                                  :  + init_X_Num__NUP_pSitesu_
          ξ(kExImAPC_FBXO51_FZR1_CDC202_Ser355p__FBXO5_APC1_FZR13_Ser182u__FZR1_APC2_FBXO53_nTermu__1) :  - kExImAPC_FBXO51_FZR1_CDC202_Ser355p__FBXO5_APC1_FZR13_Ser182u__FZR1_APC2_FBXO53_nTermu__1
          ξ(kExImAPC_FBXO51_FZR1_CDC202_Ser355u__FBXO5_APC1_FZR13_Ser182u__FZR1_APC2_FBXO53_nTermu__1) :  - kExImAPC_FBXO51_FZR1_CDC202_Ser355u__FBXO5_APC1_FZR13_Ser182u__FZR1_APC2_FBXO53_nTermu__1
          ξ(kExImAPC_FBXO5_FZR1_CDC201_Ser355p__CDC20_APC1__1)                                         :  - kExImAPC_FBXO5_FZR1_CDC201_Ser355p__CDC20_APC1__1
          ξ(kExImAPC_FBXO5_FZR1_CDC201_Ser355p__FZR1_APC1_FBXO5_nTermu__1)                             :  - kExImAPC_FBXO5_FZR1_CDC201_Ser355p__FZR1_APC1_FBXO5_nTermu__1
          ξ(kExImAPC_FBXO5_FZR1_CDC201_Ser355u__FZR1_APC1_FBXO5_nTermu__1)                             :  - kExImAPC_FBXO5_FZR1_CDC201_Ser355u__FZR1_APC1_FBXO5_nTermu__1
          ξ(kExImAPC_FBXO5_FZR1_CDC20_Ser355p__1)                                                      :  - kExImAPC_FBXO5_FZR1_CDC20_Ser355p__1
          ξ(kExImAPC_FBXO5_FZR1_CDC20_Ser355u__1)                                                      :  - kExImAPC_FBXO5_FZR1_CDC20_Ser355u__1

   ... 185 more lines, see the printed result of the script

Reduction
---------

.. code-block:: text

   Reduced 16 of 16 directions; the section of X₁₄ covers only part of the declared domain.
   {X₁₄} leaves unproven: every level set of the invariants is one orbit.

   Trafo (non-identity entries)
     init_X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355p__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_ = q
                                                                                                            _
                                                                                                            5
                                                                                                            *
                                                                                                            q
                                                                                                            _
                                                                                                            6
                                                                                                            7
                                                                                                            *
                                                                                                            q
                                                                                                            _
                                                                                                            6
                                                                                                            8
                                                                                                            ^
                                                                                                            q
                                                                                                            _
                                                                                                            3
                                                                                                            9
                                                                                                            *
                                                                                                            q
                                                                                                            _
                                                                                                            6
                                                                                                            9
                                                                                                            ^
                                                                                                            q
                                                                                                            _
                                                                                                            3
                                                                                                            6
     init_X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355u__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_ = q
                                                                                                            _
                                                                                                            6
                                                                                                            *
                                                                                                            q
                                                                                                            _
                                                                                                            6
                                                                                                            7
                                                                                                            *
                                                                                                            q
                                                                                                            _
                                                                                                            6
                                                                                                            8
                                                                                                            ^
                                                                                                            q
                                                                                                            _
                                                                                                            3
                                                                                                            9
                                                                                                            *
                                                                                                            q
                                                                                                            _
                                                                                                            6
                                                                                                            9
                                                                                                            ^
                                                                                                            q
                                                                                                            _
                                                                                                            3
                                                                                                            6
     init_X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__CDC20_APC_1_                                             = q
                                                                                                            _
                                                                                                            6
                                                                                                            7
                                                                                                            *
                                                                                                            q
                                                                                                            _
                                                                                                            6
                                                                                                            8
                                                                                                            ^
                                                                                                            q
                                                                                                            _
                                                                                                            3
                                                                                                            9
                                                                                                            *
                                                                                                            q
                                                                                                            _
                                                                                                            6
                                                                                                            9
                                                                                                            ^
                                                                                                            q
                                                                                                            _
                                                                                                            3
                                                                                                            6
                                                                                                            *
                                                                                                            q
                                                                                                            _
                                                                                                            7
     init_X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__FZR1_APC_1_FBXO5_nTermu_                                 = q
                                                                                                            _
                                                                                                            6
                                                                                                            7
                                                                                                            *
                                                                                                            q
                                                                                                            _
                                                                                                            6
                                                                                                            8
                                                                                                            ^
                                                                                                            q
                                                                                                            _
                                                                                                            3
                                                                                                            9
                                                                                                            *
                                                                                                            q
                                                                                                            _
                                                                                                            6
                                                                                                            9
                                                                                                            ^
                                                                                                            q
                                                                                                            _
                                                                                                            3
                                                                                                            6
                                                                                                            *
                                                                                                            q
                                                                                                            _
                                                                                                            8
     init_X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355u__FZR1_APC_1_FBXO5_nTermu_                                 = q
                                                                                                            _
                                                                                                            6
                                                                                                            7
                                                                                                            *
                                                                                                            q
                                                                                                            _
                                                                                                            6
                                                                                                            8
                                                                                                            ^
                                                                                                            q
                                                                                                            _
                                                                                                            3
                                                                                                            9
                                                                                                            *
                                                                                                            q
                                                                                                            _
                                                                                                            6
                                                                                                            9
                                                                                                            ^
                                                                                                            q
                                                                                                            _
                                                                                                            3
                                                                                                            6
                                                                                                            *
                                                                                                            q
                                                                                                            _
                                                                                                            9
     init_X_Cyt__APC_FBXO5_FZR1_CDC20_Ser355p_                                                            = q
                                                                                                            _
                                                                                                            1
                                                                                                            0
                                                                                                            *
                                                                                                            q
                                                                                                            _
                                                                                                            6
                                                                                                            7
                                                                                                            *
                                                                                                            q
                                                                                                            _
                                                                                                            6
                                                                                                            8
                                                                                                            ^
                                                                                                            q
                                                                                                            _
                                                                                                            3
                                                                                                            9
                                                                                                            *
                                                                                                            q
                                                                                                            _
                                                                                                            6
                                                                                                            9
                                                                                                            ^
                                                                                                            q
                                                                                                            _
                                                                                                            3
                                                                                                            6
     init_X_Cyt__APC_FBXO5_FZR1_CDC20_Ser355u_                                                            = q
                                                                                                            _
                                                                                                            1
                                                                                                            1
                                                                                                            *
                                                                                                            q
                                                                                                            _
                                                                                                            6
                                                                                                            7
                                                                                                            *
                                                                                                            q
                                                                                                            _
                                                                                                            6
                                                                                                            8
                                                                                                            ^
                                                                                                            q
                                                                                                            _
                                                                                                            3
                                                                                                            9
                                                                                                            *
                                                                                                            q
                                                                                                            _
                                                                                                            6
                                                                                                            9
                                                                                                            ^
                                                                                                            q
                                                                                                            _
                                                                                                            3
                                                                                                            6
     init_X_Cyt__CCNA_CDKN1A_B_                                                                           = 1
     init_X_Cyt__CCND                                                                                     = 1
     init_X_Cyt__CDC20_APC_                                                                               = q
                                                                                                            _
                                                                                                            1
                                                                                                            2
                                                                                                            *
                                                                                                            q
                                                                                                            _
                                                                                                            6
                                                                                                            7
                                                                                                            *
                                                                                                            q
                                                                                                            _
                                                                                                            6
                                                                                                            8
                                                                                                            ^
                                                                                                            q
                                                                                                            _
                                                                                                            3
                                                                                                            9
                                                                                                            *
                                                                                                            q
                                                                                                            _
                                                                                                            6
                                                                                                            9
                                                                                                            ^
                                                                                                            q
                                                                                                            _
                                                                                                            3
                                                                                                            6
     init_X_Cyt__CDC25_pSitesp_                                                                           = 1
     init_X_Cyt__E2F_DBD_RB1_1_Ser332p__RB1_E2F_1_Ser807_Ser811u_                                         = 1
     init_X_Cyt__ENSA_ARPP19_PPP2R2B_1_Ser62_Ser67p__PPP2R2B_ENSA_ARPP19_1_                               = 1
     init_X_Cyt__FBXO5_APC_FZR1_Ser182p_                                                                  = q
                                                                                                            _
                                                                                                            1
                                                                                                            3
                                                                                                            *
                                                                                                            q
                                                                                                            _
                                                                                                            6
                                                                                                            7
                                                                                                            *
                                                                                                            q
                                                                                                            _
                                                                                                            6
                                                                                                            8

   ... 2012 more lines, see the printed result of the script

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt X_Cyt__CCND = -9*X_Cyt__CCND*init_X_Num__NUP_pSitesu_*kImImCCND_1/1000 + 9*X_Nuc__CCND*init_X_Num__NUP_pSitesu_*kExImCCND_1/1000
   d/dt X_Cyt__CCNE_CDKN1A_B_ = -X_Cyt__CCNA_CDKN1A_B_*X_Cyt__CCNE_CDKN1A_B_*kPhCeA + X_Cyt__CCNA_CDKN1A_B_*X_Cyt__CCNE_CDKN1A_B_1__CDKN1A_CCNE_A_B_1_Ser130u_*kPhCDKN1AByCa + X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*X_Cyt__CCNE_CDKN1A_B_1__CDKN1A_CCNE_A_B_1_Ser130u_*kPhCDKN1AByCb - X_Cyt__CCNE_CDKN1A_B_^2*kPhCeE + X_Cyt__CCNE_CDKN1A_B_*X_Cyt__CCNE_CDKN1A_B_1__CDKN1A_CCNE_A_B_1_Ser130u_*kPhCDKN1AByCe - X_Cyt__CCNE_CDKN1A_B_*X_Cyt__CDKN1A_CCNE_A_B_Ser130u_*kAsCdkn1aC - X_Cyt__CCNE_CDKN1A_B_*X_Cyt__CDKN1B_CCNE_A_Thr187p_*kAsCdkn1bC - X_Cyt__CCNE_CDKN1A_B_*X_Cyt__CDKN1B_CCNE_A_Thr187u_*kAsCdkn1bC - 9*X_Cyt__CCNE_CDKN1A_B_*init_X_Num__NUP_pSitesu_*kImImCCNE_CDKN1A_B__1/1000 - X_Cyt__CCNE_CDKN1A_B_*kDeCe + X_Cyt__CCNE_CDKN1A_B_1__CDKN1A_CCNE_A_B_1_Ser130u_*X_Cyt__SKP2*kDeCDKN1A_2 + X_Cyt__CCNE_CDKN1A_B_1__CDKN1A_CCNE_A_B_1_Ser130u_*kDeCDKN1A_1 + X_Cyt__CCNE_CDKN1A_B_1__CDKN1A_CCNE_A_B_1_Ser130u_*kDiCdkn1aC + X_Cyt__CCNE_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187p_*X_Cyt__SKP2*kDeCDKN1B_2 + X_Cyt__CCNE_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187p_*kDeCDKN1B_1 + X_Cyt__CCNE_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187p_*kDiCdkn1bC + X_Cyt__CCNE_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187u_*kDeCDKN1B_1 + X_Cyt__CCNE_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187u_*kDiCdkn1bC + 9*X_Nuc__CCNE_CDKN1A_B_*init_X_Num__NUP_pSitesu_*kExImCCNE_CDKN1A_B__1/1000 + X_Nuc__CCNE_promoter_E2F_1__E2F_DBD_1_RB1_Ser332p_*kSyCe2 + X_Nuc__CCNE_promoter_E2F_1__E2F_DBD_1_RB1_Ser332u_*kSyCe2 + kSyCe1
   d/dt X_Cyt__E2F_DBD_RB1_Ser332u_ = X_Cyt__CCNA_CDKN1A_B_*X_Cyt__E2F_DBD_RB1_1_Ser332u__RB1_E2F_1_Ser807_Ser811u_*kPhRb - X_Cyt__CCNA_CDKN1A_B_*X_Cyt__E2F_DBD_RB1_Ser332u_*kPhE2f + X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*X_Cyt__E2F_DBD_RB1_1_Ser332u__RB1_E2F_1_Ser807_Ser811u_*kPhRb - X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*X_Cyt__E2F_DBD_RB1_Ser332u_*kPhE2f + X_Cyt__CCND*X_Cyt__E2F_DBD_RB1_1_Ser332u__RB1_E2F_1_Ser807_Ser811u_*kPhRbD + X_Cyt__CCNE_CDKN1A_B_*X_Cyt__E2F_DBD_RB1_1_Ser332u__RB1_E2F_1_Ser807_Ser811u_*kPhRbE + X_Cyt__E2F_DBD_RB1_1_Ser332u__RB1_E2F_1_Ser807_Ser811u_*kDiE2fRb + X_Cyt__E2F_DBD_RB1_Ser332p_*X_Cyt__PPP2R2B_ENSA_ARPP19_*kDpE2f2 + X_Cyt__E2F_DBD_RB1_Ser332p_*kDpE2f1 - X_Cyt__E2F_DBD_RB1_Ser332u_*X_Cyt__RB1_E2F_Ser807_Ser811u_*kAsE2fRb - 9*X_Cyt__E2F_DBD_RB1_Ser332u_*init_X_Num__NUP_pSitesu_*kImImE2F_DBD_RB1_Ser332u__1/1000 - X_Cyt__E2F_DBD_RB1_Ser332u_*kDeE2f1 + X_Nuc__E2F_DBD_1_RB1_Ser332p__E2F_promoter_E2F_1_*kSyE2f2 + X_Nuc__E2F_DBD_1_RB1_Ser332u__E2F_promoter_E2F_1_*kSyE2f2 + 9*X_Nuc__E2F_DBD_RB1_Ser332u_*init_X_Num__NUP_pSitesu_*kExImE2F_DBD_RB1_Ser332u__1/1000 + kSyE2f1
   d/dt X_Cyt__E2F_DBD_RB1_Ser332p_ = X_Cyt__CCNA_CDKN1A_B_*X_Cyt__E2F_DBD_RB1_1_Ser332p__RB1_E2F_1_Ser807_Ser811u_*kPhRb + X_Cyt__CCNA_CDKN1A_B_*X_Cyt__E2F_DBD_RB1_Ser332u_*kPhE2f + X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*X_Cyt__E2F_DBD_RB1_1_Ser332p__RB1_E2F_1_Ser807_Ser811u_*kPhRb + X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*X_Cyt__E2F_DBD_RB1_Ser332u_*kPhE2f + X_Cyt__CCND*X_Cyt__E2F_DBD_RB1_1_Ser332p__RB1_E2F_1_Ser807_Ser811u_*kPhRbD + X_Cyt__CCNE_CDKN1A_B_*X_Cyt__E2F_DBD_RB1_1_Ser332p__RB1_E2F_1_Ser807_Ser811u_*kPhRbE + X_Cyt__E2F_DBD_RB1_1_Ser332p__RB1_E2F_1_Ser807_Ser811u_*kDiE2fRb - X_Cyt__E2F_DBD_RB1_Ser332p_*X_Cyt__PPP2R2B_ENSA_ARPP19_*kDpE2f2 - X_Cyt__E2F_DBD_RB1_Ser332p_*X_Cyt__RB1_E2F_Ser807_Ser811u_*kAsE2fRb - X_Cyt__E2F_DBD_RB1_Ser332p_*X_Cyt__SKP2*kDeE2f2 - 9*X_Cyt__E2F_DBD_RB1_Ser332p_*init_X_Num__NUP_pSitesu_*kImImE2F_DBD_RB1_Ser332p__1/1000 - X_Cyt__E2F_DBD_RB1_Ser332p_*kDeE2f1 - X_Cyt__E2F_DBD_RB1_Ser332p_*kDpE2f1 + 9*X_Nuc__E2F_DBD_RB1_Ser332p_*init_X_Num__NUP_pSitesu_*kExImE2F_DBD_RB1_Ser332p__1/1000
   d/dt X_Cyt__CCNA_CDKN1A_B_ = -X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__CDC20_APC_1_*X_Cyt__CCNA_CDKN1A_B_*kDeCa3 - X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__FZR1_APC_1_FBXO5_nTermu_*X_Cyt__CCNA_CDKN1A_B_*kDeCa2 - X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355u__FZR1_APC_1_FBXO5_nTermu_*X_Cyt__CCNA_CDKN1A_B_*kDeCa2 + X_Cyt__CCNA_CDKN1A_B_*X_Cyt__CCNA_CDKN1A_B_1__CDKN1A_CCNE_A_B_1_Ser130u_*kPhCDKN1AByCa - X_Cyt__CCNA_CDKN1A_B_*X_Cyt__CDKN1A_CCNE_A_B_Ser130u_*kAsCdkn1aC - X_Cyt__CCNA_CDKN1A_B_*X_Cyt__CDKN1B_CCNE_A_Thr187p_*kAsCdkn1bC - X_Cyt__CCNA_CDKN1A_B_*X_Cyt__CDKN1B_CCNE_A_Thr187u_*kAsCdkn1bC - 9*X_Cyt__CCNA_CDKN1A_B_*init_X_Num__NUP_pSitesu_*kImImCCNA_CDKN1A_B__1/1000 - X_Cyt__CCNA_CDKN1A_B_*kDeCa1 + X_Cyt__CCNA_CDKN1A_B_1__CDKN1A_CCNE_A_B_1_Ser130u_*X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*kPhCDKN1AByCb + X_Cyt__CCNA_CDKN1A_B_1__CDKN1A_CCNE_A_B_1_Ser130u_*X_Cyt__CCNE_CDKN1A_B_*kPhCDKN1AByCe + X_Cyt__CCNA_CDKN1A_B_1__CDKN1A_CCNE_A_B_1_Ser130u_*X_Cyt__SKP2*kDeCDKN1A_2 + X_Cyt__CCNA_CDKN1A_B_1__CDKN1A_CCNE_A_B_1_Ser130u_*kDeCDKN1A_1 + X_Cyt__CCNA_CDKN1A_B_1__CDKN1A_CCNE_A_B_1_Ser130u_*kDiCdkn1aC + X_Cyt__CCNA_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187p_*X_Cyt__SKP2*kDeCDKN1B_2 + X_Cyt__CCNA_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187p_*kDeCDKN1B_1 + X_Cyt__CCNA_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187p_*kDiCdkn1bC + X_Cyt__CCNA_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187u_*kDeCDKN1B_1 + X_Cyt__CCNA_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187u_*kDiCdkn1bC + 9*X_Nuc__CCNA_CDKN1A_B_*init_X_Num__NUP_pSitesu_*kExImCCNA_CDKN1A_B__1/1000 + X_Nuc__CCNA_promoter_E2F_1__E2F_DBD_1_RB1_Ser332p_*kSyCa2 + X_Nuc__CCNA_promoter_E2F_1__E2F_DBD_1_RB1_Ser332u_*kSyCa2 + kSyCa1
   d/dt X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_ = -X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__CDC20_APC_1_*X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*kDeCb3 - X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__FZR1_APC_1_FBXO5_nTermu_*X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*kDeCb2 - X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355u__FZR1_APC_1_FBXO5_nTermu_*X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*kDeCb2 + X_Cyt__CCNA_CDKN1A_B_*X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_1__CDKN1A_CCNE_A_B_1_Ser130u_*kPhCDKN1AByCa + X_Cyt__CCNB_CDK1_Thr14_Tyr15p_CDKN1A_*X_Cyt__CDC25_pSitesp_*kCdc25_2 + X_Cyt__CCNB_CDK1_Thr14_Tyr15p_CDKN1A_*X_Cyt__CDC25_pSitesu_*kCdc25_1 + X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_1__CDKN1A_CCNE_A_B_1_Ser130u_*kPhCDKN1AByCb - X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*X_Cyt__CDKN1A_CCNE_A_B_Ser130u_*kAsCdkn1aC - X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*X_Cyt__WEE1_Ser123p_*kWee1 - X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*X_Cyt__WEE1_Ser123u_*kWee2 - 9*X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*init_X_Num__NUP_pSitesu_*kImImCCNB_CDK1_Thr14_Tyr15u_CDKN1A__1/1000 - X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*kDeCb1 + X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_1__CDKN1A_CCNE_A_B_1_Ser130u_*X_Cyt__CCNE_CDKN1A_B_*kPhCDKN1AByCe + X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_1__CDKN1A_CCNE_A_B_1_Ser130u_*X_Cyt__SKP2*kDeCDKN1A_2 + X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_1__CDKN1A_CCNE_A_B_1_Ser130u_*kDeCDKN1A_1 + X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_1__CDKN1A_CCNE_A_B_1_Ser130u_*kDiCdkn1aC + 9*X_Nuc__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*init_X_Num__NUP_pSitesu_*kExImCCNB_CDK1_Thr14_Tyr15u_CDKN1A__1/1000 + X_Nuc__CCNB_promoter_FOXM1_1__FOXM1_DBD_1_Thr600p_*kSyCb2 + kSyCb1
   d/dt X_Cyt__E2F_DBD_RB1_1_Ser332u__RB1_E2F_1_Ser807_Ser811u_ = -X_Cyt__CCNA_CDKN1A_B_*X_Cyt__E2F_DBD_RB1_1_Ser332u__RB1_E2F_1_Ser807_Ser811u_*kPhE2f - X_Cyt__CCNA_CDKN1A_B_*X_Cyt__E2F_DBD_RB1_1_Ser332u__RB1_E2F_1_Ser807_Ser811u_*kPhRb - X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*X_Cyt__E2F_DBD_RB1_1_Ser332u__RB1_E2F_1_Ser807_Ser811u_*kPhE2f - X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*X_Cyt__E2F_DBD_RB1_1_Ser332u__RB1_E2F_1_Ser807_Ser811u_*kPhRb - X_Cyt__CCND*X_Cyt__E2F_DBD_RB1_1_Ser332u__RB1_E2F_1_Ser807_Ser811u_*kPhRbD - X_Cyt__CCNE_CDKN1A_B_*X_Cyt__E2F_DBD_RB1_1_Ser332u__RB1_E2F_1_Ser807_Ser811u_*kPhRbE + X_Cyt__E2F_DBD_RB1_1_Ser332p__RB1_E2F_1_Ser807_Ser811u_*X_Cyt__PPP2R2B_ENSA_ARPP19_*kDpE2f2 + X_Cyt__E2F_DBD_RB1_1_Ser332p__RB1_E2F_1_Ser807_Ser811u_*kDpE2f1 - 9*X_Cyt__E2F_DBD_RB1_1_Ser332u__RB1_E2F_1_Ser807_Ser811u_*init_X_Num__NUP_pSitesu_*kImImE2F_DBD_RB11_Ser332u__RB1_E2F1_Ser807_Ser811u__1/1000 - X_Cyt__E2F_DBD_RB1_1_Ser332u__RB1_E2F_1_Ser807_Ser811u_*kDeE2f1 - X_Cyt__E2F_DBD_RB1_1_Ser332u__RB1_E2F_1_Ser807_Ser811u_*kDiE2fRb + X_Cyt__E2F_DBD_RB1_Ser332u_*X_Cyt__RB1_E2F_Ser807_Ser811u_*kAsE2fRb + 9*X_Nuc__E2F_DBD_RB1_1_Ser332u__RB1_E2F_1_Ser807_Ser811u_*init_X_Num__NUP_pSitesu_*kExImE2F_DBD_RB11_Ser332u__RB1_E2F1_Ser807_Ser811u__1/1000
   d/dt X_Cyt__E2F_DBD_RB1_1_Ser332p__RB1_E2F_1_Ser807_Ser811u_ = -X_Cyt__CCNA_CDKN1A_B_*X_Cyt__E2F_DBD_RB1_1_Ser332p__RB1_E2F_1_Ser807_Ser811u_*kPhRb + X_Cyt__CCNA_CDKN1A_B_*X_Cyt__E2F_DBD_RB1_1_Ser332u__RB1_E2F_1_Ser807_Ser811u_*kPhE2f - X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*X_Cyt__E2F_DBD_RB1_1_Ser332p__RB1_E2F_1_Ser807_Ser811u_*kPhRb + X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*X_Cyt__E2F_DBD_RB1_1_Ser332u__RB1_E2F_1_Ser807_Ser811u_*kPhE2f - X_Cyt__CCND*X_Cyt__E2F_DBD_RB1_1_Ser332p__RB1_E2F_1_Ser807_Ser811u_*kPhRbD - X_Cyt__CCNE_CDKN1A_B_*X_Cyt__E2F_DBD_RB1_1_Ser332p__RB1_E2F_1_Ser807_Ser811u_*kPhRbE - X_Cyt__E2F_DBD_RB1_1_Ser332p__RB1_E2F_1_Ser807_Ser811u_*X_Cyt__PPP2R2B_ENSA_ARPP19_*kDpE2f2 - X_Cyt__E2F_DBD_RB1_1_Ser332p__RB1_E2F_1_Ser807_Ser811u_*X_Cyt__SKP2*kDeE2f2 - 9*X_Cyt__E2F_DBD_RB1_1_Ser332p__RB1_E2F_1_Ser807_Ser811u_*init_X_Num__NUP_pSitesu_*kImImE2F_DBD_RB11_Ser332p__RB1_E2F1_Ser807_Ser811u__1/1000 - X_Cyt__E2F_DBD_RB1_1_Ser332p__RB1_E2F_1_Ser807_Ser811u_*kDeE2f1 - X_Cyt__E2F_DBD_RB1_1_Ser332p__RB1_E2F_1_Ser807_Ser811u_*kDiE2fRb - X_Cyt__E2F_DBD_RB1_1_Ser332p__RB1_E2F_1_Ser807_Ser811u_*kDpE2f1 + X_Cyt__E2F_DBD_RB1_Ser332p_*X_Cyt__RB1_E2F_Ser807_Ser811u_*kAsE2fRb + 9*X_Nuc__E2F_DBD_RB1_1_Ser332p__RB1_E2F_1_Ser807_Ser811u_*init_X_Num__NUP_pSitesu_*kExImE2F_DBD_RB11_Ser332p__RB1_E2F1_Ser807_Ser811u__1/1000
   d/dt X_Cyt__RB1_E2F_Ser807_Ser811u_ = -X_Cyt__CCNA_CDKN1A_B_*X_Cyt__RB1_E2F_Ser807_Ser811u_*kPhRb - X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*X_Cyt__RB1_E2F_Ser807_Ser811u_*kPhRb - X_Cyt__CCND*X_Cyt__RB1_E2F_Ser807_Ser811u_*kPhRbD - X_Cyt__CCNE_CDKN1A_B_*X_Cyt__RB1_E2F_Ser807_Ser811u_*kPhRbE + X_Cyt__E2F_DBD_RB1_1_Ser332p__RB1_E2F_1_Ser807_Ser811u_*X_Cyt__SKP2*kDeE2f2 + X_Cyt__E2F_DBD_RB1_1_Ser332p__RB1_E2F_1_Ser807_Ser811u_*kDeE2f1 + X_Cyt__E2F_DBD_RB1_1_Ser332p__RB1_E2F_1_Ser807_Ser811u_*kDiE2fRb + X_Cyt__E2F_DBD_RB1_1_Ser332u__RB1_E2F_1_Ser807_Ser811u_*kDeE2f1 + X_Cyt__E2F_DBD_RB1_1_Ser332u__RB1_E2F_1_Ser807_Ser811u_*kDiE2fRb - X_Cyt__E2F_DBD_RB1_Ser332p_*X_Cyt__RB1_E2F_Ser807_Ser811u_*kAsE2fRb - X_Cyt__E2F_DBD_RB1_Ser332u_*X_Cyt__RB1_E2F_Ser807_Ser811u_*kAsE2fRb + X_Cyt__RB1_E2F_Ser807_Ser811p_*kDpRb - 9*X_Cyt__RB1_E2F_Ser807_Ser811u_*init_X_Num__NUP_pSitesu_*kImImRB1_E2F_Ser807_Ser811u__1/1000 + 9*X_Nuc__RB1_E2F_Ser807_Ser811u_*init_X_Num__NUP_pSitesu_*kExImRB1_E2F_Ser807_Ser811u__1/1000
   d/dt X_Cyt__RB1_E2F_Ser807_Ser811p_ = X_Cyt__CCNA_CDKN1A_B_*X_Cyt__E2F_DBD_RB1_1_Ser332p__RB1_E2F_1_Ser807_Ser811u_*kPhRb + X_Cyt__CCNA_CDKN1A_B_*X_Cyt__E2F_DBD_RB1_1_Ser332u__RB1_E2F_1_Ser807_Ser811u_*kPhRb + X_Cyt__CCNA_CDKN1A_B_*X_Cyt__RB1_E2F_Ser807_Ser811u_*kPhRb + X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*X_Cyt__E2F_DBD_RB1_1_Ser332p__RB1_E2F_1_Ser807_Ser811u_*kPhRb + X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*X_Cyt__E2F_DBD_RB1_1_Ser332u__RB1_E2F_1_Ser807_Ser811u_*kPhRb + X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*X_Cyt__RB1_E2F_Ser807_Ser811u_*kPhRb + X_Cyt__CCND*X_Cyt__E2F_DBD_RB1_1_Ser332p__RB1_E2F_1_Ser807_Ser811u_*kPhRbD + X_Cyt__CCND*X_Cyt__E2F_DBD_RB1_1_Ser332u__RB1_E2F_1_Ser807_Ser811u_*kPhRbD + X_Cyt__CCND*X_Cyt__RB1_E2F_Ser807_Ser811u_*kPhRbD + X_Cyt__CCNE_CDKN1A_B_*X_Cyt__E2F_DBD_RB1_1_Ser332p__RB1_E2F_1_Ser807_Ser811u_*kPhRbE + X_Cyt__CCNE_CDKN1A_B_*X_Cyt__E2F_DBD_RB1_1_Ser332u__RB1_E2F_1_Ser807_Ser811u_*kPhRbE + X_Cyt__CCNE_CDKN1A_B_*X_Cyt__RB1_E2F_Ser807_Ser811u_*kPhRbE - 9*X_Cyt__RB1_E2F_Ser807_Ser811p_*init_X_Num__NUP_pSitesu_*kImImRB1_E2F_Ser807_Ser811p__1/1000 - X_Cyt__RB1_E2F_Ser807_Ser811p_*kDpRb + 9*X_Nuc__RB1_E2F_Ser807_Ser811p_*init_X_Num__NUP_pSitesu_*kExImRB1_E2F_Ser807_Ser811p__1/1000
   d/dt X_Cyt__PPP2R2B_ENSA_ARPP19_ = X_Cyt__ENSA_ARPP19_PPP2R2B_1_Ser62_Ser67p__PPP2R2B_ENSA_ARPP19_1_*kDipEB55 + X_Cyt__ENSA_ARPP19_PPP2R2B_1_Ser62_Ser67p__PPP2R2B_ENSA_ARPP19_1_*kDpEnsa - X_Cyt__ENSA_ARPP19_PPP2R2B_Ser62_Ser67p_*X_Cyt__PPP2R2B_ENSA_ARPP19_*kAspEB55 - 9*X_Cyt__PPP2R2B_ENSA_ARPP19_*init_X_Num__NUP_pSitesu_*kImImPPP2R2B_ENSA_ARPP19__1/1000 + 9*X_Nuc__PPP2R2B_ENSA_ARPP19_*init_X_Num__NUP_pSitesu_*kExImPPP2R2B_ENSA_ARPP19__1/1000
   d/dt X_Cyt__APC_FBXO5_FZR1_CDC20_Ser355u_ = X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355u__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*X_Cyt__CCNA_CDKN1A_B_*kPhCAEA + X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355u__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*kPhCAEB + X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355u__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*X_Cyt__CCNE_CDKN1A_B_*kPhCAEE + X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__CDC20_APC_1_*X_Cyt__PPP2R2B_ENSA_ARPP19_*kDpApc_2 + X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__CDC20_APC_1_*kDpApc_1 + X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355u__FZR1_APC_1_FBXO5_nTermu_*X_Cyt__CCNA_CDKN1A_B_*kPhCdhA + X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355u__FZR1_APC_1_FBXO5_nTermu_*X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*kPhCdhB + X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355u__FZR1_APC_1_FBXO5_nTermu_*X_Cyt__CCNE_CDKN1A_B_*kPhCdhE + X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355u__FZR1_APC_1_FBXO5_nTermu_*kDiACdh + X_Cyt__APC_FBXO5_FZR1_CDC20_Ser355p_*X_Cyt__PPP2R2B_ENSA_ARPP19_*kDpApc_2 + X_Cyt__APC_FBXO5_FZR1_CDC20_Ser355p_*kDpApc_1 - X_Cyt__APC_FBXO5_FZR1_CDC20_Ser355u_*X_Cyt__CCNA_CDKN1A_B_*kPhApcA - X_Cyt__APC_FBXO5_FZR1_CDC20_Ser355u_*X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*kPhApcA - X_Cyt__APC_FBXO5_FZR1_CDC20_Ser355u_*X_Cyt__FZR1_APC_FBXO5_nTermu_*kAsACdh - 9*X_Cyt__APC_FBXO5_FZR1_CDC20_Ser355u_*init_X_Num__NUP_pSitesu_*kImImAPC_FBXO5_FZR1_CDC20_Ser355u__1/1000 + 9*X_Nuc__APC_FBXO5_FZR1_CDC20_Ser355u_*init_X_Num__NUP_pSitesu_*kExImAPC_FBXO5_FZR1_CDC20_Ser355u__1/1000
   d/dt X_Cyt__CDC20_APC_ = X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__CDC20_APC_1_*X_Cyt__PPP2R2B_ENSA_ARPP19_*kDpApc_2 + X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__CDC20_APC_1_*kDipACdc + X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__CDC20_APC_1_*kDpApc_1 - X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__FZR1_APC_1_FBXO5_nTermu_*X_Cyt__CDC20_APC_*kDeCdc_2 - X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355u__FZR1_APC_1_FBXO5_nTermu_*X_Cyt__CDC20_APC_*kDeCdc_2 - X_Cyt__APC_FBXO5_FZR1_CDC20_Ser355p_*X_Cyt__CDC20_APC_*kAspACdc - 9*X_Cyt__CDC20_APC_*init_X_Num__NUP_pSitesu_*kImImCDC20_APC__1/1000 - X_Cyt__CDC20_APC_*kDeCdc_1 + 9*X_Nuc__CDC20_APC_*init_X_Num__NUP_pSitesu_*kExImCDC20_APC__1/1000 + X_Nuc__CDC20_promoter_FOXM1_1__FOXM1_DBD_1_Thr600p_*kSyCdc_2 + kSyCdc_1
   d/dt X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__CDC20_APC_1_ = -X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__CDC20_APC_1_*X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__FZR1_APC_1_FBXO5_nTermu_*kDeCdc_2 - X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__CDC20_APC_1_*X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355u__FZR1_APC_1_FBXO5_nTermu_*kDeCdc_2 - X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__CDC20_APC_1_*X_Cyt__PPP2R2B_ENSA_ARPP19_*kDpApc_2 - 9*X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__CDC20_APC_1_*init_X_Num__NUP_pSitesu_*kImImAPC_FBXO5_FZR1_CDC201_Ser355p__CDC20_APC1__1/1000 - X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__CDC20_APC_1_*kDeCdc_1 - X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__CDC20_APC_1_*kDipACdc - X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__CDC20_APC_1_*kDpApc_1 + X_Cyt__APC_FBXO5_FZR1_CDC20_Ser355p_*X_Cyt__CDC20_APC_*kAspACdc + 9*X_Nuc__APC_FBXO5_FZR1_CDC20_1_Ser355p__CDC20_APC_1_*init_X_Num__NUP_pSitesu_*kExImAPC_FBXO5_FZR1_CDC201_Ser355p__CDC20_APC1__1/1000
   d/dt X_Cyt__APC_FBXO5_FZR1_CDC20_Ser355p_ = X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355p__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*X_Cyt__CCNA_CDKN1A_B_*kPhCAEA + X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355p__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*kPhCAEB + X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355p__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*X_Cyt__CCNE_CDKN1A_B_*kPhCAEE + X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__CDC20_APC_1_*X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__FZR1_APC_1_FBXO5_nTermu_*kDeCdc_2 + X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__CDC20_APC_1_*X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355u__FZR1_APC_1_FBXO5_nTermu_*kDeCdc_2 + X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__CDC20_APC_1_*kDeCdc_1 + X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__CDC20_APC_1_*kDipACdc + X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__FZR1_APC_1_FBXO5_nTermu_*X_Cyt__CCNA_CDKN1A_B_*kPhCdhA + X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__FZR1_APC_1_FBXO5_nTermu_*X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*kPhCdhB + X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__FZR1_APC_1_FBXO5_nTermu_*X_Cyt__CCNE_CDKN1A_B_*kPhCdhE + X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__FZR1_APC_1_FBXO5_nTermu_*kDiACdh - X_Cyt__APC_FBXO5_FZR1_CDC20_Ser355p_*X_Cyt__CDC20_APC_*kAspACdc - X_Cyt__APC_FBXO5_FZR1_CDC20_Ser355p_*X_Cyt__FZR1_APC_FBXO5_nTermu_*kAsACdh - X_Cyt__APC_FBXO5_FZR1_CDC20_Ser355p_*X_Cyt__PPP2R2B_ENSA_ARPP19_*kDpApc_2 - 9*X_Cyt__APC_FBXO5_FZR1_CDC20_Ser355p_*init_X_Num__NUP_pSitesu_*kImImAPC_FBXO5_FZR1_CDC20_Ser355p__1/1000 - X_Cyt__APC_FBXO5_FZR1_CDC20_Ser355p_*kDpApc_1 + X_Cyt__APC_FBXO5_FZR1_CDC20_Ser355u_*X_Cyt__CCNA_CDKN1A_B_*kPhApcA + X_Cyt__APC_FBXO5_FZR1_CDC20_Ser355u_*X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*kPhApcA + 9*X_Nuc__APC_FBXO5_FZR1_CDC20_Ser355p_*init_X_Num__NUP_pSitesu_*kExImAPC_FBXO5_FZR1_CDC20_Ser355p__1/1000
   d/dt X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355u__FZR1_APC_1_FBXO5_nTermu_ = X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355u__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*X_Cyt__CCNA_CDKN1A_B_*kPhEmiA + X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355u__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*kPhEmiB + X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355u__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*kDeEmi1 + X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355u__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*kDeEmi2 + X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355u__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*kDiACE + X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__FZR1_APC_1_FBXO5_nTermu_*X_Cyt__PPP2R2B_ENSA_ARPP19_*kDpApc_2 + X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__FZR1_APC_1_FBXO5_nTermu_*kDpApc_1 - X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355u__FZR1_APC_1_FBXO5_nTermu_*X_Cyt__CCNA_CDKN1A_B_*kPhApcA - X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355u__FZR1_APC_1_FBXO5_nTermu_*X_Cyt__CCNA_CDKN1A_B_*kPhCdhA - X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355u__FZR1_APC_1_FBXO5_nTermu_*X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*kPhApcA - X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355u__FZR1_APC_1_FBXO5_nTermu_*X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*kPhCdhB - X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355u__FZR1_APC_1_FBXO5_nTermu_*X_Cyt__CCNE_CDKN1A_B_*kPhCdhE - X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355u__FZR1_APC_1_FBXO5_nTermu_*X_Cyt__FBXO5_APC_FZR1_Ser182u_*kAsACE - 9*X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355u__FZR1_APC_1_FBXO5_nTermu_*init_X_Num__NUP_pSitesu_*kImImAPC_FBXO5_FZR1_CDC201_Ser355u__FZR1_APC1_FBXO5_nTermu__1/1000 - X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355u__FZR1_APC_1_FBXO5_nTermu_*kDiACdh + X_Cyt__APC_FBXO5_FZR1_CDC20_Ser355u_*X_Cyt__FZR1_APC_FBXO5_nTermu_*kAsACdh + 9*X_Nuc__APC_FBXO5_FZR1_CDC20_1_Ser355u__FZR1_APC_1_FBXO5_nTermu_*init_X_Num__NUP_pSitesu_*kExImAPC_FBXO5_FZR1_CDC201_Ser355u__FZR1_APC1_FBXO5_nTermu__1/1000
   d/dt X_Cyt__FZR1_APC_FBXO5_nTermu_ = X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__FZR1_APC_1_FBXO5_nTermu_*kDiACdh + X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355u__FZR1_APC_1_FBXO5_nTermu_*kDiACdh - X_Cyt__APC_FBXO5_FZR1_CDC20_Ser355p_*X_Cyt__FZR1_APC_FBXO5_nTermu_*kAsACdh - X_Cyt__APC_FBXO5_FZR1_CDC20_Ser355u_*X_Cyt__FZR1_APC_FBXO5_nTermu_*kAsACdh - X_Cyt__CCNA_CDKN1A_B_*X_Cyt__FZR1_APC_FBXO5_nTermu_*kPhCdhA - X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*X_Cyt__FZR1_APC_FBXO5_nTermu_*kPhCdhB - X_Cyt__CCNE_CDKN1A_B_*X_Cyt__FZR1_APC_FBXO5_nTermu_*kPhCdhE + X_Cyt__FZR1_APC_FBXO5_nTermp_*kDpCdh - 9*X_Cyt__FZR1_APC_FBXO5_nTermu_*init_X_Num__NUP_pSitesu_*kImImFZR1_APC_FBXO5_nTermu__1/1000 + 9*X_Nuc__FZR1_APC_FBXO5_nTermu_*init_X_Num__NUP_pSitesu_*kExImFZR1_APC_FBXO5_nTermu__1/1000
   d/dt X_Cyt__FZR1_APC_FBXO5_nTermp_ = X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355p__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*X_Cyt__CCNA_CDKN1A_B_*kPhCAEA + X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355p__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*kPhCAEB + X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355p__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*X_Cyt__CCNE_CDKN1A_B_*kPhCAEE + X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355u__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*X_Cyt__CCNA_CDKN1A_B_*kPhCAEA + X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355u__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*kPhCAEB + X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355u__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*X_Cyt__CCNE_CDKN1A_B_*kPhCAEE + X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__FZR1_APC_1_FBXO5_nTermu_*X_Cyt__CCNA_CDKN1A_B_*kPhCdhA + X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__FZR1_APC_1_FBXO5_nTermu_*X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*kPhCdhB + X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__FZR1_APC_1_FBXO5_nTermu_*X_Cyt__CCNE_CDKN1A_B_*kPhCdhE + X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355u__FZR1_APC_1_FBXO5_nTermu_*X_Cyt__CCNA_CDKN1A_B_*kPhCdhA + X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355u__FZR1_APC_1_FBXO5_nTermu_*X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*kPhCdhB + X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355u__FZR1_APC_1_FBXO5_nTermu_*X_Cyt__CCNE_CDKN1A_B_*kPhCdhE + X_Cyt__CCNA_CDKN1A_B_*X_Cyt__FZR1_APC_FBXO5_nTermu_*kPhCdhA + X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*X_Cyt__FZR1_APC_FBXO5_nTermu_*kPhCdhB + X_Cyt__CCNE_CDKN1A_B_*X_Cyt__FZR1_APC_FBXO5_nTermu_*kPhCdhE - 9*X_Cyt__FZR1_APC_FBXO5_nTermp_*init_X_Num__NUP_pSitesu_*kImImFZR1_APC_FBXO5_nTermp__1/1000 - X_Cyt__FZR1_APC_FBXO5_nTermp_*kDpCdh + 9*X_Nuc__FZR1_APC_FBXO5_nTermp_*init_X_Num__NUP_pSitesu_*kExImFZR1_APC_FBXO5_nTermp__1/1000
   d/dt X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355u__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_ = X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355p__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*X_Cyt__PPP2R2B_ENSA_ARPP19_*kDpApc_2 + X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355p__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*kDpApc_1 - X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355u__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*X_Cyt__CCNA_CDKN1A_B_*kPhApcA - X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355u__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*X_Cyt__CCNA_CDKN1A_B_*kPhCAEA - X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355u__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*X_Cyt__CCNA_CDKN1A_B_*kPhEmiA - X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355u__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*kPhApcA - X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355u__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*kPhCAEB - X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355u__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*kPhEmiB - X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355u__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*X_Cyt__CCNE_CDKN1A_B_*kPhCAEE - 9*X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355u__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*init_X_Num__NUP_pSitesu_*kImImAPC_FBXO51_FZR1_CDC202_Ser355u__FBXO5_APC1_FZR13_Ser182u__FZR1_APC2_FBXO53_nTermu__1/1000 - X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355u__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*kDeEmi1 - X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355u__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*kDeEmi2 - X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355u__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*kDiACE + X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355u__FZR1_APC_1_FBXO5_nTermu_*X_Cyt__FBXO5_APC_FZR1_Ser182u_*kAsACE + 9*X_Nuc__APC_FBXO5_1_FZR1_CDC20_2_Ser355u__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*init_X_Num__NUP_pSitesu_*kExImAPC_FBXO51_FZR1_CDC202_Ser355u__FBXO5_APC1_FZR13_Ser182u__FZR1_APC2_FBXO53_nTermu__1/1000
   d/dt X_Cyt__FBXO5_APC_FZR1_Ser182u_ = X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355p__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*X_Cyt__CCNA_CDKN1A_B_*kPhCAEA + X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355p__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*kPhCAEB + X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355p__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*X_Cyt__CCNE_CDKN1A_B_*kPhCAEE + X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355p__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*kDiACE + X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355u__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*X_Cyt__CCNA_CDKN1A_B_*kPhCAEA + X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355u__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*kPhCAEB + X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355u__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*X_Cyt__CCNE_CDKN1A_B_*kPhCAEE + X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355u__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*kDiACE - X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__FZR1_APC_1_FBXO5_nTermu_*X_Cyt__FBXO5_APC_FZR1_Ser182u_*kAsACE - X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355u__FZR1_APC_1_FBXO5_nTermu_*X_Cyt__FBXO5_APC_FZR1_Ser182u_*kAsACE - X_Cyt__CCNA_CDKN1A_B_*X_Cyt__FBXO5_APC_FZR1_Ser182u_*kPhEmiA - X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*X_Cyt__FBXO5_APC_FZR1_Ser182u_*kPhEmiB + X_Cyt__FBXO5_APC_FZR1_Ser182p_*kDpEmi - 9*X_Cyt__FBXO5_APC_FZR1_Ser182u_*init_X_Num__NUP_pSitesu_*kImImFBXO5_APC_FZR1_Ser182u__1/1000 - X_Cyt__FBXO5_APC_FZR1_Ser182u_*kDeEmi1 + X_Nuc__E2F_DBD_1_RB1_Ser332p__FBXO5_promoter_E2F_1_*kSyEmi2 + X_Nuc__E2F_DBD_1_RB1_Ser332u__FBXO5_promoter_E2F_1_*kSyEmi2 + 9*X_Nuc__FBXO5_APC_FZR1_Ser182u_*init_X_Num__NUP_pSitesu_*kExImFBXO5_APC_FZR1_Ser182u__1/1000 + kSyEmi1
   d/dt X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355p__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_ = -X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355p__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*X_Cyt__CCNA_CDKN1A_B_*kPhCAEA - X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355p__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*X_Cyt__CCNA_CDKN1A_B_*kPhEmiA - X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355p__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*kPhCAEB - X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355p__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*kPhEmiB - X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355p__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*X_Cyt__CCNE_CDKN1A_B_*kPhCAEE - X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355p__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*X_Cyt__PPP2R2B_ENSA_ARPP19_*kDpApc_2 - 9*X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355p__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*init_X_Num__NUP_pSitesu_*kImImAPC_FBXO51_FZR1_CDC202_Ser355p__FBXO5_APC1_FZR13_Ser182u__FZR1_APC2_FBXO53_nTermu__1/1000 - X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355p__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*kDeEmi1 - X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355p__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*kDeEmi2 - X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355p__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*kDiACE - X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355p__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*kDpApc_1 + X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355u__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*X_Cyt__CCNA_CDKN1A_B_*kPhApcA + X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355u__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*kPhApcA + X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__FZR1_APC_1_FBXO5_nTermu_*X_Cyt__FBXO5_APC_FZR1_Ser182u_*kAsACE + 9*X_Nuc__APC_FBXO5_1_FZR1_CDC20_2_Ser355p__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*init_X_Num__NUP_pSitesu_*kExImAPC_FBXO51_FZR1_CDC202_Ser355p__FBXO5_APC1_FZR13_Ser182u__FZR1_APC2_FBXO53_nTermu__1/1000
   d/dt X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__FZR1_APC_1_FBXO5_nTermu_ = X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355p__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*X_Cyt__CCNA_CDKN1A_B_*kPhEmiA + X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355p__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*kPhEmiB + X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355p__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*kDeEmi1 + X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355p__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*kDeEmi2 + X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355p__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_*kDiACE - X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__FZR1_APC_1_FBXO5_nTermu_*X_Cyt__CCNA_CDKN1A_B_*kPhCdhA - X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__FZR1_APC_1_FBXO5_nTermu_*X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*kPhCdhB - X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__FZR1_APC_1_FBXO5_nTermu_*X_Cyt__CCNE_CDKN1A_B_*kPhCdhE - X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__FZR1_APC_1_FBXO5_nTermu_*X_Cyt__FBXO5_APC_FZR1_Ser182u_*kAsACE - X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__FZR1_APC_1_FBXO5_nTermu_*X_Cyt__PPP2R2B_ENSA_ARPP19_*kDpApc_2 - 9*X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__FZR1_APC_1_FBXO5_nTermu_*init_X_Num__NUP_pSitesu_*kImImAPC_FBXO5_FZR1_CDC201_Ser355p__FZR1_APC1_FBXO5_nTermu__1/1000 - X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__FZR1_APC_1_FBXO5_nTermu_*kDiACdh - X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__FZR1_APC_1_FBXO5_nTermu_*kDpApc_1 + X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355u__FZR1_APC_1_FBXO5_nTermu_*X_Cyt__CCNA_CDKN1A_B_*kPhApcA + X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355u__FZR1_APC_1_FBXO5_nTermu_*X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_*kPhApcA + X_Cyt__APC_FBXO5_FZR1_CDC20_Ser355p_*X_Cyt__FZR1_APC_FBXO5_nTermu_*kAsACdh + 9*X_Nuc__APC_FBXO5_FZR1_CDC20_1_Ser355p__FZR1_APC_1_FBXO5_nTermu_*init_X_Num__NUP_pSitesu_*kExImAPC_FBXO5_FZR1_CDC201_Ser355p__FZR1_APC1_FBXO5_nTermu__1/1000

   ... 98 more lines, see the download

Observables
-----------

.. code-block:: text

   obs_cycA__nuc_median = oCCNA + sCCNA*(X_Nuc__CCNA_CDKN1A_B_ + X_Nuc__CCNA_CDKN1A_B_1__CDKN1A_CCNE_A_B_1_Ser130u_ + X_Nuc__CCNA_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187p_ + X_Nuc__CCNA_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187u_)
   obs_cycB1__nuc_median = oCCNB + sCCNB*(X_Nuc__CCNB_CDK1_Thr14_Tyr15p_CDKN1A_ + X_Nuc__CCNB_CDK1_Thr14_Tyr15p_CDKN1A_1__CDKN1A_CCNE_A_B_1_Ser130u_ + X_Nuc__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_ + X_Nuc__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_1__CDKN1A_CCNE_A_B_1_Ser130u_)
   obs_cycE__nuc_median = oCCNE + sCCNE*(X_Nuc__CCNE_CDKN1A_B_ + X_Nuc__CCNE_CDKN1A_B_1__CDKN1A_CCNE_A_B_1_Ser130u_ + X_Nuc__CCNE_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187p_ + X_Nuc__CCNE_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187u_)
   obs_E2F1__nuc_median = oE2F + sE2F*(X_Nuc__CCNA_promoter_E2F_1__E2F_DBD_1_RB1_Ser332u_ + X_Nuc__CCNE_promoter_E2F_1__E2F_DBD_1_RB1_Ser332u_ + X_Nuc__E2F_DBD_1_RB1_Ser332u__E2F_promoter_E2F_1_ + X_Nuc__E2F_DBD_1_RB1_Ser332u__FBXO5_promoter_E2F_1_ + X_Nuc__E2F_DBD_1_RB1_Ser332u__FOXM1_promoter_E2F_1_ + X_Nuc__E2F_DBD_RB1_1_Ser332p__RB1_E2F_1_Ser807_Ser811u_ + X_Nuc__E2F_DBD_RB1_1_Ser332u__RB1_E2F_1_Ser807_Ser811u_ + X_Nuc__E2F_DBD_RB1_Ser332p_ + X_Nuc__E2F_DBD_RB1_Ser332u_)
   obs_pRB__nuc_median = X_Nuc__RB1_E2F_Ser807_Ser811p_*sRB1_pSer807Ser811 + oRB1_pSer807Ser811
   obs_Skp2__nuc_median = X_Nuc__SKP2*sSKP2 + oSKP2
   obs_p21__nuc_median = oCDKN1A + sCDKN1A*(X_Nuc__CCNA_CDKN1A_B_1__CDKN1A_CCNE_A_B_1_Ser130u_ + X_Nuc__CCNB_CDK1_Thr14_Tyr15p_CDKN1A_1__CDKN1A_CCNE_A_B_1_Ser130u_ + X_Nuc__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_1__CDKN1A_CCNE_A_B_1_Ser130u_ + X_Nuc__CCNE_CDKN1A_B_1__CDKN1A_CCNE_A_B_1_Ser130u_ + X_Nuc__CDKN1A_CCNE_A_B_Ser130p_ + X_Nuc__CDKN1A_CCNE_A_B_Ser130u_)
   obs_p27__nuc_median = oCDKN1B + sCDKN1B*(X_Nuc__CCNA_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187p_ + X_Nuc__CCNA_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187u_ + X_Nuc__CCNE_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187p_ + X_Nuc__CCNE_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187u_ + X_Nuc__CDKN1B_CCNE_A_Thr187p_ + X_Nuc__CDKN1B_CCNE_A_Thr187u_)
   obs_cycA__cyt_median = oCCNA + sCCNA*(X_Cyt__CCNA_CDKN1A_B_ + X_Cyt__CCNA_CDKN1A_B_1__CDKN1A_CCNE_A_B_1_Ser130u_ + X_Cyt__CCNA_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187p_ + X_Cyt__CCNA_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187u_)
   obs_cycB1__cyt_median = oCCNB + sCCNB*(X_Cyt__CCNB_CDK1_Thr14_Tyr15p_CDKN1A_ + X_Cyt__CCNB_CDK1_Thr14_Tyr15p_CDKN1A_1__CDKN1A_CCNE_A_B_1_Ser130u_ + X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_ + X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_1__CDKN1A_CCNE_A_B_1_Ser130u_)
   obs_cycE__cyt_median = oCCNE + sCCNE*(X_Cyt__CCNE_CDKN1A_B_ + X_Cyt__CCNE_CDKN1A_B_1__CDKN1A_CCNE_A_B_1_Ser130u_ + X_Cyt__CCNE_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187p_ + X_Cyt__CCNE_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187u_)
   obs_E2F1__cyt_median = oE2F + sE2F*(X_Cyt__E2F_DBD_RB1_1_Ser332p__RB1_E2F_1_Ser807_Ser811u_ + X_Cyt__E2F_DBD_RB1_1_Ser332u__RB1_E2F_1_Ser807_Ser811u_ + X_Cyt__E2F_DBD_RB1_Ser332p_ + X_Cyt__E2F_DBD_RB1_Ser332u_)
   obs_pRB__cyt_median = X_Cyt__RB1_E2F_Ser807_Ser811p_*sRB1_pSer807Ser811 + oRB1_pSer807Ser811
   obs_Skp2__cyt_median = X_Cyt__SKP2*sSKP2 + oSKP2
   obs_p21__cyt_median = oCDKN1A + sCDKN1A*(X_Cyt__CCNA_CDKN1A_B_1__CDKN1A_CCNE_A_B_1_Ser130u_ + X_Cyt__CCNB_CDK1_Thr14_Tyr15p_CDKN1A_1__CDKN1A_CCNE_A_B_1_Ser130u_ + X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_1__CDKN1A_CCNE_A_B_1_Ser130u_ + X_Cyt__CCNE_CDKN1A_B_1__CDKN1A_CCNE_A_B_1_Ser130u_ + X_Cyt__CDKN1A_CCNE_A_B_Ser130p_ + X_Cyt__CDKN1A_CCNE_A_B_Ser130u_)
   obs_p27__cyt_median = oCDKN1B + sCDKN1B*(X_Cyt__CCNA_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187p_ + X_Cyt__CCNA_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187u_ + X_Cyt__CCNE_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187p_ + X_Cyt__CCNE_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187u_ + X_Cyt__CDKN1B_CCNE_A_Thr187p_ + X_Cyt__CDKN1B_CCNE_A_Thr187u_)

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   X_Cyt__CCND = init_X_Cyt__CCND
   X_Cyt__CCNE_CDKN1A_B_ = init_X_Cyt__CCNE_CDKN1A_B_
   X_Cyt__E2F_DBD_RB1_Ser332u_ = init_X_Cyt__E2F_DBD_RB1_Ser332u_
   X_Cyt__E2F_DBD_RB1_Ser332p_ = init_X_Cyt__E2F_DBD_RB1_Ser332p_
   X_Cyt__CCNA_CDKN1A_B_ = init_X_Cyt__CCNA_CDKN1A_B_
   X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_ = init_X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_
   X_Cyt__E2F_DBD_RB1_1_Ser332u__RB1_E2F_1_Ser807_Ser811u_ = init_X_Cyt__E2F_DBD_RB1_1_Ser332u__RB1_E2F_1_Ser807_Ser811u_
   X_Cyt__E2F_DBD_RB1_1_Ser332p__RB1_E2F_1_Ser807_Ser811u_ = init_X_Cyt__E2F_DBD_RB1_1_Ser332p__RB1_E2F_1_Ser807_Ser811u_
   X_Cyt__RB1_E2F_Ser807_Ser811u_ = init_X_Cyt__RB1_E2F_Ser807_Ser811u_
   X_Cyt__RB1_E2F_Ser807_Ser811p_ = init_X_Cyt__RB1_E2F_Ser807_Ser811p_
   X_Cyt__PPP2R2B_ENSA_ARPP19_ = init_X_Cyt__PPP2R2B_ENSA_ARPP19_
   X_Cyt__APC_FBXO5_FZR1_CDC20_Ser355u_ = init_X_Cyt__APC_FBXO5_FZR1_CDC20_Ser355u_
   X_Cyt__CDC20_APC_ = init_X_Cyt__CDC20_APC_
   X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__CDC20_APC_1_ = init_X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__CDC20_APC_1_
   X_Cyt__APC_FBXO5_FZR1_CDC20_Ser355p_ = init_X_Cyt__APC_FBXO5_FZR1_CDC20_Ser355p_
   X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355u__FZR1_APC_1_FBXO5_nTermu_ = init_X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355u__FZR1_APC_1_FBXO5_nTermu_
   X_Cyt__FZR1_APC_FBXO5_nTermu_ = init_X_Cyt__FZR1_APC_FBXO5_nTermu_
   X_Cyt__FZR1_APC_FBXO5_nTermp_ = init_X_Cyt__FZR1_APC_FBXO5_nTermp_
   X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355u__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_ = init_X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355u__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_
   X_Cyt__FBXO5_APC_FZR1_Ser182u_ = init_X_Cyt__FBXO5_APC_FZR1_Ser182u_
   X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355p__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_ = init_X_Cyt__APC_FBXO5_1_FZR1_CDC20_2_Ser355p__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_
   X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__FZR1_APC_1_FBXO5_nTermu_ = init_X_Cyt__APC_FBXO5_FZR1_CDC20_1_Ser355p__FZR1_APC_1_FBXO5_nTermu_
   X_Cyt__FBXO5_APC_FZR1_Ser182p_ = init_X_Cyt__FBXO5_APC_FZR1_Ser182p_
   X_Cyt__FOXM1_DBD_Thr600u_ = init_X_Cyt__FOXM1_DBD_Thr600u_
   X_Cyt__FOXM1_DBD_Thr600p_ = init_X_Cyt__FOXM1_DBD_Thr600p_
   X_Cyt__WEE1_Ser123u_ = init_X_Cyt__WEE1_Ser123u_
   X_Cyt__CCNB_CDK1_Thr14_Tyr15p_CDKN1A_ = init_X_Cyt__CCNB_CDK1_Thr14_Tyr15p_CDKN1A_
   X_Cyt__WEE1_Ser123p_ = init_X_Cyt__WEE1_Ser123p_
   X_Cyt__CDC25_pSitesp_ = init_X_Cyt__CDC25_pSitesp_
   X_Cyt__CDC25_pSitesu_ = init_X_Cyt__CDC25_pSitesu_
   X_Cyt__MASTL_Thr198u_ = init_X_Cyt__MASTL_Thr198u_
   X_Cyt__MASTL_Thr198p_ = init_X_Cyt__MASTL_Thr198p_
   X_Cyt__ENSA_ARPP19_PPP2R2B_Ser62_Ser67u_ = init_X_Cyt__ENSA_ARPP19_PPP2R2B_Ser62_Ser67u_
   X_Cyt__ENSA_ARPP19_PPP2R2B_Ser62_Ser67p_ = init_X_Cyt__ENSA_ARPP19_PPP2R2B_Ser62_Ser67p_
   X_Cyt__ENSA_ARPP19_PPP2R2B_1_Ser62_Ser67p__PPP2R2B_ENSA_ARPP19_1_ = init_X_Cyt__ENSA_ARPP19_PPP2R2B_1_Ser62_Ser67p__PPP2R2B_ENSA_ARPP19_1_
   X_Cyt__SKP2 = init_X_Cyt__SKP2
   X_Cyt__FOXO_DBD_ = init_X_Cyt__FOXO_DBD_
   X_Nuc__CCND = init_X_Nuc__CCND
   X_Nuc__CCNE_CDKN1A_B_ = init_X_Nuc__CCNE_CDKN1A_B_
   X_Nuc__E2F_DBD_RB1_Ser332u_ = init_X_Nuc__E2F_DBD_RB1_Ser332u_
   X_Nuc__E2F_DBD_RB1_Ser332p_ = init_X_Nuc__E2F_DBD_RB1_Ser332p_
   X_Nuc__CCNA_CDKN1A_B_ = init_X_Nuc__CCNA_CDKN1A_B_
   X_Nuc__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_ = init_X_Nuc__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_
   X_Nuc__E2F_DBD_RB1_1_Ser332u__RB1_E2F_1_Ser807_Ser811u_ = init_X_Nuc__E2F_DBD_RB1_1_Ser332u__RB1_E2F_1_Ser807_Ser811u_
   X_Nuc__E2F_DBD_RB1_1_Ser332p__RB1_E2F_1_Ser807_Ser811u_ = init_X_Nuc__E2F_DBD_RB1_1_Ser332p__RB1_E2F_1_Ser807_Ser811u_
   X_Nuc__RB1_E2F_Ser807_Ser811u_ = init_X_Nuc__RB1_E2F_Ser807_Ser811u_
   X_Nuc__RB1_E2F_Ser807_Ser811p_ = init_X_Nuc__RB1_E2F_Ser807_Ser811p_
   X_Nuc__PPP2R2B_ENSA_ARPP19_ = init_X_Nuc__PPP2R2B_ENSA_ARPP19_
   X_Nuc__APC_FBXO5_FZR1_CDC20_Ser355u_ = init_X_Nuc__APC_FBXO5_FZR1_CDC20_Ser355u_
   X_Nuc__CDC20_APC_ = init_X_Nuc__CDC20_APC_
   X_Nuc__APC_FBXO5_FZR1_CDC20_1_Ser355p__CDC20_APC_1_ = init_X_Nuc__APC_FBXO5_FZR1_CDC20_1_Ser355p__CDC20_APC_1_
   X_Nuc__APC_FBXO5_FZR1_CDC20_Ser355p_ = init_X_Nuc__APC_FBXO5_FZR1_CDC20_Ser355p_
   X_Nuc__APC_FBXO5_FZR1_CDC20_1_Ser355u__FZR1_APC_1_FBXO5_nTermu_ = init_X_Nuc__APC_FBXO5_FZR1_CDC20_1_Ser355u__FZR1_APC_1_FBXO5_nTermu_
   X_Nuc__FZR1_APC_FBXO5_nTermu_ = init_X_Nuc__FZR1_APC_FBXO5_nTermu_
   X_Nuc__FZR1_APC_FBXO5_nTermp_ = init_X_Nuc__FZR1_APC_FBXO5_nTermp_
   X_Nuc__APC_FBXO5_1_FZR1_CDC20_2_Ser355u__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_ = init_X_Nuc__APC_FBXO5_1_FZR1_CDC20_2_Ser355u__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_
   X_Nuc__FBXO5_APC_FZR1_Ser182u_ = init_X_Nuc__FBXO5_APC_FZR1_Ser182u_
   X_Nuc__APC_FBXO5_1_FZR1_CDC20_2_Ser355p__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_ = init_X_Nuc__APC_FBXO5_1_FZR1_CDC20_2_Ser355p__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_
   X_Nuc__APC_FBXO5_FZR1_CDC20_1_Ser355p__FZR1_APC_1_FBXO5_nTermu_ = init_X_Nuc__APC_FBXO5_FZR1_CDC20_1_Ser355p__FZR1_APC_1_FBXO5_nTermu_
   X_Nuc__FBXO5_APC_FZR1_Ser182p_ = init_X_Nuc__FBXO5_APC_FZR1_Ser182p_
   X_Nuc__FOXM1_DBD_Thr600u_ = init_X_Nuc__FOXM1_DBD_Thr600u_
   X_Nuc__FOXM1_DBD_Thr600p_ = init_X_Nuc__FOXM1_DBD_Thr600p_
   X_Nuc__CCNB_promoter_FOXM1_1__FOXM1_DBD_1_Thr600p_ = init_X_Nuc__CCNB_promoter_FOXM1_1__FOXM1_DBD_1_Thr600p_
   X_Nuc__CCNB_promoter_FOXM1_ = init_X_Nuc__CCNB_promoter_FOXM1_
   X_Nuc__CDC20_promoter_FOXM1_ = init_X_Nuc__CDC20_promoter_FOXM1_
   X_Nuc__CDC20_promoter_FOXM1_1__FOXM1_DBD_1_Thr600p_ = init_X_Nuc__CDC20_promoter_FOXM1_1__FOXM1_DBD_1_Thr600p_
   X_Nuc__WEE1_Ser123u_ = init_X_Nuc__WEE1_Ser123u_
   X_Nuc__CCNB_CDK1_Thr14_Tyr15p_CDKN1A_ = init_X_Nuc__CCNB_CDK1_Thr14_Tyr15p_CDKN1A_
   X_Nuc__WEE1_Ser123p_ = init_X_Nuc__WEE1_Ser123p_
   X_Nuc__CDC25_pSitesp_ = init_X_Nuc__CDC25_pSitesp_
   X_Nuc__CDC25_pSitesu_ = init_X_Nuc__CDC25_pSitesu_
   X_Nuc__MASTL_Thr198u_ = init_X_Nuc__MASTL_Thr198u_
   X_Nuc__MASTL_Thr198p_ = init_X_Nuc__MASTL_Thr198p_
   X_Nuc__ENSA_ARPP19_PPP2R2B_Ser62_Ser67u_ = init_X_Nuc__ENSA_ARPP19_PPP2R2B_Ser62_Ser67u_
   X_Nuc__ENSA_ARPP19_PPP2R2B_Ser62_Ser67p_ = init_X_Nuc__ENSA_ARPP19_PPP2R2B_Ser62_Ser67p_
   X_Nuc__ENSA_ARPP19_PPP2R2B_1_Ser62_Ser67p__PPP2R2B_ENSA_ARPP19_1_ = init_X_Nuc__ENSA_ARPP19_PPP2R2B_1_Ser62_Ser67p__PPP2R2B_ENSA_ARPP19_1_
   X_Nuc__CCNE_promoter_E2F_ = init_X_Nuc__CCNE_promoter_E2F_
   X_Nuc__CCNA_promoter_E2F_ = init_X_Nuc__CCNA_promoter_E2F_
   X_Nuc__E2F_promoter_E2F_ = init_X_Nuc__E2F_promoter_E2F_
   X_Nuc__FBXO5_promoter_E2F_ = init_X_Nuc__FBXO5_promoter_E2F_
   X_Nuc__FOXM1_promoter_E2F_ = init_X_Nuc__FOXM1_promoter_E2F_
   X_Nuc__CCNE_promoter_E2F_1__E2F_DBD_1_RB1_Ser332u_ = init_X_Nuc__CCNE_promoter_E2F_1__E2F_DBD_1_RB1_Ser332u_
   X_Nuc__CCNA_promoter_E2F_1__E2F_DBD_1_RB1_Ser332u_ = init_X_Nuc__CCNA_promoter_E2F_1__E2F_DBD_1_RB1_Ser332u_
   X_Nuc__E2F_DBD_1_RB1_Ser332u__E2F_promoter_E2F_1_ = init_X_Nuc__E2F_DBD_1_RB1_Ser332u__E2F_promoter_E2F_1_
   X_Nuc__E2F_DBD_1_RB1_Ser332u__FBXO5_promoter_E2F_1_ = init_X_Nuc__E2F_DBD_1_RB1_Ser332u__FBXO5_promoter_E2F_1_
   X_Nuc__E2F_DBD_1_RB1_Ser332u__FOXM1_promoter_E2F_1_ = init_X_Nuc__E2F_DBD_1_RB1_Ser332u__FOXM1_promoter_E2F_1_
   X_Nuc__CCNE_promoter_E2F_1__E2F_DBD_1_RB1_Ser332p_ = init_X_Nuc__CCNE_promoter_E2F_1__E2F_DBD_1_RB1_Ser332p_
   X_Nuc__CCNA_promoter_E2F_1__E2F_DBD_1_RB1_Ser332p_ = init_X_Nuc__CCNA_promoter_E2F_1__E2F_DBD_1_RB1_Ser332p_
   X_Nuc__E2F_DBD_1_RB1_Ser332p__E2F_promoter_E2F_1_ = init_X_Nuc__E2F_DBD_1_RB1_Ser332p__E2F_promoter_E2F_1_
   X_Nuc__E2F_DBD_1_RB1_Ser332p__FBXO5_promoter_E2F_1_ = init_X_Nuc__E2F_DBD_1_RB1_Ser332p__FBXO5_promoter_E2F_1_
   X_Nuc__E2F_DBD_1_RB1_Ser332p__FOXM1_promoter_E2F_1_ = init_X_Nuc__E2F_DBD_1_RB1_Ser332p__FOXM1_promoter_E2F_1_
   X_Nuc__SKP2 = init_X_Nuc__SKP2
   X_Nuc__CDKN1A_promoter_TP53_ = init_X_Nuc__CDKN1A_promoter_TP53_
   X_Nuc__FOXO_DBD_ = init_X_Nuc__FOXO_DBD_
   X_Nuc__CDKN1B_promoter_FOXO_ = init_X_Nuc__CDKN1B_promoter_FOXO_
   X_Cyt__CDKN1A_CCNE_A_B_Ser130u_ = init_X_Cyt__CDKN1A_CCNE_A_B_Ser130u_
   X_Nuc__CDKN1B_promoter_FOXO_1__FOXO_DBD_1_ = init_X_Nuc__CDKN1B_promoter_FOXO_1__FOXO_DBD_1_
   X_Cyt__CDKN1B_CCNE_A_Thr187u_ = init_X_Cyt__CDKN1B_CCNE_A_Thr187u_
   X_Cyt__CCNA_CDKN1A_B_1__CDKN1A_CCNE_A_B_1_Ser130u_ = init_X_Cyt__CCNA_CDKN1A_B_1__CDKN1A_CCNE_A_B_1_Ser130u_
   X_Cyt__CCNE_CDKN1A_B_1__CDKN1A_CCNE_A_B_1_Ser130u_ = init_X_Cyt__CCNE_CDKN1A_B_1__CDKN1A_CCNE_A_B_1_Ser130u_
   X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_1__CDKN1A_CCNE_A_B_1_Ser130u_ = init_X_Cyt__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_1__CDKN1A_CCNE_A_B_1_Ser130u_
   X_Cyt__CCNB_CDK1_Thr14_Tyr15p_CDKN1A_1__CDKN1A_CCNE_A_B_1_Ser130u_ = init_X_Cyt__CCNB_CDK1_Thr14_Tyr15p_CDKN1A_1__CDKN1A_CCNE_A_B_1_Ser130u_
   X_Cyt__CDKN1A_CCNE_A_B_Ser130p_ = init_X_Cyt__CDKN1A_CCNE_A_B_Ser130p_
   X_Cyt__CCNA_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187u_ = init_X_Cyt__CCNA_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187u_
   X_Cyt__CCNE_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187u_ = init_X_Cyt__CCNE_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187u_
   X_Cyt__CDKN1B_CCNE_A_Thr187p_ = init_X_Cyt__CDKN1B_CCNE_A_Thr187p_
   X_Nuc__CDKN1A_CCNE_A_B_Ser130u_ = init_X_Nuc__CDKN1A_CCNE_A_B_Ser130u_
   X_Nuc__CDKN1B_CCNE_A_Thr187u_ = init_X_Nuc__CDKN1B_CCNE_A_Thr187u_
   X_Nuc__CCNA_CDKN1A_B_1__CDKN1A_CCNE_A_B_1_Ser130u_ = init_X_Nuc__CCNA_CDKN1A_B_1__CDKN1A_CCNE_A_B_1_Ser130u_
   X_Nuc__CCNE_CDKN1A_B_1__CDKN1A_CCNE_A_B_1_Ser130u_ = init_X_Nuc__CCNE_CDKN1A_B_1__CDKN1A_CCNE_A_B_1_Ser130u_
   X_Nuc__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_1__CDKN1A_CCNE_A_B_1_Ser130u_ = init_X_Nuc__CCNB_CDK1_Thr14_Tyr15u_CDKN1A_1__CDKN1A_CCNE_A_B_1_Ser130u_
   X_Nuc__CCNB_CDK1_Thr14_Tyr15p_CDKN1A_1__CDKN1A_CCNE_A_B_1_Ser130u_ = init_X_Nuc__CCNB_CDK1_Thr14_Tyr15p_CDKN1A_1__CDKN1A_CCNE_A_B_1_Ser130u_
   X_Nuc__CDKN1A_CCNE_A_B_Ser130p_ = init_X_Nuc__CDKN1A_CCNE_A_B_Ser130p_
   X_Cyt__CCNA_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187p_ = init_X_Cyt__CCNA_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187p_
   X_Nuc__CCNA_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187u_ = init_X_Nuc__CCNA_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187u_
   X_Cyt__CCNE_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187p_ = init_X_Cyt__CCNE_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187p_
   X_Nuc__CCNE_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187u_ = init_X_Nuc__CCNE_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187u_
   X_Nuc__CDKN1B_CCNE_A_Thr187p_ = init_X_Nuc__CDKN1B_CCNE_A_Thr187p_
   X_Nuc__CCNA_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187p_ = init_X_Nuc__CCNA_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187p_
   X_Nuc__CCNE_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187p_ = init_X_Nuc__CCNE_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187p_
