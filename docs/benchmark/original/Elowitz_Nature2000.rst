:orphan:

Elowitz_Nature2000
==================

:doc:`Benchmark <../../benchmark>`, PEtab, as published

Gene regulatory network model of the repressilator, a synthetic three-gene transcriptional
oscillator in E. coli, fitted to a fluorescence time course.

The problem is `Elowitz_Nature2000 <https://github.com/Benchmarking-Initiative/Benchmark-Models-PEtab/tree/master/problems/Elowitz_Nature2000>`__ of the PEtab benchmark collection,
unchanged.

:download:`PEtab problem <../files/original_Elowitz_Nature2000.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("original_Elowitz_Nature2000/problem.yaml")
   res = si.detect(m, reconstruct=True)
   print(res)
   if not res.identifiable:
       print(res.reduce())

Result
------

.. code-block:: text

   Result:  rank 17 / 20  |  3 non-identifiable directions

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(eff)         :  + eff
         ξ(eff_GFP)     :  - eff_GFP
         ξ(init_GFP)    :  - init_GFP
         ξ(init_X_mRNA) :  - init_X_mRNA
         ξ(init_Y_mRNA) :  - init_Y_mRNA
         ξ(init_Z_mRNA) :  - init_Z_mRNA
         ξ(scale)       :  + scale
         ξ(tps_active)  :  - tps_active
         ξ(tps_repr)    :  - tps_repr

     X₂  (exact)
         ξ(eff_GFP)       :  + eff_GFP
         ξ(init_GFP_mRNA) :  - init_GFP_mRNA

     X₃  (exact)
         ξ(KM)             :  + KM
         ξ(eff)            :  + eff
         ξ(init_X_protein) :  + init_X_protein
         ξ(init_Y_protein) :  + init_Y_protein
         ξ(init_Z_protein) :  + init_Z_protein

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 3 of 3 directions.

   Trafo (non-identity entries)
     KM            = 1
     init_GFP      = 1
     init_GFP_mRNA = 1

   Sections:
     {X₁, X₂, X₃}  init_GFP = 1, init_GFP_mRNA = 1, KM = 1
     summary(detailed=True) explains each section.

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt X_protein = X_mRNA*eff/tau_mRNA - X_protein*log(2)/tau_prot
   d/dt Y_protein = Y_mRNA*eff/tau_mRNA - Y_protein*log(2)/tau_prot
   d/dt Z_protein = Z_mRNA*eff/tau_mRNA - Z_protein*log(2)/tau_prot
   d/dt GFP = -GFP*log(2)/tau_prot_GFP + GFP_mRNA*eff_GFP/tau_mRNA_GFP - KM^n_Hill*(-60*tps_active + 60*tps_repr)/(KM^n_Hill + X_protein^n_Hill) + 60*tps_repr
   d/dt X_mRNA = -KM^n_Hill*(-60*tps_active + 60*tps_repr)/(KM^n_Hill + Z_protein^n_Hill) - X_mRNA*log(2)/tau_mRNA + 60*tps_repr
   d/dt Y_mRNA = -KM^n_Hill*(-60*tps_active + 60*tps_repr)/(KM^n_Hill + X_protein^n_Hill) - Y_mRNA*log(2)/tau_mRNA + 60*tps_repr
   d/dt Z_mRNA = -KM^n_Hill*(-60*tps_active + 60*tps_repr)/(KM^n_Hill + Y_protein^n_Hill) - Z_mRNA*log(2)/tau_mRNA + 60*tps_repr
   d/dt GFP_mRNA = -GFP_mRNA*log(2)/tau_mRNA_GFP

Observables
-----------

.. code-block:: text

   fluorescence = GFP*scale + background

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   X_protein = init_X_protein
   Y_protein = init_Y_protein
   Z_protein = init_Z_protein
   GFP = init_GFP
   X_mRNA = init_X_mRNA
   Y_mRNA = init_Y_mRNA
   Z_mRNA = init_Z_mRNA
   GFP_mRNA = init_GFP_mRNA
