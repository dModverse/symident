:orphan:

C2Mc generic
============

:doc:`Benchmark <../../benchmark>`, Cases

C2M c, all initial values unknown. Source: Villaverde et al. 2019, IEEE Control Syst. Lett. 3, 272.

Model
-----

:download:`Script <../files/C2Mc_generic.py>`

.. literalinclude:: ../files/C2Mc_generic.py
   :language: python

Result
------

.. code-block:: text

   Result:  rank 1 / 6  |  5 non-identifiable directions

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(b) :  + b
         input change:
         ξ(u) :  - u

     X₂  (exact)
         ξ(x2) :  + x2
         input change:
         ξ(u) :  - k21*x2/b

     X₃  (exact)
         ξ(k12) :  + k12
         input change:
         ξ(u) :  + k12*x1/b

     X₄  (exact)
         ξ(k1e) :  + k1e
         input change:
         ξ(u) :  + k1e*x1/b

     X₅  (exact)
         ξ(k21) :  + k21
         input change:
         ξ(u) :  - k21*x2/b

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 5 of 5 directions.

   Trafo (non-identity entries)
     x2  = 1
     b   = 1
     k12 = 1
     k1e = 1
     k21 = 1

   Sections:
     {X₁}  b = 1
     {X₂}  x2 = 1
     {X₃}  k12 = 1
     {X₄}  k1e = 1
     {X₅}  k21 = 1
     summary(detailed=True) explains each section.

   Unknown inputs:
     {X₁, X₂, X₃, X₄, X₅}  u solved from the derivatives of the observables:
     every point with the output at the start gives the output of the data with
     the inputs solved from the first derivatives of the observables, where these
     inputs stay in their domain (u positive) and the states exist on the time
     interval of the data; near every point they do.
