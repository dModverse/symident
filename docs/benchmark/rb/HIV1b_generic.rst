:orphan:

HIV1b generic
=============

:doc:`Benchmark <../../benchmark>`, Cases

HIV 1 b, all initial values unknown. Source: Miao et al. 2011, SIAM Rev. 53, 3.

Model
-----

:download:`Script <../files/HIV1b_generic.py>`

.. literalinclude:: ../files/HIV1b_generic.py
   :language: python

Result
------

.. code-block:: text

   Result:  rank 7 / 8  |  1 non-identifiable direction

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Curved:
     X₁  (exact)
         ξ(N)     :  + N*rho
         ξ(Ti)    :  - Ti*delta
         ξ(Tu)    :  + Ti*delta
         ξ(delta) :  + delta^2 - delta*rho
         input change:
         ξ(eta) :  + (-Ti*V*delta*eta + Ti*delta**2 - Ti*delta*rho - Tu*V*delta*eta)/(Tu*V)

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 1 of 1 direction; the section of X₁ covers only part of the positive orthant.

   Trafo (non-identity entries)
     N     = 1/(q_1 + 1)
     delta = rho*q_1 + rho

   Invariants:
     q_1 = N^-1*delta^-1*(delta - rho)        [real-valued]
     [real-valued] takes both signs on the positive orthant; fit it linearly, not on a log scale

   Sections:
     {X₁}  rho = N*delta
     summary(detailed=True) explains each section.

   Unknown inputs:
     {X₁}  eta changed along a pointwise lift: the flow of the parameters gives
     the output of the data with the inputs changed along the lift, where the
     changed inputs stay in their domain (eta positive) on the time interval of
     the data; near every point they do.
