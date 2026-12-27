:orphan:

C2Mb fitted_analytic
====================

:doc:`Benchmark <../../benchmark>`, Cases

C2M b, as fitted, with the resting state before the experiment in closed form. Source: Villaverde et al. 2019, IEEE Control Syst. Lett. 3, 272.

Model
-----

:download:`Script <../files/C2Mb_fitted_analytic.py>`

.. literalinclude:: ../files/C2Mb_fitted_analytic.py
   :language: python

Result
------

.. code-block:: text

   Result:  rank 4 / 5  |  1 non-identifiable direction

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(b) :  + b
         ξ(u) :  - u

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 1 of 1 direction.

   Trafo (non-identity entries)
     b = 1

   Sections:
     {X₁}  b = 1
     summary(detailed=True) explains each section.
