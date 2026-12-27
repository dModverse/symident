:orphan:

WiChRb generic
==============

:doc:`Benchmark <../../benchmark>`, Ion channels

WiChR, branched photocycle, all initial values unknown. Source: Biophys. J. 2026, doi 10.1016/j.bpj.2026.01.056.

The light-gated potassium channel WiChR in whole-cell voltage clamp. Each open state has a
conductance and a selectivity for potassium over sodium, with the reversal potential of
Goldman, Hodgkin and Katz. The current moves the concentrations of both ions in the cell, which
the pipette restores. The current is the only output. In fitted the protocols of the paper are
the conditions, from the dark-adapted state; the pulses of the light titration are conditions
of their own.

Model
-----

:download:`Script <../files/WiChRb_generic.py>`

.. literalinclude:: ../files/WiChRb_generic.py
   :language: python

Result
------

.. code-block:: text

   Result:  rank 28 / 29  |  1 non-identifiable direction

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(C1) :  + C1
         ξ(C2) :  + C2
         ξ(Cs) :  + Cs
         ξ(O1) :  + O1
         ξ(O2) :  + O2
         ξ(O3) :  + O3
         ξ(O4) :  + O4
         ξ(g1) :  - g1

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 1 of 1 direction.

   Trafo (non-identity entries)
     C1 = 1

   Sections:
     {X₁}  C1 = 1
     summary(detailed=True) explains each section.
