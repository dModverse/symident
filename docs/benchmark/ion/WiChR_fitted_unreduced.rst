:orphan:

WiChR fitted_unreduced
======================

:doc:`Benchmark <../../benchmark>`, Ion channels

WiChR, single photocycle, as fitted, with the constants behind the fitted parameters estimated. Source: Biophys. J. 2026, doi 10.1016/j.bpj.2026.01.056.

The light-gated potassium channel WiChR in whole-cell voltage clamp. Each open state has a
conductance and a selectivity for potassium over sodium, with the reversal potential of
Goldman, Hodgkin and Katz. The current moves the concentrations of both ions in the cell, which
the pipette restores. The current is the only output. In fitted the protocols of the paper are
the conditions, from the dark-adapted state; the pulses of the light titration are conditions
of their own.

Changes to the model ``fitted``
-------------------------------

.. list-table::
   :header-rows: 1
   :widths: 40 30 30

   * - Parameters
     - In fitted
     - Here
   * - init\_C1
     - part of the conductances
     - number of channels, all in C1 at the start
   * - Ua, Ue
     - fixed at 150 mV
     - offsets of the voltage dependence
   * - rho
     - fixed
     - capacitance over cell volume
   * - tauK
     - fixed at 6000 ms
     - time of the exchange with the pipette

Model
-----

:download:`Script <../files/WiChR_fitted_unreduced.py>`

.. literalinclude:: ../files/WiChR_fitted_unreduced.py
   :language: python

Result
------

.. code-block:: text

   Result:  rank 15 / 16  |  1 non-identifiable direction

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(g_35)        :  + g_35
         ξ(g_laser)     :  + g_laser
         ξ(g_titration) :  + g_titration
         ξ(init_C1)     :  - init_C1

   exact = proven over Q.

Reduction
---------

.. code-block:: text

   Reduced 1 of 1 direction.

   Trafo (non-identity entries)
     g_35 = 1

   Sections:
     {X₁}  g_35 = 1
     summary(detailed=True) explains each section.
