PEtab problems
==============

`PEtab <https://petab.readthedocs.io>`_ is an exchange format for parameter estimation problems
:cite:p:`Schmiester2021`. It combines an SBML model with tables of conditions, observables and
estimated parameters. Many published models are available in this format.
:func:`symident.read_petab`, or :meth:`symident.Model.from_petab`, converts a problem of format 1 or
2 into a :class:`~symident.Model`. This requires the installation ``symident[petab]``
(:doc:`../install`).

The example is the model of :cite:p:`Raia2011` from the
`benchmark collection <https://github.com/Benchmarking-Initiative/Benchmark-Models-PEtab>`_
:cite:p:`Hass2019`:

.. code-block:: python

   import symident as si

   m = si.read_petab("Raia_CancerResearch2011/v1/problem.yaml")
   res = si.detect(m)
   print(res)

.. code-block:: text

   Result:  rank 21 / 23  |  2 non-identifiable directions

   Generators  X = Σᵢ ξ(i) ∂ᵢ

   Scalings:
     X₁  (exact)
         ξ(SOCS3_accumulation)   :  + SOCS3_accumulation
         ξ(SOCS3mRNA_production) :  + SOCS3mRNA_production
         ξ(scaling_SOCS3mRNA)    :  - scaling_SOCS3mRNA

     X₂  (exact)
         ξ(CD274mRNA_production) :  + CD274mRNA_production
         ξ(scaling_CD274mRNA)    :  - scaling_CD274mRNA

   exact = proven over Q.

For two transcripts, the scale of the readout and the production rate of the transcript are not
separately identifiable. ``res.reduce()`` fixes ``SOCS3_accumulation = 1`` and
``CD274mRNA_production = 1``.

How a problem is read
---------------------

``m.petab`` contains the experiments, the estimated parameters, the fixed values and the renamed
ids. All details are documented in :func:`~symident.read_petab`. The main rules are:

- **Parameters.** Estimated parameters remain symbols, and the others are set to the nominal values.
  Estimated parameters on a log scale or with a positive lower bound form ``Model.positive``, the
  default of ``detect(positive=)``.
- **Experiments.** Each experiment with measurements is one condition.
- **Preequilibration.** A preequilibration sets ``equilibrate``. Since all conditions start in the
  same way, either every experiment or none must have a preequilibration, with the exception of
  readouts at rest. If the preequilibrated network has conserved totals, ``reduce_cq`` is set.
- **Readouts at rest.** An experiment without preequilibration whose measurements are all at time
  ``inf`` is a readout at rest. The system starts from the values of the condition and rests under
  this condition. Only the resting values of the observables enter the analysis. This assumes that a
  resting state exists and is reached in the experiment. ``m.petab["at_rest"]`` lists these
  experiments. For an experiment with a finite time, the trajectory is analyzed. If another
  experiment starts without preequilibration and is not a readout at rest, all are treated as
  trajectories, with a warning.
- **Noise.** The noise model does not enter the analysis.
- **Names.** An id that is not valid in the expression language, such as one with a leading
  underscore, is renamed.
- **Unsupported features.** An SBML or PEtab feature without a counterpart in symident, such as an
  algebraic rule, a delay or a fast reaction, raises :class:`~symident.PEtabError`.

Known and unknown inputs
------------------------

PEtab does not define known or unknown inputs (:doc:`inputs`). They are declared by an additional
top-level key in the YAML file:

.. code-block:: yaml

   symident:
     known_inputs: [pEpoR]
     unknown_inputs: [w]

Each id refers to an SBML parameter without a value, or with a value that is ignored. The parameter
becomes an entry of ``Model.known_inputs`` or ``Model.unknown_inputs``.
