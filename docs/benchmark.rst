Benchmark
=========

.. index:: benchmark collection

The benchmark evaluates the local analysis on published models and on larger models. Every model is
analyzed with :func:`symident.detect` and ``reconstruct=True``. If non-identifiable directions
remain, :func:`symident.reduce` is applied to the result. The benchmark comprises five sets of
models:

PEtab, as published
   36 published models: 32 problems of the PEtab benchmark collection :cite:p:`Hass2019` and four
   from other sources, which are cited on the respective pages. :func:`symident.read_petab` reads
   the problems as they were fitted (:doc:`guide/petab`). Every experiment is a condition with the
   events and the preequilibration, and the estimated parameters are the coordinates. In several of
   these models the authors had already fixed or reparametrized parameters after a profile
   likelihood analysis.
PEtab, before reduction
   47 problems from the same publications, with the parameters as fitted before such fixations and
   reparametrizations. A model that rests before the experiment is included in three variants:

   - ``_trivial``: as fitted,
   - ``_analytic``: the resting state in closed form, with initial values of states as parameters
     and no conserved totals,
   - ``_equilibrate``: preequilibrated.
Cases
   the 25 models of the comparison by :cite:t:`ReyBarreiro2023`, in three variants:

   - ``generic``: all initial values unknown,
   - ``ics``: the known initial values of the case,
   - ``fitted_*``: as fitted, with events, input states and a start at rest, for cases with an
     experiment.
Ion channels
   conductance-based models whose rates are exponentials of the membrane potential: the
   Hodgkin-Huxley neuron, the sodium current under voltage clamp, a neuron with a dendritic cable
   of up to 16 compartments, and the potassium channel WiChR with a single and with a
   branched photocycle.
Spintronics
   models of magnetic devices: the free layer of a tunnel junction, a bilayer with spin-orbit
   torques, a domain wall, a synthetic antiferromagnet, a racetrack of up to 64 cells and the
   ultrafast demagnetization of a multilayer of up to 48 cells.

The last two sets have the variants ``generic``, ``fitted`` and ``fitted_unreduced``. In
``fitted_unreduced`` the estimated parameters are the physical quantities that underlie the fitted
parameters, such as a membrane area, a reference potential, a magnetization or a layer thickness.
They are listed on the page of the run.

Results
-------

.. csv-table:: symident 0.19.0, msolve 0.11.0. *Without result*: the time limit or an error.
   :file: benchmark/summary.csv
   :header-rows: 1

The tables of the five sets below have the columns

- *States*: the number of states, including the input states of a case,
- *Rank*: the rank of the observability matrix over the number of coordinates,
- *Status*: the status of the rank (``info["rank_status"]``),
- *Directions*: the number of non-identifiable directions,
- *General*: the number of directions that are not scalings,
- *Levels*: the levels of the directions,
- *Reduced*: the number of directions removed by the reduction,
- *Seconds*: the computation time of detection and reduction, without reading the model.

The statuses and levels are defined in :ref:`levels`.

The name of each run links to a page with the equations, observables, initial values, conditions and
events of the model and the printed result. The page also provides a download to reproduce the run,
which is the PEtab problem or, for a case, a Python script. For models before reduction and for
``fitted_unreduced`` the changes to the model are listed.

Each run is limited to one hour, 4 cores and an address space of 10 GB (20 GB for the largest
models). Six runs are executed simultaneously on a machine with Intel Xeon E5-2690 v3 processors at
2.6 GHz. Each run is timed once, so the times indicate the order of magnitude only.

.. _benchmark-open:

Incomplete results
------------------

The table lists every run whose rank is not proven, whose directions are not all exact or whose
reduction leaves a direction. All runs use the default caps. The last column states the reason,
which is a cap, the time limit or the existence of several resting states.

In the case of several resting states, the steady-state equations have several interior solutions
modulo the primes. The rank then refers to the solution used in the computation, and it is not
established that the preequilibration reaches a solution of this rank. This limitation is not caused
by a cap.

.. csv-table::
   :file: benchmark/open.csv
   :header-rows: 1
   :widths: 30 20 50

PEtab, as published
-------------------

.. csv-table::
   :file: benchmark/original.csv
   :header-rows: 1

PEtab, before reduction
-----------------------

.. csv-table::
   :file: benchmark/unreduced.csv
   :header-rows: 1

Cases
-----

.. csv-table::
   :file: benchmark/cases.csv
   :header-rows: 1

Ion channels
------------

``MC<n>`` denotes the neuron with n dendritic compartments, ``WiChRb`` the branched photocycle.

.. csv-table::
   :file: benchmark/ion.csv
   :header-rows: 1

Spintronics
-----------

``MTJ`` denotes the tunnel junction, ``SOT`` the bilayer with spin-orbit torques, ``DW`` the domain
wall, ``SAF`` the synthetic antiferromagnet, ``Track<n>`` the racetrack of n cells and ``UDM<n>``
the multilayer with n cells in each of three layers.

.. csv-table::
   :file: benchmark/spin.csv
   :header-rows: 1
