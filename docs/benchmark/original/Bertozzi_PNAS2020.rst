:orphan:

Bertozzi_PNAS2020
=================

:doc:`Benchmark <../../benchmark>`, PEtab, as published

SIR compartmental epidemiological model of the early COVID-19 outbreak in New York and
California.

The problem is `Bertozzi_PNAS2020 <https://github.com/Benchmarking-Initiative/Benchmark-Models-PEtab/tree/master/problems/Bertozzi_PNAS2020>`__ of the PEtab benchmark collection,
unchanged.

:download:`PEtab problem <../files/original_Bertozzi_PNAS2020.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("original_Bertozzi_PNAS2020/problem.yaml")
   res = si.detect(m, reconstruct=True)
   print(res)
   if not res.identifiable:
       print(res.reduce())

Result
------

.. code-block:: text

   Result:  structurally locally identifiable (rank 6 / 6)

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt I_ = I_*S_*beta_N - I_*gamma_
   d/dt R_ = I_*gamma_
   d/dt S_ = -I_*S_*beta_N

Observables
-----------

.. code-block:: text

   [u_CA]
   y_I_CA = I_

   [u_NY]
   y_I_NY = I_

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   R_ = 0

   [u_CA]
   beta_N = R0_CA*gamma_CA/39560000
   gamma_ = gamma_CA
   I_ = I0_CA
   S_ = 39560000 - I0_CA

   [u_NY]
   beta_N = R0_NY*gamma_NY/19540000
   gamma_ = gamma_NY
   I_ = I0_NY
   S_ = 19540000 - I0_NY

Conditions
----------

.. code-block:: text

   u_CA
   u_NY
