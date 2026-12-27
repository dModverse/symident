:orphan:

Becker_Science2010_trivial
==========================

:doc:`Benchmark <../../benchmark>`, PEtab, before reduction

:download:`PEtab problem <../files/unreduced_Becker_Science2010_trivial.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("unreduced_Becker_Science2010_trivial/Becker_Science2010_trivial.yaml")
   res = si.detect(m, reconstruct=True)
   print(res)
   if not res.identifiable:
       print(res.reduce())

The download does not contain the measured values: placeholders stand in for them, which the
structural analysis does not read.

Changes to the published model
------------------------------

.. list-table::
   :header-rows: 1
   :widths: 40 30 30

   * - Parameter
     - Published
     - Here
   * - kon, scale
     - divided by init\_Epo
     - estimated without the scaling
   * - init\_EpoR
     - init\_Epo \* init\_EpoR\_rel, with init\_EpoR\_rel estimated
     - estimated

Result
------

.. code-block:: text

   Result:  structurally locally identifiable (rank 12 / 12)

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt Epo = -Epo*EpoR*kon + Epo_EpoR*koff + Epo_EpoR_i*kex
   d/dt EpoR = -Epo*EpoR*kon - EpoR*kt + Epo_EpoR*koff + Epo_EpoR_i*kex + 4*init_EpoR*kt
   d/dt Epo_EpoR = Epo*EpoR*kon - Epo_EpoR*ke - Epo_EpoR*koff
   d/dt Epo_EpoR_i = Epo_EpoR*ke - Epo_EpoR_i*kde - Epo_EpoR_i*kdi - Epo_EpoR_i*kex
   d/dt dEpo_i = Epo_EpoR_i*kdi
   d/dt dEpo_e = Epo_EpoR_i*kde

Observables
-----------

.. code-block:: text

   [Exp1]
   Epo_ext_cpm = offset + scale*(Epo + dEpo_e)
   Epo_mem_cpm = Epo_EpoR*scale + offset
   Epo_int_cpm = offset + scale*(Epo_EpoR_i + dEpo_i)

   [binding1]
   Epo_bound = 258422082156053*init_EpoR/(50000000000000*(kD + 258422082156053/50000000000000))

   [binding2]
   Epo_bound = 21337003539127*init_EpoR/(4000000000000*(kD + 21337003539127/4000000000000))

   [binding3]
   Epo_bound = 575181010366957*init_EpoR/(10000000000000*(kD + 575181010366957/10000000000000))

   [binding4]
   Epo_bound = 72652881520617*init_EpoR/(1250000000000*(kD + 72652881520617/1250000000000))

   [binding5]
   Epo_bound = 629542833761113*init_EpoR/(10000000000000*(kD + 629542833761113/10000000000000))

   [binding6]
   Epo_bound = 171989409595993*init_EpoR/(1000000000000*(kD + 171989409595993/1000000000000))

   [binding7]
   Epo_bound = 97347853519491*init_EpoR/(250000000000*(kD + 97347853519491/250000000000))

   [binding8]
   Epo_bound = 392713539898629*init_EpoR/(1000000000000*(kD + 392713539898629/1000000000000))

   [binding9]
   Epo_bound = 402677952144489*init_EpoR/(1000000000000*(kD + 402677952144489/1000000000000))

   [binding10]
   Epo_bound = 22617939497257*init_EpoR/(12500000000*(kD + 22617939497257/12500000000))

   [binding11]
   Epo_bound = 45436276647179*init_EpoR/(25000000000*(kD + 45436276647179/25000000000))

   [binding12]
   Epo_bound = 183562016071677*init_EpoR/(100000000000*(kD + 183562016071677/100000000000))

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   Epo = init_Epo
   EpoR = 4*init_EpoR
   Epo_EpoR = 0
   Epo_EpoR_i = 0
   dEpo_i = 0
   dEpo_e = 0

Conditions
----------

.. code-block:: text

   Exp1
   binding1
   binding2
   binding3
   binding4
   binding5
   binding6
   binding7
   binding8
   binding9
   binding10
   binding11
   binding12
