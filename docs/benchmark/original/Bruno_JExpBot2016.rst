:orphan:

Bruno_JExpBot2016
=================

:doc:`Benchmark <../../benchmark>`, PEtab, as published

Enzyme kinetic model of the in vitro cleavage of carotenoids and apocarotenoids by Arabidopsis
carotenoid cleavage dioxygenase 4 (CCD4).

The problem is `Bruno_JExpBot2016 <https://github.com/Benchmarking-Initiative/Benchmark-Models-PEtab/tree/master/problems/Bruno_JExpBot2016>`__ of the PEtab benchmark collection,
unchanged.

:download:`PEtab problem <../files/original_Bruno_JExpBot2016.zip>`, analyzed after unpacking with

.. code-block:: python

   import symident as si

   m = si.read_petab("original_Bruno_JExpBot2016/problem.yaml")
   res = si.detect(m, reconstruct=True)
   print(res)
   if not res.identifiable:
       print(res.reduce())

Result
------

.. code-block:: text

   Result:  structurally locally identifiable (rank 13 / 13)

The sections below show the model as :func:`symident.read_petab` reads it, with numeric factors collected.

Equations
---------

.. code-block:: text

   d/dt bcar = -bcar*kb1*kb1_multiplier
   d/dt bcry = -bcry*kc1*kc1_multiplier - bcry*kc2*kc2_multiplier
   d/dt b10 = -b10*kb2*kb2_multiplier + bcar*kb1*kb1_multiplier + bcry*kc1*kc1_multiplier
   d/dt bio = b10*kb2*kb2_multiplier + bcar*kb1*kb1_multiplier + bcry*kc2*kc2_multiplier
   d/dt ohb10 = bcry*kc2*kc2_multiplier + k5*k5_multiplier*zea - kc4*kc4_multiplier*ohb10
   d/dt ohbio = bcry*kc1*kc1_multiplier + k5*k5_multiplier*zea + kc4*kc4_multiplier*ohb10
   d/dt zea = -k5*k5_multiplier*zea

Observables
-----------

.. code-block:: text

   [model1_data1]
   ob10 = b10

   [model1_data2, model1_data3]
   obcar = bcar
   ob10 = b10

   [model1_data4]
   obcry = bcry
   ob10 = b10
   oohb10 = ohb10

   [model1_data5]
   oohb10 = ohb10

   [model1_data6]
   oohb10 = ohb10
   ozea = zea

Initial values and substitutions
--------------------------------

An entry named like a state is the initial value of the state; any other entry replaces a symbol of
the equations.

.. code-block:: text

   bio = 0
   ohbio = 0

   [model1_data1]
   k5_multiplier = 0
   kb1_multiplier = 0
   kb2_multiplier = 1
   kc1_multiplier = 1
   kc2_multiplier = 0
   kc4_multiplier = 1
   bcar = 0
   bcry = 0
   b10 = init_b10_1
   ohb10 = 0
   zea = 0

   [model1_data2]
   k5_multiplier = 1
   kb1_multiplier = 1
   kb2_multiplier = 1
   kc1_multiplier = 0
   kc2_multiplier = 0
   kc4_multiplier = 0
   bcar = init_bcar1
   bcry = 0
   b10 = 0
   ohb10 = 0
   zea = 0

   [model1_data3]
   k5_multiplier = szea
   kb1_multiplier = szea
   kb2_multiplier = szea
   kc1_multiplier = szea
   kc2_multiplier = szea
   kc4_multiplier = szea
   bcar = init_bcar2
   bcry = 0
   b10 = 0
   ohb10 = 0
   zea = 0

   [model1_data4]
   k5_multiplier = 1
   kb1_multiplier = 0
   kb2_multiplier = 1
   kc1_multiplier = 1
   kc2_multiplier = 1
   kc4_multiplier = 1
   bcar = 0
   bcry = init_bcry_1
   b10 = 0
   ohb10 = 0
   zea = 0

   [model1_data5]
   k5_multiplier = 0
   kb1_multiplier = 0
   kb2_multiplier = 1
   kc1_multiplier = 0
   kc2_multiplier = 0
   kc4_multiplier = 1
   bcar = 0
   bcry = 0
   b10 = 0
   ohb10 = init_ohb10_1
   zea = 0

   [model1_data6]
   k5_multiplier = szea
   kb1_multiplier = 0
   kb2_multiplier = 0
   kc1_multiplier = 0
   kc2_multiplier = 0
   kc4_multiplier = szea
   bcar = 0
   bcry = 0
   b10 = 0
   ohb10 = 0
   zea = init_zea_1

Conditions
----------

.. code-block:: text

   model1_data1
   model1_data2
   model1_data3
   model1_data4
   model1_data5
   model1_data6
