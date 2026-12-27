Settings and diagnostics
========================

The default settings are suitable for most models. The settings on this page are relevant if a
direction has no closed form or if the computation is to be examined.

Reconstruction settings
-----------------------

.. index:: saturation

The ``control`` argument of :func:`~symident.detect` accepts the settings created by
:func:`symident.reconst_control`. They affect two steps:

- the *saturation*, i.e., the determination of the Lie order at which the rank stops increasing,
- the reconstruction of closed forms.

If no closed form is determined for a direction, ``info["limits"]`` names the caps that stopped the
search, and ``res.status`` is 3 (:ref:`status`). Several methods are applied successively, so an increase of one of the named caps can be
sufficient. The most frequently used settings, with the defaults in parentheses, are:

``degree_cap``, ``degree_cap_max``
   ``degree_cap`` is the degree bound of the dense fit (4). An entry of higher degree is sampled
   along lines and fitted up to the degree ``degree_cap_max`` (8). The number of samples of a fit
   increases with the degree, as :math:`2\binom{v+d}{v}` for an entry of degree :math:`d` in
   :math:`v` coordinates.
``term_cap``
   the maximum number of terms of an entry in the sparse fit (60).
``homotopy_work``
   the work of the last method, which fits the entries along lines in the space of the coordinates
   (30000).
``exact_work_cap``
   the work of the proof of a closed form over Q (1e6). Beyond this limit the closed form is verified
   but not exact.
``gap_order_cap``
   the highest gap order, i.e., the number of power-series coefficients retained for the time
   between events after the start (8).
``seed``
   the seed of every random choice (0).

All caps are documented in :func:`~symident.reconst_control`. The result depends only on the model,
the settings and the seed, and not on the number of ``cores``.

Diagnostic output and switches
------------------------------

.. index:: switches

``detect(trace=True)`` prints the computation time of each stage. ``trace="full"`` additionally
prints the diagnostics of the Lie order.

Further diagnostics and the selection of methods are controlled by *switches*. A switch is set as an
environment variable ``SYMIDENT_<NAME>`` or as a keyword of :func:`symident.switches` in a ``with``
block. The keyword takes precedence:

.. code-block:: python

   import symident as si

   with si.switches(DEBUG=True):
       ...

The most frequently used switches are

``DEBUG``
   raises the exceptions that are otherwise only recorded in ``info["errors"]``.
``DIAG``
   activates every diagnostic output.

For a keyword set to ``None``, the environment variable applies. An unknown name causes a warning.
The active switches are recorded in ``info["settings"]["switches"]``. Switches affect the
computation of a result, but not the statements proven by it.

All switches are listed in :doc:`../api`. ``SYMIDENT_MSOLVE``, ``SYMIDENT_CACHE`` and the use from R
are described in :doc:`../install`.
