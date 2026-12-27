Reconstruction and certificates
===============================

The rank computation yields the numerical components of the non-identifiable directions at one
point. Characterizing the symmetries and reducing the model require the components as functions of
the coordinates. Each direction is therefore reconstructed in closed form, and symident then
attempts to prove the closed form over :math:`\mathbb{Q}`.

.. _scalings:

Scalings
--------

.. index:: scaling, homogeneous, integer kernel

A *scaling* is a symmetry :math:`\Phi_\lambda(\theta)_i = e^{\alpha_i \lambda}\, \theta_i` with
integer *weights* :math:`\alpha_i`, so :math:`\xi_i = \alpha_i \theta_i`. The scalings are
determined first, directly from the model equations. A function is *homogeneous* of weight :math:`a`
when the scaling multiplies it by :math:`e^{a \lambda}`. A weight :math:`\alpha_x` is likewise
assigned to every state. The scaling is a symmetry when

- every right-hand side has the weight of the state,
- every observable, event time and multiplicative event value has the weight zero,
- every initial value and every replaced or added event value has the weight of the state.

These conditions are linear in the weights and follow from the exponents of the monomials of all
expressions jointly. The integer solutions form a lattice, the *integer kernel*. A basis of the
integer kernel yields the scalings exactly, and each scaling is additionally verified symbolically.
A power :math:`x^e` has the weight :math:`e\,\alpha_x` when the exponent contains no state and only
coordinates of weight zero. This includes states with initial value 0.

A scaling that is a symmetry only on an invariant set, for example only for a start at rest, does
not scale the right-hand side and fails this check. It is proven by the conditions at rest
(:ref:`proofs-over-q`). The scaling of the example in Equation :eq:`eq-example` is exact, with
weights :math:`(0, 0, -1, 1, 1)`.

Under ``equilibrate``, the weights :math:`\alpha_i` of a closed form :math:`\xi_i = \alpha_i
\theta_i` may also be rational functions of coordinates that are invariant under the direction, such
as free exponents. The direction is exact when every resting condition passes the check with the
weights of the states of that condition. A recast logarithm :math:`\log x` that occurs in no other
expression is shifted by the weight :math:`\alpha_x`.

.. _general-directions:

General directions
------------------

.. index:: general directions

The non-identifiable directions that are not scalings are the *general directions*. Since a basis of
the kernel is not unique, basis vectors with a simple form are selected first. The coordinates are
ordered with the initial values of the free states first, followed by the parameters in a fixed
sorted order. Gauss-Jordan elimination of the rows selects the pivot columns from left to right, and
a *free coordinate* is a coordinate without pivot. Each kernel vector has the component one on one
free coordinate and zero on the others. Every other component is then a rational function of the
coordinates. Alternatively, a direction is fitted in log coordinates, :math:`\xi_i / \theta_i`, or
chosen with the smallest support outside the scalings.

The components are evaluated at many points and primes and interpolated by dense or sparse
interpolation :cite:p:`BenOr1988` or by rational interpolation along lines. The Chinese remainder
theorem and rational reconstruction then yield the rational coefficients :cite:p:`Wang1982`. The
*route*, ``Symmetry.route``, denotes the method by which the closed form was obtained:

- ``fit``, ``read-off`` and ``fit per prime`` sample the kernel, ``forward fit per prime`` with
  drawn resting states.
- The ``narrow`` routes and ``jets (order k)`` restrict the kernel to the support of one direction.
- ``homotopy fit`` fits Padé forms along lines through the base point, also in parameters and
  resting states. The state :math:`x` of condition :math:`c` is named ``x_c<c>`` there.
- ``read-off by cofactors`` applies where the components in log coordinates fall into groups
  :math:`w_i r_j(\theta)` with constant :math:`w_i`. The :math:`r_j` are required to satisfy affine
  relations :math:`\sum_j r_j \ell_{mj}(\theta) = 0` that determine them up to a factor. The
  relations are computed from kernel samples. The :math:`r_j` are then the signed maximal minors of
  the matrix :math:`(\ell_{mj})`.

.. index:: kernel check

Before a closed form is reported, it is checked at seeded points uniform modulo the verification
prime. This is the *kernel check* of :ref:`kernel-check`.

.. _orbit-geometry:

Orbit geometry
--------------

.. index:: translation, curved

``Symmetry.kind`` classifies each direction with a closed form by the shape of the orbits, up to a
common factor :math:`c(\theta)` of the components:

- A *scaling*, :math:`\xi_i = c\, w_i \theta_i` with numbers :math:`w_i`, has straight lines in
  logarithmic coordinates as orbits. The invariants are monomials, and a pin :math:`\theta_i = 1`
  intersects every orbit once.
- A *translation*, :math:`\xi_i = c\, v_i` with numbers :math:`v_i`, has straight lines as orbits
  and linear invariants. As for a scaling, the proof follows from the linear structure of the model.
  In the positive orthant an orbit ends on the boundary. The section therefore lies on a face,
  :math:`\theta_i = 0`, which is attained in the limit.
- Every other direction is *curved*.

Translations and curved directions are general directions. In the report and the reduction, the directions are labeled :math:`X_1, X_2, \dots`, beginning with the scalings, followed
by the translations and the curved directions.

.. _invariant-fields:

Invariant fields and gauge
--------------------------

.. index:: global symmetry, static subsystem, invariant fields

Some directions can be derived from the model equations without sampling. A *global symmetry* is a
field of one regime with free initial values that lies in the kernel. A *static subsystem* is a set
of states at rest that are not changed by any event. The parameters of the subsystem yield fields
that leave the resting state invariant.

Such fields can also establish the rank. The *invariant fields* are fields that satisfy the
conditions of :ref:`proofs-over-q` at random points. Where they span every direction of the kernel,
the rank does not change at any higher order (``info["rank_fields"]``). Condition (A) is checked as
a zero, and (B) and (C) are checked as membership in the span, at two random points. Up to the error
bound in ``info["rank_fields_bound"]``, this establishes them as identities over the rational
functions, which is the hypothesis of the proposition in :ref:`proofs-over-q`. Under ``equilibrate``
no bound is available for this check, and it does not verify the rank.

With ``gauge``, the detection first determines the scalings and fixes one coordinate per scaling, in
the specified order of preference. The general directions are then reconstructed with these
coordinates fixed. Without ``gauge``, ``info["gauge_suggestion"]`` lists the coordinates that a
gauge would fix.

.. _proofs-over-q:

Proofs over Q
-------------

A closed form is *proven* when it is established as a symmetry without recourse to random points.
For a scaling, the proof is the check of :ref:`scalings`. For a general direction, the accompanying
change of the states is determined first. This *lifts* the direction to a field :math:`Y =
\xi_\theta\, \partial_\theta + \xi_x\, \partial_x` on parameters and states. The field is then
proven over :math:`\mathbb{Q}` to be compatible with the outputs, the dynamics, the events and the
start, for every regime of a condition.

The conditions are stated for fields :math:`X_1, \dots, X_m` per regime and the unit directions
:math:`\partial_u` of parameters :math:`u` that enter no regime. The span of both is denoted by
:math:`\mathcal{D}`. The event maps between the regimes are denoted by :math:`E_e`, the fields of
the regime after an event by :math:`\tilde X_l`, and the direction lifted onto the start :math:`z_0`
by :math:`v`.

.. math::
   :label: eq-fields

   \begin{aligned}
   &\text{(A)} \quad X_l(h) = 0 \ \text{for every output } h, \\
   &\text{(B)} \quad [F, X_l] = \textstyle\sum_k c_{lk}\, X_k + \sum_u c_{lu}\, \partial_u, \\
   &\text{(C)} \quad \mathrm{D}E_e\, X_l = \textstyle\sum_k \tilde c_{lk}\, \tilde X_k \circ E_e +
   \sum_u \tilde c_{lu}\, \partial_u, \\ &\text{(D)} \quad v = \textstyle\sum_l a_l\, X_l(z_0) +
   \sum_u a_u\, \partial_u, \ \text{the } X_l \text{ regular at } z_0, \text{ and } v(\tau_e) = 0
   \text{ for every event time } \tau_e, \end{aligned}

where :math:`a` are numbers and :math:`c, \tilde c` rational functions of states and parameters,
which may have poles. (C) is also required of every unit direction :math:`\partial_u` with a nonzero
coefficient in (B), (C) or (D), since :math:`u` may enter an event value.

**Proposition.** Under (A) to (D) the direction lies in the kernel at every Lie order and every
gap length.

(B) and (C) are required as identities of rational functions only. The proposition also covers
solutions along which the dimension of :math:`\mathcal{D}` drops.

The fields are either the lift alone, with :math:`[F, Y] = 0`, or the lift together with the
previously proven lifts. In the second case the coefficients are determined at a random point and
verified over :math:`\mathbb{Q}`. With unknown inputs no identity is required for the jets of the
input, since the input component can be prolonged to the jets such that (B) holds there.

The identities are proven over :math:`\mathbb{Q}` by symbolic cancellation, separately for each
state equation, observable, initial value and event. They are linear in :math:`\xi_x`. Candidates
for :math:`\xi_x` are obtained from the closed form, the initial values, symmetries of the model
equations, or a solve at random points. The acceptance of a candidate depends only on the
identities. A nonzero value modulo a prime refutes an identity exactly. An identity that exceeds the
work limits is undecided, and the direction retains the level of the kernel check.

.. index:: first integral

**Fields that satisfy the conditions only on a subset.** The next two propositions apply to
directions whose identities are satisfied only on a set of states that contains the solutions.

**Proposition.** Let a regime have the linear *first integrals* :math:`c_i \cdot x` (:math:`c_i
\cdot F = 0` identically), and let every solution in it be one segment from the start :math:`z_0`,
without events. If :math:`[F, Y] = 0`, :math:`Y(h) = 0` and :math:`Y(c_i \cdot x - c_i \cdot z_0) =
0` hold on the set :math:`W = \{c_i \cdot x = c_i \cdot z_0 \ \text{for all } i\}`, and :math:`Y` is
lifted onto the start as in (D), the direction lies in the kernel at every Lie order.

.. index:: invariant linear set

**Proposition.** Let every solution of a regime be one segment from the start :math:`z_0(\theta)`,
without events, and let :math:`g(x, \theta)` be affine in the states with coefficients rational in
the parameters. If :math:`g(z_0(\theta), \theta) = 0`, :math:`F(g) = 0`, :math:`[F, Y] = 0` and
:math:`Y(h) = 0` hold on the *invariant linear set* :math:`\{g = 0\}`, and :math:`Y` is lifted onto
the start as in (D), the direction lies in the kernel at every Lie order.

In the second proposition :math:`Y` is not required to be tangent to the set. The forms :math:`g`
are obtained from the affine relations of the cofactor read-off, in which a parameter that is the
initial value of a state is replaced by that state.

.. index:: resting output

**Outputs at rest.** A condition that stays at the resting state :math:`x^\ast(\theta)` has the
constant output :math:`h(x^\ast(\theta), \theta)`. In this case, a direction is proven by the
identities :math:`v(h) + h_x \xi = 0` with :math:`J_x \xi = -J_\theta v` on the resting variety,
where :math:`J_x` and :math:`J_\theta` are the derivatives of the balances with respect to states
and coordinates (:ref:`steady-states`). For the proof the resting variety is parametrized
rationally:

- With up to eight resting states per condition, the balances are solved for the states that enter a
  balance linearly. The remaining balances are then solved for parameters that enter them linearly.
- With more resting states, the balances are required to be affine in the states. They are then
  solved successively for parameters that enter linearly, and the states remain coordinates. The
  proof applies where :math:`J_\theta v` cancels on this parametrization, and :math:`J_x` and the
  Jacobian of the solved parameters are regular at the base point. Then :math:`\xi = 0`, and the
  identities are :math:`v(h) = 0`.

.. index:: zero face

**Coordinates without effect on the outputs.** Under ``equilibrate`` some parameters affect only
states on which no output depends. Such directions are proven from the structure of the model. Let
:math:`Z` be a set of states that are zero at rest. The right-hand sides of these states in every
regime after the start, and every event or initial value assigned to them, are required to vanish on
the *zero face* :math:`\{x_Z = 0\}`. Let :math:`M` be the set of states that occur on the face in
the outputs, event times and roots, together with all states that occur in the right-hand sides and
event values of states in :math:`M`. Let the resting Jacobian be regular at a point modulo a prime.
Let the resting values of :math:`M` be determined by the blocks of balances (linked by shared
unknown states) that contain them. A direction that changes only parameters outside these
expressions is then an exact symmetry, with :math:`\xi_x = 0`. Where the Jacobian is singular at
that point, this argument does not provide a proof.

.. _unproven:

Unproven directions
-------------------

``info["proof"]`` lists every direction that passes the kernel check on every entry but has no
proof. Each entry contains the ``support`` and, for each failed proof, the ``reason``:

- the bracket of the lift with :math:`F` does not vanish on the states,
- an output is not polynomial in time,
- the fields of the regimes do not change the parameters in the same way,
- events follow a resting start,
- a resting state has no rational parametrization,
- unknown-input coordinates have no lift.

In a model with events, the states of a resting subsystem can be treated as constant coordinates.
The reason is then ``resting subsystem as coordinates`` with the identity that fails. A work limit
is also reported in ``info["limits"]``. ``info["attempts"]`` lists the routes attempted for the
directions without closed form.

.. _kernel-check:

Error probability of a closed form
----------------------------------

.. index:: kernel identity

**The kernel check.** A closed form :math:`v` passes the check at a point if it lies in the kernel
there. A point where the kernel is not defined, at a pole or without a resting state, is skipped.
For an incorrect closed form, the *kernel identity* :math:`\sum_j \mathrm{OIM}_{lj}\, v_j` is
nonzero for some row :math:`l`. After the denominators are cleared, it is a polynomial of degree
:math:`D`. An incorrect form therefore passes at one point with probability at most :math:`D / p`
and at two points with probability at most :math:`(D / p)^2`.

Skipped points increase this probability, since the two points that passed are one of several
possible pairs. Let :math:`n_k` be the largest number of points drawn in a check to obtain the two
that passed (``info["closed_form_bound"]["draws"]``), so that there are :math:`\binom{n_k}{2}` pairs. For
:math:`n_v` verified directions and the largest :math:`D`,

.. math::
   :label: eq-kernel-bound

   \Pr\big[\text{a wrong direction is verified}\big] \le
   n_v \binom{n_k}{2} \Big(\frac{D}{p}\Big)^2 + \text{order bound},

which is reported in ``info["closed_form_bound"]``. The bound requires

- a rational model without root events and unknown inputs,
- event times rational in the parameters,
- values of the events after the start that do not depend on the states,
- Lie and gap orders proven sufficient, since the check runs at the orders used.

The bound covers the closed forms of the routes checked at points uniform modulo :math:`p` (``fit``,
``read-off``, ``narrow``, ``jets``, ``homotopy fit``). A form obtained by another route, such as a
static subsystem or the forward fit, is covered where it passes the same check at two points uniform
modulo :math:`p`. Otherwise no bound applies, and every direction without a proof is ``checked``.

.. index:: Bezout number

**The bound at rest.** Under ``equilibrate`` the coordinates of a check point are drawn uniformly
modulo :math:`p`, and the balances :math:`f_i` of each condition are solved at this point. Since the
resting states are algebraic in the coordinates, the Schwartz-Zippel lemma (:ref:`order-bound`) is
applied on the resting variety. Let :math:`Z` be an irreducible component of the resting variety on
which :math:`J_x` is invertible at one point, so that a generic :math:`\theta` has finitely many
resting states on :math:`Z`. The degree of :math:`Z` is at most the *Bezout number* :math:`\prod_i
\deg f_i` of the balances :cite:p:`Heintz1983`. For a polynomial :math:`P` of degree :math:`D` that
does not vanish on :math:`Z`,

.. math::
   :label: eq-rest-bound

   \Pr_\theta\big[\exists x:\ (\theta, x) \in Z,\ P(\theta, x) = 0\big] \le
   \frac{D\, \deg Z}{p}.

Let :math:`D_\theta` and :math:`D_x` be the columns of :math:`D_N` (:ref:`sufficient-lie-order`) for
coordinates and states. A closed form :math:`v` extends to the kernel of the joint rows exactly
where

.. math::

   \det(J_x)\, D_\theta v - D_x \operatorname{adj}(J_x)\, J_\theta v = 0 ,

an identity of degree :math:`D + 2 \sum_i (\deg f_i - 1)`. For an incorrect closed form it does not
vanish on the component, provided :math:`J_x` is invertible at one resting point, which is checked.
The solved resting states lie outside the component only above a subvariety of degree at most
:math:`\prod_i \deg f_i`, provided every selected root lies on one component over
:math:`\mathbb{Q}(\theta)` (``info["branches"]``). In Equation :eq:`eq-kernel-bound` the degree
:math:`D` is then replaced by :math:`(D + 2 \sum_i (\deg f_i - 1)) \prod_i \deg f_i + \sum \prod_i
\deg f_i`, over the conditions involved.

.. index:: Cramer degree

**Balances affine in the states.** The bound is smaller where the balances of a condition are
:math:`A(\theta)\, x + b(\theta) = 0` with :math:`n` states and coefficients of degree at most
:math:`d_A` and :math:`d_b`. The resting states are then :math:`x = -\operatorname{adj}(A)\, b /
\det A` wherever :math:`\det A \ne 0`. This is a single component, so the condition on the roots is
not required. The *Cramer degree* :math:`e = \max(n d_A, (n - 1) d_A + d_b)` bounds the degree of
:math:`\det A` and of the numerators of Cramer's rule. Substituting the resting states into a
polynomial of degree :math:`D` in the coordinates and states yields a numerator of degree at most
:math:`D (1 + e)`. The solved states lie outside the component only where :math:`\det A`, of degree
at most :math:`e`, vanishes. Where :math:`1 + e < \prod_i \deg f_i`, the bounds at rest, Equation
:eq:`eq-kernel-bound` and the order bound, use :math:`1 + e` for the factor :math:`\prod_i \deg f_i`
and :math:`e` for the degree of the subvariety.

Without a single component, or with a power or exponential in the balances, a direction without
proof is ``checked``, and ``info["closed_form_bound"]`` states the reason.

.. index:: curve samples

**The bound on curves.** On a curve sample (:doc:`conditions`, *Curve samples*) the check point
:math:`\theta^\ast` is still uniform modulo :math:`p`, and the resting states lie on the component
through the seed. Where the Padé form of every kernel entry equals the entry, the check is the same
as at a resting point, and Equation :eq:`eq-rest-bound` applies unchanged. Otherwise a Padé form may
agree with the entry in the known coefficients and differ at :math:`\varepsilon = 1`. No numerical
bound is therefore reported for checks on curve samples, and ``info["closed_form_bound"]`` states the reason.
Proofs over :math:`\mathbb{Q}` that require :math:`J_x` to be invertible on the component use the
seed, where the lift requires it.

**Exceptional primes.** The bounds above are probabilities over the points modulo :math:`p`. They do
not include the probability that the prime itself is unsuitable. A prime is unsuitable when it
divides the *content* of an integer identity, the greatest common divisor of the coefficients, so
that the identity vanishes modulo :math:`p`. It is also unsuitable when it is one of the finitely
many primes for which an identity that is nonzero on a resting component vanishes on this component
modulo :math:`p`. The counts of :doc:`global` are not affected by such primes: the exact count makes
no random choice, and the verified count is computed over :math:`\mathbb{Q}`.

.. _levels:

Levels and rank status
----------------------

The *level* of a closed form specifies the extent to which it is established:

- ``exact``: proven over :math:`\mathbb{Q}`, as a scaling of the integer kernel or as a field of
  :ref:`proofs-over-q`.
- ``verified``: in the kernel at two seeded points modulo the verification prime, with the error
  probability of :ref:`kernel-check` in ``info["closed_form_bound"]``.
- ``checked``: the same test where no bound applies (``info["closed_form_bound"]`` states the reason), a test
  restricted to the entries that can be evaluated at the points, or a test at points with parameters
  redrawn such that every condition has a resting state.
- ``open``: no closed form.

``info["rank_status"]`` specifies the extent to which the rank is established:

- *proven* when the rank is full, when the rank plus the number of independent exact directions is
  :math:`d`, or when every direction is proven over :math:`\mathbb{Q}`.
- *verified*, with a probability, in three cases:

  - the Lie, gap and series orders are proven sufficient, and every direction is verified with a
    bound,
  - every direction lies in the span of invariant fields, checked at random points with a bound
    (``info["rank_fields_bound"]``),
  - a rank modulo unknown inputs is attained at a random point.

- *verified*, without a probability, when the conditions for a proven rank are satisfied only on the
  selected resting branch, and the branch reached by the preequilibration is not shown to have the
  same rank. ``rank_status["branch"]`` refers to the note in ``info["branches"]``.
- a *lower bound* otherwise: the generic rank may be higher, and some reported directions may not
  exist.

A result also depends on two assumptions, both part of the declared model (``info["assumptions"]``,
``Reduction.assumptions``). The first is the domain :math:`\Theta` (``positive``). The second
applies to models with switches and consists of the start sides declared by ``regimes`` where the
initial values do not determine them. A verified closed form or rank is incorrect with probability
at most ``error_bound``, including a wrong certified order.

Floating-point arithmetic is used only for selections, such as a gauge, the ``reduce_cq`` pivots or
candidates for a map. A rank, a sign or a closed form is never determined by floating-point
arithmetic. Every other step is proven or reported in the result: a ``checked``
direction, a ``lower bound`` rank, a section claim under ``unproven``, a limit under
``info["limits"]``, a resting branch under ``info["branches"]``.
