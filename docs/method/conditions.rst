Conditions, events, resting states and inputs
=============================================

A model can be observed under several conditions and with events. It can start from a resting state,
depend on inputs and switch between regimes. This chapter describes the treatment of these features
in the local analysis of :doc:`local` and in the certificates of :doc:`certificates`, and the
interpretation of a PEtab problem. The global analysis of these features is described in
:ref:`fiber-features`.

.. _conditions-events:

Conditions and events
---------------------

All conditions share the coordinates :math:`\theta`. The rows of the OIM are computed for each
condition :math:`c = 1, \dots, C` and stacked. A direction is therefore non-identifiable if it
is non-identifiable in every condition,
:math:`\ker \mathrm{OIM} = \bigcap_c \ker \mathrm{OIM}^{(c)}`.

.. index:: gap

**Events.** An event ends one segment and starts the next. The state at the end of a segment is
propagated over the *gap* :math:`\Delta t_i`, the time between two events. Some directions exist
only for particular event times. To separate them from the generic ones, the gaps are placed on the
line :math:`\Delta t_i = \varepsilon\, \Delta t_i^{0}` through the actual gaps
:math:`\Delta t_i^{0}`, and the rank is computed over the Laurent series
:math:`\mathbb{F}_p((\varepsilon))`. The kernel at the actual gaps, :math:`\varepsilon = 1`, is
computed from Padé forms of the kernel entries. A Padé form is accepted when further coefficients
agree with it. This criterion is heuristic and serves only to obtain a basis of the kernel.

The series are truncated, and the *gap order* :math:`M` denotes the number of coefficients kept.
:math:`M` is increased until the rank of the truncated series attains an upper bound. The bound is
derived from a family of functions that is fixed by the model and contains the coefficients of the
rows after a gap: the rank of this family at points uniform modulo :math:`p` bounds the rank over
the series from above. When the truncated rank attains the bound, :math:`M` is proven sufficient.

No such bound is available with ``equilibrate``, with recast terms or with a symbolic event time,
and :math:`M` never exceeds ``reconst_control(gap_order_cap=)``. Without a bound, or when :math:`M`
stops at the cap, the rank is a lower bound, unless it is full or exact directions fill the kernel.
``info["limits"]`` reports where :math:`M` stopped.

**Many conditions.** From 24 conditions of one segment each, only a subset :math:`S` is analyzed.
This does not apply to models with unknown inputs, with recast terms or with conserved totals at
rest. The subset is chosen at a random point such that each added condition increases the rank or
reaches a new coordinate. The rows of :math:`S` are rows of the whole problem, which yields the
lower bound

.. math::

   \operatorname{rank} \mathrm{OIM} \;\ge\; \operatorname{rank} \mathrm{OIM}^{(S)} = d - k

for the :math:`k` directions :math:`\xi_j` determined on :math:`S`.

For the upper bound, each :math:`\xi_j` must be a symmetry of every condition :math:`c \notin S`.
This is proven if one of the following criteria is satisfied:

- no coordinate of the support of :math:`\xi_j` reaches the output of :math:`c`;
- :math:`\xi_j` is proportional to an exact scaling;
- the lift of the closed form is proven on :math:`c`, or at rest the output identities are
  (:ref:`proofs-over-q`).

A condition for which none of these criteria is satisfied is added to :math:`S`.
``info["selection"]`` lists :math:`S`. With ``SYMIDENT_NOSELECT=1`` every condition is analyzed.

.. _steady-states:

Resting states
--------------

.. index:: resting state, balances, resting variety, tear variable

With ``equilibrate=True`` every condition starts from a *resting state*, a state
:math:`x^\ast(\theta)` with :math:`f(x^\ast, 0, \eta) = 0`, where the inputs are zero. The
*balances* of a condition are the components of :math:`f` cleared to polynomials. The *resting
variety* :math:`W` is the closure of :math:`\{(\theta, x) : f(x, 0, \eta(\theta)) = 0\}`.

A closed form of the resting state is not required. The balances are solved over
:math:`\mathbb{F}_p` at each point, by elimination or by msolve :cite:p:`Berthomieu2021`. In some
blocks of balances, all states but one follow by linear steps once the remaining state, the *tear
variable*, is fixed. Such a block is solved through the *eliminant*, the polynomial in the tear
variable that remains after elimination of the other states. Every root is verified against all
balances.

.. index:: total, pivot

**Conserved totals.** A linear combination :math:`T = \sum_i a_i x_i` of states that is conserved by
the right-hand sides is a *total*. The coefficients may contain parameters, such as volumes. The
basis of the totals is chosen positive on the parameter space where possible.

The balances do not determine the value of a total, so under ``equilibrate`` each total leaves one
resting value free. This value is assigned to one species of the total, the *pivot*, as initial
value. The pivots are specified by ``free_initial``. Otherwise they are chosen by the structure of
the model, so that the result does not depend on the names or the order of the states. A different
choice of pivots yields generators with the same span. With ``reduce_cq`` the pivots are eliminated,
:math:`x_P = C_P^{-1} (T - C_N x_N)`, where :math:`C_P` and :math:`C_N` are the coefficients of the
totals at the pivots and at the other states. The totals then become coordinates, with the same rank
and span of directions.

Two rules apply to the species of a total:

- A species whose right-hand side vanishes at rest keeps a separate resting value. It is not a pivot
  where another species of the total is away from zero at rest.
- A species remains a state even if it appears in no right-hand side and no observable, since the
  other species conserve the total at rest only together with this species.

.. index:: resting jacobian

**Kernel at rest.** The resting states depend on :math:`\theta`. The kernel is therefore computed
jointly in the coordinates and the resting states, with additional rows which require that a
direction :math:`(\xi_\theta, \xi_x)` is tangent to :math:`W`. Let :math:`N` be the states that are
neither the pivot of a conserved total, nor an input, nor at zero at rest, and :math:`f_N` their
balances. The tangency rows are

.. math::

   J_x\, \xi_{x_N} + J_\theta\, \xi_\theta = 0, \qquad J_x = \partial_{x_N} f_N, \quad
   J_\theta = \partial_\theta f_N .

The square matrix :math:`J_x` is the *resting Jacobian*. The balances of the pivots can be omitted
without loss: each total :math:`\sum_i a_i x_i` implies :math:`\sum_i a_i f_i = 0`, and :math:`C_P`
is invertible, so :math:`f_P = -C_P^{-1} C_N f_N` vanishes wherever :math:`f_N` does. A proven rank
additionally requires that the resting Jacobian of every condition is invertible at the base point.
Otherwise the rank is a lower bound.

.. index:: branch, forward seed, conjugate

**Branches.** The balances can have several solutions. A *branch* is an irreducible component of
:math:`W` over :math:`\mathbb{Q}`. By default the branch is selected with the first condition: the
resting states of this condition are drawn at random, and the balances are solved for the *turnover
rates*, one rate per state that enters the balance of the state linearly. This is the *forward
seed*, and the branch is the component that the drawn values parametrize. The balances are never
solved for a rate that divides the balance. Such a rate would be zero at every draw, which
corresponds to a component outside the model.

Where a balance has several roots, ``info["branches"]`` identifies the selected one. It contains the
factor over :math:`\mathbb{Q}(\theta)` of which the root is a zero, or classifies the roots as
*conjugate* where the balances have an irreducible eliminant. Conjugate roots have equal rank. The
eliminant is irreducible over :math:`\mathbb{Q}(\theta)` where it is irreducible over
:math:`\mathbb{Q}` at a point that preserves the degree in the state. This criterion is evaluated
where the linear elimination leaves one state.

.. index:: degree hypothesis

Otherwise the roots are classified as conjugate under the *degree hypothesis*: the eliminant over
:math:`\mathbb{Q}(\theta)` has the largest degree observed at the sample points. The degree is not
bounded from above, so a rank that requires the hypothesis is ``verified`` rather than ``proven``.
The rank is also ``verified`` where several roots remain and no factor identifies the selected one.

For a block solved through a tear variable, the degrees of the factors of the eliminant modulo
:math:`p` are compared at several sample points. Let :math:`d` be the degree of the eliminant. If no
degree strictly between 0 and :math:`d` is a sum of factor degrees at every sample point, the
eliminant is irreducible over :math:`\mathbb{Q}(\theta)` under the degree hypothesis. The roots of
the block on which the tear variable fixes the other states are then conjugate.

**States at zero.** A state is at zero at rest when the right-hand side, with the inputs at zero, is
the state times a coefficient that is nonzero at rest. ``info["branches"]`` names the second branch,
on which the state is away from zero, and ``free_initial`` selects it. The same applies to a set of
states whose right-hand sides all vanish where the set is zero, an *invariant face*, when the
Jacobian on the set is invertible at generic values. States of a conserved total make this Jacobian
singular and are therefore not part of the face.

**Rank at the resting start.** The ceiling of the order certificate (:ref:`sufficient-lie-order`) is
the generic rank on the whole resting variety. The computed rank therefore cannot exceed the rank
along the trajectories from the declared start. It can only be too small, and it is then reported as
a lower bound or covered by the error bound. The exact scalings also bound the rank from above. If
the rank attains this bound, the order is proven sufficient without random points, and
``info["order_bound"]`` is zero.

**Diagonal start.** The resting states of the conditions are coupled, since all conditions share
:math:`\theta`. Rank and kernel are generic on the joint variety
:math:`\{(\theta, x_1, \dots, x_C) : (\theta, x_c) \in W_c\}`, so one generic point of this variety
over :math:`\mathbb{F}_p((\varepsilon))` is required. The point is constructed in two steps. First,
parameters :math:`Z` are determined whose value zero makes all conditions equal, so that they have a
common resting point :math:`\hat z`. Second, :math:`\theta` is varied along the line
:math:`\theta(\varepsilon) = \hat\theta + \varepsilon\, \zeta` with a direction :math:`\zeta`, and
the resting state of each condition is computed as a power series by Newton steps,

.. math::

   x_{c,k} = -J_c(\hat z)^{-1}\, [\varepsilon^k]\, f_c\big(x_{c,<k}, \theta(\varepsilon)\big),
   \qquad J_c = \partial_x f_c ,

.. index:: series order

which is the expansion of the unique component through :math:`\hat z` where :math:`J_c(\hat z)` is
invertible. The number of coefficients kept is the *series order*. The rank over the truncated
series bounds the generic rank from below, and ``info["series_certified"]`` states whether the
series order is proven sufficient. ``SYMIDENT_NODIAG`` disables the diagonal start.

**Curve samples.** For some models, the direct solution of the balances at a random point requires
msolve beyond short work limits. Reconstruction and verification then use *curve samples* instead of
resting points. The point :math:`\theta^\ast` is reached on the line :math:`\theta(\varepsilon) =
\hat\theta + \varepsilon (\theta^\ast - \hat\theta)` from a forward seed :math:`\hat z =
(\hat\theta, \hat x)` at :math:`Z = 0`. This is either the seed of :math:`\theta^\ast` itself, whose
turnover rates then change along the line, or an earlier seed that differs from :math:`\theta^\ast`
in fewer coordinates.

Each condition is expanded as in the diagonal start, and the state columns are eliminated from the
series rows. The kernel at :math:`\theta^\ast` is the kernel in the coordinates at
:math:`\varepsilon = 1`, computed from the Padé form of each entry. A form is accepted if the known
coefficients outnumber twice the unknowns of the form by at least one and all of them agree with the
form. Only :math:`\xi_\theta` is taken from the kernel. The state components follow
from :math:`J_x \xi_{x_N} = -J_\theta \xi_\theta`.

Where an entry has no such form, the series order of the curve samples is doubled for the rest of
the analysis, starting from ``gap_order_cap`` and at most twice. If no form is obtained thereafter,
the point is skipped like a pole and reported in ``info["limits"]``. The Lie order of a condition
continued in this way is certified at a resting point drawn forward (:ref:`sufficient-lie-order`).
``SYMIDENT_RESTCURVE`` enforces curve samples, ``SYMIDENT_NORESTCURVE`` direct solves.

**Existence of a resting state.** Before the analysis, the existence of a solution of the balances
is tested. The balances are solved over :math:`\mathbb{Q}` at random rational parameter values, for
up to 12 resting states without non-rational terms. ``info["resting"]["checked"]`` states whether
the test was performed. If the balances have no complex solution, an ``InputError`` is raised,
unless the modular decision below proves a resting state. If no real root lies in the declared
domain, a warning is issued. This is a test at random points, not a proof, and it does not consider
stability.

The modular decision uses an integer point :math:`\theta^\ast`. The absolute value of each
coordinate is uniform in :math:`\{1, \dots, M\}`, :math:`M = 2^{64}`, and the sign is random unless
the coordinate is declared positive. A Gröbner basis of the balances and
:math:`w \prod_i \mathrm{den}_i - 1` is computed modulo a prime. The result
``info["resting"]["exists"]`` is

- ``"proven"`` where there are as many balances as resting states, none of them zero modulo
  :math:`p`, the quotient is finite and every point modulo :math:`p` is simple. By Hensel's lemma
  the point lifts to a solution over :math:`W(\mathbb{F}_{p^r})[[t]]`, :math:`\theta = \theta^\ast +
  t`. The field of fractions of this domain contains :math:`\mathbb{Q}(\theta)`, so the balances
  have a solution over :math:`\overline{\mathbb{Q}(\theta)}`;
- ``"no"`` where the basis is :math:`\{1\}` and msolve finds no solution over :math:`\mathbb{Q}`
  either, at every point drawn. This result is wrong with probability at most

  .. math::
     :label: eq-rest-none

     \frac{D_\theta}{M}

  per point (``bound``), with the Bezout number :math:`D_\theta` of the balances and the saturation.
  The values with an empty fiber of a dominating component :math:`Y` lie in a hypersurface of degree
  at most :math:`\deg Y \le D_\theta` :cite:p:`Heintz1983`, and a random point lies in it with
  probability at most :math:`D_\theta / M` by :cite:p:`Schwartz1980`;
- ``"open"`` otherwise.

**No resting point found.** The detection terminates with an error where the linear elimination of
the balances exceeds a size cap or the resting Jacobian is singular at every point tried. A warning
before the error names the states that the balances leave free. These are the states in the kernel
of the resting Jacobian at a random point modulo :math:`p`.

For a reaction network, a solution of the balances with every state nonnegative is then sought.
Every rate is nonnegative at such a point. If the remaining terms of a balance have one sign, each
of them has to be zero. For a term with several states one of the states has to be zero, and each
choice is followed as a branch. A branch has no solution if a balance has a positive term
without states or if all species of a total with positive value are zero. If this applies to every
branch, the error states that no nonnegative resting state exists for any positive values of the
coordinates.

.. _inputs:

Unknown and known inputs
------------------------

.. index:: unknown input

An *unknown input* :math:`w(t)` is an analytic function of time that is left unspecified. A
direction of :math:`\theta` is non-identifiable if a change of the input can compensate it: for a
generic :math:`w`, nearby :math:`\tilde\theta` with some :math:`\tilde w` yield the output of
:math:`(\theta, w)`.

.. index:: jets, nuisance coordinates

**Jets.** The Lie derivative :math:`L_F^k h` depends on the input only through the *jets*
:math:`w_j = w^{(j)}(t_0)`, :math:`j \le k`. The states are therefore extended by the chain
:math:`\dot w = w_1, \dots, \dot w_{K-1} = 0` of length :math:`K`
:cite:p:`Martinelli2015,Villaverde2019`. The chain is exact for every row up to order :math:`K - 1`
and is lengthened when the Lie order exceeds this value. The jet values :math:`\hat w` at
:math:`t_0` are *nuisance coordinates*: they are generic and unknown, but not part of
:math:`\theta`.

**Rank.** Let :math:`\mathrm{OIM}_\theta` and :math:`\mathrm{OIM}_{\hat w}` be the columns for
:math:`\theta` and for :math:`\hat w`. The identifiable dimension is

.. math::
   :label: eq-nuisance

   \operatorname{rank} \big[\mathrm{OIM}_\theta \mid \mathrm{OIM}_{\hat w}\big]
   - \operatorname{rank} \mathrm{OIM}_{\hat w} ,

the dimension of the part of the row space without jet components. This corresponds to the
separation of the observable codistribution in :cite:p:`Martinelli2019`. In contrast,
:cite:p:`Villaverde2019` consider observability of the extended state, jets included.

The length of the chain increases with the order, so the bound of :ref:`sufficient-lie-order` proves
no order sufficient here. The rank is ``proven`` when it is full or when independent exact
directions fill the kernel, and a lower bound otherwise. Both statements also depend on the value of
Equation :eq:`eq-nuisance`, which is

- proven where the jet columns have full column rank;
- verified where the values at two points agree. The error probability is the probability by
  :cite:p:`Schwartz1980` that a maximal minor of :math:`\mathrm{OIM}_{\hat w}` vanishes at the
  point;
- a lower bound where they differ or where no second point was evaluated.

The same chain is used before and after a gap, so the input is analytic across events. At a switch
the input is only continuous (:ref:`switching`).

.. index:: input change

**Proof of a direction.** A direction is proven as a field :math:`Y = \xi_\theta\,
\partial_\theta + \xi_x\, \partial_x + \xi_w\, \partial_w` that is rational in states, parameters
and finitely many jets. The identities of :ref:`proofs-over-q` contain the additional terms
:math:`(\partial_w f)\, \xi_w` and :math:`(\partial_w h)\, \xi_w`. The jets require no identity,
since :math:`\xi_{w_{j+1}} = F(\xi_{w_j})` prolongs :math:`\xi_w`. The *input change* in the result
is :math:`\xi_w` of a proven field.

.. index:: known input

**Known inputs.** A *known input* is represented by the same chain, with known symbols as jet
values, like the extended Lie derivatives of :cite:p:`Karlsson2012`. The chain is lengthened when
the order exceeds the length (``info["known_inputs"]``). In a condition of one segment without
``equilibrate``, the order certificate computes the ranks on the columns of states and coordinates
only. The field of the jets depends on neither, so these rows still form the filtration of
:ref:`sufficient-lie-order`. At a start with special jets, such as a step, the rank can only remain
below the ceiling.

.. _switching:

Switching models
----------------

.. index:: declared signs, switching function, switching surface, regime, root event

A model with switches consists of several smooth models. A direction is reported only if it is a
symmetry of all of them and compatible with the switches between them.

A switch condition is a comparison or the argument of ``Heaviside()``, ``sign()``, ``abs()``,
``max()`` or ``min()``. Each of them is expressed as a sign condition
:math:`\gamma_j(x, \eta, t) > 0`. The *declared signs* are the domain declared by ``positive`` and
the start sides declared by ``regimes``. Conditions that the declared signs decide are resolved. For
an undecided condition, each factor of odd multiplicity is a *switching function* :math:`\gamma_j`
with the *switching surface* :math:`\Gamma_j = \{\gamma_j = 0\}`. A sign vector :math:`\sigma`
defines a smooth *regime* :math:`(F_\sigma, h_\sigma)`. A *root event*, an event with ``root`` in
place of ``time``, adds the root expression as a switching function and resets the target state on
:math:`\Gamma_j`.

**Regimes and entry points.** The state at a switch is unknown. A direction is therefore accepted
only if it is a symmetry of every regime the declared signs allow, from the start of each condition
and from every point of a surface. Without ``regimes``, every sign vector is retained, even if the
parameter values exclude it or no trajectory reaches it. The result is thus valid for every initial
state.

There is one exception. A state that starts at zero and that every condition and every regime keep
at zero is dropped, in a model without ``regimes``, reactions and totals (``info["zero_states"]``).
Other invariant sets of the start are not used for a copy switched into a regime. With switches the
rank can therefore exceed the rank along the trajectories from the declared start. Without switches
it cannot (:ref:`steady-states`).

**Visibility.** Two regimes are *neighbors* at :math:`\Gamma_j` when they differ only in the sign of
:math:`\gamma_j`. A switch is

- *visible* when for some neighbors, observable :math:`h_i` and order :math:`k`

  .. math::

     \big(L_{F_\sigma}^k h_{\sigma,i}
     - L_{F_{\tilde\sigma}}^k h_{\tilde\sigma,i}\big)\big|_{\Gamma_j} \ne 0 ,

  proven by a nonzero Taylor coefficient at a point of :math:`\Gamma_j` modulo a prime;
- *invisible* when for all neighbors the observables agree, and so do the right-hand sides of every
  state that reaches them;
- *undecided* otherwise.

The surface of a root event is treated as visible.

**The rule.** The following conditions are sufficient for a direction to be non-identifiable. Let
:math:`\tau_e` be the time of event :math:`e` and :math:`E_e` the map of the states. A direction
:math:`v` is reported non-identifiable when, in every condition, it lies at the start in a
distribution :math:`\mathcal{D} = \operatorname{span}\{Y_1, \dots, Y_m\}` of fields on parameters
and states with the following properties. In the regimes,

.. math::

   [Y_i, F_\sigma] \in \mathcal{D}, \qquad Y_i(h_\sigma) = 0 \qquad
   \text{for every regime } \sigma,

at visible surfaces and events,

.. math::

   Y_i(\gamma_j) = 0 \ \text{on } \Gamma_j \ \text{for every visible surface}, \qquad
   Y_i(\tau_e) = 0, \qquad \mathrm{D}E_e\, Y_i(z) \in \mathcal{D}\big(E_e(z)\big) \
   \text{for every event and reset},

and at a surface that is not visible and that some :math:`Y_i` moves, for every pair of neighbors

.. math::

   \big(F_\sigma - F_{\tilde\sigma}\big)\big|_{\Gamma_j} \in \mathcal{D}, \qquad
   \big(h_\sigma - h_{\tilde\sigma}\big)\big|_{\Gamma_j} = 0 .

In addition, no :math:`Y_i` moves a fixed symbol, an input or time.

These conditions ensure that :math:`v` does not change the observables. Along the flow of every
regime, :math:`v` remains in :math:`\mathcal{D}` and preserves the observables to first order. At a
visible surface :math:`v` is tangent, so the crossing time is unchanged. At an invisible surface
the crossing may move, but the jump lies in :math:`\mathcal{D}` and the observables agree. The rule
therefore never reports a direction that changes the observables, for any sequence of the allowed
regimes.

.. index:: fresh coordinates

**Lower bound.** The lower bound of the rank is computed with copies of the model. Each regime is
started from the start of each condition and from generic points of the visible surfaces. If a
surface is not visible, or with an unknown input, it is also started from a free point. In a model
without unknown inputs each copy is also switched at a fixed time into the other regimes. The
outputs are the Lie derivatives along *words*
:math:`L_{F_\sigma}^a L_{F_{\tilde\sigma}}^b h_{\tilde\sigma}`. The entry states at the surface
points are unknown and enter as *fresh coordinates*. The directions of the rule satisfy the rows of
all copies. If the kernel of these rows, projected onto :math:`\theta` off the fresh coordinates,
has dimension :math:`k_\Delta`, the rank is at least :math:`d - k_\Delta`.

The projection is proven where the fresh columns have full column rank at the sample point.
Otherwise it is tested at a point uniform modulo the verification prime. It is then ``verified``,
with the probability by :cite:p:`Schwartz1980` that a maximal minor vanishes at this point, or a
lower bound (``info["projection"]``, ``info["rank_status"]``).

.. index:: implicit resting state

**Resting states with switches.** Under ``equilibrate``, a state that no resting balance contains
keeps the initial value of the same name, which is a coordinate. Where the resting state of some
regime has no closed form, every start at rest is an *implicit resting state*. It is computed as
follows:

- The balances of the regime are solved at each sample point as in :ref:`steady-states`, one root
  per regime. The balance of one pivot species of each total is replaced by the total. The tangency
  rows determine the derivatives of the root in :math:`\theta`.
- A set of states whose right-hand sides all vanish with the set, an invariant face, is at zero at
  rest where no total and no conservation law of the set lies on the face. The largest set found is
  used.
- The right-hand sides of a regime can satisfy a conservation law that no total names. The law is
  proven exactly, and the pivot species of the law keeps the initial value of the same name, a
  coordinate.
- Before the analysis the balances of each regime are solved at random parameter values modulo a
  prime. A singular Jacobian there, in the states off the face, is an error. The root on the face is
  thus isolated.

**Upper bound.** The upper bound is obtained from directions that satisfy the rule. The candidates
are the scalings of :ref:`scalings`, the closed forms of the kernel and the unit direction of every
coordinate. Candidates that violate a condition of the rule are dropped until the remaining family
satisfies all of them. Each identity is proven by symbolic simplification.

Some candidates satisfy every condition except the one at the start, where the start vector of each
lies outside the span. For these, a combination is computed exactly whose coefficients are free of
the states and whose start vector lies in the span. The combination is added to the candidates and
tested with the rule again.

At an implicit resting state a candidate :math:`Y` satisfies the condition at the start if

- every resting balance :math:`P` of every regime satisfies :math:`Y(P) = q P` with :math:`q`
  polynomial in the states,
- the state components of :math:`Y` vanish on the face at zero, and
- the start vector lies in the span with coefficients polynomial in the states.

At an isolated resting state :math:`x^\ast(\theta)`, the state components of :math:`Y` are then the
derivatives of :math:`x^\ast` along the parameter components of :math:`Y`.

If :math:`\ell` candidates remain that are independent at a point, the rank is at most :math:`d -
\ell`. Two cases are distinguished:

- If :math:`\ell = k_\Delta`, the rank is :math:`d - k_\Delta` and the candidates span the
  non-identifiable directions.
- Otherwise :math:`d - k_\Delta` is a lower bound. ``info["switching"]["uncertified"]`` names the
  rejected candidates. The unproven kernel directions are listed under
  ``info["switching"]["candidates"]``, not as symmetries.

Both bounds remain valid for an undecided switch: the rule accepts tangency or an invisible jump,
and the rows omit the surface.

**Unknown inputs.** An unknown input is continuous at a crossing and analytic between crossings. In
a regime where no observable depends on the input, a change of the input can absorb the part of the
bracket along the input direction :math:`G_\sigma = \partial_w F_\sigma`. The bracket condition of
the rule becomes

.. math::

   [Y_i, F_\sigma] = \sum_k c_{ik}\, Y_k + a_{i\sigma}\, G_\sigma ,

and :math:`v = \sum_i \beta_i Y_i` changes the input in :math:`\sigma` by :math:`-\sum_i \beta_i
a_{i\sigma}`. In a regime where an observable depends on the input, :math:`a_{i\sigma} = 0`.

The change of the input must not jump where a trajectory crosses :math:`\Gamma_j` into a neighbor
:math:`\tilde\sigma`, provided that neither :math:`G_\sigma` nor :math:`G_{\tilde\sigma}` lies in
:math:`\mathcal{D}`. This requires on :math:`\Gamma_j`

.. math::

   a_{i\tilde\sigma} - a_{i\sigma}
   - \frac{Y_i(\gamma_j)}{F_\sigma(\gamma_j)} \sum_k e_k\, a_{k\tilde\sigma} = 0 ,
   \qquad F_\sigma - F_{\tilde\sigma} = \sum_k e_k Y_k ,

where the last term applies only at an invisible surface that :math:`Y_i` moves. The jets of each
copy are nuisance coordinates (:ref:`inputs`). The rule is applied per condition, so each condition
requires a separate input, renamed in ``conditions``.

**Listed regimes.** With ``regimes``, the rule, the rows and the candidates are restricted to the
listed regimes of each condition. A surface is considered only if there are listed regimes on both
sides. Parameters of other regimes remain coordinates and are reported non-identifiable. A start
side that the declared signs do not decide is listed under ``info["assumptions"]["starts"]``.

**Limits.** The analysis terminates with an error in each of the following cases:

- a surface that depends on the parameters only and whose side ``regimes`` does not specify;
- a condition on a switched expression;
- a root event whose root does not change sign on a single switching surface;
- more than 4096 sign vectors;
- ``gauge``, ``free_initial``, ``reduce_cq`` without ``equilibrate``, or ``engine="symbolic"``;
- a state named ``time``;
- under ``equilibrate``, where a resting state has no closed form: a regime at rest that does not
  keep a given total constant, totals that are dependent or have coefficients that are not numbers,
  a singular Jacobian of the balances at an implicit resting state, or unknown inputs;
- an infeasible listed regime, or a start that contradicts the initial values;
- with unknown inputs: an input that enters several conditions, a switch on an input, a root event,
  an event after the start, or an initial or event value that depends on an input.

.. _petab-mapping:

PEtab problems
--------------

:func:`~symident.read_petab` imports a PEtab problem :cite:p:`Schmiester2021` as a model with
conditions, events and resting states. Each experiment with measurements becomes one condition. The
estimated parameters are the coordinates, and the other parameters are fixed to the nominal values.

A preequilibration is represented by the resting start of ``equilibrate`` (:ref:`steady-states`).
The balances are then evaluated under the preequilibration condition in place of inputs at zero, and
the condition of the experiment is applied by events at the start. Apart from readouts at rest,
either every experiment has a preequilibration or none has.

.. index:: readout at rest

An experiment without preequilibration whose measurements are all at :math:`t = \infty` is a
*readout at rest*. The output is :math:`h(x^\ast(\theta), \eta(\theta))` at the resting state of the
condition, under the premise that the trajectory converges to that resting state. Only the rows of
order zero at the resting state enter, with the tangency rows of :ref:`steady-states`. If another
experiment starts without preequilibration and is not a readout at rest, the readout is interpreted
as a trajectory, with a warning.
