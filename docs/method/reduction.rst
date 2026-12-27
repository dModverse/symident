Reduction
=========

.. index:: reparametrization

A reduction replaces the coordinates by identifiable combinations
:cite:p:`Chappell1998,Evans2000,Massonis2023`. These combinations are the invariants
:math:`I_l(\theta)` with :math:`X(I_l) = 0` :cite:p:`Olver1986`.

The directions are reduced in *blocks*, sets of directions with overlapping supports. The flows of
the generators of a block generate a group :math:`G`. For each block, invariants of the following
types are computed within degree bounds:

- monomial, polynomial and rational invariants,
- Darboux polynomials and exponential factors :cite:p:`Prelle1983,Goriely2001`, i.e., polynomials
  :math:`P` and exponentials :math:`e^{P/Q}` that :math:`X` multiplies by a polynomial,
- invariants by separable quadrature and by an integrating factor.

The invariants become the new parameters, :math:`I_l(\theta) = q_l`. They are global coordinates on
the orbit space :math:`\Theta / G`, i.e., they are constant on each orbit and differ between orbits.
The *section* selects one point on each orbit. The original coordinates of this point are expressed
in terms of the new parameters. The result, the trafo, is the *reparametrization* of the model.

A reparametrization is returned only where it is valid on the declared domain, by default the
positive orthant. ``Reduction.partial`` lists the directions whose reparametrization covers the
domain only partially. With ``alternatives=True``, the reparametrizations for the other valid
choices of the fixed coordinates are returned as well.

.. _red-scalings:

Scalings
--------

.. index:: pin, global section, sign certificate

A scaling is removed by fixing one coordinate with nonzero weight to the value 1, a *pin*. If this
coordinate :math:`\theta_i` is positive, every orbit of the scaling intersects the hypersurface
:math:`\theta_i = 1` once. The points with :math:`\theta_i = 1` therefore form a *global
cross-section*, a set that intersects every orbit exactly once. The result is a *global section*, a
one-to-one map of the new parameters onto the global cross-section. In the example of Equation
:eq:`eq-example`, :math:`A_0 = 1` intersects every orbit of the scaling once.

A direction along one coordinate is pinned like a scaling if the generator component on the pinned
coordinate has one sign. This requires a *sign certificate*, a proof that an expression has one sign
on :math:`\Theta`. Without the certificate the pin is listed under ``unproven``.

.. index:: transversal, module reduction

For a block of several scalings, the pinned coordinates are called the *transversal*. Let :math:`W`
be the weight matrix and :math:`W_T` the columns of the coordinates :math:`T`. :math:`T` is a
transversal when :math:`W_T` is invertible and :math:`W_T^{-1} W` has integer entries. Every other
coordinate then becomes a monomial of the new parameters. Without a transversal, only the invariants
of the block are returned (``invariant_only``). A pin on a coordinate not declared positive does not
intersect the orbits on which that coordinate is not positive. Positive transversals are therefore
preferred.

A pinned coordinate may also lie in the support of a general direction. Each general generator
:math:`X` then becomes :math:`X - \sum_i \lambda_i S_i`, with the scalings :math:`S_i`. The new
generator leaves the pins invariant and, together with the scalings, spans the same distribution. If
a block has several general generators, *module reduction* decomposes it into combinations with
smaller supports.

.. _red-linear:

Linear flows
------------

.. index:: linear flow

Some blocks have straight orbits in linear or logarithmic coordinates. The section then follows from
linear equations. Let :math:`\tilde\theta_i = \theta_i` for a moved coordinate that is not declared
positive and :math:`\tilde\theta_i = \log \theta_i` for a positive one. A block of :math:`r` general
generators is a *linear flow* when, in these coordinates, every component :math:`\tilde\xi_i`
depends only on the coordinates :math:`u` that the block does not move, and no declared bound
involves a moved coordinate. The generators then commute, and the orbit of a point is the affine set
:math:`\{(u, \tilde\theta + \Xi(u) s) : s \in \mathbb{R}^r\}`.

The section pins :math:`r` moved coordinates, :math:`\tilde\theta_P = 0`, i.e., a linear coordinate
at 0 and a positive one at 1. The pins define a global section where the minor :math:`\det \Xi_P(u)`
has one sign on :math:`\Theta`. The equation :math:`\tilde\theta_P + \Xi_P(u) s = 0` then has
exactly one solution on every orbit, so the section is ``injective`` and intersects every orbit
(``reach``). The invariants are :math:`\tilde\theta_N - \Xi_N(u) \Xi_P(u)^{-1} \tilde\theta_P` for
the other moved coordinates.

.. _red-resting:

Resting fluxes
--------------

.. index:: resting fluxes

A model with ``equilibrate``, one condition, no inputs and no events is observed only at the resting
state :math:`x`. Different rate constants can then yield the same resting state. For such a model,
combinations of the resting values are used as new parameters, and the rate constants are expressed
in terms of them.

Let the balances be linear in the moved parameters :math:`k`, with the fluxes :math:`v_r = k_r
m_r(x)` for monomials :math:`m_r`. The parameters :math:`k` are required to enter neither the
observables nor the totals. The parameters with the resting state :math:`x` form the convex set

.. math::

   P_x = \{k > 0 : N v(k, x) = 0\} .

The set is one orbit when the dimension of the set equals the number of directions of the block. The
section selects one point of the set:

- The parameters :math:`k_h` shared by several fluxes are retained as parameters.
- Every other flux is a fixed combination :math:`v_r = \sum_h l_{rh} v_h` with rational
  :math:`l_{rh} \ge 0` that solves the balances for all :math:`x`. Every :math:`k_r` is then a
  positive sum of monomials.
- Where every term of the balances contains a parameter of :math:`k`, one of the retained parameters
  is set to 1.

In a reversible network with one common rate constant for all reverse reactions, each forward
reaction is balanced with the corresponding reverse reaction.

In addition to the retained rate constants, the new parameters are monomials in the resting values,
where the resting value of one species per conserved total is 1. The reparametrization applies where
the kernel of the exponents of the :math:`k_r` in :math:`x` is the span of the conserved totals. The
new parameters and the totals then determine exactly one state :math:`x > 0`. For balances that are
not linear in :math:`x`, the uniqueness of the resting state is reported as unproven.

.. _red-general:

General blocks
--------------

.. index:: gauge coordinates

For a block of :math:`r` general generators, the equations :math:`I(\theta) = q` are solved for
coordinates :math:`\theta_s = R(q, \vartheta)`. The solution depends on :math:`r` *gauge
coordinates* :math:`\vartheta`, which parametrize the position along the orbit. The gauge
coordinates can be fixed arbitrarily if all points with the same values of the invariants lie on one
orbit. This holds for every level set :math:`\Lambda_q = \{\theta \in \Theta : I(\theta) = q\}` when

1. :math:`R(q, \vartheta)` is the unique solution for every gauge value, so :math:`\Lambda_q` is the
   graph of :math:`R(q, \cdot)` over :math:`\mathcal{G}_q = \{\vartheta : (R(q, \vartheta),
   \vartheta) \in \Theta\}`;
2. the :math:`r \times r` minor of the generator components on :math:`\vartheta` has one sign on
   :math:`\Theta`, so every orbit is :math:`r`-dimensional and open in :math:`\Lambda_q`;
3. :math:`\mathcal{G}_q` is connected.

.. index:: section point, positivity certificate

The set :math:`\mathcal{G}_q` is defined by one inequality :math:`\pi_k(q, \vartheta) > 0` per
positive solved coordinate. It is connected when the solution set of every inequality is convex. It
is also connected when a gauge coordinate enters every inequality affinely with a coefficient of
known sign and the projection along this coordinate is connected, which is decided by the same
criteria.

The *section point* :math:`\hat\theta(q)` is the point of :math:`\Lambda_q` that the section
selects. A *positivity certificate*, a proof that each entry is positive on the domain, establishes
that it lies in :math:`\Theta`.

.. index:: rational section parametrization

**Choice of the section.** A section sets *balances* equal, i.e., monomials or summands of the
invariants. The section point may contain a root although the section itself is rational. In this
case a *rational section parametrization* is used, in which the remaining coordinates of the section
are the new parameters. The count of discrete symmetries (:meth:`Symmetries.discrete`) requires this
form.

**Coverage.** ``reach`` states that every level set of the invariants is one orbit. With *total
coverage* every orbit then intersects the section. With *partial coverage* the section intersects
exactly the orbits whose invariants lie where the solved entries are positive. An entry without
positivity certificate is treated as follows:

- Under declared bounds the entry is retained, with partial coverage, and listed under ``unproven``.
- Without bounds the entry is retained only where no section is certified on the whole domain. The
  transformation then covers the orbits on which the ``sign_conditions``, the entries as
  inequalities in :math:`q`, are satisfied.

.. index:: face

**Sections on a face.** A *face* is a boundary set :math:`\theta_f = 0`. A section on a face lies
outside :math:`\Theta` and is attained only in a limit. With :math:`\theta_f` as gauge coordinates,
the conditions above imply that every level set is one orbit. If :math:`R(q, \theta_f) \to R(q, 0) >
0`, the face point lies in the closure of every orbit of :math:`\Lambda_q`.

The output on the orbit equals the output at the face point when the model is continuous at this
point. Continuity requires that no model expression has a pole at the face and, under
``equilibrate``, that the resting state has a limit. The limit is established by invariants of the
generators lifted to the resting variety, :math:`\xi_x = -J_x^{-1} J_\theta \xi_\theta`. It is
proven where :math:`\det J_x` has one sign on :math:`\Theta`, and otherwise checked at random face
points (``face_level``).

**Injectivity.** ``injective`` states that every orbit intersects the cross-section
:math:`\mathcal{C}` at most once. This is proven when the solved coordinates recover every point of
:math:`\mathcal{C}` from the invariants, :math:`\hat\theta(I(\theta)) = \theta` on
:math:`\mathcal{C}`. This identity is proven over :math:`\mathbb{Q}` on a parametrization of the
positive points of :math:`\mathcal{C}`. For one generator, injectivity also follows when the
component of :math:`X` on the pinned coordinate has one sign on :math:`\Theta`.

**Coordinates set to zero.** With ``zero_limits=True`` the result of each block specifies which
coordinates can be set to zero everywhere, under a condition, or in a limit along the orbits. It
also states whether this is certain (``to_dict()["zero_compatibility"]``).

**Level of a block.** A block is ``open`` when a claim is not proven. The claim is then listed under
``unproven`` of the block. A block is ``verified`` or ``checked`` when a direction or a face resting
state has that level, and ``exact`` otherwise. The transformation is verified over
:math:`\mathbb{Q}`. With ``check=True``, the detection is repeated on the reduced model
(``Reduction.checks["loop"]``).

.. _red-quotient:

Monomial quotient
-----------------

.. index:: monomial quotient

The search within the degree bounds may not yield all invariants of a block. If :math:`m` of them
are independent monomials, these monomials are treated as constants, and the other invariants are
computed in the remaining coordinates, i.e., on the quotient by the monomials. The monomials are
chosen such that each contains one coordinate to the power one,

.. math::

   q_a = \theta_a \prod_i \vartheta_i^{E_{ia}}, \qquad E_{ia} \in \mathbb{Z} ,

with the retained coordinates :math:`\vartheta`. After substitution of :math:`\theta_a = q_a \prod_i
\vartheta_i^{-E_{ia}}`, the generators act on :math:`\vartheta` alone and contain the :math:`q_a` as
constants. As many of these constants as possible are normalized to one by scalings of
:math:`\vartheta`. The missing invariants are then sought in the form :math:`g / h`, with :math:`h`
a product of Darboux polynomials and :math:`X(g) / g = X(h) / h`. This is a linear system for the
coefficients of :math:`g`.

The section is also computed on the quotient, since every :math:`\theta_a` is positive where the
:math:`\vartheta` are positive. An invariant that attains both signs is replaced where this yields
total coverage. The new parameter is then the value of one retained coordinate at the point of the
level set where another retained coordinate is 2 and the remaining ones are 1.

.. _red-sums:

Weighted sums
-------------

.. index:: weighted sums

Where the search yields no section, or a section on only part of the domain, a block is solved in
closed form if every invariant is a monomial or a sum. The monomials determine the moved coordinates
up to :math:`k` factors :math:`t_1, \dots, t_k`, each a coordinate declared positive. The sums are
:math:`c_j = \sum_i A_{ji} t_i`, where :math:`A` depends on the values of the monomials and on the
coordinates that the block does not move. Where :math:`A` has full row rank, the orbit is the convex
set :math:`\{t > 0 : A t = c\}`, and the section is

.. math::

   t_i = \prod_j \Lambda_j^{A_{ji}}, \qquad \Lambda_j > 0 .

Each such set contains exactly one point of this form (Birch's theorem). The reparametrization
therefore covers the whole domain once where a maximal minor of :math:`A` has one sign on
:math:`\Theta`. Without such a minor, ``excluded`` specifies the points where the rank of :math:`A`
drops. At these points the directions vanish and an orbit is smaller than the set, so neither
``injective`` nor ``reach`` is claimed. The section nevertheless reproduces the output of every such
point.

The :math:`\Lambda_j` are new parameters without an explicit formula in the coordinates. They are
determined by the values :math:`c_j`, and the printed output of ``red`` contains the sums.

.. _red-inputs:

Unknown inputs
--------------

In a model with ``unknown_inputs`` :math:`w`, a direction changes the input trajectory together with
:math:`\theta` and the initial values. In the reduction the inputs remain free. It is therefore
necessary to prove for each direction that a changed input compensates the change of the parameters.
The proof is either the inversion or the pointwise lift. A direction that changes an input and has
neither proof is not reduced. A direction that does not change the inputs is reduced as in a model
without inputs.

Both proofs apply to a model with one condition, no events and no ``equilibrate``, :math:`\dot x =
f(x, \theta, w, u)`, with output :math:`h(x, \theta)` and :math:`D = f \cdot \partial_x`.

*Inversion.* Suppose that the number of observables equals the number of unknown inputs, that no
observable depends on an input, and that the determinant of :math:`M = \partial_w D(h)` is not zero
as a rational function. Let :math:`(\hat\theta, \hat x_0, \hat w)` yield the output :math:`\hat g`
on :math:`[0, T]` with :math:`\det M \ne 0` along the trajectory. Then every :math:`(\bar\theta,
\bar x_0)` near :math:`(\hat\theta, \hat x_0)` with :math:`h(\bar x_0, \bar\theta) = \hat g(0)`
yields :math:`\hat g` with some continuous input :math:`\bar w`.

Every exact direction leaves :math:`h(x_0, \theta)` invariant. A section chosen as in a model
without inputs therefore reproduces the output of every point under this condition.

*Pointwise lift.* Suppose that the direction has components :math:`\xi_\theta(\theta)`,
:math:`\xi_x(\theta, x)` and :math:`\xi_w(\theta, x, w)` with

.. math::
   :label: eq-input-lift

   D(\xi_x) = V(f), \qquad V(h) = 0, \qquad V = \xi_\theta\, \partial_\theta + \xi_x\,
   \partial_x + \xi_w\, \partial_w ,

over :math:`\mathbb{Q}`, and that a given initial value changes with the parameters. Then the flow
of :math:`V` applied to :math:`(\hat\theta, \hat x(t), \hat w(t))` yields, for small
:math:`\varepsilon`, a solution of the model with the parameters :math:`\theta(\varepsilon)`, the
input :math:`w(\cdot, \varepsilon)` and the output :math:`\hat g`.

The reduction removes the field :math:`\xi_\theta` as long as the input remains in the domain of the
inputs. Initial values and inputs remain free.

``Reduction.blocks`` contains the entry ``inputs`` for each such block. The entry specifies the
proof (``"inversion"`` with the ``determinant``, or ``"lift"`` with the components) and the
``condition`` on the input and the trajectory. The claims about the section are valid under this
condition.

.. _red-branches:

Branches of discrete symmetries
-------------------------------

Discrete symmetries map the fundamental domain (:ref:`maps`) to other coordinate values with the
same output. In a reduction, each image of the fundamental domain under the maps is a *branch*.

Let a map :math:`\sigma` have one hypersurface :math:`q = 0` as fixed set and exchange the two sides
of this hypersurface, :math:`q(\sigma(\theta)) = -c\, q(\theta)` with :math:`c > 0` on
:math:`\Theta`. The branches are then the sides :math:`s\, q > 0`, :math:`s = \pm 1`. On a side, the
new parameter :math:`\delta = s\, q(\theta) > 0` replaces a coordinate :math:`x` in which :math:`q`
is linear. This coordinate is selected by structure, so that neither the reparametrization nor the
name of the branch depends on the names of the parameters. The branch reparametrization is composed
with the section of the continuous symmetries.

The branch reparametrization is ``injective`` and attains every point of the side where the
coefficient of :math:`x` in :math:`q` has a sign certificate. Positive values of the new parameters
are mapped into :math:`\Theta` (``reach``) where :math:`x(\delta, \vartheta)`, with
:math:`\vartheta` the remaining coordinates, has a positivity certificate. A claim without
certificate is listed under ``unproven``. For a fiber of more than two points, no branch
reparametrizations are computed.
