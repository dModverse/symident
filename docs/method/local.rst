Local analysis
==============

The local analysis determines the directions in the coordinates that leave the output unchanged. The
rank and the kernel of the observability-identifiability matrix (OIM) are computed at generic
coordinates, and the kernel consists of the non-identifiable directions. The matrix is evaluated
over finite fields :math:`\mathbb{F}_p`. The number of Lie derivatives is certified as sufficient if
the rank attains a proven upper bound.

.. _oim:

Lie derivatives and the observability-identifiability matrix
------------------------------------------------------------

.. index:: Lie derivatives

The *Lie derivatives* of the output are

.. math::
   :label: eq-lie

   L_F^0 h = h, \qquad L_F^{k+1} h = F\big(L_F^k h\big).

For analytic models, the Lie derivatives at :math:`t_0` determine the output. In a neighborhood of
:math:`t_0`, the output is given by the Lie series

.. math::
   :label: eq-lie-series

   g(t; \theta) = \sum_{k \ge 0} \frac{(t - t_0)^k}{k!}\, L_F^k h\big(z_0(\theta)\big),

.. index:: Lie order

and elsewhere by the analytic continuation of this series. Equal Lie derivatives at :math:`t_0`
therefore imply equal outputs :cite:p:`Pohjanpalo1978`. The Lie derivatives up to the *Lie order*
:math:`N` are differentiated with respect to :math:`\theta`,

.. index::
   single: Ψ_N (output coefficients up to order N)
   single: OIM (observability-identifiability matrix)

.. math::
   :label: eq-oim

   \Psi_N(\theta) = \big(h, L_F^1 h, \dots, L_F^N h\big)\big(z_0(\theta)\big), \qquad
   \mathrm{OIM}_N(\theta) = \frac{\partial \Psi_N}{\partial \theta},

.. index:: observability-identifiability matrix

where :math:`\mathrm{OIM}_N` denotes the *observability-identifiability matrix* (OIM)
:cite:p:`Villaverde2016`. The *rows of order* :math:`k` are the gradients :math:`\partial_\theta\,
L_F^k h_i(z_0(\theta))`, :math:`i = 1, \dots, n_y`.

The kernel of the OIM corresponds to the generators of Lie symmetries:

- A generator leaves :math:`\Psi_N` unchanged, so the value of the generator lies in
  :math:`\ker \mathrm{OIM}_N(\theta)` for every :math:`N`.
- Conversely, suppose that the rank of :math:`\mathrm{OIM}_N` is maximal over all orders and all
  :math:`\theta`, which is satisfied for sufficiently large :math:`N` and generic :math:`\theta`.
  Every vector of the kernel is then the value of a generator. Since the kernels have constant
  dimension there, any kernel vector extends to a smooth vector field with values in the kernels.
  Along the flow of this field, every Lie derivative is constant, and by Equation
  :eq:`eq-lie-series` the output is constant as well.

The *non-identifiable directions* are therefore the vectors of the kernel. The model is locally
structurally identifiable if :math:`\mathrm{OIM}_N` has rank :math:`d` for some :math:`N`.

For the example of Equation :eq:`eq-example`, the first Lie derivatives are

.. math::

   L_F^0 h = s B, \qquad L_F^1 h = s\,(k_1 A - k_2 B), \qquad
   L_F^2 h = s\,\big(k_2^2 B - k_1 (k_1 + k_2) A\big),

evaluated at :math:`(A, B) = (A_0, B_0)`. The maximal rank of :math:`\mathrm{OIM}_N` is four, and
the kernel is then spanned by the value of the generator of the scaling (:doc:`../method`).

.. _finite-fields:

Ranks over finite fields
------------------------

.. index:: modular engine

The matrix :math:`\mathrm{OIM}_N` is evaluated exactly over :math:`\mathbb{F}_p` by a compiled
*modular engine*. The Lie derivatives are computed as power series in time truncated at order
:math:`N`, and the derivatives with respect to :math:`\theta` are computed with dual numbers
:cite:p:`Sedoglavic2002`.

The rank at a single point is at most the generic rank. At a random point, it is smaller only with
small probability :cite:p:`Schwartz1980,Zippel1979`. The rank is computed at the base point for each
engine prime, and the largest value is retained. This value is then verified at points uniform
modulo the verification prime.

.. _sufficient-lie-order:

Number of Lie derivatives
-------------------------

.. index:: ceiling

The Lie order is increased until the rank attains a proven upper bound, the *ceiling*
:cite:p:`HermannKrener1977`. A constant rank over several consecutive orders is not a sufficient
criterion. At a special start, such as an initial value fixed to a number, a steady state or the
state after a dose, the rank can still increase at a higher order. The rank and the ceiling both
refer to the derivatives with respect to the extended state :math:`z`.

**Ceiling.** Let :math:`D_k` denote the matrix of the gradients :math:`\partial_z L_F^j h_i`,
:math:`j \le k`, :math:`i \le n_y`. By the chain rule, :math:`\mathrm{OIM}_k(\theta) =
D_k\big(z_0(\theta)\big)\, \partial_\theta z_0(\theta)`. Let :math:`S` be an irreducible variety of
points :math:`z` that is invariant under :math:`F`.

**Lemma.** If :math:`\operatorname{rank} D_{k+1} = \operatorname{rank} D_k` at a generic point of
:math:`S` for one :math:`k`, then the rank at a generic point of :math:`S` remains the same for
every higher order.

The ceiling :math:`\rho_S` is defined as this final rank at a generic point of :math:`S`.

**Proposition.** Let :math:`S` contain the start :math:`z_0(\theta)` of every
:math:`\theta \in \Theta`. If at one start :math:`z_0(\theta^\ast)` the rank of :math:`D_N` equals
:math:`\rho_S`, then :math:`\ker \mathrm{OIM}_k(\theta) = \ker \mathrm{OIM}_N(\theta)` for all
:math:`k \ge N`, both at :math:`\theta^\ast` and at generic :math:`\theta`.

Certification of the order at one start is therefore sufficient. The verification of closed forms
uses the same order at random coordinate values.

.. index:: resting point, Krylov sequence

**Resting points.** A *resting point* :math:`z_*` is a point with :math:`f(z_*) = 0`. In an
autonomous model, :math:`t` is omitted from :math:`z`, so that :math:`F(z_*) = 0`. The rows then
form a *Krylov sequence*, in which each row is the product of the previous row and a fixed matrix,

.. math::
   :label: eq-krylov

   \partial_z L_F^{k+1} h(z_*) = \partial_z L_F^k h(z_*)\; \partial_z F(z_*),

so the rank at the resting point itself is final after one order without change.

**The set** :math:`S`. Without ``equilibrate``, the set of all starts is enlarged until it is
invariant. The starts are translated by a subspace :math:`U` of the states and, if the model depends
explicitly on time, in time, :math:`S = \{z_0(\theta) + (b, 0, s) : \theta \in \Theta,\ b \in U,\ s
\in \mathbb{R}\}`. The subspace :math:`U` is the smallest one for which :math:`F` lies in :math:`U
\times \{0\} \times \mathbb{R}` on :math:`S`. It is constructed iteratively by adjoining the state
components of :math:`F` at random points of :math:`S`. This construction covers starts at rest,
states that remain zero, fixed initial values, and linear relations between the states that are
preserved by the dynamics.

With ``equilibrate``, :math:`S` is the resting variety of the condition (:ref:`steady-states`). In
both cases, the rank at the start is computed at the base point.

**Continued conditions.** For some conditions with ``equilibrate``, the resting state at the base
point is known only as a power series, continued from another resting point (:ref:`steady-states`).
The rank is then computed at a different resting point, which is *drawn forward*: random values are
assigned to states and parameters, and the balances are solved for the turnover rates and, if
several balances share rates, for some of the states. Such points are generic on one irreducible
component of the resting variety, the closure of the points where the balances are regular in these
unknowns.

The continued condition lies on this component if the balances are regular in the same unknowns
along the continuation. This condition is tested by a rank over :math:`\mathbb{F}_p((\varepsilon))`,
which can only be reduced by the truncation of the series. If the test fails, the order is not
certified. No error bound is available for the forward draw, as reported in
``info["order_bound_why"]``.

**Conditions and events.** The order is determined separately for every condition. An event that
replaces a state by a value determined by the coordinates removes this state from :math:`U`. An
event that multiplies a state or depends on the states adds it. The proposition extends to the power
series of :ref:`conditions-events`. If the degrees are bounded, :math:`U` and :math:`\rho_S` are
computed at points uniform modulo the verification prime, with the error bound of
:ref:`order-bound`. Otherwise, they are computed at points modulo the first engine prime.

.. index:: plateau, saturation guard

**Ceiling not reached.** The rank at the start can remain below :math:`\rho_S`, for example if the
start lies on the level set of a nonlinear conserved quantity. The computation then terminates after
a *plateau*, three orders without change of rank (``SYMIDENT_LIEPLATEAU``), and the Lie order is
reported as not proven sufficient. Whenever no order is proven sufficient, a *saturation guard*
(``verify=True``) recomputes the rank at higher Lie orders (``SYMIDENT_VERIFY_MARGIN``) and at two
further gap orders. If the rank increases with the Lie order, the detection is repeated. If it still
increases, the rank is a lower bound, and ``info["verification"]`` specifies where it increases. A
reduction then issues a warning, or is refused with ``allow_checked=False``.

Two further criteria establish the order without the ceiling:

- An exact symmetry (:ref:`scalings`, :ref:`proofs-over-q`) lies in the kernel at every order. If
  the rank and the number of independent exact symmetries sum to :math:`d`, the rank is proven for
  all orders.
- ``engine="symbolic"`` confirms the order by an exact rank computation over the rational functions.

.. _order-bound:

Error probability of the order
------------------------------

The result includes an upper bound on the probability that a certified order is incorrect. The
random choices are the verification prime :math:`p`, drawn per detection from the seed of the
detection, and points uniform modulo :math:`p`, each from a separate seed.

The error bounds are based on the Schwartz-Zippel lemma :cite:p:`Schwartz1980,Zippel1979`. The bound
for a large projection (:ref:`exact-count`) also uses the number of primes in an interval
:cite:p:`Rosser1962`.

**Lemma.** Let :math:`A` be a finite subset of a field. A nonzero polynomial of degree :math:`D` in
:math:`m` variables over the field vanishes at a point drawn uniformly from :math:`A^m` with
probability at most :math:`D / |A|`.

The lemma is applied over :math:`\mathbb{F}_p` to a polynomial over :math:`\mathbb{Q}` reduced
modulo :math:`p`. The reduced polynomial is nonzero unless :math:`p` divides a denominator or every
coefficient, which is the case for a finite set of primes only. The bounds are valid for a prime
outside this set and do not include the probability of drawing a prime from it.

A certified Lie or gap order can be incorrect only if a polynomial vanishes at one of the random
points of :ref:`sufficient-lie-order` or :ref:`conditions-events`. The degree of this polynomial is
the degree of the rational system that the modular engine evaluates, multiplied by the degree
:math:`\deg z_0` of the start. On a resting variety, it is also multiplied by the Bezout number of
the balances, Equation :eq:`eq-rest-bound`. Each probability is multiplied by the number of points
drawn until one was accepted. The sum is reported as ``info["order_bound"]``. If no bound is
available, ``info["order_bound_why"]`` states the reason.

.. _non-rational:

Non-rational terms
------------------

The modular engine requires rational functions. Elementary functions are therefore recast into
rational form :cite:p:`Savageau1987`, starting with the innermost one. A term :math:`\nu =
\varphi(\psi)` with :math:`\psi` rational in the states becomes a new state with the right-hand side
:math:`\frac{\mathrm{d}\varphi}{\mathrm{d}\psi}\, \sum_j \partial_{x_j} \psi \, f_j`. The factor
:math:`\frac{\mathrm{d}\varphi}{\mathrm{d}\psi}` is rational in :math:`\nu` and :math:`\psi` for

.. math::

   \varphi(\psi) = \psi^\alpha:\ \ \frac{\alpha\, \nu}{\psi}, \qquad
   \exp(\psi):\ \ \nu, \qquad \log(\psi):\ \ \frac{1}{\psi}, \qquad
   \arctan(\psi):\ \ \frac{1}{1 + \psi^2}, \qquad \operatorname{artanh}(\psi):\ \ \frac{1}{1 -
   \psi^2},

.. index:: free power

and likewise for :math:`\operatorname{arccot}` and :math:`\operatorname{arcoth}`. For the other
inverse functions, the factor contains a square root, which is recast in turn. Trigonometric
functions are expressed by :math:`\tan(\psi/2)`.

A *free power* :math:`b^\mu` has a parameter :math:`\mu` as exponent. It becomes a state :math:`B =
b^\mu` with a second state :math:`L_b = \log b`. The parameter :math:`\mu` then enters through
:math:`\partial B / \partial \mu = B L_b`. Some nested functions, such as :math:`\sin(\exp x)`, are
not supported and are refused.

.. index:: leaf

**Initial values of the new states.** A new state starts at :math:`\varphi(\psi)` of the initial
state. If this value depends on the coordinates and :math:`\varphi` is transcendental, the value is
treated as a separate input of the engine, a *leaf*. The leaf is drawn independently of the argument
and related to it by the relation rows :math:`\mathrm{d}\nu = \varphi'(\psi)\, \mathrm{d}\psi`. This
draw is generic, since the graph of a transcendental function lies in no proper variety. If several
transcendental constants occur, such as :math:`e` and :math:`\pi`, their algebraic independence is
also required. This independence follows from Schanuel's conjecture and is not proven. The treatment
of an algebraic :math:`\varphi`, a root or rational power, is exact.

Rank and kernel are computed at generic points, where every argument is nonzero. The detection
therefore requires no assumption on the sign of the arguments. If the declared signs do not imply
that an argument is positive on :math:`\Theta`, the argument is listed in ``info["limits"]``.

**Terms of resting states.** With ``equilibrate``, a transcendental term :math:`\varphi(\psi(x,
\theta))` also occurs in the balances. It is represented there by a leaf :math:`W` as well, related
to states and coordinates by :math:`\mathrm{d}W = \frac{\mathrm{d}\varphi}{\mathrm{d}\psi}\,
\mathrm{d}\psi`. The resting states are solved for the drawn values of the leaves.

The drawn points then satisfy the balances, but not the relation between :math:`W` and :math:`\psi`.
Let :math:`M = \{(\theta, x, W) : f(x, \theta, W) = 0,\ W = \varphi(\psi(x, \theta))\}` be the
resting set and :math:`A` the component of :math:`\{f(x, \theta, W) = 0\}` on which the drawn points
lie. Rank and kernel are rational, so their generic values on :math:`A` are those on :math:`M` if
:math:`M` is Zariski dense in :math:`A`. This property holds under two conditions:

1. The resting values of the states inside the arguments vary independently of the coordinates
   inside the arguments. This yields a parametrization of :math:`M` by free values that is algebraic
   in these values and the terms.
2. No nontrivial integer combination of the arguments is constant. The recast ensures this.

The density then follows from the exponential case of the Kolchin-Ostrowski theorem
:cite:p:`Kolchin1968,Ostrowski1946`:

**Lemma.** Exponentials :math:`e^{\psi_1}, \dots, e^{\psi_n}` of rational functions
:math:`\psi_i \in \mathbb{C}(z)` are algebraically independent over :math:`\mathbb{C}(z)` if and
only if no nontrivial integer combination :math:`\sum_i n_i \psi_i` is constant.

Similarly, logarithms of rational functions are algebraically independent if no nontrivial product
of integer powers of these functions is constant. The function :math:`\tan(\psi/2)` is rational in
:math:`e^{i\psi}`. Ax's theorem :cite:p:`Ax1971` generalizes the lemma.

The first condition is checked at the base point. If it is violated, an ``InputError`` is raised
that names the states. The resting states inside transcendental terms are listed in
``info["settings"]["rest_leaves"]``.

.. _singular-starts:

Outputs not analytic at the start
---------------------------------

The Lie series of Equation :eq:`eq-lie-series` requires an output that is analytic at the start. Two
types of terms are not analytic there, although the output is analytic for :math:`t > t_0`:

- a quotient whose numerator and denominator both vanish at the start,
- a free power :math:`x^\alpha` of a state that starts at 0.

In both cases, the output admits an expansion at :math:`t_0 = 0` whose coefficients are rational in
:math:`\theta`. These coefficients replace the Lie derivatives.

**Quotients at 0/0.** Let the observable depend on the states through a quotient :math:`N/D` whose
denominator vanishes at :math:`z_0`. Here, :math:`N` and :math:`D` are power series in time along
the solution, and :math:`D_v` denotes the coefficient of order :math:`v` of :math:`D`. Let :math:`v`
be the smallest order with :math:`D_v(\theta) \not \equiv 0`. Then

.. math::
   :label: eq-laurent

   \frac{N}{D} = t^{-v}\, \frac{N}{D_v + D_{v+1} t + \dots},

a Laurent series whose coefficients are rational in :math:`\theta` where :math:`D_v(\theta) \ne 0`.
The rows of the matrix are the gradients of these coefficients. The argument of :ref:`oim` remains
valid, since it requires only that the coefficients determine the output near the start. A model
whose output itself has a pole at the start is refused.

The upper bound of :ref:`sufficient-lie-order` also applies to these outputs. Let
:math:`u(t) = \partial_{z_0} g(t)`, a Laurent series.

**Lemma.** Let :math:`U_\infty` be the span of the coefficients of :math:`u`. Then
:math:`\dim U_\infty \le \rho_S`.

The coefficients of :math:`u` up to order :math:`N` include those of negative order. If they attain
rank :math:`\rho_S` at the start, they span :math:`U_\infty`, and the order is proven sufficient.
``info["order_bound"]`` does not include the event that a leading coefficient vanishes at the base
point.

**Free powers of a state at 0.** Let a state :math:`x` start at 0 in every condition and enter
through powers :math:`x^{c_0 + c\alpha}`, with integers :math:`c_0 \ge 0`, :math:`c > 0` and a
coordinate :math:`\alpha > 0`. Let :math:`c_x t^k`, :math:`k \ge 1`, :math:`c_x \ne 0`, be the
leading term of :math:`x` with the powers set to 0. It is required that this term is also the
leading term of :math:`x` with the powers included. If the powers of :math:`x` are the only ones,
this requirement is satisfied for every :math:`\alpha > 1 - 1/k`, and thus for every :math:`\alpha >
0` if :math:`k = 1`. With the formal variable :math:`S = t^{-k} (c_x t^k)^\alpha`,

.. math::
   :label: eq-start-power

   x^\alpha = t^k S\, Q, \qquad Q = \Big(\frac{x}{c_x t^k}\Big)^{\alpha},

.. index:: layer

where :math:`Q` is a power series in :math:`t` and :math:`S` with constant term 1. Every state and
output is then a power series in :math:`t` and :math:`S`. The coefficient :math:`d_{n,m}` of
:math:`t^n S^m`, with *index* :math:`n` and *layer* :math:`m`, corresponds to the term
:math:`c_x^{m\alpha}\, t^{n - km + km\alpha}` of the output. Differentiation in time multiplies
:math:`d_{n,m}` by the exponent :math:`\lambda_{n,m} = n + km(\alpha - 1)`, which is positive for
every term except the constant one. The coefficients :math:`d_{n,m}` are therefore rational in
:math:`\theta`, and the series converges for small :math:`t > 0`.

**Lemma.** For distinct real numbers :math:`q_j`, the functions :math:`t^{q_j}` and
:math:`t^{q_j} \log t` are linearly independent over :math:`\mathbb{R}` on every interval
:math:`(0, \varepsilon)`, also as terms of convergent sums whose exponents have no accumulation
point.

For :math:`\alpha \notin \mathbb{Q}`, distinct :math:`(n, m)` yield distinct exponents. With several
powers, this holds if the exponents are distinct coordinates. Two powers of states at 0 with the
same exponent are refused. The gradient of the output is

.. math::

   \partial_\theta g = \sum_{n,m} c_x^{m\alpha} \Big(\partial_\theta d_{n,m}
   + m\, d_{n,m} \big(\alpha\, \partial_\theta c_x / c_x + \log c_x\, \partial_\theta \alpha\big)
   + km\, d_{n,m} \log t\; \partial_\theta \alpha\Big)\, t^{n - km + km\alpha},

and by the lemma the rows are :math:`\partial_\theta d_{n,m} + m\, d_{n,m}\, \alpha\,
\partial_\theta c_x / c_x`, rational in :math:`\theta`, and one row :math:`\partial_\theta \alpha`.
This one row also accounts for the transcendental term :math:`\log c_x\, \partial_\theta \alpha`.

The upper bound of :ref:`sufficient-lie-order` does not apply to such powers. A displacement of the
start from :math:`x = 0` changes the type of the expansion, so that no start attains the ceiling.
The computation terminates after the plateau and the saturation guard. The Lie order is reported as
not proven sufficient, and ``info["limits"]`` names the power, unless the rank is proven by full
rank or by exact directions that fill the kernel. In combination with such powers, events,
``equilibrate`` and a state that starts at 0 in one condition only are refused.
