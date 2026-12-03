Global analysis
===============

.. index:: discrete symmetry

Local identifiability leaves finitely many coordinate values with the output of a generic one.
A *discrete symmetry* is a map :math:`\sigma` with :math:`\Psi_N(\sigma(\theta)) =
\Psi_N(\theta)` and :math:`\sigma(\theta) \ne \theta`, which no generator shows. It matters
for estimation only where :math:`\sigma(\theta) \in \Theta`: :math:`\theta \mapsto -\theta`
of a positive coordinate that enters as :math:`\theta^2` is no symmetry of the model on
:math:`\Theta`. Counts over the algebraic closure, as in :cite:p:`Hong2020,ReyBarreiro2023`,
include such values; the global analysis (``detect(mode="global")``,
:meth:`~symident.Symmetries.discrete`) counts in :math:`\Theta` as well.

The global analysis sets up the fiber of a generic point as a polynomial system
(:ref:`fiber`, :ref:`fiber-features`, :ref:`rational-form`), counts the points modulo a prime and
reconstructs the maps between them (:ref:`maps`), and certifies the count, exactly by the field of
the output coefficients (:ref:`exact-count`), with an error bound over :math:`\mathbb{Q}`
(:ref:`verified-count`, :ref:`several-experiments`), or not (:ref:`certificates`). Where the fiber
is too large to count, the stage tower (:ref:`stage-tower`) shows one coordinate after another to
take one value on the fiber. Points proposed numerically and certified by interval arithmetic
(:ref:`monodromy`) propose maps only.

.. list-table::
   :header-rows: 1
   :widths: 24 46 16

   * - route
     - applies where
     - level
   * - :ref:`exact-count`
     - the field fixed by the exact maps is shown inside the field of the output coefficients
     - ``exact``
   * - :ref:`verified-count`
     - msolve counts the fiber over :math:`\mathbb{Q}`; no events or switches, rational starts
     - ``verified``
   * - :ref:`several-experiments`
     - one condition with free starts and no rational first integral
     - ``verified``
   * - :ref:`stage-tower`
     - the fiber is too large to count; units are segments without switches
     - ``verified``, with a premise after an event
   * - count modulo a prime
     - the routes above end at a work limit
     - ``checked``

.. _fiber:

The fiber
---------

.. index:: fiber

A model with directions is reduced first (:func:`~symident.reduce`); the reduced model is
locally identifiable, so the *fiber* :math:`\Psi_N^{-1}(\Psi_N(\theta^\ast))` is finite. It is
the solution set of the polynomial system that equates the Taylor coefficients of the
observables up to order :math:`N` with their values at :math:`\theta^\ast`, away from zeros of
coordinates and denominators. As in SIAN :cite:p:`Hong2020`, the derivatives of the states at the
start are unknowns of the system, tied by the Taylor coefficients of :math:`D(x)\,\dot x = N(x)`
and :math:`E(x)\, g = M(x)`. msolve :cite:p:`Berthomieu2021` counts the points over the algebraic
closure of :math:`\mathbb{F}_p`; the count is the number of distinct values of a random linear form
in the coordinates, so points that differ only in the derivatives of the states, or that are
multiple, count once. It bounds the size of the fiber of the model, and more equations can only
lower it. The calls of msolve of one count share a work limit on their F4 rounds. The orders rise
until the count is the same at two successive steps or equals the orbit of the proven maps, which
no higher order changes.

The system splits into blocks without a shared variable, whose counts multiply. A block may be
counted in *stages*: with :math:`P_A` the equations that read only the variables :math:`A`, the count
is the sum over the points of :math:`P_A` of the counts of the rest. This holds for every
:math:`A`; the block triangular form of :cite:p:`Dulmage1958` proposes one.

.. _fiber-features:

Conditions, events, resting states and switches
-----------------------------------------------

The conditions are stacked as in the local analysis: each has separate derivatives, the
coordinates are shared. After an event the gaps are :math:`\varepsilon\, \Delta t_i^0` as in
:ref:`conditions-events`, and every coefficient after the event is a power series in
:math:`\varepsilon`, kept up to the gap order. Under ``equilibrate`` the start of a condition is
the rational solution of the balances over :math:`\mathbb{Q}(\theta)`; balances of degree one in
the resting states are solved by elimination over that field. Where the balances have no such
solution, the resting values :math:`R` become coordinates and as many coordinates :math:`p` that
enter the balances linearly, with a coefficient matrix invertible at a random point, are solved
from them, the same for every condition (``info["discrete"]["rest_exchange"]``). The map
:math:`\theta \mapsto (\theta \setminus p, R)` is injective, so a count of one in this chart is
one for the model; another count and the maps stay in the chart, and the result is ``open``.
A start that holds the square root :math:`w = \sqrt{P(\theta)}` of one polynomial of the
coordinates is handled in the same way: the start :math:`R` of one state that depends on
:math:`w` becomes a coordinate, and a coordinate :math:`p` of degree one in the factor of
:math:`(a - R c)^2 - P\, (R d - b)^2` that the start satisfies, with :math:`R = (a + b w)/(c + d w)`
and :math:`a, b, c, d` polynomials of the coordinates, is solved from it; the other starts are
rational in the chart. A switch on the clock alone, :math:`A` before the time :math:`\tau` and
:math:`B` from it on, with
:math:`\tau` a number or a coordinate declared positive, is :math:`A + (B - A)\, s` with a state
:math:`s`, :math:`\dot s = 0`, :math:`s(0) = 0`, that an event at :math:`\tau` sets to one; the
model is then one with events. With
switches (:ref:`switching`), each allowed regime enters as a copy whose start is free on a
switching surface :math:`\gamma_j = 0`, an equation of the fiber. A map is ``exact`` with a map of
the states in every regime that takes each surface to itself, :math:`\gamma_j(\varphi(x),
\sigma(\theta)) = c\, \gamma_j(x, \theta)` with :math:`c` free of the states and positive on
:math:`\Theta`. A switch on the parameters alone is not handled. A map reconstructed from the fiber
is checked on coefficients of higher order; a map that fails shows a fiber too large at that
order, and the orders rise.

.. _rational-form:

Rational form of the fiber
--------------------------

The fiber needs a model rational in the states and coordinates. Rewrites that are bijective on
the real values in question keep the fiber: a coordinate that enters only through :math:`b^{c\theta}`
or :math:`e^{c/\theta}` with rational :math:`c` is replaced by that power, an observable
:math:`h` with rational :math:`e^{c h}` by :math:`e^{c h}`, an odd power :math:`r^{p/q}` by
:math:`r`, a factor :math:`e^{a t}` by a state :math:`E` with :math:`\dot E = a E`, :math:`E(0) =
1`, and a positive state read only through :math:`\log x` and powers by :math:`L = \log x`. Maps
are reported in the original coordinates. ``info["discrete"]["rewrites"]`` lists the rewrites.

**Relaxed model.** A term :math:`\varphi(\psi)` of the states that remains, :math:`\varphi` an
exponential, a logarithm or a power :math:`b^\mu` with non-integer exponent and :math:`\psi`
rational, becomes :math:`W \nu` (:math:`W + \nu` for the logarithm), innermost first, with a new
state :math:`\nu` and a new coordinate :math:`W = \varphi(\psi_0)`, :math:`\psi_0` the value at the
start, one row per kind of term:

.. math::

   \begin{array}{lllll}
   \text{term} & W & \nu & \dot\nu & \nu(0) \\[2pt]
   e^{\psi} & e^{\psi_0} & e^{\psi - \psi_0} & \nu\, \dot\psi & 1 \\[2pt]
   b^{\mu} & b_0^{\mu} & (b / b_0)^{\mu} & \mu\, \nu\, \dot b / b & 1 \\[2pt]
   \log \psi & \log \psi_0 & \log(\psi / \psi_0) & \dot\psi / \psi & 0
   \end{array}

.. index:: relaxed model

A term of the coordinates alone becomes a new coordinate :math:`P`, and a coordinate that no
equation reads afterwards is dropped where one :math:`P` determines it on the positive reals. The
*relaxed model* is rational in :math:`\tilde\theta = (\theta, W, P)`, and the output of the model
is the relaxed output on the graph :math:`\Gamma` of :math:`\theta \mapsto \omega(\theta)`, the
starts of the new coordinates. ``info["discrete"]["relaxed"]`` lists the terms, the starts and the
dropped coordinates.

*Proposition.* Suppose (a) every direction of the relaxed model that moves a :math:`W` is exact, a
scaling or a shift of the :math:`W` it moves by constants, and moves no coordinate read by a start
:math:`\omega`, with an invertible matrix of the weights and shifts on the :math:`W` these
directions move, (b) no direction moves a coordinate read by the start of a :math:`W` that no
scaling moves, and (c) these starts are algebraically independent over :math:`\mathbb{Q}(\theta)`.
Then at a generic point the fiber of the model has at most :math:`k` connected components,
:math:`k` the count of the relaxed model modulo the continuous directions, and exactly :math:`k`
where :math:`k = 1` or where the exact maps of the relaxed model that fix every :math:`W` and every
coordinate read by a start have an orbit of :math:`k` points.

The conclusion holds as well with (a) and (b) replaced by (d): the exact directions that move a
:math:`W` or a coordinate read by a start commute, and each changes every
:math:`c_W = \log W - \log \omega_W(\theta)` (:math:`W - \omega_W(\theta)` for a logarithm) at a
rate that these directions do not move. Then :math:`c` is affine in the parameters of the directions
on every orbit, and an orbit meets :math:`\Gamma` in an affine image, connected; a single point
where the rates have full rank.

For the points in :math:`\Theta`, (a) and (b) can also be replaced by (e): these directions are
scalings and shifts that commute, and for :math:`r` of the :math:`c_W`, :math:`r` the number of
directions, with signs, the matrix of the rates :math:`X_i(c_W)` has principal minors of one sign
wherever the coordinates they read are positive, shown by the signs of the coefficients. Then
:math:`t \mapsto c(g_t q)` is injective on the parameters that keep the orbit in :math:`\Theta`
:cite:p:`GaleNikaido1965`, and an orbit meets :math:`\Gamma` in :math:`\Theta` in one point at most;
the count of the relaxed model bounds the points of the fiber in :math:`\Theta`.

For exponentials alone, (c) holds where the Jacobian of the exponents :math:`\psi_0` in the
coordinates has full rank, by the lemma of Kolchin and Ostrowski in :ref:`non-rational`, and for
logarithms alone likewise with :math:`\mathrm{d} \log \psi_0`. (c) also holds where every new state
has a coordinate that no other new state reads, in the exponent :math:`\psi_0`, in the argument of
the logarithm, or in the exponent :math:`\mu` of :math:`b_0^{\mu}` and not in :math:`b_0`, with a
start that depends on it. Otherwise (c) is a premise in ``certificate["premises"]`` (kind
``"independent_starts"``), and the count holds at the stated level where the premise holds. Where
none of (a) and (b), (d) or (e) holds, ``certificate["relaxed_why"]`` names the direction, the count
is not reported, and the certificate is ``open``.

**Free powers of a state at 0.** A power :math:`x^{c_0 + c\alpha}` of a state that starts at 0,
with a positive coordinate :math:`\alpha`, has no start to relax. With :math:`k` and :math:`c_x` as
in :ref:`singular-starts`, :math:`x^\alpha = Z N`, :math:`Z = c_x^\alpha` and :math:`N = (x /
c_x)^\alpha` a series in :math:`t` and :math:`t^{k\alpha}` with coefficients polynomial in
:math:`\alpha`. :math:`Z` cancels, is absorbed by a scaling of the new coordinates, or becomes a new
coordinate under the proposition above.

Where :math:`c_x` and the coefficient of least exponent of the terms of an observable that read
:math:`N` have one sign on the domain, every point of the domain with the output of a generic
point has the same :math:`\alpha`.

Where one sign is not shown, the condition is a premise (kind ``"start_power"``). The fiber then
holds the equation :math:`\bar\alpha = \alpha` for the value :math:`\bar\alpha` of :math:`\alpha` at
the points of the fiber, and the exact count is not taken
(``info["discrete"]["start_powers"]``).

.. index:: resting chart

**Resting states inside a term.** Under ``equilibrate`` a resting value inside a transcendental
term solves a transcendental balance. Such resting values :math:`R_H` become coordinates of a
*resting chart*, with the terms at rest as leaves :math:`W` and the other resting states and one
coordinate :math:`p_h` per state of :math:`H` solved from the balances where these are linear:

.. math::

   (\theta \setminus p,\ R_H) \mapsto \big(\theta,\ x^\ast\big), \qquad
   p = p(\theta \setminus p, R_H, W), \quad x^\ast_H = R_H, \quad x^\ast_N = x^\ast_N(\theta, R_H, W).

The chart is a bijection onto the points of the resting set where the coefficients do not vanish,
so the fiber in the chart is the fiber of the model; it is relaxed as above, and (c) follows from
the rank of the exponents. The counts in the domain do not hold the declared sign of :math:`p`
(``info["limits"]``).

.. index:: relative degree

**Unknown inputs.** An unknown input enters the fiber through the jets at the start, unknowns that
are no coordinates (:ref:`inputs`); points that differ only in the jets count once. An observable
of *relative degree* :math:`r` in the input :math:`w`, the least order whose Lie derivative reads a
jet of :math:`w`, has

.. math::

   L^{r + m} h = \partial_w (L^r h)\, w^{(m)} + (\text{terms in } w, \dots, w^{(m - 1)}),
   \qquad \partial_w L^r h \ne 0,

so the Taylor coefficient of order :math:`n` reads exactly the jets up to :math:`n - r`, and higher
jets are set to zero without changing the coordinates of the fiber. A map :math:`\sigma` is
``exact`` where a map :math:`\psi(x, \theta, w)` of the input
values, with :math:`\varphi` reading no input, satisfies

.. math::

   F(\varphi(x), \sigma(\theta), \psi) = D\varphi(x)\, F(x, \theta, w), \qquad
   h(\varphi(x), \sigma(\theta), \psi) = h(x, \theta, w), \qquad
   \varphi(x_0(\theta)) = x_0(\sigma(\theta))

over :math:`\mathbb{Q}(x, \theta, w)`; then :math:`(\varphi(x(t)), \psi(x(t), \theta, w(t)))`
solves the model at :math:`\sigma(\theta)` with the same output. The model has one condition, no
events, switches or ``equilibrate``.

.. _maps:

Maps between the points of the fiber
------------------------------------

*Permutations* of the coordinates are tested first: a permutation that keeps every Taylor
coefficient maps each coordinate onto one with the same set of coefficients that depend on it, which
limits the candidates.

Where the other points of the fiber are rational functions :math:`\sigma_j(\theta)`, they are
reconstructed without matching points across samples: for a coordinate :math:`\theta_i`, the
polynomial :math:`\prod_j (Z - \sigma_{j,i}(\theta))` is invariant under permutations of the
points, so the coefficients are rational in :math:`\theta`, interpolated from the rational
univariate representation of msolve, and a linear factor over :math:`\mathbb{Q}(\theta)` is a
rational :math:`\sigma_{j,i}`. A map is ``checked`` when the coefficients agree at random rational
points, and ``exact`` with a map :math:`\varphi` of the states such that

.. math::

   F(\varphi(x), \sigma(\theta)) = D\varphi(x)\, F(x, \theta), \qquad
   h(\varphi(x), \sigma(\theta)) = h(x, \theta), \qquad
   \varphi(x_0(\theta)) = x_0(\sigma(\theta))

over :math:`\mathbb{Q}(x, \theta)`, with :math:`\varphi_{\text{after}}(E(x, \theta)) =
E(\varphi_{\text{before}}(x), \sigma(\theta))` at each event. Candidates for :math:`\varphi` are
read from the initial values, from the observables and from affine maps on the states that
:math:`\sigma` reaches; the identities decide.

The ``exact`` maps generate a group :math:`G`; at a generic point the orbit is :math:`|G|` points
of the fiber. When :math:`|G|` equals the count, the count is final (``count_final``).
``complete`` is ``"exact"`` where the fiber is proven to be the orbit (:ref:`exact-count`),
``"verified"`` where a count over :math:`\mathbb{Q}` equals the orbit with the probability
``count_bound`` of more points, else ``"checked"``: the count modulo the prime at a random point,
which stands for the count over :math:`\mathbb{C}` at a generic point without an error bound
(``count_bound_why``).

.. index:: fundamental domain

A map with a positivity certificate for each image coordinate preserves :math:`\Theta`; a map
with an image coordinate negative on :math:`\Theta` never meets it; otherwise the conditions on
:math:`\theta` are listed. Where the fiber is the orbit and every element of :math:`G` either
preserves :math:`\Theta` or never meets it, ``count_domain`` is the exact number of points in
:math:`\Theta`. Keeping in each orbit the point least in the first coordinate a map moves gives a
*fundamental domain*, a set of inequalities such as :math:`k_{01} < k_{12}`. Otherwise msolve
isolates the real points at sample points; the number of points in :math:`\Theta` is constant only
between the hypersurfaces on which two points meet or a point crosses the boundary of
:math:`\Theta`, so it is reported per point and never taken as a global verdict.

.. _exact-count:

The exact count
---------------

.. index::
   single: F (field of the output coefficients)
   single: T (fiber at a generic point)
   single: G (group of the exact maps)

Let :math:`L = \mathbb{Q}(\theta)`, :math:`G` the group of the ``exact`` maps acting on :math:`L`
by :math:`\sigma(f) = f \circ \sigma`, and :math:`c` the Taylor coefficients of the observables at
the start of each condition, with the known inputs at the values drawn for them. Let :math:`T` be
the fiber at a generic point :math:`\theta` for these inputs, the values :math:`\sigma` over
:math:`\overline{L}` with the output of :math:`\theta`.

*Theorem.* Let :math:`F = \mathbb{Q}(c)` and :math:`\alpha \in L` with :math:`P_\alpha(Z) =
\prod_{\sigma \in G} (Z - \sigma(\alpha)) \in F[Z]` and :math:`L = F(\alpha)`. Then :math:`T` is the
orbit of :math:`\theta` under :math:`G`, of :math:`|G|` points.

The test has no random step: random points only propose candidates, each checked exactly.
Membership in :math:`F` is proven as a tower: :math:`f = A(w)/B(w)` lies in :math:`F` when
:math:`w` are output coefficients or functions already shown in :math:`F`, by the identity
:math:`A(w(\theta))\, \mathrm{den}_f(\theta) = \mathrm{num}_f(\theta)\, B(w(\theta))` with
:math:`B(w(\theta)) \ne 0`, checked as polynomials in :math:`\theta`. The functions shown in
:math:`F` are:

- .. index:: projection

  *Coefficients of input-output relations.* A vector :math:`\lambda(\theta)` with :math:`\sum_j
  \lambda_j \phi_j(g, u) = 0` along every trajectory, :math:`\phi_j` monomials in the derivatives
  of the observables and the known inputs, lies in the kernel of the matrix :math:`M(c)` of the
  Taylor coefficients of the :math:`\phi_j`. The relation is checked exactly as a polynomial
  identity in states, inputs and coordinates. Where the rank of :math:`M` at one point is :math:`r
  - s` and :math:`s` such vectors are proven, they are the basis of the kernel over
  :math:`\mathbb{Q}(\theta)`, and the entries lie in :math:`F` by Cramer's rule.
- *Coefficients of projections.* The *projection* of an observable :math:`g_i` is the polynomial
  relation of :math:`g_i^{(h_i)}` with the algebraically independent derivatives of all observables
  below their orders :math:`h_r`, the generator of the ideal of these relations :cite:p:`Dong2023`.
  :cite:p:`Dong2023` computes projections by resultants over :math:`\mathbb{Q}(\theta)`; here the
  support is proposed by kernels at random points modulo a prime, bounded by counts of points on the
  Newton polytope, and the coefficients are interpolated as rational functions, sparse after
  :cite:p:`BenOr1988`. Every proposing step can only make the search fail; the identity check
  decides, and the coefficients lie in :math:`F` as in the item before.
- *Coefficients of relations by elimination.* The states are eliminated as in
  :cite:p:`Hong2020`, one at a time by resultants over :math:`\mathbb{Z}[\theta]`. Of the
  irreducible factors of each polynomial of this process, the product of those that vanish at three
  random trajectory points vanishes along every trajectory, without a random step. A remaining
  equation of degree one in a removed state gives the start of that state in :math:`F`.

  .. index:: output saturation

  *Output saturation.* Let :math:`u` be a known input with a generic recorded course, and let
  every start of a state be a separate coordinate that no right-hand side and no observable
  reads. Where a derivative :math:`g_i^{(j)}` is a polynomial in the derivatives of :math:`u`, the
  coefficients :math:`b_m(x, \theta)` of the polynomial lie in the field of the outputs and the
  inputs. Those that raise the rank of the Jacobian in the states join the observables of the
  elimination.
- the coordinates that :math:`G` fixes, the coefficients of :math:`P_\alpha` and traces over
  :math:`G`, each shown as a rational function of the functions before.

:math:`\alpha` is a moved coordinate with :math:`|G|` distinct images, or a combination of a few.
:math:`L = F(\alpha)` is shown coordinate by coordinate, each as a rational function of functions in
:math:`F`, of :math:`\alpha` and of the coordinates shown before, the start of a state also by a
relation of degree one in that start along every trajectory. The search ends at the work limits
``search_entries``, ``msolve_work`` and ``elimination_terms``; past a limit the certificate names
what was not reached. Constants of the model that are no coordinates are known symbols
:math:`\kappa`: :math:`\mathbb{Q}` is replaced by :math:`\mathbb{Q}(\kappa)`, and the theorem holds
for generic values of the constants. ``info["discrete"]["certificate"]["exact"]`` lists the
functions, the relations and :math:`\alpha`.

**Pinned count.** Where the search stops before :math:`L = F(\alpha)` is shown, the functions
:math:`f_1, \dots, f_m` proven to lie in :math:`F` are counted instead. Every point of :math:`T`
has the values :math:`f_i(\theta)`, so :math:`T` lies in the fiber of :math:`\theta \mapsto
(f(\theta), c_0(\theta), \dots, c_N(\theta))`, at orders lower than those of the outputs alone.
:math:`|G|` divides :math:`|T|` (*The orbit* in :ref:`several-experiments`), so a count :math:`k`
over :math:`\mathbb{Q}` with :math:`|G| \le k < 2|G|` gives :math:`|T| = |G|`, with the bound of
:ref:`verified-count`. ``certificate["pinned"]`` lists the functions, the orders, the counts and
the bound.

**Coefficients of a large projection, verified.** Where the elimination gives no relation, a few
coefficients of a projection join the :math:`f_i` with an error bound. The rank of the Taylor
coefficients of the monomials of the support at a random point leaves at most one relation, five
trials modulo random primes verify that it exists, and each interpolated coefficient passes every
trial. The bound of the count is that over :math:`\mathbb{Q}`
(``count_bound_q``) plus the probabilities of the trials per function counted (``relation_bound``).

.. _verified-count:

The verified count
------------------

Where the exact count is not found, the count is taken again over :math:`\mathbb{Q}`, by the
rational parametrization of msolve, at an integer point :math:`\theta^\ast` uniform in
:math:`\{1, \dots, 2^b\}^n`. A count :math:`k` there bounds the fiber:

.. math::
   :label: eq-count-bound

   \Pr\big[|T| > k\big] \le \frac{(N_u + 2D)\, D}{2^b},

with :math:`N_u` the number of unknowns and :math:`D` the Bezout number below; :math:`b \ge 64` is
chosen so that the bound is at most :math:`10^{-6}` (``count_bits``, ``bezout``). The bound holds
for a model without events and switches, with every start a coordinate, a number, a rational
function of the coordinates or a jet of an unknown input, at orders no lower than those of the
rank criterion; otherwise the count is ``checked`` (:ref:`certificates`), and
``count_bound_why`` names the reason. msolve is taken to be correct.

*The system.* The unknowns :math:`u` are the coordinates, the derivatives of the states at the
start and the variable :math:`w` of the saturation :math:`w\, s(u) = 1`, :math:`s` the product of
the coordinates and the denominators at the start. In a condition without events, a product of
three or more states enters through product jets: the Taylor coefficients of the product of two
of the factors, of that product and the next factor, and so on, each an unknown with one equation
per order. Cleared over one denominator, the equations
:math:`F_1, \dots, F_s \in \mathbb{Q}[\theta, u]` define :math:`V` of degree at most :math:`D =
\prod_i \deg F_i` by the Bezout inequality :cite:p:`Heintz1983`.

A block counted in stages (:ref:`fiber`) adds exact counts over rational points and gives the
same bound.

*A smaller variety.* The bound holds as well for the variety in :math:`(\theta, x, w)` cut out by
:math:`n` output equations whose gradients in :math:`x` are independent at a random point and by
the saturation, with :math:`\tilde D = (1 + \deg \tilde s) \prod_i \deg(\mathrm{num}_i\,
\mathrm{den}_i)` and :math:`n + 1` unknowns; the smaller of the two bounds is used.

*Pins.* A function :math:`f = a/b` proven to lie in :math:`F` takes the same value at every point
of :math:`T`, so the equation :math:`a(x)\, b(\theta) - b(x)\, a(\theta)` removes points outside
:math:`T` only, and the bound holds with it.

*Unknown inputs.* The jets :math:`v` that the output coefficients read are drawn with
:math:`\theta^\ast`, and :math:`\theta` is replaced by :math:`(\theta, \hat v)`. The bound needs the
Jacobian of the output coefficients in :math:`(x, v)` of full column rank, checked at a random
point. Equation :eq:`eq-count-bound` keeps the same form; the smaller variety is not used.

.. _stage-tower:

The stage tower
---------------

.. index:: stage tower, pin, claim

Where no candidate map exists and neither the exact count nor a count at low orders gives the orbit,
the coordinates are shown one at a time to take one value on the fiber. A coordinate
:math:`\theta_i` is *pinned* when it lies in the field :math:`F` of the output coefficients.

*Stages.* The units are the segments of the conditions. At a random point modulo :math:`p` and an
order :math:`N` rising from 1, the system of one unit is taken with the coordinates pinned so far as
numbers. The kernel of the Jacobian of this system at the point names the unknowns it determines,
and the other directions of the kernel are cut at random rational values :math:`\rho` of
coordinates. msolve solves the part of the block triangular form that holds the determined unknowns;
a coordinate with one value on all points, the value of the point, is *claimed*, with the original
equations the claim rests on. The order rises where no unit gives a claim.

*Theorem (pin by descent).* Let :math:`S` be the solutions of the system of a claim at a generic
:math:`\theta`, away from the saturation, over the algebraic closure. If :math:`S` is finite and not
empty and :math:`x_i` has one value :math:`w` on :math:`S`, then :math:`w \in F`; with :math:`w =
\theta_i`, :math:`\theta_i` is pinned.

*Theorem (verified pin).* The list of claims is fixed before an integer point :math:`\theta^\ast`,
uniform in :math:`\{1, \dots, 2^b\}^n`, is drawn. A claim is accepted where the system of the
equations of the claim at :math:`\theta^\ast`, with the pins of the claims before it, has no pole,
finitely many points, at least one, and :math:`x_i = \theta^\ast_i` on all of them. A false claim is
accepted with probability at most

.. math::
   :label: eq-stage-bound

   \varepsilon = \frac{\max\big(D_1,\ (m + \deg \tilde s + 2 \delta_x)\, \delta\big)}{2^b},

with :math:`m` the open unknowns of the system, the jets it reads without the equation of the jet
among them, :math:`\delta` and :math:`\delta_x` the products of the :math:`m` largest degrees of the
rows, in all variables and in the unknowns alone, from the recursion of the degrees with these jets
as unknowns of degree one, :math:`\tilde s` the saturation, and :math:`D_1` the Bezout number of the
system with the saturation. A start :math:`N/D` with :math:`D` not constant has :math:`D` in the
saturation :math:`s`; with :math:`q` the largest degree of the numerators of the starts and
:math:`L` the product of their distinct denominators, :math:`\deg \tilde s \le \deg s\,
(\max(1, q) + \deg L)`.

The probability that an accepted list holds a false claim is at most the sum of the
:math:`\varepsilon`, and :math:`b` makes the sum at most :math:`10^{-6}` (``count_bits``,
``count_bound``). With every coordinate accepted, the fiber at a generic point is the point, at
level ``verified``; ``info["discrete"]["tower"]`` reports the stages.

*Events.* The Taylor coefficients at the start of a condition are invariants of the output whatever
follows; those after an event are where the event time is a number or pinned. An event time
:math:`\tau`, a coordinate read nowhere else in the condition, is pinned without a random step where
an output coefficient at the start differs between the states and right-hand sides before and after
the event: every point of the fiber then has the same :math:`\tau` (``tower["jumps"]``). A start
after an event is known where the state stays at a known value on the segment before (the right-hand
sides of a set of such states vanish at these values whatever the other states do) or the event sets
it from known values. The other starts are new coordinates of the unit, drawn with
:math:`\theta^\ast`; a claim that rests on them holds at a generic start, and the result holds under
the premise (kind ``"generic_event_state"``) that the states at the event are such a start for the
stages that read them.

A unit with switches, a free power of a state at 0 or unknown inputs is left out. The stages end at
the work caps ``tower_stages``, the number of stages, and ``tower_work``, the work of F4 of all
calls of msolve of the stages together; ``limits`` names the cap reached.

.. _several-experiments:

Several experiments
-------------------

The fiber of one experiment needs Taylor coefficients up to an order near the number of
coordinates over the number of observables, and the degrees grow with the order. :math:`K`
experiments that share :math:`\theta` and have starts :math:`x_0^1, \dots, x_0^K` of their own
need lower orders :cite:p:`OvchinnikovPogudinThompson2023,Ovchinnikov2022`. Let :math:`T_K` be the
fiber of the :math:`K` experiments and :math:`\pi` the projection onto :math:`(\bar\theta,
\bar x_0^1)`; always :math:`\pi(T_K) \subseteq T(\theta, x_0^1)`. The route takes a model with one
condition, no events, switches or clock in the equations, and every start a free coordinate.

*Proposition 1.* If :math:`\dot x = f(x, \theta, u)` at a constant input :math:`u` has no
nonconstant rational first integral over :math:`\mathbb{Q}(\theta, u)`, then :math:`\pi(T_K) =
T(\theta, x_0^1)` at a generic point.

The premise is needed: the twisted oscillator of :cite:p:`OvchinnikovPogudinThompson2023`
(Example 2.7) has a first integral and a second point for one experiment only. Under linear
conservation laws :math:`C(\theta) f = 0` the premise is taken on the level sets, and the
experiments start on the level set of the first.

*The premise at one point.* A point outside the parameters with a rational first integral puts a
generic point outside them, and an equilibrium whose eigenvalues on the level set are linearly
independent over :math:`\mathbb{Q}` has no rational first integral nearby
:cite:p:`CongLlibreZhang2011`. symident draws an equilibrium over a number field and shows this
independence where the Galois group of the characteristic polynomial of each diagonal block acts
2-transitively on the roots, the splitting fields of the blocks are pairwise distinct and the
traces of the blocks are linearly independent; the Galois groups are read from Frobenius elements
at primes of degree one. Where the test cannot decide, it refuses with the reason.
``info["discrete"]["experiments"]["first_integrals"]`` holds the point, the equilibrium and the
primes.

*The count.* Equation :eq:`eq-count-bound` holds for the stacked model with the projection:
:math:`\lambda` separates the projections of the points of :math:`V_0`, so the solutions
at the random point have at least :math:`|\pi(T_K)|` distinct projections, which by Proposition 1
bounds :math:`|T|`.

*The orbit.* An element of :math:`G` that fixes a point of :math:`T` fixes a point with
algebraically independent coordinates and is the identity. So :math:`T` is a union of orbits of
:math:`|G|` points, :math:`|G|` divides :math:`|T|`, and a count below :math:`2|G|` proves
:math:`|T| = |G|`: ``count_final``, ``complete: "verified"`` with ``count_bound`` where the count
over :math:`\mathbb{Q}` is below :math:`2|G|`, else ``"checked"``. The certificate adds the absence
of a rational first integral and the divisibility to ``proven``; ``experiments`` of
:meth:`~symident.Symmetries.discrete` selects the route.

.. _monodromy:

Monodromy and certified points
------------------------------

Where the exact maps have an orbit smaller than the count, points of the fiber are proposed
numerically at a random rational point :math:`\theta^\ast`. :math:`n` coefficients :math:`c_I` with
independent gradients form a square system :math:`c_I(x) = w`; :math:`\mathbb{C}^n` is irreducible,
so the monodromy group acts transitively on the fiber of :math:`c_I` over a value off the branch
locus :cite:p:`Duff2019`, and tracking the known points around random loops in :math:`w` finds the
others. A point is kept where every coefficient up to the order of the count agrees
(``info["discrete"]["monodromy"]``).

The Krawczyk test in rectangle arithmetic rounded outward
:cite:p:`Krawczyk1969,Moore1977,Rump2010` proves the points as simple zeros of the square system
(``certified``). A point of the fiber needs every
coefficient equal, an overdetermined identity that no enclosure shows, so the certified boxes are no
lower bound of the count; the lower bound is the orbit of the exact maps. A map read from a point
is ``exact`` only once the identities of :ref:`maps` hold over :math:`\mathbb{Q}(i)(x, \theta)`.

.. _certificates:

Certificates
------------

``info["discrete"]["certificate"]`` states what the count rests on, and ``complete`` sums it up:

``"exact"``
   the field fixed by the exact maps lies in the field of the output coefficients
   (:ref:`exact-count`), so the fiber at a generic point is the orbit of the exact maps; no random
   step enters.
``"verified"``
   a count over :math:`\mathbb{Q}` at a random integer point equals the orbit, directly
   (:ref:`verified-count`) or for several experiments (:ref:`several-experiments`), or the stage
   tower pins every coordinate (:ref:`stage-tower`), with the probability ``count_bound`` that the
   fiber at a generic point has more points.
``"checked"``
   the count modulo the prime at a random point stands for the count over :math:`\mathbb{C}` at a
   generic point, without an error bound; ``count_bound_why`` names the reason no bound applies.
``"no"``
   the count exceeds the orbit of the exact maps: further points exist at the sample point, and
   the maps between them are not proven.
``"open"``
   no count or no orbit was reached; ``limits`` names the work limits that stopped the analysis.

.. index:: premise

The level is that of the count. A count that rests on a property of the model which the analysis
does not show lists it under ``premises``, each with ``kind`` and ``text``: ``"independent_starts"``
(the starts of the new states of the relaxed model are algebraically independent,
:ref:`fiber`), ``"start_power"`` (a sign of a free power of a state at 0) and
``"generic_event_state"`` (the states at an event are a generic start for the stages after it,
:ref:`stage-tower`). Where the premises hold, the count holds at the stated level.

``count_final`` is true where the exact maps account for every point of the count. Each map has a
``level``: ``exact`` with a map of the states (:ref:`maps`), ``checked`` where the coefficients
agree at random points. ``preserves_domain`` and ``domain_conditions`` say whether the map keeps
:math:`\Theta`, and ``count_domain`` gives the number of points of the fiber in
:math:`\Theta` where it is exact. The rewritten model and the result in it are listed under
``rewrites``, ``relaxed``, ``rest_exchange`` and ``start_powers``.
