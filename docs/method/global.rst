Global analysis
===============

.. index:: discrete symmetry

A locally identifiable model can admit several, finitely many, coordinate values with the same
output. The global analysis (``detect(mode="global")``, :meth:`~symident.Symmetries.discrete`)
determines the number of values that share the output of a generic one and searches for the maps
between them. If this number is one, the model is globally identifiable at a generic point.
Otherwise an estimate can have counterparts that describe the data equally well, and the maps
determine them.

A *discrete symmetry* is a map :math:`\sigma` with :math:`\Psi_N(\sigma(\theta)) = \Psi_N(\theta)`
and :math:`\sigma(\theta) \ne \theta`. It is not represented by any generator. For parameter
estimation it is relevant only where :math:`\sigma(\theta) \in \Theta`: a map that sends a positive
coordinate to a negative value is no symmetry of the model on :math:`\Theta`. Counts over the
algebraic closure, as in :cite:p:`Hong2020,ReyBarreiro2023`, include the values outside
:math:`\Theta`. The global analysis additionally counts the values in :math:`\Theta`.

The analysis consists of three parts:

1. The set of values with the output of a generic point, the *fiber*, is expressed as the solution
   set of a polynomial system (:ref:`fiber`, :ref:`fiber-features`, :ref:`rational-form`).
2. The solutions are counted modulo a prime, and the maps between them are reconstructed
   (:ref:`maps`). Points computed numerically and certified by interval arithmetic
   (:ref:`monodromy`) serve only to propose further maps.
3. The count is certified. The certificate is either an exact proof by the field of the output
   coefficients (:ref:`exact-count`) or a count over :math:`\mathbb{Q}` with an error bound
   (:ref:`verified-count`, :ref:`several-experiments`). Where the fiber is too large to count, the
   stage tower (:ref:`stage-tower`) establishes for one coordinate after another that it takes a
   single value on the fiber.

The *level* of the count states the extent to which it is established (:ref:`certificates`). The
table lists the routes to a count, the scope of each route and the level attained.

.. list-table::
   :header-rows: 1
   :widths: 24 46 16

   * - route
     - applies where
     - level
   * - :ref:`exact-count`
     - the field fixed by the exact maps is proven to lie in the field of the output coefficients
     - ``exact``
   * - :ref:`verified-count`
     - msolve counts the fiber over :math:`\mathbb{Q}`; no events or switches, rational starts
     - ``verified``
   * - :ref:`several-experiments`
     - one condition with free starts and no rational first integral
     - ``verified``
   * - :ref:`stage-tower`
     - the fiber is too large to count; units are segments and copies of regimes
     - ``verified``, with a premise after an event or a switch
   * - :ref:`observer-forms`
     - units that are all linear, or one unit by the cascade
     - ``verified``, with a premise after an event; ``checked`` where no bound applies
   * - count modulo a prime
     - the routes above yield no result
     - ``checked``

.. _fiber:

The fiber
---------

.. index:: fiber

The fiber is described by the equations that every coordinate value with the output of a random
point :math:`\theta^\ast` satisfies. The number of solutions of these equations bounds the number of
values with the same output.

A model with non-identifiable directions is reduced first (:func:`~symident.reduce`). The reduced
model is locally identifiable, so the *fiber* :math:`\Psi_N^{-1}(\Psi_N(\theta^\ast))` is finite. It
is the solution set of a polynomial system that equates the Taylor coefficients of the observables
up to order :math:`N` with their values at :math:`\theta^\ast`. Points where a coordinate or a
denominator is zero are excluded. As in SIAN :cite:p:`Hong2020`, the derivatives of the states at
the start are unknowns of the system, related by the Taylor coefficients of :math:`D(x)\,\dot x =
N(x)` and :math:`E(x)\, g = M(x)`.

**Count.** The points over the algebraic closure of :math:`\mathbb{F}_p` are counted by msolve
:cite:p:`Berthomieu2021`. The count is the number of distinct values of a random linear form in the
coordinates. Points that differ only in the derivatives of the states therefore count once, and so
do multiple points. The count bounds the size of the fiber of the model, and additional equations
can only lower it.

**Work caps.** Every stage of the analysis is bounded by caps on counted work, not on time, so that
the result does not depend on the machine. The work of one call of msolve is bounded by

- ``msolve_work``, the work of the F4 rounds, the steps of the Gröbner basis computation, taken as
  the number of columns of each matrix times the number of selected pairs and basis elements (1e10),
- ``msolve_pairs``, the number of critical pairs formed (2e7),
- ``msolve_primes``, the number of primes of a computation over :math:`\mathbb{Q}` (1e4),
- ``msolve_unknowns`` and ``msolve_terms``, the size of the system (400 and 1e5).

The calls of one count share twice ``msolve_work``, and all calls of the analysis except those of the
exact search share ``global_work`` (1e11). A system that has reached a cap is not computed again
with other random values. The short first count uses the smaller cap ``quick_work`` (1.5e9). The
Taylor series of the observables are bounded by ``series_products``, the number of products of terms
(1e10). The caps of the individual stages are stated in the following sections. ``res.status`` is 3 if
the number of solutions remains open because of a cap (:ref:`status`).

**Order.** The orders are increased until the count is the same at two successive steps, or until it
equals the size of the orbit of the proven maps (:ref:`maps`). In the second case no higher order
changes the count.

**Blocks and stages.** The system decomposes into blocks without a shared variable, and the counts
of the blocks multiply. A block may be counted in *stages*. Let :math:`P_A` be the equations that
involve only the variables :math:`A`. The system :math:`P_A` is solved, each solution is inserted
into the remaining equations, and the resulting counts are summed. The sum is the count of the block
for every :math:`A` where the coordinates determine the other unknowns; otherwise it is an upper
bound. The block triangular form of :cite:p:`Dulmage1958` proposes one such :math:`A`.

.. _fiber-features:

Conditions, events, resting states and switches
-----------------------------------------------

Several conditions, events, a start at rest and switches modify the equations of the fiber. This
section specifies each contribution and the cases in which the result refers to a rewritten model.

**Conditions.** The conditions are stacked as in the local analysis. The derivatives are separate
for each condition, and the coordinates are shared.

**Events.** After an event the gaps are :math:`\varepsilon\, \Delta t_i^0` as in
:ref:`conditions-events`. Every coefficient after the event is a power series in
:math:`\varepsilon`, truncated at the gap order.

**Resting states.** Under ``equilibrate`` the start of a condition is the rational solution of the
balances over :math:`\mathbb{Q}(\theta)`. Balances of degree one in the resting states are solved by
elimination over that field. Where the balances have no rational solution, coordinates are
exchanged:

- The resting values :math:`R` become coordinates.
- An equal number of coordinates :math:`p` is solved from the balances. They enter the balances
  linearly, with a coefficient matrix that is invertible at a random point, and they are the same
  for every condition (``info["discrete"]["rest_exchange"]``).

The map :math:`\theta \mapsto (\theta \setminus p, R)` is injective, so a count of one in this
parametrization is a count of one for the model. Any other count, and the maps, refer to the new
parametrization, and the result is ``open`` or ``excess``.

**Square roots in a start.** A start that contains the square root :math:`w = \sqrt{P(\theta)}` of
one polynomial of the coordinates is treated analogously. The start :math:`R` of one state that
depends on :math:`w` becomes a coordinate. With polynomials :math:`a, b, c, d` of the coordinates
and :math:`R = (a + b w)/(c + d w)`, the start satisfies one factor of :math:`(a - R c)^2 - P\,
(R d - b)^2`. A coordinate :math:`p` of degree one in this factor is solved from it. The other
starts are rational in the new parametrization.

**Switches in time.** A switch on the clock alone takes the value :math:`A` before the time
:math:`\tau` and :math:`B` from then on, where :math:`\tau` is a number or a coordinate declared
positive. It becomes :math:`A + (B - A)\, s` with a new state :math:`s`, :math:`\dot s = 0`,
:math:`s(0) = 0`, that an event at :math:`\tau` sets to one. The model then has events.

**Switches on the states.** With switches (:ref:`switching`), each allowed regime enters as a copy
of the model. The start of the copy is free on a switching surface :math:`\gamma_j = 0`, which is an
equation of the fiber. A map is ``exact`` when every regime has a map of the states that maps each
surface to itself, :math:`\gamma_j(\varphi(x), \sigma(\theta)) = c\, \gamma_j(x, \theta)` with
:math:`c` free of the states and positive on :math:`\Theta`. A switch on the parameters alone is not
supported.

.. _rational-form:

Rational form of the fiber
--------------------------

The fiber is the solution set of a polynomial system only for a model that is rational in the states
and coordinates. Exponentials, logarithms and non-integer powers are therefore rewritten before the
count. Some of the rewrites preserve the fiber. The others lead to a larger, *relaxed* model, whose
count is transferred to the original model by the proposition below. If the conditions of the
proposition on the directions of the relaxed model are not satisfied, the certificate is ``open``.

Rewrites that are bijective on the real values in question preserve the fiber:

- A coordinate that enters only through :math:`b^{c\theta}` or :math:`e^{c/\theta}` with rational
  :math:`c` is replaced by that power.
- An observable :math:`h` with rational :math:`e^{c h}` is replaced by :math:`e^{c h}`.
- An observable that is an odd power :math:`r^{p/q}` is replaced by :math:`r`.
- A factor :math:`e^{a t}` becomes a state :math:`E` with :math:`\dot E = a E`, :math:`E(0) = 1`.
- A positive state :math:`x` is replaced by :math:`L = \log x` when it occurs only through
  :math:`\log x`, as a factor of :math:`\dot x` and as an observable :math:`x^k`, :math:`k \in
  \mathbb{Z}`.

Maps are reported in the original coordinates. ``info["discrete"]["rewrites"]`` lists the rewrites.

**Relaxed model.** Let :math:`\varphi(\psi)` be a remaining term of the states, with :math:`\varphi`
an exponential, a logarithm or a power :math:`b^\mu` with non-integer exponent, and :math:`\psi`
rational. The term is decomposed into the value :math:`W = \varphi(\psi_0)` at the start, a new
coordinate, and the change since the start, a new state :math:`\nu`. Here :math:`\psi_0` denotes the
value of :math:`\psi` at the start. The term becomes :math:`W \nu`, or :math:`W + \nu` for the
logarithm. Nested terms are treated from the innermost outwards. The decompositions are

.. math::

   \begin{array}{lllll}
   \text{term} & W & \nu & \dot\nu & \nu(0) \\[2pt]
   e^{\psi} & e^{\psi_0} & e^{\psi - \psi_0} & \nu\, \dot\psi & 1 \\[2pt]
   b^{\mu} & b_0^{\mu} & (b / b_0)^{\mu} & \mu\, \nu\, \dot b / b & 1 \\[2pt]
   \log \psi & \log \psi_0 & \log(\psi / \psi_0) & \dot\psi / \psi & 0
   \end{array}

.. index:: relaxed model

A term of the coordinates alone becomes a new coordinate :math:`P`. A coordinate that no longer
occurs in any equation is dropped where one :math:`P` determines it on the positive reals. The
*relaxed model* is rational in the coordinates :math:`\tilde\theta = (\theta, W, P)`. It disregards
that :math:`W` and :math:`P` are functions of :math:`\theta`. Let :math:`\omega(\theta)` denote
these functions, the *starts* of the new coordinates. The output of the model is the relaxed output
on the graph :math:`\Gamma` of :math:`\theta \mapsto \omega(\theta)`.
``info["discrete"]["relaxed"]`` lists the terms, the starts and the dropped coordinates.

The relaxed model can have continuous directions that are absent from the original model. The
proposition states when the count of the relaxed model is valid for the original model.

*Proposition.* Suppose that

- **(a)** every direction of the relaxed model that moves a :math:`W` is exact, scales the :math:`W`
  it moves or shifts them by constants, and moves no coordinate read by a start :math:`\omega`; the
  matrix of the weights and shifts on the :math:`W` that these directions move is invertible;
- **(b)** no direction moves a coordinate read by the start of a :math:`W` that no scaling moves;
- **(c)** these starts are algebraically independent over :math:`\mathbb{Q}(\theta)`.

Let :math:`k` be the count of the relaxed model modulo the continuous directions. Then at a generic
point the fiber of the model has at most :math:`k` connected components. It has exactly :math:`k`
where :math:`k = 1`, or where the exact maps of the relaxed model that fix every :math:`W` and every
coordinate read by a start have an orbit of :math:`k` points.

*Alternatives to (a) and (b).* Consider the directions that move a :math:`W` or a coordinate read by
a start, and for each :math:`W` the function :math:`c_W = \log W - \log \omega_W(\theta)`, or
:math:`W - \omega_W(\theta)` for a logarithm. It is zero on :math:`\Gamma`. Let :math:`c` be the
vector of the :math:`c_W`.

- **(d)** These directions are exact, commute, and are shifts and scalings with factors that they do
  not move, and each changes every :math:`c_W` at a rate that these directions do not move. The
  conclusion of the proposition then holds with (d) in place of (a) and (b). On every orbit
  :math:`c` is affine in the parameters of the directions, so an orbit meets :math:`\Gamma` in an
  affine image, which is connected, and in a single point where the rates have full rank.
- **(e)** These directions are scalings and shifts that commute. No positive coordinate, the
  :math:`W` of an exponential or a power included, is moved by two of the shifts, so the parameters
  that keep the orbit in :math:`\Theta` form a box. For :math:`r` of the :math:`c_W`, taken with
  signs, where :math:`r` is the number of directions, the matrix of the rates :math:`X_i(c_W)` has
  positive principal minors wherever the coordinates they read are positive, shown by the signs of
  the coefficients. Then :math:`t \mapsto c(g_t q)` is injective on the parameters that keep the
  orbit in :math:`\Theta` :cite:p:`GaleNikaido1965`, and an orbit meets :math:`\Gamma` in
  :math:`\Theta` in one point at most. Condition (e) replaces (a) and (b) for the points in
  :math:`\Theta` only: the count of the relaxed model bounds the points of the fiber in
  :math:`\Theta`.

*Positivity.* In (a), (d) and (e) every coordinate that a scaling moves is positive on
:math:`\Theta`, the new coordinates of exponentials and powers included, and the fiber is the fiber
in :math:`\Theta`. The continuous directions then have the same orbits in :math:`\Theta` over the
real and over the complex numbers. There is one exception: in (a), a coordinate of either sign may
be scaled where the weights of the coordinate are an integer combination of those of the :math:`W`.
A dropped coordinate that a start reads counts as moved by every direction that moves the :math:`P`
that determines it.

*Condition (c).* The independence of the starts is established in the following cases:

- All terms are exponentials, and the Jacobian of the exponents :math:`\psi_0` in the coordinates
  has full rank. Then (c) holds by the lemma of Kolchin and Ostrowski in :ref:`non-rational`.
- All terms are logarithms, and the same holds with :math:`\mathrm{d} \log \psi_0`.
- Every new state has a coordinate that occurs in no other new state and on which the start of the
  new state depends. This coordinate is in the exponent :math:`\psi_0`, in the argument of the
  logarithm, or in the exponent :math:`\mu` of :math:`b_0^{\mu}` and not in :math:`b_0`.

Otherwise (c) is a premise in ``certificate["premises"]`` (kind ``"independent_starts"``), and the
count is valid at the stated level where the premise holds. Where none of (a) and (b), (d) or (e) is
satisfied, the count is not reported and the certificate is ``open``. ``certificate["relaxed_why"]``
then names the direction.

**Free powers of a state at 0.** A power :math:`x^{c_0 + c\alpha}` of a state that starts at 0, with
a positive coordinate :math:`\alpha`, has no nonzero start that could become a new coordinate. With
:math:`k` and :math:`c_x` as in :ref:`singular-starts`, the power is factored as
:math:`x^\alpha = Z N` with

- :math:`Z = c_x^\alpha`, which cancels, is absorbed by a scaling of the new coordinates, or becomes
  a new coordinate under the proposition above;
- :math:`N = (x / c_x)^\alpha`, a series in :math:`t` and :math:`t^{k\alpha}` with coefficients
  polynomial in :math:`\alpha`.

The equations of the fiber include :math:`\bar\alpha = \alpha` for the value :math:`\bar\alpha` of
:math:`\alpha` at the points of the fiber. This equation is justified by the signs of two
quantities: :math:`c_x`, and the coefficient of least exponent of the terms of an observable that
contain :math:`N`. Where both have one sign on the domain, every point of the domain with the output
of a generic point has the same :math:`\alpha`. Where one of the signs is not established, the
condition is a premise (kind ``"start_power"``). In both cases the exact count is not applied
(``info["discrete"]["start_powers"]``).

.. index:: steady-state parametrization

**Resting states inside a term.** Under ``equilibrate``, a resting value inside a transcendental
term is the solution of a transcendental balance. Let :math:`H` be the states with such resting
values :math:`R_H`, and :math:`N` the other states. The model is then expressed in a *steady-state
parametrization*: the values :math:`R_H` become coordinates, the values of the terms at rest are the
new coordinates :math:`W`, and the other resting states and one coordinate :math:`p_h` per state of
:math:`H` are solved from the balances where these are linear,

.. math::

   (\theta \setminus p,\ R_H) \mapsto \big(\theta,\ x^\ast\big), \qquad
   p = p(\theta \setminus p, R_H, W), \quad x^\ast_H = R_H,
   \quad x^\ast_N = x^\ast_N(\theta, R_H, W).

The parametrization is a bijection onto the points of the resting set where the coefficients do not
vanish. The fiber in the parametrization is therefore the fiber of the model. It is relaxed as
above, and (c) follows from the rank of the exponents. The counts in the domain do not test the
declared sign of :math:`p` (``info["discrete"]["limits"]``).

.. index:: relative degree

**Unknown inputs.** An unknown input enters the fiber through the jets at the start. The jets are
unknowns but not coordinates (:ref:`inputs`), so points that differ only in the jets count once. The
*relative degree* :math:`r` of an observable in the input :math:`w` is the least order at which the
Lie derivative depends on a jet of :math:`w`. Then :math:`L^r h` depends on :math:`w` itself, and

.. math::

   L^{r + m} h = \partial_w (L^r h)\, w^{(m)} + (\text{terms in } w, \dots, w^{(m - 1)}),
   \qquad \partial_w L^r h \ne 0, \quad m \ge 1,

so the Taylor coefficient of order :math:`n` contains exactly the jets up to :math:`n - r`. Higher
jets are set to zero, which does not change the coordinates of the fiber.

A map :math:`\sigma` is ``exact`` where a map :math:`\varphi` of the states, which does not depend
on the input, and a map :math:`\psi(x, \theta, w)` of the input values satisfy

.. math::

   F(\varphi(x), \sigma(\theta), \psi) = D\varphi(x)\, F(x, \theta, w), \qquad
   h(\varphi(x), \sigma(\theta), \psi) = h(x, \theta, w), \qquad
   \varphi(x_0(\theta)) = x_0(\sigma(\theta))

over :math:`\mathbb{Q}(x, \theta, w)`. Then :math:`(\varphi(x(t)), \psi(x(t), \theta, w(t)))` solves
the model at :math:`\sigma(\theta)` with the same output. Models with unknown inputs are restricted
to one condition without events, switches or ``equilibrate``.

.. _maps:

Maps between the points of the fiber
------------------------------------

The discrete symmetries are the maps from a point to the other points of the fiber. A map is
``exact`` when it is proven to preserve the output, and ``checked`` when the output coefficients
agree at random points only. If the exact maps account for every point counted, the count is final.
The maps also determine which of the points lie in :math:`\Theta`.

**Permutations.** The first candidates are *permutations* of the coordinates. A permutation that
preserves every Taylor coefficient maps each coordinate to one on which the same set of coefficients
depends. This condition restricts the candidates.

**Rational maps.** The other points of the fiber can be rational functions :math:`\sigma_j(\theta)`
of the coordinates. Their reconstruction requires no matching of points across samples. For a
coordinate :math:`\theta_i`, the polynomial :math:`\prod_j (Z - \sigma_{j,i}(\theta))` is invariant
under permutations of the points, so the coefficients of the polynomial are rational in
:math:`\theta`. They are interpolated from the rational univariate representation computed by
msolve. A linear factor over :math:`\mathbb{Q}(\theta)` yields a rational :math:`\sigma_{j,i}`.

**Level of a map.** A map is ``checked`` when the coefficients agree at random rational points. It
is ``exact`` when there is a map :math:`\varphi` of the states such that

.. math::

   F(\varphi(x), \sigma(\theta)) = D\varphi(x)\, F(x, \theta), \qquad
   h(\varphi(x), \sigma(\theta)) = h(x, \theta), \qquad
   \varphi(x_0(\theta)) = x_0(\sigma(\theta))

over :math:`\mathbb{Q}(x, \theta)`, with :math:`\varphi_{\text{after}}(E(x, \theta)) =
E(\varphi_{\text{before}}(x), \sigma(\theta))` at each event. Candidates for :math:`\varphi` are
derived from the initial values, from the observables and from affine maps on the states that
:math:`\sigma` reaches; the identities decide.

A map reconstructed from the fiber is additionally tested on coefficients of higher order. If the
test fails, the fiber was too large at the order of the count, and the orders are increased.

**Orbit and count.** The ``exact`` maps generate a group :math:`G`. The images of a generic point
under :math:`G`, the orbit of the point, are :math:`|G|` points of the fiber. When :math:`|G|`
equals the count, the count is final (``count_final``). The key ``level`` states how the equality
of fiber and orbit is established:

- ``"exact"``: the fiber is proven to be the orbit (:ref:`exact-count`).
- ``"verified"``: a count over :math:`\mathbb{Q}` equals the orbit, with the probability
  ``count_bound`` of more points.
- ``"checked"``: the count modulo the prime at a random point stands for the count over
  :math:`\mathbb{C}` at a generic point, without an error bound (``count_bound_why``).

.. index:: fundamental domain

**Points in the parameter space.** A map with a positivity certificate for each image coordinate
preserves :math:`\Theta`. A map with an image coordinate negative on :math:`\Theta` has no image in
:math:`\Theta`. For every other map the conditions on :math:`\theta` are listed. Where the fiber is
the orbit and every element of :math:`G` either preserves :math:`\Theta` or has no image in it,
``count_domain`` is the exact number of points in :math:`\Theta`.

Otherwise msolve isolates the real points at sample points. The number of points in :math:`\Theta`
is constant only between the hypersurfaces on which two points coincide or a point crosses the
boundary of :math:`\Theta`. It is therefore reported per sample point and never as a global verdict.

A *fundamental domain* is a set of inequalities that retains in each orbit the point least in the
first coordinate a map moves, such as :math:`k_{01} < k_{12}` for a map that exchanges the two
rates. Where a map preserves :math:`\Theta` only under conditions, the retained point may lie
outside :math:`\Theta`. The inequalities can then exclude a point of :math:`\Theta` whose images all
lie outside.

.. _exact-count:

The exact count
---------------

.. index::
   single: F (field of the output coefficients)
   single: T (fiber at a generic point)
   single: G (group of the exact maps)

The exact count proves, without a random step, that the orbit of the exact maps is the entire fiber.
If no proof is obtained, the routes of the following sections apply. The proof is based on the fact
that the output determines the output coefficients and therefore every rational function of them. If
all functions invariant under the exact maps are such rational functions, two points with the same
output differ only by an exact map.

Let :math:`L = \mathbb{Q}(\theta)`, and let :math:`G` be the group of the ``exact`` maps acting on
:math:`L` by :math:`\sigma(f) = f \circ \sigma`. Let :math:`c` be the Taylor coefficients of the
observables at the start of each condition, with the known inputs at the values drawn for them. Let
:math:`T` be the fiber at a generic point :math:`\theta` for these inputs, the values :math:`\sigma`
over :math:`\overline{L}` with the output of :math:`\theta`.

*Theorem.* Let :math:`F = \mathbb{Q}(c)` and :math:`\alpha \in L` with :math:`P_\alpha(Z) =
\prod_{\sigma \in G} (Z - \sigma(\alpha)) \in F[Z]` and :math:`L = F(\alpha)`. Then :math:`T` is the
orbit of :math:`\theta` under :math:`G`, of :math:`|G|` points.

Functions in :math:`F` are therefore collected until the two hypotheses are established. Random
points only propose candidates, and each candidate is verified exactly. The proof is incremental:
:math:`f = A(w)/B(w)` lies in :math:`F` when :math:`w` are output coefficients or functions already
proven to lie in :math:`F`. The identity :math:`A(w(\theta))\, \mathrm{den}_f(\theta) =
\mathrm{num}_f(\theta)\, B(w(\theta))` with :math:`B(w(\theta)) \ne 0` is verified as an identity of
polynomials in :math:`\theta`. The following functions are proven to lie in :math:`F`:

- .. index:: projection

  *Coefficients of input-output relations.* An input-output relation is a vector
  :math:`\lambda(\theta)` with :math:`\sum_j \lambda_j \phi_j(g, u) = 0` along every trajectory,
  :math:`\phi_j` monomials in the derivatives of the observables and the known inputs. It lies in
  the kernel of the matrix :math:`M(c)` of the Taylor coefficients of the :math:`\phi_j`. The
  relation is verified exactly as a polynomial identity in states, inputs and coordinates. Let
  :math:`r` be the number of the :math:`\phi_j`. Where the rank of :math:`M` at one point is
  :math:`r - s` and :math:`s` independent such vectors are proven, they span the kernel over
  :math:`\mathbb{Q}(\theta)`. The entries of the basis in reduced echelon form then lie in :math:`F`
  by Cramer's rule.
- *Coefficients of projections.* The *projection* of an observable :math:`g_i` is the polynomial
  relation of :math:`g_i^{(h_i)}` with the algebraically independent derivatives of all observables
  below their orders :math:`h_r`, the generator of the ideal of these relations :cite:p:`Dong2023`.
  :cite:p:`Dong2023` computes projections by resultants over :math:`\mathbb{Q}(\theta)`. Here the
  support is proposed by kernels at random points modulo a prime, bounded by counts of points on the
  Newton polytope. The coefficients are interpolated as rational functions, sparse after
  :cite:p:`BenOr1988`. An error in a proposing step can only cause the search to fail; the identity
  check decides, and the coefficients lie in :math:`F` as in the previous item.
- *Coefficients of relations by elimination.* The states are eliminated one at a time by resultants,
  as in :cite:p:`Dong2023`, here over :math:`\mathbb{Z}[\theta]`. Each polynomial of this process is
  factored into irreducible factors. The product of the factors that vanish at three random
  trajectory points vanishes along every trajectory; this statement involves no random step. A
  remaining equation of degree one in an eliminated state yields the start of that state in
  :math:`F` where the coordinates in the coefficients lie in :math:`F`.

  .. index:: output saturation

  *Output saturation.* Let :math:`u` be a known input with a generic recorded course, and let every
  start of a state be a separate coordinate that occurs in no right-hand side and no observable.
  Where a derivative :math:`g_i^{(j)}` is polynomial in the derivatives of :math:`u`, the
  coefficients :math:`b_m(x, \theta)` lie in the field of the outputs and the inputs. Those that
  increase the rank of the Jacobian in the states extend the observables of the elimination.
- *Functions derived from these.* The coordinates that :math:`G` fixes, the coefficients of
  :math:`P_\alpha` and traces over :math:`G`, each expressed as a rational function of the preceding
  functions.

**The element** :math:`\alpha` is a moved coordinate with :math:`|G|` distinct images, or a
combination of a few. The equality :math:`L = F(\alpha)` is established coordinate by coordinate.
Each coordinate is expressed as a rational function of functions in :math:`F`, of :math:`\alpha` and
of the coordinates treated before. For the start of a state, a relation of degree one in that start
along every trajectory is an alternative.

**Limits and constants.** The search ends at the work limits ``search_entries``, the entries of the
matrices over :math:`\mathbb{F}_p` (2e9), ``search_work``, the products modulo :math:`p` in the Lie
derivatives (2e11), ``search_msolve_work``, the work of all calls of msolve of the search (2e10),
and ``elimination_terms`` and ``elimination_products``, the terms of a polynomial of the elimination
and the products of terms in one elimination (3e6 and 2e9). Past a limit, the certificate names what
was not reached. Constants of the
model that are not coordinates are known symbols :math:`\kappa`: :math:`\mathbb{Q}` is replaced by
:math:`\mathbb{Q}(\kappa)`, and the theorem holds for generic values of the constants.
``info["discrete"]["certificate"]["exact"]`` lists the functions, the relations and :math:`\alpha`.

**Pinned count.** The search can terminate before :math:`L = F(\alpha)` is established. The
functions :math:`f_1, \dots, f_m` proven to lie in :math:`F` up to that point are then added to the
equations of the fiber, and lower orders of the output coefficients suffice for a count. Every point
of :math:`T` has the values :math:`f_i(\theta)`, so :math:`T` lies in the fiber of :math:`\theta
\mapsto (f(\theta), c_0(\theta), \dots, c_N(\theta))`, at orders lower than those required for the
outputs alone. :math:`|G|` divides :math:`|T|` (*The orbit* in :ref:`several-experiments`). A count
:math:`k` over :math:`\mathbb{Q}` with :math:`|G| \le k < 2|G|` therefore implies :math:`|T| = |G|`,
with the bound of :ref:`verified-count`. ``certificate["pinned"]`` lists the functions, the orders,
the counts and the bound.

**Coefficients of a large projection, verified.** Where the elimination yields no relation, a few
coefficients of a projection are added to the :math:`f_i` with an error bound. The rank of the
Taylor coefficients of the monomials of the support at a random point admits at most one relation.
Five trials modulo random primes verify the existence of the relation, and each interpolated
coefficient passes every trial. The bound of the count is that over :math:`\mathbb{Q}`
(``count_bound_q``) plus the probabilities of the trials per function counted (``relation_bound``).

.. _verified-count:

The verified count
------------------

Where the exact count yields no proof, the certificate is based on a count over :math:`\mathbb{Q}`
instead of modulo a prime, at a random integer point. Under the conditions below, this count has an
error bound: the probability that the fiber at a generic point has more points than were counted.

The count is obtained from the rational parametrization computed by msolve at an integer point
:math:`\theta^\ast` uniform in :math:`\{1, \dots, 2^b\}^n`. Such a count :math:`k` bounds the fiber:

.. math::
   :label: eq-count-bound

   \Pr\big[|T| > k\big] \le \frac{(N_u + 2D)\, D}{2^b},

where :math:`N_u` is the number of unknowns and :math:`D` the Bezout number defined below. The
number of bits :math:`b \ge 64` is chosen so that the bound is at most :math:`10^{-6}`
(``count_bits``, ``bezout``). The bound is valid under three conditions:

- The model has neither events nor switches.
- Every start is a coordinate, a number, a rational function of the coordinates or a jet of an
  unknown input.
- The orders are no lower than those of the rank criterion, at which the rank of the output
  coefficients reaches the number of coordinates.

Otherwise the count is ``checked`` (:ref:`certificates`), and ``count_bound_why`` states the reason.
The correctness of msolve is assumed.

*The system.* The unknowns :math:`u` are the coordinates, the derivatives of the states at the start
and the variable :math:`w` of the saturation :math:`w\, s(u) = 1`, with :math:`s` the product of the
coordinates and the denominators at the start. In a condition without events, a product of three or
more states enters through product jets: the Taylor coefficients of the product of two of the
factors, of that product and the next factor, and so on. Each product jet is an unknown with one
equation per order. Cleared over one denominator, the equations
:math:`F_1, \dots, F_s \in \mathbb{Q}[\theta, u]` define :math:`V` of degree at most :math:`D =
\prod_i \deg F_i` by the Bezout inequality :cite:p:`Heintz1983`.

A block counted in stages (:ref:`fiber`) is a sum of exact counts over rational points and has the
same bound.

*A smaller variety.* The bound also holds for a variety in :math:`(\theta, x, w)`. It is defined by
:math:`n` output equations whose gradients in :math:`x` are independent at a random point, and by
the saturation. Here :math:`\tilde D = (1 + \deg \tilde s) \prod_i \deg(\mathrm{num}_i\,
\mathrm{den}_i)`, and the number of unknowns is :math:`n + 1`. The smaller of the two bounds is
used.

*Pins.* A function :math:`f = a/b` proven to lie in :math:`F` takes the same value at every point of
:math:`T`. The equation :math:`a(x)\, b(\theta) - b(x)\, a(\theta)` therefore removes only points
outside :math:`T`, and the bound remains valid with this equation.

*Unknown inputs.* The jets :math:`v` on which the output coefficients depend are drawn with
:math:`\theta^\ast`, and :math:`\theta` is replaced by :math:`(\theta, \hat v)`. The bound requires
full column rank of the Jacobian of the output coefficients in :math:`(x, v)`, checked at a random
point. Equation :eq:`eq-count-bound` retains the same form; the smaller variety is not used.

.. _stage-tower:

The stage tower
---------------

.. index:: stage tower, pin, claim

The stage tower applies where neither the exact count nor a count at low orders yields the orbit,
mostly because the system is too large for msolve, or where the count modulo the prime equals the
orbit and the count over :math:`\mathbb{Q}` has no bound. Instead of counting the fiber, it
establishes for one coordinate after another that the coordinate takes a single value on the fiber.
Each stage solves only a small system, formed from one segment of one condition. If this is
established for every coordinate, the fiber at a generic point is the point alone, and the model is
globally identifiable at the level ``verified``. With exact candidate maps, the coordinates are
replaced by the generators of the field that the maps fix, and the result is that the fiber is the
orbit.

A coordinate :math:`\theta_i` is *pinned* when it lies in the field :math:`F` of the output
coefficients. A pinned coordinate is determined by the output and enters later stages as a number.

*Stages.* The units of the tower are the segments of the conditions. The stages are evaluated at a
random point modulo :math:`p`, at an order :math:`N` that increases from 1:

1. The system of one unit is formed, with the coordinates pinned so far as numbers.
2. The kernel of the Jacobian of this system at the point identifies the unknowns that the system
   determines. The other directions of the kernel are cut: coordinates are set to random rational
   values :math:`\rho`.
3. The part of the block triangular form that contains the determined unknowns is solved by msolve.
4. A coordinate with a single value on all solutions, equal to the value at the point, is *claimed*.
   The claim is recorded with the original equations from which the solved system was formed.

The order is increased where no unit yields a claim.

*Theorem (pin by descent).* Let :math:`S` be the solutions of the system of a claim at a generic
:math:`\theta`, away from the saturation, over the algebraic closure. If :math:`S` is finite and not
empty and :math:`x_i` has one value :math:`w` on :math:`S`, then :math:`w \in F`; with :math:`w =
\theta_i`, :math:`\theta_i` is pinned.

The stages modulo :math:`p` only produce a list of claims. The list is then tested over
:math:`\mathbb{Q}`, and the next theorem states the error bound of this test.

*Theorem (verified pin).* The list of claims is fixed before an integer point :math:`\theta^\ast`,
uniform in :math:`\{1, \dots, 2^b\}^n`, is drawn. A claim is accepted where the system of the
equations of the claim at :math:`\theta^\ast`, with the pins of the claims before it, has no pole,
finitely many points, at least one, and :math:`x_i = \theta^\ast_i` on all of them. A false claim is
accepted with probability at most

.. math::
   :label: eq-stage-bound

   \varepsilon = \frac{\max\big(D_1,\ (m + \deg \tilde s + 2 \delta_x)\, \delta\big)}{2^b},

with

- :math:`m` the number of open unknowns of the system, among them the jets it reads without the
  equation of the jet;
- :math:`\delta` and :math:`\delta_x` the products of the :math:`m` largest degrees of the rows, in
  all variables and in the unknowns alone, from the recursion of the degrees with these jets as
  unknowns of degree one;
- :math:`\tilde s` the saturation, and :math:`D_1` the Bezout number of the system with the
  saturation.

A start :math:`N/D` with :math:`D` not constant has :math:`D` in the saturation :math:`s`. With
:math:`q` the largest degree of the numerators of the starts and :math:`L` the product of their
distinct denominators, :math:`\deg \tilde s \le \deg s\, (\max(1, q) + \deg L)`.

The probability that an accepted list contains a false claim is at most the sum of the
:math:`\varepsilon`, and :math:`b` is chosen so that the sum is at most :math:`10^{-6}`
(``count_bits``, ``count_bound``). With every coordinate accepted, the fiber at a generic point is
the point, at level ``verified``; ``info["discrete"]["certificate"]["tower"]`` reports the stages.

.. index:: field of the invariants

*Exact maps.* If the model has candidate maps and all are proven, the coordinates that the maps move
have several values on the fiber and cannot be pinned. The stages then pin functions invariant under
the maps. Let :math:`L^G` be the field fixed by the group :math:`G` of the exact maps. The stages
pin the coordinates :math:`G` fixes and the functions that generate :math:`L^G`; the coordinates
:math:`G` moves are neither pinned nor cut. With :math:`\alpha \in L` of :math:`|G|` distinct
images, :math:`L^G` is generated by

- the coordinates :math:`G` fixes,
- the coefficients of :math:`P_\alpha`,
- the traces :math:`\sum_{\sigma \in G} \sigma(\theta_i)\, \sigma(\alpha)^j`, :math:`j < |G|`, of
  the other moved coordinates (``tower["generators"]``).

A function :math:`g = \mathrm{num}/\mathrm{den}` is claimed where it has one value on the points of
the system, the value at the point. The theorems above hold for :math:`g` as for a coordinate. In
:eq:`eq-stage-bound` it contributes one additional unknown :math:`y` and the row
:math:`\mathrm{den}(x)\, y - \mathrm{num}(x)`. A pinned function enters later stages as the row
:math:`\mathrm{num}(x) - g(\theta)\, \mathrm{den}(x)`.

*Theorem.* :math:`F \subseteq L^G` and :math:`|T| = |G|\, [L^G : F]`. The fiber at a generic point
is the orbit if and only if a generating set of :math:`L^G` lies in :math:`F`.

With every generator and every fixed coordinate accepted, the fiber at a generic point is the orbit
of :math:`|G|` points, at level ``verified``. If a map is missing from :math:`G`, the group is too
small and a generator of :math:`L^G` lies outside :math:`F`. No stage claims this generator.

*Events.* The Taylor coefficients at the start of a condition are invariants of the output
irrespective of later events. The coefficients after an event are invariants where the event time is
a number or pinned. Let :math:`\tau` be the time of the first event of a condition, a coordinate
that occurs nowhere else in the condition. It is pinned without a random step where an output
coefficient at the start differs between the states and right-hand sides before and after the event:
every point of the fiber then has the same :math:`\tau` (``tower["jumps"]``).

The start of a state after an event is known in two cases:

- The state remains at a known value on the segment before. This is the case where the right-hand
  sides of a set of such states vanish at these values for arbitrary values of the other states.
- The event sets the state from known values.

The other starts are new coordinates of the unit, drawn with :math:`\theta^\ast`. A claim that uses
them is valid at a generic start. The result then has a premise (kind ``"generic_event_state"``):
the states at the event are such a start for the stages that depend on them.

*Switches.* The copy of a regime that starts on a switching surface :math:`\gamma_j = 0` is a unit.
One state in which the numerator of :math:`\gamma_j` is linear starts at the solution of
:math:`\gamma_j = 0`. The other free starts are new coordinates drawn with :math:`\theta^\ast`. A
claim that uses them has a premise (kind ``"generic_crossing_point"``): the point at which a
trajectory crosses the surface is a generic point of the surface for the regime it enters. A copy
with one free start requires no premise.

*Limits.* Units with a free power of a state at 0 or with unknown inputs are excluded. The stages
are bounded by the work caps ``tower_stages``, the number of stages (2000), ``tower_work``, the work
of F4 of all calls of msolve of the stages together (1e10), and ``tower_products``, the products of
terms in the equations and in the elimination (1e9); ``limits`` names the cap reached.

.. _observer-forms:

Observer forms
--------------

.. index:: observer form

Observer forms are applied before the stage tower where a short count at low orders yields no
result. Models with unknown inputs are excluded. The fiber system of :ref:`fiber` contains the
derivatives of the states as unknowns, which makes it large. **Observer forms** eliminate the
states: they are equations in the coordinates, a few auxiliary constants and the output of
:math:`\theta`. A model whose units are all linear is counted by the rows of the next paragraphs,
any other model by the cascade below. In this section :math:`\theta` denotes the given point, and
:math:`\eta` the unknown values with the same output.

**Linear units.** A unit is linear where the right-hand sides are affine in the states and every
output is :math:`c(\theta)\,L(x)^e` with :math:`L` a linear form in the states and 1. The unknowns
are the coordinates and two kinds of auxiliary constants:

- Every entry of the matrix :math:`A(\theta)`, of :math:`L` and of the start that is neither a
  number nor a coordinate becomes a rate :math:`r` with the row :math:`r\,d(\eta) - n(\eta) = 0`.
- A power of an output becomes an unknown :math:`\zeta` with
  :math:`c(\eta)\,\zeta^e = c(\theta)`, so that every root is counted.

Let :math:`N` be the number of states of the unit, plus one for the constant 1 as a state where a
right-hand side or an output has a constant term. With
:math:`\chi_\eta(s) = \sum_j c_j(\eta)\,s^{N-j}` the characteristic polynomial of
:math:`A(\eta)`, the rows are

.. math::

   \sum_{j=0}^{N} c_j(\eta)\,h_{k+N-j}(\theta) = 0, \qquad
   L(\eta)\,A(\eta)^k x_0(\eta) = \zeta\,h_k(\theta), \qquad k < N,

with :math:`h_k` the :math:`k`-th derivative of :math:`L(x)` at 0. Two sequences that satisfy linear
recurrences of order at most :math:`N` and agree on :math:`2N` terms are equal, so the rows hold
exactly where the outputs of :math:`\eta` and :math:`\theta` agree.

The units of all conditions and segments are added to one system, unit after unit, until the count
modulo the prime is finite and equals the orbit :math:`k` of the proven maps. A free start after an
event is an unknown coordinate under the premise ``generic_event_state``.

**Bound for linear units.** The verified count uses the same rows over :math:`\mathbb{Q}` at an
integer point of :math:`b` bits. Let :math:`D` be the product of the degrees of the rows in
:math:`(\theta, \text{unknowns})`, and :math:`n` the number of unknowns plus the saturation
variable. The count over :math:`\mathbb{Q}` is below the generic count with probability at most
:math:`(n + 2D)\,D / 2^b`. Here :math:`D` includes all :math:`N` rows of each characteristic
polynomial, also where the Hankel matrix of the output coefficients has a lower rank modulo the
prime.

The degree of a row in :math:`\theta` is bounded through the denominators of the rates. Let
:math:`B(\theta)` be the product of their irreducible factors, each with the largest multiplicity,
raised to the power :math:`s = 2N+1`. The output coefficients times :math:`B` are polynomials of
degree at most :math:`\deg B + s \max(0, \deg n_r - \deg d_r)`, the maximum over the rates and the
coordinates that occur. For a coordinate :math:`r`, :math:`n_r = r` and :math:`d_r = 1`.

**Smaller system.** Before the computation with msolve, three steps yield a system with the same
points, fewer unknowns and a rational parametrization of small height:

- The rows of a characteristic polynomial are replaced by the reduced echelon form of the Hankel
  matrix.
- An unknown that is determined linearly by a row is substituted.
- Over :math:`\mathbb{Q}` every unknown is scaled by the value at :math:`\theta`.

The work caps are ``observer_terms``, the terms of the polynomials (2e6), ``observer_work``, the work
of F4 of the calls of msolve of one count (1.5e11), ``observer_products``, the products of terms
(1e7), and ``observer_states``, the states of a unit (30).
``info["discrete"]["observer"]`` reports the count, the units, the rows and the bound.

.. index:: cascade, pivot rate

**Cascade.** The **cascade** treats a unit that is not linear. The states are expressed successively
by the output, until only relations between known series with unknown constant coefficients remain.
The computation uses numeric series of the outputs at a random point modulo the prime: derivatives
of the outputs, powers of :math:`t`, :math:`e^{\kappa t}`, the solutions of :math:`\dot X = \kappa X
+ m` from 0 and integrals of known series. A state of a block whose right-hand sides and starts
depend on no coordinate (an input defined by a chain of derivatives, a step, the time) is a known
series. Any other state is determined by one of these steps:

- an equation linear in the state with a constant coefficient,
- a quadrature,
- a conservation law,
- a **quotient** :math:`x = -R/C` from an equation :math:`C x + R = 0` with known forms :math:`C`
  and :math:`R`,
- a **pivot**, an equation :math:`a_1(\eta)\,\dot x + a_0(\eta)\,x + s = 0` in one state alone, with
  the solution :math:`x = x(0)\,e^{\kappa t} + \sum_m r_m(\eta)\,X_m`, where :math:`\kappa a_1 + a_0
  = 0`. The constant :math:`\kappa` is the rate of the pivot.

A quotient enters every later equation through :math:`\frac{\mathrm{d}^k x}{\mathrm{d}t^k}
= N_k / C^{k+1}`, with :math:`N_0 = -R` and :math:`N_{k+1} = \dot N_k C - (k+1) N_k \dot C`. The
equation is multiplied by the power of :math:`C` that clears every denominator. The cleared equation
vanishes on the fiber also where :math:`C` does.

Where these steps do not determine every state, a second run follows. In this run the derivative of
each unknown state with a right-hand side polynomial in the states is replaced by that right-hand
side, so that the unknown states enter the equations at order 0 only.

**Closing relations.** The remaining equations are closing relations :math:`\sum_m
c_m(\eta)\,\Gamma_m(t) = 0` over products :math:`\Gamma_m` of the series. The vector :math:`c(\eta)`
lies in the kernel of the matrix :math:`G(\kappa)` of the Taylor coefficients of the
:math:`\Gamma_m`. With one pivot, where :math:`c(\eta) \neq 0`, :math:`G(\kappa(\eta))` is
rank-deficient. Then :math:`\kappa(\eta)` is a root of the greatest common divisor of two random
combinations of the maximal minors of :math:`G`, polynomials in :math:`\kappa` of known degree. The
count is the sum of the points with :math:`c(\eta) = 0` and of the points at each root. Where both
combinations are identically zero or a root is not in the prime field, elimination is used.

.. index:: general pivot

**Elimination.** Units with several pivots are also counted by elimination, and so are units with a
**general pivot** :math:`a_1 \dot x + g(t)\,x + s(t) = 0` whose coefficient :math:`g` is a known
form. Every :math:`\kappa` is then an unknown. Let :math:`Z` be a series with :math:`\dot Z = \bar g
Z + r`, :math:`\bar g = -g / a_1`, that enters a relation :math:`R = A + Z B` linearly. It is
eliminated by two kinds of equations: the relation :math:`\dot A B - A \dot B - \bar g A B + r B^2 =
0`, and the Taylor coefficients of :math:`R` at 0 up to the first coefficient of :math:`B` that is
not zero as a constant. Both vanish on the fiber, and together with the coefficients they hold only
where :math:`R = 0`, for :math:`B` not zero.

**Branches and units.** A step may divide by a constant, a function of the coordinates, that is not
a monomial in the coordinates. The points where this constant vanishes are then counted in a
separate branch. The count of one unit bounds the fiber. Where none equals the orbit, the units are
combined in one system at one random point, one by one, with the rates of the pivots as unknowns.
The route yields no count in two cases: a row does not vanish at the point of the run, or a branch
is not reached while the rows known there have a point. An auxiliary constant is substituted out of
the rows only where the terms bounded before the substitution are within the cap ``observer_step``.

The count by the cascade of one unit is ``verified`` where the bound below applies. The count of
units combined in one system is ``checked``.

.. index:: cascade bound

**Cascade bound.** The runs are repeated over :math:`\mathbb{Q}` at an integer point
:math:`\theta^\ast` uniform in :math:`\{1, \dots, 2^b\}^d`, along the steps fixed modulo the prime.
With :math:`\kappa` an unknown and the closing rows at fixed orders, each run gives one polynomial
system. The *weight* :math:`\nu` of a row is the largest number of Taylor coefficients of the
outputs in a term. A row with output coefficients of weight :math:`\nu` has degree at most
:math:`\deg_\omega + \nu\Lambda_J` in :math:`(\theta, \text{unknowns})`, with
:math:`\Lambda_J = (\mu + 1)(3J + 1)\,\delta` and

- :math:`J` the largest order of a coefficient that occurs,
- :math:`\delta` the degree of the numerators and common denominators of the right-hand sides and
  outputs,
- :math:`\mu` that of the starts.

Let :math:`D` be the product of the row degrees and :math:`n` the unknowns of a run. The sum of the
counts is below the fiber with probability at most :math:`\bigl(\sum (n + 2D)D + \sum' nD +
\Lambda_J \sum_q \nu_q\bigr)/2^b`, where

- the first sum is over the runs counted,
- the second is over the runs skipped because their rows have no point,
- the third is over the coefficients the steps drop as zero. A coefficient :math:`q` dropped as a
  multiple of a constant :math:`z` that a branch takes as zero counts there with
  :math:`\nu_q + k \nu_z` for a division in at most :math:`k` steps, and the leading coefficient of
  :math:`z` with :math:`\nu_z`.

Where the bound is at most :math:`10^{-6}` and the count over :math:`\mathbb{Q}` equals the orbit,
the count is ``verified`` with this bound, otherwise ``checked``.

.. _several-experiments:

Several experiments
-------------------

The experiment of the model is replaced by several experiments that share the parameters but start
from different initial values. Each experiment then requires fewer Taylor coefficients, which
simplifies the solution of the system. The count bounds the fiber of one experiment, provided the
model has no rational first integral, i.e., no nonconstant rational function of the states that is
constant along the trajectories. This premise is checked. The route is restricted to models with one
condition, no events, switches or clock in the equations, and every start a free coordinate.

The fiber of one experiment requires Taylor coefficients up to an order near the number of
coordinates divided by the number of observables, and the degrees grow with the order. For :math:`K`
experiments that share :math:`\theta` and have separate starts :math:`x_0^1, \dots, x_0^K`, lower
orders suffice; :cite:p:`Ovchinnikov2022` bounds the number of experiments after which further ones
identify nothing more. Let :math:`T_K` be the fiber of the :math:`K` experiments and :math:`\pi` the
projection onto :math:`(\bar\theta, \bar x_0^1)`, the parameters and the start of the first
experiment. The inclusion :math:`\pi(T_K) \subseteq T(\theta, x_0^1)` always holds.

*Proposition 1.* If :math:`\dot x = f(x, \theta, u)` at a constant input :math:`u` has no
nonconstant rational first integral over :math:`\mathbb{Q}(\theta, u)`, then :math:`\pi(T_K) =
T(\theta, x_0^1)` at a generic point.

Under the same premise the functions of the parameters that one experiment identifies are those
identified by the input-output equations :cite:p:`OvchinnikovPogudinThompson2023` (Theorem 4.7).

The premise is necessary: the twisted oscillator of :cite:p:`OvchinnikovPogudinThompson2023`
(Example 2.7) has a first integral and a second point for one experiment only. Under linear
conservation laws :math:`C(\theta) f = 0` the premise refers to the level sets, and the experiments
start on the level set of the first.

*The premise at one point.* It suffices to establish the premise at one point of the parameters: if
the model has no rational first integral there, it has none at a generic point. The criterion is an
equilibrium at this point whose eigenvalues on the level set are linearly independent over
:math:`\mathbb{Q}`. No rational first integral exists near such an equilibrium
:cite:p:`CongLlibreZhang2011`. An equilibrium is drawn over a number field, and the independence is
established where three conditions are satisfied:

- The Galois group of the characteristic polynomial of each diagonal block acts 2-transitively on
  the roots :cite:p:`Girstmair1999,Isaacs1976`.
- The splitting fields of the blocks are pairwise distinct.
- The traces of the blocks are linearly independent.

The Galois groups are determined from Frobenius elements at primes of degree one
:cite:p:`Neukirch1999`. Where the test is inconclusive, the route is not used and the reason is
reported. ``info["discrete"]["experiments"]["first_integrals"]`` contains the point, the equilibrium
and the primes.

*The count.* Equation :eq:`eq-count-bound` holds for the stacked model with the projection. A
generic linear form in the coordinates separates the projections of the points of the stacked system
over :math:`\theta`. The solutions at the random point therefore have at least :math:`|\pi(T_K)|`
distinct projections, which by Proposition 1 bounds :math:`|T|`.

*The orbit.* An element of :math:`G` that fixes a point of :math:`T` fixes a point with
algebraically independent coordinates and is the identity. Therefore :math:`T` is a union of orbits
of :math:`|G|` points, :math:`|G|` divides :math:`|T|`, and a count below :math:`2|G|` proves
:math:`|T| = |G|`. Then ``count_final`` is true. ``level`` is ``"verified"`` with ``count_bound``
where the count over :math:`\mathbb{Q}` is below :math:`2|G|`, otherwise ``"checked"``. The absence
of a rational first integral and the divisibility are listed under ``proven`` in the certificate.
The argument ``experiments`` of :meth:`~symident.Symmetries.discrete` selects the route.

.. _monodromy:

Monodromy and certified points
------------------------------

Where the orbit of the exact maps is smaller than the count, no map accounts for some points of the
fiber. These points are searched numerically, and candidate maps are derived from them. This step
proposes maps; it changes neither the count nor the level of the count by itself.

The search uses a random rational point :math:`\theta^\ast`. There, :math:`n` coefficients
:math:`c_I` with independent gradients form a square system :math:`c_I(x) = w`. The known points are
tracked around random loops in :math:`w`, and a loop can end at a point not known before. All points
can be reached in this way: :math:`\mathbb{C}^n` is irreducible, so the monodromy group acts
transitively on the fiber of :math:`c_I` over a value off the branch locus :cite:p:`Duff2019`. A
point is retained where all coefficients up to the order of the count agree
(``info["discrete"]["monodromy"]``). The search ends at the cap ``monodromy_products``, the products
of terms along the paths (1e9). Independently of it, the reconstruction of the maps from the points
of the fiber uses at most ``map_points`` points (200).

The Krawczyk test in rectangle arithmetic rounded outward :cite:p:`Krawczyk1969,Moore1977,Rump2010`
proves the points as simple zeros of the square system (``certified``). For a point of the fiber
every coefficient must be equal, an overdetermined identity that no enclosure establishes. The
certified boxes are therefore not a lower bound of the count; the lower bound is the orbit of the
exact maps. A map derived from a point is ``exact`` only once the identities of :ref:`maps` hold
over :math:`\mathbb{Q}(i)(x, \theta)`.

.. _certificates:

Certificates
------------

The certificate specifies the reliability of a count: proven, proven up to a small error
probability, or computed at a random point only. ``info["discrete"]["certificate"]`` contains the
details, and ``level`` summarizes them:

``"exact"``
   The field fixed by the exact maps lies in the field of the output coefficients
   (:ref:`exact-count`), so the fiber at a generic point is the orbit of the exact maps. The proof
   involves no random step.
``"verified"``
   The fiber at a generic point is the orbit, except with the probability ``count_bound`` that it
   has more points. This is established by one of the following results:

   - A count over :math:`\mathbb{Q}` at a random integer point equals the orbit, directly
     (:ref:`verified-count`) or by observer forms (:ref:`observer-forms`).
   - Such a count is below twice the orbit, for several experiments (:ref:`several-experiments`) or
     with proven functions pinned (:ref:`exact-count`).
   - The stage tower pins every coordinate the exact maps fix and generators of the field they fix
     (:ref:`stage-tower`).
``"checked"``
   The count modulo the prime at a random point stands for the count over :math:`\mathbb{C}` at a
   generic point, without an error bound. ``count_bound_why`` states the reason no bound applies.
``"excess"``
   The count exceeds the orbit of the exact maps: the equations up to this order have further
   solutions at the sample point, and no maps to them are proven. Where the count is not stable in
   the order, the fiber may be smaller.
``"open"``
   No count or no orbit was obtained. ``limits`` names the work limits that stopped the analysis.

.. index:: premise

**Premises.** A count can depend on a property of the model that the analysis does not establish.
The certificate then lists the property under ``premises``, each with ``kind`` and ``text``. Where
the premises hold, the count is valid at the stated level. The kinds are:

- ``"independent_starts"``: the starts of the new states of the relaxed model are algebraically
  independent (:ref:`rational-form`).
- ``"start_power"``: a sign of a free power of a state at 0 (:ref:`rational-form`).
- ``"generic_event_state"``: the states at an event are a generic start for the stages after it
  (:ref:`stage-tower`, :ref:`observer-forms`).
- ``"generic_crossing_point"``: the point at which a trajectory crosses a switching surface is a
  generic point of the surface (:ref:`stage-tower`).

**Further keys.** ``count_final`` is true where the exact maps account for every point of the count.
Each map has a ``level``: ``exact`` with a map of the states (:ref:`maps`), ``checked`` where the
coefficients agree at random points. ``preserves_domain`` and ``domain_conditions`` state whether
the map preserves :math:`\Theta`. ``count_domain`` is the number of points of the fiber in
:math:`\Theta` where it is exact. The rewritten model and the result in it are listed under
``rewrites``, ``relaxed``, ``rest_exchange`` and ``start_powers``.
