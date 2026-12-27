Method
======

The following chapters describe the mathematical foundations of symident in the order of an
analysis. The local analysis computes the rank of the observability-identifiability matrix with a
sufficient number of Lie derivatives. The non-identifiable directions are then determined in closed
form and certified, and the model is reparametrized in identifiable parameters. The global analysis
determines the number of parameter values with the same output. A separate chapter covers multiple
conditions, events, resting states and inputs.

Some statements are verified at random points only. For each of these statements, the result either
specifies an error probability or names the statement.

.. toctree::
   :maxdepth: 1

   method/local
   method/certificates
   method/reduction
   method/global
   method/conditions
   method/references

Notation and terms
------------------

.. index::
   single: θ (coordinates)
   single: Θ (parameter space)

**Model.** The analysis applies to models defined by ordinary differential equations (ODEs),

.. math::
   :label: eq-model

   \dot x = f(x, u, \eta), \qquad x(t_0) = x_0(\eta),

.. index:: coordinates, parametrization, parameter space

with states :math:`x \in \mathbb{R}^{n_x}`, parameters :math:`\eta`, start time :math:`t_0` and
given inputs :math:`u = u(t, \eta)`. The observation function :math:`h = (h_1, \dots, h_{n_y})` has
one component per observable. The *coordinates* :math:`\theta \in \Theta \subseteq \mathbb{R}^d` are
the estimated parameters and the free initial values. They determine the parameters by a
*parametrization* :math:`\eta = \eta(\theta)`, and the initial value :math:`x_0(\theta)`. The
*parameter space* :math:`\Theta` is an open set. The observed quantities along the solution,

.. math::

   g(t; \theta) = h\big(x(t), \eta(\theta)\big),

.. index:: direction

constitute the *output*. Right-hand sides, initial values and observables are rational functions or
are recast into rational form by auxiliary states (:ref:`non-rational`). A *direction* at
:math:`\theta` is a vector :math:`\xi \in \mathbb{R}^d` of rates of change of the coordinates.

.. index:: invariant

**Extended state.** The extended state :math:`z = (x, \eta, t)` comprises the states, the parameters
and time. With :math:`\dot\eta = 0` and :math:`\dot t = 1`, the model becomes the autonomous vector
field :math:`F = f\, \partial_x + \partial_t` :cite:p:`Tunali1987`. For a function
:math:`\varphi(z)`, :math:`F(\varphi)` denotes the rate of change of :math:`\varphi` along a
solution. The *start* is :math:`z_0(\theta) = (x_0(\theta), \eta(\theta), t_0)`. A set :math:`S` of
points :math:`z` is *invariant* under :math:`F` if :math:`F` is tangent to :math:`S` at each point
of :math:`S`. A solution that starts in :math:`S` then remains in :math:`S`.

**Conditions and events.** A *condition* represents one experiment. All conditions share
:math:`\theta` and differ in fixed values, inputs or renamings. An *event* changes a state or an
input instantaneously at a given time. Events divide a condition into *segments*.

.. index:: variety, irreducible, generic, generic rank

**Algebra.** A *variety* is the common zero set of finitely many polynomials. It is *irreducible* if
it is not the union of two smaller varieties. A statement holds for *generic* points of an
irreducible variety :math:`V` if it holds outside a proper subvariety of :math:`V`. On
:math:`\Theta`, the exceptional set has measure zero. The *generic rank* of a matrix of rational
functions on :math:`V` is the rank at generic points of :math:`V`, which is the largest rank on
:math:`V`.

The *degree* of a polynomial refers to the total degree. The degree of a vector of rational
functions is the largest degree of the numerators and of the common denominator. To *clear* an
expression means to multiply it by the denominator. The degree :math:`\deg V` of an irreducible
variety of dimension :math:`m` is the number of points of :math:`V` on a generic affine subspace of
complementary dimension. The degree of any other variety is the sum over the irreducible components.

.. index::
   single: ℚ(θ)
   single: algebraic closure
   single: 𝔽_p

**Fields.** :math:`\mathbb{Q}(\theta)` is the field of rational functions of the coordinates with
rational coefficients, and :math:`K(c)` is the smallest field that contains the field :math:`K` and
the elements :math:`c`. The algebraic closure :math:`\overline{K}` contains the roots of every
polynomial over :math:`K`. :math:`\mathbb{F}_p` is the field of integers modulo a prime :math:`p`.

.. index:: base point

**Primes.** Ranks are computed over finite fields :math:`\mathbb{F}_p`. The four *engine primes*
:math:`p_1, \dots, p_4`, close to :math:`1.5 \cdot 10^9`, are fixed. The *verification prime*
:math:`p` is a prime below :math:`1.4 \cdot 10^9`, distinct from the engine primes, and is drawn
from the seed of each detection. A point *uniform modulo* :math:`p` has independent coordinates,
each uniform in :math:`\{0, \dots, p - 1\}`, and is drawn from a separate seed. The *base point*
:math:`\theta_b` has the first primes 2, 3, 5, ... as coordinates.

.. index:: closed form, level, route

**Closed forms.** A *closed form* of a direction expresses each component :math:`\xi_i` as a
rational function of the coordinates. The *level* (``exact``, ``verified``, ``checked``, ``open``)
specifies the degree to which the closed form is established (:ref:`levels`). The *route* denotes
the method by which it was determined (:ref:`general-directions`).

**Example.** The method pages refer to a common example with two compartments. A substance :math:`A`
is converted into :math:`B` with rate constant :math:`k_1`, and :math:`B` is degraded with rate
constant :math:`k_2`. The observable is proportional to :math:`B` with an unknown scale :math:`s`,

.. math::
   :label: eq-example

   \dot A = -k_1 A, \qquad \dot B = k_1 A - k_2 B, \qquad h = s\, B,

with free initial values :math:`A_0` and :math:`B_0`, so that
:math:`\theta = (k_1, k_2, s, A_0, B_0)` and :math:`d = 5`.

Structural identifiability and Lie symmetries
---------------------------------------------

.. index:: locally structurally identifiable

The model is *locally structurally identifiable* at :math:`\theta` if no :math:`\tilde\theta \ne
\theta` in a neighborhood of :math:`\theta` yields the same output. *Structural* means that this
depends on the equations alone, for exact and continuous observables and generic :math:`\theta`.

A continuous family of coordinate values with the same output is the orbit of a *Lie symmetry*, a
local one-parameter group :math:`\Phi_\lambda` of transformations of :math:`\Theta` with

.. math::
   :label: eq-symmetry

   g\big(t; \Phi_\lambda(\theta)\big) = g(t; \theta)

.. index:: generator

:cite:p:`Yates2009,Merkt2015,Massonis2020`. The group is determined by the *generator*, the vector
field

.. math::
   :label: eq-generator

   X = \sum_{i=1}^d \xi_i(\theta)\, \partial_{\theta_i}, \qquad
   \xi(\theta) = \partial_\lambda \Phi_\lambda(\theta)\big|_{\lambda = 0},

.. index:: orbit, identifiable

whose value :math:`\xi(\theta)` at :math:`\theta` is a direction. The integral curve of :math:`X`
through :math:`\theta` is the *orbit* :math:`\mathcal{O}(\theta)`. The coordinates with :math:`\xi_i
\not\equiv 0` constitute the *support* of the generator.

A function :math:`I(\theta)` with :math:`X(I) = 0` is an *invariant* of :math:`X`. It is constant on
orbits, and the output depends on :math:`\theta` only through invariants. If a model admits
:math:`r` generators with linearly independent values at generic :math:`\theta`, then
:math:`d - r` functionally independent combinations of the coordinates are *identifiable*.

In the example of Equation :eq:`eq-example`, the output :math:`g` is unchanged if both initial
values are multiplied by a factor and :math:`s` is divided by the same factor. The generator is

.. math::

   X = A_0\, \partial_{A_0} + B_0\, \partial_{B_0} - s\, \partial_s,

and :math:`k_1`, :math:`k_2`, :math:`s A_0` and :math:`s B_0` are invariants of :math:`X`.
