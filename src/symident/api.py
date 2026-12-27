"""Public interface: the model, the detection and the reduction."""

import contextlib
import copy
import warnings
from fractions import Fraction

from . import _core, outcome, report, state
from .detection import pivot_choice, symmetry_detection
from .detection.inputs import exact_inputs
from .detection.observability.reconstruct import _actionable
from .errors import InputError
from .options import reconst_control
from .publish import published, unpacked
from .reduction import symmetry_reduction
from .reduction.core import check_levels, detection_positive, finish_reduction
from .rexpr import exact_number, exact_text, fraction_text
from .sym.domain import declared

# the types _data_copy() returns as they are
_ATOMS = frozenset((str, int, float, Fraction, bool, type(None)))
# the settings global_options of detect() takes
_GLOBAL_OPTIONS = (
    "order",
    "points",
    "memory",
    "experiments",
    "msolve_work",
    "msolve_terms",
    "search_entries",
    "elimination_terms",
)


def _rhs_from_reactions(species, smatrix, rates):
    """The right-hand sides of a reaction network with exact coefficients, state name to expression."""
    out = {}
    for j, s in enumerate(species):
        terms = []
        for r, rate in enumerate(rates):
            c = Fraction(smatrix[r][j])
            if c != 0:
                terms.append(f"{'+' if c > 0 else '-'}{fraction_text(abs(c))}*({rate})")
        out[s] = " ".join(terms) if terms else "0"
    return out


def _stoichiometry(Sm, n_rates, n_species):
    """The stoichiometry as rows of exact numbers; raises an InputError for an invalid shape or a non-numeric entry."""
    S = [[exact_number(c) for c in row] for row in Sm]
    shape = (len(S), len(S[0]) if S else 0)
    if shape != (n_rates, n_species) or any(len(row) != n_species for row in S):
        raise InputError(
            f"`stoichiometry` has shape {shape}, but {n_rates} rate(s) and {n_species} "
            "species need one row per reaction and one column per species"
        )
    bad = [c for row in S for c in row if not isinstance(c, (int, Fraction))]
    if bad:
        raise InputError(f"`stoichiometry` holds {bad[0]!r}, not a finite number")
    return S


class Model:
    """An ODE model with observables, conditions and events.

    A decimal literal in an expression denotes the corresponding exact fraction: ``1.4`` is ``7/5``.

    Parameters
    ----------
    odes : dict, optional
        Right-hand sides, state name to expression (``^`` or ``**`` for powers), where switches such
        as ``piecewise()`` and comparisons are allowed (see the guide). Derived from ``reactions``
        when omitted.
    observables : dict or list of dict
        Observables, name to expression; a list contains one dict per condition.
    reactions : dict, optional
        Reaction network with keys ``species``, ``stoichiometry`` (reactions by species) and
        ``rates``; it determines the ``totals`` and the zero-state analysis under ``equilibrate``.
    totals : dict, optional
        Conserved totals, name to expression, each conserved by the right-hand sides. When omitted,
        they are computed from ``reactions``, else from the linear conservation laws of ``odes``, as
        nonnegative combinations where these span the laws. ``reduce_cq`` eliminates one species per
        total.
    trafo : dict or list of dict, optional
        Parameter transformation; an entry named like a state sets the initial value of that state.
        A list contains one transformation per condition.
    conditions : pandas.DataFrame or dict, optional
        One row per condition; a numeric cell fixes a symbol, a string replaces it by an
        expression or another name, and a column named like a state sets the initial value of that state.
        As a dict: ``{"rows": [...], "cols": {name: [values]}}``.
    events : list of dict, optional
        Events with keys ``var``, ``time``, ``value`` and ``method`` (``replace``, ``add`` or
        ``multiply``); ``root`` in place of ``time`` resets ``var`` at each sign change of the root
        expression, and ``cond`` lists the conditions (numbered from 0) to which the event applies,
        all by default. Each condition starts at :math:`t = 0`, or at the earliest event of the
        condition if this event precedes :math:`t = 0`; an event at the start is applied to the
        initial values.
    inputs : sequence of str
        Input states, zero at the start and at rest, whose values are set by events.
    unknown_inputs : sequence of str
        Unknown functions of time without an assumed form: symbols in the right-hand sides and
        observables that have no equation. A direction may change them together with the parameters
        (see the guide).
    known_inputs : sequence of str
        Known functions of time without an assumed form: symbols in the right-hand sides and
        observables that have no equation. Their values and time derivatives are known.
    fixed : sequence of str
        Known symbols.
    parameters : sequence of str
        Additional symbols treated as parameters.
    regimes : list or dict, optional
        The regimes visited by an experiment, for a model with switches. Each entry is a comparison
        or a list of comparisons that selects the regimes on the corresponding sides, and the first
        entry specifies the regime at the start; a dict contains one list per condition name. By
        default all regimes are taken into account. See the guide.
    equilibrate : bool, optional
        The default of :func:`detect`'s ``equilibrate`` for this model.
    positive : bool or sequence of str, optional
        The default of :func:`detect`'s ``positive`` for this model.
    reduce_cq : bool, optional
        The default of :func:`detect`'s ``reduce_cq`` for this model.
    """

    def __init__(
        self,
        odes=None,
        observables=None,
        *,
        reactions=None,
        totals=None,
        trafo=None,
        conditions=None,
        events=None,
        inputs=(),
        unknown_inputs=(),
        known_inputs=(),
        fixed=(),
        parameters=(),
        regimes=None,
        equilibrate=None,
        positive=None,
        reduce_cq=None,
    ):
        derived = None
        if reactions is not None:
            sp = list(reactions["species"])
            Sm = reactions.get("stoichiometry", reactions.get("smatrix"))
            rates = [str(r) for r in reactions["rates"]]
            S = _stoichiometry(Sm, len(rates), len(sp))
            self.reactions = {"species": sp, "smatrix": S, "rates": rates}
            if odes is None:
                odes = _rhs_from_reactions(sp, S, rates)
            if totals is None:
                from .detection.cq import conserved_totals

                derived = conserved_totals(S, sp)
        else:
            self.reactions = None
        if odes is None:
            raise ValueError("Model: give `odes` or `reactions`.")
        bad = [k for k, v in odes.items() if v is None]
        if bad:
            raise InputError(f"the right-hand side of {bad[0]} has no expression")
        self.odes = {str(k): str(v) for k, v in odes.items()}
        if totals is None:
            from .detection.cq import conserved_totals_of_odes, exact_totals

            exact = {k: exact_text(v) for k, v in self.odes.items()}
            totals = (
                exact_totals(derived, exact) if reactions is not None else conserved_totals_of_odes(exact)
            ) or None
        self.observables = observables
        self.totals = totals
        self.trafo = trafo
        self.conditions = conditions
        self.events = events
        self.inputs = list(inputs)
        self.unknown_inputs = list(unknown_inputs)
        self.known_inputs = list(known_inputs)
        self.fixed = list(fixed)
        self.parameters = list(parameters)
        self.regimes = regimes
        self.equilibrate = equilibrate
        self.positive = positive
        self.reduce_cq = reduce_cq

    @classmethod
    def from_petab(cls, path):
        """The model of a PEtab problem; see :func:`read_petab`."""
        from .petab import read_petab

        return read_petab(path)

    def _kwargs(self):
        return dict(
            f=self.odes,
            g=self.observables,
            trafo=self.trafo,
            conditions=self.conditions,
            events=self.events,
            forcings=self.inputs or None,
            fixed=self.fixed or None,
            parameters=self.parameters or None,
            reactions=self.reactions,
            totals=self.totals,
            regimes=self.regimes,
            unknown_inputs=self.unknown_inputs or None,
            known_inputs=getattr(self, "known_inputs", None) or None,
        )


@contextlib.contextmanager
def _trace(on):
    if not on:
        yield
        return
    with state.switches(TIMING=True, LIEDIAG=True if on == "full" else None):
        yield


def _data_copy(x):
    """A deep copy of `x` that copies dicts, lists and tuples of strings and numbers without the memo of
    copy.deepcopy."""
    t = type(x)
    if t in _ATOMS:
        return x
    if t is dict:
        if all(type(v) in _ATOMS for v in x.values()):
            return dict(x)
        return {k: _data_copy(v) for k, v in x.items()}
    if t is list:
        if all(type(v) in _ATOMS for v in x):
            return list(x)
        return [_data_copy(v) for v in x]
    if t is tuple:
        return tuple(_data_copy(v) for v in x)
    return copy.deepcopy(x)


def _exact_copy(model):
    """A deep copy of the model by _data_copy, with every number converted to exact form (exact_inputs)."""
    out = copy.copy(model)
    out.__dict__ = exact_inputs({k: _data_copy(v) for k, v in vars(model).items()})
    return out


class Symmetry(dict):
    """A non-identifiable direction, represented as a dict whose entries are also attributes.

    Attributes
    ----------
    kind : str or None
        The orbit geometry: ``"scaling"`` (:math:`\\xi_i = w_i \\theta_i`, orbits are lines in
        logarithmic coordinates, monomial invariants), ``"translation"`` (constant :math:`\\xi`,
        orbits are lines in linear coordinates, linear invariants, a section on a face of the
        positive orthant) or ``"curved"`` (all other cases), each up to a common factor of the
        components; ``None`` without a closed form.
    support : list of str
        Coordinates changed by the direction.
    explicit : bool
        Whether the generator is available in closed form.
    generator : dict or None
        Component :math:`\\xi_i` per coordinate as a string; ``None`` when not
        reconstructed.
    weights : dict or None
        Integer weights :math:`w_i` as strings where :math:`\\xi_i = w_i \\theta_i`; ``None`` for
        every other direction, also for a scaling up to a common factor of the components.
    degree : int or None
        Total degree of the components; -1 where they have no polynomial form.
    level : str
        The level at which the direction is established:

        * ``"exact"``: proven over Q.
        * ``"verified"``: in the kernel at random points modulo a verification prime
          :math:`q`, with the error probability in ``info["closed_form_bound"]``; at a start
          at rest (``equilibrate``) on the resting variety of the parameters drawn.
        * ``"checked"``: the same test without an error bound, or restricted to part of the entries;
          ``info["closed_form_bound"]`` states why a bound does not apply.
        * ``"open"``: no closed form; ``reason`` states the cause.
    state_components : dict or None
        For an exact direction, the components :math:`\\xi_x` on the states of the vector field that
        proves it, :math:`X = \\sum \\xi_\\theta \\partial_\\theta + \\sum \\xi_x \\partial_x`, in
        the first condition; ``None`` where they are not required or not known.
    input_change : dict or None
        For an exact direction of a model with ``unknown_inputs``, the component
        :math:`\\xi_w` of the proving field on each unknown input; ``None`` otherwise.
    route : str or None
        The method by which the closed form was obtained, e.g. ``"static subsystem"``.
    reason : str or None
        The reason why a direction has no closed form.
    complete_generator, factor : dict or None, str or None
        The generator times ``factor``, a positive function for which the flow exists for all times;
        ``None`` for very long components.
    display : dict
        Factored components of a general direction, where the factored form is shorter.
    """

    def __getattr__(self, k):
        try:
            return self[k]
        except KeyError as e:
            raise AttributeError(k) from e

    def sympy(self):
        """Return the generator components as sympy expressions.

        Returns
        -------
        dict or None
            Coordinate to expression; ``None`` without a closed form.
        """
        from .sym.parse import model_sympify

        if self.get("generator") is None:
            return None
        return {k: model_sympify(v) for k, v in self["generator"].items()}


def _level_rank(out):
    """The rank of a result of discrete() by level: exact above verified above checked above all others, and at equal
    level a result without premises above one with premises."""
    cert = (out.get("info") or {}).get("certificate") or {}
    return 2 * {"exact": 3, "verified": 2, "checked": 1}.get(cert.get("level"), 0) - bool(cert.get("premises"))


class Symmetries:
    """Result of :func:`detect`.

    Attributes
    ----------
    identifiable : bool or None
        Whether the model is structurally locally identifiable; ``None`` with ``scalings_only``.
        Both values are subject to ``info["rank_status"]``: if the rank is only a lower bound, the
        model may still be identifiable.
    rank, dim : int or None
        Rank of the OIM and number of coordinates; ``None`` with ``scalings_only``.
    status : int
        Whether the analysis is complete: 0 if every statement is exact or verified, a positive number
        if a part is checked only (1), not decided (2), stopped by a work limit (3) or not supported (4), and
        -1 after an error. The guide (:ref:`status`) describes the values. :func:`detect` issues a
        warning with the message for every value but 0.
    message : str
        The reason for the status; at 3 the message names the limits reached.
    symmetries : list of Symmetry
        The non-identifiable directions; a direction is the generator
        :math:`X = \\sum_i \\xi_i \\, \\partial_{\\theta_i}`.
    discrete_symmetries : list of dict or None
        The maps determined by :meth:`discrete` or ``mode="global"``, with the count in
        ``info["discrete"]``.
    info : dict
        Details of the computation:

        * ``rank_status``: ``status`` (``"proven"``, ``"verified"`` or ``"lower bound"``), ``why``
          and ``error_bound``, with ``branch`` where the rank holds on one of several resting
          states; for a lower bound of the rank, the number of directions is an upper
          bound. ``rank_proven`` and ``rank_proof``: the number of directions that prove the rank,
          and the method of the proof; ``rank_fields`` and ``rank_fields_bound``: the directions
          established by invariant fields at every order, and the error bound of the corresponding
          check.
        * ``coordinates``: the coordinates of the analysis, parameters and free initial
          values.
        * ``lie_order_used``, ``lie_block_orders``, ``lie_order_driver``, ``lie_plateau``: the Lie
          order used, the order per condition or chain, the condition that requires the highest
          order, and the number of orders with constant rank that ended the saturation.
          ``lie_certified``, ``lie_uncertified``: whether the order is proven sufficient, and the
          conditions for which it is not; ``lie_certificate``: the proof that certified the order
          after the saturation, or the reason why none is available with the symbolic engine.
        * ``gap_order_used``, ``gap_certified``, ``gap_certificate``, ``gap_bound``: the
          corresponding entries for the gap order of events after the start; ``series_certified``,
          ``series_certificate``: those for the series order of resting states (``None`` where they
          do not apply).
        * ``order_bound``, ``order_bound_why``: the probability that a certified order is not
          sufficient, or the reason why none is available; ``order_draws``: the maximum number of
          points drawn for one random point of the Lie order certificate, a factor in the terms of
          the certificate.
        * ``closed_form_bound``: the ``probability`` that an incorrect closed form passes the kernel
          check, or under ``why`` the reason why no bound applies. ``proof``: per direction verified
          on every entry, the reason why the exact proof did not apply; ``attempts``: per open
          direction, the routes attempted and the reasons for their failure.
        * ``verification``: the saturation guard, with ``ok`` and ``reason``; where ``ok`` is False,
          the rank still increases beyond the order used.
        * ``projection``: the rank modulo the unknown inputs, modulo the fresh coordinates of
          switch surfaces, or modulo resting states whose Jacobian is singular at the base point.
        * ``unknown_inputs``, ``known_inputs``: per input the jets and the order up to which
          they are exact.
        * ``assumptions``: the declared ``domain`` and switch ``starts`` the result assumes,
          and the ``error_bound`` of a verified closed form or rank.
        * ``limits``: the work caps and orders that terminated part of the analysis; if it is not
          empty, a closed form may exist for a direction reported without one. ``errors``:
          exceptions recorded by a route.
        * ``branches``: resting states with several roots modulo a prime, and the root selected.
        * ``switching``: the surfaces, the ``kinds`` of the switches and the regimes of a model with
          switches, and the ``copies`` of the model that were analyzed together; where the rule of the
          switches is not proven, ``uncertified`` states the reason and ``candidates`` lists the
          directions left undecided, which are not reported as symmetries. ``zero_states``: states
          that remain at zero in every condition and are excluded from the analysis.
        * ``gauge_suggestion``: the coordinates that a gauge would fix, for a detection without
          gauge that yields scalings and general directions.
        * ``selection``: the conditions that were analyzed where the others add nothing to the rank;
          ``resting``: whether the balances have a resting state in the domain.
        * ``conditions``, ``segments``, ``engine``, ``seconds``, ``timing``, ``settings``: the
          number of conditions and of segments between events, the engine, the elapsed time in
          seconds, in total and per stage, and the settings of the detection.
        * ``internal``: entries that :func:`reduce` reads; not part of the documented result.
    gauge : list of str or None
        The coordinates fixed by a gauged detection.
    model : Model or None
        A copy of the analyzed model.
    method : str
        ``"observability"``, or ``"scaling"`` with ``scalings_only``.
    """

    # the cores of the detection, which the closed loop of reduce() runs on
    _cores = 1
    # the free_initial of the detection, which selects the resting branch of the detections that follow
    _free_initial = None

    def __init__(self, raw, model=None):
        self._raw = raw
        self.model = model
        self.identifiable = raw.get("identifiable")
        self.rank = raw.get("rank")
        self.dim = raw.get("dim")
        self.symmetries = [Symmetry(d) for d in raw.get("symmetries", [])]
        self.info = raw.get("info", {})
        self.gauge = raw.get("gauge")
        self.method = raw.get("method")
        self.discrete_symmetries = raw.get("discrete_symmetries")

    def __repr__(self):
        out = report.result_lines(self._raw)
        gl = report.global_lines(self._raw)
        return "\n".join(out + (gl[1:] if gl and out and out[-1] == "" else gl))

    @property
    def status(self):
        return outcome.of_detection(self._raw)[0]

    @property
    def message(self):
        return outcome.of_detection(self._raw)[1]

    @property
    def unproven(self):
        """list of Symmetry: the directions of level ``"verified"`` or ``"checked"``, whose closed form
        has been checked but not proven."""
        return [s for s in self.symmetries if s.get("level") in ("verified", "checked")]

    def summary(self, verbose=False):
        """Return the report of the computation and the result.

        Parameters
        ----------
        verbose : bool
            Include the settings ``verify``, ``engine`` and ``degree_cap``, and the reason of
            each direction without closed form.

        Returns
        -------
        str
        """
        return _Text("\n".join(report.summary_lines(self._raw, verbose)))

    def solution_count(self, order=None):
        """Count the coordinate values that yield the same output as a generic one.

        Under local identifiability the number of such values is finite. More than one value
        corresponds to a discrete symmetry, which the Lie method does not detect. The equations for
        the Taylor coefficients of the observables up to `order` are solved with msolve at a random
        point modulo a prime; the count is therefore a check at that point and not a proof. The
        solutions are counted over the algebraic closure, which includes values outside the declared
        domain, such as the negative root of a square. The model must have a single condition (a
        one-row grid or one-element lists) and no events, switches or unknown inputs.

        Parameters
        ----------
        order : int, optional
            The highest Taylor coefficient; twice the number of coordinates by default.

        Returns
        -------
        dict or None
            ``{"count", "order", "prime"}``, or None if the model is not rational or has a root
            event, if msolve fails or reaches the work caps (``msolve_work`` and ``msolve_terms`` of
            :meth:`discrete`), or if the number of solutions is not finite. Points where a
            coordinate or a denominator vanishes are not counted.

        Raises
        ------
        ValueError
            For a result that is not locally identifiable or was detected with ``equilibrate`` or
            ``reduce_cq``, and for a model with switches, events at given times, unknown inputs or
            more than one condition.
        MsolveMissingError
            If msolve is not found (:func:`install_msolve`).
        """
        from .detection.fiber import solution_count

        if self.model is None or not self.identifiable:
            raise ValueError("solution_count() needs a locally identifiable result of detect() on a Model")
        n = len(self.info["coordinates"])
        order = int(order or 2 * n)
        from .sym.switching import _SWITCHY

        st = self.info.get("settings") or {}
        if st.get("equilibrate") or st.get("reduce_cq"):
            raise ValueError("solution_count() needs a result of detect() without equilibrate and reduce_cq")
        if any(
            _SWITCHY.search(str(v))
            for v in list(self.model.odes.values())
            + [
                str(e)
                for o in (
                    self.model.observables
                    if isinstance(self.model.observables, (list, tuple))
                    else [self.model.observables]
                )
                for e in dict(o).values()
            ]
        ):
            raise ValueError("solution_count() handles models without switches")
        from .detection.rationalize import NotRationalError

        try:
            got = self._fiber_parts(order, "solution_count()", switches=False)
        except NotRationalError:
            return None
        if got is None:
            return None
        parts = got[0]
        if len(parts) != 1 or len(parts[0]["segments"]) != 1:
            raise ValueError("solution_count() handles one condition without events")
        seg = parts[0]["segments"][0]
        f, g, ic = seg["f"], seg["g"], seg["ic"]
        return solution_count(f, g, ic, list(self.info["coordinates"]), order)

    def discrete(
        self,
        order=None,
        points=5,
        cores=1,
        memory=None,
        experiments=None,
        msolve_work=None,
        msolve_terms=None,
        search_entries=None,
        elimination_terms=None,
    ):
        """Compute the discrete symmetries: other coordinate values in the domain with the same output.

        The Taylor coefficients of the observables up to `order` are equated with their values at a
        point. The solutions are counted with msolve over the algebraic closure modulo a prime, and
        over the reals in the declared domain at `points` random rational points, where the number
        may differ between regions. If the other solutions are rational functions sigma of the
        coordinates, sigma is reconstructed from the characteristic polynomials of the coordinates
        over the solutions, checked on the output at random points (``"checked"``) and, where every
        state has a free initial value, proven by the map of the states (``"exact"``). Permutations
        of coordinates on which the output depends in the same way are tested first as candidates. A
        model with logarithmic coordinates, observables under an injective function or factors
        ``exp(a*time)`` is transformed into a rational form with the same fiber, and the results are
        expressed in the coordinates of the model. Other non-rational terms of the states are
        replaced by new states, whose initial values are new coordinates; the count then refers to
        this relaxed model (``info["relaxed"]``). A free power x^alpha of a state that starts at 0
        is represented by (x/c)^alpha, where c denotes the leading Taylor coefficient of x, as a
        series in t and t^(k*alpha) (``info["start_powers"]``). A sigma that maps no point of the
        domain into it is listed but not relevant. The jets of unknown inputs are unknowns of the
        count, not coordinates; a sigma may change the input (``state_maps``). For a result of
        ``reduce_cq`` the count is performed on the level sets of the conserved totals, and
        ``info["eliminated"]`` lists the species eliminated through the totals.

        Parameters
        ----------
        order : int, optional
            The highest Taylor coefficient; twice the number of coordinates by default.
        points : int or list of dict
            The number of random points of the count in the domain, or the points themselves
            as ``{coordinate: value}``.
        cores : int
            Threads of msolve.
        memory : float, optional
            Address space in GiB available to one call of msolve, 8 by default; a call that exceeds
            it fails. The limit is effective on Linux only; macOS does not enforce it and Windows
            provides none.
        experiments : bool or int, optional
            Whether to count over several experiments with shared parameters and free starts,
            projected onto the parameters and starts of the first experiment. This count bounds the
            fiber of a model with free starts and no rational first integral, where the absence is
            proven at one point of the parameters (docs/method/global.rst, "Several experiments").
            By default it is performed where a short count of one experiment yields none. With
            ``True`` it is performed first, with the number of experiments from the rank criterion,
            with a number ``K`` for ``K`` experiments, and with ``False`` never.
            ``info["experiments"]`` contains the result, or the reason why the count does not apply.
        msolve_work : int, optional
            Maximum work of the F4 rounds in one call of msolve, 10^10 by default, determined from
            the output of msolve: per round the columns of the matrix times the pairs selected and
            the elements of the basis before it, and the new elements times the pairs after it. The
            work of a round is charged at the header with the widest matrix so far. A call therefore
            ends without a result before the symbolic preprocessing of a round that exceeds the cap.
            The first short count and the count of a block before the stages are limited to a
            fraction of the cap, and the calls of one count share twice the cap.
        msolve_terms : int, optional
            Maximum number of terms of one system passed to msolve, 10^5 by default; a larger system
            is not solved.
        search_entries : int, optional
            Maximum number of entries of the matrices over finite fields reduced by the exact count,
            2 * 10^9 by default, in the search for the invariant functions as rational functions of
            the output coefficients (docs/method/global.rst, "The exact count").
        elimination_terms : int, optional
            Maximum number of terms of a polynomial in the elimination of the states in the exact
            count, 3 * 10^6 by default, and of all minors of one determinant together.

        Returns
        -------
        dict
            ``symmetries``: per sigma the ``map`` of the coordinates changed by sigma, ``changes``,
            ``level``, ``found_by`` (a list of ``"candidates"``, ``"fiber"`` and ``"monodromy"``),
            ``state_maps`` (the maps of the states that prove it, one per segment),
            ``preserves_domain`` (True, False, or None with the ``domain_conditions`` under which
            sigma(theta) lies in the domain) and ``fixed_set``, the hypersurfaces on which sigma
            fixes theta. ``info``: ``order``, ``gap_order`` (the order in the time between events),
            ``order_stable`` (whether the count is the same at a higher order), ``count`` (solutions
            over the algebraic closure at a random point modulo a prime), ``count_bound`` (the
            probability that a generic point has more solutions, None where the count is exact or
            has no bound), ``count_domain`` (the points of the fiber of a generic point of the
            domain inside the domain, where the count is final and each map either preserves the
            domain or maps it entirely outside, else None), ``counts`` per point (``complex``,
            ``real``, ``in_domain``, ``undecided``), ``closed_forms``, ``count_final`` (every
            solution is the image of a proven sigma), ``fundamental_domain`` (inequalities that
            select one point of each orbit), ``rewrites``, ``candidates``, ``timing`` (seconds per
            stage), ``certificate`` (the basis of the result: the invariance per map, the size of
            the orbit, ``exact`` with the invariant functions as rational functions of the output
            coefficients, the verified count with ``count_bound``, or the count modulo a prime
            without a bound where neither applies, and ``level``: ``"exact"``, ``"verified"``,
            ``"checked"``, ``"excess"`` or ``"open"``; ``premises``, each ``{"kind", "text"}``,
            under which the count holds at the stated level; with the count of several experiments
            also ``route``, and ``pinned`` where the exact search was terminated and the proven
            functions were counted; ``tower``, the report of the stage tower), ``relaxed`` and
            ``rest_exchange`` (the new coordinates of the count, see the guide),
            ``relaxed_coordinates`` and ``fiber_coordinates`` (the exponentials and logarithms that
            replace coordinates), ``observer`` (the report of the count by observer forms),
            ``experiments`` (the number of experiments, the orders, the count and the certificate
            ``first_integrals`` of the premise, or, under ``why``, the reason why the route does not
            apply) and ``limits``.

        Raises
        ------
        ValueError
            For a result with ``scalings_only``, a direction not removed by the reduction, unknown
            inputs together with events, switches, ``equilibrate`` or more than one condition,
            switches or known inputs under ``equilibrate``, resting balances without a steady-state
            parametrization, and a term of the model that cannot be rewritten in rational form.
        MsolveMissingError
            If msolve is not found (:func:`install_msolve`).

        Notes
        -----
        The global analysis is bounded by the work limits above and by further fixed caps on orders,
        points and candidates. No time limit is applied, so that the result does not depend on the
        machine. A count or a proof that reaches a limit ends without a result, and
        ``info["limits"]`` or the certificate states the limit and the corresponding value.
        """
        from .detection import work

        limits = {
            "msolve_work": msolve_work,
            "msolve_terms": msolve_terms,
            "search_entries": search_entries,
            "elimination_terms": elimination_terms,
        }
        for k, v in limits.items():
            if v is not None and (isinstance(v, bool) or not isinstance(v, (int, float)) or v < 1):
                raise InputError(f"`{k}` must be a positive number, not {v!r}")
        with work.msolve_memory(memory), work.caps(**limits), work.analysis():
            return self._discrete(order, points, cores, experiments)

    def _discrete(self, order, points, cores, experiments=None):
        from .detection.discrete import analyze

        if self.model is None or self.identifiable is None:
            raise ValueError("discrete() needs a result of detect() on a Model")
        if not self.identifiable:
            from .detection.relax import terms_of_states

            obs = self.model.observables
            relaxed = None
            if isinstance(obs, dict) and terms_of_states(self.model.odes, obs):
                # the relaxed model is rational: the directions reduce there, without a reduction of this model
                try:
                    out = self._relaxed_discrete(
                        ValueError("discrete() needs a model rational in the states"),
                        order=order,
                        points=points,
                        cores=cores,
                    )
                    if not (out["info"].get("certificate") or {}).get("relaxed_why"):
                        if _level_rank(out) >= _level_rank({"info": {"certificate": {"level": "verified"}}}):
                            return out
                        relaxed = out
                except ValueError:
                    pass
            # the continuous symmetries first: the reduced model has a finite fiber
            try:
                red = self._reduced_detection()
            except ValueError as exc:
                if relaxed is not None:
                    return self._keep_discrete(relaxed)
                from .detection.rationalize import _blocking
                from .sym.parse import model_sympify

                obs = self.model.observables
                texts = list(self.model.odes.values()) + (list(dict(obs).values()) if isinstance(obs, dict) else [])
                if all(_blocking(model_sympify(str(t))) is None for t in texts):
                    raise
                # a direction the reduction does not remove can be a scaling of the relaxed model
                return self._relaxed_discrete(exc, order=order, points=points, cores=cores, experiments=experiments)
            out = red.discrete(order=order, points=points, cores=cores, experiments=experiments)
            if relaxed is not None and _level_rank(relaxed) > _level_rank(out):
                return self._keep_discrete(relaxed)
            out["info"]["reduced"] = {
                "trafo": red.model.trafo,
                "fixed": list(red.model.fixed or []),
                "coordinates": list(red.info["coordinates"]),
                "section": getattr(red, "_section", None),
            }
            return self._keep_discrete(out)
        coords = list(self.info["coordinates"])
        from .detection.rationalize import NotRationalError

        try:
            # the jets of known inputs reach past the highest order the count may take
            parts, rw = self._fiber_parts(int(order or 2 * len(coords)), "discrete()")
        except NotRationalError as exc:
            return self._relaxed_discrete(exc, order=order, points=points, cores=cores, experiments=experiments)
        st = self.info.get("settings") or {}
        positive = st.get("positive", True)
        rest = rw.get("rest")
        if rest is not None:
            coords = list(rest["coordinates"])
            if positive is not True:
                # a resting value holds the sign of the state; a coordinate solved in exchange holds none
                old = [str(x) for x in declared(positive)[0] or ()] + [str(x) for x in declared(positive)[1]]
                positive = [p for p in old if p not in rest["exchanged"]] + [
                    r for x, r in rest["rest"].items() if x.split("@")[0] in old
                ]
        if rw["logs"] and positive is not True:
            # X = b^theta is positive whatever the domain of theta
            positive = list(declared(positive)[0] or ()) + [str(x) for x in declared(positive)[1]] + list(rw["logs"])
        relaxed_c = {r["to"]: r["from"] for r in rw["rewrites"] if r.get("rewrite") == "relaxed coordinate"}
        if relaxed_c:
            # an exponential of the coordinates is a new positive coordinate
            coords = list(coords) + list(relaxed_c)
            if positive is not True:
                positive = list(declared(positive)[0] or ()) + [str(x) for x in declared(positive)[1]] + list(relaxed_c)
        from .sym.msolve import msolve_threads

        with msolve_threads(cores):
            out = analyze(
                parts,
                coords,
                positive,
                rw["states"],
                order=order,
                start=self.info.get("lie_order_used"),
                points=points,
                inputs=[str(u) for u in getattr(self.model, "known_inputs", None) or []],
                experiments=experiments,
            )
        out["info"]["limits"] = [
            "the counts are at random points: the count over the algebraic closure modulo "
            "a prime, the real count at rational points"
        ] + out["info"]["limits"]
        out["info"]["rewrites"] = rw["rewrites"]
        if rest is not None:
            self._rest_exchanged(out, rest)
        if relaxed_c:
            self._relaxed_coordinates(out, relaxed_c)
        if any(part.get("any_events") for part in parts):
            # the coefficients after an event are left out, so a count bounds the fiber from above only
            info = out["info"]
            cert = info.get("certificate") or {}
            info["limits"].append(
                "with switches and events, the coefficients after an event do not enter: a count bounds the fiber "
                "from above"
            )
            if cert.get("level") == "excess":
                cert["level"] = "open"
        if rw["eliminated"]:
            out["info"]["eliminated"] = {x: v.replace("**", "^") for x, v in rw["eliminated"].items()}
            free = [t for t in self.model.totals or {} if t in set(coords)]
            if free:
                # the domain of a free total holds the total, not the species solved through it
                out["info"]["limits"].append(
                    "the totals " + ", ".join(free) + " are coordinates; the domain holds them in their declared "
                    "signs, not the species " + ", ".join(rw["eliminated"]) + " solved through them "
                    "(info['discrete']['eliminated']), so count_domain stands only at 1"
                )
                if (out["info"].get("count_domain") or 1) > 1:
                    out["info"]["count_domain"] = None
        if rw["logs"]:
            from .detection.rationalize import report_given

            report_given(out, rw["logs"])
        return self._keep_discrete(out)

    def _rest_exchanged(self, out, rest):
        """The result of discrete() mapped back from the steady-state parametrization."""
        # the solved coordinates map the coordinates injectively into it, so a count of one there is one here;
        # other counts and the maps stay in the parametrization
        info = out["info"]
        cert = info.get("certificate") or {}
        info["rest_exchange"] = rest
        if rest.get("kind") == "root":
            info["limits"].append(
                "the start "
                + ", ".join(rest["rest"].values())
                + f" holds {rest['root']} and is a coordinate in place of "
                + ", ".join(rest["exchanged"])
                + ", solved from it (info['discrete']['rest_exchange']); the count is that of this parametrization, "
                "and the domain does not hold the coordinates solved in exchange in their declared signs"
            )
        else:
            info["limits"].append(
                "under equilibrate the resting values "
                + ", ".join(rest["rest"].values())
                + " are coordinates in place of "
                + ", ".join(rest["exchanged"])
                + ", solved from the balances (info['discrete']['rest_exchange']); the count is that of this "
                "parametrization, and the domain does not hold the coordinates solved in exchange in their declared "
                "signs"
            )
        cert.setdefault("proven", []).append(
            "the coordinates solved in exchange, or for a value log(E) the exponential, are rational functions of "
            "the steady-state parametrization, so the values of the coordinates with the output of a generic point "
            "map injectively into the fiber of the parametrization"
        )
        info["count_domain"] = None
        if info.get("count") != 1:
            # a map of the parametrization need not keep the resting state the model starts from
            cert["rest_why"] = (
                "the count in the steady-state parametrization is not one, and the maps of the count are not "
                "mapped back"
            )
            if cert.get("level") in ("exact", "verified", "checked"):
                cert["level"] = "open"
            info["count_final"] = False

    def _relaxed_coordinates(self, out, relaxed):
        """The result of discrete() with the exponentials of the coordinates as the new coordinates `relaxed`."""
        import sympy as spy

        from .sym.parse import model_sympify

        info = out["info"]
        cert = info.get("certificate") or {}
        info["relaxed_coordinates"] = dict(relaxed)
        cert.setdefault("proven", []).append(
            "the values of the coordinates with the output of a generic point, with the exponentials "
            + ", ".join(relaxed.values())
            + " at their values, are points of the fiber with these as coordinates, and these points are generic "
            "outside a null set of the coordinates (info['discrete']['relaxed_coordinates'])"
        )

        def keeps(sym):
            m = {spy.Symbol(k): model_sympify(v) for k, v in (sym.get("map") or {}).items()}
            for w, e in relaxed.items():
                if spy.Symbol(w) in m:
                    return False
                ex = model_sympify(e)
                if spy.simplify(ex.xreplace(m) - ex) != 0:
                    return False
            return True

        if info.get("count") == 1 or all(keeps(s) for s in out["symmetries"] if s.get("level") == "exact"):
            return
        cert["relaxed_why"] = "an exact map moves a new coordinate in place of an exponential, or the exponential"
        if cert.get("level") in ("exact", "verified", "checked"):
            cert["level"] = "open"
        info["count_final"] = False

    def _keep_discrete(self, out):
        """Store the result `out` of discrete() on this result and return it."""
        self.info["discrete"] = out["info"]
        self.discrete_symmetries = self._raw["discrete_symmetries"] = out["symmetries"]
        # a reduction computed before holds no discrete symmetries
        self.__dict__.pop("_reductions", None)
        return out

    def _relaxed_discrete(self, exc, **opts):
        """Compute discrete() on the relaxed model of detection.relax: the count of that model, modulo the continuous
        directions, bounds the count of the model, which is proven where the new coordinates are absorbed or
        independent and the maps preserve the starts of the new states (docs/method/global.rst, "Rational form of the
        fiber")."""
        from .detection.discrete import add_premise
        from .detection.relax import (
            affine_on_orbits,
            independent_leaves,
            keeps_leaves,
            monotone_on_orbits,
            private_leaves,
            relax,
            scalings_keep_leaves,
        )

        if getattr(self, "_relaxed", False):
            # a relaxed model is not relaxed again
            raise exc
        m = self.model
        st = self.info.get("settings") or {}
        obs = m.observables
        equil = bool(st.get("equilibrate"))
        if (
            (m.events and not equil)
            or m.conditions
            or isinstance(obs, (list, tuple))
            or isinstance(m.trafo, (list, tuple))
            or self.info.get("switching")
            or (equil and (m.known_inputs or set(m.trafo or {}) & set(m.odes)))
        ):
            raise exc
        coords = list(self.info["coordinates"])
        odes, trafo, positive, events, chart = m.odes, m.trafo, st.get("positive", True), None, None
        try:
            if equil:
                # the resting values inside transcendental terms become coordinates
                from .detection.restchart import rest_chart

                chart = rest_chart(
                    m.odes,
                    dict(obs),
                    list(m.inputs or []),
                    coords,
                    positive,
                    list(m.fixed or []),
                    m.events or [],
                    m.trafo or {},
                )
                odes, obs, trafo, positive = chart["odes"], chart["observables"], chart["trafo"], chart["positive"]
                coords, events = chart["coordinates"], chart["events"] or None
            rx = relax(odes, dict(obs), trafo, coords, list(m.known_inputs or []), positive)
        except ValueError as err:
            raise ValueError(f"{exc}; the relaxation does not apply: {err}") from None
        fixed = [p for p in m.fixed or [] if p not in rx["dropped"]] + rx["known"]
        mr = Model(
            rx["odes"],
            rx["observables"],
            trafo=rx["trafo"],
            known_inputs=rx["inputs"],
            fixed=fixed,
            positive=rx["positive"],
            events=events,
        )
        r = _detect(mr, positive=rx["positive"], engine=st.get("engine", "modular"), reconstruct=True)
        r._relaxed = True
        out = r.discrete(**opts)
        info = out["info"]
        cert = info.get("certificate") or {}
        syms = r._raw.get("symmetries") or []
        why = scalings_keep_leaves(syms, rx["leaves"], rx["dropped"], rx["positive"]) if not r.identifiable else None
        affine = why is not None and affine_on_orbits(syms, rx["leaves"], rx["dropped"], rx["positive"]) is None
        monotone = (
            why is not None
            and not affine
            and monotone_on_orbits(syms, rx["leaves"], rx["dropped"], rx["positive"]) is None
        )
        if affine or monotone:
            why = None
        moved = {n for s in r._raw.get("symmetries") or [] for n in s.get("support") or []}
        free = [lf for lf in rx["leaves"] if lf["absorbs"] is None and lf["name"] not in moved]
        kinds = {lf["kind"] for lf in free}
        premise = None
        if (
            free
            and not (len(kinds) == 1 and kinds <= {"exp", "log"} and independent_leaves(free, coords))
            and not private_leaves(free, coords)
        ):
            premise = (
                "the starts of the new states " + ", ".join(lf["name"] for lf in free) + " are algebraically "
                "independent over the rational functions of the coordinates"
            )
        keep = [s for s in out["symmetries"] if s.get("level") == "exact"]
        lost = [s for s in keep if not keeps_leaves(s.get("map") or {}, rx["leaves"], rx["dropped"])]
        count = info.get("count")
        if why is None and lost and count != 1:
            why = "an exact map of the relaxed model moves a new coordinate or a coordinate the new states start from"
        info["relaxed"] = {
            "rewrites": rx["rewrites"],
            "dropped": rx["dropped"],
            "premise": premise,
            "why": why,
            "leaves": [
                {
                    "name": lf["name"],
                    "kind": lf["kind"],
                    "start": str(lf["value"]).replace("**", "^"),
                    "absorbs": lf["absorbs"],
                }
                for lf in rx["leaves"]
            ],
            "model": {"odes": rx["odes"], "observables": rx["observables"], "trafo": rx["trafo"]},
            "rest_exchange": None if chart is None else {"rest": chart["rest"], "exchanged": chart["exchanged"]},
            "coordinates": list(r.info.get("coordinates") or []),
        }
        info["limits"] = list(info.get("limits") or []) + [
            "the count is that of the relaxed model, in the coordinates of that model: each non-rational term of the "
            "states is a new state times or plus a new coordinate, the value of the term at the start "
            "(info['discrete']['relaxed'])"
        ]
        if chart is not None:
            info["limits"].append(
                "under equilibrate the count is over the points of the resting set, in the steady-state "
                "parametrization where the resting values "
                + ", ".join(chart["rest"].values())
                + " are coordinates in place of "
                + ", ".join(chart["exchanged"])
                + " (info['discrete']['relaxed']['rest_exchange']); the counts in the "
                "domain do not hold these in their declared signs"
            )
        if why is not None:
            # the count of the relaxed model bounds nothing here
            info["relaxed"]["count"], info["count"] = count, None
            info["count_domain"] = None
            cert["relaxed_why"] = why
            if cert.get("level") in ("exact", "verified", "checked"):
                cert["level"] = "open"
            info["count_final"] = False
        elif premise is not None:
            # with the premise of the count of the relaxed model
            add_premise(cert, "independent_starts", premise)
        cert.setdefault("proven", []).append(
            "the values of the coordinates with the output of a generic point map injectively into the fiber of the "
            "relaxed model modulo the continuous directions"
        )
        if affine:
            cert["proven"].append(
                "the conditions that tie the new coordinates to their starts are affine in the parameters of the "
                "continuous directions on every orbit, so an orbit meets the starts in a connected set"
            )
        if monotone:
            cert["proven"].append(
                "the conditions that tie the new coordinates to their starts have rates along the continuous "
                "directions whose principal minors keep one sign on the domain, so an orbit meets the starts in the "
                "domain in one point at most (Gale and Nikaido)"
            )
            info["limits"].append(
                "the count of the relaxed model bounds the points of the fiber in the domain, where the conditions "
                "of the new coordinates are monotone along the continuous directions"
            )
        for s in out["symmetries"]:
            if s.get("map"):
                s["relaxed"] = True
        return self._keep_discrete(out)

    def _reduced_detection(self):
        """The detection on the model reduced by :meth:`reduce`, which must be locally identifiable."""
        st = self.info.get("settings") or {}
        res = self
        if any(d.get("level") == "open" for d in self.symmetries):
            res = _detect(
                self.model,
                positive=st.get("positive", True),
                engine=st.get("engine", "modular"),
                equilibrate=bool(st.get("equilibrate")),
                free_initial=self._free_initial,
                reconstruct=True,
            )
        # a rational trafo keeps the reduced model rational: a section met once is a reparametrization where it
        # solves so
        with state.options(section_charts=True):
            red = reduce(res).to_dict()
        if red.get("remaining"):
            raise ValueError(
                "discrete() needs a reduction that removes every direction; directions remain: "
                + ", ".join(str(d) for d in red["remaining"])
            )
        m, why = _reduced_copy(self.model, red, res.gauge, bool(st.get("equilibrate")))
        if why is not None:
            raise ValueError("discrete(): " + why)
        r = _detect(
            m,
            positive=_reduced_positive(st.get("positive", True), red, list(m.odes)),
            engine=st.get("engine", "modular"),
            equilibrate=bool(st.get("equilibrate")),
            free_initial=res._free_initial,
        )
        if not r.identifiable:
            raise ValueError("discrete(): the reduced model is not locally identifiable")
        r._section = red.get("trafo")
        r._relaxed = getattr(self, "_relaxed", False)
        return r

    def _fiber_parts(self, order, what, switches=True):
        """The conditions of the model as the parts of the prolonged model: per condition the segments between the
        events at given times, with the trafo and the grid cells applied, the start at rest under equilibrate, the
        events at the start in the initial values, the clock and the jets of the known inputs; restricted to the
        states on which the observables depend. Returns (parts, the rewrites), or None for switches with `switches`
        False; raises a NotRationalError for a term that no rewrite makes rational."""
        from .detection.conditions import (
            Grid,
            as_events,
            at_time,
            compose_event,
            initial_value_split,
            num_str,
            time_value,
        )
        from .detection.core import _input_jets
        from .detection.discrete import observed_states
        from .errors import SYMPY_FAILS
        from .rexpr import get_symbols, replace_symbols
        from .sym.switching import _SWITCHY

        m = self.model
        st = self.info.get("settings") or {}
        unknown = [str(w) for w in m.unknown_inputs or []]
        if unknown and what != "discrete()":
            raise ValueError(f"{what} handles no unknown inputs")
        equil = bool(st.get("equilibrate"))
        if equil and getattr(m, "known_inputs", None):
            raise ValueError(f"{what} handles no known inputs under equilibrate")
        f0 = {str(k): str(v) for k, v in dict(m.odes).items()}
        obs = m.observables
        events = as_events(m.events) or []
        recon = {}
        if st.get("reduce_cq") and st.get("eliminated"):
            # the model on the level sets of the totals, as the detection read it: the totals are parameters
            from .detection.cq import reduced_by_totals

            f0, obs, events, recon = reduced_by_totals(f0, obs, events, m.totals, st["eliminated"])
        from .detection.clock import clock_events

        # a switch on the clock alone is an indicator state set by an event at the time of the switch
        gs = list(obs) if isinstance(obs, (list, tuple)) else [dict(obs)]
        clock = clock_events(f0, gs, list(get_symbols(list(f0.values()))), st.get("positive", True))
        clock_starts = {}
        if clock is not None:
            f0, gs, clock_starts, clock_ev = clock
            obs = gs if isinstance(obs, (list, tuple)) else gs[0]
            events = list(events) + [{**e, "root": None} for e in clock_ev]
        states = list(f0)
        obs_list = list(obs) if isinstance(obs, (list, tuple)) else None
        texts = list(f0.values()) + [str(v) for o in (obs_list or [obs]) for v in dict(o).values()]
        roots = [e for e in events if e.get("root") is not None]
        hy = None
        if (self.info.get("switching") and clock is None) or roots or any(_SWITCHY.search(v) for v in texts):
            if not switches:
                return None
            hy = self._switches(f0, obs, events, what)
            if isinstance(hy, dict):
                # the declared signs decide every switch
                f0, obs, hy = dict(hy["f"]), hy["g"], None
                obs_list = list(obs) if isinstance(obs, (list, tuple)) else None
            elif hy is not None and equil:
                raise ValueError(f"{what} handles switches without equilibrate")
            elif hy is not None and any(e.get("root") is None for e in events) and what != "discrete()":
                # the root events are part of the switches; events at given times are not
                raise ValueError(f"{what} handles switches without events")
        events = [e for e in events if e.get("root") is None]
        bad = [e["var"] for e in events if e["var"] not in f0]
        if bad:
            raise ValueError(f"{what} handles events on states, not on {bad[0]}")
        grid = Grid.from_any(m.conditions)
        trafos = list(m.trafo) if isinstance(m.trafo, (list, tuple)) else None
        K = max(1, grid.nrow if grid is not None else 0, len(trafos or []), len(obs_list or []))
        rows = (grid.rows if grid is not None and grid.rows else None) or [str(c + 1) for c in range(K)]
        inputs = set(m.inputs or [])
        per = []
        chart = {}
        for c in range(K):
            g = {str(k): str(v) for k, v in dict(obs_list[c] if obs_list else obs).items()}
            # one simultaneous substitution as in the detection: the trafo, then the cells of the grid
            tr = {
                str(k): num_str(replace_symbols(list(recon), list(recon.values()), str(v)) if recon else v)
                for k, v in dict((trafos[c] if trafos else m.trafo) or {}).items()
                if str(k) not in recon
            }
            tr = initial_value_split([tr], list(f0), taken=list(g))["trafos"][0]
            tr.update(clock_starts)
            sub = {k: v for k, v in tr.items() if k not in f0}
            cells = (
                {}
                if grid is None
                else {col: replace_symbols(list(sub), list(sub.values()), grid.cell(c, col)) for col in grid.colnames()}
            )
            steps = [s for s in (sub, {col: v for col, v in cells.items() if col not in f0}) if s]

            def apply(e, steps=steps):
                for s in steps:
                    e = replace_symbols(list(s), list(s.values()), e)
                return e

            ev = []
            for e in events:
                if e.get("cond") is None or c in e["cond"]:
                    t = apply(str(e["time"]))
                    # an event value reads the clock at the event time
                    ev.append(
                        {"var": e["var"], "method": e["method"], "time": t, "value": at_time(apply(str(e["value"])), t)}
                    )
            per.append((g, tr, cells, apply, ev))
        # each condition starts at zero or at the earliest event that comes before
        nums = [time_value(e["time"]) for *_, ev in per for e in ev]
        t0 = min([t for t in nums if t is not None] + [0])
        start = num_str(t0)
        known = [str(u) for u in getattr(m, "known_inputs", None) or []]
        rest_ic = {}
        if equil:
            rest_ic, chart = self._resting_starts(per, f0, inputs, start, what)
        parts = []
        for c, (g, tr, cells, apply, ev) in enumerate(per):
            regimes = self._regimes(hy, c, apply, tr, cells, inputs, start, what) if hy is not None else None
            fc = f0
            if regimes is not None:
                # the condition runs in the regime of the start; each allowed regime is a copy with a free start
                fc, g = regimes[0]["f"], regimes[0]["g"]
            g = {k: apply(v) for k, v in g.items()}
            f = {k: apply(fc[k]) for k in observed_states(fc, g, ev)}
            # inputs start at zero
            ic = {x: "0" if x in inputs else at_time(apply(tr.get(x, cells.get(x, x))), start) for x in f}
            if equil:
                ic = rest_ic[c]
            # an event on a state the observables do not depend on changes nothing
            ev = [e for e in ev if e["var"] in f]
            first = [e for e in ev if time_value(e["time"]) is not None and time_value(e["time"]) <= t0]
            later = [e for e in ev if e not in first]
            # the values of the events at the start read the initial values before them
            pre = dict(ic)
            for e in first:
                v = replace_symbols(list(pre), [f"({x})" for x in pre.values()], e["value"])
                ic[e["var"]] = compose_event(ic[e["var"]], e["method"], v)
            if all(time_value(e["time"]) is not None for e in later):
                keys = [num_str(t) for t in sorted({time_value(e["time"]) for e in later})]

                def key(e):
                    return num_str(time_value(e["time"]))
            else:
                # with an event time given in parameters, the list of events sets their order
                keys = list(dict.fromkeys(e["time"] for e in later))

                def key(e):
                    return e["time"]

            if known:
                # a known input is a chain of jets whose values are known symbols, long enough for the gaps
                taken = set(get_symbols(list(f.values()) + list(g.values()))) | set(f)
                f, jets = _input_jets(f, known, 2 * order + 12, taken)
                ic.update({x: x for names in jets.values() for x in names})
            free_jets = {}
            if unknown:
                # an unknown input is a chain of jets with free starts, unknowns of the fiber but no coordinates
                from .detection.uinputs import unknown_chain

                f, ic, free_jets = unknown_chain(
                    f, g, ic, unknown, 2 * order + 12, hy is not None or bool(ev) or equil or K > 1, what
                )
            # the clock advances at rate one from the start
            f["time"], ic["time"] = "1", start
            one_seg = K == 1 and not keys
            segs = [{"f": f, "g": g, "ic": ic, "t": start, "label": "" if one_seg else f"{rows[c]}:"}]
            if free_jets:
                segs[0]["inputs"], segs[0]["input_of"] = list(free_jets), free_jets
            groups = [[{k: e[k] for k in ("var", "method", "value")} for e in later if key(e) == t] for t in keys]
            if regimes is None:
                for t, evs in zip(keys, groups):
                    segs.append({"f": f, "g": g, "events": evs, "t": t, "label": f"{rows[c]}@{t}:"})
            parts.append({"segments": segs})
            if regimes is not None and groups:
                # with switches the regime at an event is not known: the condition gives the coefficients at the
                # start only, and every map must keep each event in every regime
                parts[-1]["any_events"] = groups
            n0 = len(parts) - 1
            # a copy switched into a regime across a surface to an allowed neighbor starts on that surface
            for k, r in enumerate(regimes or []):
                gr = {y: apply(v) for y, v in r["g"].items()}
                # the copy starts on the surface it crosses, so the states the surface reads belong to it
                on_read = {f"_on{j}": apply(r["surfaces"][j]) for j in r["entries"]}
                fr = {x: apply(r["f"][x]) for x in observed_states(r["f"], {**gr, **on_read}, [])}
                icr = {x: None for x in fr}
                if known:
                    # the input is known at the switch as well: the jets take known values
                    taken = set(get_symbols(list(fr.values()) + list(gr.values()))) | set(fr)
                    fr, jets_r = _input_jets(fr, known, 2 * order + 12, taken)
                    icr.update({x: x for names in jets_r.values() for x in names})
                # the clock of a copy starts at the unknown time of the switch: a state only where read
                read = list(fr.values()) + list(gr.values()) + [r["surfaces"][j] for j in r["entries"]]
                if "time" in get_symbols(read):
                    fr["time"], icr["time"] = "1", None
                for j in r["entries"]:
                    on = apply(r["surfaces"][j])
                    parts.append(
                        {
                            "segments": [
                                {
                                    "f": fr,
                                    "g": gr,
                                    "ic": icr,
                                    "on": on,
                                    "t": start,
                                    "label": f"{rows[c]}~{k + 1}|{j + 1}:",
                                }
                            ]
                        }
                    )
            if regimes is not None:
                for part in parts[n0:]:
                    part["surfaces"] = [apply(q) for q in regimes[0]["surfaces"]]
                    if groups:
                        part["any_events"] = groups
        coords = list(self.info.get("coordinates") or ())
        if not chart:
            from .detection.restchart import root_chart

            # starts with the square root of a polynomial: the start of one state in exchange for a coordinate
            chart = root_chart(parts, coords, st.get("positive", True), list(m.fixed or [])) or {}
        if chart:
            # the coordinates solved from the balances in exchange for the resting values
            ex = {str(p): f"({v})" for p, v in chart["exchanged"].items()}

            def swap(e):
                return None if e is None else replace_symbols(list(ex), list(ex.values()), str(e))

            for part in parts:
                for seg in part["segments"]:
                    seg["f"] = {k: swap(v) for k, v in seg["f"].items()}
                    seg["g"] = {k: swap(v) for k, v in seg["g"].items()}
                    if "ic" in seg:
                        seg["ic"] = {k: swap(v) for k, v in seg["ic"].items()}
                    for e in seg.get("events") or []:
                        e["value"] = swap(e["value"])
            coords = [c for c in coords if c not in ex] + [str(r) for r in chart["rest"].values()]
        from .detection.rationalize import NotRationalError, rationalize

        try:
            parts, rewrites, logs = rationalize(parts, coords, states, relax_coordinates=what == "discrete()")
        except NotRationalError:
            raise
        except SYMPY_FAILS as exc:
            raise ValueError(f"{what} needs a model rational in the states and coordinates") from exc
        rest = None
        if chart:
            rest = {
                "rest": {str(x): str(r) for x, r in chart["rest"].items()},
                "exchanged": {str(p): str(v).replace("**", "^") for p, v in chart["exchanged"].items()},
                "coordinates": coords,
            }
            if chart.get("kind") == "root":
                rest.update(kind="root", root=chart["root"])
        return parts, {"rewrites": rewrites, "logs": logs, "states": states, "eliminated": recon, "rest": rest}

    def _resting_starts(self, per, f0, inputs, start, what):
        """({condition: {state: resting value}}, chart) of conditions `per` at rest with zero inputs at the start."""
        from .detection.conditions import at_time
        from .detection.discrete import NoClosedRestError, observed_states, resting_exchange, resting_start

        st = self.info.get("settings") or {}
        positive = st.get("positive", True)
        cset = set(self.info.get("coordinates") or ())
        out, hard, texts, first = {}, [], [], None
        for c, (g, tr, cells, apply, ev) in enumerate(per):
            g = {k: apply(v) for k, v in g.items()}
            f = {k: apply(f0[k]) for k in observed_states(f0, g, ev)}
            ic = {x: "0" if x in inputs else at_time(apply(tr.get(x, cells.get(x, x))), start) for x in f}
            texts += list(f.values()) + list(g.values()) + list(ic.values()) + [e["value"] for e in ev]
            try:
                out[c] = resting_start(f, ic, inputs, cset, positive, self._free_initial or ())
            except ValueError as exc:
                if what != "discrete()" or not isinstance(exc, NoClosedRestError):
                    raise
                first = first or exc
                hard.append((c, f, ic))
        if not hard:
            return out, {}
        try:
            ics, chart = resting_exchange(
                [(f, ic) for _, f, ic in hard],
                inputs,
                cset,
                list(self.model.fixed or []),
                positive,
                texts,
                self._free_initial or (),
            )
        except ValueError as err:
            raise ValueError(f"{first}; no steady-state parametrization: {err}") from None
        out.update({c: ic for (c, _, _), ic in zip(hard, ics)})
        return out, chart

    def _switches(self, f, obs, events, what):
        """The model in terms of the indicators of the undecided switches (sym.switching.Hybrid), a dict where the
        declared signs decide all switches, or None."""
        from .errors import InapplicableError
        from .sym.switching import hybrid_model

        st = self.info.get("settings") or {}
        try:
            hy = hybrid_model(f, obs, st.get("positive", True), events=events, inputs=list(self.model.inputs or []))
        except InapplicableError as exc:
            raise ValueError(f"{what}: {exc}") from None
        if hy is not None and not isinstance(hy, dict) and "param" in hy.kind:
            raise ValueError(f"{what} handles no switch on the parameters alone, which puts the model in one regime")
        return hy

    def _regimes(self, hy, c, apply, tr, cells, inputs, start, what):
        """The regimes of condition c, beginning with the regime at the start: per regime the right-hand sides and
        observables with the indicators set, and the switching surfaces. The start regime is determined at a random
        point."""
        import random

        import sympy as spy

        from .detection.conditions import at_time
        from .sym.parse import model_sympify
        from .sym.switching import BACK, to_str

        conds = (self.info.get("switching") or {}).get("conditions") or []
        allowed = (
            (conds[c] if c < len(conds) else {}).get("regimes")
            or (self.info.get("switching") or {}).get("regimes")
            or []
        )
        n = len(hy.sw.funcs)
        side = {hy.text(j, sgn): (j, int(sgn > 0)) for j in range(n) for sgn in (1, -1)}
        out = []
        for reg in allowed:
            hit = [side.get(t) for t in reg]
            if None in hit or len({j for j, _ in hit}) != n:
                raise ValueError(f"{what}: the regime {', '.join(reg)} does not decide every switch")
            assign = {hy.sw.ind[j]: v for j, v in hit}

            def text(e, assign=assign):
                return to_str(e.xreplace(assign).xreplace(BACK))

            out.append(
                {
                    "f": {x: text(e) for x, e in hy.f.items()},
                    "g": {y: text(e) for y, e in hy.g[c if hy.g_list else 0].items()},
                    "sides": [v for _, v in sorted(hit)],
                }
            )
        surfaces = [to_str(q.xreplace(BACK)) for q in hy.sw.funcs]
        # the sides of the start at a random point of the domain
        rng = random.Random(f"{c}:{','.join(surfaces)}")
        ic = {
            x: model_sympify(at_time(apply(tr.get(x, cells.get(x, x))), start)) if x not in inputs else spy.Integer(0)
            for x in hy.f
        }
        sides = []
        for q in surfaces:
            e = model_sympify(apply(q)).xreplace({spy.Symbol(x): v for x, v in ic.items()})
            e = e.xreplace({s: spy.Rational(rng.randint(1, 60), rng.randint(1, 12)) for s in e.free_symbols})
            if e == 0:
                raise ValueError(f"{what}: the start of condition {c + 1} lies on the switching surface {q} = 0")
            sides.append(1 if bool(e > 0) else 0)
        first = [r for r in out if r["sides"] == sides]
        if not first:
            raise ValueError(f"{what}: the start of condition {c + 1} lies in a regime that is not allowed")
        # the surfaces across which an allowed neighbor switches into a regime
        allowed_sides = [tuple(r["sides"]) for r in out]
        for r in out:
            r["surfaces"] = surfaces
            r["entries"] = [
                j for j in range(n) if tuple(1 - v if i == j else v for i, v in enumerate(r["sides"])) in allowed_sides
            ]
        return first + [r for r in out if r is not first[0]]

    def reduce(self, **kwargs):
        """Apply :func:`reduce` to this result; `kwargs` are passed to that function.

        A repeated call with the same arguments returns a copy of the reduction already computed.

        Returns
        -------
        Reduction
        """
        memo = self.__dict__.setdefault("_reductions", {})
        key = repr(sorted(kwargs.items()))
        if key not in memo:
            memo[key] = reduce(self, **kwargs).to_dict()
        return Reduction(copy.deepcopy(memo[key]))

    def to_dict(self):
        """Return the raw result.

        Returns
        -------
        dict
            Nested dicts and lists.
        """
        return self._raw


class Reduction:
    """Result of :func:`reduce`: the reparametrized model with the invariants of the directions as new parameters.

    Attributes
    ----------
    trafo : dict or None
        Parameter transformation over all coordinates; ``None`` without directions. An entry named
        in a condition grid is inserted into the cells of the grid. Under ``equilibrate`` an entry
        named like a state fixes the corresponding resting value, which is passed to a model in
        ``fixed`` when it is a number.
    blocks : list of dict
        One entry per set of coupled directions, with ``labels``, ``support``, ``kind`` (that of the
        directions, ``"curved"`` where they differ), ``status``
        (``"reduced"``, ``"fixed"`` when ``fixed`` removes the scaling, ``"invariant_only"`` when no
        section is certified, ``"unresolved"``), ``stage`` (the invariant search that yielded the
        reduction), ``level``, ``generator_level``, ``unproven`` (the unproven claims on the section
        of the block), ``pins`` and, with ``zero_limits``, ``zero_compatibility``. A scaling block
        contains the pinned coordinates as ``transversal`` and, as ``choices``, the sets of
        coordinates that can be pinned instead. A general block contains ``invariants``
        and ``new_parameters`` (the invariant denoted by each ``q_<k>``); a curved one also
        ``section``, ``solved_domain``, ``count``, ``injective`` (every orbit intersects the section
        at most once; not claimed on a face) and ``reach`` (every level set of the invariants is one
        orbit); ``excluded``, where present, specifies the points for which neither property is
        claimed, since the directions of the block vanish there. ``coverage`` is ``"partial"`` when
        the section covers part of the positive orthant only; ``sign_conditions`` then lists the
        entries without a positivity certificate as conditions on the new parameters, and the trafo
        covers the orbits on which these conditions are satisfied. A face section (``face``)
        contains ``face_why``, the reason why continuity of the model up to the face is not
        established (``None`` when it is), and ``face_level``. ``implicit_parameters`` lists the
        new parameters that are defined by an equation, ``certificates`` the steps of the proof, and
        ``reason`` the reason why a block is not reduced; ``split`` names the invariant whose
        sign decides the face through which the orbits leave the domain. A block of directions absorbed by
        unknown inputs contains ``inputs``: the inputs (``absorb``), the ``proof`` (``"inversion"``
        with the ``determinant``, or ``"lift"`` with the components of the lift per direction) and
        the ``condition`` under which the section reproduces the output of a point. ``internal``
        contains entries of the report that are not part of the documented result.
    removed, remaining : list of str
        Labels of the directions.
    dependent : list of str
        Labels of listed directions that depend on the others and require no reduction.
    alternatives : list of dict
        The reparametrizations of the other valid choices of the fixed coordinates, each with
        ``trafo``, ``pins``, ``removed``, ``remaining`` and ``rational``; the returned one has the
        best level and removes the largest number of directions, with preference for
        reparametrizations without ``sign_conditions``, then for those that cover the whole domain,
        then for a rational trafo. The branches of a discrete symmetry are also listed, with
        ``branch`` and ``unproven`` in place of ``pins`` and ``rational``.
    partial : list of str
        Removed directions whose reparametrization covers only part of the domain: some positive
        coordinates have no positive preimage in the new parameters.
    level : str
        The lowest level of the reduced blocks: ``"exact"``, ``"verified"``, ``"checked"``
        or ``"open"``, the last when a claim of a section is not proven.
    assumptions : dict
        The assumptions of the reduction: ``domain`` (the declared positive coordinates, ``True``
        for all) and ``starts`` (the sides of switches declared at the start by ``regimes``, per
        condition), together with ``error_bound``, the probability that a verified closed form or
        rank of the detection is wrong (``None`` without one).
    checks : dict
        ``pins`` and ``invariants``: whether every pin is satisfied under the trafo and every
        invariant of a block maps to the new parameter of the invariant, over Q (``failed`` lists
        the others), and ``why`` the reason where SymPy failed; ``loop``: the closed loop of
        ``reduce(check=True)``, with the number of directions of the reduced model, the expected
        number, the ``rank_status`` of that detection, ``ok`` (``None`` where the loop could not be
        performed) and ``reason``.
    status, message : int, str
        Whether every direction is removed and every statement is exact or verified, and the reason;
        the values are those of :class:`Symmetries`.
    errors : list of str
        Exceptions that the reduction recorded as failed routes, such as an omitted alternative
        section (see the ``DEBUG`` switch).
    limits : list of str
        The work caps that terminated a section or invariant search.
    coordinates : list of str
        The coordinates of the detection.
    fixed : list of str
        The coordinates held fixed: the ``fixed`` argument of :func:`reduce`, else the gauge
        of the detection.
    discrete : dict or None
        For a detection that included the discrete symmetries (``detect(mode="global")``): the
        ``symmetries`` that can map a point of the domain into the domain, the
        ``fundamental_domain``, inequalities that select one point of each of their orbits, and the
        ``coordinates`` in which they are expressed (those of the reduced model for a model with
        directions). ``injective`` and ``reach`` of a section refer to the orbits of the directions:
        a discrete symmetry maps a point of the section to another point with the same output, which
        the fundamental domain excludes. ``branches`` contains, for each side of the fixed set of
        the map, the reparametrization of that side (see :func:`reduce`, ``branch``), ``branch`` the
        chosen one, and ``why`` the reason where there are none.
    """

    def __init__(self, raw):
        self._raw = raw
        self.trafo = raw.get("trafo")
        self.blocks = raw.get("blocks", [])
        self.removed = raw.get("removed", [])
        self.remaining = raw.get("remaining", [])
        self.level = raw.get("level", "exact")
        self.checks = raw.get("checks") or {}
        self.limits = raw.get("limits") or []
        self.dependent = raw.get("dependent", [])
        self.alternatives = raw.get("alternatives", [])
        self.errors = raw.get("errors", [])
        self.partial = report.partial_labels(raw)
        self.coordinates = raw.get("coordinates")
        self.fixed = raw.get("fixed")
        self.assumptions = raw.get("assumptions") or {}
        self.discrete = raw.get("discrete")

    def __repr__(self):
        return "\n".join(report.reduction_lines(self._raw))

    @property
    def status(self):
        return outcome.of_reduction(self._raw)[0]

    @property
    def message(self):
        return outcome.of_reduction(self._raw)[1]

    def summary(self, verbose=False, detailed=False):
        """Return the verdict, the reparametrization and one line per block.

        Parameters
        ----------
        verbose : bool
            Include the invariants of reduced and fixed blocks and the choices of pinned
            coordinates.
        detailed : bool
            Include an explanation of each section.

        Returns
        -------
        str
        """
        return _Text("\n".join(report.reduction_summary_lines(self._raw, verbose, detailed=detailed)))

    def to_dict(self):
        """Return the raw reduction.

        Returns
        -------
        dict
            Nested dicts and lists.
        """
        return self._raw


class _Text(str):
    def __repr__(self):
        return str(self)


def _check_detect(model, *, cores, engine, trace, control, gauge, mode="local", global_options=None):
    """Raise an InputError for an argument of detect() that no analysis accepts."""
    if mode not in ("local", "global"):
        raise InputError(f"`mode` must be 'local' or 'global', not {mode!r}")
    bad = sorted(set(global_options or {}) - set(_GLOBAL_OPTIONS))
    if bad:
        raise InputError(f"`global_options` has no setting {bad[0]}; it takes {', '.join(_GLOBAL_OPTIONS)}")
    if not isinstance(model, Model):
        raise InputError(f"detect() takes a Model, not {type(model).__name__}; build one with Model(odes, observables)")
    if isinstance(cores, bool) or not isinstance(cores, int) or cores < 1:
        raise InputError(f"`cores` must be a positive integer, not {cores!r}")
    if engine not in ("modular", "symbolic"):
        raise InputError(f"`engine` must be 'modular' or 'symbolic', not {engine!r}")
    if trace not in (False, True, None, "full"):
        raise InputError(f"`trace` must be a bool or 'full', not {trace!r}")
    if control is not None:
        bad = sorted(set(control) - set(reconst_control()))
        if bad:
            raise InputError(f"`control` has no setting {bad[0]}; see reconst_control()")
    if isinstance(gauge, str) and gauge != "auto" or gauge is True:
        raise InputError(f"`gauge` must be None, 'auto' or a sequence of names, not {gauge!r}")


def detect(
    model,
    *,
    scalings_only=False,
    equilibrate=None,
    reduce_cq=None,
    free_initial=None,
    reconstruct=False,
    positive=None,
    verify=True,
    gauge=None,
    cores=1,
    control=None,
    engine="modular",
    trace=False,
    mode="local",
    global_options=None,
):
    """Structural identifiability analysis of a model, local and, with ``mode="global"``, also global.

    Parameters
    ----------
    model : Model
    scalings_only : bool
        Compute only the scaling symmetries, from an exact integer kernel.
    equilibrate : bool, optional
        Start the model at a steady state with the inputs at zero and then apply the events at the
        start; a state without dynamics that is not an input remains at the initial value. Defaults
        to ``model.equilibrate``, else ``False``.
    reduce_cq : bool, optional
        Eliminate one species per conserved total and use the totals as coordinates; an event on a
        species of a total changes the total. Defaults to ``model.reduce_cq``, else ``False``.
    free_initial : sequence of str, optional
        States that represent the free resting value of their total (``equilibrate`` without
        ``reduce_cq``), one per total with independent coefficients; an invalid choice raises an
        ``InputError``. By default the states are selected by the structure of the model, equivalent
        choices are compared by rank status and levels, and ``info["settings"]["free_initial"]``
        contains the selected states. States that rest at zero on an invariant face of the resting
        balances, such as the infected cells and the virus of a viral model, have a nonzero resting
        value when named here; the result then applies to that branch of the resting set.
    reconstruct : bool
        Return general directions as exact rational functions.
    positive : bool or sequence of str, optional
        Coordinates known to be positive; defaults to ``model.positive``, else ``True``. An
        entry may be an expression positive on the domain, such as ``"1-x"`` for a fraction
        ``x`` below one.
    verify : bool
        Check the rank where the Lie order is not proven sufficient.
    gauge : "auto" or sequence of str, optional
        With the default ``None`` every direction is reconstructed; ``"auto"`` fixes one coordinate
        per scaling, selected such that the general directions remain narrow; a sequence specifies
        the priority of the coordinates to be fixed (``*`` as wildcard).
    cores : int
        Number of threads and worker processes.
    control : dict, optional
        Settings from :func:`reconst_control`.
    engine : str
        ``"modular"`` (finite fields) or ``"symbolic"`` (sympy, small models).
    trace : bool or str
        Print stage timings; ``"full"`` adds the Lie-order diagnostics.
    mode : str
        ``"local"`` analyzes local identifiability only. ``"global"`` performs the local analysis
        first, reduces the detected directions, and then counts the coordinate values that yield the
        output of a generic one and reconstructs the maps between them, the discrete symmetries
        (:meth:`Symmetries.discrete`; requires msolve and implies ``reconstruct=True``). The result
        contains them in ``discrete_symmetries`` and ``info["discrete"]``. For a model not supported
        by the global analysis, a warning is issued and ``info["discrete"]["unsupported"]`` states
        the reason.
    global_options : dict, optional
        Arguments of the global analysis: ``order``, ``points``, ``memory``, ``experiments`` and the
        work limits ``msolve_work``, ``msolve_terms``, ``search_entries`` and
        ``elimination_terms`` of :meth:`Symmetries.discrete`.

    Returns
    -------
    Symmetries
    """
    res = _detect(
        model,
        scalings_only=scalings_only,
        equilibrate=equilibrate,
        reduce_cq=reduce_cq,
        free_initial=free_initial,
        reconstruct=reconstruct,
        positive=positive,
        verify=verify,
        gauge=gauge,
        cores=cores,
        control=control,
        engine=engine,
        trace=trace,
        mode=mode,
        global_options=global_options,
    )
    code, why = res.status, res.message
    # detection warns about an unsupported global analysis where it finds it
    if code not in (outcome.SUCCESS, outcome.UNSUPPORTED):
        warnings.warn(f"status {code}: {why}", stacklevel=2)
    return res


def _detect(
    model,
    *,
    scalings_only=False,
    equilibrate=None,
    reduce_cq=None,
    free_initial=None,
    reconstruct=False,
    positive=None,
    verify=True,
    gauge=None,
    cores=1,
    control=None,
    engine="modular",
    trace=False,
    mode="local",
    global_options=None,
):
    """detect() without the warning on the status."""
    _check_detect(
        model,
        cores=cores,
        engine=engine,
        trace=trace,
        control=control,
        gauge=gauge,
        mode=mode,
        global_options=global_options,
    )
    if mode == "global":
        # the reduction before the count needs the closed forms
        reconstruct = True
    # the result holds the model as detected, whatever the caller changes later; every number of it is exact
    model = _exact_copy(model)
    if equilibrate is None:
        equilibrate = bool(getattr(model, "equilibrate", None))
    if positive is None:
        positive = True if getattr(model, "positive", None) is None else model.positive
    if reduce_cq is None:
        reduce_cq = bool(getattr(model, "reduce_cq", None))

    # the detection takes False for no gauge and None for the choice by the widths of the general directions
    preference = False if gauge in (None, False) else None if gauge == "auto" else gauge

    def run(pivots, cq_pivots):
        with _trace(trace):
            return symmetry_detection(
                **model._kwargs(),
                gauge_preference=preference,
                equilibrate=equilibrate,
                reduce_cq=reduce_cq,
                free_initial=pivots,
                cq_pivots=cq_pivots,
                reconstruct=reconstruct,
                positive=positive,
                verify=verify,
                cores=cores,
                control=control or reconst_control(),
                scalings_only=scalings_only,
                sym_engine=engine,
            )

    try:
        res = Symmetries(published(pivot_choice(run, free_initial, reduce_cq, cores)), model)
        res._cores = int(cores)
        res._free_initial = list(free_initial) if free_initial else None
    finally:
        # the jets the kernel keeps for calls at higher orders belong to this detection
        _core.sym_clear_jets()
    why_open = [s.reason for s in res.symmetries if s.level == "open"]
    why_open += [why for d in res.info.get("attempts") or [] for _, why in d["attempts"]]
    capped = dict.fromkeys(why for why in why_open if _actionable(why))
    if capped:
        res.info["limits"] = list(res.info.get("limits") or []) + [
            f"a direction without a closed form: {why}" for why in capped
        ]
    if mode == "global":
        global_step(res, global_options, cores)
    return res


def global_step(res, options=None, cores=1):
    """Perform the global analysis on a local result `res` in place: :meth:`Symmetries.discrete` with `options`; for
    an unsupported setting a warning is issued and the reason is stored in ``res.info["discrete"]["unsupported"]``."""
    try:
        res.discrete(**{**dict(options or {}), "cores": cores})
    except ValueError as exc:
        warnings.warn(f"global analysis not done: {exc}", stacklevel=3)
        res.info["discrete"] = {"unsupported": str(exc)}
        res.discrete_symmetries = res._raw["discrete_symmetries"] = None
    return res


def _reduced_positive(positive, red, states):
    """The declared domain in the new parameters of `red`, each with the domain of the block in which it was solved."""
    import re

    names, exprs = declared(positive)
    dom = {q: d for b in red.get("blocks") or [] for q, d in (b.get("solved_domain") or {}).items()}
    if names is None and all(d == "positive" for d in dom.values()):
        return positive
    ident = re.compile(r"[A-Za-z_.][A-Za-z0-9_.]*\b(?!\s*\()")
    coords = {t for v in (red.get("trafo") or {}).values() for t in ident.findall(str(v))}
    out = sorted(c for c in coords if (dom[c] == "positive" if c in dom else names is None or c in names))
    out += [x for x in states if (names is None or x in names) and x not in out]
    return out + [str(e) for e in exprs if {str(x) for x in e.free_symbols} <= coords]


def reduce(
    result,
    *,
    fixed=None,
    positive=None,
    d_poly=3,
    d_darboux=2,
    d_exp=2,
    separable=True,
    zero_limits=False,
    alternatives=False,
    allow_open=True,
    allow_checked=True,
    check=True,
    work_cap=4000,
    branch=None,
):
    """Reparametrization that removes the directions of a detection result.

    The model is expressed in terms of the invariants of the directions. Each invariant is a new
    parameter ``q_<k>`` and an identifiable combination. The reparametrization is returned only
    where it is valid on the declared domain. For a scaling (``Symmetry.kind``) one coordinate is
    fixed to one. A translation is replaced by the linear invariants with a coordinate fixed to zero
    on a face of the positive orthant, and a curved direction by the invariants of that direction.

    Parameters
    ----------
    result : Symmetries or dict
        A detection result, or the raw form from ``to_dict()``.
    fixed : sequence of str, optional
        Coordinates with known values; defaults to the gauge of the result.
    positive : bool or sequence of str, optional
        Coordinates known to be positive; defaults to the setting of the detection.
    d_poly, d_darboux, d_exp : int
        Degree bounds of polynomial and rational invariants, Darboux polynomials and
        exponential-factor numerators.
    separable : bool
        Solve separable blocks by quadrature.
    zero_limits : bool
        Report the coordinates that each block can drive to zero.
    work_cap : int
        Maximum work of the section searches of the whole call, summed over all blocks and
        alternative reparametrizations, and separately of the zero limits; if it is reached, an
        entry is added to ``Reduction.limits``.
    alternatives : bool
        Also return, in ``Reduction.alternatives``, the reparametrizations of the other valid
        choices of the fixed coordinates; they are computed regardless of this argument when the
        first one contains a root that does not simplify.
    allow_open : bool
        Reduce the directions with a closed form and retain those of level ``"open"``, with a
        warning; with ``False`` such a direction raises an error.
    allow_checked : bool
        Also reduce a direction of level ``"checked"`` and a result whose saturation check failed,
        with a warning; with ``False`` either case raises an error.
    check : bool
        Repeat the detection on the model with the trafo applied (closed loop), on the cores of the
        detection, and record in ``Reduction.checks`` whether exactly the remaining directions are
        detected. The check requires the model of a :class:`Symmetries` result of a detection
        without ``scalings_only``. It can be disabled for large models.
    branch : str, optional
        For a discrete symmetry of a detection with ``mode="global"``: the side of the fixed set as
        an inequality, such as ``"k01 > k12"``, on which the trafo maps free values in the positive
        orthant one to one, chained with the section; ``Reduction.discrete["branches"]`` lists the
        sides. By default every branch is listed in ``Reduction.alternatives`` and the trafo is the
        section alone.

    Warns
    -----
    UserWarning
        When a direction is open, checked or verified, the saturation check failed, or a claim
        of a section is not proven.

    Returns
    -------
    Reduction
    """
    if not isinstance(result, (Symmetries, dict)):
        raise InputError(f"reduce() takes the result of detect(), not {type(result).__name__}")
    for name, v in (("d_poly", d_poly), ("d_darboux", d_darboux), ("d_exp", d_exp)):
        if isinstance(v, bool) or not isinstance(v, int) or v < 0:
            raise InputError(f"`{name}` must be a non-negative integer, not {v!r}")
    if isinstance(work_cap, bool) or not isinstance(work_cap, int) or work_cap < 0:
        raise InputError(f"`work_cap` must be a non-negative integer, not {work_cap!r}")
    raw = unpacked(result.to_dict() if isinstance(result, Symmetries) else result)
    if positive is None:
        positive = detection_positive(raw)
    check_levels(raw, allow_open, allow_checked)
    absorbed, notes = raw, {}
    if isinstance(result, Symmetries) and getattr(result.model, "unknown_inputs", None):
        # the directions the unknown inputs absorb, each with the proof that they do
        from .reduction.absorb import prepare

        absorbed, notes = prepare(raw, result.model)
    red = symmetry_reduction(
        absorbed,
        fixed=fixed,
        positive=positive,
        d_poly=d_poly,
        d_darboux=d_darboux,
        d_exp=d_exp,
        separable_=separable,
        zero_compatibility=zero_limits,
        alternatives=alternatives,
        work_cap=work_cap,
        model=result.model if isinstance(result, Symmetries) else None,
    )
    if notes:
        from .reduction.absorb import annotate

        annotate(red, absorbed, notes)
    if check and isinstance(result, Symmetries) and isinstance(red, dict) and red.get("trafo"):
        red.setdefault("checks", {})["loop"] = _closed_loop(result, red)
    finish_reduction(raw, red)
    red["detection_status"] = outcome.of_detection(raw)
    if attach_discrete(raw, red, positive, branch) and check and isinstance(result, Symmetries):
        # the closed loop on the trafo of the branch
        red.setdefault("checks", {})["loop"] = _closed_loop(result, red)
    return Reduction(red)


def attach_discrete(raw, red, positive, branch=None):
    """Add the discrete symmetries of the detection `raw` to the reduction `red`, with the branch reparametrizations;
    return whether `branch` replaced the trafo."""
    if not isinstance(red, dict) or raw.get("discrete_symmetries") is None:
        if branch is not None:
            raise InputError('`branch` needs a detection with mode="global" that found a discrete symmetry')
        return False
    d = raw["info"]["discrete"]
    red["discrete"] = {
        "symmetries": [e for e in raw["discrete_symmetries"] if e.get("preserves_domain") is not False],
        "fundamental_domain": d.get("fundamental_domain") or [],
        "coordinates": (d.get("reduced") or {}).get("coordinates") or raw["info"].get("coordinates"),
    }
    _branches(red, d, raw, positive, branch)
    return branch is not None


def _branches(red, d, raw, positive, branch):
    """Add the branch reparametrizations of the discrete symmetry to `red`, as alternatives or, for `branch`, as the
    trafo."""
    from .reduction.branches import branch_charts, pick_branch

    section = (d.get("reduced") or {}).get("section")
    if d.get("reduced") and section != red.get("trafo"):
        # the maps are stated in the coordinates of the section that the global analysis took
        red["discrete"]["branches"] = []
        red["discrete"]["why"] = (
            "the discrete symmetries hold in the reparametrization of reduce() with the default settings"
        )
    else:
        bc = branch_charts(red["discrete"], red.get("trafo"), list(raw["info"].get("coordinates") or []), positive)
        red["discrete"]["branches"] = bc.get("branches") or []
        if bc.get("why"):
            red["discrete"]["why"] = bc["why"]
    bs = red["discrete"]["branches"]
    if branch is None:
        red["alternatives"] = list(red.get("alternatives") or []) + [
            {
                "branch": b["branch"],
                "trafo": b["trafo"],
                "removed": red.get("removed"),
                "remaining": red.get("remaining"),
                "unproven": b["unproven"],
            }
            for b in bs
        ]
        return
    if not bs:
        why = red["discrete"].get("why", "no discrete symmetry")
        raise InputError(f"`branch`: no branch reparametrizations, {why}")
    b = pick_branch(bs, str(branch))
    red["trafo"] = b["trafo"]
    red["discrete"]["branch"] = b
    if b["unproven"]:
        warnings.warn(f"a claim of the branch {b['branch']} is not proven: " + "; ".join(b["unproven"]), stacklevel=3)


def reduced_model(f, g, trafo, conditions, events, outer, equilibrate, totals=()):
    """{"trafo", "conditions", "fixed", "why"}: the model with the reduction trafo `outer` applied, `why` the reason
    where this is not possible. An entry named in the grid is inserted into the cells of the grid, a pinned resting
    value or value of one of the conserved `totals` into `fixed`."""
    from .detection.conditions import Grid, as_events
    from .rexpr import get_symbols, is_number, replace_symbols

    outer = {str(k): str(v) for k, v in outer.items() if str(v).strip() != str(k)}
    fixed, why = [], None
    if equilibrate:
        # under equilibrate an entry for a state is the resting value of that state, and an entry for a total the
        # value the detection gives it; known when it is a number
        for k in [k for k in outer if k in f or k in set(totals)]:
            if not is_number(outer[k]):
                why = (
                    f"the reduction pins the resting value of {k} to {outer.pop(k)}, which `equilibrate` does not take"
                )
                continue
            fixed.append(k)
            outer.pop(k)
    grid = Grid.from_any(conditions)
    if grid is not None and outer:
        cells = [v for vals in grid.cols.values() for v in vals if isinstance(v, str)]
        hit = [k for k in outer if k in set(get_symbols(cells)) | set(grid.colnames())]
        sub = {k: outer[k] for k in hit}
        grid = Grid(
            grid.rows,
            {
                c: [replace_symbols(list(sub), list(sub.values()), v) if isinstance(v, str) else v for v in vals]
                for c, vals in grid.cols.items()
            },
        )
        conditions = {"rows": grid.rows, "cols": grid.cols}
        outer = {k: v for k, v in outer.items() if k not in set(grid.colnames()) and k not in sub}
    evs = as_events(events)
    used = set(f) | set(
        get_symbols(
            list(f.values())
            + [str(v) for x in (g if isinstance(g, (list, tuple)) else [g]) for v in dict(x or {}).values()]
            + [e["value"] for e in evs]
            + [e["time"] for e in evs]
        )
    )
    names, vals = list(outer), list(outer.values())

    def compose(inner):
        if inner is None:
            return dict(outer)
        inner = {str(k): str(v) for k, v in dict(inner).items()}
        out = {k: replace_symbols(names, vals, v) for k, v in inner.items()}
        # a symbol the model trafo replaced survives only inside the replaced values
        consumed = set(get_symbols(list(inner.values())))
        return {**{k: v for k, v in outer.items() if k not in out and (k in used or k not in consumed)}, **out}

    trafo = [compose(t) for t in trafo] if isinstance(trafo, (list, tuple)) else compose(trafo)
    return {"trafo": trafo, "conditions": conditions, "fixed": fixed, "why": why}


def _reduced_copy(model, red, gauge, equilibrate):
    """(model, why): a copy of `model` with the trafo of the reduction `red` applied and the fixed coordinates added,
    or (None, why) where the trafo cannot be applied to the model."""
    if not red.get("trafo"):
        return None, "the reduction found no trafo that removes the nonidentifiable directions"
    m = copy.copy(model)
    rm = reduced_model(
        m.odes, m.observables, m.trafo, m.conditions, m.events, red["trafo"], equilibrate, list(m.totals or {})
    )
    if rm["why"] is not None:
        return None, rm["why"]
    m.trafo, m.conditions = rm["trafo"], rm["conditions"]
    m.fixed = list(dict.fromkeys(list(m.fixed or []) + list(gauge or []) + list(red.get("fixed") or []) + rm["fixed"]))
    return m, None


def _closed_loop(result, red):
    """Repeat the detection on the model with the trafo applied and compare the detected directions with the
    remaining ones."""
    if result.model is None or result.method != "observability":
        return None
    st = result.info.get("settings") or {}
    want = len(red.get("remaining") or [])
    m, why = _reduced_copy(result.model, red, result.gauge, bool(st.get("equilibrate")))
    if why is not None:
        return {"ok": None, "directions": None, "expected": want, "reason": "not run, " + why}

    def run():
        r = _detect(
            m,
            equilibrate=bool(st.get("equilibrate")),
            reduce_cq=bool(st.get("reduce_cq")),
            positive=st.get("positive", True),
            verify=bool(st.get("verify", True)),
            engine=st.get("engine", "modular"),
            control=st.get("control"),
            free_initial=result._free_initial,
            cores=result._cores,
        )
        return r.to_dict()

    return loop_outcome(run, want)


def loop_outcome(run, want):
    """Perform the closed-loop check of the detection `run()`: failed for a trafo entry without effect, ok None if
    the detection is refused."""
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        try:
            r = run()
        except ValueError as exc:
            return {
                "ok": None,
                "directions": None,
                "expected": want,
                "reason": "not run, "
                + (
                    "the reduced model is not rational for the observability engine"
                    if "not rational" in str(exc)
                    else str(exc).split("\n")[0]
                ),
            }
    idle = [str(w.message) for w in rec if "had no effect" in str(w.message)]
    n = len(r.get("symmetries") or [])
    out = {
        "directions": n,
        "expected": want,
        "rank": r.get("rank"),
        "dim": r.get("dim"),
        "rank_status": ((r.get("info") or {}).get("rank_status") or {}).get("status"),
        "ok": n == want and not idle,
    }
    if idle:
        out["reason"] = idle[0]
    return out
