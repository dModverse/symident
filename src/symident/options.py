"""Settings of the observability engine."""


def reconst_control(
    relevance_cap=6,
    relevance_cap_dir=24,
    relevance_cap_sparse=30,
    degree_cap=4,
    sample_slack=5,
    probe_retries=8,
    laurent_deg_num=4,
    laurent_deg_den=2,
    laurent_cand_cap=200000,
    term_cap=60,
    general_deg_num=4,
    general_deg_den=3,
    gap_order_cap=8,
    minsupport_cand_cap=20000,
    perprime_cap=120,
    perprime_min_primes=3,
    homotopy=True,
    homotopy_degree=4,
    homotopy_work=30000,
    seed=0,
    exact_proof=True,
    degree_cap_max=8,
    exact_work_cap=1000000,
    input_jet_order=0,
):
    """Settings of the saturation and the closed-form reconstruction.

    Parameters
    ----------
    relevance_cap : int
        Maximum number of coordinates in one entry for the dense fit; wider entries are fitted by
        sparse interpolation.
    relevance_cap_dir : int
        Maximum number of coordinates in one direction; a wider direction is reported by the
        support. For the forward route of resting states the cap is at least 48. The narrow route,
        which samples the kernel on the support of the direction alone, bounds each entry only where
        the model has no event gaps, resting states or unknown inputs.
    relevance_cap_sparse : int
        Maximum number of coordinates in one entry for the sparse fit; a wider entry is reported by
        the support of the direction.
    degree_cap : int
        Total degree bound of the dense rational fit.
    degree_cap_max : int
        Total degree up to which an entry past `degree_cap` is probed along lines, doubling the
        bound, and fitted at the degree determined.
    sample_slack : int
        Number of samples beyond the minimum required for the fit.
    probe_retries : int
        Number of repetitions of the relevance probe when a perturbation changes the pivots.
    laurent_deg_num, laurent_deg_den : int
        Numerator degree and monomial denominator degree of the sparse Laurent fit.
    laurent_cand_cap : int
        Maximum number of candidate monomials of the Laurent and general sparse fits.
    term_cap : int
        Maximum number of terms of a sparse entry.
    general_deg_num, general_deg_den : int
        Numerator and denominator degree of the general sparse rational fit.
    gap_order_cap : int
        Highest order of the power series in the time between events; if it is reached, an entry is
        added to ``info["limits"]``. Curve samples of resting conditions start at this order, which
        is doubled at most twice where a kernel at eps = 1 requires a higher order.
    minsupport_cand_cap : int
        Maximum number of column subsets searched for directions with small support.
    perprime_cap : int
        Maximum number of samples per prime for the reconstruction under a steady state.
    perprime_min_primes : int
        Minimum number of primes with samples for a reconstruction under a steady state.
    homotopy : bool
        Whether the remaining open directions are fitted along parameter lines as the last route.
    homotopy_degree : int
        Total degree bound of the entries fitted by the homotopy route.
    homotopy_work : int
        Work cap of the homotopy route, in series columns: the cost of each line is the order of the
        series times the columns of the kernel. If the cap is reached, the directions without a
        closed form at that point remain open and an entry is added to ``info["limits"]``.
    seed : int
        Seed of the random choices: sample points and the order of trials. The same seed and model
        yield the same result.
    exact_proof : bool
        Whether closed forms not proven over Q by any route are proven through the fields of each
        regime; this requires a detection per regime unless the field route has already performed
        it.
    exact_work_cap : float
        Work budget of those detections, regimes times coordinates times tape length; beyond it the
        proof is omitted and listed in `info["limits"]`.
    input_jet_order : int
        Number of jets per unknown or known input, that is, the input and the time derivatives of
        the input. With 0 the number is determined from the model and increased while the Lie order
        exceeds it.

    Returns
    -------
    dict
    """
    if not (
        relevance_cap >= 0
        and relevance_cap_dir >= 1
        and relevance_cap_sparse >= relevance_cap
        and degree_cap >= 0
        and sample_slack >= 0
        and probe_retries >= 1
        and term_cap >= 1
        and laurent_deg_num >= 1
        and laurent_deg_den >= 0
        and laurent_cand_cap >= 1
        and general_deg_num >= 1
        and general_deg_den >= 1
        and gap_order_cap >= 0
        and minsupport_cand_cap >= 1
        and perprime_cap >= 1
        and perprime_min_primes >= 2
        and homotopy_degree >= 1
        and homotopy_work >= 1
        and degree_cap_max >= 0
        and exact_work_cap > 0
        and input_jet_order >= 0
    ):
        raise ValueError("reconst_control: invalid setting")
    return {
        "relevance_cap": int(relevance_cap),
        "relevance_cap_dir": int(relevance_cap_dir),
        "relevance_cap_sparse": int(relevance_cap_sparse),
        "degree_cap": int(degree_cap),
        "sample_slack": int(sample_slack),
        "probe_retries": int(probe_retries),
        "laurent_deg_num": int(laurent_deg_num),
        "laurent_deg_den": int(laurent_deg_den),
        "laurent_cand_cap": int(laurent_cand_cap),
        "term_cap": int(term_cap),
        "general_deg_num": int(general_deg_num),
        "general_deg_den": int(general_deg_den),
        "gap_order_cap": int(gap_order_cap),
        "minsupport_cand_cap": int(minsupport_cand_cap),
        "perprime_cap": int(perprime_cap),
        "perprime_min_primes": int(perprime_min_primes),
        "homotopy": bool(homotopy),
        "homotopy_degree": int(homotopy_degree),
        "homotopy_work": int(homotopy_work),
        "seed": int(seed),
        "exact_proof": bool(exact_proof),
        "degree_cap_max": int(max(degree_cap, degree_cap_max)),
        "exact_work_cap": float(exact_work_cap),
        "input_jet_order": int(input_jet_order),
    }
