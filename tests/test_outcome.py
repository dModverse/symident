"""The status of a result."""

import pytest

import symident as si
from symident.sym.msolve import MsolveMissingError, _msolve_binary


def _has_msolve():
    try:
        _msolve_binary()
    except MsolveMissingError:
        return False
    return True


def test_a_direction_open_at_a_cap_gives_the_limit():
    m = si.Model(
        {"x1": "v1 - k*x1/(K + x1)", "x2": "v2 - k*x2/(K + x2)"},
        {"y": "s*(x1 + x2)"},
        conditions={"rows": ["c1", "c2"], "cols": {"k": ["k1", "k2"]}},
    )
    low = si.reconst_control(degree_cap_max=4, homotopy=False)
    with pytest.warns(UserWarning, match="status 3"):
        res = si.detect(m, reconstruct=True, equilibrate=True, cores=2, control=low)
    assert res.status == 3 and "degree_cap_max" in res.message
    with pytest.warns(UserWarning, match="no closed form"):
        red = res.reduce(check=False)
    assert red.remaining and red.status == 3


def test_a_closed_form_that_was_not_requested_is_not_missing():
    m = si.Model({"x1": "kb - (k1 + kl)*x1", "x2": "k1*x1 - k2*x2"}, {"y": "s*x2"})
    assert si.detect(m).status == 0
    res = si.detect(m, reconstruct=True)
    assert res.status == 0 and res.reduce().status == 0


def test_a_section_on_which_the_invariants_are_dependent_is_not_taken():
    m = si.Model(
        {"x1": "v1 - k*x1/(K + x1)", "x2": "v2 - k*x2/(K + x2)"},
        {"y": "s*(x1 + x2)"},
        conditions={"rows": ["c1", "c2"], "cols": {"k": ["k1", "k2"]}},
    )
    red = si.detect(m, reconstruct=True, equilibrate=True, cores=2).reduce()
    assert not red.checks.get("failed") and red.status != -1


@pytest.mark.skipif(not _has_msolve(), reason="needs msolve")
def test_the_status_of_a_global_analysis():
    m = si.Model({"x1": "-k01*x1", "x2": "k01*x1 - k12*x2"}, {"y": "x2"})
    assert si.detect(m, mode="global").status == 0
    low = {"msolve_work": 1, "search_entries": 1, "elimination_terms": 1}
    with pytest.warns(UserWarning, match="status 3"):
        res = si.detect(m, mode="global", global_options=low)
    assert res.info["discrete"]["count"] is None and res.status == 3 and "msolve_work" in res.message
    # an unsupported global analysis keeps the local result
    dose = [{"var": "x", "time": 1, "value": 1, "method": "add"}]
    m = si.Model({"x": "-k*x + w"}, {"y": "x", "yw": "w"}, unknown_inputs=["w"], events=dose)
    with pytest.warns(UserWarning, match="global analysis not done"):
        res = si.detect(m, mode="global")
    assert res.status == 4 and res.rank is not None
