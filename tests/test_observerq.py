"""The count of a cascade repeated over Q at an integer point along the runs modulo p, with the error bound."""

import pytest

from symident.detection import observer, observerq, tower, work
from symident.sym.msolve import MsolveMissingError, _msolve_binary


def _has_msolve():
    try:
        _msolve_binary()
    except MsolveMissingError:
        return False
    return True


pytestmark = pytest.mark.skipif(not _has_msolve(), reason="needs msolve")

_PIVOT = {"x1": "-k1*x1", "x2": "-k2*x2", "w": "-c*w*(x1 + x2)"}


def _replay(coords, ic):
    part = {"segments": [{"f": _PIVOT, "g": {"y1": "x1 + x2", "y2": "w"}, "ic": ic, "t": "0", "label": ""}]}
    units, _, _ = tower.segment_units([part], coords, True)
    meter = work.Meter("observer", work.cap("observer_terms"), "terms")
    res = observer.cascade_count(units[0], coords, len(coords), 1, meter)
    return observerq.replay(res, units[0], coords, len(coords))


def test_the_replay_over_q_counts_both_points_of_an_exchange_of_rates():
    got = _replay(["k1", "k2", "c"], {"x1": "1", "x2": "1", "w": "1"})
    assert got["count_q"] == 2
    assert got["bound"] is not None and got["bound"] <= 1e-6


def test_the_replay_over_q_counts_one_where_the_start_breaks_the_exchange():
    got = _replay(["k1", "k2", "c", "a"], {"x1": "a", "x2": "1", "w": "1"})
    assert got["count_q"] == 1 and got["why"] is None
    assert got["bound"] is not None and got["bound"] <= 1e-6
    # the branch of the pivot has no point and is costed as a run without points
    assert [s["counted"] for s in got["record"]["systems"]] == [True, False]
