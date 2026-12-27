"""Contracts of the compiled kernel: precision of truncated series, choices independent of the cores, poles."""

import numpy as np
import pytest

from symident import _core
from symident.gfp import PRIMES, rat_recon
from symident.sym.linalg import _rational_reconstruct

P = PRIMES[0]


def _i(x):
    return np.array(x, dtype=np.int64)


def test_a_projection_keeps_only_known_coefficients():
    # rows (eps, 1) and eps times it, modulo eps^2: the second leaves nothing known off the pivot
    q = _core.sym_series_project(_i([[0, 1, 1, 0], [0, 0, 0, 1]]), 2, 2, P, [0], 1)
    rest = (
        _core.sym_series_rank(q["Q"], 1, 2, P, [], row_prec=[int(x) for x in q["prec"]])["rank"] if len(q["Q"]) else 0
    )
    assert q["r1"] + rest == 1


def test_the_kernel_at_one_reads_no_unknown_coefficient():
    # (1, eps + O(eps^2)): two known coefficients do not determine the entry
    row = _i([[1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0]])
    assert "R" not in _core.sym_series_rank(row, 2, 8, P, [], at_one_below=2, row_prec=[2])
    assert "R" in _core.sym_series_rank(row, 2, 8, P, [], at_one_below=2)
    # an entry known to one coefficient is not shown to be zero
    S = np.zeros((2, 20), dtype=np.int64)
    S[0, 4] = S[1, 10] = S[1, 16] = 1
    assert "R" not in _core.sym_series_rank(S, 4, 5, P, [], at_one_below=3)


def _tape(leaf, **kw):
    start = {"ic_leaf": _i([0]), "ic_num": ["0"], "ic_den": ["1"]}
    none = {"op": _i([]), "a": _i([]), "b": _i([]), "cnum": [], "cden": []}
    return {**none, **start, "state_slots": _i([kw.pop("slot")]), "f_out": _i([leaf]), "g_out": _i([leaf]), **kw}


@pytest.mark.parametrize("cores", [1, 5, 12])
def test_the_cover_does_not_depend_on_the_cores(cores):
    tapes = [_tape(i % 4, slot=4) for i in range(24)]
    keep = np.zeros(24, dtype=np.int64)
    keep[10] = 1
    o = _core.sym_obs_cover(tapes, 4, 1, _i([0, 1, 2, 3]), _i([5, 6, 7, 8]), P, 1, 4, cores, None, keep)
    assert [int(x) for x in o["conditions"]] == [0, 1, 2, 3] and o["taken"] == 4 and o["rank"] == 4


def test_a_pole_past_the_deciding_condition_does_not_depend_on_the_threads():
    good = _tape(0, slot=2)
    pole = {**good, "op": _i([3]), "a": _i([1]), "b": _i([0]), "cnum": ["0"], "cden": ["1"], "g_out": _i([3])}
    args = (2, 1, _i([0, 1]), _i([[5, 0]]), [float(P)], 1, _i([[1], [0]]))
    out = {str(_core.sym_obs_annihilates_batch([good, pole], *args, c)[0]) for c in (1, 2, 2, 2, 2)}
    assert len(out) == 1


def test_a_start_time_at_a_pole_fails_with_a_session_as_without():
    one = {"op": _i([0]), "a": _i([0]), "b": _i([0]), "cnum": ["1"], "cden": ["1"]}
    seg = {**_tape(0, slot=2), **{f"ic_{k}": v for k, v in one.items()}, "ic_out": _i([2]), "g_out": _i([2])}
    seg.update(tm_op=_i([3]), tm_a=_i([1]), tm_b=_i([0]), tm_cnum=["0"], tm_cden=["1"], tm_out=_i([2]))
    for session in ("", "pole"):
        o = _core.sym_segment_ranks([seg], 2, 1, _i([0, 1]), _i([5, 0]), P, 2, _i([[3]]), 1, None, True, session)
        assert not o["ok"]


def test_a_reconstructed_fraction_has_the_given_residues():
    # 3/7 modulo three primes and another residue modulo the fourth
    rest = PRIMES[1] * PRIMES[2] * PRIMES[3]
    x = 3 * pow(7, -1, rest) % rest
    res = [(3 * pow(7, -1, P) + 1) % P] + [x % q for q in PRIMES[1:4]]
    assert rat_recon(_i([res]), _i(PRIMES[:4]))["den"][0] == "0"
    m = P * rest
    a = (x + rest * ((res[0] - x) * pow(rest, -1, P) % P)) % m
    assert _rational_reconstruct(a, m) is None
    assert _rational_reconstruct(3 * pow(7, -1, m) % m, m) == _rational_reconstruct(3 * pow(7, -1, rest) % rest, rest)
