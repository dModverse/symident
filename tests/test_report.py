"""Text rendering of results, on hand-built result dictionaries."""

from symident import report

SCAL = {"weights": {"x": "1", "s": "-1"}, "generator": {"x": "x", "s": "-s"}}
GEN = {"generator": {"k1": "k1*k2 - 1.5e-3*k1", "k2": "-(a - b)*k2"}, "route": "quadrature"}
SUPP = {"generator": None, "support": ["a", "b"], "reason": "too large"}


def res(syms, **kw):
    out = {
        "method": "observability",
        "rank": 3,
        "dim": 5,
        "identifiable": not syms,
        "symmetries": syms,
        "gauge": None,
        "info": {"engine": "modular", "settings": {}},
    }
    out.update(kw)
    return out


def test_terms_split_at_top_level_signs_only():
    assert report._split_terms("") == ["0"]
    assert report._split_terms("a - b*(c + d) + 1.5e-3*x - -y") == ["a", "- b*(c + d)", "+ 1.5e-3*x", "- -y"]
    assert report._signed_terms("-a + b") == ["- a", "+ b"]
    assert report.plural(1, "regime", "regimes") == "1 regime"
    assert report.plural(0, "regime", "regimes") == "0 regimes"


def test_generator_rows_wrap_at_the_width():
    assert report.format_generator({}, "  ", 80) == ["  0"]
    lines = report.format_generator({"k": " + ".join(f"a{i}" for i in range(12))}, "", 40)
    assert lines[0].startswith("ξ(k) :  + a0 + a1")
    assert len(lines) > 1 and all(len(line) <= 40 for line in lines)
    assert lines[1].startswith(" " * 8 + "+ a")


def test_generators_grouped_by_orbit_geometry_scalings_first():
    out = report.generators_lines(res([SUPP, GEN, SCAL]), verbose=True, width=80)
    assert out[:4] == ["Generators  X = Σᵢ ξ(i) ∂ᵢ", "", "Scalings:", "  X₁"]
    # the curved direction before the one without closed form
    assert out.index("Curved:") < out.index("Open:")
    assert "  X₃  support only" in out and "      a, b" in out and "      reason: too large" in out
    assert not any("closed form" in line for line in out)
    assert report.generators_lines(res([])) == []


def test_reduction_hints_singular_and_plural():
    assert report.reduction_hint_lines(res([]), width=200) == []
    one = report.reduction_hint_lines(res([SCAL, GEN]), width=200)
    assert one[1] == "  X₁ is a scaling: gauge it by holding any one of the coordinates fixed, at any value."
    assert one[2] == "  X₂ is not a scaling: reparametrize onto the invariants with reduce()."
    two = report.reduction_hint_lines(res([SCAL, SCAL]), width=200)
    assert two[1].startswith("  X₁, X₂ are scalings: gauge them")


def test_result_line_per_method():
    assert report.result_lines(res([], rank=5)) == ["Result:  structurally locally identifiable (rank 5 / 5)"]
    assert report.result_lines(res([SCAL]), width=80)[0] == "Result:  rank 3 / 5  |  1 non-identifiable direction"
    assert (
        report.result_lines(res([SCAL, SCAL], method="scalings"), width=80)[0]
        == "Result:  2 scaling symmetries (exact integer kernel)"
    )


def test_summary_computation_lines():
    info = {
        "engine": "modular",
        "lie_order_used": 3,
        "lie_order_driver": 1,
        "gap_order_used": None,
        "lie_plateau": 2,
        "lie_uncertified": [0, 2],
        "conditions": 2,
        "segments": 3,
        "switching": {"surfaces": ["c - x = 0"], "regimes": [[1], [-1]], "excluded": [[0]]},
        "settings": {"reconstruct": True, "verify": True},
        "verification": {"ok": False, "reason": "r"},
        "seconds": 1.25,
        "gauge_suggestion": {"gauge": ["k"], "sizes": [2], "plain": ["s"], "plain_sizes": [4]},
    }
    out = report.summary_lines(res([SCAL], info=info), width=80)
    comp = out[out.index("Computation:") + 1 : out.index("")]
    assert comp == [
        "  Lie order 3 (gap order 0), set by condition 2",
        "  saturation: certified except condition 1, 3 (rank bound not reached)",
        "  gauge: fixing k leaves the general directions on 2 coordinates (s: up to 4); gauge='auto' takes it",
        "  2 conditions, 3 segments",
        "  switches: 1 surface, 2 regimes, 1 excluded sign pattern (info['switching']); a direction is free "
        "only where it is free in every allowed regime, from any point of a switching surface",
        "  settings: reconstruct=True",
        "  saturation guard: FAILED (r; directions may be over-reported)",
        "  elapsed: 1.2s",
    ]
    assert out[1] == "detect  |  observability   engine: modular (GF(p) + CRT)"


def test_summary_saturation_and_guard_variants():
    def comp(**info):
        out = report.summary_lines(res([], info={"engine": "x", **info}), width=80)
        return out[out.index("Computation:") + 1 : out.index("")] if "Computation:" in out else []

    assert comp(rank_proven=2, rank_proof="proven symmetries") == ["  rank: proven (2 directions, proven symmetries)"]
    assert comp(rank_fields=2) == [
        "  rank: lower bound (2 directions, invariant fields at random points without an error bound)"
    ]
    assert comp(rank_fields=2, rank_fields_bound={"probability": 3e-12}) == [
        "  rank: verified (2 directions, invariant fields at random points, probability of a wrong pass at "
        "most 3.0e-12)"
    ]
    assert comp(lie_plateau=2, lie_certified=True)[0].startswith("  saturation: certified (every")
    assert comp(lie_plateau=2) == ["  saturation: provisional (plateau 2, no rank bound reached)"]
    assert comp(verification={"ok": True, "reason": "ok"}) == ["  saturation guard: PASSED (ok)"]
    assert comp(verification={}) == ["  saturation guard: inconclusive (unavailable)"]
    assert comp(seconds=0.01) == []


def test_reduction_verdict():
    x = {
        "removed": ["X₁", "X₂"],
        "remaining": ["X₃"],
        "dependent": ["X₄"],
        "blocks": [
            {"coverage": "partial", "status": "reduced", "labels": ["X₂"]},
            {"coverage": "partial", "status": "kept", "labels": ["X₃"]},
        ],
    }
    assert report.red_verdict(x) == (
        "Reduced 2 of 3 directions  (X₃ remaining); X₄ depends on the others; "
        "the section of X₂ covers only part of the positive orthant."
    )
    assert report.red_verdict({"removed": ["X₁"], "remaining": []}) == "Reduced 1 of 1 direction."


SEC = {
    "removed": ["X₁", "X₂", "X₃", "X₄"],
    "remaining": [],
    "blocks": [
        {
            "labels": ["X₁"],
            "kind": "scaling",
            "weighted": True,
            "status": "reduced",
            "support": ["K", "P"],
            "transversal": ["P"],
            "pins": {"P": "1"},
        },
        {
            "labels": ["X₂"],
            "kind": "curved",
            "weighted": False,
            "status": "reduced",
            "support": ["kL", "kS"],
            "face": True,
            "section": ["kL = 0"],
            "pins": {"kL": "0", "kS": "q_1"},
            "new_parameters": {"q_1": "kL + kS"},
            "coverage": "total",
        },
        {
            "labels": ["X₃"],
            "kind": "curved",
            "weighted": False,
            "status": "reduced",
            "support": ["c", "k"],
            "face": False,
            "section": ["c*k = 1"],
            "pins": {"k": "sqrt(q_2)"},
            "new_parameters": {"q_2": "k/c"},
            "coverage": "total",
            "gauge_note": "a solved entry contains a square root",
        },
        {
            "labels": ["X₄"],
            "kind": "curved",
            "weighted": False,
            "status": "reduced",
            "support": ["a", "b"],
            "face": False,
            "transversal": ["a"],
            "pins": {"a": "1", "b": "q_3"},
            "new_parameters": {"q_3": "a - b"},
            "coverage": "partial",
            "solved_domain": {"q_3": "real"},
        },
    ],
}


def test_sections_short_list_the_equations_and_point_to_the_details():
    out = report.red_section_lines(SEC, 80)
    assert out == [
        "",
        "Sections:",
        "  {X₁}  P = 1",
        "  {X₂}  kL = 0",
        "  {X₃}  c*k = 1",
        "  {X₄}  a = 1",
        "  summary(detailed=True) explains each section.",
    ]
    assert (
        report.red_section_lines(SEC, 80, detail_call="summary(x, detailed = TRUE)")[-1]
        == "  summary(x, detailed = TRUE) explains each section."
    )
    assert "explains each section." in " ".join(report.reduction_summary_lines(SEC, width=80))


def test_a_section_of_several_generators_is_explained_by_its_proof():
    b = {
        "labels": ["X₁", "X₂"],
        "kind": "curved",
        "weighted": False,
        "status": "reduced",
        "support": ["a", "b", "c"],
        "face": False,
        "section": ["a = b", "b = 1"],
        "transversal": ["a", "b"],
        "pins": {"a": "1", "b": "1", "c": "q_1"},
        "new_parameters": {"q_1": "a*b*c"},
        "coverage": "total",
    }
    x = {"removed": ["X₁", "X₂"], "remaining": [], "blocks": [b]}
    txt = "\n".join(report.reduction_summary_lines(x, width=200, detailed=True))
    assert "at most once is not proven" in txt
    txt = "\n".join(
        report.reduction_summary_lines({**x, "blocks": [dict(b, injective=True)]}, width=200, detailed=True)
    )
    assert "The invariants determine each point with a = b, b = 1" in txt and "at most once." in txt
    txt = "\n".join(report.reduction_summary_lines({**x, "blocks": [dict(b, reach=True)]}, width=200, detailed=True))
    assert "graph of these values over a connected set of a, b, and X₁, X₂ are independent" in txt


def test_sections_detailed_explain_each_choice():
    txt = "\n".join(report.reduction_summary_lines(SEC, width=200, detailed=True))
    assert "explains each section" not in txt
    assert "X₁ rescales K, P" in txt and "P = 1 therefore holds at exactly one λ" in txt
    assert "sets coordinates to 0 is preferred" in txt and "exactly one point with kL = 0" in txt
    assert "      kS = q_1" in txt and "      q_1 = kL + kS" in txt
    assert "c*k = 1 at most once" in txt and "the positive one is taken" in txt
    assert "certified positive where q_3 > 0" in txt and "does not represent it" in txt
    for word in ("face", "balance", "pin:", "orthant reaches it"):
        assert word not in txt


def test_a_rank_that_is_not_proven_names_what_it_rests_on():
    pj = {"status": "verified", "of": "the unknown inputs", "error_bound": 1e-8}
    rs = {
        "status": "verified",
        "error_bound": 1e-8,
        "why": "full rank at a point; the rank modulo the unknown inputs holds at a random point modulo a prime",
    }
    info = {"engine": "modular", "settings": {}, "rank_status": rs, "projection": pj}
    lines = report.result_lines(res([], rank=5, info=info), width=200)
    assert lines[0] == "Result:  structurally locally identifiable (rank 5 / 5)"
    assert "unless the columns of the unknown inputs drop rank" in lines[1] and "closed form" not in lines[1]
    closed = dict(rs, why="every direction is closed and lies in the kernel; " + rs["why"])
    line = report.result_lines(res([SCAL], info=dict(info, rank_status=closed)), width=200)[1]
    assert "unless a verified closed form is wrong or the columns of the unknown inputs drop rank" in line
    low = {"status": "lower bound", "error_bound": None, "why": "the rank modulo the unknown inputs differs"}
    line = report.result_lines(res([], rank=5, info=dict(info, rank_status=low)), width=200)[1]
    assert line.endswith("the full rank may hold at this point only.")
