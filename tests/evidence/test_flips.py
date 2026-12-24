import pytest

from onca.evidence.build import run_analysis_with_evidence
from onca.evidence.explain import compact_sensitivity
from onca.evidence.flips import amplification_breakpoints, baseline_breakpoints, baseline_range
from onca.tools.registry import default_tools
from tests.helpers import make_profile
from tests.test_cin_signatures import FakeBackend

MB = 1_000_000


def _bundle(prof, params=None):  # type: ignore[no-untyped-def]
    return run_analysis_with_evidence(prof, default_tools(FakeBackend()), params=params)[1]


def by_id(bundle, fid):  # type: ignore[no-untyped-def]
    return next(f for f in bundle.findings if f.id == fid)


def _shape_profile(ploidy: float = 1.90):  # type: ignore[no-untyped-def]
    """Chr 6 carries segments of 4, 4, 6, 4, 5 copies; the rest sits at 2."""
    cns = [4.0, 4.0, 6.0, 4.0, 5.0]
    specs = [("6", 1 + i * 5 * MB, (i + 1) * 5 * MB, cn, cn - 1, 1.0) for i, cn in enumerate(cns)]
    specs.append(("6", 25 * MB + 1, 170 * MB, 2.0, 1.0, 1.0))
    for c in ("1", "2", "3"):
        specs.append((c, 1, 200 * MB, 2.0, 1.0, 1.0))
    return make_profile(specs, ploidy=ploidy)


def test_baseline_range_half_to_even() -> None:
    assert baseline_range(1.90).text() == "1.50–2.50"  # noqa: RUF001
    assert baseline_range(1.90).low_inclusive and baseline_range(1.90).high_inclusive
    r3 = baseline_range(2.59)
    assert (r3.baseline, r3.low_inclusive, r3.high_inclusive) == (3, False, False)
    assert baseline_range(3.5).baseline == 4


def test_flip_point_baseline_boundary_sides() -> None:
    above, below = baseline_breakpoints(1.90)
    assert above[0] == pytest.approx(2.5001) and below[0] == pytest.approx(1.4999)
    above, below = baseline_breakpoints(2.59)
    assert above[0] == pytest.approx(3.5) and below[0] == pytest.approx(2.5)
    assert above == sorted(above) and below == sorted(below, reverse=True)
    assert all(1.0 <= p <= 8.0 for p in above + below)


def test_amplification_breakpoint() -> None:
    assert amplification_breakpoints([4.0, 6.0, 5.0], 2.0, 1.90) == pytest.approx(
        [2.0001, 2.5001, 3.0001]
    )
    assert amplification_breakpoints([4.0, 4.0], 2.0, 1.90) == pytest.approx([2.0001])
    assert amplification_breakpoints([3.0], 2.0, 1.90) == []  # already above the ploidy


def test_region_flip_point_6p_shape() -> None:
    bundle = _bundle(_shape_profile())
    f = next(f for f in bundle.findings if f.id.startswith("region:amplification-6-"))
    fp = f.flip_point
    assert fp is not None
    assert fp.above == pytest.approx(2.0001) and fp.above_call == "split into 2 regions"
    assert fp.below is None


def test_region_shrink_is_not_a_flip() -> None:
    # 4, 6, 4: just above 2.0 the 4s drop out and the 6 stays one region (boundaries move only)
    specs = [
        ("6", 1, 5 * MB, 4.0, 3.0, 1.0),
        ("6", 5 * MB + 1, 10 * MB, 6.0, 5.0, 1.0),
        ("6", 10 * MB + 1, 15 * MB, 4.0, 3.0, 1.0),
        ("6", 15 * MB + 1, 170 * MB, 2.0, 1.0, 1.0),
        ("1", 1, 200 * MB, 2.0, 1.0, 1.0),
    ]
    bundle = _bundle(make_profile(specs, ploidy=1.90))
    f = next(f for f in bundle.findings if f.id.startswith("region:amplification-6-"))
    assert f.flip_point is not None
    # the 6-copy core survives until ploidy 3.0, so the first flip is not at 2.0001
    assert f.flip_point.above == pytest.approx(3.0001)
    assert f.flip_point.above_call == ""


def test_arm_call_not_informative_on_grid() -> None:
    bundle = _bundle(_shape_profile(1.9001))
    arm = next(f for f in bundle.findings if f.id.startswith("arm:") and f.call is not None)
    assert arm.sensitivity.not_informative
    assert any("2.0001" in p for p in arm.sensitivity.not_informative)
    assert arm.sensitivity.not_informative_note == (
        "baseline stays 2 copies for any ploidy from 1.50–2.50"  # noqa: RUF001
    )
    assert "ploidy test not informative" in compact_sensitivity(arm)


def test_all_points_not_informative_status() -> None:
    bundle = _bundle(
        _shape_profile(),
        # both altered_fraction nudges fall outside the allowed range: only ploidy points run
        {"aneuploidy": {"arm.altered_fraction": 1.0, "arm.neutral_fraction": 0.97}},
    )
    score = by_id(bundle, "aneuploidy_score")
    assert score.sensitivity.status == "not_informative"
    assert compact_sensitivity(score).startswith("ploidy test not informative (baseline stays 2")


def test_no_candidate_in_range_gives_no_flip_point() -> None:
    # 20 copies stays amplified until ploidy 10, beyond the 1.0-8.0 search range
    specs = [
        ("6", 1, 5 * MB, 20.0, 19.0, 1.0),
        ("6", 5 * MB + 1, 170 * MB, 2.0, 1.0, 1.0),
        ("1", 1, 200 * MB, 2.0, 1.0, 1.0),
    ]
    bundle = _bundle(make_profile(specs, ploidy=1.90))
    f = next(f for f in bundle.findings if f.id.startswith("region:amplification-6-"))
    assert f.flip_point is None  # no candidate in 1.0-8.0: nothing searched, so no claim


def test_flip_confirmed_by_rerun() -> None:
    # A baseline boundary where the call does not actually change is skipped: a neutral gene
    # off chr6 stays neutral at 2.5001 (baseline 3), so flip, if any, is further away or None.
    bundle = _bundle(_shape_profile())
    for f in bundle.findings:
        if f.flip_point and f.flip_point.above is not None:
            assert f.flip_point.above_call is not None
            assert f.flip_point.above_call != f.call


def test_fga_wgii_get_baseline_range() -> None:
    bundle = _bundle(_shape_profile())
    assert by_id(bundle, "fga").baseline_range.baseline == 2
    assert by_id(bundle, "wgii").baseline_range.baseline == 2


def test_changed_call_is_not_marked_not_informative() -> None:
    # CCND1 at 4 copies, ploidy 2.05: gain. At ploidy 1.95 (baseline still 2) 4 >= 2 x 1.95,
    # so the call becomes amplification: that point must stay informative and status "changes".
    from onca.annotation import gene_panel
    from onca.genome import GenomeBuild

    g = next(x for x in gene_panel(GenomeBuild.GRCH38) if x.gene == "CCND1")
    specs = [
        ("11", 1, g.start - 1, 2.0, 1.0, 1.0),
        ("11", g.start, g.end, 4.0, 3.0, 1.0),
        ("11", g.end + 1, 135 * MB, 2.0, 1.0, 1.0),
        ("1", 1, 200 * MB, 2.0, 1.0, 1.0),
    ]
    f = by_id(_bundle(make_profile(specs, ploidy=2.05)), "gene:CCND1")
    assert f.call == "gain"
    assert f.sensitivity.status == "changes"
    assert any("1.9500" in p for p in f.sensitivity.changed_at)
    assert not any("1.9500" in p for p in f.sensitivity.not_informative)
    assert any("2.1500" in p for p in f.sensitivity.not_informative)


def test_unsearched_ploidy_dependent_findings_have_no_flip_point() -> None:
    bundle = _bundle(
        make_profile(
            [("X", 1, 150 * MB, 2.0, 1.0, 1.0), ("1", 1, 200 * MB, 2.0, 1.0, 1.0)], ploidy=1.9
        )
    )
    xs = [f for f in bundle.findings if f.call == "not_assessed"]
    assert xs and all(f.flip_point is None for f in xs)


def test_direction_skips_and_few_reruns(monkeypatch) -> None:  # type: ignore[no-untyped-def]
    import onca.evidence.flips as fl

    n = {"c": 0}
    orig = fl.execute_tool_with_evidence

    def wrap(*a, **k):  # type: ignore[no-untyped-def]
        n["c"] += 1
        return orig(*a, **k)

    monkeypatch.setattr(fl, "execute_tool_with_evidence", wrap)
    # 3 of 2 copies on chr 7 (gain) and 1 on chr 9 (loss), beside the chr 6 amplifications.
    shape = _shape_profile()
    extra = make_profile(
        [("7", 1, 159 * MB, 3.0, 2.0, 1.0), ("9", 1, 138 * MB, 1.0, 1.0, 0.0)]
    ).segments
    bundle = _bundle(shape.model_copy(update={"segments": (*shape.segments, *extra)}))
    flips = {f.id: f.flip_point for f in bundle.findings if f.flip_point and f.call is not None}
    calls = {f.id: f.call for f in bundle.findings}
    losses = [i for i in flips if calls[i] == "loss"]
    arm_gains = [i for i in flips if calls[i] == "gain" and i.startswith("arm:")]
    gene_gains = [i for i in flips if calls[i] == "gain" and i.startswith("gene:")]
    assert losses and arm_gains and gene_gains
    # A higher baseline cannot undo a loss, nor a lower one a gain.
    assert all(flips[i].above is None for i in losses)
    assert all(flips[i].below is None for i in arm_gains)
    # A gained gene of 3 copies becomes an amplification at ploidy 3 / 2, and nothing else.
    assert all(
        (flips[i].below, flips[i].below_call) == (pytest.approx(1.5), "amplification")
        for i in gene_gains
    )
    assert n["c"] <= 14


def test_gene_gain_flips_to_amplification_at_exact_ploidy() -> None:
    # CCND1 at 4 copies: amplification when cn >= factor x ploidy, so exactly at 4 / factor.
    from onca.annotation import gene_panel
    from onca.genome import GenomeBuild

    g = next(x for x in gene_panel(GenomeBuild.GRCH38) if x.gene == "CCND1")
    specs = [
        ("11", 1, g.start - 1, 2.0, 1.0, 1.0),
        ("11", g.start, g.end, 4.0, 3.0, 1.0),
        ("11", g.end + 1, 135 * MB, 2.0, 1.0, 1.0),
        ("1", 1, 200 * MB, 2.0, 1.0, 1.0),
    ]
    f = by_id(_bundle(make_profile(specs, ploidy=2.05)), "gene:CCND1")
    assert f.flip_point is not None
    assert f.flip_point.below is not None
    assert f.flip_point.below_call == "amplification"
    assert f.flip_point.below < 2.05
    from onca import params as P

    factor = P.value({}, "gene.amp_ploidy_factor")
    assert f.flip_point.below == pytest.approx(4 / factor)


@pytest.mark.parametrize(
    ("cn", "factor", "ploidy", "cutoff"),
    [
        (5.0, 3.0, 1.8167, 1.6666666),  # 5 / 3
        (4.0, 1.7, 2.45, 2.3529411),  # 4 / 1.7
        (3.8, 2.2, 1.9, 1.7272727),  # 3.8 / 2.2
        (4.123456789197, 2.0, 2.2, 2.0617283),  # default factor, many decimals
    ],
)
def test_amplification_flip_survives_a_cutoff_that_rounds_up(
    cn: float, factor: float, ploidy: float, cutoff: float
) -> None:
    from onca.annotation import gene_panel
    from onca.genome import GenomeBuild

    g = next(x for x in gene_panel(GenomeBuild.GRCH38) if x.gene == "CCND1")
    specs = [
        ("11", g.start, g.end, cn, cn - 1, 1.0),
        ("1", 1, 200 * MB, 2.0, 1.0, 1.0),
    ]
    params = {"gene_cn": {"gene.amp_ploidy_factor": factor}}
    fp = by_id(_bundle(make_profile(specs, ploidy=ploidy), params), "gene:CCND1").flip_point
    assert fp is not None and fp.below is not None and fp.below_call == "amplification"
    # at or below the cutoff, and no further from it than the 0.0001 test step
    assert cutoff - 0.0001 <= fp.below <= cutoff + 0.0000001


def test_real_pipeline_gene_gain_line_wording() -> None:
    from onca.annotation import gene_panel
    from onca.findings_display import assumption_lines
    from onca.genome import GenomeBuild

    g = next(x for x in gene_panel(GenomeBuild.GRCH38) if x.gene == "CCND1")
    specs = [
        ("11", 1, g.start - 1, 2.0, 1.0, 1.0),
        ("11", g.start, g.end, 4.0, 3.0, 1.0),
        ("11", g.end + 1, 135 * MB, 2.0, 1.0, 1.0),
        ("1", 1, 200 * MB, 2.0, 1.0, 1.0),
    ]
    results, bundle = run_analysis_with_evidence(
        make_profile(specs, ploidy=2.05), default_tools(FakeBackend())
    )
    line = next(x for x in assumption_lines(bundle, results) if "gene:CCND1" in x.finding_ids)
    assert " or below" in line.text and "tested at" not in line.text


# ---- Claude Science fix wave: odd baselines (demo shape: ploidy 2.59, baseline 3) -------------


def _odd_profile(ploidy: float):  # type: ignore[no-untyped-def]
    """Every autosome at 3 copies, except chr1 at 2 (a loss) and chr2 at 4 (a gain), at an odd
    baseline (3)."""
    from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length

    cn = {"1": 2.0, "2": 4.0}
    specs = []
    for c in AUTOSOMES:
        total = cn.get(c, 3.0)
        specs.append((c, 1, chromosome_length(GenomeBuild.GRCH38, c), total, total - 1, 1.0))
    return make_profile(specs, ploidy=ploidy)


def test_baseline_range_phrase_even_inclusive_odd_exclusive() -> None:
    assert baseline_range(1.90).phrase() == "from 1.50–2.50"  # noqa: RUF001
    assert baseline_range(2.59).phrase() == "above 2.50 and below 3.50"
    assert baseline_range(1.90).text() == "1.50–2.50"  # noqa: RUF001


def test_real_pipeline_odd_baseline_excludes_both_ends() -> None:
    from onca.findings_display import not_informative_line

    bundle = _bundle(_odd_profile(3.0))
    arm = by_id(bundle, "arm:1p")
    assert arm.sensitivity.not_informative_note == (
        "baseline stays 3 copies for any ploidy above 2.50 and below 3.50"
    )
    line = not_informative_line(bundle)
    assert line is not None
    assert "baseline stays 3 copies for any ploidy above 2.50 and below 3.50" in line.text
    assert "from 2.50" not in line.text


def test_real_pipeline_even_baseline_keeps_inclusive_wording() -> None:
    bundle = _bundle(_shape_profile(1.9001))
    arm = next(f for f in bundle.findings if f.id.startswith("arm:") and f.call is not None)
    assert arm.sensitivity.not_informative_note == (
        "baseline stays 2 copies for any ploidy from 1.50–2.50"  # noqa: RUF001
    )


def test_real_pipeline_inclusive_flip_reads_at_or_below() -> None:
    # Ploidy 2.59: the baseline is already 2 at ploidy 2.50 itself (half to even), so the arm
    # calls change at 2.50 or below, not "just below 2.50".
    from onca.findings_display import assumption_lines

    results, bundle = run_analysis_with_evidence(_odd_profile(2.59), default_tools(FakeBackend()))
    arm = by_id(bundle, "arm:1p")
    assert arm.flip_point is not None and arm.flip_point.below == pytest.approx(2.5)
    line = next(x for x in assumption_lines(bundle, results) if "arm:1p" in x.finding_ids)
    assert "at ploidy 2.50 or below" in line.text
    assert "just below ploidy 2.50" not in line.text


def test_real_pipeline_not_informative_nearest_flip_inclusive() -> None:
    from onca.findings_display import not_informative_line

    line = not_informative_line(_bundle(_odd_profile(3.0)))
    assert line is not None
    assert line.text.endswith(
        "The nearest ploidy that changes these calls is at 3.50 or above or at 2.50 or below."
    )


def test_real_pipeline_partly_uninformative_ploidy_names_the_points() -> None:
    # Demo 6q / 20p / 21q shape: at ploidy 2.59 the -0.20/-0.10 points move the baseline to 2
    # (informative), the +0.10/+0.20 points keep it at 3 (not informative).
    arm = by_id(_bundle(_odd_profile(2.59)), "arm:2p")
    assert arm.call == "gain" and arm.sensitivity.status == "holds"
    text = compact_sensitivity(arm)
    assert text.startswith(
        "ploidy test not informative at ploidy +0.10 (2.6900), ploidy +0.20 (2.7900) "
        "(baseline stays 3 copies for any ploidy above 2.50 and below 3.50); holds at "
        "ploidy -0.20 (2.3900), ploidy -0.10 (2.4900)"
    )


def test_real_pipeline_all_ploidy_points_uninformative_keeps_blanket_wording() -> None:
    arm = by_id(_bundle(_odd_profile(3.0)), "arm:2p")
    text = compact_sensitivity(arm)
    assert text.startswith(
        "ploidy test not informative (baseline stays 3 copies for any ploidy above 2.50 and "
        "below 3.50); holds at arm altered-fraction cutoff"
    )
