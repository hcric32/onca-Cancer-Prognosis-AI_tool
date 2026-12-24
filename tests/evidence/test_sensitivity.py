import re

from onca.annotation import gene_panel
from onca.evidence.build import run_analysis_with_evidence
from onca.genome import GenomeBuild
from onca.tools.genome_state import ploidy_and_baseline
from onca.tools.registry import default_tools
from tests.evidence.test_wgd_evidence import _profile as wgd_profile
from tests.helpers import busy_profile, make_profile
from tests.test_cin_signatures import FakeBackend


def _bundle(prof, params=None):  # type: ignore[no-untyped-def]
    return run_analysis_with_evidence(prof, default_tools(FakeBackend()), params=params)[1]


def test_clear_wgd_holds() -> None:
    f = next(x for x in _bundle(wgd_profile(0.9)).findings if x.id == "wgd")
    assert f.sensitivity.status == "holds" and f.sensitivity.tested


def test_borderline_wgd_changes_under_threshold_nudge() -> None:
    f = next(x for x in _bundle(wgd_profile(0.53)).findings if x.id == "wgd")
    assert f.sensitivity.status == "changes"
    assert any(lbl.startswith("wgd.fraction") for lbl in f.sensitivity.changed_at)


def test_out_of_range_nudge_is_not_checked_and_others_run() -> None:
    b = _bundle(busy_profile(), {"aneuploidy": {"arm.altered_fraction": 1.0}})
    rows = [
        r
        for r in b.tables["sensitivity"]
        if r["parameter"] == "arm.altered_fraction" and r["tested_value"] > 1.0
    ]
    assert rows and all(r["holds"] == "not_checked" and "allowed range" in r["note"] for r in rows)
    assert any(
        r["parameter"] == "ploidy" and r["holds"] != "not_checked" for r in b.tables["sensitivity"]
    )


def test_purity_recorded_as_not_applicable() -> None:
    rows = [r for r in _bundle(busy_profile()).tables["sensitivity"] if r["parameter"] == "purity"]
    assert len(rows) == 1 and "no M1 call depends on purity" in rows[0]["note"]


def test_continuous_and_cin_findings_not_checked() -> None:
    b = _bundle(busy_profile())
    for f in b.findings:
        if f.id in {"ploidy", "fga", "wgii"} or f.id.startswith("cin:"):
            assert f.sensitivity.status == "not_checked"


def test_manifest_grid_and_row_count_recorded() -> None:
    b = _bundle(busy_profile())
    assert b.manifest.sensitivity_grid
    assert b.manifest.tables["sensitivity"].rows == len(b.tables["sensitivity"])


def _region_finding(b, region_type="amplification"):  # type: ignore[no-untyped-def]
    return next(f for f in b.findings if f.id.startswith("region:" + region_type))


def _amp_profile(with_core: bool):  # type: ignore[no-untyped-def]
    g = next(x for x in gene_panel(GenomeBuild.GRCH38) if x.gene == "CCND1")

    def build(flank_cn: float):  # type: ignore[no-untyped-def]
        specs = [("11", 1, g.start - 20_001, 2.0, 1.0, 1.0)]
        if with_core:
            specs += [
                ("11", g.start - 20_000, g.start - 10_001, flank_cn, flank_cn - 1, 1.0),
                ("11", g.start - 10_000, g.end + 1000, 9.0, 8.0, 1.0),
                ("11", g.end + 1001, 135_000_000, 2.0, 1.0, 1.0),
            ]
        else:
            specs += [
                ("11", g.start - 20_000, g.end + 1000, flank_cn, flank_cn - 1, 1.0),
                ("11", g.end + 1001, 135_000_000, 2.0, 1.0, 1.0),
            ]
        specs.append(("2", 1, 240_000_000, 2.0, 1.0, 1.0))
        return make_profile(specs)

    flank = 4.0
    for _ in range(3):
        flank = 2 * ploidy_and_baseline(build(flank))[0] + 0.1
    return build(flank)


def test_skipped_points_are_stated_in_the_note() -> None:
    b = _bundle(busy_profile(), {"aneuploidy": {"arm.altered_fraction": 1.0}})
    arm = next(f for f in b.findings if f.id.startswith("arm:") and f.call is not None)
    assert arm.sensitivity.status in {"holds", "changes"}
    assert arm.sensitivity.note and "of 8 checks not run" in arm.sensitivity.note
    assert "allowed range" in arm.sensitivity.note
    clear = next(x for x in _bundle(wgd_profile(0.9)).findings if x.id == "wgd")
    assert clear.sensitivity.note is None


def test_region_boundary_shift_still_holds_with_note() -> None:
    b = _bundle(_amp_profile(with_core=True))
    f = _region_finding(b)
    assert f.sensitivity.status == "holds"
    rows = [r for r in b.tables["sensitivity"] if r["finding_id"] == f.id]
    assert any("boundaries shift to chr11:" in r["note"] for r in rows)
    assert all(r["holds"] == "true" for r in rows)


def test_vanishing_region_changes_with_not_found_note() -> None:
    b = _bundle(_amp_profile(with_core=False))
    f = _region_finding(b)
    assert f.sensitivity.status == "changes"
    rows = [r for r in b.tables["sensitivity"] if r["finding_id"] == f.id and r["holds"] == "false"]
    assert rows and all("region not found at ploidy" in r["note"] for r in rows)


def test_region_findings_skip_gene_offset_points() -> None:
    b = _bundle(_amp_profile(with_core=True))
    for f in b.findings:
        if f.id.startswith("region:"):
            assert not any(t.startswith("gene.") for t in f.sensitivity.tested)
            assert not any(
                r["parameter"].startswith("gene.")
                for r in b.tables["sensitivity"]
                if r["finding_id"] == f.id
            )


def test_purity_row_has_no_tested_value() -> None:
    rows = [r for r in _bundle(busy_profile()).tables["sensitivity"] if r["parameter"] == "purity"]
    assert rows[0]["tested_value"] is None


def _split_profile():  # type: ignore[no-untyped-def]
    g = next(x for x in gene_panel(GenomeBuild.GRCH38) if x.gene == "CCND1")
    a, z = g.start - 20_000, g.end + 1000
    third = (z - a) // 3

    def build(mid_cn: float):  # type: ignore[no-untyped-def]
        return make_profile(
            [
                ("11", 1, a - 1, 2.0, 1.0, 1.0),
                ("11", a, a + third, 9.0, 8.0, 1.0),
                ("11", a + third + 1, a + 2 * third, mid_cn, mid_cn - 1, 1.0),
                ("11", a + 2 * third + 1, z, 9.0, 8.0, 1.0),
                ("11", z + 1, 135_000_000, 2.0, 1.0, 1.0),
                ("2", 1, 240_000_000, 2.0, 1.0, 1.0),
            ]
        )

    mid = 4.0
    for _ in range(3):
        mid = 2 * ploidy_and_baseline(build(mid))[0] + 0.1
    return build(mid)


def test_split_region_changes_with_split_note() -> None:
    b = _bundle(_split_profile())
    f = _region_finding(b)
    assert f.sensitivity.status == "changes"
    rows = [r for r in b.tables["sensitivity"] if r["finding_id"] == f.id and r["holds"] == "false"]
    assert rows and all("split into 2 regions: chr11:" in r["note"] for r in rows)
    assert f.sensitivity.changed_at


def test_boundary_note_uses_exact_coordinates_and_threshold_labels_read_like_rules() -> None:
    b = _bundle(_amp_profile(with_core=True))
    notes = [r["note"] for r in b.tables["sensitivity"] if "boundaries shift" in r["note"]]
    assert notes and all(re.search(r"chr11:\d{1,3}(,\d{3})+-\d{1,3}(,\d{3})+", n) for n in notes)
    arm = next(f for f in _bundle(busy_profile()).findings if f.id.startswith("arm:"))
    assert any(
        t.startswith("arm.altered_fraction ") and t.endswith("%") for t in arm.sensitivity.tested
    )


# --- Final fix wave: applicability, new nudges, baseline notes ---------------------------


def test_wgd_count_excludes_ploidy_points() -> None:
    f = next(x for x in _bundle(wgd_profile(0.9)).findings if x.id == "wgd")
    assert f.sensitivity.status == "holds"
    assert f.sensitivity.tested and all(t.startswith("wgd.fraction") for t in f.sensitivity.tested)
    assert len(f.sensitivity.tested) == 2
    assert [t for t in f.sensitivity.not_applicable if t.startswith("ploidy")]
    assert f.sensitivity.note is None  # not-applicable points are not "not run"


def test_amplification_just_over_the_cutoff_changes_when_ploidy_rises() -> None:
    # Ploidy 2.0, so the cutoff is 4.0. At ploidy 2.1 it is 4.2 and at 2.2 it is 4.4: a gene at
    # 4.1 copies stops being amplified at both, and a gene at 9 copies at neither.
    ccnd1 = next(x for x in gene_panel(GenomeBuild.GRCH38) if x.gene == "CCND1")
    erbb2 = next(x for x in gene_panel(GenomeBuild.GRCH38) if x.gene == "ERBB2")
    prof = make_profile(
        [
            ("11", ccnd1.start - 1000, ccnd1.end + 1000, 4.1, 3.1, 1.0),
            ("17", erbb2.start - 1000, erbb2.end + 1000, 9.0, 8.0, 1.0),
            ("2", 1, 240_000_000, 2.0, 1.0, 1.0),
        ],
        ploidy=2.0,
    )
    by_id = {f.id: f for f in _bundle(prof).findings}
    fragile, clear = by_id["gene:CCND1"], by_id["gene:ERBB2"]
    assert fragile.call == clear.call == "amplification"
    assert fragile.sensitivity.status == "changes"
    assert fragile.sensitivity.changed_at == ["ploidy +0.10 (2.1000)", "ploidy +0.20 (2.2000)"]
    assert clear.sensitivity.status == "holds" and len(clear.sensitivity.tested) == 4


def _deep_profile(min_cn: float):  # type: ignore[no-untyped-def]
    g = next(x for x in gene_panel(GenomeBuild.GRCH38) if x.gene == "CDKN2A")
    return make_profile(
        [
            ("9", 1, g.start - 1, 2.0, 1.0, 1.0),
            ("9", g.start, g.end, min_cn, min_cn, 0.0),
            ("9", g.end + 1, 138_000_000, 2.0, 1.0, 1.0),
            ("2", 1, 240_000_000, 2.0, 1.0, 1.0),
        ]
    )


def test_deep_deleted_gene_changes_under_the_deep_cutoff_nudge() -> None:
    b = _bundle(_deep_profile(0.49))
    f = next(x for x in b.findings if x.id == "gene:CDKN2A")
    assert f.call == "deep_deletion"
    assert f.sensitivity.status == "changes"
    assert f.sensitivity.changed_at == ["gene.deep_deletion_cn 0.4"]
    assert sorted(f.sensitivity.tested) == [
        "gene.deep_deletion_cn 0.4",
        "gene.deep_deletion_cn 0.6",
    ]
    na = f.sensitivity.not_applicable
    assert any(t.startswith("ploidy") for t in na) and any(t.startswith("gene.gain") for t in na)
    region = next(x for x in b.findings if x.id.startswith("region:deep_deletion"))
    assert region.sensitivity.status == "changes"
    assert all(t.startswith("gene.deep_deletion_cn") for t in region.sensitivity.tested)


def test_neutral_arm_near_cutoff_changes_under_the_neutral_fraction_nudge() -> None:
    from onca.annotation import arms

    p = next(a for a in arms(GenomeBuild.GRCH38) if a.name == "17p")
    cut = p.start + int(0.18 * p.length)
    prof = make_profile(
        [
            ("17", p.start, cut, 3.0, 2.0, 1.0),
            ("17", cut + 1, 83_000_000, 2.0, 1.0, 1.0),
            *[(c, 1, 100_000_000, 2.0, 1.0, 1.0) for c in ("1", "2", "3", "4", "5")],
        ]
    )
    f = next(x for x in _bundle(prof).findings if x.id == "arm:17p")
    assert f.call == "neutral"
    assert f.sensitivity.status == "changes"
    assert f.sensitivity.changed_at == ["arm.neutral_fraction 15%"]
    assert not any(t.startswith("arm.altered_fraction") for t in f.sensitivity.tested)


def test_not_applicable_points_are_not_counted_or_written() -> None:
    b = _bundle(busy_profile())
    for f in b.findings:
        s = f.sensitivity
        assert not set(s.tested) & set(s.not_applicable), f.id
        rows = {r["parameter"] for r in b.tables["sensitivity"] if r["finding_id"] == f.id}
        assert all(not t.startswith(tuple(rows)) for t in s.not_applicable if rows), f.id
    gain = next(f for f in b.findings if f.id.startswith("arm:") and f.call in ("gain", "loss"))
    assert not any(t.startswith("arm.neutral_fraction") for t in gain.sensitivity.tested)
    assert any(t.startswith("arm.neutral_fraction") for t in gain.sensitivity.not_applicable)


def test_a_call_with_no_applicable_point_is_not_checked() -> None:
    b = _bundle(_deep_profile(0.49))
    f = next(x for x in b.findings if x.call == "not_covered")
    assert f.sensitivity.status == "not_checked"
    assert f.sensitivity.note == "no sensitivity point applies to this call"
    assert not f.sensitivity.tested


def test_ploidy_point_that_moves_the_baseline_says_so() -> None:
    b = _bundle(busy_profile())  # ploidy about 2.67: baseline 3, and 2 at ploidy 2.47
    arm = next(f for f in b.findings if f.id.startswith("arm:") and f.call is not None)
    assert arm.sensitivity.note and "baseline becomes 2 copies at ploidy 2.47" in (
        arm.sensitivity.note
    )
    rows = [
        r
        for r in b.tables["sensitivity"]
        if r["finding_id"] == arm.id and r["parameter"] == "ploidy" and r["tested_value"] < 2.5
    ]
    assert rows and all(r["note"].startswith("baseline becomes 2 copies") for r in rows)
    wgd = next(f for f in b.findings if f.id == "wgd")
    assert not (wgd.sensitivity.note or "").count("baseline")


def test_zero_borderline_margin_is_not_a_test() -> None:
    # A margin of 0 leaves the cutoff where it was, so re-running it proves nothing.
    params = {"wgd": {"wgd.borderline": 0.0}, "gene_cn": {"gene.borderline": 0.0}}
    b = _bundle(wgd_profile(0.7), params)
    f = next(f for f in b.findings if f.id == "wgd")
    assert f.sensitivity.status == "not_checked" and f.sensitivity.tested == []
    assert "margin" in (f.sensitivity.note or "")
    rows = [r for r in b.tables["sensitivity"] if r["finding_id"] == "wgd"]
    assert len(rows) == 2
    assert all(r["holds"] == "not_checked" and "margin" in r["note"] for r in rows)
    genes = [f for f in b.findings if f.tool == "gene_cn" and f.sensitivity.tested]
    assert genes  # the ploidy points still run, and only those
    assert all(t.startswith("ploidy") for f in genes for t in f.sensitivity.tested)
