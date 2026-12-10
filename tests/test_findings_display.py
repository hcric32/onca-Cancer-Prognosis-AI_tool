"""Finding entries grouped by genome location (traceable report, spec 5.2 and 5.8)."""

from __future__ import annotations

import re
from functools import cache
from pathlib import Path

from onca.evidence.build import run_analysis_with_evidence
from onca.evidence.model import EvidenceBundle, Sensitivity
from onca.findings_display import (
    ARM_SCALE_SHARE,
    NO_ASSUMPTIONS,
    FindingEntry,
    FindingsView,
    assumption_lines,
    build_findings,
    figure_text,
    figures_for,
    top_cin,
)
from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length
from onca.models import TumourProfile
from onca.results import AnalysisResults
from onca.subclonal.evidence import SubclonalEvidence
from onca.tools.registry import default_tools
from tests.helpers import SegmentSpec, busy_profile, make_profile, uniform_profile
from tests.test_cin_signatures import FakeBackend

ARM_6P_END = 58_500_000  # GRCh38 arm table


@cache
def _busy() -> tuple[AnalysisResults, EvidenceBundle]:
    profile = busy_profile().model_copy(update={"purity": 0.7})
    return run_analysis_with_evidence(profile, default_tools(FakeBackend()))


def _with_pieces(pieces: dict[str, list[tuple[int, int, float]]]) -> TumourProfile:
    """Every autosome at 1+1 copies, except listed pieces (start, end, total copies)."""
    specs: list[SegmentSpec] = []
    build = GenomeBuild.GRCH38
    for c in AUTOSOMES:
        length = chromosome_length(build, c)
        pos = 1
        for start, end, cn in pieces.get(c, []):
            if start > pos:
                specs.append((c, pos, start - 1, 2.0, 1.0, 1.0))
            minor = 0.0 if cn < 2 else 1.0
            specs.append((c, start, end, cn, cn - minor, minor))
            pos = end + 1
        if pos <= length:
            specs.append((c, pos, length, 2.0, 1.0, 1.0))
    return make_profile(specs)


@cache
def _arm_amp() -> tuple[AnalysisResults, EvidenceBundle]:
    """All of 6p at 8 copies: an amplification region covering the whole arm."""
    profile = _with_pieces({"6": [(1, ARM_6P_END, 8.0)]})
    return run_analysis_with_evidence(profile, default_tools(FakeBackend()))


@cache
def _focal_amp() -> tuple[AnalysisResults, EvidenceBundle]:
    """A 1 Mb amplification on 6p and a small deep deletion on 9p."""
    profile = _with_pieces(
        {"6": [(43_000_000, 44_000_000, 8.0)], "9": [(21_900_000, 22_000_000, 0.0)]}
    )
    return run_analysis_with_evidence(profile, default_tools(FakeBackend()))


def _entries(view: FindingsView) -> list[FindingEntry]:
    return [e for g in view.groups for e in g.entries]


def _entry(view: FindingsView, finding_id: str) -> FindingEntry:
    return next(e for e in _entries(view) if e.finding_id == finding_id)


def _region_id(bundle: EvidenceBundle, prefix: str) -> str:
    return next(f.id for f in bundle.findings if f.id.startswith(prefix))


def _replace(bundle: EvidenceBundle, finding_id: str, **update: object) -> EvidenceBundle:
    findings = [f.model_copy(update=update) if f.id == finding_id else f for f in bundle.findings]
    return bundle.model_copy(update={"findings": findings})


def test_genome_wide_group_comes_first_in_fixed_order() -> None:
    results, bundle = _busy()
    view = build_findings(bundle, results)
    genome = view.groups[0]
    assert genome.key == "genome" and genome.title == "Genome-wide"
    ids = [e.finding_id for e in genome.entries]
    assert ids[:7] == [
        "ploidy",
        "purity",
        "wgd",
        "fga",
        "wgii",
        "loh_fraction",
        "homdel_fraction",
    ]
    assert ids[7] == "aneuploidy_score"
    assert ids[8:] == [f.id for f in top_cin(bundle.findings)] == ["cin:CX1", "cin:CX3", "cin:CX2"]
    assert all(e.location == "genome-wide" for e in genome.entries)
    assert "subclonal" not in ids  # no mutation file given


def test_subclonal_entry_closes_the_genome_group() -> None:
    results, bundle = _busy()
    ev = SubclonalEvidence(
        answer="yes",
        reasons=[],
        clonal_fraction=0.62,
        uncertainty=0.15,
        n_snvs=3412,
        nrpcc=18.2,
        purity_used=0.6,
        purity_source="caller",
        assay="wgs",
        snv_ccfs=[0.5, 0.95],
        pyclone_version="0.13",
        cutoffs={},
        validated=True,
        qc_flags=[],
    )
    with_ev = results.model_copy(update={"subclonal": ev, "mutations_given": True})
    entry = build_findings(bundle, with_ev).groups[0].entries[-1]
    assert entry.finding_id == "subclonal" and entry.title == "Subclonal evidence"
    assert entry.figures == [9] and entry.status == "validated"
    assert entry.evidence == (
        "Evidence of a subclonal population: yes; approximate clonal fraction 0.62 "
        "(a rough estimate, accuracy unchecked)"
    )


def test_chromosome_groups_hold_arm_then_region_entries() -> None:
    results, bundle = _arm_amp()
    view = build_findings(bundle, results)
    keys = [g.key for g in view.groups]
    assert keys == ["genome", "6"]
    six = view.groups[1]
    assert six.title == "Chromosome 6"
    assert [e.finding_id for e in six.entries] == ["arm:6p", _region_id(bundle, "region:")]
    assert six.entries[0].title == "6p gain" and six.entries[0].location == "6p (arm)"
    assert six.entries[1].title == "Amplified region"
    assert six.entries[1].location == "chr6:1-58,500,000"


def test_chromosome_groups_follow_natural_order() -> None:
    results, bundle = _focal_amp()
    assert [g.key for g in build_findings(bundle, results).groups] == ["genome", "6", "9"]


def test_quiet_chromosomes_listed_and_not_grouped() -> None:
    results, bundle = _busy()
    view = build_findings(bundle, results)
    grouped = [g.key for g in view.groups[1:]]
    assert grouped == ["18"]
    assert view.quiet_chromosomes == [c for c in AUTOSOMES if c != "18"]


def test_region_entry_names_genes_with_trace_rows() -> None:
    results, bundle = _focal_amp()
    view = build_findings(bundle, results)
    rid = _region_id(bundle, "region:amplification-6")
    entry = _entry(view, rid)
    region = next(r for r in bundle.tables["regions"] if f"region:{r['region_id']}" == rid)
    assert [g.symbol for g in entry.genes] == list(region["genes"]) and entry.genes
    rows = {r["symbol"]: r for r in bundle.tables["genes"]}
    for g in entry.genes:
        assert g.segment_ids == list(region["segment_ids"])
        row = rows[g.symbol]
        assert (g.chromosome, g.start, g.end) == (row["chromosome"], row["start"], row["end"])
        assert g.copy_number == row["copy_number"] and g.state == row["state"]
    assert entry.figures == [3]
    assert entry.evidence.startswith("peak copy number 8.00; named genes at 8.00 (cutoff ")
    assert re.search(r", margin \+\d+\.\d\d copies\); genes ", entry.evidence)
    deep = _entry(view, _region_id(bundle, "region:deep_deletion-9"))
    assert deep.title == "Deep-deleted region"
    assert deep.evidence.startswith("lowest copy number 0.00")


def test_arm_entry_counts_gained_or_lost_genes() -> None:
    results, bundle = _busy()
    entry = _entry(build_findings(bundle, results), "arm:18p")
    arm = next(r for r in bundle.tables["arms"] if r["arm"] == "18p")
    lost = [
        r["symbol"]
        for r in bundle.tables["genes"]
        if r["chromosome"] == "18"
        and r["state"] == "loss"
        and arm["start"] <= (r["start"] + r["end"]) / 2 <= arm["end"]
    ]
    assert lost
    assert entry.title == "18p loss" and entry.figures == [2, 7]
    assert re.match(r"\d+% of the arm lost \(cutoff 80%, margin \+", entry.evidence)
    assert entry.evidence.endswith(f"; {len(lost)} panel genes at loss")
    assert f"panel genes at loss: {', '.join(lost)}" in entry.detail
    assert entry.genes == []


def test_figures_and_figure_text() -> None:
    assert figure_text(3) == "Figure 3 (regions)"
    assert figures_for("arm:6p") == [2, 7] and figures_for("region:amplification-6-1") == [3]
    assert figures_for("wgd") == [1] and figures_for("cin:CX1") == [8]
    assert figures_for("aneuploidy_score") == [2, 7] and figures_for("subclonal") == [9]
    assert figures_for("something_new") == []


def test_fragile_entry_names_changed_at() -> None:
    results, original = _busy()
    changed = Sensitivity(status="changes", tested=["ploidy 2.00"], changed_at=["ploidy 2.00"])
    bundle = _replace(original, "ploidy", sensitivity=changed)
    entry = _entry(build_findings(bundle, results), "ploidy")
    assert entry.fragile == "depends on assumptions: changes at ploidy 2.00"
    assert _entry(build_findings(original, results), "ploidy").fragile is None


def test_arm_scale_flag_on_amplification_covering_arm() -> None:
    results, bundle = _arm_amp()
    entry = _entry(build_findings(bundle, results), _region_id(bundle, "region:"))
    assert ARM_SCALE_SHARE == 0.9
    assert entry.arm_scale is not None
    assert entry.arm_scale.startswith("spans 100% of 6p: an arm-level gain to 8.00 copies")
    assert entry.arm_scale.endswith("), not a focal amplification")
    assert "at this ploidy (cutoff " in entry.arm_scale


def test_no_arm_scale_flag_on_focal_region() -> None:
    results, bundle = _focal_amp()
    view = build_findings(bundle, results)
    for prefix in ("region:amplification-6", "region:deep_deletion-9"):
        assert _entry(view, _region_id(bundle, prefix)).arm_scale is None


def test_refused_finding_entry_has_reason_no_figure() -> None:
    results, bundle = _busy()
    bundle = _replace(
        bundle,
        "loh_fraction",
        status="skipped",
        reason="no allele-specific copy number",
        value=None,
        margin=None,
        threshold=None,
        sensitivity=Sensitivity(status="changes", changed_at=["ploidy 2.00"]),
    )
    entry = _entry(build_findings(bundle, results), "loh_fraction")
    assert entry.evidence == "skipped — no allele-specific copy number"
    assert entry.figures == [] and entry.fragile is None and entry.detail == []


def test_flat_profile_has_only_genome_group() -> None:
    results, bundle = run_analysis_with_evidence(
        uniform_profile(1.0, 1.0), default_tools(FakeBackend())
    )
    view = build_findings(bundle, results)
    assert [g.key for g in view.groups] == ["genome"]
    assert view.quiet_chromosomes == list(AUTOSOMES)


def test_status_word_replaces_inline_tags() -> None:
    for results, bundle in (_busy(), _focal_amp(), _arm_amp()):
        for e in _entries(build_findings(bundle, results)):
            assert "(not validated)" not in e.evidence
            assert e.status.startswith(("validated", "not validated", "custom parameters"))
    results, bundle = _busy()
    assert _entry(build_findings(bundle, results), "cin:CX1").status == "not validated"


def test_build_findings_is_deterministic() -> None:
    for results, bundle in (_busy(), _focal_amp(), _arm_amp()):
        first = build_findings(bundle, results).model_dump_json()
        assert first == build_findings(bundle, results).model_dump_json()


def test_bundle_read_from_disk_gives_the_same_entries(tmp_path: Path) -> None:
    from onca.evidence.bundle import read_bundle, write_bundle
    from onca.results import write_results

    results, bundle = _focal_amp()
    rp = tmp_path / "results.json"
    write_results(results, rp)
    on_disk = read_bundle(write_bundle(bundle, tmp_path, rp), rp)
    view = build_findings(on_disk, results)
    assert view == build_findings(bundle, results)
    entry = _entry(view, _region_id(bundle, "region:amplification-6"))
    assert entry.location == "chr6:43,000,000-44,000,000"


def test_arm_with_genes_in_a_region_points_to_the_region_entry() -> None:
    results, bundle = _arm_amp()
    entry = _entry(build_findings(bundle, results), "arm:6p")
    amplified = [
        r["symbol"]
        for r in bundle.tables["genes"]
        if r["chromosome"] == "6" and r["state"] == "amplification"
    ]
    assert amplified
    assert "panel genes at gain" not in entry.evidence
    assert entry.evidence.endswith(
        f"; {len(amplified)} panel genes amplified, named in the region entry"
    )


def test_arm_with_no_genes_at_its_call_has_no_gene_count() -> None:
    results, bundle = _busy()
    genes = [
        {**r, "state": "neutral"} if r["chromosome"] == "18" else r for r in bundle.tables["genes"]
    ]
    bundle = bundle.model_copy(update={"tables": {**bundle.tables, "genes": genes}})
    entry = _entry(build_findings(bundle, results), "arm:18p")
    assert "panel genes" not in entry.evidence
    assert entry.evidence.endswith(")")
    assert not any(d.startswith("panel genes") for d in entry.detail)


# ---- calls that depend on assumptions (Task 2) --------------------------------------------

PLOIDY_UP = ["ploidy +0.10 (2.0001)", "ploidy +0.20 (2.1001)"]


@cache
def _two_amps() -> tuple[AnalysisResults, EvidenceBundle]:
    profile = _with_pieces(
        {"6": [(43_000_000, 44_000_000, 8.0)], "4": [(55_000_000, 56_000_000, 8.0)]}
    )
    return run_analysis_with_evidence(profile, default_tools(FakeBackend()))


def _amp_ids(bundle: EvidenceBundle) -> list[str]:
    return [f.id for f in bundle.findings if f.id.startswith("region:amplification")]


def _fragile_bundle(bundle: EvidenceBundle, ids: list[str], changed: list[str]) -> EvidenceBundle:
    sens = Sensitivity(status="changes", tested=changed, changed_at=changed)
    for i in ids:
        bundle = _replace(bundle, i, sensitivity=sens)
    return bundle


def test_regions_with_same_change_merge_into_one_line() -> None:
    results, bundle = _two_amps()
    ids = _amp_ids(bundle)
    assert len(ids) == 2
    bundle = _replace(bundle, "ploidy", value=1.9001)
    lines = assumption_lines(_fragile_bundle(bundle, ids, PLOIDY_UP), results)
    assert len(lines) == 1
    assert lines[0].finding_ids == ids
    assert lines[0].text.startswith("2 amplification regions (chr4, chr6)")
    assert (
        "are no longer called if ploidy is raised by 0.10 or 0.20 "
        "(tested at 2.0001 and 2.1001; Onca's estimate 1.9001)"
    ) in lines[0].text


def test_regions_with_different_changes_stay_separate() -> None:
    results, bundle = _two_amps()
    a, b = _amp_ids(bundle)
    bundle = _fragile_bundle(bundle, [a], PLOIDY_UP[:1])
    bundle = _fragile_bundle(bundle, [b], PLOIDY_UP)
    lines = assumption_lines(bundle, results)
    assert [x.finding_ids for x in lines] == [[a], [b]]
    assert lines[0].text.startswith("1 amplification region (")


def test_genes_in_listed_region_are_folded_not_listed() -> None:
    results, bundle = _focal_amp()
    rid = _region_id(bundle, "region:amplification-6")
    region = next(r for r in bundle.tables["regions"] if f"region:{r['region_id']}" == rid)
    symbols = list(region["genes"])
    assert symbols
    bundle = _fragile_bundle(bundle, [rid], PLOIDY_UP)
    gene_ids = [f"gene:{s}" for s in symbols]
    bundle = _fragile_bundle(bundle, gene_ids, PLOIDY_UP)
    lines = assumption_lines(bundle, results)
    assert len(lines) == 1
    assert lines[0].finding_ids[0] == rid
    assert set(gene_ids) <= set(lines[0].finding_ids)
    assert not any(all(i.startswith("gene:") for i in x.finding_ids) for x in lines)
    assert f"including the {len(symbols)} amplified genes on 6p" in lines[0].text


def _clean(bundle: EvidenceBundle) -> EvidenceBundle:
    """Every finding holds under sensitivity and none is borderline."""
    clean = [
        f.model_copy(update={"sensitivity": Sensitivity(status="holds"), "borderline": False})
        for f in bundle.findings
    ]
    return bundle.model_copy(update={"findings": clean})


def test_other_finding_change_line() -> None:
    results, bundle = _busy()
    bundle = _clean(bundle)
    changed = ["arm.altered_fraction 75%"]
    sens = Sensitivity(status="changes", tested=changed, changed_at=changed)
    bundle = _replace(bundle, "aneuploidy_score", sensitivity=sens)
    lines = assumption_lines(bundle, results)
    line = next(x for x in lines if x.finding_ids == ["aneuploidy_score"])
    assert line.text == "Aneuploidy score: changes at arm.altered_fraction 75%"


def test_borderline_line_comes_last_with_margin() -> None:
    results, bundle = _busy()
    bundle = _clean(bundle)
    changed = ["arm.altered_fraction 75%"]
    sens = Sensitivity(status="changes", tested=changed, changed_at=changed)
    bundle = _replace(bundle, "aneuploidy_score", sensitivity=sens)
    bundle = _replace(bundle, "wgii", borderline=True, margin=0.012, margin_units="fraction")
    lines = assumption_lines(bundle, results)
    assert [x.finding_ids for x in lines] == [["aneuploidy_score"], ["wgii"]]
    title = next(f.title for f in bundle.findings if f.id == "wgii")
    assert lines[1].text == f"Borderline: {title} (margin +1.2 points)"


def test_refused_finding_is_not_an_assumption_line() -> None:
    results, bundle = _busy()
    bundle = _replace(
        bundle,
        "loh_fraction",
        status="skipped",
        reason="no allele-specific copy number",
        sensitivity=Sensitivity(status="changes", changed_at=["ploidy +0.10 (2.0001)"]),
        borderline=True,
    )
    assert all("loh_fraction" not in x.finding_ids for x in assumption_lines(bundle, results))


def test_ploidy_label_shows_shift_and_four_decimals() -> None:
    _, bundle = _busy()
    tested = [t for f in bundle.findings for t in f.sensitivity.tested if t.startswith("ploidy")]
    assert tested
    assert all(re.fullmatch(r"ploidy [+-]0\.[12]0 \(\d+\.\d{4}\)", t) for t in tested)
    assert any(t.startswith("ploidy +0.10 (") for t in tested)


def test_no_changes_gives_empty_list() -> None:
    results, bundle = _busy()
    clean = [
        f.model_copy(update={"sensitivity": Sensitivity(status="holds"), "borderline": False})
        for f in bundle.findings
    ]
    assert assumption_lines(bundle.model_copy(update={"findings": clean}), results) == []
    assert NO_ASSUMPTIONS == "No call changed under the sensitivity checks."


def test_ploidy_estimate_comes_from_the_ploidy_finding() -> None:
    results, bundle = _two_amps()
    ids = _amp_ids(bundle)
    bundle = _replace(bundle, "ploidy", value=1.98764)
    lines = assumption_lines(_fragile_bundle(bundle, ids, PLOIDY_UP), results)
    assert "Onca's estimate 1.9876)" in lines[0].text


# ---- real-data check fixes (Task 5) ------------------------------------------------------

PLOIDY_DOWN = ["ploidy -0.20 (2.3928)", "ploidy -0.10 (2.4928)"]


def test_many_arm_changes_merge_into_one_line_with_baseline_clause() -> None:
    results, bundle = _busy()
    bundle = _clean(bundle)
    bundle = _replace(bundle, "ploidy", value=2.5928)
    arms = [f.id for f in bundle.findings if f.id.startswith("arm:")]
    assert len(arms) >= 5
    bundle = _fragile_bundle(bundle, arms, PLOIDY_DOWN)
    lines = assumption_lines(bundle, results)
    assert len(lines) == 1 and lines[0].finding_ids == arms
    assert lines[0].text.startswith(f"{len(arms)} arm calls (")
    assert (
        "change if ploidy is lowered by 0.10 or 0.20 (tested at 2.4928 and 2.3928; "
        "Onca's estimate 2.5928); the baseline copy number changes from 3 to 2 there"
    ) in lines[0].text


def test_no_baseline_clause_when_rounding_holds() -> None:
    results, bundle = _two_amps()
    bundle = _replace(bundle, "ploidy", value=1.9001)
    lines = assumption_lines(_fragile_bundle(bundle, _amp_ids(bundle), PLOIDY_UP), results)
    assert "baseline" not in lines[0].text


def test_region_entry_names_its_genes_and_traces_them() -> None:
    results, bundle = _arm_amp()
    entry = _entry(build_findings(bundle, results), _region_id(bundle, "region:"))
    symbols = [g.symbol for g in entry.genes]
    assert symbols
    assert entry.evidence.endswith("genes " + ", ".join(symbols))
    assert entry.detail[0].startswith(f"Genes: {symbols[0]} chr6:")
    assert "copies (seg" in entry.detail[0]


def test_subclonal_entry_has_one_status_word() -> None:
    results, bundle = _busy()
    ev = SubclonalEvidence(
        answer="yes",
        reasons=[],
        clonal_fraction=0.62,
        uncertainty=0.15,
        n_snvs=3412,
        nrpcc=18.2,
        purity_used=0.6,
        purity_source="caller",
        assay="wgs",
        snv_ccfs=[0.5, 0.95],
        pyclone_version="0.13",
        cutoffs={},
        validated=True,
        qc_flags=[],
    )
    with_ev = results.model_copy(update={"subclonal": ev, "mutations_given": True})
    entry = build_findings(bundle, with_ev).groups[0].entries[-1]
    assert entry.status == "validated" and "validated" not in entry.evidence
