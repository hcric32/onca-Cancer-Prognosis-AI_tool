"""Finding entries grouped by genome location (traceable report, spec 5.2 and 5.8)."""

from __future__ import annotations

import re
from functools import cache
from pathlib import Path

import pytest

from onca.evidence.build import run_analysis_with_evidence
from onca.evidence.model import EvidenceBundle, Finding, Sensitivity
from onca.findings_display import (
    ARM_SCALE_SHARE,
    NO_ASSUMPTIONS,
    FindingEntry,
    FindingsView,
    _assumption_lines,
    assumption_lines,
    build_findings,
    figure_text,
    figures_for,
    region_title,
    top_cin,
    two_hit_entries,
)
from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length
from onca.models import TumourProfile
from onca.results import AnalysisResults
from onca.subclonal.evidence import SubclonalEvidence
from onca.tools.registry import default_tools
from onca.two_hit.model import GeneTwoHit, TwoHitBlock
from tests.helpers import SegmentSpec, busy_profile, make_profile, uniform_profile
from tests.test_cin_signatures import FakeBackend
from tests.test_two_hit_display import _gene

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


def _overlapping(bundle: EvidenceBundle, chromosome: str, start: int, end: int) -> list[str]:
    """Segment IDs on `chromosome` overlapping [start, end] (the gene trace's rule)."""
    return [
        str(s["segment_id"])
        for s in bundle.tables["segments"]
        if str(s["chromosome"]) == chromosome and int(s["start"]) <= end and start <= int(s["end"])
    ]


def _row(finding_id: str, label: str, call: str | None, note: str = "") -> dict[str, object]:
    """A sensitivity row for one grid label ("ploidy +0.10 (2.0001)" or "<key> <value>")."""
    if label.startswith("ploidy "):
        parameter, value = "ploidy", float(label.split("(")[1].rstrip(")"))
    else:
        parameter, text = label.split(" ")
        value = float(text.rstrip("%")) / 100 if text.endswith("%") else float(text)
    return {
        "finding_id": finding_id,
        "parameter": parameter,
        "tested_value": value,
        "call": call,
        "holds": "false",
        "note": note,
    }


def _lost_row(finding_id: str, label: str) -> dict[str, object]:
    return _row(finding_id, label, None, f"region not found at {label}")


def _with_rows(bundle: EvidenceBundle, rows: list[dict[str, object]]) -> EvidenceBundle:
    """The bundle with `rows` placed before its own sensitivity rows (they are found first)."""
    tables = {**bundle.tables, "sensitivity": [*rows, *bundle.tables.get("sensitivity", [])]}
    findings = [f.model_copy(update={"flip_point": None}) for f in bundle.findings]
    return bundle.model_copy(update={"tables": tables, "findings": findings})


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
    top = [f.id for f in top_cin(bundle.findings)]
    assert ids[8:-1] == top == ["cin:CX1", "cin:CX3", "cin:CX2"]
    assert ids[-1] == "genes_unchanged"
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
    entry = build_findings(bundle, with_ev).groups[0].entries[-2]
    assert entry.finding_id == "subclonal" and entry.title == "Subclonal evidence"
    assert entry.figures == [9]
    # Presence validated (S2), clonal fraction not: both named, no "rough estimate" wording.
    assert entry.status == "presence validated; clonal fraction not validated"
    assert entry.evidence == (
        "Evidence of a subclonal population: yes; approximate clonal fraction 0.62 (not validated)"
    )


def test_two_hit_entries_are_separate_and_absent_when_empty() -> None:
    results, _ = _busy()
    hits = [_gene("two_hits", g, copy_state="deleted", copies_left=0.0) for g in ("PTEN", "RB1")]
    likely = [_gene("likely", f"GENE{i}") for i in range(10)]

    def entries(*genes: GeneTwoHit) -> list[FindingEntry]:
        block = TwoHitBlock(
            state="with_mutations", assay="exome", file_reason=None, genes=list(genes)
        )
        return two_hit_entries(results.model_copy(update={"two_hit": block}))

    two, maybe = entries(*likely, *hits)
    assert (two.finding_id, two.title) == ("twohit_two_hits", "Two hits: 2 genes")
    assert two.evidence == "PTEN, RB1"
    assert (maybe.finding_id, maybe.title) == ("twohit_likely", "Two hits, likely: 10 genes")
    assert maybe.evidence == ", ".join(f"GENE{i}" for i in range(8)) + " and 2 more"
    assert "GENE9" in maybe.detail[0]
    assert two.status == maybe.status
    assert two.status.startswith(
        "calculated correctly: not tested; independent evidence: not tested"
    )
    assert two.figures == maybe.figures == []
    assert [e.finding_id for e in entries(*hits)] == ["twohit_two_hits"]
    assert [e.finding_id for e in entries(*likely)] == ["twohit_likely"]
    assert entries(_gene("no_hit", copy_state="no_copy_lost")) == []
    assert two_hit_entries(results.model_copy(update={"two_hit": None})) == []


def test_two_hit_entry_with_mixed_statuses_counts_them(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(
        "onca.two_hit_display.answer_status",
        lambda g, assay, *, outside: "validated" if g.gene == "TP53" else "not validated",
    )
    genes = [_gene("likely", "TP53"), _gene("likely", "RB1")]
    block = TwoHitBlock(state="with_mutations", assay="exome", file_reason=None, genes=genes)
    (entry,) = two_hit_entries(_busy()[0].model_copy(update={"two_hit": block}))
    assert entry.status == "1 of 2 supported in different tumours"


def test_report_builds_when_a_changed_gene_has_two_hits() -> None:
    from onca.agent.report import check_report_builds

    results, bundle = _busy()
    changed = [str(g["symbol"]) for g in bundle.tables["genes"] if g.get("shown_in")]
    assert changed
    hit = _gene("two_hits", changed[0], copy_state="deleted", copies_left=0.0)
    block = TwoHitBlock(state="with_mutations", assay="exome", file_reason=None, genes=[hit])
    check_report_builds(results.model_copy(update={"two_hit": block}), bundle)


def test_chromosome_groups_hold_arm_then_region_entries() -> None:
    results, bundle = _arm_amp()
    view = build_findings(bundle, results)
    keys = [g.key for g in view.groups]
    assert keys == ["genome", "6"]
    six = view.groups[1]
    assert six.title == "Chromosome 6"
    assert [e.finding_id for e in six.entries] == ["arm:6p", _region_id(bundle, "region:")]
    assert six.entries[0].title == "6p gain" and six.entries[0].location == "6p (arm)"
    assert six.entries[1].title == "chr6 (6p) amplified region"
    assert six.entries[1].location == "chr6:1-58,500,000"


def test_chromosome_groups_follow_natural_order() -> None:
    results, bundle = _focal_amp()
    assert [g.key for g in build_findings(bundle, results).groups] == ["genome", "6", "9"]


def test_quiet_chromosomes_listed_and_not_grouped() -> None:
    results, bundle = _busy()
    view = build_findings(bundle, results)
    grouped = [g.key for g in view.groups[1:]]
    assert "18" in grouped
    assert view.quiet_chromosomes == [c for c in AUTOSOMES if c not in grouped]


def test_region_entry_names_genes_with_trace_rows() -> None:
    results, bundle = _focal_amp()
    view = build_findings(bundle, results)
    rid = _region_id(bundle, "region:amplification-6")
    entry = _entry(view, rid)
    region = next(r for r in bundle.tables["regions"] if f"region:{r['region_id']}" == rid)
    assert [g.symbol for g in entry.genes] == list(region["genes"]) and entry.genes
    rows = {r["symbol"]: r for r in bundle.tables["genes"]}
    for g in entry.genes:
        assert g.segment_ids == _overlapping(bundle, g.chromosome, g.start, g.end)
        row = rows[g.symbol]
        assert (g.chromosome, g.start, g.end) == (row["chromosome"], row["start"], row["end"])
        assert g.copy_number == row["copy_number"] and g.state == row["state"]
    assert entry.figures == [3]
    assert entry.evidence.startswith(
        "peak copy number 8.00; 8.00 copies (+6.00 above ploidy 2.00); major 7, minor 1; "
        "on 6p, which is called neutral; named genes' lowest copy number 8.00 (cutoff "
    )
    assert re.search(r", margin \+\d+\.\d\d copies\); genes ", entry.evidence)
    deep = _entry(view, _region_id(bundle, "region:deep_deletion-9"))
    assert deep.title == "chr9 (9p) deep-deleted region"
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
    levels = r"(, \d+\.\d\d copies| \(.*\))"
    assert re.search(rf"; {len(lost)} panel genes at loss{levels}$", entry.evidence)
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
            if e.finding_id == "genes_unchanged":
                continue
            if e.evidence.startswith("skipped — "):
                assert e.status == ""  # no result, so nothing to call validated (REP-12)
                continue
            assert "(not validated)" not in e.evidence
            assert e.status.startswith(("calculated correctly: ", "supplied by you"))
    results, bundle = _busy()
    cin = _entry(build_findings(bundle, results), "cin:CX1")
    assert cin.status.startswith("calculated correctly: no (whole-number")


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
        bundle = _replace(bundle, i, sensitivity=sens, flip_point=None)
    return bundle


def test_regions_with_same_change_merge_into_one_line() -> None:
    results, bundle = _two_amps()
    ids = _amp_ids(bundle)
    assert len(ids) == 2
    bundle = _replace(bundle, "ploidy", value=1.9001)
    bundle = _with_rows(bundle, [_lost_row(i, label) for i in ids for label in PLOIDY_UP])
    lines = _assumption_lines(_fragile_bundle(bundle, ids, PLOIDY_UP), results)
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
    lines = _assumption_lines(bundle, results)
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
    rows = [_lost_row(rid, label) for label in PLOIDY_UP]
    rows += [_row(g, label, "gain") for g in gene_ids for label in PLOIDY_UP]
    lines = _assumption_lines(_with_rows(bundle, rows), results)
    assert len(lines) == 1
    assert lines[0].finding_ids[0] == rid
    assert set(gene_ids) <= set(lines[0].finding_ids)
    assert not any(all(i.startswith("gene:") for i in x.finding_ids) for x in lines)
    assert f"; the {len(symbols)} amplified genes on 6p become gains there" in lines[0].text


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
    lines = _assumption_lines(bundle, results)
    line = next(x for x in lines if x.finding_ids == ["aneuploidy_score"])
    # The bundle's own rows hold at this point, so there is no new value to name.
    assert line.text == "Aneuploidy score: changes at arm altered-fraction cutoff 75%"


def test_borderline_line_comes_last_with_margin() -> None:
    results, bundle = _busy()
    bundle = _clean(bundle)
    changed = ["arm.altered_fraction 75%"]
    sens = Sensitivity(status="changes", tested=changed, changed_at=changed)
    bundle = _replace(bundle, "aneuploidy_score", sensitivity=sens)
    bundle = _replace(bundle, "wgii", borderline=True, margin=0.012, margin_units="fraction")
    lines = _assumption_lines(bundle, results)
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
    lines = _assumption_lines(_fragile_bundle(bundle, ids, PLOIDY_UP), results)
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
    lines = _assumption_lines(bundle, results)
    assert len(lines) == 1 and lines[0].finding_ids == arms
    assert lines[0].text.startswith(f"{len(arms)} arm calls (")
    assert (
        "change if ploidy is lowered by 0.10 or 0.20 (tested at 2.4928 and 2.3928; "
        "Onca's estimate 2.5928; the baseline copy number changes from 3 to 2 at these values)"
    ) in lines[0].text


def test_no_baseline_clause_when_rounding_holds() -> None:
    results, bundle = _two_amps()
    bundle = _replace(bundle, "ploidy", value=1.9001)
    lines = _assumption_lines(_fragile_bundle(bundle, _amp_ids(bundle), PLOIDY_UP), results)
    assert "baseline" not in lines[0].text


def test_region_entry_names_its_genes_and_traces_them() -> None:
    results, bundle = _arm_amp()
    entry = _entry(build_findings(bundle, results), _region_id(bundle, "region:"))
    symbols = [g.symbol for g in entry.genes]
    assert symbols
    assert entry.evidence.endswith("genes " + ", ".join(symbols))
    assert entry.detail[0].startswith(f"Genes: {symbols[0]} chr6:")
    assert re.search(r"copies, cutoff \d+\.\d\d, amplified \(seg", entry.detail[0])


def test_subclonal_status_names_presence_and_fraction() -> None:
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
    entry = build_findings(bundle, with_ev).groups[0].entries[-2]
    assert entry.status == "presence validated; clonal fraction not validated"
    assert "rough estimate" not in entry.evidence and "unchecked" not in entry.evidence
    both = ev.model_copy(update={"clonal_fraction_validated": True})
    entry = build_findings(bundle, results.model_copy(update={"subclonal": both})).groups[0]
    last = entry.entries[-2]
    assert last.status == "validated" and "validated" not in last.evidence


# ---- final-review fixes ------------------------------------------------------------------

SPLIT_SPANS = "chr6:43,000,000-43,400,000; chr6:43,600,000-44,000,000"


def test_split_region_and_lost_region_are_worded_apart() -> None:
    """A region that only splits is never reported as "no longer called" (liver 6p)."""
    results, bundle = _two_amps()
    lost, split = _amp_ids(bundle)  # chr4, then chr6
    bundle = _replace(bundle, "ploidy", value=1.9001)
    rid = split.removeprefix("region:")
    region = next(r for r in bundle.tables["regions"] if r["region_id"] == rid)
    gene_ids = [f"gene:{s}" for s in region["genes"]]
    assert gene_ids
    note = f"split into 2 regions: {SPLIT_SPANS}; genes lost: {', '.join(region['genes'])}"
    rows = [_lost_row(lost, label) for label in PLOIDY_UP]
    rows += [_row(split, label, "split into 2 regions", note) for label in PLOIDY_UP]
    rows += [_row(g, label, "gain") for g in gene_ids for label in PLOIDY_UP]
    bundle = _fragile_bundle(_with_rows(bundle, rows), [lost, split, *gene_ids], PLOIDY_UP)
    lines = _assumption_lines(bundle, results)
    cond = (
        "if ploidy is raised by 0.10 or 0.20 (tested at 2.0001 and 2.1001; Onca's estimate 1.9001)"
    )
    assert [x.finding_ids[0] for x in lines] == [lost, split]
    assert lines[0].text == f"1 amplification region (chr4) is no longer called {cond}"
    n = len(gene_ids)
    genes = (
        "the 1 amplified gene on 6p becomes a gain"
        if n == 1
        else f"the {n} amplified genes on 6p become gains"
    )
    assert lines[1].text == (
        f"1 amplification region (chr6) splits into 2 smaller regions ({SPLIT_SPANS}) {cond}; "
        f"{genes} there"
    )
    assert set(gene_ids) <= set(lines[1].finding_ids)
    assert "no longer called" not in lines[1].text
    view = build_findings(bundle, results)
    points = "ploidy +0.10 (2.0001), ploidy +0.20 (2.1001)"
    assert _entry(view, lost).fragile == f"depends on assumptions: no longer called at {points}"
    assert _entry(view, split).fragile == (
        f"depends on assumptions: splits into 2 smaller regions at {points}"
    )


@cache
def _stepped_amp() -> tuple[AnalysisResults, EvidenceBundle]:
    """All of 6p amplified in three segments at different copy numbers: one region."""
    third = ARM_6P_END // 3
    profile = _with_pieces(
        {"6": [(1, third, 8.0), (third + 1, 2 * third, 9.0), (2 * third + 1, ARM_6P_END, 8.0)]}
    )
    return run_analysis_with_evidence(profile, default_tools(FakeBackend()))


def test_gene_trace_lists_only_the_segments_under_the_gene() -> None:
    results, bundle = _stepped_amp()
    rid = _region_id(bundle, "region:amplification-6")
    region = next(r for r in bundle.tables["regions"] if f"region:{r['region_id']}" == rid)
    assert len(region["segment_ids"]) == 3
    entry = _entry(build_findings(bundle, results), rid)
    assert entry.genes
    for g in entry.genes:
        assert g.segment_ids == _overlapping(bundle, g.chromosome, g.start, g.end)
        assert len(g.segment_ids) < 3
    trace = entry.detail[0]
    first = entry.genes[0]
    assert f"{first.symbol} chr6:" in trace and f"({', '.join(first.segment_ids)})" in trace


def test_gene_trace_shows_lowest_and_mean_cutoff_and_call() -> None:
    results, bundle = _focal_amp()
    rid = _region_id(bundle, "region:amplification-6")
    region = next(r for r in bundle.tables["regions"] if f"region:{r['region_id']}" == rid)
    symbol = region["genes"][0]
    genes = [
        {**r, "copy_number": 8.43219, "min_cn": 8.0, "partial": True}
        if r["symbol"] == symbol
        else r
        for r in bundle.tables["genes"]
    ]
    bundle = bundle.model_copy(update={"tables": {**bundle.tables, "genes": genes}})
    entry = _entry(build_findings(bundle, results), rid)
    g = next(x for x in entry.genes if x.symbol == symbol)
    assert g.copy_text() == "lowest 8.00 / mean 8.43"
    assert g.call_text() == "amplified, segments differ"
    cutoff = next(f.threshold for f in bundle.findings if f.id == f"gene:{symbol}")
    assert g.cutoff_text() == f"{cutoff:.2f}"
    assert g.position_text() == (f"chr6:{g.start:,}-{g.end:,}")
    assert (
        f"{symbol} {g.position_text()} lowest 8.00 / mean 8.43 copies, cutoff " in (entry.detail[0])
    )
    assert "8.43219" not in entry.detail[0]


def test_region_names_only_genes_at_its_call() -> None:
    results, bundle = _focal_amp()
    rid = _region_id(bundle, "region:amplification-6")
    region = next(r for r in bundle.tables["regions"] if f"region:{r['region_id']}" == rid)
    symbols = list(region["genes"])
    assert symbols
    other = symbols[0]
    # The gene reaches out of the region on its left: only part of it is in the region.
    genes = [
        {**r, "state": "gain", "start": int(region["start"]) - 5_000} if r["symbol"] == other else r
        for r in bundle.tables["genes"]
    ]
    bundle = bundle.model_copy(update={"tables": {**bundle.tables, "genes": genes}})
    entry = _entry(build_findings(bundle, results), rid)
    named = [s for s in symbols if s != other]
    if named:
        assert "; genes " + ", ".join(named) in entry.evidence
    else:
        assert "; no panel gene amplified" in entry.evidence
    assert entry.evidence.endswith(f"; also overlaps: {other} (gain, partly covered by the region)")
    assert f"genes {other}" not in entry.evidence


def test_arm_counts_are_pluralised() -> None:
    results, bundle = _busy()
    arm = next(r for r in bundle.tables["arms"] if r["arm"] == "18p")
    on_arm = [
        r["symbol"]
        for r in bundle.tables["genes"]
        if r["chromosome"] == "18" and arm["start"] <= (r["start"] + r["end"]) / 2 <= arm["end"]
    ]
    assert len(on_arm) >= 2
    keep, deep = on_arm[0], on_arm[1]
    genes = [
        {**r, "state": "loss" if r["symbol"] == keep else "deep_deletion"}
        if r["symbol"] in (keep, deep)
        else ({**r, "state": "neutral"} if r["chromosome"] == "18" else r)
        for r in bundle.tables["genes"]
    ]
    bundle = bundle.model_copy(update={"tables": {**bundle.tables, "genes": genes}})
    entry = _entry(build_findings(bundle, results), "arm:18p")
    assert re.search(
        r"; 1 panel gene at loss, \d+\.\d\d copies; 1 panel gene deep-deleted, named in the "
        r"region entry$",
        entry.evidence,
    )


def test_arm_change_names_old_and_new_call() -> None:
    results, bundle = _busy()
    bundle = _clean(bundle)
    point = ["arm.altered_fraction 75%"]
    bundle = _replace(bundle, "arm:17p", call="not_called", status="ok")
    bundle = _fragile_bundle(bundle, ["arm:17p"], point)
    bundle = _with_rows(bundle, [_row("arm:17p", point[0], "loss")])
    line = next(x for x in assumption_lines(bundle, results) if x.finding_ids == ["arm:17p"])
    assert line.text == "17p (not called) becomes a loss at arm altered-fraction cutoff 75%"


def test_score_change_names_old_and_new_value() -> None:
    results, bundle = _busy()
    bundle = _clean(bundle)
    point = ["arm.altered_fraction 75%"]
    bundle = _replace(bundle, "aneuploidy_score", call="9", value=9, display="9")
    bundle = _fragile_bundle(bundle, ["aneuploidy_score"], point)
    bundle = _with_rows(bundle, [_row("aneuploidy_score", point[0], "10")])
    line = next(
        x for x in assumption_lines(bundle, results) if x.finding_ids[0] == "aneuploidy_score"
    )
    assert line.text == "Aneuploidy score 9 becomes 10 at arm altered-fraction cutoff 75%"


def test_arm_calls_with_one_outcome_merge_with_baseline_on_the_ploidy_part() -> None:
    results, bundle = _busy()
    bundle = _replace(_clean(bundle), "ploidy", value=2.5928)
    cond = [*PLOIDY_DOWN, "arm.altered_fraction 85%"]
    arms = ["arm:1p", "arm:2p", "arm:3q"]
    for a in arms:
        bundle = _replace(bundle, a, call="loss", status="ok")
    bundle = _fragile_bundle(bundle, arms, cond)
    rows = [_row(a, label, "neutral") for a in arms[:2] for label in cond]
    rows += [_row(arms[2], label, "neutral") for label in PLOIDY_DOWN]
    rows += [_row(arms[2], cond[2], "not_called")]
    lines = [
        x for x in assumption_lines(_with_rows(bundle, rows), results) if x.finding_ids[0] in arms
    ]
    assert [x.finding_ids for x in lines] == [arms[:2], arms[2:]]
    ploidy = (
        "if ploidy is lowered by 0.10 or 0.20 (tested at 2.4928 and 2.3928; Onca's estimate "
        "2.5928; the baseline copy number changes from 3 to 2 at these values)"
    )
    assert lines[0].text == (
        f"2 arm calls change {ploidy} or at arm altered-fraction cutoff 85%: "
        "1p, 2p (loss) become neutral"
    )
    assert lines[1].text == (
        f"3q (loss) becomes neutral {ploidy} or is no longer called at arm altered-fraction "
        "cutoff 85%"
    )


def test_gene_calls_are_counted_by_old_and_new_call() -> None:
    results, bundle = _busy()
    bundle = _replace(_clean(bundle), "ploidy", value=2.5928)
    genes = [f.id for f in bundle.findings if f.id.startswith("gene:")][:3]
    for g in genes:
        bundle = _replace(bundle, g, call="loss", status="ok")
    bundle = _fragile_bundle(bundle, genes, PLOIDY_DOWN)
    rows = [_row(g, label, "neutral") for g in genes[:2] for label in PLOIDY_DOWN]
    rows += [_row(genes[2], label, "deep_deletion") for label in PLOIDY_DOWN]
    line = next(
        x for x in assumption_lines(_with_rows(bundle, rows), results) if x.finding_ids == genes
    )
    assert line.text.startswith("3 panel gene calls change if ploidy is lowered by 0.10 or 0.20")
    assert line.text.endswith(": 2 losses become neutral; 1 loss becomes deep-deleted")


# ---- report truthfulness: regions on arms, other genes -----------------------------------


def _with_other_genes(
    bundle: EvidenceBundle, symbols: list[str], state: str = "loss", **extra: object
) -> EvidenceBundle:
    """The bundle plus synthetic changed panel genes on chr17p shown in genes_other:17."""
    from onca.evidence.placement import other_genes_findings

    rows = [
        {
            "symbol": s,
            "chromosome": "17",
            "start": 1000 + i,
            "end": 2000 + i,
            "state": state,
            "copy_number": "1.0",
            "min_cn": "1.0",
            "arm": "17p",
            "arm_call": "not_called",
            "state_share": "1.0",
            "other_cn": "",
            "shown_in": "genes_other:17",
            **extra,
        }
        for i, s in enumerate(symbols)
    ]
    tables = {**bundle.tables, "genes": [*bundle.tables.get("genes", []), *rows]}
    findings = [*bundle.findings, *other_genes_findings(rows)]
    return bundle.model_copy(update={"tables": tables, "findings": findings})


def test_region_title_names_arm() -> None:
    assert region_title("amplification", "6", "6p") == "chr6 (6p) amplified region"


def test_region_title_two_arms() -> None:
    assert region_title("amplification", "8", "8p;8q") == "chr8 (8p–8q) amplified region"  # noqa: RUF001


def test_region_title_without_arms_has_no_brackets() -> None:
    assert region_title("deep_deletion", "9") == "chr9 deep-deleted region"


def test_region_entry_title_and_copy_level() -> None:
    results, bundle = _focal_amp()
    view = build_findings(bundle, results)
    entry = _entry(view, _region_id(bundle, "region:amplification"))
    assert entry.title == "chr6 (6p) amplified region"
    assert "8.00 copies (+" in entry.evidence
    assert "major " in entry.evidence


def test_region_on_opposite_arm_says_so() -> None:
    results, bundle = _focal_amp()
    rid = _region_id(bundle, "region:amplification")
    regions = [
        {**r, "arm_calls": "loss"} if r["region_id"] == rid.removeprefix("region:") else r
        for r in bundle.tables["regions"]
    ]
    bundle = bundle.model_copy(update={"tables": {**bundle.tables, "regions": regions}})
    entry = _entry(build_findings(bundle, results), rid)
    assert "on 6p, which is called loss" in entry.evidence


def _region_on_arm(arm_call: str, **arm_update: object) -> str:
    """The evidence text of the amplified region when its arm 6p is called `call`, with the
    arm's arms.csv row updated by `arm_update`."""
    results, bundle = _focal_amp()
    rid = _region_id(bundle, "region:amplification")
    regions = [
        {**r, "arm_calls": arm_call} if r["region_id"] == rid.removeprefix("region:") else r
        for r in bundle.tables["regions"]
    ]
    bundle = bundle.model_copy(update={"tables": {**bundle.tables, "regions": regions}})
    if arm_update:
        bundle = _arm_row(bundle, "6p", **arm_update)
    return _entry(build_findings(bundle, results), rid).evidence


def test_region_on_arm_wording_follows_each_arm_call() -> None:
    assert "on 6p, which is called loss" in _region_on_arm("loss")
    assert "on 6p, which is called neutral" in _region_on_arm("neutral")
    assert "which is called gain" not in _region_on_arm("gain")  # same direction: unsaid
    between = _region_on_arm(
        "not_called", call="not_called", gained_fraction="0.5", margin="-0.2", covered_fraction="1"
    )
    assert "on 6p, which is not called (50% gained, between cutoffs)" in between
    assert "called not called" not in between
    sparse = _region_on_arm(
        "not_called", call="not_called", margin="", covered_fraction="0.4", gained_fraction="0.1"
    )
    assert "on 6p, which is not called (only 40% covered)" in sparse
    assert "between cutoffs" not in sparse


def test_region_outside_any_arm_names_no_arm() -> None:
    results, bundle = _focal_amp()
    rid = _region_id(bundle, "region:amplification")
    regions = [
        {**r, "arms": "", "arm_calls": ""} if r["region_id"] == rid.removeprefix("region:") else r
        for r in bundle.tables["regions"]
    ]
    bundle = bundle.model_copy(update={"tables": {**bundle.tables, "regions": regions}})
    assert "which is" not in _entry(build_findings(bundle, results), rid).evidence


def test_other_genes_low_coverage_arm_is_not_called_between_cutoffs() -> None:
    results, bundle = _focal_amp()
    bundle = _with_other_genes(bundle, ["TP53"])
    bundle = _arm_row(
        bundle, "17p", call="not_called", margin="", covered_fraction="0.3", lost_fraction="0.2"
    )
    evidence = _entry(build_findings(bundle, results), "genes_other:17").evidence
    assert "17p (arm not called: only 30% covered): TP53" in evidence
    assert "between cutoffs" not in evidence


def test_partial_share_never_rounds_to_0_or_100() -> None:
    results, bundle = _focal_amp()
    tiny = _with_other_genes(
        bundle,
        ["IRF2"],
        state="deep_deletion",
        state_share="0.00003",
        other_cn="2.00",
        min_cn="0.0",
    )
    evidence = _entry(build_findings(tiny, results), "genes_other:17").evidence
    assert "IRF2 deep-deleted (partial: <0.01% of the gene at 0.00; the rest at 2.00)" in evidence
    near = _with_other_genes(
        bundle,
        ["IRF2"],
        state="deep_deletion",
        state_share="0.99998",
        other_cn="2.00",
        min_cn="0.0",
    )
    evidence = _entry(build_findings(near, results), "genes_other:17").evidence
    assert "partial: >99.99% of the gene at 0.00" in evidence
    small = _with_other_genes(
        bundle,
        ["IRF2"],
        state="deep_deletion",
        state_share="0.003",
        other_cn="2.00",
        min_cn="0.0",
    )
    assert "partial: <1% of" in _entry(build_findings(small, results), "genes_other:17").evidence


def test_region_peaks_line() -> None:
    results, bundle = _focal_amp()
    rid = _region_id(bundle, "region:amplification")
    seg = next(
        s
        for s in bundle.tables["segments"]
        if str(s["chromosome"]) == "6" and float(s["total_cn"]) == 8.0
    )
    regions = [
        {**r, "peaks": f"{seg['segment_id']}:8.00", "base_cn": "4.00"}
        if f"region:{r['region_id']}" == rid
        else r
        for r in bundle.tables["regions"]
    ]
    bundle = bundle.model_copy(update={"tables": {**bundle.tables, "regions": regions}})
    entry = _entry(build_findings(bundle, results), rid)
    assert entry.peaks is not None
    assert entry.peaks.startswith("Contains higher segments: 8.00 copies at chr6:")
    assert entry.peaks.endswith("on a 4.00-copy base.")


def test_other_genes_entry_names_tp53() -> None:
    results, bundle = _focal_amp()
    bundle = _with_other_genes(bundle, ["TP53", "MAP2K4"])
    view = build_findings(bundle, results)
    entry = _entry(view, "genes_other:17")
    assert "17p (arm not called" in entry.evidence
    assert "TP53 loss 1.00" in entry.evidence
    assert "17" not in view.quiet_chromosomes
    assert next(g for g in view.groups if g.key == "17").entries[-1] is entry


def test_other_genes_partial_wording() -> None:
    results, bundle = _focal_amp()
    bundle = _with_other_genes(
        bundle, ["IRF2"], state="deep_deletion", state_share="0.9", other_cn="1.00", min_cn="0.0"
    )
    entry = _entry(build_findings(bundle, results), "genes_other:17")
    assert (
        "IRF2 deep-deleted (partial: 90% of the gene at 0.00; the rest at 1.00)" in entry.evidence
    )


def test_region_partial_gene_shows_its_share_in_visible_line_and_detail() -> None:
    results, bundle = _focal_amp()
    rid = _region_id(bundle, "region:amplification-6")
    region = next(r for r in bundle.tables["regions"] if f"region:{r['region_id']}" == rid)
    partial, *rest = region["genes"]
    genes = [
        {
            **r,
            "partial": True,
            "state_share": "0.8997",
            "other_cn": "1.00",
            "min_cn": 8.0,
            "copy_number": 7.3,
        }
        if r["symbol"] == partial
        else r
        for r in bundle.tables["genes"]
    ]
    bundle = bundle.model_copy(update={"tables": {**bundle.tables, "genes": genes}})
    entry = _entry(build_findings(bundle, results), rid)
    assert f"{partial} (partial: 90% of the gene at 8.00; the rest at 1.00)" in entry.evidence
    assert "90%" in entry.detail[0] and "1.00" in entry.detail[0]
    for symbol in rest:  # non-partial genes are named plainly
        assert f"{symbol} (partial" not in entry.evidence
        assert f"{symbol} (partial" not in entry.detail[0]
    if rest:
        assert rest[0] in entry.evidence


def test_other_genes_cap_8() -> None:
    results, bundle = _focal_amp()
    genes = [f"G{i}" for i in range(12)]
    entry = _entry(build_findings(_with_other_genes(bundle, genes), results), "genes_other:17")
    assert entry.evidence.count(" loss ") == 8
    assert "4 more" in entry.evidence
    assert all(g in " ".join(entry.detail) for g in genes)


def test_unchanged_entry_last_in_genome_group() -> None:
    results, bundle = _busy()
    view = build_findings(bundle, results)
    assert view.groups[0].entries[-1].finding_id == "genes_unchanged"


def test_no_changed_genes_builds_and_renders() -> None:
    results, bundle = run_analysis_with_evidence(
        uniform_profile(1.0, 1.0), default_tools(FakeBackend())
    )
    view = build_findings(bundle, results)
    assert not any(e.finding_id.startswith("genes_other:") for g in view.groups for e in g.entries)


def test_flip_point_wording() -> None:
    from onca.evidence.model import FlipPoint

    results, bundle = _two_amps()
    ids = _amp_ids(bundle)[:1]
    bundle = _with_rows(bundle, [_lost_row(i, label) for i in ids for label in PLOIDY_UP])
    bundle = _fragile_bundle(bundle, ids, PLOIDY_UP)
    bundle = _replace(bundle, ids[0], flip_point=FlipPoint(above=2.0001, above_call=""))
    text = _assumption_lines(bundle, results)[0].text
    assert "just above ploidy 2.00" in text and "tested at" not in text


def test_assumption_line_says_your_ploidy() -> None:
    from onca.evidence.model import FlipPoint

    results, bundle = _two_amps()
    ids = _amp_ids(bundle)[:1]
    bundle = _with_rows(bundle, [_lost_row(i, label) for i in ids for label in PLOIDY_UP])
    bundle = _fragile_bundle(bundle, ids, PLOIDY_UP)
    pl = next(f for f in bundle.findings if f.id == "ploidy")
    bundle = _replace(
        bundle, "ploidy", validation=pl.validation.model_copy(update={"input": "supplied"})
    )
    line = _assumption_lines(bundle, results)[0]
    assert "your ploidy" in line.text and "Onca's estimate" not in line.text
    bundle = _replace(bundle, ids[0], flip_point=FlipPoint(above=2.0001, above_call=""))
    line = _assumption_lines(bundle, results)[0]
    assert "your ploidy" in line.text and "Onca's estimate" not in line.text


def test_not_informative_line_first_and_not_borderline() -> None:
    from onca.evidence.model import BaselineRange, FlipPoint

    results, bundle = _two_amps()
    rng = BaselineRange(baseline=2, low=1.5, high=2.5, low_inclusive=True, high_inclusive=True)
    sens = Sensitivity(status="not_informative", tested=["x"], not_informative=["x"])
    arm = next(f for f in bundle.findings if f.id.startswith("arm:"))
    bundle = _replace(
        bundle,
        arm.id,
        sensitivity=sens,
        baseline_range=rng,
        borderline=True,
        flip_point=FlipPoint(above=2.5001, above_call="gain", below=1.4999, below_call="loss"),
    )
    lines = assumption_lines(bundle, results)
    assert lines[0].text.startswith("Ploidy tests are not informative for arm calls")
    assert "from 1.50–2.50" in lines[0].text  # noqa: RUF001
    assert "just above 2.50 or just below 1.50" in lines[0].text
    assert arm.id in lines[0].finding_ids
    assert not any(arm.id in x.finding_ids for x in lines[1:])


def test_not_informative_line_is_inclusive_at_the_real_liver_gene_flip() -> None:
    """Real liver shape: the arms flip at 2.5001 and 1.4999, but 3-copy gene gains become
    amplified at ploidy 1.50 exactly (a grid value), so the nearest point below is "at 1.50 or
    below", not "just below 1.50"."""
    from onca.evidence.model import BaselineRange, FlipPoint

    results, bundle = _two_amps()
    rng = BaselineRange(baseline=2, low=1.5, high=2.5, low_inclusive=True, high_inclusive=True)
    sens = Sensitivity(status="not_informative", tested=["x"], not_informative=["x"])
    arm = next(f for f in bundle.findings if f.id.startswith("arm:"))
    gene = next(f for f in bundle.findings if f.id.startswith("gene:"))
    bundle = _replace(
        bundle,
        arm.id,
        sensitivity=sens,
        baseline_range=rng,
        flip_point=FlipPoint(above=2.5001, above_call="gain", below=1.4999, below_call="loss"),
    )
    bundle = _replace(
        bundle,
        gene.id,
        sensitivity=sens,
        baseline_range=rng,
        flip_point=FlipPoint(below=1.5, below_call="amplification"),
    )
    text = assumption_lines(bundle, results)[0].text
    assert "just above 2.50 or at 1.50 or below" in text
    assert "just below 1.50" not in text


def _arm_with_cutoff_test(
    bundle: EvidenceBundle, informative_ploidy: int
) -> tuple[EvidenceBundle, str]:
    """An arm finding tested at 3 ploidy points and an arm cutoff point (real liver shape): its
    status is "holds" (the cutoff test counts as informative); `informative_ploidy` of the
    ploidy points are informative (their baseline moved)."""
    from onca.evidence.model import BaselineRange

    rng = BaselineRange(baseline=2, low=1.5, high=2.5, low_inclusive=True, high_inclusive=True)
    arm = next(f for f in bundle.findings if f.id.startswith("arm:"))
    labels = ["ploidy +0.10 (2.0001)", "ploidy +0.20 (2.1001)", "ploidy -0.10 (1.9001)"]
    cutoff = "arm_cutoff 75%"
    rows = [_row(arm.id, label, "gain") | {"holds": "true"} for label in labels]
    rows.append(_row(arm.id, cutoff, "gain") | {"holds": "true"})
    sens = Sensitivity(
        status="holds",
        tested=[*labels, cutoff],
        not_informative=labels[: 3 - informative_ploidy],
    )
    own = [r for r in bundle.tables["sensitivity"] if r["finding_id"] != arm.id]
    bundle = bundle.model_copy(update={"tables": {**bundle.tables, "sensitivity": own}})
    bundle = _with_rows(bundle, rows)
    return _replace(bundle, arm.id, sensitivity=sens, baseline_range=rng), arm.id


def test_not_informative_line_when_ploidy_points_all_uninformative_beside_cutoff_test() -> None:
    results, bundle = _two_amps()
    bundle, arm_id = _arm_with_cutoff_test(bundle, informative_ploidy=0)
    assert next(f for f in bundle.findings if f.id == arm_id).sensitivity.status == "holds"
    line = assumption_lines(bundle, results)[0]
    assert line.text.startswith("Ploidy tests are not informative for arm calls")
    assert "from 1.50–2.50" in line.text  # noqa: RUF001
    assert arm_id in line.finding_ids


def test_no_not_informative_line_when_some_ploidy_points_informative() -> None:
    results, bundle = _two_amps()
    bundle, arm_id = _arm_with_cutoff_test(bundle, informative_ploidy=1)
    assert not any(arm_id in x.finding_ids for x in assumption_lines(bundle, results))


def test_copy_level_below_ploidy_wording() -> None:
    from onca.findings_display import _copy_level

    _, bundle = _two_amps()
    bundle = _replace(bundle, "ploidy", value=2.0)
    assert "(1.00 below ploidy 2.00)" in _copy_level({"base_cn": 1.0}, bundle)
    assert "(+2.00 above ploidy 2.00)" in _copy_level({"base_cn": 4.0}, bundle)


def test_other_genes_entry_keeps_symbol_without_table_row() -> None:
    from onca.evidence.model import Pointer
    from onca.findings_display import _other_genes_entry

    _, bundle = _busy()
    f = next((x for x in bundle.findings if x.id.startswith("genes_other:")), None)
    if f is None:
        f = Finding(id="genes_other:7", tool="gene_cn", title="Other genes", display="x")
    ev = [*f.evidence, Pointer(table="genes", key_column="symbol", keys=["ZZZNOROW"])]
    _, entry = _other_genes_entry(f.model_copy(update={"evidence": ev}), bundle)
    assert any("ZZZNOROW" in d for d in entry.detail)


def test_flip_wording_applies_only_to_the_outcome_it_belongs_to() -> None:
    from onca.evidence.model import FlipPoint
    from onca.findings_display import _conditions

    flip = FlipPoint(above=2.0001, above_call="gain")
    up = ["ploidy +0.50 (2.5000)"]
    assert (
        _conditions(up, 2.0, flip, False, "gain")
        == "if Onca's ploidy estimate is just above ploidy 2.00"
    )
    grid = _conditions(up, 2.0, flip, False, "amplification")
    assert "just above" not in grid
    assert "raised by 0.50 (tested at 2.5000; Onca's estimate 2.0000" in grid
    mixed = _conditions(
        [*up, "ploidy -0.50 (1.5000)"], 2.0, FlipPoint(above=2.0001, above_call="gain"), True, None
    )
    assert (
        "just above ploidy 2.00 or if ploidy is lowered by 0.50 (tested at 1.5000; your ploidy"
        in mixed
    )
    inclusive = FlipPoint(below=1.8, below_call="amplification")
    text = _conditions(["ploidy -0.20 (1.8000)"], 2.0, inclusive, False, "amplification")
    assert "at ploidy 1.80 or below" in text


def test_flip_wording_follows_whether_the_flip_value_itself_changed() -> None:
    from onca.evidence.model import FlipPoint
    from onca.findings_display import _conditions

    down = ["ploidy -0.10 (2.4928)"]
    up = ["ploidy +0.10 (2.6928)"]
    # inclusive (demo, ploidy 2.59): the call has already changed at 2.50 and at 3.50
    assert "at ploidy 2.50 or below" in _conditions(down, 2.5928, FlipPoint(below=2.5), True)
    assert "at ploidy 3.50 or above" in _conditions(up, 2.5928, FlipPoint(above=3.5), True)
    # exclusive (liver, ploidy 1.90): tested just past the cutoff
    assert "just above ploidy 2.50" in _conditions(up, 1.9, FlipPoint(above=2.5001), False)
    assert "just below ploidy 1.50" in _conditions(down, 1.9, FlipPoint(below=1.4999), False)
    # the call kind no longer decides: a gain flip at an exact value is inclusive too
    gain = FlipPoint(below=2.5, below_call="gain")
    assert "at ploidy 2.50 or below" in _conditions(down, 2.5928, gain, True, "gain")


# ---- Claude Science fix wave: each changed gene in exactly one entry ---------------------


@cache
def _gab2_partial() -> tuple[AnalysisResults, EvidenceBundle]:
    """Demo GAB2 shape: the 3' part of GAB2 sits in an 8-copy amplified segment, the rest at 2,
    so the gene is a (partial) gain, not amplified, and its home is the other-genes line."""
    from onca.annotation import gene_panel

    g = next(x for x in gene_panel(GenomeBuild.GRCH38) if x.gene == "GAB2")
    mid = (g.start + g.end) // 2
    return run_analysis_with_evidence(
        _with_pieces({"11": [(mid, g.end + 50_000, 8.0)]}), default_tools(FakeBackend())
    )


def test_region_entry_does_not_name_a_gene_shown_elsewhere() -> None:
    results, bundle = _gab2_partial()
    row = next(g for g in bundle.tables["genes"] if g["symbol"] == "GAB2")
    assert row["state"] == "gain" and not row.get("region_id")
    assert row["shown_in"] == "genes_other:11"
    region = next(
        r for r in bundle.tables["regions"] if "GAB2" in r["genes"] and r["chromosome"] == "11"
    )
    view = build_findings(bundle, results)
    entry = _entry(view, f"region:{region['region_id']}")
    assert "GAB2" not in entry.evidence and not any("GAB2" in d for d in entry.detail)
    assert not any(g.symbol == "GAB2" for g in entry.genes)
    assert "also overlaps 1 changed gene named in another entry" in entry.evidence
    assert "GAB2" in _entry(view, "genes_other:11").evidence
    # each changed gene is named in exactly one entry
    for g in bundle.tables["genes"]:
        if g.get("shown_in"):
            pattern = rf"(?<![A-Za-z0-9_-]){re.escape(str(g['symbol']))}(?![A-Za-z0-9_-])"
            hits = [
                e.finding_id
                for e in _entries(view)
                if re.search(pattern, " ".join([e.evidence, e.peaks or "", *e.detail]))
            ]
            assert hits == [g["shown_in"]], (g["symbol"], hits)


# ---- Claude Science fix wave: arm entries show their genes' copy levels ------------------


@cache
def _stepped_arms() -> tuple[AnalysisResults, EvidenceBundle]:
    """Demo 21q shape: 21q gained at 3 copies with BACH1 higher, at 3.6; 20q gained at one
    level (3 copies)."""
    from onca.annotation import gene_panel

    g = next(x for x in gene_panel(GenomeBuild.GRCH38) if x.gene == "BACH1")
    end21 = chromosome_length(GenomeBuild.GRCH38, "21")
    end20 = chromosome_length(GenomeBuild.GRCH38, "20")
    pieces = {
        "21": [(15_000_000, g.start - 1, 3.0), (g.start, g.end, 3.6), (g.end + 1, end21, 3.0)],
        "20": [(30_000_000, end20, 3.0)],
    }
    return run_analysis_with_evidence(_with_pieces(pieces), default_tools(FakeBackend()))


def test_arm_entry_with_two_gene_levels_names_the_smaller_group() -> None:
    results, bundle = _stepped_arms()
    entry = _entry(build_findings(bundle, results), "arm:21q")
    n = sum(1 for g in bundle.tables["genes"] if g["arm"] == "21q" and g["state"] == "gain")
    assert n > 2
    assert f"; {n} panel genes at gain (1 at 3.60: BACH1; {n - 1} at 3.00)" in entry.evidence


def test_arm_entry_with_one_gene_level_adds_it() -> None:
    results, bundle = _stepped_arms()
    entry = _entry(build_findings(bundle, results), "arm:20q")
    n = sum(1 for g in bundle.tables["genes"] if g["arm"] == "20q" and g["state"] == "gain")
    assert f"; {n} panel genes at gain, 3.00 copies" in entry.evidence


def test_arm_gene_levels_cap_the_names_at_8() -> None:
    from onca.findings_display import _gene_levels

    rows = [{"symbol": f"A{i}", "copy_number": 1.0} for i in range(10)]
    rows += [{"symbol": f"B{i}", "copy_number": 2.0} for i in range(13)]
    assert _gene_levels(rows, "loss") == (
        " (10 at 1.00: A0, A1, A2, A3, A4, A5, A6, A7 and 2 more; 13 at 2.00)"
    )
    assert _gene_levels(rows[:3], "loss") == ", 1.00 copies"


# ---- Claude Science fix wave: borderline arms carry the label wherever named -------------


def _arm_row(bundle: EvidenceBundle, arm: str, **update: object) -> EvidenceBundle:
    arms = [{**r, **update} if r["arm"] == arm else r for r in bundle.tables["arms"]]
    return bundle.model_copy(update={"tables": {**bundle.tables, "arms": arms}})


def test_borderline_arm_labelled_on_the_other_genes_line() -> None:
    # Liver 17p: arms.csv borderline=true, not called (76% lost, between cutoffs).
    results, bundle = _focal_amp()
    bundle = _with_other_genes(bundle, ["TP53"])
    bundle = _arm_row(bundle, "17p", call="not_called", lost_fraction="0.7574", borderline="true")
    entry = _entry(build_findings(bundle, results), "genes_other:17")
    assert "17p (arm not called: 76% lost, between cutoffs, borderline): TP53" in entry.evidence
    # Demo 1q: borderline, called neutral.
    neutral = _with_other_genes(_focal_amp()[1], ["TP53"], arm_call="neutral")
    neutral = _arm_row(neutral, "17p", call="neutral", lost_fraction="0.06", borderline="true")
    entry = _entry(build_findings(neutral, results), "genes_other:17")
    assert "17p (arm called neutral: 6% lost, borderline): TP53" in entry.evidence
    called = _with_other_genes(_focal_amp()[1], ["TP53"], state="gain", arm_call="loss")
    called = _arm_row(called, "17p", call="loss", borderline="true")
    entry = _entry(build_findings(called, results), "genes_other:17")
    assert "17p (called loss, borderline): TP53" in entry.evidence
    plain = _arm_row(bundle, "17p", borderline="false")
    assert "borderline" not in _entry(build_findings(plain, results), "genes_other:17").evidence


def test_borderline_arm_labelled_in_its_assumption_line() -> None:
    results, bundle = _busy()
    bundle = _clean(bundle)
    point = ["arm.altered_fraction 75%"]
    bundle = _replace(bundle, "arm:17p", call="not_called", status="ok", borderline=True)
    bundle = _fragile_bundle(bundle, ["arm:17p"], point)
    bundle = _with_rows(bundle, [_row("arm:17p", point[0], "loss")])
    line = next(x for x in assumption_lines(bundle, results) if x.finding_ids == ["arm:17p"])
    assert line.text == (
        "17p (not called, borderline) becomes a loss at arm altered-fraction cutoff 75%"
    )


def test_region_on_borderline_opposite_arm_says_borderline() -> None:
    # Demo: the chr11 amplified regions sit on 11q, called loss and borderline.
    results, bundle = _focal_amp()
    rid = _region_id(bundle, "region:amplification")
    regions = [
        {**r, "arm_calls": "loss"} if r["region_id"] == rid.removeprefix("region:") else r
        for r in bundle.tables["regions"]
    ]
    bundle = bundle.model_copy(update={"tables": {**bundle.tables, "regions": regions}})
    bundle = _arm_row(bundle, "6p", borderline="true")
    entry = _entry(build_findings(bundle, results), rid)
    assert "on 6p, which is called loss (borderline)" in entry.evidence


# ---- Claude Science fix wave: partial genes show their share in every list ---------------


@cache
def _partial_neutral() -> tuple[AnalysisResults, EvidenceBundle]:
    """Liver MYO5A shape: about 77% of the gene at 2 copies (the baseline), the rest at 3, so
    the gene is neutral but partial (its segments differ in state)."""
    from onca.annotation import gene_panel

    g = next(x for x in gene_panel(GenomeBuild.GRCH38) if x.gene == "MYO5A")
    cut = g.start + round(0.77 * (g.end - g.start + 1))
    return run_analysis_with_evidence(
        _with_pieces({"15": [(cut, g.end + 200_000, 3.0)]}), default_tools(FakeBackend())
    )


def test_unchanged_list_shows_a_partial_gene_with_its_share() -> None:
    results, bundle = _partial_neutral()
    row = next(g for g in bundle.tables["genes"] if g["symbol"] == "MYO5A")
    assert row["state"] == "neutral" and str(row["partial"]).lower() == "true"
    entry = _entry(build_findings(bundle, results), "genes_unchanged")
    genes = next(d for d in entry.detail if d.startswith("genes: "))
    assert "MYO5A (partial: 77% of the gene at 2.00; the rest at 3.00)" in genes


def test_region_trace_has_no_nested_brackets() -> None:
    from onca.findings_display import GeneTrace

    g = GeneTrace(
        symbol="GAB2", chromosome="11", start=1, end=10, copy_number=5.26, state="gain",
        segment_ids=["seg00071"], min_cn=2.0, partial=True, state_share=0.7409,
        other_cn="10.00;15.00",
    )  # fmt: skip
    assert g.call_text() == (
        "gain, segments differ: 74% of the gene at 2.00, the rest at 10.00 and 15.00"
    )


# ---- review 2026-12: REP-3, the share shown is the change that left the arm uncalled ------


def test_uncalled_arm_shows_the_larger_change_not_the_first_genes() -> None:
    # 8% lost is below the 20% neutral cutoff; the 55% gained is why the arm is not called.
    results, bundle = _focal_amp()
    bundle = _with_other_genes(bundle, ["TP53"], state="loss")
    bundle = _arm_row(
        bundle, "17p", call="not_called", gained_fraction="0.55", lost_fraction="0.08"
    )
    evidence = _entry(build_findings(bundle, results), "genes_other:17").evidence
    assert "17p (arm not called: 55% gained, between cutoffs): TP53 loss 1.00" in evidence
    assert "8% lost" not in evidence


def test_region_on_an_uncalled_arm_shows_the_larger_change() -> None:
    # An amplified region on an arm left uncalled by its losses.
    text = _region_on_arm(
        "not_called",
        call="not_called",
        gained_fraction="0.03",
        lost_fraction="0.6",
        margin="-0.2",
        covered_fraction="1",
    )
    assert "on 6p, which is not called (60% lost, between cutoffs)" in text
    assert "3% gained" not in text


# ---- review 2026-12: REP-1, a whole-arm region that holds a true focal peak --------------


def _whole_arm(*arms: tuple[str, float], peak: tuple[str, float] | None = None) -> TumourProfile:
    """Autosomes at 1+1, each named arm at a copy number, and `peak` (gene, copies) 200 kb
    either side of the gene."""
    from onca.annotation import arms as arm_table
    from onca.annotation import gene_panel

    build = GenomeBuild.GRCH38
    spans = {a.name: a for a in arm_table(build)}
    pieces: dict[str, list[tuple[int, int, float]]] = {}
    for name, cn in arms:
        a = spans[name]
        end = chromosome_length(build, a.chromosome) if name.endswith("q") else a.end
        cuts = [(a.start, end, cn)]
        if peak is not None:
            g = next(x for x in gene_panel(build) if x.gene == peak[0])
            lo, hi = g.start - 200_000, g.end + 200_000
            if g.chromosome == a.chromosome and a.start < lo and hi < end:
                cuts = [(a.start, lo - 1, cn), (lo, hi, peak[1]), (hi + 1, end, cn)]
        pieces.setdefault(a.chromosome, []).extend(cuts)
    return _with_pieces(pieces)


def _region_entry_of(profile: TumourProfile) -> FindingEntry:
    results, bundle = run_analysis_with_evidence(
        profile, default_tools(FakeBackend()), sensitivity=False
    )
    regions = [e for e in _entries(build_findings(bundle, results)) if e.arm_scale is not None]
    assert len(regions) == 1
    return regions[0]


def test_whole_arm_region_with_a_focal_peak_names_the_peak_and_its_genes() -> None:
    entry = _region_entry_of(_whole_arm(("17q", 5.0), peak=("ERBB2", 40.0)))
    text = entry.arm_scale
    assert text is not None and "not a focal amplification" not in text
    assert text.startswith("spans 100% of 17q: an arm-level gain to 5.00 copies at this ploidy")
    # CDK12 starts below the 40-copy segment; the other three lie wholly inside it.
    assert text.endswith(
        ", with 1 higher segment inside it, at 40.00 copies: CDK12 (partly), ERBB2, GRB7, IKZF3"
    )
    assert "5.00-40.00" not in text


def test_whole_chromosome_region_gives_each_arm_its_own_level() -> None:
    # Both arms are one region across the centromere, at 5 and 12 copies: neither is focal.
    profile = _with_pieces({"17": [(1, 27_400_000, 5.0), (27_400_001, 83_257_441, 12.0)]})
    text = _region_entry_of(profile).arm_scale
    assert text is not None
    assert "of 17p and 100% of 17q: arm-level gains to 5.00 and 12.00 copies" in text
    assert text.endswith(", not a focal amplification")


def test_focal_peak_on_the_other_arm_of_a_whole_chromosome_region_is_not_hidden() -> None:
    from onca.annotation import gene_panel

    g = next(x for x in gene_panel(GenomeBuild.GRCH38) if x.gene == "ERBB2")
    lo, hi = g.start - 200_000, g.end + 200_000
    profile = _with_pieces({"17": [(1, lo - 1, 5.0), (lo, hi, 40.0), (hi + 1, 83_257_441, 5.0)]})
    text = _region_entry_of(profile).arm_scale
    assert text is not None and "not a focal amplification" not in text
    assert "at 40.00 copies: CDK12 (partly), ERBB2" in text


def test_higher_segment_without_a_panel_gene_says_so() -> None:
    # 6p at 8 copies with 100 kb at 20 copies in a stretch of 6p that holds no panel gene.
    profile = _with_pieces(
        {"6": [(1, 50_000_000, 8.0), (50_000_001, 50_100_000, 20.0), (50_100_001, ARM_6P_END, 8.0)]}
    )
    text = _region_entry_of(profile).arm_scale
    assert text is not None
    assert text.endswith(", with 1 higher segment inside it, at 20.00 copies (no panel gene in it)")


# ---- review 2026-12: REP-4, unmeasured and unassessed chromosomes are not "quiet" --------


def _quiet_view(specs: list[SegmentSpec]) -> FindingsView:
    results, bundle = run_analysis_with_evidence(
        make_profile(specs), default_tools(FakeBackend()), sensitivity=False
    )
    return build_findings(bundle, results)


def _flat_specs(skip: tuple[str, ...] = ()) -> list[SegmentSpec]:
    return [
        (c, 1, chromosome_length(GenomeBuild.GRCH38, c), 2.0, 1.0, 1.0)
        for c in AUTOSOMES
        if c not in skip
    ]


def test_chromosome_without_segments_is_no_data_not_quiet() -> None:
    view = _quiet_view(_flat_specs(skip=("3",)))
    assert "3" not in view.quiet_chromosomes
    assert view.quiet_lines[0] == (
        "No arm, region or named gene called on: 1, 2, "
        + ", ".join(c for c in AUTOSOMES if int(c) > 3)
    )
    assert "No data (no segment covers them): 3, X" in view.quiet_lines


def test_x_is_named_as_not_assessed_for_arms_and_gains_or_losses() -> None:
    x = chromosome_length(GenomeBuild.GRCH38, "X")
    view = _quiet_view([*_flat_specs(), ("X", 1, x, 3.0, 2.0, 1.0)])
    assert view.quiet_chromosomes == list(AUTOSOMES)
    assert view.quiet_lines[1:] == [
        "X: no amplified or deep-deleted region or gene; arm calls and gene gain or loss calls "
        "are not made there"
    ]


def test_uncalled_arms_of_quiet_chromosomes_are_named() -> None:
    # 5q spans 51,400,001-181,538,259 (130,138,259 bases). Its first 58,600,000 bases have one
    # copy: 45%. 21q (13,000,001-46,709,983) is covered over 10,000,000 of 33,709,983: 30%.
    five = [
        ("5", 1, 51_400_000, 2.0, 1.0, 1.0),
        ("5", 51_400_001, 110_000_000, 1.0, 1.0, 0.0),
        ("5", 110_000_001, 181_538_259, 2.0, 1.0, 1.0),
    ]
    specs = [*_flat_specs(skip=("5", "21")), *five, ("21", 30_000_001, 40_000_000, 2.0, 1.0, 1.0)]
    results, bundle = run_analysis_with_evidence(
        make_profile(specs), default_tools(FakeBackend()), sensitivity=False
    )
    # The panel's genes on 5q are lost, so they give chr5 an entry; without them it is quiet.
    findings = [f for f in bundle.findings if f.id != "genes_other:5"]
    view = build_findings(bundle.model_copy(update={"findings": findings}), results)
    assert {"5", "21"} <= set(view.quiet_chromosomes)
    assert (
        "Arms not called on these chromosomes: 5q (45% lost, between cutoffs); "
        "21q (only 30% covered)"
    ) in view.quiet_lines


def test_no_arm_calls_at_all_is_not_reported_as_no_arm_called() -> None:
    # 5 Mb of each chromosome: the aneuploidy tool is skipped, so no arm was tested.
    view = _quiet_view([(c, 30_000_001, 35_000_000, 2.0, 1.0, 1.0) for c in AUTOSOMES])
    assert view.quiet_lines[0].startswith(
        "No region or named gene called (arm calls were not made) on: 1, 2, 3"
    )
    assert not any("No arm, region" in x for x in view.quiet_lines)


# ---- review 2026-12: TOOL-3 display and REP-12, skipped tools and low coverage -----------


def _five_mb() -> list[SegmentSpec]:
    """5 Mb of every autosome at 1+1: 110 Mb of the 2,875 Mb of autosomes, 4%."""
    return [(c, 30_000_001, 35_000_000, 2.0, 1.0, 1.0) for c in AUTOSOMES]


def test_skipped_aneuploidy_has_an_entry_with_its_reason() -> None:
    entry = _entry(_quiet_view(_five_mb()), "aneuploidy")
    assert entry.title == "Arm-level aneuploidy"
    assert entry.evidence.startswith("skipped — No chromosome arm could be called")
    assert entry.status == "" and entry.figures == [] and entry.detail == []


def test_skipped_tools_show_the_local_reason_and_no_status() -> None:
    specs: list[SegmentSpec] = [
        (c, 1, chromosome_length(GenomeBuild.GRCH38, c), 2.0, None, None) for c in AUTOSOMES
    ]
    view = _quiet_view(specs)
    genome = [e.finding_id for e in view.groups[0].entries]
    # Each skipped tool stands where its result would: LOH after wGII, signatures after arms.
    assert genome == [
        "ploidy",
        "wgd",
        "fga",
        "wgii",
        "loh",
        "aneuploidy_score",
        "cin_signatures",
        "genes_unchanged",
    ]
    for finding_id in ("wgd", "loh", "cin_signatures"):
        entry = _entry(view, finding_id)
        assert entry.status == ""
        assert entry.evidence.startswith("skipped — ")
        assert "Local reason" not in entry.evidence and "local results only" not in entry.evidence
    assert _entry(view, "wgd").evidence.startswith("skipped — Requires allele-specific copy number")


def test_low_coverage_is_stated_beside_each_genome_wide_value() -> None:
    view = _quiet_view(_five_mb())
    for finding_id in ("ploidy", "fga", "wgii", "homdel_fraction"):
        assert _entry(view, finding_id).evidence.endswith(
            "; low coverage: segments cover 4% of the autosomal genome"
        ), finding_id
    for finding_id in ("wgd", "loh_fraction"):
        assert _entry(view, finding_id).evidence.endswith(
            "; low coverage: segments with known alleles cover 4% of the autosomal genome"
        ), finding_id
    assert not any("low coverage" in e.evidence for e in _entries(_quiet_view(_flat_specs())))


def test_low_allele_coverage_is_not_said_of_homozygous_deletions() -> None:
    # Chromosomes 19-22 are not measured (221 of 2,875 Mb) and 1 and 2 have total copy number
    # only (491 Mb): segments cover 92%, segments with known alleles 75%.
    specs: list[SegmentSpec] = [
        (c, s, e, t, None, None) if c in ("1", "2") else (c, s, e, t, a, b)
        for c, s, e, t, a, b in _flat_specs(skip=("19", "20", "21", "22"))
    ]
    view = _quiet_view(specs)
    assert _entry(view, "loh_fraction").evidence == (
        "0%; low coverage: segments with known alleles cover 75% of the autosomal genome"
    )
    assert _entry(view, "homdel_fraction").evidence == "0%"


def test_a_score_from_few_arms_says_how_many_were_called() -> None:
    # Only chromosomes 1 and 2 are measured: 4 of the 39 arms.
    specs = [x for x in _flat_specs() if x[0] in ("1", "2")]
    entry = _entry(_quiet_view(specs), "aneuploidy_score")
    assert entry.evidence == "0; only 4 of 39 arms could be called"


@pytest.mark.parametrize(
    ("point", "sign", "words"),
    [
        # "or below" may never name a value above the point, nor "or above" one below it.
        (2.41669, -1, "at ploidy 2.4166 or below"),
        (2.41661, 1, "at ploidy 2.4167 or above"),
        (2.499996, -1, "at ploidy 2.4999 or below"),
        (2.500004, 1, "at ploidy 2.5001 or above"),
        (2.50003, -1, "at ploidy 2.5 or below"),
        # exact values and points tested just past a cutoff read as before
        (2.5, -1, "at ploidy 2.50 or below"),
        (2.415, 1, "at ploidy 2.415 or above"),
        (1.4999, -1, "just below ploidy 1.50"),
        (2.5001, 1, "just above ploidy 2.50"),
        (0.1 + 0.2, 1, "at ploidy 0.30 or above"),
    ],
)
def test_flip_words_never_round_past_the_point(point: float, sign: int, words: str) -> None:
    from onca.findings_display import flip_words

    assert flip_words(point, sign, "ploidy ") == words
