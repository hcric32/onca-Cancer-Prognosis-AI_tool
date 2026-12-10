"""Finding entries grouped by genome location (traceable report, spec 5.2 and 5.8)."""

from __future__ import annotations

import re
from functools import cache
from pathlib import Path

from onca.evidence.build import run_analysis_with_evidence
from onca.evidence.model import EvidenceBundle, Sensitivity
from onca.findings_display import (
    ARM_SCALE_SHARE,
    FindingEntry,
    FindingsView,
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
        "Evidence of a subclonal population: yes; approximate clonal fraction 0.62, not validated"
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
    assert re.search(r", margin \+\d+\.\d\d copies\)$", entry.evidence)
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
