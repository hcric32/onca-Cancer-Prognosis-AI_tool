"""The QC verdict is stored on the results and warnings are attached to findings."""

from __future__ import annotations

import json
from pathlib import Path

from onca.evidence.build import run_analysis_with_evidence
from onca.evidence.model import Finding
from onca.qc import (
    QUALITY_NOT_RUN_TEXT,
    QCCheck,
    QCStatus,
    QCVerdict,
    assess_quality,
    finding_warnings,
)
from onca.results import AnalysisResults
from onca.tools.registry import default_tools
from tests.helpers import busy_profile, make_profile
from tests.test_qc import many_hds, noisy_cut

OLD_RESULTS = Path(__file__).parent / "data" / "results_pre_qc.json"


def test_analysis_carries_verdict_and_finding_warnings():
    results, bundle = run_analysis_with_evidence(
        many_hds(3 * noisy_cut()), default_tools(), sensitivity=False
    )
    assert results.qc is not None and results.qc.verdict == "fails"
    wgii = next(f for f in bundle.findings if f.tool == "wgii")
    assert any("noisy" in w for w in wgii.qc_warnings)


def test_clean_profile_has_no_warnings():
    profile = busy_profile().model_copy(update={"purity": 0.7})
    results, bundle = run_analysis_with_evidence(profile, default_tools(), sensitivity=False)
    assert results.qc is not None
    assert results.qc.verdict in ("passes", "passes_with_warnings")
    assert all(not f.qc_warnings for f in bundle.findings if results.qc.verdict == "passes")


def test_old_results_without_qc_load():
    data = json.loads(OLD_RESULTS.read_text(encoding="utf-8"))
    assert "qc" not in data
    r = AnalysisResults.model_validate(data)
    assert r.qc is None
    assert finding_warnings(r.qc, Finding(id="wgd", title="t", tool="wgd")) == []
    assert QUALITY_NOT_RUN_TEXT == "quality checks not run"


def _verdict(statuses: dict[str, QCStatus] | None = None, purity_note: bool = False) -> QCVerdict:
    ids = ["impossible_fit", "noisy_profile", "doubling_ambiguity", "low_purity", "near_normal"]
    statuses = statuses or {}
    checks = [
        QCCheck(
            id=i,
            title=i,
            status=statuses.get(i, "passed"),
            value=None,
            threshold="t",
            sentence=f"sentence for {i}",
            source="src",
        )
        for i in ids
    ]
    return QCVerdict(
        verdict="passes_with_warnings",
        checks=checks,
        not_run=[],
        thresholds_approved=False,
        registry_version="x",
        purity=0.5,
        deep_deletion_purity_note=purity_note,
    )


def _f(fid: str, tool: str, call: str | None = None) -> Finding:
    return Finding(id=fid, title=fid, tool=tool, call=call)


FINDINGS = {
    "wgd": _f("wgd", "wgd"),
    "ploidy": _f("ploidy", "ploidy"),
    "aneuploidy": _f("aneuploidy", "aneuploidy"),
    "wgii": _f("wgii", "wgii"),
    "cin": _f("cin:CX1", "cin_signatures"),
    "gene_dd": _f("gene:RB1", "gene_cn", "deep_deletion"),
    "gene_loss": _f("gene:PTEN", "gene_cn", "loss"),
    "gene_amp": _f("gene:MYC", "gene_cn", "amplification"),
    "gene_gain": _f("gene:EGFR", "gene_cn", "gain"),
    "gene_neutral": _f("gene:TP53", "gene_cn", "neutral"),
    "gene_not_assessed": _f("gene:KDM6A", "gene_cn", "not_assessed"),
    "gene_not_covered": _f("gene:XYZ", "gene_cn", "not_covered"),
    "region_dd": _f("region:r-1-1", "gene_cn", "deep_deletion"),
    "region_amp": _f("region:r-2-1", "gene_cn", "amplification"),
}
ALL = set(FINDINGS)


LOW_PURITY_HITS = {"gene_dd", "region_dd", "gene_loss", "gene_amp", "gene_gain", "gene_neutral"}


def _hit(verdict: QCVerdict) -> set[str]:
    return {k for k, f in FINDINGS.items() if finding_warnings(verdict, f)}


def test_finding_warning_mapping():
    cases = [
        ({"impossible_fit": "failed"}, False, ALL),
        (
            {"noisy_profile": "warning"},
            False,
            {"ploidy", "aneuploidy", "wgii", "cin", "gene_dd", "region_dd", "region_amp"},
        ),
        (
            {"noisy_profile": "failed"},
            False,
            {"ploidy", "aneuploidy", "wgii", "cin", "gene_dd", "region_dd", "region_amp"},
        ),
        ({"doubling_ambiguity": "warning"}, False, {"wgd", "ploidy", "aneuploidy"}),
        ({"low_purity": "warning"}, False, LOW_PURITY_HITS),
        ({"low_purity": "passed"}, True, LOW_PURITY_HITS),
        ({"near_normal": "warning"}, False, ALL),
        ({"low_purity": "not_checked", "near_normal": "not_checked"}, False, set()),
        ({}, False, set()),
    ]
    for statuses, note, expected in cases:
        assert _hit(_verdict(statuses, note)) == expected, (statuses, note)  # type: ignore[arg-type]


def test_finding_warnings_deduplicated_and_none_verdict():
    both = _verdict({"low_purity": "warning"}, purity_note=True)
    assert len(finding_warnings(both, FINDINGS["gene_dd"])) == 1
    two = _verdict({"low_purity": "warning", "near_normal": "warning"})
    out = finding_warnings(two, FINDINGS["gene_dd"])
    assert len(out) == 2 and len(set(out)) == 2
    assert finding_warnings(None, FINDINGS["wgd"]) == []


def test_low_purity_adds_missed_deletion_sentence_to_not_deleted_genes():
    v = _verdict({"low_purity": "warning"})
    out = finding_warnings(v, FINDINGS["gene_neutral"])
    assert out == ["A deep deletion here could be missed at this purity."]
    assert finding_warnings(v, FINDINGS["gene_not_assessed"]) == []
    assert finding_warnings(v, FINDINGS["gene_not_covered"]) == []
    # a called deep deletion keeps its own, different warning
    [dd] = finding_warnings(v, FINDINGS["gene_dd"])
    assert "may be missed or under-called" in dd


def test_x_only_profile_analysis_completes():
    n = 156_040_895
    profile = make_profile([("X", 1, n, 2.0, 1.0, 1.0)], purity=0.5)
    results, _ = run_analysis_with_evidence(profile, default_tools(), sensitivity=False)
    assert results.qc is not None and results.qc.verdict == "passes"
    reasons = {c.id: c.reason for c in results.qc.checks if c.status == "not_checked"}
    assert set(reasons) == {"impossible_fit", "noisy_profile", "doubling_ambiguity", "near_normal"}
    assert set(reasons.values()) == {"no autosomal segments"}


def test_noisy_warning_is_true_when_only_the_total_length_rule_fired():
    """REF-7: two 13 Mb deletions are not "many small" ones."""
    qc = assess_quality(many_hds(2, size=13_000_000), False)
    noisy = next(c for c in qc.checks if c.id == "noisy_profile")
    assert noisy.status == "warning" and noisy.value == 2
    (text,) = [w for w in finding_warnings(qc, _f("wgii", "wgii")) if "noisy" in w]
    assert "many small" not in text and "2 homozygous deletions" in text
