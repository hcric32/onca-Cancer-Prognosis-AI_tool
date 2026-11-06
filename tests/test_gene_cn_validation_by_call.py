"""Gene copy-number validation by call type (spec §5.2): amplification calls are validated,
deep-deletion and gain/loss calls are not, regions stay not validated, and results made before
the split (no BY_CALL_FLAG) read exactly as before."""

from __future__ import annotations

import pytest

from onca import validation_status as vs
from onca.agent.pseudonyms import Pseudonyms
from onca.agent.report import deterministic_caveats
from onca.agent.summaries import build_summary
from onca.annotation import gene_panel
from onca.evidence.build import finalise_findings, run_analysis_with_evidence
from onca.evidence.model import EvidenceBundle, Finding
from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length
from onca.results import AnalysisResults
from onca.tools.base import INPUT_OUTSIDE_VALIDATION
from onca.tools.registry import default_tools
from tests.helpers import SegmentSpec, check_outcome, make_profile, patch_known_biology
from tests.test_cin_signatures import FakeBackend

PAD = 50_000
# gene -> total copy number over it: amplification, deep deletion, gain
EVENTS = {"ERBB2": 10.0, "CDKN2A": 0.0, "MYC": 3.0}


def _gene(sym: str):  # type: ignore[no-untyped-def]
    return next(g for g in gene_panel(GenomeBuild.GRCH38) if g.gene == sym)


def _specs() -> list[SegmentSpec]:
    events = {_gene(s).chromosome.removeprefix("chr"): (_gene(s), cn) for s, cn in EVENTS.items()}
    specs: list[SegmentSpec] = []
    for c in (*AUTOSOMES, "X"):
        n = chromosome_length(GenomeBuild.GRCH38, c)
        if c in events:
            g, cn = events[c]
            lo, hi = g.start - PAD, g.end + PAD
            specs += [
                (c, 1, lo - 1, 2.0, 1.0, 1.0),
                (c, lo, hi, cn, cn - min(cn, 1.0), min(cn, 1.0)),
                (c, hi + 1, n, 2.0, 1.0, 1.0),
            ]
        else:
            specs.append((c, 1, n, 2.0, 1.0, 1.0))
    return specs


def _run(params=None) -> tuple[AnalysisResults, EvidenceBundle]:  # type: ignore[no-untyped-def]
    return run_analysis_with_evidence(
        make_profile(_specs()),
        default_tools(FakeBackend()),
        created_at="2026-11-06T00:00:00+00:00",
        params=params,
        sensitivity=False,
    )


def _finding(bundle: EvidenceBundle, fid: str) -> Finding:
    return next(f for f in bundle.findings if f.id == fid)


def _region_with(bundle: EvidenceBundle, gene: str) -> Finding:
    rid = next(
        r["region_id"]
        for r in bundle.tables["regions"]
        if gene in (r["genes"].split(";") if isinstance(r["genes"], str) else r["genes"])
    )
    return _finding(bundle, f"region:{rid}")


def test_profile_has_the_three_calls() -> None:
    _, bundle = _run()
    assert _finding(bundle, "gene:ERBB2").call == "amplification"
    assert _finding(bundle, "gene:CDKN2A").call == "deep_deletion"
    assert _finding(bundle, "gene:MYC").call == "gain"


def test_amplification_finding_validated() -> None:
    results, bundle = _run()
    assert vs.BY_CALL_FLAG in results.tool_results["gene_cn"].qc_flags
    assert _finding(bundle, "gene:ERBB2").validation.validated is True


def test_deep_deletion_finding_not_validated() -> None:
    _, bundle = _run()
    assert _finding(bundle, "gene:CDKN2A").validation.validated is False


def test_gain_finding_not_validated() -> None:
    _, bundle = _run()
    assert _finding(bundle, "gene:MYC").validation.validated is False


def test_region_finding_not_validated() -> None:
    _, bundle = _run()
    region = _region_with(bundle, "ERBB2")
    assert region.call == "amplification"
    assert region.validation.validated is False


def test_custom_params_amplification_not_validated() -> None:
    results, bundle = _run(params={"gene_cn": {"region.max_gap": 250_000}})
    r = results.tool_results["gene_cn"]
    assert vs.BY_CALL_FLAG not in r.qc_flags
    assert _finding(bundle, "gene:ERBB2").call == "amplification"
    assert _finding(bundle, "gene:ERBB2").validation.validated is False
    _, values = build_summary(results, Pseudonyms())
    assert values["gene_cn.genes.ERBB2.state"].validated is False


def test_input_outside_validation_amplification_not_validated() -> None:
    results, bundle = _run()
    r = results.tool_results["gene_cn"]
    flagged = r.model_copy(update={"qc_flags": [*r.qc_flags, INPUT_OUTSIDE_VALIDATION]})
    results = results.model_copy(
        update={"tool_results": {**results.tool_results, "gene_cn": flagged}}
    )
    refilled = finalise_findings(results, [_finding(bundle, "gene:ERBB2")])
    assert refilled[0].validation.validated is False
    _, values = build_summary(results, Pseudonyms())
    assert values["gene_cn.genes.ERBB2.state"].validated is False


def test_gene_values_validated_by_call() -> None:
    results, _ = _run()
    _, values = build_summary(results, Pseudonyms())
    assert values["gene_cn.genes.ERBB2.state"].validated is True
    assert values["gene_cn.genes.ERBB2.copy_number"].validated is True
    assert values["gene_cn.genes.CDKN2A.state"].validated is False
    assert values["gene_cn.genes.MYC.state"].validated is False
    # The tool as a whole stays mixed: its other values are not validated.
    assert values["gene_cn.amplified"].validated is False


def test_old_results_without_flag_unchanged() -> None:
    results, _ = _run()
    r = results.tool_results["gene_cn"]
    old_summary = (r.summary or "").replace(vs.gene_cn_call_note(), vs.NOT_VALIDATED_NOTE)
    old = r.model_copy(
        update={
            "qc_flags": [f for f in r.qc_flags if f != vs.BY_CALL_FLAG],
            "summary": old_summary,
        }
    )
    results = results.model_copy(update={"tool_results": {**results.tool_results, "gene_cn": old}})
    caveats = deterministic_caveats(results)
    assert f"{old.title}:{vs.NOT_VALIDATED_NOTE}" in caveats
    assert not any("Amplification calls are validated" in c for c in caveats)
    summary, values = build_summary(results, Pseudonyms())
    gene_values = [v for k, v in values.items() if k.startswith("gene_cn.")]
    assert gene_values and not any(v.validated for v in gene_values)
    tool = next(t for t in summary.tools if t.tool == "gene_cn")
    assert "Amplification calls are validated" not in (tool.summary or "")


def test_report_prints_call_note_for_new_results() -> None:
    results, _ = _run()
    title = results.tool_results["gene_cn"].title
    caveats = deterministic_caveats(results)
    assert f"{title}:{vs.gene_cn_call_note()}" in caveats
    assert f"{title}:{vs.NOT_VALIDATED_NOTE}" not in caveats


def test_gene_cn_summary_carries_call_note() -> None:
    results, _ = _run()
    r = results.tool_results["gene_cn"]
    assert "Amplification calls are validated" in (r.summary or "")
    assert (r.summary or "").endswith(vs.gene_cn_call_note())
    assert vs.NOT_VALIDATED_NOTE not in (r.summary or "")
    assert "method_not_validated" in r.qc_flags  # the tool as a whole is mixed
    summary, _ = build_summary(results, Pseudonyms())
    tool = next(t for t in summary.tools if t.tool == "gene_cn")
    assert "Amplification calls are validated" in (tool.summary or "")


def test_call_note_wording() -> None:
    note = vs.gene_cn_call_note()
    assert note.startswith(" Amplification calls are validated")
    assert "kappa 0.529" in note
    assert "Deep-deletion and gain/loss calls are not validated" in note
    assert note.endswith("(see docs/validation/concordance-thresholds.md).")


def test_status_gene_keys() -> None:
    s = vs.load_validation_status()
    assert s["gene_cn.amplification"].validated
    assert not s["gene_cn.deep_deletion"].validated and not s["gene_cn"].validated
    assert not s["gene_cn.gain_loss"].validated
    assert "passed narrowly (kappa 0.529, bar 0.50)" in s["gene_cn.amplification"].evidence
    assert s["gene_cn.gain_loss"].evidence == (
        "no pre-registered check covers gain/loss/neutral gene calls"
    )
    assert s["gene_cn"].evidence == (
        "validated by call type; see gene_cn.amplification, gene_cn.deep_deletion, "
        "gene_cn.gain_loss"
    )
    assert [c.id for c in s["gene_cn.amplification"].checks] == ["gistic_amplification"]
    assert [c.id for c in s["gene_cn.deep_deletion"].checks] == ["gistic_deep_deletion"]
    assert s["gene_cn"].checks == [] and s["gene_cn"].known_biology == []
    amp_ids = {o.id for o in s["gene_cn.amplification"].known_biology}
    assert amp_ids == {
        "gbm_egfr_amplification",
        "ov_ccne1_amp_enriched",
        "brca_erbb2_amp_enriched",
        "region_egfr_amp_gbm",
        "region_erbb2_amp_brca",
        "region_ccne1_amp_ov",
    }
    assert {o.id for o in s["gene_cn.deep_deletion"].known_biology} == {
        "gbm_cdkn2a_deep_deletion",
        "region_cdkn2a_del_gbm",
    }
    assert all(o.output == k for k, e in s.items() for o in e.known_biology)


def test_registry_refiled_by_call_type() -> None:
    from onca.known_biology import load_checks

    out = {c.id: c.output for c in load_checks()}
    for cid in (
        "gbm_egfr_amplification",
        "ov_ccne1_amp_enriched",
        "brca_erbb2_amp_enriched",
        "region_egfr_amp_gbm",
        "region_erbb2_amp_brca",
        "region_ccne1_amp_ov",
    ):
        assert out[cid] == "gene_cn.amplification"
    assert out["gbm_cdkn2a_deep_deletion"] == "gene_cn.deep_deletion"
    assert out["region_cdkn2a_del_gbm"] == "gene_cn.deep_deletion"
    assert "gene_cn" not in out.values()


def test_gene_call_validated() -> None:
    assert vs.gene_call_validated("amplification")
    for call in ("deep_deletion", "gain", "loss", "neutral", "not_covered", "not_assessed", "x"):
        assert not vs.gene_call_validated(call)


def test_failed_amplification_check_stays_on_amplification_calls(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # A failed amplification check on CDKN2A is not shown on CDKN2A's deep-deletion call.
    patch_known_biology(
        monkeypatch,
        {
            "gene_cn.amplification": [
                check_outcome(
                    output="gene_cn.amplification",
                    statement="CDKN2A amplification test",
                    gene="CDKN2A",
                    status="failed",
                ),
                check_outcome(
                    output="gene_cn.amplification",
                    statement="ERBB2 amplification test",
                    gene="ERBB2",
                    status="failed",
                ),
            ]
        },
    )
    results, bundle = _run()
    assert _finding(bundle, "gene:CDKN2A").validation.failed_checks == []
    erbb2 = _finding(bundle, "gene:ERBB2")
    assert erbb2.validation.failed_checks == ["ERBB2 amplification test"]
    assert erbb2.validation.validated is False
    assert _region_with(bundle, "ERBB2").validation.failed_checks == ["ERBB2 amplification test"]
    assert vs.BY_CALL_FLAG not in results.tool_results["gene_cn"].qc_flags


def test_failed_check_on_tool_key_blocks_gene_findings(monkeypatch: pytest.MonkeyPatch) -> None:
    patch_known_biology(
        monkeypatch,
        {"gene_cn": [check_outcome(statement="Amplified genes per tumour", status="failed")]},
    )
    results, bundle = _run()
    erbb2 = _finding(bundle, "gene:ERBB2")
    assert erbb2.validation.failed_checks == ["Amplified genes per tumour"]
    assert erbb2.validation.validated is False
    # Even on a result labelled before the failure was recorded.
    r = results.tool_results["gene_cn"]
    labelled = r.model_copy(update={"qc_flags": [*r.qc_flags, vs.BY_CALL_FLAG]})
    results = results.model_copy(
        update={"tool_results": {**results.tool_results, "gene_cn": labelled}}
    )
    assert finalise_findings(results, [erbb2])[0].validation.validated is False
    _, values = build_summary(results, Pseudonyms())
    assert values["gene_cn.genes.ERBB2.state"].validated is False
