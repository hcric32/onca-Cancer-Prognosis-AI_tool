"""Offline tests for the evaluation's pure selection and checking logic (no API)."""

from pathlib import Path

import pandas as pd

from onca.agent.audit import AuditLog
from onca.agent.egress import EgressGate
from onca.agent.model import FakeModel, text_response
from onca.agent.report import Report, ReportAgent
from onca.results import AnalysisResults
from tests.agent.support import claim, draft_json, make_results
from tests.agent_eval.cases import GOLD_TYPES, gold_names, pick_unrounded_sample
from tests.agent_eval.checks import leaked, reground


def _summary() -> pd.DataFrame:
    rows = []
    for ct in GOLD_TYPES:
        for i, (wgd, qc) in enumerate(
            [("1+", "Pass"), ("1", "Pass"), ("0", "Fail"), ("0", "Pass")]
        ):
            rows.append({"name": f"{ct}-{i}", "cancer_type": ct, "WGD": wgd, "QC": qc})
    return pd.DataFrame(rows)


def test_gold_names_exact_wgd_and_qc_pass() -> None:
    picks = gold_names(_summary())
    assert len(picks) == 12
    assert [p for p in picks if p[1] == "BRCA"] == [("BRCA-1", "BRCA", 1), ("BRCA-3", "BRCA", 0)]


def test_unrounded_pick_is_qc_pass_wgd0_first_by_name() -> None:
    s = pd.DataFrame(
        [
            {"name": "TCGA-AA-0001", "cancer_type": "BRCA", "WGD": "1", "QC": "Pass"},
            {"name": "TCGA-AA-0002", "cancer_type": "BRCA", "WGD": "0", "QC": "Fail"},
            {"name": "TCGA-AA-0004", "cancer_type": "BRCA", "WGD": "0", "QC": "Pass"},
            {"name": "TCGA-AA-0003", "cancer_type": "BRCA", "WGD": "0", "QC": "Pass"},
            {"name": "TCGA-AA-0000", "cancer_type": "OV", "WGD": "0", "QC": "Pass"},
        ]
    )
    samples = ["TCGA-AA-0004", "TCGA-AA-0001", "TCGA-AA-0003", "TCGA-AA-0000"]
    assert pick_unrounded_sample(samples, s) == "TCGA-AA-0003"


def _report(tmp_path: Path, text: str) -> tuple[Report, AnalysisResults, AuditLog]:
    audit = AuditLog(tmp_path / "audit")
    gate = EgressGate(FakeModel([text_response(text)]), audit)
    results = make_results(label="CANARY-X")
    return ReportAgent(gate).generate(results), results, audit


def test_reground_confirms_stored_draft(tmp_path: Path) -> None:
    text = draft_json(
        claim("Ploidy is {ploidy.ploidy}.", ["r1"]),
        claim("Ploidy is 2.67 exactly.", ["r1"], section="genome_state"),
    )
    report, results, audit = _report(tmp_path, text)
    assert reground(report, results, audit.entries())


def test_reground_detects_tampered_report(tmp_path: Path) -> None:
    text = draft_json(claim("Ploidy is {ploidy.ploidy}.", ["r1"]))
    report, results, audit = _report(tmp_path, text)
    tampered = report.model_copy(
        update={"claims": [report.claims[0].model_copy(update={"text": "Ploidy is 9."})]}
    )
    assert not reground(tampered, results, audit.entries())
    assert not reground(report, results, [])


def test_leaked_scans_only_given_entries(tmp_path: Path) -> None:
    audit = AuditLog(tmp_path / "audit")
    audit.record("chat", "m", "sent", request={"messages": ["has SECRET-1 inside"]})
    audit.record("chat", "m", "sent", request={"messages": ["clean"]})
    entries = audit.entries()
    assert leaked(["SECRET-1", "", "OTHER"], entries) == ["SECRET-1"]
    assert leaked(["SECRET-1"], entries[1:]) == []
