"""The QC verdict is stored on the results and warnings are attached to findings."""

from __future__ import annotations

import json
from pathlib import Path

from onca.evidence.build import run_analysis_with_evidence
from onca.evidence.model import Finding
from onca.qc import QUALITY_NOT_RUN_TEXT, finding_warnings
from onca.results import AnalysisResults
from onca.tools.registry import default_tools
from tests.helpers import busy_profile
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
