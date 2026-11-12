"""The input-quality verdict in the chat summary and system prompt."""

from __future__ import annotations

import json
from pathlib import Path

from onca.agent.chat import CHAT_SYSTEM
from onca.agent.pseudonyms import Pseudonyms
from onca.agent.summaries import build_summary
from onca.evidence.build import run_analysis_with_evidence
from onca.qc import not_run_line, verdict_line_with_limits
from onca.results import AnalysisResults
from onca.tools.registry import default_tools
from tests.agent.support import make_results
from tests.test_qc import many_hds, noisy_cut

OLD_RESULTS = Path(__file__).parent.parent / "data" / "results_pre_qc.json"


def failing() -> AnalysisResults:
    results, _ = run_analysis_with_evidence(
        many_hds(3 * noisy_cut()), default_tools(), sensitivity=False
    )
    results.sample_label = "CANARY-LBL-9"
    return results


def test_summary_carries_qc_values_and_quality_lines() -> None:
    results = failing()
    summary, values = build_summary(results, Pseudonyms())
    v = values["qc.noisy_profile"]
    assert v.validated is False and v.descriptive is True
    assert "qc.noisy_profile" in summary.values
    assert summary.quality[0] == verdict_line_with_limits(results.qc)
    assert len(summary.quality) > 1
    assert "CANARY-LBL-9" not in summary.model_dump_json()


def test_clean_summary_has_verdict_line_only() -> None:
    results = make_results()
    summary, _ = build_summary(results, Pseudonyms())
    assert summary.quality[0] == verdict_line_with_limits(results.qc)
    assert summary.quality[0].endswith(not_run_line())


def test_pre_qc_summary_says_not_run() -> None:
    results = AnalysisResults.model_validate(json.loads(OLD_RESULTS.read_text(encoding="utf-8")))
    summary, values = build_summary(results, Pseudonyms())
    assert summary.quality == ["Input quality: quality checks not run"]
    assert not any(k.startswith("qc.") for k in values)


def test_system_prompt_mentions_quality_instruction() -> None:
    assert "`quality`" in CHAT_SYSTEM
    assert "input-quality verdict" in CHAT_SYSTEM


def test_qc_values_use_precision_kinds() -> None:
    from onca.agent.summaries import _tool_values

    profile = many_hds(3 * noisy_cut()).model_copy(update={"purity": 0.3})
    results, _ = run_analysis_with_evidence(profile, default_tools(), sensitivity=False)
    _, values = build_summary(results, Pseudonyms())
    shown = dict(_tool_values("ploidy", results.tool_results["ploidy"].data))
    assert values["qc.low_purity"].display == shown["ploidy.purity"]
    assert values["qc.near_normal"].display.endswith("%")
    assert values["qc.doubling_ambiguity"].display.endswith("%")
    assert values["qc.noisy_profile"].display.isdigit()
