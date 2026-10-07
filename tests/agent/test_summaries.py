import json
import logging

import pytest

from onca.agent.pseudonyms import Pseudonyms
from onca.agent.summaries import (
    FAILED_REASON,
    LOCAL_ONLY,
    SHARED,
    SKIPPED_REASON,
    build_summary,
    format_scalar,
)
from onca.formatting import percentile_ordinal
from onca.tools.base import ToolStatus
from tests.agent.support import make_results
from tests.test_results_contract import GOLDEN_DATA_KEYS


def test_every_results_data_key_is_declared_shared_or_local() -> None:
    for tool, keys in GOLDEN_DATA_KEYS.items():
        declared = SHARED.get(tool, frozenset()) | LOCAL_ONLY.get(tool, frozenset())
        assert keys <= declared, f"{tool}: undeclared {sorted(keys - declared)}"


def test_summary_contains_no_real_identifiers() -> None:
    results = make_results(label="CANARY-LABEL-123")
    summary, values = build_summary(results, Pseudonyms())
    blob = summary.model_dump_json()
    assert "CANARY-LABEL-123" not in blob
    assert results.input_sha256[:12] not in blob
    for r in results.tool_results.values():
        assert r.result_id not in blob
    assert summary.sample == "sample_1"
    assert [t.ref for t in summary.tools] == [f"r{i}" for i in range(1, len(summary.tools) + 1)]
    assert all(
        v.result_id in {r.result_id for r in results.tool_results.values()} for v in values.values()
    )


def test_values_are_formatted_for_display() -> None:
    summary, values = build_summary(make_results(), Pseudonyms())
    assert values["ploidy.ploidy"].display == "2.67"
    assert values["wgd.wgd"].display == "no"
    assert values["ploidy.fraction_genome_altered"].display == "83%"
    assert values["cin_signatures.activities.CX1"].display == "0.50"
    assert values["cin_signatures.withheld"].display == "CX14, CX7"
    assert summary.values["ploidy.ploidy"] == "2.67"
    pct = values["percentile:BRCA:ploidy.ploidy"]
    # 2.67 against BRCA [0.1, 0.2, 2.5, 3.5]: three lower values of four -> 75th percentile.
    assert pct.display.startswith(percentile_ordinal(75.0)) and "BRCA (n=4)" in pct.display


def test_unvalidated_values_are_listed() -> None:
    summary, values = build_summary(make_results(), Pseudonyms())
    assert values["wgii.wgii"].validated is False  # wgii is not validated
    assert "wgii.wgii" in summary.not_validated
    assert values["ploidy.ploidy"].validated is True


def test_failed_tool_reason_is_generic() -> None:
    results = make_results()
    loh = results.tool_results["loh"]
    failed = loh.model_copy(
        update={
            "status": ToolStatus.FAILED,
            "reason": "boom /home/me/secret/file.tsv",
            "data": {},
            "summary": None,
        }
    )
    results = results.model_copy(update={"tool_results": {**results.tool_results, "loh": failed}})
    summary, _ = build_summary(results, Pseudonyms())
    tool = next(t for t in summary.tools if t.tool == "loh")
    assert tool.reason == FAILED_REASON
    assert "/home/me" not in summary.model_dump_json()


def test_skipped_tool_reason_is_fixed_text() -> None:
    results = make_results()
    loh = results.tool_results["loh"]
    skipped = loh.model_copy(
        update={
            "status": ToolStatus.SKIPPED,
            "reason": "needs /home/me/secret/file.tsv",
            "data": {},
            "summary": None,
        }
    )
    results = results.model_copy(update={"tool_results": {**results.tool_results, "loh": skipped}})
    summary, _ = build_summary(results, Pseudonyms())
    tool = next(t for t in summary.tools if t.tool == "loh")
    assert tool.reason == SKIPPED_REASON
    assert "/home/me" not in summary.model_dump_json()


def test_cancer_type_outside_tcga_codes_is_not_sent() -> None:
    results = make_results().model_copy(update={"cancer_type": "MY-PATIENT-7"})
    summary, _ = build_summary(results, Pseudonyms())
    assert summary.cancer_type is None


def test_undeclared_data_key_is_dropped_with_warning(caplog: pytest.LogCaptureFixture) -> None:
    results = make_results()
    wgii = results.tool_results["wgii"]
    extra = wgii.model_copy(update={"data": {**wgii.data, "secret_path": "/x/y"}})
    results = results.model_copy(update={"tool_results": {**results.tool_results, "wgii": extra}})
    with caplog.at_level(logging.WARNING):
        summary, _ = build_summary(results, Pseudonyms())
    assert "secret_path" not in summary.model_dump_json()
    assert "wgii.secret_path" in caplog.text


def test_id_prefix_marks_exploratory_values() -> None:
    p = Pseudonyms()
    build_summary(make_results(), p)
    summary, values = build_summary(make_results(), p, id_prefix="x1:", exploratory=True)
    assert summary.exploratory is True
    assert "x1:ploidy.ploidy" in values
    assert json.loads(summary.model_dump_json())["values"]["x1:ploidy.ploidy"] == "2.67"


def test_format_scalar_cases() -> None:
    assert format_scalar("purity", None) == "not available"
    assert format_scalar("homdel_size_bp", 351838) == "351,838 bp"
    assert format_scalar("gained_arms", []) == "none"
    assert format_scalar("lost_arms", ["18p", "8p"]) == "18p, 8p"
