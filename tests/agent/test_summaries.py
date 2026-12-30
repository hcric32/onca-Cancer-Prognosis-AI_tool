import json
import logging

import pytest

from onca.agent.pseudonyms import Pseudonyms
from onca.agent.summaries import (
    DESCRIPTIVE_KEYS,
    FAILED_REASON,
    LOCAL_ONLY,
    SHARED,
    SKIPPED_REASON,
    RefStatus,
    build_summary,
    feature_labels,
    format_scalar,
    ref_statuses,
)
from onca.formatting import percentile_ordinal
from onca.tools.base import ToolStatus
from onca.validation_wording import NO_CHECK, SUPPLIED, SUPPLIED_PLOIDY, label_words
from tests.agent.support import make_results, weak_ids
from tests.helpers import patch_unvalidated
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
        v.result_id in {r.result_id for r in results.tool_results.values()}
        for k, v in values.items()
        # input-quality and two-hit values and the departures count come from no tool result
        if not k.startswith(("qc.", "twohit:")) and k != "typepanel:departures"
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


def test_unvalidated_values_are_listed(monkeypatch: pytest.MonkeyPatch) -> None:
    patch_unvalidated(monkeypatch, "wgii")
    _, values = build_summary(make_results(), Pseudonyms())
    assert values["wgii.wgii"].validated is False  # wgii marked not validated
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


def test_local_only_keys_never_reach_the_summary() -> None:
    results = make_results()
    summary, values = build_summary(results, Pseudonyms())
    blob = summary.model_dump_json()
    for tool, keys in LOCAL_ONLY.items():
        assert tool in results.tool_results
        for key in keys:
            assert key in results.tool_results[tool].data, (tool, key)
            assert not any(v.startswith(f"{tool}.{key}") for v in values), (tool, key)
            assert f"{tool}.{key}" not in blob


def test_method_not_validated_flag_marks_values_unvalidated() -> None:
    results = make_results()
    ploidy = results.tool_results["ploidy"]
    assert ploidy.qc_flags == []
    flagged = ploidy.model_copy(update={"qc_flags": ["method_not_validated"]})
    results = results.model_copy(
        update={"tool_results": {**results.tool_results, "ploidy": flagged}}
    )
    _, values = build_summary(results, Pseudonyms())
    assert values["ploidy.ploidy"].validated is False


def test_exploratory_summary_marks_every_value_exploratory() -> None:
    p = Pseudonyms()
    _, original = build_summary(make_results(), p)
    _, rerun = build_summary(make_results(), p, id_prefix="x1:", exploratory=True)
    assert not any(v.exploratory for v in original.values())
    assert rerun and all(v.exploratory for v in rerun.values())


def test_ref_statuses_follow_tool_validation_and_exploratory(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    patch_unvalidated(monkeypatch, "wgii")
    p = Pseudonyms()
    results = make_results()
    summary, _ = build_summary(results, p)
    status = ref_statuses(results, p)
    refs = {t.tool: t.ref for t in summary.tools}
    assert status[refs["ploidy"]] == RefStatus(
        validated=True,
        labels="calculated correctly: differs by measure; independent evidence: differs by measure",
        exploratory=False,
        name=results.tool_results["ploidy"].title,
        tools=("ploidy",),
        result_id=results.tool_results["ploidy"].result_id,
    )
    assert status[refs["wgii"]] == RefStatus(
        validated=False,
        labels=label_words("wgii"),
        exploratory=False,
        name=results.tool_results["wgii"].title,
        tools=("wgii",),
        result_id=results.tool_results["wgii"].result_id,
    )
    assert all(not s.exploratory for s in status.values())
    again = ref_statuses(results, p, exploratory=True)
    assert all(s.exploratory for s in again.values())


def test_descriptive_values_are_marked() -> None:
    _, values = build_summary(make_results(), Pseudonyms())
    others = ("qc.", "typepanel:", "twohit:")  # two-hit answers that carry no badge
    descriptive = {k for k, v in values.items() if v.descriptive and not k.startswith(others)}
    assert descriptive == DESCRIPTIVE_KEYS & set(values)
    assert {"wgii.chromosomes_used", "aneuploidy.arms_called"} <= descriptive
    assert values["wgii.wgii"].descriptive is False
    _, rerun = build_summary(make_results(), Pseudonyms(), id_prefix="x1:", exploratory=True)
    assert rerun["x1:wgii.chromosomes_used"].descriptive is True


def test_tool_summary_carries_known_biology_line(monkeypatch: pytest.MonkeyPatch) -> None:
    from onca import validation_status
    from tests.helpers import ERBB2_FAILED, patch_erbb2_failure

    patch_erbb2_failure(monkeypatch)
    summary, _ = build_summary(make_results(), Pseudonyms())
    by_tool = {t.tool: t for t in summary.tools}
    line = validation_status.known_biology_line("gene_cn")
    assert line is not None and ERBB2_FAILED in line
    assert by_tool["gene_cn"].known_biology == [line]
    assert by_tool["aneuploidy"].known_biology == ["Known-biology checks: 1 of 1 passed"]
    assert by_tool["wgii"].known_biology == []
    assert line in summary.model_dump_json()


def test_every_weak_value_is_listed_once_and_no_other() -> None:
    p = Pseudonyms()
    results = make_results()
    summary, values = build_summary(results, p)
    listed = [i for entries in summary.weak.values() for i in weak_ids(entries, values)]
    assert len(listed) == len(set(listed))
    refs = {t.ref for t in summary.tools if t.status == "ok"}
    status = {k: v.status for k, v in values.items() if not v.descriptive}
    status |= {k: v.status for k, v in ref_statuses(results, p).items() if k in refs}
    for kind in ("disagrees", "not tested"):
        said = {k for k, words in status.items() if f"independent evidence: {kind}" in words}
        assert set(weak_ids(summary.weak[kind], values)) == said
    assert "ploidy.ploidy" in summary.weak["disagrees"]


def test_an_analysis_saved_before_the_labels_keeps_its_old_status() -> None:
    results = make_results()
    tools = {k: r.model_copy(update={"labels": None}) for k, r in results.tool_results.items()}
    summary, values = build_summary(
        results.model_copy(update={"tool_results": tools}), Pseudonyms()
    )
    assert values["ploidy.ploidy"].labels == "" and values["ploidy.ploidy"].status == "validated"
    listed = [i for ids in summary.weak.values() for i in ids]
    assert "ploidy.ploidy" not in listed
    # An old "not validated" counts as not tested.
    old = [k for k, v in values.items() if v.status == "not validated" and not v.descriptive]
    assert old and set(old) <= set(weak_ids(summary.weak["not tested"], values))


def test_the_rank_of_a_supplied_ploidy_is_not_called_supplied() -> None:
    results = make_results()
    ploidy = results.tool_results["ploidy"]
    supplied = ploidy.model_copy(update={"labels": [SUPPLIED_PLOIDY, *(ploidy.labels or [])[1:]]})
    results = results.model_copy(
        update={"tool_results": {**results.tool_results, "ploidy": supplied}}
    )
    assert build_summary(results, Pseudonyms())[1]["ploidy.ploidy"].labels == SUPPLIED
    assert feature_labels(results, "ploidy.ploidy") == NO_CHECK
