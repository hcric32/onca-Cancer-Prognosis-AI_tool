"""The TCGA type comparison in the chat and report: values travel only as slots."""

from __future__ import annotations

import pytest

from onca.agent.grounding import MODEL_NUMBER, Claim, check_claim
from onca.agent.pseudonyms import Pseudonyms
from onca.agent.report import report_context
from onca.agent.summaries import build_summary
from onca.evidence.build import run_analysis_with_evidence
from onca.results import AnalysisResults, ReferenceComparison
from onca.tools.registry import default_tools
from onca.type_panel_display import NOT_AVAILABLE_OLD, panel_heading, panel_rows
from tests.helpers import any_bundle, busy_profile
from tests.test_cin_signatures import FakeBackend

LABEL = "CANARY-PANEL-SAMPLE"


@pytest.fixture(scope="module")
def results() -> AnalysisResults:
    r, _ = run_analysis_with_evidence(
        busy_profile().model_copy(update={"sample_label": LABEL}),
        default_tools(FakeBackend()),
        cancer_type="BRCA",
    )
    assert r.type_panel is not None
    return r


def _claim(text: str) -> Claim:
    return Claim(section="summary", kind="observation", text=text, citations=["r1", "ploidy"])


def test_panel_values_are_slots_without_sample_label(results: AnalysisResults) -> None:
    summary, values = build_summary(results, Pseudonyms())
    tp = results.type_panel
    assert tp is not None
    for row, text in zip(tp.rows, panel_rows(tp), strict=True):
        v = values[f"typepanel:{row.measure}"]
        assert v.display == f"{text['value']}, {text['percentile']}"
        assert v.validated == row.validated
    assert "typepanel:doubled" in values and "typepanel:departures" in values
    assert summary.type_panel[0] == panel_heading(tp)
    sent = summary.model_dump_json()
    assert LABEL not in sent
    # The summary's text lines carry no measure value: those travel as values only.
    for text in panel_rows(tp):
        assert all(text["percentile"] not in line for line in summary.type_panel)


def test_old_reference_values_skipped_for_panel_measures(results: AnalysisResults) -> None:
    tp = results.type_panel
    assert tp is not None
    covered = tp.rows[0].measure
    comps = [
        ReferenceComparison(
            feature=f,
            value=0.5,
            cohort="TCGA",
            cohort_version="1",
            cancer_type="BRCA",
            percentile=50.0,
            cohort_size=100,
            small_cohort=False,
            validated=True,
            source_result_id=tp.rows[0].source_result_id,
        )
        for f in (covered, "other.feature")
    ]
    _, values = build_summary(
        results.model_copy(update={"reference_comparisons": comps}), Pseudonyms()
    )
    assert f"percentile:BRCA:{covered}" not in values
    assert "percentile:BRCA:other.feature" in values


def test_unslotted_percentile_is_dropped(results: AnalysisResults) -> None:
    _, _, ctx = report_context(results, any_bundle())
    got = check_claim(_claim("This tumour sits at the 57th percentile of its type."), ctx)
    assert got == MODEL_NUMBER
    assert check_claim(_claim("Its range is 54-60 among TCGA tumours."), ctx) == MODEL_NUMBER


def test_prognosis_wording_still_blocked(results: AnalysisResults) -> None:
    _, _, ctx = report_context(results, any_bundle())
    tp = results.type_panel
    assert tp is not None
    slot = "{typepanel:" + tp.rows[0].measure + "}"
    # POLICY is unchanged by this stage; these are phrases it blocks today.
    for tail in ("this suggests a poor outcome.", "this bears on prognosis."):
        got = check_claim(_claim(f"Fraction altered is {slot}; {tail}"), ctx)
        assert got is not None and got.startswith("outside Onca's scope"), tail


def test_old_result_chat_says_unavailable(results: AnalysisResults) -> None:
    old = results.model_copy(update={"type_panel": None})
    summary, values = build_summary(old, Pseudonyms())
    assert summary.type_panel == [NOT_AVAILABLE_OLD]
    assert not any(k.startswith("typepanel:") for k in values)
