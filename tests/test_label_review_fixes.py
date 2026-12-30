"""Findings of the label split review (2026-12-28): old analyses keep old words, results without a
value carry no label, and each note says no more than its checks do."""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path

import pytest

from onca.agent.compare_chat import ComparisonSession
from onca.agent.lookups import Lookups
from onca.agent.pseudonyms import Pseudonyms
from onca.agent.report import LABELS_LIMIT, report_limits
from onca.agent.summaries import LABEL_PROMPT, TWO_HIT_X, build_summary, feature_labels
from onca.compare.model import Side
from onca.evidence.model import EvidenceBundle
from onca.evolution.display import (
    GAIN_LOST_MARK,
    GAIN_TIMING_CAVEAT,
    evolution_line,
    table_notes,
)
from onca.results import AnalysisResults
from onca.type_panel_compute import _labels as panel_labels
from onca.validation_wording import NO_CHECK, NO_RESULT, is_old_label, label_words, said_calculated
from tests.agent.test_compare_chat import _comparison, _session
from tests.evidence.test_two_labels import _as_saved_before, _busy
from tests.evolution.test_display import placed
from tests.evolution_helpers import ev, labelled


def _lookups() -> Lookups:
    return Lookups(Pseudonyms())


def _with_supplied_ploidy(bundle: EvidenceBundle) -> EvidenceBundle:
    findings = [
        f.model_copy(update={"validation": f.validation.model_copy(update={"input": "supplied"})})
        if f.id == "ploidy"
        else f
        for f in bundle.findings
    ]
    return bundle.model_copy(update={"findings": findings})


def _mixed(tmp_path: Path) -> ComparisonSession:
    """A comparison whose tumour A was saved before the labels and tumour B after them."""
    s, _ = _session(_comparison(tmp_path), [])
    a = s._by_key["A"]
    results, bundle = _as_saved_before(a.results, a.bundle)
    s._by_key["A"] = replace(a, results=results, bundle=bundle)
    return s


def test_mixed_comparison_keeps_what_the_new_analysis_says(tmp_path: Path) -> None:
    s = _mixed(tmp_path)
    a, b = s._by_key["A"], s._by_key["B"]
    assert s._labels((a, ["wgd"])) == ""  # old words, from its own status
    both = s._labels((a, ["wgd"]), (b, ["wgd"]))
    assert "independent evidence: disagrees (ABSOLUTE)" in both
    assert both == s._labels((b, ["wgd"]))


def test_mixed_comparison_never_lends_the_old_side_agreement(tmp_path: Path) -> None:
    s = _mixed(tmp_path)
    a, b = s._by_key["A"], s._by_key["B"]
    arm = next(f.id for f in b.bundle.findings if f.id.startswith("arm:") and f.status == "ok")
    assert "agrees (Taylor" in s._labels((b, [arm]))
    assert "agrees" not in s._labels((a, [arm]), (b, [arm]))


def test_comparison_without_findings_follows_the_age_of_its_analyses(tmp_path: Path) -> None:
    s = _mixed(tmp_path)
    a, b = s._by_key["A"], s._by_key["B"]
    assert s._labels((a, [])) == "" and s._labels((b, [])) == NO_CHECK
    assert s._labels((a, []), (b, [])) == NO_CHECK


def test_comparison_values_of_the_old_side_keep_old_words(tmp_path: Path) -> None:
    s = _mixed(tmp_path)
    c = next(iter(s._pairs.values())).comparisons[0]
    side = Side(label="x", call="gain", display="3.0", finding_ids=["wgd"])
    for key, is_old in (("A", True), ("B", False)):
        out = s._side_values("e1:", s._by_key[key], "wgd", c, side)
        value = s.lookups.values[next(iter(out))]
        assert is_old_label(value.status) is is_old


def test_old_analysis_with_a_supplied_ploidy_is_still_old() -> None:
    _, old = _as_saved_before(*_busy())
    out = _lookups()
    out.chromosome(_with_supplied_ploidy(old), "8")
    assert out.values and all(is_old_label(v.status) for v in out.values.values())
    new = _lookups()
    new.chromosome(_busy()[1], "8")
    assert all(v.labels == NO_CHECK for v in new.values.values())


@pytest.mark.parametrize("is_new", [True, False])
def test_reading_without_events_follows_the_age_of_its_analysis(is_new: bool) -> None:
    lookups = _lookups()
    lookups.evolution(placed(events=[]), labelled=is_new)
    values = [v for v in lookups.values.values() if v.id.endswith(".percent")]
    assert values and all((v.labels == NO_CHECK) is is_new for v in values)


def test_finding_without_a_result_has_no_label() -> None:
    _, bundle = _busy()
    f = next(f for f in bundle.findings if f.id == "wgd")
    skipped = f.model_copy(update={"status": "skipped", "value": None, "display": "not run"})
    lookups = _lookups()
    out = lookups.evidence(bundle.model_copy(update={"findings": [skipped]}), "wgd")
    assert out.weak == {}
    assert lookups.ref_status[out.ref].labels == NO_RESULT
    assert lookups.ref_status[out.ref].unlabelled and lookups.ref_status[out.ref].remark == ""


def test_evolution_labels_are_not_sent() -> None:
    words = "calculated correctly: yes; independent evidence: disagrees (Smith 2019, kappa 0.31)"
    e = ev("8q_gain").model_copy(update={"labels": words})
    out = _lookups().evolution(placed(events=[e]), labelled=True)
    assert "2019" not in out.model_dump_json() and "0.31" not in out.model_dump_json()
    assert "independent evidence" not in out.model_dump_json()
    assert "evolution.label.8q_gain" in out.weak["disagrees"]


def test_rank_of_a_signature_is_not_called_calculated_correctly() -> None:
    results, _ = _busy()
    words = label_words("cin_signatures")  # unrounded input; this profile's is whole-number
    assert said_calculated(words)
    whole = results.tool_results["cin_signatures"]
    unrounded = whole.model_copy(update={"labels": [words], "qc_flags": []})
    tools = {**results.tool_results, "cin_signatures": unrounded}
    exact = results.model_copy(update={"tool_results": tools})
    assert feature_labels(exact, "cin_signatures.CX1") == NO_CHECK
    row = panel_labels("cin_signatures.CX1", unrounded)
    assert not said_calculated(row) and "for its rank among TCGA tumours, not recorded" in row
    # A failed check still says so, and other measures keep their own label.
    assert "calculated correctly: no (" in panel_labels("cin_signatures.CX1", whole)
    assert said_calculated(panel_labels("loh.loh_fraction", results.tool_results["loh"]))


def _subclonal(results: AnalysisResults) -> AnalysisResults:
    from tests.test_display_labels import _subclonal as evidence

    ev_ = evidence(
        clonal_fraction=0.62,
        labels=label_words("subclonal.presence"),
        clonal_fraction_labels=label_words("subclonal.clonal_fraction"),
    )
    return results.model_copy(update={"subclonal": ev_})


def test_limits_say_what_the_labels_describe_and_name_every_disagreement() -> None:
    results, bundle = _busy()
    limits = report_limits(_subclonal(results), bundle)
    assert limits[0] == LABELS_LIMIT and "not a check of this tumour" in LABELS_LIMIT
    line = next(x for x in limits if x.startswith("Compared with independent evidence"))
    assert "approximate clonal fraction (simulated tumours)" in line
    assert not any("clonal fraction" in x for x in report_limits(results, bundle))
    old = report_limits(*_as_saved_before(results, bundle))
    assert LABELS_LIMIT not in old  # its results have no such labels


def test_limits_of_an_old_analysis_use_todays_clonal_fraction_record() -> None:
    results, bundle = _busy()
    old = _subclonal(results)
    assert old.subclonal is not None

    def named(**kw: object) -> bool:
        ev_ = old.subclonal.model_copy(update={"clonal_fraction_labels": None, **kw})
        limits = report_limits(old.model_copy(update={"subclonal": ev_}), bundle)
        return any("approximate clonal fraction (simulated tumours)" in x for x in limits)

    assert named()
    assert not named(qc_flags=["low_snv_overlap"])  # outside what the check covered


def test_gain_timing_note_gives_the_comparison_that_was_made() -> None:
    for words in (
        "67% of the 348 gains",
        "chance alone would give the same answer for about half",
        "GRITIC",
    ):
        assert words in GAIN_TIMING_CAVEAT
    assert "not been tested" not in GAIN_TIMING_CAVEAT


def test_gain_marked_validated_when_saved_is_not_said_to_have_passed() -> None:
    old = placed(events=[ev("8q_gain", counts=True).model_copy(update={"labels": None})])
    assert "timing was marked validated when the analysis was saved" in evolution_line(old)
    assert "independent check" not in evolution_line(old)
    assert GAIN_LOST_MARK in table_notes(old)
    new = placed(events=[labelled(ev("8q_gain", counts=False))])
    assert "none" in evolution_line(new) or "does not have" in evolution_line(new)
    assert "timing of a kind that has passed an independent check" in evolution_line(new)
    assert GAIN_LOST_MARK not in table_notes(new)


def test_the_model_is_not_told_what_a_label_rests_on() -> None:
    assert "simulated" not in LABEL_PROMPT and "GISTIC" not in LABEL_PROMPT + TWO_HIT_X
    summary, _ = build_summary(_busy()[0], Pseudonyms())
    assert GAIN_TIMING_CAVEAT not in summary.model_dump_json()
