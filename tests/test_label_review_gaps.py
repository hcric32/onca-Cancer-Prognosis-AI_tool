"""Label split: cases the paired review of 2026-12-28 found without a test."""

from __future__ import annotations

import json
from dataclasses import replace
from pathlib import Path

import pytest

from onca.agent.grounding import OVERSTATED, GroundingContext, check_claim, closing_line, ground
from onca.agent.model import text_response, tool_response
from onca.agent.summaries import RefStatus
from onca.compare.model import Side
from onca.evolution.display import GAIN_LOST_MARK, _timing_note
from onca.figures import compare_charts as CC
from onca.two_hit_display import two_hit_disagreements
from onca.validation_wording import (
    NO_FIGURE_LABEL,
    NO_RESULT,
    SUPPLIED,
    varies,
)
from tests.agent.support import answer_json
from tests.agent.test_compare_chat import _comparison, _evolution_session, _session
from tests.agent.test_compare_reruns import compare_session_with_profiles
from tests.agent.test_draw import draw
from tests.agent.test_grounding_closing import _claim, _labelled
from tests.agent.test_reruns import amp6_session, rerun, setting
from tests.compare.test_evolution_pairs import PARAMS, _event, _reading, _tumours
from tests.evidence.test_two_labels import _as_saved_before, _busy
from tests.evolution.test_display import _ev, placed
from tests.evolution_helpers import ev, labelled
from tests.figures.test_evolution_map import OPTS, _stad, _tables
from tests.figures.test_evolution_map import _comparison as _figure_comparison
from tests.test_label_review_fixes import _lookups, _mixed, _with_supplied_ploidy
from tests.test_two_hit_display import _gene, _with

AGREES = "calculated correctly: yes; independent evidence: agrees (ASCAT)"
DISAGREES = "calculated correctly: yes; independent evidence: disagrees (ABSOLUTE)"


# A finding cited by its id is judged by its own label.


def _citing_findings(**found: str) -> GroundingContext:
    ctx = _labelled()
    return replace(ctx, result_refs=ctx.result_refs | set(found), finding_status=found)


def test_a_cited_finding_is_judged_by_its_own_label() -> None:
    text = "This is supported by independent evidence."
    assert check_claim(_claim(text, ["f"]), _citing_findings(f=AGREES)) is None
    assert check_claim(_claim(text, ["f"]), _citing_findings(f=DISAGREES)) == OVERSTATED
    assert check_claim(_claim("This is validated.", ["f"]), _citing_findings(f="validated")) is None
    old = _citing_findings(f="not validated")
    assert check_claim(_claim("This is validated.", ["f"]), old) == OVERSTATED


# Two-hit answers in the Limits.


def test_limits_name_the_two_hit_answers_only_when_there_are_some() -> None:
    [line] = two_hit_disagreements(_with(_gene("likely")))
    assert line.startswith('"two hits, likely" answers (tested on TP53')
    assert two_hit_disagreements(_with(_gene("likely"), _gene("likely", "RB1")))
    assert two_hit_disagreements(_with(_gene("two_hits"))) == []
    assert two_hit_disagreements(_with(_gene("likely")).model_copy(update={"two_hit": None})) == []
    # No check covers a gene panel: "not tested", so no disagreement to report.
    assert two_hit_disagreements(_with(_gene("likely"), assay="panel")) == []


# Re-runs and figures in the chat.


def test_results_of_a_rerun_are_named_after_it(tmp_path: Path) -> None:
    call = rerun(settings=[setting("gene.amp_ploidy_factor", 3.5)])
    s, _ = amp6_session(tmp_path, [tool_response([call]), text_response(answer_json())])
    before = {k: v.name for k, v in s.ref_status.items()}
    s.ask("What if amplification needed 3.5 times ploidy?")
    new = {k: v for k, v in s.ref_status.items() if k not in before}
    tools = [v for v in new.values() if v.tools]
    assert tools and all(v.name.startswith("x1: ") and v.exploratory for v in tools)
    assert {k: s.ref_status[k].name for k in before} == before


def _is_figure(status: RefStatus) -> bool:
    return status.labels == NO_FIGURE_LABEL and status.unlabelled and status.remark == ""


def test_a_figure_carries_no_label_in_the_chat_or_a_comparison(tmp_path: Path) -> None:
    replies = [tool_response([draw(figure="fig1")]), text_response(answer_json())]
    (tmp_path / "one").mkdir()
    one, _ = amp6_session(tmp_path / "one", list(replies))
    one.ask("Draw it")
    two, _ = compare_session_with_profiles(tmp_path, list(replies))
    two.ask("Draw it")
    for s in (one, two):
        [figure] = [v for v in s.ref_status.values() if v.name.startswith("Figure")]
        assert _is_figure(figure)


def test_labels_survive_a_skipped_lookup() -> None:
    _, bundle = _busy()
    f = next(f for f in bundle.findings if f.id == "wgd")
    skipped = f.model_copy(update={"status": "skipped", "value": None, "display": "not run"})
    lookups = _lookups()
    lookups.evidence(bundle.model_copy(update={"findings": [skipped]}), "wgd")
    out: dict[str, str] = {}
    lookups.put(out, "x1:a", "2.1", name="Ploidy", validated=True, labels=DISAGREES)
    value = lookups.values["x1:a"]
    assert not value.unlabelled and "disagrees (ABSOLUTE)" in value.remark


def test_closing_line_says_differs_unless_the_same_result_has_its_own_remark() -> None:
    ctx = replace(_labelled(), labels="closing_line")
    ctx.ref_status["r1"] = ctx.ref_status["r1"].model_copy(update={"result_id": "x"})

    def line(text: str, value: str) -> str:
        rendered, _ = ground([_claim(text, [value, "r1"])], ctx)
        return " ".join([rendered[0].text, closing_line(rendered) or ""])

    # An agreeing value has no remark, so the result must still say that its parts differ.
    assert "differs by measure" in line("wGII is {c}.", "c")
    # A disagreeing value says it exactly: "differs by measure" would add nothing.
    said = line("Ploidy is {a}.", "a")
    assert "disagrees (ABSOLUTE)" in said and "differs by measure" not in said


# Comparisons of analyses of different ages.


def test_old_computed_and_supplied_ploidy_are_not_both_supplied(tmp_path: Path) -> None:
    s = _mixed(tmp_path)
    a, b = s._by_key["A"], s._by_key["B"]
    old_b = replace(b, bundle=_with_supplied_ploidy(_as_saved_before(b.results, b.bundle)[1]))
    supplied = next(f for f in old_b.bundle.findings if f.id == "ploidy")
    findings = [supplied if f.id == "ploidy" else f for f in b.bundle.findings]
    b = replace(b, bundle=b.bundle.model_copy(update={"findings": findings}))
    assert s._labels((b, ["ploidy"])) == SUPPLIED
    assert s._labels((a, ["ploidy"]), (b, ["ploidy"])) == varies("finding")
    assert s._labels((a, ["ploidy"]), (old_b, ["ploidy"])) == ""


def test_a_skipped_finding_in_a_comparison_has_no_label(tmp_path: Path) -> None:
    s, _ = _session(_comparison(tmp_path), [])
    a, b = s._by_key["A"], s._by_key["B"]
    findings = [
        f.model_copy(update={"status": "skipped"}) if f.id == "wgd" else f
        for f in a.bundle.findings
    ]
    a = replace(a, bundle=a.bundle.model_copy(update={"findings": findings}))
    assert s._labels((a, ["wgd"])) == NO_RESULT
    # The other tumour's finding has a result, and its label is the one said.
    assert s._labels((a, ["wgd"]), (b, ["wgd"])) == s._labels((b, ["wgd"]))
    c = next(iter(s._pairs.values())).comparisons[0]
    side = Side(label="x", call="gain", display="3.0", finding_ids=["wgd"])
    out = s._side_values("e1:", a, "wgd", c, side)
    assert s.lookups.values[next(iter(out))].unlabelled


# A gain marked validated when saved, which has since lost the mark.

OLD_GAIN = _ev("8q_gain", "gain", "before", True)


def test_chat_names_the_tumour_whose_gain_lost_its_mark(tmp_path: Path) -> None:
    old, new = placed(events=[OLD_GAIN]), placed(events=[labelled(OLD_GAIN)])
    text = "8q ({B:evolution.label.8q_gain})."
    said = _evolution_session(tmp_path / "old", {"A": placed(), "B": old}, text).closing
    assert f"met: {GAIN_LOST_MARK}" in said
    said = _evolution_session(tmp_path / "new", {"A": placed(), "B": new}, text).closing
    assert GAIN_LOST_MARK not in said


def test_comparison_lines_say_which_gain_lost_its_mark(tmp_path: Path) -> None:
    from onca.compare.output import build_comparison
    from onca.compare.tumourset import TumourSet

    old = _event("8q_gain", "gain", "after")
    tumours = _tumours(tmp_path, _reading(old), _reading(labelled(old)))
    lines = build_comparison(TumourSet(tumours, "A", True), PARAMS).evolution
    assert f"A: Note: {GAIN_LOST_MARK}" in lines and f"B: Note: {GAIN_LOST_MARK}" not in lines


def test_comparison_figure_5_says_which_gain_lost_its_mark() -> None:
    new = _stad(events=[labelled(e) for e in _stad().events])
    t = _figure_comparison({"A": _tables(_stad(), "A"), "B": _tables(new, "B")})
    spec = CC.evolution_map_comparison_chart(t, OPTS).to_dict()
    has_note = {
        row["title"]["text"][0]: GAIN_LOST_MARK in json.dumps(row["title"]["subtitle"])
        for row in spec["vconcat"]
    }
    assert has_note == {"A": True, "B": False}


@pytest.mark.parametrize("is_old", [True, False])
def test_placement_note_uses_the_words_of_the_readings_age(is_old: bool) -> None:
    """A reading with only a loss: its note on gains follows its age, not today's words alone."""
    loss = ev("17p_loss", "before")
    r = placed(events=[loss if is_old else labelled(loss)])
    assert _timing_note(r, "gain").startswith(" (not validated)" if is_old else " (timing: ")
