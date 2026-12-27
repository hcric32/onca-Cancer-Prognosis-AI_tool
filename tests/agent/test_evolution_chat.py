"""The evolution path in the chat summary, lookup and system prompt."""

from __future__ import annotations

import json
from pathlib import Path

from onca.agent.audit import AuditLog
from onca.agent.chat import CHAT_SYSTEM, ChatSession
from onca.agent.egress import EgressGate
from onca.agent.grounding import SLOT, has_model_number
from onca.agent.lookups import Lookups
from onca.agent.model import FakeModel, ToolCall, text_response, tool_response
from onca.agent.pseudonyms import Pseudonyms
from onca.agent.summaries import build_summary
from onca.evolution.display import (
    DIFFERS_UNAVAILABLE,
    DRAFT_NOTE,
    GAIN_TIMING_CAVEAT,
    NOT_RUN_TEXT,
    QC_NOTE,
    RESEARCH_LINE,
)
from onca.evolution.model import PathEvent
from onca.results import AnalysisResults
from tests.agent.support import answer_json, claim, make_results
from tests.evolution.test_display import placed

OLD_RESULTS = Path(__file__).parent.parent / "data" / "results_pre_qc.json"
LABEL = "CANARY-LBL-9"


def with_reading(**kw: object) -> AnalysisResults:
    results = make_results(label=LABEL)
    return results.model_copy(update={"evolution": placed(**kw)})


def test_summary_carries_evolution_values() -> None:
    summary, values = build_summary(with_reading(), Pseudonyms())
    nxt = values["evolution.next.9p_loh"]
    assert nxt.exploratory is True and nxt.validated is False
    assert nxt.display == "42% of 17 doubled TCGA LUAD tumours"
    assert values["evolution.label.17p_loss"].validated is False
    assert values["evolution.label.17p_loss"].display == "before doubling"
    assert values["evolution.label.9p_loh"].validated is True
    assert values["evolution.label.9p_loh"].exploratory is False
    assert nxt.id in {i for ids in summary.labels.values() for i in ids}
    assert summary.evolution[0].startswith("Evolution path: placed")
    assert LABEL not in summary.model_dump_json()


def test_pre_stage_summary_says_not_run() -> None:
    results = AnalysisResults.model_validate(json.loads(OLD_RESULTS.read_text(encoding="utf-8")))
    summary, values = build_summary(results, Pseudonyms())
    assert NOT_RUN_TEXT in summary.evolution[0]
    assert not any(k.startswith("evolution.") for k in values)


def test_lookup_gives_reason_for_ambiguous_gain() -> None:
    lookups = Lookups(Pseudonyms())
    reading = placed(
        events=[
            {
                "event_id": "1q_gain",
                "kind": "gain",
                "label": "ambiguous",
                "reason": "more than one route explains this state",
                "validated": True,
                "counts": False,
            }
        ]
    )
    out = lookups.evolution(reading, labelled=False)
    assert out.events[0].reason == "more than one route explains this state"
    assert out.events[0].badge == "ambiguous"
    nxt = out.next_events[0]
    assert nxt.exploratory is True
    dump = out.model_dump(exclude={"values"})
    assert LABEL not in str(dump) and "42" not in str(dump)  # numbers travel as slots
    assert lookups.values[nxt.percent.strip("{}")].display == "42%"
    assert lookups.values[nxt.n.strip("{}")].display == "17"
    assert lookups.values[nxt.percent.strip("{}")].exploratory is True


def test_lookup_not_run() -> None:
    out = Lookups(Pseudonyms()).evolution(None, labelled=True)
    assert out.message == NOT_RUN_TEXT and out.events == []


def test_system_prompt_line() -> None:
    assert (
        "When you discuss the evolution path, say in words when independent evidence has not "
        "tested or disagrees with an event's timing label, and that "
        "'what comes next' is exploratory: it is how common each listed event is among "
        in CHAT_SYSTEM
    )


def test_session_offers_and_runs_the_tool(tmp_path: Path) -> None:
    fake = FakeModel(
        [
            tool_response([ToolCall(id="t1", name="evolution_path", input={})]),
            text_response(
                answer_json(
                    claim("The 9p LOH event is {evolution.next.9p_loh}.", ["evolution.next.9p_loh"])
                )
            ),
        ]
    )
    s = ChatSession(with_reading(), EgressGate(fake, AuditLog(tmp_path / "audit")))
    turn = s.ask("What comes next?")
    assert "evolution_path" in {t.name for t in fake.requests[0].tools}
    payload = json.loads(fake.requests[1].messages[-1]["content"][0]["content"])
    assert payload["events"] and LABEL not in json.dumps(fake.requests[1].model_dump(mode="json"))
    assert "42% of 17 doubled TCGA LUAD tumours" in turn.claims[0].text
    assert turn.closing.count(RESEARCH_LINE) == 1


def test_tool_not_offered_before_the_stage(tmp_path: Path) -> None:
    fake = FakeModel([text_response(answer_json())])
    old = AnalysisResults.model_validate(json.loads(OLD_RESULTS.read_text(encoding="utf-8")))
    ChatSession(old, EgressGate(fake, AuditLog(tmp_path / "audit"))).ask("hi")
    assert "evolution_path" not in {t.name for t in fake.requests[0].tools}


def _ask_citing(tmp_path: Path, citation: str | None, **kw: object):
    claim_ = claim("17p is {evolution.label.17p_loss}.", [citation] if citation else [])
    if citation is None:
        claim_ = claim("Ploidy is {ploidy.ploidy}.", ["r1"])
    fake = FakeModel([text_response(answer_json(claim_))])
    s = ChatSession(with_reading(**kw), EgressGate(fake, AuditLog(tmp_path / "audit")))
    return s.ask("question")


def test_citing_evolution_value_appends_local_lines(tmp_path: Path) -> None:
    turn = _ask_citing(tmp_path, "evolution.label.17p_loss")
    assert turn.closing.count(RESEARCH_LINE) == 1
    assert turn.closing.count(DRAFT_NOTE) == 1
    assert QC_NOTE not in turn.closing


def test_qc_unreliable_adds_qc_note(tmp_path: Path) -> None:
    turn = _ask_citing(tmp_path, "evolution.label.17p_loss", qc_unreliable=True, draft=False)
    assert turn.closing.count(QC_NOTE) == 1 and DRAFT_NOTE not in turn.closing
    assert turn.closing.count(RESEARCH_LINE) == 1


def test_answer_without_evolution_value_has_none(tmp_path: Path) -> None:
    turn = _ask_citing(tmp_path, None)
    assert not any(x in turn.closing for x in (RESEARCH_LINE, DRAFT_NOTE, QC_NOTE))


def _ask_with(tmp_path: Path, text: str, citations: list[str], events: list[PathEvent]):
    fake = FakeModel([text_response(answer_json(claim(text, citations)))])
    s = ChatSession(with_reading(events=events), EgressGate(fake, AuditLog(tmp_path / "audit")))
    return s.ask("question")


def test_gain_timing_caveat_closes_only_answers_about_gain_timing(tmp_path: Path) -> None:
    events = [
        PathEvent(
            event_id="8q_gain",
            kind="gain",
            label="before",
            reason=None,
            validated=True,
            counts=True,
        ),
        PathEvent(
            event_id="17p_loss",
            kind="loss",
            label="before",
            reason=None,
            validated=False,
            counts=False,
        ),
    ]
    gain = _ask_with(tmp_path / "g", "8q is {evolution.label.8q_gain}.", ["r1"], events)
    assert gain.closing.count(GAIN_TIMING_CAVEAT) == 1
    cited = _ask_with(tmp_path / "c", "8q was gained early.", ["evolution.label.8q_gain"], events)
    assert cited.closing.count(GAIN_TIMING_CAVEAT) == 1
    loss = _ask_with(tmp_path / "l", "17p is {evolution.label.17p_loss}.", ["r1"], events)
    assert GAIN_TIMING_CAVEAT not in loss.closing
    # the model is never handed the caveat as a note to repeat
    summary, _ = build_summary(with_reading(events=events), Pseudonyms())
    assert GAIN_TIMING_CAVEAT not in summary.model_dump_json()


def _differs_results() -> AnalysisResults:
    from tests.evolution.test_display_departures import _reading

    return make_results(label=LABEL).model_copy(update={"evolution": _reading()})


def test_summary_carries_departure_tier_prevalence_values() -> None:
    summary, values = build_summary(_differs_results(), Pseudonyms())
    dep = values["evolution.departure.8q_gain"]
    assert dep.display == "after in 82% (69-90%, n = 50)"
    assert dep.validated is True and dep.name == "Evolution path: 8q gain versus TCGA STAD"
    assert values["evolution.departure.17p_loss"].display == "before in 70% (55-80%, n = 40)"
    assert values["evolution.departure.17p_loss"].validated is False  # losses: not validated
    assert values["evolution.tier.7p_gain"].display == "after in 80% (70-90%, n = 40)"
    assert values["evolution.tier.7q_gain"].display == "after in 80% (70-90%, n = 40)"
    assert "evolution.tier.13q_loss" not in values  # matched, but no path entry: skipped
    prev = values["evolution.prevalence.3q_gain"]
    assert prev.display == "in 6% of 219 doubled TCGA STAD tumours"
    assert prev.validated is False and prev.descriptive is False  # untested allele state
    p2 = values["evolution.prevalence.2p_gain"]
    assert p2.display == "in 4% of 219 doubled TCGA STAD tumours" and p2.validated is True
    assert "evolution.prevalence.MYC_amp" not in values  # absent from the path: not uncommon
    assert sorted(
        k
        for k in values
        if k.startswith(("evolution.departure.", "evolution.tier.", "evolution.prevalence."))
    ) == [
        "evolution.departure.17p_loss",
        "evolution.departure.8q_gain",
        "evolution.prevalence.2p_gain",
        "evolution.prevalence.3q_gain",
        "evolution.tier.7p_gain",
        "evolution.tier.7q_gain",
    ]
    assert "How this tumour differs from doubled TCGA STAD (n = 219)" in summary.evolution
    assert (
        "1 timing departure, 1 uncommon event "
        "(counting only events with timing marked validated when the analysis was saved)"
        in summary.evolution
    )
    i = summary.evolution.index("How this tumour differs from doubled TCGA STAD (n = 219)")
    assert summary.evolution[i + 1] == "Compared with Onca's reading of TCGA (paths version 1)."
    assert DIFFERS_UNAVAILABLE not in summary.evolution
    assert GAIN_TIMING_CAVEAT not in summary.model_dump_json()
    assert LABEL not in summary.model_dump_json()


def test_summary_without_departures_has_no_differs_values() -> None:
    summary, values = build_summary(with_reading(), Pseudonyms())
    assert not any(
        k.startswith(("evolution.departure.", "evolution.tier.", "evolution.prevalence."))
        for k in values
    )
    assert not any(x.startswith("How this tumour differs from") for x in summary.evolution)
    # placed but saved before departures: "not available", never read as "no departures"
    assert with_reading().evolution.status == "placed"
    assert DIFFERS_UNAVAILABLE in summary.evolution
    unplaced = make_results(label=LABEL).model_copy(
        update={
            "evolution": placed(status="labels_only", message="Cancer-type path not available.")
        }
    )
    assert DIFFERS_UNAVAILABLE not in build_summary(unplaced, Pseudonyms())[0].evolution


def test_lookup_returns_differs() -> None:
    lookups = Lookups(Pseudonyms())
    out = lookups.evolution(_differs_results().evolution, labelled=False)
    dump = json.dumps(out.model_dump(exclude={"values"}))
    assert LABEL not in dump
    # numbers travel as slots
    assert out.differs and not any(has_model_number(SLOT.sub(" ", x)) for x in out.differs)
    joined = "\n".join(out.differs)
    assert "{e1:evolution.departure.8q_gain}" in joined
    assert "{e1:evolution.tier.7p_gain}" in joined
    assert "{e1:evolution.prevalence.3q_gain}" in joined
    assert "13q loss" in joined  # a match with no path entry is named, without a slot
    assert "e1:evolution.tier.13q_loss" not in lookups.values
    assert lookups.values["e1:evolution.departure.8q_gain"].display == (
        "after in 82% (69-90%, n = 50)"
    )
    assert lookups.values["e1:evolution.departure.8q_gain"].validated is True
    assert lookups.values["e1:evolution.departure.17p_loss"].validated is False
    assert lookups.values["e1:evolution.prevalence.3q_gain"].descriptive is False
    assert out.differs[0].startswith("How this tumour differs from doubled TCGA STAD (n = {e1:")
    # the source line (paths version) follows the heading, its digits as slots
    assert out.differs[1].startswith("Compared with Onca's reading of TCGA (paths version {e1:")
    assert out.differs[1] == (
        "Compared with Onca's reading of TCGA (paths version {e1:evolution.differs.source.1})."
    )
    assert lookups.values["e1:evolution.differs.source.1"].display == "1"
    assert GAIN_TIMING_CAVEAT not in joined
    # placed but saved before departures: "not available", not an empty list
    assert Lookups(Pseudonyms()).evolution(with_reading().evolution, labelled=True).differs == [
        DIFFERS_UNAVAILABLE
    ]
    unplaced = placed(status="labels_only", message="Cancer-type path not available.")
    assert Lookups(Pseudonyms()).evolution(unplaced, labelled=True).differs == []


def _ask_differs(tmp_path: Path, *texts: str, lookup: bool = False):
    answer = text_response(answer_json(*(claim(t, ["r1"]) for t in texts)))
    script = [answer]
    if lookup:
        script.insert(0, tool_response([ToolCall(id="t1", name="evolution_path", input={})]))
    fake = FakeModel(script)
    s = ChatSession(_differs_results(), EgressGate(fake, AuditLog(tmp_path / "audit")))
    return s.ask("How does it differ from its type?")


def test_caveat_fires_for_gain_departure_not_for_prevalence_or_loss(tmp_path: Path) -> None:
    dep = _ask_differs(tmp_path / "d", "8q ({evolution.departure.8q_gain}).")
    assert dep.closing.count(GAIN_TIMING_CAVEAT) == 1
    tier = _ask_differs(tmp_path / "t", "7p ({evolution.tier.7p_gain}).")
    assert tier.closing.count(GAIN_TIMING_CAVEAT) == 1
    # 3q is a timed gain in this tumour, but its prevalence is not a timing value
    prev = _ask_differs(tmp_path / "p", "3q gain ({evolution.prevalence.3q_gain}).")
    assert not prev.removed and RESEARCH_LINE in prev.closing
    assert GAIN_TIMING_CAVEAT not in prev.closing
    loss = _ask_differs(tmp_path / "l", "17p ({evolution.departure.17p_loss}).")
    assert not loss.removed and GAIN_TIMING_CAVEAT not in loss.closing
    once = _ask_differs(
        tmp_path / "o",
        "8q ({evolution.departure.8q_gain}) and 8q is {evolution.label.8q_gain}.",
        "7p ({evolution.tier.7p_gain}).",
    )
    assert once.closing.count(GAIN_TIMING_CAVEAT) == 1
    looked = _ask_differs(tmp_path / "e", "8q ({e1:evolution.departure.8q_gain}).", lookup=True)
    assert not looked.removed and looked.closing.count(GAIN_TIMING_CAVEAT) == 1


def test_system_prompt_differs_paragraph() -> None:
    assert "departure, tier and prevalence slots" in CHAT_SYSTEM
    lowered = CHAT_SYSTEM.lower()
    assert "right" not in lowered and "left" not in lowered
