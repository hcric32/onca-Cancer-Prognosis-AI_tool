"""The evolution path in the chat summary, lookup and system prompt."""

from __future__ import annotations

import json
from pathlib import Path

from onca.agent.audit import AuditLog
from onca.agent.chat import CHAT_SYSTEM, ChatSession
from onca.agent.egress import EgressGate
from onca.agent.lookups import Lookups
from onca.agent.model import FakeModel, ToolCall, text_response, tool_response
from onca.agent.pseudonyms import Pseudonyms
from onca.agent.summaries import build_summary
from onca.evolution.display import (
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
    assert "evolution.next.9p_loh" in summary.not_validated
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
    out = lookups.evolution(reading)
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
    out = Lookups(Pseudonyms()).evolution(None)
    assert out.message == NOT_RUN_TEXT and out.events == []


def test_system_prompt_line() -> None:
    assert (
        "When you discuss the evolution path, say which labels are not validated and that "
        "'what comes next' is exploratory: it is how common each after-doubling event is among "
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
