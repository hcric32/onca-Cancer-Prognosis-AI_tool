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
from onca.evolution.display import NOT_RUN_TEXT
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
        "'what comes next' is exploratory; never give treatment advice." in CHAT_SYSTEM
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
    assert "exploratory" in turn.claims[0].text or any("exploratory" in n for n in turn.notes)


def test_tool_not_offered_before_the_stage(tmp_path: Path) -> None:
    fake = FakeModel([text_response(answer_json())])
    old = AnalysisResults.model_validate(json.loads(OLD_RESULTS.read_text(encoding="utf-8")))
    ChatSession(old, EgressGate(fake, AuditLog(tmp_path / "audit"))).ask("hi")
    assert "evolution_path" not in {t.name for t in fake.requests[0].tools}
