import json
import time
from collections.abc import Callable, Mapping
from pathlib import Path

import pytest

from onca.agent import chat as chat_mod
from onca.agent.audit import AuditLog
from onca.agent.chat import MAX_TOOL_CALLS_PER_TURN, ChatSession, derive_profile
from onca.agent.egress import EgressBlocked, EgressGate
from onca.agent.model import FakeModel, ModelResponse, ToolCall, text_response, tool_response
from onca.models import TumourProfile
from onca.tools.base import Param, Tool, ToolOutput
from onca.tools.registry import default_tools
from tests.agent.support import answer_json, claim, make_results, small_store
from tests.helpers import busy_profile
from tests.test_cin_signatures import FakeBackend


def tools() -> list[Tool]:
    return default_tools(FakeBackend())


def session(
    tmp_path: Path,
    responses: list[ModelResponse],
    *,
    profile: bool = True,
    tools_factory: Callable[[], list[Tool]] = tools,
    token_budget: int = 400_000,
) -> tuple[ChatSession, FakeModel]:
    fake = FakeModel(responses)
    gate = EgressGate(fake, AuditLog(tmp_path / "audit"))
    s = ChatSession(
        make_results(label="CANARY-CHAT-1"),
        gate,
        profile=busy_profile() if profile else None,
        reference=small_store(),
        tools_factory=tools_factory,
        token_budget=token_budget,
    )
    return s, fake


def test_answer_is_grounded_and_rendered(tmp_path: Path) -> None:
    s, fake = session(
        tmp_path, [text_response(answer_json(claim("Ploidy is {ploidy.ploidy}.", ["r1"])))]
    )
    turn = s.ask("What is the ploidy?")
    assert [c.text for c in turn.claims] == ["Ploidy is 2.67."]
    request = fake.requests[0]
    assert request.effort == "medium"
    assert {t.name for t in request.tools} == {"rerun_analysis", "compare_reference"}
    assert "CANARY-CHAT-1" not in json.dumps(request.model_dump(mode="json"))


def test_blocked_user_text_sends_nothing(tmp_path: Path) -> None:
    s, fake = session(tmp_path, [])
    with pytest.raises(EgressBlocked):
        s.ask("Compare with CANARY-CHAT-1 please")
    assert fake.requests == []


def test_rerun_on_one_chromosome_skips_cin_and_is_exploratory(tmp_path: Path) -> None:
    call = ToolCall(
        id="t1", name="rerun_analysis", input={"chromosomes": ["8"], "ploidy": None, "tools": None}
    )
    final = text_response(
        answer_json(claim("On chromosome 8 ploidy is {x1:ploidy.ploidy}.", ["x1:ploidy.ploidy"]))
    )
    s, fake = session(tmp_path, [tool_response([call]), final])
    turn = s.ask("Re-run on chromosome 8 only")
    tool_msg = fake.requests[1].messages[-1]["content"][0]
    payload = json.loads(tool_msg["content"])
    assert payload["exploratory"] is True
    assert "CIN signatures were not re-run" in payload["note"]
    assert not any(k.startswith("x1:cin_signatures") for k in s.values)
    assert turn.claims[0].text.startswith("On chromosome 8 ploidy is ")
    assert any("exploratory" in n for n in turn.notes)


def test_invalid_rerun_args_are_rejected_before_running(tmp_path: Path) -> None:
    call = ToolCall(
        id="t1",
        name="rerun_analysis",
        input={"chromosomes": ["chr8"], "ploidy": 20.0, "tools": None},
    )
    s, fake = session(tmp_path, [tool_response([call]), text_response(answer_json())])
    s.ask("try")
    result = fake.requests[1].messages[-1]["content"][0]
    assert result["is_error"] is True and "Invalid arguments" in result["content"]
    assert not any(k.startswith("x1:") for k in s.values)


def test_without_input_rerun_tool_is_not_offered(tmp_path: Path) -> None:
    s, fake = session(tmp_path, [text_response(answer_json())], profile=False)
    s.ask("hi")
    assert {t.name for t in fake.requests[0].tools} == {"compare_reference"}
    assert s.can_rerun is False


def test_compare_reference_adds_percentile_values(tmp_path: Path) -> None:
    call = ToolCall(id="t1", name="compare_reference", input={"cancer_type": "OV"})
    final = text_response(
        answer_json(claim("Versus ovarian: {percentile:OV:ploidy.ploidy}.", ["r1"]))
    )
    s, _ = session(tmp_path, [tool_response([call]), final])
    turn = s.ask("Compare with OV")
    assert "percentile:OV:ploidy.ploidy" in s.values
    assert "percentile of OV" in turn.claims[0].text


def test_tool_call_limit_per_turn(tmp_path: Path) -> None:
    calls = [
        ToolCall(id=f"t{i}", name="compare_reference", input={"cancer_type": "OV"})
        for i in range(MAX_TOOL_CALLS_PER_TURN + 1)
    ]
    s, fake = session(tmp_path, [tool_response(calls), text_response(answer_json())])
    turn = s.ask("go")
    results = fake.requests[1].messages[-1]["content"]
    assert sum(1 for r in results if r.get("is_error")) == 1
    assert any("Limit reached" in n for n in turn.notes)


def test_token_budget_stops_before_calling(tmp_path: Path) -> None:
    first = text_response(answer_json(), input_tokens=100, output_tokens=10)
    s, fake = session(tmp_path, [first], token_budget=50)
    s.ask("one")
    turn = s.ask("two")
    assert len(fake.requests) == 1
    assert any("token budget" in n for n in turn.notes)


def test_refusal_gives_a_note(tmp_path: Path) -> None:
    s, _ = session(tmp_path, [text_response("", stop_reason="refusal")])
    assert any("declined" in n for n in s.ask("q").notes)


def test_history_is_append_only(tmp_path: Path) -> None:
    s, fake = session(tmp_path, [text_response(answer_json()), text_response(answer_json())])
    s.ask("one")
    s.ask("two")
    first, second = fake.requests
    assert second.messages[: len(first.messages)] == first.messages
    assert first.system == second.system


class SlowTool:
    name = "ploidy"
    title = "Slow"
    version = "1"
    citation = "-"
    requires: frozenset = frozenset()  # type: ignore[type-arg]

    def run(self, profile: TumourProfile, params: Mapping[str, Param]) -> ToolOutput:
        time.sleep(2)
        return ToolOutput(data={}, summary="slow")


def test_rerun_timeout_is_reported(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(chat_mod, "RERUN_TIMEOUT_S", 0.1)
    call = ToolCall(
        id="t1", name="rerun_analysis", input={"chromosomes": ["1"], "ploidy": None, "tools": None}
    )
    s, fake = session(
        tmp_path,
        [tool_response([call]), text_response(answer_json())],
        tools_factory=lambda: [SlowTool()],
    )
    s.ask("go")
    result = fake.requests[1].messages[-1]["content"][0]
    assert result["is_error"] is True and "took too long" in result["content"]


def test_derive_profile_filters_and_tags() -> None:
    p = busy_profile()
    d = derive_profile(p, ["8"], 2.0)
    assert {s.chromosome for s in d.segments} == {"8"}
    assert d.ploidy == 2.0
    assert d.input_sha256.startswith(p.input_sha256 + ":")


def test_system_prompt_has_formatting_rules(tmp_path: Path) -> None:
    s, _ = session(tmp_path, [])
    assert "Formatting rules that Onca checks mechanically" in s.system
    assert "single line of plain ASCII English" in s.system
    assert "Avoid treatment, sensitivity, response or resistance wording." in s.system


def test_rerun_real_result_ids_never_leave(tmp_path: Path) -> None:
    call = ToolCall(
        id="t1",
        name="rerun_analysis",
        input={"chromosomes": ["8"], "ploidy": None, "tools": None},
    )
    s, fake = session(
        tmp_path,
        [tool_response([call]), text_response(answer_json()), text_response(answer_json())],
    )
    s.ask("Re-run on chromosome 8 only")
    real = {r.result_id for r in s.results.tool_results.values()}
    derived = derive_profile(busy_profile(), ["8"], None)
    rerun = chat_mod.run_analysis(derived, tools(), cancer_type=s.results.cancer_type)
    real |= {r.result_id for r in rerun.tool_results.values()}
    s.ask("And anything else?")
    for request in fake.requests:
        blob = json.dumps(request.model_dump(mode="json"))
        assert not any(rid in blob for rid in real)
    assert len(fake.requests) == 3


def test_malformed_tool_args_become_error_results(tmp_path: Path) -> None:
    calls = [
        ToolCall(id="t1", name="rerun_analysis", input={"bogus": 1}),
        ToolCall(id="t2", name="compare_reference", input={"cancer_type": 5}),
        ToolCall(id="t3", name="compare_reference", input={"cancer_type": "ZZZ"}),
        ToolCall(id="t4", name="nope", input={}),
    ]
    s, fake = session(tmp_path, [tool_response(calls), text_response(answer_json())])
    s.ask("go")
    results = fake.requests[1].messages[-1]["content"]
    assert all(r["is_error"] is True for r in results)
