"""A claim removed for a number the model wrote itself is written again once, and checked again."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from onca.agent.audit import AuditLog
from onca.agent.chat import CHAT_SYSTEM, REWRITE, REWRITE_NOT_LOGGED, ChatSession
from onca.agent.egress import EgressGate
from onca.agent.grounding import NUMBER_WORDS
from onca.agent.model import (
    FakeModel,
    ModelError,
    ModelRequest,
    ModelResponse,
    ToolCall,
    text_response,
    tool_response,
)
from tests.agent.support import answer_json, claim, make_results
from tests.agent.test_compare_chat import _comparison, _session

GOOD = claim("Ploidy is {ploidy.ploidy}.", ["r1"])
BAD = claim("Two genes tie, at ploidy {ploidy.ploidy}.", ["r1"])
FIXED = claim("Both genes tie, at ploidy {ploidy.ploidy}.", ["r1"])


def _chat(
    tmp_path: Path, *responses: object, budget: int = 400_000
) -> tuple[ChatSession, FakeModel]:
    fake = FakeModel(list(responses))  # type: ignore[arg-type]
    gate = EgressGate(fake, AuditLog(tmp_path / "audit"))
    return ChatSession(make_results(), gate, token_budget=budget), fake


def _said(*claims: dict[str, object]) -> ModelResponse:
    return text_response(answer_json(*claims), input_tokens=100, output_tokens=10)


def test_a_claim_cut_for_a_number_is_written_again_in_its_place(tmp_path: Path) -> None:
    s, fake = _chat(tmp_path, _said(BAD, GOOD), _said(FIXED))
    turn = s.ask("Which gene has the most copies?")
    assert [c.text.split(",")[0] for c in turn.claims] == ["Both genes tie", "Ploidy is 2.67."[:15]]
    assert turn.removed == [] and len(turn.audit_ids) == 2
    asked = fake.requests[1].messages[-1]
    assert asked["role"] == "user" and asked["content"].startswith(REWRITE)
    assert "Two genes tie" in asked["content"] and "Ploidy is" not in asked["content"]
    assert fake.requests[1].system == fake.requests[0].system  # so the cached text is reused
    assert [m["role"] for m in s.messages] == ["user", "assistant"] * 2


def test_it_is_asked_once_and_the_rule_stays_as_strict(tmp_path: Path) -> None:
    s, fake = _chat(tmp_path, _said(BAD, GOOD), _said(BAD))
    turn = s.ask("Which?")
    assert len(fake.requests) == 2 and len(turn.claims) == 1
    assert [r.reason for r in turn.removed] == [NUMBER_WORDS]


def test_other_reasons_are_not_written_again(tmp_path: Path) -> None:
    s, fake = _chat(tmp_path, _said(claim("The prognosis is poor.", ["r1"]), GOOD))
    assert len(s.ask("Which?").claims) == 1 and len(fake.requests) == 1


def _fails(_: ModelRequest) -> ModelResponse:
    raise ModelError("server", "down")


@pytest.mark.parametrize(
    "second",
    [
        _fails,
        text_response("not json"),
        text_response("", stop_reason="refusal"),
        _said(FIXED, FIXED),
        _said(claim(" ", ["r1"])),
        tool_response([ToolCall(id="t", name="evidence", input={"finding": "wgd"})]),
    ],
)
def test_a_failed_rewrite_leaves_the_answer_and_history_as_they_were(
    tmp_path: Path, second: object
) -> None:
    s, fake = _chat(tmp_path, _said(BAD, GOOD), second, _said(GOOD))
    turn = s.ask("Which?")
    assert [c.text for c in turn.claims] == ["Ploidy is 2.67."] and len(turn.removed) == 1
    assert len(s.messages) == 2
    assert len(s.ask("And now?").claims) == 1  # the chat goes on
    assert not any(str(m["content"]).startswith(REWRITE) for m in fake.requests[2].messages)


def test_a_rewrite_declined_at_preview_keeps_the_answer(tmp_path: Path) -> None:
    answers = iter([True, False])
    fake = FakeModel([_said(BAD, GOOD)])
    gate = EgressGate(fake, AuditLog(tmp_path / "audit"), confirm=lambda _: next(answers))
    turn = ChatSession(make_results(), gate).ask("Which?")
    assert len(turn.claims) == 1 and len(fake.requests) == 1


def test_an_audit_log_that_fails_during_the_rewrite_keeps_the_answer(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    s, _ = _chat(tmp_path, _said(BAD, GOOD))
    send, sent = s.gate.send, []

    def once(*args: object) -> object:
        if sent:
            raise OSError("disk full")
        sent.append(1)
        return send(*args)  # type: ignore[arg-type]

    monkeypatch.setattr(s.gate, "send", once)
    turn = s.ask("Which?")
    assert len(turn.claims) == 1 and turn.notes == [REWRITE_NOT_LOGGED]
    assert len(s.messages) == 2


def test_the_comparison_chat_writes_a_claim_again_too(tmp_path: Path) -> None:
    bad, good = (claim(f"{w} tumours were compared.", ["g:ploidy"]) for w in ("Two", "Both"))
    s, fake = _session(_comparison(tmp_path), [_said(bad), _said(good)])
    turn = s.ask("What was compared?")
    assert len(fake.requests) == 2, turn.removed
    assert not any(r.reason == NUMBER_WORDS for r in turn.removed)


def test_no_rewrite_past_the_token_budget(tmp_path: Path) -> None:
    s, fake = _chat(tmp_path, _said(BAD, GOOD), budget=50)
    assert len(s.ask("Which?").claims) == 1 and len(fake.requests) == 1


def test_text_read_from_the_cache_counts_as_a_tenth(tmp_path: Path) -> None:
    said = _said(GOOD).model_copy(update={"input_tokens": 1000, "cached_tokens": 900})
    s, _ = _chat(tmp_path, said)
    s.ask("Which?")
    assert s.tokens_used == 100 + 90 + 10
    assert s.last_tokens == (1000, 10)  # what the page shows as sent


def test_input_quality_is_left_out_unless_it_matters() -> None:
    text = " ".join(CHAT_SYSTEM.split())
    assert "Otherwise leave input quality out" in text and "unless the question is about it" in text
    assert json.dumps(REWRITE).isascii()
