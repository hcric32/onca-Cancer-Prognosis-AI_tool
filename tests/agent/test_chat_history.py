"""What a chat sends back to the model on later turns: the exact outgoing request bodies, taken
from the real adapter over a scripted transport. Nothing leaves the machine."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import anthropic
import httpx2
import pytest

from onca.agent.audit import AuditLog
from onca.agent.chat import CHAT_TOO_LONG, CUT_OFF, DECLINED, UNUSABLE, ChatSession
from onca.agent.egress import EgressGate
from onca.agent.model import AnthropicAdapter
from tests.agent.support import answer_json, claim, make_results

GOOD = {"type": "text", "text": answer_json(claim("Fine.", ["r1"]))}
THINKING = {"type": "thinking", "thinking": "", "signature": "sig-1"}


def user(text: str) -> dict[str, Any]:
    return {"role": "user", "content": text}


def assistant(*content: dict[str, Any]) -> dict[str, Any]:
    return {"role": "assistant", "content": list(content)}


def chat(
    tmp_path: Path, replies: list[tuple[str, list[dict[str, Any]]]]
) -> tuple[ChatSession, list[dict[str, Any]]]:
    """A chat whose model answers with (stop_reason, content) in order, and the request bodies."""
    bodies: list[dict[str, Any]] = []
    left = list(replies)

    def handler(request: httpx2.Request) -> httpx2.Response:
        bodies.append(json.loads(request.content))
        stop_reason, content = left.pop(0)
        return httpx2.Response(
            200,
            json={
                "id": "msg_1",
                "type": "message",
                "role": "assistant",
                "model": "claude-opus-5-5",
                "content": content,
                "stop_reason": stop_reason,
                "stop_sequence": None,
                "usage": {"input_tokens": 1, "output_tokens": 1},
            },
        )

    client = anthropic.Anthropic(
        api_key="test-key-not-real",
        base_url="http://127.0.0.1:9",
        max_retries=0,
        http_client=httpx2.Client(transport=httpx2.MockTransport(handler)),
    )
    gate = EgressGate(AnthropicAdapter(client), AuditLog(tmp_path / "audit"))
    return ChatSession(make_results(), gate), bodies


def test_an_answer_goes_back_exactly_as_it_came(tmp_path: Path) -> None:
    fallback = {
        "type": "fallback",
        "from": {"model": "claude-opus-5-5"},
        "to": {"model": "claude-opus-4-8"},
        "trigger": {"type": "refusal", "category": None},
    }
    content = [fallback, THINKING, GOOD]
    s, bodies = chat(tmp_path, [("end_turn", content), ("end_turn", [GOOD])])
    s.ask("one")
    s.ask("two")
    assert bodies[1]["messages"] == [user("one"), assistant(*content), user("two")]


CALL = {
    "type": "tool_use",
    "id": "t1",
    "name": "rerun_analysis",
    "input": {"chromosomes": ["8"], "ploidy": None, "tools": None},
}


@pytest.mark.parametrize("content", [[], [THINKING, CALL], [{"type": "text", "text": "I can"}]])
def test_a_declined_question_is_not_sent_again(
    tmp_path: Path, content: list[dict[str, Any]]
) -> None:
    s, bodies = chat(
        tmp_path, [("end_turn", [GOOD]), ("refusal", content), ("end_turn", [THINKING, GOOD])]
    )
    s.ask("one")
    turn = s.ask("two")
    assert turn.notes == [DECLINED] and turn.claims == [] and len(turn.audit_ids) == 1
    assert [c.text for c in s.ask("three").claims] == ["Fine."]
    assert bodies[2]["messages"] == [user("one"), assistant(GOOD), user("three")]


def test_a_cut_off_response_runs_no_tool_and_is_asked_once_more(tmp_path: Path) -> None:
    s, bodies = chat(tmp_path, [("max_tokens", [THINKING, CALL]), ("end_turn", [GOOD])])
    turn = s.ask("one")
    assert [c.text for c in turn.claims] == ["Fine."] and turn.notes == []
    assert turn.runs == [] and s.runs == {}
    assert bodies[1] == bodies[0]  # the cut-off response is not sent back
    assert len(turn.audit_ids) == 2 and s.tokens_used == 4  # both calls are counted


@pytest.mark.parametrize(
    ("stop_reason", "text", "requests", "note"),
    [
        ("max_tokens", '{"claims":[{"ki', 2, CUT_OFF),
        ("end_turn", "not JSON", 2, UNUSABLE),
        ("end_turn", "", 2, UNUSABLE),
        ("schema_enforcement_failed", GOOD["text"], 2, UNUSABLE),
        ("model_context_window_exceeded", GOOD["text"], 1, CHAT_TOO_LONG),  # a retry cannot help
    ],
)
def test_no_usable_answer_is_said_and_left_out_of_the_history(
    tmp_path: Path, stop_reason: str, text: str, requests: int, note: str
) -> None:
    bad = (stop_reason, [{"type": "text", "text": text}])
    s, bodies = chat(tmp_path, [*[bad] * requests, ("end_turn", [GOOD])])
    turn = s.ask("one")
    assert turn.notes == [note] and turn.claims == []
    assert len(bodies) == requests
    s.ask("two")
    assert bodies[-1]["messages"] == [user("two")]
