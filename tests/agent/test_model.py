from dataclasses import dataclass, field
from typing import Any

import pytest
from pydantic import BaseModel, Field

from onca.agent.model import (
    FALLBACK_BETA,
    AnthropicAdapter,
    FakeModel,
    ModelRequest,
    ToolCall,
    ToolSpec,
    parse_message,
    request_kwargs,
    strict_json_schema,
    text_response,
    tool_response,
)


class Inner(BaseModel):
    title: str
    n: int = Field(ge=0, le=5)


class Outer(BaseModel):
    items: list[Inner] = Field(min_length=1)
    note: str | None = None


def test_strict_schema_closes_objects_and_drops_unsupported_keys() -> None:
    schema = strict_json_schema(Outer)
    assert schema["additionalProperties"] is False
    inner = schema["$defs"]["Inner"]
    assert inner["additionalProperties"] is False
    assert "title" in inner["properties"]  # a property NAMED "title" is kept
    assert "minimum" not in inner["properties"]["n"]
    assert "maximum" not in inner["properties"]["n"]
    assert "minItems" not in schema["properties"]["items"]
    assert "title" not in schema  # the schema-level title keyword is removed


def test_request_kwargs_shape() -> None:
    req = ModelRequest(
        model="claude-opus-5-5",
        system="sys",
        messages=[{"role": "user", "content": "hi"}],
        tools=[ToolSpec(name="t", description="d", input_schema={"type": "object"})],
        output_schema={"type": "object"},
        effort="high",
    )
    kw = request_kwargs(req)
    assert kw["betas"] == [FALLBACK_BETA] and kw["fallbacks"] == "default"
    assert kw["output_config"] == {
        "effort": "high",
        "format": {"type": "json_schema", "schema": {"type": "object"}},
    }
    assert kw["system"][0]["cache_control"] == {"type": "ephemeral"}
    assert kw["tools"][0]["strict"] is True
    assert "tool_choice" not in kw


@dataclass
class Block:
    type: str
    text: str = ""
    id: str = ""
    name: str = ""
    input: dict[str, Any] = field(default_factory=dict)

    def model_dump(self, **_: Any) -> dict[str, Any]:
        if self.type == "tool_use":
            return {"type": "tool_use", "id": self.id, "name": self.name, "input": self.input}
        return {"type": self.type, "text": self.text}


@dataclass
class Usage:
    input_tokens: int = 10
    output_tokens: int = 5
    cache_read_input_tokens: int | None = 3
    cache_creation_input_tokens: int | None = None


@dataclass
class Message:
    content: list[Block]
    stop_reason: str = "end_turn"
    model: str = "claude-opus-5-5"
    usage: Usage = field(default_factory=Usage)
    _request_id: str = "req_1"


def test_parse_message_text_tools_and_usage() -> None:
    msg = Message(
        content=[
            Block("thinking"),
            Block("text", text='{"a": 1}'),
            Block("tool_use", id="tu1", name="t", input={"x": 1}),
        ],
        stop_reason="tool_use",
    )
    r = parse_message(msg)
    assert r.text == '{"a": 1}'
    assert r.tool_calls == [ToolCall(id="tu1", name="t", input={"x": 1})]
    assert r.input_tokens == 13 and r.output_tokens == 5
    assert r.request_id == "req_1"
    assert [b["type"] for b in r.assistant_content] == ["thinking", "text", "tool_use"]


class FakeMessages:
    def __init__(self) -> None:
        self.kwargs: dict[str, Any] = {}

    def create(self, **kwargs: Any) -> Message:
        self.kwargs = kwargs
        return Message(content=[Block("text", text="ok")])


class FakeBeta:
    def __init__(self) -> None:
        self.messages = FakeMessages()


class FakeClient:
    def __init__(self) -> None:
        self.beta = FakeBeta()


def test_anthropic_adapter_calls_beta_messages_create() -> None:
    client = FakeClient()
    r = AnthropicAdapter(client=client).complete(
        ModelRequest(model="m", system="s", messages=[{"role": "user", "content": "q"}])
    )
    assert r.text == "ok"
    assert client.beta.messages.kwargs["model"] == "m"


def test_fake_model_replays_and_records() -> None:
    fake = FakeModel([text_response("a"), tool_response([ToolCall(id="1", name="t", input={})])])
    req = ModelRequest(model="m", system="s", messages=[])
    assert fake.complete(req).text == "a"
    assert fake.complete(req).tool_calls[0].name == "t"
    assert len(fake.requests) == 2
    with pytest.raises(AssertionError):
        fake.complete(req)
