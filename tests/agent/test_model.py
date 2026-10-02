from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import anthropic
import httpx2
import pytest
from pydantic import BaseModel, Field

from onca.agent.model import (
    FALLBACK_BETA,
    AnthropicAdapter,
    FakeModel,
    ModelError,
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


def test_request_without_tools_or_schema_is_minimal() -> None:
    kw = request_kwargs(ModelRequest(model="m", system="s", messages=[]))
    assert "tools" not in kw
    assert kw["output_config"] == {"effort": "medium"}


def test_adapter_passes_beta_fallback_and_output_config() -> None:
    client = FakeClient()
    AnthropicAdapter(client=client).complete(
        ModelRequest(
            model="m",
            system="s",
            messages=[],
            output_schema={"type": "object"},
            effort="low",
        )
    )
    kw = client.beta.messages.kwargs
    assert kw["betas"] == [FALLBACK_BETA]
    assert kw["fallbacks"] == "default"
    assert kw["output_config"]["effort"] == "low"
    assert kw["output_config"]["format"]["schema"] == {"type": "object"}


SECRET = "SECRET-PROMPT-CONTENT"


class RaisingClient:
    def __init__(self, exc: BaseException) -> None:
        self.beta = type("B", (), {})()
        self.beta.messages = type("M", (), {"create": self._raise})()
        self._exc = exc

    def _raise(self, **_: Any) -> Message:
        raise self._exc


def _status_error(cls: type[anthropic.APIStatusError], status: int) -> anthropic.APIStatusError:
    request = httpx2.Request("POST", "https://api.anthropic.com/v1/messages")
    response = httpx2.Response(status, request=request)
    return cls("service said no", response=response, body=None)


def _complete(exc: BaseException) -> ModelError:
    req = ModelRequest(model="m", system=SECRET, messages=[{"role": "user", "content": SECRET}])
    with pytest.raises(ModelError) as info:
        AnthropicAdapter(client=RaisingClient(exc)).complete(req)
    assert SECRET not in str(info.value)
    return info.value


def test_error_mapping() -> None:
    request = httpx2.Request("POST", "https://api.anthropic.com/v1/messages")
    auth = _complete(_status_error(anthropic.AuthenticationError, 401))
    assert auth.kind == "auth" and "Nothing was sent" not in str(auth)
    assert "rejected the credentials" in str(auth)
    assert _complete(_status_error(anthropic.PermissionDeniedError, 403)).kind == "auth"
    assert _complete(_status_error(anthropic.RateLimitError, 429)).kind == "rate_limit"
    bad = _complete(_status_error(anthropic.BadRequestError, 400))
    assert bad.kind == "bad_request" and "Try again" not in str(bad)
    other4xx = _complete(_status_error(anthropic.NotFoundError, 404))
    assert other4xx.kind == "bad_request" and "Try again" not in str(other4xx)
    assert _complete(_status_error(anthropic.InternalServerError, 500)).kind == "server"
    assert _complete(anthropic.APIConnectionError(request=request)).kind == "network"
    assert _complete(anthropic.APITimeoutError(request=request)).kind == "network"
    generic = _complete(anthropic.AnthropicError("boom"))
    assert generic.kind == "server" and "AnthropicError" in str(generic)
    assert _complete(anthropic.CredentialsError("none")).kind == "auth"


def test_unrelated_type_error_is_not_swallowed() -> None:
    req = ModelRequest(model="m", system="s", messages=[])
    with pytest.raises(TypeError):
        AnthropicAdapter(client=RaisingClient(TypeError("bad arg"))).complete(req)


def test_unreadable_response_is_a_model_error() -> None:
    class Bad:
        beta = type(
            "B", (), {"messages": type("M", (), {"create": lambda self, **k: object()})()}
        )()

    req = ModelRequest(model="m", system="s", messages=[])
    with pytest.raises(ModelError) as info:
        AnthropicAdapter(client=Bad()).complete(req)
    assert info.value.kind == "server"


def test_no_credentials_gives_auth_error(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    for var in ("ANTHROPIC_API_KEY", "ANTHROPIC_AUTH_TOKEN", "ANTHROPIC_PROFILE"):
        monkeypatch.delenv(var, raising=False)
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setenv("XDG_CONFIG_HOME", str(tmp_path / "cfg"))
    req = ModelRequest(model="m", system="s", messages=[])
    with pytest.raises(ModelError) as info:
        AnthropicAdapter().complete(req)
    assert info.value.kind == "auth" and "Nothing was sent" in str(info.value)
