"""The model adapter: the single place Onca talks to a language model (M1b spec §3).

Only this module imports ``anthropic``. Only ``onca.agent.egress`` may call an adapter.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from typing import Any, Literal, Protocol

import anthropic
from pydantic import BaseModel, Field, ValidationError

MAX_RETRIES = 2  # by the SDK, after no answer or a server error; the audit page says so
FALLBACK_BETA = "server-side-fallback-2026-07-01"
Effort = Literal["low", "medium", "high"]
KEY_REJECTED = (
    "The model service rejected the credentials (API key or login). "
    "Check them with `ant auth status`."
)
ErrorKind = Literal["auth", "rate_limit", "server", "network", "bad_request"]
NO_CREDENTIALS = (
    "No Anthropic credentials were found. Set ANTHROPIC_API_KEY or run `ant auth login`, "
    "then try again. Nothing was sent."
)


class ToolSpec(BaseModel):
    name: str
    description: str
    input_schema: dict[str, Any]


class ModelRequest(BaseModel):
    model: str
    system: str
    messages: list[dict[str, Any]]
    tools: list[ToolSpec] = Field(default_factory=list)
    output_schema: dict[str, Any] | None = None
    effort: Effort = "medium"
    max_tokens: int = 16000


class ToolCall(BaseModel):
    id: str
    name: str
    input: dict[str, Any]


class ModelResponse(BaseModel):
    text: str
    tool_calls: list[ToolCall] = Field(default_factory=list)
    stop_reason: str
    model: str
    request_id: str | None = None
    input_tokens: int = 0
    cached_tokens: int = 0  # the part of input_tokens read from the cache
    output_tokens: int = 0
    assistant_content: list[dict[str, Any]] = Field(default_factory=list)


class ModelError(Exception):
    """The model service could not be used. The message is written for the user."""

    def __init__(self, kind: ErrorKind, message: str) -> None:
        super().__init__(message)
        self.kind: ErrorKind = kind


class ModelAdapter(Protocol):
    def complete(self, request: ModelRequest) -> ModelResponse: ...


_UNSUPPORTED_SCHEMA_KEYS = frozenset(
    {
        "minLength",
        "maxLength",
        "minimum",
        "maximum",
        "exclusiveMinimum",
        "exclusiveMaximum",
        "multipleOf",
        "minItems",
        "maxItems",
        "uniqueItems",
        "default",
        "title",
    }
)
_NAME_MAPS = frozenset({"properties", "$defs"})


def strict_json_schema(model: type[BaseModel]) -> dict[str, Any]:
    """The model's JSON schema as structured outputs accept it: every object closed
    (``additionalProperties: false``) and unsupported constraints removed. Pydantic
    re-checks the removed constraints when the response is parsed. Free-form
    ``dict[str, X]`` objects are closed too (Onca's schemas have none)."""
    result = _strict(model.model_json_schema(), names=False)
    assert isinstance(result, dict)
    return result


def _strict(node: Any, *, names: bool) -> Any:
    if isinstance(node, dict):
        if names:  # keys are property or definition names, never keywords
            return {k: _strict(v, names=False) for k, v in node.items()}
        out = {
            k: _strict(v, names=k in _NAME_MAPS)
            for k, v in node.items()
            if k not in _UNSUPPORTED_SCHEMA_KEYS
        }
        if out.get("type") == "object":
            out["additionalProperties"] = False
        return out
    if isinstance(node, list):
        return [_strict(v, names=False) for v in node]
    return node


def request_kwargs(request: ModelRequest) -> dict[str, Any]:
    output_config: dict[str, Any] = {"effort": request.effort}
    if request.output_schema is not None:
        output_config["format"] = {"type": "json_schema", "schema": request.output_schema}
    kwargs: dict[str, Any] = {
        "model": request.model,
        "max_tokens": request.max_tokens,
        "system": [
            {"type": "text", "text": request.system, "cache_control": {"type": "ephemeral"}}
        ],
        "messages": request.messages,
        "output_config": output_config,
        "betas": [FALLBACK_BETA],
        "fallbacks": "default",
    }
    if request.tools:
        kwargs["tools"] = [
            {
                "name": t.name,
                "description": t.description,
                "input_schema": t.input_schema,
                "strict": True,
            }
            for t in request.tools
        ]
    return kwargs


def parse_message(message: Any) -> ModelResponse:
    content = list(message.content)
    usage = message.usage
    read = int(getattr(usage, "cache_read_input_tokens", 0) or 0)
    written = int(getattr(usage, "cache_creation_input_tokens", 0) or 0)
    return ModelResponse(
        text="".join(b.text for b in content if b.type == "text"),
        tool_calls=[
            ToolCall(id=b.id, name=b.name, input=dict(b.input))
            for b in content
            if b.type == "tool_use"
        ],
        stop_reason=str(message.stop_reason),
        model=str(message.model),
        request_id=getattr(message, "_request_id", None),
        input_tokens=int(usage.input_tokens or 0) + read + written,
        cached_tokens=read,
        output_tokens=int(usage.output_tokens or 0),
        # Sent back on later turns, so exactly as received: the API's field names (a fallback
        # block's `from` is `from_` in Python) and only the fields that were present.
        assistant_content=[
            b.model_dump(mode="json", by_alias=True, exclude_unset=True) for b in content
        ],
    )


class AnthropicAdapter:
    """Calls the Claude API. Construct the client lazily so tests never need credentials."""

    def __init__(self, client: Any | None = None, timeout_s: float = 300.0) -> None:
        self._client = client
        self._timeout_s = timeout_s

    def _get_client(self) -> Any:
        if self._client is None:
            self._client = anthropic.Anthropic(timeout=self._timeout_s, max_retries=MAX_RETRIES)
        return self._client

    def complete(self, request: ModelRequest) -> ModelResponse:
        try:
            message = self._get_client().beta.messages.create(**request_kwargs(request))
            return parse_message(message)
        except (anthropic.AuthenticationError, anthropic.PermissionDeniedError) as exc:
            raise ModelError("auth", KEY_REJECTED) from exc
        except anthropic.CredentialsError as exc:
            raise ModelError("auth", NO_CREDENTIALS) from exc
        except anthropic.RateLimitError as exc:
            raise ModelError(
                "rate_limit", "The model service is busy (rate limited). Try again in a minute."
            ) from exc
        except anthropic.APIStatusError as exc:
            if exc.status_code >= 500:
                raise ModelError(
                    "server",
                    f"The model service returned an error ({exc.status_code}). Try again later.",
                ) from exc
            raise ModelError(
                "bad_request",
                f"The model service rejected the request ({exc.status_code}): {exc.message}",
            ) from exc
        except anthropic.APIConnectionError as exc:
            raise ModelError(
                "network", "Could not reach the model service. Check your internet connection."
            ) from exc
        except TypeError as exc:
            # The SDK raises a bare TypeError when no credentials exist at all.
            if "authentication" in str(exc):
                raise ModelError("auth", NO_CREDENTIALS) from exc
            raise
        except anthropic.AnthropicError as exc:
            raise ModelError(
                "server",
                f"The model service could not be used ({type(exc).__name__}). Try again later.",
            ) from exc
        except (AttributeError, ValueError, ValidationError) as exc:
            raise ModelError(
                "server", "The model service returned a response Onca could not read."
            ) from exc


Scripted = ModelResponse | Callable[["ModelRequest"], ModelResponse]


class FakeModel:
    """Scripted adapter for tests: returns the responses in order and records each request."""

    def __init__(self, responses: Sequence[Scripted]) -> None:
        self._responses = list(responses)
        self.requests: list[ModelRequest] = []

    def complete(self, request: ModelRequest) -> ModelResponse:
        self.requests.append(request.model_copy(deep=True))
        if not self._responses:
            raise AssertionError("FakeModel has no scripted response left")
        nxt = self._responses.pop(0)
        return nxt if isinstance(nxt, ModelResponse) else nxt(request)


def text_response(
    text: str, *, stop_reason: str = "end_turn", input_tokens: int = 0, output_tokens: int = 0
) -> ModelResponse:
    return ModelResponse(
        text=text,
        stop_reason=stop_reason,
        model="fake",
        input_tokens=input_tokens,
        output_tokens=output_tokens,
        assistant_content=[{"type": "text", "text": text}],
    )


def tool_response(calls: list[ToolCall]) -> ModelResponse:
    return ModelResponse(
        text="",
        tool_calls=calls,
        stop_reason="tool_use",
        model="fake",
        assistant_content=[
            {"type": "tool_use", "id": c.id, "name": c.name, "input": c.input} for c in calls
        ],
    )
