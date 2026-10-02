"""Live check that structured output and strict tools work together (costs a few cents)."""

import pytest
from pydantic import BaseModel

from onca.agent.model import AnthropicAdapter, ModelRequest, ToolSpec, strict_json_schema

pytestmark = pytest.mark.llm


class Answer(BaseModel):
    word: str


def test_structured_output_with_tools_live() -> None:
    tool = ToolSpec(
        name="noop",
        description="Never needed for this question.",
        input_schema={
            "type": "object",
            "properties": {"x": {"type": "string"}},
            "required": ["x"],
            "additionalProperties": False,
        },
    )
    r = AnthropicAdapter().complete(
        ModelRequest(
            model="claude-opus-5-5",
            system="Answer in one word.",
            messages=[{"role": "user", "content": "What colour is a clear daytime sky?"}],
            tools=[tool],
            output_schema=strict_json_schema(Answer),
            effort="low",
            max_tokens=2000,
        )
    )
    assert r.stop_reason == "end_turn", r
    assert Answer.model_validate_json(r.text).word
