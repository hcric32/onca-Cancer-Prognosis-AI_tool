from collections.abc import Mapping

import pytest

from onca.errors import InsufficientDataError, ToolError
from onca.models import InputField, TumourProfile
from onca.tools.base import (
    MISSING_FIELD_REMEDIES,
    Param,
    ToolOutput,
    ToolStatus,
    describe_missing,
    execute_tool,
)
from tests.helpers import make_profile

PROFILE = make_profile([("1", 1, 1000, 2.0, None, None)])


class FakeTool:
    name = "fake"
    title = "Fake tool"
    version = "1.0.0"
    citation = "none"

    def __init__(self, requires: frozenset[InputField], behaviour: str = "ok") -> None:
        self.requires = requires
        self.behaviour = behaviour

    def run(self, profile: TumourProfile, params: Mapping[str, Param]) -> ToolOutput:
        if self.behaviour == "insufficient":
            raise InsufficientDataError("too few events")
        if self.behaviour == "tool_error":
            raise ToolError("R crashed")
        if self.behaviour == "bug":
            raise ZeroDivisionError("division by zero")
        if self.behaviour == "empty_insufficient":
            raise InsufficientDataError()
        if self.behaviour == "empty_tool_error":
            raise ToolError()
        if self.behaviour == "empty_bug":
            raise RuntimeError()
        return ToolOutput(data={"x": 1, "p": params.get("p")}, summary="Fine.")


def test_ok_result_has_provenance() -> None:
    r = execute_tool(FakeTool(frozenset({InputField.ABSOLUTE_CN})), PROFILE, {"p": 3})
    assert r.status is ToolStatus.OK
    assert r.data == {"x": 1, "p": 3}
    assert r.result_id.startswith("fake:" + PROFILE.input_sha256[:12] + ":1.0.0:")
    assert r.provenance.params == {"p": 3}
    assert r.provenance.tool_version == "1.0.0"
    assert r.provenance.citation == "none"


def test_result_id_depends_on_tool_input_version_and_params() -> None:
    tool = FakeTool(frozenset({InputField.ABSOLUTE_CN}))
    base = execute_tool(tool, PROFILE, {"p": 3, "q": "a"}).result_id
    # Stable, and independent of parameter order.
    assert execute_tool(tool, PROFILE, {"q": "a", "p": 3}).result_id == base
    assert execute_tool(tool, PROFILE, {"p": 4, "q": "a"}).result_id != base
    other_input = PROFILE.model_copy(update={"input_sha256": "1" * 64})
    assert execute_tool(tool, other_input, {"p": 3, "q": "a"}).result_id != base
    newer = FakeTool(frozenset({InputField.ABSOLUTE_CN}))
    newer.version = "2.0.0"
    assert execute_tool(newer, PROFILE, {"p": 3, "q": "a"}).result_id != base


@pytest.mark.parametrize(
    ("behaviour", "status", "reason"),
    [
        ("empty_insufficient", ToolStatus.SKIPPED, "InsufficientDataError"),
        ("empty_tool_error", ToolStatus.FAILED, "ToolError"),
        ("empty_bug", ToolStatus.FAILED, "Unexpected error in fake: RuntimeError"),
    ],
)
def test_empty_exception_message_uses_exception_type(
    behaviour: str, status: ToolStatus, reason: str
) -> None:
    r = execute_tool(FakeTool(frozenset({InputField.ABSOLUTE_CN}), behaviour), PROFILE)
    assert (r.status, r.reason) == (status, reason)


def test_missing_inputs_skip_with_remedy() -> None:
    r = execute_tool(FakeTool(frozenset({InputField.ALLELE_SPECIFIC_CN})), PROFILE)
    assert r.status is ToolStatus.SKIPPED
    assert r.reason is not None and "allele-specific" in r.reason


def test_insufficient_data_is_skipped_not_failed() -> None:
    r = execute_tool(FakeTool(frozenset({InputField.ABSOLUTE_CN}), "insufficient"), PROFILE)
    assert r.status is ToolStatus.SKIPPED
    assert r.reason == "too few events"


def test_tool_error_is_failed_with_reason() -> None:
    r = execute_tool(FakeTool(frozenset({InputField.ABSOLUTE_CN}), "tool_error"), PROFILE)
    assert (r.status, r.reason) == (ToolStatus.FAILED, "R crashed")


def test_unexpected_exception_never_escapes() -> None:
    r = execute_tool(FakeTool(frozenset({InputField.ABSOLUTE_CN}), "bug"), PROFILE)
    assert r.status is ToolStatus.FAILED
    assert r.reason is not None and "ZeroDivisionError" in r.reason


def test_missing_field_remedies_complete() -> None:
    """Every InputField member must have a non-empty remedy.

    Guards against KeyError in execute_tool when processing missing fields.
    If InputField gains a new member without a remedy, this test will fail.
    """
    assert set(MISSING_FIELD_REMEDIES) == set(InputField)
    for field, remedy in MISSING_FIELD_REMEDIES.items():
        assert isinstance(remedy, str) and len(remedy) > 0, (
            f"Remedy for {field} must be a non-empty string"
        )


def test_describe_missing_one_field() -> None:
    result = describe_missing([InputField.ABSOLUTE_CN])
    assert result == MISSING_FIELD_REMEDIES[InputField.ABSOLUTE_CN]


def test_describe_missing_two_fields() -> None:
    result = describe_missing([InputField.ABSOLUTE_CN, InputField.PURITY])
    expected = (
        f"{MISSING_FIELD_REMEDIES[InputField.ABSOLUTE_CN]}; "
        f"and {MISSING_FIELD_REMEDIES[InputField.PURITY]}"
    )
    assert result == expected


def test_describe_missing_three_fields() -> None:
    result = describe_missing(
        [InputField.ABSOLUTE_CN, InputField.ALLELE_SPECIFIC_CN, InputField.PURITY]
    )
    expected = (
        f"{MISSING_FIELD_REMEDIES[InputField.ABSOLUTE_CN]}; "
        f"{MISSING_FIELD_REMEDIES[InputField.ALLELE_SPECIFIC_CN]}; "
        f"and {MISSING_FIELD_REMEDIES[InputField.PURITY]}"
    )
    assert result == expected


def test_describe_missing_empty_raises() -> None:
    with pytest.raises(ValueError):
        describe_missing([])
