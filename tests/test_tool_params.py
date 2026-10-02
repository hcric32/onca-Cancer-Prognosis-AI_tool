import math

from onca.tools.base import ToolStatus, execute_tool, validate_params
from onca.tools.genome_state import PloidyTool
from tests.helpers import uniform_profile


def test_unsupported_param_value_gives_failed_result_not_exception() -> None:
    r = execute_tool(PloidyTool(), uniform_profile(1, 1), {"chromosomes": [1, 2]})
    assert r.status is ToolStatus.FAILED
    assert r.reason is not None and "chromosomes" in r.reason
    assert r.provenance.params == {}


def test_non_finite_float_param_is_rejected() -> None:
    r = execute_tool(PloidyTool(), uniform_profile(1, 1), {"x": math.nan})
    assert r.status is ToolStatus.FAILED
    assert r.reason is not None and "x" in r.reason


def test_plain_params_are_recorded() -> None:
    params = {"a": 1, "b": "x", "c": True, "d": 0.5}
    r = execute_tool(PloidyTool(), uniform_profile(1, 1), params)
    assert r.status is ToolStatus.OK
    assert r.provenance.params == params


def test_validate_params_returns_clean_copy() -> None:
    assert validate_params({"a": 2}) == {"a": 2}
