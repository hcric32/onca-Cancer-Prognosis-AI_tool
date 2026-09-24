import pytest

from onca import validation_status as vs
from onca.analysis import run_analysis
from onca.tools.genome_state import PloidyTool, WgdTool
from tests.helpers import uniform_profile


def test_status_file_drives_flags(monkeypatch: pytest.MonkeyPatch) -> None:
    assert vs.tool_validated("ploidy") and not vs.tool_validated("cin_signatures")
    assert not vs.tool_validated("no_such_tool")
    assert vs.feature_validated("wgd.fraction_major_cn_ge_2")
    res = run_analysis(uniform_profile(2, 2), [PloidyTool(), WgdTool()])
    assert "method_not_validated" not in res.tool_results["wgd"].qc_flags
    # Flip wgd to unvalidated without code changes:
    status = dict(vs.load_validation_status())
    status["wgd"] = vs.FeatureStatus(validated=False, evidence="test", date="2026-01-01")
    monkeypatch.setattr(vs, "load_validation_status", lambda: status)
    res2 = run_analysis(uniform_profile(2, 2), [PloidyTool(), WgdTool()])
    assert "method_not_validated" in res2.tool_results["wgd"].qc_flags
    assert res2.tool_results["wgd"].summary.endswith(vs.NOT_VALIDATED_NOTE)
    assert "method_not_validated" not in res2.tool_results["ploidy"].qc_flags


def test_mark_unvalidated_is_idempotent() -> None:
    r = run_analysis(uniform_profile(1, 1), [PloidyTool()]).tool_results["ploidy"]
    once = vs.mark_unvalidated(r)
    assert vs.mark_unvalidated(once) == once
