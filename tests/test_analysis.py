from pathlib import Path

from onca.analysis import run_analysis
from onca.results import read_results, write_results
from onca.tools.base import ToolStatus
from onca.tools.cin_signatures import CinSignatureTool
from onca.tools.genome_state import PloidyTool, WgdTool
from tests.helpers import busy_profile
from tests.test_cin_signatures import FakeBackend


def test_runs_all_tools_and_round_trips(tmp_path: Path) -> None:
    tools = [PloidyTool(), WgdTool(), CinSignatureTool(FakeBackend())]
    res = run_analysis(busy_profile(), tools, cancer_type="brca", created_at="2026-01-01T00:00:00Z")
    assert set(res.tool_results) == {"ploidy", "wgd", "cin_signatures"}
    assert all(r.status is ToolStatus.OK for r in res.tool_results.values())
    assert res.cancer_type == "BRCA"
    assert res.capability.available_tool_names() == {"ploidy", "wgd", "cin_signatures"}
    path = tmp_path / "results.json"
    write_results(res, path)
    assert read_results(path) == res


def test_ingest_notes_are_carried_into_results() -> None:
    profile = busy_profile().model_copy(update={"ingest_notes": ("Ignored 2 segments.",)})
    res = run_analysis(profile, [PloidyTool()])
    assert res.ingest_notes == ["Ignored 2 segments."]
