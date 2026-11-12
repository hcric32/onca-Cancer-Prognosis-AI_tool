"""The input-quality verdict badge on the analysis page and in the library."""

from __future__ import annotations

import html
import shutil
from pathlib import Path

from fastapi.testclient import TestClient

from onca.evidence.build import run_analysis_with_evidence
from onca.evidence.bundle import write_bundle
from onca.qc import verdict_line
from onca.results import read_results, write_results
from onca.tools.registry import default_tools
from onca.ui.app import UiSettings
from onca.ui.library import analysis_by_name
from onca.ui.views import analysis_view
from tests.test_qc import many_hds, noisy_cut

OLD_RESULTS = Path(__file__).parent.parent / "data" / "results_pre_qc.json"


def settings(tmp_path: Path) -> UiSettings:
    return UiSettings(data_dir=tmp_path, token="t" * 43, port=8765)


def make_failing(tmp_path: Path, name: str = "bad") -> Path:
    results, bundle = run_analysis_with_evidence(
        many_hds(3 * noisy_cut()), default_tools(), sensitivity=False
    )
    out = tmp_path / "analyses" / name
    out.mkdir(parents=True, exist_ok=True)
    write_results(results, out / "results.json")
    write_bundle(bundle, out, out / "results.json")
    return out / "results.json"


def make_old(tmp_path: Path, name: str = "old") -> None:
    out = tmp_path / "analyses" / name
    out.mkdir(parents=True, exist_ok=True)
    shutil.copy(OLD_RESULTS, out / "results.json")


def test_failing_analysis_page_shows_badge_and_line(ui_client: TestClient, tmp_path: Path) -> None:
    path = make_failing(tmp_path)
    results = read_results(path)
    body = ui_client.get("/analysis/bad").text
    assert 'class="badge quality quality-fails"' in body
    assert ">fails<" in body
    assert html.escape(verdict_line(results.qc)) in body
    view = analysis_view(analysis_by_name(settings(tmp_path), "bad"))
    assert view.quality == verdict_line(results.qc)
    assert view.quality_level == "fails"
    assert any("quality warning" in r.badges for r in view.findings)
    assert "quality warning" in body
    assert view.key_numbers  # results stay visible


def test_pre_qc_analysis_says_not_checked(ui_client: TestClient, tmp_path: Path) -> None:
    make_old(tmp_path)
    body = ui_client.get("/analysis/old").text
    assert "not checked" in body
    assert "Input quality: quality checks not run" in body
    view = analysis_view(analysis_by_name(settings(tmp_path), "old"))
    assert view.quality_level is None


def test_library_row_badges(ui_client: TestClient, tmp_path: Path) -> None:
    make_failing(tmp_path)
    make_old(tmp_path)
    body = ui_client.get("/").text
    assert ">fails<" in body
    assert ">not checked<" in body
