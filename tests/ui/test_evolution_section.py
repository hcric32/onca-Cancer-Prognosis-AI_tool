"""The Evolution path section on the analysis page."""

from __future__ import annotations

import html
import shutil
from pathlib import Path

from fastapi.testclient import TestClient

from onca.evidence.build import run_analysis_with_evidence
from onca.evidence.bundle import write_bundle
from onca.evolution.display import NOT_RUN_TEXT, RESEARCH_LINE
from onca.evolution.reading import EvolutionReading
from onca.results import write_results
from onca.tools.registry import default_tools
from onca.ui.app import UiSettings
from onca.ui.library import analysis_by_name
from onca.ui.views import analysis_view
from tests.evolution.test_display import placed
from tests.helpers import busy_profile

OLD_RESULTS = Path(__file__).parent.parent / "data" / "results_pre_qc.json"


def settings(tmp_path: Path) -> UiSettings:
    return UiSettings(data_dir=tmp_path, token="t" * 43, port=8765)


def make(tmp_path: Path, name: str, reading: EvolutionReading | None) -> None:
    results, bundle = run_analysis_with_evidence(busy_profile(), default_tools(), sensitivity=False)
    results = results.model_copy(update={"evolution": reading})
    out = tmp_path / "analyses" / name
    out.mkdir(parents=True, exist_ok=True)
    write_results(results, out / "results.json")
    write_bundle(bundle, out, out / "results.json")


def test_placed_page_shows_section(ui_client: TestClient, tmp_path: Path) -> None:
    make(tmp_path, "placed", placed(qc_unreliable=True))
    body = ui_client.get("/analysis/placed").text
    assert "Evolution path" in body
    assert body.index("Findings") < body.index("Evolution path")
    assert "17p loss" in body and "not validated" in body
    assert 'class="badge">exploratory<' in body
    assert body.count(html.escape(RESEARCH_LINE)) == 1
    assert "draft, awaiting approval" in body
    assert "Not reliable for evolution conclusions" in body
    assert "TP53 loss is common before doubling in LUAD." in body
    view = analysis_view(analysis_by_name(settings(tmp_path), "placed"))
    assert view.evolution_rows[0]["event"] == "17p loss"
    assert view.next_rows[0]["badge"] == "exploratory"


def test_undoubled_shows_message(ui_client: TestClient, tmp_path: Path) -> None:
    msg = "Evolution path not available: no doubling detected."
    make(tmp_path, "flat", placed(status="no_doubling", message=msg, events=[], next_events=[]))
    body = ui_client.get("/analysis/flat").text
    assert msg in body
    view = analysis_view(analysis_by_name(settings(tmp_path), "flat"))
    assert view.evolution_message == msg and view.evolution_rows == []


def test_pre_stage_analysis_says_not_run(ui_client: TestClient, tmp_path: Path) -> None:
    out = tmp_path / "analyses" / "old"
    out.mkdir(parents=True)
    shutil.copy(OLD_RESULTS, out / "results.json")
    body = ui_client.get("/analysis/old").text
    assert NOT_RUN_TEXT in body
    assert body.count(html.escape(RESEARCH_LINE)) == 1


def test_no_raw_html_from_data(ui_client: TestClient, tmp_path: Path) -> None:
    r = placed(context=["<script>alert(1)</script>"])
    make(tmp_path, "xss", r)
    body = ui_client.get("/analysis/xss").text
    assert "<script>alert(1)</script>" not in body


def test_gain_timing_note_sits_under_the_table(ui_client: TestClient, tmp_path: Path) -> None:
    from onca.evolution.display import GAIN_TIMING_CAVEAT
    from tests.evolution.test_display import _ev

    timed = placed(events=[*placed().events, _ev("8q_gain", "gain", "before", True)])
    make(tmp_path, "timed", timed)
    body = ui_client.get("/analysis/timed").text
    note = html.escape(GAIN_TIMING_CAVEAT)
    assert body.count(note) == 1
    assert body.index("</table>", body.index("evolution-table")) < body.index(note)
    make(tmp_path, "untimed", placed())
    assert note not in ui_client.get("/analysis/untimed").text
