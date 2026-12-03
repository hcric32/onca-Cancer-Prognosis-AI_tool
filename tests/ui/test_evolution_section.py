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


def _departing(**kw):
    from tests.evolution.test_display_departures import _dep, _reading

    r = _reading()
    return r.model_copy(update={"departures": _dep(), **kw})


def test_differs_block_above_table(ui_client: TestClient, tmp_path: Path) -> None:
    from onca.evolution.display import differs_heading, differs_summary

    r = _departing()
    make(tmp_path, "differs", r)
    body = ui_client.get("/analysis/differs").text
    heading = html.escape(differs_heading(r))
    assert heading in body
    assert body.index(heading) < body.index('class="evolution-table"')
    # the source line (Onca's reading of TCGA, paths version) sits directly under the heading
    source = "reading of TCGA (paths version 1)."  # the apostrophe's escaping is Jinja's
    after_heading = body[body.index(heading) :]
    assert after_heading.index("Compared with Onca") < after_heading.index(source)
    assert after_heading.index(source) < after_heading.index(html.escape(differs_summary(r)))
    assert html.escape(differs_summary(r)) in body
    assert html.escape("13q loss (not validated) (before doubling)") in body
    assert "Timing unlike its type" in body and "Uncommon in its type" in body
    assert "after in 82% (69-90%, n = 50)" in body
    assert "Matches its type:" in body
    view = analysis_view(analysis_by_name(settings(tmp_path), "differs"))
    assert view.differs_heading == differs_heading(r)
    assert view.differs_departures[0]["event"] and view.differs_unavailable == ""


def test_qc_failed_block_marked_unreliable(ui_client: TestClient, tmp_path: Path) -> None:
    from onca.evolution.display import QC_NOTE, differs_heading

    r = _departing(qc_unreliable=True)
    make(tmp_path, "qcdiffers", r)
    body = ui_client.get("/analysis/qcdiffers").text
    assert html.escape(differs_heading(r)) in body
    assert QC_NOTE in body


def test_old_analysis_shows_unavailable(ui_client: TestClient, tmp_path: Path) -> None:
    from onca.evolution.display import DIFFERS_UNAVAILABLE

    make(tmp_path, "olddiffers", placed())
    body = ui_client.get("/analysis/olddiffers").text
    assert html.escape(DIFFERS_UNAVAILABLE) in body
    assert "Timing unlike its type" not in body
    assert "Compared with Onca" not in body


def test_unplaced_shows_no_differs_line(ui_client: TestClient, tmp_path: Path) -> None:
    from onca.evolution.display import DIFFERS_UNAVAILABLE

    make(tmp_path, "flat2", placed(status="no_doubling", message="x", events=[], next_events=[]))
    assert html.escape(DIFFERS_UNAVAILABLE) not in ui_client.get("/analysis/flat2").text
