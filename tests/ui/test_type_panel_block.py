"""The browser's "How this tumour compares with TCGA <type>" block."""

from __future__ import annotations

import html
from pathlib import Path

from fastapi.testclient import TestClient

from onca.compare.output import PANEL_TITLE, comparison_tables, panel_table, write_comparison
from onca.evidence.build import run_analysis_with_evidence
from onca.evidence.bundle import write_bundle
from onca.results import read_results, write_results
from onca.tools.registry import default_tools
from onca.type_panel_display import (
    NOT_AVAILABLE_OLD,
    PANEL_QC_NOTE,
    departures_line,
    doubling_line,
    panel_heading,
    panel_rows,
    panel_source,
)
from onca.validation_wording import LABELS_SCOPE, PREDATES_LABELS
from tests.compare.test_type_panel_compare import _cf, _set
from tests.helpers import busy_profile
from tests.test_cin_signatures import FakeBackend


def _analysis(tmp_path: Path, name: str = "t1") -> Path:
    results, bundle = run_analysis_with_evidence(
        busy_profile(), default_tools(FakeBackend()), cancer_type="BRCA"
    )
    out = tmp_path / "analyses" / name
    out.mkdir(parents=True)
    write_results(results, out / "results.json")
    write_bundle(bundle, out, out / "results.json")
    return out / "results.json"


def _page(client: TestClient, path: Path) -> str:
    name = path.parent.name
    resp = client.get(f"/analysis/{name}")
    assert resp.status_code == 200, resp.text
    return html.unescape(resp.text)


def test_block_renders_rows_and_source(ui_client: TestClient, tmp_path: Path) -> None:
    path = _analysis(tmp_path)
    tp = read_results(path).type_panel
    assert tp is not None
    text = _page(ui_client, path)
    assert panel_heading(tp) in text
    assert panel_source(tp) in text
    for row in panel_rows(tp):
        assert row["percentile"] in text and row["measure"] in text
    assert doubling_line(tp) in text and departures_line(tp) in text
    assert PANEL_QC_NOTE not in text


def test_page_explains_the_labels_or_says_the_analysis_predates_them(
    ui_client: TestClient, tmp_path: Path
) -> None:
    path = _analysis(tmp_path)
    assert LABELS_SCOPE in _page(ui_client, path)
    results = read_results(path)
    tools = {k: r.model_copy(update={"labels": None}) for k, r in results.tool_results.items()}
    write_results(results.model_copy(update={"tool_results": tools}), path)
    page = _page(ui_client, path)
    assert PREDATES_LABELS in page and LABELS_SCOPE not in page


def test_old_result_block_says_unavailable(ui_client: TestClient, tmp_path: Path) -> None:
    path = _analysis(tmp_path)
    results = read_results(path).model_copy(update={"type_panel": None})
    write_results(results, path)
    assert NOT_AVAILABLE_OLD in _page(ui_client, path)


def test_qc_failed_block_marked_unreliable(ui_client: TestClient, tmp_path: Path) -> None:
    path = _analysis(tmp_path)
    results = read_results(path)
    assert results.qc is not None
    failed = results.model_copy(update={"qc": results.qc.model_copy(update={"verdict": "fails"})})
    write_results(failed, path)
    assert PANEL_QC_NOTE in _page(ui_client, path)


def test_comparison_page_shows_table(ui_client: TestClient, tmp_path: Path) -> None:
    ts = _set(tmp_path / "src", ("A", "BRCA", False), ("B", "LUAD", False))
    cf = _cf(ts)
    write_comparison(cf, comparison_tables(cf, ts), tmp_path / "comparisons" / "ab")
    resp = ui_client.get("/comparison/ab")
    assert resp.status_code == 200, resp.text
    page = html.unescape(resp.text)
    assert PANEL_TITLE in page
    assert cf.type_panel[0].header in page and cf.type_panel[1].header in page
    assert panel_table(cf.type_panel)[0]["cells"][0]["text"] in page
