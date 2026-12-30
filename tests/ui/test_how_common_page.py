"""The analysis page shows the comparison with non-doubled TCGA tumours, once."""

from __future__ import annotations

from pathlib import Path

from fastapi.testclient import TestClient

from onca.agent.report import deterministic_caveats
from onca.how_common_display import HEADING, NOT_RUN
from onca.results import AnalysisResults, write_results
from tests.test_how_common_display import DOUBLED, SHOWN


def _page(client: TestClient, tmp_path: Path, name: str, results: AnalysisResults) -> str:
    folder = tmp_path / "analyses" / name
    folder.mkdir(parents=True)
    write_results(results, folder / "results.json")
    page = client.get(f"/analysis/{name}")
    assert page.status_code == 200
    return page.text


def test_shown_once_for_a_tumour_without_doubling(ui_client: TestClient, tmp_path: Path) -> None:
    html = _page(ui_client, tmp_path, "plain", SHOWN)
    assert html.count(HEADING) == 1 and html.count("67% (133 of 198; 60-73%)") == 1
    assert html.index("1q gain") < html.index("17p loss")
    assert HEADING not in _page(ui_client, tmp_path, "doubled", DOUBLED)
    old = SHOWN.model_copy(update={"how_common": None})
    assert NOT_RUN in _page(ui_client, tmp_path, "old", old)


def test_the_saved_caveats_hold_no_table() -> None:
    assert not any("|" in line for line in deterministic_caveats(SHOWN))
