"""An analysis opened from a results zip says so where its text can go to the model (SEC-09)."""

from __future__ import annotations

import shutil
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

from tests.ui.test_analyse import finish, post_import, zip_folder
from tests.ui.test_chat import NAME, make_analysis

NOTICE = "opened from a results file, and Onca cannot tell who wrote it"


@pytest.fixture(autouse=True)
def _api_key(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("ANTHROPIC_API_KEY", "test-key-not-real")


def _import(client: TestClient, folder: Path) -> str:
    job = finish(client, post_import(client, zip_folder(folder)).json()["job"])
    assert job.state == "done", job.error
    return (job.redirect or "").removeprefix("/analysis/")


def test_imported_analysis_is_marked_beside_report_and_chat(
    ui_client: TestClient, tmp_path: Path
) -> None:
    results, _ = make_analysis(tmp_path)
    own = ui_client.get(f"/analysis/{NAME}").text
    assert NOTICE not in own
    html = ui_client.get(f"/analysis/{_import(ui_client, results.parent)}").text
    report = html[html.index('id="report"') : html.index('id="key-numbers"')]
    chat = html[html.index('id="chat-details"') :]
    for part in (report, chat):
        assert NOTICE in part
        assert "sentences are not sent to the model" in part


def test_comparison_with_an_imported_tumour_is_marked(
    ui_client: TestClient, tmp_path: Path
) -> None:
    results, _ = make_analysis(tmp_path)
    other = "own-20261224T101010"
    shutil.copytree(results.parent, tmp_path / "analyses" / other)
    imported = _import(ui_client, results.parent)

    def chat_panel(second: str) -> str:
        form = {"pick": [NAME, second], f"label:{NAME}": "p", f"label:{second}": "m"}
        job = finish(ui_client, ui_client.post("/compare", data=form).json()["job"])
        assert job.state == "done", job.error
        html = ui_client.get(job.redirect or "").text
        return html[html.index('id="chat-details"') :]

    assert NOTICE not in chat_panel(other)
    assert NOTICE in chat_panel(imported)
