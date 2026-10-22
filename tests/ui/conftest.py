"""Fixtures for the browser interface: an app on a temp data dir, with and without a session."""

from __future__ import annotations

from pathlib import Path

import pytest
from fastapi.testclient import TestClient

from onca.ui.app import UiSettings, create_app

TOKEN = "t" * 43
PORT = 8765
BASE_URL = f"http://127.0.0.1:{PORT}"


def _client(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> TestClient:
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path))
    app = create_app(UiSettings(data_dir=tmp_path, token=TOKEN, port=PORT))
    return TestClient(app, base_url=BASE_URL, follow_redirects=False)


@pytest.fixture
def anon_client(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> TestClient:
    """A client with no session cookie."""
    return _client(tmp_path, monkeypatch)


@pytest.fixture
def ui_client(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> TestClient:
    """An authenticated client that sends ``X-Onca: 1`` on POSTs by default."""
    client = _client(tmp_path, monkeypatch)
    resp = client.get("/", params={"token": TOKEN})
    assert resp.status_code in (303, 307)
    client.headers["X-Onca"] = "1"
    return client
