"""Edge cases from the browser-UI spec section 6 (Task 10). Fake model; synthetic data only."""

from __future__ import annotations

import re
from pathlib import Path
from typing import Any

import pytest
from fastapi import FastAPI
from fastapi.testclient import TestClient

from onca.agent.model import text_response
from onca.ui.app import UiSettings, create_app
from tests.agent.support import answer_json, claim
from tests.ui.conftest import BASE_URL, PORT, TOKEN
from tests.ui.test_chat import NAME, make_analysis, open_chat, poll, turn, use_fake
from tests.ui.test_compare import compare_form, make_comparison, make_pair
from tests.ui.test_report import DRAFT, write

ANSWER = answer_json(claim("Ploidy {ploidy.ploidy}.", ["r1"]))
HTML = {"Accept": "text/html,application/xhtml+xml"}
RESTARTED = "Onca was restarted: open the new link from the terminal."


@pytest.fixture(autouse=True)
def _api_key(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("ANTHROPIC_API_KEY", "test-key-not-real")


def test_restart_message(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """A browser still holding the old run's cookie meets a server with a new token."""
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path))
    old = TestClient(
        create_app(UiSettings(data_dir=tmp_path, token=TOKEN, port=PORT)), base_url=BASE_URL
    )
    old.get("/", params={"token": TOKEN})
    new_app = create_app(UiSettings(data_dir=tmp_path, token="n" * 43, port=PORT))
    restarted = TestClient(new_app, base_url=BASE_URL, cookies=dict(old.cookies))
    page = restarted.get("/analyse", headers=HTML)
    assert page.status_code == 403
    assert RESTARTED in page.text
    assert "text/html" in page.headers["content-type"]
    assert page.headers["x-frame-options"] == "DENY"
    assert "content-security-policy" in page.headers
    # a script (fetch, no HTML accept) still gets a plain 403
    assert restarted.get("/job/x", headers={"Accept": "*/*"}).status_code == 403
    # other 403s keep their own reason
    wrong_host = restarted.get("/", headers={**HTML, "Host": "evil.example:8765"})
    assert wrong_host.status_code == 403 and RESTARTED not in wrong_host.text


def test_history_after_reload(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    make_analysis(tmp_path)
    use_fake(monkeypatch, [text_response(ANSWER)])
    chat, _ = open_chat(ui_client)
    empty = ui_client.get(f"/chat/{chat}/history").json()
    assert empty["turns"] == [] and empty["busy"] is False and empty["job"] is None
    view = turn(ui_client, chat, "What is the ploidy?")
    # the tab is closed and reopened in the same server run: only the chat id is remembered
    again = ui_client.get(f"/chat/{chat}/history").json()
    assert again["turns"] == [view]
    assert again["busy"] is False and again["preview"] is False
    assert ui_client.get("/chat/nope/history").status_code == 404


def test_history_reports_a_turn_still_running(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    make_analysis(tmp_path)
    use_fake(monkeypatch, [text_response(ANSWER)])
    chat, _ = open_chat(ui_client, preview=True)
    r = ui_client.post(f"/chat/{chat}/ask", data={"text": "What is the ploidy?"})
    job = r.json()["job"]
    waiting = poll(ui_client, job, {"waiting"})
    mid = ui_client.get(f"/chat/{chat}/history").json()
    assert mid["busy"] is True and mid["turns"] == [] and mid["preview"] is True
    # a reloaded page follows the running turn's job, so the waiting request shows again
    assert mid["job"] == job
    ui_client.post(f"/job/{job}/decide", data={"send": "true", "pending_id": waiting["pending_id"]})
    poll(ui_client, job, {"done"})
    done = ui_client.get(f"/chat/{chat}/history").json()
    assert done["busy"] is False and len(done["turns"]) == 1 and done["job"] is None


def test_two_tabs_two_sessions(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    make_analysis(tmp_path)
    use_fake(monkeypatch, [text_response(ANSWER)])
    first, _ = open_chat(ui_client)
    second, _ = open_chat(ui_client)
    assert first != second
    turn(ui_client, first, "What is the ploidy?")
    assert len(ui_client.get(f"/chat/{first}/history").json()["turns"]) == 1
    assert ui_client.get(f"/chat/{second}/history").json()["turns"] == []
    chats = ui_client.app.state.chats  # type: ignore[attr-defined]
    assert chats.get(first) is not chats.get(second)


def _all_pages(client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> list[str]:
    make_analysis(tmp_path)
    make_pair(tmp_path)
    comparison = make_comparison(client)
    use_fake(monkeypatch, [text_response(ANSWER), text_response(DRAFT)])
    chat, _ = open_chat(client)
    turn(client, chat, "What is the ploidy?")  # so the audit page has entries
    stamp = str(write(client)["redirect"])
    audit_id = re.search(r'href="/audit/([^"]+)"', client.get("/audit").text)
    assert audit_id is not None
    return [
        "/",
        "/analyse",
        f"/analysis/{NAME}",
        "/compare",
        f"/comparison/{comparison}",
        "/audit",
        f"/audit/{audit_id.group(1)}",
        stamp,
    ]


def test_every_page_renders_for_fixtures(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    for url in _all_pages(ui_client, tmp_path, monkeypatch):
        resp = ui_client.get(url)
        assert resp.status_code == 200, url
        assert "Traceback" not in resp.text, url
        assert "Something went wrong" not in resp.text, url


def test_no_external_urls_in_pages(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    bodies: dict[str, str] = {}
    for url in _all_pages(ui_client, tmp_path, monkeypatch):
        bodies[url] = ui_client.get(url).text
    static = Path(__file__).resolve().parents[2] / "src" / "onca" / "ui" / "static"
    for path in sorted(static.iterdir()):
        bodies[f"/static/{path.name}"] = ui_client.get(f"/static/{path.name}").text
    assert len(bodies) > 12
    for url, body in bodies.items():
        assert not re.search(r"https?://", body), (url, re.search(r".{30}https?://.{30}", body))
        # nothing loaded from a third party: every src/href/action is a local path
        for ref in re.findall(r'(?:src|href|action)="([^"]*)"', body):
            assert not ref.startswith(("//", "http")), (url, ref)


def _back_link(client: TestClient, job: str) -> str:
    page = client.get(f"/job/{job}/page").text
    found = re.search(r'<a href="([^"]*)">([^<]*)</a>', page.split('id="job-back"')[1])
    assert found is not None
    return f"{found.group(1)}|{found.group(2)}"


def test_job_page_back_links(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    make_analysis(tmp_path)
    make_pair(tmp_path)
    use_fake(monkeypatch, [text_response(DRAFT)])
    report = ui_client.post(f"/analysis/{NAME}/report").json()["job"]
    data: dict[str, Any] = compare_form()
    compare = ui_client.post("/compare", data=data).json()["job"]
    chat, _ = open_chat(ui_client)
    ask = ui_client.post(f"/chat/{chat}/ask", data={"text": "hi"}).json()["job"]
    for job in (report, compare, ask):
        poll(ui_client, job, {"done", "failed"})
    assert _back_link(ui_client, report) == f"/analysis/{NAME}|Back to the analysis"
    assert _back_link(ui_client, compare) == "/compare|Back to the comparison form"
    assert _back_link(ui_client, ask) == "/|Back to Onca"
    assert ui_client.get(f"/job/{report}").json()["back"] == f"/analysis/{NAME}"


def test_job_page_back_link_analyse_and_import(ui_client: TestClient) -> None:
    jobs = ui_client.app.state.jobs  # type: ignore[attr-defined]
    for kind in ("analyse", "import"):
        job = jobs.submit(kind, lambda _j: None)
        poll(ui_client, job.id, {"done"})
        assert _back_link(ui_client, job.id) == "/analyse|Back to the form"


def test_unexpected_exception_is_a_500_page_with_headers(ui_client: TestClient) -> None:
    app: FastAPI = ui_client.app  # type: ignore[assignment]

    @app.get("/boom")
    def boom() -> None:
        raise RuntimeError("secret detail /home/harry/x.tsv")

    resp = ui_client.get("/boom", headers=HTML)
    assert resp.status_code == 500
    assert "Something went wrong (RuntimeError)" in resp.text
    assert "secret detail" not in resp.text and "Traceback" not in resp.text
    assert resp.headers["x-frame-options"] == "DENY"
    assert "default-src 'self'" in resp.headers["content-security-policy"]
    assert "text/html" in resp.headers["content-type"]
