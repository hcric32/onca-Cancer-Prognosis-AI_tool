from __future__ import annotations

from collections.abc import Iterator
from pathlib import Path

from fastapi.testclient import TestClient

from onca.ui.app import UiSettings, create_app
from onca.ui.security import MAX_REQUEST_BYTES
from onca.ui.uploads import MAX_UPLOAD_BYTES
from tests.ui.conftest import TOKEN


def test_start_url_sets_cookie_and_redirects(anon_client: TestClient) -> None:
    resp = anon_client.get("/", params={"token": TOKEN})
    assert resp.status_code in (303, 307)
    assert resp.headers["location"] == "/"
    cookie = resp.headers["set-cookie"]
    assert cookie.startswith("onca_session_8765=")
    assert "HttpOnly" in cookie
    assert "SameSite=strict" in cookie or "SameSite=Strict" in cookie
    assert "Path=/" in cookie
    assert anon_client.get("/").status_code == 200


def test_no_cookie_is_forbidden(anon_client: TestClient) -> None:
    assert anon_client.get("/").status_code == 403
    assert anon_client.get("/static/onca.css").status_code == 403


def test_wrong_token_is_forbidden(anon_client: TestClient) -> None:
    resp = anon_client.get("/", params={"token": "wrong"})
    assert resp.status_code == 403
    assert "set-cookie" not in resp.headers


def test_authenticated_static_is_served(ui_client: TestClient) -> None:
    assert ui_client.get("/static/onca.css").status_code == 200


def test_wrong_host_is_forbidden(ui_client: TestClient) -> None:
    assert ui_client.get("/", headers={"Host": "evil.example:8765"}).status_code == 403
    assert ui_client.get("/", headers={"Host": "127.0.0.1:9999"}).status_code == 403
    assert ui_client.get("/", headers={"Host": "localhost:8765"}).status_code == 200


def test_post_needs_onca_header(ui_client: TestClient) -> None:
    assert ui_client.post("/ping", headers={"X-Onca": "1"}).json() == {"ok": True}
    del ui_client.headers["X-Onca"]
    assert ui_client.post("/ping").status_code == 403
    assert ui_client.post("/ping", headers={"X-Onca": "0"}).status_code == 403


def test_post_without_cookie_is_forbidden(anon_client: TestClient) -> None:
    assert anon_client.post("/ping", headers={"X-Onca": "1"}).status_code == 403


def test_security_headers(ui_client: TestClient) -> None:
    resp = ui_client.get("/")
    assert resp.headers["x-frame-options"] == "DENY"
    csp = resp.headers["content-security-policy"]
    assert "default-src 'self'" in csp
    assert "frame-ancestors 'none'" in csp
    assert "unsafe-eval" not in csp
    script = next(p for p in csp.split(";") if p.strip().startswith("script-src"))
    assert "'nonce-" in script
    assert "access-control-allow-origin" not in resp.headers


def test_nonce_differs_per_response(ui_client: TestClient) -> None:
    a = ui_client.get("/").headers["content-security-policy"]
    b = ui_client.get("/").headers["content-security-policy"]
    assert a != b


def test_forbidden_responses_carry_headers(anon_client: TestClient) -> None:
    resp = anon_client.get("/")
    assert resp.headers["x-frame-options"] == "DENY"
    assert "frame-ancestors 'none'" in resp.headers["content-security-policy"]


def test_too_large_a_request_is_refused_before_it_is_read(ui_client: TestClient) -> None:
    read: list[int] = []

    def body() -> Iterator[bytes]:
        read.append(1)
        yield b"x"

    url = "/analyse/samples"
    too_large = {"Content-Length": str(MAX_REQUEST_BYTES + 1)}
    resp = ui_client.post(url, content=body(), headers=too_large)
    assert resp.status_code == 413
    assert resp.json()["error"] == "The file is larger than 200 MB."
    resp = ui_client.post(url, content=body())  # no length given: it cannot be checked
    assert resp.status_code == 411
    # room for the largest pair of files the form takes
    assert MAX_REQUEST_BYTES > 2 * MAX_UPLOAD_BYTES


def test_pages_are_not_kept_by_the_browser(ui_client: TestClient, anon_client: TestClient) -> None:
    for resp in (ui_client.get("/"), ui_client.get("/job/unknown"), anon_client.get("/audit")):
        assert resp.headers["cache-control"] == "no-store"
        assert resp.headers["x-content-type-options"] == "nosniff"
    # the page's own scripts and styles hold no data
    # Page files may be stored but are checked each time, so an update is seen at once.
    assert ui_client.get("/static/onca.css").headers["cache-control"] == "no-cache"


def test_two_running_oncas_do_not_replace_each_others_session(tmp_path: Path) -> None:
    # a browser sends every 127.0.0.1 cookie to every port
    first, second = (
        TestClient(
            create_app(UiSettings(data_dir=tmp_path, token=token, port=port)),
            base_url=f"http://127.0.0.1:{port}",
            follow_redirects=False,
        )
        for token, port in (("a" * 43, 8765), ("b" * 43, 8766))
    )
    cookies = {}
    for client, token in ((first, "a" * 43), (second, "b" * 43)):
        cookies.update(client.get("/", params={"token": token}).cookies)
    header = "; ".join(f"{k}={v}" for k, v in cookies.items())
    for client in (first, second):
        client.cookies.clear()
        assert client.get("/", headers={"Cookie": header}).status_code == 200
