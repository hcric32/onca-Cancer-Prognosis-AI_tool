from __future__ import annotations

from fastapi.testclient import TestClient

from tests.ui.conftest import TOKEN


def test_start_url_sets_cookie_and_redirects(anon_client: TestClient) -> None:
    resp = anon_client.get("/", params={"token": TOKEN})
    assert resp.status_code in (303, 307)
    assert resp.headers["location"] == "/"
    cookie = resp.headers["set-cookie"]
    assert "onca_session=" in cookie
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
