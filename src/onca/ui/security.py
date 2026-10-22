"""Guards for the local server: Host check, session cookie, POST header, response headers.

Every request, including static files, needs the ``onca_session`` cookie. The cookie is set by
visiting the start URL ``/?token=<token>`` once. Every state-changing request is a POST that
also carries ``X-Onca: 1``. No CORS headers are ever sent.
"""

from __future__ import annotations

import secrets
from collections.abc import Awaitable, Callable
from typing import TYPE_CHECKING

from fastapi import FastAPI, Request, Response
from fastapi.responses import PlainTextResponse, RedirectResponse

if TYPE_CHECKING:
    from onca.ui.app import UiSettings

COOKIE_NAME = "onca_session"
POST_HEADER = "x-onca"
SAFE_METHODS = frozenset({"GET", "HEAD", "OPTIONS"})


def content_security_policy(nonce: str, *, charts: bool = False) -> str:
    script = f"script-src 'self' 'nonce-{nonce}'" + (" 'unsafe-eval'" if charts else "")
    style = "style-src 'self'" + (" 'unsafe-inline'" if charts else "")
    return "; ".join(
        [
            "default-src 'self'",
            script,
            style,
            "img-src 'self' data:",
            "object-src 'none'",
            "base-uri 'none'",
            "form-action 'self'",
            "frame-ancestors 'none'",
        ]
    )


def _forbidden(reason: str) -> Response:
    return PlainTextResponse(f"403 Forbidden: {reason}\n", status_code=403)


def _finish(response: Response) -> Response:
    response.headers["X-Frame-Options"] = "DENY"
    if "content-security-policy" not in response.headers:
        response.headers["Content-Security-Policy"] = content_security_policy(
            secrets.token_urlsafe(16)
        )
    return response


def _same(a: str | None, b: str) -> bool:
    return a is not None and secrets.compare_digest(a.encode(), b.encode())


def install_security(app: FastAPI) -> None:
    @app.middleware("http")
    async def guard(
        request: Request, call_next: Callable[[Request], Awaitable[Response]]
    ) -> Response:
        settings: UiSettings = request.app.state.settings
        host = request.headers.get("host", "")
        if host not in {f"127.0.0.1:{settings.port}", f"localhost:{settings.port}"}:
            return _finish(_forbidden("unexpected Host header"))

        if request.method == "GET" and request.url.path == "/" and "token" in request.query_params:
            if not _same(request.query_params["token"], settings.token):
                return _finish(_forbidden("bad start link"))
            redirect = RedirectResponse("/", status_code=303)
            redirect.set_cookie(
                COOKIE_NAME, settings.token, httponly=True, samesite="strict", path="/"
            )
            return _finish(redirect)

        if not _same(request.cookies.get(COOKIE_NAME), settings.token):
            return _finish(_forbidden("open Onca with the link printed by `onca ui`"))
        if request.method not in SAFE_METHODS and request.headers.get(POST_HEADER) != "1":
            return _finish(_forbidden("missing X-Onca header"))
        return _finish(await call_next(request))
