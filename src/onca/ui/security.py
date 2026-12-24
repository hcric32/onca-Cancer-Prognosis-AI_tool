"""Guards for the local server: Host check, session cookie, POST header, response headers.

Every request, including static files, needs the session cookie. The cookie is set by
visiting the start URL ``/?token=<token>`` once. Every state-changing request is a POST that
also carries ``X-Onca: 1``. No CORS headers are ever sent.
"""

from __future__ import annotations

import html
import logging
import secrets
from collections.abc import Awaitable, Callable
from typing import TYPE_CHECKING

from fastapi import FastAPI, Request, Response
from fastapi.responses import HTMLResponse, JSONResponse, PlainTextResponse, RedirectResponse

from onca.ui.jobs import error_text

if TYPE_CHECKING:
    from onca.ui.app import UiSettings

POST_HEADER = "x-onca"
RESTARTED = "Onca was restarted: open the new link from the terminal."
log = logging.getLogger(__name__)
# Two uploads at the 200 MB limit, and room for the rest of the form.
MAX_REQUEST_BYTES = 401_000_000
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


def cookie_name(port: int) -> str:
    """Browsers share cookies between ports, so two running Oncas need two names."""
    return f"onca_session_{port}"


def _wants_html(request: Request) -> bool:
    return "text/html" in request.headers.get("accept", "")


def _page(title: str, message: str, status: int) -> Response:
    body = (
        '<!doctype html><html lang="en"><head><meta charset="utf-8">'
        '<meta name="viewport" content="width=device-width, initial-scale=1">'
        f"<title>{html.escape(title)}</title></head><body>"
        f"<h1>{html.escape(title)}</h1><p>{html.escape(message)}</p></body></html>"
    )
    return HTMLResponse(body, status_code=status)


def _forbidden(request: Request, reason: str, *, page: str | None = None) -> Response:
    """403: a short HTML page for browsers (with `page` as its message), plain text otherwise."""
    if _wants_html(request):
        return _page("403 Forbidden", page or reason, 403)
    return PlainTextResponse(f"403 Forbidden: {reason}\n", status_code=403)


def _finish(response: Response, *, static: bool = False) -> Response:
    response.headers["X-Frame-Options"] = "DENY"
    if static:  # ask each time, so an updated Onca never runs with the old page scripts
        response.headers["Cache-Control"] = "no-cache"
    else:  # pages and data name samples: the browser keeps no copy
        response.headers["Cache-Control"] = "no-store"
        response.headers["X-Content-Type-Options"] = "nosniff"
    if "content-security-policy" not in response.headers:
        response.headers["Content-Security-Policy"] = content_security_policy(
            secrets.token_urlsafe(16)
        )
    return response


def _same(a: str | None, b: str) -> bool:
    return a is not None and secrets.compare_digest(a.encode(), b.encode())


def _body_problem(request: Request) -> Response | None:
    """Refuse a request body that is too large, or of unknown size, before it is written to disk."""
    length = request.headers.get("content-length")
    if length is not None and length.isdecimal():
        if int(length) <= MAX_REQUEST_BYTES:
            return None
        return JSONResponse({"error": "The file is larger than 200 MB."}, status_code=413)
    if length is None and "transfer-encoding" not in request.headers:
        return None  # no body
    return JSONResponse({"error": "The size of the request is not stated."}, status_code=411)


def install_security(app: FastAPI) -> None:
    @app.middleware("http")
    async def guard(
        request: Request, call_next: Callable[[Request], Awaitable[Response]]
    ) -> Response:
        settings: UiSettings = request.app.state.settings
        host = request.headers.get("host", "")
        if host not in {f"127.0.0.1:{settings.port}", f"localhost:{settings.port}"}:
            return _finish(_forbidden(request, "unexpected Host header"))

        if request.method == "GET" and request.url.path == "/" and "token" in request.query_params:
            if not _same(request.query_params["token"], settings.token):
                return _finish(_forbidden(request, "bad start link"))
            redirect = RedirectResponse("/", status_code=303)
            redirect.set_cookie(
                cookie_name(settings.port),
                settings.token,
                httponly=True,
                samesite="strict",
                path="/",
            )
            return _finish(redirect)

        if not _same(request.cookies.get(cookie_name(settings.port)), settings.token):
            return _finish(
                _forbidden(request, "open Onca with the link printed by `onca ui`", page=RESTARTED)
            )
        if request.method not in SAFE_METHODS and request.headers.get(POST_HEADER) != "1":
            return _finish(_forbidden(request, "missing X-Onca header"))
        if (refusal := _body_problem(request)) is not None:
            return _finish(refusal)
        try:
            response = await call_next(request)
        except Exception as exc:
            # Never a traceback on the page; the page still carries the security headers.
            log.exception("unhandled error in %s %s", request.method, request.url.path)
            message = error_text(exc)
            if _wants_html(request):
                return _finish(_page("500 Error", message, 500))
            return _finish(PlainTextResponse(f"500 {message}\n", status_code=500))
        return _finish(response, static=request.url.path.startswith("/static/"))
