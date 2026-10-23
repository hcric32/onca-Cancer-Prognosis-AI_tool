"""The Onca web app factory and the shared page renderer."""

from __future__ import annotations

import secrets
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import jinja2
from fastapi import FastAPI, Request
from fastapi.responses import HTMLResponse
from fastapi.staticfiles import StaticFiles

from onca.ui.jobs import JobStore
from onca.ui.security import content_security_policy, install_security

HERE = Path(__file__).resolve().parent


@dataclass(frozen=True)
class UiSettings:
    data_dir: Path
    token: str
    port: int


def create_app(settings: UiSettings) -> FastAPI:
    app = FastAPI(docs_url=None, redoc_url=None, openapi_url=None)
    app.state.settings = settings
    app.state.jobs = JobStore()
    app.state.templates = jinja2.Environment(
        loader=jinja2.FileSystemLoader(HERE / "templates"),
        autoescape=jinja2.select_autoescape(["html"], default=True),
    )
    app.mount("/static", StaticFiles(directory=HERE / "static"), name="static")

    from onca.ui.chat import ChatRegistry
    from onca.ui.routes_analyse import router as analyse_router
    from onca.ui.routes_analysis import router as analysis_router
    from onca.ui.routes_audit import router as audit_router
    from onca.ui.routes_chat import router as chat_router
    from onca.ui.routes_compare import router as compare_router
    from onca.ui.routes_figures import router as figures_router
    from onca.ui.routes_home import router as home_router
    from onca.ui.routes_report import router as report_router

    app.include_router(home_router)
    app.include_router(analyse_router)
    app.include_router(analysis_router)
    app.include_router(compare_router)
    app.include_router(figures_router)
    app.include_router(chat_router)
    app.include_router(report_router)
    app.include_router(audit_router)
    app.state.chats = ChatRegistry(settings)

    @app.post("/ping")
    def ping() -> dict[str, bool]:
        return {"ok": True}

    install_security(app)
    return app


def render(
    request: Request, template: str, *, charts: bool = False, **context: Any
) -> HTMLResponse:
    """Render a template with a fresh nonce and the matching Content-Security-Policy."""
    nonce = secrets.token_urlsafe(16)
    body = request.app.state.templates.get_template(template).render(nonce=nonce, **context)
    response = HTMLResponse(body)
    response.headers["Content-Security-Policy"] = content_security_policy(nonce, charts=charts)
    return response
