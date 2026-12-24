"""Chart specs, the Vega bundle, the option list and figure export for the page."""

from __future__ import annotations

import re
import uuid
from collections.abc import Callable
from pathlib import Path
from typing import Annotated, Any

from fastapi import APIRouter, HTTPException, Query, Request
from fastapi.concurrency import run_in_threadpool
from fastapi.responses import FileResponse, JSONResponse, Response

from onca.figures.data import FigureError
from onca.figures.options import OptionError
from onca.figures.render import (
    FORMATS,
    RenderReport,
    _checked_bundle,
    write_comparison_figures,
    write_figures,
)
from onca.ui.charts import (
    analysis_figure_tables,
    chart_specs,
    comparison_chart_specs,
    comparison_figure_tables,
    option_rows,
)
from onca.ui.library import analysis_by_name, comparison_by_name, safe_name

router = APIRouter()
HEX = re.compile(r"^[0-9a-f]{32}$")
_bundle: str | None = None

Draw = Callable[[Path, str | None, list[str], tuple[str, ...], Path], RenderReport]
SettingQuery = Annotated[list[str] | None, Query(alias="set")]


def _problems(problems: list[str], status: int = 400) -> JSONResponse:
    return JSONResponse({"problems": problems}, status_code=status)


@router.get("/static-vega/vega.js")
def vega_bundle() -> Response:
    global _bundle
    if _bundle is None:
        _bundle = _checked_bundle()
    return Response(_bundle, media_type="text/javascript")


@router.get("/figure-options")
def figure_options() -> list[dict[str, Any]]:
    return option_rows()


def _specs_response(build: Callable[[], dict[str, dict[str, Any]]]) -> JSONResponse:
    try:
        return JSONResponse({"specs": build()})
    except OptionError as exc:
        return _problems(exc.problems)
    except FigureError as exc:
        return _problems([str(exc)])


@router.get("/analysis/{name}/charts")
def analysis_charts(
    request: Request, name: str, zoom: str | None = None, settings: SettingQuery = None
) -> JSONResponse:
    entry = analysis_by_name(request.app.state.settings, name)
    return _specs_response(lambda: chart_specs(entry.path, zoom, settings or []))


@router.get("/comparison/{name}/charts")
def comparison_charts(
    request: Request, name: str, zoom: str | None = None, settings: SettingQuery = None
) -> JSONResponse:
    entry = comparison_by_name(request.app.state.settings, name)
    return _specs_response(lambda: comparison_chart_specs(entry.path, zoom, settings or []))


async def _export(request: Request, source: Path, draw: Draw) -> JSONResponse:
    form = await request.form()
    zoom = str(form.get("zoom") or "") or None
    settings = [str(v) for v in form.getlist("set")]
    wanted = [str(v).strip().lower() for v in form.getlist("formats") if str(v).strip()]
    bad = [f for f in wanted if f not in FORMATS]
    if bad:
        return _problems([f"Formats must be any of {', '.join(FORMATS)} (got {', '.join(bad)})."])
    formats = tuple(f for f in FORMATS if f in wanted)
    folder = request.app.state.settings.data_dir / "ui" / "figures" / uuid.uuid4().hex
    try:
        # In a worker thread: drawing takes seconds, and on the event loop it would hold up every
        # other request (job polling, chat, other tabs) until the last file is written.
        report = await run_in_threadpool(draw, source, zoom, settings, formats, folder)
    except OptionError as exc:
        return _problems(exc.problems)
    except FigureError as exc:
        return _problems([str(exc)])
    except (OSError, RuntimeError):
        return _problems(["The figures could not be written."], 500)
    files = [{"name": n, "url": f"/export/{folder.name}/{n}"} for n in report.written]
    return JSONResponse({"files": files, "failed": report.failed})


def _draw_analysis(
    source: Path, zoom: str | None, settings: list[str], formats: tuple[str, ...], folder: Path
) -> RenderReport:
    tables, opts = analysis_figure_tables(source, zoom, settings)
    return write_figures(tables, opts, source, formats, folder=folder)


def _draw_comparison(
    source: Path, zoom: str | None, settings: list[str], formats: tuple[str, ...], folder: Path
) -> RenderReport:
    ctables, opts = comparison_figure_tables(source, zoom, settings)
    return write_comparison_figures(ctables, opts, source, formats, folder=folder)


@router.post("/analysis/{name}/export")
async def analysis_export(request: Request, name: str) -> JSONResponse:
    entry = analysis_by_name(request.app.state.settings, name)
    return await _export(request, entry.path, _draw_analysis)


@router.post("/comparison/{name}/export")
async def comparison_export(request: Request, name: str) -> JSONResponse:
    entry = comparison_by_name(request.app.state.settings, name)
    return await _export(request, entry.path, _draw_comparison)


@router.get("/export/{folder}/{file}")
def export_file(request: Request, folder: str, file: str) -> FileResponse:
    if not HEX.fullmatch(folder):
        raise HTTPException(status_code=404)
    root = request.app.state.settings.data_dir / "ui" / "figures" / folder
    path = root / safe_name(file)
    if not path.is_file():
        raise HTTPException(status_code=404)
    return FileResponse(path, filename=path.name, content_disposition_type="attachment")
