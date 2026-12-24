"""Write a report for a saved analysis, and show it (browser-UI spec §5.7).

The report is written only under ONCA_DATA_DIR/ui/reports/<analysis folder name>/<stamp>/,
never into the analysis folder."""

from __future__ import annotations

import re
from datetime import datetime, timedelta
from pathlib import Path

from fastapi import APIRouter, HTTPException, Request
from fastapi.responses import HTMLResponse, JSONResponse, Response

from onca.agent.audit import AuditLog, default_audit_dir
from onca.agent.egress import EgressGate
from onca.agent.report import (
    Report,
    ReportAgent,
    ReportError,
    check_report_builds,
    evidence_sha256,
    render_html,
    report_document,
    require_bundle,
    write_report,
)
from onca.agent.sessions import _Snapshot
from onca.evidence.bundle import EvidenceError, read_bundle
from onca.evidence.ensure import NeedsInput, ensure_bundle
from onca.evidence.model import EvidenceBundle
from onca.results import read_results
from onca.ui import chat
from onca.ui.app import UiSettings, render
from onca.ui.jobs import Job
from onca.ui.library import AnalysisEntry, analysis_by_name

router = APIRouter()
STAMP = re.compile(r"^\d{8}T\d{6}$")


def reports_dir(settings: UiSettings, name: str) -> Path:
    return settings.data_dir / "ui" / "reports" / name


def list_reports(settings: UiSettings, name: str) -> list[str]:
    """Stamps of the reports written for an analysis, newest first."""
    try:
        found = [
            p.name
            for p in reports_dir(settings, name).iterdir()
            if STAMP.fullmatch(p.name) and (p / "report.md").is_file()
        ]
    except OSError:
        return []
    return sorted(found, reverse=True)


def _load_evidence(entry: AnalysisEntry) -> EvidenceBundle | None:
    """The analysis's evidence bundle, or None when missing, stale or damaged (the report page
    then shows the saved report.md as text)."""
    try:
        return read_bundle(entry.path.parent / "evidence", entry.path)
    except EvidenceError:
        return None


def _new_folder(settings: UiSettings, name: str) -> tuple[str, Path]:
    when = datetime.now()
    while True:
        stamp = when.strftime("%Y%m%dT%H%M%S")
        folder = reports_dir(settings, name) / stamp
        if not folder.exists():
            return stamp, folder
        when += timedelta(seconds=1)


def _write(settings: UiSettings, entry: AnalysisEntry, job: Job) -> object:
    try:
        results = read_results(entry.path)
    except (OSError, ValueError) as exc:
        raise ReportError("The results.json of this analysis could not be read.") from exc
    gate = EgressGate(chat.make_adapter(), AuditLog(default_audit_dir()), confirm=None)
    gate.protect(str(entry.path), str(entry.path.resolve()), entry.path.name)
    gate.withhold_imported(entry.path)
    snap = _Snapshot(gate)
    # The bundle is local: only its finding index is sent, and the report's findings are
    # built from it. It is found or rebuilt from the stored input before any model call.
    try:
        bundle = ensure_bundle(entry.path, results, chat.stored_input(settings, entry.name))
    except NeedsInput as exc:
        raise ReportError(exc.page_message) from exc
    except (EvidenceError, OSError) as exc:
        raise ReportError(f"Report not written: {exc}") from exc
    check_report_builds(results, bundle)
    try:
        report = ReportAgent(gate).generate(results, bundle)
    except OSError as exc:
        raise ReportError(f"Report not written: {snap.audit_failure(exc)}") from exc
    stamp, folder = _new_folder(settings, entry.name)
    try:
        write_report(report, results, folder, bundle)
    except (OSError, ReportError) as exc:
        raise ReportError(
            f"Report not written ({exc}). The model call was made and is in the audit log."
        ) from exc
    job.redirect = f"/analysis/{entry.name}/report/{stamp}"
    return {"stamp": stamp}


@router.post("/analysis/{name}/report", response_model=None)
def write_report_job(request: Request, name: str) -> JSONResponse:
    settings: UiSettings = request.app.state.settings
    entry = analysis_by_name(settings, name)
    if chat.key_missing():
        return JSONResponse({"error": chat.NO_KEY}, status_code=409)
    job = request.app.state.jobs.submit(
        "report", lambda j: _write(settings, entry, j), back=f"/analysis/{entry.name}"
    )
    return JSONResponse({"job": job.id})


def _report_file(request: Request, name: str, stamp: str) -> Path:
    entry = analysis_by_name(request.app.state.settings, name)
    if not STAMP.fullmatch(stamp):
        raise HTTPException(status_code=404)
    path = reports_dir(request.app.state.settings, entry.name) / stamp / "report.md"
    if not path.is_file():
        raise HTTPException(status_code=404)
    return path


CHANGED = (
    "The evidence of this analysis has changed since this report was written, so the report may "
    "not match the current results. Write a new report to update it."
)
UNCHECKED = "Onca could not check this report against the current analysis; it is shown as saved."


def _rendered(request: Request, *, entry_name: str, folder: Path) -> tuple[str | None, str | None]:
    """The report as HTML from report.json, results.json and the bundle, and a notice for the
    page. No HTML (the page then shows report.md as text) for a report written before
    report.html existed, for one whose analysis has changed since, or when the files can no
    longer be read; the notice says so in the last two cases."""
    entry = analysis_by_name(request.app.state.settings, entry_name)
    try:
        report = Report.model_validate_json((folder / "report.json").read_text(encoding="utf-8"))
        results = read_results(entry.path)
        bundle = require_bundle(_load_evidence(entry))
    except (OSError, ValueError, ReportError):
        return None, UNCHECKED
    if evidence_sha256(bundle) != report.evidence_sha256:
        return None, CHANGED  # its model text is out of date
    if not (folder / "report.html").is_file():
        return None, None
    doc = report_document(report, results, bundle)
    html = render_html(
        doc, figure_href=lambda n: f"/analysis/{entry.name}#figures-fig{n}", fragment=True
    )
    return html, None


@router.get("/analysis/{name}/report/{stamp}", response_class=HTMLResponse)
def report_page(request: Request, name: str, stamp: str) -> HTMLResponse:
    path = _report_file(request, name, stamp)
    try:
        text = path.read_text(encoding="utf-8")
    except OSError as exc:
        raise HTTPException(status_code=404) from exc
    html, notice = _rendered(request, entry_name=name, folder=path.parent)
    return render(
        request, "report.html", name=name, stamp=stamp, text=text, html=html, notice=notice
    )


@router.get("/analysis/{name}/report/{stamp}/report.md")
def report_download(request: Request, name: str, stamp: str) -> Response:
    path = _report_file(request, name, stamp)
    try:
        data = path.read_bytes()
    except OSError as exc:
        raise HTTPException(status_code=404) from exc
    return Response(
        data,
        media_type="text/markdown; charset=utf-8",
        headers={"Content-Disposition": 'attachment; filename="report.md"'},
    )
