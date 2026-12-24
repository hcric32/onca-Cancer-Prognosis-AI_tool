"""The analysis page and the evidence fragment for one finding."""

from __future__ import annotations

from typing import Any

from fastapi import APIRouter, HTTPException, Request
from fastapi.responses import HTMLResponse

from onca.evidence.bundle import EvidenceError
from onca.evidence.explain import format_finding
from onca.evidence.model import EvidenceBundle, Finding
from onca.figures.render import EMBED_ACTIONS
from onca.ui.app import render
from onca.ui.chat import NO_KEY, key_missing, stored_input
from onca.ui.library import IMPORTED_NOTE, analysis_by_name, was_imported
from onca.ui.routes_report import list_reports
from onca.ui.views import KINDS, analysis_view, load_bundle

router = APIRouter()
MAX_ROWS = 10


def _evidence_tables(f: Finding, bundle: EvidenceBundle) -> list[dict[str, Any]]:
    """The rows each of a finding's pointers lists, as strings read from the evidence files."""
    tables: list[dict[str, Any]] = []
    for p in f.evidence:
        if not p.keys:
            continue
        rows = bundle.tables.get(p.table, [])
        wanted = set(p.keys[:MAX_ROWS])
        picked = [r for r in rows if str(r.get(p.key_column)) in wanted]
        if picked:
            columns = list(picked[0])
            tables.append(
                {
                    "name": p.table,
                    "columns": columns,
                    "rows": [[str(r.get(c, "")) for c in columns] for r in picked],
                }
            )
    return tables


@router.get("/analysis/{name}", response_class=HTMLResponse)
def analysis_page(request: Request, name: str) -> HTMLResponse:
    entry = analysis_by_name(request.app.state.settings, name)
    view = analysis_view(entry)
    try:
        region_ids = [str(r["region_id"]) for r in load_bundle(entry).tables.get("regions", [])]
    except EvidenceError:
        region_ids = []
    return render(
        request,
        "analysis.html",
        charts=True,
        name=entry.name,
        view=view,
        kinds=KINDS,
        region_ids=region_ids,
        embed_actions=EMBED_ACTIONS,
        chat_blocked=NO_KEY if key_missing() else None,
        reports=list_reports(request.app.state.settings, entry.name),
        imported=IMPORTED_NOTE.format(what="analysis was") if was_imported(entry.path) else None,
        has_input=stored_input(request.app.state.settings, entry.name) is not None,
    )


@router.get("/analysis/{name}/finding/{finding_id}", response_class=HTMLResponse)
def finding_fragment(request: Request, name: str, finding_id: str) -> HTMLResponse:
    entry = analysis_by_name(request.app.state.settings, name)
    try:
        bundle = load_bundle(entry)
    except EvidenceError as exc:
        raise HTTPException(status_code=404) from exc
    finding = next((f for f in bundle.findings if f.id == finding_id), None)
    if finding is None:
        raise HTTPException(status_code=404)
    return render(
        request,
        "_finding.html",
        text=format_finding(finding, bundle),
        tables=_evidence_tables(finding, bundle),
    )
