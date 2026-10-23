"""What was sent: a read-only view of the audit log (browser-UI spec §5.6)."""

from __future__ import annotations

import json
import re
from datetime import date
from typing import Any

from fastapi import APIRouter, HTTPException, Request
from fastapi.responses import HTMLResponse

from onca.agent.audit import AuditEntry, AuditLog, default_audit_dir
from onca.agent.commands import UNRECORDED, unpaired_sent
from onca.config import approx_usd
from onca.ui.app import render

router = APIRouter()
DAY = re.compile(r"^\d{4}-\d{2}-\d{2}$")
ENTRY_ID = re.compile(r"^[0-9a-f]{1,32}$")
BAD_DATE = "The date must look like 2026-01-31."


def cost_text(entry: AuditEntry) -> str:
    if entry.outcome == "local":
        return "-"  # nothing was sent
    usd = approx_usd(entry.model, entry.input_tokens, entry.output_tokens)
    return "unknown" if usd is None else f"${usd:.4f}"


def _rows(entries: list[AuditEntry]) -> list[dict[str, Any]]:
    unpaired = {e.id for e in unpaired_sent(entries)}
    return [
        {
            "id": e.id,
            "time": e.timestamp,
            "command": e.command,
            "outcome": UNRECORDED if e.id in unpaired else e.outcome,
            "model": e.model,
            "tokens_in": e.input_tokens,
            "tokens_out": e.output_tokens,
            "cost": cost_text(e),
            "reason": e.reason or "",
        }
        for e in entries
    ]


@router.get("/audit", response_class=HTMLResponse)
def audit_page(request: Request) -> HTMLResponse:
    raw = request.query_params.get("date") or None
    wanted: date | None = None
    if raw is not None:
        try:
            if not DAY.fullmatch(raw):
                raise ValueError(raw)
            wanted = date.fromisoformat(raw)
        except ValueError:
            bad = render(request, "audit.html", rows=[], unreadable=0, day=None, error=BAD_DATE)
            bad.status_code = 400
            return bad
    read = AuditLog(default_audit_dir()).read(wanted)
    return render(
        request,
        "audit.html",
        rows=_rows(read.entries),
        unreadable=read.unreadable,
        day=raw,
        error=None,
    )


def _pretty(value: dict[str, Any] | None) -> str | None:
    return None if value is None else json.dumps(value, indent=2, ensure_ascii=False)


@router.get("/audit/{entry_id}", response_class=HTMLResponse)
def audit_entry(request: Request, entry_id: str) -> HTMLResponse:
    if not ENTRY_ID.fullmatch(entry_id):
        raise HTTPException(status_code=404)
    entry = AuditLog(default_audit_dir()).get(entry_id)
    if entry is None:
        raise HTTPException(status_code=404)
    return render(
        request,
        "audit_entry.html",
        entry=entry,
        cost=cost_text(entry),
        request_json=_pretty(entry.request),
        response_json=_pretty(entry.response),
    )
