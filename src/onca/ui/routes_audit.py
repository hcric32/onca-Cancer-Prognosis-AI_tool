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
from onca.agent.model import MAX_RETRIES
from onca.config import approx_usd
from onca.ui.app import render

router = APIRouter()
DAY = re.compile(r"^\d{4}-\d{2}-\d{2}$")
ENTRY_ID = re.compile(r"^[0-9a-f]{1,32}$")
BAD_DATE = "The date must look like 2026-01-31."


def _answered_by(entry: AuditEntry) -> str | None:
    """The model the response names, when it is not the one asked for (the service may let
    another one answer). A dated name of the same model counts as the same."""
    model = (entry.response or {}).get("model")
    if not isinstance(model, str) or f"{model}-".startswith(f"{entry.model}-"):
        return None
    return model


def _usage(entry: AuditEntry, unrecorded: bool) -> dict[str, str]:
    """Tokens and cost as shown: "-" where the row has none of its own (nothing was sent, or
    the response has its own row), "unknown" where a call may have been charged unseen."""
    if unrecorded or entry.outcome == "error":
        return dict.fromkeys(("tokens_in", "tokens_out", "cost"), "unknown")
    if entry.outcome in ("local", "blocked", "sent"):
        return dict.fromkeys(("tokens_in", "tokens_out", "cost"), "-")
    model = _answered_by(entry) or entry.model
    usd = approx_usd(model, entry.input_tokens, entry.output_tokens)
    return {
        "tokens_in": str(entry.input_tokens),
        "tokens_out": str(entry.output_tokens),
        "cost": "unknown" if usd is None else f"${usd:.4f}",
    }


def _rows(entries: list[AuditEntry]) -> list[dict[str, Any]]:
    unpaired = {e.id for e in unpaired_sent(entries)}
    return [
        {
            "id": e.id,
            "time": e.timestamp,
            "command": e.command,
            "outcome": UNRECORDED if e.id in unpaired else e.outcome,
            "model": f"{e.model} (answered by {other})" if (other := _answered_by(e)) else e.model,
            "reason": e.reason or "",
            **_usage(e, e.id in unpaired),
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
            bad = render(
                request,
                "audit.html",
                rows=[],
                unreadable=0,
                day=None,
                times=MAX_RETRIES + 1,
                error=BAD_DATE,
            )
            bad.status_code = 400
            return bad
    read = AuditLog(default_audit_dir()).read(wanted)
    return render(
        request,
        "audit.html",
        rows=_rows(read.entries),
        unreadable=read.unreadable,
        day=raw,
        times=MAX_RETRIES + 1,
        error=None,
    )


def _pretty(value: dict[str, Any] | None) -> str | None:
    return None if value is None else json.dumps(value, indent=2, ensure_ascii=False)


@router.get("/audit/{entry_id}", response_class=HTMLResponse)
def audit_entry(request: Request, entry_id: str) -> HTMLResponse:
    if not ENTRY_ID.fullmatch(entry_id):
        raise HTTPException(status_code=404)
    entries = AuditLog(default_audit_dir()).entries()
    entry = next((e for e in entries if e.id == entry_id), None)
    if entry is None:
        raise HTTPException(status_code=404)
    return render(
        request,
        "audit_entry.html",
        entry=entry,
        usage=_usage(entry, entry in unpaired_sent(entries)),
        answered=(entry.response or {}).get("model"),
        times=MAX_RETRIES + 1,
        request_json=_pretty(entry.request),
        response_json=_pretty(entry.response),
    )
