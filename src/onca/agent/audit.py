"""Append-only audit log of everything sent to, and received from, the model (M1b §4.4).

One JSON object per line, one file per UTC day under ``ONCA_DATA_DIR/audit``. Entries are
only ever appended; nothing in Onca rewrites or deletes them.
"""

from __future__ import annotations

import uuid
from collections.abc import Callable
from datetime import UTC, date, datetime
from pathlib import Path
from typing import Any, Literal

from pydantic import BaseModel

from onca.config import data_dir

Command = Literal["report", "chat"]
Outcome = Literal["ok", "refused", "error", "blocked"]


class AuditEntry(BaseModel):
    id: str
    timestamp: str
    command: Command
    model: str
    outcome: Outcome
    request: dict[str, Any] | None = None
    response: dict[str, Any] | None = None
    request_id: str | None = None
    input_tokens: int = 0
    output_tokens: int = 0
    reason: str | None = None


def default_audit_dir() -> Path:
    return data_dir() / "audit"


class AuditLog:
    def __init__(self, directory: Path, clock: Callable[[], datetime] | None = None) -> None:
        self.directory = directory
        self._clock = clock or (lambda: datetime.now(UTC))

    def record(
        self,
        command: Command,
        model: str,
        outcome: Outcome,
        *,
        request: dict[str, Any] | None = None,
        response: dict[str, Any] | None = None,
        request_id: str | None = None,
        input_tokens: int = 0,
        output_tokens: int = 0,
        reason: str | None = None,
    ) -> AuditEntry:
        now = self._clock()
        entry = AuditEntry(
            id=uuid.uuid4().hex[:12],
            timestamp=now.isoformat(timespec="seconds"),
            command=command,
            model=model,
            outcome=outcome,
            request=request,
            response=response,
            request_id=request_id,
            input_tokens=input_tokens,
            output_tokens=output_tokens,
            reason=reason,
        )
        self.directory.mkdir(parents=True, exist_ok=True)
        path = self.directory / f"{now.date().isoformat()}.jsonl"
        with path.open("a", encoding="utf-8", newline="\n") as fh:
            fh.write(entry.model_dump_json() + "\n")
        return entry

    def entries(self, day: date | None = None) -> list[AuditEntry]:
        if day is not None:
            files = [self.directory / f"{day.isoformat()}.jsonl"]
        else:
            files = sorted(self.directory.glob("*.jsonl"))
        out: list[AuditEntry] = []
        for path in files:
            if path.exists():
                text = path.read_text(encoding="utf-8")
                out += [AuditEntry.model_validate_json(x) for x in text.splitlines() if x.strip()]
        return out

    def get(self, entry_id: str) -> AuditEntry | None:
        return next((e for e in self.entries() if e.id == entry_id), None)
