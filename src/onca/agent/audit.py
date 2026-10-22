"""Append-only audit log of everything sent to, and received from, the model (M1b §4.4).

One JSON object per line, one file per UTC day under ``ONCA_DATA_DIR/audit``. Entries are
only ever appended; nothing in Onca rewrites or deletes them.
"""

from __future__ import annotations

import os
import uuid
from collections.abc import Callable
from datetime import UTC, date, datetime
from pathlib import Path
from typing import Any, Literal

from pydantic import BaseModel, ValidationError

from onca.config import data_dir

Command = Literal["report", "chat"]
Outcome = Literal["sent", "ok", "refused", "error", "blocked", "local"]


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
    request_entry: str | None = None


class AuditRead(BaseModel):
    entries: list[AuditEntry]
    unreadable: int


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
        request_entry: str | None = None,
    ) -> AuditEntry:
        now = self._clock()

        # Validate timezone awareness
        if now.tzinfo is None:
            raise ValueError("audit clock must return a timezone-aware datetime")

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
            request_entry=request_entry,
        )

        # Create directory with mode 0o700
        self.directory.mkdir(mode=0o700, parents=True, exist_ok=True)

        # Use UTC-aware date for filename
        day = now.astimezone(UTC).date()
        path = self.directory / f"{day.isoformat()}.jsonl"

        # Build line as bytes
        buf = (entry.model_dump_json() + "\n").encode("utf-8")

        # Open with atomic append semantics
        flags = os.O_WRONLY | os.O_APPEND | os.O_CREAT | getattr(os, "O_BINARY", 0)
        fd = os.open(str(path), flags, 0o600)
        try:
            # Check if file is non-empty and doesn't end with newline (torn write)
            if path.exists() and path.stat().st_size > 0:
                try:
                    with open(path, "rb") as f:
                        f.seek(-1, 2)
                        last_byte = f.read(1)
                        if last_byte and last_byte != b"\n":
                            # Prefix with newline to separate from torn line
                            buf = b"\n" + buf
                except OSError:
                    # If we can't read the last byte, proceed without prefix
                    pass

            # Write all bytes, handling short writes
            view = memoryview(buf)
            while view:
                n = os.write(fd, view)
                view = view[n:]
            os.fsync(fd)
        finally:
            os.close(fd)

        return entry

    def read(self, day: date | None = None) -> AuditRead:
        """Read audit entries, skipping malformed lines and unreadable files.

        Returns AuditRead with list of valid entries and count of unreadable lines/files.
        """
        if day is not None:
            files = [self.directory / f"{day.isoformat()}.jsonl"]
        else:
            files = sorted(self.directory.glob("*.jsonl")) if self.directory.exists() else []

        entries: list[AuditEntry] = []
        unreadable = 0

        for path in files:
            if not path.exists():
                continue

            try:
                data = path.read_bytes()
            except OSError:
                # File cannot be read
                unreadable += 1
                continue

            # Split on b"\n" only to avoid splitting on U+2028, U+2029, etc.
            for chunk in data.split(b"\n"):
                if not chunk or not chunk.strip():
                    continue
                try:
                    # Decode line as UTF-8 then parse as JSON
                    line = chunk.decode("utf-8")
                    entries.append(AuditEntry.model_validate_json(line))
                except (UnicodeDecodeError, ValidationError, ValueError):
                    # Line has invalid UTF-8 or malformed JSON
                    unreadable += 1

        return AuditRead(entries=entries, unreadable=unreadable)

    def entries(self, day: date | None = None) -> list[AuditEntry]:
        return self.read(day).entries

    def get(self, entry_id: str) -> AuditEntry | None:
        return next((e for e in self.entries() if e.id == entry_id), None)
