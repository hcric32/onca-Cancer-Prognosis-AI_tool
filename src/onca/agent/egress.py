"""The egress gate: the only path from Onca to the model (M1b §4).

Every request is scanned for protected identifiers, optionally previewed, written to the audit
log (a "sent" entry, before anything leaves), and only then handed to the model adapter. If the
audit write fails nothing is sent. The outcome is audited in a second entry. User chat text is
screened separately.
"""

from __future__ import annotations

import json
import re
from collections.abc import Callable

from pydantic import BaseModel, ConfigDict

from onca.agent.audit import AuditLog, Command
from onca.agent.glossary import GlossaryEntry
from onca.agent.model import ModelAdapter, ModelError, ModelRequest, ModelResponse
from onca.agent.summaries import AnalysisSummary
from onca.results import AnalysisResults

MAX_USER_CHARS = 4000
_TCGA_BARCODE = re.compile(r"\bTCGA-[A-Z0-9]{2}-[A-Z0-9]{4}\b", re.I)
_EMAIL = re.compile(r"\b[\w.+-]+@[\w-]+\.[\w.-]+\b")
_DATE = re.compile(r"\b\d{1,2}[/.-]\d{1,2}[/.-](?:19|20)\d{2}\b")
_DOB = re.compile(r"\b(?:DOB|date of birth|born)\b\W{0,3}\d", re.I)


class OutboundPayload(BaseModel):
    """Everything about an analysis that may be sent: typed and closed (extra='forbid')."""

    model_config = ConfigDict(extra="forbid")

    analysis: AnalysisSummary
    glossary: list[GlossaryEntry]


class EgressBlocked(Exception):
    """Nothing was sent. The message says why, without repeating the blocked text."""


class Sent(BaseModel):
    response: ModelResponse
    audit_id: str


def _identifier_like(value: str) -> bool:
    return len(value) >= 6 and any(ch.isdigit() or ch in "-_/\\.:" for ch in value)


class EgressGate:
    def __init__(
        self,
        adapter: ModelAdapter,
        audit: AuditLog,
        *,
        confirm: Callable[[ModelRequest], bool] | None = None,
    ) -> None:
        self._adapter = adapter
        self._audit = audit
        self._confirm = confirm
        self._identifiers: set[str] = set()  # never in any request
        self._label_words: set[str] = set()  # plain-word labels: screened in user text only

    def protect(self, *values: str) -> None:
        for value in values:
            if not value:
                continue
            if _identifier_like(value):
                self._identifiers.add(value)
            else:
                self._label_words.add(value)

    def protect_results(self, results: AnalysisResults) -> None:
        self.protect(results.sample_label, results.input_sha256)
        self.protect(*(r.result_id for r in results.tool_results.values()))
        self.protect(*(c.source_result_id for c in results.reference_comparisons))

    def _block(self, command: Command, model: str, reason: str) -> EgressBlocked:
        self._audit.record(command, model, "blocked", reason=reason)
        return EgressBlocked(reason)

    def screen_user_text(self, command: Command, text: str) -> None:
        reason: str | None = None
        lowered = text.lower()
        if len(text) > MAX_USER_CHARS:
            reason = f"The message is longer than {MAX_USER_CHARS} characters."
        elif any(i.lower() in lowered for i in self._identifiers) or any(
            re.search(rf"\b{re.escape(w.lower())}\b", lowered) for w in self._label_words
        ):
            reason = "The message contains the sample name or an input file name or path."
        elif _TCGA_BARCODE.search(text):
            reason = "The message contains a TCGA patient barcode."
        elif _EMAIL.search(text):
            reason = "The message contains an email address."
        elif _DOB.search(text) or _DATE.search(text):
            reason = "The message contains what looks like a date of birth or a date."
        if reason is not None:
            raise self._block(command, "none", reason + " Nothing was sent; please rephrase.")

    def send(self, command: Command, request: ModelRequest) -> Sent:
        body = request.model_dump(mode="json")
        blob = json.dumps(body)
        if any(i in blob for i in self._identifiers):
            raise self._block(
                command,
                request.model,
                "Blocked: the request contained a protected identifier (sample name, input "
                "hash, file path or result ID). Nothing was sent.",
            )
        if self._confirm is not None and not self._confirm(request):
            raise self._block(command, request.model, "Not sent: declined at preview.")
        # Audit before sending: if this write fails the exception propagates and nothing is sent.
        pending = self._audit.record(command, request.model, "sent", request=body)
        try:
            response = self._adapter.complete(request)
        except ModelError as exc:
            self._audit.record(
                command, request.model, "error", reason=str(exc), request_entry=pending.id
            )
            raise
        entry = self._audit.record(
            command,
            request.model,
            "refused" if response.stop_reason == "refusal" else "ok",
            response=response.model_dump(mode="json"),
            request_id=response.request_id,
            input_tokens=response.input_tokens,
            output_tokens=response.output_tokens,
            request_entry=pending.id,
        )
        return Sent(response=response, audit_id=entry.id)
