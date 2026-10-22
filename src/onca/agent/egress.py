"""The egress gate: the only path from Onca to the model (M1b §4).

Every request is scanned for protected identifiers, optionally previewed, written to the audit
log (a "sent" entry, before anything leaves), and only then handed to the model adapter. If the
audit write fails nothing is sent. The outcome is audited in a second entry. User chat text is
screened separately.
"""

from __future__ import annotations

import re
import unicodedata
from collections.abc import Callable, Iterator, Sequence
from typing import Any

from pydantic import BaseModel, ConfigDict, Field

from onca.agent.audit import AuditLog, Command, Outcome
from onca.agent.glossary import GlossaryEntry
from onca.agent.index import ComparisonIndex, TumourIndex
from onca.agent.model import ModelAdapter, ModelError, ModelRequest, ModelResponse
from onca.agent.pseudonyms import Pseudonyms
from onca.agent.summaries import AnalysisSummary
from onca.results import AnalysisResults

MAX_USER_CHARS = 4000
_TCGA_BARCODE = re.compile(r"(?<![A-Za-z0-9])TCGA[-._][A-Z0-9]{2}[-._][A-Z0-9]{4}", re.I)
_EMAIL = re.compile(r"\b[\w.+-]+@[\w-]+\.[\w.-]+\b")
_MONTH = (
    r"(?:jan(?:uary)?|feb(?:ruary)?|mar(?:ch)?|apr(?:il)?|may|june?|july?|aug(?:ust)?"
    r"|sep(?:t(?:ember)?)?|oct(?:ober)?|nov(?:ember)?|dec(?:ember)?)"
)
# Numeric guards keep Onca's own numbers ("wGII 0.31-0.45", "ploidy 2.5.10", "segments 1-2-10")
# from reading as dates. Two-digit-year dates need two-digit day and month ("03/04/61"); shorter
# forms ("3/4/61") are only caught next to a DOB keyword.
_L = r"(?<![\d.])"
_R = r"(?!\d|\.\d)"
_DATES = (
    re.compile(rf"{_L}\d{{1,2}}[/.-]\d{{1,2}}[/.-](?:19|20)\d{{2}}{_R}"),
    re.compile(rf"{_L}(?:19|20)\d{{2}}[-/.]\d{{1,2}}[-/.]\d{{1,2}}{_R}"),
    re.compile(rf"{_L}\d{{2}}[/.-]\d{{2}}[/.-]\d{{2}}{_R}"),
    re.compile(
        rf"\b\d{{1,2}}(?:st|nd|rd|th)?\s+(?:of\s+)?{_MONTH}\b\.?,?\s+(?:19|20)\d{{2}}\b", re.I
    ),
    re.compile(rf"\b{_MONTH}\b\.?\s+\d{{1,2}}(?:st|nd|rd|th)?,?\s+(?:19|20)\d{{2}}\b", re.I),
)
_DOB = re.compile(
    r"(?:\bDOB|\bd\.o\.b\.?|\bdate of birth|\bbirth ?date|\bborn)(?!\w).{0,20}?"
    rf"(?:\b(?:19|20)\d{{2}}\b|\b\d{{1,2}}[/.-]\d{{1,2}}\b|\b{_MONTH}\b)",
    re.I | re.S,
)
_SHORT_ID = 6  # identifiers at least this long match as substrings
_MIN_PROTECTED_DIGITS = 4  # shorter all-digit values are not protected (Onca's own numbers)
LABEL_COLLIDES = (
    "The sample label in this results.json matches Onca's own pseudonym for the sample, "
    "or is a long number, so it cannot be told apart from Onca's own text and every request "
    "would be blocked. Re-run `onca analyse` with a different sample label (rename the input "
    "file, or the sample in a multi-sample file). Nothing was sent."
)


class OutboundPayload(BaseModel):
    """Everything about an analysis that may be sent: typed and closed (extra='forbid')."""

    model_config = ConfigDict(extra="forbid")

    analysis: AnalysisSummary | None = None
    glossary: list[GlossaryEntry]
    index: list[TumourIndex] = Field(default_factory=list)
    analyses: dict[str, AnalysisSummary] = Field(default_factory=dict)
    comparison: ComparisonIndex | None = None


class EgressBlocked(Exception):
    """Nothing was sent. The message says why, without repeating the blocked text."""


class Sent(BaseModel):
    response: ModelResponse
    audit_id: str


def _norm(text: str) -> str:
    return unicodedata.normalize("NFKC", text).casefold()


_JSON_ESCAPE = re.compile(r'\\(?:u([0-9a-fA-F]{4})|(["\\/bfnrt]))')
_SIMPLE_ESCAPES = {
    '"': '"',
    "\\": "\\",
    "/": "/",
    "b": "\b",
    "f": "\f",
    "n": "\n",
    "r": "\r",
    "t": "\t",
}
_MAX_UNESCAPE_PASSES = 4


def _unescape_once(text: str) -> str:
    def replace(m: re.Match[str]) -> str:
        return chr(int(m.group(1), 16)) if m.group(1) else _SIMPLE_ESCAPES[m.group(2)]

    out = _JSON_ESCAPE.sub(replace, text)
    # Join escaped surrogate pairs (emoji) into the real character.
    return out.encode("utf-16", "surrogatepass").decode("utf-16", "replace")


def _views(text: str) -> list[str]:
    """The text plus its JSON-unescaped forms (repeated, for text encoded more than once),
    each NFKC-normalised and casefolded."""
    seen = [text]
    for _ in range(_MAX_UNESCAPE_PASSES):
        nxt = _unescape_once(seen[-1])
        if nxt == seen[-1]:
            break
        seen.append(nxt)
    return [_norm(v) for v in seen]


def _id_pattern(identifier: str) -> re.Pattern[str]:
    raw = re.escape(_norm(identifier))
    if len(identifier) >= _SHORT_ID:
        return re.compile(raw)
    return re.compile(rf"(?<![A-Za-z0-9]){raw}(?![A-Za-z0-9])")


def _hits(patterns: list[re.Pattern[str]], text: str) -> bool:
    return any(p.search(v) for v in _views(text) for p in patterns)


def _strings(node: Any) -> Iterator[str]:
    """Every decoded string in a JSON-like structure: dict keys and values, list items."""
    if isinstance(node, str):
        yield node
    elif isinstance(node, dict):
        for k, v in node.items():
            yield from _strings(k)
            yield from _strings(v)
    elif isinstance(node, list | tuple):
        for v in node:
            yield from _strings(v)
    elif isinstance(node, int | float) and not isinstance(node, bool):
        yield str(node)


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
        self.requests_sent = 0  # "sent" entries recorded, i.e. calls made or about to be
        self.unrecorded_outcomes = 0  # calls whose response entry could not be written
        self._identifiers: set[str] = set()  # never in any request
        self._label_words: set[str] = set()  # plain-word labels: screened in user text only
        # Comparison tumour labels: screened in user text as whole, case-sensitive tokens;
        # a label that is not a plain word is also blocked in requests (in any case).
        self._tumour_labels: set[str] = set()
        self._tumour_keys: list[str] = []
        self._request_identifiers: set[str] = set()

    def protect(self, *values: str) -> None:
        """Register values that must never leave. Purely alphabetic values are plain words
        (screened in user text only); everything else is an identifier (blocked in requests).
        Purely numeric values under 4 characters are ignored: they would collide with Onca's
        own numbers, and a label never enters a request by construction (summaries are built
        from typed fields)."""
        for value in values:
            if not value or (value.isdigit() and len(value) < _MIN_PROTECTED_DIGITS):
                continue
            if value.isalpha():
                self._label_words.add(value)
            else:
                self._identifiers.add(value)

    def protect_tumour_label(self, label: str, keys: Sequence[str]) -> None:
        """Register a comparison tumour label that may identify someone. User text holding it
        as a whole token, in the same case, is blocked with a message naming the letter keys
        to use instead (`keys`). A label that is not purely alphabetic is also blocked in every
        request, in any case, like any identifier."""
        if not label:
            return
        self._tumour_labels.add(label)
        self._tumour_keys = list(keys)
        if not label.isalpha() and not (label.isdigit() and len(label) < _MIN_PROTECTED_DIGITS):
            self._request_identifiers.add(label)

    def _names_tumour(self, text: str) -> bool:
        plain = unicodedata.normalize("NFKC", text)
        return any(
            re.search(
                rf"(?<![A-Za-z0-9]){re.escape(unicodedata.normalize('NFKC', x))}"
                r"(?![A-Za-z0-9])",
                plain,
            )
            for x in self._tumour_labels
        )

    def protect_results(self, results: AnalysisResults) -> None:
        """Protect a results file's identifiers. A sample label that would collide with Onca's
        own request text (the pseudonym ``sample_1``, or a long number that could match Onca's
        numbers) would block every request with no remedy, so it is refused up front."""
        label = results.sample_label
        identifier = bool(label) and not label.isalpha()  # plain words never block requests
        if identifier and (
            (label.isdigit() and len(label) >= _MIN_PROTECTED_DIGITS)
            or _id_pattern(label).search(_norm(Pseudonyms.SAMPLE))
        ):
            raise EgressBlocked(LABEL_COLLIDES)
        self.protect(label, results.input_sha256, results.input_sha256[:12])
        self.protect(*(r.result_id for r in results.tool_results.values()))
        self.protect(*(c.source_result_id for c in results.reference_comparisons))

    def record_local(self, command: Command, text: str) -> None:
        """Audit something done on this machine only (nothing was sent to the model)."""
        self._audit.record(command, "none", "local", reason=text)

    def _block(self, command: Command, model: str, reason: str) -> EgressBlocked:
        self._audit.record(command, model, "blocked", reason=reason)
        return EgressBlocked(reason)

    def _patterns(self) -> list[re.Pattern[str]]:
        return [_id_pattern(i) for i in self._identifiers]

    def screen_user_text(self, command: Command, text: str) -> None:
        reason: str | None = None
        folded = _norm(text)
        if len(text) > MAX_USER_CHARS:
            reason = f"The message is longer than {MAX_USER_CHARS} characters."
        elif self._names_tumour(text):
            keys = ", ".join(f"tumour {k}" for k in self._tumour_keys)
            reason = (
                "The message contains a tumour label; refer to the tumours by letter instead: "
                f"{keys}."
            )
        elif _hits(self._patterns(), text) or any(
            re.search(rf"(?<!\w){re.escape(_norm(w))}(?!\w)", folded) for w in self._label_words
        ):
            reason = "The message contains the sample name or an input file name or path."
        elif _TCGA_BARCODE.search(text):
            reason = "The message contains a TCGA patient barcode."
        elif _EMAIL.search(text):
            reason = "The message contains an email address."
        elif _DOB.search(text) or any(d.search(text) for d in _DATES):
            reason = "The message contains what looks like a date of birth or a date."
        if reason is not None:
            raise self._block(command, "none", reason + " Nothing was sent; please rephrase.")

    def send(self, command: Command, request: ModelRequest) -> Sent:
        body = request.model_dump(mode="json")
        # The request that is scanned, previewed, audited and sent is this one snapshot.
        outbound = ModelRequest.model_validate(body)
        patterns = self._patterns() + [_id_pattern(i) for i in self._request_identifiers]
        content = [body["system"], body["messages"], body["tools"]]
        if any(_hits(patterns, s) for s in _strings(content)):
            raise self._block(
                command,
                outbound.model,
                "Blocked: the request contained a protected identifier (sample name, input "
                "hash, file path or result ID). Nothing was sent.",
            )
        if self._confirm is not None and not self._confirm(outbound.model_copy(deep=True)):
            raise self._block(command, outbound.model, "Not sent: declined at preview.")
        # Audit before sending: if this write fails the exception propagates and nothing is sent.
        pending = self._audit.record(command, outbound.model, "sent", request=body)
        self.requests_sent += 1
        try:
            response = self._adapter.complete(outbound)
        except ModelError as exc:
            self._record_outcome(
                command, outbound.model, "error", reason=str(exc), request_entry=pending.id
            )
            raise
        except BaseException as exc:
            self._record_outcome(
                command,
                outbound.model,
                "error",
                reason=type(exc).__name__,
                request_entry=pending.id,
            )
            raise
        entry = self._record_outcome(
            command,
            outbound.model,
            "refused" if response.stop_reason == "refusal" else "ok",
            response=response.model_dump(mode="json"),
            request_id=response.request_id,
            input_tokens=response.input_tokens,
            output_tokens=response.output_tokens,
            request_entry=pending.id,
        )
        return Sent(response=response, audit_id=entry.id)

    def _record_outcome(self, command: Command, model: str, outcome: Outcome, **kw: Any) -> Any:
        """Write the response entry; if that fails after the call, count it and re-raise."""
        try:
            return self._audit.record(command, model, outcome, **kw)
        except BaseException:
            self.unrecorded_outcomes += 1
            raise
