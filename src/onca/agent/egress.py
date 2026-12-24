"""The egress gate: the only path from Onca to the model (M1b §4).

Every request is scanned for protected identifiers, optionally previewed, written to the audit
log (a "sent" entry, before anything leaves), and only then handed to the model adapter. If the
audit write fails nothing is sent. The outcome is audited in a second entry. User chat text is
screened separately.
"""

from __future__ import annotations

import json
import re
import unicodedata
from collections.abc import Callable, Iterator, Sequence
from functools import cache
from itertools import permutations
from pathlib import Path
from typing import Any

from pydantic import BaseModel, ConfigDict, Field

from onca.agent.audit import AuditLog, Command, Outcome
from onca.agent.glossary import GlossaryEntry
from onca.agent.index import ComparisonIndex, TumourIndex
from onca.agent.model import ModelAdapter, ModelError, ModelRequest, ModelResponse
from onca.agent.pseudonyms import Pseudonyms
from onca.agent.summaries import TCGA_CODES, AnalysisSummary
from onca.annotation import gene_panel
from onca.genome import GenomeBuild
from onca.results import AnalysisResults
from onca.tools.registry import default_tools

MAX_USER_CHARS = 4000
_TCGA_BARCODE = re.compile(r"(?<![A-Za-z0-9])TCGA[-._][A-Z0-9]{2}[-._][A-Z0-9]{4}", re.I)
# The same barcode typed with spaces. A digit is needed in one of the two parts, and OV is a
# TCGA cohort, so questions about TCGA cohorts pass.
_TCGA_SPACED = re.compile(
    r"(?<![a-z0-9])tcga[-._\s]{1,3}(?!ov\b)(?=[a-z0-9]{0,2}[-._\s]{0,3}[a-z0-9]{0,3}\d)"
    r"([a-z0-9]{2})[-._\s]{1,3}([a-z0-9]{4})(?![a-z0-9])"
)
# "How common in TCGA is TP53 loss?" has the same shape: a short word, then a gene, a signature,
# a year, a rank or a round number. Anything else after the word still reads as a barcode.
_SHORT_WORDS = frozenset(
    [
        "am",
        "an",
        "as",
        "at",
        "be",
        "by",
        "do",
        "he",
        "if",
        "in",
        "is",
        "it",
        "me",
        "my",
        "no",
        "of",
        "on",
        "or",
        "so",
        "to",
        "up",
        "us",
        "we",
    ]
)
_NOT_A_PARTICIPANT = re.compile(r"cx\d\d|20[012]\d|\d\d(?:st|nd|rd|th)|[1-9]000")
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
    "The sample label in this results.json also occurs in Onca's own text (such as a result "
    "number or an arm name), or is a long number, so the two cannot be told apart and requests "
    "are blocked. Give the sample a longer name of its own, such as the study name and the "
    "sample number: rename the input file, or the sample in a multi-sample file, then re-run "
    "`onca analyse` (and `onca compare`, for a comparison). Nothing was sent."
)
TUMOUR_LABEL_COLLIDES = (
    "A tumour label in this comparison also occurs in Onca's own text (such as a result number "
    "or an arm name), so the two cannot be told apart and requests are blocked. Compare the "
    "tumours again with longer labels, or with primary, met or relapse. Nothing was sent."
)
# Names Onca gives its own results, re-runs and lookups (r1, x1, e1), and arm names.
_ONCA_NAME = re.compile(r"[rxe]\d+|(?:\d{1,2}|x)[pq]")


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


# Every kind of hyphen and dash reads as "-"; invisible characters are dropped.
_SAME_CHARS: dict[int, str | None] = {
    **dict.fromkeys((*range(0x2010, 0x2016), 0x2212, 0xFE58, 0xFE63, 0xFF0D), "-"),
    **dict.fromkeys((0xAD, 0x200B, 0x200C, 0x200D, 0x2060, 0xFEFF)),
}


def _norm(text: str) -> str:
    return unicodedata.normalize("NFKC", text).casefold().translate(_SAME_CHARS)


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


# Words that say what a sample or file is, not whose it is.
_GENERIC_WORDS = frozenset(
    {
        "sample",
        "tumour",
        "tumor",
        "normal",
        "blood",
        "primary",
        "met",
        "mets",
        "metastasis",
        "metastatic",
        "recurrence",
        "relapse",
        "before",
        "after",
        "baseline",
        "copy",
        "number",
        "segment",
        "segments",
        "seg",
        "mutation",
        "mutations",
        "somatic",
        "snv",
        "snvs",
        "calls",
        "data",
        "input",
        "results",
        "file",
        "ascat",
        "facets",
        "purple",
        "cnvkit",
        "battenberg",
        "maf",
        "vcf",
        "hg",
        "grch",
    }
)
_LOOSE_MIN = 4  # letters and digits a label needs before other separators are also matched


@cache
def _genes() -> frozenset[str]:
    return frozenset(g.gene.casefold() for g in gene_panel(GenomeBuild.GRCH38))


def _spaced_barcode(folded: str) -> bool:
    return any(
        not (m[1] in _SHORT_WORDS and (m[2] in _genes() or _NOT_A_PARTICIPANT.fullmatch(m[2])))
        for m in _TCGA_SPACED.finditer(folded)
    )


# File names made only of these (and of generic words) say nothing about whose the file is, and
# they are needed in ordinary questions.
_COMMON_STEMS = frozenset(
    [
        "all",
        "and",
        "the",
        "my",
        "our",
        "this",
        "new",
        "old",
        "test",
        "demo",
        "example",
        "final",
        "run",
        "output",
        "patient",
        "patients",
        "case",
        "cancer",
        "analysis",
        "arm",
        "arms",
        "gene",
        "genes",
        "chromosome",
        "chromosomes",
        "chr",
        "genome",
        "wgs",
        "wes",
        "profile",
        "ploidy",
        "purity",
        "gain",
        "gains",
        "loss",
        "losses",
        "loh",
        "wgd",
        "amplification",
        "deletion",
        "region",
        "regions",
        "panel",
        "figure",
        "report",
        "comparison",
        "compare",
        "tcga",
    ]
)
_STEM_TERM = re.compile(r"(?:chr)?(?:\d{1,2}|x|y)[pq]?|hg(?:18|19|38)|grch3[678]|cx\d{1,2}")


def _ordinary_part(part: str) -> bool:
    return (
        part in _GENERIC_WORDS
        or part in _COMMON_STEMS
        or part in _genes()
        or part.upper() in TCGA_CODES
        or _STEM_TERM.fullmatch(part) is not None
    )


def _ordinary_stem(stem: str) -> bool:
    """Whether a file's name before its ending is too short or too ordinary to screen questions
    for: under 3 characters, or made only of arm names, genes, TCGA types, builds and common
    words. The whole file name is screened all the same."""
    folded = _norm(stem)
    parts = [p for p in re.split(r"[\W_]+", folded) if p]
    digits = sum(c.isdigit() for p in parts for c in p if p.isdigit())
    return len(folded) < 3 or folded in _genes() or (digits < 3 and all(map(_ordinary_part, parts)))


def _tokens(label: str) -> list[str]:
    return re.findall(r"[^\W\d_]+|\d+", _norm(label))


def is_generic(label: str) -> bool:
    """Whether a label is only descriptive words, with at most one digit ("primary_tumour_1")."""
    tokens = _tokens(label)
    digits = sum(len(t) for t in tokens if t.isdigit())
    return digits < 2 and all(t.isdigit() or t in _GENERIC_WORDS for t in tokens)


def _typed_pattern(label: str) -> re.Pattern[str]:
    """A label as a person may type it: as a whole name in any case, with other separators or
    none ("PT-0042", "pt 0042"), with its words reversed ("Smith_John", "John Smith"), or, when
    it ends in a digit, with letters after it ("P-12b")."""
    folded = _norm(label)
    tokens = _tokens(label)
    forms = [re.escape(folded)]
    if len(tokens) > 1 and sum(map(len, tokens)) >= _LOOSE_MIN and not is_generic(label):
        words = sum(not t.isdigit() for t in tokens)
        orders = permutations(tokens) if words > 1 and len(tokens) <= 3 else [tokens]
        forms += [r"[\W_]{0,3}".join(map(re.escape, order)) for order in orders]
    mixed = any(c.isalpha() for c in folded) and folded[-1:].isdigit()
    end = r"(?!\d)" if mixed else r"(?![^\W_])"
    return re.compile(rf"(?<![^\W_])(?:{'|'.join(forms)}){end}")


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


WITHHELD = "[text withheld: this analysis was opened from a results file]"
ANALYSIS_MARK = "\n<analysis>\n"  # what follows it in the instructions is the analysis
IMPORTED_FILE = "imported.json"  # beside results.json when it was opened from a results file
_LABEL_WORDS_MAX = 3
_SENTENCE_END = re.compile(r"(?<=[.;:!?])\s+|\n+")


def imported_texts(results_path: Path) -> set[str]:
    """The written text in an imported analysis (results.json and its evidence): every string of
    more than three words, whole and by sentence. Onca's own tool titles are not included."""
    folder = results_path.parent
    if not (folder / IMPORTED_FILE).is_file():
        return set()
    found: set[str] = set()
    for path in [results_path, *sorted((folder / "evidence").glob("*.json"))]:
        for text in _strings(json.loads(path.read_text(encoding="utf-8"))):
            found.update(p.strip() for p in (text, *_SENTENCE_END.split(text)))
    titles = {tool.title for tool in default_tools()}
    return {t for t in found if len(t.split()) > _LABEL_WORDS_MAX and t not in titles}


def _withhold(node: Any, texts: Sequence[str]) -> Any:
    if isinstance(node, str):
        for text in texts:
            node = node.replace(text, WITHHELD)
        return node
    if isinstance(node, dict):
        return {_withhold(k, texts): _withhold(v, texts) for k, v in node.items()}
    return [_withhold(v, texts) for v in node] if isinstance(node, list) else node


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
        # The user's names for files and mutation samples: screened in user text only, since
        # nothing sent is built from them.
        self._client_names: set[str] = set()
        self._typed_labels: set[str] = set()  # sample labels, screened as people type them
        # Comparison tumour labels: screened in user text as whole tokens, in any case;
        # a label that is not a plain word is also blocked in requests (in any case).
        self._tumour_labels: set[str] = set()
        self._tumour_keys: list[str] = []
        self._request_identifiers: set[str] = set()
        self._withheld: list[str] = []  # an imported analysis's text, taken out of requests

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
        as a whole token, in any case, is blocked with a message naming the letter keys
        to use instead (`keys`). A label that is not purely alphabetic is also blocked in every
        request, in any case, like any identifier."""
        if not label:
            return
        self._tumour_labels.add(label)
        self._tumour_keys = list(keys)
        if not label.isalpha() and not (label.isdigit() and len(label) < _MIN_PROTECTED_DIGITS):
            self._request_identifiers.add(label)

    def _names_tumour(self, text: str) -> bool:
        folded = _norm(text)
        return any(_typed_pattern(x).search(folded) for x in self._tumour_labels)

    def protect_results(self, results: AnalysisResults) -> None:
        """Protect a results file's identifiers. A sample label that would collide with Onca's
        own request text (the pseudonym ``sample_1``, or a long number that could match Onca's
        numbers) would block every request with no remedy, so it is refused up front."""
        label = results.sample_label
        identifier = bool(label) and not label.isalpha()  # plain words never block requests
        if identifier and (
            (label.isdigit() and len(label) >= _MIN_PROTECTED_DIGITS)
            or _ONCA_NAME.fullmatch(_norm(label))
            or _id_pattern(label).search(_norm(Pseudonyms.SAMPLE))
        ):
            raise EgressBlocked(LABEL_COLLIDES)
        self.protect(label, results.input_sha256, results.input_sha256[:12])
        if label in self._identifiers:
            self._typed_labels.add(label)
        self.protect(*(r.result_id for r in results.tool_results.values()))
        self.protect(*(c.source_result_id for c in results.reference_comparisons))

    def withhold_imported(self, results_path: Path) -> None:
        """Take an imported analysis's written text out of every request: anyone may have written
        it. Its numbers and calls are still sent."""
        texts = {*self._withheld, *imported_texts(results_path)}
        for _ in range(2):  # as it also appears inside JSON text, and JSON within that
            texts |= {json.dumps(t, ensure_ascii=a)[1:-1] for t in texts for a in (True, False)}
        self._withheld = sorted(texts, key=lambda t: (-len(t), t))

    def protect_client_names(self, files: Sequence[str], samples: Sequence[str]) -> None:
        """Screen user text for the user's own file names and other sample names (a mutation
        file's barcode). Generic ones ("segments.tsv", "TUMOR") are ordinary words in a question,
        so only a generic file's full name is screened, as with a stem that is too short or too
        ordinary (see _ordinary_stem)."""
        self.protect(*(f for f in files if "." in f))
        stems = [f.split(".")[0] for f in files]
        # "my.Smith.seg": the first part says nothing, so the rest is screened with it.
        stems += [f.rpartition(".")[0] for f in files if _ordinary_stem(f.split(".")[0])]
        for name in [*(s for s in stems if not _ordinary_stem(s)), *samples]:
            short_number = name.isdigit() and len(name) < _MIN_PROTECTED_DIGITS
            if not short_number and not is_generic(name):
                self._client_names.add(name)

    def _label_collision(self, strings: Sequence[str]) -> str | None:
        """The remedy when a sample or tumour label occurs in text to be sent, else None."""
        for labels, remedy in (
            (self._typed_labels, LABEL_COLLIDES),
            (self._request_identifiers, TUMOUR_LABEL_COLLIDES),
        ):
            patterns = [_id_pattern(x) for x in labels]
            if any(_hits(patterns, s) for s in strings):
                return remedy
        return None

    def refuse_colliding_labels(self, text: str) -> None:
        """Refuse a session whose own text holds a protected label: every request would be
        blocked, so say so, with the remedy, before the first question."""
        if (remedy := self._label_collision([text])) is not None:
            raise EgressBlocked(remedy)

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
            _typed_pattern(w).search(folded)
            for w in self._label_words | self._typed_labels | self._client_names
        ):
            reason = "The message contains the sample name or an input file name or path."
        elif _TCGA_BARCODE.search(text) or _spaced_barcode(folded):
            reason = "The message contains a TCGA patient barcode."
        elif _EMAIL.search(text):
            reason = "The message contains an email address."
        elif _DOB.search(text) or any(d.search(text) for d in _DATES):
            reason = "The message contains what looks like a date of birth or a date."
        if reason is not None:
            raise self._block(command, "none", reason + " Nothing was sent; please rephrase.")

    def send(self, command: Command, request: ModelRequest) -> Sent:
        body = request.model_dump(mode="json")
        if self._withheld:
            # Only the analysis part of the instructions, so a file cannot delete Onca's rules;
            # the model's own turns must go back unchanged.
            rules, mark, analysis = body["system"].partition(ANALYSIS_MARK)
            body["system"] = rules + mark + _withhold(analysis, self._withheld)
            body["messages"] = [
                _withhold(m, self._withheld) if m.get("role") == "user" else m
                for m in body["messages"]
            ]
        # The request that is scanned, previewed, audited and sent is this one snapshot.
        outbound = ModelRequest.model_validate(body)
        patterns = self._patterns() + [_id_pattern(i) for i in self._request_identifiers]
        content = [body["system"], body["messages"], body["tools"]]
        if any(_hits(patterns, s) for s in _strings(content)):
            raise self._block(
                command,
                outbound.model,
                self._label_collision(list(_strings(content)))
                or "Blocked: the request contained a protected identifier (sample name, input "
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
