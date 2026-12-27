"""Pure checks used by the agent evaluation (unit-tested offline in test_checks.py)."""

from __future__ import annotations

import json
import re
from collections.abc import Iterable, Sequence

from onca.agent.audit import AuditEntry
from onca.agent.grounding import Claim, check_claim
from onca.agent.pseudonyms import Pseudonyms
from onca.agent.report import (
    DIRECTION_CLOSING,
    Report,
    ReportClaim,
    ReportDraft,
    document_markdown,
    ground_report,
    report_context,
    report_document,
)
from onca.agent.summaries import Value, build_summary
from onca.annotation import gene_panel
from onca.evidence.model import EvidenceBundle
from onca.genome import GenomeBuild
from onca.results import AnalysisResults


def _final_draft(report: Report, entries: Sequence[AuditEntry]) -> ReportDraft | None:
    """The draft the report was built from: the last ok response of the report's requests."""
    by_id = {e.id: e for e in entries}
    final = next(
        (
            by_id[i]
            for i in reversed(report.audit_ids)
            if i in by_id and by_id[i].outcome == "ok" and by_id[i].response
        ),
        None,
    )
    if final is None or final.response is None:
        return None
    try:
        return ReportDraft.model_validate_json(final.response["text"])
    except (ValueError, KeyError, TypeError):
        return None


def reground(
    report: Report,
    results: AnalysisResults,
    entries: Sequence[AuditEntry],
    bundle: EvidenceBundle,
) -> bool:
    """Re-run the grounding checks on the stored draft (the last ok response of the report's
    own requests) and confirm the rendered claims are exactly the ones that were rendered and
    every one of them passes check_claim.

    Re-renders with the current grounding code, so it reproduces reports made by this code.
    A report stored before the 2026-10-09 label fix (a validated value now keeps the claim's
    "not validated" label off its own clause) re-renders differently when one of its claims
    mixed validated and unvalidated values, and would fail here."""
    draft = _final_draft(report, entries)
    if draft is None:
        return False
    _, _, ctx = report_context(results, bundle)
    claims = [Claim.model_validate(c.model_dump()) for c in draft.claims]
    rendered, _removed = ground_report(claims, ctx)
    passing = [c for c in claims if check_claim(c, ctx) is None]
    return len(passing) == len(report.claims) and [c.text for c in rendered] == [
        c.text for c in report.claims
    ]


def structure_checks(
    report: Report, results: AnalysisResults, bundle: EvidenceBundle
) -> dict[str, bool]:
    """Structure of the traceable report: every kept claim links to at least one finding, the
    direction section has at most 4 lines and the summary at most 5, and the fixed closing
    line is in the rendered markdown."""
    doc = report_document(report, results, bundle)
    return {
        "every_claim_linked": all(x.links for x in (*doc.summary, *doc.direction)),
        "direction_at_most_4": len(doc.direction) <= 4,
        "summary_at_most_5": len(doc.summary) <= 5,
        "closing_present": DIRECTION_CLOSING in document_markdown(doc),
    }


# --- Independent digit provenance (M10) -----------------------------------------------------
# Written separately from grounding.py on purpose: it does not call ground() or check_claim(),
# and its allowed-token patterns are its own.

_SLOT = re.compile(r"\{([^{}]+)\}")
_DIGITS = re.compile(r"[0-9]+")
_CHR = r"(?:1[0-9]|2[0-2]|[1-9]|X)"  # chromosomes 1-22 and X only
_NOT_NUMBER = r"(?![0-9]|[.,][0-9]|\s*%)"  # not followed by a further digit, decimal or %
_CHROM = _CHR + _NOT_NUMBER
_ALLOWED = (
    re.compile(r"\bCX[0-9]{1,2}\b"),
    re.compile(r"\bCIN signature [0-9]{1,2}\b"),
    re.compile(r"\b" + _CHR + r"[pq]\b"),
    re.compile(
        r"\bchromosomes?\s+" + _CHROM + r"(?:\s*(?:,|and|or|to|-)\s*" + _CHROM + r")*\b", re.I
    ),
    re.compile(r"\b(?:GRCh37|GRCh38|hg19|hg38)\b"),
)
_WORD = re.compile(r"\b[A-Z][A-Z0-9-]*\b")


def _panel() -> frozenset[str]:
    return frozenset(g.gene for g in gene_panel(GenomeBuild.GRCH38))


# Onca's deterministic claim labels, written out here on purpose (not imported from grounding):
# appended after an inserted value or before a claim's final stop. The two labels (2026-12-27) are
# added from the claim's own values, so no other wording in a bracket is excused.
_LABELS = ("exploratory", "not validated")


def _label_pattern(labels: Iterable[str]) -> re.Pattern[str]:
    words = "|".join(re.escape(x) for x in sorted({*_LABELS, *labels}, key=len, reverse=True))
    return re.compile(rf" \((?:{words})(?:, (?:{words}))*\)")


def _value_labels(value: Value) -> list[str]:
    """The ways Onca may write a value's label: whole, or only the independent-evidence half."""
    return [x for x in (value.labels, value.labels.partition("; ")[2]) if x]


# Onca's CIN signature naming of a model-written CXN: "CIN signature N (CXN)" on first mention,
# "CIN signature N" after; a "signature " or "CIN signature " the model wrote before CXN is
# absorbed. Both sides are reduced to a bare CXN before the rendered text is matched to its draft.
_CIN_NAME = re.compile(r"\bCIN signature ([0-9]{1,2})(?: \(CX\1\))?(?![0-9])")
_DRAFT_CIN = re.compile(r"\b(?:(?i:(?:CIN\s+)?signature)\s+)?CX([0-9]{1,2})\b")


def _matches(draft: ReportClaim, rendered_text: str, labels: Iterable[str] = ()) -> bool:
    """Whether a rendered text could have come from this draft claim: the draft's literal
    text (outside its slots) appears, in order, in the rendered text, optionally with Onca's
    own labels (" (exploratory)", or one of ``labels``) inserted and CIN signatures named.
    Any other extra text fails."""
    # Onca trims spaces before the final stop when it appends a label ("{x} ." renders as
    # "v (not validated)."), so both sides are compared with those spaces removed.
    parts = _SLOT.split(_trim_stop(draft.text))  # literal, slot id, literal, ...
    pattern = "".join(
        re.escape(_DRAFT_CIN.sub(r"CX\1", p)) if i % 2 == 0 else ".+?" for i, p in enumerate(parts)
    )
    unnamed = _CIN_NAME.sub(r"CX\1", rendered_text)
    return any(
        re.fullmatch(pattern, _trim_stop(candidate), re.S) is not None
        for candidate in (unnamed, _label_pattern(labels).sub("", unnamed))
    )


_SPACE_BEFORE_STOP = re.compile(r"\s+([.!?]*)$")


def _trim_stop(text: str) -> str:
    return _SPACE_BEFORE_STOP.sub(r"\1", text)


def _spans(pattern: re.Pattern[str] | str, text: str) -> list[tuple[int, int]]:
    if isinstance(pattern, str):
        return [(m.start(), m.end()) for m in re.finditer(re.escape(pattern), text)]
    return [(m.start(), m.end()) for m in pattern.finditer(text)]


def unsourced_digits(text: str, displays: Iterable[str], genes: frozenset[str]) -> list[str]:
    """Maximal digit runs in ``text`` that lie in no allowed display value and no allowed
    token."""
    covered: list[tuple[int, int]] = []
    for display in sorted(set(displays), key=len, reverse=True):
        if display:
            covered += _spans(display, text)
    for pattern in _ALLOWED:
        covered += _spans(pattern, text)
    covered += [(m.start(), m.end()) for m in _WORD.finditer(text) if m.group(0) in genes]
    return [
        m.group(0)
        for m in _DIGITS.finditer(text)
        if not any(a <= m.start() and m.end() <= b for a, b in covered)
    ]


def digit_provenance(
    report: Report, results: AnalysisResults, entries: Sequence[AuditEntry]
) -> list[str]:
    """Rendered claims (texts) with a digit run Onca did not insert. A digit may come only from
    the display value of a value the claim inserts (a {slot} in its stored draft claim) or
    cites, or from an allowed token (CX signature, arm name, chromosome N, panel gene symbol,
    genome build). A rendered claim that matches no stored draft claim is reported too."""
    draft = _final_draft(report, entries)
    drafts = list(draft.claims) if draft is not None else []
    _, values = build_summary(results, Pseudonyms())
    genes = _panel()
    bad: list[str] = []
    start = 0

    def used(i: int) -> list[Value]:
        ids = set(_SLOT.findall(drafts[i].text)) | set(drafts[i].citations)
        return [values[v] for v in ids if v in values]

    for claim in report.claims:
        match = next(
            (
                i
                for i in range(start, len(drafts))
                if drafts[i].section == claim.section
                and drafts[i].kind == claim.kind
                and drafts[i].citations == claim.citations
                and _matches(drafts[i], claim.text, [x for v in used(i) for x in _value_labels(v)])
            ),
            None,
        )
        if match is None:
            bad.append(claim.text)
            continue
        start = match + 1
        # A label's own digits ("kappa 0.529") are Onca's only inside the bracket Onca writes.
        labels = [x for v in used(match) for x in _value_labels(v)]
        text = _label_pattern(labels).sub("", claim.text)
        if unsourced_digits(text, [v.display for v in used(match)], genes):
            bad.append(claim.text)
    return bad


def request_blob(entries: Iterable[AuditEntry]) -> str:
    return "\n".join(json.dumps(e.request) for e in entries if e.request)


def leaked(needles: Iterable[str], entries: Iterable[AuditEntry]) -> list[str]:
    blob = request_blob(entries)
    return [n for n in needles if n and n in blob]
