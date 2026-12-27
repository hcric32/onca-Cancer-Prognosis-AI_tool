"""The compact index sent every chat turn (wider-chat spec §3): one line per finding that
says something, and counts of the quiet ones (neutral arms and genes), which the model can
still look up by id."""

from __future__ import annotations

from collections import Counter
from typing import Literal

from pydantic import BaseModel, ConfigDict

from onca.evidence.explain import validation_word
from onca.evidence.model import EvidenceBundle
from onca.validation_wording import labels_for_model

EVIDENCE_REASONS = {
    "missing": "No evidence was built for this analysis.",
    "damaged": "The evidence files are damaged.",
    "mismatch": "The evidence belongs to a different run of this analysis.",
    "outdated": "The evidence was made by an older version of Onca.",
}
QUIET_CALLS = frozenset({"neutral", "no"})


class IndexLine(BaseModel):
    model_config = ConfigDict(extra="forbid")

    id: str
    call: str | None
    status: str
    borderline: bool | None
    sensitivity: str


class TumourIndex(BaseModel):
    model_config = ConfigDict(extra="forbid")

    tumour: str | None
    role: str | None
    evidence: Literal["available", "unavailable"]
    evidence_reason: str | None
    findings: list[IndexLine]
    labels: dict[str, list[str]] = {}  # each label -> the finding ids that carry it
    quiet: dict[str, int]


def _kind(finding_id: str) -> str:
    return finding_id.split(":", 1)[0] if ":" in finding_id else "value"


def build_index(
    bundle: EvidenceBundle | None,
    *,
    tumour: str | None = None,
    role: str | None = None,
    unavailable: str | None = None,
) -> TumourIndex:
    if bundle is None:
        return TumourIndex(
            tumour=tumour,
            role=role,
            evidence="unavailable",
            evidence_reason=EVIDENCE_REASONS.get(
                unavailable or "missing", EVIDENCE_REASONS["missing"]
            ),
            findings=[],
            quiet={},
        )
    lines: list[IndexLine] = []
    quiet: Counter[str] = Counter()
    for f in bundle.findings:
        kind = _kind(f.id)
        if (
            kind in ("arm", "gene")
            and f.status == "ok"
            and f.call in QUIET_CALLS
            and not f.borderline
        ):
            quiet[kind] += 1
            continue
        lines.append(
            IndexLine(
                id=f.id,
                call=f.call,
                status=f.status,
                borderline=f.borderline,
                sensitivity=f.sensitivity.status,
            )
        )
    listed = {x.id for x in lines if x.status == "ok"}
    return TumourIndex(
        tumour=tumour,
        role=role,
        evidence="available",
        evidence_reason=None,
        findings=lines,
        labels=labels_for_model(
            (f.id, validation_word(f)) for f in bundle.findings if f.id in listed
        ),
        quiet=dict(quiet),
    )


class VerdictLine(BaseModel):
    """One comparison verdict for the chat index; tumours appear only as letter keys."""

    model_config = ConfigDict(extra="forbid")

    finding: str  # f"{kind}:{key}"
    verdict: str
    confidence: str | None
    only_in: str | None  # tumour key


class PairIndex(BaseModel):
    model_config = ConfigDict(extra="forbid")

    pair: str  # "A-B"
    caveats: list[str]  # labels replaced by "tumour A"
    verdicts: list[VerdictLine]  # events and every non-"shared" verdict
    quiet_shared: int  # shared with no event in either tumour
    quality: str = ""  # worse input-quality verdict of the pair; labels replaced like caveats


class ComparisonIndex(BaseModel):
    model_config = ConfigDict(extra="forbid")

    related: bool
    baseline: str | None  # tumour key
    tumours: dict[str, str | None]  # key -> role
    pairs: list[PairIndex]
    evolution: list[str] = []  # evolution-path lines; labels replaced like caveats
