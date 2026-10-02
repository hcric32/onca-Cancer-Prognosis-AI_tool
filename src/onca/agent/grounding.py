"""Deterministic grounding of model-written claims (M1b §5.2) and local slot rendering.

The model never types a number: values appear as {value_id} slots that Onca fills. A claim
that fails any check is removed with a reason, never silently.
"""

from __future__ import annotations

import re
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from functools import cache
from typing import Literal

from pydantic import BaseModel

from onca.agent.summaries import Value
from onca.annotation import gene_panel
from onca.genome import GenomeBuild

RULESET_VERSION = "1"
SLOT = re.compile(r"\{([A-Za-z0-9_.:\-]+)\}")
Section = Literal["summary", "genome_state", "reference_comparison", "caveats", "answer"]
Kind = Literal["observation", "interpretation"]

_ALLOWED_TOKENS = (
    re.compile(r"\bCX\d{1,2}\b"),
    re.compile(r"\b(?:\d{1,2}|X)[pq]\b"),
    re.compile(r"\bchromosomes?\s+(?:\d{1,2}|X)(?:\s*(?:,|and|or|to|-)\s*(?:\d{1,2}|X))*\b", re.I),
    re.compile(r"\b(?:GRCh3[78]|hg19|hg38)\b"),
)
_GENE_LIKE = re.compile(r"\b[A-Z][A-Z0-9-]*\d[A-Z0-9-]*\b")
_NUMBER_WORDS = re.compile(
    r"\b(?:two|three|four|five|six|seven|eight|nine|ten|eleven|twelve|thirteen|fourteen|"
    r"fifteen|sixteen|seventeen|eighteen|nineteen|twenty|thirty|forty|fifty|sixty|seventy|"
    r"eighty|ninety|hundred|thousand|million|percent|per\s+cent|half|quarter|third|twice|"
    r"thrice)\b",
    re.I,
)
POLICY = re.compile(
    r"\b(?:therap\w*|treat\w*|drug\w*|chemo\w*|inhibitor\w*|PARP|platinum|immunotherap\w*|"
    r"prognos\w*|surviv\w*|diagnos\w*|recommend\w*|dose\w*|patient\s+should|"
    r"clinical\s+(?:action|decision|management|use))\b",
    re.I,
)


class Claim(BaseModel):
    section: Section
    kind: Kind
    text: str
    citations: list[str]


class Draft(BaseModel):
    claims: list[Claim]


class RenderedClaim(BaseModel):
    section: Section
    kind: Kind
    text: str
    citations: list[str]
    not_validated: bool


class RemovedClaim(BaseModel):
    claim: Claim
    reason: str


@dataclass(frozen=True)
class GroundingContext:
    values: Mapping[str, Value]
    result_refs: frozenset[str]
    glossary_ids: frozenset[str]
    gene_symbols: frozenset[str]

    @property
    def citable(self) -> frozenset[str]:
        return frozenset(self.values) | self.result_refs | self.glossary_ids


@cache
def panel_symbols() -> frozenset[str]:
    return frozenset(g.gene for g in gene_panel(GenomeBuild.GRCH38))


def _stray_digits(text: str, genes: frozenset[str]) -> bool:
    rest = SLOT.sub(" ", text)
    for pattern in _ALLOWED_TOKENS:
        rest = pattern.sub(" ", rest)
    rest = _GENE_LIKE.sub(lambda m: " " if m.group(0) in genes else m.group(0), rest)
    return re.search(r"\d", rest) is not None


def check_claim(claim: Claim, ctx: GroundingContext) -> str | None:
    """The reason the claim must be removed, or None when it passes every check."""
    for slot in SLOT.findall(claim.text):
        if slot not in ctx.values:
            return f"unknown value: {slot}"
    if not claim.citations:
        return "no citations"
    for citation in claim.citations:
        if citation not in ctx.citable:
            return f"unknown citation: {citation}"
    if _stray_digits(claim.text, ctx.gene_symbols):
        return "number not inserted by Onca"
    if _NUMBER_WORDS.search(SLOT.sub(" ", claim.text)):
        return "number written in words"
    if (m := POLICY.search(claim.text)) is not None:
        return f"outside Onca's scope (mentions '{m.group(0)}')"
    return None


def render_claim(claim: Claim, ctx: GroundingContext) -> RenderedClaim:
    unvalidated = False

    def fill(m: re.Match[str]) -> str:
        nonlocal unvalidated
        value = ctx.values[m.group(1)]
        if not value.validated:
            unvalidated = True
            return f"{value.display} (not validated)"
        return value.display

    return RenderedClaim(
        section=claim.section,
        kind=claim.kind,
        text=SLOT.sub(fill, claim.text),
        citations=list(claim.citations),
        not_validated=unvalidated,
    )


def ground(
    claims: Sequence[Claim], ctx: GroundingContext
) -> tuple[list[RenderedClaim], list[RemovedClaim]]:
    rendered: list[RenderedClaim] = []
    removed: list[RemovedClaim] = []
    for claim in claims:
        reason = check_claim(claim, ctx)
        if reason is None:
            rendered.append(render_claim(claim, ctx))
        else:
            removed.append(RemovedClaim(claim=claim, reason=reason))
    return rendered, removed
