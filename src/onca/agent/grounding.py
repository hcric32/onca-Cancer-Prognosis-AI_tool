"""Deterministic grounding of model-written claims (M1b §5.2) and local slot rendering.

The model never types a number: values appear as {value_id} slots that Onca fills. A claim
that fails any check is removed with a reason, never silently.
"""

from __future__ import annotations

import re
import unicodedata
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from functools import cache
from typing import Literal

from pydantic import BaseModel

from onca.agent.summaries import Value
from onca.annotation import gene_panel
from onca.genome import GenomeBuild

RULESET_VERSION = "2"
SLOT = re.compile(r"\{([A-Za-z0-9_.:\-]+)\}")
Section = Literal["summary", "genome_state", "reference_comparison", "caveats", "answer"]
Kind = Literal["observation", "interpretation"]

_CHR = r"(?:[1-9]|1[0-9]|2[0-2]|X)"
# A chromosome number may not be followed by another number or a percentage.
_CHR_N = _CHR + r"(?!\s*(?:[%.,]?[0-9]|%|per\s*cent|percent))\b"
_ALLOWED_TOKENS = (
    re.compile(r"\bCX[0-9]{1,2}\b", re.ASCII),
    re.compile(r"\b" + _CHR + r"[pq]\b", re.ASCII),
    re.compile(
        r"\bchromosomes?\s+" + _CHR_N + r"(?:\s*(?:,|and|or|to|-)\s*" + _CHR_N + r")*",
        re.ASCII | re.I,
    ),
    re.compile(r"\b(?:GRCh3[78]|hg19|hg38)\b", re.ASCII),
)
_ASCII_OK = {c: " " for c in range(128)}
_GENE_LIKE = re.compile(r"\b[A-Z][A-Z0-9-]*[0-9][A-Z0-9-]*\b", re.ASCII)
_NUMBER_WORDS = re.compile(
    r"\b(?:(?:two|three|four|five|six|seven|eight|nine|ten|eleven|twelve|thirteen|fourteen|"
    r"fifteen|sixteen|seventeen|eighteen|nineteen|twenty|thirty|forty|fifty|sixty|seventy|"
    r"eighty|ninety|hundred|thousand|million|billion|zero|dozen)(?:s|th|ths|fold)?|"
    r"fifth|fifths|eighth|eighths|ninth|ninths|twelfth|twelfths|twentieth|"
    r"percent|per\s+cent|half|halves|quarters?|thirds?|twice|thrice|\w+fold)\b",
    re.I,
)
POLICY = re.compile(
    r"\b(?:\w*therap\w*|\w*treat(?:ment|ments|ing|able)|treats?|\w*treated(?![\s-]+as\b)|drug\w*|"
    r"chemo\w*|inhibitor\w*|PARP|PARPi|platinum|prognos\w*|surviv\w*|diagnos\w*|recommend\w*|"
    r"\w*dos(?:e[sd]?|ing)\b|surg\w*|\w*radiation\b|prescri\w*|"
    r"\w+(?:parib|platin|mab|nib|taxel|rubicin)|Rx|medicat\w*|medicine\w*|regimen\w*|"
    r"patients?[\s-]+(?:should|must|need)\w*|eligib\w*|"
    r"clinical(?:ly)?[\s-]+(?:trial|action\w*|utility|significance|management|decision|use)|"
    r"actionab\w*|targetab\w*|standard[\s-]+of[\s-]+care|"
    r"(?:sensitiv|respon|resistan)\w*[\s-]+to|"
    r"life[\s-]+expectancy|mortality|cur(?:e|ed|es|able|ative)|outcome\w*|relapse\w*|"
    r"malignan\w*|benign|metasta\w*|syndrome|pathogenic)\b",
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


_FILLERS = frozenset("⠀ㅤᅟᅠ")
_OPEN_OK = frozenset("([\"'~<>=")
_CLOSE_OK = frozenset(".,;:!?)]\"'")
_DASHES = re.compile("[‐-―−_]")  # noqa: RUF001


def _normalise(text: str, keep_fillers: bool = False) -> str:
    """NFKC text without format (Cf), combining (Mn, Me) characters or blank fillers."""
    nfkc = unicodedata.normalize("NFKC", text)
    return "".join(
        ch
        for ch in nfkc
        if unicodedata.category(ch) not in {"Cf", "Mn", "Me"}
        and (keep_fillers or ch not in _FILLERS)
    )


def _slot_boundaries_ok(text: str) -> bool:
    """Slots may only touch whitespace or light punctuation, never a letter or digit."""
    for sm in SLOT.finditer(text):
        i, j = sm.start() - 1, sm.end()
        if i >= 0 and not text[i].isspace():
            if text[i] not in _OPEN_OK:
                return False
            if i > 0 and not (text[i - 1].isspace() or text[i - 1] in _OPEN_OK):
                return False
        if j < len(text) and not text[j].isspace():
            c = text[j]
            if c in "'’" and text[j + 1 : j + 2] == "s" and not text[j + 2 : j + 3].isalnum():  # noqa: RUF001
                continue
            if c not in _CLOSE_OK:
                return False
            nxt = text[j + 1 : j + 2]
            if nxt and not (nxt.isspace() or nxt in _CLOSE_OK):
                return False
    return True


def _strip_marks(text: str) -> str:
    decomposed = unicodedata.normalize("NFKD", text)
    return "".join(ch for ch in decomposed if unicodedata.category(ch) != "Mn")


def _has_numeric(text: str) -> bool:
    return any(unicodedata.numeric(ch, None) is not None for ch in text)


def _stray_digits(text: str, genes: frozenset[str]) -> bool:
    rest = SLOT.sub(" ", text)
    for pattern in _ALLOWED_TOKENS:
        rest = pattern.sub(" ", rest)
    rest = _GENE_LIKE.sub(lambda m: " " if m.group(0) in genes else m.group(0), rest)
    return _has_numeric(rest)


def check_claim(claim: Claim, ctx: GroundingContext) -> str | None:
    """The reason the claim must be removed, or None when it passes every check."""
    raw = "".join(ch for ch in claim.text if unicodedata.category(ch) != "Cf")
    t = _normalise(claim.text)
    for slot in [*SLOT.findall(claim.text), *SLOT.findall(t)]:
        if slot not in ctx.values:
            return f"unknown value: {slot}"
    if not claim.citations:
        return "no citations"
    for citation in claim.citations:
        if citation not in ctx.citable:
            return f"unknown citation: {citation}"
    if any(b in SLOT.sub(" ", s) for s in (claim.text, t) for b in "{}"):
        return "malformed slot"
    if not (_slot_boundaries_ok(t) and _slot_boundaries_ok(_normalise(claim.text, True))):
        return "number not inserted by Onca"
    if _stray_digits(t, ctx.gene_symbols) or _has_numeric(SLOT.sub(" ", raw).translate(_ASCII_OK)):
        return "number not inserted by Onca"
    if _NUMBER_WORDS.search(SLOT.sub(" ", t)):
        return "number written in words"
    plain = _DASHES.sub("-", _strip_marks(t))
    for variant in (plain, re.sub(r"(?<=\w)-(?=\w)", "", plain)):
        if (m := POLICY.search(variant)) is not None:
            return f"outside Onca's scope (mentions '{m.group(0)}')"
    return None


def render_claim(claim: Claim, ctx: GroundingContext) -> RenderedClaim:
    unvalidated = False

    def fill(m: re.Match[str]) -> str:
        nonlocal unvalidated
        if m.group(1) not in ctx.values:
            raise ValueError(
                f"render_claim called on an unchecked claim: unknown value {m.group(1)}"
            )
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
