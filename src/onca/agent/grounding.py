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
_GENE_LIKE = re.compile(r"\b[A-Z][A-Z0-9-]*[0-9][A-Z0-9-]*\b", re.ASCII)
_NUMBER_WORDS = re.compile(
    r"\b(?:(?:two|three|four|five|six|seven|eight|nine|ten|eleven|twelve|thirteen|fourteen|"
    r"fifteen|sixteen|seventeen|eighteen|nineteen|twenty|thirty|forty|fifty|sixty|seventy|"
    r"eighty|ninety|hundred|thousand|million|billion|zero|dozen)(?:s|th|ths|fold)?|"
    r"fifth|fifths|eighth|eighths|ninth|ninths|twelfth|twelfths|twentieth|"
    r"percent|per\s+cent|half|halves|quarters?|thirds?|twice|thrice|\w+fold)\b",
    re.I,
)
# Between the words of a multi-word policy phrase: any run of non-alphanumerics, or none.
_SEP = r"[^A-Za-z0-9]*"
# "treated as" is exempt only when the words are separated by a run of spaces, hyphens or
# slashes; any other punctuation (",", ".", ";") between them keeps "treated" a policy word.
POLICY = re.compile(
    r"\b(?:\w*therap\w*|\w*treat(?:ment|ments|ing|able)|treats?|"
    r"\w*treated(?![ /-]+as\b)|drug\w*|"
    r"chemo\w*|inhibitor\w*|PARP|PARPi|platinum|prognos\w*|surviv\w*|diagnos\w*|recommend\w*|"
    r"\w*dos(?:e[sd]?|ing)\b|surg\w*|\w*radiat\w*|prescri\w*|"
    r"\w+(?:parib|platin|mab|nib|taxel|rubicin)|Rx|medicat\w*|medicine\w*|regimen\w*|"
    r"patients?" + _SEP + r"(?:should|must|need)\w*|eligib\w*|"
    r"clinical(?:ly)?" + _SEP + r"(?:trial|action|utility|significance|management|decision|use)\w*|"
    r"actionab\w*|targetab\w*|standard" + _SEP + r"of" + _SEP + r"care\w*|"
    r"(?:sensitiv|respon|resistan)\w*" + _SEP + r"to|"
    r"life" + _SEP + r"expectan\w*|mortality|cur(?:e|ed|es|able|ative)|outcome\w*|relapse\w*|"
    r"malignan\w*|benign|metasta\w*|syndrome|pathogenic)\b",
    re.I,
)
# A small set of typographic characters is mapped to ASCII; anything else outside printable
# ASCII makes the claim unsupported (claims are English prose; this closes every Unicode
# disguise for digits, spaces, separators and invisible marks at once).
_TYPOGRAPHIC = str.maketrans(
    {
        "\u2018": "'",
        "\u2019": "'",
        "\u201c": '"',
        "\u201d": '"',
        "\u2010": "-",
        "\u2011": "-",
        "\u2013": "-",
        "\u2014": "-",
        "\u2015": "-",
        "\u2212": "-",
        "\u2026": "...",
        "\u00a0": " ",
    }
)
_PRINTABLE_ASCII = re.compile(r"[\x20-\x7e]*")
_INTRAWORD_PUNCT = re.compile(r"(?<=[A-Za-z0-9])[^A-Za-z0-9 ]+(?=[A-Za-z0-9])")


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


_OPEN_OK = frozenset("([\"'~<>=")
_CLOSE_OK = frozenset(".,;:!?)]\"'")


def _ascii_text(text: str) -> str | None:
    """The claim text with typographic marks mapped to ASCII, or None if anything else
    outside printable ASCII remains."""
    mapped = text.translate(_TYPOGRAPHIC)
    return mapped if _PRINTABLE_ASCII.fullmatch(mapped) else None


def _slot_boundaries_ok(text: str) -> bool:
    """A slot is separated from any other word, number or slot by a space (or the text's start
    or end), with only a run of light opening punctuation before it and a run of light closing
    punctuation (or "'s") after it."""
    for sm in SLOT.finditer(text):
        i, j = sm.start() - 1, sm.end()
        while i >= 0 and text[i] in _OPEN_OK:
            i -= 1
        if i >= 0 and text[i] != " ":
            return False
        if text[j : j + 2] == "'s":
            j += 2
        while j < len(text) and text[j] in _CLOSE_OK:
            j += 1
        if j < len(text) and text[j] != " ":
            return False
    return True


def _stray_digits(text: str, genes: frozenset[str]) -> bool:
    rest = SLOT.sub(" ", text)
    for pattern in _ALLOWED_TOKENS:
        rest = pattern.sub(" ", rest)
    rest = _GENE_LIKE.sub(lambda m: " " if m.group(0) in genes else m.group(0), rest)
    return re.search(r"[0-9]", rest) is not None


def check_claim(claim: Claim, ctx: GroundingContext) -> str | None:
    """The reason the claim must be removed, or None when it passes every check."""
    t = _ascii_text(claim.text)
    if t is None:
        return "unsupported character"
    for slot in SLOT.findall(t):
        if slot not in ctx.values:
            return f"unknown value: {slot}"
    if not claim.citations:
        return "no citations"
    for citation in claim.citations:
        if citation not in ctx.citable:
            return f"unknown citation: {citation}"
    if any(b in SLOT.sub(" ", t) for b in "{}"):
        return "malformed slot"
    if not _slot_boundaries_ok(t) or _stray_digits(t, ctx.gene_symbols):
        return "number not inserted by Onca"
    if _NUMBER_WORDS.search(SLOT.sub(" ", t)):
        return "number written in words"
    for variant in (t, _INTRAWORD_PUNCT.sub("", t)):
        if (m := POLICY.search(variant)) is not None:
            return f"outside Onca's scope (mentions '{m.group(0)}')"
    return None


def render_claim(claim: Claim, ctx: GroundingContext) -> RenderedClaim:
    text = _ascii_text(claim.text)
    if text is None:
        raise ValueError("render_claim called on an unchecked claim: unsupported character")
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
        text=SLOT.sub(fill, text),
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
