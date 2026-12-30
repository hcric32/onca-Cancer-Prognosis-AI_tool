"""Sentences in which the model says how well a result is supported (support statements,
2026-12-30). Onca writes those itself, so they are cut from a claim, whether they affirm, deny or
hedge; the rest of the claim stays. The patterns were measured on 1,839 real answers."""

from __future__ import annotations

import re
from collections.abc import Iterable

from onca.agent.consistency import SLOT_ID
from onca.evolution.display import without_basis

_AGREES = (
    r"(?:(?:dis)?agree\w*|match\w*|support\w*|back(?:s|ed)|confirm\w*|consistent|contradict\w*|"
    r"in\s+line)"
)
_SOURCE = r"\b(?:ABSOLUTE|GISTIC\w*|GRITIC|PCAWG|cBioPortal|Thorsson|Taylor)\b"
# Evidence from outside the tumour's own data: other programs, methods or studies.
_OUTSIDE = (
    r"\b(?:other|another|separate|external|outside)\s+(?:\w+\s+)?"
    r"(?:programs?|methods?|callers?|tools?|algorithms?|software|data|datasets?|stud(?:y|ies)|"
    r"evidence|checks?)\b"
)
# "Another method is needed to confirm this" vouches for nothing.
_AGREED = rf"(?<!\bbe )(?<!\bto )\b{_AGREES}\b"
# Onca's own caveat about two callers, sent to the model: not a statement of support.
_CALLERS = re.compile(r"\bASCAT(?:-style)?\s+and\s+ABSOLUTE\b")
_SUPPORT = (
    re.compile(r"\b(?:un|in)?validat\w*", re.I),
    re.compile(
        r"(?<!\bbe )(?<!\bto )\b(?:confirmed|confirms|verified|verifies|corroborated|"
        r"substantiated)\b|\b(?:un)?proven\b|\bunverified\b|(?<!not )\bproves?\b",
        re.I,
    ),
    re.compile(
        r"\bindependent\s+(?:evidence|methods?|data|sources?|programs?|support|studies|study)\b|"
        r"\bindependently\s+(?:confirmed|supported|verified|checked|tested|backed)\b",
        re.I,
    ),
    re.compile(
        r"\b(?:calculated|computed)\s+correctly\b|\bcorrectly\s+(?:calculated|computed)\b", re.I
    ),
    re.compile(r"\b(?:un)?(?:reliab\w*|trustworth\w*|trust(?:ed|s)?)\b", re.I),
    re.compile(r"\bconfident\s+(?:in|of|about|that)\b|\bconfidence\s+in\b", re.I),
    re.compile(
        r"\b(?:well|best|strongly|poorly|weakly|fully|partly)[\s-]+supported\b|"
        r"\b(?:supported|backed)\s+(?:by|in)\s+(?:\w+\s+){0,2}"
        r"(?:evidence|methods?|checks?|programs?|tumou?rs|(?:published|public|TCGA|PCAWG)\s+data)\b|"
        r"\bevidence\s+(?:\w+\s+){0,2}(?:(?:dis)?agree\w*|contradict\w*|confirm\w*)\b",
        re.I,
    ),
    re.compile(
        rf"{_OUTSIDE}[^.;]*{_AGREED}|"
        rf"{_AGREED}\s+(?:(?:with|by|in|from)\s+)?(?:\w+\s+){{0,2}}{_OUTSIDE}",
        re.I,
    ),
    re.compile(rf"{_SOURCE}[^.;]*\b{_AGREES}\b|\b{_AGREES}\b[^.;]*{_SOURCE}"),
)
# A result called right or wrong. Not after "if": "if the supplied purity is correct".
_RIGHT = re.compile(
    r"\b(?:is|are|was|were|be|looks?|seems?|appears?)\s+(?:(?:not|very|likely|probably)\s+)?"
    r"(?:(?:in)?accurate|(?:in)?correct|robust)\b(?!\s+that\b)",
    re.I,
)
_CONDITION = re.compile(r"\b(?:if|whether|unless|assum\w+)\b[^,.;]*", re.I)
# A full stop inside a slot ("{ploidy.ploidy}") has no space after it, so it ends nothing; nor
# does the one in "e.g. 8q".
_SENTENCE_BREAK = re.compile(r"(?<=[.!?])(?<!\be\.g\.)(?<!\bi\.e\.)(?<!\bvs\.)(?<!\bcf\.)\s+", re.I)
# Leans on the sentence before: it has no meaning of its own once that one is cut. An opening
# pronoun would point at whatever is left before it, which may be another result.
_LEANS = re.compile(
    r"^(?:so|as)\s+(?:is|are|was|were|does|do|has|have)\b|"
    r"^(?:neither|nor|likewise|the\s+same)\b|"
    r"^(?:(?:however|also|still|but|and|yet|overall|therefore|thus|instead|here|in\s+addition|"
    r"by\s+contrast),?\s+)?(?:it|its|this|that|these|those|they|their|both)\b|"
    r"\b(?:is|are|was|were|does|do|has|have)(?:\s+(?:not|too|also))?[.!?]?$",
    re.I,
)


def support_words(sentence: str) -> str | None:
    """The words with which a sentence says how well a result is supported, or None."""
    plain = _CALLERS.sub("two callers", SLOT_ID.sub("~", sentence))
    found = next((m for p in _SUPPORT if (m := p.search(plain)) is not None), None)
    found = found or _RIGHT.search(_CONDITION.sub("~", plain))
    return None if found is None else found[0]


def cut_support(text: str) -> tuple[str, list[str]]:
    """What stays of a text, and the sentences cut from it: those about support, and those that
    lean on a cut one ("So is ploidy.")."""
    kept: list[str] = []
    gone: list[str] = []
    is_after_cut = False
    for sentence in _SENTENCE_BREAK.split(text):
        is_after_cut = support_words(sentence) is not None or (
            is_after_cut and _LEANS.search(sentence) is not None
        )
        (gone if is_after_cut else kept).append(sentence)
    return " ".join(kept), gone


# Onca's own sentences on how a method did in its checks: only about support.
_CHECK_RESULT = re.compile(
    r"\b(?:passed|failed) their check\b|\bNo check covers\b|\bchecks do not cover this result\b|"
    r"\bhas not yet passed its pre-registered\b|\bIts passed check covers\b|"
    r"^Regions are judged against\b"
)
# Onca's words for a caution that are cut from a claim -> words that are not.
_CAUTIONS = (
    (re.compile(r"\s*\((?:see|see the caveat and) docs/validation/[^()]*\)"), ""),
    (re.compile(r"\b([Nn])ot reliable for\b"), r"\1ot fit for"),
    (re.compile(r"\bless reliable\b"), "less certain"),
    (re.compile(r", which no check covers\b"), ""),
)


def model_text(text: str) -> str:
    """Onca's own text as it is sent to the model: without the sentences that are only about
    support, and with its cautions in words that are not cut from a claim that repeats them."""
    text = without_basis(text)
    for pattern, said in _CAUTIONS:
        text = pattern.sub(said, text)
    return " ".join(
        s
        for s in _SENTENCE_BREAK.split(text)
        if support_words(s) is None and _CHECK_RESULT.search(s) is None
    )


def model_lines(lines: Iterable[str]) -> list[str]:
    """``model_text`` of each line, without those that were only about support."""
    return [sent for line in lines if (sent := model_text(line))]
