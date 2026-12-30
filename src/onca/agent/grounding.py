"""Deterministic grounding of model-written claims (M1b §5.2) and local slot rendering.

The model never types a number: values appear as {value_id} slots that Onca fills. A claim
that fails any check is removed with a reason, never silently.
"""

from __future__ import annotations

import re
from collections.abc import Collection, Mapping, Sequence
from dataclasses import dataclass, field
from functools import cache
from typing import Any, Literal

from pydantic import BaseModel, Field

from onca.agent.consistency import (
    SourceCalls,
    contradiction,
    misplaced_value,
    two_hit_conflict,
)
from onca.agent.glossary import GlossaryEntry
from onca.agent.summaries import RefStatus, Value
from onca.agent.support_talk import cut_support, support_words
from onca.annotation import gene_panel
from onca.genome import GenomeBuild
from onca.two_hit_display import ANSWER_WORDS, NARROW, NARROW_KEY
from onca.validation_wording import (
    LABELS_SCOPE,
    MAX_NAMES,
    NO_BADGE,
    PREDATES_LABELS,
    PREDATES_SOME,
    RECORD_HEADING,
    is_old_label,
    is_varied,
    label_words,
    name_list,
    names_labels,
    varies,
)

RULESET_VERSION = "11"
OLD_REMARK = "not validated"  # the remark of an analysis saved before the two labels
SLOT = re.compile(r"\{([A-Za-z0-9_.:\-]+)\}")
# "genome_state", "reference_comparison" and "caveats" stay so older report.json files load.
Section = Literal[
    "summary", "direction", "genome_state", "reference_comparison", "caveats", "answer"
]
Kind = Literal["observation", "interpretation"]

_CHR = r"(?:[1-9]|1[0-9]|2[0-2]|X)"
# A chromosome number may not be followed by another number or a percentage.
_CHR_N = _CHR + r"(?!\s*(?:[%.,]?[0-9]|%|per\s*cent|percent))\b"
# Between two chromosome numbers: ",", "and", "or", "to", "-", or a comma before "and" / "or".
_CHR_JOIN = r"(?:\s*,\s*(?:and|or)\s+|\s*(?:,|and|or|to|-)\s*)"
_ALLOWED_TOKENS = (
    re.compile(r"\bCX[0-9]{1,2}\b", re.ASCII),
    re.compile(r"\b" + _CHR + r"[pq]\b", re.ASCII),
    re.compile(
        r"\bchromosomes?\s+" + _CHR_N + r"(?:" + _CHR_JOIN + _CHR_N + r")*",
        re.ASCII | re.I,
    ),
    re.compile(r"\b(?:GRCh3[78]|hg19|hg38)\b", re.ASCII),
    # Figure names (fig1 to fig4) that chat's draw tool reports.
    re.compile(r"\bfig[1-4]\b", re.ASCII),
    # Cell-cycle phases, only where the words say so: "G1" alone can be a tumour grade.
    re.compile(
        r"\b(?:G0/)?G(?:1(?=/S\b|(?:\s+|-)(?:to|into|and)(?:\s+|-)(?:the\s+)?S\b)"
        r"|2(?=/M\b|(?:\s+|-)(?:to|into|and)(?:\s+|-)(?:the\s+)?M\b)"
        r"|[12](?=(?:\s+|-)(?:phase|checkpoint|arrest)\b))",
        re.ASCII,
    ),
)
_CYCLIN = re.compile(r"\b[Cc]yclin[ -]([A-Z][0-9])\b(?![.,]?[0-9])", re.ASCII)
_NUMBER_WORDS = re.compile(
    r"\b(?:(?:two|three|four|five|six|seven|eight|nine|ten|eleven|twelve|thirteen|fourteen|"
    r"fifteen|sixteen|seventeen|eighteen|nineteen|twenty|thirty|forty|fifty|sixty|seventy|"
    r"eighty|ninety|hundred|thousand|million|billion|zero|dozen)(?:s|th|ths|fold)?|"
    r"fifth|fifths|eighth|eighths|ninth|ninths|twelfth|twelfths|twentieth|"
    r"percent|per\s+cent|half|halves|quarters?|thirds?|twice|thrice|\w+fold|"
    # Counts and multiples without a number word. "One", "both", "single" and "most" stay
    # allowed: they also carry definitions ("one parental copy", "most of the arm").
    r"couple\s+of|handful|pairs?\s+of\s+(?:arms?|genes?|regions?|segments?|signatures?|events?)|"
    r"tripl(?:ed|es|ing)|trebl(?:ed?|es|ing)|quadrupl(?:ed?|es|ing))\b",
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
    r"malignan\w*|benign|metasta\w*|syndrome|pathogenic|"
    r"(?:high|low|poor|favou?rable)" + _SEP + r"risk\w*|"
    # Prognosis by another name (Harry, 2026-12-09): outlook, aggression, danger, lethality.
    r"outlook\w*|aggressiv\w*|\w*danger\w*|lethal\w*|deadl\w*|fatal\w*|"
    # The same in plain paraphrase (review REP-7): how long or well people live, how a cancer
    # grows, spreads, comes back or runs its course, its grade or stage.
    r"(?:bad|poor|good|better|worse|grim|(?:un)?favou?rable)" + _SEP + r"(?:prospects?|course)|"
    r"(?:clinical|disease)" + _SEP + r"course|"
    r"(?:short|long)\w*" + _SEP + r"(?:lives|life|lifespans?)|lifespans?|life" + _SEP + r"spans?|"
    r"li(?:ve[sd]?|ving)" + _SEP + r"(?:\w+" + _SEP + r")?(?:short|long)(?:er)?|"
    r"deaths?(?<!cell death)(?<!cell-death)|dying|die[sd]?|fare[sd]?|incurabl\w*|remission\w*|"
    r"palliat\w*|(?:chances?|odds)" + _SEP + r"of" + _SEP + r"(?:recover\w*|living)|"
    r"(?:high|low|intermediate)" + _SEP + r"grade|"
    r"(?:advanced|late|early)" + _SEP + r"stage" + _SEP + r"(?:cancers?|tumou?rs?|diseases?)|"
    r"sever\w*" + _SEP + r"(?:cancers?|diseases?|illness\w*)|"
    r"(?:fast\w*|rapid\w*|quick\w*|slow\w*)" + _SEP + r"grow\w*|"
    r"grow\w*" + _SEP + r"(?:\w+" + _SEP + r")?(?:fast\w*|rapid\w*|quick\w*|slow\w*)|"
    # Copy-number changes spread along an arm or recur too, so those verbs need the disease.
    r"(?:cancers?|tumou?rs?|diseases?|it)" + _SEP + r"(?:(?:is|are)" + _SEP + r")?"
    r"(?:may|might|will|could|likely"
    + _SEP
    + r"to|tends?"
    + _SEP
    + r"to)"
    + _SEP
    + r"(?:\w+"
    + _SEP
    + r")?(?:recur|spread|progress)|"
    r"(?:cancers?|tumou?rs?|diseases?)" + _SEP + r"spreads?|"
    r"(?:may|might|will|could|to)" + _SEP + r"(?:\w+" + _SEP + r")?"
    r"(?:come" + _SEP + r"back|worsen)|"
    r"(?:early|late|risk" + _SEP + r"of|likely|(?:cancer|disease))" + _SEP + r"recurrence|"
    r"recurrence" + _SEP + r"(?:is|seems)" + _SEP + r"(?:\w+" + _SEP + r")?"
    r"(?:likely|unlikely|expected|possible|probable)|"
    r"(?:patients?|people|they)"
    + _SEP
    + r"(?:\w+"
    + _SEP
    + r")?do"
    + _SEP
    + r"(?:badly|poorly|worse|better|well)|"
    r"(?:rapid|quick|fast|steep)" + _SEP + r"decline(?!" + _SEP + r"in\b)|"
    r"disease" + _SEP + r"progression|progression" + _SEP + r"free|disease" + _SEP + r"free|"
    r"time" + _SEP + r"to" + _SEP + r"(?:progression|recurrence)|"
    # Treatment in plain paraphrase.
    r"target(?:ed|ing)"
    + _SEP
    + r"(?:agents?|medicines?|approach\w*|options?)|blockades?|blockers?|TKIs?|"
    r"antagonists?|agonists?|antibod\w*|vaccin\w*|vulnerabilit\w*|vulnerable" + _SEP + r"to|"
    r"patients?" + _SEP + r"(?:\w+" + _SEP + r")?benefit\w*|"
    r"predict\w*" + _SEP + r"(?:\w+" + _SEP + r")?benefit\w*)\b",
    re.I,
)
# Words that assert how a change arose or when; the comparison chat removes them (spec §5).
EVOLUTION = re.compile(
    r"\b(?:acquir\w*|gained" + _SEP + r"during|lost" + _SEP + r"during|"
    r"progression" + _SEP + r"related|evolv\w*|evolution\w*|(?:sub)?clonal\w*|clone\w*|"
    r"ancest\w*|came" + _SEP + r"from|derived" + _SEP + r"from|seed\w*)\b",
    re.I,
)
# Every reason a claim can be removed for: fixed Onca text only. Model-written text (the
# claim, an unknown slot or citation, the matched policy word) never appears in a reason; it
# stays in the removed entry's local ``detail`` (report.json only, never shown on screen).
UNSUPPORTED_CHARACTER = "unsupported character"
UNKNOWN_VALUE = "unknown value"
NO_CITATIONS = "no citations"
UNKNOWN_CITATION = "unknown citation"
MALFORMED_SLOT = "malformed slot"
MODEL_NUMBER = "number not inserted by Onca"
NUMBER_WORDS = "number written in words"
OUT_OF_SCOPE = "outside Onca's scope"
EVOLUTIONARY = "evolutionary claim"
DETACHED_LABEL = "timing label not next to its event"
SHARE_MISPLACED = "share not next to its own arm change"
SHARE_WORDED = "a change called common or rare, not given as a share"
NO_LINK = "no link to a finding"
CONTRADICTS = "contradicts the analysis"
MISPLACED_VALUE = "value beside another item's name"
TYPED_ANSWER = "two-hit answer not inserted by Onca"
OVERSTATED = "Onca states how well a result is supported, not the model"
LINK_VALUE_PREFIXES = ("typepanel:", "howcommon:", "subclonal:", "evolution.", "twohit:")
REMOVAL_REASONS = frozenset(
    {
        UNSUPPORTED_CHARACTER,
        UNKNOWN_VALUE,
        NO_CITATIONS,
        UNKNOWN_CITATION,
        MALFORMED_SLOT,
        MODEL_NUMBER,
        NUMBER_WORDS,
        OUT_OF_SCOPE,
        EVOLUTIONARY,
        DETACHED_LABEL,
        SHARE_MISPLACED,
        SHARE_WORDED,
        NO_LINK,
        CONTRADICTS,
        MISPLACED_VALUE,
        TYPED_ANSWER,
        OVERSTATED,
    }
)
# Shown once in a chat answer when a removed claim mentioned prognosis, treatment or similar.
REFUSAL = (
    "Onca only describes copy-number findings. It can't assess prognosis or diagnosis, "
    "or advise on treatment."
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


def fill_slots(obj: Any, values: Mapping[str, Value]) -> Any:
    """A deep copy of JSON-like data with every {id} in its strings (keys and values) replaced
    by that value's display text, for local display only. Unknown ids are left as they are."""

    def fill(text: str) -> str:
        return SLOT.sub(lambda m: values[m[1]].display if m[1] in values else m[0], text)

    if isinstance(obj, str):
        return fill(obj)
    if isinstance(obj, dict):
        return {
            (fill(k) if isinstance(k, str) else k): fill_slots(v, values) for k, v in obj.items()
        }
    if isinstance(obj, list | tuple):
        return [fill_slots(v, values) for v in obj]
    return obj


class Claim(BaseModel):
    section: Section
    kind: Kind
    text: str
    citations: list[str]


class RenderedClaim(BaseModel):
    section: Section
    kind: Kind
    text: str
    citations: list[str]
    not_validated: bool
    exploratory: bool = False
    # Names of items this claim rests on whose remark is not said inline.
    unvalidated: list[str] = Field(default_factory=list)
    # Those names -> what independent evidence says of each; absent in older reports.
    remarks: dict[str, list[str]] = Field(default_factory=dict)


class RemovedClaim(BaseModel):
    claim: Claim
    reason: str  # one of REMOVAL_REASONS: fixed Onca text, safe to show
    detail: str | None = None  # model-derived (local only: report.json, never on screen)


@dataclass(frozen=True)
class GroundingContext:
    values: Mapping[str, Value]
    result_refs: frozenset[str]
    glossary_ids: frozenset[str]
    gene_symbols: frozenset[str]
    ref_status: Mapping[str, RefStatus] = field(default_factory=dict)
    labels: Literal["per_claim", "closing_line"] = "per_claim"
    evolution_words: bool = False
    finding_ids: frozenset[str] = frozenset()
    require_link: bool = False
    # The genome builds of the analyses the claims are about; empty: not checked.
    builds: frozenset[str] = frozenset()
    # The calls of every tumour and re-run the claims may be about; empty: not checked.
    calls: tuple[SourceCalls, ...] = ()
    # The tumours an id is about, when its name does not say (local names, never sent).
    about: Mapping[str, tuple[str, ...]] = field(default_factory=dict)
    # What Onca's record already covers in this answer (`recorded_ids`): it gets no note.
    recorded: frozenset[str] = frozenset()

    @property
    def citable(self) -> frozenset[str]:
        return frozenset(self.values) | self.result_refs | self.glossary_ids | self.finding_ids


def linkable(citation: str, ctx: GroundingContext) -> bool:
    """A citation that links a claim to a finding: a finding id, or a value id with a
    typepanel/subclonal/evolution/twohit prefix."""
    return citation in ctx.finding_ids or (
        citation in ctx.values and citation.startswith(LINK_VALUE_PREFIXES)
    )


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


@cache
def _gene_pattern(genes: frozenset[str]) -> re.Pattern[str] | None:
    """The known gene symbols that hold a digit, longest first ("NKX2-1" before any part of
    it), each standing alone: a hyphen may follow ("CDK4-amplified"), a letter or digit not."""
    names = sorted((g for g in genes if re.search(r"[0-9]", g)), key=lambda g: (-len(g), g))
    if not names:
        return None
    return re.compile(
        r"(?<![A-Za-z0-9])(?:" + "|".join(map(re.escape, names)) + r")(?![A-Za-z0-9])"
    )


def _cyclins_as_genes(text: str, genes: frozenset[str]) -> str:
    """The text with a cyclin's protein name written as its gene ("cyclin D1" as "CCND1"), for
    the genes in `genes`, so that every check on the gene also covers the protein's name."""
    return _CYCLIN.sub(lambda m: gene if (gene := f"CCN{m[1]}") in genes else m[0], text)


def _stray_digits(text: str, genes: frozenset[str]) -> bool:
    rest = SLOT.sub(" ", _cyclins_as_genes(text, genes))
    for pattern in _ALLOWED_TOKENS:
        rest = pattern.sub(" ", rest)
    if (symbols := _gene_pattern(genes)) is not None:
        rest = symbols.sub(" ", rest)
    return re.search(r"[0-9]", rest) is not None


def has_model_number(text: str) -> bool:
    """Whether `text` holds a digit that a claim could not carry outside a slot (the digit
    rule of `_check`, with the panel's gene symbols allowed)."""
    return _stray_digits(text, panel_symbols())


# An evolution timing label ("before doubling", "after doubling", "present") does not name its
# event, so its slot must follow that event's name (the arm, or the gene of an amplification)
# within the last few words since the previous slot: "3q ({...3q_gain})". Otherwise a list of
# labels reads as repeated, unattributed text that can contradict the sentence around it.
# Ruleset 5: a departure, tier or prevalence slot ("after in 82% (69-90%, n = 50)") does not
# name its event either, so it follows the same rule.
_LABEL_SLOT = re.compile(
    r"(?:^|:)evolution\.(?:label|departure|tier|prevalence)\.([A-Za-z0-9]+)_[a-z]+$"
)
_LABEL_WINDOW = 4


def _detached_label(text: str) -> str | None:
    """The first timing-label slot not preceded by its own event's name, or None."""
    start = 0
    for sm in SLOT.finditer(text):
        if (lm := _LABEL_SLOT.search(sm.group(1))) is not None:
            words = re.findall(r"[A-Za-z0-9]+", text[start : sm.start()])[-_LABEL_WINDOW:]
            if lm.group(1) not in words:
                return sm.group(1)
        start = sm.end()
    return None


# Ruleset 11: a share of non-doubled TCGA tumours names neither its arm nor gain or loss, so its
# own arm and change must be the only ones before it in its sentence, and what follows it must not
# give it to another change ("67% of those tumours have 8q gain").
_SHARE_SLOT = re.compile(r"(?:^|:)howcommon:([0-9]{1,2}[pq])_(gain|loss)$")
_ARM_NAMES = re.compile(r"\b" + _CHR + r"[pq]\b", re.ASCII)
_WHOLE_CHROMOSOME = re.compile(r"\bchromosomes?\s+" + _CHR + r"\b", re.I | re.ASCII)
_DIRECTIONS = {
    "gain": re.compile(r"\bgain(?:s|ed)?\b", re.I),
    "loss": re.compile(r"\b(?:loss|losses|lost)\b", re.I),
}
_SENTENCE_END = re.compile(r"[.;](?:\s|$)")
_SHARE_OF_WHAT = re.compile(
    r"\s+(?:[a-z-]+\s+){0,8}?(?:have|has|had|with|show|shows|carry|carrying)\b[^,.;{]*", re.I
)
_THE_SAME = re.compile(r"\b(?:as|so) (?:is|are|was|were|does|do)\b|\bsame\b|\blikewise\b", re.I)
_NO_CHANGE_SAID = re.compile(
    r"\bneither gain nor loss\b|\bno (?:gain|loss) or (?:loss|gain)\b", re.I
)
# A share is given, never put into words. "How common", "in common", "common to both" and "Onca does
# not say whether ..." do not rate the change.
_NOT_RATED = re.compile(
    r"\bhow (?:un)?common\b|\bin common\b|\bcommon to (?:all|both|the)\b"
    r"|\bnot say (?:whether|if)\b[^.,;]*",
    re.I,
)
_SHARE_WORDS = re.compile(
    r"\b(?:(?:un)?common(?:ly|er|est)?|(?:un)?usual(?:ly)?|a?typical(?:ly)?|rare(?:ly|r|st)?"
    r"|(?:in)?frequent(?:ly)?|often|seldom|prevalent|widespread|recurrent(?:ly)?)\b",
    re.I,
)


def _names_other(text: str, genes: Collection[str]) -> bool:
    """Whether the text names a whole chromosome or a panel gene."""
    words = re.findall(r"[A-Za-z0-9-]+", text)
    return _WHOLE_CHROMOSOME.search(text) is not None or any(w in genes for w in words)


def _misplaced_share(text: str, genes: Collection[str]) -> str | None:
    """The first share not written beside its own arm's own change, or None."""
    after_slot = after_share = 0
    last: tuple[str, str] | None = None  # the arm and change of the share before this one
    for sm in SLOT.finditer(text):
        if (share := _SHARE_SLOT.search(sm.group(1))) is not None:
            arm, change = share.groups()
            near = text[after_slot : sm.start()]
            # The nearest words that name an arm: its sentence, then back to the last value, then
            # back to the last share.
            tries = (
                _SENTENCE_END.split(near)[-1],
                near,
                SLOT.sub(" ", text[after_share : sm.start()]),
            )
            before = next((x for x in tries if _ARM_NAMES.search(x)), tries[-1])
            arms = set(_ARM_NAMES.findall(before))
            said = {k for k, p in _DIRECTIONS.items() if p.search(before)}
            # "Gain of 1q in A (share) and B (share)": the second names no change of its own.
            again = not arms and not said and last == (arm, change)
            if _names_other(before, genes) or not (again or (arms == {arm} and said == {change})):
                return sm.group(1)
            # What follows: another change is allowed only when a value of its own comes next.
            rest = _NO_CHANGE_SAID.sub(" ", _SENTENCE_END.split(text[sm.end() :])[0])
            if (following := SLOT.search(rest)) is not None:
                to_next = rest[: following.start()]
                own_share = _SHARE_SLOT.search(following.group(1)) is not None
                of_what = _SHARE_OF_WHAT.match(rest)
                rest = of_what.group(0) if of_what is not None else ""
                if not own_share and _THE_SAME.search(to_next):
                    rest = to_next
            other = {k for k, p in _DIRECTIONS.items() if p.search(rest)} - {change}
            if other or set(_ARM_NAMES.findall(rest)) - {arm} or _names_other(rest, genes):
                return sm.group(1)
            after_share = sm.end()
            last = (arm, change)
        after_slot = sm.end()
    return None


def _share_in_words(text: str, citations: Collection[str]) -> str | None:
    """The word that calls a change common or rare in a claim that uses a share, or None."""
    used = [*SLOT.findall(text), *citations]
    if not any(_SHARE_SLOT.search(x) for x in used):
        return None
    found = _SHARE_WORDS.search(_NOT_RATED.sub(" ", SLOT.sub(" ", text)))
    return found.group(0) if found else None


def _scope_word(t: str) -> str | None:
    """The first policy word or phrase in the text, or in the text with the punctuation inside
    words removed."""
    for variant in (t, _INTRAWORD_PUNCT.sub("", t)):
        if (m := POLICY.search(variant)) is not None:
            return m.group(0)
    return None


def mentions_scope(text: str) -> bool:
    """Whether the text mentions prognosis, diagnosis, treatment or similar: the search the
    out-of-scope check makes, whatever else is wrong with the text."""
    return _scope_word(text.translate(_TYPOGRAPHIC)) is not None


def _check(claim: Claim, ctx: GroundingContext) -> tuple[str, str | None] | None:
    """(fixed reason, model-derived detail) when the claim must be removed, else None."""
    t = _ascii_text(claim.text)
    if t is None:
        return UNSUPPORTED_CHARACTER, None
    for slot in SLOT.findall(t):
        if slot not in ctx.values:
            return UNKNOWN_VALUE, slot
    if not claim.citations:
        return NO_CITATIONS, None
    for citation in claim.citations:
        if citation not in ctx.citable:
            return UNKNOWN_CITATION, citation
    if ctx.require_link and not any(linkable(x, ctx) for x in claim.citations):
        return NO_LINK, None
    if any(b in SLOT.sub(" ", t) for b in "{}"):
        return MALFORMED_SLOT, None
    if not _slot_boundaries_ok(t) or _stray_digits(t, ctx.gene_symbols):
        return MODEL_NUMBER, None
    if _NUMBER_WORDS.search(SLOT.sub(" ", t)):
        return NUMBER_WORDS, None
    t = _cyclins_as_genes(t, ctx.gene_symbols)
    if (label := _detached_label(t)) is not None:
        return DETACHED_LABEL, label
    if (share := _misplaced_share(t, ctx.gene_symbols)) is not None:
        return SHARE_MISPLACED, share
    if (word := _share_in_words(t, claim.citations)) is not None:
        return SHARE_WORDED, word
    if (word := _scope_word(t)) is not None:
        return OUT_OF_SCOPE, word
    if ctx.evolution_words:
        for variant in (t, _INTRAWORD_PUNCT.sub("", t)):
            if (m := EVOLUTION.search(SLOT.sub(" ", variant))) is not None:
                return EVOLUTIONARY, m.group(0)
    if (vid := misplaced_value(t, ctx.gene_symbols)) is not None:
        return MISPLACED_VALUE, vid
    if (what := contradiction(t, ctx.calls, ctx.gene_symbols, ctx.builds)) is not None:
        return CONTRADICTS, what
    return _two_hit_failure(t, ctx)


def _two_hit_failure(text: str, ctx: GroundingContext) -> tuple[str, str | None] | None:
    if (conflict := two_hit_conflict(text, ctx.calls)) is None:
        return None
    return TYPED_ANSWER if conflict[0] == "typed" else CONTRADICTS, conflict[1]


def without_support(claim: Claim) -> tuple[Claim, list[str]]:
    """The claim without its sentences about how well a result is supported, which only Onca
    writes, and those sentences. The claim itself when there are none."""
    text = claim.text.translate(_TYPOGRAPHIC)
    stays, gone = cut_support(text)
    return (claim.model_copy(update={"text": stays}), gone) if gone else (claim, [])


def _cut_and_check(
    claim: Claim, ctx: GroundingContext
) -> tuple[Claim, list[str], tuple[str, str | None] | None]:
    """What stays of a claim, the sentences cut from it, and why the whole claim must be removed
    (as `_check`), or None."""
    rest, gone = without_support(claim)
    if not gone:
        return rest, gone, _check(rest, ctx)
    is_empty = not rest.text.strip()
    failed = None if is_empty else _check(rest, ctx)
    # The two-hit check reads the whole claim too: a cut sentence may name the gene that the next
    # one speaks of ("Both of its copies ...").
    failed = failed or _two_hit_failure(claim.text.translate(_TYPOGRAPHIC), ctx)
    if failed is None and is_empty:
        failed = OVERSTATED, support_words(gone[0])
    return rest, gone, failed


def check_claim(claim: Claim, ctx: GroundingContext) -> str | None:
    """The reason (fixed Onca text, one of REMOVAL_REASONS) the claim must be removed, or
    None when what stays of it, without its sentences about support, passes every check."""
    failed = _cut_and_check(claim, ctx)[2]
    return None if failed is None else failed[0]


def _is_said(remark: str, said: str) -> bool:
    """Whether the text already says a remark: its words, or that independent evidence gave this
    answer ("independent evidence from ABSOLUTE disagrees")."""
    said = said.lower()
    answer = re.match(r"independent evidence: (disagrees|not tested|supported)", remark)
    if answer is not None and "independent evidence" in said:
        return answer[1] in said
    return remark.lower() in said


def _label(exploratory: bool, remarks: Sequence[str], said: str = "") -> str:
    """The label for the given statuses, leaving out anything the text already says."""
    words = ["exploratory"] if exploratory and "exploratory" not in said.lower() else []
    words += [r for r in dict.fromkeys(remarks) if r and not _is_said(r, said)]
    return f" ({', '.join(words)})" if words else ""


_TRAILING_STOP = re.compile(r"[.!?]*$")


def _rests_on(claim: Claim, text: str, ctx: GroundingContext) -> dict[str, Value | RefStatus]:
    """The values and results a claim inserts or cites that carry a label, by id."""
    out: dict[str, Value | RefStatus] = {}
    for i in [m.group(1) for m in SLOT.finditer(text)] + list(claim.citations):
        if (value := ctx.values.get(i)) is not None:
            if not value.descriptive:
                out[i] = value
        elif (status := ctx.ref_status.get(i)) is not None:
            out[i] = status
    return out


def render_claim(claim: Claim, ctx: GroundingContext) -> RenderedClaim:
    """Fill slots locally and label what is exploratory or lacks the support of independent
    evidence (its remark: "independent evidence: not tested").

    A descriptive value (what was counted, which panel) is never labelled. When every
    non-descriptive value the claim inserts has the same status, the claim gets that label (if
    any) once, at its end (before the final stop); when they differ -- a supported value next
    to an unsupported one included -- each keeps its own label where it is inserted. A claim
    that cites a labelled value or result without inserting it carries the label at its end."""
    text = _ascii_text(claim.text)
    if text is None:
        raise ValueError("render_claim called on an unchecked claim: unsupported character")
    remarks: dict[str, list[str]] = {}  # reader's name -> its remarks, for the closing line
    is_hidden = False
    if ctx.labels == "closing_line":
        rests_on = _rests_on(claim, text, ctx)
        remarked = {i: x for i, x in rests_on.items() if x.remark and i not in ctx.recorded}
        # Results with one measure's own remark in the claim, by local id.
        exact = {x.result_id for x in remarked.values() if x.result_id and not is_varied(x.status)}
        values = [i for i in remarked if i in ctx.values]
        # Values first, then results, as a reader meets them.
        for i in [*values, *(i for i in remarked if i not in ctx.values)]:
            if is_varied(remarked[i].status) and remarked[i].result_id in exact:
                continue  # "differs by measure" adds nothing beside a remark on the same result
            said_of = remarks.setdefault(remarked[i].name or i, [])
            if remarked[i].remark not in said_of:
                said_of.append(remarked[i].remark)
        # Inline only when the claim rests on exactly one value with a remark and no bare
        # reference with one; otherwise the closing line names everything.
        is_hidden = not (len(values) == 1 and len(remarked) == 1)
    # (display, exploratory, remark, descriptive)
    inserted: list[tuple[str, bool, str, bool]] = []
    for m in SLOT.finditer(text):
        if m.group(1) not in ctx.values:
            raise ValueError(
                f"render_claim called on an unchecked claim: unknown value {m.group(1)}"
            )
        slot_value = ctx.values[m.group(1)]
        labelled = not slot_value.descriptive
        inserted.append(
            (
                slot_value.display,
                labelled and slot_value.exploratory,
                slot_value.remark
                if labelled and not is_hidden and m.group(1) not in ctx.recorded
                else "",
                slot_value.descriptive,
            )
        )
    # Every non-descriptive value counts with its own status, a supported value (no remark)
    # included: one end label only when they all share it, else each keeps its own inline.
    one_label = len({(e, r) for _, e, r, d in inserted if not d}) <= 1
    inline_exploratory = any(e for _, e, _, _ in inserted)
    inline_remarks = [r for _, _, r, _ in inserted if r]
    shown = iter(
        display if one_label else display + _label(e, [r]) for display, e, r, _ in inserted
    )
    filled = SLOT.sub(lambda _m: next(shown), text)
    cited = _rests_on(claim, "", ctx)
    cited_exploratory = any(x.exploratory for x in cited.values())
    cited_remarks = [x.remark for i, x in cited.items() if x.remark and i not in ctx.recorded]
    if is_hidden:
        cited_remarks = []
    if one_label:
        suffix = _label(
            inline_exploratory or cited_exploratory, inline_remarks + cited_remarks, filled
        )
    else:
        suffix = _label(
            cited_exploratory and not inline_exploratory,
            [] if inline_remarks else cited_remarks,
            filled,
        )
    if suffix:
        stop = _TRAILING_STOP.search(filled)
        cut = stop.start() if stop is not None else len(filled)
        filled = filled[:cut].rstrip() + suffix + filled[cut:]
    return RenderedClaim(
        section=claim.section,
        kind=claim.kind,
        text=filled,
        citations=list(claim.citations),
        not_validated=bool(inline_remarks or cited_remarks or remarks),
        exploratory=inline_exploratory or cited_exploratory,
        unvalidated=list(remarks) if is_hidden else [],
        remarks=remarks if is_hidden else {},
    )


# A signature token, absorbing a preceding "signature " or "CIN signature " so that the model's
# "signature CX3" reads "CIN signature 3 (CX3)" rather than "signature CIN signature 3 (CX3)".
# The Drews et al. 2022 pan-cancer CIN signatures: CX1 to CX17. Other CX tokens are not named.
CIN_NUMBERS = range(1, 18)
_CX = re.compile(r"\b(?:(?i:(?:CIN\s+)?signature)\s+)?CX([0-9]{1,2})\b", re.ASCII)


def apply_cin_names(
    rendered: list[RenderedClaim], section_order: Sequence[str] | None = None
) -> list[RenderedClaim]:
    """Name CIN signatures the way a biologist reads them: the first mention of CXN (N from 1 to
    17) becomes "CIN signature N (CXN)", later mentions "CIN signature N"; any other CX token
    (CX0, CX18, CX01) is left as written. Applied by Onca to rendered text
    after grounding, so the model never writes the signature number.

    Claims are visited in the order a reader meets them: by `section_order` (sections first,
    claim order within a section) when given, else in list order. The returned list keeps the
    input order."""
    seen: set[str] = set()

    def name(m: re.Match[str]) -> str:
        number = m.group(1)
        if number.startswith("0") or int(number) not in CIN_NUMBERS:
            return m.group(0)  # not one of the Drews et al. signatures: left as written
        if number in seen:
            return f"CIN signature {number}"
        seen.add(number)
        return f"CIN signature {number} (CX{number})"

    order = list(range(len(rendered)))
    if section_order is not None:
        rank = {s: i for i, s in enumerate(section_order)}
        order.sort(key=lambda i: (rank.get(rendered[i].section, len(rank)), i))
    out = list(rendered)
    for i in order:
        out[i] = rendered[i].model_copy(update={"text": _CX.sub(name, rendered[i].text)})
    return out


def ground(
    claims: Sequence[Claim], ctx: GroundingContext, *, name_signatures: bool = True
) -> tuple[list[RenderedClaim], list[RemovedClaim]]:
    """Check and render claims, without their sentences about support. CIN signatures are named in
    claim order unless `name_signatures` is False (the report names them in section order instead).

    A removed entry holds the caller's own claim object only when the whole claim was removed. The
    sentences cut from a claim that is kept are an entry with a claim of their own."""
    rendered: list[RenderedClaim] = []
    removed: list[RemovedClaim] = []
    for claim in claims:
        rest, gone, failed = _cut_and_check(claim, ctx)
        if failed is not None:
            reason, detail = failed
            removed.append(RemovedClaim(claim=claim, reason=reason, detail=detail))
            continue
        rendered.append(render_claim(rest, ctx))
        if gone:
            cut = claim.model_copy(update={"text": " ".join(gone)})
            detail = support_words(gone[0])
            removed.append(RemovedClaim(claim=cut, reason=OVERSTATED, detail=detail))
    return (apply_cin_names(rendered) if name_signatures else rendered), removed


# For analyses saved before the two labels.
CLOSING = "Not yet validated against a truth set: "


def names_by_remark(rendered: Sequence[RenderedClaim]) -> dict[str, list[str]]:
    """Each remark -> the names it is said of, in the order a reader meets them."""
    groups: dict[str, dict[str, None]] = {}
    for c in rendered:
        for name in c.unvalidated:
            for remark in c.remarks.get(name, [OLD_REMARK]):
                groups.setdefault(remark, {})[name] = None
    return {remark: list(names) for remark, names in groups.items()}


def closing_line(rendered: Sequence[RenderedClaim]) -> str | None:
    """Onca's one line giving the label of each item the answer rests on that independent
    evidence does not fully support (spec section 8), each label once."""
    groups = names_by_remark(rendered)
    parts = [
        f"{CLOSING}{'; '.join(names)}."
        if remark == OLD_REMARK
        else f"{remark[0].upper()}{remark[1:]} - {'; '.join(names)}."
        for remark, names in groups.items()
    ]
    return " ".join(parts) or None


# The glossary entry on the two labels: the one entry a question about support can name.
LABELS_ENTRY = "g:validation"


def _item(i: str, ctx: GroundingContext) -> Value | RefStatus | None:
    """What an id names, when a label applies to it."""
    x = ctx.values.get(i) or ctx.ref_status.get(i)
    if x is None or x.unlabelled or (isinstance(x, Value) and x.descriptive):
        return None
    return x


def _full_names(i: str, x: Value | RefStatus, ctx: GroundingContext) -> list[str]:
    """An item's name, once for each tumour it is about when the name does not say."""
    name = x.name or i
    return [f"{tumour}: {name}" for tumour in ctx.about.get(i, ())] or [name]


def _parts(i: str, ctx: GroundingContext) -> dict[str, Value | RefStatus]:
    """The labelled values that make up a result whose own label only says that theirs differ;
    empty for any other. Found by name as well as by result: two tumours, or two re-runs, can
    share a result id, and many values have none."""
    x = _item(i, ctx)
    if x is None or not is_varied(x.status):
        return {}
    prefix, count, answer = i.partition("twohit:count:")
    if count:  # how many genes have an answer: the genes that have it
        genes = f"{prefix}twohit:"
        return {
            vid: v
            for vid, v in ctx.values.items()
            if vid.startswith(genes)
            and not vid.startswith(f"{genes}count:")
            and v.display == ANSWER_WORDS.get(answer)  # type: ignore[call-overload]
            and _item(vid, ctx) is not None
        }
    names = _full_names(i, x, ctx)
    heads = tuple(f"{name}: " for name in names)
    listed: list[str] | None = None
    if isinstance(x, Value):  # a list of genes: those genes only
        heads = (x.name.rpartition(": ")[0] + ": ",)
        listed = x.display.split(", ")
    out: dict[str, Value | RefStatus] = {}
    for vid, v in ctx.values.items():
        if _item(vid, ctx) is None or is_varied(v.status) or v.result_id != x.result_id:
            continue
        # A comparison's parts are its sides: the same finding in each tumour.
        if not (v.name in names if i in ctx.about else v.name.startswith(heads)):
            continue
        if listed is None or v.name.rpartition(": ")[2] in listed:
            out[vid] = v
    return out


def _is_unbadged(i: str, ctx: GroundingContext) -> bool:
    """Whether an id is a two-hit answer that carries no label ("one hit", "possible")."""
    x = ctx.values.get(i)
    return x is not None and x.descriptive and "twohit:" in i


def _entries(ids: Sequence[str], ctx: GroundingContext) -> list[tuple[str, str, list[str]]]:
    """What the record says, as (id asked, label, names), each name and label once. A line prints
    only the first MAX_NAMES of its names."""
    out: list[tuple[str, str, list[str]]] = []
    said: set[tuple[str, str]] = set()  # (name, label)
    for i in dict.fromkeys(ids):
        if (x := _item(i, ctx)) is None:
            continue
        groups: dict[str, list[str]] = {}  # label -> the names that carry it
        for part in _parts(i, ctx).values():
            names = groups.setdefault(part.status, [])
            if part.name not in names:
                names.append(part.name)
        about = " and ".join(ctx.about.get(i, ()))
        groups = groups or {x.status: [f"{about}: {x.name or i}" if about else x.name or i]}
        for label, names in groups.items():
            if names := [n for n in names if (n, label) not in said]:
                said |= {(n, label) for n in names[:MAX_NAMES]}
                out.append((i, label, names))
    return out


def recorded_ids(ids: Sequence[str], ctx: GroundingContext) -> frozenset[str]:
    """Every id whose label `support_record` really prints for `ids`: those named, the parts of a
    result, and any other id of the same result and label (a result and its values, a lookup).
    A gene behind "and N others" is not one, nor is a result with a weak part left unnamed."""
    printed = {(n, label) for _, label, names in _entries(ids, ctx) for n in names[:MAX_NAMES]}
    shown: dict[str, Value | RefStatus] = {}
    for i in ids:
        if (x := _item(i, ctx)) is None:
            continue
        parts = _parts(i, ctx)
        shown |= {k: p for k, p in parts.items() if (p.name, p.status) in printed}
        if not parts:
            shown[i] = x
    said = {
        (x.result_id, x.status, name) for i, x in shown.items() for name in _full_names(i, x, ctx)
    }

    def is_said(i: str, y: Value | RefStatus) -> bool:
        is_whole = isinstance(y, RefStatus)
        same = [n for r, s, n in said if r == y.result_id and s == y.status]
        return all(
            any(
                name == n or name.startswith(f"{n}: ") or (is_whole and n.startswith(f"{name}: "))
                for n in same
            )
            for name in _full_names(i, y, ctx)
        )

    def is_covered(i: str, y: Value | RefStatus) -> bool:
        """Whether nothing weak in a result is left unsaid. The measures of one result count by
        label ("differs by measure" adds nothing beside it), its genes each by name."""
        parts = _parts(i, ctx)
        if not parts:
            return is_said(i, y)
        labels = {s for r, s, _ in said if r == y.result_id}
        by_label = y.status == varies("measure")
        return any(is_said(k, p) for k, p in parts.items()) and all(
            p.status in labels if by_label else is_said(k, p) for k, p in parts.items() if p.remark
        )

    return frozenset(
        i
        for i in (*ctx.values, *ctx.ref_status)
        if (y := _item(i, ctx)) is not None and is_covered(i, y)
    )


def asked_ids(ids: Sequence[str], ctx: GroundingContext) -> list[str]:
    """The ids a question about support names, then the values recorded with them: what Onca's
    other lines (failed checks, the gain-timing caveat) follow besides the claims."""
    named = [i for i in ids if i in ctx.values or i in ctx.ref_status]
    return list(dict.fromkeys([*named, *(i for i in ctx.values if i in ctx.recorded)]))


def support_record(
    ids: Sequence[str], ctx: GroundingContext, glossary: Sequence[GlossaryEntry]
) -> list[str]:
    """Onca's own lines on how well the named results are supported, in the order asked and each
    once: the full label of each, or of its parts when theirs differ, then what the labels mean.
    A two-hit answer without a label is said to have none. Any other id that is unknown or carries
    no label is left out."""
    entries: dict[str, list[tuple[str, list[str]]]] = {}
    for i, label, names in _entries(ids, ctx):
        entries.setdefault(i, []).append((label, names))
    lines: list[str] = []
    has_heading = False
    for i in dict.fromkeys(ids):
        if i == LABELS_ENTRY:
            lines += [e.text for e in glossary if e.id == i]
            continue
        found: list[str] = []
        if _is_unbadged(i, ctx):
            x = ctx.values[i]
            found = [f"{name} ({x.display}): {NO_BADGE}" for name in _full_names(i, x, ctx)]
        for label, names in entries.get(i, []):
            # Parts share the name of their result: it is said once.
            head = names[0].rpartition(": ")[0] + ": "
            if len(names) > 1 and all(n.startswith(head) for n in names):
                named = head + name_list([n.removeprefix(head) for n in names])
            else:
                named = name_list(names)
            found.append(f"{named}: {label}.")
        if found and not has_heading:
            found[0] = f"{RECORD_HEADING} {found[0]}"
            has_heading = True
        lines += found
        is_narrow = any(label == label_words(NARROW_KEY) for label, _ in entries.get(i, []))
        if is_narrow and NARROW not in lines:
            lines.append(NARROW)
    labels = [label for found_here in entries.values() for label, _ in found_here]
    has_new = any(names_labels(x) for x in labels)
    lines += [LABELS_SCOPE] if has_new else []
    if any(is_old_label(x) for x in labels):
        lines.append(PREDATES_SOME if has_new else PREDATES_LABELS)
    return lines
