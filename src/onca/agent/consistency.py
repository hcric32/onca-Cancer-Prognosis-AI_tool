"""Whether a claim's plain statements agree with the analysis (review REP-2).

Two checks used by ``onca.agent.grounding``: a statement that contradicts the calls the model was
given ("TP53 is deep-deleted" when it is not), and a value slot written beside another item's
name ("Ploidy is {aneuploidy.score}"). Both read only the local value registry.

They are built not to drop a true sentence, so they judge only plain statements in a few fixed
forms, and leave alone any sentence with a negation, a condition, a part ("partly gained") or
wording about cut-offs, other tumours or general knowledge. They catch slips, not every error.
"""

from __future__ import annotations

import re
from collections.abc import Collection, Iterator, Mapping
from functools import cache
from typing import Protocol

SLOT_ID = re.compile(r"\{([A-Za-z0-9_.:\-]+)\}")
_ARM = r"(?:1[0-9]|2[0-2]|[1-9]|X)[pq]"

# A sentence with any of these is not a plain statement about this tumour's calls.
_NOT_PLAIN = re.compile(
    r"\b(?:no|not|none|never|neither|nor|without|lack\w*|absen\w*|cannot|\w+n't|if|whether|would|"
    r"could|might|may|unless|when|becom\w*|became|rather|instead|unlike|than|until|except|"
    r"common\w*|typical\w*|often|usual\w*|expect\w*|next|TCGA|types?|cohort|reference|"
    r"raised|lowered|cutoffs?|cut-offs?|thresholds?|means?|define\w*|example|part|parts|partly|"
    r"partial\w*|most|mostly|largely|some|only|borderline|nearly|almost|close|near|re-?runs?|"
    r"exploratory|link\w*|associat\w*|caus\w*|mechanism\w*|pathways?|signatures?|known)\b",
    re.I,
)
_CONDITIONAL = re.compile(
    r"\b(?:if|whether|would|could|might|may|unless|when|were|rather|instead|means?|define\w*)\b",
    re.I,
)
_SENTENCE_END = re.compile(r"[.;:!?](?:\s+|$)")

_ADVERBS = r"(?:(?:both|all|each|also|clearly|fully|called|labelled|labeled|reported|seen as)\s+)*"
_IS = r"(?:is|are|was|were|has been|have been)\s+" + _ADVERBS
# Words for a state -> the calls that agree with them.
_GAIN = frozenset({"gain", "amplification"})
_LOSS = frozenset({"loss", "deep deletion"})
_STATE_ADJECTIVES: dict[str, frozenset[str]] = {
    "gained": _GAIN,
    "lost": _LOSS,
    "amplified": frozenset({"amplification"}),
    "deep-deleted": frozenset({"deep deletion"}),
    "deeply deleted": frozenset({"deep deletion"}),
    "homozygously deleted": frozenset({"deep deletion"}),
    "deleted": _LOSS,
    "neutral": frozenset({"neutral"}),
    "unchanged": frozenset({"neutral"}),
}
_STATE_NOUNS: dict[str, frozenset[str]] = {
    "gain": _GAIN,
    "loss": _LOSS,
    "amplification": frozenset({"amplification"}),
    "deep deletion": frozenset({"deep deletion"}),
    "homozygous deletion": frozenset({"deep deletion"}),
}
_ADJECTIVE = "(?P<state>" + "|".join(sorted(_STATE_ADJECTIVES, key=len, reverse=True)) + r")\b"
_NOUN = "|".join(sorted(_STATE_NOUNS, key=len, reverse=True))
_NOUNS = r"(?P<state>gains?|loss(?:es)?|amplifications?|(?:deep|homozygous) deletions?)"
# These arm words have no arm-level call to compare with.
_NOT_ARM_STATES = frozenset({"amplification", "deep deletion"})

_DOUBLING = r"(?:whole[- ])?genome[- ]doubling(?:\s+\(WGD\))?"
_DOUBLED = re.compile(
    r"\b(?:genome|tumou?r|sample|profile)\s+(?:is|was|has been|has)\s+"
    r"(?:whole-genome\s+)?doubled\b|"
    r"\b(?:undergone|undergoes|underwent|evidence of|signs? of|shows|carries)\s+(?:an?\s+)?"
    + _DOUBLING
    + r"|\b"
    + _DOUBLING
    + r"\s+(?:is|was)\s+(?:present|called|detected|found|seen)\b",
    re.I,
)
_NOT_DOUBLED = re.compile(
    r"\bno\s+(?:(?:evidence|signs?)\s+of\s+)?"
    + _DOUBLING
    + r"|\b(?:genome|tumou?r|sample|profile)\s+(?:is|was|has)\s+not\s+(?:been\s+)?"
    r"(?:whole-genome\s+)?(?:doubled|undergone\s+(?:an?\s+)?" + _DOUBLING + r")",
    re.I,
)

_BUILD = re.compile(r"\b(GRCh3[78]|hg19|hg38)\b", re.I)
_BUILD_NAMES = {"grch37": "GRCh37", "hg19": "GRCh37", "grch38": "GRCh38", "hg38": "GRCh38"}

_ARM_CALL_ID = re.compile(r"(?:^|:)aneuploidy\.calls\.([0-9X]+[pq])$")
_GENE_VALUE_ID = re.compile(r"(?:^|:)gene_cn\.genes\.(.+)\.(state|copy_number)$")
_EVENT_ID = re.compile(r"(?:^|:)evolution\.[a-z]+\.([A-Za-z0-9-]+)_(gain|loss|loh|amp|del)\b")
_EVENT_CALLS = {
    "gain": "gain",
    "loss": "loss",
    "loh": "loss",
    "amp": "amplification",
    "del": "deep deletion",
}

# A measure's name -> the value it may stand beside. Only these values are compared.
_MEASURES: dict[str, frozenset[str]] = {
    "ploidy": frozenset({"ploidy.ploidy", "ploidy.segment_weighted_ploidy"}),
    "purity": frozenset({"ploidy.purity"}),
    "aneuploidy score": frozenset({"aneuploidy.score"}),
    "wgii": frozenset({"wgii.wgii"}),
}
_COMPARED_VALUES = frozenset().union(
    *_MEASURES.values(),
    {"ploidy.fraction_genome_altered", "loh.loh_fraction", "loh.homdel_fraction"},
    {"wgd.fraction_major_cn_ge_2", "aneuploidy.arms_called"},
)
_MEASURE_BESIDE_SLOT = re.compile(
    r"\b(ploidy|purity|aneuploidy score|wGII)\s+(?:(?:is|was|of|at|=)\s+)?\(?"
    r"\{([A-Za-z0-9_.:\-]+)\}",
    re.I,
)
# Between one gene or arm and the value said of it: "MYC is at {...}". A singular verb only:
# in "KAT7 and COL1A1 at {...} copies" one value stands for the whole list.
_BESIDE = re.compile(r"\s+(?:is|was|is at|was at|sits at|is called|has copy number)\s+\(?")


class _HasDisplay(Protocol):
    @property
    def display(self) -> str: ...


Values = Mapping[str, _HasDisplay]


def _calls(values: Values, genes: Collection[str]) -> dict[str, set[str]]:
    """Every arm and gene -> the calls it has in any tumour or re-run the values cover. A panel
    gene without a state is unchanged where the gene tool ran, unless listed as not covered."""
    calls: dict[str, set[str]] = {}
    not_covered: set[str] = set()
    gene_tool = False
    for vid, v in values.items():
        if (m := _ARM_CALL_ID.search(vid)) is not None:
            calls.setdefault(m[1], set()).add(v.display)
        elif (m := _GENE_VALUE_ID.search(vid)) is not None:
            gene_tool = True
            if m[2] == "state":
                calls.setdefault(m[1], set()).add(v.display)
        elif vid.rpartition(":")[2].startswith("gene_cn."):
            gene_tool = True
            if vid.endswith("gene_cn.not_covered"):
                not_covered |= set(v.display.split(", "))
    if gene_tool:
        for g in genes:
            if g not in calls:
                calls[g] = {"not covered"} if g in not_covered else {"neutral"}
    # An event of the evolution path is called against its own baseline: its wording is allowed.
    for vid in values:
        if (m := _EVENT_ID.search(vid)) is not None and m[1] in calls:
            calls[m[1]].add(_EVENT_CALLS[m[2]])
    return calls


@cache
def _patterns(genes: frozenset[str]) -> tuple[re.Pattern[str], ...]:
    """(one item, "<items> are <state>", "<state> of <items>", "<item> <state>")."""
    names = "|".join(re.escape(g) for g in sorted(genes, key=lambda g: (-len(g), g)))
    symbol = f"{_ARM}|{names}" if names else _ARM
    item = rf"(?<![A-Za-z0-9-])(?:{symbol})(?![A-Za-z0-9-])"
    aside = r"(?:\s*\([^()]*\))?"
    joined = r"(?:\s*,\s*and\s+|\s*,\s*|\s+and\s+)(?:arms?\s+)?"
    # "gain of 1q and 17p is lost": the 17p belongs to the next statement, not to the list.
    own = item + aside + rf"(?!\s+(?:{_NOUN}|{_IS}{_ADJECTIVE.replace('?P<state>', '?:')}))"
    return (
        re.compile(item),
        re.compile(
            rf"(?P<lead>(?:^|\b(?:arms?|genes?)\s+))?"
            rf"(?P<items>{item}{aside}(?:{joined}{item}{aside})*)"
            rf"\s+(?:arms?\s+)?{_IS}{_ADJECTIVE}"
        ),
        re.compile(
            rf"\b{_NOUNS}\s+of\s+(?:both\s+)?(?:the\s+)?(?:chromosome\s+)?(?:arms?\s+|genes?\s+)?"
            rf"(?P<items>{own}(?:{joined}{own})*)",
            re.I,
        ),
        re.compile(rf"(?P<items>{item}){aside}\s+(?P<state>{_NOUN})\b(?!\s+of\s+heterozygosity)"),
    )


def _statements(sentence: str, genes: frozenset[str]) -> Iterator[tuple[str, frozenset[str]]]:
    """(arm or gene, the calls that would agree) of each plain statement in the sentence."""
    item, are, of, noun = _patterns(genes)
    for m in are.finditer(sentence):
        items = [x[0] for x in item.finditer(m["items"])]
        if m["lead"] is None:  # "TP53 lies on 17p, and 1q is gained": only 1q is the subject
            items = items[-1:]
        for name in items:
            yield name, _STATE_ADJECTIVES[m["state"]]
    for pattern in (of, noun):
        for m in pattern.finditer(sentence):
            state = m["state"].lower()
            state = "loss" if state == "losses" else state
            agree = _STATE_NOUNS.get(state) or _STATE_NOUNS[state.removesuffix("s")]
            for x in item.finditer(m["items"]):
                yield x[0], agree


def contradiction(
    text: str, values: Values, genes: frozenset[str], builds: frozenset[str]
) -> str | None:
    """What in the text contradicts the analysis ("TP53", "whole-genome doubling", "hg19"), or
    None. A call that holds in any tumour or re-run of the conversation agrees."""
    plain = SLOT_ID.sub("~", text)
    sentences = [s for s in _SENTENCE_END.split(plain) if s.strip()]
    calls = _calls(values, genes)
    doubled = {v.display for k, v in values.items() if k.rpartition(":")[2] == "wgd.wgd"}
    for sentence in sentences:
        if not _CONDITIONAL.search(sentence):
            no = _NOT_DOUBLED.search(sentence)
            if no is not None and doubled == {"yes"}:
                return no[0]
            if (
                doubled == {"no"}
                and not _NOT_PLAIN.search(sentence)
                and (yes := _DOUBLED.search(sentence)) is not None
            ):
                return yes[0]
        if _NOT_PLAIN.search(sentence):
            continue
        for name, agree in _statements(sentence.strip(), genes):
            known = calls.get(name)
            if not known:
                continue
            if re.fullmatch(_ARM, name) and agree <= _NOT_ARM_STATES:
                continue
            if not known & agree:
                return name
    named = {_BUILD_NAMES[m[1].lower()]: m[1] for m in _BUILD.finditer(plain)}
    if builds and named and not set(named) & builds and not _CONDITIONAL.search(plain):
        return next(iter(named.values()))
    return None


def misplaced_value(text: str, genes: frozenset[str]) -> str | None:
    """The id of the first value written beside another item's name, or None: a gene's or arm's
    value in a claim that names other genes or arms but not its own, directly after another
    name, or in a list out of the order of the names; and a genome-wide value beside another
    measure's name."""
    for m in _MEASURE_BESIDE_SLOT.finditer(text):
        value = m[2].rpartition(":")[2]
        if value in _COMPARED_VALUES and value not in _MEASURES[m[1].lower()]:
            return m[2]
    item = _patterns(genes)[0]
    plain = SLOT_ID.sub(lambda m: " " * len(m[0]), text)  # same positions, no ids
    named = [(m.start(), m[0]) for m in item.finditer(plain)]  # (position, name)
    for id_pattern, is_arm in ((_ARM_CALL_ID, True), (_GENE_VALUE_ID, False)):
        own_kind = [(at, n) for at, n in named if bool(re.fullmatch(_ARM, n)) is is_arm]
        slots: dict[str, list[tuple[int, str, str]]] = {}  # field -> (position, id, name)
        for s in SLOT_ID.finditer(text):
            if (v := id_pattern.search(s[1])) is not None:
                slots.setdefault("" if is_arm else v[2], []).append((s.start(), s[1], v[1]))
        names = list(dict.fromkeys(n for _, n in own_kind))
        for found in slots.values():
            # A list ("A and B are at {b} and {a}") is only judged when each name has a value.
            order = list(dict.fromkeys(n for _, _, n in found))
            swapped = sorted(order) == sorted(names) and order != names
            for at, vid, name in found:
                before = [(p, n) for p, n in own_kind if p < at]
                if not names or (before and before[-1][1] == name):
                    continue
                beside = before and _BESIDE.fullmatch(text[before[-1][0] + len(before[-1][1]) : at])
                if name not in names or swapped or beside:
                    return vid
    return None
