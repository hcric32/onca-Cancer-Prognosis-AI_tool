"""Whether a claim's plain statements agree with the analysis (review REP-2).

Two checks used by ``onca.agent.grounding``: a statement that contradicts every analysis in the
conversation ("TP53 is deep-deleted" when it is not), and a value slot written beside another
item's name ("Ploidy is {aneuploidy.score}"). Both are local.

They must not remove a true sentence, so they judge only a few fixed forms whose subject is the
arm or gene itself ("8q is gained", "there is loss of 3p"). An arm that only says where something
lies ("CCND1 on 11q is gained") is not judged. They catch slips, not every error.
"""

from __future__ import annotations

import re
from collections.abc import Iterator, Mapping, Sequence
from dataclasses import dataclass, field
from functools import cache

from onca.results import AnalysisResults

SLOT_ID = re.compile(r"\{([A-Za-z0-9_.:\-]+)\}")
_ARM = r"(?:1[0-9]|2[0-2]|[1-9]|X)[pq]"

_NEGATED = re.compile(
    r"\b(?:no|not|none|never|neither|nor|without|lack\w*|absen\w*|cannot|\w+n't|unlike|except)\b",
    re.I,
)
# A sentence with any of these is not a plain statement about a whole arm or gene of a tumour.
_HEDGED = re.compile(
    r"\b(?:if|whether|would|could|might|may|unless|when|becom\w*|became|rather|instead|than|"
    r"until|although|though|however|despite|"
    r"common\w*|typical\w*|often|usual\w*|expect\w*|next|TCGA|types?|cohort|reference|"
    r"raised|lowered|cutoffs?|cut-offs?|thresholds?|means?|define\w*|example|"
    r"part|parts|partly|partial\w*|most|mostly|largely|some|only|borderline|nearly|almost|"
    r"close|near|around|within|focal\w*|regions?|segments?|locus|loci|distal\w*|proximal\w*|"
    r"telomer\w*|centromer\w*|ends?|tip|allel\w*|heterozyg\w*|LOH|"
    r"relative|against|compared|versus|diploid|convert\w*|lift\w*|"
    r"weak\w*|short|exclud\w*|ruled|fail\w*|need\w*|requir\w*|wrong|too|re-?runs?|"
    r"exploratory|link\w*|associat\w*|caus\w*|mechanism\w*|pathways?|signatures?|known)\b",
    re.I,
)
_SENTENCE_END = re.compile(r"[.!?](?:\s+|$)")
_ASIDE = re.compile(r"\s*\([^()]*\)")
# What may stand between the start of a clause and the arm or gene it is about.
_SUBJECT = re.compile(
    r"(?:^|[,;:]|\b(?:and|but|while|whereas))\s*(?:(?:and|but|while|whereas|also|both|the)\s+)*"
    r"(?:chromosome\s+)?(?:(?:arms?|genes?)\s+)?$",
    re.I,
)
# "Along its lower stretch, 8q is gained": the sentence is about a place on the arm. "In {t.B},
# 8q is gained" is not.
_PLACED = re.compile(
    r"^(?:along|over|across|at|towards?|from|inside|on|for|by|through\w*|beyond|past|up|down|"
    r"in(?!\s+(?:~|tumou?r|both|each|this|the\s+(?:tumou?r|profile|sample|genome))))\b",
    re.I,
)
# What may follow the state: the end of the clause, or the tumour it is said of ("in {t.A}").
_CLAUSE_END = (
    r"(?=\s*(?:$|[,;:])|\s+(?:and|but|while|whereas)\b|"
    r"\s+in\s+(?:~|tumou?r|both|each|this|the\s+(?:tumou?r|profile|sample|genome)))"
)

_IS = (
    r"(?:is|are|was|were|has been|have been)\s+"
    r"(?:(?:both|all|each|also|clearly|fully|called|labelled|labeled|reported|seen as)\s+)*"
)
_GAIN = frozenset({"gain", "amplification"})
_LOSS = frozenset({"loss", "deep deletion"})
_NEUTRAL = frozenset({"neutral", "not assessed"})
# Words for a state -> the calls that agree with them.
_STATE_ADJECTIVES: dict[str, frozenset[str]] = {
    "gained": _GAIN,
    "lost": _LOSS,
    "amplified": frozenset({"amplification"}),
    "deep-deleted": frozenset({"deep deletion"}),
    "deeply deleted": frozenset({"deep deletion"}),
    "homozygously deleted": frozenset({"deep deletion"}),
    "deleted": _LOSS,
    "neutral": _NEUTRAL,
    "unchanged": _NEUTRAL,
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
_PRESENT = r"\s+(?:is|are|was|were)\s+(?:present|seen|called|found|detected)\b"
# These arm words have no arm-level call to compare with.
_NOT_ARM_STATES = frozenset({"amplification", "deep deletion"})

_DOUBLING = r"(?:whole[- ])?genome[- ]doubling"
_DOUBLED = re.compile(
    r"\b(?:genome|tumou?r|sample|profile)\s+(?:is|was|has been)\s+(?:whole-genome\s+)?doubled"
    + _CLAUSE_END
    + r"|\b(?:undergone|underwent|evidence of|signs? of|shows|carries)\s+(?:an?\s+)?"
    + _DOUBLING
    + _CLAUSE_END
    + r"|\b"
    + _DOUBLING
    + r"\s+(?:is|was)\s+(?:present|called|detected|found|seen)"
    + _CLAUSE_END,
    re.I,
)
_NOT_DOUBLED = re.compile(
    r"\bno\s+(?:(?:evidence|signs?)\s+of\s+)?"
    + _DOUBLING
    + r"(?:\s+(?:is|was)\s+(?:present|called|detected|found|seen))?"
    + _CLAUSE_END
    + r"|\b(?:genome|tumou?r|sample|profile)\s+(?:is|was|has)\s+not\s+(?:been\s+)?"
    r"(?:(?:whole-genome\s+)?doubled|undergone\s+(?:an?\s+)?" + _DOUBLING + ")" + _CLAUSE_END,
    re.I,
)

_BUILD = re.compile(r"\b(GRCh3[78]|hg19|hg38)\b", re.I)
_BUILD_NAMES = {"grch37": "GRCh37", "hg19": "GRCh37", "grch38": "GRCh38", "hg38": "GRCh38"}

_ARM_CALL_ID = re.compile(r"(?:^|:)aneuploidy\.calls\.([0-9X]+[pq])$")
_GENE_VALUE_ID = re.compile(r"(?:^|:)gene_cn\.genes\.(.+)\.(state|copy_number)$")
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
    r"\b(ploidy|purity|aneuploidy score|wGII)\s+(?:(?:is|was|of|at|=)\s+)?"
    r"(?:\{([A-Za-z0-9_.:\-]+)\}|\(\{([A-Za-z0-9_.:\-]+)\}\))",
    re.I,
)
# Between one gene or arm and the value said of it: "MYC is at {...}". A singular verb only:
# in "KAT7 and COL1A1 at {...} copies" one value stands for the whole list.
_BESIDE = re.compile(r"\s+(?:is|was|is at|was at|sits at|is called|has copy number)\s+\(?")
_LIST_BESIDE = re.compile(r"\s+(?:are|were)\s+(?:(?:at|called)\s+)?")


@dataclass(frozen=True)
class SourceCalls:
    """The calls of one analysis: one tumour, or one re-run of it."""

    items: Mapping[str, frozenset[str]] = field(default_factory=dict)  # arm or gene -> calls
    doubled: bool | None = None  # None: the doubling call was not made


def source_calls(results: AnalysisResults) -> SourceCalls:
    """Every arm and gene call of one analysis, neutral and not covered ones included. An event
    of the evolution path is called against its own baseline, so its wording is allowed too."""

    def data(tool: str) -> Mapping[str, object]:
        r = results.tool_results.get(tool)
        return r.data if r is not None and r.status.value == "ok" else {}

    items: dict[str, set[str]] = {}
    arms, genes = data("aneuploidy").get("calls"), data("gene_cn").get("genes")
    if isinstance(arms, Mapping):
        for arm, call in arms.items():
            items[str(arm)] = {str(call).replace("_", " ")}
    if isinstance(genes, Mapping):
        for gene, info in genes.items():
            if isinstance(info, Mapping) and info.get("state") is not None:
                items[str(gene)] = {str(info["state"]).replace("_", " ")}
    for e in results.evolution.events if results.evolution is not None else []:
        name, _, kind = e.event_id.rpartition("_")
        if name in items and kind in _EVENT_CALLS:
            items[name].add(_EVENT_CALLS[kind])
    wgd = data("wgd").get("wgd")
    return SourceCalls(
        items={k: frozenset(v) for k, v in items.items()},
        doubled=wgd if isinstance(wgd, bool) else None,
    )


@cache
def _patterns(genes: frozenset[str]) -> tuple[re.Pattern[str], ...]:
    """(one item, "<items> are <state>", "there is <state> of <items>", "<state> of <items> is
    seen", "<item> <state> is seen", "the tumour shows <item> <state>")."""
    names = "|".join(re.escape(g) for g in sorted(genes, key=lambda g: (-len(g), g)))
    symbol = f"{_ARM}|{names}" if names else _ARM
    item = rf"(?<![A-Za-z0-9-])(?:{symbol})(?![A-Za-z0-9-])"
    joined = r"(?:\s*,\s*and\s+|\s*,\s*|\s+and\s+)(?:arms?\s+)?"
    # "gain of 1q and 17p is lost": the 17p belongs to the next statement, not to the list.
    own = item + rf"(?!\s+(?:{_NOUN}|{_IS}{_ADJECTIVE.replace('?P<state>', '?:')}))"
    of = (
        rf"{_NOUNS}\s+of\s+(?:both\s+)?(?:the\s+)?(?:chromosome\s+)?(?:arms?\s+|genes?\s+)?"
        rf"(?P<items>{own}(?:{joined}{own})*)"
    )
    one = rf"(?P<items>{item})\s+(?P<state>{_NOUN})\b"
    return (
        re.compile(item),
        re.compile(
            rf"(?P<items>{item}(?:{joined}{item})*)\s+(?:arms?\s+)?{_IS}{_ADJECTIVE}{_CLAUSE_END}"
        ),
        re.compile(rf"\b(?:there|There)\s+(?:is|are|was|were)\s+(?:an?\s+)?{of}{_CLAUSE_END}"),
        re.compile(rf"(?:^|[;:]\s*)(?:(?:A|An|The)\s+)?(?i:{of}){_PRESENT}{_CLAUSE_END}"),
        re.compile(rf"{one}{_PRESENT}{_CLAUSE_END}"),
        re.compile(
            rf"\b(?:genome|tumou?r|sample|profile)\s+(?:shows|has|carries)\s+(?:an?\s+)?"
            rf"{one}{_CLAUSE_END}"
        ),
    )


def _statements(sentence: str, genes: frozenset[str]) -> Iterator[tuple[str, str, frozenset[str]]]:
    """(arm or gene, state word, the calls that would agree) of each plain statement."""
    item, are, there, of, noun, shows = _patterns(genes)
    placed = _PLACED.search(sentence) is not None
    for pattern in (are, there, of, noun, shows):
        for m in pattern.finditer(sentence):
            if pattern in (are, noun) and _SUBJECT.search(sentence[: m.start()]) is None:
                continue  # "CCND1 on 11q is gained", "the end of 8q is gained"
            word = m["state"].lower()
            agree = _STATE_ADJECTIVES.get(word) or _STATE_NOUNS.get(word)
            if agree is None:
                agree = _LOSS if word == "losses" else _STATE_NOUNS[word.removesuffix("s")]
            for x in item.finditer(m["items"]):
                if not (placed and re.fullmatch(_ARM, x[0])):
                    yield x[0], word, agree


def contradiction(
    text: str, sources: Sequence[SourceCalls], genes: frozenset[str], builds: frozenset[str]
) -> str | None:
    """What in the text contradicts the analysis ("TP53", "whole-genome doubling", "hg19"), or
    None. A statement that holds in any source (tumour or re-run) stands."""
    plain = _ASIDE.sub("", SLOT_ID.sub("~", text))
    doubled = {s.doubled for s in sources}
    for sentence in (s.strip() for s in _SENTENCE_END.split(plain)):
        if _HEDGED.search(sentence):
            continue
        if doubled == {True} and (no := _NOT_DOUBLED.search(sentence)) is not None:
            return no[0]
        if _NEGATED.search(sentence):
            continue
        if doubled == {False} and (yes := _DOUBLED.search(sentence)) is not None:
            return yes[0]
        for name, word, agree in _statements(sentence, genes):
            known = [s.items[name] for s in sources if name in s.items]
            if not known or any(calls & agree for calls in known):
                continue
            if re.fullmatch(_ARM, name) and agree <= _NOT_ARM_STATES:
                continue
            if word == "unchanged" and len(sources) > 1:
                continue  # it can mean "the same as in the other analysis"
            return name
    named = {_BUILD_NAMES[m[1].lower()]: m[1] for m in _BUILD.finditer(plain)}
    if (
        builds
        and named
        and not set(named) & builds
        and not _HEDGED.search(plain)
        and not _NEGATED.search(plain)
    ):
        return next(iter(named.values()))
    return None


def misplaced_value(text: str, genes: frozenset[str]) -> str | None:
    """The id of the first value written beside another item's name, or None: a gene's or arm's
    value said directly of another one ("MYC is at {CCND1's}"), a list of values out of the
    order of its names, and a genome-wide value beside another measure's name."""
    for m in _MEASURE_BESIDE_SLOT.finditer(text):
        vid = m[2] or m[3]
        value = vid.rpartition(":")[2]
        if value in _COMPARED_VALUES and value not in _MEASURES[m[1].lower()]:
            return vid
    item = _patterns(genes)[0]
    plain = SLOT_ID.sub(lambda m: " " * len(m[0]), text)  # same positions, no ids
    named = list(item.finditer(plain))
    for id_pattern, is_arm in ((_ARM_CALL_ID, True), (_GENE_VALUE_ID, False)):
        own_kind = [n for n in named if bool(re.fullmatch(_ARM, n[0])) is is_arm]
        slots = [
            (s, v[1]) for s in SLOT_ID.finditer(text) if (v := id_pattern.search(s[1])) is not None
        ]
        for s, name in slots:
            before = [n for n in own_kind if n.start() < s.start()]
            if (
                before
                and before[-1][0] != name
                and _BESIDE.fullmatch(text[before[-1].end() : s.start()])
                and _SUBJECT.search(text[: before[-1].start()])
            ):
                return s[1]
        names, order = [n[0] for n in own_kind], [name for _, name in slots]
        if (
            len(names) > 1
            and names != order
            and sorted(names) == sorted(order)
            and _LIST_BESIDE.fullmatch(text[own_kind[-1].end() : slots[0][0].start()])
        ):
            return slots[0][0][1]
    return None
