"""Whether a claim's plain statements agree with the analysis (review REP-2).

Three checks used by ``onca.agent.grounding``: a statement that contradicts every analysis in the
conversation ("TP53 is deep-deleted" when it is not), a value slot written beside another
item's name ("Ploidy is {aneuploidy.score}"), and an answer of the two-hit check typed instead of
inserted, or denied ("BAP1 has both copies hit"). All are local.

The first two must not remove a true sentence, so they judge only a few fixed forms whose subject
is the arm or gene itself ("8q is gained", "there is loss of 3p"). An arm that only says where
something lies ("CCND1 on 11q is gained") is not judged. They catch slips, not every error. The
third removes typed two-hit answers, wrong denials and wrong uses of "no hit found" for the panel's
tumour suppressors; it is stricter on purpose, and can remove true sentences.
"""

from __future__ import annotations

import re
from collections.abc import Callable, Iterator, Mapping, Sequence
from dataclasses import dataclass, field
from functools import cache
from itertools import zip_longest
from typing import Literal

from onca.annotation import gene_panel
from onca.genome import GenomeBuild
from onca.results import AnalysisResults
from onca.validation_wording import is_old_label, is_varied, said_calculated, supported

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
    # Tumour suppressor -> its two-hit answer. None: the check did not run on this analysis.
    two_hit: Mapping[str, str] | None = None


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
    block = results.two_hit
    ran = block is not None and block.state != "not_recomputed"
    return SourceCalls(
        items={k: frozenset(v) for k, v in items.items()},
        doubled=wgd if isinstance(wgd, bool) else None,
        two_hit={g.gene: g.answer for g in block.genes} if block is not None and ran else None,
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
    order of its names, a genome-wide value beside another measure's name, and a two-hit answer
    that does not follow its own gene's name."""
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
    return _misplaced_answer(text, genes)


_ANSWER_ID = re.compile(r"(?:^|:)twohit:(?!count:)([^:]+)$")


@cache
def _suppressors() -> frozenset[str]:
    panel = gene_panel(GenomeBuild.GRCH38)
    return frozenset(g.gene for g in panel if g.role == "tumour_suppressor")


@cache
def _symbols(genes: frozenset[str]) -> str:
    return "|".join(re.escape(g) for g in sorted(genes, key=lambda g: (-len(g), g)))


@cache
def _gene_name(genes: frozenset[str]) -> re.Pattern[str]:
    """One gene symbol; a hyphen may follow it ("TP53-mutated")."""
    return re.compile(rf"(?<![A-Za-z0-9-])(?:{_symbols(genes)})(?![A-Za-z0-9])")


def _misplaced_answer(text: str, genes: frozenset[str]) -> str | None:
    """The id of the first two-hit answer not beside its own gene's name, or None. Answers with
    no gene named between them are a list, which must be in the order of the names before it.
    With no name since the last answer, the name after it, or the last one before, will do."""
    slots = [(s, v[1]) for s in SLOT_ID.finditer(text) if (v := _ANSWER_ID.search(s[1]))]
    plain = SLOT_ID.sub(lambda m: " " * len(m[0]), text)
    named = list(_gene_name(genes | _suppressors()).finditer(plain))
    i = 0
    start = 0  # where the previous list of answers ended
    while i < len(slots):
        j = i + 1
        while j < len(slots) and not any(
            slots[j - 1][0].end() <= n.start() < slots[j][0].start() for n in named
        ):
            j += 1
        first, end = slots[i][0].start(), slots[j - 1][0].end()
        until = slots[j][0].start() if j < len(slots) else len(text)
        own = [gene for _, gene in slots[i:j]]
        before = [n[0] for n in named if start <= n.start() < first]
        after = [n[0] for n in named if end <= n.start() < until]
        earlier = [n[0] for n in named if n.start() < start]
        if before:
            is_placed = before[-len(own) :] == own
        else:
            is_placed = after[: len(own)] == own or set(own) == set(earlier[-1:])
            is_placed = is_placed or not (after or earlier)
        if not is_placed:
            return slots[i][0][1]
        i, start = j, end
    return None


# An answer of the two-hit check typed as text. The keys are Onca's own, never words for a reader.
_ANSWER_KEY = re.compile(
    r"(?<![A-Za-z0-9])(?:two_hits|one_hit|no_hit|cant_tell)(?![A-Za-z0-9])", re.I
)
_BOTH_HIT = frozenset({"two_hits", "likely"})
_HIT_STATE = (
    r"\b(?:hits?|lost|los(?:s|es|ing)|inactivat\w*|alter\w*|mutat\w*|gone|missing|disrupt\w*|"
    r"delet\w*)\b"
)
_HIT_WORD = re.compile(_HIT_STATE, re.I)
# Said of both copies, these are not a hit.
_KEPT = (
    r"\b(?:present|intact|normal|kept|retain\w*|remain\w*|gain\w*|amplif\w*|while|whereas|but|"
    r"the\s+other\b[^,;:]*\bcopy)\b"  # "both copies come from one parent; the other's was lost"
)
# A deep-deletion call supports these words, unless the clause says one of the others too.
_GONE = re.compile(r"\b(?:delet\w*|lost|los(?:s|es|ing)|gone|missing)\b", re.I)
_NOT_GONE = re.compile(r"\b(?:hits?|mutat\w*|inactivat\w*|alter\w*|disrupt\w*)\b", re.I)
_BIALLELIC = re.compile(r"\bbi-?allelic\w*", re.I)
_NO_WORKING_COPY = re.compile(
    r"\bno\s+(?:remaining\s+)?(?:working|functional|functioning|intact|normal)\s+cop(?:y|ies)\b",
    re.I,
)
_NO_HIT_FOUND = re.compile(
    r"\bno\s+hits?\s+(?:(?:was|were|is|are|has\s+been|have\s+been)\s+)?(?:found|seen|detected)\b",
    re.I,
)
# What leaves the question open in this check. Shorter than `_HEDGED`: "BAP1 has LOH, so both
# copies are hit" and "both copies may be hit" still state an answer. Like a denial, it counts only
# from before the claim in its own clause: "both copies are hit, though it is unknown why".
_LEFT_OPEN = re.compile(
    r"\b(?:can(?:\s?not|'t)\s+tell|whether|not\s+known|unknown|not\s+checked|"
    r"does\s+not\s+judge|asks\s+if|did\s+not\s+measure)\b",
    re.I,
)
# Cautions, not answers: "this does not mean that no hit was found", "no hit found does not mean
# ..." at the start of a sentence, "this does not prove that no working copy remains".
_NOT_MEANT = r"\bdo(?:es)?\s+not\s+(?:mean|prove|show)\b"
_CAUTION = re.compile(
    rf"{_NOT_MEANT}\s+(?:that\s+)?{_NO_HIT_FOUND.pattern}|"
    rf"^\W*{_NO_HIT_FOUND.pattern}\W?\s+{_NOT_MEANT}|"
    rf"{_NOT_MEANT}\s+that\s+{_NO_WORKING_COPY.pattern}",
    re.I,
)
# A denial excuses a claim only from inside its words or from before it in its own clause.
_DENIAL_END = re.compile(r"[,;:]|\b(?:but|though|although|while|whereas|and(?=\s+both))\b", re.I)
# Words that carry a claim over to another gene: "both copies are lost, as in BAP1".
_SHARED = re.compile(r"\b(?:as|like|also|too|same|similar(?:ly)?|likewise)\b", re.I)
_CLAUSE_BREAK = re.compile(r";|\b(?:while|whereas|but)\b", re.I)


@cache
def _both_copies() -> tuple[re.Pattern[str], re.Pattern[str]]:
    """("both copies", "both copies ... are hit" or "lost both copies")."""
    both = (
        r"\bboth(?:\s+(?:of|its|their|the|these|parental|gene|"
        rf"(?-i:{_symbols(_suppressors())})(?:'s)?))*\s+(?:copies|alleles)\b"
    )
    gap = rf"(?:(?!{_KEPT})[^;:])*?"
    return re.compile(both, re.I), re.compile(
        rf"{both}{gap}{_HIT_STATE}|{_HIT_STATE}(?:\s+(?:of|on|in|at|to|across|affecting))?\s+{both}",
        re.I,
    )


@cache
def _gene_statements() -> tuple[re.Pattern[str], re.Pattern[str]]:
    """("TP53 is fully lost" or "is inactivated", "TP53 has one hit"); each may be said of a list
    of genes."""
    gene = rf"(?<![A-Za-z0-9-])(?-i:{_symbols(_suppressors())})(?![A-Za-z0-9-])"
    return re.compile(
        rf"{gene}\s+(?:is|was|are|were|(?:has|have)\s+(?:not\s+)?been)\s+(?:not\s+)?(?:"
        r"(?P<lost>(?:fully|completely|homozygously)\s+lost)|"
        r"(?P<broken>(?:(?!(?:common|frequent|usual|typical)ly\b)\w+ly\s+)*(?:inactivated|knocked\s+out|non-?\s?functional|not\s+working)))\b",
        re.I,
    ), re.compile(
        rf"(?P<items>{gene}(?:(?:\s*,\s*and|\s*,|\s+and)\s+{gene})*)\s+(?:has|have|had)\s+"
        r"(?:(?:only|just|each)\s+)*one\s+hit\b",
        re.I,
    )


@dataclass(frozen=True)
class _TypedHit:
    """Words that say both copies are hit, or that the gene does not work."""

    start: int
    end: int
    # The words without the claim itself: "alleles" and "no working copy" are not a denial.
    inside: str
    is_broken: bool = False  # it says the gene does not work, which no answer supports


def _typed_hits(sentence: str) -> Iterator[_TypedHit]:
    both, both_hit = _both_copies()
    for m in both_hit.finditer(sentence):
        yield _TypedHit(*m.span(), _HIT_WORD.sub("~", both.sub("~", m[0])))
    for m in _gene_statements()[0].finditer(sentence):
        state = "broken" if m["broken"] else "lost"
        yield _TypedHit(*m.span(), sentence[m.start() : m.start(state)], state == "broken")
    for m in _BIALLELIC.finditer(sentence):
        yield _TypedHit(*m.span(), "~")
    for m in _NO_WORKING_COPY.finditer(sentence):
        yield _TypedHit(*m.span(), "~", True)


def _clause(sentence: str, start: int, end: int) -> tuple[int, int]:
    """Where the clause (or clauses) that hold the words from start to end begin and end."""
    ends = list(_DENIAL_END.finditer(sentence))
    first = max((m.end() for m in ends if m.end() <= start), default=0)
    return first, min((m.start() for m in ends if m.start() >= end), default=len(sentence))


def _is_left_open(sentence: str, start: int, end: int) -> bool:
    """Whether the sentence says that the claim from start to end is not known."""
    return _LEFT_OPEN.search(sentence[_clause(sentence, start, end)[0] : start]) is not None


def _is_denied(sentence: str, claim: _TypedHit) -> bool:
    """Whether a denial governs the claim. An aside inside its words ("both copies, though this
    is not validated, are hit") does not."""
    pieces = _DENIAL_END.split(claim.inside)
    before = sentence[_clause(sentence, claim.start, claim.end)[0] : claim.start]
    return any(_NEGATED.search(x) for x in (before, pieces[0], pieces[-1]))


def _denies_hits(sentence: str, answers: Mapping[str, set[str]], own: Mapping[int, str]) -> bool:
    """Whether "no hit found" is said of a gene that has another answer. It is said of the genes
    named before it in its clause; after it for "no hit found for ..." or when none is before."""
    start = 0
    name = _gene_name(_suppressors())
    for end in [*(m.start() for m in _CLAUSE_BREAK.finditer(sentence)), len(sentence)]:
        inserted = {g for at, g in own.items() if start <= at < end}
        said = list(_NO_HIT_FOUND.finditer(sentence, start, end))
        for m, following in zip_longest(said, said[1:]):
            until = following.start() if following is not None else end
            before = list(name.finditer(sentence, start, m.start()))
            after = list(name.finditer(sentence, m.end(), until))
            is_for = re.match(r"\s+(?:for|in|at)\b", sentence[m.end() : until]) is not None
            is_after = bool(after) and (is_for or not before)
            # The next "no hit found" is said of the genes named since this one's.
            start = after[-1].end() if is_after else m.end()
            genes = [n[0] for n in (after if is_after else before)]
            # A gene whose own answer is inserted in this clause is not the one meant, unless
            # it is the only one named.
            genes = [g for g in genes if g not in inserted] or genes
            if any("no_hit" not in answers.get(g, set()) for g in genes):
                return True
        start = end
    return False


def two_hit_conflict(
    text: str, sources: Sequence[SourceCalls]
) -> tuple[Literal["typed", "contradicts"], str] | None:
    """An answer of the two-hit check that the text types instead of inserting, or one it gets
    wrong, with the words; None when there is neither. An answer that holds in any source
    stands. Only tumour suppressors in the panel are judged."""
    if (key := _ANSWER_KEY.search(SLOT_ID.sub(" ", text))) is not None:
        return "typed", key[0]
    ran = [s.two_hit for s in sources if s.two_hit is not None]
    answers: dict[str, set[str]] = {}
    for block in ran:
        for gene, answer in block.items():
            answers.setdefault(gene, set()).add(answer)
    name = _gene_name(_suppressors())
    hit = {g for g, found in answers.items() if found & _BOTH_HIT}
    two = {g for g, found in answers.items() if "two_hits" in found}
    deep = {g for s in sources for g, calls in s.items.items() if "deep deletion" in calls}
    earlier: set[str] = set()  # the genes the sentence before names
    for raw in _SENTENCE_END.split(text):
        own = {s.start(): v[1] for s in SLOT_ID.finditer(raw) if (v := _ANSWER_ID.search(s[1]))}
        sentence = SLOT_ID.sub(lambda m: "~".ljust(len(m[0])), raw)  # same positions, no ids
        sentence = _CAUTION.sub(lambda m: "~".ljust(len(m[0])), sentence)
        named = {n[0] for n in name.finditer(sentence)} | set(own.values())
        before, earlier = earlier, named
        if sources and (none := _NO_HIT_FOUND.search(sentence)) is not None:
            if not ran or _denies_hits(sentence, answers, own):
                return "contradicts", none[0]
            sentence = _NO_HIT_FOUND.sub("~", sentence)  # its "no" denies nothing else
        if sources:
            for one in _gene_statements()[1].finditer(sentence):
                if _is_left_open(sentence, *one.span()):
                    continue
                genes = [n[0] for n in name.finditer(one["items"])]
                if any("one_hit" not in answers.get(g, set()) for g in genes):
                    return "contradicts", one[0]
        starts_both = _both_copies()[0].match(sentence) is not None
        for claim in _typed_hits(sentence):
            if _is_left_open(sentence, claim.start, claim.end):
                continue
            words = sentence[claim.start : claim.end]
            # "TP53 is of note. Both of its copies are hit."
            carried = before if starts_both and name.search(words) is None else set()
            inserted = set(own.values())
            unproven = (named if claim.is_broken else named - (inserted & two)) | carried
            if not unproven:
                continue
            start, end = _clause(sentence, claim.start, claim.end)
            is_denied = _is_denied(sentence, claim)
            clause = sentence[start:end]
            # The genes it is said of: those in its clause, else those before it. All of the
            # sentence's genes when neither names one, or when the claim is shared.
            said_of = {n[0] for n in name.finditer(sentence, start, end)} or {
                n[0] for n in name.finditer(sentence, 0, start)
            }
            if not said_of or _SHARED.search(sentence) is not None:
                said_of = unproven
            if (
                not claim.is_broken
                and said_of <= deep
                and _GONE.search(clause) is not None
                and _NOT_GONE.search(clause) is None
            ):  # the genes' own copy-number calls say so
                if is_denied:
                    return "contradicts", words
                continue
            if not is_denied:
                return "typed", words
            if claim.is_broken and re.search(_NOT_MEANT, sentence[start : claim.start], re.I):
                continue  # "this does not mean that TP53 is inactivated"
            if ((named - (inserted & hit)) | carried) & hit:
                return "contradicts", words
    return None


# Statements of support, each with the test a label must pass to back it. "Validated" is the word
# of analyses saved before the two labels, so their status backs that word and nothing more.
def _has_new_support(words: str) -> bool:
    return supported(words) and not is_old_label(words)


_SUPPORT: tuple[tuple[re.Pattern[str], Callable[[str], bool]], ...] = (
    (re.compile(r"(?<![\w-])validated\b(?!\s+(?:settings|parameters))", re.I), supported),
    (
        re.compile(
            r"\bindependent\s+evidence\b[^.;]{0,80}?\b(?:agrees|supports|confirms|backs|"
            r"(?:is|was)\s+(?:in\s+(?:agreement|line)|consistent))\b|"
            r"\b(?:agrees?|confirmed|supported|backed)\s+(?:with|by)\s+independent\s+evidence\b|"
            r"\bindependently\s+(?:confirmed|supported|verified|checked)\b",
            re.I,
        ),
        _has_new_support,
    ),
    (
        re.compile(
            r"\b(?:calculated|computed)\s+correctly\b|\bcorrectly\s+(?:calculated|computed)\b", re.I
        ),
        lambda words: said_calculated(words) and not is_old_label(words),
    ),
)
_VERB = re.compile(r"\b(?:is|are|was|were|has|have|had)\b", re.I)
# Words that may stand between a "not" and what it denies: "not proven, confirmed or validated".
# A verb, a new statement or "not only" ends its reach.
_REACH = (
    r"(?:\s+(?!(?:is|are|was|were|has|have|had|do|does|and|but|so|which|that|because|while|yet\s+is|"
    r"in|only|just|merely|simply|doubt\w*|disput\w*|question\w*)\b)[\w~'-]+,?)"
)
_DENIED_BEFORE = (
    re.compile(rf"\b(?:not|never|cannot|\w+n't|neither|nor)\b{_REACH}{{0,6}}\s*['\"]?$", re.I),
    re.compile(r"\bnor\s+(?:is|are|was|were)\s+[^,;:]{1,60}$", re.I),
    # "No measure here, including ploidy, is ...", "Neither ploidy nor wGII is ..."
    re.compile(
        r"(?:^|[,;:]\s*|\b(?:and|but|while|that|so)\s+)"
        r"(?:none(?:\s+of\s+(?:these|those|them|the\s+\w+(?:\s+\w+)?))?|"
        r"no\s+(?:\w+\s+)?(?:measure|result|value|call|finding|number)s?"
        r"(?:\s+(?:here|shown|listed|above|in\s+this\s+\w+))?|"
        r"neither\s+(?:(?!\band\b)[^,;:]){1,60}?\s+nor\s+(?:(?!\band\b)[^,;:]){1,60}?)"
        r"(?:,\s[^,;:]{1,60},)?\s+(?:is|are|was|were|has\s+been|have\s+been|can\s+be)\s+"
        r"(?:(?:called|yet|currently)\s+)*['\"]?$",
        re.I,
    ),
    # Left open: "whether ploidy is ...", "this does not mean that ploidy is ..."
    re.compile(r"\b(?:whether|if)\b[^,;:]*$", re.I),
    re.compile(
        r"\b(?:not|cannot|\w+n't|no)\s+(?:\w+\s+){0,2}?"
        r"(?:mean|show|say|prove|imply|claim|proof|proven|evidence|known|established)\s+that\b"
        r"[^,;:]*$",
        re.I,
    ),
)
# "calculated correctly: no", "the 'calculated correctly' label is not recorded"
_DENIED_AFTER = re.compile(
    r"^['\"]?\s*(?:label\s+)?(?::|(?:is|was|reads|has|says)\b)\s*['\"]?"
    r"(?:no(?=\s*(?:$|[;,.()'\"]))|not\s+(?:recorded|tested|been|yet|known)\b|differs\b|untested\b)",
    re.I,
)
# A sentence about the words themselves: "'Calculated correctly' means ...". The words are quoted,
# open the statement or follow "the label".
_NAMED_BEFORE = re.compile(r"(?:(?:^|[;:])\s*(?:the\s+)?|\b(?:word|term|label)\s+|['\"])$", re.I)
_MEANS_AFTER = re.compile(
    r"^['\"]?\s*(?:label\s+)?(?:means?|says?|describes?|refers?|would\s+mean)\b", re.I
)
# The measures a sentence or a value's name can name; genes, arms and timing are not told apart.
_MEASURE_NAMES = {
    "ploidy": r"(?<![A-Za-z])ploidy\b",
    "genome altered": r"\bFGA\b|fraction_genome_altered|\bgenome\s+alter|\bgenome\s+is\s+altered",
    "wGII": r"\bwGII\b",
    "LOH": r"\bLOH\b|loss\s+of\s+heterozygosity",
    "doubling": r"\bdoubling\b|\bwgd\b",
    "aneuploidy": r"\baneuploidy\b",
    "signatures": r"\bsignatures?\b|\bCX\d|\bcin:",
}
_NAMES_MEASURE = {k: re.compile(v, re.I) for k, v in _MEASURE_NAMES.items()}


def _measures(text: str) -> frozenset[str]:
    return frozenset(k for k, p in _NAMES_MEASURE.items() if p.search(text))


def label_conflict(
    text: str, inserted: Mapping[str, tuple[str, str]], cited: Sequence[tuple[str, str]]
) -> str | None:
    """Words that claim more support than the labels of what they are said of, or None.

    ``inserted``: the (name, label) of each value the text inserts, by id; ``cited``: those of
    everything the claim rests on. A sentence that claims support is judged by every result in it:
    the values it inserts, and the cited ones it names (all cited ones when it names none). All
    must back the words, so a sentence about two results whose labels differ is removed even when
    true (Harry, 2026-12-28: one result per sentence), and so is a denial that covers both. A
    measure that is named but not cited has no label to rest on."""
    for sentence in _SENTENCE_END.split(text):
        plain = SLOT_ID.sub("~", sentence)
        named = _measures(plain)
        own = [inserted[i] for i in SLOT_ID.findall(sentence) if i in inserted]
        missing = named - {x for name, _ in own for x in _measures(name)}
        by_name = [c for c in cited if _measures(c[0]) & missing]
        items = own + by_name or list(cited)
        covered = {x for name, _ in items for x in _measures(name)}
        is_uncovered = bool(named - covered) and all(_measures(name) for name, _ in items)
        # A result whose parts differ counts only when nothing more exact is there.
        labels = [w for _, w in items if not is_varied(w)] or [w for _, w in items]
        for pattern, holds in _SUPPORT:
            for m in pattern.finditer(plain):
                if _is_definition(plain, m):
                    continue
                if _is_claim_denied(plain, m):
                    # One denial must not carry an unspoken claim: "..., but ploidy is".
                    told = labels if own or len(named) > 1 else []
                    if len({holds(words) for words in told}) > 1:
                        return m[0]
                    continue
                if is_uncovered or not labels or not all(holds(words) for words in labels):
                    return m[0]
    return None


def _is_definition(plain: str, m: re.Match[str]) -> bool:
    return (
        _NAMED_BEFORE.search(plain[: m.start()]) is not None
        and _MEANS_AFTER.search(plain[m.end() :]) is not None
    )


def _is_claim_denied(plain: str, m: re.Match[str]) -> bool:
    """Whether the statement ``m`` itself is denied or left open. A "no" or "not" said of
    something else in the sentence excuses nothing."""
    before = plain[: m.start()]
    if m[0].lower().startswith("independent evidence"):
        # The words open their own statement, so only a "no" beside them denies it.
        if re.search(r"\bno\s+$", before, re.I) or re.search(r"\b(?:neither|never)\b", m[0], re.I):
            return True
        patterns: tuple[re.Pattern[str], ...] = _DENIED_BEFORE[3:]
    else:
        patterns = _DENIED_BEFORE
    for p in patterns:
        found = p.search(before)
        if found is not None and len(_VERB.findall(found[0])) <= 1:
            return True
    return _DENIED_AFTER.search(plain[m.end() :]) is not None
