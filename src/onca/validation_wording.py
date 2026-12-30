"""The one wording of the two labels, "calculated correctly" and "independent evidence"
(label split, 2026-12-27). Every display calls ``label_words``; none writes its own."""

from __future__ import annotations

import re
from collections.abc import Collection, Iterable, Sequence
from typing import TYPE_CHECKING

from onca.tools.base import INPUT_OUTSIDE_VALIDATION, ToolStatus
from onca.validation_status import calculation_label, independent_label

if TYPE_CHECKING:
    from onca.results import AnalysisResults
    from onca.tools.base import ToolResult

CUSTOM_REASON = "custom settings, which no check covers"
OUTSIDE_REASON = "input of a kind no check covers"
# The only input outside validation that a check did cover: it failed (cin_whole_number).
WHOLE_NUMBER_CIN = "no (whole-number copy number loses detail the method needs)"
PARTLY_ROUNDED_REASON = "some copy numbers are rounded; fully rounded input failed its check"
PREDATES_LABELS = (
    'Saved before Onca replaced "validated" with two labels ("calculated correctly" and '
    '"independent evidence"), so its results keep the old label, which did not mean that '
    "independent evidence agreed; run the analysis again to see the new ones. Two-hit answers and "
    "the list of checks that fell short always use the current records."
)
# The same, in an answer or a comparison that also gives new labels.
PREDATES_SOME = (
    'Any analysis whose results are marked "validated" or "not validated" here was s'
    + PREDATES_LABELS[1:]
)
# What the labels mean, wherever they are explained to a reader.
LABELS_SCOPE = (
    '"Calculated correctly" says whether Onca was checked to do what its method describes; it does '
    'not say that the copy number it started from is right. "Independent evidence" says whether '
    "Onca's results met a mark set in advance when compared with evidence that Onca did not start "
    "from, named in brackets. The checks were made across many tumours, real or simulated, and "
    "some methods have none. They are not a check of this tumour's results, so neither label is "
    "proof that a result here is right."
)
# Starts the labels the chat prints when a question asks how well a result is supported.
RECORD_HEADING = "Onca's record."
MAX_NAMES = 10
# Said of a two-hit answer that carries neither label.
NO_BADGE = "this answer carries no label; that does not mean that it passed a check."
SUPPLIED_PLOIDY = "ploidy was supplied, so neither label applies to it"
# Tools whose result holds more than one labelled thing: each key as a reader names it.
_PARTS: dict[str, dict[str, str]] = {
    "ploidy": {
        "ploidy": "ploidy",
        "ploidy.fraction_genome_altered": "fraction of genome altered",
    },
    "gene_cn": {
        "gene_cn.amplification": "amplification calls",
        "gene_cn.deep_deletion": "deep-deletion calls",
        "gene_cn.gain_loss": "gain and loss calls",
        "gene_cn.regions.amplification": "amplified regions",
        "gene_cn.regions.deep_deletion": "deep-deleted regions",
    },
}

GENE_CN_PARTS = _PARTS["gene_cn"]
NO_LABEL = "label not recorded"
UNTESTED_BADGE = "untested allele state"
_CALCULATED = "calculated correctly: "
_INDEPENDENT = "independent evidence: "
_OLD_WORDS = ("validated", "not validated", "custom parameters, outside validated settings")


def join_labels(calculation: str, independent: str) -> str:
    return f"{_CALCULATED}{calculation}; {_INDEPENDENT}{independent}"


def short_label(words: str) -> str:
    """The independent-evidence half of ``join_labels``, for a table cell or a bracket; both
    halves when the calculation failed its check. Any other words come back as they are."""
    calculation, found, independent = words.partition(f"; {_INDEPENDENT}")
    answer = calculation.removeprefix(_CALCULATED)
    if not found or answer == "no" or answer.startswith("no ("):
        return words
    return f"{_INDEPENDENT}{independent}"


def supported(words: str) -> bool:
    """Whether a label needs no remark in running text: independent evidence agrees and no
    calculation check failed, or the old label said "validated"."""
    return words.startswith("validated") or short_label(words).startswith(f"{_INDEPENDENT}agrees")


def is_old_label(words: str) -> bool:
    """Whether the words are the label used before the split (2026-12-27)."""
    return words.startswith(_OLD_WORDS)


def saved_before_labels(results: AnalysisResults) -> bool:
    """Whether an analysis was saved before the two labels existed."""
    ok = [r for r in results.tool_results.values() if r.status is ToolStatus.OK]
    return any(r.labels is None for r in ok)


# A result no check covers at all, such as a share of one chromosome.
NO_CHECK = join_labels("not recorded", "not tested")
SUPPLIED = "supplied by you"
NO_RESULT = "no result, so no label applies"
NO_FIGURE_LABEL = "a figure, so no label applies"
NO_LABEL_APPLIES = frozenset({NO_RESULT, NO_FIGURE_LABEL})
_VARIES = "differs by "


def varies(by: str) -> str:
    """The label of a result whose parts carry different ones ("differs by call type")."""
    return join_labels(f"{_VARIES}{by}", f"{_VARIES}{by}")


def is_varied(words: str) -> bool:
    return words.startswith(f"{_CALCULATED}{_VARIES}")


def names_labels(words: str) -> bool:
    """Whether the words give the two labels, which LABELS_SCOPE explains: not the old label, nor
    a value the user supplied."""
    return words.startswith(_CALCULATED)


def name_list(names: Sequence[str]) -> str:
    """Names in a line of the record, the longest lists cut short."""
    if len(names) <= MAX_NAMES:
        return ", ".join(names)
    return f"{', '.join(names[:MAX_NAMES])} and {len(names) - MAX_NAMES} others"


def said_calculated(words: str) -> bool:
    """Whether a label says that the calculation passed its check."""
    return words.startswith((f"{_CALCULATED}yes", "validated"))


def rank_label(words: str) -> str:
    """The label of a CIN signature's activity shown with its rank among TCGA tumours: the check
    of the activity does not cover the rank."""
    if not said_calculated(words):
        return words
    _, _, independent = words.partition(f"; {_INDEPENDENT}")
    return join_labels(
        "for the activity, yes; for its rank among TCGA tumours, not recorded", independent
    )


def disagreeing_sources(words: str) -> str | None:
    """What independent evidence disagrees, from a label ("ABSOLUTE"); None when none does."""
    m = re.search(rf"{_INDEPENDENT}disagrees \(([^()]*)\)", words)
    return None if m is None else m[1]


def result_label(r: ToolResult, key: str | None = None) -> str:
    """The saved label of one tool's result, or of its part ``key`` ("gene_cn.amplification");
    "" when it was saved before the labels."""
    if r.labels is None:
        return ""
    if len(r.labels) == 1:
        return r.labels[0]
    if key is None:
        return varies("call type" if r.tool_name == "gene_cn" else "measure")
    if key == "ploidy" and SUPPLIED_PLOIDY in r.labels:
        return SUPPLIED
    start = f"{_PARTS.get(r.tool_name, {}).get(key)}: "
    found = next((x for x in r.labels if x.startswith(start)), None)
    return NO_LABEL if found is None else found.removeprefix(start)


# Words other than the two labels under which no independent evidence stands behind a result.
_UNTESTED = ("not validated", "custom parameters", UNTESTED_BADGE, NO_LABEL)


# An id that is one gene's: what stands before and after the gene.
_GENE_ID = re.compile(r"^((?:.*\.)?genes\.|(?:.*:)?gene:)([^.:]+)((?:\.\w+)?)$")


def _weakness(words: str) -> str | None:
    independent = words.partition(_INDEPENDENT)[2]
    if independent.startswith("disagrees"):
        return "disagrees"
    if independent.startswith("not tested") or words.startswith(_UNTESTED):
        return "not tested"
    return None


def weak_for_model(pairs: Iterable[tuple[str, str]]) -> dict[str, list[str]]:
    """The ids, of (id, label) pairs, that independent evidence "disagrees" with or has "not
    tested": all that the model is told about support. Agreeing, mixed and supplied results are
    left out. Genes that share an answer are one entry, with * for the gene
    ("gene_cn.genes.*.state except MYC"), when that is shorter than naming each."""
    out: dict[str, list[str]] = {}
    genes: dict[str, dict[str, str | None]] = {}  # id with * for the gene -> gene -> its answer
    for i, words in pairs:
        found = _weakness(words)
        if (m := _GENE_ID.match(i)) is not None:
            shared = f"{m[1]}*{m[3]}"
            genes.setdefault(shared, {})[m[2]] = found
            if found is not None and shared not in out.setdefault(found, []):
                out[found].append(shared)  # holds the place of its genes
        elif found is not None:
            out.setdefault(found, []).append(i)

    def entries(found: str, i: str) -> list[str]:
        if i not in genes:
            return [i]
        each = [i.replace("*", g) for g, answer in genes[i].items() if answer == found]
        others = [g for g, answer in genes[i].items() if answer != found]
        entry = f"{i} except {', '.join(others)}" if others else i
        return [entry] if len(entry) < len(", ".join(each)) else each

    return {found: [e for i in ids for e in entries(found, i)] for found, ids in out.items()}


def not_tested(reason: str) -> tuple[str, str]:
    """Both labels when no check covers the result, with why."""
    return "not tested", f"not tested ({reason})"


def label_pair(
    key: str, *, custom: bool = False, outside: bool = False, partly_rounded: bool = False
) -> tuple[str, str]:
    """The answers to "calculated correctly" and "independent evidence" for a tool or feature key.
    ``custom``: the result used custom settings; ``outside``: its input is outside what the method
    was checked on (``partly_rounded``: only some of its copy numbers are whole). None of these may
    read as a pass."""
    if custom:
        return not_tested(CUSTOM_REASON)
    if outside:
        if partly_rounded:
            return not_tested(PARTLY_ROUNDED_REASON)
        if key.split(".", 1)[0] == "cin_signatures":
            return WHOLE_NUMBER_CIN, "not tested"
        return not_tested(OUTSIDE_REASON)
    label = independent_label(key)
    text: str = label.answer
    if label.sources:
        text += f" ({'; '.join(label.sources)})"
    if label.limit:
        text += f", {label.limit}"
    return calculation_label(key), text


def label_words(
    key: str, *, custom: bool = False, outside: bool = False, partly_rounded: bool = False
) -> str:
    """``label_pair`` as one line."""
    pair = label_pair(key, custom=custom, outside=outside, partly_rounded=partly_rounded)
    return join_labels(*pair)


def result_labels(
    tool: str, qc_flags: Collection[str], *, supplied: bool = False, partly_rounded: bool = False
) -> list[str]:
    """The labels of one tool's result, a line each: gene_cn has one per call type, and
    ploidy one more for the fraction of genome altered. ``supplied``: the user gave the ploidy."""
    from onca.analysis import CUSTOM_PARAMS_FLAG  # local: onca.analysis imports the tools

    custom = CUSTOM_PARAMS_FLAG in qc_flags
    outside = INPUT_OUTSIDE_VALIDATION in qc_flags
    parts = _PARTS.get(tool)
    if parts is None or custom or outside:
        pair = label_pair(tool, custom=custom, outside=outside, partly_rounded=partly_rounded)
        return [join_labels(*pair)]
    lines = {key: f"{name}: {label_words(key)}" for key, name in parts.items()}
    if supplied:
        lines["ploidy"] = SUPPLIED_PLOIDY
    return list(lines.values())
