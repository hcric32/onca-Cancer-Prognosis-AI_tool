"""How a saved TwoHitBlock is worded on every surface (report, CLI, browser).

All copy here is fixed by the two-hit design (section 8); surfaces never re-word it. It says what
was found, never what it means for a patient. `block_view` gives plain text, including text from
the user's file, so a surface must escape it for its own format as `two_hit_markdown` does."""

from __future__ import annotations

import re
from collections.abc import Sequence
from typing import TYPE_CHECKING, TypedDict

from onca import precision, validation_status
from onca.annotation import gene_panel
from onca.genome import AUTOSOMES
from onca.ingest.annotated import AnnotatedMutation
from onca.qc import purity_note_lines
from onca.subclonal_display import LOW_OVERLAP
from onca.tools.base import INPUT_OUTSIDE_VALIDATION
from onca.two_hit.model import Answer, CantTell, GeneTwoHit, MutationEvent
from onca.two_hit.rules import MIN_SHARE_HIGH
from onca.validation_status import feature_validated
from onca.validation_wording import disagreeing_sources, label_words, short_label

if TYPE_CHECKING:
    from onca.results import AnalysisResults

SECTION_HEADING = "Tumour suppressors: are both copies hit?"
CLI_PREFIX = "Tumour suppressor check: "
NOT_AVAILABLE_OLD = (
    "Tumour suppressor check: not available for analyses saved before this feature; "
    "run a new analysis to see it."
)
NOT_RECOMPUTED = (
    "Tumour suppressor check: not recomputed in this re-analysis; run a new analysis to see it."
)
NO_FILE = (
    "Without annotated mutations only deletions can be judged; add an annotated MAF to check the "
    "other genes."
)
NO_PASSING_ROWS = (
    "No mutation in the file passed its filters for this sample, so only deletions can be judged."
)
NOT_STATED = (
    "The assay was not stated, so Onca cannot tell which genes it did not cover. For those genes, "
    "a missing mutation says nothing."
)
FILTERED = "A mutation here that would have counted was left out by the file's FILTER column."
UNREADABLE = (
    "The file has a mutation listed for this gene, or inside it, that Onca could not place or "
    "judge."
)
BENIGN_OR_CONFLICTING = "ClinVar's label is benign or conflicting"
FOLDED_DETAIL = "Evidence for each gene is on the analysis page and in results.json."
CLINVAR_CAUTION = (
    "ClinVar labels come from your file. In files made with older annotation software, a label "
    "can belong to a different change at the same position."
)
_FIXED = (
    "Inherited mutations are usually not in a tumour mutation file, and gene silencing is not "
    "checked, so 'one hit' does not mean the other copy works.",
    "Small deletions, rearrangements and poorly covered regions can be missed.",
    "Onca checks {n} tumour suppressors in its panel, not every known one.",
    "'Likely' means that no copy of part of the gene was detected, or that a copy is lost and a "
    "mutation expected or labelled as damaging, or labelled as a hotspot, was found. It does not "
    "prove that no working copy remains.",
    "For some tumour suppressors one altered copy can matter; Onca does not judge this.",
    "A gene listed here is not shown to have driven this tumour. One large deletion can remove "
    "several neighbouring genes, and a tumour with many mutations can have hits by chance.",
)
_SCOPE = "Onca cannot assess diagnosis, prognosis or treatment from this."
# "Two hits, likely" rests on an allele-specific array check (design section 10).
_ARRAY_FORMATS = ("ascat", "gdc_ascat")
# The one case that passed its checks (docs/validation/two-hit-checks-pcawg.md, V1-V4): a breaking
# TP53 mutation with one TP53 copy left, in a whole genome.
NARROW_KEY = "two_hit.likely.tp53_one_copy_wgs"
NARROW_GENE = "TP53"
ONE_COPY = 1.5  # total copy number below this: one copy left
NARROW = (
    "'Two hits, likely' has support only for a breaking TP53 mutation with one copy of "
    "TP53 left, in whole-genome data, where the mutated-copy test could be run. There it passed "
    "later checks, on copy number agreed by several programs; copy number from a single program "
    "was not tested. All 79 such tumours got this answer, but the mutated-copy test rarely says no "
    "with one copy left: about 89% of other mutations on the same segments passed it too. "
    "'Supported in different tumours' means that the answer fits known TP53 patterns, not that "
    "both copies are proven hit."
)
# Beside a short label, where the full sentences are not shown.
NARROW_SHORT = "supported for TP53 in whole genomes only, with limits; see the full check"
FOLD_ABOVE = 25  # a longer list of genes starts folded

ANSWER_WORDS: dict[Answer, str] = {
    "two_hits": "two hits",
    "likely": "two hits, likely",
    "possible": "possible",
    "uncertain": "uncertain",
    "cant_tell": "can't tell",
    "one_hit": "one hit",
    "no_hit": "no hit found",
}
_LISTED: tuple[Answer, ...] = ("two_hits", "likely", "possible", "uncertain")
_REASONS: dict[CantTell, str] = {
    "chromosome_x": "on chromosome X, where Onca does not judge the number of hits",
    "copy_number_unknown": (
        "copy number or alleles are not known well enough, over the gene or across the genome"
    ),
    "no_mutation_file": "no mutation file was given",
    "vcf": "the mutation file is a VCF; this check needs an annotated MAF",
    "no_annotation": "the mutation file has no usable gene and effect columns",
    "no_passing_rows": "no mutation in the file passed its filters for this sample",
    "panel_may_not_cover": "the sequencing panel may not cover the gene",
    "unreadable_mutation": (
        "the file has a mutation listed for the gene, or inside it, that Onca could not place or "
        "judge"
    ),
    "input_quality": "the input-quality check fails, so a hit could have been missed",
}
_CLASS_WORDS = {
    "Nonsense_Mutation": "Nonsense mutation",
    "Frame_Shift_Del": "Frameshift deletion",
    "Frame_Shift_Ins": "Frameshift insertion",
    "Splice_Site": "Splice-site mutation",
    "Translation_Start_Site": "Start-codon mutation",
    "Missense_Mutation": "Missense mutation",
    "In_Frame_Del": "In-frame deletion",
    "In_Frame_Ins": "In-frame insertion",
    "Nonstop_Mutation": "Stop-codon loss",
}


class GeneView(TypedDict):
    gene: str
    status: str  # the answer's two labels, or "" when it carries none
    is_supported: bool  # it is the one case that passed its checks (NARROW)
    evidence: list[str]
    detail: list[str]  # one level down: segment ids and genomic positions


class GroupView(TypedDict):
    """The genes with one answer (and, for "can't tell", one reason)."""

    answer: Answer
    reason: CantTell | None
    line: str
    is_folded: bool
    genes: list[GeneView]


def _capital(text: str) -> str:
    return text[0].upper() + text[1:]


def _plain(text: str) -> str:
    """Text from the file on one line, without control characters."""
    return " ".join("".join(c if c.isprintable() else " " for c in text).split())


def _copies(value: float | None) -> str:
    return precision.display("copy_number", value).removesuffix(".00")


def _remain(copies: float | None) -> str:
    n = _copies(copies)
    if "." in n:  # a mixture of cells: not a number of copies
        return f"total copy number {n}"
    return f"{n} copy of the other remains" if n == "1" else f"{n} copies of the other remain"


def _deciding(g: GeneTwoHit) -> list[MutationEvent]:
    """The mutations that can make a gene with a lost copy "two hits, likely"."""
    return [
        e
        for e in g.events
        if e.counted
        and e.in_loh
        and (e.mutated_share_high is None or e.mutated_share_high >= MIN_SHARE_HIGH)
    ]


def answer_status(gene: GeneTwoHit, assay: str, *, outside: bool = False) -> str:
    """The answer's own validation status; "" for answers that carry no badge. ``outside``: the
    analysis is outside the validated settings or input (see `_outside`)."""
    if gene.answer not in ("two_hits", "likely"):
        return ""
    narrow = (
        assay == "wgs"
        and gene.gene == NARROW_GENE
        and bool(gene.segment_cn)
        and all(total < ONE_COPY for total, _ in gene.segment_cn)
        and feature_validated(NARROW_KEY)
    )
    # "Two hits" rests on the deep-deletion call, which failed its own check.
    validated = (
        gene.answer == "likely"
        and gene.copy_state == "copy_lost"
        and not outside
        and (narrow or (assay == "exome" and feature_validated("two_hit.likely")))
        and any(
            e.mutated_share_high is not None and any(r.label == "breaking" for r in e.rows)
            for e in _deciding(gene)
        )
    )
    return "validated" if validated else "not validated"


def answer_labels(gene: GeneTwoHit, assay: str, *, outside: bool = False) -> str:
    """The answer's two labels; "" for answers that carry none. Worked out when shown, as the
    status always was, so an older analysis reads the same as a new one: an exception to "old
    words in old analyses" that Harry approved (2026-12-28)."""
    status = answer_status(gene, assay, outside=outside)
    if not status:
        return ""
    if status == "validated":
        return label_words(NARROW_KEY if assay == "wgs" else "two_hit.likely")
    # The checks covered TCGA exomes and PCAWG whole genomes, on standard settings.
    uncovered = outside or assay not in ("exome", "wgs")
    deleted = gene.answer == "two_hits" or gene.copy_state != "copy_lost"
    return label_words("gene_cn.deep_deletion" if deleted else "two_hit.likely", outside=uncovered)


def two_hit_disagreements(results: AnalysisResults) -> list[str]:
    """The "two hits, likely" answers that independent evidence disagrees with, and which
    evidence, as one item for a list; empty when there are none."""
    if (block := results.two_hit) is None:
        return []
    outside = _outside(results)
    found = {
        source
        for g in block.genes
        if g.answer == "likely"
        and (source := disagreeing_sources(answer_labels(g, block.assay, outside=outside)))
    }
    named = "; ".join(f"tested on {x}" if x.startswith("TP53") else x for x in sorted(found))
    return [f'"two hits, likely" answers ({named})'] if found else []


def _low_overlap(results: AnalysisResults) -> bool:
    return results.subclonal is not None and "low_snv_overlap" in results.subclonal.qc_flags


def _outside(results: AnalysisResults) -> bool:
    """Whether the analysis is outside what "two hits, likely" can be validated for."""
    from onca.analysis import CUSTOM_PARAMS_FLAG  # local: onca.analysis imports the tools

    flags = {
        f
        for name in ("gene_cn", "loh")
        if (r := results.tool_results.get(name)) is not None
        for f in r.qc_flags
    }
    return (
        bool(flags & {CUSTOM_PARAMS_FLAG, INPUT_OUTSIDE_VALIDATION})
        or results.source_format not in _ARRAY_FORMATS
        or (results.qc is not None and results.qc.verdict == "fails")
        or _low_overlap(results)
    )


def _clinvar_only(e: MutationEvent) -> bool:
    return e.counted and not any(
        r.label in ("breaking", "hotspot", "clinvar_and_hotspot") for r in e.rows
    )


def _clinvar_blocked(row: AnnotatedMutation) -> bool:
    """Whether a benign or conflicting ClinVar label is why the mutation is not counted."""
    said = (row.clinvar or "").lower()
    return row.label == "uncertain" and ("benign" in said or "conflicting" in said)


def _clinvar_decided(g: GeneTwoHit) -> bool:
    """Whether the answer rests on one of the file's ClinVar labels."""
    if g.answer in ("two_hits", "cant_tell") or g.copy_state == "partly_deleted":
        return False
    counted = [e for e in g.events if e.counted]
    others = [e for e in counted if not _clinvar_only(e)]
    if g.answer == "likely":
        return all(_clinvar_only(e) for e in _deciding(g))
    if any(_clinvar_blocked(r) for e in g.events if not e.counted for r in e.rows):
        return True
    if g.answer == "possible":
        return len(others) < (1 if g.copy_state == "copy_lost" else 2)
    return bool(counted) and not others


def _reads(row: AnnotatedMutation) -> str:
    if row.alt_count is None:
        return "read counts missing"
    if row.ref_count is None:
        return f"{row.alt_count} reads, total not known"
    return f"{row.alt_count} of {row.alt_count + row.ref_count} reads"


def _label(row: AnnotatedMutation) -> str:
    said = f'ClinVar in the file: "{_plain(row.clinvar)}"' if row.clinvar else ""
    words = {
        "breaking": "counted, a class expected to be damaging",
        "clinvar": "counted, labelled as damaging by ClinVar",
        "hotspot": "counted, labelled as a hotspot in the file",
        "clinvar_and_hotspot": "counted, labelled as damaging by ClinVar and as a hotspot",
        "uncertain": "not counted, no clear label as damaging",
    }[row.label]
    if _clinvar_blocked(row):
        words = f"not counted, {BENIGN_OR_CONFLICTING}"
    return f"{words} ({said})" if said else words


def _mutation(row: AnnotatedMutation) -> str:
    name = _CLASS_WORDS.get(row.classification, _plain(row.classification))
    if row.protein_change:
        name += f" {_plain(row.protein_change)}"
    parts = [_reads(row), _label(row)]
    if row.file_symbol.upper() != row.gene.upper():
        parts.append(f'named "{_plain(row.file_symbol)}" in the file')
    tools = (("SIFT", row.sift), ("PolyPhen", row.polyphen))
    if scores := [f'{tool} in the file: "{_plain(text)}"' for tool, text in tools if text]:
        parts.append(f"{'; '.join(scores)} (shown only; does not affect the answer)")
    return f"{name}: {'; '.join(parts)}."


def _share(e: MutationEvent) -> str:
    """Whether the mutation is on every copy that remains after a loss."""
    if e.mutated_share is None or e.mutated_share_high is None or e.mutated_share_low is None:
        return (
            "Not tested: whether every remaining copy is mutated (purity or read counts missing)."
        )
    share = precision.display("fraction", e.mutated_share)
    if e.mutated_share > 1:
        return (
            "The reads show at least as much mutation as expected if every remaining copy were "
            f"mutated (estimate {share}). An estimate far above 100% suggests that the purity or "
            "copy number is wrong, or that the mutation is inherited."
        )
    low = precision.display("fraction", e.mutated_share_low)
    high = precision.display("fraction", min(e.mutated_share_high, 1))
    if e.mutated_share_high > 1:
        high = f"over {high}"
    # Rounding must not reach a cutoff that the ending says was not reached.
    for cutoff in (MIN_SHARE_HIGH, 1):
        if e.mutated_share_high < cutoff and high == precision.display("fraction", cutoff):
            high = f"just under {high}"
    line = (
        "Averaged over the tumour cells, and using the purity given, the reads fit a mutation on "
        f"about {share} of the remaining copies (95% range {low} to {high})"
    )
    if e.mutated_share_high < MIN_SHARE_HIGH:
        return f"{line}; some appear to be normal."
    if e.mutated_share_high < 1:
        return f"{line}; some may be normal."
    if e.mutated_share < MIN_SHARE_HIGH:
        return f"{line}; there are too few reads to rule out every copy."
    return f"{line}."


def _copy_lines(g: GeneTwoHit, on_x: bool) -> list[str]:
    if g.copy_state in ("deleted", "partly_deleted"):
        part = "" if g.copy_state == "deleted" else "part of "
        lowest = f"lowest copy number {_copies(g.copies_left)}"
        if on_x:  # listed under "can't tell", so it carries no badge
            return [
                f"No copy of {part}the gene detected (deletion calls failed their check); {lowest}."
            ]
        return [f"No copy of {part}the gene detected ({lowest})."]
    if on_x:  # one X can be a man's only X, not a loss
        return []
    counted = any(e.counted for e in g.events)
    if g.copy_state == "copy_lost":
        where = " over part of the gene" if g.loh_whole_gene is False else ""
        lost = f"ne parental copy lost{where}; {_remain(g.copies_left)}"
        if g.answer == "cant_tell":
            return [f"At least one hit: o{lost}."]
        return [f"O{lost}." if g.events else f"O{lost}; no counted mutation found."]
    if g.answer == "cant_tell":
        return ["At least one hit: a counted mutation was found."] if counted else []
    if g.copy_state == "unknown":
        return ["Not known: whether a parental copy is lost."]
    return ["No parental copy lost."] if g.events else []


def _evidence(g: GeneTwoHit, on_x: bool) -> list[str]:
    lines = _copy_lines(g, on_x)
    for e in g.events:
        lines += [_mutation(r) for r in e.rows]
        if len(e.rows) > 1:
            lines.append(f"These {len(e.rows)} rows lie close together and count as one mutation.")
        if on_x or g.copy_state not in ("copy_lost", "partly_deleted"):
            continue
        if e.in_loh:
            lines.append(_share(e))
        elif g.copy_state == "copy_lost":
            lines.append("This mutation is outside the part of the gene where a copy is lost.")
    if g.answer == "possible" and g.copy_state != "copy_lost":
        lines.append("The mutations may be on the same copy, or in different cells.")
    if g.answer == "uncertain":
        lines.append("A second hit depends on a change without a clear label as damaging.")
    if g.filtered_hit:
        lines.append(FILTERED)
    if g.unreadable_mutation:
        lines.append(UNREADABLE)
    return lines


def _group(answer: Answer, reason: CantTell | None, genes: list[GeneView]) -> GroupView:
    n = len(genes)
    line = f"{_capital(ANSWER_WORDS[answer])}: {n} {'gene' if n == 1 else 'genes'}"
    if reason is not None:
        line += f", {_REASONS[reason]}"
    folded = answer not in _LISTED or n > FOLD_ABOVE
    return {"answer": answer, "reason": reason, "line": line, "is_folded": folded, "genes": genes}


def _state_line(results: AnalysisResults) -> str | None:
    """The one line shown when there is nothing else to show."""
    if results.two_hit is None:
        return NOT_AVAILABLE_OLD
    return NOT_RECOMPUTED if results.two_hit.state == "not_recomputed" else None


def _prompt(results: AnalysisResults) -> str:
    block = results.two_hit
    if block is None or block.state != "without_mutations":
        return ""
    return NO_PASSING_ROWS if block.file_reason == "no_passing_rows" else NO_FILE


def _status_sentence() -> str:
    """What each answer's label, or its lack of one, means."""
    entry = validation_status.load_validation_status().get("two_hit.likely")
    if entry is None or "not run" in entry.evidence:
        likely = "'Two hits, likely' has not been tested yet. "
    elif not entry.validated:  # no digit here: the chat drops a fixed sentence that holds one
        likely = (
            "'Two hits, likely' did not pass all of its checks: too few TCGA tumours with a "
            "damaging mutation in one well-known gene got this answer. "
        )
    else:
        likely = ""
    return (
        "'Two hits' rests on Onca's deep-deletion call, which did not pass its check against "
        "GISTIC. "
        + likely
        + "The other answers carry no label; that does not mean that they passed a check."
    )


def _segment_text(segment: str, cn: tuple[float, float | None]) -> str:
    total, minor = cn
    alleles = "alleles not known" if minor is None else f"minor {_copies(minor)}"
    return f"{segment} (total {_copies(total)}, {alleles})"


def _cautions(results: AnalysisResults) -> list[str]:
    block = results.two_hit
    assert block is not None
    lines = []
    if results.qc is not None:
        lines += [c.sentence for c in results.qc.checks if c.status in ("warning", "failed")]
        lines += purity_note_lines(results.qc)
    if block.state == "with_mutations":
        lines += [LOW_OVERLAP] if _low_overlap(results) else []
        lines += [NOT_STATED] if block.assay == "not_stated" else []
    return lines


def block_view(results: AnalysisResults) -> dict[str, object]:
    """The block's fields for any surface, as plain text.

    ``groups``: answers 1-4, each a GroupView that starts folded when it is long. ``folded``: one
    hit, no hit found, and can't tell by reason. Only ``state``, ``heading`` and ``lines`` are
    given when the check was not run."""
    if (line := _state_line(results)) is not None:
        state = "old" if results.two_hit is None else "not_recomputed"
        return {"state": state, "heading": SECTION_HEADING, "lines": [line]}
    block = results.two_hit
    assert block is not None
    spans = {g.gene: g for g in gene_panel(results.build)}
    outside = _outside(results)

    def gene_view(g: GeneTwoHit) -> GeneView:
        span = spans.get(g.gene)
        detail = []
        if span is not None:
            at = f"{span.start:,}-{span.end:,}"
            detail.append(f"Gene: chromosome {span.chromosome}, {at} ({results.build})")
        if g.segment_ids:
            segments = map(_segment_text, g.segment_ids, g.segment_cn)
            detail.append(f"Copy-number segments: {', '.join(segments)}")
        on_x = g.reason == "chromosome_x" or (span is not None and span.chromosome not in AUTOSOMES)
        if g.copies_left is not None:
            lost = g.copy_state == "copy_lost" and not on_x
            where = "where a copy is lost" if lost else "over the gene"
            # `copies_left` covers only the LOH part, which is not named on chromosome X.
            lowest = min((t for t, _ in g.segment_cn), default=g.copies_left)
            detail.append(
                f"Lowest copy number {where}: {_copies(g.copies_left if lost else lowest)}"
            )
        detail += [
            f"Mutation: chromosome {r.chromosome}, "
            + (f"{r.position:,}" if r.end == r.position else f"{r.position:,}-{r.end:,}")
            for e in g.events
            for r in e.rows
        ]
        return {
            "gene": g.gene,
            "status": answer_labels(g, block.assay, outside=outside),
            "is_supported": answer_status(g, block.assay, outside=outside) == "validated",
            "evidence": _evidence(g, on_x),
            "detail": detail,
        }

    def group(answer: Answer, reason: CantTell | None = None) -> list[GroupView]:
        found = [g for g in block.genes if g.answer == answer and g.reason == reason]
        return [_group(answer, reason, [gene_view(g) for g in found])] if found else []

    fixed = [*(s.format(n=len(block.genes)) for s in _FIXED), _status_sentence()]
    fixed += [NARROW] if feature_validated(NARROW_KEY) else []
    if any(_clinvar_decided(g) for g in block.genes):
        fixed.append(CLINVAR_CAUTION)
    fixed.append(_SCOPE)
    return {
        "state": block.state,
        "heading": SECTION_HEADING,
        "lines": [],
        "prompt": _prompt(results),
        "groups": [g for a in _LISTED for g in group(a)],
        "folded": [
            *group("one_hit"),
            *group("no_hit"),
            *(g for reason in _REASONS for g in group("cant_tell", reason)),
        ],
        "cautions": _cautions(results),
        "fixed": fixed,
    }


def _md(text: str) -> str:
    """Text as literal Markdown: nothing in it can become markup or a link."""
    text = re.sub(r"([\\`*_\[\]<>|~&#])", r"\\\1", text)
    return text.replace("://", ":\\//").replace("www.", "www\\.")


def unescape(line: str) -> str:
    """A line of `two_hit_markdown` as plain text, for the report's HTML (which escapes it)."""
    return re.sub(r"\\([\\`*_\[\]<>|~&#/.])", r"\1", line)


def _folded_lines(genes: Sequence[GeneView]) -> list[str]:
    """Genes with the same evidence share a line; genes with none are named on one line."""
    same: dict[str, list[str]] = {}
    for g in genes:
        same.setdefault(" ".join(g["evidence"]), []).append(g["gene"])
    return [", ".join(names) + (f": {text}" if text else "") for text, names in same.items()]


def _long_list_lines(genes: Sequence[GeneView]) -> list[str]:
    """A long list of answers 1-4: names by status, then genes with a mutation left out."""
    by_status: dict[str, list[str]] = {}
    for g in genes:
        by_status.setdefault(g["status"], []).append(g["gene"])
    lines = [
        ", ".join(names) + (f" ({status})" if status else "") for status, names in by_status.items()
    ]
    for g in genes:
        if notes := [x for x in g["evidence"] if x in (FILTERED, UNREADABLE)]:
            lines.append(f"{g['gene']}: {' '.join(notes)}")
    return [*lines, FOLDED_DETAIL]


def _gene_line(g: GeneView) -> str:
    status = f" ({g['status']})" if g["status"] else ""
    return f"{g['gene']}{status}: {' '.join(g['evidence'])} Detail: {'; '.join(g['detail'])}."


def two_hit_markdown(results: AnalysisResults) -> str:
    """The report subsection (### heading), placed after the TCGA comparison."""
    out = [f"### {SECTION_HEADING}", ""]
    if (line := _state_line(results)) is not None:
        return "\n".join([*out, line, ""])
    view = block_view(results)
    groups: list[GroupView] = view["groups"]  # type: ignore[assignment]
    folded: list[GroupView] = view["folded"]  # type: ignore[assignment]
    if view["prompt"]:
        out += [str(view["prompt"]), ""]
    for g in [*groups, *folded]:
        if g["answer"] not in _LISTED:
            lines = _folded_lines(g["genes"])
        elif g["is_folded"]:
            lines = _long_list_lines(g["genes"])
        else:
            lines = [_gene_line(x) for x in g["genes"]]
        out += [_md(g["line"]), "", *(f"- {_md(x)}" for x in lines), *([""] if lines else [])]
    notes: list[str] = [*view["cautions"], *view["fixed"]]  # type: ignore[misc]
    return "\n".join([*out, "Read with this:", "", *(f"- {_md(x)}" for x in notes), ""])


def cli_line(results: AnalysisResults) -> str:
    """The one summary line `onca analyse` prints."""
    if (line := _state_line(results)) is not None:
        return line
    block = results.two_hit
    assert block is not None
    outside = _outside(results)
    parts = []
    for answer, words in ANSWER_WORDS.items():
        genes = [g for g in block.genes if g.answer == answer]
        status = [answer_status(g, block.assay, outside=outside) for g in genes]
        labels = {short_label(answer_labels(g, block.assay, outside=outside)) for g in genes} - {""}
        note = ""
        if "validated" in status and len(genes) > 1:
            note = f" ({status.count('validated')} of {len(genes)} supported in different tumours)"
        elif len(labels) == 1:
            note = f" ({labels.pop()})"
        elif labels:
            note = " (labels differ by gene; see the report)"
        parts.append(f"{words} {len(genes)}{note}")
    likely = [g for g in block.genes if g.answer == "likely"]
    if any(answer_status(g, block.assay, outside=outside) == "validated" for g in likely):
        parts.append(NARROW_SHORT)
    prompt = _prompt(results)
    return CLI_PREFIX + "; ".join(parts) + (f". {prompt}" if prompt else "")
