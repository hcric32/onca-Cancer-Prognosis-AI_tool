"""The allowlisted, pseudonymised summary of an analysis: the only analysis content that may
leave the machine (M1b §4.1), plus the local value registry used to fill slots."""

from __future__ import annotations

import logging
import re
from collections.abc import Mapping
from typing import Any, NamedTuple

from pydantic import BaseModel, ConfigDict, Field

from onca import validation_status
from onca.agent.pseudonyms import Pseudonyms
from onca.annotation import gene_panel
from onca.evolution.display import (
    DIFFERS_UNAVAILABLE,
    VS_DOUBLING,
    differs_heading,
    differs_source,
    differs_summary,
    event_label,
    event_name,
    evolution_line,
    evolution_notes,
    label_validated,
    next_event_display,
    next_event_rows,
    prevalence_text,
    tier_text,
)
from onca.evolution.reading import NO_PATH_UNNAMED, EvolutionReading
from onca.formatting import percentile_ordinal
from onca.precision import display
from onca.qc import check_value_name, purity_note_lines, verdict_line_with_limits
from onca.reference.store import PANCAN
from onca.results import AnalysisResults, ReferenceComparison
from onca.subclonal_display import (
    ANSWER_PREFIX,
    ANSWER_WORDS,
    CLONAL_FRACTION_PREFIX,
    FOOTER,
    HEADING_FORMAT,
    REFUSAL_HEADING,
    cautions,
    clonal_fraction_text,
    nrpcc_text,
    state,
    subclonal_lines,
)
from onca.tools.base import ToolResult, ToolStatus
from onca.two_hit.model import CopyState, GeneTwoHit, MutationEvent
from onca.two_hit.rules import MIN_SHARE_HIGH
from onca.two_hit_display import (
    _CLASS_WORDS,
    _REASONS,
    _SCOPE,
    NOT_STATED,
    _deciding,
    block_view,
)
from onca.two_hit_display import ANSWER_WORDS as TWO_HIT_WORDS
from onca.type_panel_display import (
    PANEL_QC_NOTE,
    departures_value,
    doubling_line,
    old_reference_comparisons,
    panel_heading,
    panel_rows,
    panel_source,
    panel_unavailable,
)
from onca.validation_wording import (
    NO_CHECK,
    NO_LABEL,
    NO_LABEL_APPLIES,
    SUPPLIED,
    label_for_model,
    label_words,
    labels_for_model,
    result_label,
    said_calculated,
    saved_before_labels,
    short_label,
    supported,
    varies,
)

log = logging.getLogger(__name__)

TCGA_CODES = frozenset(
    {
        "ACC",
        "BLCA",
        "BRCA",
        "CESC",
        "CHOL",
        "COAD",
        "DLBC",
        "ESCA",
        "GBM",
        "HNSC",
        "KICH",
        "KIRC",
        "KIRP",
        "LAML",
        "LGG",
        "LIHC",
        "LUAD",
        "LUSC",
        "MESO",
        "OV",
        "PAAD",
        "PCPG",
        "PRAD",
        "READ",
        "SARC",
        "SKCM",
        "STAD",
        "TGCT",
        "THCA",
        "THYM",
        "UCEC",
        "UCS",
        "UVM",
    }
)


def sendable_cancer_type(cancer_type: str | None) -> bool:
    """Whether a cancer type may leave the machine: a TCGA code, PANCAN or none. Anything
    else is text the user typed."""
    return cancer_type is None or cancer_type in TCGA_CODES or cancer_type == PANCAN


def outbound_reading(r: EvolutionReading | None) -> EvolutionReading | None:
    """The evolution reading as it may be sent: a cancer type that is not a TCGA code, and the
    message that names it, are replaced by fixed text."""
    if r is None or sendable_cancer_type(r.cancer_type):
        return r
    message = NO_PATH_UNNAMED if r.status == "labels_only" else r.message
    return r.model_copy(update={"cancer_type": None, "message": message})


# Data keys that may be shared (as formatted values) and keys that stay local. A key in
# neither is dropped with a warning: fail closed when a tool grows a new field.
SHARED: dict[str, frozenset[str]] = {
    "ploidy": frozenset(
        {
            "ploidy",
            "ploidy_source",
            "segment_weighted_ploidy",
            "fraction_genome_altered",
            "purity",
            "autosomal_coverage",
        }
    ),
    "wgd": frozenset({"wgd", "fraction_major_cn_ge_2", "criterion"}),
    "aneuploidy": frozenset({"score", "arms_called", "calls", "gained_arms", "lost_arms"}),
    "gene_cn": frozenset({"panel_version", "genes", "amplified", "deep_deleted", "not_covered"}),
    "loh": frozenset({"loh_fraction", "homdel_size_bp", "homdel_fraction"}),
    "wgii": frozenset({"wgii", "chromosomes_used"}),
    "cin_signatures": frozenset({"activities", "withheld"}),
}
LOCAL_ONLY: dict[str, frozenset[str]] = {
    "loh": frozenset({"homdel_regions"}),  # genomic coordinates
    "cin_signatures": frozenset({"backend", "licence_notice"}),
}
FAILED_REASON = "This tool failed; the details are in the local results only."
SKIPPED_REASON = "This tool was skipped; the reason is in the local results only."
REPORTED_GENE_STATES = frozenset({"gain", "loss", "amplification", "deep_deletion"})
PERCENT_KEYS = frozenset(
    {
        "fraction_genome_altered",
        "autosomal_coverage",
        "purity",
        "fraction_major_cn_ge_2",
        "loh_fraction",
        "homdel_fraction",
    }
)
TWO_DP_KEYS = frozenset({"ploidy", "segment_weighted_ploidy", "wgii"})
COUNT_KEYS = frozenset({"score", "arms_called", "chromosomes_used"})
# Values that describe how a result was obtained (what was counted, which panel) rather than a
# measurement: never labelled "not validated" or "exploratory" when a claim inserts them.
DESCRIPTIVE_KEYS = frozenset(
    {
        "wgii.chromosomes_used",
        "aneuploidy.arms_called",
        "cin_signatures.withheld",
        "ploidy.ploidy_source",
        "ploidy.purity",  # always supplied, never measured by Onca
        "gene_cn.panel_version",
    }
)


class Labelled(BaseModel):
    """Something that carries the two labels in words (onca.validation_wording); "" when its
    analysis was saved before them, and its old status is shown instead."""

    validated: bool
    labels: str = ""

    @property
    def unlabelled(self) -> bool:
        """A figure, or a finding without a result: neither label applies, and it supports no
        claim."""
        return self.labels in NO_LABEL_APPLIES

    @property
    def status(self) -> str:
        return self.labels or ("validated" if self.validated else "not validated")

    @property
    def remark(self) -> str:
        """What running text says beside it; "" when independent evidence agrees or no label
        applies."""
        return "" if self.unlabelled or supported(self.status) else short_label(self.status)


class Value(Labelled):
    """One displayable value. Kept locally; its display and its label are sent."""

    id: str
    display: str
    result_id: str
    exploratory: bool = False
    descriptive: bool = False
    name: str = ""  # a reader's name for the chat's closing line
    tools: tuple[str, ...] = ()  # the tools behind the value, recorded when it is made


class RefStatus(Labelled):
    """Labels for a pseudonymous result reference (r1, r2, ...), applied when a claim cites it."""

    exploratory: bool
    name: str = ""  # a reader's name for the chat's closing line
    tools: tuple[str, ...] = ()  # the tools behind the result, recorded when it is made
    result_id: str = ""  # the local id of the one result it stands for; never sent


class ToolSummary(BaseModel):
    model_config = ConfigDict(extra="forbid")

    ref: str
    tool: str
    title: str
    status: str
    summary: str | None
    reason: str | None
    qc_flags: list[str]
    value_ids: list[str]
    # Fixed Onca-written lines on the tool's known-biology checks, passed and failed.
    known_biology: list[str] = Field(default_factory=list)


class AnalysisSummary(BaseModel):
    model_config = ConfigDict(extra="forbid")

    sample: str
    cancer_type: str | None
    cancer_type_in_reference: bool | None
    build: str
    onca_version: str
    exploratory: bool
    tools: list[ToolSummary]
    values: dict[str, str]
    # Each label -> the value ids and result references that carry it, numbers left out.
    labels: dict[str, list[str]]
    # The input-quality verdict line, then the sentence of each check that did not pass.
    quality: list[str] = Field(default_factory=list)
    # The evolution-path line, then its notes (draft, QC) and message.
    evolution: list[str] = Field(default_factory=list)
    # The TCGA type comparison: heading (or why there is none), source line and QC note. Its
    # numbers are values ("typepanel:" ids), never text here.
    type_panel: list[str] = Field(default_factory=list)
    # The subclonal evidence block. Its numbers are values ("subclonal:" ids), never text here.
    subclonal: list[str] = Field(default_factory=list)
    # The two-hit check: each panel suppressor under its answer. Its answers and counts are
    # values ("twohit:" ids); never a position, base, protein change, read count or file text.
    two_hit: list[str] = Field(default_factory=list)


def format_scalar(key: str, value: object) -> str:
    if value is None:
        return display("text", None)
    if isinstance(value, bool):
        return display("flag", value)
    if isinstance(value, list):
        return ", ".join(str(v) for v in value) or "none"
    if isinstance(value, int | float):
        if key.endswith("_bp"):
            return display("bp", value)
        if key == "purity":
            return display("purity", value)
        if key in PERCENT_KEYS:
            return display("fraction", value)
        if key in COUNT_KEYS:
            return display("count", value)
        if key == "wgii":
            return display("wgii", value)
        if key in TWO_DP_KEYS:
            return display("ploidy", value)
    return str(value)


def _qc_display(value: float | int, kind: str) -> str:
    """A check's measured value in the form its kind sets (the same as the rest of the summary).
    a "megabases" check value is already in Mb; precision takes base pairs."""
    if kind == "megabases":
        return display("megabases", value * 1e6)
    return display(kind, value)  # type: ignore[arg-type]


def _signature_order(sig: str) -> int:
    return int(sig[2:]) if sig[2:].isdigit() else 99


def _tool_values(tool: str, data: Mapping[str, Any]) -> list[tuple[str, str]]:
    shared = SHARED.get(tool, frozenset())
    local = LOCAL_ONLY.get(tool, frozenset())
    out: list[tuple[str, str]] = []
    for key in sorted(data):
        if key in local:
            continue
        if key not in shared:
            log.warning(
                "Not sharing undeclared data key %s.%s (declare it in SHARED or LOCAL_ONLY)",
                tool,
                key,
            )
            continue
        value = data[key]
        if tool == "gene_cn" and key == "genes":
            for gene, info in sorted(value.items()):
                if info.get("state") in REPORTED_GENE_STATES:
                    state = str(info["state"]).replace("_", " ")
                    out.append((f"gene_cn.genes.{gene}.state", state))
                    cn = info.get("copy_number")
                    shown = "not available" if cn is None else display("copy_number", cn)
                    out.append((f"gene_cn.genes.{gene}.copy_number", shown))
        elif tool == "aneuploidy" and key == "calls":
            for arm, call in sorted(value.items()):
                out.append((f"aneuploidy.calls.{arm}", str(call).replace("_", " ")))
        elif tool == "cin_signatures" and key == "activities":
            for sig, act in sorted(value.items(), key=lambda kv: _signature_order(kv[0])):
                out.append((f"cin_signatures.activities.{sig}", display("activity", act)))
        elif tool == "cin_signatures" and key == "withheld":
            out.append(("cin_signatures.withheld", ", ".join(sorted(value)) or "none"))
        else:
            out.append((f"{tool}.{key}", format_scalar(key, value)))
    return out


def percentile_value(
    c: ReferenceComparison, id_prefix: str = "", *, labels: str = "", exploratory: bool = False
) -> Value:
    """``labels``: those of the measure that is ranked."""
    vid = f"{id_prefix}percentile:{c.cancer_type}:{c.feature}"
    display = (
        f"{percentile_ordinal(c.percentile)} percentile of {c.cancer_type} (n={c.cohort_size})"
    )
    return Value(
        id=vid,
        display=display,
        validated=c.validated,
        labels=labels,
        result_id=c.source_result_id,
        exploratory=exploratory,
        name=f"{c.feature} percentile ({c.cancer_type})",
        tools=(c.feature.split(".", 1)[0],),
    )


def _panel_values(
    results: AnalysisResults, values: dict[str, Value], id_prefix: str, exploratory: bool
) -> list[str]:
    """Add the TCGA type comparison's numbers as values and return its text lines."""
    r = results.type_panel
    if r is None:
        return [str(panel_unavailable(results, name_type=False))]
    lines = [panel_heading(r), panel_source(r)]
    if results.qc is not None and results.qc.verdict == "fails":
        lines.append(PANEL_QC_NOTE)
    where = f"among TCGA {r.cancer_type}"
    for row, text in zip(r.rows, panel_rows(r), strict=True):
        vid = f"{id_prefix}typepanel:{row.measure}"
        values[vid] = Value(
            id=vid,
            display=f"{text['value']}, {text['percentile']}",
            validated=row.validated,
            labels=row.labels or "",
            result_id=row.source_result_id,
            exploratory=exploratory,
            name=f"{text['measure']} {where}",
            tools=(row.measure.split(".", 1)[0].replace("regions", "gene_cn"),),
        )
    wgd = results.tool_results.get("wgd")
    for key, shown, prefix, result_id in (
        (
            "doubled",
            doubling_line(r).removeprefix("Doubled: "),
            "Doubled: ",
            wgd.result_id if wgd else "",
        ),
        # Bracket-free: the model wraps a slot in brackets of its own.
        ("departures", departures_value(r), "Departures from the type's path: ", ""),
    ):
        vid = f"{id_prefix}typepanel:{key}"
        values[vid] = Value(
            id=vid,
            display=shown,
            validated=False,
            result_id=result_id,
            exploratory=exploratory,
            descriptive=True,
            name=f"{prefix.rstrip(': ')} {where}",
        )
    return lines


_NUMBER_PAREN = re.compile(r"\s*\([^)]*\d[^)]*\)")


def _safe_reason_line(reason: str) -> str:
    """A refusal reason without its number (few SNVs, low depth) or free text (failed fit)."""
    if reason.startswith("The fit failed"):
        return "The fit failed."
    return _NUMBER_PAREN.sub("", reason)


def _subclonal_values(
    results: AnalysisResults, values: dict[str, Value], id_prefix: str, exploratory: bool
) -> list[str]:
    """Add the subclonal evidence's four numbers as values and return its text lines. Mutation
    positions and per-SNV fractions never leave the machine."""
    if state(results) != "evidence":
        return subclonal_lines(results)
    ev = results.subclonal
    assert ev is not None
    shown: list[tuple[str, str, str]] = [
        ("answer", ANSWER_WORDS[ev.answer], "Subclonal evidence: answer"),
        ("n_snvs", str(ev.n_snvs), "Subclonal evidence: SNVs used"),
    ]
    if (depth_text := nrpcc_text(ev)) is not None:
        shown.append(("nrpcc", depth_text, "Subclonal evidence: read depth (nrpcc)"))
    if (fraction_text := clonal_fraction_text(ev)) is not None:
        shown.append(
            ("clonal_fraction", fraction_text, "Subclonal evidence: approximate clonal fraction")
        )
    for key, text, name in shown:
        vid = f"{id_prefix}subclonal:{key}"
        values[vid] = Value(
            id=vid,
            display=text,
            # The clonal fraction has its own status; the rest follow presence.
            validated=ev.clonal_fraction_validated if key == "clonal_fraction" else ev.validated,
            labels=(ev.clonal_fraction_labels if key == "clonal_fraction" else ev.labels) or "",
            result_id="",
            exploratory=exploratory,
            name=name,
        )
    if ev.answer == "not_enough_data":
        return [REFUSAL_HEADING, *(_safe_reason_line(r) for r in ev.reasons), *cautions(ev)]
    p = f"{{{id_prefix}subclonal:"
    depth = f"{p}nrpcc}}" if ev.nrpcc is not None else "-"
    lines = [
        HEADING_FORMAT.format(n=f"{p}n_snvs}}", depth=depth),
        f"{ANSWER_PREFIX}{p}answer}}",
    ]
    if ev.clonal_fraction is not None:
        lines.append(f"{CLONAL_FRACTION_PREFIX}{p}clonal_fraction}}")
    return [*lines, *cautions(ev), FOOTER]


# The rules for the two labels, in the prompts of the chat and the report writer.
LABEL_PROMPT = """
Results carry two labels, listed in `labels` (each label, then the value IDs, result references or
finding IDs it belongs to). "Calculated correctly" says whether Onca was checked to do what its
method describes. "Independent evidence" says whether evidence that Onca did not start from agrees,
and names that evidence in brackets.
- Onca writes the label beside the value or under the answer, except when independent evidence
  agrees. Do not copy labels out.
- Never call a result validated, proven or confirmed. If asked how far a result can be trusted, say
  in words what its own labels say, and cite the value ID they belong to. Write about one result
  per sentence: Onca removes a sentence that says what the labels of two results say.
- "Agrees" means that Onca's results met a mark set in advance when they were compared with that
  evidence across many tumours. If you say that it agrees, give the label's limit ("only in ...",
  "narrowly") in the same sentence.
- "Disagrees" means that they fell short of that mark. When the evidence is another program or data
  set, this does not say which of them is correct. When it is simulated tumours, the true answer is
  known, so Onca fell short of it. When it names one gene, too few tumours showed the pattern that
  known biology predicts. None of these says that this tumour's value is wrong.
- "Supported in different tumours" means that a pattern that known biology predicts was found in a
  separate set of tumours. There was no separate answer to compare each result with, so it is
  weaker than "agrees". It does not mean that an earlier success was repeated. Always give the
  label's limit, including any wider check that failed.
- "Not tested" means that no such comparison counts: none was made, it had too little data, or it
  started from the same copy number as Onca. "Not recorded" means that no check of the calculation
  is on record.
- Neither label is proof about this tumour.
- A label that reads "validated" or "not validated" comes from an analysis saved before the two
  labels. It did not mean that independent evidence agreed.
"""


# The rules for the two-hit block, in the prompts of the chat and the report writer.
TWO_HIT_PROMPT = """
The <analysis> JSON has a `two_hit` list: for each tumour suppressor in Onca's panel, whether
both of its copies appear to be hit. Each line gives an answer key (two_hits, likely, possible,
uncertain, one_hit, no_hit or cant_tell), what independent evidence says of it (both labels are in
`labels`), then genes with their evidence.
- Give an answer only by inserting {twohit:<GENE>} directly after that gene's own name, as in
  "TP53 is called {twohit:TP53}". Never type an answer or its key, and never type
  that both copies are hit or lost, or that a loss is biallelic, unless the same sentence inserts
  that gene's own answer and its key is two_hits: Onca removes it.
  {twohit:count:<answer key>} is the number of genes with that answer.
- An answer describes DNA only. Never say a gene is knocked out, inactivated or not working, or
  that a pathway or repair process is deficient; say Onca did not measure this. For likely, never
  add that both copies are lost or that the loss is biallelic.
- The check does not show that both hits are in the same cells, or which came first. Onca cannot
  tell whether a listed mutation is inherited or arose in the tumour. Say so if asked.
- A gene under no_hit or cant_tell has no value of its own; never give it a hit answer. Under
  no_hit, write "no hit found" and cite twohit:count:no_hit; under cant_tell, write "can't tell"
  with the reason and cite twohit:count:cant_tell. A gene not named in the list was not checked:
  say so, and call it "that gene" if its name holds a digit.
- If the list says the check is not available or was not recomputed, say that; never write
  "no hit found". A re-run never repeats the check: its answers are the original analysis's.
- Never call an answer validated, whatever its labels say. Never say that a listed gene
  drove the tumour or caused it.
- Say "labelled as damaging by ClinVar" only where the gene's line says it; otherwise use that
  line's own words. Write "one parental copy of TP53 is lost", never "TP53 is lost", for a lost
  copy. One parental copy lost does not mean one copy remains; the other may be duplicated.
- If the list names a gene as having a mutation left out by the file's FILTER column, say so
  whenever you give that gene's answer. That mutation was not counted: never call it a hit. For
  no hit found or one hit, say the answer could differ if that mutation is real, and point to the
  analysis page. Do the same for a gene with a mutation that Onca could not place or judge. Write
  about each such gene in its own sentence.
- Positions, DNA and protein changes and read counts are not given to you: for those, point to
  the analysis page.
"""
TWO_HIT_NOT_COMPARED = "The tumour suppressor check is not part of a comparison."
TWO_HIT_NO_ANSWERS = "There is no answer for any gene; this does not mean that no hit was found."
TWO_HIT_NOT_NAMED = "Every gene checked is named below; a gene not named was not checked."
TWO_HIT_DETAIL_LEFT_OUT = "evidence is on the analysis page"
# The page's own sentence names the gene, and a fixed sentence with a digit is not sent.
TWO_HIT_NARROW = (
    "Where a line says supported in different tumours, that covers only a breaking mutation of "
    "that gene with one copy left, in whole-genome data. It passed its checks on copy number "
    "agreed by several programs; copy number from a single program was not tested. With one copy "
    "left the mutated-copy test rarely says no. The label means that the answer fits known "
    "patterns, not that both copies are proven hit. Say this whenever you mention that support."
)
# Followed by gene names only, never anything about the mutation (agreed with Harry, 2026-12-27).
TWO_HIT_FILTERED = "A mutation that would have counted was left out by the file's FILTER column, in"
TWO_HIT_UNREADABLE = "The file has a mutation that Onca could not place or judge, in"
TWO_HIT_POSSIBLE = (
    "possible: a copy is lost and a mutation counts, but it may not be on every remaining copy; or "
    "more than one mutation counts, and they may be on the same copy or in different cells."
)
TWO_HIT_UNCERTAIN = "uncertain: a second hit depends on a change without a clear label as damaging."
TWO_HIT_X = (
    "Chromosome X: Onca does not know whether normal cells have one or two copies, so it does not "
    "judge hits there. An apparent copy loss is not listed; deletion calls "
    "failed their check against GISTIC."
)
# The most lines with evidence, and the most kinds of mutation named for one gene. Past them the
# genes are still named under their answer, so the text is bounded by the size of the panel.
MAX_TWO_HIT_LINES = 25
MAX_MUTATION_KINDS = 3
_COPY_WORDS: dict[CopyState, str] = {
    "deleted": "no copy of the gene detected",
    "partly_deleted": "no copy of part of the gene detected",
    "copy_lost": "one parental copy lost",
    "no_copy_lost": "no parental copy lost",
    "unknown": "copy loss not known",
}
_LABEL_WORDS = {
    "breaking": "of a class expected to be damaging",
    "clinvar": "labelled as damaging by ClinVar",
    "hotspot": "labelled as a hotspot in the file",
    "clinvar_and_hotspot": "labelled as damaging by ClinVar and as a hotspot",
    "uncertain": "not counted, no clear label as damaging",
}


def _mutation_kinds(events: list[MutationEvent]) -> list[str]:
    """Each kind of mutation once, in Onca's own words; the file's text is never used."""
    kinds = dict.fromkeys(
        f"{_CLASS_WORDS.get(r.classification, 'Other mutation').lower()}, {_LABEL_WORDS[r.label]}"
        for e in events
        for r in e.rows
        if r.label != "uncertain" or not e.counted
    )
    shown = list(kinds)[:MAX_MUTATION_KINDS]
    return [*shown, "and other mutations"] if len(kinds) > MAX_MUTATION_KINDS else shown


def _two_hit_evidence(g: GeneTwoHit) -> str:
    """A gene's copy-number state and kinds of mutation, and why the answer is not stronger, in
    words and never with a number. A copy lost on chromosome X can be a
    man's only X, so it is not worded as a loss."""
    on_x = g.reason == "chromosome_x"
    copies = _COPY_WORDS[g.copy_state]
    if g.copy_state == "copy_lost" and g.loh_whole_gene is False:
        copies += " over part of the gene"
    if g.answer == "no_hit" or (on_x and g.copy_state not in ("deleted", "partly_deleted")):
        copies = ""
    counted = [e for e in g.events if e.counted]
    if g.answer == "cant_tell" and not on_x:
        if g.copy_state == "copy_lost":
            copies = f"at least one hit: {copies}"
        else:
            copies = f"at least one hit, a counted mutation; {copies}" if counted else ""
    limits = ["more than one counted mutation"] if len(counted) > 1 else []
    if g.copy_state == "copy_lost" and g.answer == "possible":
        if any(not e.in_loh for e in counted):
            limits.append("a counted mutation is outside the part where a copy is lost")
        if any(
            e.in_loh and e.mutated_share_high is not None and e.mutated_share_high < MIN_SHARE_HIGH
            for e in counted
        ):
            limits.append("some remaining copies appear normal")
    is_untested = all(e.mutated_share_high is None for e in _deciding(g))
    if g.copy_state == "copy_lost" and g.answer == "likely" and is_untested:
        limits.append("not tested whether every remaining copy is mutated")
    return "; ".join([*([copies] if copies else []), *_mutation_kinds(g.events), *limits])


# The status key behind each badged answer, for a count of no genes.
_COUNT_KEYS = {"two_hits": "gene_cn.deep_deletion", "likely": "two_hit.likely"}


def _two_hit_values(
    results: AnalysisResults, values: dict[str, Value], id_prefix: str, exploratory: bool
) -> list[str]:
    """Add the two-hit answers and their counts as values and return the block's text lines.
    Genes with the same answer, status and evidence share a line. "No hit found" and "can't tell"
    genes are named but get no value, so an answer cannot insert a hit for them."""
    view: dict[str, Any] = block_view(results)
    block = results.two_hit
    if block is None or block.state == "not_recomputed":
        return [*view["lines"], TWO_HIT_NO_ANSWERS]
    panel = {g.gene for g in gene_panel(results.build)}  # a name from a changed file is not sent
    genes = {g.gene: g for g in block.genes if g.gene in panel}
    statuses: dict[str, list[str]] = {answer: [] for answer in TWO_HIT_WORDS}
    has_narrow = False
    lines: dict[tuple[str, str], list[str]] = {}  # (answer and status, evidence) -> genes

    def add(key: str, display: str, status: str, name: str, *, is_narrow: bool = False) -> None:
        vid = f"{id_prefix}twohit:{key}"
        values[vid] = Value(
            id=vid,
            display=display,
            validated=is_narrow,
            labels=status,
            result_id="",
            exploratory=exploratory,
            descriptive=status == "",  # an answer without a badge is not labelled
            name=f"Tumour suppressor check: {name}",
        )

    for group in [*view["groups"], *view["folded"]]:
        answer, reason = group["answer"], group["reason"]
        for shown in group["genes"]:
            if (g := genes.get(shown["gene"])) is None:
                continue
            status, is_narrow = shown["status"], shown["is_supported"]
            statuses[answer].append(status)
            has_narrow |= is_narrow and answer == "likely"
            # The short label: `labels` holds both halves, so they are not repeated on each line.
            head = f"{answer}, {label_for_model(short_label(status)) or 'no label'}"
            if reason is not None:
                head += f", {_REASONS[reason]}"
            evidence = _two_hit_evidence(g)
            is_full = sum(bool(e) for _, e in lines) >= MAX_TWO_HIT_LINES
            if evidence and is_full and (head, evidence) not in lines:
                head, evidence = f"{head}, {TWO_HIT_DETAIL_LEFT_OUT}", ""
            lines.setdefault((head, evidence), []).append(g.gene)
            if answer not in ("no_hit", "cant_tell"):
                add(g.gene, TWO_HIT_WORDS[answer], status, g.gene, is_narrow=is_narrow)
    for answer, found in statuses.items():
        status = ""
        if answer in ("two_hits", "likely"):  # the answers that carry a badge
            status = varies("gene") if len(set(found)) > 1 else next(iter(found), None)
            status = label_words(_COUNT_KEYS[answer]) if status is None else status
        name = f"number of genes, {TWO_HIT_WORDS[answer]}"  # type: ignore[index]
        add(f"count:{answer}", display("count", len(found)), status, name)
    notes = [view["prompt"]] if view["prompt"] else []
    # The other cautions are already sent, in `quality` and `subclonal`.
    notes += [c for c in view["cautions"] if c == NOT_STATED]
    if filtered := [g.gene for g in genes.values() if g.filtered_hit]:
        notes.append(f"{TWO_HIT_FILTERED}: {', '.join(filtered)}.")
    if unreadable := [g.gene for g in genes.values() if g.unreadable_mutation]:
        notes.append(f"{TWO_HIT_UNREADABLE}: {', '.join(unreadable)}.")
    notes += [TWO_HIT_X] if any(g.reason == "chromosome_x" for g in genes.values()) else []
    notes += [TWO_HIT_NARROW] if has_narrow else []
    notes += [TWO_HIT_POSSIBLE] if statuses["possible"] else []
    notes += [TWO_HIT_UNCERTAIN] if statuses["uncertain"] else []
    # The page's own fixed sentences, without the one that holds a number and the scope line.
    notes += [s for s in view["fixed"] if s != _SCOPE and not re.search(r"\d", s)]
    return [
        TWO_HIT_NOT_NAMED,
        *(
            f"{head}: {', '.join(named)}" + (f" ({evidence})" if evidence else "")
            for (head, evidence), named in lines.items()
        ),
        *notes,
    ]


def _value_name(title: str, vid: str) -> str:
    """A reader's name for a summary value, for the chat's closing line."""
    parts = vid.split(".")
    if vid.startswith(("gene_cn.genes.", "aneuploidy.calls.", "cin_signatures.activities.")):
        return f"{title}: {parts[2]}"
    return f"{title}: {parts[-1].replace('_', ' ')}"


def _safe_reason(r: ToolResult) -> str | None:
    # Fixed Onca-written text only: a tool's own message may carry paths or labels.
    if r.status is ToolStatus.FAILED:
        return FAILED_REASON
    return SKIPPED_REASON if r.status is ToolStatus.SKIPPED else None


def result_validated(r: ToolResult) -> bool:
    """Whether a tool result as a whole is validated. gene_cn never is: it is validated by
    call type (spec §5.2), so only its per-gene values can be (see ``value_validated``)."""
    return (
        validation_status.tool_validated(r.tool_name) and "method_not_validated" not in r.qc_flags
    )


def value_validated(r: ToolResult, vid: str) -> bool:
    """Whether one summary value of ``r`` is validated: a per-gene value of gene_cn
    (``gene_cn.genes.<GENE>.state`` / ``.copy_number``) takes its gene's call type's status
    when the result was labelled by call type; any other value takes the result's."""
    if r.tool_name == "gene_cn" and vid.startswith("gene_cn.genes."):
        gene = vid.split(".")[2]
        state = r.data.get("genes", {}).get(gene, {}).get("state")
        return isinstance(state, str) and validation_status.gene_call_result_validated(
            r.qc_flags, state, gene
        )
    return result_validated(r)


def value_labels(r: ToolResult, vid: str) -> str:
    """The saved labels of one summary value of ``r``: a gene's from its call type, ploidy's from
    its measure, any other from its tool; "" when saved before the labels."""
    if r.tool_name == "gene_cn" and vid.startswith("gene_cn.genes."):
        state = r.data.get("genes", {}).get(vid.split(".")[2], {}).get("state")
        key = validation_status.GENE_CALL_KEYS.get(str(state))
        if key is None and r.labels is not None and len(r.labels) > 1:
            return label_words("gene_cn")  # no gain, loss or other call to check
        return result_label(r, key)
    if r.tool_name == "ploidy":
        return result_label(r, vid if vid == "ploidy.fraction_genome_altered" else "ploidy")
    return result_label(r)


def ref_statuses(
    results: AnalysisResults, pseudonyms: Pseudonyms, *, exploratory: bool = False
) -> dict[str, RefStatus]:
    """The labels each tool result's pseudonymous reference carries."""
    return {
        pseudonyms.result_ref(r.result_id): RefStatus(
            validated=result_validated(r),
            labels=result_label(r),
            exploratory=exploratory,
            name=r.title,
            tools=(r.tool_name,),
            result_id=r.result_id,
        )
        for r in results.tool_results.values()
    }


class DiffersValue(NamedTuple):
    """One citable "how this tumour differs from its type" value: `family` is departure, tier
    or prevalence; the value id is `evolution.<family>.<event_id>`."""

    family: str
    event_id: str
    display: str
    validated: bool
    labels: str
    name: str


def differs_values(r: EvolutionReading | None) -> list[DiffersValue]:
    """The departure, tier and prevalence values of a placed reading with saved departures, in
    display order (timing unlike, matches, uncommon). Each is validated as its event's label. A
    matched event with no path entry has no tier value."""
    d = r.departures if r is not None else None
    if r is None or d is None or r.status != "placed":
        return []

    is_new = any(e.labels is not None for e in r.events)

    def labels(event_id: str, kind: str) -> tuple[bool, str]:
        e = next((e for e in r.events if e.event_id == event_id and e.kind == kind), None)
        if e is None:
            return False, NO_LABEL if is_new else ""
        return label_validated(e), event_label(e)

    def name(event_id: str) -> str:
        return f"Evolution path: {event_name(event_id)} versus TCGA {d.cancer_type}"

    out = [
        DiffersValue(
            "departure",
            x.event_id,
            tier_text(x.fraction, x.ci_low, x.ci_high, x.n_timed, x.type_tier),
            *labels(x.event_id, x.kind),
            name(x.event_id),
        )
        for x in d.timing_unlike
    ]
    placements = {p.event_id: p for p in d.path_events}
    for event_id in d.matches:
        if (p := placements.get(event_id)) is None:
            continue
        out.append(
            DiffersValue(
                "tier",
                event_id,
                tier_text(p.fraction, p.ci_low, p.ci_high, p.n_timed, p.type_tier),
                *labels(event_id, p.kind),
                name(event_id),
            )
        )
    out += [
        DiffersValue(
            "prevalence",
            u.event_id,
            prevalence_text(u, r),
            *labels(u.event_id, u.kind),
            name(u.event_id),
        )
        for u in d.uncommon
    ]
    return out


def _evolution_values(
    results: AnalysisResults, values: dict[str, Value], id_prefix: str, exploratory: bool
) -> list[str]:
    """Citable values for the evolution path and its summary lines. Labels carry their event's
    validation; "what comes next" is always exploratory. Only fixed Onca text and event ids."""
    r = outbound_reading(results.evolution)
    lines = [evolution_line(r)]
    if r is None:
        return lines
    lines += evolution_notes(r)
    for e in r.events:
        vid = f"{id_prefix}evolution.label.{e.event_id}"
        values[vid] = Value(
            id=vid,
            display=VS_DOUBLING[e.label],
            validated=label_validated(e),
            labels=event_label(e),
            result_id="",
            exploratory=exploratory,
            descriptive=False,
            name=f"Evolution path: {event_name(e.event_id)}",
        )
    for row, n in zip(next_event_rows(r), r.next_events, strict=True):
        vid = f"{id_prefix}evolution.next.{n.event_id}"
        values[vid] = Value(
            id=vid,
            display=next_event_display(r, row),
            validated=False,
            labels="" if saved_before_labels(results) else NO_CHECK,
            result_id="",
            exploratory=True,
            name=f"Evolution path: next event {row['event']}",
        )
    if r.status == "placed" and r.departures is None:
        lines.append(DIFFERS_UNAVAILABLE)  # saved before departures: not "no departures"
    lines += [
        x for x in (differs_heading(r), differs_source(r), differs_summary(r)) if x is not None
    ]
    for dv in differs_values(r):
        vid = f"{id_prefix}evolution.{dv.family}.{dv.event_id}"
        values[vid] = Value(
            id=vid,
            display=dv.display,
            validated=dv.validated,
            labels=dv.labels,
            result_id="",
            exploratory=exploratory,
            descriptive=False,
            name=dv.name,
        )
    return lines


def feature_labels(results: AnalysisResults, feature: str) -> str:
    """The labels of a reference percentile: those of the measure that is ranked. No check covers
    the rank of a CIN signature, or of a ploidy the user supplied."""
    r = results.tool_results.get(feature.split(".", 1)[0])
    words = "" if r is None else value_labels(r, feature)
    is_unchecked_rank = feature.startswith("cin_signatures.") and said_calculated(words)
    return NO_CHECK if words == SUPPLIED or is_unchecked_rank else words


def build_summary(
    results: AnalysisResults,
    pseudonyms: Pseudonyms,
    *,
    id_prefix: str = "",
    exploratory: bool = False,
    subclonal: bool = True,
) -> tuple[AnalysisSummary, dict[str, Value]]:
    """``subclonal=False`` leaves the subclonal block and its values out (the comparison chat:
    its grounding drops every (sub)clonal claim there anyway), and says that the two-hit check is
    not part of a comparison."""
    values: dict[str, Value] = {}
    tools: list[ToolSummary] = []
    for name, r in results.tool_results.items():
        ok = r.status is ToolStatus.OK
        ids: list[str] = []
        if ok:
            for vid, display in _tool_values(name, r.data):
                full = id_prefix + vid
                values[full] = Value(
                    id=full,
                    display=display,
                    validated=value_validated(r, vid),
                    labels=value_labels(r, vid),
                    result_id=r.result_id,
                    exploratory=exploratory,
                    descriptive=vid in DESCRIPTIVE_KEYS,
                    name=_value_name(r.title, vid),
                    tools=(r.tool_name,),
                )
                ids.append(full)
        tools.append(
            ToolSummary(
                ref=pseudonyms.result_ref(r.result_id),
                tool=name,
                title=r.title,
                status=r.status.value,
                summary=r.summary if ok else None,
                reason=_safe_reason(r),
                qc_flags=list(r.qc_flags),
                value_ids=ids,
                known_biology=validation_status.known_biology_lines(
                    name, by_call=validation_status.BY_CALL_FLAG in r.qc_flags
                ),
            )
        )
    for c in old_reference_comparisons(results):
        v = percentile_value(
            c, id_prefix, labels=feature_labels(results, c.feature), exploratory=exploratory
        )
        values[v.id] = v
    type_panel = _panel_values(results, values, id_prefix, exploratory)
    subclonal_block = (
        _subclonal_values(results, values, id_prefix, exploratory) if subclonal else []
    )
    two_hit = [TWO_HIT_NOT_COMPARED]
    if subclonal:
        two_hit = _two_hit_values(results, values, id_prefix, exploratory)
    quality = [verdict_line_with_limits(results.qc), *purity_note_lines(results.qc)]
    if results.qc is not None:
        for check in results.qc.checks:
            if check.value is not None:
                # name what each number measures, so a number is never read as the measure
                # behind a different part of the check's sentence
                title = f"Input quality: {check.title[:1].lower()}{check.title[1:]}"
                measured = check_value_name(check)
                numbers = [
                    (f"{id_prefix}qc.{check.id}", check.value, check.value_kind, measured),
                    *(
                        (f"{id_prefix}qc.{check.id}.{m.id}", m.value, m.value_kind, m.name)
                        for m in check.measures
                    ),
                ]
                for full, number, kind, what in numbers:
                    values[full] = Value(
                        id=full,
                        display=_qc_display(number, kind),
                        validated=False,
                        result_id="",
                        exploratory=exploratory,
                        descriptive=True,
                        name=f"{title}: {what}" if what else title,
                    )
            if check.status in ("warning", "failed"):
                quality.append(check.sentence)
    evolution = _evolution_values(results, values, id_prefix, exploratory)
    cancer = results.cancer_type
    refs = ref_statuses(results, pseudonyms)
    labels = [(k, v.status) for k, v in values.items() if not v.descriptive]
    labels += [(t.ref, refs[t.ref].status) for t in tools if t.status == ToolStatus.OK.value]
    summary = AnalysisSummary(
        sample=Pseudonyms.SAMPLE,
        cancer_type=cancer if sendable_cancer_type(cancer) else None,
        cancer_type_in_reference=results.cancer_type_in_reference,
        build=str(results.build),
        onca_version=results.onca_version,
        exploratory=exploratory,
        tools=tools,
        values={k: v.display for k, v in values.items()},
        labels=labels_for_model(labels),
        quality=quality,
        evolution=evolution,
        type_panel=type_panel,
        subclonal=subclonal_block,
        two_hit=two_hit,
    )
    return summary, values
