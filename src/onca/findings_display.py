"""The report's finding entries, grouped by genome location (traceable report, spec 5.2).

Deterministic: every entry is built from the local evidence bundle and the saved results, with
the wording of ``onca.evidence.explain``. Nothing here builds a model request, draws a figure or
checks whether a figure file exists; figures are named by number only ("Figure 3 (regions)").
"""

from __future__ import annotations

import math
import re
from collections.abc import Sequence
from typing import Any

from pydantic import BaseModel

from onca import subclonal_display as sd
from onca import two_hit_display as td
from onca.evidence.explain import (
    compact_measured,
    compact_sensitivity,
    finding_row,
    margin_kind,
    margin_text,
    readable_point,
    status_text,
)
from onca.evidence.model import EvidenceBundle, Finding, FlipPoint, Pointer, param_text
from onca.evidence.placement import PEAK_MARGIN, _weighted_median, gene_arm
from onca.genome import AUTOSOMES, CHROMOSOMES, autosomal_length
from onca.precision import display
from onca.results import AnalysisResults
from onca.tools.genome_state import LOW_COVERAGE
from onca.validation_wording import is_old_label, short_label

FIGURE_NAMES: dict[int, str] = {
    1: "genome-wide copy number",
    2: "arm map",
    3: "regions",
    5: "evolution path",
    6: "evolution map",
    7: "arm bars",
    8: "type panel",
    9: "SNV clonality",
}
# An amplification region covering at least this share of one arm is flagged as arm-scale
# (Claude Science review of the 6p claim; display only, no method change).
ARM_SCALE_SHARE: float = 0.9
TOP_CIN = 3
EN_DASH = "–"  # noqa: RUF001

GENOME_KEY = "genome"
GENOME_TITLE = "Genome-wide"
GENOME_LOCATION = "genome-wide"
SUBCLONAL_ID = "subclonal"
_TWO_HIT_IDS = {"two_hits": "twohit_two_hits", "likely": "twohit_likely"}
_GENOME_IDS = (
    "ploidy",
    "purity",
    "wgd",
    "fga",
    "wgii",
    "loh_fraction",
    "homdel_fraction",
    "aneuploidy_score",
)
# A skipped or failed tool has one finding, named by the tool: it stands where its first
# result would, so a reader sees that the measure is missing and why.
_SKIPPED_IDS = {"loh_fraction": "loh", "aneuploidy_score": "aneuploidy"}
_FIGURES_BY_ID: dict[str, list[int]] = {
    "ploidy": [1],
    "fga": [1],
    "wgii": [1],
    "loh_fraction": [1],
    "homdel_fraction": [1],
    "wgd": [1],
    "aneuploidy_score": [2, 7],
    SUBCLONAL_ID: [9],
    "evolution": [5, 6],
}
_FIGURES_BY_KIND: dict[str, list[int]] = {"arm": [2, 7], "region": [3], "gene": [3], "cin": [8]}
_ARM_REGION_STATE = {
    "gain": ("amplification", "amplified"),
    "loss": ("deep_deletion", "deep-deleted"),
}
_REGION_TITLES = {"amplification": "amplified region", "deep_deletion": "deep-deleted region"}
_REGION_GENE_WORDS = {"amplification": "amplified", "deep_deletion": "deep-deleted"}
# A call as a reader says it: "amplified" for amplification, "deep-deleted" for deep_deletion.
_CALL_WORDS = {"amplification": "amplified", "deep_deletion": "deep-deleted"}


def call_word(call: str) -> str:
    """ "amplified", "deep-deleted", "not called", "gain" ... for a stored call."""
    return _CALL_WORDS.get(call, call.replace("_", " "))


def _plural(n: int, one: str, many: str | None = None) -> str:
    return one if n == 1 else (many or f"{one}s")


def figure_text(n: int) -> str:
    """ "Figure 3 (regions)"."""
    return f"Figure {n} ({FIGURE_NAMES[n]})"


def figures_for(finding_id: str) -> list[int]:
    """The figures that show a finding (spec 5.2 table); [] for kinds no figure shows."""
    if finding_id in _FIGURES_BY_ID:
        return list(_FIGURES_BY_ID[finding_id])
    kind, sep, _ = finding_id.partition(":")
    return list(_FIGURES_BY_KIND.get(kind, [])) if sep else []


def top_cin(findings: Sequence[Finding]) -> list[Finding]:
    """The CIN signature findings with the highest activity (ties keep the bundle's order)."""
    active = [
        f
        for f in findings
        if f.id.startswith("cin:")
        and f.status == "ok"
        and isinstance(f.value, int | float)
        and not isinstance(f.value, bool)
    ]
    return sorted(active, key=lambda f: -float(f.value or 0))[:TOP_CIN]


class GeneTrace(BaseModel):
    """One named gene as the region's trace table shows it: position, the segments under it,
    its lowest and mean copy number, the cutoff its call was made against, and the call."""

    symbol: str
    chromosome: str
    start: int
    end: int
    copy_number: float  # length-weighted mean over the gene
    state: str
    segment_ids: list[str]
    min_cn: float | None = None  # lowest overlapping copy number
    cutoff: float | None = None  # the gene finding's threshold
    partial: bool = False  # the segments under the gene differ in state
    state_share: float | None = None  # share of the gene at its state's lowest level
    other_cn: str = ""  # the copy number(s) of the rest, as written by the placement step

    def share_text(self) -> str | None:
        """ "90% of the gene at 0.00; the rest at 1.00" for a partial gene with its share."""
        low = self.min_cn if self.min_cn is not None else self.copy_number
        return _partial_share(self.state_share, low, self.other_cn)

    def position_text(self) -> str:
        start, end = display("coordinate", self.start), display("coordinate", self.end)
        return f"chr{self.chromosome}:{start}-{end}"

    def copy_text(self) -> str:
        """ "lowest 0.00 / mean 0.10", or one value when both show the same."""
        mean = display("copy_number", self.copy_number)
        if self.min_cn is None:
            return f"mean {mean}"
        low = display("copy_number", self.min_cn)
        return mean if low == mean else f"lowest {low} / mean {mean}"

    def cutoff_text(self) -> str:
        return "-" if self.cutoff is None else display("copy_number", self.cutoff)

    def call_text(self) -> str:
        if not self.partial:
            return call_word(self.state)
        low = self.min_cn if self.min_cn is not None else self.copy_number
        share = _partial_share(self.state_share, low, self.other_cn, sep=", ")
        return call_word(self.state) + ", segments differ" + (f": {share}" if share else "")


class FindingEntry(BaseModel):
    finding_id: str
    title: str
    location: str
    figures: list[int]
    evidence: str
    status: str
    fragile: str | None = None
    arm_scale: str | None = None
    detail: list[str]
    genes: list[GeneTrace]
    peaks: str | None = None


class FindingGroup(BaseModel):
    key: str
    title: str
    entries: list[FindingEntry]


class FindingsView(BaseModel):
    groups: list[FindingGroup]
    quiet_chromosomes: list[str]  # autosomes with segments and nothing called
    quiet_lines: list[str] = []  # what the report says about every chromosome without an entry


# ---- table values (rows read from disk hold strings) -------------------------------------


def _num(value: Any) -> float | None:
    try:
        return None if value in (None, "") else float(value)
    except (TypeError, ValueError):
        return None


def _int(value: Any) -> int:
    return int(float(value))


def _names(value: Any) -> list[str]:
    """A ;-separated list as written to disk, or the list itself."""
    if isinstance(value, str):
        return [x for x in value.split(";") if x]
    return [str(x) for x in value or []]


def _chromosome_order(chromosome: str) -> tuple[int, str]:
    if chromosome in CHROMOSOMES:
        return CHROMOSOMES.index(chromosome), ""
    return len(CHROMOSOMES), chromosome


# ---- shared text -------------------------------------------------------------------------


def _cutoff_text(f: Finding) -> str:
    """ " (cutoff 80%, margin +12.0 points, borderline)", as in the Evidence section."""
    if f.margin is None or f.threshold is None:
        return ""
    margin = margin_text(f.margin, f.margin_units, signed=True)
    cutoff = display(margin_kind(f.margin_units), f.threshold)
    borderline = ", borderline" if f.borderline else ""
    return f" (cutoff {cutoff}, margin {margin}{borderline})"


def _fragile(f: Finding, bundle: EvidenceBundle | None = None) -> str | None:
    """The entry's ⚠ text. A region says what happens to it (no longer called, or splits)."""
    s = f.sensitivity
    if s.status != "changes" or not s.changed_at:
        return None
    outcomes = (
        changed_outcomes(f, sensitivity_rows(bundle).get(f.id, []))
        if bundle is not None and f.id.startswith("region:")
        else []
    )
    if outcomes:
        parts = [
            f"{_region_outcome(call, spans, 1, short=True)} at "
            + ", ".join(readable_point(p) for p in labels)
            for call, spans, labels in outcomes
        ]
        return "depends on assumptions: " + "; ".join(parts)
    points = ", ".join(readable_point(p) for p in s.changed_at)
    return f"depends on assumptions: changes at {points}"


def _pointer_detail(p: Pointer) -> str:
    source = f"evidence/{p.table}.csv"
    if p.keys:
        return f"{p.key_column} {', '.join(p.keys)} ({source})"
    if p.filter:
        return f"{source} ({p.filter})"
    return source


def _detail(f: Finding, extra: Sequence[str] = ()) -> list[str]:
    """Rule, evidence rows and file, sensitivity and the values tested, then the finding id."""
    lines = [f"rule: {f.rule}"] if f.rule else []
    lines += [_pointer_detail(p) for p in f.evidence]
    lines.append(f"sensitivity: {compact_sensitivity(f)}")
    if f.sensitivity.tested:
        tested = ", ".join(readable_point(p) for p in f.sensitivity.tested)
        lines.append(f"sensitivity values tested: {tested}")
    return [*lines, *extra, f"finding id: {f.id}"]


def _local_reason(f: Finding) -> str:
    """Why a finding has no result: the tool's own reason, without the sentence that stands in
    for it where the reason may not leave the machine."""
    reason = f.reason or "no reason recorded"
    return reason.partition("Local reason: ")[2] or reason


def _entry(
    f: Finding,
    *,
    title: str,
    location: str,
    evidence: str,
    detail: list[str],
    arm_scale: str | None = None,
    genes: list[GeneTrace] | None = None,
    bundle: EvidenceBundle | None = None,
) -> FindingEntry:
    if f.status != "ok":
        # A refusal: the reason is the evidence; no figure, no assumption marker, no rows.
        return FindingEntry(
            finding_id=f.id,
            title=title,
            location=location,
            figures=[],
            evidence=f"{f.status} — {_local_reason(f)}",
            status="",  # there is no result, so there is nothing to call validated
            detail=[],
            genes=[],
        )
    return FindingEntry(
        finding_id=f.id,
        title=title,
        location=location,
        figures=figures_for(f.id),
        evidence=evidence,
        status=status_text(f),
        fragile=_fragile(f, bundle),
        arm_scale=arm_scale,
        detail=detail,
        genes=genes or [],
    )


# ---- genome-wide -------------------------------------------------------------------------


def _coverage_note(f: Finding, bundle: EvidenceBundle, results: AnalysisResults) -> str:
    """How little a genome-wide value rests on, when its tool flagged it: the autosomal share
    the segments cover (for WGD and LOH, the segments with known alleles), or for the
    aneuploidy score how many arms were called."""
    tool = next((r for r in results.tool_results.values() if r.tool_name == f.tool), None)
    if tool is None:
        return ""
    if f.id == "aneuploidy_score" and "few_arms_called" in tool.qc_flags:
        arms = bundle.tables.get("arms", [])
        n = sum(1 for a in arms if a.get("call") != "not_called")
        return f"; only {n} of {len(arms)} arms could be called"
    if "low_genome_coverage" not in tool.qc_flags:
        return ""
    alleles = f.id in ("wgd", "loh_fraction")
    covered = sum(
        _int(s["end"]) - _int(s["start"]) + 1
        for s in bundle.tables.get("segments", [])
        if str(s["chromosome"]) in AUTOSOMES
        and (not alleles or _num(s.get("minor_cn")) is not None)
    )
    share = covered / autosomal_length(results.build)
    if f.id == "homdel_fraction" and share >= LOW_COVERAGE:
        return ""  # the flag is about known alleles, which this share does not use
    what = "segments with known alleles" if alleles else "segments"
    return f"; low coverage: {what} cover {display('fraction', share)} of the autosomal genome"


def _genome_entry(f: Finding, bundle: EvidenceBundle, results: AnalysisResults) -> FindingEntry:
    measured = compact_measured(f, bundle)
    call = (f.call or "").replace("_", " ")
    text = f.display or call
    if measured:
        text = f"{call} — {measured}" if call else measured
    return _entry(
        f,
        title=f.title,
        location=GENOME_LOCATION,
        evidence=text + _cutoff_text(f) + _coverage_note(f, bundle, results),
        detail=_detail(f),
        bundle=bundle,
    )


def _subclonal_entry(results: AnalysisResults) -> FindingEntry | None:
    ev = results.subclonal
    if ev is None:
        return None
    if ev.answer == "not_enough_data":
        reasons = "; ".join([*ev.reasons, *sd.cautions(ev)]) or "no reason recorded"
        return FindingEntry(
            finding_id=SUBCLONAL_ID,
            title=sd.SECTION_HEADING,
            location=GENOME_LOCATION,
            figures=[],
            evidence=f"not enough data — {reasons}",
            status="",  # nothing was answered, so there is nothing to call validated
            detail=[],
            genes=[],
        )
    evidence = f"{sd.ANSWER_PREFIX}{sd.ANSWER_WORDS[ev.answer]}"
    status = sd.badge(ev)
    if (cf := sd.clonal_fraction_text(ev)) is not None:
        # The fraction has its own status (S2 validated presence only): when it differs from
        # the presence status, the fraction carries it and the status names both.
        own = sd.clonal_fraction_badge(ev)
        evidence += f"; approximate clonal fraction {cf}"
        if own != status:
            evidence += f" ({short_label(own)})"
            dash = " " if is_old_label(status) else " - "
            status = f"presence{dash}{status}; clonal fraction{dash}{own}"
    evidence = "; ".join([evidence, *sd.cautions(ev)])
    return FindingEntry(
        finding_id=SUBCLONAL_ID,
        title=sd.SECTION_HEADING,
        location=GENOME_LOCATION,
        figures=figures_for(SUBCLONAL_ID),
        evidence=evidence,
        status=status,
        detail=[
            sd.heading(ev),
            *sd.clonal_fraction_notes(ev),
            sd.FOOTER,
            f"finding id: {SUBCLONAL_ID}",
        ],
        genes=[],
    )


def two_hit_entries(results: AnalysisResults) -> list[FindingEntry]:
    """The genes called "two hits" and "two hits, likely", one entry each; none when empty.

    For the analysis page only: the report names each changed gene in exactly one finding entry
    (`check_report_genes`), and shows these answers in its own two-hit section."""
    groups: list[td.GroupView] = td.block_view(results).get("groups", [])  # type: ignore[assignment]
    entries = []
    for g in groups:
        if (finding_id := _TWO_HIT_IDS.get(g["answer"])) is None:
            continue
        names = [x["gene"] for x in g["genes"]]
        more = len(names) - MAX_NAMED_GENES
        n_supported = sum(x["is_supported"] for x in g["genes"])
        labels = list(dict.fromkeys(x["status"] for x in g["genes"]))
        status = labels[0] if len(labels) == 1 else "labels differ by gene; see each one"
        if 0 < n_supported < len(names):
            status = f"{n_supported} of {len(names)} supported in different tumours"
        entries.append(
            FindingEntry(
                finding_id=finding_id,
                title=g["line"],
                location=GENOME_LOCATION,
                figures=[],
                evidence=", ".join(names[:MAX_NAMED_GENES])
                + (f" and {more} more" if more > 0 else ""),
                status=status,
                detail=[
                    f"genes: {', '.join(names)}",
                    *([td.NARROW_SHORT] if n_supported else []),
                    f"finding id: {finding_id}",
                ],
                genes=[],
            )
        )
    return entries


def _genome_group(bundle: EvidenceBundle, results: AnalysisResults) -> FindingGroup:
    by_id = {f.id: f for f in bundle.findings}
    ids = [i if i in by_id else _SKIPPED_IDS.get(i, i) for i in _GENOME_IDS]
    chosen = [by_id[i] for i in ids if i in by_id] + top_cin(bundle.findings)
    chosen += [by_id[i] for i in ("cin_signatures", "gene_cn") if i in by_id]  # not run
    entries = [_genome_entry(f, bundle, results) for f in chosen]
    if (sub := _subclonal_entry(results)) is not None:
        entries.append(sub)
    if (unchanged := by_id.get("genes_unchanged")) is not None:
        entries.append(_unchanged_entry(unchanged, bundle))
    return FindingGroup(key=GENOME_KEY, title=GENOME_TITLE, entries=entries)


def _unchanged_name(symbol: str, row: dict[str, Any] | None) -> str:
    """The symbol, with its share when the gene is partial (its segments differ in state)."""
    if row is None or str(row.get("partial")).lower() != "true":
        return symbol
    share = _row_share(row)
    return f"{symbol} (partial: {share})" if share else symbol


def _unchanged_entry(f: Finding, bundle: EvidenceBundle) -> FindingEntry:
    rows = {str(g["symbol"]): g for g in bundle.tables.get("genes", [])}
    names = [
        _unchanged_name(k, rows.get(k)) for p in f.evidence if p.table == "genes" for k in p.keys
    ]
    detail = [f"genes: {', '.join(names)}"] if names else []
    return FindingEntry(
        finding_id=f.id,
        title=f.title,
        location=GENOME_LOCATION,
        figures=[],
        evidence=f.display,
        status=status_text(f),
        detail=[*detail, *_detail(f)],
        genes=[],
    )


# ---- arms --------------------------------------------------------------------------------


def _arm_gene_rows(
    arm: dict[str, Any] | None, state: str, bundle: EvidenceBundle
) -> list[dict[str, Any]]:
    """Rows of the panel genes at `state` whose midpoint lies inside the arm's span."""
    if arm is None:
        return []
    return [
        g
        for g in bundle.tables.get("genes", [])
        if g["state"] == state and gene_arm(g, [arm]) == str(arm["arm"])
    ]


def _arm_genes(arm: dict[str, Any] | None, state: str, bundle: EvidenceBundle) -> list[str]:
    """Panel genes at `state` whose midpoint lies inside the arm's span."""
    return [str(g["symbol"]) for g in _arm_gene_rows(arm, state, bundle)]


def _gene_levels(rows: Sequence[dict[str, Any]], call: str) -> str:
    """The copy levels of an arm's genes at its call, from each gene's mean copy number (what a
    gain or loss call is made on): ", 2.00 copies" at one level; at several, every level but the
    commonest names its genes, furthest from the baseline first, at most 8 names:
    " (5 at 1.00: RB1, CYSLTR2, SETDB2, RNASEH2B, INTS6; 13 at 2.00)"."""
    levels: dict[str, list[str]] = {}
    for g in rows:
        cn = _num(g.get("copy_number"))
        if cn is not None:
            levels.setdefault(f"{cn:.2f}", []).append(str(g["symbol"]))
    if not levels:
        return ""
    if len(levels) == 1:
        return f", {next(iter(levels))} copies"
    order = sorted(levels, key=float, reverse=call == "gain")
    common = max(order, key=lambda lv: len(levels[lv]))
    room = MAX_NAMED_GENES
    parts = []
    for level in order:
        names = levels[level]
        part = f"{len(names)} at {level}"
        if level != common:
            shown = names[:room]
            room -= len(shown)
            if shown:
                more = len(names) - len(shown)
                part += f": {', '.join(shown)}" + (f" and {more} more" if more else "")
        parts.append(part)
    return f" ({'; '.join(parts)})"


def _arm_entry(f: Finding, bundle: EvidenceBundle) -> tuple[str, FindingEntry]:
    arm_name = f.id.removeprefix("arm:")
    row = finding_row(f, bundle, "arms")
    chromosome = str(row["chromosome"]) if row else arm_name[:-1]
    call = f.call or ""
    gene_rows = _arm_gene_rows(row, call, bundle)
    genes = [str(g["symbol"]) for g in gene_rows]
    evidence = (compact_measured(f, bundle) or f.display) + _cutoff_text(f)
    if genes:
        evidence += f"; {len(genes)} {_plural(len(genes), 'panel gene')} at {call}"
        evidence += _gene_levels(gene_rows, call)
    # Genes past the arm's call (amplified on a gained arm, deep-deleted on a lost one) are
    # named only in their region entry; the arm says how many and where to find them.
    region_state, word = _ARM_REGION_STATE.get(call, ("", ""))
    if region_state and (in_region := _arm_genes(row, region_state, bundle)):
        n = len(in_region)
        evidence += f"; {n} {_plural(n, 'panel gene')} {word}, named in the region entry"
    extra = [f"panel genes at {call}: {', '.join(genes)}"] if genes else []
    entry = _entry(
        f,
        title=f"{arm_name} {call}".strip(),
        location=f"{arm_name} (arm)",
        evidence=evidence,
        detail=_detail(f, extra),
        bundle=bundle,
    )
    return chromosome, entry


# ---- regions -----------------------------------------------------------------------------


def _segments_under(chromosome: str, start: int, end: int, bundle: EvidenceBundle) -> list[str]:
    """The segments on `chromosome` that overlap [start, end], in table order."""
    return [
        str(s["segment_id"])
        for s in bundle.tables.get("segments", [])
        if str(s["chromosome"]) == chromosome
        and _int(s["start"]) <= end
        and start <= _int(s["end"])
    ]


def _gene_traces(region: dict[str, Any], bundle: EvidenceBundle) -> list[GeneTrace]:
    rows = {str(g["symbol"]): g for g in bundle.tables.get("genes", [])}
    by_id = {f.id: f for f in bundle.findings}
    traces = []
    for symbol in _names(region.get("genes")):
        g = rows.get(symbol)
        if g is None or (cn := _num(g.get("copy_number"))) is None:
            continue
        chromosome, start, end = str(g["chromosome"]), _int(g["start"]), _int(g["end"])
        finding = by_id.get(f"gene:{symbol}")
        traces.append(
            GeneTrace(
                symbol=symbol,
                chromosome=chromosome,
                start=start,
                end=end,
                copy_number=cn,
                state=str(g["state"]),
                segment_ids=_segments_under(chromosome, start, end, bundle),
                min_cn=_num(g.get("min_cn")),
                cutoff=finding.threshold if finding is not None else None,
                partial=str(g.get("partial")).lower() == "true",
                state_share=_num(g.get("state_share")),
                other_cn=str(g.get("other_cn") or ""),
            )
        )
    return traces


def _named_gene(g: GeneTrace) -> str:
    """The symbol, with its share when only part of the gene is at the region's call."""
    share = g.share_text() if g.partial else None
    return f"{g.symbol} (partial: {share})" if share else g.symbol


def _gene_trace_text(genes: list[GeneTrace]) -> str:
    return "Genes: " + "; ".join(
        f"{g.symbol} {g.position_text()} {g.copy_text()} copies, cutoff {g.cutoff_text()}, "
        f"{g.call_text()} ({', '.join(g.segment_ids)})"
        for g in genes
    )


def _named_level(
    kind: str, genes: list[GeneTrace], bundle: EvidenceBundle
) -> tuple[str, str, str, bool] | None:
    """(copy-number text, cutoff, smallest margin, borderline) of the named genes in the
    region's own state, from their deciding (lowest overlapping) copy number; None if none."""
    rows = {str(g["symbol"]): g for g in bundle.tables.get("genes", [])}
    by_id = {f.id: f for f in bundle.findings}
    lows: list[float] = []
    margins: list[float] = []
    cutoffs: list[float] = []
    borderline = False
    for g in genes:
        if g.state != kind:
            continue
        row, finding = rows[g.symbol], by_id.get(f"gene:{g.symbol}")
        low, margin = _num(row.get("min_cn")), _num(row.get("margin"))
        if low is None or margin is None or finding is None or finding.threshold is None:
            continue
        lows.append(low)
        margins.append(margin)
        cutoffs.append(finding.threshold)
        borderline = borderline or str(row.get("borderline")).lower() == "true"
    if not lows:
        return None
    levels = sorted({display("copy_number", x) for x in lows}, key=float)
    level = levels[0] if len(levels) == 1 else f"{levels[0]}-{levels[-1]}"
    cutoff = display("copy_number", min(cutoffs) if kind == "amplification" else max(cutoffs))
    smallest = margin_text(min(margins), "copies", signed=True)
    return level, cutoff, smallest, borderline


def _arm_scale(
    region: dict[str, Any],
    level: tuple[str, str, str, bool] | None,
    genes: Sequence[GeneTrace],
    elsewhere: int,
    bundle: EvidenceBundle,
) -> str | None:
    """The arm-scale flag for an amplification region covering most of an arm: each such arm
    with its own copy level. A region that also holds segments at least PEAK_MARGIN copies above
    their arm's level (the rule of the "Contains higher segments" line) names them and their
    genes; only a region without any is "not a focal amplification". `elsewhere` counts genes the
    region overlaps that another entry names."""
    chromosome = str(region["chromosome"])
    start, end = _int(region["start"]), _int(region["end"])
    ids = set(_names(region.get("segment_ids")))
    segments = [
        (str(s["segment_id"]), _int(s["start"]), _int(s["end"]), cn)
        for s in bundle.tables.get("segments", [])
        if str(s["segment_id"]) in ids and (cn := _num(s.get("total_cn"))) is not None
    ]
    # (arm, share covered, first base, last base, copy level) of each arm the region covers
    covered: list[tuple[str, float, int, int, float]] = []
    for arm in bundle.tables.get("arms", []):
        lo, hi = _int(arm["start"]), _int(arm["end"])
        share = (min(end, hi) - max(start, lo) + 1) / (hi - lo + 1)
        if str(arm["chromosome"]) != chromosome or share < ARM_SCALE_SHARE:
            continue
        on_arm = [
            (cn, float(min(e, hi) - max(s, lo) + 1))
            for _, s, e, cn in segments
            if s <= hi and lo <= e
        ]
        if on_arm:
            covered.append((str(arm["arm"]), min(share, 1.0), lo, hi, _weighted_median(on_arm)))
    if not covered:
        return None
    spans = " and ".join(f"{display('fraction', share)} of {arm}" for arm, share, *_ in covered)
    copies = " and ".join(dict.fromkeys(display("copy_number", x[4]) for x in covered))
    cutoff = f" (cutoff {level[1]})" if level is not None else ""
    what = "an arm-level gain" if len(covered) == 1 else "arm-level gains"
    text = f"spans {spans}: {what} to {copies} copies at this ploidy{cutoff}"

    def level_at(s: int, e: int) -> float:
        """The copy level of the covered arm the segment lies on (most of it), else the lowest."""
        overlap, base = max((min(e, hi) - max(s, lo) + 1, cn) for _, _, lo, hi, cn in covered)
        return base if overlap > 0 else min(x[4] for x in covered)

    higher = {i: cn for i, s, e, cn in segments if cn >= level_at(s, e) + PEAK_MARGIN}
    if not higher:
        return f"{text}, not a focal amplification"
    inside = [
        g.symbol + ("" if set(g.segment_ids) <= set(higher) else " (partly)")
        for g in sorted(genes, key=lambda g: (g.start, g.end))
        if set(g.segment_ids) & set(higher)
    ]
    n = len(higher)
    text += f", with {n} higher {_plural(n, 'segment')} inside it, {'at' if n == 1 else 'up to'} "
    text += f"{display('copy_number', max(higher.values()))} copies"
    if not inside:
        if elsewhere:  # one of those genes may reach in, so do not say there is none
            return text
        return f"{text} (no panel gene in {_plural(n, 'it', 'them')})"
    more = len(inside) - MAX_NAMED_GENES
    return f"{text}: {', '.join(inside[:MAX_NAMED_GENES])}" + (
        f" and {more} more (all in Detail)" if more > 0 else ""
    )


def _region_entry(f: Finding, bundle: EvidenceBundle) -> tuple[str, FindingEntry]:
    region = finding_row(f, bundle, "regions")
    kind = f.call or (str(region["type"]) if region else "")
    if region is None:
        rest = f.id.removeprefix("region:")
        chromosome = rest.rsplit("-", 2)[1] if rest.count("-") >= 2 else rest
        return chromosome, _entry(
            f,
            title=region_title(kind, chromosome),
            location=f"chr{chromosome}",
            evidence=f.display,
            detail=_detail(f),
            bundle=bundle,
        )
    chromosome = str(region["chromosome"])
    title = region_title(kind, chromosome, str(region.get("arms") or ""))
    location = (
        f"chr{chromosome}:{display('coordinate', _int(region['start']))}-"
        f"{display('coordinate', _int(region['end']))}"
    )
    # A changed gene is named in one entry only, the one its shown_in names: a gene the region
    # overlaps but whose home is elsewhere (a gain partly inside an amplified region) is
    # counted here, not named.
    shown_in = {
        str(g["symbol"]): str(g.get("shown_in") or "") for g in bundle.tables.get("genes", [])
    }
    traces = _gene_traces(region, bundle)
    genes = [g for g in traces if not (homes := _names(shown_in.get(g.symbol))) or f.id in homes]
    elsewhere = len(traces) - len(genes)
    level = _named_level(kind, genes, bundle)
    peak = "peak" if kind == "amplification" else "lowest"
    evidence = f"{peak} copy number {f.display}"
    evidence += _copy_level(region, bundle)
    evidence += _opposite_arm(kind, region, bundle)
    if level is not None:
        copies, cutoff, margin, borderline = level
        smallest = "margin" if "-" not in copies else "smallest margin"
        evidence += (
            f"; named genes' lowest copy number {copies} (cutoff {cutoff}, {smallest} {margin}"
            f"{', borderline' if borderline else ''})"
        )
    genes = sorted(genes, key=lambda g: (g.start, g.end))
    # Only genes at the region's own call are named; others it overlaps are listed apart.
    named = [g for g in genes if g.state == kind]
    others = [g for g in genes if g.state != kind]
    if not genes and not elsewhere:
        evidence += "; no panel genes"
    elif named:
        evidence += "; genes " + ", ".join(_named_gene(g) for g in named)
    else:
        evidence += f"; no panel gene {_REGION_GENE_WORDS.get(kind, call_word(kind))}"
    if others:
        lo, hi = _int(region["start"]), _int(region["end"])
        evidence += "; also overlaps: " + ", ".join(
            f"{g.symbol} ({call_word(g.state)}"
            + (", partly covered by the region" if g.start < lo or g.end > hi else "")
            + ")"
            for g in others
        )
    if elsewhere:
        evidence += (
            f"; also overlaps {elsewhere} changed {_plural(elsewhere, 'gene')} named in "
            f"another entry"
        )
    arm_scale = (
        _arm_scale(region, level, genes, elsewhere, bundle) if kind == "amplification" else None
    )
    entry = _entry(
        f,
        title=title,
        location=location,
        evidence=evidence,
        detail=([_gene_trace_text(genes)] if genes else []) + _detail(f),
        arm_scale=arm_scale,
        genes=genes,
        bundle=bundle,
    )
    entry.peaks = _peaks_text(region, bundle) if f.status == "ok" else None
    return chromosome, entry


def region_title(kind: str, chromosome: str, arms: str = "") -> str:
    """ "chr6 (6p) amplified region": the location is in the title, so link labels tell regions
    apart; two or more arms read as a span, "(8p, en dash, 8q)"."""
    names = _names(arms)
    where = ""
    if len(names) == 1:
        where = f" ({names[0]})"
    elif names:
        where = f" ({names[0]}{EN_DASH}{names[-1]})"
    return f"chr{chromosome}{where} {_REGION_TITLES.get(kind, 'region')}"


def _ploidy(bundle: EvidenceBundle) -> float | None:
    return next((_num(f.value) for f in bundle.findings if f.id == "ploidy"), None)


def _copy_level(region: dict[str, Any], bundle: EvidenceBundle) -> str:
    """ "; 4.00 copies (+2.10 above ploidy 1.90); major 3, minor 1" from the region's base copy
    number and the longest segment at it."""
    base = _num(region.get("base_cn"))
    if base is None:
        return ""
    text = f"; {base:.2f} copies"
    ploidy = _ploidy(bundle)
    if ploidy is not None:
        diff = base - ploidy
        side = "above" if diff >= 0 else "below"
        text += f" ({abs(diff):{'+' if diff >= 0 else ''}.2f} {side} ploidy {ploidy:.2f})"
    ids = set(_names(region.get("segment_ids")))
    at_base = [
        s
        for s in bundle.tables.get("segments", [])
        if str(s["segment_id"]) in ids
        and (cn := _num(s.get("total_cn"))) is not None
        and f"{cn:.2f}" == f"{base:.2f}"
    ]
    if at_base:
        longest = max(at_base, key=lambda s: _num(s.get("length_bp")) or 0.0)
        major, minor = _num(longest.get("major_cn")), _num(longest.get("minor_cn"))
        if major is not None and minor is not None:
            text += f"; major {major:g}, minor {minor:g}"
    return text


def _opposite_arm(kind: str, region: dict[str, Any], bundle: EvidenceBundle) -> str:
    """ "; on 6q, which is called loss" when the region's arm is not called the same way, with
    " (borderline)" when the arm is borderline."""
    same = {"amplification": "gain", "deep_deletion": "loss"}.get(kind)
    if same is None:
        return ""
    parts = []
    for arm, call in zip(_names(region.get("arms")), _names(region.get("arm_calls")), strict=False):
        if not call or call == same:
            continue
        if call == "not_called":
            row = _arm_row_of(arm, bundle)
            covered = _low_coverage(row)
            if covered is not None:
                why = f" (only {display('fraction', covered)} covered)"
            elif (share := _uncalled_share(row)) is not None:
                why = f" ({share}, between cutoffs)"
            else:
                why = ""
            text = f"on {arm}, which is not called{why}"
        else:
            text = f"on {arm}, which is called {call_word(call)}"
        parts.append(text + (" (borderline)" if _arm_borderline(arm, bundle) else ""))
    return "".join(f"; {p}" for p in parts)


def _mb(start: int, end: int) -> str:
    return f"{start / 1e6:.2f}{EN_DASH}{end / 1e6:.2f} Mb"


def _peaks_text(region: dict[str, Any], bundle: EvidenceBundle) -> str | None:
    peaks = [p.partition(":") for p in _names(region.get("peaks"))]
    base = _num(region.get("base_cn"))
    if not peaks or base is None:
        return None
    segments = {str(s["segment_id"]): s for s in bundle.tables.get("segments", [])}
    items = []
    for i, (seg_id, _, cn) in enumerate(peaks):
        seg = segments.get(seg_id)
        if seg is None:
            continue
        where = _mb(_int(seg["start"]), _int(seg["end"]))
        if i == 0:
            items.append(f"{float(cn):.2f} copies at chr{seg['chromosome']}:{where} ({seg_id})")
        else:
            items.append(f"{float(cn):.2f} at {where} ({seg_id})")
    if not items:
        return None
    return f"Contains higher segments: {', '.join(items)}, on a {base:.2f}-copy base."


# ---- other changed genes -----------------------------------------------------------------

MAX_NAMED_GENES = 8


def _partial_share(
    share: float | None, low: float | None, other_cn: str, sep: str = "; "
) -> str | None:
    """ "90% of the gene at 0.00; the rest at 1.00" (the one wording of a partial gene's share),
    or None when the share is not known. `sep` joins the two halves."""
    if share is None or share >= 1 or not other_cn or low is None:
        return None
    rest = " and ".join(f"{float(x):.2f}" for x in _names(other_cn))
    return f"{_share_text(share)} of the gene at {low:.2f}{sep}the rest at {rest}"


def _share_text(share: float) -> str:
    """A partial gene's share as a whole percent, but never "0%" or "100%" for a share that is
    neither (spec 5.2): "<0.01%", "<1%", ">99%" or ">99.99%"."""
    shown = display("fraction", share)
    if shown == "0%" and share > 0:
        return "<0.01%" if share < 0.0001 else "<1%"
    if shown == "100%" and share < 1:
        return ">99.99%" if share > 0.9999 else ">99%"
    return shown


def _row_low(g: dict[str, Any]) -> float | None:
    """A gene row's lowest overlapping copy number, else its mean."""
    cn = _num(g.get("min_cn"))
    return cn if cn is not None else _num(g.get("copy_number"))


def _row_share(g: dict[str, Any]) -> str | None:
    return _partial_share(_num(g.get("state_share")), _row_low(g), str(g.get("other_cn") or ""))


def _gene_words(g: dict[str, Any]) -> str:
    cn = _row_low(g)
    state = call_word(str(g["state"]))
    if (share := _row_share(g)) is not None:
        return f"{g['symbol']} {state} (partial: {share})"
    level = "" if cn is None else f" {cn:.2f}"
    return f"{g['symbol']} {state}{level}"


def _arm_borderline(arm: str, bundle: EvidenceBundle) -> bool:
    """Whether arms.csv marks the arm borderline (within arm.borderline of its cutoff)."""
    row = next((a for a in bundle.tables.get("arms", []) if str(a["arm"]) == arm), None)
    return row is not None and str(row.get("borderline")).lower() == "true"


def _arm_phrase(arm: str, call: str, state: str, bundle: EvidenceBundle) -> str:
    if not arm:
        return "outside arms"
    borderline = ", borderline" if _arm_borderline(arm, bundle) else ""
    if call in ("gain", "loss"):
        return f"{arm} (called {call}{borderline})"
    row = _arm_row_of(arm, bundle)
    if call == "neutral":
        column = "gained_fraction" if state in ("gain", "amplification") else "lost_fraction"
        word = "gained" if column == "gained_fraction" else "lost"
        share = _num(row.get(column)) if row else None
        detail = f": {display('fraction', share)} {word}" if share is not None else ""
        return f"{arm} (arm called neutral{detail}{borderline})"
    covered = _low_coverage(row)
    if covered is not None:
        return f"{arm} (arm not called: only {display('fraction', covered)} covered{borderline})"
    larger = _uncalled_share(row)
    detail = f": {larger}" if larger is not None else ""
    return f"{arm} (arm not called{detail}, between cutoffs{borderline})"


def _uncalled_share(row: dict[str, Any] | None) -> str | None:
    """ "55% gained": the larger of an arm's gained and lost shares, the one its margin uses and
    so the reason it is not called, whatever the genes named beside it did."""
    if row is None:
        return None
    shares = [
        (share, word)
        for column, word in (("gained_fraction", "gained"), ("lost_fraction", "lost"))
        if (share := _num(row.get(column))) is not None
    ]
    if not shares:
        return None
    share, word = max(shares, key=lambda x: x[0])
    return f"{display('fraction', share)} {word}"


def _arm_row_of(arm: str, bundle: EvidenceBundle) -> dict[str, Any] | None:
    return next((a for a in bundle.tables.get("arms", []) if str(a["arm"]) == arm), None)


def _low_coverage(row: dict[str, Any] | None) -> float | None:
    """The covered share of an arm left uncalled for low coverage (the tool gives such an arm no
    margin), else None."""
    if row is None or "margin" not in row or _num(row["margin"]) is not None:
        return None
    return _num(row.get("covered_fraction"))


def _other_genes_entry(f: Finding, bundle: EvidenceBundle) -> tuple[str, FindingEntry]:
    chromosome = f.id.removeprefix("genes_other:")
    rows = {str(g["symbol"]): g for g in bundle.tables.get("genes", [])}
    by_id = {x.id: x for x in bundle.findings}
    symbols = [k for p in f.evidence if p.table == "genes" for k in p.keys]
    genes = [rows[s] for s in symbols if s in rows]
    missing = [s for s in dict.fromkeys(symbols) if s not in rows]
    clauses: dict[tuple[str, str, str], list[dict[str, Any]]] = {}
    for g in genes:
        key = (str(g.get("arm") or ""), str(g.get("arm_call") or ""), "")
        clauses.setdefault(key, []).append(g)

    def gene_status(g: dict[str, Any]) -> str:
        gf = by_id.get(f"gene:{g['symbol']}")
        return status_text(gf) if gf is not None else status_text(f)

    statuses = {gene_status(g) for g in genes}
    mixed = len(statuses) > 1
    named = 0
    parts: list[str] = []
    full: list[str] = []
    for (arm, call, _), members in sorted(clauses.items(), key=lambda kv: _arm_key(kv[0][0])):
        phrase = _arm_phrase(arm, call, str(members[0]["state"]), bundle)
        words = [_gene_words(g) for g in members]
        label = phrase
        status = f" [{'; '.join(sorted({gene_status(g) for g in members}))}]" if mixed else ""
        full.append(f"{label}: {', '.join(words)}{status}")
        room = max(MAX_NAMED_GENES - named, 0)
        shown = words[:room]
        named += len(shown)
        if shown:
            parts.append(f"{label}: {', '.join(shown)}{status}")
    if missing:  # evidence names a gene the table has no row for: still shown, bare
        bare = ", ".join(missing)
        full.append(f"no table row: {bare}")
        if named < MAX_NAMED_GENES:
            parts.append(f"no table row: {bare}")
            named += len(missing)
    hidden = len(genes) + len(missing) - named
    evidence = "; ".join(parts)
    if hidden:
        evidence += f" and {hidden} more (all in Detail)"
    status = next(iter(statuses)) if genes and not mixed else status_text(f)
    entry = FindingEntry(
        finding_id=f.id,
        title=f.title,
        location=f"chr{chromosome}",
        figures=[],
        evidence=evidence or f.display,
        status=status,
        detail=[*(f"{c}" for c in full), *_detail(f)],
        genes=[],
    )
    return chromosome, entry


# ---- the view ----------------------------------------------------------------------------


def build_findings(bundle: EvidenceBundle, results: AnalysisResults) -> FindingsView:
    """Genome-wide entries first, then one group per chromosome (gained or lost arms, then
    regions), in natural order; chromosomes with nothing called are listed, not grouped."""
    arms: dict[str, list[FindingEntry]] = {}
    regions: dict[str, list[FindingEntry]] = {}
    others: dict[str, list[FindingEntry]] = {}
    for f in bundle.findings:
        if f.id.startswith("arm:") and f.status == "ok" and f.call in ("gain", "loss"):
            chromosome, entry = _arm_entry(f, bundle)
            arms.setdefault(chromosome, []).append(entry)
        elif f.id.startswith("region:"):
            chromosome, entry = _region_entry(f, bundle)
            regions.setdefault(chromosome, []).append(entry)
        elif f.id.startswith("genes_other:"):
            chromosome, entry = _other_genes_entry(f, bundle)
            others.setdefault(chromosome, []).append(entry)
    called = sorted(set(arms) | set(regions) | set(others), key=_chromosome_order)
    groups = [_genome_group(bundle, results)] + [
        FindingGroup(
            key=c,
            title=f"Chromosome {c}",
            entries=[*arms.get(c, []), *regions.get(c, []), *others.get(c, [])],
        )
        for c in called
    ]
    measured = {str(s["chromosome"]) for s in bundle.tables.get("segments", [])}
    quiet = [c for c in AUTOSOMES if c in measured and c not in called]
    return FindingsView(
        groups=groups,
        quiet_chromosomes=quiet,
        quiet_lines=_quiet_lines(quiet, measured, called, bundle),
    )


def _quiet_lines(
    quiet: Sequence[str], measured: set[str], called: Sequence[str], bundle: EvidenceBundle
) -> list[str]:
    """What the report says about the chromosomes without an entry. Only an autosome with
    segments can be quiet; its uncalled arms are named; a chromosome no segment covers has no
    data; X and Y get no arm calls and no gene gain or loss calls, so they are never quiet."""
    arms = bundle.tables.get("arms", [])
    lines = []
    if quiet:
        tested = (
            "No arm, region or named gene called on"
            if arms
            else "No region or named gene called (arm calls were not made) on"
        )
        lines.append(f"{tested}: {', '.join(quiet)}")
    uncalled = []
    for arm in arms:
        if str(arm["chromosome"]) not in quiet or arm.get("call") != "not_called":
            continue
        if (covered := _low_coverage(arm)) is not None:
            why = f" (only {display('fraction', covered)} covered)"
        else:
            share = _uncalled_share(arm)
            why = f" ({share}, between cutoffs)" if share is not None else ""
        uncalled.append((str(arm["arm"]), why))
    if uncalled:
        named = "; ".join(f"{a}{why}" for a, why in sorted(uncalled, key=lambda x: _arm_key(x[0])))
        lines.append(f"Arms not called on these chromosomes: {named}")
    if missing := [c for c in (*AUTOSOMES, "X") if c not in measured]:
        lines.append(f"No data (no segment covers them): {', '.join(missing)}")
    lines += [
        f"{c}: no amplified or deep-deleted region or gene; arm calls and gene gain or loss "
        "calls are not made there"
        for c in ("X", "Y")
        if c in measured and c not in called
    ]
    return lines


# ---- calls that depend on assumptions ----------------------------------------------------

TIMES = "×"  # noqa: RUF001
NO_ASSUMPTIONS = "No call changed under the sensitivity checks."
EPS_TEST = 0.0001
_PLOIDY_LABEL = re.compile(r"ploidy ([+-]\d+\.\d+) \((\d+\.\d+)\)")
_SPLIT_CALL = re.compile(r"split into (\d+) regions")
# What a call becomes, as the complement of "becomes"/"become": (one, many).
_BECOMES = {
    "gain": ("a gain", "gains"),
    "loss": ("a loss", "losses"),
    "amplification": ("amplified", "amplified"),
    "deep_deletion": ("deep-deleted", "deep-deleted"),
}
# A counted call as a noun: (one, many), e.g. "336 neutral calls", "1 loss".
_CALL_NOUNS = {
    "gain": ("gain", "gains"),
    "loss": ("loss", "losses"),
    "neutral": ("neutral call", "neutral calls"),
    "not_called": ("uncalled gene", "uncalled genes"),
    "amplification": ("amplified gene", "amplified genes"),
    "deep_deletion": ("deep-deleted gene", "deep-deleted genes"),
}


class AssumptionLine(BaseModel):
    text: str
    finding_ids: list[str]


# Outcome of one finding at the points it changes at: (new call, split spans, labels).
Outcome = tuple[str, str, list[str]]


def sensitivity_rows(bundle: EvidenceBundle) -> dict[str, list[dict[str, Any]]]:
    """The bundle's sensitivity rows by finding id."""
    out: dict[str, list[dict[str, Any]]] = {}
    for row in bundle.tables.get("sensitivity", []):
        out.setdefault(str(row["finding_id"]), []).append(row)
    return out


def _row_at(row: dict[str, Any], label: str) -> bool:
    """Whether a sensitivity row was tested at the grid point `label`."""
    value = _num(row.get("tested_value"))
    if value is None:
        return False
    parameter = str(row.get("parameter"))
    if parameter == "ploidy":
        m = _PLOIDY_LABEL.fullmatch(label)
        return m is not None and f"{value:.4f}" == m.group(2)
    try:
        return label == f"{parameter} {param_text(parameter, value)}"
    except KeyError:
        return False


def changed_outcomes(f: Finding, rows: Sequence[dict[str, Any]]) -> list[Outcome]:
    """What `f` becomes at each point it changes at, merged by outcome in first-seen order;
    [] when a point has no row or its row shows no new call (old bundles, edited tests)."""
    found: dict[tuple[str, str], list[str]] = {}
    for label in f.sensitivity.changed_at:
        row = next((r for r in rows if _row_at(r, label)), None)
        call = "" if row is None or row.get("call") in (None, "") else str(row["call"])
        if row is None or call == (f.call or "") or str(row.get("holds")).lower() == "true":
            return []
        spans = ""
        if _SPLIT_CALL.fullmatch(call):
            note = str(row.get("note") or "")
            spans = note.partition(": ")[2].split("; genes ")[0]
        found.setdefault((call, spans), []).append(label)
    return [(call, spans, labels) for (call, spans), labels in found.items()]


def _becomes(call: str, n: int) -> str:
    """ "becomes a loss", "become neutral", "is no longer called" ..."""
    if call in ("", "not_called"):
        return f"{_plural(n, 'is', 'are')} no longer called"
    one, many = _BECOMES.get(call, (call_word(call), call_word(call)))
    return f"{_plural(n, 'becomes', 'become')} {one if n == 1 else many}"


def _becomes_any(calls: Sequence[str], n: int) -> str:
    if len(calls) == 1:
        return _becomes(calls[0], n)
    words = [_BECOMES.get(c, (call_word(c), call_word(c)))[0 if n == 1 else 1] for c in calls]
    return f"{_plural(n, 'becomes', 'become')} {_join(words, 'or')}"


def _region_outcome(call: str, spans: str, n: int, *, short: bool = False) -> str:
    """ "is no longer called", "splits into 2 smaller regions (chr6:...)"; short drops the verb
    of a lost region and the spans, for the entry's ⚠ line."""
    m = _SPLIT_CALL.fullmatch(call)
    if m is not None:
        where = f" ({spans})" if spans and not short else ""
        return f"{_plural(n, 'splits', 'split')} into {m.group(1)} smaller regions{where}"
    if call == "":
        return "no longer called" if short else f"{_plural(n, 'is', 'are')} no longer called"
    return _becomes(call, n)


def _join(items: Sequence[str], last: str = "and") -> str:
    if len(items) <= 2:
        return f" {last} ".join(items)
    return f"{', '.join(items[:-1])} {last} {items[-1]}"


def _conditions(
    changed_at: Sequence[str],
    estimate: float | None = None,
    flip: FlipPoint | None = None,
    supplied: bool = False,
    call: str | None = None,
) -> str:
    """The sensitivity points a call changes at: the ploidy shifts in words, then the others as
    readable points. A shift on a side whose flip point gives this outcome (`call`; None = the
    only outcome) is worded as the cutoff: "just above ploidy 2.00"; the other shifts keep the
    tested grid values in a bracket."""
    shifts: list[tuple[float, float]] = []
    others: list[str] = []
    for label in changed_at:
        m = _PLOIDY_LABEL.fullmatch(label)
        if m:
            shifts.append((float(m.group(1)), float(m.group(2))))
        else:
            others.append(label)
    shifts.sort(key=lambda s: abs(s[0]))
    owner = "your ploidy" if supplied else "Onca's ploidy estimate"
    estimate_word = "your ploidy" if supplied else "Onca's estimate"
    moves: list[str] = []
    grid: list[tuple[float, float]] = []
    for sign in (1, -1):
        side = [x for x in shifts if x[0] * sign > 0]
        if not side:
            continue
        point = call_there = None
        if flip is not None:
            point, call_there = (
                (flip.above, flip.above_call) if sign > 0 else (flip.below, flip.below_call)
            )
        if point is not None and (call is None or call == (call_there or "")):
            moves.append(flip_words(point, sign, "ploidy "))
        else:
            grid += side
    parts: list[str] = []
    if moves:
        parts.append(f"if {owner} is {' or '.join(moves)}")
    if grid:
        grid.sort(key=lambda x: abs(x[0]))
        words = []
        for word, sign in (("raised", 1), ("lowered", -1)):
            amounts = [f"{abs(d):.2f}" for d, _ in grid if d * sign > 0]
            if amounts:
                words.append(f"{word} by {' or '.join(amounts)}")
        values = _join([f"{v:.4f}" for _, v in grid])
        shown = f"{estimate if estimate is not None else grid[0][1] - grid[0][0]:.4f}"
        inner = f"tested at {values}; {estimate_word} {shown}"
        if estimate is not None:
            moved = next((v for _, v in grid if round(v) != round(estimate)), None)
            if moved is not None:
                inner += (
                    f"; the baseline copy number changes from {round(estimate)} to "
                    f"{round(moved)} at these values"
                )
        parts.append(f"if ploidy is {' or '.join(words)} ({inner})")
    if others:
        parts.append(f"at {', '.join(readable_point(o) for o in others)}")
    return " or ".join(parts)


def _on_grid(x: float) -> bool:
    """Whether `x` is a two-decimal value (2.50), not one tested just past it (2.5001)."""
    return abs(x - round(x, 2)) < 1e-8


def flip_words(point: float, sign: int, prefix: str = "") -> str:
    """How a flip point reads, from whether the flip value is itself a point where the call has
    changed: "at ploidy 2.50 or below" when it is (the call is already different at 2.50), "just
    below ploidy 1.50" when it was tested just past the cutoff (1.4999). `sign` is +1 for a flip
    above the estimate, -1 below; `prefix` is "ploidy " or ""."""
    side = "above" if sign > 0 else "below"
    edge = point - sign * EPS_TEST
    if not _on_grid(point) and _on_grid(edge):
        return f"just {side} {prefix}{edge:.2f}"
    if _on_grid(point):
        return f"at {prefix}{point:.2f} or {side}"
    # Rounded away from the estimate: every value the words name lies past the flip point.
    steps = point / EPS_TEST
    outward = math.ceil(steps - 1e-6) if sign > 0 else math.floor(steps + 1e-6)
    shown = f"{outward * EPS_TEST:.4f}".rstrip("0")
    return f"at {prefix}{shown} or {side}"


def _ploidy_supplied(bundle: EvidenceBundle) -> bool:
    f = next((x for x in bundle.findings if x.id == "ploidy"), None)
    return f is not None and f.validation.input == "supplied"


def _ploidy_estimate(bundle: EvidenceBundle) -> float | None:
    """Onca's ploidy estimate: the bundle's ploidy finding value."""
    f = next((x for x in bundle.findings if x.id == "ploidy"), None)
    v = f.value if f is not None else None
    return float(v) if isinstance(v, int | float) and not isinstance(v, bool) else None


def _arm_of(chromosome: str, position: float, bundle: EvidenceBundle) -> str:
    for arm in bundle.tables.get("arms", []):
        if str(arm["chromosome"]) == chromosome and _int(arm["start"]) <= position <= _int(
            arm["end"]
        ):
            return str(arm["arm"])
    return chromosome


def _region_facts(f: Finding, bundle: EvidenceBundle) -> tuple[str, str, list[GeneTrace]]:
    """(kind, chromosome, gene traces) of a region finding."""
    region = finding_row(f, bundle, "regions")
    if region is None:
        rest = f.id.removeprefix("region:")
        kind, _, tail = rest.partition("-")
        return f.call or kind, tail.rsplit("-", 1)[0] if "-" in tail else tail, []
    return f.call or str(region["type"]), str(region["chromosome"]), _gene_traces(region, bundle)


def _listed(f: Finding) -> bool:
    if f.sensitivity.status == "not_informative":
        return False
    return f.status == "ok" and (bool(f.sensitivity.changed_at) or f.borderline is True)


def _new_calls(outcomes: Sequence[Outcome]) -> tuple[str, ...]:
    return tuple(dict.fromkeys(call for call, _, _ in outcomes))


def _folded_genes_text(
    genes: Sequence[tuple[GeneTrace, Finding]],
    rows: dict[str, list[dict[str, Any]]],
    bundle: EvidenceBundle,
) -> str:
    """ "the 21 amplified genes on 6p become gains": the region's genes that change with it,
    by arm, old call and new call."""
    counts: dict[tuple[str, str, tuple[str, ...]], int] = {}
    for g, f in genes:
        arm = _arm_of(g.chromosome, (g.start + g.end) / 2, bundle)
        new = _new_calls(changed_outcomes(f, rows.get(f.id, [])))
        key = (arm, f.call or g.state, new)
        counts[key] = counts.get(key, 0) + 1
    parts = []
    for (arm, old, new), k in counts.items():
        what = f"the {k} {call_word(old)} {_plural(k, 'gene')} on {arm}"
        verb = _becomes_any(new, k) if new else _plural(k, "changes", "change")
        parts.append(f"{what} {verb}")
    return _join(parts)


def _region_line(
    kind: str,
    group: list[tuple[Finding, str, list[GeneTrace]]],
    outcomes: list[Outcome],
    bundle: EvidenceBundle,
    folded: dict[str, Finding],
    rows: dict[str, list[dict[str, Any]]],
    supplied: bool = False,
) -> AssumptionLine:
    noun = "amplification" if kind == "amplification" else "deep-deletion"
    counts: dict[str, int] = {}
    for _, chromosome, _ in group:
        counts[chromosome] = counts.get(chromosome, 0) + 1
    where = ", ".join(f"chr{c}" if n == 1 else f"chr{c} {TIMES}{n}" for c, n in counts.items())
    n = len(group)
    ids = [f.id for f, _, _ in group]
    genes: list[tuple[GeneTrace, Finding]] = []
    for _, _, traces in group:
        for g in traces:
            gid = f"gene:{g.symbol}"
            if gid in folded and gid not in ids:
                ids.append(gid)
                genes.append((g, folded[gid]))
    estimate = _ploidy_estimate(bundle)
    flip = group[0][0].flip_point
    text = f"{n} {noun} {_plural(n, 'region')} ({where}) "
    if outcomes:
        text += " or ".join(
            f"{_region_outcome(call, spans, n)} "
            f"{_conditions(labels, estimate, flip, supplied, call)}"
            for call, spans, labels in outcomes
        )
    else:  # no row says what happens: name the change only
        cond = _conditions(group[0][0].sensitivity.changed_at, estimate, flip, supplied)
        text += f"{_plural(n, 'changes', 'change')} {cond}"
    if genes:
        text += f"; {_folded_genes_text(genes, rows, bundle)} there"
    return AssumptionLine(text=text, finding_ids=ids)


def _arm_key(name: str) -> tuple[int, str]:
    m = re.match(r"(\d+|[XY])(.*)", name)
    if m is None:
        return (99, name)
    chrom = int(m.group(1)) if m.group(1).isdigit() else 23
    return (chrom, m.group(2))


def _one_call_line(
    f: Finding,
    name: str,
    outcomes: list[Outcome],
    estimate: float | None,
    supplied: bool = False,
) -> AssumptionLine:
    """ "17p (not called) becomes a loss at arm altered-fraction cutoff 75%", with one clause
    per outcome when the call changes differently at different points."""
    old = call_word(f.call or "") + (", borderline" if f.borderline else "")
    text = f"{name} ({old}) " + " or ".join(
        f"{_becomes(call, 1)} {_conditions(labels, estimate, f.flip_point, supplied, call)}"
        for call, _, labels in outcomes
    )
    return AssumptionLine(text=text, finding_ids=[f.id])


def _arm_lines(
    fs: list[Finding],
    cond: tuple[str, ...],
    rows: dict[str, list[dict[str, Any]]],
    estimate: float | None,
    supplied: bool = False,
) -> list[AssumptionLine]:
    """Arm calls that change at the same points: one line naming each arm's old and new call;
    an arm that changes differently at different points gets its own line."""
    simple: list[tuple[Finding, str]] = []
    mixed: list[tuple[Finding, list[Outcome]]] = []
    unknown: list[Finding] = []
    for f in fs:
        outcomes = changed_outcomes(f, rows.get(f.id, []))
        if not outcomes:
            unknown.append(f)
        elif len(outcomes) == 1:
            simple.append((f, outcomes[0][0]))
        else:
            mixed.append((f, outcomes))
    lines: list[AssumptionLine] = []
    if len(simple) == 1:
        f, call = simple[0]
        lines.append(
            _one_call_line(
                f, f.id.removeprefix("arm:"), [(call, "", list(cond))], estimate, supplied
            )
        )
    elif simple:
        by_change: dict[tuple[str, str], list[str]] = {}
        for f, call in simple:
            by_change.setdefault((f.call or "", call), []).append(f.id.removeprefix("arm:"))
        clauses = []
        for (old, new), names in by_change.items():
            names.sort(key=_arm_key)
            clauses.append(f"{', '.join(names)} ({call_word(old)}) {_becomes(new, len(names))}")
        n = len(simple)
        when = _conditions(cond, estimate, fs[0].flip_point, supplied)
        text = f"{n} arm calls change {when}: {'; '.join(clauses)}"
        lines.append(AssumptionLine(text=text, finding_ids=[f.id for f, _ in simple]))
    for f, outcomes in mixed:
        lines.append(_one_call_line(f, f.id.removeprefix("arm:"), outcomes, estimate, supplied))
    if unknown:
        names = sorted((f.id.removeprefix("arm:") for f in unknown), key=_arm_key)
        n = len(unknown)
        text = (
            f"{n} {_plural(n, 'arm call')} ({', '.join(names)}) "
            f"{_plural(n, 'changes', 'change')} "
            f"{_conditions(cond, estimate, unknown[0].flip_point, supplied)}"
        )
        lines.append(AssumptionLine(text=text, finding_ids=[f.id for f in unknown]))
    return lines


def _gene_line(
    fs: list[Finding],
    cond: tuple[str, ...],
    rows: dict[str, list[dict[str, Any]]],
    estimate: float | None,
    supplied: bool = False,
) -> AssumptionLine:
    """Panel gene calls that change at the same points: counted by old and new call; genes
    that are amplified or deep-deleted now are named."""
    n = len(fs)
    hot = [
        f.id.removeprefix("gene:")
        for f in fs
        if f.call and ("amplif" in f.call or "deep" in f.call)
    ]
    listed = f" ({', '.join(hot)})" if hot else ""
    counts: dict[tuple[str, tuple[str, ...]], int] = {}
    for f in fs:
        key = (f.call or "", _new_calls(changed_outcomes(f, rows.get(f.id, []))))
        counts[key] = counts.get(key, 0) + 1
    text = (
        f"{n} {_plural(n, 'panel gene call')}{listed} {_plural(n, 'changes', 'change')} "
        f"{_conditions(cond, estimate, fs[0].flip_point, supplied)}"
    )
    clauses = []
    for (old, new), k in counts.items():
        if not new:
            continue
        one, many = _CALL_NOUNS.get(old, (f"{call_word(old)} call", f"{call_word(old)} calls"))
        clauses.append(f"{k} {one if k == 1 else many} {_becomes_any(new, k)}")
    if clauses:
        text += ": " + "; ".join(clauses)
    return AssumptionLine(text=text, finding_ids=[f.id for f in fs])


def _value_line(
    f: Finding,
    rows: dict[str, list[dict[str, Any]]],
    estimate: float | None,
    supplied: bool = False,
) -> str:
    """ "Aneuploidy score 9 becomes 10 at ..."; a non-number call is bracketed:
    "Whole-genome doubling (no) becomes yes at ..."."""
    outcomes = changed_outcomes(f, rows.get(f.id, []))
    if not outcomes:
        return (
            f"{f.title}: changes "
            f"{_conditions(f.sensitivity.changed_at, estimate, f.flip_point, supplied)}"
        )
    old = f.display or call_word(f.call or "")
    head = f"{f.title} {old}" if _num(old) is not None else f"{f.title} ({old})"
    clauses = [
        f"{call_word(call)} {_conditions(labels, estimate, f.flip_point, supplied, call)}"
        for call, _, labels in outcomes
    ]
    return f"{head} becomes {' or '.join(clauses)}"


def assumption_lines(bundle: EvidenceBundle, results: AnalysisResults) -> list[AssumptionLine]:
    first = not_informative_line(bundle)
    return ([first] if first else []) + _assumption_lines(bundle, results)


def _assumption_lines(bundle: EvidenceBundle, results: AnalysisResults) -> list[AssumptionLine]:
    """Calls that change under a sensitivity check or sit close to a cutoff, worded from the
    sensitivity rows (what each call becomes): region lines (regions with the same outcome at
    the same points merge; gene findings inside them are folded in), then arm, gene and other
    changed findings, then borderline calls. Empty when nothing depends on an assumption."""
    rows = sensitivity_rows(bundle)
    supplied = _ploidy_supplied(bundle)
    listed = [f for f in bundle.findings if _listed(f)]
    regions = [f for f in listed if f.id.startswith("region:") and f.sensitivity.changed_at]
    facts = {f.id: _region_facts(f, bundle) for f in regions}
    in_region = {f"gene:{g.symbol}" for f in regions for g in facts[f.id][2]}
    folded = {f.id: f for f in listed if f.id in in_region}
    lines: list[AssumptionLine] = []
    groups: dict[tuple[object, ...], list[tuple[Finding, str, list[GeneTrace]]]] = {}
    outcome_of: dict[tuple[object, ...], list[Outcome]] = {}
    for f in regions:
        kind, chromosome, genes = facts[f.id]
        outcomes = changed_outcomes(f, rows.get(f.id, []))
        key: tuple[object, ...] = (
            kind,
            tuple(f.sensitivity.changed_at),
            f.flip_point.above if f.flip_point else None,
            f.flip_point.below if f.flip_point else None,
            tuple((c, s, tuple(ls)) for c, s, ls in outcomes),
        )
        groups.setdefault(key, []).append((f, chromosome, genes))
        outcome_of[key] = outcomes
    lines += [
        _region_line(str(key[0]), g, outcome_of[key], bundle, folded, rows, supplied)
        for key, g in groups.items()
    ]
    claimed = {f.id for f in regions} | set(folded)
    estimate = _ploidy_estimate(bundle)
    changed = [f for f in listed if f.id not in claimed and f.sensitivity.changed_at]
    for prefix in ("arm:", "gene:"):
        by_cond: dict[tuple[str, ...], list[Finding]] = {}
        for f in changed:
            if f.id.startswith(prefix):
                fp = f.flip_point
                key = (
                    *f.sensitivity.changed_at,
                    fp.above if fp else None,
                    fp.below if fp else None,
                )
                by_cond.setdefault(key, []).append(f)  # type: ignore[arg-type]
        for fs in by_cond.values():
            cond = tuple(fs[0].sensitivity.changed_at)
            if prefix == "arm:":
                lines += _arm_lines(fs, cond, rows, estimate, supplied)
            else:
                lines.append(_gene_line(fs, cond, rows, estimate, supplied))
    for f in changed:
        if not f.id.startswith(("arm:", "gene:")):
            lines.append(
                AssumptionLine(text=_value_line(f, rows, estimate, supplied), finding_ids=[f.id])
            )
    for f in listed:
        if f.id not in claimed and not f.sensitivity.changed_at:
            margin = (
                f" (margin {margin_text(f.margin, f.margin_units, signed=True)})"
                if f.margin is not None
                else ""
            )
            lines.append(AssumptionLine(text=f"Borderline: {f.title}{margin}", finding_ids=[f.id]))
    return lines


def _ploidy_not_informative(f: Finding, rows: list[dict[str, Any]]) -> bool:
    """Whether every ploidy point the finding was tested at was uninformative, whatever its other
    (cutoff) tests did. `sensitivity.not_informative` holds only ploidy points."""
    s = f.sensitivity
    if s.status == "not_informative":
        return True
    ploidy = [r for r in rows if r.get("parameter") == "ploidy" and r.get("holds") != "not_checked"]
    return bool(s.not_informative) and len(s.not_informative) == len(ploidy)


def not_informative_line(bundle: EvidenceBundle) -> AssumptionLine | None:
    """One line for every finding whose call no ploidy in 1.0-8.0 changes (spec 5)."""
    rows = sensitivity_rows(bundle)
    fs = [f for f in bundle.findings if _ploidy_not_informative(f, rows.get(f.id, []))]
    if not fs:
        return None
    ranges = [f.baseline_range for f in fs if f.baseline_range is not None]
    first = ranges[0] if ranges else None
    base = f"{first.baseline}" if first else "the same"
    span = first.phrase() if first else "from 1.00\u20138.00"
    above = [f.flip_point.above for f in fs if f.flip_point and f.flip_point.above is not None]
    below = [f.flip_point.below for f in fs if f.flip_point and f.flip_point.below is not None]
    near = []
    if above:
        near.append(flip_words(min(above), 1))
    if below:
        near.append(flip_words(max(below), -1))
    nearest = " or ".join(near) if near else "none between 1.0 and 8.0"
    text = (
        "Ploidy tests are not informative for arm calls, the aneuploidy score and gene "
        f"gain/loss here: the baseline stays {base} copies for any ploidy {span} "
        "(FGA and wGII are measured against the same baseline). "
        f"The nearest ploidy that changes these calls is {nearest}."
    )
    return AssumptionLine(text=text, finding_ids=[f.id for f in fs])
