"""What the analysis page shows: header, key numbers, findings and evidence problems.

Everything is read from the saved results.json and its evidence bundle. Display text comes from
the same functions the chat and report use (``build_summary``, ``build_index``,
``format_finding``); nothing is recomputed or reworded here.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

from onca import how_common_display, validation_status
from onca.agent.index import IndexLine, build_index
from onca.agent.pseudonyms import Pseudonyms
from onca.agent.summaries import build_summary
from onca.analysis import params_from_results
from onca.evidence.build import live_failed_checks
from onca.evidence.bundle import EvidenceError, read_bundle
from onca.evidence.explain import validation_word
from onca.evidence.model import EvidenceBundle
from onca.evolution.display import (
    DIFFERS_UNAVAILABLE,
    NOT_RUN_TEXT,
    RESEARCH_LINE,
    departure_rows,
    differs_heading,
    differs_source,
    differs_summary,
    evidence_table_rows,
    evolution_line,
    evolution_notes,
    matches_line,
    next_event_rows,
    next_events_heading,
    placement_lines,
    table_notes,
    uncommon_rows,
)
from onca.findings_display import FindingEntry, top_cin, two_hit_entries
from onca.formatting import custom_params_note, licence_line, reference_line, tool_status_line
from onca.qc import QCVerdictLevel, purity_note_lines, shown_level, verdict_line_with_limits
from onca.results import AnalysisResults, read_results
from onca.subclonal_display import analysis_block
from onca.tools.base import ToolStatus
from onca.two_hit_display import block_view
from onca.type_panel_compute import reference_label
from onca.type_panel_display import (
    PANEL_QC_NOTE,
    departures_line,
    doubling_line,
    old_reference_comparisons,
    panel_heading,
    panel_rows,
    panel_source,
    panel_unavailable,
)
from onca.ui.library import AnalysisEntry
from onca.validation_wording import LABELS_SCOPE, NO_LABEL, PREDATES_LABELS, saved_before_labels

KINDS = ("arm", "gene", "region", "cin", "value")
FAILED_CHECK_BADGE = "failed known-biology check"
QUALITY_WARNING_BADGE = "quality warning"
# The key numbers, in order (value ids from build_summary); the top CIN signatures follow.
KEY_VALUE_IDS = (
    "ploidy.ploidy",
    "ploidy.purity",
    "wgd.wgd",
    "ploidy.fraction_genome_altered",
    "wgii.wgii",
    "loh.loh_fraction",
    "aneuploidy.score",
)


# The finding that carries each genome-wide key number's labels.
_KEY_FINDINGS = {
    "ploidy.ploidy": "ploidy",
    "ploidy.fraction_genome_altered": "fga",
    "wgii.wgii": "wgii",
    "loh.loh_fraction": "loh_fraction",
    "aneuploidy.score": "aneuploidy_score",
}


@dataclass(frozen=True)
class KeyNumber:
    id: str
    name: str
    display: str
    badges: list[str]


@dataclass(frozen=True)
class FindingRow:
    id: str
    kind: str
    call: str
    borderline: bool
    sensitivity: str
    quiet: bool
    badges: list[str] = field(default_factory=list)


@dataclass(frozen=True)
class AnalysisView:
    header: dict[str, str]
    key_numbers: list[KeyNumber]
    findings: list[FindingRow]
    evidence_error: str | None
    reference_lines: list[str] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)
    quality: str = ""
    labels_note: str = ""
    quality_level: QCVerdictLevel | None = None
    evolution_message: str = ""
    how_common: dict[str, object] | None = None
    evolution_rows: list[dict[str, str]] = field(default_factory=list)
    evolution_table_notes: list[str] = field(default_factory=list)
    next_rows: list[dict[str, Any]] = field(default_factory=list)
    next_heading: str = ""
    evolution_notes: list[str] = field(default_factory=list)
    differs_heading: str = ""
    differs_source: str = ""
    differs_summary: str = ""
    differs_departures: list[dict[str, str]] = field(default_factory=list)
    differs_uncommon: list[dict[str, str]] = field(default_factory=list)
    differs_matches: str = ""
    differs_placement: list[str] = field(default_factory=list)
    differs_unavailable: str = ""
    evolution_context: list[str] = field(default_factory=list)
    research_line: str = RESEARCH_LINE
    panel: dict[str, Any] = field(default_factory=dict)
    subclonal: dict[str, Any] = field(default_factory=dict)
    two_hit: dict[str, Any] = field(default_factory=dict)
    two_hit_findings: list[FindingEntry] = field(default_factory=list)


def finding_kind(finding_id: str) -> str:
    kind = finding_id.split(":", 1)[0] if ":" in finding_id else "value"
    return kind if kind in KINDS else "value"


def load_bundle(entry: AnalysisEntry) -> EvidenceBundle:
    """The verified evidence bundle for an analysis; raises EvidenceError when unusable."""
    return read_bundle(entry.path.parent / "evidence", entry.path)


def _param_line(results: AnalysisResults) -> str:
    parts: list[str] = []
    for r in results.tool_results.values():
        for key, value in r.provenance.params.items():
            numeric = isinstance(value, int | float) and not isinstance(value, bool)
            parts.append(f"{key} = {value:g}" if numeric else f"{key} = {value}")
    return "; ".join(parts) if parts else "none (standard settings)"


def _header(entry: AnalysisEntry, results: AnalysisResults) -> dict[str, str]:
    return {
        "Sample": results.sample_label,
        "Cancer type": results.cancer_type or "not given",
        "Build": str(results.build),
        "Onca version": results.onca_version,
        "Date": entry.created,
        "Changed parameters": _param_line(results),
        "Input sha256": results.input_sha256,
    }


def _finding_id_for_value(value_id: str) -> str | None:
    parts = value_id.split(".")
    if value_id == "wgd.wgd":
        return "wgd"
    if value_id.startswith("aneuploidy.calls."):
        return f"arm:{parts[2]}"
    if value_id.startswith("gene_cn.genes."):
        return f"gene:{parts[2]}"
    if value_id.startswith("cin_signatures.activities."):
        return f"cin:{parts[2]}"
    return None


def _reference_lines(results: AnalysisResults) -> list[str]:
    return [
        reference_line(c, f" (caveat: {c.caveat})", reference_label(results, c.feature))
        for c in old_reference_comparisons(results)
    ]


def panel_block(results: AnalysisResults) -> dict[str, Any]:
    """The "How this tumour compares with TCGA <type>" block, worded by type_panel_display."""
    r = results.type_panel
    if r is None:
        return {"unavailable": panel_unavailable(results)}
    failed = results.qc is not None and results.qc.verdict == "fails"
    return {
        "heading": panel_heading(r),
        "source": panel_source(r),
        "rows": panel_rows(r),
        "doubling": doubling_line(r),
        "departures": departures_line(r),
        "qc_note": PANEL_QC_NOTE if failed else "",
    }


def _notes(results: AnalysisResults) -> list[str]:
    """The lines `onca analyse` prints besides the OK tool summaries, in the CLI's order and
    wording: custom parameters, ingest notes, tools not run (and why), the CIN licence."""
    lines = [custom_params_note(params_from_results(results))]
    lines += [f"Note: {note}" for note in results.ingest_notes]
    lines += [
        tool_status_line(r) for r in results.tool_results.values() if r.status is not ToolStatus.OK
    ]
    lines.append(licence_line(results))
    return [line for line in lines if line is not None]


def _key_number_failed(value_id: str) -> bool:
    """Whether a failed known-biology check not scoped to a gene or arm is recorded on the key
    number's feature key (e.g. "ploidy.fraction_genome_altered") or on its tool."""
    return any(o.gene is None and o.arm is None for o in validation_status.failed_checks(value_id))


def _label_badges(
    value_id: str, results: AnalysisResults, bundle: EvidenceBundle | None, validated: bool
) -> list[str]:
    """A key number's two labels, from its finding, or the old badge in an older analysis."""
    if value_id == "ploidy.purity":
        return []  # always the user's or the caller's value
    if saved_before_labels(results):
        return [] if validated else ["not validated"]
    if bundle is None:
        return []
    finding_id = _KEY_FINDINGS.get(value_id) or _finding_id_for_value(value_id)
    found = next((f for f in bundle.findings if f.id == finding_id), None)
    return [validation_word(found)] if found is not None else [NO_LABEL]


def _badges(failed: bool, warned: bool) -> list[str]:
    return ([FAILED_CHECK_BADGE] if failed else []) + ([QUALITY_WARNING_BADGE] if warned else [])


def _row(line: IndexLine, failed: bool = False, warned: bool = False) -> FindingRow:
    return FindingRow(
        id=line.id,
        kind=finding_kind(line.id),
        call=line.call or line.status,
        borderline=bool(line.borderline),
        sensitivity=line.sensitivity.replace("_", " "),
        quiet=False,
        badges=_badges(failed, warned),
    )


def _differs_unavailable(results: AnalysisResults) -> str:
    r = results.evolution
    if r is not None and r.status == "placed" and r.departures is None:
        return DIFFERS_UNAVAILABLE
    return ""


def _evolution_message(results: AnalysisResults) -> str:
    r = results.evolution
    if r is None:
        return NOT_RUN_TEXT
    return evolution_line(r) if r.status == "placed" else r.message


def analysis_view(entry: AnalysisEntry) -> AnalysisView:
    results = read_results(entry.path)
    _, values = build_summary(results, Pseudonyms())
    bundle: EvidenceBundle | None
    error: str | None = None
    try:
        bundle = load_bundle(entry)
    except EvidenceError as exc:
        bundle, error = None, f"Evidence unavailable: {exc}"
    rows: list[FindingRow] = []
    borderline_ids: set[str] = set()
    if bundle is not None:
        index = build_index(bundle)
        failed_ids = {f.id for f in bundle.findings if live_failed_checks(f, bundle)}
        warned_ids = {f.id for f in bundle.findings if f.qc_warnings}
        rows = [_row(line, line.id in failed_ids, line.id in warned_ids) for line in index.findings]
        borderline_ids = {r.id for r in rows if r.borderline}
        listed = {r.id for r in rows}
        # The quiet findings are the bundle findings the chat index only counts.
        rows += [
            FindingRow(
                id=f.id,
                kind=finding_kind(f.id),
                call=f.call or f.status,
                borderline=False,
                sensitivity=f.sensitivity.status.replace("_", " "),
                quiet=True,
                badges=_badges(f.id in failed_ids, bool(f.qc_warnings)),
            )
            for f in bundle.findings
            if f.id not in listed
        ]
    ids = list(KEY_VALUE_IDS)
    if bundle is not None:
        ids += [f"cin_signatures.activities.{f.id[4:]}" for f in top_cin(bundle.findings)]
    numbers = []
    for vid in ids:
        value = values.get(vid)
        if value is None:
            continue
        badges = _label_badges(vid, results, bundle, value.validated)
        if _key_number_failed(vid):
            badges.append(FAILED_CHECK_BADGE)
        if _finding_id_for_value(vid) in borderline_ids:
            badges.append("borderline")
        numbers.append(KeyNumber(vid, value.name or vid, value.display, badges))
    return AnalysisView(
        header=_header(entry, results),
        key_numbers=numbers,
        findings=rows,
        evidence_error=error,
        reference_lines=_reference_lines(results),
        notes=_notes(results),
        quality=" ".join([verdict_line_with_limits(results.qc), *purity_note_lines(results.qc)]),
        quality_level=shown_level(results.qc),
        evolution_message=_evolution_message(results),
        how_common=how_common_display.page_view(results),
        evolution_rows=evidence_table_rows(results.evolution),
        evolution_table_notes=table_notes(results.evolution),
        labels_note=PREDATES_LABELS if saved_before_labels(results) else LABELS_SCOPE,
        next_rows=next_event_rows(results.evolution),
        next_heading=next_events_heading(results.evolution) if results.evolution else "",
        evolution_notes=evolution_notes(results.evolution) if results.evolution else [],
        differs_heading=(results.evolution and differs_heading(results.evolution)) or "",
        differs_source=(results.evolution and differs_source(results.evolution)) or "",
        differs_summary=(results.evolution and differs_summary(results.evolution)) or "",
        differs_departures=departure_rows(results.evolution) if results.evolution else [],
        differs_uncommon=uncommon_rows(results.evolution) if results.evolution else [],
        differs_matches=(results.evolution and matches_line(results.evolution)) or "",
        differs_placement=placement_lines(results.evolution) if results.evolution else [],
        differs_unavailable=_differs_unavailable(results),
        evolution_context=list(results.evolution.context) if results.evolution else [],
        panel=panel_block(results),
        subclonal=analysis_block(results),
        two_hit=block_view(results),
        two_hit_findings=two_hit_entries(results),
    )
