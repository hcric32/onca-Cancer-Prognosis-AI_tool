"""How an evolution reading is shown: one line, an evidence table, next-event rows and the
report section. Shared by the report, the CLI and the figure so the wording never drifts."""

from __future__ import annotations

from typing import Any

from onca.evolution.labels import UNTESTED_STATE
from onca.evolution.model import PathEvent
from onca.evolution.paths import load_evolution_paths
from onca.evolution.reading import EvolutionReading
from onca.evolution.registry import load_evolution_registry

NOT_RUN_TEXT = "evolution path not run"
RESEARCH_LINE = "Research inference, not treatment advice."
DRAFT_NOTE = "draft, awaiting approval"
QC_NOTE = "Not reliable for evolution conclusions (input quality fails)."
DRIVERS_NOTE = "Driver amplifications are not yet added to the evolution path."
# Harry's wording (2026-12-03). Check 1w validated which side of doubling a gain falls on, but
# its truth (MutationTimeR) shares Onca's simplest-route assumption; GRITIC, which weighs other
# routes, agreed with Onca only at kappa 0.34. Harry's scope: one note under the evolution
# table (report, browser page) and one chat closing line when an answer cites a gain's timing.
GAIN_TIMING_CAVEAT = (
    "Gain timing assumes the simplest order of events; it shows which side of doubling a "
    "gain most likely falls on, not that this history is certain."
)
TIMED = ("before", "after")


def gain_timing_note(r: EvolutionReading | None) -> str | None:
    """The note under the evolution table when it shows a gain timed against doubling."""
    if r is None or not any(e.kind == "gain" and e.label in TIMED for e in r.events):
        return None
    return GAIN_TIMING_CAVEAT


EXPLORATORY = "exploratory"
UNTESTED_BADGE = "untested allele state"
AMBIGUOUS_NOT_VALIDATED = "ambiguous; not validated"
SECTION_TITLE = "Evolution path"
VS_DOUBLING = {
    "before": "before doubling",
    "after": "after doubling",
    "ambiguous": "ambiguous",
    "present": "present",
}
_KIND_WORDS = {"loss": "loss", "gain": "gain", "loh": "LOH", "amplification": "amplification"}


def event_name(event_id: str) -> str:
    """ "17p_loss" -> "17p loss", "MYC_amp" -> "MYC amplification", "9p_loh" -> "9p LOH"."""
    head, _, tail = event_id.rpartition("_")
    if not head:
        return event_id
    word = "amplification" if tail == "amp" else _KIND_WORDS.get(tail, tail)
    return f"{head} {word}"


def evolution_line(r: EvolutionReading | None) -> str:
    if r is None:
        return f"Evolution path: {NOT_RUN_TEXT}"
    if r.status != "placed":
        return f"Evolution path: {r.message}"
    n_before = sum(1 for e in r.events if e.counts and e.label == "before")
    n_after = sum(1 for e in r.events if e.counts and e.label == "after")
    return (
        f"Evolution path: placed on the TCGA {r.cancer_type} path "
        f"({n_before} before-doubling, {n_after} after-doubling events counted)"
    )


def label_validated(e: PathEvent) -> bool:
    """Whether the event's label is shown as validated: its kind passed its check and its allele
    state is inside what that check tested (gains above major 3-4 count but carry a caveat)."""
    return e.validated and e.reason != UNTESTED_STATE


def _badge(e: PathEvent) -> str:
    if e.label == "ambiguous":
        return "ambiguous" if e.validated else AMBIGUOUS_NOT_VALIDATED
    if e.validated and e.reason == UNTESTED_STATE:
        return UNTESTED_BADGE
    return "validated" if e.validated else "not validated"


def evidence_table_rows(r: EvolutionReading | None) -> list[dict[str, str]]:
    if r is None:
        return []
    return [
        {
            "event": event_name(e.event_id),
            "vs_doubling": VS_DOUBLING[e.label],
            "badge": _badge(e),
            "note": e.reason or "",
        }
        for e in r.events
    ]


def evidence_sentence(row: dict[str, str]) -> str:
    text = f"{row['event']}: {row['vs_doubling']} ({row['badge']})"
    return f"{text}; {row['note']}" if row["note"] else text


def next_event_rows(r: EvolutionReading | None) -> list[dict[str, Any]]:
    if r is None:
        return []
    return [
        {
            "event": event_name(n.event_id),
            "percent": round(n.fraction * 100, 1),
            "n": n.n,
            "badge": EXPLORATORY if r.next_events_exploratory else "",
        }
        for n in r.next_events
    ]


def next_event_display(r: EvolutionReading, row: dict[str, Any]) -> str:
    """ "46% of 50 doubled TCGA LUAD tumours": one next-event row as a citable value."""
    return f"{row['percent']:g}% of {row['n']} doubled TCGA {r.cancer_type} tumours"


def next_event_sentence(r: EvolutionReading, row: dict[str, Any]) -> str:
    """ "8q gain: 46% of 50 doubled TCGA LUAD tumours (exploratory)". The share is prevalence
    in the cohort, not a prediction for this tumour."""
    text = f"{row['event']}: {next_event_display(r, row)}"
    return f"{text} ({row['badge']})" if row["badge"] else text


def next_events_heading(r: EvolutionReading) -> str:
    """Heading for the next-event rows: what the share is (prevalence among doubled TCGA
    tumours of the type), not a forecast."""
    text = (
        f"After-doubling events common in doubled TCGA {r.cancer_type} tumours "
        "that this tumour lacks"
    )
    return f"{text} ({EXPLORATORY})" if r.next_events_exploratory else text


def evolution_notes(r: EvolutionReading) -> list[str]:
    out = []
    if r.draft:
        out.append(DRAFT_NOTE)
    if r.qc_unreliable:
        out.append(QC_NOTE)
    if r.status in ("placed", "labels_only") and not (
        r.cancer_type and load_evolution_registry().driver_amplifications.get(r.cancer_type)
    ):
        out.append(DRIVERS_NOTE)
    return out


def _cell(text: str) -> str:
    return text.replace("|", "\\|")


def cohort_text(r: EvolutionReading) -> str:
    """Cohort and number of doubled tumours behind the path; the message when not placed."""
    if r.status != "placed" or not r.cancer_type:
        return r.message
    n: int | None = None
    if r.next_events:
        n = r.next_events[0].n  # the path's doubled-tumour count, stored with this reading
    else:
        paths = load_evolution_paths()
        path = paths.paths.get(r.cancer_type)
        if path is not None and paths.version == r.paths_version:
            n = path.n_doubled
    return f"TCGA {r.cancer_type}" + (f", n = {n}" if n is not None else "")


def _table_markdown(rows: list[dict[str, str]]) -> list[str]:
    out = ["| Event | Versus doubling | Status | Note |", "| --- | --- | --- | --- |"]
    out += [
        f"| {_cell(x['event'])} | {x['vs_doubling']} | {x['badge']} | {_cell(x['note']) or '-'} |"
        for x in rows
    ]
    return out


def evolution_markdown(r: EvolutionReading | None) -> list[str]:
    """The report section, heading included. RESEARCH_LINE appears exactly once."""
    lines = [f"## {SECTION_TITLE}", "", evolution_line(r), ""]
    if r is not None:
        if extra := evolution_notes(r):
            lines += [f"Note: {n}" for n in extra] + [""]
        if rows := evidence_table_rows(r):
            lines += [*_table_markdown(rows), ""]
            if note := gain_timing_note(r):
                lines += [f"Note: {note}", ""]
        if nxt := next_event_rows(r):
            lines += [f"{next_events_heading(r)}:", ""]
            lines += [f"- {next_event_sentence(r, x)}" for x in nxt] + [""]
        if r.context:
            lines += ["Published context:", ""] + [f"- {c}" for c in r.context] + [""]
    lines += [RESEARCH_LINE, ""]
    return lines
