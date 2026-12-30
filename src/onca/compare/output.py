"""Build, describe and write a comparison (comparison spec §5). The folder holds local data
only and is written atomically; a folder onca compare did not make, one holding anything
else, or one holding a comparison input is never replaced."""

from __future__ import annotations

import csv
import json
from collections import Counter
from collections.abc import Mapping
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from pydantic import ValidationError

from onca import __version__
from onca.atomic import write_directory
from onca.compare.difference import DIFFERENCE_COLUMNS, difference_rows
from onca.compare.match import TOOL_KEY, compare_pair, event_in
from onca.compare.model import (
    Comparison,
    ComparisonFile,
    Pair,
    PanelSide,
    Side,
    SubclonalSide,
    TumourRef,
    ValuePair,
)
from onca.compare.tumourset import CompareError, Tumour, TumourSet
from onca.evolution.display import (
    DIFFERS_UNAVAILABLE,
    GAIN_LOST_MARK,
    RESEARCH_LINE,
    VS_DOUBLING,
    differs_cli_line,
    event_badge,
    event_name,
    evolution_line,
    evolution_notes,
    is_old_reading,
    lost_gain_mark,
)
from onca.genome import to_ucsc
from onca.precision import Kind as PrecisionKind
from onca.precision import display, display_difference
from onca.qc import QUALITY_NOT_RUN_TEXT
from onca.subclonal_display import (
    ANSWER_WORDS,
    CLONAL_FRACTION_NOTE,
    CREDIT_LINE,
    STATUS_LABEL,
    badge,
    cautions,
    clonal_fraction_label,
    clonal_fraction_text,
    subclonal_lines,
)
from onca.type_panel_display import (
    CIN_NAME,
    PANEL_QC_NOTE,
    departures_line,
    doubling_line,
    measure_name,
    ordinal,
    panel_source,
    panel_unavailable,
    row_labels,
)
from onca.validation_wording import (
    NO_LABEL,
    PREDATES_LABELS,
    PREDATES_SOME,
    is_old_label,
    names_labels,
    short_label,
    supported,
)

RELATED_TEXT = "Declared related by the user; Onca has not tested this."
UNRELATED_TEXT = "Not declared related."
ALTERED = frozenset({"amplification", "deep_deletion"})
OWN_ENTRIES = frozenset({"comparison.json", "tables", "figures"})  # all --out may hold
OS_CLUTTER = frozenset({"desktop.ini", "thumbs.db", ".ds_store"})  # written by Windows/macOS
KIND_WORDS = {"wgd": "Whole-genome doubling", "arm": "Arms", "gene": "Genes", "region": "Regions"}
VERDICT_WORDS = {
    "shared": "shared",
    "only_in": "only in",
    "different": "different",
    "partly_overlapping": "partly overlapping",
    "shared_split": "shared, split differently",
    "not_comparable": "not comparable",
    "not_assessed": "not assessed",
}

_PAIR = {
    "a": "label of the first tumour of the pair",
    "b": "label of the second tumour of the pair",
}
_CALLS = {
    "a_call": "call in a",
    "b_call": "call in b",
    "a_value": "measured value in a (full precision)",
    "b_value": "measured value in b (full precision)",
    "a_margin": "a's signed distance from its deciding cutoff",
    "b_margin": "b's signed distance from its deciding cutoff",
}
_STATUS = {
    "a_validation": "the labels of a's call (calculated correctly; independent evidence); "
    "empty when a has no call",
    "b_validation": "the labels of b's call (calculated correctly; independent evidence); "
    "empty when b has no call",
}
_VERDICT = {
    "verdict": "shared, only_in, different, partly_overlapping, shared_split, not_comparable "
    "or not_assessed",
    "only_in": "label of the tumour that has the call, for an only_in verdict",
    "confidence": "clear, or borderline when either call is near its cutoff or unstable; "
    "empty for not_comparable and not_assessed",
    "reason": "why the verdict is borderline, not comparable or not assessed, and what else "
    "bears on it (region overlap, unmeasured parts, differing amplification cutoffs)",
}
TABLE_COLUMNS: dict[str, dict[str, str]] = {
    "arms": {**_PAIR, "arm": "chromosome arm", **_CALLS, **_VERDICT, **_STATUS},
    "genes": {**_PAIR, "gene": "gene symbol (Onca panel)", **_CALLS, **_VERDICT, **_STATUS},
    "regions": {
        **_PAIR,
        "region": "type and span of the matched regions",
        "a_regions": "a's region ids in this match, separated by ;",
        "b_regions": "b's region ids in this match, separated by ;",
        "a_where": "a's region coordinates, empty when a has no region here",
        "b_where": "b's region coordinates, empty when b has no region here",
        **_VERDICT,
        **_STATUS,
    },
    "values": {
        **_PAIR,
        "key": "finding id",
        "title": "what was measured",
        "a_value": "value in a (full precision)",
        "b_value": "value in b (full precision)",
        "difference": "b_value - a_value; no same/different label is given",
        "note": "why a value or the difference is missing, or how the two were not measured alike",
        **_STATUS,
    },
    "difference": DIFFERENCE_COLUMNS,
}


GAINED_STATUSES = frozenset({"placed", "labels_only"})


def _counted(t: Tumour) -> list[str]:
    r = t.results.evolution
    return [e.event_id for e in r.events if e.counts] if r is not None else []


def _has_labels(t: Tumour) -> bool:
    r = t.results.evolution
    return r is not None and r.status in GAINED_STATUSES


def _placed(ts: TumourSet) -> list[Tumour]:
    return [
        t
        for t in ts.tumours
        if t.results.evolution is not None and t.results.evolution.status == "placed"
    ]


# Which events the list of a tumour's events that the baseline lacks takes in.
COUNTED = "only kinds of event that a passed independent check covers"
OLD_COUNTED = "only events marked validated when the analysis was saved"


def _shared_badge(badges: dict[str, str]) -> str:
    """ " (independent evidence: not tested)" when every tumour's event carries that badge; each
    tumour's badge when they differ; nothing when none needs a remark."""
    kinds = set(badges.values())
    if all(supported(k) for k in kinds):
        return ""
    if len(kinds) == 1:
        return f" ({kinds.pop()})"
    return f" ({'; '.join(f'{lab}: {b}' for lab, b in badges.items())})"


def _shared_lines(placed: list[Tumour]) -> list[str]:
    """Events timed the same way, and departures, in two or more placed tumours (display only).
    Groups are listed in order of first appearance; ambiguous labels never count."""
    timed: dict[tuple[str, str], dict[str, str]] = {}  # (event, side) -> label -> badge
    unlike: dict[str, list[tuple[str, str, str]]] = {}  # event -> (label, type, badge)
    for t in placed:
        r = t.results.evolution
        assert r is not None
        for e in r.events:
            if e.label in ("before", "after"):
                timed.setdefault((e.event_id, e.label), {}).setdefault(t.label, event_badge(e))
        if r.departures is not None:
            own = {e.event_id: event_badge(e) for e in r.events}
            for x in r.departures.timing_unlike:
                pairs = unlike.setdefault(x.event_id, [])
                if all(lab != t.label for lab, _, _ in pairs):
                    badge = own.get(x.event_id, NO_LABEL)
                    pairs.append((t.label, r.departures.cancer_type, badge))
    events = [
        f"{event_name(i)} {VS_DOUBLING[side]} ({', '.join(badges)}){_shared_badge(badges)}"
        for (i, side), badges in timed.items()
        if len(badges) >= 2
    ]
    departures = [
        f"{event_name(i)} ({', '.join(f'{lab}: {ct}' for lab, ct, _ in pairs)})"
        f"{_shared_badge({lab: b for lab, _, b in pairs})}"
        for i, pairs in unlike.items()
        if len(pairs) >= 2
    ]
    return [
        "Shared timed events: " + ("; ".join(events) or "none"),
        "Shared departures (each relative to its tumour's own cancer type): "
        + "; ".join(departures)
        if departures
        else "Shared departures: none",
    ]


def _not_in_baseline(base: Tumour, t: Tumour, have: set[str]) -> str:
    """The counted events of t that the baseline does not have, and those it was not assessed
    for."""
    counted = _counted(t)
    if not counted:
        return f"not assessed ({t.label} has no such event)"
    absent: list[str] = []
    unknown: list[str] = []
    for e in counted:
        found = True if e in have else event_in(base, t, e)
        if found is None:
            unknown.append(event_name(e))
        elif not found:
            absent.append(event_name(e))
    text = ", ".join(absent) or "none"
    if unknown:
        text += f"; not assessed or not comparable in {base.label}: {', '.join(unknown)}"
    return text


def evolution_lines(ts: TumourSet) -> list[str]:
    """Each tumour's evolution-path line and notes, the events of each other tumour that the
    baseline does not have (display, never a verdict) and the research line.

    That line is shown only for tumours declared related, and only between a baseline and a
    tumour that both have timing labels (placed or labels only). It names a counted event of
    the other tumour only when the baseline was assessed there under the same rules and does
    not have it; ambiguous events of the baseline count as had (as ``place`` treats "have").
    Events the baseline was not assessed for are listed as such. If the other tumour has no
    counted events at all the line says "not assessed" rather than "none", so an empty list is
    never read as a finding. It never says when an event arose (comparison spec §4)."""
    lines: list[str] = []
    for t in ts.tumours:
        lines.append(f"{t.label}: {evolution_line(t.results.evolution)}")
        if t.results.evolution is not None:
            lines += [f"{t.label}: Note: {n}" for n in evolution_notes(t.results.evolution)]
            if lost_gain_mark(t.results.evolution):
                lines.append(f"{t.label}: Note: {GAIN_LOST_MARK}")
            if t.results.evolution.status == "placed":
                lines.append(
                    f"{t.label}: {differs_cli_line(t.results.evolution) or DIFFERS_UNAVAILABLE}"
                )
    base = next((t for t in ts.tumours if t.label == ts.baseline), None)
    others = [t for t in ts.tumours if t is not base]
    if ts.related and base is not None and _has_labels(base):
        evo = base.results.evolution
        have = {e.event_id for e in evo.events} if evo is not None else set()
        for t in others:
            if not _has_labels(t):
                continue
            r = t.results.evolution
            which = OLD_COUNTED if r is not None and is_old_reading(r) else COUNTED
            lines.append(
                f"In {t.label} and not in {base.label} ({which}): {_not_in_baseline(base, t, have)}"
            )
    if len(placed := _placed(ts)) >= 2:
        lines += _shared_lines(placed)
    if any(t.results.evolution is not None for t in ts.tumours):
        lines.append(RESEARCH_LINE)
    return lines


PANEL_TITLE = "How each tumour compares with its TCGA type"


def _range_cell(pct: float | None, lo: float | None, hi: float | None) -> str:
    if pct is None or lo is None or hi is None:
        return "no percentile"
    return f"{ordinal(round(pct))} ({ordinal(round(lo))}-{ordinal(round(hi))})"


def panel_side(t: Tumour) -> PanelSide:
    """One tumour's column: each against its own TCGA type, named in the header."""
    r = t.results.type_panel
    if r is None:
        return PanelSide(label=t.label, header=str(panel_unavailable(t.results)), available=False)
    failed = t.results.qc is not None and t.results.qc.verdict == "fails"
    return PanelSide(
        label=t.label,
        header=f"TCGA {r.cancer_type} (n = {r.n})",
        available=True,
        cells={
            measure_name(row.measure): _range_cell(row.percentile, row.lo, row.hi) for row in r.rows
        },
        badges={measure_name(row.measure): row_labels(row) for row in r.rows},
        doubling=doubling_line(r),
        departures=departures_line(r),
        source=panel_source(r),
        qc_note=PANEL_QC_NOTE if failed else "",
    )


def panel_table(sides: list[PanelSide]) -> list[dict[str, Any]]:
    """Rows of the side-by-side table: one per measure (first-seen order), one cell per tumour;
    a measure a tumour lacks shows "-"."""
    measures = list(dict.fromkeys(m for s in sides for m in s.cells))
    return [
        {
            "measure": m,
            "cells": [{"text": s.cells.get(m, "-"), "badge": s.badges.get(m, "")} for s in sides],
        }
        for m in measures
    ]


def panel_lines(sides: list[PanelSide]) -> list[str]:
    """The comparison summary's lines for the TCGA type comparison."""
    if not sides:
        return []
    lines = [f"{PANEL_TITLE}:"]
    for s in sides:
        if not s.available:
            lines.append(f"  {s.label}: {s.header}")
            continue
        lines.append(f"  {s.label}: {s.header}" + (f" - {s.qc_note}" if s.qc_note else ""))
        # A label shared by every CIN signature is said once, above the first of them.
        cin = [m for m in s.cells if m.startswith(CIN_NAME)]
        shared = {s.badges[m] for m in cin}
        is_shared = len(cin) > 1 and len(shared) == 1 and not supported(*shared)
        for m, cell in s.cells.items():
            if is_shared and m == cin[0]:
                lines.append(f"    All CIN signatures below: {short_label(s.badges[m])}")
            is_said = supported(s.badges[m]) or (is_shared and m in cin)
            lines.append(f"    {m}: {cell}" + ("" if is_said else f" ({short_label(s.badges[m])})"))
        lines += [f"    {s.doubling}", f"    {s.departures}"]
    sources = list(dict.fromkeys(s.source for s in sides if s.source))
    return lines + [f"  {x}" for x in sources]


SUBCLONAL_TITLE = "Subclonal evidence"
SUBCLONAL_ROWS = ("Answer", "Approximate clonal fraction", "nrpcc", "SNVs", STATUS_LABEL)


def subclonal_side(t: Tumour) -> SubclonalSide:
    """One tumour's column; an analysis without evidence shows why in the answer cell."""
    ev = t.results.subclonal
    if ev is None:
        line = subclonal_lines(t.results)[0]
        return SubclonalSide(label=t.label, available=False, answer=line)
    text = clonal_fraction_text(ev)
    cf = "" if text is None else text + clonal_fraction_label(ev)
    refused = ev.answer == "not_enough_data"
    return SubclonalSide(
        label=t.label,
        available=True,
        answer=ANSWER_WORDS[ev.answer],
        clonal_fraction=cf,
        nrpcc="" if ev.nrpcc is None else f"{ev.nrpcc:.0f}",
        n_snvs=str(ev.n_snvs),
        # A refusal has no badge, as in the report and on the analysis page.
        badge="" if refused else badge(ev),
        reasons=[*ev.reasons, *cautions(ev)],
    )


def subclonal_table(sides: list[SubclonalSide]) -> list[dict[str, Any]]:
    """Rows of the side-by-side table, one cell per tumour; "-" where a tumour has no value."""

    def cell(s: SubclonalSide, row: str) -> dict[str, Any]:
        text = {
            "Answer": s.answer,
            "Approximate clonal fraction": s.clonal_fraction,
            "nrpcc": s.nrpcc,
            "SNVs": s.n_snvs,
            STATUS_LABEL: s.badge,
        }[row]
        # A refusal's reason lines go under its answer, as in the summary and analysis page.
        reasons = list(s.reasons) if row == "Answer" else []
        return {"text": text or "-", "badge": "", "reasons": reasons}

    # A tumour with no evidence has its explanation in the answer cell and nothing below it.
    return [{"measure": r, "cells": [cell(s, r) for s in sides]} for r in SUBCLONAL_ROWS]


def subclonal_notes(sides: list[SubclonalSide]) -> list[str]:
    """The reads-high note and credit line, once, when any tumour shows a clonal fraction."""
    return [CLONAL_FRACTION_NOTE, CREDIT_LINE] if any(s.clonal_fraction for s in sides) else []


def subclonal_summary_lines(sides: list[SubclonalSide]) -> list[str]:
    """The comparison summary's lines for subclonal evidence."""
    if not sides:
        return []
    lines = [f"{SUBCLONAL_TITLE}:"]
    for s in sides:
        if not s.available:
            lines.append(f"  {s.label}: {s.answer}")
            continue
        text = f"  {s.label}: {s.answer}"
        if s.clonal_fraction:
            text += f", clonal fraction {s.clonal_fraction}"
        if s.nrpcc:
            text += f", nrpcc {s.nrpcc}"
        lines.append(f"{text}, {s.n_snvs} SNVs" + (f" ({s.badge})" if s.badge else ""))
        lines += [f"    {r}" for r in s.reasons]
    return lines + [f"  {n}" for n in subclonal_notes(sides)]


def build_comparison(
    ts: TumourSet, params: Mapping[str, float], created_at: str | None = None
) -> ComparisonFile:
    overlap = params["compare.region_overlap"]
    return ComparisonFile(
        onca_version=__version__,
        created_at=created_at or datetime.now(UTC).isoformat(timespec="seconds"),
        related=ts.related,
        relationship=RELATED_TEXT if ts.related else UNRELATED_TEXT,
        baseline=ts.baseline,
        params=dict(params),
        tumours=[
            TumourRef(
                label=t.label,
                results=str(t.results_path),
                results_sha256=t.sha256,
                build=to_ucsc(t.results.build),
                onca_version=t.results.onca_version,
            )
            for t in ts.tumours
        ],
        pairs=[compare_pair(a, b, overlap) for a, b in ts.pairs()],
        evolution=evolution_lines(ts),
        type_panel=[panel_side(t) for t in ts.tumours],
        subclonal=[subclonal_side(t) for t in ts.tumours],
    )


def _call_row(p: Pair, c: Comparison, name: str) -> dict[str, Any]:
    return {
        "a": p.a,
        "b": p.b,
        name: c.key,
        "a_call": c.a.call,
        "b_call": c.b.call,
        "a_value": c.a.value,
        "b_value": c.b.value,
        "a_margin": c.a.margin,
        "b_margin": c.b.margin,
        "verdict": c.verdict,
        "only_in": c.only_in,
        "confidence": c.confidence,
        "reason": c.reason,
        "a_validation": c.a.validation,
        "b_validation": c.b.validation,
    }


def _region_row(p: Pair, c: Comparison) -> dict[str, Any]:
    return {
        "a": p.a,
        "b": p.b,
        "region": c.key,
        "a_regions": [i.removeprefix("region:") for i in c.a.finding_ids],
        "b_regions": [i.removeprefix("region:") for i in c.b.finding_ids],
        "a_where": c.a.display,
        "b_where": c.b.display,
        "verdict": c.verdict,
        "only_in": c.only_in,
        "confidence": c.confidence,
        "reason": c.reason,
        "a_validation": c.a.validation,
        "b_validation": c.b.validation,
    }


def comparison_tables(cf: ComparisonFile, ts: TumourSet) -> dict[str, list[dict[str, Any]]]:
    by_label = {t.label: t for t in ts.tumours}
    out: dict[str, list[dict[str, Any]]] = {name: [] for name in TABLE_COLUMNS}
    for p in cf.pairs:
        for c in p.comparisons:
            if c.kind == "arm":
                out["arms"].append(_call_row(p, c, "arm"))
            if c.kind == "gene":
                out["genes"].append(_call_row(p, c, "gene"))
            if c.kind == "region":
                out["regions"].append(_region_row(p, c))
        for v in p.values:
            out["values"].append(
                {
                    "a": p.a,
                    "b": p.b,
                    "key": v.key,
                    "title": v.title,
                    "a_value": v.a,
                    "b_value": v.b,
                    "difference": v.difference,
                    "note": v.note,
                    "a_validation": v.a_validation,
                    "b_validation": v.b_validation,
                }
            )
        out["difference"] += difference_rows(by_label[p.a], by_label[p.b])
    return out


# Arms and genes are compared on total copy number, so an empty list says nothing about LOH.
NO_EVENTS = {
    "wgd": "no doubling in either tumour",
    "arm": "no gain or loss in either tumour; copy-neutral LOH is not compared by arm",
    "gene": "no copy-number change in either tumour; copy-neutral LOH is not compared by gene",
    "region": "no amplified or deep-deleted region called in either tumour",
}
NOT_RECORDED = NO_LABEL  # comparison files made before labels were saved


def _status_words(sides: list[tuple[str, bool, str]]) -> str:
    """One status for the sides (label, whether it has a call, status words) that have a call:
    the words when they agree, else each with its label."""
    words = {label: word or NOT_RECORDED for label, called, word in sides if called}
    if len(set(words.values())) <= 1:
        return next(iter(words.values()), "")
    return "; ".join(f"{label}: {word}" for label, word in words.items())


def status_words(c: Comparison) -> str:
    """The labels of the calls behind a verdict; "" when no verdict was made."""
    if c.verdict == "not_assessed":
        return ""
    return _status_words([(s.label, bool(s.finding_ids), s.validation) for s in (c.a, c.b)])


def value_status_words(p: Pair, v: ValuePair) -> str:
    return _status_words(
        [(p.a, v.a is not None, v.a_validation), (p.b, v.b is not None, v.b_validation)]
    )


def _note_words(sides: list[tuple[str, bool, str]]) -> str:
    """The short labels for running text: "" when no call needs a remark."""
    words = [word for _, called, word in sides if called]
    if words and all(supported(w) for w in words):
        return ""
    return _status_words([(label, called, short_label(word)) for label, called, word in sides])


def status_note(c: Comparison) -> str:
    """``status_words`` cut short for running text and hover text: "" when independent evidence
    agrees with every call."""
    if c.verdict == "not_assessed":
        return ""
    return _note_words([(s.label, bool(s.finding_ids), s.validation) for s in (c.a, c.b)])


def value_status_note(p: Pair, v: ValuePair) -> str:
    return _note_words(
        [(p.a, v.a is not None, v.a_validation), (p.b, v.b is not None, v.b_validation)]
    )


def _shown_labels(cf: ComparisonFile) -> list[str]:
    sides = [s.validation for p in cf.pairs for c in p.comparisons for s in (c.a, c.b)]
    sides += [w for p in cf.pairs for v in p.values for w in (v.a_validation, v.b_validation)]
    return sides


def has_old_labels(cf: ComparisonFile) -> bool:
    """Whether the comparison shows any status from before the two labels."""
    return any(is_old_label(w) for w in _shown_labels(cf))


def _old_labels_note(cf: ComparisonFile) -> str:
    """What old labels mean, saying which analyses it is about when others have the new ones."""
    return PREDATES_SOME if any(names_labels(w) for w in _shown_labels(cf)) else PREDATES_LABELS


def side_text(c: Comparison, side: Side) -> str:
    """What one tumour's side shows. A region missing from a measured tumour says so, so it is
    not read as a missing measurement, nor the other way round."""
    if side.display:
        return side.display
    if c.kind == "region" and not c.key.startswith(TOOL_KEY):
        if c.verdict == "only_in":
            return "no matching region"
        if c.verdict == "not_assessed":
            return "not assessed here"
        if c.verdict == "partly_overlapping":
            return "matches another region"
    return "not available"


def _counts(items: list[Comparison]) -> str:
    """Verdict counts. A tool that did not run or failed is named first ("not assessed in m"),
    so its absence is never read as "no events". Calls with different labels are counted apart."""
    whole = [c for c in items if c.key.startswith(TOOL_KEY)]
    unassessed = [s.label for c in whole for s in (c.a, c.b) if s.call == "not_assessed"]
    events = [
        c
        for c in items
        if c not in whole and (c.event or c.verdict in ("not_comparable", "not_assessed"))
    ]
    tally = Counter((c.verdict, c.only_in, c.confidence, status_note(c)) for c in events)
    parts: list[str] = []
    for verdict in VERDICT_WORDS:
        for (v, only_in, confidence, status), n in sorted(tally.items(), key=str):
            if v != verdict:
                continue
            word = VERDICT_WORDS[v] + (f" {only_in}" if only_in else "")
            marks = "; ".join(x for x in (confidence, status) if x)
            parts.append(f"{n} {word}" + (f" ({marks})" if marks else ""))
    counted = ", ".join(parts)
    if unassessed:
        named = " and ".join(dict.fromkeys(unassessed))
        return f"not assessed in {named}" + (f"; {counted}" if counted else "")
    return counted or NO_EVENTS[items[0].kind if items else "region"]


def _line(c: Comparison) -> str:
    word = VERDICT_WORDS[c.verdict] + (f" {c.only_in}" if c.only_in else "")
    both = f"{c.a.label}: {side_text(c, c.a)}; {c.b.label}: {side_text(c, c.b)}"
    marks = "; ".join(x for x in (c.confidence, status_note(c)) if x)
    tail = f" [{marks}]" if marks else ""
    return f"  {c.title}: {word}{tail} ({both})" + (f" - {c.reason}" if c.reason else "")


_VALUE_KINDS: dict[str, PrecisionKind] = {
    "ploidy": "ploidy",
    "fga": "fraction",
    "wgii": "wgii",
    "loh_fraction": "fraction",
    "homdel_fraction": "fraction",
    "aneuploidy_score": "count",
}


def difference_text(v: ValuePair) -> str:
    """A measured value's difference as the summary and the page show it, at the precision of
    the values themselves, as the chat shows it."""
    if v.difference is None or v.a is None or v.b is None:
        return "not available"
    kind = _VALUE_KINDS.get(v.key, "activity")
    if kind == "fraction" and v.difference and display(kind, abs(v.difference)) == "0%":
        return "less than 1%"
    return display_difference(kind, v.a, v.b)


def pair_quality_text(p: Pair) -> str:
    """The pair's input-quality line; an older comparison file (no line) reads as not run."""
    return p.quality or f"Input quality for this pair: {QUALITY_NOT_RUN_TEXT}"


def _pair_text(p: Pair, baseline: str | None) -> list[str]:
    mark = " (baseline)" if baseline == p.a else ""
    lines = [f"Comparison of {p.a}{mark} and {p.b}"]
    lines += [f"  Note: {c}" for c in p.caveats]
    lines.append(f"  {pair_quality_text(p)}")
    for kind, heading in KIND_WORDS.items():
        items = [c for c in p.comparisons if c.kind == kind]
        if kind == "wgd":
            lines += [_line(c) for c in items]
            continue
        lines.append(f"{heading}: {_counts(items)}")
        if kind == "region":
            shown = items  # every region, shared or not
        elif kind == "gene":
            shown = [
                c for c in items if c.key.startswith(TOOL_KEY) or ALTERED & {c.a.call, c.b.call}
            ]
        else:
            shown = [c for c in items if c.verdict != "shared"]
        lines += [_line(c) for c in shown]
    lines.append("Measured values (both shown with the difference; no same/different label):")
    for v in p.values:
        diff = difference_text(v)
        note = f" ({v.note})" if v.note else ""
        status = value_status_note(p, v)
        mark = f" [{status}]" if status else ""
        lines.append(
            f"  {v.title}{mark}: {p.a} {v.a_display}; {p.b} {v.b_display}; difference {diff}{note}"
        )
    return lines


def summary_text(cf: ComparisonFile) -> str:
    lines: list[str] = []
    for i, p in enumerate(cf.pairs):
        block = _pair_text(p, cf.baseline)
        if i == 0:
            block.insert(1, f"  {cf.relationship}")
            if has_old_labels(cf):
                block.insert(2, f"  {_old_labels_note(cf)}")
        lines += [*block, ""]
    if cf.evolution:
        lines += [*cf.evolution, ""]
    if cf.type_panel:
        lines += [*panel_lines(cf.type_panel), ""]
    if cf.subclonal:
        lines += [*subclonal_summary_lines(cf.subclonal), ""]
    return "\n".join(lines).rstrip() + "\n"


def read_comparison(path: Path) -> ComparisonFile:
    try:
        return ComparisonFile.model_validate_json(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, ValidationError, ValueError) as exc:
        raise CompareError(
            f"Cannot read {path.name} as a comparison ({type(exc).__name__}). "
            "Re-run `onca compare` to write it again."
        ) from exc


def made_by_onca_compare(folder: Path) -> bool:
    try:
        read_comparison(folder / "comparison.json")
    except CompareError:
        return False
    return True


def _cell(value: Any) -> str:
    if value is None:
        return ""
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, float):
        return repr(value)
    if isinstance(value, list | tuple):
        return ";".join(str(v) for v in value)
    return str(value)


def _within(path: Path, folder: Path) -> bool:
    return path == folder or path.is_relative_to(folder)


def check_out(cf: ComparisonFile, out: Path, set_file: Path | None = None) -> Path:
    """The resolved --out folder, or a CompareError when writing there could delete or
    overwrite anything onca compare did not write. The folder is replaced as a whole, so it
    must hold no input of this comparison and nothing but a previous comparison's own files."""
    target = out.resolve()
    for ref in cf.tumours:
        folder = Path(ref.results).resolve().parent
        if _within(folder, target):
            raise CompareError(
                f"{ref.label}: its folder {folder} (results.json and evidence) is inside "
                f"{out}, which onca compare would replace as a whole. Choose an --out outside "
                "every tumour's folder."
            )
        if _within(target, folder):
            raise CompareError(
                f"{out} is inside {ref.label}'s folder {folder}. onca compare never writes into "
                "a tumour's folder; choose another --out."
            )
    if set_file is not None and _within(set_file.resolve(), target):
        raise CompareError(
            f"The tumour-set file {set_file.name} is inside {out}, which onca compare would "
            "replace as a whole. Move the file or choose another --out."
        )
    if target.exists():
        if not (target.is_dir() and made_by_onca_compare(target)):
            raise CompareError(
                f"{out} exists and was not made by onca compare. Choose a new folder for --out."
            )
        extra = sorted(
            p.name
            for p in target.iterdir()
            if p.name not in OWN_ENTRIES
            and p.name.lower() not in OS_CLUTTER
            and not p.name.startswith("._")
        )
        if extra:
            raise CompareError(
                f"{out} holds files onca compare did not write ({', '.join(extra)}). It replaces "
                "the whole folder, so it will not write there; move them or choose another --out."
            )
    return target


def write_comparison(
    cf: ComparisonFile,
    tables: Mapping[str, list[dict[str, Any]]],
    out: Path,
    set_file: Path | None = None,
) -> Path:
    target = check_out(cf, out, set_file)

    def fill(tmp: Path) -> None:
        (tmp / "comparison.json").write_text(
            json.dumps(cf.model_dump(mode="json"), indent=2, ensure_ascii=False) + "\n",
            encoding="utf-8",
        )
        folder = tmp / "tables"
        folder.mkdir()
        for name, columns in TABLE_COLUMNS.items():
            with (folder / f"{name}.tsv").open("w", encoding="utf-8", newline="") as fh:
                writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
                writer.writerow(list(columns))
                for row in tables.get(name, []):
                    writer.writerow([_cell(row.get(k)) for k in columns])
        (folder / "columns.json").write_text(
            json.dumps(TABLE_COLUMNS, indent=2) + "\n", encoding="utf-8"
        )

    return write_directory(target, fill) / "comparison.json"
