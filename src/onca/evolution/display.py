"""How an evolution reading is shown: one line, an evidence table, next-event rows and the
report section. Shared by the report, the CLI and the figure so the wording never drifts."""

from __future__ import annotations

import re
from typing import Any

from onca.evolution.departures import COMMON_PREVALENCE, PathPlacement, Side, UncommonEvent
from onca.evolution.labels import UNTESTED_STATE
from onca.evolution.model import PathEvent
from onca.evolution.paths import load_evolution_paths
from onca.evolution.reading import TIMING_KEYS, EvolutionReading
from onca.evolution.registry import load_evolution_registry
from onca.validation_status import feature_validated
from onca.validation_wording import (
    NO_LABEL,
    UNTESTED_BADGE,
    label_words,
    short_label,
    supported,
)

NOT_RUN_TEXT = "evolution path not run"
RESEARCH_LINE = "Research inference, not treatment advice."
DRAFT_NOTE = "draft, awaiting approval"
QC_NOTE = "Not reliable for evolution conclusions (input quality fails)."
DRIVERS_NOTE = "Driver amplifications are not yet added to the evolution path."
# Harry's wording (2026-12-03; chance level added 2026-12-28, reworded
# 2026-12-30: kappa 0.335 implies 51%).
# Gain timing is not validated (2026-12-24): check 1w's truth
# (MutationTimeR) shares Onca's simplest-route assumption, so it cannot show a wrong history;
# GRITIC, which weighs other routes, agreed with Onca only at kappa 0.33.
# Harry's scope: one note under the evolution table (report, browser page) and one chat closing
# line when an answer cites a gain's timing.
GAIN_TIMING_CAVEAT = (
    "Gain timing assumes the simplest order of events, and another order may be the true one. "
    "GRITIC, a program that also weighs other orders, gave the same answer for 67% of the 348 "
    "gains in PCAWG whole genomes that both could place; chance alone would give the same "
    "answer for about half of them. This comparison is not one of the recorded checks behind the "
    "label."
)
GAIN_LOST_MARK = (
    "Gain timing was marked validated when this analysis was saved; it has since lost that mark."
)
TIMED = ("before", "after")


def gain_timing_note(r: EvolutionReading | None) -> str | None:
    """The note under the evolution table when it shows a gain timed against doubling."""
    if r is None or not any(e.kind == "gain" and e.label in TIMED for e in r.events):
        return None
    return GAIN_TIMING_CAVEAT


def lost_gain_mark(r: EvolutionReading | None) -> bool:
    """Whether a saved gain shows as validated though gain timing no longer is (analyses saved
    3 to 24 December 2026)."""
    was = (
        any(e.kind == "gain" and e.validated and e.labels is None for e in r.events) if r else False
    )
    return was and not feature_validated(TIMING_KEYS["gain"])


EXPLORATORY = "exploratory"
AMBIGUOUS_NOT_VALIDATED = "ambiguous; not validated"
# What makes an event count: its saved ``validated`` flag, which the labels do not change.
# The check is of a kind of event across many tumours, never of this tumour's own events.
PASSED_CHECK = "timing of a kind that has passed an independent check"
WAS_VALIDATED = "timing marked validated when the analysis was saved"  # before the two labels
SECTION_TITLE = "Evolution path"
DEPARTURES_LIST_HEADING = (
    "Timing unlike its type (including kinds of timing that no passed independent check covers):"
)
OLD_DEPARTURES_LIST_HEADING = (
    "Timing unlike its type (including timing not marked validated when the analysis was saved):"
)
VS_DOUBLING = {
    "before": "before doubling",
    "after": "after doubling",
    "ambiguous": "ambiguous",
    "present": "present",
}
_KIND_WORDS = {"loss": "loss", "gain": "gain", "loh": "LOH", "amplification": "amplification"}


def is_old_reading(r: EvolutionReading) -> bool:
    """Whether the reading was saved before the two labels, when "validated" did not mean an
    independent check: by its arm events, or by its analysis when it has none."""
    arm_events = [e for e in r.events if e.kind != "amplification"]
    return any(e.labels is None for e in arm_events) if arm_events else r.is_from_old_analysis


def counted_basis(is_old: bool) -> str:
    """What the timing of the counted events has behind it."""
    return WAS_VALIDATED if is_old else PASSED_CHECK


def counting_only(is_old: bool) -> str:
    return f"counting only events with {counted_basis(is_old)}"


_BASIS = f"(?:{re.escape(PASSED_CHECK)}|{re.escape(WAS_VALIDATED)})"
# Each wording of what the counted events have behind them -> the same without it.
_WITHOUT_BASIS = (
    (re.compile(rf" (?:has|have) {_BASIS} and (counts?)\b"), r" \1"),
    (re.compile(r": (?:its|their) timing was marked validated when the analysis was saved"), ""),
    (re.compile(rf"\bcounting only events with {_BASIS}"), "counting only some events"),
    (re.compile(rf" does not have {_BASIS}"), " does not count"),
    (re.compile(rf" has {_BASIS}"), " counts"),
)


def without_basis(text: str) -> str:
    """An evolution line without what the timing of its counted events has behind it: the model is
    told which events count, and only Onca says why."""
    for pattern, said in _WITHOUT_BASIS:
        text = pattern.sub(said, text)
    return text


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
        # The message may already name the section ("Evolution path not available: ...").
        if r.message.startswith(SECTION_TITLE):
            return r.message
        return f"Evolution path: {r.message}"
    n, k = len(r.events), sum(1 for e in r.events if e.counts and e.label in TIMED)
    is_old = is_old_reading(r)
    basis = counted_basis(is_old)
    if k and is_old:
        said = ("counts: its timing was") if k == 1 else ("count: their timing was")
        return (
            f"Evolution path: placed on the TCGA {r.cancer_type} path "
            f"({k} of its {_plural(n, 'event')} {said} "
            "marked validated when the analysis was saved)"
        )
    if k:
        verbs = ("has", "counts") if k == 1 else ("have", "count")
        return (
            f"Evolution path: placed on the TCGA {r.cancer_type} path "
            f"({k} of its {_plural(n, 'event')} {verbs[0]} {basis} and {verbs[1]})"
        )
    why = "no chromosome arm could be called" if no_arm_called(r) else "no events called"
    if n:
        why = (
            f"its 1 event does not have {basis}"
            if n == 1
            else f"none of its {n} events has {basis}"
        )
    return (
        f"Evolution path: compared with the TCGA {r.cancer_type} path but not placed on it ({why})"
    )


def label_validated(e: PathEvent) -> bool:
    """Whether the event's label is shown as validated: its kind passed its check and its allele
    state is inside what that check tested (gains above major 3-4 count but carry a caveat)."""
    return e.validated and e.reason != UNTESTED_STATE


def event_badge(e: PathEvent) -> str:
    """The event's independent-evidence label (both labels are under the table), or the old
    status in a reading saved before the labels."""
    if e.labels is not None and not (e.validated and e.reason == UNTESTED_STATE):
        return short_label(e.labels)
    if e.label == "ambiguous":
        return "ambiguous" if e.validated else AMBIGUOUS_NOT_VALIDATED
    if e.validated and e.reason == UNTESTED_STATE:
        return UNTESTED_BADGE
    return "validated" if e.validated else "not validated"


def event_label(e: PathEvent) -> str:
    """Both of the event's labels, or that no check covers its allele state; "" in a reading
    saved before the labels."""
    if e.labels is None:
        return ""
    return UNTESTED_BADGE if e.validated and e.reason == UNTESTED_STATE else e.labels


def badged_name(e: PathEvent) -> str:
    """ "13q loss (independent evidence: not tested)": the event's name with its badge, unless
    the badge needs no remark."""
    badge = event_badge(e)
    return event_name(e.event_id) + ("" if supported(badge) else f" ({badge})")


_LABEL_NAMES = {
    "gain": "gain timing",
    "loss": "loss timing",
    "loh": "copy-neutral LOH timing",
    "amplification": "amplification calls",
}


def labels_note(r: EvolutionReading | None) -> str | None:
    """The line under the evolution table that gives both labels of each kind of event in it;
    None for a reading saved before the labels."""
    kinds: dict[str, list[str]] = {}
    for e in r.events if r is not None else []:
        if e.labels is not None and (name := _LABEL_NAMES[e.kind]) not in kinds.get(e.labels, []):
            kinds.setdefault(e.labels, []).append(name)
    if not kinds:
        return None
    parts = [f"{', '.join(names)}: {words}" for words, names in kinds.items()]
    return f"Labels for {'. For '.join(parts)}."


def table_notes(r: EvolutionReading | None) -> list[str]:
    """The notes under the evolution table."""
    lost = GAIN_LOST_MARK if lost_gain_mark(r) else None
    return [n for n in (labels_note(r), gain_timing_note(r), lost) if n is not None]


DIFFERS_UNAVAILABLE = (
    "How this tumour differs: not available for analyses saved before this feature; "
    "re-run the analysis to see it."
)


def _pct(x: float) -> int:
    return round(x * 100)


def _own_event(r: EvolutionReading, event_id: str, kind: str) -> PathEvent | None:
    return next((e for e in r.events if e.event_id == event_id and e.kind == kind), None)


def _own_badge(r: EvolutionReading, event_id: str, kind: str) -> str:
    e = _own_event(r, event_id, kind)
    return event_badge(e) if e is not None else NO_LABEL


def differs_heading(r: EvolutionReading) -> str | None:
    """None unless the reading is placed and carries its saved departures."""
    d = r.departures
    if r.status != "placed" or d is None:
        return None
    return f"How this tumour differs from doubled TCGA {d.cancer_type} (n = {d.n_doubled})"


def differs_source(r: EvolutionReading) -> str | None:
    """The line under the heading: what the type is (Onca's reading of TCGA) and which paths
    version it came from. None whenever there is no heading."""
    d = r.departures
    if differs_heading(r) is None or d is None:
        return None
    return f"Compared with Onca's reading of TCGA (paths version {d.paths_version})."


def _plural(n: int, word: str) -> str:
    return f"{n} {word}" if n == 1 else f"{n} {word}s"


def _nothing_can_count(r: EvolutionReading) -> bool:
    """The tumour has arm events, and none of them has a validated label."""
    arm_events = [e for e in r.events if e.kind != "amplification"]
    return bool(arm_events) and not any(label_validated(e) for e in arm_events)


def no_arm_called(r: EvolutionReading) -> bool:
    """The saved departures show that no arm could be called: there is no arm event, and every
    event of the type's path is "not assessed"."""
    d = r.departures
    if d is None or not d.path_events or any(e.kind != "amplification" for e in r.events):
        return False
    return all(p.status == "not_assessed" for p in d.path_events)


def validated_departure_counts(r: EvolutionReading) -> tuple[int, int] | None:
    """(validated timing departures, validated uncommon events); None without saved departures,
    when no arm could be called, or when no arm event has a validated label (nothing could count,
    so 0 would mislead)."""
    d = r.departures
    if r.status != "placed" or d is None or no_arm_called(r) or _nothing_can_count(r):
        return None

    def validated(event_id: str, kind: str) -> bool:
        e = _own_event(r, event_id, kind)
        return e is not None and label_validated(e)

    return (
        sum(1 for x in d.timing_unlike if validated(x.event_id, x.kind)),
        sum(1 for x in d.uncommon if validated(x.event_id, x.kind)),
    )


def differs_summary(r: EvolutionReading) -> str | None:
    if r.status == "placed" and no_arm_called(r):
        return (
            "Timing departures and uncommon events are not counted, because no chromosome arm "
            "could be called"
        )
    if r.status == "placed" and r.departures is not None and _nothing_can_count(r):
        return (
            "Timing departures and uncommon events are not counted, because no arm event of this "
            f"tumour has {counted_basis(is_old_reading(r))}"
        )
    counts = validated_departure_counts(r)
    if counts is None:
        return None
    k, m = counts
    counted = counting_only(is_old_reading(r))
    return f"{_plural(k, 'timing departure')}, {_plural(m, 'uncommon event')} ({counted})"


def tier_text(fraction: float, ci_low: float, ci_high: float, n_timed: int, side: str) -> str:
    """ "after in 82% (69-90%, n = 50)": how the cancer type times one event."""
    return f"{side} in {_pct(fraction)}% ({_pct(ci_low)}-{_pct(ci_high)}%, n = {n_timed})"


def prevalence_text(u: UncommonEvent, r: EvolutionReading) -> str:
    d = r.departures
    assert d is not None
    return f"in {_pct(u.prevalence)}% of {d.n_doubled} doubled TCGA {d.cancer_type} tumours"


def departure_rows(r: EvolutionReading) -> list[dict[str, str]]:
    d = r.departures
    if r.status != "placed" or d is None:
        return []
    return [
        {
            "event": event_name(x.event_id),
            "this_tumour": VS_DOUBLING[x.label],
            "type_text": tier_text(x.fraction, x.ci_low, x.ci_high, x.n_timed, x.type_tier),
            "badge": _own_badge(r, x.event_id, x.kind),
        }
        for x in d.timing_unlike
    ]


def uncommon_rows(r: EvolutionReading) -> list[dict[str, str]]:
    d = r.departures
    if r.status != "placed" or d is None:
        return []
    return [
        {
            "event": event_name(x.event_id),
            "type_text": prevalence_text(x, r),
            "badge": _own_badge(r, x.event_id, x.kind),
        }
        for x in d.uncommon
    ]


def matches_line(r: EvolutionReading) -> str | None:
    d = r.departures
    if r.status != "placed" or d is None or not d.matches:
        return None
    matched = [e for e in r.events if e.event_id in d.matches and e.label in TIMED]
    badges = {event_badge(e) for e in matched}
    # One badge shared by every event is said once, at the end.
    shared = badges.pop() if len(badges) == 1 and all(e.labels for e in matched) else None
    groups: dict[str, list[str]] = {}
    for e in matched:
        name = event_name(e.event_id) if shared is not None else badged_name(e)
        groups.setdefault(e.label, []).append(name)
    if not groups:
        return None
    parts = [f"{', '.join(names)} ({VS_DOUBLING[label]})" for label, names in groups.items()]
    tail = "" if shared is None or supported(shared) else f". Timing: {shared}"
    return f"Matches its type: {'; '.join(parts)}{tail}"


def _arms_with(events: list[PathPlacement], *statuses: str) -> list[str]:
    return [p.event_id.rsplit("_", 1)[0] for p in events if p.status in statuses]


def _timing_note(r: EvolutionReading, kind: str) -> str:
    """The bracket after "gains" or "losses" when their timing needs a remark: from the reading's
    own events, or from today's record when it has none of the kind (in old words for an old
    reading)."""
    own = [e for e in r.events if e.kind == kind]
    if own and all(e.labels is None for e in own):
        return "" if any(e.validated for e in own) else " (not validated)"
    if not own and is_old_reading(r):
        return "" if feature_validated(TIMING_KEYS[kind]) else " (not validated)"
    words = short_label(next((e.labels for e in own if e.labels), label_words(TIMING_KEYS[kind])))
    return "" if supported(words) else f" (timing: {words})"


def placement_lines(r: EvolutionReading) -> list[str]:
    d = r.departures
    if r.status != "placed" or d is None:
        return []
    out = []
    sides: tuple[Side, ...] = ("after", "before")
    for kind in ("gain", "loss"):
        for side in sides:
            common = [
                p
                for p in d.path_events
                if p.kind == kind and p.type_tier == side and p.prevalence >= COMMON_PREVALENCE
            ]
            if not common:
                continue
            has = _arms_with(common, "same_side")
            note = _timing_note(r, kind)
            noun = "losses" if kind == "loss" else "gains"
            line = f"Of {d.cancer_type}'s common {side}-doubling {noun}{note}"
            line += f", this tumour has {len(has)} of {len(common)} timed {side} doubling"
            line += f" ({', '.join(has)})" if has else ""
            if unclear := _arms_with(common, "ambiguous", "other_side"):
                other = "before" if side == "after" else "after"
                line += f"; {len(unclear)} present, but timed {other} doubling or unclear"
                line += f" ({', '.join(unclear)})"
            if unknown := _arms_with(common, "not_assessed"):
                line += f"; {len(unknown)} not assessed, arm not called ({', '.join(unknown)})"
            out.append(f"{line}.")
    return out


def evidence_table_rows(r: EvolutionReading | None) -> list[dict[str, str]]:
    if r is None:
        return []
    return [
        {
            "event": event_name(e.event_id),
            "vs_doubling": VS_DOUBLING[e.label],
            "badge": event_badge(e),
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
    tumours of the type), not a forecast. Only events whose timing in the type is
    clearly after doubling are listed (paths.confident_timing)."""
    text = (
        f"Events that this tumour lacks and that doubled TCGA {r.cancer_type} tumours have, "
        "clearly timed after doubling there, most common first"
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


def differs_markdown(r: EvolutionReading) -> list[str]:
    """The subsection between the notes and the evidence table."""
    if r.status != "placed":
        return []
    heading = differs_heading(r)
    if heading is None:
        return [DIFFERS_UNAVAILABLE, ""]
    lines = [f"### {heading}", "", f"{differs_source(r)}", "", f"{differs_summary(r)}", ""]
    if rows := departure_rows(r):
        # The summary counts only some events; the list also shows the others.
        counted_only = differs_summary(r) is not None
        full = OLD_DEPARTURES_LIST_HEADING if is_old_reading(r) else DEPARTURES_LIST_HEADING
        lines += [full if counted_only else "Timing unlike its type:", ""]
        lines += [
            f"- {x['event']}: {x['this_tumour']} in this tumour ({x['badge']}); "
            f"its type: {x['type_text']}"
            for x in rows
        ] + [""]
    if urows := uncommon_rows(r):
        lines += ["Uncommon in its type:", ""]
        lines += [f"- {x['event']}: {x['type_text']} ({x['badge']})" for x in urows] + [""]
    if m := matches_line(r):
        lines += [m, ""]
    if pl := placement_lines(r):
        lines += [*pl, ""]
    return lines


def differs_cli_line(r: EvolutionReading) -> str | None:
    d = r.departures
    summary = differs_summary(r)
    if d is None or summary is None:
        return None
    return f"Differs from TCGA {d.cancer_type}: {summary[0].lower()}{summary[1:]}"


def evolution_markdown(r: EvolutionReading | None) -> list[str]:
    """The report section, heading included. RESEARCH_LINE appears exactly once."""
    lines = [f"## {SECTION_TITLE}", "", evolution_line(r), ""]
    if r is not None:
        if extra := evolution_notes(r):
            lines += [f"Note: {n}" for n in extra] + [""]
        lines += differs_markdown(r)
        if rows := evidence_table_rows(r):
            lines += [*_table_markdown(rows), ""]
            for note in table_notes(r):
                lines += [f"Note: {note}", ""]
        if nxt := next_event_rows(r):
            lines += [f"{next_events_heading(r)}:", ""]
            lines += [f"- {next_event_sentence(r, x)}" for x in nxt] + [""]
        if r.context:
            lines += ["Published context:", ""] + [f"- {c}" for c in r.context] + [""]
    lines += [RESEARCH_LINE, ""]
    return lines
