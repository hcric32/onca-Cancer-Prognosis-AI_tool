"""Local evidence lookups for chat (wider-chat spec §4).

Each result is a typed, closed model built field by field from the evidence bundle; every
number in it is registered as a value slot (`e<n>:...`) that grounding fills locally,
including the numbers inside Onca-written text (rules, sensitivity points, parameter values),
which leave as that text with `{e<n>:...}` slots in place of the numbers. Tool messages and
table rows that name segments never leave."""

from __future__ import annotations

import difflib
import re
from itertools import pairwise
from typing import Literal

from pydantic import BaseModel, ConfigDict

from onca.agent.grounding import has_model_number
from onca.agent.pseudonyms import Pseudonyms
from onca.agent.summaries import (
    FAILED_REASON,
    SKIPPED_REASON,
    RefStatus,
    Value,
    differs_values,
    outbound_reading,
)
from onca.agent.support_talk import model_lines
from onca.evidence.explain import (
    finding_row,
    has_labels,
    margin_kind,
    readable_point,
    saved_label,
    validation_word,
)
from onca.evidence.model import EvidenceBundle, Sensitivity, param_text
from onca.evolution.display import (
    DIFFERS_UNAVAILABLE,
    NOT_RUN_TEXT,
    VS_DOUBLING,
    cohort_text,
    departure_rows,
    differs_heading,
    differs_source,
    differs_summary,
    event_name,
    evidence_table_rows,
    evolution_notes,
    next_event_rows,
    uncommon_rows,
    without_basis,
)
from onca.evolution.reading import EvolutionReading
from onca.genome import AUTOSOMES
from onca.precision import Kind, display
from onca.validation_wording import NO_CHECK, NO_RESULT, varies, weak_for_model

CHROMOSOMES: tuple[str, ...] = (*AUTOSOMES, "X")


class ToolInputError(Exception):
    """The lookup was asked for something that does not exist; the message is Onca text."""


class _Closed(BaseModel):
    model_config = ConfigDict(extra="forbid")


class SensitivityOut(_Closed):
    status: Literal["holds", "changes", "not_checked"]
    tested: list[str]
    changed_at: list[str]
    not_applicable: list[str]
    note: str | None


class EvidenceOut(_Closed):
    ref: str
    tumour: str | None
    finding: str
    title: str
    tool: str
    status: str
    reason: str | None
    call: str | None
    rule: str
    citation: str
    weak: dict[str, list[str]]  # as AnalysisSummary.weak: this result, or nothing
    borderline: bool | None
    side: Literal["above", "below", "at"] | None
    sensitivity: SensitivityOut
    parameter_overrides: dict[str, str]
    arm: str | None = None
    genes: list[str] = []
    values: dict[str, str]


class ArmOut(_Closed):
    arm: str
    call: str
    borderline: bool | None


class RegionOut(_Closed):
    region: str
    type: str
    genes: list[str]


class GeneOut(_Closed):
    symbol: str
    state: str
    arm: str | None


class ChromosomeOut(_Closed):
    ref: str
    tumour: str | None
    chromosome: str
    arms: list[ArmOut]
    regions: list[RegionOut]
    genes: list[GeneOut]
    values: dict[str, str]


class EvolutionEventOut(_Closed):
    event: str
    vs_doubling: str
    reason: str | None


class NextEventOut(_Closed):
    event: str
    percent: str  # a {slot}: the number is filled locally
    n: str  # a {slot}
    exploratory: bool


class EvolutionOut(_Closed):
    ref: str
    message: str
    cohort: str
    events: list[EvolutionEventOut]
    next_events: list[NextEventOut]
    notes: list[str]
    differs: list[str]
    weak: dict[str, list[str]] = {}  # as AnalysisSummary.weak
    values: dict[str, str]


_REASON = {"failed": FAILED_REASON, "skipped": SKIPPED_REASON}
_WITHHELD = "This value was withheld; the reason is in the local results only."
# A run of characters holding a digit ("45%", "4.01", "100,000", "chr8:1,234-5,678", "0-39");
# light punctuation at either end is left in the text.
_NUMBER_RUN = re.compile(r"[A-Za-z0-9_.,:%+\-]*[0-9][A-Za-z0-9_.,:%+\-]*")
_EDGE = ".,:;"


def _float(row: dict[str, object] | None, key: str) -> float | None:
    try:
        return float(row[key]) if row is not None and row.get(key) not in (None, "") else None  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return None


def _mb(start: float, end: float) -> str:
    return f"{start / 1e6:.1f}-{end / 1e6:.1f} Mb"


def _arm_of(bundle: EvidenceBundle, chromosome: str, position: float) -> str | None:
    for row in bundle.tables.get("arms", []):
        lo, hi = _float(row, "start"), _float(row, "end")
        if (
            row.get("chromosome") == chromosome
            and lo is not None
            and hi is not None
            and lo <= position <= hi
        ):
            return str(row["arm"])
    return None


def chromosome_measures(bundle: EvidenceBundle, chromosome: str) -> dict[str, float | int | None]:
    """Per-chromosome measures from the segments table: covered bases, the share altered
    (gain or loss against the baseline), the share with LOH (None without allele data), and
    breakpoints (neighbouring segments whose rounded total copy number differs)."""
    rows = sorted(
        (r for r in bundle.tables.get("segments", []) if r.get("chromosome") == chromosome),
        key=lambda r: float(r["start"]),
    )
    covered = sum(int(float(r["length_bp"])) for r in rows)
    altered = sum(int(float(r["length_bp"])) for r in rows if r.get("state") in ("gain", "loss"))
    loh_known = [r for r in rows if r.get("loh") in ("true", "false")]
    loh = sum(int(float(r["length_bp"])) for r in loh_known if r["loh"] == "true")
    cns = [round(float(r["total_cn"])) for r in rows]
    return {
        "covered_bp": covered,
        "altered_fraction": altered / covered if covered else None,
        "loh_fraction": (loh / covered if covered else None) if loh_known else None,
        "breakpoints": sum(1 for x, y in pairwise(cns) if x != y),
    }


class Lookups:
    def __init__(self, pseudonyms: Pseudonyms) -> None:
        self.pseudonyms = pseudonyms
        self.values: dict[str, Value] = {}
        self.ref_status: dict[str, RefStatus] = {}
        self._n = 0
        self._tools: tuple[str, ...] = ()  # the tools behind the lookup being built

    def _open(
        self,
        name: str,
        validated: bool,
        tools: tuple[str, ...] = (),
        *,
        labels: str = "",
    ) -> tuple[str, str]:
        """Start a lookup. Its result and every value put until the next `_open` record
        `tools`."""
        self._n += 1
        self._tools = tools
        ref = self.pseudonyms.result_ref(f"lookup-{self._n}")
        self.ref_status[ref] = RefStatus(
            validated=validated,
            labels=labels,
            exploratory=False,
            name=name,
            tools=tools,
        )
        return f"e{self._n}:", ref

    def put(
        self,
        out: dict[str, str],
        vid: str,
        shown: str,
        *,
        name: str,
        validated: bool,
        labels: str = "",
        descriptive: bool = False,
        exploratory: bool = False,
        tools: tuple[str, ...] | None = None,
    ) -> None:
        """Record a value; its tools are `tools`, else those of the lookup being built."""
        self.values[vid] = Value(
            id=vid,
            display=shown,
            validated=validated,
            labels=labels,
            result_id="",
            name=name,
            descriptive=descriptive,
            exploratory=exploratory,
            tools=self._tools if tools is None else tools,
        )
        out[vid] = shown

    def prefix_new_names(self, before_values: set[str], before_refs: set[str], where: str) -> None:
        """Say where each value and result added since the snapshot came from (a run, a
        tumour): their closing-line names are local text, never sent."""
        for vid in set(self.values) - before_values:
            v = self.values[vid]
            self.values[vid] = v.model_copy(update={"name": f"{where}: {v.name}"})
        for ref in set(self.ref_status) - before_refs:
            st = self.ref_status[ref]
            self.ref_status[ref] = st.model_copy(update={"name": f"{where}: {st.name}"})

    def slot_text(self, out: dict[str, str], base: str, text: str, *, name: str) -> str:
        """Onca-written `text` with each number replaced by a descriptive slot `{base<i>}`
        showing the number exactly as Onca's precision table (display, param_text) wrote it.
        Tokens a claim may carry as written (8q, CX3, panel gene symbols, genome builds) stay.
        The text filled locally is exactly `text`."""
        n = 0

        def slot(m: re.Match[str]) -> str:
            nonlocal n
            token = m.group(0)
            core = token.strip(_EDGE)
            if not core or not has_model_number(core):
                return token
            lead = token[: len(token) - len(token.lstrip(_EDGE))]
            tail = token[len(token.rstrip(_EDGE)) :]
            n += 1
            vid = f"{base}{n}"
            self.put(out, vid, core, name=name, validated=True, descriptive=True)
            return f"{lead}{{{vid}}}{tail}"

        return _NUMBER_RUN.sub(slot, text)

    def _sensitivity(
        self, out: dict[str, str], p: str, s: Sensitivity, title: str
    ) -> SensitivityOut:
        """Each sensitivity point as Onca's text with its value slotted; a point listed under
        changed_at reuses the slot it has under tested."""
        seen: dict[str, str] = {}

        def points(field: str, labels: list[str]) -> list[str]:
            shown: list[str] = []
            for i, label in enumerate(labels, start=1):
                if label not in seen:
                    text = readable_point(label)
                    seen[label] = self.slot_text(
                        out, f"{p}{field}.{i}.", text, name=f"{title}: {field}"
                    )
                shown.append(seen[label])
            return shown

        return SensitivityOut(
            status=s.status,
            tested=points("tested", s.tested),
            changed_at=points("changed_at", s.changed_at),
            not_applicable=points("not_applicable", s.not_applicable),
            note=None if s.note is None else self.slot_text(out, f"{p}note.", s.note, name=title),
        )

    def _mark_exploratory(self, before_v: set[str], before_r: set[str]) -> None:
        """Mark every value and result added since the snapshot as exploratory (a re-run's)."""
        for vid in set(self.values) - before_v:
            self.values[vid] = self.values[vid].model_copy(update={"exploratory": True})
        for ref in set(self.ref_status) - before_r:
            self.ref_status[ref] = self.ref_status[ref].model_copy(update={"exploratory": True})

    def evidence(
        self,
        bundle: EvidenceBundle,
        finding: str,
        *,
        tumour: str | None = None,
        exploratory: bool = False,
    ) -> EvidenceOut:
        before_v, before_r = set(self.values), set(self.ref_status)
        out = self._evidence(bundle, finding, tumour=tumour)
        if exploratory:
            self._mark_exploratory(before_v, before_r)
        return out

    def _evidence(
        self, bundle: EvidenceBundle, finding: str, *, tumour: str | None = None
    ) -> EvidenceOut:
        by_id = {f.id: f for f in bundle.findings}
        f = by_id.get(finding)
        if f is None:
            near = difflib.get_close_matches(finding, list(by_id), n=5, cutoff=0.5)
            raise ToolInputError(
                f"No such finding {finding!r}." + (f" Nearest: {', '.join(near)}." if near else "")
            )
        is_ok = f.status == "ok"
        validated, labels = f.validation.validated, saved_label(f) if is_ok else NO_RESULT
        prefix, ref = self._open(f.title, validated, (f.tool,), labels=labels)
        values: dict[str, str] = {}
        p = f"{prefix}{f.id}."
        units: Kind = margin_kind(f.margin_units)
        if f.status == "ok":
            if f.value is not None and not isinstance(f.value, bool):
                self.put(
                    values, p + "value", f.display, name=f.title, validated=validated, labels=labels
                )
            if f.threshold is not None:
                self.put(
                    values,
                    p + "threshold",
                    display(units, f.threshold),
                    name=f"{f.title}: cutoff",
                    validated=True,
                    descriptive=True,
                )
            if f.margin is not None:
                self.put(
                    values,
                    p + "margin",
                    display(units, abs(f.margin)),
                    name=f"{f.title}: margin",
                    validated=validated,
                    labels=labels,
                )
            if f.borderline_margin is not None:
                self.put(
                    values,
                    p + "borderline_margin",
                    display(units, f.borderline_margin),
                    name=f"{f.title}: borderline margin",
                    validated=True,
                    descriptive=True,
                )
        arm: str | None = None
        genes: list[str] = []
        row = finding_row(f, bundle, "arms")
        if row is not None:
            for col in ("gained_fraction", "lost_fraction", "covered_fraction"):
                if (x := _float(row, col)) is not None:
                    self.put(
                        values,
                        p + col,
                        display("fraction", x),
                        name=f"{f.title}: {col.replace('_', ' ')}",
                        validated=validated,
                        labels=labels,
                    )
            if (x := _float(row, "weighted_cn")) is not None:
                self.put(
                    values,
                    p + "weighted_cn",
                    display("copy_number", x),
                    name=f"{f.title}: mean copy number",
                    validated=validated,
                    labels=labels,
                )
        row = finding_row(f, bundle, "genes")
        if row is not None:
            for col in ("min_cn", "copy_number"):
                if (x := _float(row, col)) is not None:
                    self.put(
                        values,
                        p + col,
                        display("copy_number", x),
                        name=f"{f.title}: {col.replace('_', ' ')}",
                        validated=validated,
                        labels=labels,
                    )
            lo, hi = _float(row, "start"), _float(row, "end")
            if lo is not None and hi is not None:
                chrom = str(row["chromosome"])
                self.put(
                    values,
                    p + "position",
                    f"chr{chrom}:{_mb(lo, hi)}",
                    name=f"{f.title}: position",
                    validated=True,
                    descriptive=True,
                )
                arm = _arm_of(bundle, chrom, lo)
        row = finding_row(f, bundle, "regions")
        if row is not None:
            lo, hi = _float(row, "start"), _float(row, "end")
            if lo is not None and hi is not None:
                self.put(
                    values,
                    p + "position",
                    f"chr{row['chromosome']}:{_mb(lo, hi)}",
                    name=f"{f.title}: position",
                    validated=True,
                    descriptive=True,
                )
                self.put(
                    values,
                    p + "length",
                    display("megabases", hi - lo + 1),
                    name=f"{f.title}: length",
                    validated=True,
                    descriptive=True,
                )
            if (x := _float(row, "peak_cn")) is not None:
                self.put(
                    values,
                    p + "peak_cn",
                    display("copy_number", x),
                    name=f"{f.title}: peak copy number",
                    validated=validated,
                    labels=labels,
                )
            genes = [g for g in str(row.get("genes") or "").split(";") if g]
        side: Literal["above", "below", "at"] | None = None
        if f.margin is not None:
            side = "above" if f.margin > 0 else "below" if f.margin < 0 else "at"
        overrides: dict[str, str] = {}
        for k, v in f.source.params.items():
            vid = f"{p}param.{k}"
            self.put(
                values,
                vid,
                param_text(k, v),
                name=f"{f.title}: {k}",
                validated=True,
                descriptive=True,
            )
            overrides[k] = f"{{{vid}}}"
        return EvidenceOut(
            ref=ref,
            tumour=tumour,
            finding=f.id,
            title=self.slot_text(values, f"{p}title.", f.title, name=f.title),
            tool=f.tool,
            status=f.status,
            reason=_REASON.get(f.status, _WITHHELD if f.status == "withheld" else None),
            call=f.call,
            rule=self.slot_text(values, f"{p}rule.", f.rule, name=f"{f.title}: rule"),
            citation=self.slot_text(
                values, f"{p}citation.", f.source.citation, name=f"{f.title}: source"
            ),
            weak=weak_for_model([(ref, validation_word(f))] if is_ok else []),
            borderline=f.borderline,
            side=side,
            sensitivity=self._sensitivity(values, p, f.sensitivity, f.title),
            parameter_overrides=overrides,
            arm=arm,
            genes=genes,
            values=values,
        )

    def chromosome(
        self,
        bundle: EvidenceBundle,
        chromosome: str,
        *,
        tumour: str | None = None,
        exploratory: bool = False,
    ) -> ChromosomeOut:
        before_v, before_r = set(self.values), set(self.ref_status)
        out = self._chromosome(bundle, chromosome, tumour=tumour)
        if exploratory:
            self._mark_exploratory(before_v, before_r)
        return out

    def _chromosome(
        self, bundle: EvidenceBundle, chromosome: str, *, tumour: str | None = None
    ) -> ChromosomeOut:
        c = chromosome.removeprefix("chr").upper()
        if c not in CHROMOSOMES:
            raise ToolInputError(f"No such chromosome {chromosome!r}; use 1-22 or X.")
        labels = NO_CHECK if has_labels(bundle) else ""
        prefix, ref = self._open(f"Chromosome {c} measures", False, labels=labels)
        values: dict[str, str] = {}
        m = chromosome_measures(bundle, c)
        p = f"{prefix}chr{c}."
        for key, kind in (
            ("altered_fraction", "fraction"),
            ("loh_fraction", "fraction"),
            ("breakpoints", "count"),
        ):
            x = m[key]
            if x is not None:
                self.put(
                    values,
                    p + key,
                    display(kind, x),  # type: ignore[arg-type]
                    name=f"Chromosome {c}: {key.replace('_', ' ')}",
                    validated=False,
                    labels=labels,
                )
        arms = [
            ArmOut(
                arm=str(r["arm"]),
                call=str(r["call"]),
                borderline=r.get("borderline") == "true" if r.get("borderline") else None,
            )
            for r in bundle.tables.get("arms", [])
            if r.get("chromosome") == c
        ]
        regions: list[RegionOut] = []
        for r in bundle.tables.get("regions", []):
            if r.get("chromosome") != c:
                continue
            rid = str(r["region_id"])
            lo, hi = _float(r, "start"), _float(r, "end")
            if lo is not None and hi is not None:
                self.put(
                    values,
                    f"{p}{rid}.position",
                    f"chr{c}:{_mb(lo, hi)}",
                    name=f"Region {rid}: position",
                    validated=True,
                    descriptive=True,
                )
            regions.append(
                RegionOut(
                    region=f"region:{rid}",
                    type=str(r["type"]),
                    genes=[g for g in str(r.get("genes") or "").split(";") if g],
                )
            )
        genes = [
            GeneOut(
                symbol=str(r["symbol"]),
                state=str(r["state"]),
                arm=_arm_of(bundle, c, float(r["start"])),
            )
            for r in bundle.tables.get("genes", [])
            if r.get("chromosome") == c and r.get("state") not in ("neutral", "not_covered")
        ]
        return ChromosomeOut(
            ref=ref,
            tumour=tumour,
            chromosome=c,
            arms=arms,
            regions=regions,
            genes=genes,
            values=values,
        )

    def evolution(self, reading: EvolutionReading | None, *, labelled: bool) -> EvolutionOut:
        """The evolution-path reading: each event's timing label and reason, and the exploratory
        next-event shares. ``labelled``: the analysis was saved with the two labels. Onca-written
        text only; numbers travel as slots, no sample label."""
        reading = outbound_reading(reading)
        prefix, ref = self._open(
            "Evolution path", False, labels=varies("event") if labelled else ""
        )
        values: dict[str, str] = {}
        if reading is None:
            return EvolutionOut(
                ref=ref,
                message=NOT_RUN_TEXT,
                cohort="",
                events=[],
                next_events=[],
                notes=[],
                differs=[],
                values=values,
            )
        p = f"{prefix}evolution."
        name = "Evolution path"
        events = []
        for e, row in zip(reading.events, evidence_table_rows(reading), strict=True):
            reason = (
                self.slot_text(values, f"{p}{e.event_id}.reason.", row["note"], name=name)
                if row["note"]
                else None
            )
            events.append(
                EvolutionEventOut(
                    event=row["event"],
                    vs_doubling=VS_DOUBLING[e.label],
                    reason=reason,
                )
            )
        nexts = []
        for row, n in zip(next_event_rows(reading), reading.next_events, strict=True):
            base = f"{p}next.{n.event_id}."
            self.put(
                values,
                base + "percent",
                f"{row['percent']:g}%",
                name=f"Evolution path: next event {row['event']}",
                validated=False,
                labels=NO_CHECK if labelled else "",
                exploratory=True,
            )
            self.put(
                values,
                base + "n",
                str(row["n"]),
                name=f"Evolution path: doubled tumours behind {row['event']}",
                validated=False,
                exploratory=True,
                descriptive=True,
            )
            nexts.append(
                NextEventOut(
                    event=row["event"],
                    percent=f"{{{base}percent}}",
                    n=f"{{{base}n}}",
                    exploratory=reading.next_events_exploratory,
                )
            )
        differs = self._differs(values, p, reading)
        # Each event under the id of its value in the summary, then this lookup's own values.
        weak = [
            (f"evolution.label.{e.event_id}", row["badge"])
            for e, row in zip(reading.events, evidence_table_rows(reading), strict=True)
        ]
        weak += [(k, v.status) for k in values if not (v := self.values[k]).descriptive]
        return EvolutionOut(
            ref=ref,
            message=self.slot_text(values, f"{p}message.", reading.message, name=name),
            cohort=self.slot_text(values, f"{p}cohort.", cohort_text(reading), name=name),
            events=events,
            next_events=nexts,
            notes=model_lines(evolution_notes(reading)),
            differs=differs,
            weak=weak_for_model(weak),
            values=values,
        )

    def _differs(self, values: dict[str, str], p: str, reading: EvolutionReading) -> list[str]:
        """How the tumour differs from its type, as Onca sentences: the heading and counts, then
        timing unlike the type, matches and uncommon events. Departure, tier and prevalence
        values are slots placed directly after their event's name (`p` is the lookup's
        `e<n>:evolution.` prefix)."""
        d = reading.departures
        if reading.status == "placed" and d is None:
            return [DIFFERS_UNAVAILABLE]  # saved before departures: not "no departures"
        heading, summary = differs_heading(reading), differs_summary(reading)
        source = differs_source(reading)
        if d is None or heading is None or summary is None or source is None:
            return []
        name = "Evolution path"
        out = [
            self.slot_text(values, f"{p}differs.heading.", heading, name=name),
            self.slot_text(values, f"{p}differs.source.", source, name=name),
            self.slot_text(values, f"{p}differs.count.", without_basis(summary), name=name),
        ]
        slots: dict[tuple[str, str], str] = {}
        for dv in differs_values(reading):
            vid = f"{p}{dv.family}.{dv.event_id}"
            self.put(
                values, vid, dv.display, name=dv.name, validated=dv.validated, labels=dv.labels
            )
            slots[(dv.family, dv.event_id)] = f"{{{vid}}}"
        within = f"in doubled TCGA {d.cancer_type}"
        for x, row in zip(d.timing_unlike, departure_rows(reading), strict=True):
            out.append(
                f"Timing unlike its type: {row['event']} is {row['this_tumour']} in this tumour; "
                f"{within}, {row['event']} is "
                f"{slots[('departure', x.event_id)]}."
            )
        timed = {e.event_id: VS_DOUBLING[e.label] for e in reading.events}
        for event_id in d.matches:
            ev = event_name(event_id)
            text = f"Matches its type: {ev}"
            if (own := timed.get(event_id)) is not None:
                text += f" is {own} in this tumour"
            if (slot := slots.get(("tier", event_id))) is not None:
                text += f"; {within}, {ev} is {slot}"
            out.append(text + ".")
        for u, row in zip(d.uncommon, uncommon_rows(reading), strict=True):
            out.append(
                f"Uncommon in its type: {row['event']}, {slots[('prevalence', u.event_id)]}."
            )
        return out
