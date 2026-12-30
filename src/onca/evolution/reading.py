"""Assess one tumour's evolution-path reading: timing labels, validation and placement."""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any, Literal

from pydantic import BaseModel, ConfigDict, PrivateAttr

from onca.evolution.departures import Departures, compute_departures
from onca.evolution.labels import arm_events, arm_states, not_absent
from onca.evolution.model import ArmState, PathEvent
from onca.evolution.paths import NextEvent, load_evolution_paths, place
from onca.evolution.registry import load_evolution_registry
from onca.models import TumourProfile
from onca.qc import QCVerdict
from onca.tools.base import INPUT_OUTSIDE_VALIDATION, ToolResult, ToolStatus
from onca.tools.genome_state import ploidy_and_baseline
from onca.validation_status import feature_validated
from onca.validation_wording import label_words

EvolutionStatus = Literal["placed", "labels_only", "no_doubling", "no_allele_data", "not_run"]

NO_DOUBLING = "Evolution path not available: no doubling detected."
NO_ALLELES = "Evolution path not available: needs allele-specific (major/minor) copy number."
NOT_RUN = "Evolution path not available: the doubling call did not run."
NO_TYPE = "Cancer-type path not available: no cancer type given."

PAN_CANCER = "Cancer-type path not available: pan-cancer only (no TCGA cancer type chosen)."


def _no_path(cancer_type: str) -> str:
    return (
        f"Cancer-type path not available: too few doubled tumours in TCGA {cancer_type}, "
        "or no TCGA cohort for this cancer type."
    )


# _no_path without the type's name, for copies that leave the machine.
NO_PATH_UNNAMED = (
    "Cancer-type path not available: too few doubled tumours, or no TCGA cohort, "
    "for this cancer type."
)


class EvolutionReading(BaseModel):
    model_config = ConfigDict(extra="forbid")

    status: EvolutionStatus
    message: str
    cancer_type: str | None
    events: list[PathEvent]
    before_tier: list[str]
    after_tier: list[str]
    next_events: list[NextEvent]
    next_events_exploratory: bool
    context: list[str]
    qc_unreliable: bool
    draft: bool
    paths_version: str
    registry_version: str
    departures: Departures | None = None
    # Never saved: set when a saved analysis is read. Without arm events, nothing else in the
    # reading tells its age.
    _from_old_analysis: bool = PrivateAttr(default=False)

    @property
    def is_from_old_analysis(self) -> bool:
        """Whether the analysis was saved before the two labels existed."""
        return self._from_old_analysis

    def mark_from_old_analysis(self) -> None:
        self._from_old_analysis = True


def _data(tool_results: Mapping[str, ToolResult], name: str) -> dict[str, Any] | None:
    r = tool_results.get(name)
    return r.data if r is not None and r.status is ToolStatus.OK else None


# The status key each kind of timed event takes its labels from.
TIMING_KEYS = {
    "gain": "evolution.timing.gain",
    "loss": "evolution.timing.loss",
    "loh": "evolution.timing.cnloh",
}


def _mark(e: PathEvent, validated: bool) -> PathEvent:
    return e.model_copy(
        update={
            "validated": validated,
            "counts": validated and e.label != "ambiguous",
            "labels": label_words(TIMING_KEYS[e.kind]),
        }
    )


def _validated_events(events: list[PathEvent], states: list[ArmState]) -> list[PathEvent]:
    neutral_loh = {s.arm for s in states if s.copy_neutral_loh}
    gain = feature_validated("evolution.timing.gain")
    loss = feature_validated("evolution.timing.loss")
    loh = feature_validated("evolution.arm_loh") and feature_validated("evolution.timing.cnloh")
    out: list[PathEvent] = []
    for e in events:
        if e.kind == "gain":
            out.append(_mark(e, gain))
        elif e.kind == "loss":
            out.append(_mark(e, loss))
        elif e.kind == "loh":
            arm = e.event_id.removesuffix("_loh")
            out.append(_mark(e, loh and arm in neutral_loh))
        else:
            out.append(e)
    return out


def assess_evolution(
    profile: TumourProfile,
    tool_results: Mapping[str, ToolResult],
    cancer_type: str | None,
    qc: QCVerdict | None,
) -> EvolutionReading:
    registry = load_evolution_registry()
    paths = load_evolution_paths()
    base: dict[str, Any] = {
        "cancer_type": cancer_type,
        "events": [],
        "before_tier": [],
        "after_tier": [],
        "next_events": [],
        "next_events_exploratory": not feature_validated("evolution.next_events"),
        "context": [],
        "qc_unreliable": qc is not None and qc.verdict == "fails",
        "draft": registry.approval_commit is None or paths.approval_commit is None,
        "paths_version": paths.version,
        "registry_version": registry.version,
    }

    def finish(status: EvolutionStatus, message: str, **extra: Any) -> EvolutionReading:
        return EvolutionReading.model_validate(
            {**base, **extra, "status": status, "message": message}
        )

    wgd = _data(tool_results, "wgd")
    # Checked before the doubling call: WgdTool requires allele-specific copy number, so without
    # alleles doubling cannot be called and "no doubling detected" would be untrue.
    if not profile.has_allele_specific:
        return finish("no_allele_data", NO_ALLELES)
    if wgd is None:
        return finish("not_run", NOT_RUN)
    if wgd.get("wgd") is not True:
        return finish("no_doubling", NO_DOUBLING)

    aneuploidy = _data(tool_results, "aneuploidy") or {}
    ploidy, _ = ploidy_and_baseline(profile)  # not the results' value, which is rounded
    states = arm_states(
        profile,
        aneuploidy.get("calls", {}),
        registry.arm_state_dominant_fraction,
        registry.loh_altered,
        registry.loh_neutral,
    )
    events = _validated_events(arm_events(states, ploidy, high_ploidy=registry.high_ploidy), states)
    amp_ok = feature_validated("gene_cn.amplification")
    amplified = (_data(tool_results, "gene_cn") or {}).get("amplified", [])
    gene_cn = tool_results.get("gene_cn")
    amp_labels = label_words(
        "gene_cn.amplification",
        custom=gene_cn is not None and bool(gene_cn.provenance.params),
        outside=gene_cn is not None and INPUT_OUTSIDE_VALIDATION in gene_cn.qc_flags,
    )
    drivers = registry.driver_amplifications.get(cancer_type, []) if cancer_type else []
    for gene in drivers:
        if gene in amplified:
            events.append(
                PathEvent(
                    event_id=f"{gene}_amp",
                    kind="amplification",
                    label="present",
                    reason=None,
                    validated=amp_ok,
                    counts=amp_ok,
                    labels=amp_labels,
                )
            )
    present = {e.event_id for e in events} | {"wgd"}
    context = [
        s.text
        for s in registry.outcome_statements
        if s.verified
        and s.event_id in present
        and (cancer_type in s.cancer_types or "*" in s.cancer_types)
    ]
    if not cancer_type:
        return finish("labels_only", NO_TYPE, events=events, context=context)
    # Imported here: onca.reference.store imports onca.results, which imports this module.
    from onca.reference.store import PANCAN

    if cancer_type == PANCAN:
        return finish("labels_only", PAN_CANCER, events=events, context=context)
    path = paths.paths.get(cancer_type)
    if path is None:
        return finish("labels_only", _no_path(cancer_type), events=events, context=context)
    unknown = not_absent(states)
    before, after, nxt = place(events, path, unknown)
    return finish(
        "placed",
        "",
        events=events,
        context=context,
        before_tier=before,
        after_tier=after,
        next_events=nxt,
        departures=compute_departures(events, path, paths.version, unknown),
    )
