"""How one tumour's timed events differ from its cancer type's doubled-TCGA path.

Computed once, saved on the evolution reading, and read by every display (never recomputed from
the packaged paths file)."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import Literal

from pydantic import BaseModel, ConfigDict

from onca.evolution.model import EventKind, PathEvent
from onca.evolution.paths import CancerTypePath, TierEvent, timed_votes

CONFIDENT_CI_LOW = 0.5
UNCOMMON_PREVALENCE = 0.10
COMMON_PREVALENCE = 0.20

Side = Literal["before", "after"]
# "not_assessed": the arm could not be called. Analyses saved before this status existed say
# "lacks" for such arms.
PlacementStatus = Literal["same_side", "other_side", "ambiguous", "lacks", "not_assessed"]
TIMED_KINDS: frozenset[str] = frozenset({"gain", "loss"})


class TimingDeparture(BaseModel):
    model_config = ConfigDict(extra="forbid")

    event_id: str
    kind: Literal["gain", "loss"]
    label: Side
    type_tier: Side
    fraction: float
    ci_low: float
    ci_high: float
    n_timed: int


class UncommonEvent(BaseModel):
    model_config = ConfigDict(extra="forbid")

    event_id: str
    kind: EventKind
    prevalence: float
    n_with_event: int


class PathPlacement(BaseModel):
    model_config = ConfigDict(extra="forbid")

    event_id: str
    kind: Literal["gain", "loss"]
    type_tier: Side
    prevalence: float
    fraction: float
    ci_low: float
    ci_high: float
    n_timed: int
    status: PlacementStatus


class TypeGainTiming(BaseModel):
    """The cancer type's own timing of one gain: the share of doubled tumours with it before and
    after doubling (of all doubled tumours of the type), for the chromosome-map figure."""

    model_config = ConfigDict(extra="forbid")

    event_id: str
    share_before: float
    share_after: float


class Departures(BaseModel):
    model_config = ConfigDict(extra="forbid")

    cancer_type: str
    n_doubled: int
    paths_version: str
    timing_unlike: list[TimingDeparture]
    uncommon: list[UncommonEvent]
    matches: list[str]
    path_events: list[PathPlacement]
    type_gain_timing: list[TypeGainTiming]


def _confident(t: TierEvent) -> bool:
    return t.ci_low > CONFIDENT_CI_LOW


def _gain_timing(t: TierEvent, n_doubled: int) -> TypeGainTiming:
    n_timed = timed_votes(t)
    on_tier = round(t.fraction_in_tier * n_timed)
    other = n_timed - on_tier
    before, after = (on_tier, other) if t.tier == "before" else (other, on_tier)
    return TypeGainTiming(
        event_id=t.event_id, share_before=before / n_doubled, share_after=after / n_doubled
    )


def compute_departures(
    events: Sequence[PathEvent],
    path: CancerTypePath,
    paths_version: str,
    not_absent: Mapping[str, Literal["not_assessed", "ambiguous"]] | None = None,
) -> Departures:
    """`not_absent` gives the status of path events the tumour does not have but cannot be said to
    lack (`onca.evolution.labels.not_absent`)."""
    by_id = {t.event_id: t for t in path.events}
    timed = [e for e in events if e.kind in TIMED_KINDS]
    have = {e.event_id: e for e in timed}

    timing_unlike: list[TimingDeparture] = []
    matches: list[str] = []
    for e in timed:
        t = by_id.get(e.event_id)
        if t is None or t.kind != e.kind or not _confident(t) or e.label == "ambiguous":
            continue
        if e.label == t.tier:
            matches.append(e.event_id)
        elif e.label in ("before", "after") and e.kind in ("gain", "loss"):
            timing_unlike.append(
                TimingDeparture(
                    event_id=e.event_id,
                    kind=e.kind,
                    label=e.label,
                    type_tier=t.tier,
                    fraction=t.fraction_in_tier,
                    ci_low=t.ci_low,
                    ci_high=t.ci_high,
                    n_timed=timed_votes(t),
                )
            )
    timing_unlike.sort(key=lambda d: -d.fraction)

    # Only events in the path: the paths builder drops events whose votes are all ambiguous or
    # tied, so an event absent from the path may still be common in the type (amended
    # 2026-12-04 after final review; until a paths rebuild stores their prevalence).
    uncommon = [
        UncommonEvent(
            event_id=e.event_id,
            kind=e.kind,
            prevalence=t.prevalence,
            n_with_event=t.n_with_event,
        )
        for e in events
        if (t := by_id.get(e.event_id)) is not None and t.prevalence < UNCOMMON_PREVALENCE
    ]
    uncommon.sort(key=lambda u: u.prevalence)

    placements: list[PathPlacement] = []
    gain_timing: list[TypeGainTiming] = []
    for t in path.events:
        if t.kind == "gain":
            gain_timing.append(_gain_timing(t, path.n_doubled))
        if t.kind not in TIMED_KINDS or not _confident(t):
            continue
        mine = have.get(t.event_id)
        status: PlacementStatus
        if mine is None or mine.kind != t.kind:
            status = (not_absent or {}).get(t.event_id, "lacks")
        elif mine.label == "ambiguous":
            status = "ambiguous"
        elif mine.label == t.tier:
            status = "same_side"
        else:
            status = "other_side"
        placements.append(
            PathPlacement(
                event_id=t.event_id,
                kind=t.kind,
                type_tier=t.tier,
                prevalence=t.prevalence,
                fraction=t.fraction_in_tier,
                ci_low=t.ci_low,
                ci_high=t.ci_high,
                n_timed=timed_votes(t),
                status=status,
            )
        )

    return Departures(
        cancer_type=path.cancer_type,
        n_doubled=path.n_doubled,
        paths_version=paths_version,
        timing_unlike=timing_unlike,
        uncommon=uncommon,
        matches=matches,
        path_events=placements,
        type_gain_timing=gain_timing,
    )
