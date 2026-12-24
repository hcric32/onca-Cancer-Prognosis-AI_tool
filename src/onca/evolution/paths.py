"""Per-cancer-type before/after-doubling event tiers, and placing one tumour on them."""

from __future__ import annotations

import json
import math
from collections.abc import Collection, Sequence
from functools import cache
from importlib.resources import files
from typing import Literal

from pydantic import BaseModel, ConfigDict

from onca.evolution.model import EventKind, PathEvent

NEXT_EVENT_LIMIT = 5
NEXT_EVENT_KINDS: frozenset[str] = frozenset({"gain", "loh", "amplification"})


class TierEvent(BaseModel):
    model_config = ConfigDict(extra="forbid")

    event_id: str
    kind: EventKind
    tier: Literal["before", "after"]
    fraction_in_tier: float
    ci_low: float
    ci_high: float
    prevalence: float  # share of doubled tumours with the event
    n_with_event: int


class CancerTypePath(BaseModel):
    model_config = ConfigDict(extra="forbid")

    cancer_type: str
    n_doubled: int
    n_total: int
    events: list[TierEvent]


class EvolutionPaths(BaseModel):
    model_config = ConfigDict(extra="forbid")

    version: str
    approval_commit: str | None
    built_from: str
    onca_version: str
    paths: dict[str, CancerTypePath]


CONFIDENT_CI_LOW = 0.5


class NextEvent(BaseModel):
    model_config = ConfigDict(extra="forbid")

    event_id: str
    fraction: float
    n: int  # doubled tumours of the cancer type


def wilson(k: int, n: int, z: float = 1.959964) -> tuple[float, float]:
    p = k / n
    d = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / d
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    # Float noise can put the bound a hair on the wrong side of k/n at k == 0 or k == n.
    return max(0.0, min(p, centre - half)), min(1.0, max(p, centre + half))


def confident_timing(t: TierEvent) -> bool:
    """Whether the type's timed tumours clearly agree on this event's side of doubling: the 95%
    Wilson lower bound of the share is above one half."""
    return t.ci_low > CONFIDENT_CI_LOW


def timed_votes(e: TierEvent) -> int:
    """The number of tumours that voted on this event's timing (its tier's n).

    The packaged file keeps only the tier fraction and its Wilson bounds, so recover the n that
    reproduces both exactly. Raises ValueError unless exactly one n in 1..n_with_event does."""
    found = []
    for n in range(1, e.n_with_event + 1):
        k = round(e.fraction_in_tier * n)
        if k / n == e.fraction_in_tier and wilson(k, n) == (e.ci_low, e.ci_high):
            found.append(n)
    if len(found) != 1:
        raise ValueError(f"no unique timed n for {e.event_id} ({len(found)} candidates)")
    return found[0]


@cache
def load_evolution_paths() -> EvolutionPaths:
    text = files("onca").joinpath("data", "evolution_paths.json").read_text()
    paths = EvolutionPaths.model_validate(json.loads(text))
    for cancer_type, path in paths.paths.items():
        for e in path.events:
            try:
                timed_votes(e)
            except ValueError:
                raise ValueError(
                    f"evolution paths: no unique timed n for {cancer_type} {e.event_id}"
                ) from None
    return paths


def place(
    events: Sequence[PathEvent], path: CancerTypePath, not_absent: Collection[str] = ()
) -> tuple[list[str], list[str], list[NextEvent]]:
    """(before-tier ids present, after-tier ids present, next events) for one tumour.

    Only ``counts`` events are matched to tiers. Next events are the path's after-tier events
    of a kind that can count, timed clearly after doubling in the type, that the tumour lacks
    among *all* its events, most prevalent first. (Check 3 was run before the "clearly" limit.)
    ``not_absent`` ids (arms not called, or called gained but read as LOH) are left out: the
    tumour has no such event, but cannot be said to lack it."""
    counted = {e.event_id for e in events if e.counts}
    have = {e.event_id for e in events} | set(not_absent)
    before = [t.event_id for t in path.events if t.tier == "before" and t.event_id in counted]
    after = [t.event_id for t in path.events if t.tier == "after" and t.event_id in counted]
    candidates = sorted(
        (
            t
            for t in path.events
            if t.tier == "after"
            and t.kind in NEXT_EVENT_KINDS
            and confident_timing(t)
            and t.event_id not in have
        ),
        key=lambda t: (-t.prevalence, t.event_id),
    )
    nxt = [
        NextEvent(event_id=t.event_id, fraction=t.prevalence, n=path.n_doubled)
        for t in candidates[:NEXT_EVENT_LIMIT]
    ]
    return before, after, nxt
