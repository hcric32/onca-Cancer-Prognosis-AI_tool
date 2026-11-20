"""Per-cancer-type before/after-doubling event tiers, and placing one tumour on them."""

from __future__ import annotations

import json
from collections.abc import Sequence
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


class NextEvent(BaseModel):
    model_config = ConfigDict(extra="forbid")

    event_id: str
    fraction: float
    n: int  # doubled tumours of the cancer type


@cache
def load_evolution_paths() -> EvolutionPaths:
    text = files("onca").joinpath("data", "evolution_paths.json").read_text()
    return EvolutionPaths.model_validate(json.loads(text))


def place(
    events: Sequence[PathEvent], path: CancerTypePath
) -> tuple[list[str], list[str], list[NextEvent]]:
    """(before-tier ids present, after-tier ids present, next events) for one tumour.

    Only ``counts`` events are matched to tiers. Next events are the path's after-tier events
    of a kind that can count that the tumour lacks among *all* its events, most prevalent first."""
    counted = {e.event_id for e in events if e.counts}
    have = {e.event_id for e in events}
    before = [t.event_id for t in path.events if t.tier == "before" and t.event_id in counted]
    after = [t.event_id for t in path.events if t.tier == "after" and t.event_id in counted]
    candidates = sorted(
        (
            t
            for t in path.events
            if t.tier == "after" and t.kind in NEXT_EVENT_KINDS and t.event_id not in have
        ),
        key=lambda t: (-t.prevalence, t.event_id),
    )
    nxt = [
        NextEvent(event_id=t.event_id, fraction=t.prevalence, n=path.n_doubled)
        for t in candidates[:NEXT_EVENT_LIMIT]
    ]
    return before, after, nxt
