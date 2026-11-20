"""Data shapes for the evolution path."""

from __future__ import annotations

from typing import Literal

from pydantic import BaseModel, ConfigDict

TimingLabel = Literal["before", "after", "ambiguous"]
LohCall = Literal["loh", "no_loh", "not_called"]
EventKind = Literal["gain", "loss", "loh", "amplification"]


class ArmState(BaseModel):
    model_config = ConfigDict(extra="forbid")

    arm: str
    major: int | None
    minor: int | None
    dominant_fraction: float
    arm_call: str
    loh_call: LohCall
    copy_neutral_loh: bool


class PathEvent(BaseModel):
    model_config = ConfigDict(extra="forbid")

    event_id: str
    kind: EventKind
    label: TimingLabel | Literal["present"]
    reason: str | None
    validated: bool
    counts: bool
