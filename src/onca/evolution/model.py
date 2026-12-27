"""Data shapes for the evolution path."""

from __future__ import annotations

from typing import Any, Literal

from pydantic import BaseModel, ConfigDict, SerializerFunctionWrapHandler, model_serializer

from onca.tools.base import without_absent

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
    # The two labels in words (onca.validation_wording); None in results saved before them.
    labels: str | None = None

    @model_serializer(mode="wrap")
    def _without_absent_labels(self, handler: SerializerFunctionWrapHandler) -> dict[str, Any]:
        return without_absent(handler(self), "labels")
