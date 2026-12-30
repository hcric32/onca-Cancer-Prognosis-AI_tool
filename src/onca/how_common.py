"""How many TCGA tumours of the type share this tumour's arm changes, without genome doubling."""

from __future__ import annotations

import json
from functools import cache
from importlib.resources import files

from pydantic import BaseModel, ConfigDict

from onca.type_panel import ArmCounts

MIN_TUMOURS = 40  # the smallest group a share is shown for; also the minimum for doubled paths
BASELINE = 2  # the copies an arm of a tumour without doubling is counted from


class TypeArms(BaseModel):
    """One cancer type's TCGA tumours that would themselves get this comparison."""

    model_config = ConfigDict(extra="forbid")

    n: int
    no_change: int  # tumours with every arm called and none gained or lost
    arms: dict[str, ArmCounts]


class NotDoubledArms(BaseModel):
    model_config = ConfigDict(extra="forbid")

    version: str
    built_from: str
    absolute_known: int  # tumours of the group that ABSOLUTE covers
    absolute_doubled: int  # of those, called doubled by ABSOLUTE
    types: dict[str, TypeArms]


@cache
def load_not_doubled_arms() -> NotDoubledArms:
    text = files("onca").joinpath("data", "not_doubled_arms.json").read_text(encoding="utf-8")
    return NotDoubledArms.model_validate(json.loads(text))
