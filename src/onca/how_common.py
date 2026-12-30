"""How many TCGA tumours of the type share this tumour's arm changes, without genome doubling."""

from __future__ import annotations

import json
from collections.abc import Mapping, Sequence
from functools import cache
from importlib.resources import files
from typing import TYPE_CHECKING, Any, Literal

from pydantic import BaseModel, ConfigDict

from onca.annotation import TAYLOR_ARMS
from onca.tools.base import ToolStatus
from onca.type_panel import ArmCounts, arm_state

if TYPE_CHECKING:
    from onca.results import AnalysisResults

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


Status = Literal[
    "shown",
    "no_change",
    "not_run",
    "partial",
    "not_called",
    "custom",
    "doubled",
    "borderline",
    "qc_failed",
    "ploidy",
    "no_type",
    "small_type",
    "no_arm",
]


class ArmShare(BaseModel):
    """One arm change of this tumour, and how many TCGA tumours of the group have it."""

    model_config = ConfigDict(extra="forbid")

    arm: str
    change: Literal["gain", "loss"]
    copies: float  # the arm's average copy number in this tumour
    k: int
    n: int
    onca_call: str | None = None  # Onca's own arm call, only when it is not `change`


class HowCommon(BaseModel):
    model_config = ConfigDict(extra="forbid")

    status: Status
    version: str
    cancer_type: str | None = None  # a TCGA code, never the user's own words
    n: int = 0
    no_change: int = 0
    absolute_known: int = 0
    absolute_doubled: int = 0
    rows: list[ArmShare] = []
    only_onca_call: list[str] = []  # "16p loss": called by Onca, not a change by this rule
    not_covered: list[str] = []  # arms with too little data


def _why_not(results: AnalysisResults, ploidy_baseline: int | None) -> Status | None:
    """The first reason this tumour is not one the TCGA group stands for, or None."""
    wgd, arms = (results.tool_results.get(t) for t in ("wgd", "aneuploidy"))
    data = wgd.data if wgd is not None and wgd.status is ToolStatus.OK else None
    if data is not None and data.get("wgd") is True:
        return "doubled"  # first: a doubled tumour gets no section, whatever else is true of it
    if wgd is None or arms is None or arms.status is ToolStatus.FAILED:
        return "not_run"
    if data is None or not isinstance(data.get("wgd"), bool):
        return "not_called"
    if wgd.provenance.params or arms.provenance.params:
        return "custom"
    if "wgd_borderline" in wgd.qc_flags:
        return "borderline"
    if results.qc is not None and results.qc.verdict == "fails":
        return "qc_failed"
    return None if ploidy_baseline == BASELINE else "ploidy"


def compute_how_common(
    results: AnalysisResults,
    arm_rows: Sequence[Mapping[str, Any]],
    ploidy_baseline: int | None,
    data: NotDoubledArms,
) -> HowCommon:
    """``arm_rows``: the aneuploidy evidence. ``ploidy_baseline``: the tumour's rounded ploidy."""
    code = (results.cancer_type or "").strip().upper()
    group = data.types.get(code)
    about: dict[str, Any] = {
        "version": data.version,
        "absolute_known": data.absolute_known,
        "absolute_doubled": data.absolute_doubled,
    }
    if group is not None:
        about |= {"cancer_type": code, "n": group.n, "no_change": group.no_change}
    why = _why_not(results, ploidy_baseline)
    if why is None and group is None:
        why = "no_type"
    if why is None and group is not None and group.n < MIN_TUMOURS:
        why = "small_type"
    if why is not None or group is None:
        return HowCommon(status=why or "no_type", **about)

    by_arm = {str(r["arm"]): r for r in arm_rows}
    rows: list[ArmShare] = []
    only_onca_call: list[str] = []
    not_covered: list[str] = []
    for arm in TAYLOR_ARMS:  # genome order, so that the list is not read as an order in time
        row = by_arm.get(arm)
        # No margin means the arm tool found too little of the arm covered to call it.
        cn = None if row is None or row.get("margin") is None else row.get("weighted_cn")
        state = arm_state(cn, BASELINE)
        if row is None or cn is None or state is None:
            not_covered.append(arm)
            continue
        call = str(row["call"])
        if state == 0:
            if call in ("gain", "loss"):
                only_onca_call.append(f"{arm} {call}")
            continue
        change: Literal["gain", "loss"] = "gain" if state > 0 else "loss"
        counts = group.arms[arm]
        rows.append(
            ArmShare(
                arm=arm,
                change=change,
                copies=float(cn),
                k=counts.gain if state > 0 else counts.loss,
                n=counts.n,
                onca_call=None if call == change else call,
            )
        )
    status: Status = "shown" if rows else "no_change"
    if len(not_covered) == len(TAYLOR_ARMS):
        status = "no_arm"
    return HowCommon(
        status=status,
        rows=rows,
        only_onca_call=only_onca_call,
        not_covered=not_covered,
        **about,
    )
