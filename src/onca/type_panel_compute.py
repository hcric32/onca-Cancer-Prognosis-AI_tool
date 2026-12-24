"""Compute one tumour's comparison with its TCGA cancer type, saved in results.json."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import TYPE_CHECKING, Any, Literal

from pydantic import BaseModel, ConfigDict

from onca import validation_status
from onca.annotation import TAYLOR_ARMS
from onca.evolution.display import validated_departure_counts
from onca.genome import AUTOSOMES
from onca.models import TumourProfile
from onca.tools.base import INPUT_OUTSIDE_VALIDATION, ToolResult, ToolStatus
from onca.type_panel import (
    MEASURE_STATUS_KEY,
    MEASURES,
    PanelFile,
    arm_state,
    percentile_with_range,
)

if TYPE_CHECKING:
    from onca.results import AnalysisResults

CIN = "cin_signatures."
LOH_ALTERED = 0.8  # the arm.altered_fraction default: share of the covered arm


class PanelRow(BaseModel):
    model_config = ConfigDict(extra="forbid")

    measure: str
    value: float
    percentile: float | None
    lo: float | None
    hi: float | None
    n: int
    validated: bool
    reason: str | None
    source_result_id: str


class ArmBar(BaseModel):
    model_config = ConfigDict(extra="forbid")

    arm: str
    chromosome: str
    delta: float | None
    state: Literal["gain", "loss", "neutral", "not_called"]
    loh: bool
    type_gain: float | None
    type_loss: float | None
    type_n: int


class TypePanel(BaseModel):
    model_config = ConfigDict(extra="forbid")

    cancer_type: str
    n: int
    panel_version: str
    rows: list[PanelRow]
    doubled: bool | None
    # The doubling call used custom settings; the TCGA share always uses the standard ones.
    doubling_custom: bool = False
    doubled_k: int
    doubled_n: int
    departures: int | None
    baseline: int | None
    arms: list[ArmBar]


def amplification_count(regions: Sequence[Mapping[str, Any]]) -> int:
    """Amplification regions on autosomes (the panel's `regions.amplification_count`)."""
    return sum(1 for r in regions if r["type"] == "amplification" and r["chromosome"] in AUTOSOMES)


def _tool_for(measure: str) -> str:
    tool = measure.partition(".")[0]
    return "gene_cn" if tool == "regions" else tool


def _badge(measure: str, result: ToolResult | None) -> tuple[bool, str | None]:
    key = MEASURE_STATUS_KEY.get(measure, "cin_signatures" if measure.startswith(CIN) else measure)
    if result is not None and INPUT_OUTSIDE_VALIDATION in result.qc_flags:
        return False, validation_status.OUTSIDE_VALIDATED_INPUT_NOTE
    return validation_status.feature_validated(key), validation_status.feature_caveat(key)


def _arm_loh(profile: TumourProfile, arm_row: Mapping[str, Any]) -> bool:
    if not profile.has_allele_specific:
        return False
    start, end = int(arm_row["start"]), int(arm_row["end"])
    covered = loh = 0
    for s in profile.segments:
        if s.chromosome != arm_row["chromosome"]:
            continue
        ov = min(end, s.end) - max(start, s.start) + 1
        if ov <= 0 or s.minor_cn is None:
            continue
        covered += ov
        if round(s.minor_cn) == 0:
            loh += ov
    return covered > 0 and loh / covered >= LOH_ALTERED


def _arm_bars(
    profile: TumourProfile,
    arm_rows: Sequence[Mapping[str, Any]],
    baseline: int | None,
    dist: Any,
) -> list[ArmBar]:
    order = {a: i for i, a in enumerate(TAYLOR_ARMS)}
    bars: list[ArmBar] = []
    for row in sorted(arm_rows, key=lambda r: order.get(str(r["arm"]), len(order))):
        arm = str(row["arm"])
        cn = row.get("weighted_cn")
        delta = None if cn is None or baseline is None else float(cn) - baseline
        code = arm_state(cn, baseline) if baseline is not None else None
        state: Literal["gain", "loss", "neutral", "not_called"] = (
            "not_called" if code is None else {1: "gain", -1: "loss", 0: "neutral"}[code]
        )
        counts = dist.arms.get(arm)
        usable = counts is not None and counts.n > 0
        bars.append(
            ArmBar(
                arm=arm,
                chromosome=str(row["chromosome"]),
                delta=delta,
                state=state,
                loh=state != "loss" and _arm_loh(profile, row),
                type_gain=counts.gain / counts.n if usable else None,
                type_loss=counts.loss / counts.n if usable else None,
                type_n=counts.n if usable else 0,
            )
        )
    return bars


def compute_type_panel(
    results: AnalysisResults,
    profile: TumourProfile,
    arm_rows: Sequence[Mapping[str, Any]],
    amplification_count: int | None,
    panel: PanelFile,
) -> TypePanel | None:
    """The tumour set against its TCGA cancer type; None without a cancer type in the panel."""
    # Imported here: onca.reference.store imports onca.results, which imports this module.
    from onca.reference.store import comparable_features

    if not results.cancer_type:
        return None
    # The exact code only: a "did you mean" guess would compare the tumour with the wrong type.
    code = results.cancer_type.strip().upper()
    if code not in panel.types:
        return None
    dist = panel.types[code]
    tr = results.tool_results

    features = comparable_features(results)
    values = {m: v for m, v in features.items() if m in MEASURES}
    gene = tr.get("gene_cn")
    if (
        amplification_count is not None
        and gene is not None
        and gene.status is ToolStatus.OK
        and not gene.provenance.params
    ):
        values["regions.amplification_count"] = (float(amplification_count), gene.result_id)
    if not profile.has_allele_specific:
        values.pop("loh.loh_fraction", None)

    values.update({m: v for m, v in features.items() if m.startswith(CIN)})
    ordered = [m for m in MEASURES if m in values] + sorted(m for m in values if m.startswith(CIN))
    rows: list[PanelRow] = []
    for measure in ordered:
        value, result_id = values[measure]
        sample = dist.measures.get(measure)
        if sample is None:
            continue
        pr = percentile_with_range(sample, value)
        validated, reason = _badge(measure, tr.get(_tool_for(measure)))
        rows.append(
            PanelRow(
                measure=measure,
                value=value,
                percentile=pr[0] if pr else None,
                lo=pr[1] if pr else None,
                hi=pr[2] if pr else None,
                n=len(sample),
                validated=validated,
                reason=reason,
                source_result_id=result_id,
            )
        )

    wgd = tr.get("wgd")
    call = wgd.data.get("wgd") if wgd is not None and wgd.status is ToolStatus.OK else None
    doubled = call if isinstance(call, bool) else None
    baseline = None if doubled is None else (4 if doubled else 2)
    counts = validated_departure_counts(results.evolution) if results.evolution else None
    return TypePanel(
        cancer_type=code,
        n=dist.n,
        panel_version=panel.version,
        rows=rows,
        doubled=doubled,
        doubling_custom=wgd is not None and bool(wgd.provenance.params),
        doubled_k=dist.doubled_k,
        doubled_n=dist.doubled_n,
        departures=None if counts is None else sum(counts),
        baseline=baseline,
        arms=_arm_bars(profile, arm_rows, baseline, dist),
    )
