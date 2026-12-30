"""Compute one tumour's comparison with its TCGA cancer type, saved in results.json."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import TYPE_CHECKING, Any, Literal

from pydantic import BaseModel, ConfigDict, SerializerFunctionWrapHandler, model_serializer

from onca import validation_status
from onca.annotation import TAYLOR_ARMS
from onca.evolution.display import no_arm_called, validated_departure_counts
from onca.evolution.labels import arm_states
from onca.evolution.registry import load_evolution_registry
from onca.genome import AUTOSOMES
from onca.models import TumourProfile
from onca.tools.base import INPUT_OUTSIDE_VALIDATION, ToolResult, ToolStatus, without_absent
from onca.tools.cin_signatures import partly_rounded
from onca.type_panel import (
    MEASURE_STATUS_KEY,
    MEASURES,
    PanelFile,
    arm_state,
    percentile_with_range,
)
from onca.validation_wording import NO_CHECK, SUPPLIED_PLOIDY, label_words, rank_label

if TYPE_CHECKING:
    from onca.results import AnalysisResults

CIN = "cin_signatures."
DeparturesMissing = Literal["no_path", "no_validated_label", "no_arm_called"]
ArmBarState = Literal["gain", "loss", "neutral", "not_called"]
_STATES: dict[int, ArmBarState] = {1: "gain", -1: "loss", 0: "neutral"}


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
    percentile_withheld: bool = False  # too little of the genome was covered to rank it
    # The two labels in words (onca.validation_wording); None in results saved before them.
    labels: str | None = None

    @model_serializer(mode="wrap")
    def _without_absent_labels(self, handler: SerializerFunctionWrapHandler) -> dict[str, Any]:
        return without_absent(handler(self), "labels")


class ArmBar(BaseModel):
    model_config = ConfigDict(extra="forbid")

    arm: str
    chromosome: str
    delta: float | None
    state: ArmBarState
    loh: bool  # copy-neutral LOH: LOH on an arm at the baseline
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
    # Why departures is None in a doubled tumour, when known (not in results saved before this).
    departures_missing: DeparturesMissing | None = None
    baseline: int | None
    arms: list[ArmBar]


def amplification_count(regions: Sequence[Mapping[str, Any]]) -> int:
    """Amplification regions on autosomes (the panel's `regions.amplification_count`)."""
    return sum(1 for r in regions if r["type"] == "amplification" and r["chromosome"] in AUTOSOMES)


def _tool_for(measure: str) -> str:
    tool = measure.partition(".")[0]
    return "gene_cn" if tool == "regions" else tool


def _status_key(measure: str) -> str:
    return MEASURE_STATUS_KEY.get(measure, "cin_signatures" if measure.startswith(CIN) else measure)


def _labels(measure: str, result: ToolResult | None) -> str:
    words = label_words(
        _status_key(measure),
        outside=result is not None and INPUT_OUTSIDE_VALIDATION in result.qc_flags,
        partly_rounded=result is not None and partly_rounded(result.summary),
    )
    return rank_label(words) if measure.startswith(CIN) else words


def reference_label(results: AnalysisResults, feature: str) -> str:
    """The two labels of a reference percentile, for display; "" when saved before them. No check
    covers the rank of a ploidy the user supplied."""
    from onca.analysis import CUSTOM_PARAMS_FLAG  # local: onca.analysis imports this module

    r = results.tool_results.get(_tool_for(feature))
    if r is None or r.labels is None:
        return ""
    if CUSTOM_PARAMS_FLAG in r.qc_flags:
        return r.labels[0]
    if feature == "ploidy.ploidy" and SUPPLIED_PLOIDY in "; ".join(r.labels):
        return NO_CHECK
    return _labels(feature, r)


def _badge(measure: str, result: ToolResult | None) -> tuple[bool, str | None]:
    key = _status_key(measure)
    if result is not None and INPUT_OUTSIDE_VALIDATION in result.qc_flags:
        return False, validation_status.OUTSIDE_VALIDATED_INPUT_NOTE
    return validation_status.feature_validated(key), validation_status.feature_caveat(key)


def _loh_arms(profile: TumourProfile) -> set[str]:
    """Arms with LOH, by the one arm-LOH rule (evolution.labels.arm_states: share of the covered
    arm, with a minimum coverage)."""
    if not profile.has_allele_specific:
        return set()
    r = load_evolution_registry()
    states = arm_states(profile, {}, r.arm_state_dominant_fraction, r.loh_altered, r.loh_neutral)
    return {s.arm for s in states if s.loh_call == "loh"}


def _arm_bars(
    profile: TumourProfile,
    arm_rows: Sequence[Mapping[str, Any]],
    baseline: int | None,
    dist: Any,
) -> list[ArmBar]:
    order = {a: i for i, a in enumerate(TAYLOR_ARMS)}
    loh_arms = _loh_arms(profile)
    bars: list[ArmBar] = []
    for row in sorted(arm_rows, key=lambda r: order.get(str(r["arm"]), len(order))):
        arm = str(row["arm"])
        # No margin means the arm tool found too little of the arm covered to call it.
        cn = None if row.get("margin") is None else row.get("weighted_cn")
        delta = None if cn is None or baseline is None else float(cn) - baseline
        code = arm_state(cn, baseline) if baseline is not None else None
        state: ArmBarState = "not_called" if code is None else _STATES[code]
        counts = dist.arms.get(arm)
        usable = counts is not None and counts.n > 0
        bars.append(
            ArmBar(
                arm=arm,
                chromosome=str(row["chromosome"]),
                delta=delta,
                state=state,
                loh=state == "neutral" and arm in loh_arms,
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
    from onca.reference.store import comparable_features, percentile_withheld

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
        withheld = percentile_withheld(results, measure)
        pr = None if withheld else percentile_with_range(sample, value)
        source = tr.get(_tool_for(measure))
        validated, reason = _badge(measure, source)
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
                percentile_withheld=withheld,
                labels=_labels(measure, source),
            )
        )

    wgd = tr.get("wgd")
    call = wgd.data.get("wgd") if wgd is not None and wgd.status is ToolStatus.OK else None
    doubled = call if isinstance(call, bool) else None
    baseline = None if doubled is None else (4 if doubled else 2)
    counts = validated_departure_counts(results.evolution) if results.evolution else None
    missing: DeparturesMissing | None = None
    if counts is None and results.evolution is not None and doubled:
        placed = results.evolution.status == "placed"
        if placed and results.evolution.departures is not None:
            # Nothing could count, so a 0 would mislead.
            no_arm = no_arm_called(results.evolution)
            missing = "no_arm_called" if no_arm else "no_validated_label"
        elif results.evolution.status == "labels_only":
            missing = "no_path"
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
        departures_missing=missing,
        baseline=baseline,
        arms=_arm_bars(profile, arm_rows, baseline, dist),
    )
