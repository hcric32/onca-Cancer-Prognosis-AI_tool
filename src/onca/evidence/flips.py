"""Baseline ranges and ploidy flip points (spec section 5, 5.7).

A call that depends on ploidy gets the ploidy at which it actually changes: the nearest
tested point above and below where re-running the tool (segments held fixed, as the sensitivity
grid does) gives a different call. Search range is ploidy 1.0 to 8.0."""

from __future__ import annotations

import math
from collections.abc import Iterable, Mapping, Sequence
from typing import Any

from onca import params as P
from onca.errors import InsufficientDataError
from onca.evidence.model import BaselineRange, EvidenceBundle, Finding, FlipPoint
from onca.evidence.sensitivity import (
    REGION_PREFIX,
    _match_region,
    _uses_baseline,
    depends_on,
)
from onca.models import TumourProfile
from onca.tools.base import Param, Tool, ToolStatus, execute_tool_with_evidence
from onca.tools.genome_state import ploidy_and_baseline

EPS = 0.0001
LOW, HIGH = 1.0, 8.0
_FACTOR_KEY = "gene.amp_ploidy_factor"


def baseline_range(ploidy: float) -> BaselineRange:
    """The interval where round() gives round(ploidy). round() is half-to-even, so an even
    baseline owns both ends (1.50 and 2.50 give 2) and an odd baseline owns neither."""
    b = round(ploidy)
    inclusive = b % 2 == 0
    return BaselineRange(
        baseline=b,
        low=b - 0.5,
        high=b + 0.5,
        low_inclusive=inclusive,
        high_inclusive=inclusive,
    )


def baseline_breakpoints(
    ploidy: float, lo: float = LOW, hi: float = HIGH
) -> tuple[list[float], list[float]]:
    """(above ascending, below descending): one test point per half-integer boundary where the
    baseline changes. The boundary itself when it already rounds to the new side, else the
    boundary +/- 0.0001."""
    above: list[float] = []
    below: list[float] = []
    for k in range(math.floor(lo) - 1, math.ceil(hi) + 1):
        edge = k + 0.5
        up = edge if round(edge) == round(edge + EPS) else edge + EPS
        down = edge if round(edge) == round(edge - EPS) else edge - EPS
        if ploidy < up <= hi:
            above.append(up)
        if lo <= down < ploidy:
            below.append(down)
    return sorted(above), sorted(below, reverse=True)


def amplification_breakpoints(
    cns: Iterable[float], factor: float, ploidy: float, hi: float = HIGH
) -> list[float]:
    """Ploidies just above cn / factor (where that copy number stops being amplified), above
    `ploidy`, ascending and distinct."""
    points = {round(cn / factor + EPS, 10) for cn in cns}
    return sorted(p for p in points if ploidy < p <= hi)


def _changed(
    f: Finding, calls: Mapping[str, str | None], base_region: Any, regions: Any
) -> str | None:
    """The new call (never None) when `f` changed, else None."""
    if f.id.startswith(REGION_PREFIX):
        now, _ = _match_region(base_region, regions, "flip")
        if now is None:
            return ""
        return now if now.startswith("split into") else None
    now = calls.get(f.id)
    return None if now == f.call else (now or "")


def add_flip_points(
    bundle: EvidenceBundle,
    profile: TumourProfile,
    tools: Sequence[Tool],
    params: Mapping[str, Mapping[str, Param]],
) -> EvidenceBundle:
    try:
        base_ploidy, _ = ploidy_and_baseline(profile)
    except InsufficientDataError:
        return bundle
    gene_params = params.get("gene_cn", {})
    factor = P.value(gene_params, _FACTOR_KEY)
    seg_cn = {str(r["segment_id"]): float(r["total_cn"]) for r in bundle.tables["segments"]}
    regions = {str(r["region_id"]): r for r in bundle.tables["regions"]}
    genes = {str(r["symbol"]): r for r in bundle.tables["genes"]}
    by_tool = {t.name: t for t in tools}
    cache: dict[tuple[str, float], tuple[dict[str, str | None], list[dict[str, Any]]] | None] = {}

    def rerun(
        tool: Tool, ploidy: float
    ) -> tuple[dict[str, str | None], list[dict[str, Any]]] | None:
        key = (tool.name, ploidy)
        if key not in cache:
            result, ev = execute_tool_with_evidence(
                tool,
                profile.model_copy(update={"ploidy": ploidy}),
                params.get(tool.name, {}),
            )
            ok = result.status is ToolStatus.OK and ev is not None
            cache[key] = (
                ({f.id: f.call for f in ev.findings}, list(ev.regions)) if ok and ev else None
            )
        return cache[key]

    def candidates(f: Finding) -> tuple[list[float], list[float]]:
        if f.id.startswith(REGION_PREFIX):
            region = regions.get(f.id[len(REGION_PREFIX) :])
            if region is None or f.call != "amplification":
                return [], []
            cns = [seg_cn[s] for s in region["segment_ids"] if s in seg_cn]
            return amplification_breakpoints(cns, factor, base_ploidy), []
        if f.call == "amplification":
            row = genes.get(f.id.removeprefix("gene:"))
            min_cn = None if row is None else row.get("min_cn")
            if min_cn is None:
                return [], []
            return amplification_breakpoints([float(min_cn)], factor, base_ploidy), []
        if _uses_baseline(f):
            return baseline_breakpoints(base_ploidy)
        return [], []

    def search(f: Finding, tool: Tool, points: list[float]) -> tuple[float | None, str | None]:
        for p in points:
            run = rerun(tool, p)
            if run is None:
                continue
            calls, new_regions = run
            base_region = regions.get(f.id[len(REGION_PREFIX) :])
            new_call = _changed(f, calls, base_region, new_regions)
            if new_call is not None:
                return p, new_call
        return None, None

    out: list[Finding] = []
    for f in bundle.findings:
        tool = by_tool.get(f.tool)
        if tool is not None and f.status == "ok" and f.call is not None and depends_on(f, "ploidy"):
            up, down = candidates(f)
            above, above_call = search(f, tool, up)
            below, below_call = search(f, tool, down)
            f = f.model_copy(
                update={
                    "flip_point": FlipPoint(
                        above=above, above_call=above_call, below=below, below_call=below_call
                    )
                }
            )
        out.append(f)
    return bundle.model_copy(update={"findings": out})
