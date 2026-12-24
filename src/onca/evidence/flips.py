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


def _sides(f: Finding, points: tuple[list[float], list[float]]) -> tuple[list[float], list[float]]:
    """Baseline-only calls are monotonic in ploidy: a rising baseline cannot turn a loss into
    anything else and a falling one cannot undo a gain, so those directions are not searched."""
    up, down = points
    if _uses_baseline(f) and f.call != "amplification":
        if f.call == "loss":
            up = []
        elif f.call == "gain":
            down = []
    return up, down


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

    def _with_amplification(
        f: Finding, sides: tuple[list[float], list[float]]
    ) -> tuple[list[float], list[float]]:
        """A gene gain or neutral call becomes an amplification once ploidy falls to
        min_cn / factor (amplification when cn >= factor x ploidy: that ploidy exactly)."""
        if not f.id.startswith("gene:") or f.call not in ("gain", "neutral"):
            return sides
        row = genes.get(f.id.removeprefix("gene:"))
        min_cn = None if row is None else row.get("min_cn")
        if min_cn is None:
            return sides
        point = round(float(min_cn) / factor, 10)
        if float(min_cn) < factor * point:  # rounded up past the cutoff: next 0.0001 step below
            point = (math.ceil(round(point * 10_000, 6)) - 1) / 10_000
        up, down = sides
        if LOW <= point < base_ploidy and point not in down:
            down = sorted([*down, point], key=lambda p: abs(p - base_ploidy))
        return up, down

    def resolve(
        tool: Tool, wanted: dict[str, list[float]], targets: dict[str, Finding], base_regions: Any
    ) -> dict[str, tuple[float, str]]:
        """Walk the union of the findings' candidates nearest first, one re-run per point, and
        stop once every finding has changed or run out of candidates."""
        pending = {fid: list(points) for fid, points in wanted.items() if points}
        found: dict[str, tuple[float, str]] = {}
        order = sorted(
            {p for pts in pending.values() for p in pts}, key=lambda p: abs(p - base_ploidy)
        )
        for p in order:
            if not pending:
                break
            hit = [fid for fid, pts in pending.items() if p in pts]
            if not hit:
                continue
            run = rerun(tool, p)
            for fid in hit:
                if run is not None:
                    calls, new_regions = run
                    f = targets[fid]
                    base_region = base_regions.get(f.id[len(REGION_PREFIX) :])
                    new_call = _changed(f, calls, base_region, new_regions)
                    if new_call is not None:
                        found[fid] = (p, new_call)
                        del pending[fid]
                        continue
                pending[fid].remove(p)
                if not pending[fid]:
                    del pending[fid]
        return found

    flips: dict[str, FlipPoint] = {}
    for tool in tools:
        targets = {
            f.id: f
            for f in bundle.findings
            if f.tool == tool.name
            and f.status == "ok"
            and f.call is not None
            and depends_on(f, "ploidy")
        }
        sides = {
            fid: _with_amplification(f, _sides(f, candidates(f))) for fid, f in targets.items()
        }
        up = resolve(tool, {fid: s[0] for fid, s in sides.items()}, targets, regions)
        down = resolve(tool, {fid: s[1] for fid, s in sides.items()}, targets, regions)
        for fid, (u, d) in sides.items():
            if not u and not d:
                continue  # nothing was searched: no flip point, not an empty one
            above, above_call = up.get(fid, (None, None))
            below, below_call = down.get(fid, (None, None))
            flips[fid] = FlipPoint(
                above=above, above_call=above_call, below=below, below_call=below_call
            )
    out = [
        f.model_copy(update={"flip_point": flips[f.id]}) if f.id in flips else f
        for f in bundle.findings
    ]
    return bundle.model_copy(update={"findings": out})
