"""Deterministic sensitivity checks: would a call change if the inputs were slightly off?

Threshold-based tools (WGD, aneuploidy, gene copy number) are re-run on derived in-memory
profiles and nudged parameters; nothing is written and no model is involved (spec §6)."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Any

from onca import params as P
from onca.errors import InsufficientDataError
from onca.evidence.model import EvidenceBundle, Finding, Sensitivity, TableInfo, param_text
from onca.models import TumourProfile
from onca.precision import display
from onca.tools.base import Param, Tool, ToolStatus, execute_tool_with_evidence
from onca.tools.genome_state import ploidy_and_baseline

PLOIDY_DELTAS = (-0.2, -0.1, 0.1, 0.2)
CALL_TOOLS = ("wgd", "aneuploidy", "gene_cn")
THRESHOLD_KEYS: dict[str, list[tuple[str, str]]] = {
    "wgd": [("wgd.fraction", "wgd.borderline")],
    "aneuploidy": [("arm.altered_fraction", "arm.borderline")],
    "gene_cn": [
        ("gene.gain_offset", "gene.borderline"),
        ("gene.loss_offset", "gene.borderline"),
    ],
}
CONTINUOUS_IDS = frozenset({"ploidy", "fga", "purity", "wgii", "loh_fraction", "homdel_fraction"})
CONTINUOUS_NOTE = "continuous measure; sensitivity applies to calls"
PURITY_NOTE = "not applicable: no M1 call depends on purity"
RANGE_NOTE = "outside the allowed range"
RERUN_FAILED_NOTE = "re-run did not complete"
REGION_PREFIX = "region:"
NON_POSITIVE_NOTE = "derived ploidy is not positive"


@dataclass(frozen=True)
class _Point:
    parameter: str
    value: float | None
    label: str
    profile: TumourProfile
    overrides: Mapping[str, Param]
    skip_note: str | None = None


def _grid(
    tool: Tool,
    profile: TumourProfile,
    base_ploidy: float,
    overrides: Mapping[str, Param],
) -> list[_Point]:
    points: list[_Point] = []
    for d in PLOIDY_DELTAS:
        ploidy = base_ploidy + d
        points.append(
            _Point(
                "ploidy",
                ploidy,
                f"ploidy {display('ploidy', ploidy)}",
                profile.model_copy(update={"ploidy": ploidy}),
                overrides,
                None if ploidy > 0 else NON_POSITIVE_NOTE,
            )
        )
    for key, border_key in THRESHOLD_KEYS[tool.name]:
        used, border = P.value(overrides, key), P.value(overrides, border_key)
        for sign in (-1, 1):
            v = round(used + sign * border, 10)
            candidate = {**overrides, key: v}
            note: str | None = None
            try:
                P.resolve_user_params(candidate)
            except P.ParamError:
                note = RANGE_NOTE
            points.append(_Point(key, v, f"{key} {param_text(key, v)}", profile, candidate, note))
    return points


def _span(r: Mapping[str, Any]) -> str:
    start, end = display("coordinate", r["start"]), display("coordinate", r["end"])
    return f"chr{r['chromosome']}:{start}-{end}"


def _match_region(
    base: Mapping[str, Any] | None, new: Sequence[Mapping[str, Any]], label: str
) -> tuple[str | None, str | None]:
    """(call, note): the region's type when exactly one same-type region on the same chromosome
    overlaps it (with what shifted); "split into N regions" when several do; else not found."""
    if base is None:
        return None, f"region not found at {label}"
    hits = sorted(
        (
            r
            for r in new
            if r["type"] == base["type"]
            and r["chromosome"] == base["chromosome"]
            and r["start"] <= base["end"]
            and base["start"] <= r["end"]
        ),
        key=lambda r: r["start"],
    )
    if not hits:
        return None, f"region not found at {label}"
    now_genes = {g for r in hits for g in r["genes"]}
    lost = [g for g in base["genes"] if g not in now_genes]
    parts: list[str] = []
    if len(hits) > 1:
        spans = "; ".join(_span(r) for r in hits)
        parts.append(f"split into {len(hits)} regions: {spans}")
        call: str = f"split into {len(hits)} regions"
    else:
        best = hits[0]
        if (best["start"], best["end"]) != (base["start"], base["end"]):
            parts.append(f"boundaries shift to {_span(best)}")
        gained = [g for g in best["genes"] if g not in base["genes"]]
        if gained:
            parts.append("genes gained: " + ", ".join(gained))
        call = str(base["type"])
    if lost:
        parts.append("genes lost: " + ", ".join(lost))
    return call, "; ".join(parts) or None


def _row(
    finding_id: str, p: _Point, call: str | None, holds: str, note: str | None
) -> dict[str, Any]:
    return {
        "finding_id": finding_id,
        "parameter": p.parameter,
        "tested_value": p.value,
        "call": call,
        "holds": holds,
        "note": note or "",
    }


def add_sensitivity(
    bundle: EvidenceBundle,
    profile: TumourProfile,
    tools: Sequence[Tool],
    params: Mapping[str, Mapping[str, Param]],
) -> EvidenceBundle:
    try:
        base_ploidy, _ = ploidy_and_baseline(profile)
    except InsufficientDataError:
        return bundle
    rows: list[dict[str, Any]] = []
    grid: list[str] = []
    updated: dict[str, Sensitivity] = {}
    for tool in tools:
        if tool.name not in CALL_TOOLS:
            continue
        base = {
            f.id: f.call
            for f in bundle.findings
            if f.tool == tool.name and f.status == "ok" and f.call is not None
        }
        if not base:
            continue
        tested: dict[str, list[str]] = {fid: [] for fid in base}
        changed: dict[str, list[str]] = {fid: [] for fid in base}
        applicable: dict[str, int] = dict.fromkeys(base, 0)
        reasons: dict[str, list[str]] = {fid: [] for fid in base}
        base_regions = {
            str(r["region_id"]): r for r in bundle.tables["regions"] if tool.name == "gene_cn"
        }
        for p in _grid(tool, profile, base_ploidy, params.get(tool.name, {})):
            if p.label not in grid:
                grid.append(p.label)
            calls: dict[str, str | None] | None = None
            new_regions: list[dict[str, Any]] = []
            note = p.skip_note
            if note is None:
                result, ev = execute_tool_with_evidence(tool, p.profile, p.overrides)
                if result.status is ToolStatus.OK and ev is not None:
                    calls = {f.id: f.call for f in ev.findings}
                    new_regions = list(ev.regions)
                else:
                    note = RERUN_FAILED_NOTE
            for fid, call in base.items():
                is_region = fid.startswith(REGION_PREFIX)
                if is_region and p.parameter != "ploidy":
                    continue  # regions depend on ploidy, not on the gene offsets
                applicable[fid] += 1
                if calls is None:
                    rows.append(_row(fid, p, None, "not_checked", note))
                    if note and note not in reasons[fid]:
                        reasons[fid].append(note)
                    continue
                shift_note: str | None = None
                if is_region:
                    now, shift_note = _match_region(
                        base_regions.get(fid[len(REGION_PREFIX) :]), new_regions, p.label
                    )
                else:
                    now = calls.get(fid)
                same = now == call
                tested[fid].append(p.label)
                if not same:
                    changed[fid].append(p.label)
                rows.append(_row(fid, p, now, "true" if same else "false", shift_note))
        for fid in base:
            if tested[fid]:
                skipped = applicable[fid] - len(tested[fid])
                updated[fid] = Sensitivity(
                    status="changes" if changed[fid] else "holds",
                    tested=tested[fid],
                    changed_at=changed[fid],
                    note=(
                        f"{skipped} of {applicable[fid]} checks not run ({'; '.join(reasons[fid])})"
                        if skipped
                        else None
                    ),
                )
            else:
                updated[fid] = Sensitivity(
                    status="not_checked", note="no grid point could be re-run"
                )
    purity = _Point("purity", None, "purity", profile, {})
    rows.append(_row("*", purity, None, "not_checked", PURITY_NOTE))

    findings: list[Finding] = []
    for f in bundle.findings:
        if f.id in updated and f.status == "ok" and f.call is not None:
            f = f.model_copy(update={"sensitivity": updated[f.id]})
        elif f.id in CONTINUOUS_IDS and f.status == "ok":
            f = f.model_copy(
                update={"sensitivity": Sensitivity(status="not_checked", note=CONTINUOUS_NOTE)}
            )
        findings.append(f)
    tables = {**bundle.tables, "sensitivity": rows}
    manifest_tables = dict(bundle.manifest.tables)
    manifest_tables["sensitivity"] = TableInfo(
        rows=len(rows), columns=bundle.manifest.tables["sensitivity"].columns
    )
    manifest = bundle.manifest.model_copy(
        update={"tables": manifest_tables, "sensitivity_grid": grid}
    )
    return bundle.model_copy(update={"findings": findings, "tables": tables, "manifest": manifest})
