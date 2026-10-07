"""Deterministic sensitivity checks: would a call change if the inputs were slightly off?

Threshold-based tools (WGD, aneuploidy, gene copy number) are re-run on derived in-memory
profiles and nudged parameters; nothing is written and no model is involved (spec §6)."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Any

from onca import params as P
from onca.errors import InsufficientDataError
from onca.evidence.model import EvidenceBundle, Finding, Sensitivity, TableInfo
from onca.models import TumourProfile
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
NON_POSITIVE_NOTE = "derived ploidy is not positive"


@dataclass(frozen=True)
class _Point:
    parameter: str
    value: float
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
                f"ploidy {ploidy:.2f}",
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
            points.append(_Point(key, v, f"{key} {v:g}", profile, candidate, note))
    return points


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
        for p in _grid(tool, profile, base_ploidy, params.get(tool.name, {})):
            if p.label not in grid:
                grid.append(p.label)
            calls: dict[str, str | None] | None = None
            note = p.skip_note
            if note is None:
                result, ev = execute_tool_with_evidence(tool, p.profile, p.overrides)
                if result.status is ToolStatus.OK and ev is not None:
                    calls = {f.id: f.call for f in ev.findings}
                else:
                    note = RERUN_FAILED_NOTE
            for fid, call in base.items():
                if calls is None:
                    rows.append(_row(fid, p, None, "not_checked", note))
                    continue
                now = calls.get(fid)
                same = now == call
                tested[fid].append(p.label)
                if not same:
                    changed[fid].append(p.label)
                rows.append(_row(fid, p, now, "true" if same else "false", None))
        for fid in base:
            if tested[fid]:
                updated[fid] = Sensitivity(
                    status="changes" if changed[fid] else "holds",
                    tested=tested[fid],
                    changed_at=changed[fid],
                )
            else:
                updated[fid] = Sensitivity(
                    status="not_checked", note="no grid point could be re-run"
                )
    purity = _Point("purity", 0.0, "purity", profile, {})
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
