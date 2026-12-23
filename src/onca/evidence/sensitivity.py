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
# (parameter, the borderline margin it is nudged by). wgd.counted_major_cn is not nudged: it
# has no borderline parameter of its own.
THRESHOLD_KEYS: dict[str, list[tuple[str, str]]] = {
    "wgd": [("wgd.fraction", "wgd.borderline")],
    "aneuploidy": [
        ("arm.altered_fraction", "arm.borderline"),
        ("arm.neutral_fraction", "arm.borderline"),
    ],
    "gene_cn": [
        ("gene.gain_offset", "gene.borderline"),
        ("gene.loss_offset", "gene.borderline"),
        ("gene.deep_deletion_cn", "gene.borderline"),
    ],
}
_PLOIDY = "ploidy"
_ARM_ALTERED, _ARM_NEUTRAL = "arm.altered_fraction", "arm.neutral_fraction"
_DEEP = "gene.deep_deletion_cn"
# What each call can depend on, following the order the tool decides in. A point outside this
# set cannot change the call, so it is recorded as not applicable and never counted.
_ARM_DEPENDS: dict[str, frozenset[str]] = {
    "gain": frozenset({_PLOIDY, _ARM_ALTERED}),
    "loss": frozenset({_PLOIDY, _ARM_ALTERED}),
    "neutral": frozenset({_PLOIDY, _ARM_NEUTRAL}),
    "not_called": frozenset({_PLOIDY, _ARM_ALTERED, _ARM_NEUTRAL}),  # between the cutoffs
}
_GENE_DEPENDS: dict[str, frozenset[str]] = {
    "deep_deletion": frozenset({_DEEP}),  # any segment below the cutoff; no ploidy, no offsets
    "amplification": frozenset({_PLOIDY}),  # lowest copy number >= factor x ploidy
    "gain": frozenset({_PLOIDY, "gene.gain_offset", _DEEP}),
    "loss": frozenset({_PLOIDY, "gene.loss_offset", _DEEP}),
    "neutral": frozenset({_PLOIDY, "gene.gain_offset", "gene.loss_offset", _DEEP}),
    "not_assessed": frozenset({_PLOIDY, _DEEP}),  # X/Y: only amplification or deep deletion
}
_BASELINE_GENE_CALLS = frozenset({"gain", "loss", "neutral"})
NO_POINT_NOTE = "no sensitivity point applies to this call"
CONTINUOUS_IDS = frozenset({"ploidy", "fga", "purity", "wgii", "loh_fraction", "homdel_fraction"})
CONTINUOUS_NOTE = "continuous measure; sensitivity applies to calls"
PURITY_NOTE = "not applicable: no M1 call depends on purity"
RANGE_NOTE = "outside the allowed range"
UNMOVED_NOTE = "the borderline margin leaves the cutoff unchanged, so nothing was varied"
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
                # four decimals: a two-decimal label could round a tested value onto a cutoff
                f"ploidy {d:+.2f} ({ploidy:.4f})",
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
            note = UNMOVED_NOTE if v == round(used, 10) else None
            try:
                P.resolve_user_params(candidate)
            except P.ParamError:
                note = RANGE_NOTE
            points.append(_Point(key, v, f"{key} {param_text(key, v)}", profile, candidate, note))
    return points


def depends_on(f: Finding, parameter: str) -> bool:
    """Whether `f`'s call can change when `parameter` moves (WGD counts doubled major alleles
    and never uses ploidy; a deep deletion uses neither ploidy nor the gain/loss offsets)."""
    call = f.call or ""
    if f.tool == "wgd":
        return parameter == "wgd.fraction"
    if f.tool == "aneuploidy":
        if f.id == "aneuploidy_score":
            return parameter in (_PLOIDY, _ARM_ALTERED)
        if f.margin is None:  # not called for low coverage: coverage ignores every point
            return False
        return parameter in _ARM_DEPENDS.get(call, frozenset())
    if f.id.startswith(REGION_PREFIX):
        return parameter == (_DEEP if call == "deep_deletion" else _PLOIDY)
    return parameter in _GENE_DEPENDS.get(call, frozenset())


def _uses_baseline(f: Finding) -> bool:
    """Calls made against the baseline (round(ploidy)): arms, the score, gene gain/loss."""
    return f.tool == "aneuploidy" or (
        f.tool == "gene_cn"
        and not f.id.startswith(REGION_PREFIX)
        and (f.call or "") in _BASELINE_GENE_CALLS
    )


def _baseline_note(moved: Mapping[int, list[str]]) -> str | None:
    """ "baseline becomes 2 copies at ploidy 2.39, 2.49" for the points that moved it."""
    parts = [
        f"baseline becomes {b} copies at ploidy {', '.join(ploidies)}"
        for b, ploidies in moved.items()
    ]
    return "; ".join(parts) or None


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
    # Imported here: flips imports this module's helpers.
    from onca.evidence.flips import add_flip_points, baseline_range

    try:
        base_ploidy, base_baseline = ploidy_and_baseline(profile)
    except InsufficientDataError:
        return bundle
    rows: list[dict[str, Any]] = []
    grid: list[str] = []
    updated: dict[str, Sensitivity] = {}
    for tool in tools:
        if tool.name not in CALL_TOOLS:
            continue
        base = {
            f.id: f
            for f in bundle.findings
            if f.tool == tool.name and f.status == "ok" and f.call is not None
        }
        if not base:
            continue
        tested: dict[str, list[str]] = {fid: [] for fid in base}
        changed: dict[str, list[str]] = {fid: [] for fid in base}
        not_applicable: dict[str, list[str]] = {fid: [] for fid in base}
        applicable: dict[str, int] = dict.fromkeys(base, 0)
        reasons: dict[str, list[str]] = {fid: [] for fid in base}
        moved: dict[str, dict[int, list[str]]] = {fid: {} for fid in base}
        uninformative: dict[str, list[str]] = {fid: [] for fid in base}
        base_regions = {
            str(r["region_id"]): r for r in bundle.tables["regions"] if tool.name == "gene_cn"
        }
        for p in _grid(tool, profile, base_ploidy, params.get(tool.name, {})):
            if p.label not in grid:
                grid.append(p.label)
            if not any(depends_on(f, p.parameter) for f in base.values()):
                for fid in base:
                    not_applicable[fid].append(p.label)
                continue  # no finding of this tool can change here: nothing to re-run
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
            new_baseline = (
                round(p.value)
                if p.parameter == _PLOIDY and p.value is not None and p.value > 0
                else None
            )
            for fid, f in base.items():
                if not depends_on(f, p.parameter):
                    not_applicable[fid].append(p.label)
                    continue
                applicable[fid] += 1
                if calls is None:
                    rows.append(_row(fid, p, None, "not_checked", note))
                    if note and note not in reasons[fid]:
                        reasons[fid].append(note)
                    continue
                row_note: str | None = None
                if fid.startswith(REGION_PREFIX):
                    now, row_note = _match_region(
                        base_regions.get(fid[len(REGION_PREFIX) :]), new_regions, p.label
                    )
                else:
                    now = calls.get(fid)
                if new_baseline is not None and new_baseline != base_baseline and _uses_baseline(f):
                    shown = display("ploidy", p.value)
                    moved[fid].setdefault(new_baseline, []).append(shown)
                    row_note = f"baseline becomes {new_baseline} copies at ploidy {shown}"
                same = now == f.call
                if same and new_baseline == base_baseline and _uses_baseline(f):
                    uninformative[fid].append(p.label)  # baseline unchanged and the call held
                tested[fid].append(p.label)
                if not same:
                    changed[fid].append(p.label)
                rows.append(_row(fid, p, now, "true" if same else "false", row_note))
        for fid in base:
            if tested[fid]:
                skipped = applicable[fid] - len(tested[fid])
                not_run = (
                    f"{skipped} of {applicable[fid]} checks not run ({'; '.join(reasons[fid])})"
                    if skipped
                    else None
                )
                notes = [n for n in (_baseline_note(moved[fid]), not_run) if n]
                skipped_points = uninformative[fid]
                status = "changes" if changed[fid] else "holds"
                if len(skipped_points) == len(tested[fid]):
                    status = "not_informative"
                updated[fid] = Sensitivity(
                    status=status,  # type: ignore[arg-type]
                    tested=tested[fid],
                    changed_at=changed[fid],
                    not_applicable=not_applicable[fid],
                    note="; ".join(notes) or None,
                    not_informative=skipped_points,
                    not_informative_note=(
                        baseline_range(base_ploidy).stays_text() if skipped_points else None
                    ),
                )
            else:
                updated[fid] = Sensitivity(
                    status="not_checked",
                    not_applicable=not_applicable[fid],
                    note=(
                        f"no grid point could be re-run ({'; '.join(reasons[fid])})"
                        if applicable[fid]
                        else NO_POINT_NOTE
                    ),
                )
    purity = _Point("purity", None, "purity", profile, {})
    rows.append(_row("*", purity, None, "not_checked", PURITY_NOTE))

    brange = baseline_range(base_ploidy)
    findings: list[Finding] = []
    for f in bundle.findings:
        if f.id in updated and f.status == "ok" and f.call is not None:
            f = f.model_copy(update={"sensitivity": updated[f.id]})
        elif f.id in CONTINUOUS_IDS and f.status == "ok":
            f = f.model_copy(
                update={"sensitivity": Sensitivity(status="not_checked", note=CONTINUOUS_NOTE)}
            )
        if f.status == "ok" and (_uses_baseline(f) or f.id in ("fga", "wgii")):
            f = f.model_copy(update={"baseline_range": brange})
        findings.append(f)
    tables = {**bundle.tables, "sensitivity": rows}
    manifest_tables = dict(bundle.manifest.tables)
    manifest_tables["sensitivity"] = TableInfo(
        rows=len(rows), columns=bundle.manifest.tables["sensitivity"].columns
    )
    manifest = bundle.manifest.model_copy(
        update={"tables": manifest_tables, "sensitivity_grid": grid}
    )
    bundle = bundle.model_copy(
        update={"findings": findings, "tables": tables, "manifest": manifest}
    )
    return add_flip_points(bundle, profile, tools, params)
