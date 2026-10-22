"""Chat re-runs: analysis settings from the model, validated locally, and the run folder they
are saved to. Nothing here is sent to the model; the typed notes built in chat.py are."""

from __future__ import annotations

import difflib
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path

from pydantic import BaseModel, ConfigDict

from onca.agent.lookups import Lookups, ToolInputError
from onca.atomic import write_directory
from onca.compare.model import Comparison, Pair
from onca.evidence.bundle import EvidenceError, read_bundle, write_bundle
from onca.evidence.model import EvidenceBundle, Finding
from onca.params import PARAMS, ParamError, resolve_user_params
from onca.results import AnalysisResults, write_results
from onca.tools.base import Param


class SettingItem(BaseModel):
    model_config = ConfigDict(extra="forbid")

    parameter: str
    value: float


@dataclass(frozen=True)
class RunRecord:
    name: str  # "x1"
    folder: Path
    tumours: dict[str | None, Path]  # tumour key (None for one tumour) -> that run's results.json
    comparison: Path | None = None


def load_run_bundle(runs: Mapping[str, RunRecord], run: str, tumour: str | None) -> EvidenceBundle:
    """The evidence bundle a re-run saved for `tumour`. Problems are Onca text for the model."""
    record = runs.get(run)
    if record is None:
        raise ToolInputError(f"No such run {run!r}. Runs so far: {', '.join(runs) or 'none'}.")
    path = record.tumours.get(tumour)
    if path is None:
        raise ToolInputError(f"Tumour {tumour} was not re-run in {run}.")
    try:
        return read_bundle(path.parent / "evidence", path)
    except EvidenceError as exc:  # its text can carry a path: never forwarded
        raise ToolInputError(f"The evidence of run {run} could not be read.") from exc


def settings_params(
    items: list[SettingItem], base: Mapping[str, Mapping[str, Param]]
) -> dict[str, dict[str, Param]]:
    """`base` (the original's parameters) overlaid with `items`, validated together so the
    ordering rule sees both. Every problem is listed; nothing runs on a problem."""
    problems: list[str] = []
    merged: dict[str, object] = {k: v for tool in base.values() for k, v in tool.items()}
    seen: set[str] = set()
    for item in items:
        name = item.parameter
        if name not in PARAMS:
            near = difflib.get_close_matches(name, list(PARAMS), n=3, cutoff=0.4)
            hint = f" Nearest: {', '.join(near)}." if near else " See `onca params show`."
            problems.append(f"{name} is not an analysis parameter.{hint}")
        elif name in seen:
            problems.append(f"{name} is given more than once.")
        else:
            seen.add(name)
            merged[name] = item.value
    try:
        resolved = resolve_user_params(merged)
    except ParamError as exc:
        problems.extend(exc.problems)
    if problems:
        raise ToolInputError("; ".join(problems) + ".")
    return resolved


def save_run(folder: Path, results: AnalysisResults, bundle: EvidenceBundle) -> Path:
    """Write a re-run's results.json and evidence/ into `folder` atomically."""

    def fill(tmp: Path) -> None:
        write_results(results, tmp / "results.json")
        write_bundle(bundle, tmp, tmp / "results.json")

    write_directory(folder, fill)
    return folder / "results.json"


DIFF_CAP = 40  # entries per list sent to the model; the rest are counted in `more`


@dataclass(frozen=True)
class FindingChange:
    finding: str
    before: str | None
    after: str | None


@dataclass(frozen=True)
class MovedValue:
    finding: str
    title: str
    before: str
    after: str
    validated_before: bool


@dataclass(frozen=True)
class FindingDiff:
    calls: list[FindingChange]
    borderline: list[FindingChange]
    moved: list[MovedValue]
    only_in_original: list[str]
    only_in_rerun: list[str]
    not_rerun: int


def _call(f: Finding) -> str:
    return f.call if f.call is not None else f.status


def _flag(f: Finding) -> str | None:
    return None if f.borderline is None else "yes" if f.borderline else "no"


def _numeric(f: Finding) -> bool:
    return f.value is not None and not isinstance(f.value, bool) and not isinstance(f.value, str)


def diff_findings(
    before: Sequence[Finding], after: Sequence[Finding], *, subset: bool
) -> FindingDiff:
    """What changed between two evidence bundles' findings, by finding id. With `subset` (the
    re-run covered part of the genome) findings only in the original are counted, not listed."""
    later = {f.id: f for f in after}
    earlier = {f.id for f in before}
    calls: list[FindingChange] = []
    flags: list[FindingChange] = []
    moved: list[MovedValue] = []
    only_original: list[str] = []
    not_rerun = 0
    for f in before:
        g = later.get(f.id)
        if g is None:
            if subset:
                not_rerun += 1
            else:
                only_original.append(f.id)
            continue
        if _call(f) != _call(g):
            calls.append(FindingChange(f.id, _call(f), _call(g)))
        if f.borderline != g.borderline:
            flags.append(FindingChange(f.id, _flag(f), _flag(g)))
        if _numeric(f) and _numeric(g) and f.display != g.display:
            moved.append(MovedValue(f.id, f.title, f.display, g.display, f.validation.validated))
    only_rerun = [f.id for f in after if f.id not in earlier]
    return FindingDiff(calls, flags, moved, only_original, only_rerun, not_rerun)


class ChangeOut(BaseModel):
    model_config = ConfigDict(extra="forbid")

    finding: str
    before: str | None
    after: str | None


class MovedOut(BaseModel):
    model_config = ConfigDict(extra="forbid")

    finding: str
    before: str
    after: str


class DiffOut(BaseModel):
    model_config = ConfigDict(extra="forbid")

    calls_changed: list[ChangeOut]
    borderline_changed: list[ChangeOut]
    values_moved: list[MovedOut]
    only_in_original: list[str]
    only_in_rerun: list[str]
    not_rerun: int
    more: int
    note: str | None


def diff_out(diff: FindingDiff, lookups: Lookups, prefix: str, name: str) -> DiffOut:
    """The diff as the model sees it: calls and flags in words, values as local slots."""
    more = 0

    def capped[T](items: list[T]) -> list[T]:
        nonlocal more
        more += max(0, len(items) - DIFF_CAP)
        return items[:DIFF_CAP]

    moved: list[MovedOut] = []
    for m in capped(diff.moved):
        out: dict[str, str] = {}
        b, a = f"{prefix}diff.{m.finding}.before", f"{prefix}diff.{m.finding}.after"
        lookups._put(
            out, b, m.before, name=f"{name}: {m.title} (before)", validated=m.validated_before
        )
        lookups._put(
            out,
            a,
            m.after,
            name=f"{name}: {m.title} (after re-run)",
            validated=False,
            exploratory=True,
        )
        moved.append(MovedOut(finding=m.finding, before="{" + b + "}", after="{" + a + "}"))
    result = DiffOut(
        calls_changed=[
            ChangeOut(finding=c.finding, before=c.before, after=c.after) for c in capped(diff.calls)
        ],
        borderline_changed=[
            ChangeOut(finding=c.finding, before=c.before, after=c.after)
            for c in capped(diff.borderline)
        ],
        values_moved=moved,
        only_in_original=capped(diff.only_in_original),
        only_in_rerun=capped(diff.only_in_rerun),
        not_rerun=diff.not_rerun,
        more=more,
        note=None,
    )
    empty = not (
        result.calls_changed
        or result.borderline_changed
        or result.values_moved
        or result.only_in_original
        or result.only_in_rerun
    )
    if empty and more == 0:
        note = (
            "No call, borderline flag or value changed."
            if diff.not_rerun == 0
            else "No call, borderline flag or value changed among the re-run findings; "
            "findings outside the re-run were not compared."
        )
        result = result.model_copy(update={"note": note})
    return result


@dataclass(frozen=True)
class VerdictChange:
    pair: str
    finding: str
    before: str | None
    after: str | None
    confidence_before: str | None
    confidence_after: str | None


def verdict_changes(
    before: Sequence[Pair], after: Sequence[Pair], pair_key: Callable[[Pair], str]
) -> list[VerdictChange]:
    """Verdicts that changed between two comparisons of the same tumours, matched by
    `kind:key` within each pair (named by `pair_key`). A finding on one side only is listed
    with None on the other."""
    earlier = {pair_key(p): p for p in before}
    later = {pair_key(p): p for p in after}
    out: list[VerdictChange] = []
    for key in [*later, *(k for k in earlier if k not in later)]:
        old: dict[str, Comparison] = {
            f"{c.kind}:{c.key}": c for c in (earlier[key].comparisons if key in earlier else [])
        }
        new: dict[str, Comparison] = {
            f"{c.kind}:{c.key}": c for c in (later[key].comparisons if key in later else [])
        }
        for finding in [*new, *(f for f in old if f not in new)]:
            b, a = old.get(finding), new.get(finding)
            vb, va = (b.verdict if b else None), (a.verdict if a else None)
            cb, ca = (b.confidence if b else None), (a.confidence if a else None)
            if (vb, cb) != (va, ca):
                out.append(VerdictChange(key, finding, vb, va, cb, ca))
    return out


class VerdictChangeOut(BaseModel):
    model_config = ConfigDict(extra="forbid")

    pair: str
    finding: str
    before: str | None
    after: str | None
    confidence_before: str | None
    confidence_after: str | None
