"""Chat re-runs: analysis settings from the model, validated locally, and the run folder they
are saved to. Nothing here is sent to the model; the typed notes built in chat.py are."""

from __future__ import annotations

import difflib
from collections.abc import Callable, Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path

from pydantic import BaseModel, ConfigDict

from onca.agent.lookups import Lookups, ToolInputError
from onca.atomic import write_directory
from onca.compare.match import REGION_TOOL, TOOL_KEY
from onca.compare.model import Comparison, Pair
from onca.evidence.bundle import EvidenceError, read_bundle, write_bundle
from onca.evidence.explain import saved_label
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
            hint = f" Nearest: {', '.join(near)}" if near else " See `onca params show`"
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
        raise ToolInputError("; ".join(p.rstrip(".") for p in problems) + ".")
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
    labels_before: str = ""
    labels_after: str = ""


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


# The tool behind each comparison kind (a "tool:<name>" key stands for that tool).
_KIND_TOOL = {"wgd": "wgd", "arm": "aneuploidy", "gene": REGION_TOOL, "region": REGION_TOOL}


@dataclass(frozen=True)
class DiffScope:
    """What a re-run covered: the tools it ran and, for a chromosome subset, the chromosomes
    (None for the whole genome). A finding is in scope when its tool ran and it lies on a re-run
    chromosome or has no chromosome (a genome-wide value, computed on what was re-run). Findings
    out of scope are counted, never listed: their change says only that they were not re-run."""

    tools: frozenset[str]
    chromosomes: frozenset[str] | None
    genes: Mapping[str, str] = field(default_factory=dict)  # gene symbol -> chromosome

    @classmethod
    def of(
        cls,
        tools: Iterable[str],
        chromosomes: Iterable[str] | None,
        bundles: Iterable[EvidenceBundle],
    ) -> DiffScope:
        genes = {
            str(r["symbol"]): str(r["chromosome"])
            for b in bundles
            for r in b.tables.get("genes", [])
        }
        return cls(frozenset(tools), None if chromosomes is None else frozenset(chromosomes), genes)

    def _on(self, chromosome: str | None) -> bool:
        return chromosome is None or self.chromosomes is None or chromosome in self.chromosomes

    def finding_chromosome(self, fid: str) -> str | None:
        """The chromosome of a finding id (arm:<chr><p|q>, region:<type>-<chr>-<start>,
        gene:<SYMBOL> via the genes table); None for a genome-wide or tool-level finding."""
        kind, _, rest = fid.partition(":")
        if kind == "arm" and rest:
            return rest[:-1]
        if kind == "region" and rest.count("-") >= 2:
            return rest.rsplit("-", 2)[1]
        if kind == "gene":
            return self.genes.get(rest)
        return None

    def covers(self, f: Finding) -> bool:
        return f.tool in self.tools and self._on(self.finding_chromosome(f.id))

    def covers_comparison(self, c: Comparison) -> bool:
        if c.key.startswith(TOOL_KEY):
            return c.key.removeprefix(TOOL_KEY) in self.tools
        chromosome: str | None = None
        if c.kind == "arm":
            chromosome = c.key[:-1]
        elif c.kind == "gene":
            chromosome = self.genes.get(c.key)
        elif c.kind == "region":  # <type>-chr<chr>:<start>-<end>
            chromosome = c.key.partition("-chr")[2].partition(":")[0] or None
        # A future comparison kind with no entry in _KIND_TOOL is out of scope: not re-runnable.
        tool = _KIND_TOOL.get(c.kind)
        return tool is not None and tool in self.tools and self._on(chromosome)


def diff_findings(
    before: Sequence[Finding], after: Sequence[Finding], *, scope: DiffScope
) -> FindingDiff:
    """What changed between two evidence bundles' findings, by finding id, within `scope`
    (what the re-run covered). Findings out of scope on either side are counted in
    `not_rerun`, never listed."""
    later = {f.id: f for f in after}
    earlier = {f.id for f in before}
    calls: list[FindingChange] = []
    flags: list[FindingChange] = []
    moved: list[MovedValue] = []
    only_original: list[str] = []
    outside: set[str] = set()
    for f in before:
        g = later.get(f.id)
        if not scope.covers(f) or (g is not None and not scope.covers(g)):
            outside.add(f.id)
            continue
        if g is None:
            only_original.append(f.id)
            continue
        if _call(f) != _call(g):
            calls.append(FindingChange(f.id, _call(f), _call(g)))
        if f.borderline != g.borderline:
            flags.append(FindingChange(f.id, _flag(f), _flag(g)))
        if _numeric(f) and _numeric(g) and f.display != g.display:
            moved.append(
                MovedValue(
                    f.id,
                    f.title,
                    f.display,
                    g.display,
                    f.validation.validated,
                    saved_label(f),
                    saved_label(g),
                )
            )
    only_rerun: list[str] = []
    for f in after:
        if f.id in earlier:
            continue
        if scope.covers(f):
            only_rerun.append(f.id)
        else:
            outside.add(f.id)
    return FindingDiff(calls, flags, moved, only_original, only_rerun, len(outside))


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
        lookups.put(
            out,
            b,
            m.before,
            name=f"{name}: {m.title} (before)",
            validated=m.validated_before,
            labels=m.labels_before,
            tools=(),
        )
        lookups.put(
            out,
            a,
            m.after,
            name=f"{name}: {m.title} (after re-run)",
            validated=False,
            labels=m.labels_after,
            exploratory=True,
            tools=(),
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
    before: Sequence[Pair],
    after: Sequence[Pair],
    pair_key: Callable[[Pair], str],
    *,
    scope: DiffScope,
) -> tuple[list[VerdictChange], int]:
    """Verdicts that changed between two comparisons of the same tumours, matched by
    `kind:key` within each pair (named by `pair_key`), and the number of changed verdicts out
    of `scope` (counted, never listed). A finding on one side only is listed with None on the
    other."""
    earlier = {pair_key(p): p for p in before}
    later = {pair_key(p): p for p in after}
    out: list[VerdictChange] = []
    outside = 0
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
            if (vb, cb) == (va, ca):
                continue
            if all(scope.covers_comparison(c) for c in (b, a) if c is not None):
                out.append(VerdictChange(key, finding, vb, va, cb, ca))
            else:
                outside += 1
    return out, outside


class VerdictChangeOut(BaseModel):
    model_config = ConfigDict(extra="forbid")

    pair: str
    finding: str
    before: str | None
    after: str | None
    confidence_before: str | None
    confidence_after: str | None
