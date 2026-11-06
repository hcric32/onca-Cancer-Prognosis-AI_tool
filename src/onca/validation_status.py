"""Which tools' methods have passed their pre-registered validation (M1a+ spec §5)."""

from __future__ import annotations

import json
from collections.abc import Collection, Iterable
from functools import cache
from importlib.resources import files
from pathlib import Path
from typing import Literal

from pydantic import BaseModel, ConfigDict

from onca.known_biology import CheckOutcome
from onca.tools.base import ToolResult, ToolStatus

NOT_VALIDATED_NOTE = (
    " This method has not yet passed its pre-registered validation "
    "(see docs/validation/concordance-thresholds.md)."
)
OUTSIDE_VALIDATED_INPUT_NOTE = (
    " This result is not validated: the input is outside what the method was validated on "
    "(see the caveat and docs/validation/concordance-thresholds.md)."
)
CUSTOM_PARAMS_NOTE = (
    " This result used custom parameters (see the methods), which are outside the validated "
    "settings; reference percentiles are withheld for it."
)
FAILED_CHECK_NOTE = (
    " This result failed a known-biology check (see docs/validation/known-biology-checks.md)."
)


CheckKind = Literal["caller", "independent_reference"]


class RecordedCheck(BaseModel):
    """One recorded validation check on a feature (a caller comparison or an
    independent-reference check), transcribed from the concordance log.

    A failed check blocks ``validated`` unless it is superseded, does not count towards
    status, or carries a recorded owner exception."""

    model_config = ConfigDict(extra="forbid")

    id: str
    kind: CheckKind
    statement: str
    status: Literal["passed", "failed", "not checked"]
    statistic: str
    expected: str
    n: int
    run_date: str
    source: str
    counts_toward_status: bool = True
    superseded_by: str | None = None
    superseded_reason: str | None = None
    approval_commit: str | None = None
    owner_exception: str | None = None


class FeatureStatus(BaseModel):
    """One tool's (key "ploidy") or one feature's (key "ploidy.fraction_genome_altered")
    validation status. Feature keys are optional and take precedence over the tool key for
    that feature's reference comparisons; tool summaries use the tool key.

    ``caveat`` is a mandatory user-visible qualification recorded with an owner decision
    (spec §5 amendment, 2026-10-01); when set it is appended to the tool's summary and
    carried on every reference comparison of the tool's features.
    """

    validated: bool
    evidence: str
    date: str
    caveat: str | None = None
    known_biology: list[CheckOutcome] = []
    checks: list[RecordedCheck] = []


def blocking_checks(entry: FeatureStatus) -> list[RecordedCheck]:
    """Failed recorded checks that count towards status and are neither superseded nor
    covered by an owner exception."""
    return [
        c
        for c in entry.checks
        if c.status == "failed"
        and c.counts_toward_status
        and c.superseded_by is None
        and c.owner_exception is None
    ]


@cache
def _load_default() -> dict[str, FeatureStatus]:
    return _load()


def _load(path: Path | None = None) -> dict[str, FeatureStatus]:
    """Load a status file (default: the packaged one). Strict rule: an entry is never
    ``validated`` while any of its known-biology checks failed or any blocking recorded
    check failed."""
    if path is None:
        text = files("onca").joinpath("data", "validation_status.json").read_text()
    else:
        text = path.read_text()
    status = {k: FeatureStatus.model_validate(v) for k, v in json.loads(text).items()}
    for key, entry in status.items():
        if entry.validated and any(o.status == "failed" for o in entry.known_biology):
            raise ValueError(f"{key}: marked validated but a known-biology check failed")
        if entry.validated:
            for check in blocking_checks(entry):
                raise ValueError(f"{key}: marked validated but check {check.id} failed")
    return status


def load_validation_status() -> dict[str, FeatureStatus]:
    return _load_default()


def failed_checks(
    key: str, *, gene: str | None = None, arm: str | None = None
) -> list[CheckOutcome]:
    """Failed known-biology outcomes stored under ``key`` and under its tool, optionally
    restricted to a gene and/or arm."""
    status = load_validation_status()
    keys = [key] if "." not in key else [key, key.split(".", 1)[0]]
    out: list[CheckOutcome] = []
    for k in keys:
        entry = status.get(k)
        if entry is None:
            continue
        for o in entry.known_biology:
            if o.status != "failed":
                continue
            if gene is not None and o.gene != gene:
                continue
            if arm is not None and o.arm != arm:
                continue
            out.append(o)
    return out


def check_name(outcome: CheckOutcome) -> str:
    """A check's statement with the cancer type it was run on in brackets, when it has one."""
    if outcome.cancer_type:
        return f"{outcome.statement} ({outcome.cancer_type})"
    return outcome.statement


def _tool_keys(tool: str) -> list[str]:
    """The tool's status key and its feature keys ("ploidy", "ploidy.fraction_genome_altered")."""
    return [tool, *(k for k in load_validation_status() if k.startswith(tool + "."))]


def tool_has_failed_check(tool: str) -> bool:
    """Whether any known-biology check on the tool or on one of its features failed."""
    return any(failed_checks(k) for k in _tool_keys(tool))


def finding_failed_checks(
    tool: str,
    *,
    feature: str | None = None,
    genes: Collection[str] = (),
    arm: str | None = None,
) -> list[str]:
    """Names of the failed known-biology checks that apply to one finding of ``tool``: checks
    on the tool, and on ``feature`` (the finding's feature key, e.g.
    "ploidy.fraction_genome_altered") when it has one, that are not scoped to a gene or arm, or
    are scoped to one of ``genes`` or to ``arm``. The tumour's own cancer type does not matter:
    a failure is shown whatever type is analysed, naming the type it failed in."""
    names = [
        check_name(o)
        for o in failed_checks(feature or tool)
        if (o.gene is None or o.gene in genes) and (o.arm is None or o.arm == arm)
    ]
    return list(dict.fromkeys(names))


FAILED_CHECKS_CLOSING = "Failed known-biology checks: "


def failed_checks_line(tools: Iterable[str]) -> str | None:
    """Onca's fixed closing line naming every failed known-biology check on the given tools
    (and their features), each with the cancer type it failed in; None when none failed."""
    names = [check_name(o) for t in tools for k in _tool_keys(t) for o in failed_checks(k)]
    unique = list(dict.fromkeys(names))
    return FAILED_CHECKS_CLOSING + "; ".join(unique) + "." if unique else None


def known_biology_lines(tool: str) -> list[str]:
    """The known-biology line of the tool and of each of its features that has outcomes; a
    feature's line is prefixed with the feature's name."""
    lines: list[str] = []
    for key in _tool_keys(tool):
        line = known_biology_line(key)
        if line is None:
            continue
        feature = key.split(".", 1)[1].replace("_", " ") if "." in key else None
        lines.append(f"{feature}: {line}" if feature else line)
    return lines


def known_biology_line(key: str) -> str | None:
    entry = load_validation_status().get(key)
    if entry is None or not entry.known_biology:
        return None
    outcomes = entry.known_biology
    passed = sum(o.status == "passed" for o in outcomes)
    failed = [o for o in outcomes if o.status == "failed"]
    unchecked = sum(o.status == "not checked" for o in outcomes)
    line = f"Known-biology checks: {passed} of {passed + len(failed)} passed"
    parts = []
    if failed:
        names = "; ".join(check_name(o) for o in failed)
        parts.append(f"{len(failed)} failed: {names}")
    if unchecked:
        parts.append(f"{unchecked} not checked")
    return "; ".join([line, *parts])


def tool_validated(tool_name: str) -> bool:
    entry = load_validation_status().get(tool_name)
    return entry is not None and entry.validated


def _feature_entry(feature: str) -> FeatureStatus | None:
    """The entry for the full feature key (e.g. "ploidy.fraction_genome_altered") if present,
    else the entry for its tool ("ploidy")."""
    status = load_validation_status()
    entry = status.get(feature)
    return entry if entry is not None else status.get(feature.split(".", 1)[0])


def feature_validated(feature: str) -> bool:
    entry = _feature_entry(feature)
    return entry is not None and entry.validated


def tool_caveat(tool_name: str) -> str | None:
    entry = load_validation_status().get(tool_name)
    return entry.caveat if entry is not None else None


def feature_caveat(feature: str) -> str | None:
    entry = _feature_entry(feature)
    return entry.caveat if entry is not None else None


def add_caveat(result: ToolResult, caveat: str) -> ToolResult:
    """Append `` Caveat: <caveat>`` to an OK result's summary (idempotent)."""
    if result.status is not ToolStatus.OK:
        return result
    note = f" Caveat: {caveat}"
    summary = result.summary or ""
    if summary.endswith(note):
        return result
    return result.model_copy(update={"summary": summary + note})


def mark_unvalidated(result: ToolResult, note: str = NOT_VALIDATED_NOTE) -> ToolResult:
    if result.status is not ToolStatus.OK:
        return result
    flags = (
        result.qc_flags
        if "method_not_validated" in result.qc_flags
        else ["method_not_validated", *result.qc_flags]
    )
    summary = result.summary or ""
    if not summary.endswith(note):
        summary += note
    return result.model_copy(update={"qc_flags": flags, "summary": summary})
