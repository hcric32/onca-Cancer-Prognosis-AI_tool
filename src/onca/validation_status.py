"""Which tools' methods have passed their pre-registered validation (M1a+ spec §5)."""

from __future__ import annotations

import json
from functools import cache
from importlib.resources import files

from pydantic import BaseModel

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


@cache
def _load() -> dict[str, FeatureStatus]:
    raw = json.loads(files("onca").joinpath("data", "validation_status.json").read_text())
    return {k: FeatureStatus.model_validate(v) for k, v in raw.items()}


def load_validation_status() -> dict[str, FeatureStatus]:
    return _load()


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
