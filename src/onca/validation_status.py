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


class FeatureStatus(BaseModel):
    validated: bool
    evidence: str
    date: str


@cache
def _load() -> dict[str, FeatureStatus]:
    raw = json.loads(files("onca").joinpath("data", "validation_status.json").read_text())
    return {k: FeatureStatus.model_validate(v) for k, v in raw.items()}


def load_validation_status() -> dict[str, FeatureStatus]:
    return _load()


def tool_validated(tool_name: str) -> bool:
    entry = load_validation_status().get(tool_name)
    return entry is not None and entry.validated


def feature_validated(feature: str) -> bool:
    return tool_validated(feature.split(".", 1)[0])


def mark_unvalidated(result: ToolResult) -> ToolResult:
    if result.status is not ToolStatus.OK:
        return result
    flags = (
        result.qc_flags
        if "method_not_validated" in result.qc_flags
        else ["method_not_validated", *result.qc_flags]
    )
    summary = result.summary or ""
    if not summary.endswith(NOT_VALIDATED_NOTE):
        summary += NOT_VALIDATED_NOTE
    return result.model_copy(update={"qc_flags": flags, "summary": summary})
