"""The results.json contract consumed by the agent (M1b) and UI (M1c)."""

from __future__ import annotations

from pathlib import Path
from typing import Literal

from pydantic import BaseModel, Field

from onca.capability import CapabilityReport
from onca.genome import GenomeBuild
from onca.reference.manifest import ReferenceManifest
from onca.tools.base import ToolResult


class ReferenceComparison(BaseModel):
    feature: str
    value: float
    cohort: str
    cohort_version: str
    cancer_type: str
    percentile: float
    cohort_size: int
    small_cohort: bool
    validated: bool = Field(
        description=(
            "False when the method behind this feature has not passed its pre-registered "
            "concordance check (currently all cin_signatures.* features)."
        )
    )
    source_result_id: str = Field(description="result_id of the tool result this value is from.")


class AnalysisResults(BaseModel):
    schema_version: Literal["1"] = "1"
    onca_version: str
    created_at: str
    sample_label: str
    cancer_type: str | None
    cancer_type_in_reference: bool | None = Field(
        default=None,
        description=(
            "Whether cancer_type has a cancer-specific reference cohort; None when no "
            "reference (or no cancer type) was used. False means only pan-cancer comparisons."
        ),
    )
    build: GenomeBuild
    source_format: str
    input_sha256: str
    capability: CapabilityReport
    tool_results: dict[str, ToolResult]
    reference: ReferenceManifest | None = Field(
        default=None, description="The reference cohort build used for comparisons, if any."
    )
    reference_comparisons: list[ReferenceComparison] = Field(default_factory=list)
    ingest_notes: list[str] = Field(
        default_factory=list, description="Notices about rows ignored while reading the input."
    )


def write_results(results: AnalysisResults, path: Path) -> None:
    path.write_text(results.model_dump_json(indent=2))


def read_results(path: Path) -> AnalysisResults:
    return AnalysisResults.model_validate_json(path.read_text())
