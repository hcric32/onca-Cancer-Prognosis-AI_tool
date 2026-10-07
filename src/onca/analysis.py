"""Run every tool over one tumour and assemble results."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from datetime import UTC, datetime

from onca import __version__, validation_status
from onca.capability import assess_capabilities
from onca.models import TumourProfile
from onca.reference.store import ReferenceStore, compare_results
from onca.results import AnalysisResults
from onca.tools.base import (
    INPUT_OUTSIDE_VALIDATION,
    Param,
    Tool,
    ToolResult,
    ToolStatus,
    execute_tool,
)

CUSTOM_PARAMS_FLAG = "custom_parameters"


def _run_tool(tool: Tool, profile: TumourProfile, overrides: Mapping[str, Param]) -> ToolResult:
    result = execute_tool(tool, profile, overrides)
    if overrides and result.status is ToolStatus.OK:
        result = validation_status.mark_unvalidated(result, validation_status.CUSTOM_PARAMS_NOTE)
        result = result.model_copy(update={"qc_flags": [*result.qc_flags, CUSTOM_PARAMS_FLAG]})
    elif not validation_status.tool_validated(tool.name):
        result = validation_status.mark_unvalidated(result)
    elif INPUT_OUTSIDE_VALIDATION in result.qc_flags:
        result = validation_status.mark_unvalidated(
            result, validation_status.OUTSIDE_VALIDATED_INPUT_NOTE
        )
    if caveat := validation_status.tool_caveat(tool.name):
        result = validation_status.add_caveat(result, caveat)
    return result


def params_from_results(results: AnalysisResults) -> dict[str, dict[str, Param]]:
    return {
        name: dict(r.provenance.params)
        for name, r in results.tool_results.items()
        if r.provenance.params
    }


def run_analysis(
    profile: TumourProfile,
    tools: Sequence[Tool],
    cancer_type: str | None = None,
    created_at: str | None = None,
    reference: ReferenceStore | None = None,
    params: Mapping[str, Mapping[str, Param]] | None = None,
) -> AnalysisResults:
    results = AnalysisResults(
        onca_version=__version__,
        created_at=created_at or datetime.now(UTC).isoformat(timespec="seconds"),
        sample_label=profile.sample_label,
        cancer_type=cancer_type.strip().upper() if cancer_type else None,
        build=profile.build,
        source_format=profile.source_format,
        input_sha256=profile.input_sha256,
        ingest_notes=list(profile.ingest_notes),
        capability=assess_capabilities(profile, tools),
        tool_results={t.name: _run_tool(t, profile, (params or {}).get(t.name, {})) for t in tools},
    )
    if reference is not None:
        results = results.model_copy(
            update={
                "reference": reference.manifest,
                "cancer_type_in_reference": (
                    reference.has_cancer_type(results.cancer_type) if results.cancer_type else None
                ),
                "reference_comparisons": compare_results(results, reference),
            }
        )
    return results
