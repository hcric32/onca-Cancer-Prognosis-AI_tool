"""Run every tool over one tumour and assemble results."""

from __future__ import annotations

from collections.abc import Mapping, Sequence

from onca.models import TumourProfile
from onca.reference.store import ReferenceStore
from onca.results import AnalysisResults
from onca.tools.base import Param, Tool

CUSTOM_PARAMS_FLAG = "custom_parameters"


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
    # Imported here: onca.evidence.build imports this module (CUSTOM_PARAMS_FLAG).
    from onca.evidence.build import run_analysis_with_evidence

    return run_analysis_with_evidence(
        profile,
        tools,
        cancer_type=cancer_type,
        created_at=created_at,
        reference=reference,
        params=params,
        sensitivity=False,
        bundle=False,
    )[0]
