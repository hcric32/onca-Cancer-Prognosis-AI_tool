"""The results.json contract consumed by the agent (M1b) and UI (M1c)."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Literal

from pydantic import BaseModel, ConfigDict, Field, model_validator

from onca.capability import CapabilityReport
from onca.evolution.reading import EvolutionReading
from onca.genome import GenomeBuild
from onca.how_common import HowCommon
from onca.qc import QCVerdict
from onca.reference.manifest import ReferenceManifest
from onca.subclonal.evidence import SubclonalEvidence
from onca.tools.base import ToolResult
from onca.two_hit.model import TwoHitBlock
from onca.type_panel_compute import TypePanel
from onca.validation_wording import saved_before_labels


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
            "concordance check, per src/onca/data/validation_status.json."
        )
    )
    caveat: str | None = Field(
        default=None,
        description=(
            "A user-visible qualification of this feature's validation status, per "
            "src/onca/data/validation_status.json; None when there is none."
        ),
    )
    source_result_id: str = Field(description="result_id of the tool result this value is from.")


class AnalysisResults(BaseModel):
    """One tumour's analysis. The JSON schema is committed at docs/contracts/results.schema.json.

    ``sample_label`` is sensitive: it can be a patient or specimen identifier. It stays on the
    user's machine; M1b must pseudonymise it before anything leaves the machine.
    """

    # A damaged file's error must not quote sample names or mutations on screen or in a log.
    model_config = ConfigDict(hide_input_in_errors=True)

    schema_version: Literal["1"] = "1"
    onca_version: str
    created_at: str
    sample_label: str = Field(
        description=(
            "Sensitive: the sample name from the user's file, which may identify a patient or "
            "specimen. Local only; any egress (M1b) must pseudonymise it first."
        )
    )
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
    qc: QCVerdict | None = Field(
        default=None,
        description="Input-quality verdict; None for analyses made before quality checks existed",
    )
    evolution: EvolutionReading | None = Field(
        default=None,
        description="Evolution path reading; None for analyses made before the evolution stage",
    )
    type_panel: TypePanel | None = Field(
        default=None,
        description=(
            "Comparison with the TCGA cancer type; None for analyses made before it existed, "
            "or when the cancer type is missing or not in the panel (see cancer_type)."
        ),
    )
    how_common: HowCommon | None = Field(
        default=None,
        description=(
            "How many non-doubled TCGA tumours of the type share each arm change of this tumour, "
            "or why that is not shown; None for analyses made before it existed"
        ),
    )
    subclonal: SubclonalEvidence | None = Field(
        default=None,
        description=(
            "Subclonal evidence from the user's mutations; None when no mutation file was "
            "given or for older analyses"
        ),
    )
    mutations_given: bool | None = Field(
        default=None,
        description=(
            "Whether a mutation file was given at analysis time; None for analyses saved "
            "before subclonal evidence existed (tells those apart from 'no file given'). True "
            "with no subclonal evidence: a chat re-analysis of a tumour that had a mutation "
            "file, where the evidence was not recomputed"
        ),
    )
    two_hit: TwoHitBlock | None = Field(
        default=None,
        description=(
            "Two-hit check of the panel's tumour suppressors; None for analyses made before it "
            "existed. Sensitive: holds mutation positions, protein changes and read counts"
        ),
    )

    @model_validator(mode="after")
    def _panel_is_for_the_given_type(self) -> AnalysisResults:
        """Drop a saved comparison with another cancer type: Onca once swapped an unknown type
        for a similar code (RCC for ACC), so its numbers are for the wrong cancer."""
        if self.type_panel is not None and self.type_panel.cancer_type != self.cancer_type:
            self.type_panel = None
        shares = self.how_common
        if shares is not None and shares.cancer_type not in (None, self.cancer_type):
            self.how_common = None
        return self

    @model_validator(mode="after")
    def _evolution_knows_its_age(self) -> AnalysisResults:
        if self.evolution is not None and saved_before_labels(self):
            self.evolution.mark_from_old_analysis()
        return self


def results_json_schema() -> str:
    """The committed JSON schema text for AnalysisResults (docs/contracts/results.schema.json)."""
    return json.dumps(AnalysisResults.model_json_schema(), indent=2, sort_keys=True) + "\n"


def write_results(results: AnalysisResults, path: Path) -> None:
    path.write_text(results.model_dump_json(indent=2))


def read_results(path: Path) -> AnalysisResults:
    return AnalysisResults.model_validate_json(path.read_text())
