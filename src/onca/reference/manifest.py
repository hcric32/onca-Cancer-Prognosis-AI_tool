"""Provenance record written alongside every reference build (spec §6.4)."""

from __future__ import annotations

from pydantic import BaseModel, Field


class ReferenceManifest(BaseModel):
    cohort: str
    version: str
    onca_version: str
    built_at: str
    sources: dict[str, str]
    n_cases: int
    qc_filter: str | None = Field(
        default=None,
        description="Value of the release's QC column that cases had to have (None: unfiltered).",
    )
    n_dropped_qc: int | None = Field(
        default=None, description="Cases excluded by the QC filter (None: not recorded)."
    )
    git_commit: str | None = Field(
        default=None,
        description="Git commit the build ran from ('-dirty' suffix if uncommitted changes).",
    )
