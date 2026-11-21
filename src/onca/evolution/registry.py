"""Packaged evolution-stage registry: thresholds, validation checks and curated outcome
statements. Values are drafts until approved (``approval_commit``)."""

from __future__ import annotations

import json
from functools import cache
from importlib.resources import files

from pydantic import BaseModel, ConfigDict


class EvolutionCheck(BaseModel):
    model_config = ConfigDict(extra="forbid")

    id: str
    statement: str
    statistic: str
    min_value: float | None
    source: str
    counts_toward_status: bool


class OutcomeStatement(BaseModel):
    model_config = ConfigDict(extra="forbid")

    id: str
    event_id: str
    cancer_types: list[str]  # ["*"] means pan-cancer
    text: str
    effect: str
    cohort: str
    doi: str
    location: str
    verified: bool


class EvolutionRegistry(BaseModel):
    model_config = ConfigDict(extra="forbid")

    version: str
    approval_commit: str | None
    arm_state_dominant_fraction: float
    loh_altered: float
    loh_neutral: float
    high_ploidy: float
    min_doubled_per_cancer_type: int
    # Draft inputs of validation checks 1-2 (mutation timing); Task 12 sets the final values.
    timing_check_draft_note: str
    timing_min_clonal_snv_per_arm: int
    timing_min_clonal_snv_wgd_time: int
    timing_min_tumours_per_cancer_type: int
    timing_min_tumours_per_event: int
    timing_min_arm_coverage: float  # draft; mirrors evolution.labels.MIN_COVERAGE (0.5)
    timing_wgd_state: tuple[int, int]
    driver_amplifications: dict[str, list[str]]
    checks: list[EvolutionCheck]
    outcome_statements: list[OutcomeStatement]


@cache
def load_evolution_registry() -> EvolutionRegistry:
    text = files("onca").joinpath("data", "evolution_checks.json").read_text()
    return EvolutionRegistry.model_validate(json.loads(text))
