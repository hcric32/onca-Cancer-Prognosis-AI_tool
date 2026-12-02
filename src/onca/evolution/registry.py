"""Packaged evolution-stage registry: thresholds, validation checks and curated outcome
statements. Values are drafts until approved (``approval_commit``)."""

from __future__ import annotations

import json
from functools import cache
from importlib.resources import files
from typing import Any, Literal

from pydantic import BaseModel, ConfigDict, Field

# Where a pass mark comes from: a bar already registered for Onca or taken from a paper
# ("published_bar"), a reasoned Onca choice where no paper gives one ("onca_rule_of_thumb"), or
# a figure that is reported but never decides pass/fail ("reported_only").
CheckBasis = Literal["published_bar", "onca_rule_of_thumb", "reported_only"]


class EvolutionCheck(BaseModel):
    """One registered statistic of a validation check. A check (``group``, e.g. "1" or "3a") may
    have several entries; it passes only when every entry with ``counts_toward_status`` meets its
    mark (``min_value`` and/or ``max_value``) with at least ``min_n`` units of ``n_definition``.
    The optional fields default to empty so older registry files still load."""

    model_config = ConfigDict(extra="forbid")

    id: str
    statement: str
    statistic: str
    min_value: float | None
    source: str
    counts_toward_status: bool
    group: str = ""
    basis: CheckBasis | None = None
    max_value: float | None = None
    min_n: int | None = None
    n_definition: str = ""
    reasoning: str = ""
    on_fail: str = ""
    requires: list[str] = Field(default_factory=list)  # groups that must pass first
    # Set by load_wgs_addendum on addendum checks; None means the registry's approval_commit.
    approval_commit: str | None = None
    # Outcome when the check's summary file is missing (addendum checks: "not_run").
    missing_summary_outcome: Literal["not_enough_data", "not_run"] = "not_enough_data"


OutcomeKind = Literal[
    "pass",
    "fail",
    "not_enough_data",
    "not_interpretable",
    "not_evaluable",
    "kappa_undefined",
    "not_run",  # check 1w: data gate stopped, sanity gate failed twice, or an input missing
]


class CheckOutcomeText(BaseModel):
    """The pre-approved wording for one outcome of one check group: ``evidence`` goes into the
    validation-status entry, ``user_text`` is the sentence users see. ``{name}`` placeholders are
    filled from the check's result (shares and kappas to 2 decimals). ``status_key`` is the
    validation-status key the outcome sets (None: display only, or a gate for another check)."""

    model_config = ConfigDict(extra="forbid")

    group: str
    status_key: str | None
    outcome: OutcomeKind
    evidence: str
    user_text: str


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
    # Draft (Task 12) mapping inputs; see docs/validation/evolution-checks.md.
    timing_min_reads_per_clonal_copy: float = 5.0  # GRITIC (Baker 2024) sample filter
    # Which MutationTimeR column times the arm's gain, keyed by the dominant major copy number
    # ("3" -> time_2nd: the gain after doubling; "4" -> time: the gain before doubling). Majors
    # not listed are not timed (2: the only duplication is the doubling itself; >= 5: not timed).
    timing_gain_column_by_major: dict[str, Literal["time", "time_2nd"]] = Field(
        default_factory=dict
    )
    timing_wgd_time_method: Literal["median_2_2", "snv_weighted_2_2", "pooled_2_2"] = "median_2_2"
    timing_arm_time_method: Literal["snv_weighted_bounds", "pooled_arm_state"] = (
        "snv_weighted_bounds"
    )
    check1_min_tumours: int = 20  # check 1 clear gain events must come from >= this many tumours
    check1_min_events_per_class: int = 10  # kappa judged only with >= this many per class
    check2_sign_test_alpha: float = 0.05  # one-sided sign test vs 0.5, each tier
    check3_min_pairs_per_cancer_type_for_shuffle: int = 2
    # If pooled timing fails for a tumour, use the SNV-weighted mean and flag the row.
    timing_pooling_fallback: Literal["snv_weighted", "none"] = "snv_weighted"
    source_concordance_sample_size: int = 300
    driver_amplifications: dict[str, list[str]]
    checks: list[EvolutionCheck]
    outcome_statements: list[OutcomeStatement]
    check_outcomes: list[CheckOutcomeText] = Field(default_factory=list)


@cache
def load_evolution_registry() -> EvolutionRegistry:
    text = files("onca").joinpath("data", "evolution_checks.json").read_text()
    return EvolutionRegistry.model_validate(json.loads(text))


class WgsAddendum(BaseModel):
    """Check 1w (PCAWG whole-genome gain timing) registry addendum, approved separately from
    the frozen registry (``evolution_checks_addendum_wgs.json``). ``rule_b``, ``sanity_gate``
    and ``gritic`` are kept whole as dicts: they carry approved free-form keys (wording,
    caveats, mark options) that the code reads by name."""

    model_config = ConfigDict(extra="forbid")

    version: str
    approval_commit: str | None
    checks: list[EvolutionCheck]
    check_outcomes: list[CheckOutcomeText]
    rule_b: dict[str, Any]
    sanity_gate: dict[str, Any]
    gritic: dict[str, Any]


@cache
def load_wgs_addendum() -> WgsAddendum:
    """The check 1w addendum. Each of its checks is stamped with the addendum's
    ``approval_commit`` and judged ``not_run`` when its summary file is missing."""
    text = files("onca").joinpath("data", "evolution_checks_addendum_wgs.json").read_text()
    add = WgsAddendum.model_validate(json.loads(text))
    stamped = [
        c.model_copy(
            update={"approval_commit": add.approval_commit, "missing_summary_outcome": "not_run"}
        )
        for c in add.checks
    ]
    return add.model_copy(update={"checks": stamped})


def merged_registry(reg: EvolutionRegistry, add: WgsAddendum) -> EvolutionRegistry:
    """A copy of ``reg`` with the addendum's checks and outcome wordings appended; ``reg``
    itself (the frozen registry) is not changed."""
    return reg.model_copy(
        update={
            "checks": [*reg.checks, *add.checks],
            "check_outcomes": [*reg.check_outcomes, *add.check_outcomes],
        }
    )
