"""The saved two-hit block: one answer per panel tumour suppressor."""

from __future__ import annotations

from typing import Literal

from pydantic import BaseModel, ConfigDict

from onca.ingest.annotated import AnnotatedMutation

Answer = Literal["two_hits", "likely", "possible", "uncertain", "cant_tell", "one_hit", "no_hit"]
CopyState = Literal["deleted", "partly_deleted", "copy_lost", "no_copy_lost", "unknown"]
CantTell = Literal[
    "chromosome_x",
    "copy_number_unknown",
    "no_mutation_file",
    "vcf",
    "no_annotation",
    "no_passing_rows",
    "panel_may_not_cover",
    "unreadable_mutation",
    "input_quality",
]


class MutationEvent(BaseModel):
    """One or more rows of the mutation file within 10 bases of each other."""

    model_config = ConfigDict(extra="forbid")

    rows: list[AnnotatedMutation]
    counted: bool  # a breaking change or a trusted label in any row
    in_loh: bool
    mutated_share: float | None  # mutated copies / total copies; read noise can put it above 1
    mutated_share_high: float | None  # upper 95% Wilson limit, same scale
    mutated_share_low: float | None  # lower limit


class GeneTwoHit(BaseModel):
    model_config = ConfigDict(extra="forbid")

    gene: str
    answer: Answer
    reason: CantTell | None  # set only when the answer is "cant_tell"
    copy_state: CopyState
    loh_whole_gene: bool | None  # False: only part of it; None unless a copy is lost
    copies_left: float | None  # lowest total over the gene (its LOH part if any)
    segment_ids: list[str]
    segment_cn: list[tuple[float, float | None]]  # total and minor, in the order of segment_ids
    events: list[MutationEvent]
    filtered_hit: bool  # a mutation that would have counted was left out by the file's FILTER
    unreadable_mutation: bool  # the file has a mutation here that Onca could not place or judge


class TwoHitBlock(BaseModel):
    model_config = ConfigDict(extra="forbid")

    state: Literal["with_mutations", "without_mutations", "not_recomputed"]
    assay: Literal["wgs", "exome", "panel", "not_stated"]
    file_reason: CantTell | None  # why no mutation could be used; None when the file was usable
    genes: list[GeneTwoHit]  # every panel suppressor, in panel order; [] when not recomputed
