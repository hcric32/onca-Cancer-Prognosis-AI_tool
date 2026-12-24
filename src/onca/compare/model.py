"""The comparison.json contract: verdicts for two or more analysed tumours (comparison spec
§4-§5). Local data: it names samples and points at results files."""

from __future__ import annotations

from typing import Literal

from pydantic import BaseModel, ConfigDict, Field

from onca.evidence.model import FindingValue

Kind = Literal["wgd", "arm", "gene", "region"]
Verdict = Literal[
    "shared",
    "only_in",
    "different",
    "partly_overlapping",
    "shared_split",
    "not_comparable",
    "not_assessed",
]
Confidence = Literal["clear", "borderline"]


class Side(BaseModel):
    """One tumour's half of a comparison."""

    model_config = ConfigDict(extra="forbid")

    label: str
    finding_ids: list[str] = Field(default_factory=list)
    call: str | None = None
    display: str = ""
    value: FindingValue = None
    margin: float | None = None
    margin_units: str | None = None
    unsteady: str | None = None  # why this side makes the verdict borderline, else None
    validation: str = ""  # the finding's validation status in words; "" with no call, or older file


class Comparison(BaseModel):
    model_config = ConfigDict(extra="forbid")

    kind: Kind
    key: str
    title: str
    a: Side
    b: Side
    verdict: Verdict
    only_in: str | None = None
    event: bool  # False when both sides are neutral ("shared" but nothing happened)
    confidence: Confidence | None = None  # None for not_comparable and not_assessed
    reason: str = ""


class ValuePair(BaseModel):
    """A number in both tumours and its difference (b - a). Never a verdict."""

    model_config = ConfigDict(extra="forbid")

    key: str
    title: str
    a: float | None
    b: float | None
    a_display: str
    b_display: str
    difference: float | None
    note: str = ""
    a_validation: str = ""  # as Side.validation
    b_validation: str = ""


class Pair(BaseModel):
    model_config = ConfigDict(extra="forbid")

    a: str
    b: str
    caveats: list[str]
    comparisons: list[Comparison]
    values: list[ValuePair]
    quality: str = ""  # the worse input-quality verdict of the two tumours; "" in older files


class TumourRef(BaseModel):
    model_config = ConfigDict(extra="forbid")

    label: str
    results: str  # absolute path of the tumour's results.json when compared
    results_sha256: str
    build: str
    onca_version: str


class PanelSide(BaseModel):
    """One tumour's TCGA type comparison as the comparison page shows it, saved with the
    comparison so the page never changes behind the user's back."""

    model_config = ConfigDict(extra="forbid")

    label: str
    header: str  # "TCGA BRCA (n = 1022)", or the reason there is no comparison
    available: bool
    cells: dict[str, str] = Field(default_factory=dict)  # measure name -> "57th (54th-60th)"
    badges: dict[str, str] = Field(default_factory=dict)  # measure name -> badge
    doubling: str = ""
    departures: str = ""
    source: str = ""
    qc_note: str = ""


class SubclonalSide(BaseModel):
    """One tumour's subclonal evidence as the comparison page shows it. Only the answer, the
    approximate clonal fraction, nrpcc, the SNV count and the badge: never a clone count."""

    model_config = ConfigDict(extra="forbid")

    label: str
    available: bool  # False: no mutation file given, or an analysis saved before the feature
    answer: str  # "yes" / "no" / "not enough data", or the full not-available line
    clonal_fraction: str = ""
    nrpcc: str = ""
    n_snvs: str = ""
    badge: str = ""
    reasons: list[str] = Field(default_factory=list)


class ComparisonFile(BaseModel):
    model_config = ConfigDict(extra="forbid")

    kind: Literal["onca-comparison"] = "onca-comparison"
    schema_version: Literal["1"] = "1"
    onca_version: str
    created_at: str
    related: bool
    relationship: str
    baseline: str | None
    params: dict[str, float]
    tumours: list[TumourRef]
    pairs: list[Pair]
    evolution: list[str] = Field(default_factory=list)  # [] in older files
    type_panel: list[PanelSide] = Field(default_factory=list)  # [] in older files
    subclonal: list[SubclonalSide] = Field(default_factory=list)  # [] in older files
