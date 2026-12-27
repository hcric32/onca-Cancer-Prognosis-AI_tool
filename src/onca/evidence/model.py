"""The evidence bundle: findings, pointers to table rows, and the column dictionary (spec §3)."""

from __future__ import annotations

from typing import Any, Literal, cast

from pydantic import BaseModel, ConfigDict, Field, SerializerFunctionWrapHandler, model_serializer

from onca import params as P
from onca.precision import DECIMALS, Kind, basis, display

TableName = Literal["segments", "arms", "genes", "regions", "sensitivity", "snvs"]
FindingStatus = Literal["ok", "skipped", "failed", "withheld"]
FindingValue = float | int | bool | str | None


class Pointer(BaseModel):
    """Rows of one evidence table that support a finding: listed `keys`, or a `filter`."""

    model_config = ConfigDict(extra="forbid")

    table: TableName
    key_column: str
    keys: list[str] = Field(default_factory=list)
    filter: str | None = None


class BaselineRange(BaseModel):
    """The ploidy range over which a finding's baseline copy number stays the same."""

    model_config = ConfigDict(extra="forbid")

    baseline: int
    low: float
    high: float
    low_inclusive: bool
    high_inclusive: bool

    def text(self) -> str:
        return f"{self.low:.2f}–{self.high:.2f}"  # noqa: RUF001

    def phrase(self) -> str:
        """ "from 1.50-2.50" (en dash) when both ends give this baseline (even, half to even);
        "above 2.50 and below 3.50" when neither does (odd)."""
        if self.low_inclusive and self.high_inclusive:
            return f"from {self.text()}"
        low = f"from {self.low:.2f}" if self.low_inclusive else f"above {self.low:.2f}"
        high = f"up to {self.high:.2f}" if self.high_inclusive else f"below {self.high:.2f}"
        return f"{low} and {high}"

    def stays_text(self) -> str:
        """ "baseline stays 3 copies for any ploidy above 2.50 and below 3.50"."""
        return f"baseline stays {self.baseline} copies for any ploidy {self.phrase()}"


class FlipPoint(BaseModel):
    """The nearest tested ploidies just above and below the cutoff where the call changes.
    `above`/`below` are the tested ploidy (cutoff +/- 0.0001); `*_call` is the new call there
    ("" = no longer called, "split into N regions" for regions)."""

    model_config = ConfigDict(extra="forbid")

    above: float | None = None
    above_call: str | None = None
    below: float | None = None
    below_call: str | None = None


class Sensitivity(BaseModel):
    model_config = ConfigDict(extra="forbid")

    status: Literal["holds", "changes", "not_checked", "not_informative"]
    tested: list[str] = Field(default_factory=list)
    changed_at: list[str] = Field(default_factory=list)
    # Grid points this call cannot depend on (e.g. ploidy for WGD): never counted or run.
    not_applicable: list[str] = Field(default_factory=list)
    note: str | None = None
    # Grid points that could not change this call (labels), and why.
    not_informative: list[str] = Field(default_factory=list)
    not_informative_note: str | None = None


class Validation(BaseModel):
    model_config = ConfigDict(extra="forbid")

    validated: bool
    caveat: str | None = None
    note: str | None = None
    # Failed known-biology checks on this finding's gene, arm or tool, each with the cancer
    # type it failed in (bracketed); never filtered by the analysed tumour's cancer type.
    failed_checks: list[str] = Field(default_factory=list)
    method: Literal["validated", "not_validated", "not_applicable"] = "not_validated"
    method_reason: str | None = None
    biology_passed: int = 0
    biology_total: int = 0
    input: Literal["supplied", "computed"] = "computed"
    # The two labels (onca.validation_wording); None for a supplied value, and for every finding
    # of an analysis saved before they replaced "validated" (2026-12-27).
    calculated_correctly: str | None = None
    independent_evidence: str | None = None

    @model_serializer(mode="wrap")
    def _without_absent_labels(self, handler: SerializerFunctionWrapHandler) -> dict[str, Any]:
        """An analysis saved before the labels existed is written exactly as it was: a saved
        report is shown only while its evidence's hash matches."""
        out: dict[str, Any] = handler(self)
        for key in ("calculated_correctly", "independent_evidence"):
            if out.get(key) is None:
                out.pop(key, None)
        return out


class Source(BaseModel):
    model_config = ConfigDict(extra="forbid")

    input_columns: list[str]
    citation: str
    params: dict[str, float] = Field(default_factory=dict)


class Finding(BaseModel):
    model_config = ConfigDict(extra="forbid")

    id: str
    title: str
    tool: str
    tool_version: str = ""
    result_id: str = ""
    status: FindingStatus = "ok"
    reason: str | None = None
    call: str | None = None
    value: FindingValue = None
    display: str = ""
    display_precision: str = ""
    precision_basis: str = ""
    rule: str = ""
    threshold: float | None = None
    margin: float | None = None
    margin_units: str | None = None
    borderline: bool | None = None
    borderline_margin: float | None = None
    sensitivity: Sensitivity = Field(
        default_factory=lambda: Sensitivity(status="not_checked", note="not computed")
    )
    evidence: list[Pointer] = Field(default_factory=list)
    source: Source = Field(default_factory=lambda: Source(input_columns=[], citation=""))
    validation: Validation = Field(default_factory=lambda: Validation(validated=False))
    qc_warnings: list[str] = Field(default_factory=list)
    baseline_range: BaselineRange | None = None
    flip_point: FlipPoint | None = None


class ToolEvidence(BaseModel):
    """What one tool run contributes to the bundle: its findings and its table rows."""

    model_config = ConfigDict(extra="forbid")

    findings: list[Finding] = Field(default_factory=list)
    arms: list[dict[str, Any]] = Field(default_factory=list)
    genes: list[dict[str, Any]] = Field(default_factory=list)
    regions: list[dict[str, Any]] = Field(default_factory=list)


class TableInfo(BaseModel):
    model_config = ConfigDict(extra="forbid")

    rows: int
    columns: dict[str, str]  # column -> meaning (units)
    sha256: str = ""  # of the CSV file; empty in bundles written before it was recorded


class Manifest(BaseModel):
    model_config = ConfigDict(extra="forbid")

    schema_version: Literal["2"] = "2"
    onca_version: str
    created_at: str
    results_sha256: str = ""
    findings_sha256: str = ""  # empty in bundles written before it was recorded
    tables: dict[str, TableInfo]
    sensitivity_grid: list[str]


class EvidenceBundle(BaseModel):
    model_config = ConfigDict(extra="forbid")

    manifest: Manifest
    findings: list[Finding]
    tables: dict[TableName, list[dict[str, Any]]]


COLUMNS: dict[TableName, dict[str, str]] = {
    "segments": {
        "segment_id": "stable segment identifier (input order)",
        "chromosome": "chromosome name",
        "start": "first base, 1-based inclusive",
        "end": "last base, 1-based inclusive",
        "length_bp": "segment length in base pairs",
        "total_cn": "total copy number as supplied (full precision)",
        "major_cn": "major-allele copy number as supplied, empty if not supplied",
        "minor_cn": "minor-allele copy number as supplied, empty if not supplied",
        "baseline": "baseline copy number (rounded ploidy)",
        "state": "gain, loss or neutral against the baseline (segment rounded, as for FGA)",
        "loh": "true when minor copy number < 0.5 and total >= 0.5; empty without alleles",
        "above_ploidy": "total copy number minus the analysed ploidy (2 decimals)",
    },
    "arms": {
        "arm": "chromosome arm (Taylor et al. 2018)",
        "chromosome": "chromosome name",
        "start": "arm start, 1-based",
        "end": "arm end, 1-based",
        "covered_fraction": "share of the arm length covered by segments",
        "weighted_cn": "length-weighted mean copy number over covered bases",
        "gained_fraction": "share of the arm length at or above the gain cutoff",
        "lost_fraction": "share of the arm length at or below the loss cutoff",
        "call": "gain, loss, neutral or not_called",
        "margin": "signed distance from the deciding cutoff (fraction of arm length)",
        "borderline": "true when |margin| <= arm.borderline",
        "called": "true when the arm counted towards the callable arms",
    },
    "genes": {
        "symbol": "gene symbol (Onca panel)",
        "chromosome": "chromosome name",
        "start": "gene start, 1-based (GENCODE v46)",
        "end": "gene end, 1-based (GENCODE v46)",
        "role": "oncogene, tumour_suppressor or other panel role",
        "copy_number": "length-weighted mean copy number over the gene (full precision)",
        "min_cn": "lowest copy number of any overlapping segment",
        "state": "amplification, gain, neutral, loss, deep_deletion, not_assessed or not_covered",
        "partial": "true when overlapping segments disagree in state",
        "margin": "signed distance from the deciding cutoff (copies)",
        "borderline": "true when |margin| <= gene.borderline",
        "region_id": "amplified or deep-deleted region containing the gene, when the gene is in "
        "that state",
        "arm": "chromosome arm containing the gene",
        "arm_call": "call of that arm: gain, loss, neutral or not_called",
        "shown_in": "report sections that show this gene, separated by ;",
        "state_share": "share of the gene's covered length at its lowest copy number (min_cn)",
        "other_cn": "other copy numbers under the gene, separated by ;",
    },
    "regions": {
        "region_id": "stable region identifier <type>-<chromosome>-<start>",
        "type": "amplification or deep_deletion",
        "chromosome": "chromosome name",
        "start": "region start, 1-based",
        "end": "region end, 1-based",
        "peak_cn": "highest (amplification) or lowest (deep deletion) segment copy number",
        "segment_ids": "segments merged into the region (across unmeasured gaps of up to "
        "region.max_gap bp), separated by ;",
        "genes": "panel genes overlapping the region's segments, separated by ;",
        "arms": "chromosome arms the region lies on, separated by ;",
        "arm_calls": "calls of those arms, separated by ;",
        "base_cn": "length-weighted median total copy number of the region's segments",
        "peaks": "segments in the region with copy number at least the median + 1.0, "
        "separated by ;",
    },
    "sensitivity": {
        "finding_id": "finding re-tested",
        "parameter": "what was nudged (ploidy, purity, or a parameter key)",
        "tested_value": "value used for the re-run",
        "call": "call at that value, empty when not checked",
        "holds": "true, false, or not_checked",
        "note": "why a point was not checked, or what moved (region boundaries, genes, baseline)",
    },
    "snvs": {
        "chromosome": "chromosome name, without chr",
        "position": "1-based position of the single-base change",
        "ref": "reference base",
        "alt": "altered base",
        "ref_count": "reads supporting the reference base",
        "alt_count": "reads supporting the altered base",
        "major_cn": "major-allele copy number of the segment holding the SNV (whole number)",
        "minor_cn": "minor-allele copy number of that segment (whole number)",
        "ccf": "fitted cancer-cell fraction (PyClone-VI), empty when no fit was made, or the SNV "
        "was outside the 10,000 fitted",
    },
}


def precision_label(kind: Kind) -> str:
    """Short label for how a kind is displayed, derived from precision.DECIMALS."""
    if kind == "fraction":
        return "whole percent"
    if kind == "purity":
        return "as supplied"
    decimals = DECIMALS[kind]
    if decimals is None:
        return "category"
    if decimals == 0:
        return "integer"
    return f"{decimals} decimal" + ("" if decimals == 1 else "s")


def make_finding(*, kind: Kind, value: object, **fields: Any) -> Finding:
    """A finding whose display, display_precision and precision_basis follow the precision
    table for `kind`; `fields` are the remaining Finding fields."""
    shown = display(kind, value)
    if (
        kind == "fraction"
        and shown == "0%"
        and isinstance(value, (int, float))
        and not isinstance(value, bool)
        and value > 0
    ):
        shown = "<0.01%" if value < 0.0001 else "<1%"
    return Finding(
        value=cast(FindingValue, value),
        display=shown,
        display_precision=precision_label(kind),
        precision_basis=basis(kind),
        **fields,
    )


def param_text(key: str, value: float) -> str:
    """A parameter value as shown in rule text: percent for fractions, base pairs with thousands
    separators ("100,000 bp"), else the plain number."""
    units = P.PARAMS[key].units
    if units.startswith("fraction"):
        return display("fraction", value)
    if units == "bp":
        return f"{value:,.0f} bp" if value == int(value) else f"{value:,g} bp"
    return f"{value:g}"


def custom_note(key: str, used: float) -> str:
    """ " (custom; standard X)" when `used` differs from the registry default, else "". Fractions
    are shown as percent."""
    spec = P.PARAMS[key]
    if used == spec.default:
        return ""
    return f" (custom; standard {param_text(key, spec.default)})"
