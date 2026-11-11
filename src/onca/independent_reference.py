"""Independent-reference checks: Onca outputs compared with values computed by a
separate published or independent source, scored passed / failed / not checked."""

from __future__ import annotations

import hashlib
import json
import math
from collections.abc import Callable, Iterable, Mapping, Sequence
from dataclasses import dataclass
from importlib.resources import files
from pathlib import Path
from typing import Any, Literal, Self

import numpy as np
import pandas as pd
from pydantic import BaseModel, ConfigDict, Field, model_validator
from scipy.stats import pearsonr, spearmanr

import onca
from onca.compare.regions import Span, match_regions

Status = Literal["passed", "failed", "not checked"]

# ABSOLUTE purity bands in global order: <=0.4, (0.4,0.6], (0.6,0.8], >0.8.
PURITY_BANDS: tuple[str, ...] = ("<=0.4", "0.4-0.6", "0.6-0.8", ">0.8")
# Reported after the bands: tumours used with no ABSOLUTE purity, so the bands add up to n.
NO_PURITY = "no purity"

DISAGREEMENT_COLUMNS = [
    "cancer_type",
    "onca_wgd",
    "absolute_wgd",
    "ascat_ploidy",
    "absolute_ploidy",
    "onca_wgii",
    "recount_wgii",
    "onca_major_cn_fraction",
    "recount_major_cn_fraction",
]


class IRCitation(BaseModel):
    authors: str
    year: int
    journal: str
    doi: str
    location: str


class IndependentReferenceCheck(BaseModel):
    model_config = ConfigDict(extra="forbid")

    id: str
    output: str
    statement: str
    onca_column: str
    reference_column: str
    onca_definition: str
    reference_definition: str
    statistic: Literal["pearson", "spearman", "region_f1"]
    region_type: Literal["amplification", "deep_deletion"] | None = None
    reference_region_type: str | None = None
    min_value: float
    subset: Literal["all", "doubling_agree"] = "all"
    coverage_floor: float | None = None
    purity_bands: bool = False
    counts_toward_status: bool = True
    secondary_of: str | None = None
    min_n: int = Field(default=100, ge=1)
    citation: IRCitation
    reference_file: str
    reference_sha256: str
    derivation: str
    registered: str
    approval_commit: str | None = None
    superseded_by: str | None = None

    @model_validator(mode="after")
    def _floor_for_doubling_agree(self) -> Self:
        if self.subset == "doubling_agree" and self.coverage_floor is None:
            raise ValueError(f"check {self.id}: a doubling_agree check needs coverage_floor")
        return self

    @model_validator(mode="after")
    def _types_for_region_f1(self) -> Self:
        if self.statistic == "region_f1" and (
            self.region_type is None or self.reference_region_type is None
        ):
            raise ValueError(
                f"check {self.id}: a region_f1 check needs region_type and reference_region_type"
            )
        return self


class IROutcome(BaseModel):
    id: str
    output: str
    statement: str
    status: Status
    statistic: str
    expected: str
    n: int
    n_matched: int
    coverage: float | None = None
    agree: str | None = None
    disagree: str | None = None
    purity_bands: dict[str, str] = {}
    median_abs_diff: float | None = None
    median_tumour_f1: float | None = None
    reason: str | None = None
    note: str | None = None
    counts_toward_status: bool = True
    run_date: str
    onca_version: str


def load_ir_checks(path: Path | None = None) -> list[IndependentReferenceCheck]:
    text = (
        path.read_text()
        if path is not None
        else files("onca").joinpath("data", "independent_reference_checks.json").read_text()
    )
    checks = [IndependentReferenceCheck.model_validate(r) for r in json.loads(text)]
    ids = [c.id for c in checks]
    dupes = sorted({i for i in ids if ids.count(i) > 1})
    if dupes:
        raise ValueError(f"duplicate check ids: {', '.join(dupes)}")
    for c in checks:
        if c.superseded_by is not None and c.superseded_by not in ids:
            raise ValueError(f"check {c.id}: superseded_by {c.superseded_by!r} does not exist")
    return checks


def verify_reference_files(
    checks: Iterable[IndependentReferenceCheck], paths: Mapping[str, Path]
) -> None:
    """Raise unless each check's reference file (``paths`` maps a registered
    ``reference_file`` name to where it is) has the registered sha256."""
    digests: dict[Path, str] = {}
    problems = []
    for c in checks:
        path = paths.get(c.reference_file)
        if path is None:
            problems.append(f"no path for {c.id}'s reference file {c.reference_file}")
            continue
        if path not in digests:
            h = hashlib.sha256()
            with path.open("rb") as fh:
                for block in iter(lambda: fh.read(1 << 20), b""):
                    h.update(block)
            digests[path] = h.hexdigest()
        if digests[path] != c.reference_sha256:
            problems.append(
                f"{c.id}: {c.reference_file} sha256 {digests[path]} != registered "
                f"{c.reference_sha256}"
            )
    if problems:
        raise ValueError("reference files differ from the registry: " + "; ".join(problems))


def active_ir_checks(checks: list[IndependentReferenceCheck]) -> list[IndependentReferenceCheck]:
    return [c for c in checks if c.superseded_by is None]


def _label(statistic: str) -> str:
    return "r" if statistic == "pearson" else "rho"


def _stat(statistic: str, x: pd.Series, y: pd.Series) -> float | None:
    """The correlation, or None when it is undefined (too few rows or a constant series)."""
    if len(x) < 3 or x.nunique() < 2 or y.nunique() < 2:
        return None
    fn = pearsonr if statistic == "pearson" else spearmanr
    value = float(fn(x.to_numpy(float), y.to_numpy(float)).statistic)
    return None if math.isnan(value) else value


def _describe(statistic: str, rows: pd.DataFrame, check: IndependentReferenceCheck) -> str:
    value = _stat(statistic, rows[check.onca_column], rows[check.reference_column])
    shown = "n/a" if value is None else f"{value:.3f}"
    return f"{_label(statistic)}={shown} (n={len(rows)})"


def _band_rows(rows: pd.DataFrame, band: str) -> pd.DataFrame:
    p = rows["absolute_purity"]
    mask = {
        "<=0.4": p <= 0.4,
        "0.4-0.6": (p > 0.4) & (p <= 0.6),
        "0.6-0.8": (p > 0.6) & (p <= 0.8),
        ">0.8": p > 0.8,
    }[band]
    return rows[mask]


def _build_outcome(
    check: IndependentReferenceCheck,
    expected: str,
    n_matched: int,
    run_date: str,
    status: Status,
    n: int,
    statistic: str = "n/a",
    reason: str | None = None,
    coverage: float | None = None,
    agree: str | None = None,
    disagree: str | None = None,
    bands: dict[str, str] | None = None,
    median_abs_diff: float | None = None,
    median_tumour_f1: float | None = None,
    note: str | None = None,
) -> IROutcome:
    return IROutcome(
        id=check.id,
        output=check.output,
        statement=check.statement,
        status=status,
        statistic=statistic,
        expected=expected,
        n=n,
        n_matched=n_matched,
        coverage=coverage,
        agree=agree,
        disagree=disagree,
        purity_bands=bands or {},
        median_abs_diff=median_abs_diff,
        median_tumour_f1=median_tumour_f1,
        reason=reason,
        note=note,
        counts_toward_status=check.counts_toward_status,
        run_date=run_date,
        onca_version=onca.__version__,
    )


@dataclass
class _Selection:
    """The rows a check is scored on, or `failed` (n, reason, coverage) when the doubling
    coverage floor is not met."""

    rows: pd.DataFrame
    coverage: float | None = None
    agree: str | None = None
    disagree: str | None = None
    failed: tuple[int, str, float] | None = None


def _select_rows(
    check: IndependentReferenceCheck,
    matched: pd.DataFrame,
    describe: Callable[[pd.DataFrame], str],
) -> _Selection:
    """Apply the secondary / doubling-agreement subset and the coverage floor."""
    agrees = matched["onca_wgd"].astype(bool) == matched["absolute_wgd"].astype(bool)
    if check.secondary_of is not None:
        return _Selection(matched[~agrees])
    if check.subset == "doubling_agree":
        floor = check.coverage_floor
        if floor is None:  # the model validator rules this out
            raise ValueError(f"check {check.id}: missing coverage_floor")
        coverage = float(agrees.mean())
        if coverage < floor:
            reason = f"not representative: doubling agreement covers {coverage:.3f} < {floor}"
            return _Selection(matched, coverage, failed=(int(agrees.sum()), reason, coverage))
        return _Selection(
            matched[agrees], coverage, describe(matched[agrees]), describe(matched[~agrees])
        )
    return _Selection(matched)


def _purity_bands(rows: pd.DataFrame, describe: Callable[[pd.DataFrame], str]) -> dict[str, str]:
    bands = {band: describe(_band_rows(rows, band)) for band in PURITY_BANDS}
    bands[NO_PURITY] = f"n={int(rows['absolute_purity'].isna().sum())}"
    return bands


def evaluate_ir(check: IndependentReferenceCheck, table: pd.DataFrame, run_date: str) -> IROutcome:
    label = _label(check.statistic)
    expected = f"{label} >= {check.min_value:.2f}"

    needed = [check.onca_column, check.reference_column]
    if check.subset == "doubling_agree" or check.secondary_of is not None:
        # A missing doubling call is unmatched, not "not doubled".
        needed += ["onca_wgd", "absolute_wgd"]
    matched = table.dropna(subset=needed)
    n_matched = len(matched)

    def outcome(status: Status, n: int, **kw: Any) -> IROutcome:
        return _build_outcome(check, expected, n_matched, run_date, status, n, **kw)

    if n_matched == 0:
        return outcome("not checked", 0, reason="no matched rows")
    if n_matched < check.min_n:
        return outcome("not checked", n_matched, reason=f"{n_matched} < {check.min_n} matched rows")

    sel = _select_rows(check, matched, lambda r: _describe(check.statistic, r, check))
    if sel.failed is not None:
        n_failed, reason, failed_coverage = sel.failed
        return outcome("failed", n_failed, reason=reason, coverage=failed_coverage)
    rows, coverage = sel.rows, sel.coverage

    n = len(rows)
    if n < check.min_n:
        return outcome(
            "not checked", n, reason=f"{n} < {check.min_n} matched rows", coverage=coverage
        )

    value = _stat(check.statistic, rows[check.onca_column], rows[check.reference_column])
    if value is None:
        return outcome(
            "not checked",
            n,
            reason="a column is constant, so the correlation is undefined",
            coverage=coverage,
        )

    bands: dict[str, str] = {}
    if check.purity_bands:
        bands = _purity_bands(rows, lambda r: _describe(check.statistic, r, check))

    diff = (rows[check.onca_column] - rows[check.reference_column]).abs()
    return outcome(
        "passed" if value >= check.min_value else "failed",
        n,
        statistic=f"{label}={value:.3f}",
        coverage=coverage,
        agree=sel.agree,
        disagree=sel.disagree,
        bands=bands,
        median_abs_diff=float(np.median(diff.to_numpy(float))),
    )


REGION_COUNT_COLUMNS = ["onca_n", "onca_matched", "ref_n", "ref_matched", "onca_onesided"]


def region_match_counts(onca: Sequence[Span], ref: Sequence[Span]) -> dict[str, int]:
    """Region counts for one tumour: both sides' totals, how many are in a shared or
    shared_split group, and how many Onca regions lie at least half inside reference regions.
    Spans are already of one type (reference types rewritten to the Onca type)."""
    onca_ids: set[str] = set()
    ref_ids: set[str] = set()
    for m in match_regions(onca, ref, 0.5):
        if m.verdict in ("shared", "shared_split"):
            onca_ids.update(s.region_id for s in m.a)
            ref_ids.update(s.region_id for s in m.b)
    onesided = 0
    for o in onca:
        covered = sum(
            max(0, min(o.end, r.end) - max(o.start, r.start) + 1)
            for r in ref
            if r.chromosome == o.chromosome
        )
        if covered >= 0.5 * o.length:
            onesided += 1
    return {
        "onca_n": len(onca),
        "onca_matched": len(onca_ids),
        "ref_n": len(ref),
        "ref_matched": len(ref_ids),
        "onca_onesided": onesided,
    }


def _prf(rows: pd.DataFrame) -> tuple[float | None, float | None, float | None, float | None]:
    """Pooled precision, recall, F1 and one-sided precision; None where undefined."""
    on, rn = float(rows["onca_n"].sum()), float(rows["ref_n"].sum())
    p = float(rows["onca_matched"].sum()) / on if on else None
    r = float(rows["ref_matched"].sum()) / rn if rn else None
    f1: float | None = None
    if p is not None and r is not None:
        f1 = 2 * p * r / (p + r) if p + r > 0 else 0.0
    one = float(rows["onca_onesided"].sum()) / on if on else None
    return p, r, f1, one


def _median_tumour_f1(rows: pd.DataFrame) -> float:
    """Median over tumours of the per-tumour f1 (0 when one side has no regions)."""
    f1s = [_prf(rows.iloc[[i]])[2] or 0.0 for i in range(len(rows))]
    return float(np.median(f1s))


def _fmt(x: float | None) -> str:
    return "n/a" if x is None else f"{x:.3f}"


def _with_regions(rows: pd.DataFrame) -> pd.DataFrame:
    return rows[(rows["onca_n"] > 0) | (rows["ref_n"] > 0)]


def _describe_regions(rows: pd.DataFrame) -> str:
    used = _with_regions(rows)
    return f"f1={_fmt(_prf(used)[2])} (n={len(used)})"


def evaluate_region_ir(
    check: IndependentReferenceCheck, table: pd.DataFrame, run_date: str
) -> IROutcome:
    """Score a region_f1 check on a table with one row per judged tumour. Tumours with no
    regions on either side are left out of precision / recall and reported in ``note``."""
    expected = f"f1 >= {check.min_value:.2f}"
    needed = list(REGION_COUNT_COLUMNS)
    if check.subset == "doubling_agree" or check.secondary_of is not None:
        needed += ["onca_wgd", "absolute_wgd"]
    matched = table.dropna(subset=needed)
    n_matched = len(matched)

    def outcome(status: Status, n: int, **kw: Any) -> IROutcome:
        return _build_outcome(check, expected, n_matched, run_date, status, n, **kw)

    n_with = len(_with_regions(matched))
    if n_with == 0:
        return outcome("not checked", 0, reason="no tumours with regions")
    if n_with < check.min_n:
        return outcome("not checked", n_with, reason=f"{n_with} < {check.min_n} matched rows")

    sel = _select_rows(check, matched, _describe_regions)
    if sel.failed is not None:
        n_failed, reason, failed_coverage = sel.failed
        return outcome("failed", n_failed, reason=reason, coverage=failed_coverage)
    coverage = sel.coverage

    used = _with_regions(sel.rows)
    n = len(used)
    note = f"no regions either side: n={len(sel.rows) - n}"
    if n < check.min_n:
        return outcome(
            "not checked",
            n,
            reason=f"{n} < {check.min_n} matched rows",
            coverage=coverage,
            note=note,
        )

    p, r, f1, one = _prf(used)
    if f1 is None:
        return outcome(
            "not checked",
            n,
            reason="precision or recall is undefined (no regions on one side)",
            coverage=coverage,
            note=note,
        )
    bands = _purity_bands(sel.rows, _describe_regions) if check.purity_bands else {}
    median_f1 = _median_tumour_f1(used)  # reported only; the pass mark is the pooled f1
    return outcome(
        "passed" if f1 >= check.min_value else "failed",
        n,
        statistic=(
            f"f1={f1:.3f} (precision={_fmt(p)}, recall={_fmt(r)}, "
            f"one-sided precision={_fmt(one)}); "
            f"median per-tumour f1={median_f1:.3f}"
        ),
        median_tumour_f1=median_f1,
        coverage=coverage,
        agree=sel.agree,
        disagree=sel.disagree,
        bands=bands,
        note=note,
    )


def disagreement_rows(table: pd.DataFrame) -> pd.DataFrame:
    """Patients where Onca's and ABSOLUTE's genome-doubling calls differ, sorted by index."""
    called = table.dropna(subset=["onca_wgd", "absolute_wgd"])
    differs = called["onca_wgd"].astype(bool) != called["absolute_wgd"].astype(bool)
    return called.loc[differs, DISAGREEMENT_COLUMNS].sort_index()
