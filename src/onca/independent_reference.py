"""Independent-reference checks: Onca outputs compared with values computed by a
separate published or independent source, scored passed / failed / not checked."""

from __future__ import annotations

import hashlib
import json
import math
from collections.abc import Iterable, Mapping
from importlib.resources import files
from pathlib import Path
from typing import Literal, Self

import numpy as np
import pandas as pd
from pydantic import BaseModel, ConfigDict, Field, model_validator
from scipy.stats import pearsonr, spearmanr

import onca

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
    statistic: Literal["pearson", "spearman"]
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
    reason: str | None = None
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


def evaluate_ir(check: IndependentReferenceCheck, table: pd.DataFrame, run_date: str) -> IROutcome:
    label = _label(check.statistic)
    expected = f"{label} >= {check.min_value:.2f}"

    needed = [check.onca_column, check.reference_column]
    if check.subset == "doubling_agree" or check.secondary_of is not None:
        # A missing doubling call is unmatched, not "not doubled".
        needed += ["onca_wgd", "absolute_wgd"]
    matched = table.dropna(subset=needed)
    n_matched = len(matched)

    def outcome(
        status: Status,
        n: int,
        statistic: str = "n/a",
        reason: str | None = None,
        coverage: float | None = None,
        agree: str | None = None,
        disagree: str | None = None,
        bands: dict[str, str] | None = None,
        median_abs_diff: float | None = None,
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
            reason=reason,
            counts_toward_status=check.counts_toward_status,
            run_date=run_date,
            onca_version=onca.__version__,
        )

    if n_matched == 0:
        return outcome("not checked", 0, reason="no matched rows")
    if n_matched < check.min_n:
        return outcome("not checked", n_matched, reason=f"{n_matched} < {check.min_n} matched rows")

    coverage: float | None = None
    agree_text: str | None = None
    disagree_text: str | None = None
    agrees = matched["onca_wgd"].astype(bool) == matched["absolute_wgd"].astype(bool)
    if check.secondary_of is not None:
        rows = matched[~agrees]
    elif check.subset == "doubling_agree":
        floor = check.coverage_floor
        if floor is None:  # the model validator rules this out
            raise ValueError(f"check {check.id}: missing coverage_floor")
        coverage = float(agrees.mean())
        if coverage < floor:
            return outcome(
                "failed",
                int(agrees.sum()),
                reason=f"not representative: doubling agreement covers {coverage:.3f} < {floor}",
                coverage=coverage,
            )
        rows = matched[agrees]
        agree_text = _describe(check.statistic, rows, check)
        disagree_text = _describe(check.statistic, matched[~agrees], check)
    else:
        rows = matched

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
        for band in PURITY_BANDS:
            bands[band] = _describe(check.statistic, _band_rows(rows, band), check)
        bands[NO_PURITY] = f"n={int(rows['absolute_purity'].isna().sum())}"

    diff = (rows[check.onca_column] - rows[check.reference_column]).abs()
    return outcome(
        "passed" if value >= check.min_value else "failed",
        n,
        statistic=f"{label}={value:.3f}",
        coverage=coverage,
        agree=agree_text,
        disagree=disagree_text,
        bands=bands,
        median_abs_diff=float(np.median(diff.to_numpy(float))),
    )


def disagreement_rows(table: pd.DataFrame) -> pd.DataFrame:
    """Patients where Onca's and ABSOLUTE's genome-doubling calls differ, sorted by index."""
    called = table.dropna(subset=["onca_wgd", "absolute_wgd"])
    differs = called["onca_wgd"].astype(bool) != called["absolute_wgd"].astype(bool)
    return called.loc[differs, DISAGREEMENT_COLUMNS].sort_index()
