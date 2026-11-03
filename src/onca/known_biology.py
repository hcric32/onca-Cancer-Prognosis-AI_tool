"""Known-biology checks: published pass marks run across TCGA tumours, scored
passed / failed / not checked."""

from __future__ import annotations

import json
import operator
from collections.abc import Callable
from importlib.resources import files
from pathlib import Path
from typing import Literal

import pandas as pd
from pydantic import BaseModel, ConfigDict
from scipy.stats import fisher_exact, mannwhitneyu, spearmanr

import onca

Status = Literal["passed", "failed", "not checked"]


class Citation(BaseModel):
    authors: str
    year: int
    journal: str
    doi: str
    location: str
    published_value: str
    cohort: str


class Event(BaseModel):
    op: Literal["eq", "ge", "le", "present"]
    value: float | None = None


class KnownBiologyCheck(BaseModel):
    model_config = ConfigDict(extra="forbid")

    id: str
    output: str
    statement: str
    dataset: Literal["reference", "cin_unrounded"]
    kind: Literal["frequency", "enrichment", "rank_correlation"]
    feature: str
    event: Event | None = None
    gene: str | None = None
    arm: str | None = None
    cancer_type: str | None = None
    compare_to: list[str] | None = None
    expected_low: float | None = None
    expected_high: float | None = None
    expected_per_type: dict[str, float] | None = None
    alpha: float | None = None
    min_rho: float | None = None
    min_n: int = 30
    citation: Citation
    derivation: str
    registered: str
    superseded_by: str | None = None


class CheckOutcome(BaseModel):
    id: str
    output: str
    statement: str
    gene: str | None = None
    arm: str | None = None
    cancer_type: str | None = None
    status: Status
    observed: str
    expected: str
    statistic: str
    n: int
    reason: str | None = None
    run_date: str
    onca_version: str


def load_checks(path: Path | None = None) -> list[KnownBiologyCheck]:
    text = (
        path.read_text()
        if path is not None
        else files("onca").joinpath("data", "known_biology_checks.json").read_text()
    )
    checks = [KnownBiologyCheck.model_validate(r) for r in json.loads(text)]
    ids = [c.id for c in checks]
    dupes = sorted({i for i in ids if ids.count(i) > 1})
    if dupes:
        raise ValueError(f"duplicate check ids: {', '.join(dupes)}")
    for c in checks:
        if c.superseded_by is not None and c.superseded_by not in ids:
            raise ValueError(f"check {c.id}: superseded_by {c.superseded_by!r} does not exist")
    return checks


def active_checks(checks: list[KnownBiologyCheck]) -> list[KnownBiologyCheck]:
    return [c for c in checks if c.superseded_by is None]


_OPS: dict[str, Callable[[float, float], bool]] = {
    "eq": operator.eq,
    "ge": operator.ge,
    "le": operator.le,
}


def _has_event(rows: pd.DataFrame, event: Event) -> pd.Series:
    """Per case (index = case): does it have the event."""
    if event.op == "present":
        return rows.groupby("case")["value"].size() > 0
    assert event.value is not None
    op = _OPS[event.op]
    target = event.value
    hit = rows["value"].map(lambda v: op(float(v), target))
    return hit.groupby(rows["case"]).any()


def _group_rate(values: pd.DataFrame, check: KnownBiologyCheck, cancer: str) -> tuple[int, int]:
    """(cases with event, all cases of the type). Cases with no row count in the denominator."""
    assert check.event is not None
    group = values[values["cancer_type"] == cancer]
    rows = group[group["feature"] == check.feature]
    hits = int(_has_event(rows, check.event).sum()) if len(rows) else 0
    return hits, int(group["case"].nunique())


def _group_values(
    values: pd.DataFrame, check: KnownBiologyCheck, cancers: list[str]
) -> list[float]:
    sel = values[values["cancer_type"].isin(cancers) & (values["feature"] == check.feature)]
    return [float(v) for v in sel["value"]]


def _p(p: float) -> str:
    return f"p={p:.1e}"


def _rate(hits: int, n: int) -> str:
    return f"{hits / n:.3f} ({hits}/{n})" if n else "n/a (0/0)"


def evaluate(check: KnownBiologyCheck, values: pd.DataFrame, run_date: str) -> CheckOutcome:
    def outcome(
        status: Status,
        observed: str,
        expected: str,
        statistic: str,
        n: int,
        reason: str | None = None,
    ) -> CheckOutcome:
        return CheckOutcome(
            id=check.id,
            output=check.output,
            statement=check.statement,
            gene=check.gene,
            arm=check.arm,
            cancer_type=check.cancer_type,
            status=status,
            observed=observed,
            expected=expected,
            statistic=statistic,
            n=n,
            reason=reason,
            run_date=run_date,
            onca_version=onca.__version__,
        )

    def too_few(name: str, n: int, expected: str) -> CheckOutcome:
        return outcome(
            "not checked", "n/a", expected, "n/a", n, f"{name} has {n} < {check.min_n} cases"
        )

    sizes = values.groupby("cancer_type")["case"].nunique()

    def size(cancer: str) -> int:
        return int(sizes.get(cancer, 0))

    if check.kind == "frequency":
        assert check.cancer_type and check.event
        assert check.expected_low is not None and check.expected_high is not None
        expected = f"{check.expected_low:.3f} to {check.expected_high:.3f}"
        hits, n = _group_rate(values, check, check.cancer_type)
        if n < check.min_n:
            return too_few(check.cancer_type, n, expected)
        rate = hits / n
        ok = check.expected_low <= rate <= check.expected_high
        return outcome(
            "passed" if ok else "failed", _rate(hits, n), expected, f"rate={rate:.3f}", n
        )

    if check.kind == "enrichment":
        assert check.cancer_type and check.compare_to and check.alpha is not None
        others = (
            sorted(c for c in sizes.index if c != check.cancer_type)
            if check.compare_to == ["REST"]
            else check.compare_to
        )
        expected = f"one-sided p < {check.alpha:g}"
        for name in [check.cancer_type, *others]:
            if size(name) < check.min_n:
                return too_few(name, size(name), expected)
        n = size(check.cancer_type)
        if check.event is not None:
            g_hits, g_n = _group_rate(values, check, check.cancer_type)
            r_hits = r_n = 0
            for name in others:
                h, m = _group_rate(values, check, name)
                r_hits, r_n = r_hits + h, r_n + m
            table = [[g_hits, g_n - g_hits], [r_hits, r_n - r_hits]]
            p = float(fisher_exact(table, alternative="greater").pvalue)
            observed = f"{_rate(g_hits, g_n)} vs {_rate(r_hits, r_n)}"
        else:
            a = _group_values(values, check, [check.cancer_type])
            b = _group_values(values, check, others)
            if not a or not b:
                return outcome(
                    "not checked", "n/a", expected, "n/a", n, "no values for the feature"
                )
            p = float(mannwhitneyu(a, b, alternative="greater").pvalue)
            observed = f"median {pd.Series(a).median():.3f} vs {pd.Series(b).median():.3f}"
        return outcome("passed" if p < check.alpha else "failed", observed, expected, _p(p), n)

    assert check.expected_per_type and check.min_rho is not None
    expected = f"Spearman rho >= {check.min_rho:.2f}"
    xs: list[float] = []
    ys: list[float] = []
    total = 0
    for cancer, exp in check.expected_per_type.items():
        if size(cancer) < check.min_n:
            continue
        if check.event is not None:
            hits, n = _group_rate(values, check, cancer)
            obs = hits / n
        else:
            vals = _group_values(values, check, [cancer])
            if not vals:
                continue
            obs = float(pd.Series(vals).median())
        xs.append(exp)
        ys.append(obs)
        total += size(cancer)
    if len(xs) < 4:
        return outcome(
            "not checked", "n/a", expected, "n/a", total, f"only {len(xs)} types have enough cases"
        )
    rho = float(spearmanr(xs, ys).statistic)
    observed = ", ".join(f"{y:.3f}" for y in ys)
    return outcome(
        "passed" if rho >= check.min_rho else "failed",
        f"{len(xs)} types: {observed}",
        expected,
        f"Spearman rho={rho:.2f}",
        total,
    )
