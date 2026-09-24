"""Unit tests for the concordance metric helpers (no reference data needed)."""

import math

import pandas as pd
import pytest

from tests.concordance.metrics import signature_concordance


def frame(**cols: list[float]) -> pd.DataFrame:
    return pd.DataFrame(cols, index=[f"c{i}" for i in range(len(next(iter(cols.values()))))])


def test_per_signature_rho_and_median() -> None:
    ours = frame(CX1=[1, 2, 3, 4], CX2=[4, 3, 2, 1], CX3=[1, 2, 4, 3])
    published = frame(CX1=[1, 2, 3, 4], CX2=[1, 2, 3, 4], CX3=[1, 2, 3, 4])
    result = signature_concordance(ours, published)
    assert result.rhos["CX1"] == pytest.approx(1.0)
    assert result.rhos["CX2"] == pytest.approx(-1.0)
    assert result.rhos["CX3"] == pytest.approx(0.8)
    assert result.median_rho == pytest.approx(0.8)
    assert result.constant == []
    assert result.collapsed == []
    assert result.n_cases == 4


def test_constant_columns_are_excluded_from_median_and_collapse_is_reported() -> None:
    ours = frame(CX1=[1, 2, 3, 4], CX7=[0, 0, 0, 0], CX9=[5, 5, 5, 5])
    published = frame(CX1=[1, 2, 3, 4], CX7=[0.1, 0.4, 0.2, 0.3], CX9=[2, 2, 2, 2])
    result = signature_concordance(ours, published)
    assert set(result.rhos) == {"CX1"}
    assert not math.isnan(result.median_rho)
    assert result.median_rho == pytest.approx(1.0)
    assert result.constant == ["CX7", "CX9"]
    # CX7 varies in the published data but is constant in ours: a failure.
    # CX9 is constant on both sides: reported but not a failure.
    assert result.collapsed == ["CX7"]
    lines = result.report_lines()
    assert any("CX7" in line and "constant — cannot correlate" in line for line in lines)
    assert any(line.startswith("CX1: rho=1.000") for line in lines)


def test_only_shared_cases_and_signatures_are_compared() -> None:
    ours = frame(CX1=[1, 2, 3, 4], CX99=[1, 2, 3, 4])
    published = pd.DataFrame({"CX1": [4, 3, 2]}, index=["c1", "c2", "c3"])
    result = signature_concordance(ours, published)
    assert result.n_cases == 3
    assert set(result.rhos) == {"CX1"}
