import pandas as pd
import pytest
from pydantic import ValidationError

from onca.compare.regions import Span
from onca.independent_reference import (
    IndependentReferenceCheck,
    evaluate_region_ir,
    region_match_counts,
)

CITE = {"authors": "A", "year": 2020, "journal": "J", "doi": "10/x", "location": "Table 1"}


def make_check(**over: object) -> IndependentReferenceCheck:
    base: dict[str, object] = {
        "id": "r1",
        "output": "regions.amplification",
        "statement": "s",
        "onca_column": "onca_regions",
        "reference_column": "absolute_regions",
        "onca_definition": "d",
        "reference_definition": "d",
        "statistic": "region_f1",
        "region_type": "amplification",
        "reference_region_type": "amplification",
        "min_value": 0.5,
        "min_n": 10,
        "citation": CITE,
        "reference_file": "f",
        "reference_sha256": "0" * 64,
        "derivation": "d",
        "registered": "2026-11-11",
    }
    base.update(over)
    return IndependentReferenceCheck.model_validate(base)


def row(on: int, onm: int, rn: int, rm: int, one: int = 0, **extra: object) -> dict[str, object]:
    return {
        "onca_n": on,
        "onca_matched": onm,
        "ref_n": rn,
        "ref_matched": rm,
        "onca_onesided": one,
        "onca_wgd": False,
        "absolute_wgd": False,
        "absolute_purity": 0.7,
        **extra,
    }


def sp(rid: str, start: int, end: int) -> Span:
    return Span(rid, "amplification", "1", start, end)


def test_identical_regions_f1_one() -> None:
    table = pd.DataFrame([row(1, 1, 1, 1)] * 120)
    out = evaluate_region_ir(make_check(), table, "2026-11-11")
    assert out.status == "passed"
    assert out.statistic.startswith("f1=1.000")
    assert out.median_abs_diff is None


def test_one_sided_tumour_counts() -> None:
    table = pd.DataFrame([row(1, 1, 1, 1)] * 60 + [row(1, 0, 0, 0)] * 60)
    out = evaluate_region_ir(make_check(min_value=0.6), table, "2026-11-11")
    assert out.statistic.startswith("f1=0.667")
    assert "precision=0.500" in out.statistic
    assert "recall=1.000" in out.statistic
    assert out.status == "passed"


def test_no_regions_either_side_excluded_and_noted() -> None:
    table = pd.DataFrame([row(1, 1, 1, 1)] * 20 + [row(0, 0, 0, 0)] * 5)
    out = evaluate_region_ir(make_check(), table, "2026-11-11")
    assert out.n == 20
    assert out.note == "no regions either side: n=5"


def test_onesided_reports_nested_amplicon() -> None:
    onca = [sp("o1", 1_000_000, 1_299_999)]
    ref = [sp("a1", 1, 20_000_000)]
    c = region_match_counts(onca, ref)
    assert c["onca_matched"] == 0
    assert c["onca_onesided"] == 1
    assert c["onca_n"] == 1
    assert c["ref_n"] == 1


def test_split_counts_as_matched() -> None:
    onca = [sp("o1", 1, 1000)]
    ref = [sp("a1", 1, 500), sp("a2", 501, 1000)]
    c = region_match_counts(onca, ref)
    assert c["onca_matched"] == 1
    assert c["ref_matched"] == 2
    assert c["onca_onesided"] == 1


def test_doubling_floor_fails() -> None:
    rows = [row(1, 1, 1, 1)] * 70 + [row(1, 1, 1, 1, onca_wgd=True)] * 30
    out = evaluate_region_ir(
        make_check(subset="doubling_agree", coverage_floor=0.75), pd.DataFrame(rows), "d"
    )
    assert out.status == "failed"
    assert out.reason is not None and out.reason.startswith("not representative")


def test_doubling_agree_texts_and_bands() -> None:
    rows = [row(1, 1, 1, 1)] * 80 + [row(1, 0, 1, 0, onca_wgd=True)] * 20
    rows[0] = {**rows[0], "absolute_purity": float("nan")}
    out = evaluate_region_ir(
        make_check(subset="doubling_agree", coverage_floor=0.75, purity_bands=True),
        pd.DataFrame(rows),
        "d",
    )
    assert out.agree == "f1=1.000 (n=80)"
    assert out.disagree == "f1=0.000 (n=20)"
    assert out.purity_bands["0.6-0.8"] == "f1=1.000 (n=79)"
    assert out.purity_bands["no purity"] == "n=1"


def test_region_check_needs_types() -> None:
    with pytest.raises(ValidationError):
        make_check(region_type=None)
    with pytest.raises(ValidationError):
        make_check(reference_region_type=None)


def test_median_tumour_f1_reported_not_a_pass_mark() -> None:
    # Per-tumour f1: 1.0 (x50), 0.0 one-sided (x30, Onca only), 0.0 one-sided (x30, ref only).
    rows = [row(1, 1, 1, 1)] * 50 + [row(1, 0, 0, 0)] * 30 + [row(0, 0, 1, 0)] * 30
    out = evaluate_region_ir(make_check(min_value=0.1), pd.DataFrame(rows), "d")
    assert out.median_tumour_f1 == 0.0
    assert "median per-tumour f1=0.000" in out.statistic
    assert out.status == "passed"  # pooled f1 decides, not the median


def test_median_tumour_f1_ignores_empty_tumours_and_uses_pair_formula() -> None:
    # Two regions each side, one matched each: p=r=0.5, f1=0.5. Empty tumours are excluded.
    rows = [row(2, 1, 2, 1)] * 120 + [row(0, 0, 0, 0)] * 40
    out = evaluate_region_ir(make_check(), pd.DataFrame(rows), "d")
    assert out.median_tumour_f1 == 0.5
    assert out.status == "passed"
