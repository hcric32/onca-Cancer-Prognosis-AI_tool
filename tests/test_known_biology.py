from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest

from onca.known_biology import (
    Citation,
    Event,
    KnownBiologyCheck,
    active_checks,
    evaluate,
    load_checks,
)

CITATION = Citation(
    authors="A et al.",
    year=2020,
    journal="J",
    doi="10.0/x",
    location="Table 1",
    published_value="x",
    cohort="TCGA",
)


def _check(**kw: object) -> KnownBiologyCheck:
    base: dict[str, object] = {
        "id": "c1",
        "output": "gene_cn",
        "statement": "s",
        "dataset": "reference",
        "kind": "frequency",
        "feature": "gene_cn.state.ERBB2",
        "event": Event(op="eq", value=2),
        "cancer_type": "BRCA",
        "expected_low": 0.0,
        "expected_high": 1.0,
        "citation": CITATION,
        "derivation": "d",
        "registered": "2026-11-03",
    }
    base.update(kw)
    return KnownBiologyCheck.model_validate(base)


def _frame(rows: list[tuple[str, str, str, float]]) -> pd.DataFrame:
    return pd.DataFrame(rows, columns=["case", "cancer_type", "feature", "value"])


def _cases(
    cancer: str, n: int, feature: str, n_event: int, value: float, start: int = 0
) -> list[tuple[str, str, str, float]]:
    return [(f"{cancer}-{start + i}", cancer, feature, value) for i in range(n_event)] + [
        (f"{cancer}-{start + i}", cancer, "other", 0.0) for i in range(n_event, n)
    ]


def test_frequency_pass() -> None:
    frame = _frame(_cases("BRCA", 100, "gene_cn.state.ERBB2", 13, 2))
    out = evaluate(_check(expected_low=0.08, expected_high=0.18), frame, "2026-11-03")
    assert out.status == "passed"
    assert out.observed == "0.130 (13/100)"
    assert out.n == 100


def test_frequency_fail() -> None:
    frame = _frame(_cases("BRCA", 100, "gene_cn.state.ERBB2", 13, 2))
    out = evaluate(_check(expected_low=0.20, expected_high=0.30), frame, "2026-11-03")
    assert out.status == "failed"


def test_frequency_denominator_is_all_cases_of_type() -> None:
    rows = _cases("BRCA", 50, "gene_cn.state.ERBB2", 10, 2)
    rows += [(f"X{i}", "LUAD", "other", 0.0) for i in range(60)]
    out = evaluate(_check(expected_low=0.1, expected_high=0.3), _frame(rows), "2026-11-03")
    assert out.n == 50
    assert out.observed == "0.200 (10/50)"
    assert out.status == "passed"


def _enrich_frame(gbm_hits: int, rest_hits: int) -> pd.DataFrame:
    f = "gene_cn.state.CDKN2A"
    rows = _cases("GBM", 100, f, gbm_hits, -2)
    rows += _cases("LUAD", 200, f, rest_hits, -2)
    return _frame(rows)


def _enrich(**kw: object) -> KnownBiologyCheck:
    return _check(
        kind="enrichment",
        feature="gene_cn.state.CDKN2A",
        event=Event(op="eq", value=-2),
        cancer_type="GBM",
        compare_to=["REST"],
        alpha=0.01,
        **kw,
    )


def test_enrichment_binary_fisher() -> None:
    out = evaluate(_enrich(), _enrich_frame(40, 5), "2026-11-03")
    assert out.status == "passed"
    assert out.statistic.startswith("p=")
    rev = evaluate(_enrich(), _enrich_frame(5, 40), "2026-11-03")
    assert rev.status == "failed"


def test_enrichment_continuous_mannwhitney() -> None:
    rows = [(f"o{i}", "OV", "wgii.wgii", 0.5 + i / 1000) for i in range(50)]
    rows += [(f"t{i}", "THCA", "wgii.wgii", 0.1 + i / 1000) for i in range(50)]
    check = _check(
        kind="enrichment",
        output="wgii",
        feature="wgii.wgii",
        event=None,
        cancer_type="OV",
        compare_to=["THCA"],
        alpha=0.01,
    )
    out = evaluate(check, _frame(rows), "2026-11-03")
    assert out.status == "passed"


def _rank_frame(rates: dict[str, int]) -> pd.DataFrame:
    rows: list[tuple[str, str, str, float]] = []
    for t, hits in rates.items():
        rows += _cases(t, 100, "f", hits, 1)
    return _frame(rows)


def _rank_check() -> KnownBiologyCheck:
    return _check(
        kind="rank_correlation",
        feature="f",
        event=Event(op="present"),
        cancer_type=None,
        expected_per_type={"A": 0.1, "B": 0.2, "C": 0.3, "D": 0.4, "E": 0.5, "F": 0.6},
        min_rho=0.6,
    )


def test_rank_correlation() -> None:
    ok = evaluate(
        _rank_check(),
        _rank_frame(dict(zip("ABCDEF", [10, 20, 30, 40, 50, 60], strict=True))),
        "2026-11-03",
    )
    assert ok.status == "passed"
    assert ok.statistic.startswith("Spearman rho=")
    bad = evaluate(
        _rank_check(),
        _rank_frame(dict(zip("ABCDEF", [60, 50, 40, 30, 20, 10], strict=True))),
        "2026-11-03",
    )
    assert bad.status == "failed"


def test_too_few_cases_not_checked() -> None:
    frame = _frame(_cases("BRCA", 12, "gene_cn.state.ERBB2", 2, 2))
    out = evaluate(_check(expected_low=0.0, expected_high=1.0), frame, "2026-11-03")
    assert out.status == "not checked"
    assert out.reason is not None and "12 < 30" in out.reason


def test_superseded_not_active() -> None:
    a = _check(id="a", superseded_by="b")
    b = _check(id="b")
    assert [c.id for c in active_checks([a, b])] == ["b"]


def _write(tmp_path: Path, checks: list[KnownBiologyCheck]) -> Path:
    p = tmp_path / "checks.json"
    p.write_text(json.dumps([c.model_dump(mode="json") for c in checks]))
    return p


def test_load_roundtrip_and_packaged_default(tmp_path: Path) -> None:
    assert len(load_checks(_write(tmp_path, [_check(id="a"), _check(id="b")]))) == 2
    assert isinstance(load_checks(), list)


def test_load_rejects_dangling_superseded_by(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="superseded_by"):
        load_checks(_write(tmp_path, [_check(id="a", superseded_by="zzz")]))


def test_load_rejects_duplicate_ids(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="duplicate"):
        load_checks(_write(tmp_path, [_check(id="a"), _check(id="a")]))


def test_registered_statements_carry_no_dates() -> None:
    """Statements reach chat's closing line, which must pass the egress date screen."""
    from onca.agent.egress import _DATES
    from onca.known_biology import load_checks

    for check in load_checks():
        assert not any(p.search(check.statement) for p in _DATES), check.id


def test_rank_correlation_of_constant_values_is_not_checked_not_failed() -> None:
    out = evaluate(_rank_check(), _rank_frame(dict.fromkeys("ABCDEF", 30)), "2026-11-03")
    assert out.status == "not checked"
    assert out.reason == "observed values constant"


def test_rest_leaves_out_small_types_and_says_so() -> None:
    frame = _enrich_frame(40, 5)
    small = _frame(_cases("TINY", 10, "gene_cn.state.CDKN2A", 0, -2))
    out = evaluate(_enrich(), pd.concat([frame, small]), "2026-11-03")
    assert out.status == "passed"
    assert "REST leaves out TINY" in out.observed
    assert "REST leaves out" not in evaluate(_enrich(), frame, "2026-11-03").observed


def test_rest_with_no_other_type_with_enough_cases_is_not_checked() -> None:
    gbm_only = _frame(_cases("GBM", 100, "gene_cn.state.CDKN2A", 40, -2))
    out = evaluate(_enrich(), gbm_only, "2026-11-03")
    assert out.status == "not checked" and out.reason is not None
    assert "no other cancer type" in out.reason
    tiny = pd.concat([gbm_only, _frame(_cases("TINY", 5, "gene_cn.state.CDKN2A", 0, -2))])
    assert evaluate(_enrich(), tiny, "2026-11-03").status == "not checked"


def test_named_comparison_type_under_min_n_is_still_not_checked() -> None:
    check = _enrich(min_n=30)
    check = check.model_copy(update={"compare_to": ["TINY"]})
    frame = pd.concat(
        [_enrich_frame(40, 5), _frame(_cases("TINY", 10, "gene_cn.state.CDKN2A", 0, -2))]
    )
    assert evaluate(check, frame, "2026-11-03").status == "not checked"


@pytest.mark.parametrize(
    ("kind", "fields", "missing"),
    [
        ("frequency", {"expected_low": None}, "expected_low"),
        ("frequency", {"event": None}, "event"),
        ("frequency", {"cancer_type": None}, "cancer_type"),
        ("enrichment", {"alpha": None, "compare_to": ["REST"]}, "alpha"),
        ("enrichment", {"compare_to": [], "alpha": 0.01}, "compare_to"),
        ("rank_correlation", {"min_rho": None, "expected_per_type": {"A": 1.0}}, "min_rho"),
        ("rank_correlation", {"min_rho": 0.5}, "expected_per_type"),
    ],
)
def test_required_fields_are_checked_per_kind_at_load(
    kind: str, fields: dict[str, object], missing: str
) -> None:
    with pytest.raises(ValueError, match=missing):
        _check(kind=kind, **fields)


def test_zero_is_a_valid_number_for_a_required_field() -> None:
    assert _check(expected_low=0.0, expected_high=0.0).expected_low == 0.0


def test_min_n_must_be_positive() -> None:
    with pytest.raises(ValueError, match="min_n"):
        _check(min_n=0)


def test_event_comparison_needs_a_value() -> None:
    with pytest.raises(ValueError, match="needs a value"):
        Event(op="ge")
    assert Event(op="present").value is None
