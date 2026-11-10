import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from pydantic import ValidationError

from onca.independent_reference import (
    IndependentReferenceCheck,
    disagreement_rows,
    evaluate_ir,
    load_ir_checks,
    verify_reference_files,
)
from onca.reference.pancanatlas import THORSSON_SHA256, read_cbioportal_fga

CITE = {"authors": "A", "year": 2020, "journal": "J", "doi": "10/x", "location": "Table 1"}


def make_check(**over: object) -> IndependentReferenceCheck:
    base: dict[str, object] = {
        "id": "c1",
        "output": "ploidy.fraction_genome_altered",
        "statement": "s",
        "onca_column": "onca_fga",
        "reference_column": "thorsson_fga",
        "onca_definition": "d",
        "reference_definition": "d",
        "statistic": "pearson",
        "min_value": 0.9,
        "min_n": 10,
        "citation": CITE,
        "reference_file": "f",
        "reference_sha256": "0" * 64,
        "derivation": "d",
        "registered": "2026-11-06",
    }
    base.update(over)
    return IndependentReferenceCheck.model_validate(base)


def make_table(n: int = 200, noise: float = 0.01, seed: int = 0) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.uniform(0, 1, n)
    wgd = rng.uniform(size=n) < 0.5
    return pd.DataFrame(
        {
            "cancer_type": "BRCA",
            "onca_fga": x,
            "thorsson_fga": x + rng.normal(0, noise, n),
            "onca_wgd": wgd,
            "absolute_wgd": wgd,
            "absolute_purity": rng.uniform(0.1, 0.95, n),
            "ascat_ploidy": 2.0,
            "absolute_ploidy": 2.0,
            "onca_wgii": 0.1,
            "recount_wgii": 0.1,
            "onca_major_cn_fraction": 0.2,
            "recount_major_cn_fraction": 0.2,
        },
        index=[f"P{i:04d}" for i in range(n)],
    )


def test_pearson_pass_and_fail() -> None:
    ok = evaluate_ir(make_check(), make_table(), "2026-11-06")
    assert ok.status == "passed" and ok.statistic.startswith("r=") and ok.expected == "r >= 0.90"
    bad = evaluate_ir(make_check(), make_table(noise=2.0), "2026-11-06")
    assert bad.status == "failed"
    assert ok.median_abs_diff is not None and ok.run_date == "2026-11-06" and ok.onca_version


def test_spearman_used_when_registered() -> None:
    t = make_table()
    t["thorsson_fga"] = np.exp(8 * t["onca_fga"])  # monotone, far from linear
    sp = evaluate_ir(make_check(statistic="spearman", min_value=0.99), t, "d")
    assert sp.status == "passed" and sp.statistic.startswith("rho=")
    assert sp.expected == "rho >= 0.99"
    assert evaluate_ir(make_check(statistic="pearson", min_value=0.99), t, "d").status == "failed"


def test_nan_rows_dropped_and_counted() -> None:
    t = make_table()
    t.loc[t.index[:20], "thorsson_fga"] = np.nan
    t.loc[t.index[20:30], "onca_fga"] = np.nan
    o = evaluate_ir(make_check(), t, "d")
    assert o.n_matched == 170 and o.n == 170


def test_doubling_agree_below_floor_fails() -> None:
    t = make_table()
    flip = t.index[:60]  # 70% agree
    t.loc[flip, "absolute_wgd"] = ~t.loc[flip, "absolute_wgd"]
    o = evaluate_ir(make_check(subset="doubling_agree", coverage_floor=0.75), t, "d")
    assert o.status == "failed" and o.coverage == pytest.approx(0.7)
    assert o.reason is not None and o.reason.startswith("not representative")
    assert "0.700 < 0.75" in o.reason
    assert o.n_matched == 200


def test_doubling_agree_reports_both_groups() -> None:
    t = make_table()
    flip = t.index[:30]  # 85% agree
    t.loc[flip, "absolute_wgd"] = ~t.loc[flip, "absolute_wgd"]
    o = evaluate_ir(make_check(subset="doubling_agree", coverage_floor=0.75), t, "d")
    assert o.status == "passed" and o.n == 170 and o.n_matched == 200
    assert o.agree is not None and o.agree.endswith("(n=170)") and o.agree.startswith("r=")
    assert o.disagree is not None and o.disagree.endswith("(n=30)")


def test_secondary_uses_disagreeing_rows_only() -> None:
    t = make_table()
    flip = t.index[:40]
    t.loc[flip, "absolute_wgd"] = ~t.loc[flip, "absolute_wgd"]
    o = evaluate_ir(make_check(secondary_of="main", min_n=10), t, "d")
    assert o.n == 40 and o.n_matched == 200


def test_purity_bands_reported_not_scored() -> None:
    t = make_table()
    low = t["absolute_purity"] <= 0.4
    rng = np.random.default_rng(5)
    t.loc[low, "thorsson_fga"] = rng.uniform(0, 1, int(low.sum()))  # wreck one band
    plain = evaluate_ir(make_check(min_value=0.5), t, "d")
    banded = evaluate_ir(make_check(min_value=0.5, purity_bands=True), t, "d")
    assert banded.status == plain.status == "passed"
    assert list(banded.purity_bands) == ["<=0.4", "0.4-0.6", "0.6-0.8", ">0.8", "no purity"]
    assert banded.purity_bands["no purity"] == "n=0"
    assert banded.purity_bands["<=0.4"].startswith("r=")
    assert plain.purity_bands == {}


def test_too_few_not_checked() -> None:
    o = evaluate_ir(make_check(min_n=500), make_table(), "d")
    assert o.status == "not checked" and o.reason is not None


def test_constant_input_not_checked_not_failed() -> None:
    t = make_table()
    t["thorsson_fga"] = 0.3
    for stat in ("pearson", "spearman"):
        o = evaluate_ir(make_check(statistic=stat), t, "d")
        assert o.status == "not checked" and o.reason


def test_disagreement_rows_columns_and_order() -> None:
    t = make_table(n=10)
    t["onca_wgd"] = False
    t["absolute_wgd"] = False
    for i in ("P0007", "P0002"):
        t.loc[i, "absolute_wgd"] = True
    d = disagreement_rows(t)
    assert list(d.index) == ["P0002", "P0007"]
    assert list(d.columns) == [
        "cancer_type", "onca_wgd", "absolute_wgd", "ascat_ploidy", "absolute_ploidy",
        "onca_wgii", "recount_wgii", "onca_major_cn_fraction", "recount_major_cn_fraction",
    ]  # fmt: skip


def _write(tmp_path: Path, rows: list[dict[str, object]]) -> Path:
    p = tmp_path / "c.json"
    p.write_text(json.dumps(rows))
    return p


def _row(**over: object) -> dict[str, object]:
    return make_check(**over).model_dump()


def test_load_ir_checks_rejects_duplicates(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="duplicate"):
        load_ir_checks(_write(tmp_path, [_row(), _row()]))


def test_load_ir_checks_superseded_by_must_exist(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="superseded_by"):
        load_ir_checks(_write(tmp_path, [_row(superseded_by="nope")]))
    assert len(load_ir_checks(_write(tmp_path, [_row()]))) == 1


def test_doubling_agree_requires_floor() -> None:
    with pytest.raises(ValidationError, match="coverage_floor"):
        make_check(subset="doubling_agree")


def test_min_n_at_least_one() -> None:
    with pytest.raises(ValidationError):
        make_check(min_n=0)


def _with_nan_wgd(t: pd.DataFrame) -> pd.DataFrame:
    t = t.copy()
    t["onca_wgd"] = t["onca_wgd"].astype(object)
    t["absolute_wgd"] = t["absolute_wgd"].astype(object)
    t.loc[t.index[:20], "absolute_wgd"] = np.nan
    t.loc[t.index[20:30], "onca_wgd"] = np.nan
    return t


def test_nan_wgd_rows_unmatched_for_doubling_agree() -> None:
    t = _with_nan_wgd(make_table())
    o = evaluate_ir(make_check(subset="doubling_agree", coverage_floor=0.75), t, "d")
    assert o.n_matched == 170 and o.n == 170
    assert o.coverage == pytest.approx(1.0)
    assert o.disagree is not None and o.disagree.endswith("(n=0)")


def test_nan_wgd_rows_unmatched_for_secondary() -> None:
    t = _with_nan_wgd(make_table())
    flip = t.index[30:70]
    t.loc[flip, "absolute_wgd"] = ~t.loc[flip, "absolute_wgd"].astype(bool)
    o = evaluate_ir(make_check(secondary_of="main"), t, "d")
    assert o.n_matched == 170 and o.n == 40


def test_nan_wgd_not_listed_as_disagreement() -> None:
    t = _with_nan_wgd(make_table(n=200))
    assert disagreement_rows(t).empty


def test_small_n_matched_low_coverage_not_checked() -> None:
    t = make_table(n=5)
    t.loc[t.index[:2], "absolute_wgd"] = ~t.loc[t.index[:2], "absolute_wgd"]  # 60% agree
    o = evaluate_ir(make_check(subset="doubling_agree", coverage_floor=0.75, min_n=10), t, "d")
    assert o.status == "not checked" and o.reason is not None and "5 < 10" in o.reason


def test_tumours_without_purity_are_counted_in_bands() -> None:
    t = make_table()
    t.loc[t.index[:7], "absolute_purity"] = np.nan
    o = evaluate_ir(make_check(min_value=0.5, purity_bands=True), t, "d")
    assert o.purity_bands["no purity"] == "n=7"
    bands = {k: v for k, v in o.purity_bands.items() if k != "no purity"}
    banded = sum(int(v.split("(n=")[1].rstrip(")")) for v in bands.values())
    assert banded + 7 == o.n


def test_verify_reference_files(tmp_path: Path) -> None:
    import hashlib

    f = tmp_path / "ref.tsv"
    f.write_text("a\n1\n")
    digest = hashlib.sha256(f.read_bytes()).hexdigest()
    good = make_check(reference_file="ref.tsv", reference_sha256=digest)
    verify_reference_files([good], {"ref.tsv": f})
    bad = make_check(id="c2", reference_file="ref.tsv", reference_sha256="0" * 64)
    with pytest.raises(ValueError, match=r"c2: ref\.tsv sha256"):
        verify_reference_files([good, bad], {"ref.tsv": f})
    with pytest.raises(ValueError, match=r"no path for c1's reference file ref\.tsv"):
        verify_reference_files([good], {})


def test_thorsson_hash_constant_matches_registry() -> None:
    thorsson = next(c for c in load_ir_checks() if c.id == "fga_thorsson")
    assert thorsson.reference_sha256 == THORSSON_SHA256


def test_cbioportal_reader_rejects_non_finite(tmp_path: Path) -> None:
    f = tmp_path / "cbio.tsv"
    rows = ["sample_id\tfraction_genome_altered", "TCGA-AA-0001-01\t0.2", "TCGA-AA-0002-01\tinf"]
    f.write_text("\n".join(rows) + "\n")
    with pytest.raises(ValueError, match="non-finite"):
        read_cbioportal_fga(f)
    f.write_text("\n".join(rows[:2]) + "\n")
    assert read_cbioportal_fga(f).tolist() == [0.2]
