"""Tests for PCAWG pooled timing selection and the blinded sanity gate (synthetic data only)."""

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from onca.evolution.registry import load_wgs_addendum
from scripts.validation import pcawg_timing as pt

CFG = load_wgs_addendum().sanity_gate


def _cohort() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "name": ["a", "b", "c", "d"],
            "donor": ["da", "db", "dc", "dd"],
            "cancer_type": ["X", "X", "Y", "Y"],
            "purity": [0.8, 0.7, 0.6, 0.5],
            "ploidy": [3.8, 2.0, 3.5, 3.9],
            "sex": ["XX", "XY", "XX", "XY"],
            "wgd_status": ["wgd", "no_wgd", "wgd", "wgd"],
        }
    )


def _labels() -> pd.DataFrame:
    # a: doubled usable; b: not doubled; c: doubled but excluded; d: doubled usable, no SNVs
    return pd.DataFrame(
        {
            "case": ["a", "b", "c", "d"],
            "cancer_type": ["X", "X", "Y", "Y"],
            "wgd": [True, False, True, True],
            "excluded": [np.nan, np.nan, "qc_fail", np.nan],
        }
    )


def _snvs() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "barcode16": pd.Categorical(["a", "a", "b", "c", "a"]),
            "chr": ["1", "2", "1", "1", "3"],
            "pos": [10, 20, 30, 40, 50],
            "ref": "C",
            "alt": "T",
            "t_ref_count": [10, 10, 10, 10, np.nan],
            "t_alt_count": [5, 5, 5, 5, 5],
        }
    )


def test_select_pcawg_doubled_only() -> None:
    sel = pt.select_pcawg(_cohort(), _labels(), _snvs())
    assert list(sel.columns) == [
        "name", "barcode16", "purity", "ploidy", "cancer_type", "n_snv", "sex",
    ]  # fmt: skip
    assert sel["name"].tolist() == ["a"]
    row = sel.iloc[0]
    assert row["barcode16"] == "a"
    assert row["n_snv"] == 2  # the SNV without a ref count does not count
    assert row["sex"] == "XX"
    assert row["purity"] == pytest.approx(0.8)


def test_select_pcawg_reads_string_booleans() -> None:
    labels = _labels().astype({"wgd": str})
    assert pt.select_pcawg(_cohort(), labels, _snvs())["name"].tolist() == ["a"]


def _pooled(tmp_path: Path, times: list[float]) -> Path:
    d = tmp_path / "pooled"
    d.mkdir()
    for i, t in enumerate(times):
        pd.DataFrame(
            {
                "pool_id": ["wgd", "arm:1p", "arm:1q"],
                "kind": ["wgd", "arm", "arm"],
                "arm": ["", "1p", "1q"],
                "status": ["ok", "ok", "ok"],
                "time": [t, 0.01, 0.99],
            }
        ).to_csv(d / f"t{i}.tsv", sep="\t", index=False)
    return d


def _published(n: int, wgd_frac: list[float]) -> pd.DataFrame:
    age = np.full(n, 60.0)
    # transform 1 - WGD.time / age == molecular time -> WGD.time = (1 - m) * age
    return pd.DataFrame(
        {
            "uuid": [f"t{i}" for i in range(n)],
            "age": age,
            "WGD.time": (1 - np.asarray(wgd_frac)) * age,
            "accel": ["5x" if i % 2 else "7.5x" for i in range(n)],
        }
    )


def test_sanity_gate_pass_fail_and_min_n(tmp_path: Path) -> None:
    rng = np.random.default_rng(0)
    mol = np.sort(rng.uniform(0.1, 0.9, 50))
    out = tmp_path / "sanity_gate.json"
    # our time tracks the transformed published value (raw WGD.time ranks the opposite way)
    res = pt.sanity_gate(
        _pooled(tmp_path, list(mol + 0.01)), _published(50, list(mol)), CFG, 1, out=out
    )
    assert res["outcome"] == "pass"
    assert res["n"] == 50
    assert res["rho"] >= 0.8
    assert res["column"] == "WGD.time" and res["transform"] == "1 - WGD.time / age"
    assert set(res["rho_by_accel"]) == {"5x", "7.5x"}
    assert json.loads(out.read_text())["outcome"] == "pass"

    # 49 tumours joined -> not enough data
    tp = tmp_path / "n49"
    tp.mkdir()
    res = pt.sanity_gate(
        _pooled(tp, list(mol[:49])), _published(49, list(mol[:49])), CFG, 1, out=out
    )
    assert res["outcome"] == "not_enough_data"
    assert res["n"] == 49
    assert res["not_run_reason"] == "sanity gate not enough data"

    # shuffled order -> fail
    ts = tmp_path / "shuf"
    ts.mkdir()
    res = pt.sanity_gate(
        _pooled(ts, list(rng.permutation(mol))), _published(50, list(mol)), CFG, 1, out=out
    )
    assert res["outcome"] == "fail"
    assert res["rho"] < CFG["min_rho"]


def test_sanity_gate_reads_only_ok_wgd_rows(tmp_path: Path) -> None:
    mol = np.linspace(0.1, 0.9, 60)
    d = _pooled(tmp_path, list(mol))
    # a tumour whose wgd pool was not timed must drop out, whatever its arm rows say
    bad = pd.read_csv(d / "t0.tsv", sep="\t")
    bad.loc[bad["kind"] == "wgd", "status"] = "too_few_clonal_snv"
    bad.to_csv(d / "t0.tsv", sep="\t", index=False)
    res = pt.sanity_gate(d, _published(60, list(mol)), CFG, 1, out=tmp_path / "s.json")
    assert res["n"] == 59
    assert res["rho"] == pytest.approx(1.0)


def test_sanity_gate_without_transform_uses_raw_column(tmp_path: Path) -> None:
    mol = np.linspace(0.1, 0.9, 60)
    cfg = {**CFG, "transform": None}
    res = pt.sanity_gate(
        _pooled(tmp_path, list(mol)), _published(60, list(mol)), cfg, 1, out=tmp_path / "s.json"
    )
    assert res["rho"] == pytest.approx(-1.0)  # raw years before diagnosis rank the other way
    assert res["outcome"] == "fail"


def test_sanity_refuses_attempt_3(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="attempt"):
        pt.sanity_gate(tmp_path, _published(1, [0.5]), CFG, 3, out=tmp_path / "s.json")
    assert not (tmp_path / "s.json").exists()


def test_sanity_cli_rejects_attempt_3() -> None:
    with pytest.raises(SystemExit):
        pt.main(["sanity", "--attempt", "3"])


def test_run_refuses_without_approved_addendum(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path))
    unapproved = load_wgs_addendum().model_copy(update={"approval_commit": None})
    monkeypatch.setattr(pt, "load_wgs_addendum", lambda: unapproved)

    def boom(*a: object, **k: object) -> None:
        raise AssertionError("run_all must not be called")

    monkeypatch.setattr(pt, "run_all", boom)
    assert pt.main(["run", "--limit", "1"]) == 2
    assert "approval" in capsys.readouterr().err
    assert pt.main(["sanity", "--attempt", "1"]) == 2
