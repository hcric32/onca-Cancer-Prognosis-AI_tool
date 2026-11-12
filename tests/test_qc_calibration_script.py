"""Tests for the QC calibration script (small synthetic raw folder, no real data)."""

import json
from pathlib import Path

import pandas as pd

from scripts.validation import qc_calibration

HEADER = "sample\tchr\tstartpos\tendpos\tnMajor\tnMinor"
QUANTILE_KEYS = ["0.5", "0.9", "0.95", "0.98", "0.99", "0.995", "0.999"]


def _raw_dir(tmp_path: Path) -> Path:
    raw = tmp_path / "raw"
    (raw / "segments").mkdir(parents=True)
    (raw / "summary.tsv").write_text(
        "name\tcancer_type\tpurity\tploidy\tWGD\tQC\n"
        "clean\tBRCA\t0.8\t2.0\t0\tPass\n"
        "noisy\tCOAD\t0.8\t2.0\t0\tPass\n"
        "rejected\tCOAD\t0.8\t2.0\t0\tFail\n"
    )
    clean = ["clean\t1\t1\t100000000\t1\t1", "clean\t2\t1\t100000000\t2\t1"]
    noisy = [f"noisy\t1\t{i * 200_000 + 1}\t{i * 200_000 + 100_000}\t0\t0" for i in range(60)]
    noisy.append("noisy\t1\t20000001\t100000000\t1\t1")
    for name, rows in (("clean", clean), ("noisy", noisy), ("rejected", clean)):
        (raw / "segments" / f"{name}.segments.txt").write_text(
            HEADER + "\n" + "\n".join(rows) + "\n"
        )
    return raw


def test_one_row_per_pass_tumour_and_noisy_fails(tmp_path: Path) -> None:
    df, summary = qc_calibration.calibrate(_raw_dir(tmp_path))
    assert list(df["case"]) == ["clean", "noisy"]
    by = df.set_index("case")
    assert by.loc["noisy", "noisy_profile_status"] == "failed"
    assert by.loc["clean", "noisy_profile_status"] == "passed"
    assert by.loc["noisy", "hd_count_non_fragile"] == 60
    assert by.loc["noisy", "verdict"] == "fails"
    assert set(summary["hd_count_non_fragile_quantiles"]) == set(QUANTILE_KEYS)
    assert summary["n_tumours"] == 2
    assert summary["flag_rate_overall"]["noisy_profile"] == 0.5
    assert summary["flag_rate_by_cancer_type"]["COAD"]["noisy_profile"] == 1.0
    assert set(summary["noisy_flag_rate_at_cutoff"]) == {str(c) for c in range(10, 31)}
    # the combined rate is the count rule OR total HD over 25 Mb; the noisy case has 60 HDs
    assert set(summary["noisy_combined_flag_rate_at_cutoff"]) == {str(c) for c in range(10, 31)}
    assert summary["noisy_combined_flag_rate_at_cutoff"]["12"] == 0.5
    assert summary["noisy_flag_rate_at_cutoff"]["12"] == 0.5
    assert summary["outliers"]["TCGA-AG-A02G"] == "not_in_cohort"


def test_main_writes_both_outputs(tmp_path: Path) -> None:
    out = tmp_path / "out"
    assert qc_calibration.main(["--raw", str(_raw_dir(tmp_path)), "--out-dir", str(out)]) == 0
    tsv = pd.read_csv(out / "qc_calibration.tsv", sep="\t")
    assert len(tsv) == 2
    assert {"hd_count", "hd_total_bp", "verdict", "impossible_fit_value"} <= set(tsv.columns)
    data = json.loads((out / "qc_calibration_summary.json").read_text())
    assert "0.99" in data["hd_count_non_fragile_quantiles"]
