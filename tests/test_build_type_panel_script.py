"""Tests for the type-panel build script (synthetic data, no real cohort)."""

import json
from pathlib import Path

import numpy as np
import pandas as pd

from onca.genome import AUTOSOMES, chromosome_length
from onca.type_panel import PanelFile
from scripts.validation import build_type_panel as btp

PASS, WARN, FAIL = "passes", "passes_with_warnings", "fails"


def df_with(types, qc, fga=None, wgd=None, arm1p=None, cin=None):
    n = len(types)
    d = {
        "case": [f"c{i}" for i in range(n)],
        "cancer_type": types,
        "qc_verdict": qc,
        "qc_failed_checks": ["" if q != FAIL else "impossible_fit" for q in qc],
        "wgd": wgd if wgd is not None else [False] * n,
        "ploidy.fraction_genome_altered": fga if fga is not None else [0.1] * n,
    }
    if arm1p is not None:
        d["arm.1p"] = arm1p
    if cin is not None:
        d["cin_signatures.CX1"] = cin
    return pd.DataFrame(d)


def test_qc_fail_excluded_and_values_sorted():
    d = btp.aggregate(df_with(["BRCA"] * 3, [PASS, WARN, FAIL], fga=[0.3, 0.1, 0.9]))
    assert d["BRCA"].n == 2
    assert d["BRCA"].measures["ploidy.fraction_genome_altered"] == [0.1, 0.3]


def test_values_rounded_to_four_places():
    d = btp.aggregate(df_with(["BRCA"], [PASS], fga=[0.123456789]))
    assert d["BRCA"].measures["ploidy.fraction_genome_altered"] == [0.1235]


def test_doubled_share_skips_unknown_wgd():
    d = btp.aggregate(df_with(["X"] * 4, [PASS] * 4, wgd=[True, False, None, True]))
    assert (d["X"].doubled_k, d["X"].doubled_n, d["X"].n) == (2, 3, 4)


def test_arm_counts_use_doubled_baseline():
    # weighted_cn 3.0: loss against 4 (wgd), gain against 2 (not wgd)
    assert btp.arm_state(3.0, 4) == -1
    assert btp.arm_state(3.0, 2) == 1


def test_arm_counts_aggregate_and_skip_none():
    d = btp.aggregate(
        df_with(["X"] * 4, [PASS] * 4, arm1p=[1, -1, 0, None], wgd=[False, True, False, None])
    )
    a = d["X"].arms["1p"]
    assert (a.gain, a.loss, a.n) == (1, 1, 3)


def test_missing_cin_is_absent_not_zero():
    d = btp.aggregate(df_with(["X"] * 3, [PASS] * 3, cin=[0.5, np.nan, 0.25]))
    assert d["X"].measures["cin_signatures.CX1"] == [0.25, 0.5]
    d2 = btp.aggregate(df_with(["Y"] * 2, [PASS] * 2, cin=[np.nan, np.nan]))
    assert "cin_signatures.CX1" not in d2["Y"].measures


def test_type_with_only_failures_is_absent():
    d = btp.aggregate(df_with(["A", "B"], [PASS, FAIL]))
    assert set(d) == {"A"}


def test_exclusion_counts_per_rule():
    c = btp.exclusion_counts(df_with(["A"] * 3, [PASS, FAIL, FAIL]))
    assert c == {"total_qc_fails": 2, "impossible_fit": 2}


def test_join_cin_leaves_missing_case_nan():
    class Man:
        cohort, version = "c", "v"

    class Store:
        manifest = Man()
        values = pd.DataFrame(
            {
                "case": ["c0"],
                "cancer_type": ["X"],
                "feature": ["cin_signatures.CX1"],
                "value": [0.0],
            }
        )

    out = btp.join_cin(df_with(["X", "X"], [PASS, PASS]), Store())
    assert out["cin_signatures.CX1"].iloc[0] == 0.0 and np.isnan(out["cin_signatures.CX1"].iloc[1])


def _raw(tmp_path: Path) -> Path:
    raw = tmp_path / "raw"
    (raw / "segments").mkdir(parents=True)
    lines = ["name\tcancer_type\tpurity\tploidy\tWGD\tQC"]
    for n in ("a0", "a1"):
        lines.append(f"{n}\tAAA\t0.8\t2.0\t0\tPass")
    lines.append("z0\tAAA\t0.8\t2.0\t0\tFail")
    (raw / "summary.tsv").write_text("\n".join(lines) + "\n")
    for n in ("a0", "a1", "z0"):
        rows = [
            f"{n}\t{c}\t1\t{chromosome_length(btp.GenomeBuild.GRCH37, c)}\t1\t1" for c in AUTOSOMES
        ]
        hdr = "sample\tchr\tstartpos\tendpos\tnMajor\tnMinor"
        (raw / "segments" / f"{n}.segments.txt").write_text(hdr + "\n" + "\n".join(rows) + "\n")
    return raw


def test_main_writes_valid_panel_and_rows(tmp_path: Path, monkeypatch):
    monkeypatch.setattr(btp, "_load_store", lambda: None)
    out, rows = tmp_path / "p.json", tmp_path / "rows.tsv"
    assert btp.main(["--raw", str(_raw(tmp_path)), "--out", str(out), "--rows-out", str(rows)]) == 0
    panel = PanelFile.model_validate(json.loads(out.read_text()))
    assert panel.version == "2026-12-09.1" and panel.approval_commit is None
    assert "no CIN signatures" in panel.built_from and "sha256" in panel.built_from
    t = panel.types["AAA"]
    assert t.n == 2 and t.doubled_n == 2 and "arm.1p" not in t.arms and "1p" in t.arms
    assert t.measures["regions.amplification_count"] == [0.0, 0.0]
    assert len(pd.read_csv(rows, sep="\t")) == 2  # the ASCAT Fail case never enters
