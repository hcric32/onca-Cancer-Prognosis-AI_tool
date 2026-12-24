"""Tests for the MutationTimeR truth-table runner (synthetic tumour, no real data)."""

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from onca.tools.r_runner import r_package_installed
from scripts.validation import mutation_timing

R_COLUMNS = {
    "chromosome",
    "start",
    "end",
    "major",
    "minor",
    "n_snv",
    "n_clonal_snv",
    "time",
    "time_lo",
    "time_up",
    "timing_class",
    "timing_tier",
}


def _summary() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "name": ["TCGA-AA-0001", "TCGA-AA-0002", "TCGA-AA-0003", "TCGA-AA-0004"],
            "barcodeTumour": [
                "TCGA-AA-0001-01A-11D-0001-01",
                "TCGA-AA-0002-01A-11D-0001-01",
                "TCGA-AA-0003-01A-11D-0001-01",
                "TCGA-AA-0004-01A-11D-0001-01",
            ],
            "purity": [0.8, 0.7, 0.6, 0.9],
            "ploidy": [3.4, 3.1, 2.0, 3.9],
            "cancer_type": ["BRCA", "BRCA", "LUAD", "LUAD"],
            "QC": ["Pass", "Pass", "Pass", "Fail"],
        }
    )


def _maf() -> pd.DataFrame:
    rows = []
    for barcode, vtype, alt, ref in [
        ("TCGA-AA-0001-01A-11D-9999-09", "SNP", 12, 30),  # different tail: first 16 chars match
        ("TCGA-AA-0002-01A-11D-0001-01", "DEL", 5, 20),  # indel only
        ("TCGA-AA-0003-01A-11D-0001-01", "SNP", 7, 25),  # not doubled
        ("TCGA-AA-0004-01A-11D-0001-01", "SNP", 9, 22),  # QC fail
        ("TCGA-ZZ-0009-01A-11D-0001-01", "SNP", 9, 22),  # not in ASCAT
    ]:
        rows.append(
            {
                "Tumor_Sample_Barcode": barcode,
                "Variant_Type": vtype,
                "t_alt_count": alt,
                "t_ref_count": ref,
            }
        )
    rows.append(
        {
            "Tumor_Sample_Barcode": "TCGA-AA-0001-01A-11D-9999-09",
            "Variant_Type": "SNP",
            "t_alt_count": np.nan,
            "t_ref_count": np.nan,
        }
    )
    return pd.DataFrame(rows)


def test_barcode_matching_uses_first_16_characters() -> None:
    assert mutation_timing.barcode16("TCGA-AA-0001-01A-11D-9999-09") == "TCGA-AA-0001-01A"
    wgd = pd.Series({"TCGA-AA-0001": True, "TCGA-AA-0002": True})
    picked = mutation_timing.select_tumours(_summary(), _maf(), wgd)
    assert picked["name"].tolist() == ["TCGA-AA-0001"]


def test_select_keeps_only_doubled_qc_pass_snv_tumours() -> None:
    wgd = pd.Series(
        {
            "TCGA-AA-0001": True,
            "TCGA-AA-0002": True,  # doubled but only an indel in MC3
            "TCGA-AA-0003": False,  # not doubled
            "TCGA-AA-0004": True,  # doubled but ASCAT QC fail
        }
    )
    picked = mutation_timing.select_tumours(_summary(), _maf(), wgd)
    assert picked["name"].tolist() == ["TCGA-AA-0001"]
    row = picked.iloc[0]
    assert row["barcode16"] == "TCGA-AA-0001-01A"
    assert row["purity"] == 0.8
    assert row["n_snv"] == 1  # the SNV row with missing counts is not counted


def test_missing_wgd_call_is_not_selected() -> None:
    picked = mutation_timing.select_tumours(_summary(), _maf(), pd.Series(dtype=bool))
    assert picked.empty


def _simulate(tmp_path: Path) -> tuple[Path, Path]:
    """A 2:2 segment (120 SNVs on 2 copies, ~60 on 1: timing 0.8), a 2:1 and a diploid one."""
    rng = np.random.default_rng(7)
    purity = 0.8
    segs = pd.DataFrame(
        {
            "chr": ["1", "1", "2"],
            "start": [1, 40_000_001, 1],
            "end": [40_000_000, 90_000_000, 80_000_000],
            "major": [2, 2, 1],
            "minor": [2, 1, 1],
        }
    )
    rows = []
    for _, s in segs.iterrows():
        total = int(s["major"] + s["minor"])
        n_early = 120 if (s["major"], s["minor"]) == (2, 2) else 40
        for i in range(n_early + 60):
            mult = 2 if i < n_early and total > 2 else 1
            f = mult * purity / (total * purity + 2 * (1 - purity))
            depth = int(rng.poisson(70))
            alt = int(rng.binomial(depth, f))
            if alt < 3:
                continue
            pos = int(rng.integers(s["start"], s["end"]))
            rows.append(
                {
                    "chr": s["chr"],
                    "pos": pos,
                    "ref": "C",
                    "alt": "T",
                    "t_ref_count": depth - alt,
                    "t_alt_count": alt,
                }
            )
    snv_path = tmp_path / "snv.tsv"
    seg_path = tmp_path / "seg.tsv"
    pd.DataFrame(rows).to_csv(snv_path, sep="\t", index=False)
    segs.to_csv(seg_path, sep="\t", index=False)
    return snv_path, seg_path


@pytest.mark.r
@pytest.mark.skipif(not r_package_installed("MutationTimeR"), reason="MutationTimeR not installed")
def test_r_wrapper_times_a_synthetic_gained_segment(tmp_path: Path) -> None:
    snv_path, seg_path = _simulate(tmp_path)
    out = tmp_path / "out.tsv"
    mutation_timing.run_r(snv_path, seg_path, purity=0.8, sex="female", out=out)
    table = pd.read_csv(out, sep="\t")
    assert set(table.columns) >= R_COLUMNS
    assert len(table) == 3
    gained = table[(table["major"] == 2) & (table["minor"] == 2)].iloc[0]
    assert gained["n_clonal_snv"] > 50
    assert 0.0 <= gained["time_lo"] <= gained["time"] <= gained["time_up"] <= 1.0
    # 2:2 timing is n(2 copies) / (n(2 copies) + n(1 copy) / 2) = 120 / 150 = 0.8
    assert abs(gained["time"] - 0.8) < 0.1


def test_run_all_is_resumable_and_counts_failures(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    selected = pd.DataFrame(
        {
            "name": ["TCGA-AA-0001", "TCGA-AA-0002", "TCGA-AA-0003"],
            "barcode16": ["TCGA-AA-0001-01A", "TCGA-AA-0002-01A", "TCGA-AA-0003-01A"],
            "purity": [0.8, 0.7, 0.6],
            "cancer_type": ["BRCA", "BRCA", "LUAD"],
            "sex": ["XX", "XY", "XX"],
            "n_snv": [100, 100, 100],
        }
    )
    snvs = pd.DataFrame(
        {
            "barcode16": ["TCGA-AA-0001-01A", "TCGA-AA-0002-01A", "TCGA-AA-0003-01A"],
            "chr": ["1", "1", "1"],
            "pos": [10, 20, 30],
            "ref": ["C"] * 3,
            "alt": ["T"] * 3,
            "t_ref_count": [10] * 3,
            "t_alt_count": [5] * 3,
        }
    )
    seg_dir = tmp_path / "segments"
    seg_dir.mkdir()
    for n in selected["name"]:
        (seg_dir / f"{n}.segments.txt").write_text(
            f"sample\tchr\tstartpos\tendpos\tnMajor\tnMinor\n{n}\t1\t1\t100\t2\t1\n"
        )
    calls: list[str] = []

    def fake_r(snv: Path, seg: Path, purity: float, sex: str, out: Path) -> None:
        name = out.name.split(".")[0]
        calls.append(name)
        if name == "TCGA-AA-0002":
            raise mutation_timing.ToolError("boom")
        out.write_text("chromosome\tstart\tend\tmajor\tminor\n1\t1\t100\t2\t1\n")

    monkeypatch.setattr(mutation_timing, "run_r", fake_r)
    out_dir = tmp_path / "out"
    summary = mutation_timing.run_all(selected, snvs, seg_dir, out_dir)
    assert summary["selected"] == 3 and summary["run"] == 2 and summary["failed"] == 1
    assert (out_dir / "TCGA-AA-0001.tsv").exists()
    assert not (out_dir / "TCGA-AA-0002.tsv").exists()
    first_calls = len(calls)
    again = mutation_timing.run_all(selected, snvs, seg_dir, out_dir)
    assert again["skipped_existing"] == 2
    assert len(calls) == first_calls + 1  # only the failed tumour is retried
    stored = json.loads((out_dir / "mutation_timing_summary.json").read_text())
    assert stored["selected"] == 3

    # changed inputs are not covered by the old result
    changed = selected.assign(purity=[0.8, 0.7, 0.5])
    before = len(calls)
    rerun = mutation_timing.run_all(changed, snvs, seg_dir, out_dir)
    assert "TCGA-AA-0003" in calls[before:] and "TCGA-AA-0001" not in calls[before:]
    assert rerun["rerun_inputs_changed"] == ["TCGA-AA-0003"]
    mutation_timing.run_all(selected, snvs, seg_dir, out_dir)

    # a crash can leave an empty result or a .part file: neither counts as done
    (out_dir / "TCGA-AA-0003.tsv").write_text("")
    (out_dir / "TCGA-AA-0009.tsv.part").write_text("partial")
    before = len(calls)
    third = mutation_timing.run_all(selected, snvs, seg_dir, out_dir)
    assert "TCGA-AA-0003" in calls[before:]
    assert third["skipped_existing"] == 1
    assert not (out_dir / "TCGA-AA-0009.tsv.part").exists()
    assert (out_dir / "TCGA-AA-0003.tsv").stat().st_size > 0
