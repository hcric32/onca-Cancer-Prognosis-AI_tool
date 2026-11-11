"""Tests for the independent region recount (scripts/validation/region_recount.py)."""

from __future__ import annotations

import ast
from pathlib import Path

import numpy as np
import pandas as pd

from scripts.validation import region_recount as rr

ROOT = Path(__file__).resolve().parents[1]
ARMS = pd.read_csv(ROOT / "src" / "onca" / "data" / "arms_GRCh37.tsv", sep="\t", comment="#")
NAN = np.nan


def segs(rows: list[tuple]) -> pd.DataFrame:
    """rows: (chrom, start, end, total[, homdel])."""
    out = []
    for r in rows:
        out.append(
            {
                "chrom": r[0],
                "start": r[1],
                "end": r[2],
                "total": r[3],
                "homdel": r[4] if len(r) > 4 else 0,
            }
        )
    return pd.DataFrame(out)


def kinds(res: list[dict], kind: str) -> list[dict]:
    return [r for r in res if r["type"] == kind]


def test_no_onca_import() -> None:
    tree = ast.parse((ROOT / "scripts" / "validation" / "region_recount.py").read_text())
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            assert not any(a.name.split(".")[0] == "onca" for a in node.names)
        elif isinstance(node, ast.ImportFrom):
            assert (node.module or "").split(".")[0] != "onca"


def test_merges_across_small_gap() -> None:
    s = segs([("1.0", 1000, 100_000, 10), ("1.0", 150_001, 200_000, 8)])
    res = kinds(rr.recount_regions(s, 2.0, ARMS), "amplification")
    assert res == [
        {"type": "amplification", "chromosome": "1", "start": 1000, "end": 200_000, "value": 10}
    ]


def test_gap_too_long_splits() -> None:
    s = segs([("1.0", 1000, 100_000, 10), ("1.0", 250_001, 300_000, 8)])
    res = kinds(rr.recount_regions(s, 2.0, ARMS), "amplification")
    assert len(res) == 2


def test_gap_of_exactly_100000_merges() -> None:
    s = segs([("1.0", 1000, 100_000, 10), ("1.0", 200_001, 300_000, 8)])
    assert len(kinds(rr.recount_regions(s, 2.0, ARMS), "amplification")) == 1
    s = segs([("1.0", 1000, 100_000, 10), ("1.0", 200_002, 300_000, 8)])
    assert len(kinds(rr.recount_regions(s, 2.0, ARMS), "amplification")) == 2


def test_missing_cn_breaks_run() -> None:
    s = segs([("1.0", 1, 1000, 10), ("1.0", 1001, 2000, NAN), ("1.0", 2001, 3000, 10)])
    assert len(kinds(rr.recount_regions(s, 2.0, ARMS), "amplification")) == 2


def test_other_segment_between_breaks_run() -> None:
    s = segs([("1.0", 1, 1000, 10), ("1.0", 1001, 2000, 2), ("1.0", 2001, 3000, 10)])
    assert len(kinds(rr.recount_regions(s, 2.0, ARMS), "amplification")) == 2


def test_unsorted_input_is_sorted() -> None:
    s = segs([("1.0", 2001, 3000, 10), ("1.0", 1, 1000, 10)])
    res = kinds(rr.recount_regions(s, 2.0, ARMS), "amplification")
    assert [(r["start"], r["end"]) for r in res] == [(1, 3000)]


def test_amp_threshold_is_inclusive_and_ploidy_scaled() -> None:
    s = segs([("1.0", 1, 1000, 6), ("2.0", 1, 1000, 5.9)])
    res = kinds(rr.recount_regions(s, 3.0, ARMS), "amplification")
    assert [r["chromosome"] for r in res] == ["1"]


def test_bad_ploidy_gives_no_amplification() -> None:
    s = segs([("1.0", 1, 1000, 10), ("2.0", 1, 1000, 0)])
    for p in (NAN, 0.0, -1.0):
        res = rr.recount_regions(s, p, ARMS)
        assert kinds(res, "amplification") == []
        assert len(kinds(res, "deep_deletion")) == 1


def test_centromere_splits() -> None:
    # chr1 p ends 121_500_000, q starts 128_900_001; gap spans the boundary.
    s = segs([("1.0", 121_000_000, 121_480_000, 10), ("1.0", 121_530_001, 122_000_000, 10)])
    assert len(kinds(rr.recount_regions(s, 2.0, ARMS), "amplification")) == 2


def test_abutting_segments_across_centromere_split() -> None:
    # junction at 125_000_000 lies inside (p_end, q_start) = (121_500_000, 128_900_001)
    s = segs([("1.0", 124_000_000, 125_000_000, 10), ("1.0", 125_000_001, 126_000_000, 10)])
    assert len(kinds(rr.recount_regions(s, 2.0, ARMS), "amplification")) == 2


def test_centromere_exact_boundaries_do_not_split() -> None:
    # gap_end == p_end: gap 121_499_001..121_500_000
    s = segs([("1.0", 121_000_000, 121_499_000, 10), ("1.0", 121_500_001, 121_600_000, 10)])
    assert len(kinds(rr.recount_regions(s, 2.0, ARMS), "amplification")) == 1
    # gap_start == q_start: gap 128_900_001..128_950_000
    s = segs([("1.0", 128_000_000, 128_900_000, 10), ("1.0", 128_950_001, 129_000_000, 10)])
    assert len(kinds(rr.recount_regions(s, 2.0, ARMS), "amplification")) == 1


def test_gap_not_reaching_centromere_merges() -> None:
    s = segs([("1.0", 121_000_000, 121_400_000, 10), ("1.0", 121_450_001, 121_480_000, 10)])
    assert len(kinds(rr.recount_regions(s, 2.0, ARMS), "amplification")) == 1


def test_acrocentric_midpoint() -> None:
    # chr13 acen (16_300_000, 19_500_001): mid = 17_900_000; p_end 17_899_999, q_start 17_900_001.
    s = segs([("13.0", 17_850_000, 17_880_000, 10), ("13.0", 17_930_001, 18_000_000, 10)])
    assert len(kinds(rr.recount_regions(s, 2.0, ARMS), "amplification")) == 2
    s = segs([("13.0", 17_850_000, 17_860_000, 10), ("13.0", 17_890_000, 18_000_000, 10)])
    assert len(kinds(rr.recount_regions(s, 2.0, ARMS), "amplification")) == 1


def test_deep_deletion_and_lowest_value() -> None:
    s = segs([("3.0", 1, 1000, 0), ("3.0", 1001, 2000, 0.4)])
    res = kinds(rr.recount_regions(s, 2.0, ARMS), "deep_deletion")
    assert res == [
        {"type": "deep_deletion", "chromosome": "3", "start": 1, "end": 2000, "value": 0}
    ]


def test_amp_value_is_highest() -> None:
    s = segs([("3.0", 1, 1000, 7), ("3.0", 1001, 2000, 12), ("3.0", 2001, 3000, 9)])
    res = kinds(rr.recount_regions(s, 2.0, ARMS), "amplification")
    assert len(res) == 1 and res[0]["value"] == 12


def test_homdel_flag_regions() -> None:
    s = segs(
        [
            ("5.0", 1, 1000, 1.0, 1),
            ("5.0", 1001, 2000, 3.0, 1),
            ("5.0", 2001, 3000, 0.0, 0),
            ("5.0", 3001, 4000, 0.0, 1),
        ]
    )
    res = kinds(rr.recount_regions(s, 2.0, ARMS), "homdel_flag")
    assert [(r["start"], r["end"], r["value"]) for r in res] == [(1, 2000, 1.0), (3001, 4000, 0.0)]


def test_homdel_flag_all_nan_cn() -> None:
    s = segs([("5.0", 1, 1000, NAN, 1)])
    res = kinds(rr.recount_regions(s, 2.0, ARMS), "homdel_flag")
    assert len(res) == 1 and pd.isna(res[0]["value"])


def test_sex_chromosomes_ignored() -> None:
    s = segs([("23.0", 1, 1000, 10, 1), ("23.0", 1, 1000, 0, 1)])
    assert rr.recount_regions(s, 2.0, ARMS) == []


def test_build_tables(tmp_path: Path) -> None:
    tables = pd.DataFrame(
        {
            "array": ["TCGA-AA-0001-01A-01D", "TCGA-AA-0002-01A-01D"],
            "call status": ["called", "called"],
            "ploidy": [2.0, 2.0],
            "purity": [0.5, 0.6],
            "Genome doublings": [0, 1],
        }
    )
    tp = tmp_path / "tables.txt"
    tables.to_csv(tp, sep="\t", index=False)
    seg_rows = []
    for ch, st, en, cn in [(1.0, 1, 1000, 10.0), (1.0, 1001, 2000, 12.0), (2.0, 1, 100, 2.0)]:
        seg_rows.append(
            {
                "Sample": "TCGA-AA-0001-01A-01D",
                "Chromosome": ch,
                "Start": st,
                "End": en,
                "Modal_Total_CN": cn,
                "Homozygous_deletion": 0,
            }
        )
    sp = tmp_path / "segs.txt"
    pd.DataFrame(seg_rows).to_csv(sp, sep="\t", index=False)
    ap = ROOT / "src" / "onca" / "data" / "arms_GRCh37.tsv"
    reg = rr.build_region_table(sp, tp, ap)
    assert list(reg.columns) == ["patient", "sample", "type", "chromosome", "start", "end", "value"]
    assert len(reg) == 1 and reg.iloc[0]["patient"] == "TCGA-AA-0001" and reg.iloc[0]["value"] == 12
    samp = rr.build_sample_table(sp, tp, ap)
    assert list(samp["patient"]) == ["TCGA-AA-0001", "TCGA-AA-0002"]
    assert list(samp.columns) == [
        "patient",
        "sample",
        "absolute_ploidy",
        "absolute_purity",
        "genome_doublings",
    ]
