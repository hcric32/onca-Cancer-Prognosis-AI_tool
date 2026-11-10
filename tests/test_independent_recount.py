"""Tests for the independent ABSOLUTE recount (hand-computed values)."""

import importlib.util
import re
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "validation" / "independent_recount.py"

_spec = importlib.util.spec_from_file_location("independent_recount", SCRIPT)
assert _spec is not None and _spec.loader is not None
ir = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ir)

NAN = float("nan")


def segs(rows):
    return pd.DataFrame(rows, columns=["chrom", "length", "hscn1", "hscn2", "total"])


def test_wgii_equal_weight_per_chromosome():
    s = segs([("1", 100, 1, 1, 2), ("1", 100, 1, 2, 3), ("2", 50, 1, 1, 2)])
    assert ir.wgii_burrell(s, 2.1) == 0.25


def test_wgii_baseline_rounds_half_even():
    s = segs([("1", 100, 1, 1, 2), ("2", 100, 1, 2, 3)])
    # ploidy 2.5 -> baseline 2: chr1 0.0, chr2 1.0 -> 0.5
    assert ir.wgii_burrell(s, 2.5) == 0.5
    # ploidy 3.5 -> baseline 4: everything differs -> 1.0
    assert ir.wgii_burrell(s, 3.5) == 1.0


def test_major_cn_fraction_length_weighted():
    s = segs([("1", 300, 2, 0, 2), ("2", 100, 1, 0, 1)])
    assert ir.major_cn_fraction(s) == 0.75


def test_nan_segments_excluded_from_length():
    s = segs([("1", 100, 1, 1, 2), ("1", 900, NAN, NAN, NAN), ("2", 100, 2, 1, 3)])
    assert ir.wgii_burrell(s, 2.0) == 0.5
    assert ir.major_cn_fraction(s) == 0.5


def test_no_usable_autosomes_returns_none():
    only_x = segs([("X", 100, 1, 1, 2)])
    all_nan = segs([("1", 100, NAN, NAN, NAN)])
    for s in (only_x, all_nan, segs([])):
        assert ir.wgii_burrell(s, 2.0) is None
        assert ir.major_cn_fraction(s) is None


def test_sex_chromosomes_ignored():
    s = segs([("1", 100, 1, 1, 2), ("X", 100, 3, 3, 6), ("Y", 100, 1, 0, 1), ("23", 5, 3, 3, 6)])
    assert ir.wgii_burrell(s, 2.0) == 0.0
    assert ir.major_cn_fraction(s) == 0.0


def test_rescale_doubles_and_rounds():
    s = segs([("1", 10, 1, 1, 2)])
    r = ir.rescale(s, 2.0)
    assert (r.hscn1[0], r.hscn2[0], r.total[0]) == (2, 2, 4)
    s = segs([("1", 10, 1, 3, 4)])
    r = ir.rescale(s, 0.5)  # 0.5 -> 0, 1.5 -> 2 (half to even)
    assert (r.hscn1[0], r.hscn2[0], r.total[0]) == (0, 2, 2)
    assert not np.isnan(r.total[0])


def test_chrom_normalisation():
    assert ir.normalise_chrom("1.0") == "1"
    assert ir.normalise_chrom("23.0") == "X"
    assert ir.normalise_chrom("X") == "X"
    assert ir.normalise_chrom("chr22") == "22"


def test_choose_samples_primary_called_first_sorted():
    tables = pd.DataFrame(
        {
            "array": ["TCGA-AA-0001-06", "TCGA-AA-0001-01B", "TCGA-AA-0001-01A", "TCGA-BB-0002-01"],
            "call status": ["called", "called", "called", "no call"],
            "purity": [0.5, 0.6, 0.7, 0.8],
            "ploidy": [2, 2, 3, 2],
            "Genome doublings": [0, 1, 1, 0],
        }
    )
    out = ir.choose_samples(tables)
    assert list(out["patient"]) == ["TCGA-AA-0001"]
    assert list(out["sample"]) == ["TCGA-AA-0001-01A"]


def test_script_imports_no_onca():
    src = SCRIPT.read_text()
    assert not re.search(r"^\s*(from|import)\s+onca\b", src, re.M)


def test_missing_ascat_ploidy_file_is_an_error(tmp_path, capsys):
    # Given but absent is a mistake, not "run without ASCAT ploidy".
    import pytest

    with pytest.raises(SystemExit) as exc:
        ir.main(
            [
                "--segments",
                str(tmp_path / "segs.txt"),
                "--tables",
                str(tmp_path / "tables.txt"),
                "--ascat-ploidy",
                str(tmp_path / "missing.tsv"),
                "--out",
                str(tmp_path / "out.tsv"),
            ]
        )
    assert exc.value.code == 2
    assert "missing.tsv" in capsys.readouterr().err
    assert not (tmp_path / "out.tsv").exists()
