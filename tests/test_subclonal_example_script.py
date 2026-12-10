"""Tests for the PCAWG subclonal example builder (tiny canned cohort files, no real data)."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from onca.genome import GenomeBuild
from onca.ingest.mutations import read_mutations
from scripts.validation.subclonal_example import build_example

NAME = "aaaa1111-0000-0000-0000-000000000000"


def _cohort(root: Path) -> Path:
    cohort = root / "validation" / "pcawg" / "cohort"
    (cohort / "segments").mkdir(parents=True)
    pd.DataFrame(
        {"name": [NAME, "other"], "cancer_type": ["Liver-HCC", "Breast-AdenoCA"],
         "purity": [0.813, 0.5]}
    ).to_csv(cohort / "cohort.tsv", sep="\t", index=False)  # fmt: skip
    pd.DataFrame(
        {
            "barcode16": pd.Categorical([NAME, NAME, "other"]),
            "chr": pd.Categorical(["1", "X", "2"]),
            "pos": [1000, 2000, 3000],
            "ref": pd.Categorical(["A", "C", "G"]),
            "alt": pd.Categorical(["T", "G", "A"]),
            "t_ref_count": [30, 40, 50],
            "t_alt_count": [10, 12, 14],
        }
    ).to_parquet(cohort / "pcawg_snvs.parquet")
    (cohort / "segments" / f"{NAME}.segments.txt").write_text("x\n")
    return cohort


def test_writes_hg19_maf_and_command(tmp_path: Path) -> None:
    _cohort(tmp_path / "data")
    out = tmp_path / "example"
    ex = build_example(tmp_path / "data", NAME, "LIHC", out)
    maf = read_mutations(ex.maf, build=GenomeBuild.GRCH37)
    assert [(s.chromosome, s.position, s.alt_count) for s in maf.snvs] == [("1", 1000, 10)]
    assert not any("build" in n for n in maf.notes)  # the MAF states GRCh37
    assert ex.purity == 0.813
    assert "--build hg19" in ex.command and "--cancer-type LIHC" in ex.command
    assert "--purity 0.813" in ex.command and str(ex.maf) in ex.command
    assert str(ex.segments) in ex.command


def test_unknown_tumour_is_refused(tmp_path: Path) -> None:
    _cohort(tmp_path / "data")
    with pytest.raises(SystemExit):
        build_example(tmp_path / "data", "missing", "LIHC", tmp_path / "example")
