"""Tests for the Onca-labels-on-PCAWG script (tiny synthetic ASCAT files, no real data)."""

import logging
from pathlib import Path

import pandas as pd
import pytest

from onca.annotation import arms
from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length
from scripts.validation import pcawg_labels
from scripts.validation.build_evolution_paths import META

HEADER = "sample\tchr\tstartpos\tendpos\tnMajor\tnMinor"


def _segments(name: str, major: int, minor: int, arm_cn: tuple[int, int] | None) -> str:
    p17 = next(a for a in arms(GenomeBuild.GRCH37) if a.name == "17p")
    rows = []
    for c in AUTOSOMES:
        end = chromosome_length(GenomeBuild.GRCH37, c)
        if c == "17" and arm_cn is not None:
            rows.append(f"{name}\t17\t1\t{p17.end}\t{arm_cn[0]}\t{arm_cn[1]}")
            rows.append(f"{name}\t17\t{p17.end + 1}\t{end}\t{major}\t{minor}")
        else:
            rows.append(f"{name}\t{c}\t1\t{end}\t{major}\t{minor}")
    return HEADER + "\n" + "\n".join(rows) + "\n"


def _cohort(names: list[str]) -> pd.DataFrame:
    rows = []
    for n in names:
        rows.append(
            {
                "name": n,
                "donor": f"d{n}",
                "cancer_type": "AAA",
                "purity": 0.8,
                "ploidy": 4.0 if n == "dbl" else 2.0,
                "sex": "XX",
                "wgd_status": "wgd" if n == "dbl" else "no_wgd",
                "wgd_uncertain": False,
                "grey_listed": n == "dbl",
                "star_mean": 3.0,
                "n_na_segments": 0,
            }
        )
    return pd.DataFrame(rows)


def _seg_dir(tmp_path: Path) -> Path:
    d = tmp_path / "segments"
    d.mkdir()
    (d / "dbl.segments.txt").write_text(_segments("dbl", 2, 2, (4, 2)))
    (d / "dip.segments.txt").write_text(_segments("dip", 1, 1, None))
    return d


def test_labels_columns_match_tcga_layout(tmp_path: Path) -> None:
    df = pcawg_labels.load_pcawg_rows(_cohort(["dbl", "dip"]), _seg_dir(tmp_path))
    assert list(df.columns[: len(META)]) == list(META)
    ev = [c for c in df.columns if c.startswith("ev:")]
    assert ev == sorted(ev) and ev
    for extra in ("wgd_status_pcawg", "wgd_uncertain", "grey_listed"):
        assert extra in df.columns
    by = df.set_index("case")
    assert bool(by.loc["dbl", "wgd"]) is True
    assert by.loc["dbl", "wgd_status_pcawg"] == "wgd"
    assert bool(by.loc["dbl", "grey_listed"]) is True
    assert set(df["excluded"]) <= {"", "high_ploidy", "qc_fails"}


def test_missing_segment_file_skipped_and_logged(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    seg_dir = _seg_dir(tmp_path)
    with caplog.at_level(logging.WARNING):
        df = pcawg_labels.load_pcawg_rows(_cohort(["dbl", "dip", "ghost"]), seg_dir)
    assert sorted(df["case"]) == ["dbl", "dip"]
    assert "ghost" in caplog.text
