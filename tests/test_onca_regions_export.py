"""Tests for the Onca regions export used by the focal-region validation."""

from pathlib import Path

from scripts.validation import onca_regions

HEADER = "sample\tchr\tstartpos\tendpos\tnMajor\tnMinor"


def _raw_dir(tmp_path: Path) -> Path:
    raw = tmp_path / "raw"
    (raw / "segments").mkdir(parents=True)
    (raw / "summary.tsv").write_text(
        "name\tcancer_type\tpurity\tploidy\tWGD\tQC\n"
        "good\tBRCA\t0.8\t2.0\t0\tPass\n"
        "bad\tBRCA\t0.8\t2.0\t0\tFail\n"
    )
    for name in ("good", "bad"):
        (raw / "segments" / f"{name}.segments.txt").write_text(
            f"{HEADER}\n{name}\t7\t55000000\t56000000\t9\t1\n{name}\t7\t56000001\t60000000\t1\t1\n"
        )
    return raw


def test_exports_regions_from_segments(tmp_path: Path) -> None:
    df = onca_regions.onca_regions(_raw_dir(tmp_path))
    assert list(df.columns) == ["case", "type", "chromosome", "start", "end", "peak_cn"]
    assert len(df) == 1
    row = df.iloc[0]
    assert row["case"] == "good"
    assert row["type"] == "amplification"
    assert row["chromosome"] == "7"
    assert row["peak_cn"] == 10


def test_limit_and_missing_segments_skipped(tmp_path: Path) -> None:
    raw = _raw_dir(tmp_path)
    (raw / "segments" / "good.segments.txt").unlink()
    assert onca_regions.onca_regions(raw).empty
