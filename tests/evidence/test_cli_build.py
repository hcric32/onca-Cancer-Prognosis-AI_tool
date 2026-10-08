import shutil
from pathlib import Path
from typing import Any

from typer.testing import CliRunner

from onca.cli import app

runner = CliRunner()


def _segments(tmp_path: Path) -> Path:
    p = tmp_path / "tumour.tsv"
    rows = ["chromosome\tstart\tend\ttotal_cn\tmajor_cn\tminor_cn"]
    for c in range(1, 23):
        rows.append(f"{c}\t1\t20000000\t3\t2\t1")
        rows.append(f"{c}\t20000001\t40000000\t2\t1\t1")
    p.write_text("\n".join(rows) + "\n", encoding="utf-8")
    return p


def _analyse(seg: Path, tmp_path: Path) -> Any:
    return runner.invoke(
        app,
        [
            "analyse",
            str(seg),
            "--build",
            "hg38",
            "--cancer-type",
            "BRCA",
            "--out",
            str(tmp_path / "o"),
        ],
    )


def test_analyse_writes_bundle_next_to_results(tmp_path: Path) -> None:
    out = _analyse(_segments(tmp_path), tmp_path)
    assert out.exit_code in (0, 1), out.output  # CIN may be skipped without R
    assert (tmp_path / "o" / "evidence" / "findings.json").exists()
    assert "Evidence written to" in out.output


def test_evidence_build_refuses_wrong_input(tmp_path: Path) -> None:
    seg = _segments(tmp_path)
    _analyse(seg, tmp_path)
    other = tmp_path / "other.tsv"
    other.write_text(
        seg.read_text(encoding="utf-8").replace("\t3\t2\t1", "\t4\t3\t1"), encoding="utf-8"
    )
    out = runner.invoke(
        app, ["evidence", "build", str(tmp_path / "o" / "results.json"), "--input", str(other)]
    )
    assert out.exit_code == 1 and "does not match" in out.output
    assert "Traceback" not in out.output


def test_evidence_build_rebuilds_matching(tmp_path: Path) -> None:
    seg = _segments(tmp_path)
    _analyse(seg, tmp_path)
    ev = tmp_path / "o" / "evidence"
    shutil.rmtree(ev)
    out = runner.invoke(
        app, ["evidence", "build", str(tmp_path / "o" / "results.json"), "--input", str(seg)]
    )
    assert out.exit_code == 0, out.output
    assert (ev / "manifest.json").exists()
