import shutil
from pathlib import Path
from typing import Any

import pytest
from typer.testing import CliRunner

from onca.cli import app
from onca.evidence.bundle import read_bundle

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


@pytest.mark.parametrize("ploidy", ["2.00004", "2.50004"])
def test_rebuilt_evidence_uses_the_exact_supplied_ploidy(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, ploidy: str
) -> None:
    # ING-05 / EVD-2. chr4:20-21 Mb (no panel gene) has 4 copies. At 2.00004 the amplification
    # cutoff is 4.00008, so there is no region; at the rounded 2.0 the rebuild would add one.
    # At 2.50004 the baseline is 3; at the rounded 2.5 it is 2 and the rebuild was refused.
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path / "data"))
    seg = tmp_path / "t.tsv"
    rows = ["chromosome\tstart\tend\ttotal_cn"]
    rows += [f"{c}\t1\t40000000\t2" for c in range(1, 23) if c != 4]
    rows += ["4\t1\t19999999\t2", "4\t20000000\t21000000\t4", "4\t21000001\t40000000\t2"]
    seg.write_text("\n".join(rows) + "\n", encoding="utf-8")
    out = tmp_path / "o"
    args = ["analyse", str(seg), "--build", "hg38", "--cancer-type", "BRCA", "--out", str(out)]
    first = runner.invoke(app, [*args, "--ploidy", ploidy])
    assert first.exit_code == 0, first.output
    original = read_bundle(out / "evidence", out / "results.json")
    assert original.tables["regions"] == []
    shutil.rmtree(out / "evidence")
    again = runner.invoke(
        app, ["evidence", "build", str(out / "results.json"), "--input", str(seg)]
    )
    assert again.exit_code == 0, again.output
    rebuilt = read_bundle(out / "evidence", out / "results.json")
    assert rebuilt.tables == original.tables
    assert rebuilt.findings == original.findings
