import json
from pathlib import Path

import pytest
from typer.testing import CliRunner

from onca.cli import app

runner = CliRunner()


def test_analyse_writes_results_and_explains_skips(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path / "data"))  # hermetic: no real reference
    seg = tmp_path / "t.tsv"
    seg.write_text("chromosome\tstart\tend\ttotal_cn\n1\t1\t248956422\t2\n2\t1\t242193529\t3\n")
    out = tmp_path / "out"
    result = runner.invoke(
        app, ["analyse", str(seg), "--build", "hg38", "--cancer-type", "BRCA", "--out", str(out)]
    )
    assert result.exit_code == 0, result.output
    data = json.loads((out / "results.json").read_text())
    assert data["tool_results"]["ploidy"]["status"] == "ok"
    assert data["tool_results"]["wgd"]["status"] == "skipped"
    assert data["tool_results"]["cin_signatures"]["status"] == "skipped"  # < 20 events; no R needed
    assert "To unlock Whole-genome doubling" in result.output


def test_analyse_input_error_exit_code(tmp_path: Path) -> None:
    seg = tmp_path / "bad.cns"
    seg.write_text("chromosome\tstart\tend\tlog2\n1\t0\t100\t0.2\n")
    result = runner.invoke(
        app,
        ["analyse", str(seg), "--build", "hg38", "--cancer-type", "BRCA", "--out", str(tmp_path)],
    )
    assert result.exit_code == 2
    assert "absolute copy number" in result.output
