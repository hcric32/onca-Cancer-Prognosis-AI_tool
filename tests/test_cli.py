import json
from pathlib import Path

import pandas as pd
import pytest
from typer.testing import CliRunner

from onca.cli import app
from onca.reference.manifest import ReferenceManifest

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


def write_reference(data_dir: Path) -> None:
    ref = data_dir / "reference" / "ascat_tcga_hg19"
    ref.mkdir(parents=True)
    rows = [
        {"case": f"B{i}", "cancer_type": "BRCA", "feature": "ploidy.ploidy", "value": float(v)}
        for i, v in enumerate([2, 2, 3, 4])
    ]
    pd.DataFrame(rows).to_parquet(ref / "values.parquet", index=False)
    manifest = ReferenceManifest(
        cohort="test",
        version="1",
        onca_version="0.1.0",
        built_at="2026-01-01",
        sources={},
        n_cases=4,
        qc_filter="Pass",
        n_dropped_qc=0,
    )
    (ref / "manifest.json").write_text(manifest.model_dump_json())


def test_unknown_cancer_type_warns_and_still_writes_results(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path / "data"))
    write_reference(tmp_path / "data")
    seg = tmp_path / "t.tsv"
    seg.write_text("chromosome\tstart\tend\ttotal_cn\n1\t1\t248956422\t2\n2\t1\t242193529\t3\n")
    out = tmp_path / "out"
    result = runner.invoke(
        app, ["analyse", str(seg), "--build", "hg38", "--cancer-type", "breast", "--out", str(out)]
    )
    assert result.exit_code == 0, result.output
    assert "did you mean BRCA?" in result.stderr
    data = json.loads((out / "results.json").read_text())
    assert data["cancer_type_in_reference"] is False
    assert [c["cancer_type"] for c in data["reference_comparisons"]] == ["PANCAN"]


def test_warns_when_data_input_or_output_are_inside_the_repository(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    repo = tmp_path / "onca"
    repo.mkdir()
    (repo / "pyproject.toml").write_text('[project]\nname = "onca"\n')
    monkeypatch.setenv("ONCA_DATA_DIR", str(repo / "data"))
    seg = repo / "t.tsv"
    seg.write_text("chromosome\tstart\tend\ttotal_cn\n1\t1\t248956422\t2\n")
    out = repo / "out"
    result = runner.invoke(
        app, ["analyse", str(seg), "--build", "hg38", "--cancer-type", "BRCA", "--out", str(out)]
    )
    assert result.exit_code == 0, result.output
    assert (out / "results.json").exists()  # warned, not refused
    for path in (repo / "data", seg, out):
        assert f"{path} is inside the Onca source repository" in result.stderr
