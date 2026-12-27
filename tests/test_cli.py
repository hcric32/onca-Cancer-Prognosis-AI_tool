import json
from pathlib import Path

import pandas as pd
import pytest
from typer.testing import CliRunner

from onca import __version__, cli
from onca import validation_status as vs
from onca.agent.report import write_report
from onca.cli import app
from onca.formatting import percentile_ordinal
from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length
from onca.models import InputField, TumourProfile
from onca.reference.manifest import ReferenceManifest
from onca.results import read_results
from onca.subclonal import backend
from onca.tools.base import Param, Tool, ToolOutput
from onca.tools.cin_signatures import CinSignatureTool
from onca.tools.genome_state import PloidyTool, WgdTool
from onca.two_hit_display import cli_line as two_hit_cli_line
from tests.agent.test_report import _fake_report, _pair
from tests.helpers import busy_profile
from tests.test_analysis_subclonal import Fake
from tests.test_analysis_two_hit import OUTSIDE_NOTE, two_hit_maf
from tests.test_cin_signatures import FakeBackend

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
    assert "Subclonal evidence" not in result.output  # no mutation file: no line


def test_analyse_input_error_exit_code(tmp_path: Path) -> None:
    seg = tmp_path / "bad.cns"
    seg.write_text("chromosome\tstart\tend\tlog2\n1\t0\t100\t0.2\n")
    result = runner.invoke(
        app,
        ["analyse", str(seg), "--build", "hg38", "--cancer-type", "BRCA", "--out", str(tmp_path)],
    )
    assert result.exit_code == 2
    assert "absolute copy number" in result.stderr
    assert "absolute copy number" not in result.stdout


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
    # The whole autosomal genome: with less, no percentile is given.
    rows = [
        f"{c}\t1\t{chromosome_length(GenomeBuild.GRCH38, c)}\t{3 if c == '2' else 2}\n"
        for c in AUTOSOMES
    ]
    seg.write_text("chromosome\tstart\tend\ttotal_cn\n" + "".join(rows))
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


def write_segments(path: Path, profile: TumourProfile) -> Path:
    lines = ["chromosome\tstart\tend\ttotal_cn\tmajor_cn\tminor_cn"]
    lines += [
        f"{s.chromosome}\t{s.start}\t{s.end}\t{s.total_cn}\t{s.major_cn}\t{s.minor_cn}"
        for s in profile.segments
    ]
    path.write_text("\n".join(lines) + "\n")
    return path


def analyse_args(seg: Path, out: Path) -> list[str]:
    return ["analyse", str(seg), "--build", "hg38", "--cancer-type", "BRCA", "--out", str(out)]


@pytest.mark.parametrize(
    ("value", "hint"),
    [("45", "did you mean 0.45?"), ("0", None), ("150", None), ("-0.2", None)],
)
def test_purity_outside_unit_interval_exits_2(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, value: str, hint: str | None
) -> None:
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path / "data"))
    seg = write_segments(tmp_path / "t.tsv", busy_profile())
    result = runner.invoke(app, [*analyse_args(seg, tmp_path / "out"), "--purity", value])
    assert result.exit_code == 2
    assert "purity is a fraction between 0 and 1" in result.stderr
    if hint:
        assert hint in result.stderr
    else:
        assert "did you mean" not in result.stderr
    assert not (tmp_path / "out" / "results.json").exists()


def test_invalid_build_exits_2(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path / "data"))
    seg = write_segments(tmp_path / "t.tsv", busy_profile())
    args = ["analyse", str(seg), "--build", "hg18", "--cancer-type", "BRCA", "--out", str(tmp_path)]
    result = runner.invoke(app, args)
    assert result.exit_code == 2
    assert "Unknown genome build" in result.stderr


def test_version_flag() -> None:
    result = runner.invoke(app, ["--version"])
    assert result.exit_code == 0
    assert result.stdout.strip() == f"onca {__version__}"


class BrokenTool:
    name = "broken"
    title = "Broken tool"
    version = "1.0.0"
    citation = "-"
    requires = frozenset[InputField]()

    def run(self, profile: TumourProfile, params: dict[str, Param]) -> ToolOutput:
        raise RuntimeError("boom")


def test_failed_tool_gives_exit_code_1_but_results_are_written(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path / "data"))
    tools: list[Tool] = [PloidyTool(), BrokenTool()]
    monkeypatch.setattr(cli, "default_tools", lambda: tools)
    seg = write_segments(tmp_path / "t.tsv", busy_profile())
    result = runner.invoke(app, analyse_args(seg, tmp_path / "out"))
    assert result.exit_code == 1
    data = json.loads((tmp_path / "out" / "results.json").read_text())
    assert data["tool_results"]["broken"]["status"] == "failed"


def test_skipped_tools_still_exit_0(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path / "data"))
    tools: list[Tool] = [PloidyTool(), CinSignatureTool(FakeBackend(installed=False))]
    monkeypatch.setattr(cli, "default_tools", lambda: tools)
    seg = write_segments(tmp_path / "t.tsv", busy_profile())
    result = runner.invoke(app, analyse_args(seg, tmp_path / "out"))
    assert result.exit_code == 0, result.output
    assert "install-drews" in result.stdout or "not installed" in result.stdout


def test_cin_caveat_licence_and_old_percentiles_outside_panel_are_printed(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    data_dir = tmp_path / "data"
    monkeypatch.setenv("ONCA_DATA_DIR", str(data_dir))
    ref = data_dir / "reference" / "ascat_tcga_hg19"
    ref.mkdir(parents=True)
    rows = [
        {"case": f"B{i}", "cancer_type": "BRCA", "feature": f, "value": v}
        for i, v in enumerate([0.1, 0.2, 2.5, 3.5])
        for f in ("ploidy.ploidy", "cin_signatures.CX1")
    ]
    pd.DataFrame(rows).to_parquet(ref / "values.parquet", index=False)
    manifest = ReferenceManifest(
        cohort="test", version="1", onca_version="0", built_at="x", sources={}, n_cases=4
    )
    (ref / "manifest.json").write_text(manifest.model_dump_json())
    backend = FakeBackend()
    tools: list[Tool] = [PloidyTool(), WgdTool(), CinSignatureTool(backend)]
    monkeypatch.setattr(cli, "default_tools", lambda: tools)
    seg = write_segments(tmp_path / "t.tsv", busy_profile())
    result = runner.invoke(app, analyse_args(seg, tmp_path / "out"))
    assert result.exit_code == 0, result.output
    assert "Not yet validated:" not in result.stdout  # the notice is printed once (summary)
    # CIN is validated, but this whole-number input is outside its validated input.
    assert result.stdout.count(vs.OUTSIDE_VALIDATED_INPUT_NOTE.strip()) == 1
    assert vs.NOT_VALIDATED_NOTE.strip() not in result.stdout
    assert backend.licence_notice in result.stdout
    cx1 = [line for line in result.stdout.splitlines() if "cin_signatures.CX1" in line]
    ploidy = [line for line in result.stdout.splitlines() if "ploidy.ploidy" in line]
    # CX1 is in the TCGA type comparison, so its old reference line is no longer printed.
    assert not cx1
    assert "Compared with TCGA BRCA:" in result.stdout
    assert vs.tool_caveat("cin_signatures") in result.stdout
    assert ploidy and not any("(not validated)" in line for line in ploidy)


def test_demo_without_qualifying_case_exits_1(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    data_dir = tmp_path / "data"
    monkeypatch.setenv("ONCA_DATA_DIR", str(data_dir))
    raw = data_dir / "reference" / "raw" / "ascat_tcga_hg19"
    raw.mkdir(parents=True)
    pd.DataFrame({"name": ["TCGA-A"], "cancer_type": ["OV"], "QC": ["Pass"], "WGD": [1]}).to_csv(
        raw / "summary.tsv", sep="\t", index=False
    )
    result = runner.invoke(app, ["demo", "--out", str(tmp_path / "out")])
    assert result.exit_code == 1
    assert "demo" in result.stderr.lower()
    assert "Traceback" not in result.output


def test_caveat_is_printed_with_summary_and_percentiles(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path / "data"))
    write_reference(tmp_path / "data")
    status = dict(vs.load_validation_status())
    status["ploidy"] = vs.FeatureStatus(
        validated=True, evidence="test", date="2026-01-01", caveat="Callers disagree."
    )
    monkeypatch.setattr(vs, "load_validation_status", lambda: status)
    tools: list[Tool] = [PloidyTool()]
    monkeypatch.setattr(cli, "default_tools", lambda: tools)
    seg = write_segments(tmp_path / "t.tsv", busy_profile())
    result = runner.invoke(app, analyse_args(seg, tmp_path / "out"))
    assert result.exit_code == 0, result.output
    summary = [line for line in result.stdout.splitlines() if line.startswith("[ok] Ploidy")]
    assert summary and summary[0].endswith("Caveat: Callers disagree.")
    pct = [line for line in result.stdout.splitlines() if "ploidy.ploidy" in line]
    assert pct and all(line.endswith("(see caveat above)") for line in pct)
    data = json.loads((tmp_path / "out" / "results.json").read_text())
    assert {c["caveat"] for c in data["reference_comparisons"]} == {"Callers disagree."}


@pytest.mark.parametrize(
    ("value", "expected"),
    [
        (0.0, "0th"),
        (1.0, "1st"),
        (2.2, "2nd"),
        (3.0, "3rd"),
        (4.0, "4th"),
        (11.0, "11th"),
        (12.0, "12th"),
        (13.0, "13th"),
        (21.0, "21st"),
        (22.0, "22nd"),
        (23.0, "23rd"),
        (72.4, "72nd"),
        (100.0, "100th"),
    ],
)
def test_percentile_ordinal(value: float, expected: str) -> None:
    assert percentile_ordinal(value) == expected


# --- ING-07 / REP-5: what an earlier analysis left in the output folder -------------------


def _analyse_into(out: Path, tmp_path: Path, cn: int) -> str:
    seg = tmp_path / f"t{cn}.tsv"
    seg.write_text(f"chromosome\tstart\tend\ttotal_cn\n1\t1\t248956422\t{cn}\n")
    result = runner.invoke(
        app, ["analyse", str(seg), "--build", "hg38", "--cancer-type", "BRCA", "--out", str(out)]
    )
    assert result.exit_code == 0, result.output
    return result.output


def test_the_report_files_onca_writes_are_recognised(tmp_path: Path) -> None:
    results, bundle = _pair()
    paths = write_report(_fake_report(), results, tmp_path, bundle)
    assert [p.name for p in paths if not cli.is_onca_report(p)] == []


# The start of each file as Onca writes it.
ONCA_REPORT = {
    "report.md": "# Onca report \u2014 t2\n\nold\n",
    "report.json": json.dumps(
        {
            "claims": [],
            "removed": [],
            "caveats": [],
            "methods": "m",
            "model": "x",
            "audit_ids": [],
            "ruleset_version": "1",
            "generated_at": "2026-01-01T00:00:00",
        }
    ),
    "report.html": '<!DOCTYPE html>\n<html lang="en"><head><meta charset="utf-8">'
    "<title>Onca report \u2014 t2</title>",
}


def test_reports_onca_did_not_write_stay_where_they_are(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path / "data"))
    out = tmp_path / "out"
    out.mkdir()
    mine = {
        "report.md": b"# My thesis\n\nAbout the Onca report \xe2\x80\x94 t2\n",
        "report.json": b'{"claims": 3}',
        "report.html": b"<html><title>R Markdown</title>\xff",
    }
    for name, data in mine.items():
        (out / name).write_bytes(data)
    output = _analyse_into(out, tmp_path, 2)
    assert {n: (out / n).read_bytes() for n in mine} == mine
    assert "earlier analysis" not in output
    assert not list(out.glob("earlier-*"))


def test_figures_folder_holding_the_users_own_file_is_left_and_named(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path / "data"))
    out = tmp_path / "out"
    _analyse_into(out, tmp_path, 2)
    plotted = runner.invoke(app, ["plot", str(out / "results.json"), "--format", "none"])
    assert plotted.exit_code == 0, plotted.output
    (out / "figures" / "for-the-paper.svg").write_text("mine")
    output = _analyse_into(out, tmp_path, 3)
    assert (out / "figures" / "for-the-paper.svg").read_text() == "mine"
    assert not list(out.glob("earlier-*"))
    assert "WARNING: figures in" in output and "does not describe the new" in output


def test_nothing_changes_when_the_new_results_cannot_be_written(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path / "data"))
    out = tmp_path / "out"
    _analyse_into(out, tmp_path, 2)
    (out / "report.md").write_text(ONCA_REPORT["report.md"], encoding="utf-8")
    before = {p: p.read_bytes() for p in out.rglob("*") if p.is_file()}

    def disk_full(results: object, path: Path) -> None:
        path.write_text("{")
        raise OSError("No space left on device")

    monkeypatch.setattr(cli, "write_results", disk_full)
    seg = tmp_path / "t2.tsv"
    args = ["analyse", str(seg), "--build", "hg38", "--cancer-type", "BRCA", "--out", str(out)]
    assert runner.invoke(app, args).exit_code == 1
    assert {p: p.read_bytes() for p in out.rglob("*") if p.is_file()} == before


def test_earlier_report_and_figures_are_moved_aside(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path / "data"))
    out = tmp_path / "out"
    assert "earlier analysis" not in _analyse_into(out, tmp_path, 2)
    for name, text in ONCA_REPORT.items():
        (out / name).write_text(text, encoding="utf-8")
    plotted = runner.invoke(app, ["plot", str(out / "results.json"), "--format", "none"])
    assert plotted.exit_code == 0, plotted.output
    (out / "notes.txt").write_text("mine")
    output = _analyse_into(out, tmp_path, 3)
    kept = [p for p in out.iterdir() if p.name.startswith("earlier-")]
    assert len(kept) == 1
    assert sorted(p.name for p in kept[0].iterdir()) == [
        "figures",
        "report.html",
        "report.json",
        "report.md",
    ]
    for name, text in ONCA_REPORT.items():  # moved, never deleted
        assert (kept[0] / name).read_text(encoding="utf-8") == text
    assert sorted(p.name for p in out.iterdir() if p != kept[0]) == [
        "evidence",
        "notes.txt",
        "results.json",
    ]
    assert "earlier analysis" in output and str(kept[0]) in output


def test_figures_folder_onca_did_not_make_is_left_alone(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path / "data"))
    out = tmp_path / "out"
    (out / "figures").mkdir(parents=True)
    (out / "figures" / "mine.png").write_text("x")
    _analyse_into(out, tmp_path, 2)
    assert (out / "figures" / "mine.png").is_file()


def test_earlier_report_that_cannot_be_moved_is_named(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path / "data"))
    out = tmp_path / "out"
    out.mkdir()
    (out / "report.md").write_text(ONCA_REPORT["report.md"], encoding="utf-8")

    def locked(*a: object, **k: object) -> None:
        raise PermissionError("file is open")

    monkeypatch.setattr(cli.shutil, "move", locked)
    output = _analyse_into(out, tmp_path, 2)
    assert (out / "report.md").read_text(encoding="utf-8") == ONCA_REPORT["report.md"]
    assert not [p for p in out.iterdir() if p.name.startswith("earlier-")]
    assert "WARNING" in output and "report.md" in output and "earlier analysis" in output


def test_analyse_saves_the_two_hit_check_for_the_chosen_sample(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path / "data"))
    monkeypatch.setattr(backend, "run_pyclone", Fake())
    seg = write_segments(tmp_path / "s.tsv", busy_profile())
    out = tmp_path / "out"
    maf = two_hit_maf(tmp_path / "m.maf")
    args = [*analyse_args(seg, out), "--mutations", str(maf), "--mutation-sample", "T1"]
    result = CliRunner().invoke(app, args)
    assert result.exit_code == 0, result.output
    saved = read_results(out / "results.json")
    assert saved.two_hit is not None
    assert saved.two_hit.state == "with_mutations"
    # T2's PTEN row is not used
    assert {g.gene for g in saved.two_hit.genes if g.events} == {"TP53"}
    assert OUTSIDE_NOTE in saved.ingest_notes
    assert result.output.splitlines().count(two_hit_cli_line(saved)) == 1


def test_analyse_without_mutations_saves_the_two_hit_check(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path / "data"))
    seg = write_segments(tmp_path / "s.tsv", busy_profile())
    result = CliRunner().invoke(app, analyse_args(seg, tmp_path / "out"))
    assert result.exit_code == 0, result.output
    saved = read_results(tmp_path / "out" / "results.json")
    assert saved.two_hit is not None and saved.two_hit.state == "without_mutations"
    assert result.output.splitlines().count(two_hit_cli_line(saved)) == 1
