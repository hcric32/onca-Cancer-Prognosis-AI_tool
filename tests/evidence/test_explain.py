import json
from pathlib import Path

from typer.testing import CliRunner

from onca.cli import app
from onca.evidence.explain import resolve_finding_id
from tests.evidence.test_cli_build import _segments

runner = CliRunner()


def _analysed(tmp_path: Path) -> Path:
    runner.invoke(
        app,
        [
            "analyse",
            str(_segments(tmp_path)),
            "--build",
            "hg38",
            "--cancer-type",
            "BRCA",
            "--out",
            str(tmp_path / "o"),
        ],
    )
    return tmp_path / "o" / "results.json"


def test_resolve_ids() -> None:
    assert resolve_finding_id(["arm", "17p"]) == "arm:17p"
    assert resolve_finding_id(["gene", "ccnd1"]) == "gene:CCND1"
    assert resolve_finding_id(["cin", "3"]) == "cin:CX3"
    assert resolve_finding_id(["CX3"]) == "cin:CX3"
    assert resolve_finding_id(["wgd"]) == "wgd"
    assert resolve_finding_id(["region", "amplification-7-1"]) == "region:amplification-7-1"


def test_explain_wgd_shows_rule_margin_sensitivity_source(tmp_path: Path) -> None:
    out = runner.invoke(app, ["explain", str(_analysed(tmp_path)), "wgd"])
    assert out.exit_code == 0, out.output
    for fragment in (
        "Whole-genome doubling",
        "Rule:",
        "Margin:",
        "Sensitivity:",
        "Evidence:",
        "segments.csv",
        "Source:",
        "Bielski",
    ):
        assert fragment in out.output


def test_explain_arm_and_gene(tmp_path: Path) -> None:
    rp = _analysed(tmp_path)
    assert "Arm 1p" in runner.invoke(app, ["explain", str(rp), "arm", "1p"]).output
    assert "CCND1" in runner.invoke(app, ["explain", str(rp), "gene", "ccnd1"]).output


def test_list_and_json(tmp_path: Path) -> None:
    rp = _analysed(tmp_path)
    listed = runner.invoke(app, ["explain", str(rp), "--list"]).output
    assert "wgd" in listed and "arm:17p" in listed
    js = runner.invoke(app, ["explain", str(rp), "wgd", "--json"]).output
    assert json.loads(js)["id"] == "wgd"


def test_unknown_finding_suggests_list(tmp_path: Path) -> None:
    out = runner.invoke(app, ["explain", str(_analysed(tmp_path)), "gene", "NOTAGENE"])
    assert out.exit_code == 1 and "--list" in out.output and "Traceback" not in out.output


def test_mismatched_evidence_shows_nothing(tmp_path: Path) -> None:
    rp = _analysed(tmp_path)
    rp.write_text(rp.read_text(encoding="utf-8") + " ", encoding="utf-8")
    out = runner.invoke(app, ["explain", str(rp), "wgd"])
    assert out.exit_code == 1 and "different analysis" in out.output
    assert "Rule:" not in out.output


def test_missing_evidence_says_how_to_build(tmp_path: Path) -> None:
    rp = _analysed(tmp_path)
    import shutil

    shutil.rmtree(rp.parent / "evidence")
    out = runner.invoke(app, ["explain", str(rp), "wgd"])
    assert out.exit_code == 1 and "onca evidence build" in out.output
    assert "Traceback" not in out.output
