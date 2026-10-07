from pathlib import Path

from typer.testing import CliRunner

from onca import validation_status
from onca.analysis import CUSTOM_PARAMS_FLAG, params_from_results, run_analysis
from onca.cli import app
from onca.reference.store import comparable_features
from onca.tools.registry import default_tools
from tests.agent.support import small_store
from tests.helpers import busy_profile
from tests.test_cin_signatures import FakeBackend

runner = CliRunner()


def _run(params=None):  # type: ignore[no-untyped-def]
    return run_analysis(
        busy_profile(),
        default_tools(FakeBackend()),
        cancer_type="BRCA",
        reference=small_store(),
        params=params,
    )


def test_defaults_identical_to_no_params() -> None:
    def comparable(r):  # type: ignore[no-untyped-def]
        d = r.model_dump(mode="json", exclude={"created_at"})
        for tr in d["tool_results"].values():
            tr["provenance"].pop("runtime_seconds")
        return d

    assert comparable(_run()) == comparable(_run({}))


def test_custom_param_marks_tool_and_records_provenance() -> None:
    r = _run({"aneuploidy": {"arm.altered_fraction": 0.7}})
    an = r.tool_results["aneuploidy"]
    assert an.provenance.params == {"arm.altered_fraction": 0.7}
    assert CUSTOM_PARAMS_FLAG in an.qc_flags
    assert validation_status.CUSTOM_PARAMS_NOTE.strip() in (an.summary or "")
    assert CUSTOM_PARAMS_FLAG not in r.tool_results["ploidy"].qc_flags


def test_custom_param_withholds_that_tools_percentiles_only() -> None:
    r = _run({"aneuploidy": {"arm.altered_fraction": 0.7}})
    feats = comparable_features(r)
    assert "aneuploidy.score" not in feats
    assert "ploidy.ploidy" in feats
    assert not any(c.feature == "aneuploidy.score" for c in r.reference_comparisons)


def test_params_from_results_round_trip() -> None:
    p = {"aneuploidy": {"arm.altered_fraction": 0.7}, "wgd": {"wgd.fraction": 0.55}}
    assert params_from_results(_run(p)) == p


def test_cli_set_and_params_file_refuse_bad_values(tmp_path: Path) -> None:
    seg = tmp_path / "x.tsv"
    seg.write_text("chromosome\tstart\tend\ttotal_cn\n1\t1\t1000\t2\n", encoding="utf-8")
    out = runner.invoke(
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
            "--set",
            "arm.altered_fraction=7",
        ],
    )
    assert out.exit_code == 2
    assert "must be between 0.5 and 1" in out.output
    assert "Traceback" not in out.output
    assert not (tmp_path / "o" / "results.json").exists()


def test_params_show_lists_every_parameter() -> None:
    out = runner.invoke(app, ["params", "show"])
    assert out.exit_code == 0
    for key in ("arm.altered_fraction", "gene.amp_ploidy_factor", "wgd.counted_major_cn"):
        assert key in out.output
    assert "Taylor et al." in out.output
