import csv
import json
import shutil
from pathlib import Path

import pytest
from typer.testing import CliRunner

from onca.cli import app
from tests.figures.helpers import focal_profile, written

runner = CliRunner()


def test_plot_writes_the_page_and_exports(tmp_path: Path) -> None:
    results = written(tmp_path, focal_profile())
    out = runner.invoke(app, ["plot", str(results), "--format", "svg"])
    assert out.exit_code == 0, out.output
    folder = results.parent / "figures"
    assert (folder / "index.html").exists() and (folder / "fig3.svg").exists()
    assert "Figures written to" in out.output


def test_plot_zoom_chromosome_and_region(tmp_path: Path) -> None:
    results = written(tmp_path, focal_profile())
    out = runner.invoke(app, ["plot", str(results), "--format", "svg", "--zoom", "chr11"])
    assert out.exit_code == 0, out.output
    assert (results.parent / "figures" / "fig4.svg").exists()
    with (results.parent / "evidence" / "regions.csv").open(encoding="utf-8") as fh:
        rid = next(csv.DictReader(fh))["region_id"]
    assert "-" in rid
    for spelled in (f"region:{rid}", f"region {rid}"):
        out2 = runner.invoke(app, ["plot", str(results), "--format", "none", "--zoom", spelled])
        assert out2.exit_code == 0, out2.output
        html = (results.parent / "figures" / "index.html").read_text(encoding="utf-8")
        assert "Region " in html


def test_replot_without_zoom_removes_old_fig4(tmp_path: Path) -> None:
    results = written(tmp_path, focal_profile())
    runner.invoke(app, ["plot", str(results), "--format", "svg", "--zoom", "chr11"])
    out = runner.invoke(app, ["plot", str(results), "--format", "svg"])
    assert out.exit_code == 0, out.output
    assert not list((results.parent / "figures").glob("fig4.*"))


def test_set_and_style_apply_and_bad_options_are_refused(tmp_path: Path) -> None:
    results = written(tmp_path, focal_profile())
    style = tmp_path / "lab.toml"
    style.write_text('[fig]\ntitle = "Lab style"\n', encoding="utf-8")
    ok = runner.invoke(
        app,
        ["plot", str(results), "--format", "none", "--style", str(style), "--set", "fig.cn_cap=6"],
    )
    assert ok.exit_code == 0, ok.output
    html = (results.parent / "figures" / "index.html").read_text(encoding="utf-8")
    assert "Lab style" in html
    bad = runner.invoke(app, ["plot", str(results), "--set", "fig.cn_capp=6"])
    assert bad.exit_code == 1 and "Did you mean fig.cn_cap" in bad.output
    assert "Traceback" not in bad.output


def test_bad_format_and_malformed_zoom_are_clean_errors(tmp_path: Path) -> None:
    results = written(tmp_path, focal_profile())
    bad = runner.invoke(app, ["plot", str(results), "--format", "gif"])
    assert bad.exit_code == 1 and "svg, png, pdf" in bad.output
    assert "Traceback" not in bad.output
    empty = runner.invoke(app, ["plot", str(results), "--zoom", ":"])
    assert empty.exit_code == 1 and "Traceback" not in empty.output
    assert "Use --zoom" in empty.output
    assert not (results.parent / "figures").exists()


def test_missing_evidence_and_unknown_zoom_are_clean_errors(tmp_path: Path) -> None:
    results = written(tmp_path, focal_profile())
    bad_zoom = runner.invoke(app, ["plot", str(results), "--zoom", "chr99"])
    assert bad_zoom.exit_code == 1 and "Choose one of" in bad_zoom.output
    shutil.rmtree(results.parent / "evidence")
    missing = runner.invoke(app, ["plot", str(results)])
    assert missing.exit_code == 1 and "onca evidence build" in missing.output
    assert "Traceback" not in missing.output


def test_unreadable_results_is_a_clean_error(tmp_path: Path) -> None:
    results = tmp_path / "results.json"
    results.write_text("not json", encoding="utf-8")
    out = runner.invoke(app, ["plot", str(results)])
    assert out.exit_code == 1 and "Traceback" not in out.output


def test_figures_options_lists_every_option() -> None:
    out = runner.invoke(app, ["figures", "options"])
    assert out.exit_code == 0 and "fig.cn_cap" in out.output and "fig.colours.loss" in out.output


def test_bad_style_file_names_the_file(tmp_path: Path) -> None:
    results = written(tmp_path, focal_profile())
    style = tmp_path / "broken.toml"
    style.write_text("[fig\nnope", encoding="utf-8")
    out = runner.invoke(app, ["plot", str(results), "--style", str(style)])
    assert out.exit_code == 1 and "broken.toml" in out.output
    assert "Traceback" not in out.output


def test_mismatched_evidence_is_a_clean_error(tmp_path: Path) -> None:
    results = written(tmp_path, focal_profile())
    data = json.loads(results.read_text(encoding="utf-8"))
    data["sample_label"] = "edited afterwards"
    results.write_text(json.dumps(data), encoding="utf-8")
    out = runner.invoke(app, ["plot", str(results)])
    assert out.exit_code == 1 and "onca evidence build" in out.output
    assert "Traceback" not in out.output


def test_damaged_evidence_cell_is_a_clean_error(tmp_path: Path) -> None:
    results = written(tmp_path, focal_profile())
    seg = results.parent / "evidence" / "segments.csv"
    with seg.open(encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
    rows[0]["start"] = "not-a-number"
    with seg.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    out = runner.invoke(app, ["plot", str(results), "--format", "none"])
    assert out.exit_code == 1 and "Traceback" not in out.output
    assert "onca evidence build" in out.output


def test_oserror_on_write_is_a_clean_error(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    results = written(tmp_path, focal_profile())

    def boom(*_a: object, **_k: object) -> None:
        raise OSError("disk full")

    monkeypatch.setattr("onca.figures.cli.write_figures", boom)
    out = runner.invoke(app, ["plot", str(results)])
    assert out.exit_code == 1 and "Figures not written" in out.output
    assert "Traceback" not in out.output


def test_partial_export_failure_writes_the_rest(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    results = written(tmp_path, focal_profile())

    def boom(*_a: object, **_k: object) -> bytes:
        raise ValueError("no png today")

    monkeypatch.setattr("onca.figures.render.vlc.vegalite_to_png", boom)
    out = runner.invoke(app, ["plot", str(results), "--format", "svg,png"])
    assert out.exit_code == 1, out.output
    assert "Not written: fig1.png" in out.output
    folder = results.parent / "figures"
    assert (folder / "index.html").exists() and (folder / "fig1.svg").exists()


def test_set_without_equals_is_a_plain_error(tmp_path: Path) -> None:
    results = written(tmp_path, focal_profile())
    out = runner.invoke(app, ["plot", str(results), "--set", "fig.cn_cap"])
    assert out.exit_code == 1 and "key=value" in out.output
    assert "Traceback" not in out.output
