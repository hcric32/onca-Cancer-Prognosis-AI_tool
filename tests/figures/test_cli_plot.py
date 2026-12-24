import csv
import json
import shutil
from pathlib import Path

import pytest
from typer.testing import CliRunner

from onca.cli import app
from tests.figures.helpers import focal_profile, written
from tests.helpers import drop_checksums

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
    drop_checksums(results.parent / "evidence")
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


def _rewrite(path: Path, change: dict[str, str]) -> None:
    with path.open(encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
    rows[0].update(change)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def test_damaged_region_start_with_region_zoom_is_a_clean_error(tmp_path: Path) -> None:
    results = written(tmp_path, focal_profile())
    drop_checksums(results.parent / "evidence")
    regions = results.parent / "evidence" / "regions.csv"
    with regions.open(encoding="utf-8") as fh:
        rid = next(csv.DictReader(fh))["region_id"]
    _rewrite(regions, {"start": "not-a-number"})
    out = runner.invoke(app, ["plot", str(results), "--format", "none", "--zoom", f"region:{rid}"])
    assert out.exit_code == 1 and "Traceback" not in out.output
    assert "Figures not drawn: the evidence files look damaged" in out.output
    assert "onca evidence build" in out.output


def test_vega_bundle_problem_is_reported_as_not_written(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    results = written(tmp_path, focal_profile())

    def unsafe() -> str:
        raise RuntimeError("the bundled Vega library is unsafe")

    monkeypatch.setattr("onca.figures.render._checked_bundle", unsafe)
    out = runner.invoke(app, ["plot", str(results), "--format", "none"])
    assert out.exit_code == 1 and "Figures not written: the bundled Vega library" in out.output
    assert "damaged" not in out.output


def test_a_fault_in_chart_code_is_not_called_damaged_evidence(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    results = written(tmp_path, focal_profile())

    def buggy(*_a: object, **_k: object) -> None:
        raise KeyError("a bug in the chart code")

    monkeypatch.setattr("onca.figures.charts.arm_map_chart", buggy)
    out = runner.invoke(app, ["plot", str(results), "--format", "none"])
    assert out.exit_code != 0
    assert isinstance(out.exception, KeyError)  # surfaces as the programming error it is
    assert "damaged" not in out.output


def test_a_folder_onca_did_not_make_is_refused_and_left_alone(tmp_path: Path) -> None:
    results = written(tmp_path, focal_profile())
    mine = results.parent / "figures"
    mine.mkdir()
    (mine / "my_plot.png").write_bytes(b"precious")
    out = runner.invoke(app, ["plot", str(results), "--format", "none"])
    assert out.exit_code == 1 and "Traceback" not in out.output
    assert "exists and was not made by onca plot" in out.output
    assert "Move or rename it and run again." in out.output
    assert sorted(p.name for p in mine.iterdir()) == ["my_plot.png"]
    assert (mine / "my_plot.png").read_bytes() == b"precious"


def test_a_foreign_figures_json_does_not_count_as_onca_made(tmp_path: Path) -> None:
    results = written(tmp_path, focal_profile())
    mine = results.parent / "figures"
    mine.mkdir()
    (mine / "figures.json").write_text('{"schema_version": "1"}', encoding="utf-8")
    out = runner.invoke(app, ["plot", str(results), "--format", "none"])
    assert out.exit_code == 1 and "was not made by onca plot" in out.output
    assert sorted(p.name for p in mine.iterdir()) == ["figures.json"]


def test_an_onca_made_folder_is_replaced(tmp_path: Path) -> None:
    results = written(tmp_path, focal_profile())
    first = runner.invoke(app, ["plot", str(results), "--format", "svg"])
    assert first.exit_code == 0, first.output
    folder = results.parent / "figures"
    (folder / "stray.txt").write_text("left over", encoding="utf-8")
    again = runner.invoke(app, ["plot", str(results), "--format", "none"])
    assert again.exit_code == 0, again.output
    assert not (folder / "stray.txt").exists() and not list(folder.glob("*.svg"))
    assert (folder / "figures.json").exists()


def test_oserror_message_suggests_closing_open_files(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    results = written(tmp_path, focal_profile())

    def locked(*_a: object, **_k: object) -> None:
        raise PermissionError("Access is denied")

    monkeypatch.setattr("onca.figures.cli.write_figures", locked)
    out = runner.invoke(app, ["plot", str(results)])
    assert out.exit_code == 1 and "Access is denied" in out.output
    assert "If a figure file is open in another program, close it and try again." in out.output


def test_unknown_region_lists_up_to_ten_ids_and_points_to_explain(tmp_path: Path) -> None:
    results = written(tmp_path, focal_profile())
    out = runner.invoke(app, ["plot", str(results), "--zoom", "region:nope"])
    assert out.exit_code == 1 and "No region called nope" in out.output
    with (results.parent / "evidence" / "regions.csv").open(encoding="utf-8") as fh:
        ids = [r["region_id"] for r in csv.DictReader(fh)]
    assert all(i in out.output for i in ids)
    assert "onca explain <results.json> --list" in out.output


def test_plot_draws_a_comparison(tmp_path: Path) -> None:
    from tests.figures.test_compare_data import no_amp, written

    path = written(tmp_path, {"p": None, "m": no_amp()}, "p")
    r = runner.invoke(app, ["plot", str(path), "--format", "svg"])
    assert r.exit_code == 0, r.output
    assert (path.parent / "figures" / "fig4.svg").exists()
    assert (path.parent / "figures" / "index.html").exists()


def test_plot_comparison_zoom_is_one_chromosome(tmp_path: Path) -> None:
    import json

    from tests.figures.test_compare_data import no_amp, written

    path = written(tmp_path, {"p": None, "m": no_amp()}, "p")
    r = runner.invoke(app, ["plot", str(path), "--format", "none", "--zoom", "chr11"])
    assert r.exit_code == 0, r.output
    manifest = json.loads((path.parent / "figures" / "figures.json").read_text("utf-8"))
    assert manifest["options"]["fig.chromosomes"] == ["11"]
    r = runner.invoke(app, ["plot", str(path), "--zoom", "region:amplification-11-69000001"])
    assert r.exit_code == 1 and "belongs to one tumour" in r.output


def test_plot_comparison_reports_stale_results(tmp_path: Path) -> None:
    import shutil

    from tests.figures.test_compare_data import written

    path = written(tmp_path, {"p": None, "m": None})
    shutil.rmtree(tmp_path / "m")
    r = runner.invoke(app, ["plot", str(path)])
    assert r.exit_code == 1 and r.output.startswith("Figures not drawn: m:")
    assert "Traceback" not in r.output
