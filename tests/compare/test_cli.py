from pathlib import Path

from typer.testing import CliRunner

from onca.cli import app
from onca.compare.output import read_comparison
from tests.compare.helpers import analysed

runner = CliRunner()


def test_compare_two_tumours(tmp_path: Path) -> None:
    p, m = analysed(tmp_path, "primary"), analysed(tmp_path, "met")
    out = tmp_path / "cmp"
    r = runner.invoke(
        app, ["compare", str(p), str(m), "--baseline", "primary", "--related", "--out", str(out)]
    )
    assert r.exit_code == 0, r.output
    assert "Comparison of primary (baseline) and met" in r.output
    assert f"onca plot {out / 'comparison.json'}" in r.output
    cf = read_comparison(out / "comparison.json")
    assert cf.baseline == "primary" and cf.related is True
    assert (out / "tables" / "regions.tsv").exists()


def test_compare_does_not_touch_the_tumour_folders(tmp_path: Path) -> None:
    p, m = analysed(tmp_path, "p"), analysed(tmp_path, "m")
    before = {f: f.read_bytes() for f in tmp_path.rglob("*") if f.is_file()}
    assert (
        runner.invoke(app, ["compare", str(p), str(m), "--out", str(tmp_path / "cmp")]).exit_code
        == 0
    )
    assert all(f.read_bytes() == data for f, data in before.items())


def test_labels_can_be_given_and_overlap_set(tmp_path: Path) -> None:
    p, m = analysed(tmp_path, "run1"), analysed(tmp_path, "run2")
    out = tmp_path / "cmp"
    r = runner.invoke(
        app,
        [
            "compare",
            f"before={p}",
            f"after={m}",
            "--out",
            str(out),
            "--set",
            "compare.region_overlap=0.8",
        ],
    )
    assert r.exit_code == 0, r.output
    cf = read_comparison(out / "comparison.json")
    assert [t.label for t in cf.tumours] == ["before", "after"]
    assert cf.params == {"compare.region_overlap": 0.8}


def test_set_file(tmp_path: Path) -> None:
    analysed(tmp_path, "p")
    analysed(tmp_path, "m")
    f = tmp_path / "cmp.toml"
    f.write_text(
        'related = true\nbaseline = "primary"\n'
        '[[tumour]]\nlabel = "primary"\nresults = "p/results.json"\n'
        '[[tumour]]\nlabel = "met"\nresults = "m/results.json"\n',
        encoding="utf-8",
    )
    r = runner.invoke(app, ["compare", str(f), "--out", str(tmp_path / "cmp")])
    assert r.exit_code == 0, r.output
    assert "Declared related by the user" in r.output


def test_input_problems_exit_2_without_a_traceback(tmp_path: Path) -> None:
    p = analysed(tmp_path, "p")
    out = tmp_path / "cmp"
    for args in (
        ["compare", str(p), "--out", str(out)],
        ["compare", str(p), str(p), "--out", str(out)],
        ["compare", str(p), str(tmp_path / "nope" / "results.json"), "--out", str(out)],
        ["compare", f"a={p}", f"b={p}", "--baseline", "c", "--out", str(out)],
        ["compare", f"a={p}", f"b={p}", "--set", "compare.region_overlap=7", "--out", str(out)],
    ):
        r = runner.invoke(app, args)
        assert r.exit_code == 2, (args, r.output)
        assert "Traceback" not in r.output and r.output.startswith("Not compared:")
    assert not out.exists()


def test_the_same_results_under_two_labels_compares(tmp_path: Path) -> None:
    p = analysed(tmp_path, "p")
    r = runner.invoke(app, ["compare", f"x={p}", f"y={p}", "--out", str(tmp_path / "cmp")])
    assert r.exit_code == 0, r.output
    cf = read_comparison(tmp_path / "cmp" / "comparison.json")
    assert {c.verdict for c in cf.pairs[0].comparisons} <= {"shared", "not_assessed"}


def snapshot(folder: Path) -> dict[Path, bytes]:
    return {f: f.read_bytes() for f in folder.rglob("*") if f.is_file()}


def test_a_set_file_inside_out_is_refused_and_kept(tmp_path: Path) -> None:
    p, m = analysed(tmp_path, "p"), analysed(tmp_path, "m")
    out = tmp_path / "cmp"
    assert runner.invoke(app, ["compare", str(p), str(m), "--out", str(out)]).exit_code == 0
    toml = out / "patient1.toml"
    toml.write_text(
        '[[tumour]]\nlabel = "p"\nresults = "../p/results.json"\n'
        '[[tumour]]\nlabel = "m"\nresults = "../m/results.json"\n',
        encoding="utf-8",
    )
    before = snapshot(out)
    r = runner.invoke(app, ["compare", str(toml), "--out", str(out)])
    assert r.exit_code == 2 and r.output.startswith("Not compared:"), r.output
    assert "patient1.toml" in r.output and "Traceback" not in r.output
    assert snapshot(out) == before


def test_a_tumour_folder_inside_out_is_refused_and_kept(tmp_path: Path) -> None:
    a, b = analysed(tmp_path, "a"), analysed(tmp_path, "b")
    out = tmp_path / "patient7"
    assert runner.invoke(app, ["compare", str(a), str(b), "--out", str(out)]).exit_code == 0
    met2 = analysed(out, "met2")
    before = snapshot(out)
    r = runner.invoke(app, ["compare", str(a), str(b), str(met2), "--out", str(out)])
    assert r.exit_code == 2 and r.output.startswith("Not compared:"), r.output
    assert "met2" in r.output and "inside" in r.output
    assert snapshot(out) == before and met2.exists()


def test_out_inside_a_tumour_folder_is_refused(tmp_path: Path) -> None:
    p, m = analysed(tmp_path, "p"), analysed(tmp_path, "m")
    before = snapshot(tmp_path)
    r = runner.invoke(app, ["compare", str(p), str(m), "--out", str(tmp_path / "p" / "cmp")])
    assert r.exit_code == 2 and r.output.startswith("Not compared:"), r.output
    assert "never writes into a tumour's folder" in r.output
    assert not (tmp_path / "p" / "cmp").exists() and snapshot(tmp_path) == before


def test_a_stray_file_in_a_previous_comparison_is_refused_and_kept(tmp_path: Path) -> None:
    p, m = analysed(tmp_path, "p"), analysed(tmp_path, "m")
    out = tmp_path / "cmp"
    assert runner.invoke(app, ["compare", str(p), str(m), "--out", str(out)]).exit_code == 0
    (out / "notes.docx").write_text("my thesis notes", encoding="utf-8")
    before = snapshot(out)
    r = runner.invoke(app, ["compare", str(p), str(m), "--out", str(out)])
    assert r.exit_code == 2 and r.output.startswith("Not compared:"), r.output
    assert "notes.docx" in r.output
    assert snapshot(out) == before


def test_a_previous_comparison_folder_is_still_replaced(tmp_path: Path) -> None:
    p, m = analysed(tmp_path, "p"), analysed(tmp_path, "m")
    out = tmp_path / "cmp"
    assert runner.invoke(app, ["compare", str(p), str(m), "--out", str(out)]).exit_code == 0
    (out / "figures").mkdir()  # what `onca plot` adds
    (out / "figures" / "fig1.svg").write_text("<svg/>", encoding="utf-8")
    r = runner.invoke(app, ["compare", "x=" + str(p), "y=" + str(m), "--out", str(out)])
    assert r.exit_code == 0, r.output
    assert [t.label for t in read_comparison(out / "comparison.json").tumours] == ["x", "y"]
    assert (out / "tables" / "arms.tsv").exists() and not (out / "figures").exists()


def test_os_clutter_does_not_block_replacing_a_previous_comparison(tmp_path: Path) -> None:
    p, m = analysed(tmp_path, "p"), analysed(tmp_path, "m")
    out = tmp_path / "cmp"
    assert runner.invoke(app, ["compare", str(p), str(m), "--out", str(out)]).exit_code == 0
    for name in ("desktop.ini", "Thumbs.db", ".DS_Store", "._comparison.json"):
        (out / name).write_text("x", encoding="utf-8")
    r = runner.invoke(app, ["compare", str(p), str(m), "--out", str(out)])
    assert r.exit_code == 0, r.output
    assert (out / "comparison.json").exists()


def test_a_folder_onca_did_not_make_is_refused(tmp_path: Path) -> None:
    p, m = analysed(tmp_path, "p"), analysed(tmp_path, "m")
    mine = tmp_path / "mine"
    mine.mkdir()
    (mine / "notes.txt").write_text("x", encoding="utf-8")
    r = runner.invoke(app, ["compare", str(p), str(m), "--out", str(mine)])
    assert r.exit_code == 2 and "was not made by onca compare" in r.output
    assert (mine / "notes.txt").exists()
