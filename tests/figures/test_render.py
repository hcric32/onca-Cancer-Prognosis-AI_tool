import json
import re
from pathlib import Path
from typing import Any

import pytest

from onca.figures import data as D
from onca.figures import render
from onca.figures.data import load_figure_input, parse_zoom, zoom_window
from onca.figures.options import resolve_options
from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length
from tests.figures.helpers import focal_profile, written
from tests.helpers import make_profile

DEFAULT = resolve_options({}, {})
_RESOURCE = re.compile(
    r"""(?:src|href)\s*=\s*["']?https?://|url\(\s*["']?https?://|"""
    r"""import\s*\(?\s*["']https?://|fetch\(\s*["']https?://"""
)


def _render(
    tmp_path: Path,
    label: str = "T1",
    zoom: list[str] | None = None,
    formats: tuple[str, ...] = ("svg",),
) -> render.RenderReport:
    results = written(tmp_path, focal_profile(label=label))
    inp = load_figure_input(results)
    window = zoom_window(inp, parse_zoom(zoom)) if zoom else None
    return render.write_figures(D.figure_tables(inp, DEFAULT, window), DEFAULT, results, formats)


def test_html_is_self_contained_and_editor_is_off(tmp_path: Path) -> None:
    rep = _render(tmp_path)
    html = (rep.folder / "index.html").read_text(encoding="utf-8")
    assert not _RESOURCE.search(html)
    assert '"editor": false' in html and '"source": false' in html
    assert '"compiled": false' in html
    assert html.count("vegaEmbed(") >= 3


def test_special_characters_in_the_sample_label_are_escaped(tmp_path: Path) -> None:
    rep = _render(tmp_path, label='<b>&"x</script>')
    html = (rep.folder / "index.html").read_text(encoding="utf-8")
    assert '<b>&"x</script>' not in html
    assert html.count("</script>") == html.count("<script")


@pytest.mark.parametrize("fmt", render.FORMATS)
def test_each_export_format_is_a_valid_file(tmp_path: Path, fmt: str) -> None:
    rep = _render(tmp_path, formats=(fmt,))
    data = (rep.folder / f"fig1.{fmt}").read_bytes()
    magic = {"svg": b"<svg", "png": b"\x89PNG", "pdf": b"%PDF"}[fmt]
    assert magic in data[:200]


def test_manifest_links_to_results_and_records_options(tmp_path: Path) -> None:
    rep = _render(tmp_path, zoom=["chr11"])
    m: dict[str, Any] = json.loads((rep.folder / "figures.json").read_text(encoding="utf-8"))
    assert len(m["results_sha256"]) == 64 and m["zoom"] == "Chromosome 11"
    assert m["options"]["fig.cn_cap"] == 8.0
    assert "fig4.svg" in m["files"] and "fig4.vl.json" in m["files"]
    assert (rep.folder / "notes.txt").exists()


def test_notes_state_the_colour_rule_and_derived_validation_wording(tmp_path: Path) -> None:
    results = written(tmp_path, focal_profile())
    inp = load_figure_input(results)
    window = zoom_window(inp, parse_zoom(["chr11"]))
    rep = render.write_figures(D.figure_tables(inp, DEFAULT, window), DEFAULT, results, ())
    notes = (rep.folder / "notes.txt").read_text(encoding="utf-8")
    assert notes.count(D.colour_rule(True)) == 2
    assert f"Figure 3 - amplified and deleted regions ({D.regions_validation(inp)})" in notes


def test_a_failed_export_is_reported_and_the_rest_kept(tmp_path: Path, monkeypatch: Any) -> None:
    def broken(*_: object, **__: object) -> bytes:
        raise ValueError("no pdf today")

    monkeypatch.setattr(render.vlc, "vegalite_to_pdf", broken)
    rep = _render(tmp_path, formats=("svg", "pdf"))
    assert "fig1.svg" in rep.written and any(f.startswith("fig1.pdf") for f in rep.failed)
    m = json.loads((rep.folder / "figures.json").read_text(encoding="utf-8"))
    assert "fig1.pdf" not in m["files"]


def test_large_segment_count_renders_one_self_contained_page(tmp_path: Path) -> None:
    b = GenomeBuild.GRCH38
    specs = []
    for c in [str(i) for i in range(1, 23)]:
        n = chromosome_length(b, c)
        step = n // 228
        specs += [
            (c, i * step + 1, (i + 1) * step, float(2 + i % 3), float(1 + i % 3), 1.0)
            for i in range(228)
        ]
    results = written(tmp_path, make_profile(specs, build=b))
    inp = load_figure_input(results)
    rep = render.write_figures(D.figure_tables(inp, DEFAULT), DEFAULT, results, ())
    html = (rep.folder / "index.html").read_text(encoding="utf-8")
    assert len(specs) > 5000 and not _RESOURCE.search(html)


def test_vega_bundle_is_inserted_verbatim(tmp_path: Path) -> None:
    import vl_convert as vlc

    rep = _render(tmp_path)
    html = (rep.folder / "index.html").read_text(encoding="utf-8")
    assert vlc.javascript_bundle() in html  # type: ignore[call-arg]


def test_hostile_label_cannot_break_out_of_the_spec_scripts(tmp_path: Path) -> None:
    rep = _render(tmp_path, label="a</script><!--b\u2028c")
    html = (rep.folder / "index.html").read_text(encoding="utf-8")
    assert html.count("</script>") == html.count("<script") == 2
    calls = html.rsplit("<script>", 1)[1]
    assert "<!--" not in calls and "\u2028" not in calls


def _parse_javascript(script: str) -> None:
    """Raises RuntimeError unless `script` is valid JavaScript. vl-convert, which Onca already
    needs, parses it (offline, without running it), so no JavaScript engine has to be installed."""
    import vl_convert as vlc

    vlc.javascript_bundle(script)


def test_inline_scripts_parse_as_javascript(tmp_path: Path) -> None:
    import shutil
    import subprocess

    rep = _render(tmp_path, label="a</script><!--b")
    html = (rep.folder / "index.html").read_text(encoding="utf-8")
    scripts = re.findall(r"<script>(.*?)</script>", html, flags=re.S)
    assert len(scripts) == 2
    assert scripts[1].count("vegaEmbed(") == 7
    for body in scripts:
        _parse_javascript(body)
        with pytest.raises(RuntimeError):  # the same script with one bracket too many
            _parse_javascript(body + ")")
    node = shutil.which("node")
    if node is None:
        return
    for body in scripts:  # where node is installed, a second opinion
        done = subprocess.run(
            [node, "-e", "new (require('vm').Script)(require('fs').readFileSync(0,'utf8'))"],
            input=body,
            text=True,
            capture_output=True,
            check=False,
        )
        assert done.returncode == 0, done.stderr


def test_unknown_format_is_refused(tmp_path: Path) -> None:
    results = written(tmp_path, focal_profile())
    inp = load_figure_input(results)
    with pytest.raises(ValueError, match="Unknown figure format"):
        render.write_figures(D.figure_tables(inp, DEFAULT), DEFAULT, results, ("svg", "tiff"))


def test_a_partly_written_export_is_removed(tmp_path: Path, monkeypatch: Any) -> None:
    def half(self: Path, data: bytes) -> int:
        self.open("wb").write(data[:5])
        raise OSError("disk full")

    monkeypatch.setattr(Path, "write_bytes", half)
    rep = _render(tmp_path, formats=("png",))
    assert not list(rep.folder.glob("*.png"))
    assert any(f.startswith("fig1.png") for f in rep.failed)


def test_notes_list_every_marked_gene_and_every_capped_value(tmp_path: Path) -> None:
    b = GenomeBuild.GRCH38
    specs = []
    for c in (*AUTOSOMES, "X"):  # chr17 gained, away from any amplified region
        n = chromosome_length(b, c)
        if c == "11":
            specs += [
                (c, 1, 69_000_000, 2.0, 1.0, 1.0),
                (c, 69_000_001, 70_500_000, 10.0, 8.0, 2.0),
                (c, 70_500_001, n, 2.0, 1.0, 1.0),
            ]
        else:
            specs.append((c, 1, n, 3.0, 2.0, 1.0) if c == "17" else (c, 1, n, 2.0, 1.0, 1.0))
    results = written(tmp_path, make_profile(specs, build=b))
    inp = load_figure_input(results)
    opts = resolve_options({}, {"fig.cn_cap": "6", "fig.genes": "changed"})
    window = zoom_window(inp, parse_zoom(["chr11"]))
    t = D.figure_tables(inp, opts, window)
    rep = render.write_figures(t, opts, results, ())
    notes = (rep.folder / "notes.txt").read_text(encoding="utf-8")
    genes = t.genes
    assert not isinstance(genes, D.Gap)
    outside = [g for g in genes if g["region_id"] is None]
    assert outside  # genes away from any region are listed too
    for g in genes:
        assert g["tooltip"] in notes
    assert "capped at 6.00:" in notes and "capped at 6.0:" not in notes
    assert "has 10.00 copies" in notes
    assert "has 8.00 major-allele copies" in notes
    fig4 = notes.split("Figure 4 -", 1)[1]
    assert "capped at 6.00:" in fig4 and "independent evidence" in fig4


def test_folder_and_only_choose_where_and_what(tmp_path: Path) -> None:
    results = written(tmp_path, focal_profile(label="T1"))
    inp = load_figure_input(results)
    out = tmp_path / "out"
    rep = render.write_figures(
        D.figure_tables(inp, DEFAULT), DEFAULT, results, ("svg",), folder=out, only={"fig2"}
    )
    assert rep.folder == out
    names = {p.name for p in out.iterdir()}
    assert "fig2.svg" in names and "index.html" in names
    assert not any(n.startswith(("fig1", "fig3")) for n in names)
    assert not (results.parent / "figures").exists()
