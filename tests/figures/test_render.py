import json
import re
from pathlib import Path
from typing import Any

import pytest

from onca.figures import charts as C
from onca.figures import data as D
from onca.figures import render
from onca.figures.data import load_figure_input, parse_zoom, zoom_window
from onca.figures.options import resolve_options
from onca.genome import GenomeBuild, chromosome_length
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
    return render.write_figures(inp, DEFAULT, results, window, formats)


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
    rep = render.write_figures(inp, DEFAULT, results, window, ())
    notes = (rep.folder / "notes.txt").read_text(encoding="utf-8")
    assert notes.count(D.COLOUR_RULE) == 2
    assert f"Figure 3 - amplified and deleted regions ({C.regions_validation(inp)})" in notes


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
    rep = render.write_figures(inp, DEFAULT, results, None, ())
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


def test_inline_scripts_parse_as_javascript(tmp_path: Path) -> None:
    import shutil
    import subprocess

    node = shutil.which("node")
    if node is None:
        pytest.skip("node not installed")
    rep = _render(tmp_path, label="a</script><!--b")
    html = (rep.folder / "index.html").read_text(encoding="utf-8")
    scripts = re.findall(r"<script>(.*?)</script>", html, flags=re.S)
    assert len(scripts) == 2
    for body in scripts:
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
        render.write_figures(inp, DEFAULT, results, None, ("svg", "tiff"))


def test_a_partly_written_export_is_removed(tmp_path: Path, monkeypatch: Any) -> None:
    def half(self: Path, data: bytes) -> int:
        self.open("wb").write(data[:5])
        raise OSError("disk full")

    monkeypatch.setattr(Path, "write_bytes", half)
    rep = _render(tmp_path, formats=("png",))
    assert not list(rep.folder.glob("*.png"))
    assert any(f.startswith("fig1.png") for f in rep.failed)
