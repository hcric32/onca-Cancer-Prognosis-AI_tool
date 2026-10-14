import json
from pathlib import Path

import vl_convert as vlc

from onca.figures.compare_charts import (
    DIFFERENCE_TITLE,
    NO_REGIONS_EITHER,
    build_comparison_charts,
)
from onca.figures.compare_data import comparison_tables, load_comparison_input
from onca.figures.options import resolve_options
from onca.figures.render import write_comparison_figures
from tests.figures.test_compare_data import no_amp, written

OPTS = resolve_options({}, {})


def specs(
    tmp_path: Path, tumours: dict[str, object], baseline: str | None = "p"
) -> dict[str, dict]:  # type: ignore[type-arg]
    path = written(tmp_path, tumours, baseline)
    t = comparison_tables(load_comparison_input(path, OPTS), OPTS)
    return {k: c.to_dict() for k, c in build_comparison_charts(t, OPTS).items()}


def text_of(spec: dict) -> str:  # type: ignore[type-arg]
    return json.dumps(spec)


def test_four_figures_that_render(tmp_path: Path) -> None:
    s = specs(tmp_path, {"p": None, "m": no_amp()})
    assert sorted(s) == ["fig1", "fig2", "fig3", "fig4"]
    for spec in s.values():
        svg = vlc.vegalite_to_svg(spec)
        assert svg.lstrip().startswith("<svg") and len(svg) > 1000


def test_stacked_figure_has_one_row_per_tumour_named_by_label(tmp_path: Path) -> None:
    s = specs(tmp_path, {"p": None, "m": no_amp()})
    rows = s["fig1"]["vconcat"]
    assert [r["title"]["text"] for r in rows] == ["p (baseline)", "m"]
    assert "zoom_x" not in text_of(s["fig1"])  # stacked rows do not pan or zoom


def test_every_figure_carries_the_caveats_and_relationship(tmp_path: Path) -> None:
    for spec in specs(tmp_path, {"p": None, "m": no_amp()}).values():
        text = text_of(spec)
        assert "Declared related by the user" in text
        assert "segmented separately" in text
        assert "acquired" not in text.lower()


def test_difference_track_says_it_is_not_a_finding(tmp_path: Path) -> None:
    s = specs(tmp_path, {"p": None, "m": no_amp()})
    assert DIFFERENCE_TITLE in text_of(s["fig4"])
    assert "visual aid, not a finding, not validated" in DIFFERENCE_TITLE
    assert "each relative to its own baseline" in text_of(s["fig4"])


def test_difference_track_needs_a_baseline_or_exactly_two(tmp_path: Path) -> None:
    three = {"a": None, "b": None, "c": no_amp()}
    assert "fig4" not in specs(tmp_path / "x", three, baseline=None)
    with_base = specs(tmp_path / "y", three, baseline="a")
    assert len(with_base["fig4"]["vconcat"]) == 2
    assert "fig4" in specs(tmp_path / "z", {"a": None, "b": None}, baseline=None)


def test_arm_figure_marks_borderline_and_differing(tmp_path: Path) -> None:
    text = text_of(specs(tmp_path, {"p": None, "m": no_amp()})["fig2"])
    assert "datum.borderline" in text and "datum.differs" in text


def test_regions_figure_says_when_there_are_none(tmp_path: Path) -> None:
    from onca.genome import GenomeBuild, chromosome_length
    from tests.compare.helpers import base_specs

    flat = [s for s in base_specs() if s[0] not in ("9", "11")] + [
        (c, 1, chromosome_length(GenomeBuild.GRCH38, c), 2.0, 1.0, 1.0) for c in ("9", "11")
    ]
    s = specs(tmp_path, {"p": flat, "m": flat})
    assert NO_REGIONS_EITHER in text_of(s["fig3"])
    vlc.vegalite_to_svg(s["fig3"])


def test_figures_folder_is_written_next_to_the_comparison(tmp_path: Path) -> None:
    path = written(tmp_path, {"p": None, "m": no_amp()}, "p")
    t = comparison_tables(load_comparison_input(path, OPTS), OPTS)
    report = write_comparison_figures(t, OPTS, path, ("svg",))
    assert report.folder == path.parent / "figures" and not report.failed
    names = {f.name for f in report.folder.iterdir()}
    assert {"index.html", "figures.json", "notes.txt", "fig1.svg", "fig4.vl.json"} <= names
    page = (report.folder / "index.html").read_text(encoding="utf-8")
    assert (
        "http://" not in page.split("<script>")[0] and "https://" not in page.split("<script>")[0]
    )
    notes = (report.folder / "notes.txt").read_text(encoding="utf-8")
    assert "only in p" in notes and "segmented separately" in notes
    manifest = json.loads((report.folder / "figures.json").read_text(encoding="utf-8"))
    assert manifest["comparison"] == ["p", "m"]
