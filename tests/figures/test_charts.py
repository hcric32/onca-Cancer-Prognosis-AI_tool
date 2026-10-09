import json
from pathlib import Path
from typing import Any

from onca.figures.charts import (
    NO_REGIONS,
    arm_map_chart,
    class_scale,
    copy_number_chart,
    regions_chart,
    zoom_chart,
)
from onca.figures.data import COLOUR_RULE, FigureInput, parse_zoom, zoom_window
from onca.figures.options import resolve_options
from onca.figures.theme import CAPPED_TEXT_DY, NOT_CALLED_COLOUR, REGION_MIN_MARK
from onca.tools.base import ToolStatus
from tests.figures.helpers import figure_input, focal_profile
from tests.helpers import busy_profile

DEFAULT = resolve_options({}, {})


def _spec(chart: Any) -> dict[str, Any]:
    spec: dict[str, Any] = chart.to_dict()
    return spec


def _text(spec: dict[str, Any]) -> str:
    return json.dumps(spec)


def test_figure1_has_segments_reference_lines_and_zoom(tmp_path: Path) -> None:
    spec = _spec(copy_number_chart(figure_input(tmp_path, focal_profile(label="T1")), DEFAULT))
    s = _text(spec)
    assert "shown_cn" in s and "baseline 2 copies" in s and "zoom_x" in s
    assert "T1" in s and "hg38" in s
    assert '"url"' not in s  # data inline only


def test_figure1_marks_capped_segments_with_true_value(tmp_path: Path) -> None:
    opts = resolve_options({}, {"fig.cn_cap": "6"})
    s = _text(_spec(copy_number_chart(figure_input(tmp_path, focal_profile()), opts)))
    assert '"capped": true' in s and "10.00" in s


def test_figure1_without_allele_data_says_so(tmp_path: Path) -> None:
    inp = figure_input(tmp_path, focal_profile(alleles=False))
    s = _text(_spec(copy_number_chart(inp, DEFAULT)))
    assert "Allele-specific copy number not available" in s


def test_figure1_allele_track_can_be_turned_off(tmp_path: Path) -> None:
    opts = resolve_options({}, {"fig.show_allele_track": "false"})
    s = _text(_spec(copy_number_chart(figure_input(tmp_path, focal_profile()), opts)))
    # the rows still carry shown_major; the track's axis title is what disappears
    assert "Major / minor" not in s
    default = _text(_spec(copy_number_chart(figure_input(tmp_path, focal_profile()), DEFAULT)))
    assert "Major / minor" in default


def test_figure1_uses_option_colours(tmp_path: Path) -> None:
    opts = resolve_options({}, {"fig.colours.loss": "#123456"})
    s = _text(_spec(copy_number_chart(figure_input(tmp_path, focal_profile()), opts)))
    assert "#123456" in s


def test_figure1_explains_colours_and_not_assessed_class(tmp_path: Path) -> None:
    s = _text(_spec(copy_number_chart(figure_input(tmp_path, focal_profile()), DEFAULT)))
    assert COLOUR_RULE in s
    assert "not assessed (X, sex unknown)" in s


def test_class_scale_includes_not_assessed_with_theme_colour() -> None:
    scale = class_scale(DEFAULT).to_dict()
    assert scale["domain"][-1] == "not_assessed"
    assert scale["range"][-1] == NOT_CALLED_COLOUR


def test_figure2_tiles_have_call_and_validation(tmp_path: Path) -> None:
    s = _text(_spec(arm_map_chart(figure_input(tmp_path, focal_profile()), DEFAULT)))
    assert "pct_text" in s and "Aneuploidy score" in s and "validated" in s


def test_figure1_subtitle_has_validation_wording(tmp_path: Path) -> None:
    spec = _spec(copy_number_chart(figure_input(tmp_path, focal_profile()), DEFAULT))
    sub = spec["title"]["subtitle"]
    assert any(s.startswith("Ploidy") and "validated" in s for s in sub)
    assert any(s.startswith("Whole-genome doubling") and "validated" in s for s in sub)


def test_figure1_says_when_a_reference_line_is_above_the_plotted_range(tmp_path: Path) -> None:
    opts = resolve_options({}, {"fig.cn_cap": "3"})
    spec = _spec(copy_number_chart(figure_input(tmp_path, focal_profile()), opts))
    sub = spec["title"]["subtitle"]
    assert any(
        "amplification cutoff" in s and "above the plotted range (cap 3.00)" in s for s in sub
    )
    s = _text(spec)
    assert '"name": "amplification"' not in s and '"name": "baseline"' in s


def test_figure1_no_dropped_line_note_at_default_cap(tmp_path: Path) -> None:
    spec = _spec(copy_number_chart(figure_input(tmp_path, focal_profile()), DEFAULT))
    assert not any("plotted range" in s for s in spec["title"]["subtitle"])


def test_allele_value_above_cap_shows_true_value_and_marker(tmp_path: Path) -> None:
    opts = resolve_options({}, {"fig.cn_cap": "6"})
    s = _text(_spec(copy_number_chart(figure_input(tmp_path, focal_profile()), opts)))
    assert '"capped_major": true' in s and '"major_text": "8.00"' in s
    assert "major copies" in s and "datum.capped_major" in s


def test_arm_map_gap_renders_the_message(tmp_path: Path) -> None:
    inp = figure_input(tmp_path, focal_profile())
    r = inp.results.tool_results["aneuploidy"]
    skipped = r.model_copy(update={"status": ToolStatus.SKIPPED, "reason": "too few arms"})
    results = inp.results.model_copy(
        update={"tool_results": {**inp.results.tool_results, "aneuploidy": skipped}}
    )
    s = _text(_spec(arm_map_chart(FigureInput(results, inp.bundle), DEFAULT)))
    assert "arm calls not available: too few arms" in s


def test_arm_map_legend_and_notes_use_plain_words(tmp_path: Path) -> None:
    spec = _spec(arm_map_chart(figure_input(tmp_path, focal_profile()), DEFAULT))
    s = _text(spec)
    assert "'not_called' ? 'not called'" in s
    assert "Thick outline: borderline call" in s and "Diamond: call changes" in s


def test_figure3_has_regions_genes_and_labels(tmp_path: Path) -> None:
    spec = _spec(regions_chart(figure_input(tmp_path, focal_profile()), DEFAULT))
    s = _text(spec)
    assert "CCND1" in s and "CDKN2A" in s and "region_id" in s
    assert "'deep_deletion' ? 'deep deletion'" in s
    assert any("not validated" in line for line in spec["title"]["subtitle"])


def test_figure3_validation_subtitle_is_derived_from_findings(tmp_path: Path) -> None:
    inp = figure_input(tmp_path, focal_profile())
    sub = _spec(regions_chart(inp, DEFAULT))["title"]["subtitle"]
    assert any(line.startswith("Region calls:") and "gene calls:" in line for line in sub)
    bare = FigureInput(inp.results, inp.bundle.model_copy(update={"findings": []}))
    sub = _spec(regions_chart(bare, DEFAULT))["title"]["subtitle"]
    assert "gene calls and regions are not validated" in sub


def _layers(spec: dict[str, Any]) -> list[dict[str, Any]]:
    found: list[dict[str, Any]] = spec["layer"]
    return found


def test_figure3_region_without_genes_still_has_a_visible_labelled_mark(tmp_path: Path) -> None:
    opts = resolve_options({}, {"fig.genes": "none"})
    spec = _spec(regions_chart(figure_input(tmp_path, focal_profile()), opts))
    layers = _layers(spec)
    marks = [
        lyr
        for lyr in layers
        if lyr["mark"]["type"] == "tick" and lyr["mark"].get("thickness") == REGION_MIN_MARK
    ]
    assert len(marks) == 1
    tips = [t["field"] for t in marks[0]["encoding"]["tooltip"]]
    assert "title" in tips and "region_id" in tips
    names = [
        lyr
        for lyr in layers
        if lyr["mark"]["type"] == "text" and lyr["encoding"]["text"].get("field") == "region_id"
    ]
    assert len(names) == 1
    shown = [r for r in spec["datasets"][marks[0]["data"]["name"]] if r["show_label"]]
    assert len(shown) == len(spec["datasets"][marks[0]["data"]["name"]]) > 0
    assert "chr11:" in _text(spec)


def test_figure3_with_no_regions_says_so(tmp_path: Path) -> None:
    s = _text(_spec(regions_chart(figure_input(tmp_path, busy_profile()), DEFAULT)))
    assert NO_REGIONS in s


def test_figure4_zoom_on_a_chromosome(tmp_path: Path) -> None:
    inp = figure_input(tmp_path, focal_profile())
    w = zoom_window(inp, parse_zoom(["chr11"]))
    spec = _spec(zoom_chart(inp, w, DEFAULT))
    s = _text(spec)
    assert "Chromosome 11" in s and "CCND1 (amplification," in s
    assert COLOUR_RULE in spec["title"]["subtitle"]
    assert any(line.startswith("chr11:1-") and "," in line for line in spec["title"]["subtitle"])
    assert "legend" in s and "datum.label" in s  # plain-word legend labels


def test_figure4_capped_value_is_written_as_text(tmp_path: Path) -> None:
    opts = resolve_options({}, {"fig.cn_cap": "6"})
    inp = figure_input(tmp_path, focal_profile())
    spec = _spec(zoom_chart(inp, zoom_window(inp, parse_zoom(["chr11"])), opts))
    texts = [
        lyr
        for lyr in _layers(spec)
        if lyr["mark"]["type"] == "text"
        and lyr["encoding"]["text"].get("field") == "cn_text"
        and lyr["mark"].get("dy") == CAPPED_TEXT_DY
    ]
    assert len(texts) == 1
    assert "datum.capped" in _text(texts[0]["transform"][0])
    assert any(r["cn_text"] == "10.00" for r in spec["datasets"][texts[0]["data"]["name"]])


def test_figure4_legend_only_lists_classes_in_the_window(tmp_path: Path) -> None:
    inp = figure_input(tmp_path, focal_profile())
    spec = _spec(zoom_chart(inp, zoom_window(inp, parse_zoom(["chr11"])), DEFAULT))
    seg = next(lyr for lyr in _layers(spec) if lyr["encoding"].get("color", {}).get("title"))
    colour = seg["encoding"]["color"]
    assert "not_assessed" not in colour["scale"]["domain"]
    assert "not assessed" not in colour["legend"]["labelExpr"]
    full = class_scale(DEFAULT).to_dict()
    for c, rgb in zip(colour["scale"]["domain"], colour["scale"]["range"], strict=True):
        assert rgb == full["range"][full["domain"].index(c)]
