import json
from pathlib import Path
from typing import Any

from onca.figures.charts import arm_map_chart, class_scale, copy_number_chart
from onca.figures.data import COLOUR_RULE
from onca.figures.options import resolve_options
from onca.figures.theme import NOT_CALLED_COLOUR
from tests.figures.helpers import figure_input, focal_profile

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
