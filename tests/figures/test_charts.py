import json
import re
from pathlib import Path
from typing import Any

import vl_convert as vlc

from onca.figures import charts as C
from onca.figures.charts import ALLELE_KEY, NO_ARMS, NO_REGIONS, class_scale
from onca.figures.data import (
    ARM_TEXT_NOTE,
    FigureInput,
    Window,
    colour_rule,
    figure_tables,
    load_figure_input,
    parse_zoom,
    zoom_window,
)
from onca.figures.options import Options, resolve_options
from onca.figures.render import _notes
from onca.figures.theme import (
    CAPPED_TEXT_DY,
    MINOR_ALLELE_DASH,
    NOT_CALLED_COLOUR,
    REGION_MIN_MARK,
)
from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length
from onca.models import TumourProfile
from onca.tools.base import ToolStatus
from tests.figures.helpers import figure_input, focal_profile, written
from tests.helpers import busy_profile, make_profile

DEFAULT = resolve_options({}, {})
COLOUR_RULE = colour_rule(True)


# The charts draw the tables from the one data step; these shims keep each test short.
def copy_number_chart(inp: FigureInput, opts: Options) -> Any:
    return C.copy_number_chart(figure_tables(inp, opts), opts)


def arm_map_chart(inp: FigureInput, opts: Options) -> Any:
    return C.arm_map_chart(figure_tables(inp, opts), opts)


def regions_chart(inp: FigureInput, opts: Options) -> Any:
    return C.regions_chart(figure_tables(inp, opts), opts)


def zoom_chart(inp: FigureInput, window: Window, opts: Options) -> Any:
    return C.zoom_chart(figure_tables(inp, opts, window), opts)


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
    assert "not assessed (X/Y, sex unknown)" in s


def test_class_scale_includes_not_assessed_with_theme_colour() -> None:
    scale = class_scale(DEFAULT).to_dict()
    assert scale["domain"][-1] == "not_assessed"
    assert scale["range"][-1] == NOT_CALLED_COLOUR


def test_figure2_tiles_have_call_and_validation(tmp_path: Path) -> None:
    s = _text(_spec(arm_map_chart(figure_input(tmp_path, focal_profile()), DEFAULT)))
    assert "pct_text" in s and "Aneuploidy score" in s and "independent evidence" in s


def test_figure1_subtitle_has_validation_wording(tmp_path: Path) -> None:
    spec = _spec(copy_number_chart(figure_input(tmp_path, focal_profile()), DEFAULT))
    sub = spec["title"]["subtitle"]
    assert any(s.startswith("Ploidy") and "disagrees (ABSOLUTE)" in s for s in sub)
    assert any(s.startswith("Whole-genome doubling") and "disagrees (ABSOLUTE)" in s for s in sub)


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
    assert any("disagrees (ABSOLUTE)" in line for line in spec["title"]["subtitle"])


def test_figure3_validation_subtitle_is_derived_from_findings(tmp_path: Path) -> None:
    inp = figure_input(tmp_path, focal_profile())
    sub = _spec(regions_chart(inp, DEFAULT))["title"]["subtitle"]
    assert any(line.startswith("Region calls:") and "gene calls:" in line for line in sub)
    bare = FigureInput(inp.results, inp.bundle.model_copy(update={"findings": []}))
    sub = _spec(regions_chart(bare, DEFAULT))["title"]["subtitle"]
    assert "no region or gene calls to label" in sub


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


def test_allele_track_has_a_key_and_its_own_colours(tmp_path: Path) -> None:
    opts = resolve_options(
        {}, {"fig.colours.major_allele": "#101010", "fig.colours.minor_allele": "#a0a0a0"}
    )
    spec = _spec(copy_number_chart(figure_input(tmp_path, focal_profile()), opts))
    assert ALLELE_KEY in spec["title"]["subtitle"]
    allele = spec["vconcat"][1]["layer"]
    colours = {
        lyr["mark"].get("color"): lyr["mark"].get("strokeDash")
        for lyr in allele
        if lyr["mark"]["type"] == "rule"
    }
    assert colours == {"#101010": None, "#a0a0a0": list(MINOR_ALLELE_DASH)}
    gain, loss = DEFAULT["fig.colours.gain"], DEFAULT["fig.colours.loss"]
    assert gain not in colours and loss not in colours


def test_no_allele_key_without_the_allele_track(tmp_path: Path) -> None:
    opts = resolve_options({}, {"fig.show_allele_track": "false"})
    spec = _spec(copy_number_chart(figure_input(tmp_path, focal_profile()), opts))
    assert ALLELE_KEY not in spec["title"]["subtitle"]
    bare = figure_input(tmp_path / "b", focal_profile(alleles=False))
    assert ALLELE_KEY not in _spec(copy_number_chart(bare, DEFAULT))["title"]["subtitle"]


def test_hidden_reference_lines_are_not_mentioned(tmp_path: Path) -> None:
    opts = resolve_options({}, {"fig.show_reference_lines": "false"})
    s = _text(_spec(copy_number_chart(figure_input(tmp_path, focal_profile()), opts)))
    assert "dashed lines" not in s and colour_rule(False) in s


def test_custom_title_is_a_prefix_and_keeps_the_sample(tmp_path: Path) -> None:
    opts = resolve_options({}, {"fig.title": "Lab meeting"})
    inp = figure_input(tmp_path, focal_profile(label="T9"))
    titles = {
        _spec(f(inp, opts))["title"]["text"]
        for f in (copy_number_chart, arm_map_chart, regions_chart)
    }
    assert titles == {
        "Lab meeting: Genome-wide copy number",
        "Lab meeting: Chromosome-arm calls",
        "Lab meeting: Amplified and deleted regions",
    }
    sub = _spec(copy_number_chart(inp, opts))["title"]["subtitle"]
    assert sub[-1].startswith("Sample T9, hg38, Onca")


def _tooltips(spec: dict[str, Any]) -> list[Any]:
    found: list[Any] = []

    def walk(node: Any) -> None:
        if isinstance(node, dict):
            if "tooltip" in node.get("encoding", {}):
                found.append(node["encoding"]["tooltip"])
            for v in node.values():
                walk(v)
        elif isinstance(node, list):
            for v in node:
                walk(v)

    walk(spec)
    return found


def test_every_tooltip_field_has_a_title_and_no_raw_state_codes(tmp_path: Path) -> None:
    inp = figure_input(tmp_path, focal_profile())
    w = zoom_window(inp, parse_zoom(["chr11"]))
    for chart in (
        copy_number_chart(inp, DEFAULT),
        arm_map_chart(inp, DEFAULT),
        regions_chart(inp, DEFAULT),
        zoom_chart(inp, w, DEFAULT),
    ):
        tips = _tooltips(_spec(chart))
        assert tips
        for tip in tips:
            fields = tip if isinstance(tip, list) else [tip]
            assert all("title" in f for f in fields), fields
            assert all(f["field"] not in ("cls", "call", "state", "type") for f in fields)


def test_figure4_region_shading_names_region_and_validation(tmp_path: Path) -> None:
    inp = figure_input(tmp_path, focal_profile())
    spec = _spec(zoom_chart(inp, zoom_window(inp, parse_zoom(["chr11"])), DEFAULT))
    shade = next(lyr for lyr in _layers(spec) if lyr["mark"].get("type") == "rect")
    assert [t["field"] for t in shade["encoding"]["tooltip"]] == ["title", "region_id"]
    rows = spec["datasets"][shade["data"]["name"]]
    assert all("independent evidence" in r["title"] for r in rows)


def test_arm_map_states_the_tile_text_rule(tmp_path: Path) -> None:
    spec = _spec(arm_map_chart(figure_input(tmp_path, focal_profile()), DEFAULT))
    assert ARM_TEXT_NOTE in spec["title"]["subtitle"]


def test_gap_message_starts_at_left_edge() -> None:
    # A figure that cannot be drawn shows its message; at the full figure width it must
    # start at the left, or a browser panel narrower than the figure shows it blank.
    from onca.figures.data import Gap

    msg = "Evolution path not available: no doubling detected."
    svg = vlc.vegalite_to_svg(C.gap_chart(Gap(msg), resolve_options({}, {})).to_dict())
    found = re.search(r'<text[^>]*transform="translate\(([-\d.]+),[-\d.]+\)"[^>]*>' + msg, svg)
    assert found is not None, "message text not found in the rendered figure"
    assert float(found.group(1)) < 20


def test_evolution_table_columns_fit_their_longest_text() -> None:
    # Each column's longest possible text must end before the next column starts
    # (estimated at 0.6 x font size per character), so Status never runs into Note.
    from onca.evolution.display import AMBIGUOUS_NOT_VALIDATED, UNTESTED_BADGE, VS_DOUBLING
    from onca.figures import theme as T

    size = resolve_options({}, {})["fig.font_size"]
    assert isinstance(size, (int, float))
    per_char = 0.6 * float(size)
    longest = (
        len("22q loss"),
        max(len(v) for v in VS_DOUBLING.values()),
        max(len(AMBIGUOUS_NOT_VALIDATED), len(UNTESTED_BADGE), len("not validated")),
    )
    xs = T.EVOLUTION_COLUMN_X
    for i, chars in enumerate(longest):
        assert xs[i] + chars * per_char < xs[i + 1], f"column {i} overruns column {i + 1}"
    assert xs[3] + T.EVOLUTION_NOTE_WIDTH * per_char <= T.EVOLUTION_TABLE_WIDTH


def _male(y_copies: float) -> TumourProfile:
    """1+1 autosomes but 17 at 2+0, one X copy (1+0), and `y_copies` of chrY, as in a male."""
    b = GenomeBuild.GRCH38
    specs = [
        (c, 1, chromosome_length(b, c), 2.0, *((2.0, 0.0) if c == "17" else (1.0, 1.0)))
        for c in AUTOSOMES
    ]
    specs += [
        ("X", 1, chromosome_length(b, "X"), 1.0, 1.0, 0.0),
        ("Y", 1, chromosome_length(b, "Y"), y_copies, y_copies, 0.0),
    ]
    return make_profile(specs, build=b, label="male")


def test_figure1_never_shades_a_male_x_as_loh(tmp_path: Path) -> None:
    t = figure_tables(figure_input(tmp_path, _male(1.0)), DEFAULT)
    assert [s["chromosome"] for s in t.segments if s["loh"]] == ["17"]
    subtitle = _spec(C.copy_number_chart(t, DEFAULT))["title"]["subtitle"]
    assert any("loss of heterozygosity (chromosomes X and Y not assessed)" in x for x in subtitle)


def test_figure1_says_when_chromosome_y_is_left_out(tmp_path: Path) -> None:
    line = "Chromosome Y is in the input but is not drawn here"
    male = _spec(copy_number_chart(figure_input(tmp_path / "m", _male(1.0)), DEFAULT))
    assert line in male["title"]["subtitle"]
    no_y = _spec(copy_number_chart(figure_input(tmp_path / "n", focal_profile()), DEFAULT))
    assert line not in no_y["title"]["subtitle"]


def test_figure3_does_not_deny_regions_on_chromosomes_it_leaves_out(tmp_path: Path) -> None:
    # chrY at 0 copies is the only region this tumour has, and chrY is never drawn.
    t = figure_tables(figure_input(tmp_path / "y", _male(0.0)), DEFAULT)
    said = "on the chromosomes drawn; 1 region called but not drawn (on chrY)"
    assert t.regions == [] and t.regions_undrawn == ("Y",)
    for text in (_text(_spec(C.regions_chart(t, DEFAULT))), _notes(t, DEFAULT)):
        assert said in text and NO_REGIONS not in text
    # The focal tumour has a deep deletion on chr9 and an amplification on chr11.
    inp = figure_input(tmp_path / "f", focal_profile())
    two = resolve_options({}, {"fig.chromosomes": "1,2"})
    said = "2 regions called but not drawn (on chr9, chr11)"
    assert said in _text(_spec(regions_chart(inp, two)))
    nine = resolve_options({}, {"fig.chromosomes": "9"})
    t = figure_tables(inp, nine)
    said = "1 region called but not drawn (on chr11)"
    assert said in _text(_spec(C.regions_chart(t, nine))) and said in _notes(t, nine)


def test_arm_count_and_empty_arm_figures_follow_the_chosen_chromosomes(tmp_path: Path) -> None:
    inp = load_figure_input(written(tmp_path, focal_profile(), "BRCA"))
    two = resolve_options({}, {"fig.chromosomes": "1,2"})
    assert "  4 arms drawn" in _notes(figure_tables(inp, two), two)  # 1p, 1q, 2p, 2q
    x_only = resolve_options({}, {"fig.chromosomes": "X"})
    t = figure_tables(inp, x_only)
    for chart in (C.arm_map_chart, C.arm_bars_chart):
        spec = _spec(chart(t, x_only))
        assert NO_ARMS in _text(spec) and "layer" not in spec
    notes = _notes(t, x_only)
    assert "arms drawn" not in notes
    for name in ("Figure 2", "Figure 7"):
        assert NO_ARMS in notes.split(name)[1].split("Figure ")[0]


def test_capped_values_are_inside_the_clipped_plot_area(tmp_path: Path) -> None:
    # 20 copies (18+2) on chr8: drawn at the cap of 8, so its label must say 20.00 and 18.00.
    b = GenomeBuild.GRCH38
    specs = [
        (c, 1, chromosome_length(b, c), *((20.0, 18.0, 2.0) if c == "8" else (2.0, 1.0, 1.0)))
        for c in AUTOSOMES
    ]
    spec = _spec(copy_number_chart(figure_input(tmp_path, make_profile(specs, build=b)), DEFAULT))
    svg = vlc.vegalite_to_svg(spec)
    for text in ("20.00", "18.00"):
        found = re.findall(rf"<text [^>]*translate\([\d.]+,(-?[\d.]+)\)[^>]*>{text}</text>", svg)
        # the text is centred on y and 9 px high: at least half of that below the top edge
        assert found and all(float(y) >= 4.5 for y in found), (text, found)
    # with nothing capped the axis still ends at the cap
    plain = _spec(copy_number_chart(figure_input(tmp_path / "n", busy_profile()), DEFAULT))
    assert '"domain": [0, 8.0]' in _text(plain)


def test_short_amplified_and_deleted_segments_get_a_visible_mark(tmp_path: Path) -> None:
    # chr9 has a 0.2 Mb homozygous deletion (0.08 px wide), chr11 a 1.5 Mb amplification.
    spec = _spec(copy_number_chart(figure_input(tmp_path, focal_profile()), DEFAULT))
    svg = vlc.vegalite_to_svg(spec)
    squares = [
        p
        for p in re.findall(r"<path [^>]*>", svg)
        if "segment: chr" in p and ("state: deep deletion" in p or "state: amplification" in p)
    ]
    fills = {re.findall(r"segment: (chr\d+)", p)[0]: p for p in squares if "#555555" not in p}
    assert 'fill="#0072b2"' in fills["chr9"] and 'fill="#cc79a7"' in fills["chr11"]
    assert C.SHORT_SEGMENT_NOTE in spec["title"]["subtitle"]
    plain = _spec(copy_number_chart(figure_input(tmp_path / "n", _male(1.0)), DEFAULT))
    assert C.SHORT_SEGMENT_NOTE not in plain["title"]["subtitle"]
