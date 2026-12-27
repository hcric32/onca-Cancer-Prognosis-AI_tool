import json
from pathlib import Path

import vl_convert as vlc

from onca.figures.compare_charts import (
    DIFFERENCE_NOTE,
    DIFFERENCE_TITLE,
    NO_REGIONS_EITHER,
    REGION_STYLE_NOTE,
    REGION_STYLES,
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
    assert sorted(s) == ["fig1", "fig2", "fig3", "fig4", "fig5", "fig6"]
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
    assert "visual aid, not a finding; no check covers it" in DIFFERENCE_TITLE
    assert "each relative to its own baseline" in text_of(s["fig4"])
    assert "little or no difference" in DIFFERENCE_NOTE and "shows no difference" not in (
        DIFFERENCE_NOTE
    )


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


def datasets(spec: dict) -> list[list[dict]]:  # type: ignore[type-arg]
    """Every inline dataset of a spec (Altair hoists them into the top-level datasets)."""
    return [v for v in spec.get("datasets", {}).values() if isinstance(v, list)]


def with_key(spec: dict, key: str) -> list[list[dict]]:  # type: ignore[type-arg]
    return [d for d in datasets(spec) if d and key in d[0]]


def layers_of(spec: dict) -> list[dict]:  # type: ignore[type-arg]
    out: list[dict] = []  # type: ignore[type-arg]

    def walk(node: object) -> None:
        if isinstance(node, dict):
            if "mark" in node:
                out.append(node)
            for v in node.values():
                walk(v)
        elif isinstance(node, list):
            for v in node:
                walk(v)

    walk(spec)
    return out


def test_regions_have_a_minimum_visible_width_and_verdict_styling(tmp_path: Path) -> None:
    spec = specs(tmp_path, {"p": None, "m": no_amp()})["fig3"]
    (rows,) = with_key(spec, "verdict")[:1]
    least = 3_100_000_000 * 8.0 / 1200.0  # genome length x min pixels / width, roughly
    assert rows and all(r["x2"] - r["x"] >= least * 0.9 for r in rows)
    text = text_of(spec)
    assert "datum.style == 'neutral'" in text
    marks = [lay for lay in layers_of(spec) if lay["encoding"].get("strokeDash")]
    (enc,) = [lay["encoding"] for lay in marks]
    for channel in ("strokeDash", "strokeWidth", "fillOpacity"):
        assert enc[channel]["field"] == "style"
        assert enc[channel]["scale"]["domain"] == REGION_STYLES
    dash = dict(zip(REGION_STYLES, enc["strokeDash"]["scale"]["range"], strict=True))
    width = dict(zip(REGION_STYLES, enc["strokeWidth"]["scale"]["range"], strict=True))
    # partial, mixed and not-assessed regions never share a look
    assert dash["partial"] != dash["mixed"] and width["neutral"] == width["shared"] == 0.0
    assert {r["label"] for r in rows} == {"p", "m"}  # one mark per tumour, none dropped
    assert {r["style"] for r in rows} <= set(REGION_STYLES)
    assert "dotted outline: the verdict differs between pairs" in REGION_STYLE_NOTE
    assert "grey, no outline: not assessed or not comparable" in REGION_STYLE_NOTE
    names = [lay for lay in layers_of(spec) if lay["mark"]["type"] == "text"]
    assert any(lay["encoding"].get("text", {}).get("field") == "region_id" for lay in names)


def test_three_tumour_regions_figure_renders_the_differs_style(tmp_path: Path) -> None:
    spec = specs(tmp_path, {"p": None, "m": None, "n": no_amp()})["fig3"]
    (rows,) = with_key(spec, "style")[:1]
    assert "mixed" in {r["style"] for r in rows}
    vlc.vegalite_to_svg(spec)


def test_regions_figure_names_a_tumour_not_assessed(tmp_path: Path) -> None:
    from dataclasses import replace

    from onca.figures.compare_charts import regions_comparison_chart

    path = written(tmp_path, {"p": None, "m": None}, "p")
    t = comparison_tables(load_comparison_input(path, OPTS), OPTS)
    empty = replace(t, regions=[], genes=[], regions_unassessed={"m": "it broke"})
    text = text_of(regions_comparison_chart(empty, OPTS).to_dict())
    assert "Regions not assessed in m: it broke" in text
    assert "no amplified or deep-deleted regions were called in p" in text
    assert NO_REGIONS_EITHER not in text
    drawn = text_of(
        regions_comparison_chart(replace(t, regions_unassessed={"m": "x"}), OPTS).to_dict()
    )
    assert "Regions not assessed in m: x" in drawn  # stated even when regions are drawn


def test_regions_and_difference_draw_chromosome_labels_and_one_row_axis(tmp_path: Path) -> None:
    s = specs(tmp_path, {"p": None, "m": no_amp()})
    for key in ("fig3", "fig4"):
        assert any(d[0].get("label") == "chr1" for d in with_key(s[key], "label"))
    assert '"y": "independent"' not in json.dumps(s["fig3"])


def test_gene_names_are_thinned_per_chromosome(tmp_path: Path) -> None:
    opts = resolve_options({}, {"fig.max_gene_labels": 1})
    path = written(tmp_path, {"p": None, "m": no_amp()}, "p")
    t = comparison_tables(load_comparison_input(path, opts), opts)
    shown = [g for g in t.genes if g["show_name"]]
    per = {(g["label"], g["chromosome"]) for g in shown}
    assert len(shown) == len(per) and len(shown) <= len(t.genes)
    assert any(not g["show_name"] for g in t.genes) or len(t.genes) == len(shown)


def test_difference_beyond_the_cap_shows_its_true_value(tmp_path: Path) -> None:
    opts = resolve_options({}, {"fig.cn_cap": 4.0})
    path = written(tmp_path, {"p": None, "m": no_amp()}, "p")
    t = comparison_tables(load_comparison_input(path, opts), opts)
    spec = build_comparison_charts(t, opts)["fig4"].to_dict()
    capped = [r for rows in t.difference.values() for r in rows if r["capped"]]
    assert capped and all(abs(r["shown"]) == 4.0 and abs(r["difference"]) > 4.0 for r in capped)
    text = text_of(spec)
    assert "datum.capped && datum.difference < 0" in text and "diff_text" in text
    assert all(r["diff_text"] == f"{r['difference']:+g}" for r in capped)
    vlc.vegalite_to_svg(spec)


def test_short_differences_get_a_minimum_mark(tmp_path: Path) -> None:
    spec = specs(tmp_path, {"p": None, "m": no_amp()})["fig4"]
    total = max(r["x2"] for d in with_key(spec, "band") for r in d)
    least = total * 8.0 / 1200.0
    spans = [[r["x2"] - r["x"] for r in d] for d in with_key(spec, "sign")]
    # the chr11 interval is 1.5 Mb, far under 8 pixels; one dataset (the drawn line) widens it
    assert any(s and min(s) < least for s in spans)
    assert any(s and min(s) >= least * 0.999 for s in spans)


def test_state_legend_is_shown_once_in_the_stacked_figure(tmp_path: Path) -> None:
    rows = specs(tmp_path, {"p": None, "m": no_amp()})["fig1"]["vconcat"]

    def class_legends(row: dict) -> list[object]:  # type: ignore[type-arg]
        """The legend of each layer coloured by state: the segments, then the square marks."""
        colours = [x.get("encoding", {}).get("color", {}) for x in layers_of(row)]
        return [c.get("legend", "absent") for c in colours if c.get("field") == "cls"]

    segments, squares = class_legends(rows[0])
    assert segments not in (None, "absent") and squares is None
    assert class_legends(rows[1]) == [None, None]


def test_a_differing_arm_gets_its_dot(tmp_path: Path) -> None:
    from onca.annotation import arms
    from onca.genome import GenomeBuild, chromosome_length
    from tests.compare.helpers import base_specs

    p17 = next(a for a in arms(GenomeBuild.GRCH38) if a.name == "17p")
    n = chromosome_length(GenomeBuild.GRCH38, "17")
    loss = [s for s in base_specs() if s[0] != "17"] + [
        ("17", 1, p17.end, 1.0, 1.0, 0.0),
        ("17", p17.end + 1, n, 2.0, 1.0, 1.0),
    ]
    spec = specs(tmp_path, {"p": None, "m": loss})["fig2"]
    (rows,) = with_key(spec, "differs")[:1]
    assert any(r["differs"] and r["arm"] == "17p" for r in rows)
    assert "datum.differs" in text_of(spec)
    vlc.vegalite_to_svg(spec)


def test_exported_region_figure_is_true_for_three_tumours(tmp_path: Path) -> None:
    """CMP-3: m and n share the amplification p lacks; the note is printed on the figure, so it
    may not say that either has it alone. CMP-6: the calls' status is on the figure too."""
    text = text_of(specs(tmp_path, {"p": no_amp(), "m": None, "n": None})["fig3"])
    assert "only in that tumour" not in text
    assert "solid outline: not in any tumour it was compared with" in text
    assert "Each tumour is compared with the baseline p only" in text
    assert (
        "Region calls: calculated correctly: not recorded; independent evidence: disagrees" in text
    )
    pair = text_of(specs(tmp_path / "two", {"p": no_amp(), "m": None})["fig3"])
    assert "Each tumour is compared with the baseline" not in pair


def test_a_gene_is_named_only_where_it_is_altered(tmp_path: Path) -> None:
    """CMP-10: CCND1 is amplified in p and neutral in m."""
    spec = specs(tmp_path, {"p": None, "m": no_amp()})["fig3"]
    genes = {r["label"]: r for r in with_key(spec, "symbol")[0] if r["symbol"] == "CCND1"}
    assert (genes["p"]["show_name"], genes["p"]["altered"]) == (True, True)
    assert (genes["m"]["show_name"], genes["m"]["altered"]) == (False, False)
    (tick,) = [lay for lay in layers_of(spec) if lay["mark"]["type"] == "tick"]
    assert tick["encoding"]["opacity"]["condition"]["test"] == "datum.altered"
    assert "faint where it is not" in text_of(spec)


def test_comparison_gain_and_loss_colours_are_not_swapped(tmp_path: Path) -> None:
    """The colours are written out here, so swapping them anywhere in the code fails."""
    import re

    from onca.genome import GenomeBuild, chromosome_length
    from tests.compare.helpers import base_specs

    gain, loss = "#d55e00", "#56b4e9"
    changed = [s for s in base_specs() if s[0] not in ("2", "3")] + [
        (c, 1, chromosome_length(GenomeBuild.GRCH38, c), cn, cn - 1.0, 1.0)
        for c, cn in (("2", 3.0), ("3", 1.0))
    ]
    s = specs(tmp_path, {"p": None, "m": changed})
    (tiles,) = [
        x
        for x in layers_of(s["fig2"])
        if x.get("encoding", {}).get("color", {}).get("field") == "call"
    ]
    scale = tiles["encoding"]["color"]["scale"]
    named = dict(zip(scale["domain"], scale["range"], strict=True))
    assert (named["gain"], named["loss"]) == (gain, loss)
    lines = re.findall(r"<line [^>]*>", vlc.vegalite_to_svg(s["fig4"]))
    for words, colour in (("m is 1 copies higher", gain), ("m is 1 copies lower", loss)):
        drawn = {m for x in lines if words in x for m in re.findall(r'stroke="(#[0-9a-f]{6})"', x)}
        assert drawn == {colour}


def test_comparison_does_not_deny_regions_or_arms_it_leaves_out(tmp_path: Path) -> None:
    from onca.figures.charts import NO_ARMS
    from onca.figures.render import _comparison_notes

    # Both tumours have a deep deletion on chr9; only p has the chr11 amplification.
    path = written(tmp_path, {"p": None, "m": no_amp()}, "p")
    for chromosomes, said in (
        ("1,2", ["p: No amplified", "2 regions called but not drawn (on chr9, chr11)"]),
        ("9", ["p: 1 region called but not drawn (on chr11)"]),
    ):
        opts = resolve_options({}, {"fig.chromosomes": chromosomes})
        t = comparison_tables(load_comparison_input(path, opts), opts)
        fig3 = text_of(build_comparison_charts(t, opts)["fig3"].to_dict())
        notes = _comparison_notes(t, opts)
        for x in said:
            assert x in fig3 and x in notes
        assert NO_REGIONS_EITHER not in fig3 and NO_REGIONS_EITHER not in notes
    opts = resolve_options({}, {"fig.chromosomes": "X"})
    t = comparison_tables(load_comparison_input(path, opts), opts)
    fig2 = text_of(build_comparison_charts(t, opts)["fig2"].to_dict())
    assert NO_ARMS in fig2 and "not available in any tumour" not in fig2
