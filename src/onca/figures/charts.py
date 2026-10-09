"""One Altair (Vega-Lite) chart per figure (figures spec §3). No data logic here: every table
comes from onca.figures.data, every visual constant from theme.py or the user's options."""

from __future__ import annotations

from typing import Any

import altair as alt

from onca.figures import data as D
from onca.figures import theme as T
from onca.figures.options import Options

Chart = alt.TopLevelMixin
CLASSES = ["amplification", "gain", "neutral", "loss", "deep_deletion", "not_assessed"]
CLASS_WORDS = [
    "amplification",
    "gain",
    "neutral",
    "loss",
    "deep deletion",
    "not assessed (X, sex unknown)",
]


def _inline(rows: list[dict[str, Any]]) -> alt.InlineData:
    """Rows embedded in the spec itself, never a URL (the figures are local data)."""
    return alt.InlineData(values=rows)


def _f(opts: Options, key: str) -> float:
    v = opts[key]
    assert isinstance(v, (int, float))
    return float(v)


def class_scale(opts: Options) -> alt.Scale:
    colours = [
        T.NOT_CALLED_COLOUR if c == "not_assessed" else str(opts[f"fig.colours.{c}"])
        for c in CLASSES
    ]
    return alt.Scale(domain=CLASSES, range=colours)


def title_block(
    inp: D.FigureInput, opts: Options, default: str, extra: list[str]
) -> alt.TitleParams:
    h = D.header_facts(inp)
    text = str(opts["fig.title"]) or f"{default} - {h['sample']}"
    sub = [*extra, f"{h['build']}, Onca {h['onca_version']}"]
    if h["custom"]:
        sub.append(h["custom"])
    return alt.TitleParams(
        text=text,
        subtitle=sub,
        anchor="start",
        font=T.FONT,
        fontSize=_f(opts, "fig.font_size") + 3,
    )


def gap_chart(gap: D.Gap, opts: Options) -> alt.Chart:
    chart: alt.Chart = (
        alt.Chart(_inline([{"message": gap.message}]))
        .mark_text(align="left", fontSize=_f(opts, "fig.font_size"), font=T.FONT)
        .encode(text="message:N")
        .properties(width=_f(opts, "fig.width"), height=40)
    )
    return chart


def _axis_layers(
    inp: D.FigureInput, opts: Options, y_top: float
) -> tuple[alt.Chart, alt.Chart, float]:
    chroms = opts["fig.chromosomes"]
    assert isinstance(chroms, tuple)
    axis = D.genome_axis(inp.results.build, chroms)
    total = float(axis[-1].offset + axis[-1].length) if axis else 1.0
    rows = [
        {
            "x": a.offset,
            "x2": a.offset + a.length,
            "mid": a.offset + a.length / 2,
            "band": a.band,
            "label": f"chr{a.chromosome}",
        }
        for a in axis
    ]
    x = alt.X("x:Q", scale=alt.Scale(domain=[0, total], nice=False), axis=None)
    bands = (
        alt.Chart(_inline(rows))
        .mark_rect()
        .encode(
            x=x,
            x2="x2:Q",
            color=alt.Color(
                "band:N",
                scale=alt.Scale(domain=[0, 1], range=list(T.BAND_COLOURS)),
                legend=None,
            ),
        )
    )
    labels = (
        alt.Chart(_inline(rows))
        .mark_text(baseline="top", dy=2, fontSize=_f(opts, "fig.font_size") - 2, font=T.FONT)
        .encode(
            x=alt.X("mid:Q", scale=alt.Scale(domain=[0, total], nice=False), axis=None),
            y=alt.datum(y_top),
            text="label:N",
        )
    )
    return bands, labels, total


def _reference_layer(
    inp: D.FigureInput, opts: Options, xscale: alt.Scale, scale: alt.Scale
) -> list[alt.Chart]:
    if not opts["fig.show_reference_lines"]:
        return []
    cap = _f(opts, "fig.cn_cap")
    lines = [r for r in D.reference_lines(inp) if r["value"] <= cap]
    base = alt.Chart(_inline(lines))
    rule = base.mark_rule(strokeDash=T.REFERENCE_DASH, color=T.REFERENCE_COLOUR).encode(
        y=alt.Y("value:Q", scale=scale), tooltip=["label:N"]
    )
    text = base.mark_text(
        align="left",
        dx=4,
        dy=-4,
        fontSize=_f(opts, "fig.font_size") - 2,
        color=T.REFERENCE_COLOUR,
        font=T.FONT,
    ).encode(
        x=alt.X(datum=0, type="quantitative", scale=xscale, axis=None),
        y=alt.Y("value:Q", scale=scale),
        text="label:N",
    )
    return [rule, text]


def _legend_expr() -> str:
    pairs = " : ".join(
        f"datum.label == '{c}' ? '{w}'" for c, w in zip(CLASSES, CLASS_WORDS, strict=True)
    )
    return f"{pairs} : datum.label"


def copy_number_chart(inp: D.FigureInput, opts: Options) -> Chart:
    cap = _f(opts, "fig.cn_cap")
    width, height = _f(opts, "fig.width"), _f(opts, "fig.height")
    segs = D.segment_rows(inp, opts)
    bands, labels, total = _axis_layers(inp, opts, cap)
    xscale = alt.Scale(domain=[0, total], nice=False)
    yscale = alt.Scale(domain=[0, cap], nice=False)
    zoom = alt.selection_interval(bind="scales", encodings=["x"], name="zoom_x")
    tip = [
        alt.Tooltip("where:N", title="segment"),
        alt.Tooltip("cn_text:N", title="copy number"),
        alt.Tooltip("cls:N", title="state"),
        alt.Tooltip("segment_id:N", title="id"),
    ]
    seg_base = alt.Chart(_inline(segs))
    seg = seg_base.mark_rule(strokeWidth=T.SEGMENT_WIDTH).encode(
        x=alt.X("x:Q", scale=xscale, axis=None),
        x2="x2:Q",
        y=alt.Y("shown_cn:Q", scale=yscale, title="Total copy number"),
        color=alt.Color(
            "cls:N",
            scale=class_scale(opts),
            title="State",
            legend=alt.Legend(labelExpr=_legend_expr(), description=D.COLOUR_RULE),
        ),
        tooltip=tip,
    )
    capped = (
        seg_base.transform_filter("datum.capped")
        .mark_point(shape=T.CAPPED_MARKER, filled=True, color=T.REFERENCE_COLOUR)
        .encode(
            x=alt.X("x:Q", scale=xscale, axis=None),
            y=alt.Y("shown_cn:Q", scale=yscale),
            tooltip=tip,
        )
    )
    capped_text = (
        seg_base.transform_filter("datum.capped")
        .mark_text(dy=-10, fontSize=_f(opts, "fig.font_size") - 2, font=T.FONT)
        .encode(
            x=alt.X("x:Q", scale=xscale, axis=None),
            y=alt.Y("shown_cn:Q", scale=yscale),
            text="cn_text:N",
        )
    )
    main = (
        alt.layer(
            bands, seg, capped, capped_text, *_reference_layer(inp, opts, xscale, yscale), labels
        )
        .resolve_scale(color="independent")
        .properties(width=width, height=height)
        .add_params(zoom)
    )
    h = D.header_facts(inp)
    title = title_block(
        inp,
        opts,
        "Genome-wide copy number",
        [h["ploidy"], h["wgd"], h["fga"], D.COLOUR_RULE],
    )
    titled_main: alt.LayerChart = main.properties(title=title)
    if not opts["fig.show_allele_track"]:
        return titled_main
    stacked: alt.VConcatChart = (
        alt.vconcat(main, _allele_track(inp, opts, segs, xscale))
        .resolve_scale(x="shared")
        .properties(title=title)
    )
    return stacked


def _allele_track(
    inp: D.FigureInput, opts: Options, segs: list[dict[str, Any]], xscale: alt.Scale
) -> alt.Chart | alt.LayerChart | alt.FacetChart:
    width = _f(opts, "fig.width")
    height = _f(opts, "fig.height") * T.ALLELE_TRACK_RATIO
    if not D.has_allele_data(inp):
        return gap_chart(D.Gap("Allele-specific copy number not available"), opts)
    cap = _f(opts, "fig.cn_cap")
    yscale = alt.Scale(domain=[0, cap], nice=False)
    base = alt.Chart(_inline(segs))
    loh = (
        base.transform_filter("datum.loh")
        .mark_rect(opacity=0.25, color=str(opts["fig.colours.loh"]))
        .encode(
            x=alt.X("x:Q", scale=xscale, axis=None),
            x2="x2:Q",
            y=alt.datum(0),
            y2=alt.datum(cap),
        )
    )
    major = base.mark_rule(strokeWidth=T.SEGMENT_WIDTH, color=str(opts["fig.colours.gain"])).encode(
        x=alt.X("x:Q", scale=xscale, axis=None),
        x2="x2:Q",
        y=alt.Y("shown_major:Q", scale=yscale, title="Major / minor"),
    )
    minor = base.mark_rule(strokeWidth=T.SEGMENT_WIDTH, color=str(opts["fig.colours.loss"])).encode(
        x=alt.X("x:Q", scale=xscale, axis=None),
        x2="x2:Q",
        y=alt.Y("shown_minor:Q", scale=yscale),
    )
    track: alt.LayerChart | alt.FacetChart = alt.layer(loh, major, minor).properties(
        width=width, height=height
    )
    return track


def arm_map_chart(inp: D.FigureInput, opts: Options) -> Chart:
    h = D.header_facts(inp)
    title = title_block(inp, opts, "Chromosome-arm calls", [h["aneuploidy_score"]])
    rows = D.arm_rows(inp)
    if isinstance(rows, D.Gap):
        return gap_chart(rows, opts).properties(title=title)
    chroms = opts["fig.chromosomes"]
    assert isinstance(chroms, tuple)
    rows = [r for r in rows if r["chromosome"] in chroms]
    order = [c for c in chroms if any(r["chromosome"] == c for r in rows)]
    size = T.ARM_TILE_SIZE
    calls = ["gain", "loss", "neutral", "not_called"]
    colours = [
        str(opts["fig.colours.gain"]),
        str(opts["fig.colours.loss"]),
        str(opts["fig.colours.neutral"]),
        T.NOT_CALLED_COLOUR,
    ]
    base = alt.Chart(_inline(rows)).encode(
        x=alt.X("chromosome:O", sort=order, title="Chromosome"),
        y=alt.Y("side:O", sort=["p", "q"], title="Arm"),
    )
    tiles = base.mark_rect(stroke="black").encode(
        color=alt.Color("call:N", scale=alt.Scale(domain=calls, range=colours), title="Call"),
        strokeWidth=alt.condition("datum.borderline", alt.value(2.5), alt.value(0)),
        tooltip=["tooltip:N"],
    )
    text = base.mark_text(fontSize=_f(opts, "fig.font_size") - 3, font=T.FONT).encode(
        text="pct_text:N"
    )
    marks = (
        base.transform_filter("datum.changes")
        .mark_point(shape="diamond", filled=True, size=20, yOffset=-size / 3, color="black")
        .encode(tooltip=["tooltip:N"])
    )
    return alt.layer(tiles, text, marks).properties(
        width=size * len(order), height=size * 2, title=title
    )
