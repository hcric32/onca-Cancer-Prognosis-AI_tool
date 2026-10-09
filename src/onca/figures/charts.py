"""One Altair (Vega-Lite) chart per figure (figures spec §3). No data logic here: every table
comes from onca.figures.data, every visual constant from theme.py or the user's options."""

from __future__ import annotations

from collections.abc import Collection
from typing import Any

import altair as alt

from onca.evidence.explain import validation_word
from onca.figures import data as D
from onca.figures import theme as T
from onca.figures.options import Options
from onca.precision import display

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


ARM_OUTLINE_NOTE = "Thick outline: borderline call (within the arm borderline margin)"
ARM_MARK_NOTE = "Diamond: call changes under sensitivity checks"


def _inline(rows: list[dict[str, Any]]) -> alt.InlineData:
    """Rows embedded in the spec itself, never a URL (the figures are local data)."""
    return alt.InlineData(values=rows)


def _f(opts: Options, key: str) -> float:
    v = opts[key]
    assert isinstance(v, (int, float))
    return float(v)


def class_scale(opts: Options, classes: Collection[str] | None = None) -> alt.Scale:
    """Colour scale over the copy-number classes (or just the given ones, same colours)."""
    chosen = [c for c in CLASSES if classes is None or c in classes]
    colours = [
        T.NOT_CALLED_COLOUR if c == "not_assessed" else str(opts[f"fig.colours.{c}"])
        for c in chosen
    ]
    return alt.Scale(domain=chosen, range=colours)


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
        fontSize=_f(opts, "fig.font_size") + T.TITLE_FONT_EXTRA,
    )


def gap_chart(gap: D.Gap, opts: Options) -> alt.Chart:
    chart: alt.Chart = (
        alt.Chart(_inline([{"message": gap.message}]))
        .mark_text(align="left", fontSize=_f(opts, "fig.font_size"), font=T.FONT)
        .encode(text="message:N")
        .properties(width=_f(opts, "fig.width"), height=T.GAP_HEIGHT)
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
        .mark_text(
            baseline="top",
            dy=T.CHROMOSOME_LABEL_DY,
            fontSize=_f(opts, "fig.font_size") - T.SMALL_FONT_LESS,
            font=T.FONT,
        )
        .encode(
            x=alt.X("mid:Q", scale=alt.Scale(domain=[0, total], nice=False), axis=None),
            y=alt.datum(y_top),
            text="label:N",
        )
    )
    return bands, labels, total


def _reference_layer(
    inp: D.FigureInput, opts: Options, xscale: alt.Scale, scale: alt.Scale, label_x: float = 0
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
        dx=T.REFERENCE_TEXT_DX,
        dy=T.REFERENCE_TEXT_DY,
        fontSize=_f(opts, "fig.font_size") - T.SMALL_FONT_LESS,
        color=T.REFERENCE_COLOUR,
        font=T.FONT,
    ).encode(
        x=alt.X(datum=label_x, type="quantitative", scale=xscale, axis=None),
        y=alt.Y("value:Q", scale=scale),
        text="label:N",
    )
    return [rule, text]


def _label_expr(codes: list[str], words: list[str]) -> str:
    """Vega expression that shows plain words in place of the raw codes in a legend."""
    pairs = " : ".join(f"datum.label == '{c}' ? '{w}'" for c, w in zip(codes, words, strict=True))
    return f"{pairs} : datum.label"


def _dropped_lines(inp: D.FigureInput, opts: Options) -> list[str]:
    """Reference lines above the plotted range are not drawn, so say so."""
    if not opts["fig.show_reference_lines"]:
        return []
    cap = _f(opts, "fig.cn_cap")
    return [
        f"{r['label']} is above the plotted range (cap {display('copy_number', cap)})"
        for r in D.reference_lines(inp)
        if r["value"] > cap
    ]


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
            legend=alt.Legend(
                labelExpr=_label_expr(CLASSES, CLASS_WORDS), description=D.COLOUR_RULE
            ),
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
        .mark_text(
            dy=T.CAPPED_TEXT_DY, fontSize=_f(opts, "fig.font_size") - T.SMALL_FONT_LESS, font=T.FONT
        )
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
        [h["ploidy"], h["wgd"], h["fga"], *_dropped_lines(inp, opts), D.COLOUR_RULE],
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
        .mark_rect(opacity=T.LOH_OPACITY, color=str(opts["fig.colours.loh"]))
        .encode(
            x=alt.X("x:Q", scale=xscale, axis=None),
            x2="x2:Q",
            y=alt.datum(0),
            y2=alt.datum(cap),
        )
    )
    tip = [
        alt.Tooltip("where:N", title="segment"),
        alt.Tooltip("major_text:N", title="major copies"),
        alt.Tooltip("minor_text:N", title="minor copies"),
    ]
    layers = [loh]
    for field, colour_key, flag, text in (
        ("shown_major", "gain", "capped_major", "major_text"),
        ("shown_minor", "loss", "capped_minor", "minor_text"),
    ):
        colour = str(opts[f"fig.colours.{colour_key}"])
        y = alt.Y(f"{field}:Q", scale=yscale, title="Major / minor")
        x = alt.X("x:Q", scale=xscale, axis=None)
        layers.append(
            base.mark_rule(strokeWidth=T.SEGMENT_WIDTH, color=colour).encode(
                x=x, x2="x2:Q", y=y, tooltip=tip
            )
        )
        capped = base.transform_filter(f"datum.{flag}")
        layers.append(
            capped.mark_point(shape=T.CAPPED_MARKER, filled=True, color=T.REFERENCE_COLOUR).encode(
                x=x, y=alt.Y(f"{field}:Q", scale=yscale, title="Major / minor"), tooltip=tip
            )
        )
        layers.append(
            capped.mark_text(
                dy=T.CAPPED_TEXT_DY,
                fontSize=_f(opts, "fig.font_size") - T.SMALL_FONT_LESS,
                font=T.FONT,
            ).encode(
                x=x, y=alt.Y(f"{field}:Q", scale=yscale, title="Major / minor"), text=f"{text}:N"
            )
        )
    track: alt.LayerChart | alt.FacetChart = alt.layer(*layers).properties(
        width=width, height=height
    )
    return track


def arm_map_chart(inp: D.FigureInput, opts: Options) -> Chart:
    h = D.header_facts(inp)
    title = title_block(
        inp,
        opts,
        "Chromosome-arm calls",
        [h["aneuploidy_score"], ARM_OUTLINE_NOTE, ARM_MARK_NOTE],
    )
    rows = D.arm_rows(inp)
    if isinstance(rows, D.Gap):
        return gap_chart(rows, opts).properties(title=title)
    chroms = opts["fig.chromosomes"]
    assert isinstance(chroms, tuple)
    rows = [r for r in rows if r["chromosome"] in chroms]
    order = [c for c in chroms if any(r["chromosome"] == c for r in rows)]
    size = T.ARM_TILE_SIZE
    calls = ["gain", "loss", "neutral", "not_called"]
    call_words = [D.STATE_WORDS[c] for c in calls]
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
    tiles = base.mark_rect(stroke=T.ARM_TILE_STROKE).encode(
        color=alt.Color(
            "call:N",
            scale=alt.Scale(domain=calls, range=colours),
            title="Call",
            legend=alt.Legend(labelExpr=_label_expr(calls, call_words)),
        ),
        strokeWidth=alt.condition(
            "datum.borderline",
            alt.value(T.BORDERLINE_STROKE_WIDTH),
            alt.value(T.PLAIN_STROKE_WIDTH),
        ),
        tooltip=["tooltip:N"],
    )
    text = base.mark_text(
        fontSize=_f(opts, "fig.font_size") - T.ARM_TEXT_FONT_LESS, font=T.FONT
    ).encode(text="pct_text:N")
    marks = (
        base.transform_filter("datum.changes")
        .mark_point(
            shape=T.CHANGES_MARKER_SHAPE,
            filled=True,
            size=T.CHANGES_MARKER_SIZE,
            yOffset=T.CHANGES_MARKER_YOFFSET,
            color=T.CHANGES_MARKER_COLOUR,
        )
        .encode(tooltip=["tooltip:N"])
    )
    return alt.layer(tiles, text, marks).properties(
        width=size * len(order), height=size * 2, title=title
    )


NO_REGIONS = "No amplified or deep-deleted regions were called"
NOT_VALIDATED_FALLBACK = "gene calls and regions are not validated"
_ROW_ORDER = ["amplification", "gain", "loss", "deep_deletion"]


def _regions_validation(inp: D.FigureInput) -> str:
    """Validation wording for figure 3, taken from the region and gene findings."""
    parts: list[str] = []
    for prefix, label in (("region:", "Region calls"), ("gene:", "gene calls")):
        words = sorted({validation_word(f) for f in inp.bundle.findings if f.id.startswith(prefix)})
        if words:
            parts.append(f"{label}: {', '.join(words)}")
    return "; ".join(parts) or NOT_VALIDATED_FALLBACK


def regions_chart(inp: D.FigureInput, opts: Options) -> Chart:
    title = title_block(inp, opts, "Amplified and deleted regions", [_regions_validation(inp)])
    regions = D.region_rows(inp, opts)
    genes = D.gene_rows(inp, opts)
    for part in (regions, genes):
        if isinstance(part, D.Gap):
            return gap_chart(part, opts).properties(title=title)
    assert not isinstance(regions, D.Gap) and not isinstance(genes, D.Gap)
    if not regions:
        return gap_chart(D.Gap(NO_REGIONS), opts).properties(title=title)
    width = _f(opts, "fig.width")
    height = _f(opts, "fig.height") * T.REGIONS_HEIGHT_RATIO
    present = {r["type"] for r in regions} | {g["state"] for g in genes}
    rows = [s for s in _ROW_ORDER if s in present]
    bands, labels, total = _axis_layers(inp, opts, 0)
    labels = labels.encode(y=alt.value(0))  # chromosome names along the top edge of the plot
    xscale = alt.Scale(domain=[0, total], nice=False)
    y = alt.Y(
        "type:N",
        sort=rows,
        title=None,
        axis=alt.Axis(labelExpr=_label_expr(rows, [D.STATE_WORDS[s] for s in rows])),
    )
    zoom = alt.selection_interval(bind="scales", encodings=["x"], name="zoom_x3")
    blocks = (
        alt.Chart(_inline(regions))
        .mark_rect()
        .encode(
            x=alt.X("x:Q", scale=xscale, axis=None),
            x2="x2:Q",
            y=y,
            color=alt.Color("type:N", scale=class_scale(opts), legend=None),
            tooltip=[
                alt.Tooltip("title:N", title="region"),
                alt.Tooltip("region_id:N", title="id"),
                alt.Tooltip("genes:N", title="genes"),
            ],
        )
    )
    gbase = alt.Chart(_inline([g | {"type": g["state"]} for g in genes]))
    ticks = gbase.mark_tick(color=T.GENE_TICK_COLOUR).encode(
        x=alt.X("x:Q", scale=xscale, axis=None), y=y, tooltip=["tooltip:N"]
    )
    names = (
        gbase.transform_filter("datum.label")
        .mark_text(
            dy=T.GENE_NAME_DY,
            fontSize=_f(opts, "fig.font_size") - T.GENE_NAME_FONT_LESS,
            font=T.FONT,
        )
        .encode(x=alt.X("x:Q", scale=xscale, axis=None), y=y, text="symbol:N")
    )
    labelled = {g["region_id"] for g in genes if g["label"]}
    crowded = 0
    marks = []
    for r in regions:  # a region with no labelled gene is always named; the rest are thinned
        show = r["region_id"] not in labelled
        if not show and crowded < T.REGION_LABEL_LIMIT:
            show, crowded = True, crowded + 1
        marks.append(r | {"show_label": show, "mid": (r["x"] + r["x2"]) / 2})
    mbase = alt.Chart(_inline(marks))
    mx = alt.X("mid:Q", scale=xscale, axis=None)
    region_marks = mbase.mark_tick(thickness=T.REGION_MIN_MARK).encode(
        x=mx,
        y=y,
        color=alt.Color("type:N", scale=class_scale(opts), legend=None),
        tooltip=[
            alt.Tooltip("title:N", title="region"),
            alt.Tooltip("region_id:N", title="id"),
            alt.Tooltip("genes:N", title="genes"),
        ],
    )
    region_names = (
        mbase.transform_filter("datum.show_label")
        .mark_text(
            dy=T.REGION_LABEL_DY,
            fontSize=_f(opts, "fig.font_size") - T.GENE_NAME_FONT_LESS,
            font=T.FONT,
        )
        .encode(x=mx, y=y, text="region_id:N")
    )
    chart: alt.LayerChart = (
        alt.layer(bands, blocks, region_marks, ticks, names, region_names, labels)
        .resolve_scale(color="independent")
        .properties(width=width, height=height, title=title)
        .add_params(zoom)
    )
    return chart


def zoom_chart(inp: D.FigureInput, window: D.Window, opts: Options) -> Chart:
    rows = D.zoom_rows(inp, window, opts)
    cap = _f(opts, "fig.cn_cap")
    width, height = _f(opts, "fig.width"), _f(opts, "fig.height")
    span = (
        f"chr{window.chromosome}:{display('coordinate', window.start)}"
        f"-{display('coordinate', window.end)}"
    )
    title = title_block(inp, opts, window.title, [span, D.COLOUR_RULE])
    xscale = alt.Scale(domain=[window.start, window.end], nice=False)
    yscale = alt.Scale(domain=[0, cap], nice=False)
    x = alt.X(
        "x:Q",
        scale=xscale,
        title=f"Position on chr{window.chromosome} (bp)",
        axis=alt.Axis(format=",d"),
    )
    layers: list[alt.Chart] = []
    if rows["regions"]:
        layers.append(
            alt.Chart(_inline(rows["regions"]))
            .mark_rect(opacity=T.REGION_SHADE_OPACITY)
            .encode(
                x=x,
                x2="x2:Q",
                color=alt.Color("type:N", scale=class_scale(opts), legend=None),
                tooltip=["region_id:N"],
            )
        )
    seg_base = alt.Chart(_inline(rows["segments"]))
    present = {str(s["cls"]) for s in rows["segments"]}
    layers.append(
        seg_base.mark_rule(strokeWidth=T.SEGMENT_WIDTH).encode(
            x=x,
            x2="x2:Q",
            y=alt.Y("shown_cn:Q", scale=yscale, title="Total copy number"),
            color=alt.Color(
                "cls:N",
                scale=class_scale(opts, present),
                title="State",
                legend=alt.Legend(
                    labelExpr=_label_expr(
                        [c for c in CLASSES if c in present],
                        [w for c, w in zip(CLASSES, CLASS_WORDS, strict=True) if c in present],
                    ),
                    description=D.COLOUR_RULE,
                ),
            ),
            tooltip=["where:N", "cn_text:N", "segment_id:N"],
        )
    )
    layers.append(
        seg_base.transform_filter("datum.capped")
        .mark_text(
            dy=T.CAPPED_TEXT_DY, fontSize=_f(opts, "fig.font_size") - T.SMALL_FONT_LESS, font=T.FONT
        )
        .encode(x=x, y=alt.Y("shown_cn:Q", scale=yscale), text="cn_text:N")
    )
    layers.append(
        seg_base.transform_filter("datum.capped")
        .mark_point(shape=T.CAPPED_MARKER, filled=True, color=T.REFERENCE_COLOUR)
        .encode(x=x, y=alt.Y("shown_cn:Q", scale=yscale), tooltip=["cn_text:N"])
    )
    layers += _reference_layer(inp, opts, xscale, yscale, window.start)
    if rows["genes"]:
        gbase = alt.Chart(_inline(rows["genes"]))
        tick_y = alt.Y(datum=cap * T.ZOOM_GENE_TICK_FRACTION, type="quantitative", scale=yscale)
        label_y = alt.Y(datum=cap * T.ZOOM_GENE_LABEL_FRACTION, type="quantitative", scale=yscale)
        layers.append(
            gbase.mark_tick(color=T.GENE_TICK_COLOUR).encode(x=x, y=tick_y, tooltip=["tooltip:N"])
        )
        layers.append(
            gbase.mark_text(
                angle=T.ZOOM_GENE_LABEL_ANGLE,
                align="left",
                dx=T.ZOOM_GENE_LABEL_DX,
                fontSize=_f(opts, "fig.font_size") - T.SMALL_FONT_LESS,
                font=T.FONT,
            ).encode(x=x, y=label_y, text="label:N")
        )
    chart: alt.LayerChart = (
        alt.layer(*layers)
        .resolve_scale(color="independent")
        .properties(width=width, height=height, title=title)
    )
    return chart
