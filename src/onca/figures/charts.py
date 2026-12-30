"""One Altair (Vega-Lite) chart per figure (figures spec §3). No data logic here: every table
comes from onca.figures.data, every visual constant from theme.py or the user's options."""

from __future__ import annotations

import textwrap
from collections.abc import Collection, Sequence
from typing import Any

import altair as alt

from onca.annotation import TAYLOR_ARMS
from onca.evolution.departures import Departures
from onca.evolution.display import (
    DIFFERS_UNAVAILABLE,
    GAIN_LOST_MARK,
    VS_DOUBLING,
    cohort_text,
    evidence_table_rows,
    evolution_notes,
    is_old_reading,
    label_validated,
    lost_gain_mark,
    next_event_rows,
    next_events_heading,
)
from onca.evolution.reading import EvolutionReading
from onca.figures import data as D
from onca.figures import theme as T
from onca.figures.options import Options
from onca.precision import display
from onca.subclonal_display import HISTOGRAM_CAPTION
from onca.type_panel_compute import TypePanel
from onca.type_panel_display import PANEL_QC_NOTE, panel_heading, panel_rows, panel_source
from onca.validation_status import feature_validated
from onca.validation_wording import short_label, supported

Chart = alt.TopLevelMixin
CLASSES = D.CLASSES
CLASS_WORDS = D.CLASS_WORDS


ARM_OUTLINE_NOTE = "Thick outline: borderline call (within the arm borderline margin)"
ARM_MARK_NOTE = "Diamond: call changes under sensitivity checks"
NO_ARMS = "No autosome arm in the chosen chromosomes"
ALLELE_KEY = (
    "Lower track: major allele (dark line) and minor allele (light dashed line); "
    "shaded: loss of heterozygosity (chromosomes X and Y not assessed)"
)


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
    t: D.FigureTables, opts: Options, default: str, extra: list[str]
) -> alt.TitleParams:
    """A custom fig.title is a prefix, so the figures stay distinguishable; the sample label
    then moves to the subtitle so every figure still names it."""
    h = t.header
    custom = str(opts["fig.title"])
    text = f"{custom}: {default}" if custom else f"{default} - {h['sample']}"
    place = f"{h['build']}, Onca {h['onca_version']}"
    sub = [*extra, f"Sample {h['sample']}, {place}" if custom else place]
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
        # Pinned to the left edge: unplaced text sits mid-width, off-screen in a narrow panel.
        .encode(text="message:N", x=alt.value(0))
        .properties(width=_f(opts, "fig.width"), height=T.GAP_HEIGHT)
    )
    return chart


def _axis_layers(
    t: D.FigureTables, opts: Options, y_top: float
) -> tuple[alt.Chart, alt.Chart, float]:
    axis = D.genome_axis(t.build, t.chromosomes)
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
    t: D.FigureTables, opts: Options, xscale: alt.Scale, scale: alt.Scale, label_x: float = 0
) -> list[alt.Chart]:
    if not opts["fig.show_reference_lines"]:
        return []
    cap = _f(opts, "fig.cn_cap")
    lines = [r for r in t.reference_lines if r["value"] <= cap]
    base = alt.Chart(_inline(lines))
    rule = base.mark_rule(strokeDash=T.REFERENCE_DASH, color=T.REFERENCE_COLOUR).encode(
        y=alt.Y("value:Q", scale=scale), tooltip=[alt.Tooltip("label:N", title="line")]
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


def _dropped_lines(t: D.FigureTables, opts: Options) -> list[str]:
    """Reference lines above the plotted range are not drawn, so say so."""
    if not opts["fig.show_reference_lines"]:
        return []
    cap = _f(opts, "fig.cn_cap")
    return [
        f"{r['label']} is above the plotted range (cap {display('copy_number', cap)})"
        for r in t.reference_lines
        if r["value"] > cap
    ]


SEGMENT_TIP = [
    alt.Tooltip("where:N", title="segment"),
    alt.Tooltip("cn_text:N", title="copy number"),
    alt.Tooltip("state_text:N", title="state"),
    alt.Tooltip("segment_id:N", title="id"),
]


def shows_allele_track(t: D.FigureTables, opts: Options) -> bool:
    return bool(opts["fig.show_allele_track"]) and t.allele_data


def _capped_top(cap: float, height: float, headroom: float, capped: bool) -> float:
    """Top of a copy-number axis: the cap, plus `headroom` pixels when a value is capped."""
    return cap * height / (height - headroom) if capped else cap


FOCAL_CLASSES = ("amplification", "deep_deletion")
SHORT_SEGMENT_NOTE = (
    "Square: an amplified or deep-deleted segment too short to see at this scale, "
    "drawn wider than it is"
)


def short_focal_segments(t: D.FigureTables, opts: Options) -> list[dict[str, Any]]:
    """Amplified and deep-deleted segments under T.SHORT_SEGMENT_WIDTH pixels at genome scale."""
    axis = D.genome_axis(t.build, t.chromosomes)
    if not axis:
        return []
    least = (axis[-1].offset + axis[-1].length) * T.SHORT_SEGMENT_WIDTH / _f(opts, "fig.width")
    return [
        s | {"mid": (s["x"] + s["x2"]) / 2}
        for s in t.segments
        if s["cls"] in FOCAL_CLASSES and s["x2"] - s["x"] < least
    ]


def cn_layer(
    t: D.FigureTables, opts: Options, *, interactive: bool = True, legend: bool = True
) -> tuple[alt.LayerChart, alt.Scale]:
    """The copy-number track of one tumour and its x scale. `interactive` adds mouse pan and
    zoom; stacked comparison rows leave it off (comparison spec §12)."""
    cap = _f(opts, "fig.cn_cap")
    width, height = _f(opts, "fig.width"), _f(opts, "fig.height")
    segs = t.segments
    # Only a zoomable track clips its marks; stacked comparison rows keep one shared scale.
    top = _capped_top(cap, height, T.CAP_HEADROOM, interactive and any(s["capped"] for s in segs))
    bands, labels, total = _axis_layers(t, opts, top)
    xscale = alt.Scale(domain=[0, total], nice=False)
    yscale = alt.Scale(domain=[0, top], nice=False)
    tip = SEGMENT_TIP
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
                labelExpr=_label_expr(CLASSES, CLASS_WORDS), description=t.colour_rule
            )
            if legend
            else None,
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
    short = (
        alt.Chart(_inline(short_focal_segments(t, opts)))
        .mark_point(shape=T.SHORT_SEGMENT_SHAPE, filled=True, size=T.SHORT_SEGMENT_SIZE, opacity=1)
        .encode(
            x=alt.X("mid:Q", scale=xscale, axis=None),
            y=alt.Y("shown_cn:Q", scale=yscale),
            color=alt.Color("cls:N", scale=class_scale(opts), legend=None),
            tooltip=tip,
        )
    )
    reference = _reference_layer(t, opts, xscale, yscale)
    main = (
        alt.layer(bands, seg, short, capped, capped_text, *reference, labels)
        .resolve_scale(color="independent")
        .properties(width=width, height=height)
    )
    if interactive:
        zoom = alt.selection_interval(bind="scales", encodings=["x"], name="zoom_x")
        main = main.add_params(zoom)
    return main, xscale


def copy_number_chart(t: D.FigureTables, opts: Options) -> Chart:
    main, xscale = cn_layer(t, opts)
    segs = t.segments
    h = t.header
    key = [ALLELE_KEY] if shows_allele_track(t, opts) else []
    if short_focal_segments(t, opts):
        key.append(SHORT_SEGMENT_NOTE)
    if t.undrawn_segments:
        key.append(t.undrawn_segments)
    title = title_block(
        t,
        opts,
        "Genome-wide copy number",
        [h["ploidy"], h["wgd"], h["fga"], *_dropped_lines(t, opts), t.colour_rule, *key],
    )
    titled_main: alt.LayerChart = main.properties(title=title)
    if not opts["fig.show_allele_track"]:
        return titled_main
    stacked: alt.VConcatChart = (
        alt.vconcat(main, _allele_track(t, opts, segs, xscale))
        .resolve_scale(x="shared")
        .properties(title=title)
    )
    return stacked


def _allele_track(
    t: D.FigureTables, opts: Options, segs: list[dict[str, Any]], xscale: alt.Scale
) -> alt.Chart | alt.LayerChart | alt.FacetChart:
    width = _f(opts, "fig.width")
    height = _f(opts, "fig.height") * T.ALLELE_TRACK_RATIO
    if not t.allele_data:
        return gap_chart(D.Gap("Allele-specific copy number not available"), opts)
    capped_any = any(s["capped_major"] or s["capped_minor"] for s in segs)
    top = _capped_top(_f(opts, "fig.cn_cap"), height, T.ALLELE_CAP_HEADROOM, capped_any)
    yscale = alt.Scale(domain=[0, top], nice=False)
    base = alt.Chart(_inline(segs))
    loh = (
        base.transform_filter("datum.loh")
        .mark_rect(opacity=T.LOH_OPACITY, color=str(opts["fig.colours.loh"]))
        .encode(
            x=alt.X("x:Q", scale=xscale, axis=None),
            x2="x2:Q",
            y=alt.datum(0),
            y2=alt.datum(top),
        )
    )
    tip = [
        alt.Tooltip("where:N", title="segment"),
        alt.Tooltip("major_text:N", title="major copies"),
        alt.Tooltip("minor_text:N", title="minor copies"),
    ]
    layers = [loh]
    for field, colour_key, dash, flag, text in (
        ("shown_major", "major_allele", None, "capped_major", "major_text"),
        ("shown_minor", "minor_allele", T.MINOR_ALLELE_DASH, "capped_minor", "minor_text"),
    ):
        colour = str(opts[f"fig.colours.{colour_key}"])
        y = alt.Y(f"{field}:Q", scale=yscale, title="Major / minor")
        x = alt.X("x:Q", scale=xscale, axis=None)
        line = (
            base.mark_rule(strokeWidth=T.SEGMENT_WIDTH, color=colour, strokeDash=dash)
            if dash
            else base.mark_rule(strokeWidth=T.SEGMENT_WIDTH, color=colour)
        )
        layers.append(line.encode(x=x, x2="x2:Q", y=y, tooltip=tip))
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


def arm_map_chart(t: D.FigureTables, opts: Options) -> Chart:
    title = title_block(
        t,
        opts,
        "Chromosome-arm calls",
        [t.header["aneuploidy_score"], D.ARM_TEXT_NOTE, ARM_OUTLINE_NOTE, ARM_MARK_NOTE],
    )
    if isinstance(t.arms, D.Gap):
        return gap_chart(t.arms, opts).properties(title=title)
    chroms = t.chromosomes
    rows = [r for r in t.arms if r["chromosome"] in chroms]
    if not rows:
        return gap_chart(D.Gap(NO_ARMS), opts).properties(title=title)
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
    tip = [alt.Tooltip("tooltip:N", title="arm")]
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
        tooltip=tip,
    )
    text = base.mark_text(
        fontSize=_f(opts, "fig.font_size") - T.ARM_TEXT_FONT_LESS, font=T.FONT
    ).encode(text="pct_text:N", tooltip=tip)
    marks = (
        base.transform_filter("datum.changes")
        .mark_point(
            shape=T.CHANGES_MARKER_SHAPE,
            filled=True,
            size=T.CHANGES_MARKER_SIZE,
            yOffset=T.CHANGES_MARKER_YOFFSET,
            color=T.CHANGES_MARKER_COLOUR,
        )
        .encode(tooltip=tip)
    )
    return alt.layer(tiles, text, marks).properties(
        width=size * len(order), height=size * 2, title=title
    )


NO_REGIONS = "No amplified or deep-deleted regions were called"
NO_REGIONS_DRAWN = "No amplified or deep-deleted regions on the chromosomes drawn"


def regions_undrawn_note(t: D.FigureTables) -> str:
    """How many called regions the figure leaves out and where they are; "" when none."""
    n = len(t.regions_undrawn)
    where = ", ".join(f"chr{c}" for c in dict.fromkeys(t.regions_undrawn))
    return f"{n} region{'' if n == 1 else 's'} called but not drawn (on {where})" if n else ""


def no_regions_text(t: D.FigureTables) -> str:
    """Why figure 3 has nothing to draw: "none were called" only when that is so."""
    left_out = regions_undrawn_note(t)
    return f"{NO_REGIONS_DRAWN}; {left_out}" if left_out else NO_REGIONS


_ROW_ORDER = ["amplification", "gain", "loss", "deep_deletion"]
REGION_TIP = [
    alt.Tooltip("title:N", title="region"),
    alt.Tooltip("region_id:N", title="id"),
    alt.Tooltip("genes:N", title="genes"),
]
GENE_TIP = [alt.Tooltip("tooltip:N", title="gene")]


def regions_chart(t: D.FigureTables, opts: Options) -> Chart:
    left_out = regions_undrawn_note(t)
    extra = [t.regions_validation] + ([left_out] if left_out and t.regions else [])
    title = title_block(t, opts, "Amplified and deleted regions", extra)
    regions, genes = t.regions, t.genes
    if isinstance(regions, D.Gap):
        return gap_chart(regions, opts).properties(title=title)
    if isinstance(genes, D.Gap):
        return gap_chart(genes, opts).properties(title=title)
    if not regions:
        return gap_chart(D.Gap(no_regions_text(t)), opts).properties(title=title)
    width = _f(opts, "fig.width")
    height = _f(opts, "fig.height") * T.REGIONS_HEIGHT_RATIO
    present = {r["type"] for r in regions} | {g["state"] for g in genes}
    rows = [s for s in _ROW_ORDER if s in present]
    bands, labels, total = _axis_layers(t, opts, 0)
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
            tooltip=REGION_TIP,
        )
    )
    gbase = alt.Chart(_inline([g | {"type": g["state"]} for g in genes]))
    ticks = gbase.mark_tick(color=T.GENE_TICK_COLOUR).encode(
        x=alt.X("x:Q", scale=xscale, axis=None), y=y, tooltip=GENE_TIP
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
        tooltip=REGION_TIP,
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


def zoom_chart(t: D.FigureTables, opts: Options) -> Chart:
    window, rows = t.window, t.zoom
    assert window is not None and rows is not None, "figure_tables was given no zoom window"
    cap = _f(opts, "fig.cn_cap")
    width, height = _f(opts, "fig.width"), _f(opts, "fig.height")
    span = (
        f"chr{window.chromosome}:{display('coordinate', window.start)}"
        f"-{display('coordinate', window.end)}"
    )
    title = title_block(t, opts, window.title, [span, t.colour_rule])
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
                tooltip=[
                    alt.Tooltip("title:N", title="region"),
                    alt.Tooltip("region_id:N", title="id"),
                ],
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
                    description=t.colour_rule,
                ),
            ),
            tooltip=SEGMENT_TIP,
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
        .encode(x=x, y=alt.Y("shown_cn:Q", scale=yscale), tooltip=SEGMENT_TIP)
    )
    layers += _reference_layer(t, opts, xscale, yscale, window.start)
    if rows["genes"]:
        gbase = alt.Chart(_inline(rows["genes"]))
        tick_y = alt.Y(datum=cap * T.ZOOM_GENE_TICK_FRACTION, type="quantitative", scale=yscale)
        label_y = alt.Y(datum=cap * T.ZOOM_GENE_LABEL_FRACTION, type="quantitative", scale=yscale)
        layers.append(
            gbase.mark_tick(color=T.GENE_TICK_COLOUR).encode(x=x, y=tick_y, tooltip=GENE_TIP)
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


NO_TIMED_EVENTS = "No arm gain, loss or LOH was called, so there is no event to time"


def evolution_chart(t: D.FigureTables, opts: Options) -> Chart:
    """The evidence table (text marks) beside a bar chart of after-doubling events common in
    doubled TCGA tumours of the type that this tumour lacks (prevalence, exploratory)."""
    ev = t.evolution
    if isinstance(ev, D.Gap):
        return gap_chart(ev, opts).properties(title=title_block(t, opts, "Evolution path", []))
    lost = [GAIN_LOST_MARK] if lost_gain_mark(ev) else []
    title = title_block(t, opts, "Evolution path", [cohort_text(ev), *lost, *evolution_notes(ev)])
    size = _f(opts, "fig.font_size")
    body = evidence_table_rows(ev)
    if not body and ev.status not in ("placed", "labels_only"):
        return gap_chart(D.Gap(ev.message), opts).properties(title=title)
    header = {"event": "Event", "vs_doubling": "Versus doubling", "badge": "Status", "note": "Note"}
    rows = [
        header,
        *({**r, "note": "\n".join(textwrap.wrap(r["note"], T.EVOLUTION_NOTE_WIDTH))} for r in body),
    ]
    lines = max(r["note"].count("\n") + 1 for r in rows)
    order = [r["event"] for r in rows]
    y = alt.Y("event:N", sort=order, axis=None)
    tbase = alt.Chart(_inline(rows))
    layers = [
        tbase.mark_text(align="left", font=T.FONT, fontSize=size, x=x, lineBreak="\n").encode(
            y=y, text=col
        )
        for col, x in zip(
            ("event:N", "vs_doubling:N", "badge:N", "note:N"), T.EVOLUTION_COLUMN_X, strict=True
        )
    ]
    height = T.EVOLUTION_ROW_HEIGHT * len(rows) * lines
    table: alt.LayerChart | alt.FacetChart | alt.Chart = (
        alt.layer(*layers).properties(width=T.EVOLUTION_TABLE_WIDTH, height=height)
        if body
        else gap_chart(D.Gap(NO_TIMED_EVENTS), opts).properties(width=T.EVOLUTION_TABLE_WIDTH)
    )
    nxt = next_event_rows(ev)
    if not nxt:
        return table.properties(title=title)
    bars = [
        r
        | {"label": f"{r['percent']:g}% (n={r['n']}" + (f", {r['badge']})" if r["badge"] else ")")}
        for r in nxt
    ]
    by = alt.Y("event:N", sort=[r["event"] for r in nxt], title=None)
    bbase = alt.Chart(_inline(bars))
    bar = bbase.mark_bar(color=T.EVOLUTION_BAR_COLOUR).encode(
        x=alt.X(
            "percent:Q",
            title="Doubled TCGA tumours with the event (%)",
            scale=alt.Scale(domain=[0, 100]),
        ),
        y=by,
    )
    text = bbase.mark_text(
        align="left", dx=T.EVOLUTION_BAR_TEXT_DX, font=T.FONT, fontSize=size
    ).encode(x="percent:Q", y=by, text="label:N")
    right = alt.layer(bar, text).properties(
        width=T.EVOLUTION_BAR_WIDTH,
        height=T.EVOLUTION_ROW_HEIGHT * len(nxt),
        # These are other tumours' events, not this one's, so the panel must say so itself.
        title=alt.TitleParams(
            text=textwrap.wrap(next_events_heading(ev), T.EVOLUTION_BAR_TITLE_WIDTH),
            anchor="start",
            font=T.FONT,
            fontSize=size,
        ),
    )
    chart: alt.HConcatChart = alt.hconcat(table, right).properties(title=title)
    return chart


MAP_TITLE = "Evolution map"
_MAP_KEY = (
    f"Tumour row: colour is timing against doubling; + gain, {D.LOSS_SIGN} loss; thick outline: "
    "timing unlike its type; faded: {faded}; dot: copy-neutral LOH on the arm"
)
_FADED = "no passed independent check covers this timing"
_OLD_FADED = "timing not marked validated when the analysis was saved"
WEAK_TIMING = "no passed independent check covers it"
OLD_WEAK_TIMING = "not marked validated when the analysis was saved"
_TIMING = ["before", "after", "ambiguous", "none"]
_TIMING_WORDS = ["before doubling", "after doubling", "ambiguous", "no timed gain or loss"]
_SIDES = ["before", "after"]


TYPE_TIMING_NOTE = "No passed independent check covers the type's gain timing."


def map_key(readings: Sequence[EvolutionReading]) -> str:
    """The key, with what a faded box means in the readings shown."""
    ages = {is_old_reading(r) for r in readings if r.events}
    words = [_OLD_FADED] if ages == {True} else [_FADED]
    if len(ages) > 1:
        words = [f"{_FADED} (in an older analysis, {_OLD_FADED})"]
    return _MAP_KEY.format(faded=words[0])


def map_caption(d: Departures) -> str:
    """Always shown with a drawn map: what it leaves out and what the type row counts."""
    return (
        "Arms only: doubling copies the whole genome and has no location. Type row: share of "
        f"doubled TCGA {d.cancer_type} tumours with the arm's gain timed before or after doubling "
        f"(n = {d.n_doubled}); LOH timing is not shown. n/a: not available, "
        f"{type_unavailable_text(d)}."
    ) + ("" if feature_validated("evolution.timing.gain") else f" {TYPE_TIMING_NOTE}")


def type_unavailable_text(d: Departures) -> str:
    """Why a type-row cell is grey: the path stores no majority side for that gain (tied or
    all-ambiguous votes, or never seen), so it is not shown as 0%."""
    return f"no before/after majority stored for doubled TCGA {d.cancer_type}"


def map_gap(ev: EvolutionReading | D.Gap) -> D.Gap | None:
    """Why no map can be drawn (no reading, not placed, or saved before departures), or None."""
    if isinstance(ev, D.Gap):
        return ev
    if ev.status != "placed":
        return D.Gap(ev.message)
    if ev.departures is None:
        return D.Gap(DIFFERS_UNAVAILABLE)
    return None


def evolution_map_rows(r: EvolutionReading) -> list[dict[str, Any]]:
    """One row per chromosome arm in genome order: the tumour's timed gain or loss (an arm has
    at most one), whether its timing is unlike the type's and whether its label is validated, a
    copy-neutral LOH flag (an LOH event on an arm with no loss and no gain; never an LOH
    timing), and the type's share of all its doubled tumours with the arm's gain before / after
    doubling, read from the saved departures. `type_known` is False when the gain is not in the
    type's path (its votes were tied or all ambiguous, or it was never seen: the path cannot
    tell these apart), and the shares are then 0.0 placeholders, never drawn as 0%."""
    d = r.departures
    unlike = {x.event_id for x in d.timing_unlike} if d is not None else set()
    shares = {x.event_id: x for x in d.type_gain_timing} if d is not None else {}
    by_id = {e.event_id: e for e in r.events}
    rows: list[dict[str, Any]] = []
    for arm in TAYLOR_ARMS:
        e = by_id.get(f"{arm}_gain") or by_id.get(f"{arm}_loss")
        gain = shares.get(f"{arm}_gain")
        rows.append(
            {
                "arm": arm,
                "chromosome": arm[:-1],
                "event": e.kind if e is not None else "",
                "label": e.label if e is not None else "",
                "validated": e is not None and label_validated(e),
                "departure": e is not None and e.event_id in unlike,
                # an LOH event beside a loss is the loss's own allele loss, and beside a gain
                # (e.g. 3:0) it is not copy-neutral: no marker in either case
                "loh": f"{arm}_loh" in by_id
                and by_id[f"{arm}_loh"].kind == "loh"
                and f"{arm}_loss" not in by_id
                and f"{arm}_gain" not in by_id,
                "type_known": gain is not None,
                "type_before": gain.share_before if gain is not None else 0.0,
                "type_after": gain.share_after if gain is not None else 0.0,
            }
        )
    return rows


def _weak_timing(r: EvolutionReading) -> str:
    """What a timing not marked validated means, for the age of the reading."""
    return OLD_WEAK_TIMING if is_old_reading(r) else WEAK_TIMING


def _map_tip(x: dict[str, Any], weak: str) -> str:
    if x["event"]:
        text = f"Arm {x['arm']}: {x['event']}, {VS_DOUBLING[x['label']]}"
        if not x["validated"]:
            text += f" ({weak})"
        if x["departure"]:
            text += "; timing unlike its type"
    else:
        text = f"Arm {x['arm']}: no timed gain or loss"
    return text + ("; copy-neutral LOH on the arm" if x["loh"] else "")


def evolution_map_body(
    r: EvolutionReading, opts: Options, chromosomes: Collection[str]
) -> alt.VConcatChart | alt.Chart:
    """The two map rows, untitled: the tumour's timed arm events, then the type's gain timing.
    Call only for a placed reading with departures (see map_gap)."""
    d = r.departures
    assert d is not None, "evolution_map_body needs saved departures"
    rows = [x for x in evolution_map_rows(r) if x["chromosome"] in chromosomes]
    if not rows:
        return gap_chart(D.Gap(NO_ARMS), opts)
    order = [x["arm"] for x in rows]
    size = T.ARM_TILE_SIZE
    width = size * len(order)
    timing_colours = [
        T.EVOLUTION_BEFORE_COLOUR,
        T.EVOLUTION_AFTER_COLOUR,
        T.EVOLUTION_AMBIGUOUS_COLOUR,
        T.EVOLUTION_NO_EVENT_COLOUR,
    ]
    weak = _weak_timing(r)
    tumour = [
        {
            **x,
            "row": "This tumour",
            "timing": x["label"] or "none",
            "symbol": {"gain": "+", "loss": D.LOSS_SIGN}.get(x["event"], ""),
            "tooltip": _map_tip(x, weak),
        }
        for x in rows
    ]
    tip = [alt.Tooltip("tooltip:N", title="arm")]
    x_top = alt.X("arm:O", sort=order, title="Chromosome arm", axis=alt.Axis(orient="top"))
    base = alt.Chart(_inline(tumour)).encode(x=x_top, y=alt.Y("row:N", title=None))
    tiles = base.mark_rect(stroke=T.DEPARTURE_STROKE).encode(
        color=alt.Color(
            "timing:N",
            scale=alt.Scale(domain=_TIMING, range=timing_colours),
            title="Timing",
            legend=alt.Legend(labelExpr=_label_expr(_TIMING, _TIMING_WORDS)),
        ),
        strokeWidth=alt.condition(
            "datum.departure",
            alt.value(T.DEPARTURE_STROKE_WIDTH),
            alt.value(T.PLAIN_STROKE_WIDTH),
        ),
        fillOpacity=alt.condition(
            "datum.event && !datum.validated",
            alt.value(T.NOT_VALIDATED_OPACITY),
            alt.value(1.0),
        ),
        tooltip=tip,
    )
    symbols = base.mark_text(fontSize=_f(opts, "fig.font_size"), font=T.FONT).encode(
        text="symbol:N",
        # white on the dark, full-strength after-doubling tile; black on every other tile
        color=alt.condition(
            "datum.timing == 'after' && datum.validated",
            alt.value(T.MAP_SYMBOL_ON_DARK_COLOUR),
            alt.value(T.MAP_SYMBOL_COLOUR),
        ),
        tooltip=tip,
    )
    loh = (
        base.transform_filter("datum.loh")
        .mark_point(
            shape=T.MAP_LOH_MARKER_SHAPE,
            filled=True,
            size=T.MAP_LOH_MARKER_SIZE,
            yOffset=T.MAP_LOH_MARKER_YOFFSET,
            color=str(opts["fig.colours.loh"]),
            stroke=T.MAP_LOH_MARKER_STROKE,
            strokeWidth=T.MAP_LOH_MARKER_STROKE_WIDTH,
        )
        .encode(tooltip=tip)
    )
    top = alt.layer(tiles, symbols, loh).properties(width=width, height=size)

    def share_tip(x: dict[str, Any]) -> str:
        if not x["type_known"]:
            return f"{x['arm']} gain: {type_unavailable_text(d)}"
        before, after = round(x["type_before"] * 100), round(x["type_after"] * 100)
        return (
            f"{x['arm']} gain in doubled TCGA {d.cancer_type}: before doubling in {before}%, "
            f"after in {after}% (n = {d.n_doubled})"
        )

    bars = [
        {
            "arm": x["arm"],
            "side": side,
            "percent": x[f"type_{side}"] * 100,
            "tooltip": share_tip(x),
        }
        for x in rows
        if x["type_known"]
        for side in _SIDES
    ]
    unknown = [
        {"arm": x["arm"], "text": T.NOT_AVAILABLE_TEXT, "tooltip": share_tip(x)}
        for x in rows
        if not x["type_known"]
    ]
    known = (
        alt.Chart(_inline(bars))
        .mark_bar()
        .encode(
            x=alt.X("arm:O", sort=order, title="Chromosome arm"),
            y=alt.Y(
                "percent:Q",
                stack="zero",
                scale=alt.Scale(domain=[0, 100]),
                # Short lines: a title longer than the row pushes the two rows apart.
                title=[
                    f"TCGA {d.cancer_type} (%)",
                    *(
                        []
                        if feature_validated("evolution.timing.gain")
                        else textwrap.wrap(WEAK_TIMING, 18)
                    ),
                ],
            ),
            color=alt.Color(
                "side:N",
                scale=alt.Scale(domain=_SIDES, range=timing_colours[:2]),
                legend=None,
            ),
            order=alt.Order("side:N", sort="descending"),
            tooltip=[alt.Tooltip("tooltip:N", title="type")],
        )
    )
    # A gain absent from the type's path is marked "n/a" at the foot of its column: no bar of
    # any height, so it is never read as 0% or 100%.
    layers = [known]
    if unknown:
        layers.append(
            alt.Chart(_inline(unknown))
            .mark_text(
                baseline="bottom",
                dy=T.NOT_AVAILABLE_TEXT_DY,
                fontSize=_f(opts, "fig.font_size"),
                font=T.FONT,
                color=T.NOT_AVAILABLE_COLOUR,
            )
            .encode(
                x=alt.X("arm:O", sort=order),
                y=alt.value(T.MAP_TYPE_ROW_HEIGHT),
                text="text:N",
                tooltip=[alt.Tooltip("tooltip:N", title="type")],
            )
        )
    bottom = alt.layer(*layers).properties(width=width, height=T.MAP_TYPE_ROW_HEIGHT)
    chart: alt.VConcatChart = alt.vconcat(top, bottom).resolve_scale(color="independent")
    return chart


def evolution_map_chart(t: D.FigureTables, opts: Options) -> Chart:
    """Figure 6: the tumour's timed arm events against its cancer type's gain timing."""
    ev = t.evolution
    gap = map_gap(ev)
    if gap is not None:
        notes = [] if isinstance(ev, D.Gap) else evolution_notes(ev)
        return gap_chart(gap, opts).properties(title=title_block(t, opts, MAP_TITLE, notes))
    assert not isinstance(ev, D.Gap) and ev.departures is not None  # map_gap checked both
    lost = [GAIN_LOST_MARK] if lost_gain_mark(ev) else []
    extra = [map_key([ev]), map_caption(ev.departures), *lost, *evolution_notes(ev)]
    title = title_block(t, opts, MAP_TITLE, extra)
    return evolution_map_body(ev, opts, t.chromosomes).properties(title=title)


def map_note_lines(r: EvolutionReading) -> list[str]:
    """notes.txt lines for one drawn map: each timed arm event, then the LOH arms."""
    rows = evolution_map_rows(r)
    weak = _weak_timing(r)
    out = [
        f"{x['arm']} {x['event']}: {VS_DOUBLING[x['label']]}"
        + ("" if x["validated"] else f" ({weak})")
        + (" (timing unlike its type)" if x["departure"] else "")
        for x in rows
        if x["event"]
    ] or ["no timed arm gain or loss"]
    loh = [x["arm"] for x in rows if x["loh"]]
    if loh:
        out.append(f"Copy-neutral LOH on: {', '.join(loh)}")
    return out


# Figures 7 and 8: the TCGA type comparison (type panel plan, Task 5).
ARM_BARS_CLIP = 4.0  # bars stop at +/-4 copies; the tooltip keeps the true value
ARM_BARS_DOMAIN = 4.8
ARM_BARS_LOH_Y = 4.4  # LOH markers sit in a row above the tallest bar
TYPE_SHADE_SCALE = 2.0  # a full type share (100%) is shaded to 2 copies
ARM_BARS_DEFAULT_TITLE = "Arm gains and losses"
NO_BASELINE = "Doubling not called, so no baseline for the bar graph."
NO_PANEL_ROWS = "No measure in this analysis has a TCGA comparison."
ARM_BARS_LOH_NOTE = "Dot above the bars: copy-neutral loss of heterozygosity on the arm"
ARM_BARS_NOT_CALLED_NOTE = (
    f"{T.NOT_AVAILABLE_TEXT}: arm not called (coverage below the minimum), so it has no bar"
)
STRIPS_TITLE = "Where each measure sits in its TCGA type"
STRIPS_KEY = (
    "Faint ticks: TCGA tumours of the type (every percentile); large mark: this tumour, dark "
    "when {dark}, grey when {grey}{limits}"
)
# What the large mark's two shades mean, and the same for a panel saved before the labels.
STRIP_SHADES = ("independent evidence agrees", "it disagrees or was not tested")
STRIP_LIMITS = "; the report's Methods give any limits to that agreement"
OLD_STRIP_SHADES = ("validated", "not validated")


def arm_bars_title(baseline: int) -> str:
    return f"Arm gains and losses against baseline {baseline}"


def arm_bars_note(baseline: int) -> str:
    return (
        f"Gains and losses here are measured against {baseline} copies and are not the "
        "arm calls in figure 2, which were checked."
    )


def type_shade_note(cancer_type: str) -> str:
    return (
        f"Shading behind each bar: share of TCGA {cancer_type} (all tumours, doubled or not) with "
        "this arm gained (above) or lost (below); shading 2 copies high = 100%."
    )


def strips_missing_note(version: str) -> str:
    return (
        f"The type's values for panel {version} are not packaged with this Onca, so only "
        "this tumour's mark is drawn; the percentiles are the saved ones."
    )


def _signed(x: float) -> str:
    text = display("copy_number", abs(x))
    return text if x == 0 else (D.GAIN_SIGN if x > 0 else D.LOSS_SIGN) + text


def arm_bar_rows(panel: TypePanel, chromosomes: Collection[str]) -> list[dict[str, Any]]:
    """One row per arm in genome order, with the bar clipped and the true value kept."""
    rows: list[dict[str, Any]] = []
    for a in panel.arms:
        if a.chromosome not in chromosomes:
            continue
        delta = a.delta
        capped = delta is not None and abs(delta) > ARM_BARS_CLIP
        tip = f"Arm {a.arm}: " + (
            D.LOW_COVERAGE_TEXT if delta is None else f"{_signed(delta)} copies vs baseline"
        )
        if capped:
            tip += f" (bar clipped at {ARM_BARS_CLIP:g})"
        # Results saved by older versions can carry the mark on a gained arm: never drawn there.
        loh = a.loh and a.state == "neutral"
        if loh:
            tip += "; copy-neutral LOH"
        if a.type_gain is not None and a.type_loss is not None:
            tip += (
                f"; TCGA {panel.cancer_type}, all tumours, doubled or not: "
                f"gained in {display('fraction', a.type_gain)}, "
                f"lost in {display('fraction', a.type_loss)} (n = {a.type_n})"
            )
        shown = 0.0 if delta is None else max(-ARM_BARS_CLIP, min(ARM_BARS_CLIP, delta))
        rows.append(
            {
                "arm": a.arm,
                "state": a.state,
                "shown": shown,
                "capped": capped,
                "loh": loh,
                "called": delta is not None,
                "type_up": TYPE_SHADE_SCALE * (a.type_gain or 0.0),
                "type_down": -TYPE_SHADE_SCALE * (a.type_loss or 0.0),
                "tooltip": tip,
            }
        )
    return rows


def arm_bars_not_called_note(panel: TypePanel, chromosomes: Collection[str]) -> list[str]:
    """The key to the "n/a" marks, only when one is drawn."""
    uncalled = any(a.delta is None and a.chromosome in chromosomes for a in panel.arms)
    return [ARM_BARS_NOT_CALLED_NOTE] if uncalled else []


def _panel_extra(t: D.FigureTables, panel: TypePanel) -> list[str]:
    return [panel_source(panel)] + ([PANEL_QC_NOTE] if t.qc_failed else [])


def arm_bars_chart(t: D.FigureTables, opts: Options) -> Chart:
    """Figure 7: copies above or below the tumour's own baseline (2, or 4 when doubled), per
    arm, with the TCGA type's arm gain and loss shares shaded behind."""
    panel = t.panel
    if not isinstance(panel, TypePanel):
        gap = panel if isinstance(panel, D.Gap) else D.Gap(NO_BASELINE)
        title = title_block(t, opts, ARM_BARS_DEFAULT_TITLE, [])
        return gap_chart(gap, opts).properties(title=title)
    if panel.baseline is None:
        title = title_block(t, opts, ARM_BARS_DEFAULT_TITLE, _panel_extra(t, panel))
        return gap_chart(D.Gap(NO_BASELINE), opts).properties(title=title)
    b = panel.baseline
    extra = [
        arm_bars_note(b),
        type_shade_note(panel.cancer_type),
        ARM_BARS_LOH_NOTE,
        *arm_bars_not_called_note(panel, t.chromosomes),
        *_panel_extra(t, panel),
    ]
    title = title_block(t, opts, arm_bars_title(b), extra)
    return arm_bars_body(panel, opts, t.chromosomes).properties(title=title)


def arm_bars_body(
    panel: TypePanel, opts: Options, chromosomes: Collection[str], height: float | None = None
) -> alt.LayerChart | alt.Chart:
    """Figure 7 without its title (the comparison stacks one per tumour). Needs a baseline."""
    assert panel.baseline is not None
    b = panel.baseline
    rows = arm_bar_rows(panel, chromosomes)
    if not rows:
        return gap_chart(D.Gap(NO_ARMS), opts)
    order = [r["arm"] for r in rows]
    tip = [alt.Tooltip("tooltip:N", title="arm")]
    x = alt.X("arm:O", sort=order, title="Chromosome arm", axis=alt.Axis(labelAngle=-90))
    scale = alt.Scale(domain=[-ARM_BARS_DOMAIN, ARM_BARS_DOMAIN], nice=False)
    base = alt.Chart(_inline(rows))
    gain_c, loss_c = str(opts["fig.colours.gain"]), str(opts["fig.colours.loss"])
    shades = [
        base.mark_bar(color=colour, opacity=T.TYPE_SHADE_OPACITY).encode(
            x=x, y=alt.Y(f"{field}:Q", scale=scale), y2=alt.datum(0), tooltip=tip
        )
        for field, colour in (("type_up", gain_c), ("type_down", loss_c))
    ]
    states = ["gain", "loss", "neutral"]
    words = [D.STATE_WORDS[s] for s in states]
    colours = [gain_c, loss_c, str(opts["fig.colours.neutral"])]
    bars = (
        base.transform_filter("datum.called")
        .mark_bar(width={"band": T.ARM_BAR_BAND})
        .encode(
            x=x,
            y=alt.Y(
                "shown:Q",
                scale=scale,
                title=f"Copies above or below {b} (clipped at {ARM_BARS_CLIP:g})",
            ),
            y2=alt.datum(0),
            color=alt.Color(
                "state:N",
                scale=alt.Scale(domain=states, range=colours),
                title="Against baseline",
                legend=alt.Legend(labelExpr=_label_expr(states, words)),
            ),
            tooltip=tip,
        )
    )
    zero = (
        alt.Chart(_inline([{"y": 0.0}]))
        .mark_rule(color=T.REFERENCE_COLOUR)
        .encode(y=alt.Y("y:Q", scale=scale))
    )
    loh = (
        base.transform_filter("datum.loh")
        .mark_point(
            shape=T.MAP_LOH_MARKER_SHAPE,
            filled=True,
            size=T.MAP_LOH_MARKER_SIZE,
            color=str(opts["fig.colours.loh"]),
            stroke=T.MAP_LOH_MARKER_STROKE,
            strokeWidth=T.MAP_LOH_MARKER_STROKE_WIDTH,
        )
        .encode(x=x, y=alt.datum(ARM_BARS_LOH_Y), tooltip=tip)
    )
    # An arm that was not called has no bar; without a mark it would read as an unchanged arm.
    uncalled = (
        base.transform_filter("!datum.called")
        .mark_text(
            baseline="bottom",
            dy=T.NOT_AVAILABLE_TEXT_DY,
            fontSize=_f(opts, "fig.font_size"),
            font=T.FONT,
            color=T.NOT_AVAILABLE_COLOUR,
        )
        .encode(x=x, y=alt.datum(0), text=alt.value(T.NOT_AVAILABLE_TEXT), tooltip=tip)
    )
    chart = alt.layer(*shades, bars, zero, uncalled, loh).properties(
        width=_f(opts, "fig.width"),
        height=_f(opts, "fig.height") if height is None else height,
    )
    assert isinstance(chart, alt.LayerChart)
    return chart


def strip_shades(panel: TypePanel) -> tuple[str, str]:
    old = any(row.labels is None for row in panel.rows)
    return OLD_STRIP_SHADES if old else STRIP_SHADES


def strip_rows(t: D.FigureTables, panel: TypePanel) -> list[dict[str, Any]]:
    """Figure 8's marks: the type's values (faint ticks) and the tumour's value, per measure."""
    out: list[dict[str, Any]] = []
    dark, grey = strip_shades(panel)
    for row, text in zip(panel.rows, panel_rows(panel), strict=True):
        ok = supported(text["badge"])
        label = text["text"] + ("" if ok else f" ({short_label(text['badge'])})")
        out += [
            {"measure": row.measure, "label": label, "kind": "type", "value": v, "badge": ""}
            for v in t.panel_values.get(row.measure, [])
        ]
        out.append(
            {
                "measure": row.measure,
                "label": label,
                "kind": "tumour",
                "value": row.value,
                "badge": dark if ok else grey,
            }
        )
    return out


def panel_strips_chart(t: D.FigureTables, opts: Options) -> Chart:
    """Figure 8: one strip per measure; faint ticks are the TCGA type's values and the large
    mark is this tumour (dark when independent evidence agrees, grey when not)."""
    panel = t.panel
    if not isinstance(panel, TypePanel):
        gap = panel if isinstance(panel, D.Gap) else D.Gap(NO_PANEL_ROWS)
        return gap_chart(gap, opts).properties(title=title_block(t, opts, STRIPS_TITLE, []))
    dark, grey = strip_shades(panel)
    limits = STRIP_LIMITS if dark == STRIP_SHADES[0] else ""
    key = STRIPS_KEY.format(dark=dark, grey=grey, limits=limits)
    extra = [panel_heading(panel), key, *_panel_extra(t, panel)]
    if panel.rows and not t.panel_values:
        extra.append(strips_missing_note(panel.panel_version))
    title = title_block(t, opts, STRIPS_TITLE, extra)
    if not panel.rows:
        return gap_chart(D.Gap(NO_PANEL_ROWS), opts).properties(title=title)
    rows = strip_rows(t, panel)
    size = _f(opts, "fig.font_size")
    colour = alt.Color(
        "badge:N",
        scale=alt.Scale(
            domain=[dark, grey],
            range=[T.STRIP_VALIDATED_COLOUR, T.STRIP_NOT_VALIDATED_COLOUR],
        ),
        title="This tumour",
    )
    strips = []
    for measure in dict.fromkeys(r["measure"] for r in rows):
        mine = [r for r in rows if r["measure"] == measure]
        base = alt.Chart(_inline(mine))
        # No gridlines: they look the same as the faint ticks, which are tumours.
        x = alt.X(
            "value:Q",
            scale=alt.Scale(zero=False, nice=False),
            title=None,
            axis=alt.Axis(grid=False),
        )
        ticks = (
            base.transform_filter("datum.kind === 'type'")
            .mark_tick(color=T.STRIP_TICK_COLOUR, opacity=T.STRIP_TICK_OPACITY)
            .encode(x=x)
        )
        point = (
            base.transform_filter("datum.kind === 'tumour'")
            .mark_point(filled=True, size=T.STRIP_MARK_SIZE, shape=T.STRIP_MARK_SHAPE)
            .encode(x=x, color=colour, tooltip=[alt.Tooltip("label:N", title="measure")])
        )
        strips.append(
            alt.layer(ticks, point).properties(
                width=_f(opts, "fig.width") * T.STRIP_WIDTH_RATIO,
                height=T.STRIP_HEIGHT,
                title=alt.TitleParams(
                    text=mine[0]["label"], anchor="start", font=T.FONT, fontSize=size
                ),
            )
        )
    chart: alt.VConcatChart = alt.vconcat(*strips).properties(title=title)
    return chart


SNV_TITLE = "Cancer-cell fraction of each SNV"


def snv_histogram_chart(t: D.FigureTables, opts: Options) -> Chart:
    """Figure 9: a histogram of each SNV's fitted cancer-cell fraction (bin width 0.05) with a
    rule at 0.9. It shows no clusters and no clone count."""
    ev = t.subclonal
    # Drawn only when the SNVs have fitted fractions (see render.py), so never empty here.
    values = [] if ev is None else ev.snv_ccfs
    title = title_block(t, opts, SNV_TITLE, [HISTOGRAM_CAPTION])
    bars = (
        alt.Chart(_inline([{"ccf": v} for v in values]))
        .mark_bar(color=T.SNV_BAR_COLOUR)
        .encode(
            x=alt.X(
                "ccf:Q",
                bin=alt.Bin(step=T.SNV_BIN_WIDTH, extent=[0, 1]),
                title="Cancer-cell fraction",
            ),
            y=alt.Y("count():Q", title="SNVs"),
        )
    )
    rule = (
        alt.Chart(_inline([{"ccf": T.CLONAL_LINE_AT}]))
        .mark_rule(color=T.CLONAL_LINE_COLOUR, strokeDash=[4, 3])
        .encode(x=alt.X("ccf:Q", scale=alt.Scale(domain=[0, 1])))
    )
    return alt.layer(bars, rule).properties(
        width=_f(opts, "fig.width") * T.STRIP_WIDTH_RATIO, height=T.SNV_HEIGHT, title=title
    )
