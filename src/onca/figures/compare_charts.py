"""The comparison figures (comparison spec §6, §12). No data logic here: tables come
from onca.figures.compare_data, constants from theme.py or the user's options."""

from __future__ import annotations

from typing import Any

import altair as alt

from onca.evolution.display import GAIN_LOST_MARK, evolution_notes, lost_gain_mark
from onca.evolution.reading import EvolutionReading
from onca.figures import charts as C
from onca.figures import theme as T
from onca.figures.compare_data import ComparisonTables
from onca.figures.data import STATE_WORDS, Gap
from onca.figures.options import Options
from onca.type_panel_compute import TypePanel
from onca.type_panel_display import PANEL_QC_NOTE, panel_source

Chart = alt.TopLevelMixin
DIFFERENCE_TITLE = "Difference track (visual aid, not a finding; no check covers it)"
NO_REGIONS_EITHER = "No amplified or deep-deleted regions were called in any tumour"
ARM_DIFFERS_NOTE = (
    "Dot: this arm's call is not shared with a compared tumour; no dot also covers arms that "
    "were not assessed or not comparable (each verdict is in the hover text)"
)
REGION_STYLE_NOTE = (
    "Filled: shared in every pair; dashed outline: partly overlapping or split differently; "
    "solid outline: not in any tumour it was compared with; dotted outline: the verdict differs "
    "between pairs (each is in the hover text); grey, no outline: not assessed or not comparable"
)
BASELINE_ONLY_NOTE = (
    "Each tumour is compared with the baseline {baseline} only, not with the others"
)
GENE_TICK_NOTE = (
    "Gene ticks: dark and named where the gene is amplified or deep-deleted in that tumour, "
    "faint where it is not or was not assessed"
)
DIFFERENCE_NOTE = (
    "Copy number of the second tumour minus the first, each relative to its own baseline, "
    "so a genome doubling alone shows little or no difference"
)
# Figure 3 styles, in the order of the scales below (REGION_STYLE in compare_data).
REGION_STYLES = ["shared", "partial", "only_in", "mixed", "neutral"]


def regions_gap_text(t: ComparisonTables) -> str:
    """What figure 3 says when it has no region to draw: tumours not assessed are named with
    their reason, so a missing tool is never read as "no regions"."""
    undrawn = {k: C.no_regions_text(ft) for k, ft in t.per_tumour.items() if ft.regions_undrawn}
    if not t.regions_unassessed and not undrawn:
        return NO_REGIONS_EITHER
    parts = [f"Regions not assessed in {k}: {why}" for k, why in t.regions_unassessed.items()]
    parts += [f"{k}: {text}" for k, text in undrawn.items()]
    done = [x for x in t.labels if x not in t.regions_unassessed and x not in undrawn]
    if done:
        parts.append(f"no amplified or deep-deleted regions were called in {', '.join(done)}")
    return "; ".join(parts)


def _validation_lines(t: ComparisonTables) -> list[str]:
    """The validation status of the region and gene calls, once when the tumours agree."""
    words = {x: t.per_tumour[x].regions_validation for x in t.labels}
    if len(set(words.values())) == 1:
        return [next(iter(words.values()))]
    return [f"{label}: {word}" for label, word in words.items()]


def regions_undrawn_lines(t: ComparisonTables) -> list[str]:
    """One line per tumour with called regions on chromosomes figure 3 does not draw."""
    return [
        f"{k}: {C.regions_undrawn_note(ft)}" for k, ft in t.per_tumour.items() if ft.regions_undrawn
    ]


def _row_name(t: ComparisonTables, label: str) -> str:
    return f"{label} (baseline)" if label == t.baseline else label


def _title(t: ComparisonTables, opts: Options, default: str, extra: list[str]) -> alt.TitleParams:
    custom = str(opts["fig.title"])
    build = next(iter(t.per_tumour.values())).header["build"]
    sub = [
        *extra,
        t.relationship,
        *t.caveats,
        f"{', '.join(_row_name(t, x) for x in t.labels)}; {build}, Onca {t.onca_version}",
    ]
    return alt.TitleParams(
        text=f"{custom}: {default}" if custom else default,
        subtitle=sub,
        anchor="start",
        font=T.FONT,
        fontSize=C._f(opts, "fig.font_size") + T.TITLE_FONT_EXTRA,
    )


def stacked_copy_number_chart(t: ComparisonTables, opts: Options) -> Chart:
    height = C._f(opts, "fig.height") * T.COMPARE_ROW_RATIO
    rows = []
    for n, label in enumerate(t.labels):
        layer, _ = C.cn_layer(t.per_tumour[label], opts, interactive=False, legend=n == 0)
        rows.append(
            layer.properties(
                height=height,
                title=alt.TitleParams(
                    text=_row_name(t, label), anchor="start", orient="left", font=T.FONT
                ),
            )
        )
    key = [t.per_tumour[t.labels[0]].colour_rule]
    if any(C.short_focal_segments(ft, opts) for ft in t.per_tumour.values()):
        key.append(C.SHORT_SEGMENT_NOTE)
    chart: alt.VConcatChart = alt.vconcat(*rows).properties(
        title=_title(t, opts, "Copy number of each tumour", key)
    )
    return chart


def arm_comparison_chart(t: ComparisonTables, opts: Options) -> Chart:
    title = _title(t, opts, "Chromosome-arm calls compared", [C.ARM_OUTLINE_NOTE, ARM_DIFFERS_NOTE])
    rows = [r for r in t.arms if r["chromosome"] in t.chromosomes]
    if not rows:
        why = C.NO_ARMS if t.arms else "arm calls not available in any tumour"
        return C.gap_chart(Gap(why), opts).properties(title=title)
    order = list(dict.fromkeys(r["arm"] for r in rows))
    size = T.ARM_TILE_SIZE
    calls = ["gain", "loss", "neutral", "not_called"]
    colours = [
        str(opts["fig.colours.gain"]),
        str(opts["fig.colours.loss"]),
        str(opts["fig.colours.neutral"]),
        T.NOT_CALLED_COLOUR,
    ]
    for r in rows:
        r["row"] = _row_name(t, r["label"])
    tip = [alt.Tooltip("tooltip:N", title="arm")]
    base = alt.Chart(C._inline(rows)).encode(
        x=alt.X("arm:O", sort=order, title="Chromosome arm"),
        y=alt.Y("row:O", sort=[_row_name(t, x) for x in t.labels], title=None),
    )
    tiles = base.mark_rect(stroke=T.ARM_TILE_STROKE).encode(
        color=alt.Color(
            "call:N",
            scale=alt.Scale(domain=calls, range=colours),
            title="Call",
            legend=alt.Legend(labelExpr=C._label_expr(calls, [STATE_WORDS[c] for c in calls])),
        ),
        strokeWidth=alt.condition(
            "datum.borderline",
            alt.value(T.BORDERLINE_STROKE_WIDTH),
            alt.value(T.PLAIN_STROKE_WIDTH),
        ),
        tooltip=tip,
    )
    dots = (
        base.transform_filter("datum.differs")
        .mark_point(
            shape=T.DIFFERS_MARKER_SHAPE,
            filled=True,
            size=T.DIFFERS_MARKER_SIZE,
            color=T.DIFFERS_MARKER_COLOUR,
        )
        .encode(tooltip=tip)
    )
    chart = alt.layer(tiles, dots).properties(
        width=size * len(order), height=size * len(t.labels), title=title
    )
    return chart


def _widen(rows: list[dict[str, Any]], total: float, width: float) -> list[dict[str, Any]]:
    """Copies of rows whose x..x2 span is at least T.COMPARE_MIN_MARK pixels, grown about the
    middle, so a short interval stays visible at genome scale (comparison spec §12)."""
    least = total * T.COMPARE_MIN_MARK / width
    out = []
    for r in rows:
        mid = (r["x"] + r["x2"]) / 2
        half = max((r["x2"] - r["x"]) / 2, least / 2)
        out.append({**r, "x": mid - half, "x2": mid + half})
    return out


def regions_comparison_chart(t: ComparisonTables, opts: Options) -> Chart:
    unassessed = [f"Regions not assessed in {k}: {why}" for k, why in t.regions_unassessed.items()]
    # With a baseline, tumours other than it are never compared with each other.
    against = (
        [BASELINE_ONLY_NOTE.format(baseline=t.baseline)]
        if t.baseline is not None and len(t.labels) > 2
        else []
    )
    notes = [REGION_STYLE_NOTE, *against, GENE_TICK_NOTE, *_validation_lines(t), *unassessed]
    drawn = bool(t.regions or t.genes)
    notes += regions_undrawn_lines(t) if drawn else []
    title = _title(t, opts, "Amplified and deleted regions compared", notes)
    if not drawn:
        return C.gap_chart(Gap(regions_gap_text(t)), opts).properties(title=title)
    first = t.per_tumour[t.labels[0]]
    bands, labels, total = C._axis_layers(first, opts, 0)
    labels = labels.encode(y=alt.value(0))  # chromosome names along the top edge
    width = C._f(opts, "fig.width")
    xscale = alt.Scale(domain=[0, total], nice=False)
    order = [_row_name(t, x) for x in t.labels]
    regions = _widen([{**r, "row": _row_name(t, r["label"])} for r in t.regions], total, width)
    genes = [{**g, "row": _row_name(t, g["label"])} for g in t.genes]
    yscale = alt.Scale(domain=order)
    y = alt.Y("row:N", sort=order, title=None, scale=yscale)
    x = alt.X("mid:Q", scale=xscale, axis=None)
    kinds = ["amplification", "deep_deletion"]
    small = C._f(opts, "fig.font_size") - T.GENE_NAME_FONT_LESS
    marks = (
        alt.Chart(C._inline(regions))
        .mark_bar(height=T.REGION_ROW_HEIGHT * 0.5)
        .encode(
            x=alt.X("x:Q", scale=xscale, axis=None),
            x2="x2:Q",
            y=y,
            color=alt.condition(
                "datum.style == 'neutral'",
                alt.value(T.UNASSESSED_REGION_COLOUR),
                alt.Color(
                    "type:N",
                    scale=C.class_scale(opts, kinds),
                    title="Region",
                    legend=alt.Legend(
                        labelExpr=C._label_expr(kinds, [STATE_WORDS[k] for k in kinds])
                    ),
                ),
            ),
            fillOpacity=alt.FillOpacity(
                "style:N",
                scale=alt.Scale(
                    domain=REGION_STYLES, range=[1.0, *[T.REGION_SHADE_OPACITY] * 3, 1.0]
                ),
                legend=None,
            ),
            stroke=alt.value(T.ONLY_IN_STROKE),
            strokeWidth=alt.StrokeWidth(
                "style:N",
                scale=alt.Scale(
                    domain=REGION_STYLES, range=[0.0, *[T.ONLY_IN_STROKE_WIDTH] * 3, 0.0]
                ),
                legend=None,
            ),
            strokeDash=alt.StrokeDash(
                "style:N",
                scale=alt.Scale(
                    domain=REGION_STYLES,
                    range=[T.SOLID_DASH, T.PARTIAL_DASH, T.SOLID_DASH, T.MIXED_DASH, T.SOLID_DASH],
                ),
                legend=None,
            ),
            tooltip=[alt.Tooltip("tooltip:N", title="region")],
        )
    )
    region_names = (
        alt.Chart(C._inline(regions))
        .mark_text(dy=T.REGION_LABEL_DY, fontSize=small, font=T.FONT)
        .encode(x=x, y=y, text="region_id:N")
    )
    ticks = (
        alt.Chart(C._inline(genes))
        .mark_tick(color=T.GENE_TICK_COLOUR, thickness=1.5, size=T.REGION_ROW_HEIGHT * 0.8)
        .encode(
            x=alt.X("x:Q", scale=xscale, axis=None),
            y=y,
            opacity=alt.condition(
                "datum.altered", alt.value(1.0), alt.value(T.REGION_SHADE_OPACITY)
            ),
            tooltip=[alt.Tooltip("tooltip:N", title="gene")],
        )
    )
    names = (
        alt.Chart(C._inline(genes))
        .transform_filter("datum.show_name")
        .mark_text(dy=T.GENE_NAME_DY, fontSize=small, font=T.FONT)
        .encode(x=alt.X("x:Q", scale=xscale, axis=None), y=y, text="symbol:N")
    )
    chart: alt.LayerChart = (
        alt.layer(bands, marks, region_names, ticks, names, labels)
        .resolve_scale(color="independent")
        .properties(width=width, height=T.REGION_ROW_HEIGHT * len(order), title=title)
    )
    return chart


def difference_chart(t: ComparisonTables, opts: Options) -> Chart:
    cap = C._f(opts, "fig.cn_cap")
    first = t.per_tumour[t.labels[0]]
    width = C._f(opts, "fig.width")
    small = C._f(opts, "fig.font_size") - T.SMALL_FONT_LESS
    signs = ["higher", "lower", "equal"]
    colours = [
        str(opts["fig.colours.gain"]),
        str(opts["fig.colours.loss"]),
        str(opts["fig.colours.neutral"]),
    ]
    rows = []
    for name, data in t.difference.items():
        bands, labels, total = C._axis_layers(first, opts, cap)
        xscale = alt.Scale(domain=[0, total], nice=False)
        yscale = alt.Scale(domain=[-cap, cap], nice=False, clamp=True)
        shown = C._inline(_widen(data, total, width))
        tip = [
            alt.Tooltip("where:N", title="where"),
            alt.Tooltip("text:N", title="difference"),
        ]
        line = (
            alt.Chart(shown)
            .mark_rule(strokeWidth=T.SEGMENT_WIDTH)
            .encode(
                x=alt.X("x:Q", scale=xscale, axis=None),
                x2="x2:Q",
                y=alt.Y("shown:Q", scale=yscale, title=f"{name} (copies)"),
                color=alt.Color(
                    "sign:N", scale=alt.Scale(domain=signs, range=colours), title="Second tumour is"
                ),
                tooltip=tip,
            )
        )
        capped = []
        for shape, below, test in (
            (T.CAPPED_MARKER, T.CAPPED_TEXT_DY, "datum.capped && datum.difference > 0"),
            ("triangle-down", T.DIFF_CAPPED_TEXT_DY, "datum.capped && datum.difference < 0"),
        ):
            base = alt.Chart(C._inline(data)).transform_filter(test)
            enc = {
                "x": alt.X("mid:Q", scale=xscale, axis=None),
                "y": alt.Y("shown:Q", scale=yscale),
            }
            capped.append(
                base.mark_point(shape=shape, filled=True, color=T.REFERENCE_COLOUR).encode(
                    **enc, tooltip=tip
                )
            )
            capped.append(
                base.mark_text(dy=below, fontSize=small, font=T.FONT).encode(
                    **enc, text="diff_text:N"
                )
            )
        zero = (
            alt.Chart(C._inline([{"y": 0}]))
            .mark_rule(color=T.REFERENCE_COLOUR, strokeDash=T.REFERENCE_DASH)
            .encode(y=alt.Y("y:Q", scale=yscale))
        )
        rows.append(
            alt.layer(bands, zero, line, *capped, labels)
            .resolve_scale(color="independent")
            .properties(width=width, height=C._f(opts, "fig.height") * T.COMPARE_ROW_RATIO)
        )
    chart: alt.VConcatChart = alt.vconcat(*rows).properties(
        title=_title(t, opts, DIFFERENCE_TITLE, [DIFFERENCE_NOTE])
    )
    return chart


NO_PLACED_TUMOUR = "No compared tumour is placed on a cancer-type evolution path"


def evolution_map_comparison_chart(t: ComparisonTables, opts: Options) -> Chart:
    """One evolution map per placed tumour, stacked and titled with its label and cancer type
    (each against its own type). Tumours not placed are left out and named with their reason."""
    rows = []
    left: list[str] = []
    shown: list[EvolutionReading] = []
    for label in t.labels:
        ft = t.per_tumour[label]
        ev = ft.evolution
        if isinstance(ev, Gap) or ev.status != "placed":
            left.append(f"{label}: {ev.message}")
            continue
        gap = C.map_gap(ev)
        d = ev.departures
        body = (
            C.gap_chart(gap, opts)
            if gap is not None
            else C.evolution_map_body(ev, opts, ft.chromosomes)
        )
        cancer = d.cancer_type if d is not None else ev.cancer_type
        lost = [GAIN_LOST_MARK] if lost_gain_mark(ev) else []
        shown.append(ev)
        rows.append(
            body.properties(
                title=alt.TitleParams(
                    text=f"{label} - TCGA {cancer}",
                    subtitle=([C.map_caption(d)] if d is not None else [])
                    + lost
                    + evolution_notes(ev),
                    anchor="start",
                    font=T.FONT,
                )
            )
        )
    title = _title(t, opts, f"{C.MAP_TITLE}s of placed tumours", [C.map_key(shown), *left])
    if not rows:
        return C.gap_chart(Gap(NO_PLACED_TUMOUR), opts).properties(title=title)
    chart: alt.VConcatChart = alt.vconcat(*rows).properties(title=title)
    return chart


ARM_BARS_COMPARE_TITLE = "Arm gains and losses of each tumour against its own baseline"


def arm_bars_comparison_chart(t: ComparisonTables, opts: Options) -> Chart:
    """Figure 6: figure 7 for each tumour, stacked, each against its own baseline and its own
    TCGA type. Tumours without a panel or a baseline are named with the reason."""
    rows = []
    left: list[str] = []
    height = C._f(opts, "fig.height") * T.COMPARE_ROW_RATIO
    for label in t.labels:
        ft = t.per_tumour[label]
        panel = ft.panel
        if not isinstance(panel, TypePanel):
            left.append(f"{label}: {panel.message if isinstance(panel, Gap) else C.NO_BASELINE}")
            continue
        if panel.baseline is None:
            left.append(f"{label}: {C.NO_BASELINE}")
            continue
        notes = [
            C.arm_bars_note(panel.baseline),
            *C.arm_bars_not_called_note(panel, ft.chromosomes),
            panel_source(panel),
        ]
        if ft.qc_failed:
            notes.append(PANEL_QC_NOTE)
        rows.append(
            C.arm_bars_body(panel, opts, ft.chromosomes, height).properties(
                title=alt.TitleParams(
                    text=f"{_row_name(t, label)} - TCGA {panel.cancer_type}, baseline "
                    f"{panel.baseline}",
                    subtitle=notes,
                    anchor="start",
                    font=T.FONT,
                )
            )
        )
    extra = [C.ARM_BARS_LOH_NOTE, *left]
    title = _title(t, opts, ARM_BARS_COMPARE_TITLE, extra)
    if not rows:
        return C.gap_chart(Gap(NO_PANEL_TUMOUR), opts).properties(title=title)
    chart: alt.VConcatChart = alt.vconcat(*rows).properties(title=title)
    return chart


NO_PANEL_TUMOUR = "No tumour in this comparison has a TCGA type comparison with a baseline."


def build_comparison_charts(t: ComparisonTables, opts: Options) -> dict[str, Chart]:
    out: dict[str, Chart] = {
        "fig1": stacked_copy_number_chart(t, opts),
        "fig2": arm_comparison_chart(t, opts),
        "fig3": regions_comparison_chart(t, opts),
    }
    if t.difference:
        out["fig4"] = difference_chart(t, opts)
    out["fig5"] = evolution_map_comparison_chart(t, opts)
    out["fig6"] = arm_bars_comparison_chart(t, opts)
    return out
