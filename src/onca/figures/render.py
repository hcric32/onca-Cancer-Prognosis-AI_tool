"""Write figures/ next to results.json: one offline interactive page, static exports, the chart
specifications, notes and a manifest (figures spec §4). The page loads nothing from the network
and the vega-embed menu cannot send a chart to the online Vega editor (spec §8)."""

from __future__ import annotations

import hashlib
import html
import json
from collections.abc import Collection, Mapping, Sequence
from dataclasses import dataclass, field
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import vl_convert as vlc

from onca.atomic import write_directory
from onca.evolution.display import RESEARCH_LINE, evolution_line, evolution_notes
from onca.figures import charts as C
from onca.figures import compare_charts as CC
from onca.figures import compare_data as CD
from onca.figures import data as D
from onca.figures.options import Options
from onca.precision import display
from onca.qc import not_run_line, verdict_line
from onca.subclonal_display import HISTOGRAM_CAPTION
from onca.type_panel_compute import TypePanel
from onca.type_panel_display import (
    PANEL_QC_NOTE,
    departures_line,
    doubling_line,
    panel_heading,
    panel_rows,
    panel_source,
)

FORMATS: tuple[str, ...] = ("svg", "png", "pdf")
EMBED_ACTIONS: dict[str, bool] = {
    "export": True,
    "source": False,
    "compiled": False,
    "editor": False,
}


@dataclass(frozen=True)
class RenderReport:
    folder: Path
    written: list[str] = field(default_factory=list)
    failed: list[str] = field(default_factory=list)


def build_charts(t: D.FigureTables, opts: Options) -> dict[str, C.Chart]:
    out = {
        "fig1": C.copy_number_chart(t, opts),
        "fig2": C.arm_map_chart(t, opts),
        "fig3": C.regions_chart(t, opts),
        "fig5": C.evolution_chart(t, opts),
        "fig6": C.evolution_map_chart(t, opts),
        "fig7": C.arm_bars_chart(t, opts),
        "fig8": C.panel_strips_chart(t, opts),
    }
    if t.window is not None:
        out["fig4"] = C.zoom_chart(t, opts)
    if t.subclonal is not None and t.subclonal.snv_ccfs:
        out["fig9"] = C.snv_histogram_chart(t, opts)
    return out


MANIFEST_KEYS = frozenset({"schema_version", "onca_version", "results_sha256", "options", "files"})


def made_by_onca(folder: Path) -> bool:
    """True when folder holds a figures.json that onca plot wrote (schema 1, Onca's keys)."""
    try:
        manifest = json.loads((folder / "figures.json").read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, ValueError):
        return False
    return (
        isinstance(manifest, dict)
        and manifest.keys() >= MANIFEST_KEYS
        and manifest["schema_version"] == "1"
    )


def check_replaceable(folder: Path) -> None:
    """Never replace a figures/ folder that onca plot did not make: it may be the user's."""
    if folder.exists() and not (folder.is_dir() and made_by_onca(folder)):
        raise D.FigureError(
            "folder",
            f"{folder} exists and was not made by onca plot. Move or rename it and run again.",
        )


def _json_in_script(value: object) -> str:
    """JSON for use inside <script>: angle brackets and ampersands become unicode escapes
    (valid in JSON strings), so the text can never close the tag or open a comment."""
    text = json.dumps(value)
    return text.replace("<", "\\u003c").replace(">", "\\u003e").replace("&", "\\u0026")


def _checked_bundle() -> str:
    """The vega bundle, verbatim. It is JavaScript, so it must never be text-substituted."""
    # the stub wrongly requires `snippet`; omitted, the bundle defines the vegaEmbed global
    bundle: str = vlc.javascript_bundle()  # type: ignore[call-arg]
    lowered = bundle.lower()
    if "</script" in lowered or "<!--" in lowered:
        raise RuntimeError(
            "The bundled Vega library contains text that would end its <script> block early, "
            "so the offline page cannot be written safely. Update vl-convert-python."
        )
    return bundle


def html_page(specs: dict[str, dict[str, Any]], title: str) -> str:
    divs = "\n".join(f'<div id="{html.escape(name)}" class="figure"></div>' for name in specs)
    options = _json_in_script({"actions": EMBED_ACTIONS})
    calls = "\n".join(
        f"vegaEmbed({_json_in_script('#' + name)}, {_json_in_script(spec)}, {options});"
        for name, spec in specs.items()
    )
    bundle = _checked_bundle()
    return (
        '<!doctype html>\n<html lang="en"><head><meta charset="utf-8">'
        f"<title>{html.escape(title)}</title>"
        "<style>body{font-family:Helvetica,Arial,sans-serif;margin:16px}"
        ".figure{margin-bottom:40px}</style></head><body>"
        f"<h1>{html.escape(title)}</h1>\n{divs}\n"
        f"<script>{bundle}</script>\n<script>{calls}</script>\n</body></html>\n"
    )


def _capped_lines(rows: list[dict[str, Any]], cap_text: str) -> list[str]:
    """Every value drawn at the cap, with its true value (spec §7)."""
    out = []
    for s in rows:
        if s["capped"]:
            out.append(f"  capped at {cap_text}: {s['where']} has {s['cn_text']} copies")
        for allele in ("major", "minor"):
            if s.get(f"capped_{allele}"):
                out.append(
                    f"  capped at {cap_text}: {s['where']} has {s[f'{allele}_text']} "
                    f"{allele}-allele copies"
                )
    return out


def _notes(t: D.FigureTables, opts: Options) -> str:
    cap_text = display("copy_number", opts["fig.cn_cap"])
    lines = [f"Figures for {t.header['sample']}", t.header["quality"]]
    if t.header["quality"] != verdict_line(None):
        lines.append(not_run_line())
    lines.append("")
    lines.append("Figure 1 - genome-wide copy number")
    lines += _capped_lines(t.segments, cap_text) or ["  no value above the copy-number cap"]
    lines.append(f"  {t.colour_rule}")
    if C.shows_allele_track(t, opts):
        lines.append(f"  {C.ALLELE_KEY}")
    if C.short_focal_segments(t, opts):
        lines.append(f"  {C.SHORT_SEGMENT_NOTE}")
    if t.undrawn_segments:
        lines.append(f"  {t.undrawn_segments}")
    arms = t.arms
    lines += ["", "Figure 2 - chromosome-arm calls"]
    if isinstance(arms, D.Gap):
        lines.append(f"  {arms.message}")
    elif not (drawn := sum(a["chromosome"] in t.chromosomes for a in arms)):
        lines.append(f"  {C.NO_ARMS}")
    else:
        lines += [f"  {drawn} arms drawn", f"  {D.ARM_TEXT_NOTE}"]
    lines += ["", f"Figure 3 - amplified and deleted regions ({t.regions_validation})"]
    regions, genes = t.regions, t.genes
    if isinstance(regions, D.Gap):
        lines.append(f"  {regions.message}")
    elif not regions:
        lines.append(f"  {C.no_regions_text(t)}")
    else:
        lines += [f"  {r['region_id']}: {r['title']}; genes: {r['genes']}" for r in regions]
        if t.regions_undrawn:
            lines.append(f"  {C.regions_undrawn_note(t)}")
    if isinstance(genes, D.Gap):
        lines.append(f"  {genes.message}")
    else:
        lines.append(f"  Genes marked (fig.genes = {opts['fig.genes']}): {len(genes)}")
        lines += [f"    {g['tooltip']}" for g in genes]
    if t.window is not None and t.zoom is not None:
        lines += ["", f"Figure 4 - {t.window.title}", f"  {t.colour_rule}"]
        lines += _capped_lines(t.zoom["segments"], cap_text)
        lines += [f"  {r['region_id']}: {r['title']}" for r in t.zoom["regions"]]
        lines += [f"  {g['tooltip']}" for g in t.zoom["genes"]]
    lines += ["", "Figure 5 - evolution path"]
    if isinstance(t.evolution, D.Gap):
        lines.append(f"  {t.evolution.message}")
    else:
        lines += [f"  {evolution_line(t.evolution)}"]
        lines += [f"  {n}" for n in evolution_notes(t.evolution)]
        lines.append(f"  {RESEARCH_LINE}")
    lines += ["", "Figure 6 - evolution map"]
    gap = C.map_gap(t.evolution)
    if gap is not None:
        lines.append(f"  {gap.message}")
    else:
        assert not isinstance(t.evolution, D.Gap) and t.evolution.departures is not None
        lines.append(f"  {C.map_caption(t.evolution.departures)}")
        lines += [f"  {n}" for n in C.map_note_lines(t.evolution)]
    lines += _panel_notes(t)
    if t.subclonal is not None and t.subclonal.snv_ccfs:
        lines += ["", "Figure 9 - SNV cancer-cell fractions", f"  {HISTOGRAM_CAPTION}"]
    return "\n".join(lines) + "\n"


def _panel_notes(t: D.FigureTables) -> list[str]:
    """notes.txt for figures 7 and 8 (the TCGA type comparison)."""
    panel = t.panel
    lines = ["", "Figure 7 - arm gains and losses against the tumour's baseline"]
    if not isinstance(panel, TypePanel):
        message = panel.message if isinstance(panel, D.Gap) else C.NO_BASELINE
        return [*lines, f"  {message}", "", "Figure 8 - TCGA type comparison", f"  {message}"]
    extra = [f"  {panel_source(panel)}"] + ([f"  {PANEL_QC_NOTE}"] if t.qc_failed else [])
    if panel.baseline is None:
        lines.append(f"  {C.NO_BASELINE}")
    else:
        lines += [f"  {C.arm_bars_note(panel.baseline)}", *extra]
        rows = C.arm_bar_rows(panel, t.chromosomes)
        lines += [f"  {r['tooltip']}" for r in rows] or [f"  {C.NO_ARMS}"]
    lines += ["", f"Figure 8 - {panel_heading(panel)}", *extra]
    lines += [f"  {r['text']} ({r['badge']})" for r in panel_rows(panel)]
    lines += [f"  {doubling_line(panel)}", f"  {departures_line(panel)}"]
    return lines


def write_folder(
    folder: Path,
    specs: dict[str, dict[str, Any]],
    title: str,
    notes: str,
    source: Path,
    onca_version: str,
    opts: Options,
    formats: Sequence[str],
    extra: Mapping[str, object],
) -> RenderReport:
    """Write one figures folder atomically: the offline page, each chart's specification and
    exports, notes.txt and the figures.json manifest (which marks the folder as Onca's)."""
    unknown = [f for f in formats if f not in FORMATS]
    if unknown:
        raise ValueError(
            f"Unknown figure format {unknown[0]!r}. Choose from: {', '.join(FORMATS)}."
        )
    check_replaceable(folder)
    written: list[str] = []
    failed: list[str] = []
    scale = float(opts["fig.png_scale"])  # type: ignore[arg-type]

    def fill(tmp: Path) -> None:
        written.clear()
        failed.clear()

        def put(name: str, payload: str | bytes) -> None:
            path = tmp / name
            try:
                if isinstance(payload, bytes):
                    path.write_bytes(payload)
                else:
                    path.write_text(payload, encoding="utf-8")
            except BaseException:
                path.unlink(missing_ok=True)  # never leave a half-written, unlisted file
                raise
            written.append(name)

        put("index.html", html_page(specs, title))
        for name, spec in specs.items():
            put(f"{name}.vl.json", json.dumps(spec, indent=2) + "\n")
            for fmt in formats:
                try:
                    if fmt == "svg":
                        put(f"{name}.svg", vlc.vegalite_to_svg(spec))
                    elif fmt == "png":
                        put(f"{name}.png", vlc.vegalite_to_png(spec, scale=scale))
                    elif fmt == "pdf":
                        put(f"{name}.pdf", vlc.vegalite_to_pdf(spec))
                except (ValueError, RuntimeError, OSError) as exc:
                    failed.append(f"{name}.{fmt}: {exc}")
        put("notes.txt", notes)
        manifest = {
            "schema_version": "1",
            "onca_version": onca_version,
            "created_at": datetime.now(UTC).isoformat(timespec="seconds"),
            "results_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
            "options": {k: list(v) if isinstance(v, tuple) else v for k, v in opts.items()},
            **extra,
            "files": sorted([*written, "figures.json"]),
            "failed": failed,
        }
        (tmp / "figures.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    folder = write_directory(folder, fill)
    return RenderReport(folder, sorted([*written, "figures.json"]), list(failed))


def write_figures(
    t: D.FigureTables,
    opts: Options,
    results_path: Path,
    formats: Sequence[str],
    *,
    folder: Path | None = None,
    only: Collection[str] | None = None,
) -> RenderReport:
    charts = build_charts(t, opts)
    return write_folder(
        folder if folder is not None else results_path.parent / "figures",
        {name: chart.to_dict() for name, chart in charts.items() if only is None or name in only},
        f"Onca figures - {t.header['sample']}",
        _notes(t, opts),
        results_path,
        t.header["onca_version"],
        opts,
        formats,
        {"zoom": t.window.title if t.window else None},
    )


def _comparison_notes(t: CD.ComparisonTables, opts: Options) -> str:
    cap_text = display("copy_number", opts["fig.cn_cap"])
    lines = [f"Comparison figures for {', '.join(t.labels)}", t.relationship, ""]
    lines += [f"Note: {c}" for c in t.caveats]
    lines += t.quality
    lines += ["", "Figure 1 - copy number of each tumour"]
    for label in t.labels:
        capped = _capped_lines(t.per_tumour[label].segments, cap_text)
        lines += [f"  {label}:"] + (capped or ["    no value above the copy-number cap"])
    lines += ["", "Figure 2 - chromosome-arm calls compared"]
    lines += [f"  {r['tooltip']}" for r in t.arms if r["differs"]] or ["  no arm call differs"]
    lines += ["", "Figure 3 - amplified and deleted regions compared"]
    if t.regions:
        lines += [
            f"  Regions not assessed in {k}: {why}" for k, why in t.regions_unassessed.items()
        ]
        lines += [f"  {x}" for x in CC.regions_undrawn_lines(t)]
    lines += [f"  {r['tooltip']}" for r in t.regions] or [f"  {CC.regions_gap_text(t)}"]
    lines += [f"  {g['tooltip']}" for g in t.genes]
    if t.difference:
        lines += ["", f"Figure 4 - {CC.DIFFERENCE_TITLE}", f"  {CC.DIFFERENCE_NOTE}"]
    lines += ["", "Figure 5 - evolution maps"]
    for label in t.labels:
        ev = t.per_tumour[label].evolution
        gap = C.map_gap(ev)
        if gap is not None:
            lines.append(f"  {label}: {gap.message}")
        else:
            assert not isinstance(ev, D.Gap) and ev.departures is not None
            lines.append(f"  {label}: {C.map_caption(ev.departures)}")
            lines += [f"    {n}" for n in C.map_note_lines(ev)]
    lines += ["", f"Figure 6 - {CC.ARM_BARS_COMPARE_TITLE}"]
    for label in t.labels:
        panel = t.per_tumour[label].panel
        if isinstance(panel, TypePanel) and panel.baseline is not None:
            lines.append(f"  {label}: {C.arm_bars_note(panel.baseline)}")
        elif isinstance(panel, D.Gap):
            lines.append(f"  {label}: {panel.message}")
        else:
            lines.append(f"  {label}: {C.NO_BASELINE}")
    return "\n".join(lines) + "\n"


def write_comparison_figures(
    t: CD.ComparisonTables,
    opts: Options,
    comparison_path: Path,
    formats: Sequence[str],
    *,
    folder: Path | None = None,
    only: Collection[str] | None = None,
) -> RenderReport:
    charts = CC.build_comparison_charts(t, opts)
    return write_folder(
        folder if folder is not None else comparison_path.parent / "figures",
        {name: chart.to_dict() for name, chart in charts.items() if only is None or name in only},
        f"Onca comparison - {', '.join(t.labels)}",
        _comparison_notes(t, opts),
        comparison_path,
        t.onca_version,
        opts,
        formats,
        {"comparison": list(t.labels), "baseline": t.baseline},
    )
