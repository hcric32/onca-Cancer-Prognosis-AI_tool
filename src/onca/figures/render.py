"""Write figures/ next to results.json: one offline interactive page, static exports, the chart
specifications, notes and a manifest (figures spec §4). The page loads nothing from the network
and the vega-embed menu cannot send a chart to the online Vega editor (spec §8)."""

from __future__ import annotations

import hashlib
import html
import json
from collections.abc import Sequence
from dataclasses import dataclass, field
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import vl_convert as vlc

from onca.atomic import write_directory
from onca.figures import charts as C
from onca.figures import data as D
from onca.figures.options import Options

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


def build_charts(inp: D.FigureInput, opts: Options, window: D.Window | None) -> dict[str, C.Chart]:
    out = {
        "fig1": C.copy_number_chart(inp, opts),
        "fig2": C.arm_map_chart(inp, opts),
        "fig3": C.regions_chart(inp, opts),
    }
    if window is not None:
        out["fig4"] = C.zoom_chart(inp, window, opts)
    return out


def _script_safe(text: str) -> str:
    """Text placed inside <script> must not close the tag or open an HTML comment early."""
    return text.replace("</", "<\\/").replace("<!--", "<\\!--")


def html_page(specs: dict[str, dict[str, Any]], title: str) -> str:
    divs = "\n".join(f'<div id="{html.escape(name)}" class="figure"></div>' for name in specs)
    options = json.dumps({"actions": EMBED_ACTIONS})
    calls = "\n".join(
        f"vegaEmbed({json.dumps('#' + name)}, {_script_safe(json.dumps(spec))}, {options});"
        for name, spec in specs.items()
    )
    # the stub wrongly requires `snippet`; omitted, the bundle defines the vegaEmbed global
    bundle = _script_safe(vlc.javascript_bundle())  # type: ignore[call-arg]
    return (
        '<!doctype html>\n<html lang="en"><head><meta charset="utf-8">'
        f"<title>{html.escape(title)}</title>"
        "<style>body{font-family:Helvetica,Arial,sans-serif;margin:16px}"
        ".figure{margin-bottom:40px}</style></head><body>"
        f"<h1>{html.escape(title)}</h1>\n{divs}\n"
        f"<script>{bundle}</script>\n<script>{calls}</script>\n</body></html>\n"
    )


def _notes(inp: D.FigureInput, opts: Options, window: D.Window | None) -> str:
    lines = [f"Figures for {inp.results.sample_label}", ""]
    capped = [s for s in D.segment_rows(inp, opts) if s["capped"]]
    lines.append("Figure 1 - genome-wide copy number")
    lines += [
        f"  capped at {opts['fig.cn_cap']}: {s['where']} has {s['cn_text']} copies" for s in capped
    ] or ["  no segment above the copy-number cap"]
    lines.append(f"  {D.COLOUR_RULE}")
    arms = D.arm_rows(inp)
    lines += [
        "",
        "Figure 2 - chromosome-arm calls",
        f"  {arms.message}" if isinstance(arms, D.Gap) else f"  {len(arms)} arms drawn",
    ]
    lines += ["", f"Figure 3 - amplified and deleted regions ({C.regions_validation(inp)})"]
    regions = D.region_rows(inp, opts)
    genes = D.gene_rows(inp, opts)
    if isinstance(regions, D.Gap):
        lines.append(f"  {regions.message}")
    elif not regions:
        lines.append(f"  {C.NO_REGIONS}")
    else:
        lines += [f"  {r['region_id']}: {r['title']}; genes: {r['genes']}" for r in regions]
    if isinstance(genes, D.Gap):
        lines.append(f"  {genes.message}")
    if window is not None:
        zoom_genes = D.zoom_rows(inp, window, opts)["genes"]
        lines += ["", f"Figure 4 - {window.title}", f"  {D.COLOUR_RULE}"]
        lines += [f"  {g['tooltip']}" for g in zoom_genes]
    return "\n".join(lines) + "\n"


def write_figures(
    inp: D.FigureInput,
    opts: Options,
    results_path: Path,
    window: D.Window | None,
    formats: Sequence[str],
) -> RenderReport:
    charts = build_charts(inp, opts, window)
    specs = {name: chart.to_dict() for name, chart in charts.items()}
    written: list[str] = []
    failed: list[str] = []
    scale = float(opts["fig.png_scale"])  # type: ignore[arg-type]

    def fill(tmp: Path) -> None:
        written.clear()
        failed.clear()

        def put(name: str, payload: str | bytes) -> None:
            path = tmp / name
            if isinstance(payload, bytes):
                path.write_bytes(payload)
            else:
                path.write_text(payload, encoding="utf-8")
            written.append(name)

        title = f"Onca figures - {inp.results.sample_label}"
        put("index.html", html_page(specs, title))
        for name, spec in specs.items():
            put(f"{name}.vl.json", json.dumps(spec, indent=2) + "\n")
            for fmt in formats:
                try:
                    if fmt == "svg":
                        put(f"{name}.svg", vlc.vegalite_to_svg(spec))
                    elif fmt == "png":
                        put(f"{name}.png", vlc.vegalite_to_png(spec, scale=scale))
                    else:
                        put(f"{name}.pdf", vlc.vegalite_to_pdf(spec))
                except (ValueError, RuntimeError, OSError) as exc:
                    failed.append(f"{name}.{fmt}: {exc}")
        put("notes.txt", _notes(inp, opts, window))
        manifest = {
            "schema_version": "1",
            "onca_version": inp.results.onca_version,
            "created_at": datetime.now(UTC).isoformat(timespec="seconds"),
            "results_sha256": hashlib.sha256(results_path.read_bytes()).hexdigest(),
            "options": {k: list(v) if isinstance(v, tuple) else v for k, v in opts.items()},
            "zoom": window.title if window else None,
            "files": sorted([*written, "figures.json"]),
            "failed": failed,
        }
        (tmp / "figures.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    folder = write_directory(results_path.parent / "figures", fill)
    return RenderReport(folder, sorted([*written, "figures.json"]), list(failed))
