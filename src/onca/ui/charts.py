"""Chart specifications for the page, built exactly as `onca plot` builds them."""

from __future__ import annotations

from pathlib import Path
from typing import Any

from onca.figures.cli import allowed_text
from onca.figures.compare_charts import build_comparison_charts
from onca.figures.compare_data import (
    ComparisonTables,
    comparison_chromosome,
    comparison_tables,
    load_comparison_input,
)
from onca.figures.data import (
    FigureTables,
    figure_tables,
    load_figure_input,
    parse_zoom,
    zoom_window,
    zoom_words,
)
from onca.figures.options import OPTIONS, Options, parse_option_set, resolve_options
from onca.figures.render import build_charts
from onca.figures.theme import DEFAULTS


def analysis_figure_tables(
    results_path: Path, zoom: str | None, settings: list[str]
) -> tuple[FigureTables, Options]:
    """The tables and options for an analysis; raises OptionError or FigureError."""
    opts = resolve_options({}, parse_option_set(settings))
    inp = load_figure_input(results_path)
    window = zoom_window(inp, parse_zoom(zoom_words(zoom))) if zoom else None
    return figure_tables(inp, opts, window), opts


def comparison_figure_tables(
    comparison_path: Path, zoom: str | None, settings: list[str]
) -> tuple[ComparisonTables, Options]:
    """The tables and options for a comparison; a zoom is one chromosome for every tumour."""
    overrides: dict[str, object] = dict(parse_option_set(settings))
    if zoom:
        overrides["fig.chromosomes"] = comparison_chromosome(zoom)
    opts = resolve_options({}, overrides)
    return comparison_tables(load_comparison_input(comparison_path, opts), opts), opts


def chart_specs(
    results_path: Path, zoom: str | None, settings: list[str]
) -> dict[str, dict[str, Any]]:
    tables, opts = analysis_figure_tables(results_path, zoom, settings)
    return {name: chart.to_dict() for name, chart in build_charts(tables, opts).items()}


def comparison_chart_specs(
    comparison_path: Path, zoom: str | None, settings: list[str]
) -> dict[str, dict[str, Any]]:
    tables, opts = comparison_figure_tables(comparison_path, zoom, settings)
    return {name: chart.to_dict() for name, chart in build_comparison_charts(tables, opts).items()}


def option_rows() -> list[dict[str, Any]]:
    """Every figure option as `onca figures options` lists it, plus its kind and choices."""
    return [
        {
            "key": spec.key,
            "default": DEFAULTS[spec.key],
            "allowed": allowed_text(spec),
            "meaning": spec.meaning,
            "kind": spec.kind,
            "choices": list(spec.choices),
        }
        for spec in OPTIONS.values()
    ]
