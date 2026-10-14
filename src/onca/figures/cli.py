"""CLI for figures: `onca plot` and `onca figures options` (figures spec §4-§6)."""

from __future__ import annotations

import re
from pathlib import Path
from typing import Annotated

import typer

from onca.figures.compare_data import (
    comparison_chromosome,
    comparison_tables,
    is_comparison,
    load_comparison_input,
)
from onca.figures.data import (
    FigureError,
    figure_tables,
    load_figure_input,
    parse_zoom,
    zoom_window,
)
from onca.figures.options import (
    OPTIONS,
    OptionError,
    load_style_file,
    parse_option_set,
    resolve_options,
)
from onca.figures.render import FORMATS, write_comparison_figures, write_figures
from onca.figures.theme import DEFAULTS

figures_app = typer.Typer(help="Figures drawn from the evidence behind each finding.")

_ALLOWED_BY_KIND = {
    "colour": "#rrggbb",
    "flag": "true or false",
    "text": "plain text",
    "chromosomes": "e.g. 1-22,X",
}


def _formats(text: str) -> tuple[str, ...]:
    if text.strip().lower() == "none":
        return ()
    wanted = [f.strip().lower() for f in text.split(",") if f.strip()]
    bad = [f for f in wanted if f not in FORMATS]
    if bad or not wanted:
        raise OptionError(
            [
                "--format must be a comma-separated list of svg, png, pdf or none "
                f"(got {', '.join(bad) if bad else 'nothing'})"
            ]
        )
    return tuple(f for f in FORMATS if f in wanted)


def _zoom_words(text: str) -> list[str]:
    # Split on whitespace and ":" only: region ids contain "-".
    return [w for w in re.split(r"[\s:]+", text.strip()) if w]


OPEN_FILE_HINT = "If a figure file is open in another program, close it and try again."


def plot_command(
    results_path: Annotated[Path, typer.Argument(exists=True, dir_okay=False, readable=True)],
    zoom: Annotated[
        str | None,
        typer.Option("--zoom", help="Zoom figure: chr11, or region:<id> (or 'region <id>')"),
    ] = None,
    formats: Annotated[
        str, typer.Option("--format", help="Exports: any of svg,png,pdf, or none")
    ] = "svg,png,pdf",
    set_items: Annotated[
        list[str] | None, typer.Option("--set", help="Figure option, e.g. fig.cn_cap=6")
    ] = None,
    style: Annotated[
        Path | None,
        typer.Option("--style", exists=True, dir_okay=False, help="House-style TOML file"),
    ] = None,
) -> None:
    """Draw the figures for an analysis, or for a comparison, into a figures/ folder next to the
    file."""
    comparison = is_comparison(results_path)
    try:
        overrides = parse_option_set(set_items or [])
        if comparison and zoom is not None:
            overrides["fig.chromosomes"] = comparison_chromosome(zoom)
        opts = resolve_options(load_style_file(style) if style else {}, overrides)
        fmts = _formats(formats)
        if comparison:
            ctables = comparison_tables(load_comparison_input(results_path, opts), opts)
        else:
            inp = load_figure_input(results_path)
            window = zoom_window(inp, parse_zoom(_zoom_words(zoom))) if zoom is not None else None
            tables = figure_tables(inp, opts, window)
    except OptionError as exc:
        for p in exc.problems:
            typer.echo(f"Figures not drawn: {p}", err=True)
        raise typer.Exit(code=1) from exc
    except FigureError as exc:
        typer.echo(f"Figures not drawn: {exc}", err=True)
        raise typer.Exit(code=1) from exc
    # Drawing reads only the converted tables, so any other exception here is a fault in
    # Onca, not damaged evidence, and is left to surface as one.
    try:
        report = (
            write_comparison_figures(ctables, opts, results_path, fmts)
            if comparison
            else write_figures(tables, opts, results_path, fmts)
        )
    except FigureError as exc:  # a figures/ folder that onca plot did not make
        typer.echo(f"Figures not written: {exc}", err=True)
        raise typer.Exit(code=1) from exc
    except OSError as exc:
        typer.echo(f"Figures not written: {exc}. {OPEN_FILE_HINT}", err=True)
        raise typer.Exit(code=1) from exc
    except RuntimeError as exc:
        typer.echo(f"Figures not written: {exc}", err=True)
        raise typer.Exit(code=1) from exc
    typer.echo(f"Figures written to {report.folder}")
    typer.echo(f"Open {report.folder / 'index.html'} in a browser")
    for f in report.failed:
        typer.echo(f"Not written: {f}", err=True)
    if report.failed:
        raise typer.Exit(code=1)


@figures_app.command("options")
def figures_options() -> None:
    """List every figure option with its default and allowed values."""
    for spec in OPTIONS.values():
        allowed = (
            f"{spec.minimum:g} to {spec.maximum:g}"
            if spec.minimum is not None and spec.maximum is not None
            else ", ".join(spec.choices)
            if spec.choices
            else _ALLOWED_BY_KIND.get(spec.kind, spec.kind)
        )
        typer.echo(f"{spec.key} = {DEFAULTS[spec.key]}  [{allowed}]")
        typer.echo(f"    {spec.meaning}.")
