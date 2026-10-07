"""CLI for parameters, evidence bundles and explanations."""

from __future__ import annotations

import typer

from onca.params import PARAMS

params_app = typer.Typer(help="Analysis parameters and their standard defaults.")


@params_app.command("show")
def params_show() -> None:
    """List every analysis parameter with its default, allowed range, units and source."""
    for s in PARAMS.values():
        typer.echo(f"{s.key} = {s.default:g}  [{s.minimum:g} to {s.maximum:g}] {s.units}")
        typer.echo(f"    {s.meaning}. Source: {s.source}.")
