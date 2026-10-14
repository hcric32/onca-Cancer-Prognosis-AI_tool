"""CLI: `onca compare` (comparison spec §3). Local only; nothing here builds a model request."""

from __future__ import annotations

from pathlib import Path
from typing import Annotated

import typer

from onca.compare.output import (
    build_comparison,
    check_out,
    comparison_tables,
    summary_text,
    write_comparison,
)
from onca.compare.tumourset import CompareError, load_set_file, load_tumour_set, parse_specs
from onca.config import location_warnings
from onca.params import ParamError, parse_set, resolve_compare_params


def compare_command(
    tumours: Annotated[
        list[str],
        typer.Argument(
            help="Two or more results.json files (optionally label=path), or one tumour-set "
            ".toml file"
        ),
    ],
    out: Annotated[Path, typer.Option(help="Folder for comparison.json and its tables")],
    baseline: Annotated[
        str | None, typer.Option(help="Label of the tumour the others are compared with")
    ] = None,
    related: Annotated[
        bool, typer.Option("--related", help="Declare that the tumours come from one patient")
    ] = False,
    set_: Annotated[
        list[str] | None,
        typer.Option("--set", help="Comparison parameter, e.g. compare.region_overlap=0.6"),
    ] = None,
) -> None:
    """Compare two or more analysed tumours call by call."""
    for warning in location_warnings(out):
        typer.echo(f"WARNING: {warning}", err=True)
    try:
        params = resolve_compare_params(parse_set(set_ or []))
        set_file: Path | None = None
        if len(tumours) == 1 and tumours[0].lower().endswith(".toml"):
            set_file = Path(tumours[0])
            specs, file_baseline, file_related = load_set_file(set_file)
            baseline = baseline or file_baseline
            related = related or file_related
        else:
            specs = parse_specs(tumours)
        ts = load_tumour_set(specs, baseline, related)
        cf = build_comparison(ts, params)
        check_out(cf, out, set_file)  # before the tables are built, so a refusal is quick
        path = write_comparison(cf, comparison_tables(cf, ts), out, set_file)
    except (CompareError, ParamError) as exc:
        typer.echo(f"Not compared: {exc}", err=True)
        raise typer.Exit(code=2) from exc
    except OSError as exc:
        typer.echo(f"Comparison not written: {exc}", err=True)
        raise typer.Exit(code=1) from exc
    typer.echo(summary_text(cf))
    typer.echo(f"Comparison written to {path}")
    typer.echo(f"Figures: onca plot {path}")
