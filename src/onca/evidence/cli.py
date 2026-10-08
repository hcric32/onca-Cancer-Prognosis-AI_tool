"""CLI for parameters, evidence bundles and explanations."""

from __future__ import annotations

from pathlib import Path
from typing import Annotated

import typer

from onca.agent.commands import _load_results, load_matching_profile
from onca.evidence.build import rebuild_evidence
from onca.evidence.bundle import EvidenceError, write_bundle
from onca.params import PARAMS
from onca.tools.registry import default_tools

params_app = typer.Typer(help="Analysis parameters and their standard defaults.")
evidence_app = typer.Typer(help="Evidence bundles behind each finding.")


@params_app.command("show")
def params_show() -> None:
    """List every analysis parameter with its default, allowed range, units and source."""
    for s in PARAMS.values():
        typer.echo(f"{s.key} = {s.default:g}  [{s.minimum:g} to {s.maximum:g}] {s.units}")
        typer.echo(f"    {s.meaning}. Source: {s.source}.")


@evidence_app.command("build")
def evidence_build(
    results_path: Annotated[Path, typer.Argument(exists=True, dir_okay=False, readable=True)],
    input_file: Annotated[
        Path,
        typer.Option(
            "--input", exists=True, dir_okay=False, help="The segments file that was analysed"
        ),
    ],
) -> None:
    """Rebuild the evidence bundle for an existing results.json."""
    results = _load_results(results_path)
    profile, reason = load_matching_profile(input_file, results)
    if profile is None:
        typer.echo(
            f"Evidence not built: the input file does not match the one analysed ({reason}). "
            "Pass the segments file that results.json was made from.",
            err=True,
        )
        raise typer.Exit(code=1)
    try:
        bundle = rebuild_evidence(results, profile, default_tools())
        path = write_bundle(bundle, results_path.parent, results_path)
    except EvidenceError as exc:
        typer.echo(f"Evidence not built: {exc}", err=True)
        raise typer.Exit(code=1) from exc
    except OSError as exc:
        typer.echo(f"Evidence not written: {exc}", err=True)
        raise typer.Exit(code=1) from exc
    typer.echo(f"Evidence written to {path}")
