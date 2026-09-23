"""Command-line interface. Research use only."""

from __future__ import annotations

from pathlib import Path
from typing import Annotated

import typer

from onca.analysis import run_analysis
from onca.config import data_dir, data_dir_warnings
from onca.errors import InputError
from onca.genome import parse_build
from onca.ingest.formats import load_profile
from onca.reference.fetch import fetch_ascat
from onca.results import write_results
from onca.tools.registry import default_tools

app = typer.Typer(help="Onca — genome instability and tumour evolution (research use only).")
reference_app = typer.Typer(help="Reference cohort data.")
app.add_typer(reference_app, name="reference")


@app.callback()
def main() -> None:
    """Onca command-line interface."""


@app.command()
def analyse(
    segments: Annotated[Path, typer.Argument(exists=True, dir_okay=False, readable=True)],
    build: Annotated[str, typer.Option(help="hg19/GRCh37 or hg38/GRCh38")],
    cancer_type: Annotated[str, typer.Option(help="TCGA study code, e.g. BRCA, PRAD")],
    out: Annotated[Path, typer.Option(help="Output directory")],
    sample: Annotated[
        str | None, typer.Option(help="Sample to analyse in a multi-sample file")
    ] = None,
    purity: Annotated[float | None, typer.Option(help="Tumour purity (0-1]")] = None,
    ploidy: Annotated[float | None, typer.Option(help="Ploidy reported by your caller")] = None,
) -> None:
    """Analyse one tumour's copy-number segments."""
    try:
        profile = load_profile(segments, parse_build(build), sample, purity, ploidy)
    except (InputError, ValueError) as exc:
        typer.echo(f"Input problem: {exc}", err=False)
        for problem in getattr(exc, "problems", []):
            typer.echo(f"  - {problem}")
        raise typer.Exit(code=2) from exc

    tools = default_tools()
    results = run_analysis(profile, tools, cancer_type=cancer_type)
    out.mkdir(parents=True, exist_ok=True)
    write_results(results, out / "results.json")

    for item in results.capability.items:
        typer.echo(("✓ " if item.available else "✗ ") + item.message)
    for r in results.tool_results.values():
        typer.echo(f"[{r.status.value}] {r.title}: {r.summary or r.reason}")
    typer.echo(f"Results written to {out / 'results.json'}")


@reference_app.command("fetch")
def reference_fetch() -> None:
    """Download and verify the ASCAT TCGA reference release."""
    root = data_dir()
    for warning in data_dir_warnings(root):
        typer.echo(f"WARNING: {warning}")
    dest = fetch_ascat(root / "reference" / "raw" / "ascat_tcga_hg19")
    typer.echo(f"Reference data ready in {dest}")
