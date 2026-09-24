"""Command-line interface. Research use only."""

from __future__ import annotations

from pathlib import Path
from typing import Annotated

import typer

from onca.analysis import run_analysis
from onca.config import data_dir, location_warnings
from onca.demo import demo_profile
from onca.errors import InputError
from onca.genome import parse_build
from onca.ingest.formats import load_profile
from onca.reference.build import build_reference
from onca.reference.fetch import fetch_ascat
from onca.reference.store import ReferenceStore, unknown_cancer_type_warning
from onca.results import write_results
from onca.tools.cin_signatures import DrewsBackend
from onca.tools.registry import default_tools

app = typer.Typer(help="Onca — genome instability and tumour evolution (research use only).")
reference_app = typer.Typer(help="Reference cohort data.")
app.add_typer(reference_app, name="reference")


def warn_about_location(path: Path) -> None:
    for warning in location_warnings(path):
        typer.echo(f"WARNING: {warning}", err=True)


@app.callback()
def main() -> None:
    """Onca command-line interface."""
    warn_about_location(data_dir())


def reference_dir() -> Path:
    return data_dir() / "reference" / "ascat_tcga_hg19"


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
    warn_about_location(segments)
    warn_about_location(out)
    try:
        profile = load_profile(segments, parse_build(build), sample, purity, ploidy)
    except (InputError, ValueError) as exc:
        typer.echo(f"Input problem: {exc}", err=False)
        for problem in getattr(exc, "problems", []):
            typer.echo(f"  - {problem}")
        raise typer.Exit(code=2) from exc

    tools = default_tools()
    ref_dir = reference_dir()
    store = ReferenceStore.load(ref_dir) if (ref_dir / "manifest.json").exists() else None
    if store is None:
        typer.echo("Note: no reference cohort built; run `onca reference build` for comparisons.")
    results = run_analysis(profile, tools, cancer_type=cancer_type, reference=store)
    if store is not None and results.cancer_type_in_reference is False:
        typer.echo(f"WARNING: {unknown_cancer_type_warning(cancer_type, store)}", err=True)
    out.mkdir(parents=True, exist_ok=True)
    write_results(results, out / "results.json")

    for item in results.capability.items:
        typer.echo(("✓ " if item.available else "✗ ") + item.message)
    for r in results.tool_results.values():
        typer.echo(f"[{r.status.value}] {r.title}: {r.summary or r.reason}")
    for c in results.reference_comparisons:
        typer.echo(
            f"  {c.feature} = {c.value:g}: {c.percentile:.0f}th percentile of "
            f"{c.cancer_type} (n={c.cohort_size})"
        )
    typer.echo(f"Results written to {out / 'results.json'}")


@reference_app.command("fetch")
def reference_fetch() -> None:
    """Download and verify the ASCAT TCGA reference release."""
    root = data_dir()
    dest = fetch_ascat(root / "reference" / "raw" / "ascat_tcga_hg19")
    typer.echo(f"Reference data ready in {dest}")


@reference_app.command("build")
def reference_build(
    limit: Annotated[int | None, typer.Option(help="Only the first N cases (for testing)")] = None,
    skip_cin: Annotated[bool, typer.Option(help="Skip CIN signatures (no R needed)")] = False,
) -> None:
    """Compute reference distributions from the downloaded release."""
    raw = data_dir() / "reference" / "raw" / "ascat_tcga_hg19"
    manifest = build_reference(raw, reference_dir(), None if skip_cin else DrewsBackend(), limit)
    typer.echo(f"Built reference for {manifest.n_cases} cases in {reference_dir()}")


@app.command()
def demo(out: Annotated[Path, typer.Option(help="Output directory")]) -> None:
    """Analyse a public TCGA breast tumour to see what Onca produces."""
    warn_about_location(out)
    raw = data_dir() / "reference" / "raw" / "ascat_tcga_hg19"
    if not (raw / "summary.tsv").exists():
        typer.echo("Run `onca reference fetch` first.")
        raise typer.Exit(code=1)
    profile, cancer = demo_profile(raw)
    ref_dir = reference_dir()
    store = ReferenceStore.load(ref_dir) if (ref_dir / "manifest.json").exists() else None
    results = run_analysis(profile, default_tools(), cancer_type=cancer, reference=store)
    out.mkdir(parents=True, exist_ok=True)
    write_results(results, out / "results.json")
    typer.echo(f"Demo tumour {profile.sample_label} ({cancer})")
    for r in results.tool_results.values():
        typer.echo(f"[{r.status.value}] {r.title}: {r.summary or r.reason}")
    typer.echo(f"Results written to {out / 'results.json'}")
