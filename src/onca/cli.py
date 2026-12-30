"""Command-line interface. Research use only.

Exit codes: 0 success (skipped tools are fine), 1 a tool FAILED or a command could not run,
2 the user's input cannot be used as supplied.
"""

from __future__ import annotations

import json
import logging
import os
import shutil
import uuid
from datetime import datetime
from enum import StrEnum
from pathlib import Path
from typing import Annotated

import typer

from onca import __version__
from onca.agent.commands import chat_command, egress_app, report_command
from onca.agent.report import REPORT_FILES, is_onca_report
from onca.compare.cli import compare_command
from onca.config import data_dir, location_warnings, private_dir
from onca.demo import demo_profile
from onca.errors import InputError, ReferenceDataError
from onca.evidence.build import run_analysis_with_evidence
from onca.evidence.bundle import write_bundle
from onca.evidence.cli import evidence_app, explain_command, params_app
from onca.evidence.model import EvidenceBundle
from onca.evolution.display import (
    DIFFERS_UNAVAILABLE,
    differs_cli_line,
    evolution_line,
    evolution_notes,
)
from onca.figures.cli import figures_app, plot_command
from onca.figures.render import made_by_onca
from onca.formatting import (
    custom_params_note,
    licence_line,
    purity_problem,
    reference_line,
    tool_status_line,
)
from onca.genome import parse_build
from onca.how_common_display import CLI_LINE
from onca.ingest.annotated import read_annotated
from onca.ingest.formats import load_profile
from onca.ingest.mutations import read_mutations
from onca.params import ParamError, load_params_file, parse_set, resolve_user_params
from onca.qc import not_run_line, purity_note_lines, verdict_line
from onca.reference.build import build_reference
from onca.reference.fetch import fetch_ascat, fetch_pancanatlas
from onca.reference.store import (
    ReferenceStore,
    load_default_reference,
    unknown_cancer_type_warning,
)
from onca.results import AnalysisResults, write_results
from onca.subclonal_display import cli_line as subclonal_cli_line
from onca.subclonal_display import cli_notes as subclonal_cli_notes
from onca.tools.base import ToolStatus
from onca.tools.cin_signatures import DrewsBackend
from onca.tools.registry import default_tools
from onca.two_hit_display import cli_line as two_hit_cli_line
from onca.type_panel_compute import reference_label
from onca.type_panel_display import cli_line as type_panel_cli_line
from onca.type_panel_display import old_reference_comparisons
from onca.validation_wording import PREDATES_LABELS, saved_before_labels

app = typer.Typer(help="Onca — genome instability and tumour evolution (research use only).")
reference_app = typer.Typer(help="Reference cohort data.")
app.add_typer(reference_app, name="reference")
validation_app = typer.Typer(help="Validation data (TCGA PanCanAtlas).")
app.add_typer(validation_app, name="validation")
app.command("report")(report_command)
app.command("chat")(chat_command)
app.add_typer(egress_app, name="egress")
app.add_typer(params_app, name="params")
app.add_typer(evidence_app, name="evidence")
app.command("explain")(explain_command)
app.command("plot")(plot_command)
app.command("compare")(compare_command)
app.add_typer(figures_app, name="figures")


class Assay(StrEnum):
    wgs = "wgs"
    exome = "exome"
    panel = "panel"
    not_stated = "not_stated"


def warn_about_location(path: Path) -> None:
    for warning in location_warnings(path):
        typer.echo(f"WARNING: {warning}", err=True)


def _version_callback(value: bool) -> None:
    if value:
        typer.echo(f"onca {__version__}")
        raise typer.Exit()


@app.callback()
def main(
    version: Annotated[
        bool,
        typer.Option(
            "--version",
            help="Show the Onca version and exit.",
            callback=_version_callback,
            is_eager=True,
        ),
    ] = False,
) -> None:
    """Onca command-line interface."""
    warn_about_location(data_dir())


def reference_dir() -> Path:
    return data_dir() / "reference" / "ascat_tcga_hg19"


def _input_problem(message: str, problems: list[str] | None = None) -> typer.Exit:
    typer.echo(f"Input problem: {message}", err=True)
    for problem in problems or []:
        typer.echo(f"  - {problem}", err=True)
    return typer.Exit(code=2)


def _check_purity(purity: float | None) -> None:
    if (message := purity_problem(purity)) is not None:
        raise _input_problem(message)


def _load_reference() -> ReferenceStore | None:
    try:
        return load_default_reference(reference_dir())
    except ReferenceDataError as exc:
        typer.echo(f"Reference problem: {exc}", err=True)
        raise typer.Exit(code=1) from exc


def _report(results: AnalysisResults, show_capability: bool) -> None:
    for note in results.ingest_notes:
        typer.echo(f"Note: {note}")
    typer.echo(verdict_line(results.qc))
    if results.qc is not None:
        for check in results.qc.checks:
            if check.status in ("warning", "failed"):
                typer.echo(f"  {check.sentence}")
        for note in purity_note_lines(results.qc):
            typer.echo(f"  {note}")
        typer.echo(not_run_line())
    typer.echo(evolution_line(results.evolution))
    if results.evolution is not None:
        for note in evolution_notes(results.evolution):
            typer.echo(f"  {note}")
        if (differs := differs_cli_line(results.evolution)) is not None:
            typer.echo(differs)
        elif results.evolution.status == "placed":  # saved before departures existed
            typer.echo(DIFFERS_UNAVAILABLE)
    if results.how_common is not None and results.how_common.status == "shown":
        typer.echo(CLI_LINE)
    if show_capability:
        for item in results.capability.items:
            typer.echo(("✓ " if item.available else "✗ ") + item.message)
    # The not-validated note and any validation caveat are already part of each summary.
    for r in results.tool_results.values():
        typer.echo(tool_status_line(r))
        for label in r.labels or []:
            typer.echo(f"    {label}")
    if saved_before_labels(results):
        typer.echo(PREDATES_LABELS)
    if (licence := licence_line(results)) is not None:
        typer.echo(licence)
    typer.echo(type_panel_cli_line(results))
    if results.mutations_given is True:  # no mutation file: stay quiet here
        typer.echo(subclonal_cli_line(results))
    for note in subclonal_cli_notes(results):
        typer.echo(note)
    typer.echo(two_hit_cli_line(results))
    for c in old_reference_comparisons(results):
        typer.echo(
            "  " + reference_line(c, " (see caveat above)", reference_label(results, c.feature))
        )


def _only_onca_figures(folder: Path) -> bool:
    """Whether a figures folder made by Onca holds nothing but the files its manifest lists."""
    try:
        listed = json.loads((folder / "figures.json").read_text(encoding="utf-8"))["files"]
        return all(p.name in listed for p in folder.iterdir())
    except (OSError, ValueError, TypeError):
        return False


def _set_aside_earlier_output(out: Path) -> None:
    """Onca's own report or figures already in the output folder describe an earlier analysis:
    move them into a subfolder and say so, or name them when they are not moved. Files Onca did
    not write stay where they are, and nothing is deleted."""
    stale = [p for n in REPORT_FILES if (p := out / n).is_file() and is_onca_report(p)]
    left: list[str] = []
    if made_by_onca(out / "figures"):
        if _only_onca_figures(out / "figures"):
            stale.append(out / "figures")
        else:
            left.append("figures")
    stamp = f"earlier-{datetime.now():%Y%m%dT%H%M%S}"
    aside, n = out / stamp, 1
    while aside.exists():
        n += 1
        aside = out / f"{stamp}-{n}"
    moved = []
    for path in stale:
        try:
            aside.mkdir(exist_ok=True)
            shutil.move(path, aside / path.name)
            moved.append(path.name)
        except OSError:
            left.append(path.name)
    if moved:
        typer.echo(f"Moved from an earlier analysis to {aside}: {', '.join(moved)}")
    elif aside.exists():
        aside.rmdir()
    if left:
        typer.echo(
            f"WARNING: {', '.join(left)} in {out} came from an earlier analysis and could not be "
            "moved, or also holds other files; what Onca wrote there does not describe the new "
            "results.",
            err=True,
        )


def _write_results_safely(results: AnalysisResults, path: Path) -> None:
    """Write under a temporary name first, so that a failure leaves the earlier results whole."""
    final = path.resolve()
    tmp = final.with_name(f".{final.name}.tmp-{uuid.uuid4().hex}")
    try:
        write_results(results, tmp)
        os.replace(tmp, final)
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise


def _finish(results: AnalysisResults, out: Path, bundle: EvidenceBundle) -> None:
    private_dir(out, exist_ok=True)
    _write_results_safely(results, out / "results.json")
    _set_aside_earlier_output(out)  # only now: a failed write must leave the folder as it was
    typer.echo(f"Results written to {out / 'results.json'}")
    try:
        path = write_bundle(bundle, out, out / "results.json")
        typer.echo(f"Evidence written to {path}")
        typer.echo(f"Figures: onca plot {out / 'results.json'}")
    except OSError as exc:
        typer.echo(
            f"Evidence not written ({exc}); results.json is complete. "
            "Run `onca evidence build` to retry.",
            err=True,
        )
    if any(r.status is ToolStatus.FAILED for r in results.tool_results.values()):
        raise typer.Exit(code=1)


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
    params_file: Annotated[
        Path | None,
        typer.Option(
            "--params",
            exists=True,
            dir_okay=False,
            help="TOML file of analysis parameters to change",
        ),
    ] = None,
    set_: Annotated[
        list[str] | None, typer.Option("--set", help="Change one parameter: key=value")
    ] = None,
    mutations: Annotated[
        Path | None,
        typer.Option(
            exists=True,
            dir_okay=False,
            readable=True,
            help="Somatic SNVs with read counts (MAF or VCF) for subclonal evidence",
        ),
    ] = None,
    mutation_sample: Annotated[
        str | None,
        typer.Option(help="Sample to read in a multi-sample mutation file (e.g. the tumour)"),
    ] = None,
    assay: Annotated[
        Assay, typer.Option(help="How the mutations were sequenced: wgs, exome or panel")
    ] = Assay.not_stated,
) -> None:
    """Analyse one tumour's copy-number segments."""
    warn_about_location(segments)
    warn_about_location(out)
    _check_purity(purity)
    try:
        raw = load_params_file(params_file) if params_file else {}
        raw |= parse_set(set_ or [])
        user_params = resolve_user_params(raw)
    except ParamError as exc:
        typer.echo(str(exc), err=True)
        raise typer.Exit(code=2) from exc
    if (custom := custom_params_note(user_params)) is not None:
        typer.echo(custom)
    try:
        profile = load_profile(segments, parse_build(build), sample, purity, ploidy)
    except InputError as exc:
        raise _input_problem(str(exc), exc.problems) from exc
    except ValueError as exc:
        raise _input_problem(str(exc)) from exc

    mutation_set = annotated = None
    if mutations is not None:
        warn_about_location(mutations)
        try:
            mutation_set = read_mutations(mutations, mutation_sample, build=profile.build)
        except InputError as exc:
            raise _input_problem(str(exc), exc.problems) from exc
        annotated = read_annotated(mutations, mutation_sample, build=profile.build)
        # Saved with the analysis notes, as the browser does; the report prints them.
        profile = profile.model_copy(
            update={"ingest_notes": [*profile.ingest_notes, *mutation_set.notes]}
        )
    elif mutation_sample is not None or assay is not Assay.not_stated:
        typer.echo("Note: --mutation-sample and --assay only apply with --mutations.", err=True)

    store = _load_reference()
    if store is None:
        typer.echo("Note: no reference cohort built; run `onca reference build` for comparisons.")
    results, bundle = run_analysis_with_evidence(
        profile,
        default_tools(),
        cancer_type=cancer_type,
        reference=store,
        params=user_params,
        mutations=mutation_set,
        annotated=annotated,
        assay=assay.value,
        user_purity=purity is not None,
    )
    if store is not None and results.cancer_type_in_reference is False:
        typer.echo(f"WARNING: {unknown_cancer_type_warning(cancer_type, store)}", err=True)
    _report(results, show_capability=True)
    _finish(results, out, bundle)


@reference_app.command("fetch")
def reference_fetch() -> None:
    """Download and verify the ASCAT TCGA reference release."""
    root = data_dir()
    dest = fetch_ascat(root / "reference" / "raw" / "ascat_tcga_hg19")
    typer.echo(f"Reference data ready in {dest}")


@validation_app.command("fetch")
def validation_fetch() -> None:
    """Download and verify the TCGA PanCanAtlas validation files."""
    dest = fetch_pancanatlas(data_dir() / "validation" / "pancanatlas")
    typer.echo(f"Validation data ready in {dest}")


@validation_app.command("fetch-pairs")
def validation_fetch_pairs(
    pairs: Annotated[
        Path | None,
        typer.Option(
            exists=True,
            dir_okay=False,
            help="The pair list (JSON); default: the committed list in this source checkout",
        ),
    ] = None,
) -> None:
    """Download and verify the pre-registered TCGA tumour pairs from the GDC."""
    from onca.reference.gdc_pairs import COMMITTED_PAIRS, fetch_pairs, load_picks

    if pairs is None:
        if not COMMITTED_PAIRS.is_file():
            typer.echo(
                f"Pairs not fetched: the committed pair list is not at {COMMITTED_PAIRS} (it "
                "ships with the source checkout). Give it with --pairs.",
                err=True,
            )
            raise typer.Exit(code=1)
        pairs = COMMITTED_PAIRS
    try:
        dest = fetch_pairs(load_picks(pairs), data_dir() / "validation" / "gdc_pairs")
    except ValueError as exc:
        typer.echo(f"Pairs not fetched: {exc}", err=True)
        raise typer.Exit(code=1) from exc
    typer.echo(f"Tumour pairs ready in {dest}")


@reference_app.command("build")
def reference_build(
    limit: Annotated[int | None, typer.Option(help="Only the first N cases (for testing)")] = None,
    skip_cin: Annotated[bool, typer.Option(help="Skip CIN signatures (no R needed)")] = False,
) -> None:
    """Compute reference distributions from the downloaded release."""
    logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
    backend = None if skip_cin else DrewsBackend()
    if backend is not None and not backend.available():
        typer.echo(f"{backend.unavailable_reason} Or pass --skip-cin.", err=True)
        raise typer.Exit(code=1)
    raw = data_dir() / "reference" / "raw" / "ascat_tcga_hg19"
    manifest = build_reference(raw, reference_dir(), backend, limit)
    typer.echo(
        f"Built reference for {manifest.n_cases} cases in {reference_dir()} "
        f"({manifest.n_dropped_qc} cases excluded by QC)"
    )


@app.command()
def demo(out: Annotated[Path, typer.Option(help="Output directory")]) -> None:
    """Analyse a public TCGA breast tumour to see what Onca produces."""
    warn_about_location(out)
    raw = data_dir() / "reference" / "raw" / "ascat_tcga_hg19"
    if not (raw / "summary.tsv").exists():
        typer.echo("Run `onca reference fetch` first.", err=True)
        raise typer.Exit(code=1)
    try:
        profile, cancer = demo_profile(raw)
    except InputError as exc:
        typer.echo(f"Cannot run the demo: {exc}", err=True)
        raise typer.Exit(code=1) from exc
    store = _load_reference()
    results, bundle = run_analysis_with_evidence(
        profile, default_tools(), cancer_type=cancer, reference=store
    )
    typer.echo(f"Demo tumour {profile.sample_label} ({cancer})")
    _report(results, show_capability=False)
    _finish(results, out, bundle)
    typer.echo(f"Next: onca report {out / 'results.json'}")
    segments = raw / "segments" / f"{profile.sample_label}.segments.txt"
    typer.echo(f"      onca chat {out / 'results.json'} --input {segments}")


@app.command()
def ui(
    port: Annotated[
        int | None, typer.Option(help="Port (default 8765, or the next free one)")
    ] = None,
    no_browser: Annotated[bool, typer.Option("--no-browser", help="Do not open a browser")] = False,
) -> None:
    """Open Onca's local browser interface (served on this computer only)."""
    from onca.ui.launch import serve

    serve(port, open_browser=not no_browser)
