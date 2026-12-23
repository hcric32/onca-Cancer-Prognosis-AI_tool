"""CLI for parameters, evidence bundles and explanations."""

from __future__ import annotations

from pathlib import Path
from typing import Annotated

import typer

from onca.agent.commands import _load_results, load_matching_profile
from onca.evidence.build import rebuild_evidence
from onca.evidence.bundle import EvidenceError, read_bundle, write_rebuilt_bundle
from onca.evidence.explain import format_finding, format_list, resolve_finding_id
from onca.params import COMPARE_PARAMS, PARAMS, number_text
from onca.subclonal.evidence import REASON_QC
from onca.tools.registry import default_tools

params_app = typer.Typer(help="Analysis parameters and their standard defaults.")
evidence_app = typer.Typer(help="Evidence bundles behind each finding.")


@params_app.command("show")
def params_show() -> None:
    """List every analysis parameter with its default, allowed range, units and source."""
    sections = (("", PARAMS), ("Comparison parameters (onca compare --set):", COMPARE_PARAMS))
    for heading, specs in sections:
        if heading:
            typer.echo("")
            typer.echo(heading)
        for s in specs.values():
            default, lo, hi = (number_text(x) for x in (s.default, s.minimum, s.maximum))
            typer.echo(f"{s.key} = {default}  [{lo} to {hi}] {s.units}")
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
        bundle = write_rebuilt_bundle(bundle, results_path, results)
    except EvidenceError as exc:
        typer.echo(f"Evidence not built: {exc}", err=True)
        raise typer.Exit(code=1) from exc
    except OSError as exc:
        typer.echo(f"Evidence not written: {exc}", err=True)
        raise typer.Exit(code=1) from exc
    typer.echo(f"Evidence written to {results_path.parent / 'evidence'}")
    s = results.subclonal
    joined = s is not None and s.purity_used is not None and REASON_QC not in s.reasons
    if s is not None and joined and s.n_snvs and not bundle.tables["snvs"]:
        typer.echo(
            "Note: snvs.csv is empty. This analysis used a mutations file, but its per-mutation "
            "rows were no longer in the evidence folder and a rebuild cannot recreate them. "
            "Re-run `onca analyse` with the mutations file to get them back."
        )


def explain_command(
    results_path: Annotated[Path, typer.Argument(exists=True, dir_okay=False, readable=True)],
    finding: Annotated[
        list[str] | None, typer.Argument(help="e.g. wgd | arm 17p | gene CCND1 | cin 3")
    ] = None,
    list_all: Annotated[bool, typer.Option("--list", help="List every finding")] = False,
    as_json: Annotated[bool, typer.Option("--json", help="Print the finding as JSON")] = False,
) -> None:
    """Show the evidence behind one finding."""
    try:
        bundle = read_bundle(results_path.parent / "evidence", results_path)
    except EvidenceError as exc:
        # Each kind (missing, mismatch, damaged) carries a plain message saying what to do.
        typer.echo(str(exc), err=True)
        raise typer.Exit(code=1) from exc
    if list_all or not finding:
        typer.echo(format_list(bundle))
        return
    fid = resolve_finding_id(finding)
    match = next((f for f in bundle.findings if f.id == fid), None)
    if match is None:
        typer.echo(
            f"No finding called {fid}. Run `onca explain {results_path} --list` to see them.",
            err=True,
        )
        raise typer.Exit(code=1)
    typer.echo(match.model_dump_json(indent=2) if as_json else format_finding(match, bundle))
