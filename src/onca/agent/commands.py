"""CLI commands for the agent layer: report, chat and the egress audit log (M1b §4.4, §5, §6)."""

from __future__ import annotations

import json
from datetime import date
from pathlib import Path
from typing import Annotated

import typer
from pydantic import ValidationError

from onca.agent.audit import AuditEntry, AuditLog, default_audit_dir
from onca.agent.chat import ChatSession, TurnResult, preview_note
from onca.agent.compare_chat import CompareError, is_comparison, load_chat_comparison
from onca.agent.egress import EgressBlocked, EgressGate
from onca.agent.model import AnthropicAdapter, ModelError, ModelRequest
from onca.agent.report import (
    REPORT_FILES,
    ReportAgent,
    ReportError,
    check_report_builds,
    is_onca_report,
    write_report,
)
from onca.agent.sessions import (
    SessionError,
    _Snapshot,
    comparison_session,
    single_session,
)
from onca.agent.sessions import load_matching_profile as load_matching_profile
from onca.evidence.bundle import EvidenceError
from onca.evidence.ensure import ensure_bundle
from onca.results import AnalysisResults, read_results

egress_app = typer.Typer(help="What Onca has sent to the language model.")

UNRECORDED = "sent (outcome not recorded)"


def _preview(request: ModelRequest) -> bool:
    typer.echo(json.dumps(request.model_dump(mode="json"), indent=2))
    if note := preview_note(request.messages):
        typer.echo(note)
    return typer.confirm("Send this to the model?", default=False)


def make_gate(preview: bool) -> EgressGate:
    return EgressGate(
        AnthropicAdapter(), AuditLog(default_audit_dir()), confirm=_preview if preview else None
    )


def unpaired_sent(entries: list[AuditEntry]) -> list[AuditEntry]:
    """ "sent" entries that no response entry points back to."""
    answered = {e.request_entry for e in entries if e.request_entry}
    return [e for e in entries if e.outcome == "sent" and e.id not in answered]


def _load_results(path: Path) -> AnalysisResults:
    """results.json, or a clean exit (code 1) if the file is not one."""
    try:
        return read_results(path)
    except (ValidationError, ValueError, OSError) as exc:
        typer.echo(f"This is not an Onca results.json: {path}", err=True)
        raise typer.Exit(code=1) from exc


def report_command(
    results_path: Annotated[Path, typer.Argument(exists=True, dir_okay=False, readable=True)],
    out: Annotated[
        Path | None, typer.Option(help="Output directory (default: next to results.json)")
    ] = None,
    preview: Annotated[
        bool, typer.Option(help="Show each request and confirm before sending")
    ] = False,
    input_file: Annotated[
        Path | None,
        typer.Option(
            "--input",
            exists=True,
            dir_okay=False,
            readable=True,
            help="The segments file results.json was made from (rebuilds missing or stale "
            "evidence)",
        ),
    ] = None,
) -> None:
    """Write a grounded report (report.md, report.json, report.html) for an analysis."""
    results = _load_results(results_path)
    # The report needs the evidence bundle, so it is found or rebuilt before anything is sent:
    # without one the command stops here, with no model call, no audit entry and no files.
    try:
        evidence = ensure_bundle(results_path, results, input_file)
    except EvidenceError as exc:
        typer.echo(f"Report not written: {exc}", err=True)
        raise typer.Exit(code=1) from exc
    except OSError as exc:
        typer.echo(f"Report not written: evidence could not be written ({exc}).", err=True)
        raise typer.Exit(code=1) from exc
    gate = make_gate(preview)
    gate.protect(str(results_path), str(results_path.resolve()), results_path.name)
    gate.withhold_imported(results_path)
    snap = _Snapshot(gate)
    target = out or results_path.parent
    own = [n for n in REPORT_FILES if (p := target / n).exists() and not is_onca_report(p)]
    if own:  # checked before the model call, so nothing is paid for or overwritten
        typer.echo(
            f"Report not written: {', '.join(own)} in {target} was not written by Onca. Move it, "
            "or choose another folder with --out.",
            err=True,
        )
        raise typer.Exit(1)
    # The bundle is local data: only its finding index is sent (as the chat sends it), and
    # the report's findings are built from it.
    try:
        check_report_builds(results, evidence)
        report = ReportAgent(gate).generate(results, evidence)
    except (ModelError, ReportError, EgressBlocked) as exc:
        typer.echo(f"Report not written: {exc}", err=True)
        raise typer.Exit(code=1) from exc
    except OSError as exc:
        typer.echo(f"Report not written: {snap.audit_failure(exc)}", err=True)
        raise typer.Exit(code=1) from exc
    try:
        md, js, html = write_report(report, results, target, evidence)
    except (OSError, ReportError) as exc:
        typer.echo(
            f"Report not written to {target}: {exc}. The model call was made and is in the "
            "audit log.",
            err=True,
        )
        raise typer.Exit(code=1) from exc
    typer.echo(
        f"Report written to {md} ({len(report.claims)} statements; {len(report.removed)} "
        f"removed by grounding checks; details in {js}; HTML in {html})."
    )


def print_turn(turn: TurnResult) -> None:
    for line in turn.lead:
        typer.echo(f"! {line}")
    for claim in turn.claims:
        typer.echo(f"* {claim.text}")
    for line in turn.closing:
        typer.echo(line)
    for removed in turn.removed:
        typer.echo(f"[removed: not grounded - {removed.reason}]")
    for note in turn.notes:
        typer.echo(f"Note: {note}")
    for line in turn.files:
        typer.echo(f"{line}")


def chat_command(
    results_path: Annotated[Path, typer.Argument(exists=True, dir_okay=False, readable=True)],
    inputs: Annotated[
        list[str] | None,
        typer.Option(
            "--input",
            help="The segments file results.json was made from (enables re-runs); for a "
            "comparison, LABEL=PATH once per tumour",
        ),
    ] = None,
    preview: Annotated[
        bool, typer.Option(help="Show each request and confirm before sending")
    ] = False,
) -> None:
    """Ask questions about an analysis or a comparison. Type 'exit' to finish."""
    from onca.cli import _load_reference

    if is_comparison(results_path):
        _comparison_chat(results_path, inputs or [], preview)
        return
    input_file: Path | None = None
    if inputs:
        if len(inputs) > 1:
            typer.echo(
                "Give --input once: the one segments file results.json was made from.", err=True
            )
            raise typer.Exit(code=2)
        input_file = Path(inputs[0])
        if not input_file.is_file():
            typer.echo(f"--input: no such file {input_file}.", err=True)
            raise typer.Exit(code=2)
    gate = make_gate(preview)
    try:
        setup = single_session(
            results_path, gate, input_file=input_file, reference=_load_reference()
        )
    except SessionError as exc:
        if exc.evidence_note is not None:
            typer.echo(exc.evidence_note)
        typer.echo(str(exc), err=True)
        raise typer.Exit(code=1) from exc
    if setup.evidence_note is not None:
        typer.echo(setup.evidence_note)
    intro = "Ask about this analysis (type 'exit' to finish)."
    if not setup.session.can_rerun:
        why_off = setup.rerun_off_reason or "start with --input <segments file> to enable them"
        intro += f" Re-runs are off: {why_off}."
    _chat_loop(setup.session, intro)


def _parse_inputs(items: list[str], labels: list[str]) -> dict[str, Path]:
    """--input LABEL=PATH items for a comparison chat; a bad item exits with code 2."""
    valid = ", ".join(labels)
    out: dict[str, Path] = {}
    for item in items:
        label, sep, rest = item.partition("=")
        if not sep or label not in labels:
            typer.echo(
                f"--input {item}: give LABEL=PATH with one of this comparison's labels: {valid}.",
                err=True,
            )
            raise typer.Exit(code=2)
        if label in out:
            typer.echo(f"--input: {label} is given more than once.", err=True)
            raise typer.Exit(code=2)
        path = Path(rest)
        if not path.is_file():
            typer.echo(f"--input {label}: no such file {path}.", err=True)
            raise typer.Exit(code=2)
        out[label] = path
    return out


def _comparison_chat(path: Path, inputs: list[str], preview: bool) -> None:
    """Chat over a comparison.json: tumours leave as letter keys, never as labels."""
    try:
        cf, tumours = load_chat_comparison(path)
    except CompareError as exc:
        typer.echo(str(exc), err=True)
        raise typer.Exit(code=1) from exc
    # The labels are needed to check --input (exit code 2) before the session is set up.
    files = _parse_inputs(inputs, [t.label for t in tumours])
    gate = make_gate(preview)
    try:
        setup = comparison_session(path, gate, inputs=files, loaded=(cf, tumours))
    except SessionError as exc:
        typer.echo(str(exc), err=True)
        raise typer.Exit(code=1) from exc
    typer.echo(setup.key_line)  # local only: labels are shown on screen, never sent
    intro = "Ask about this comparison (type 'exit' to finish)."
    if files:
        for line in setup.rerun_off:  # local only, like the key line
            typer.echo(line)
    else:
        intro += " Re-runs are off: start with --input LABEL=<segments file> to enable them."
    _chat_loop(setup.session, intro)


def _chat_loop(session: ChatSession, intro: str) -> None:
    gate = session.gate
    typer.echo(intro)
    while True:
        try:
            text = typer.prompt("you", prompt_suffix="> ")
        except (EOFError, typer.Abort):
            break
        if text.strip().lower() in {"exit", "quit"}:
            break
        snap = _Snapshot(gate)
        try:
            print_turn(session.ask(text))
        except EgressBlocked as exc:
            # Every EgressBlocked message already says that nothing was sent.
            typer.echo(str(exc))
        except ModelError as exc:
            typer.echo(f"Model problem: {exc}", err=True)
        except OSError as exc:
            typer.echo(f"Audit problem: {snap.audit_failure(exc)}", err=True)
        else:
            continue
        for line in session.last_local.files:  # made before the question failed
            typer.echo(line)


@egress_app.command("log")
def egress_log(
    day: Annotated[str | None, typer.Option("--date", help="YYYY-MM-DD (default: all)")] = None,
) -> None:
    """List what was sent to the model."""
    try:
        wanted = date.fromisoformat(day) if day else None
    except ValueError as exc:
        typer.echo(f"--date must look like 2026-01-31 ({exc}).", err=True)
        raise typer.Exit(code=2) from exc
    read = AuditLog(default_audit_dir()).read(wanted)
    if read.unreadable:
        typer.echo(
            f"WARNING: {read.unreadable} audit line(s) or file(s) could not be read and are "
            "not shown. The log may be incomplete.",
            err=True,
        )
    if not read.entries:
        typer.echo("No requests recorded.")
    unpaired = {e.id for e in unpaired_sent(read.entries)}
    for e in read.entries:
        outcome = UNRECORDED if e.id in unpaired else e.outcome
        typer.echo(
            f"{e.id}  {e.timestamp}  {e.command:<6} {outcome:<8} {e.model}  "
            f"in={e.input_tokens} out={e.output_tokens}" + (f"  ({e.reason})" if e.reason else "")
        )


@egress_app.command("show")
def egress_show(
    entry_id: Annotated[str, typer.Argument(help="Entry id from `onca egress log`")],
) -> None:
    """Print one audit entry in full: the content of the request and the response received."""
    entry = AuditLog(default_audit_dir()).get(entry_id)
    if entry is None:
        typer.echo(f"No audit entry {entry_id}.", err=True)
        raise typer.Exit(code=1)
    typer.echo(entry.model_dump_json(indent=2))
