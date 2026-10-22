"""CLI commands for the agent layer: report, chat and the egress audit log (M1b §4.4, §5, §6)."""

from __future__ import annotations

import json
from datetime import date
from pathlib import Path
from typing import Annotated

import typer
from pydantic import ValidationError

from onca.agent.audit import AuditEntry, AuditLog, default_audit_dir
from onca.agent.chat import ChatSession, TurnResult
from onca.agent.compare_chat import (
    CompareError,
    ComparisonSession,
    is_comparison,
    key_line,
    load_chat_comparison,
)
from onca.agent.egress import EgressBlocked, EgressGate
from onca.agent.model import AnthropicAdapter, ModelError, ModelRequest
from onca.agent.report import ReportAgent, ReportError, write_report
from onca.errors import InputError
from onca.evidence.bundle import EvidenceError, read_bundle
from onca.evidence.model import EvidenceBundle
from onca.ingest.formats import load_profile
from onca.models import TumourProfile
from onca.results import AnalysisResults, read_results
from onca.tools.base import ToolStatus

egress_app = typer.Typer(help="What Onca has sent to the language model.")

UNRECORDED = "sent (outcome not recorded)"


def _preview(request: ModelRequest) -> bool:
    typer.echo(json.dumps(request.model_dump(mode="json"), indent=2))
    return typer.confirm("Send this to the model?", default=False)


def make_gate(preview: bool) -> EgressGate:
    return EgressGate(
        AnthropicAdapter(), AuditLog(default_audit_dir()), confirm=_preview if preview else None
    )


def _unpaired_sent(entries: list[AuditEntry]) -> list[AuditEntry]:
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


class _Snapshot:
    """The gate's counters at the start of a command or chat turn."""

    def __init__(self, gate: EgressGate) -> None:
        self.gate = gate
        self.sent = gate.requests_sent
        self.unrecorded = gate.unrecorded_outcomes

    def audit_failure(self, exc: OSError) -> str:
        """Say what is true about an audit-log failure: whether a request had gone out."""
        if self.gate.unrecorded_outcomes > self.unrecorded:
            return (
                f"The request was sent to the model, but its outcome could not be recorded in "
                f"the audit log ({exc}). Check `onca egress log`; the response was not used."
            )
        if self.gate.requests_sent > self.sent:
            return (
                "Earlier requests in this command were sent and recorded; the next one could "
                f"not be audited and was not sent ({exc})."
            )
        return f"The audit log could not be written ({exc}). Nothing was sent."


def _load_evidence(results_path: Path) -> EvidenceBundle | None:
    """The evidence bundle next to results.json, or None. A stale or damaged bundle is not
    used, with a note saying why; a missing one is left to the report's Evidence section."""
    try:
        return read_bundle(results_path.parent / "evidence", results_path)
    except EvidenceError as exc:
        if exc.kind != "missing":
            typer.echo(f"Note: evidence not used: {exc}", err=True)
        return None


def report_command(
    results_path: Annotated[Path, typer.Argument(exists=True, dir_okay=False, readable=True)],
    out: Annotated[
        Path | None, typer.Option(help="Output directory (default: next to results.json)")
    ] = None,
    preview: Annotated[
        bool, typer.Option(help="Show each request and confirm before sending")
    ] = False,
) -> None:
    """Write a grounded report (report.md, report.json) for an analysis."""
    results = _load_results(results_path)
    gate = make_gate(preview)
    gate.protect(str(results_path), str(results_path.resolve()), results_path.name)
    snap = _Snapshot(gate)
    try:
        report = ReportAgent(gate).generate(results)
    except (ModelError, ReportError, EgressBlocked) as exc:
        typer.echo(f"Report not written: {exc}", err=True)
        raise typer.Exit(code=1) from exc
    except OSError as exc:
        typer.echo(f"Report not written: {snap.audit_failure(exc)}", err=True)
        raise typer.Exit(code=1) from exc
    target = out or results_path.parent
    # The bundle is read only now, after every model request: it is local data and is used
    # only to render the report's Evidence section.
    evidence = _load_evidence(results_path)
    try:
        md, js = write_report(report, results, target, evidence)
    except OSError as exc:
        typer.echo(
            f"Report not written to {target}: {exc}. The model call was made and is in the "
            "audit log.",
            err=True,
        )
        raise typer.Exit(code=1) from exc
    typer.echo(
        f"Report written to {md} ({len(report.claims)} statements; {len(report.removed)} "
        f"removed by grounding checks; details in {js})."
    )


def load_matching_profile(
    path: Path, results: AnalysisResults
) -> tuple[TumourProfile | None, str | None]:
    """The input profile if it is the file results.json came from; otherwise None and why."""
    purity: float | None = None
    ploidy: float | None = None
    p = results.tool_results.get("ploidy")
    if p is not None and p.status is ToolStatus.OK:
        purity = p.data.get("purity")
        if p.data.get("ploidy_source") == "caller":
            ploidy = p.data.get("ploidy")
    try:
        try:
            profile = load_profile(path, results.build, None, purity, ploidy)
        except InputError:
            profile = load_profile(path, results.build, results.sample_label, purity, ploidy)
    except (InputError, ValueError) as exc:
        return None, f"the input file could not be read ({exc})"
    if profile.input_sha256 != results.input_sha256:
        return None, "the input file is not the one results.json was made from (checksum differs)"
    return profile, None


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
    results = _load_results(results_path)
    profile: TumourProfile | None = None
    why_off = "start with --input <segments file> to enable them"
    gate = make_gate(preview)
    gate.protect(str(results_path), str(results_path.resolve()), results_path.name)
    if input_file is not None:
        gate.protect(str(input_file), str(input_file.resolve()), input_file.name)
        profile, reason = load_matching_profile(input_file, results)
        if reason is not None:
            why_off = reason
    bundle, unavailable = None, None
    try:
        bundle = read_bundle(results_path.parent / "evidence", results_path)
    except EvidenceError as exc:
        unavailable = exc.kind
        typer.echo(f"Evidence unavailable: {exc}")
    try:
        session = ChatSession(
            results,
            gate,
            profile=profile,
            reference=_load_reference(),
            bundle=bundle,
            evidence_unavailable=unavailable,
            results_path=results_path,
        )
    except EgressBlocked as exc:
        typer.echo(str(exc), err=True)
        raise typer.Exit(code=1) from exc
    intro = "Ask about this analysis (type 'exit' to finish)."
    if not session.can_rerun:
        intro += f" Re-runs are off: {why_off}."
    _chat_loop(session, intro)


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
    files = _parse_inputs(inputs, [t.label for t in tumours])
    gate = make_gate(preview)
    gate.protect(str(path), str(path.resolve()), path.name)
    profiles: dict[str, TumourProfile] = {}
    off: list[str] = []
    for t in tumours:
        file = files.get(t.label)
        if file is None:
            off.append(f"Re-runs are off for {t.label}: no --input was given for it.")
            continue
        gate.protect(str(file), str(file.resolve()), file.name)
        profile, reason = load_matching_profile(file, t.results)
        if profile is None:
            off.append(f"Re-runs are off for {t.label}: {reason}.")
        else:
            profiles[t.label] = profile
    try:
        session = ComparisonSession(cf, tumours, gate, comparison_path=path, profiles=profiles)
    except EgressBlocked as exc:
        typer.echo(str(exc), err=True)
        raise typer.Exit(code=1) from exc
    typer.echo(key_line(tumours))  # local only: labels are shown on screen, never sent
    intro = "Ask about this comparison (type 'exit' to finish)."
    if files:
        for line in off:  # local only, like the key line
            typer.echo(line)
    else:
        intro += " Re-runs are off: start with --input LABEL=<segments file> to enable them."
    _chat_loop(session, intro)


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
    unpaired = {e.id for e in _unpaired_sent(read.entries)}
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
    """Print one audit entry in full: the exact request sent and the response received."""
    entry = AuditLog(default_audit_dir()).get(entry_id)
    if entry is None:
        typer.echo(f"No audit entry {entry_id}.", err=True)
        raise typer.Exit(code=1)
    typer.echo(entry.model_dump_json(indent=2))
