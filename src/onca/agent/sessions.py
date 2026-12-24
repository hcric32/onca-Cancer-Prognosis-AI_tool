"""Chat-session set-up shared by the CLI and the browser interface (browser-UI spec §3).

The builders do what `onca chat` did before it printed anything: load the analysis or the
comparison, register every path form with the gate, check each input file against the recorded
checksum, read the evidence and build the session. Where the CLI printed and exited they raise
SessionError, whose message is Onca's own text and safe to show."""

from __future__ import annotations

from collections.abc import Callable, Mapping
from dataclasses import dataclass
from pathlib import Path

from pydantic import ValidationError

from onca.agent.chat import ChatSession
from onca.agent.compare_chat import (
    ChatTumour,
    CompareError,
    ComparisonFile,
    ComparisonSession,
    key_line,
    load_chat_comparison,
)
from onca.agent.egress import EgressBlocked, EgressGate
from onca.agent.workspace import ChatWorkspace, open_in_browser
from onca.errors import InputError
from onca.evidence.bundle import EvidenceError, read_bundle
from onca.ingest.formats import load_profile
from onca.models import TumourProfile
from onca.reference.store import ReferenceStore
from onca.results import AnalysisResults, read_results
from onca.tools.base import ToolStatus


class SessionError(Exception):
    """The chat could not start. The message is Onca text, safe to show. `evidence_note` is
    the evidence line the CLI had already printed when the error came (or None)."""

    def __init__(self, message: str, *, evidence_note: str | None = None) -> None:
        super().__init__(message)
        self.evidence_note = evidence_note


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


@dataclass
class SingleSetup:
    session: ChatSession
    rerun_off_reason: str | None  # None: no input was given, or it matched
    evidence_note: str | None  # "Evidence unavailable: ..." (local), or None


@dataclass
class ComparisonSetup:
    session: ComparisonSession
    key_line: str  # local only: which letter is which tumour
    rerun_off: list[str]  # local only: one line per tumour whose re-runs are off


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
    # Same bytes as the analysed file: keep the analysis's sample label, even when the file was
    # stored under another name (the browser keeps inputs as input.<ext>).
    return profile.model_copy(update={"sample_label": results.sample_label}), None


def _protect_path(gate: EgressGate, path: Path) -> None:
    gate.protect(str(path), str(path.resolve()), path.name)
    gate.withhold_imported(path)


def single_session(
    results_path: Path,
    gate: EgressGate,
    *,
    input_file: Path | None,
    reference: ReferenceStore | None,
    workspace: ChatWorkspace | None = None,
    opener: Callable[[Path], bool] = open_in_browser,
) -> SingleSetup:
    """A chat over one analysis, set up as `onca chat <results.json> [--input FILE]` does."""
    try:
        results = read_results(results_path)
    except (ValidationError, ValueError, OSError) as exc:
        raise SessionError(f"This is not an Onca results.json: {results_path}") from exc
    _protect_path(gate, results_path)
    profile: TumourProfile | None = None
    reason: str | None = None
    if input_file is not None:
        _protect_path(gate, input_file)
        profile, reason = load_matching_profile(input_file, results)
    bundle, unavailable, note = None, None, None
    try:
        bundle = read_bundle(results_path.parent / "evidence", results_path)
    except EvidenceError as exc:
        unavailable = exc.kind
        note = f"Evidence unavailable: {exc}"
    try:
        session = ChatSession(
            results,
            gate,
            profile=profile,
            reference=reference,
            bundle=bundle,
            evidence_unavailable=unavailable,
            results_path=results_path,
            workspace=workspace,
            opener=opener,
        )
    except EgressBlocked as exc:
        raise SessionError(str(exc), evidence_note=note) from exc
    return SingleSetup(session=session, rerun_off_reason=reason, evidence_note=note)


def comparison_session(
    comparison_path: Path,
    gate: EgressGate,
    *,
    inputs: Mapping[str, Path],
    workspace: ChatWorkspace | None = None,
    opener: Callable[[Path], bool] = open_in_browser,
    loaded: tuple[ComparisonFile, list[ChatTumour]] | None = None,
) -> ComparisonSetup:
    """A chat over a comparison.json, set up as `onca chat <comparison.json> [--input L=FILE]`
    does. `inputs` maps tumour labels to their segments files (other labels are ignored).
    `loaded` is the comparison already read with load_chat_comparison, when the caller needed
    its labels first."""
    if loaded is None:
        try:
            loaded = load_chat_comparison(comparison_path)
        except CompareError as exc:
            raise SessionError(str(exc)) from exc
    cf, tumours = loaded
    _protect_path(gate, comparison_path)
    profiles: dict[str, TumourProfile] = {}
    off: list[str] = []
    for t in tumours:
        file = inputs.get(t.label)
        if file is None:
            off.append(f"Re-runs are off for {t.label}: no --input was given for it.")
            continue
        _protect_path(gate, file)
        profile, reason = load_matching_profile(file, t.results)
        if profile is None:
            off.append(f"Re-runs are off for {t.label}: {reason}.")
        else:
            profiles[t.label] = profile
    try:
        session = ComparisonSession(
            cf,
            tumours,
            gate,
            comparison_path=comparison_path,
            profiles=profiles,
            workspace=workspace,
            opener=opener,
        )
    except EgressBlocked as exc:
        raise SessionError(str(exc)) from exc
    return ComparisonSetup(session=session, key_line=key_line(tumours), rerun_off=off)
