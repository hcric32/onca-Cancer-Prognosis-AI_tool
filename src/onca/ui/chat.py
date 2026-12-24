"""Chat sessions for the browser interface (browser-UI spec §5.4).

One ChatHandle per open chat panel. The session is built by the same shared builder as
`onca chat` (agent/sessions.py), so every request goes through EgressGate with the CLI's
protect/screen set-up. Turns run as background jobs; when preview is on, the gate's confirm
callback pauses the job that is running the turn until the page answers Send or Cancel."""

from __future__ import annotations

import hashlib
import os
import re
import threading
import uuid
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Literal

from pydantic import BaseModel

from onca.agent.audit import AuditLog, default_audit_dir
from onca.agent.chat import ChatSession, DrawingCard, RunCard, TurnResult
from onca.agent.egress import EgressBlocked, EgressGate
from onca.agent.model import AnthropicAdapter, ModelAdapter, ModelError, ModelRequest
from onca.agent.sessions import SessionError, _Snapshot, comparison_session, single_session
from onca.agent.workspace import ChatWorkspace
from onca.compare.output import read_comparison
from onca.compare.tumourset import CompareError
from onca.config import approx_usd, private_dir
from onca.errors import ReferenceDataError
from onca.reference.store import load_default_reference
from onca.ui.app import UiSettings
from onca.ui.client_names import protect_client_names, saved_names
from onca.ui.jobs import Job
from onca.ui.library import analyses_dir, analysis_by_name, comparison_by_name
from onca.ui.routes_analyse import reference_dir
from onca.ui.uploads import STORED_UPLOAD

PREVIEW_TIMEOUT_S = 600.0
NO_KEY = (
    "Chat needs an Anthropic API key. Set ANTHROPIC_API_KEY in the environment that runs "
    "`onca ui`, then restart it."
)
NAMES_NOT_SCREENED = (
    "Onca may not have the names of all your input files, so it may not stop a question that "
    "holds one. Do not type file names, or sample names from those files, in a question."
)
BUSY = "A question is still being answered."
_UNSAFE = re.compile(r"[^A-Za-z0-9._-]+")
# The copy of the mutation file, kept beside the segments file in the same inputs folder.
_STORED_MUTATIONS = re.compile(r"mutations\.([a-z0-9]{1,8}\.)?(maf|vcf|gz)")


def make_adapter() -> ModelAdapter:
    """The model adapter for UI chats (tests replace this with a FakeModel)."""
    return AnthropicAdapter()


def key_missing() -> bool:
    return not os.environ.get("ANTHROPIC_API_KEY")


class ChatOpenError(Exception):
    """A chat could not be opened. The message is Onca text, safe to show."""

    def __init__(self, message: str, notes: list[str] | None = None) -> None:
        super().__init__(message)
        self.notes = notes or []


class DrawingView(BaseModel):
    k: int  # index of the drawing in this chat
    figures: list[str]
    run: str | None
    zoom: str | None
    options: dict[str, str]
    folder: str  # where the figure files were written (local only)
    urls: dict[str, str]  # figure -> /chat/<id>/figure/<k>/<figure>


class TurnView(BaseModel):
    """One turn as the page shows it: the CLI's lines, plus re-run cards and figures."""

    question: str
    lead: list[str] = []
    claims: list[str] = []
    closing: list[str] = []
    removed: list[str] = []  # reasons, as "[removed: not grounded - <reason>]" in the CLI
    notes: list[str] = []
    # A turn that failed: the line the CLI prints for it, with no "Note:" prefix.
    problem: str | None = None
    runs: list[RunCard] = []
    drawings: list[DrawingView] = []
    tokens_in: int = 0
    tokens_out: int = 0


@dataclass
class ChatHandle:
    id: str
    kind: str
    name: str
    session: ChatSession
    audit: AuditLog
    preview: bool  # read before every request: ChatHandle.preview may change mid-question
    rerun_off: str | None
    notes: list[str]
    busy: threading.Lock = field(default_factory=threading.Lock)
    history: list[TurnView] = field(default_factory=list)
    drawings: list[DrawingCard] = field(default_factory=list)
    job: Job | None = None  # the job running the current turn
    key_line: str | None = None  # comparison chats: which letter is which tumour (local only)


def inputs_dir(settings: UiSettings, name: str) -> Path:
    return settings.data_dir / "ui" / "inputs" / name


def _segments_files(folder: Path) -> list[Path]:
    if not folder.is_dir():
        return []
    return sorted(
        p for p in folder.iterdir() if p.is_file() and not _STORED_MUTATIONS.fullmatch(p.name)
    )


def stored_input(settings: UiSettings, name: str) -> Path | None:
    """The segments file stored for an analysis folder, if any."""
    files = _segments_files(inputs_dir(settings, name))
    return files[0] if files else None


def _stored_name(filename: str | None) -> str:
    """The name an attached segments file is stored under."""
    name = safe_file_name(filename)
    return f"input-{name}" if _STORED_MUTATIONS.fullmatch(name) else name


def names_all_saved(settings: UiSettings, name: str) -> bool:
    """Whether chat questions are screened for the user's name of every file in an inputs
    folder. An attached file is stored under its own name, so one whose name could not be saved
    shows here."""
    saved = saved_names(settings, name)
    stored = stored_input(settings, name)
    return saved.all_known and (
        stored is None
        or STORED_UPLOAD.fullmatch(stored.name) is not None
        or stored.name in {_stored_name(f) for f in saved.files}
    )


def replace_stored_input(
    settings: UiSettings, name: str, upload: Path, filename: str | None
) -> None:
    """Move an uploaded segments file into an inputs folder, in place of the segments file kept
    there. Everything else in the folder (the mutation file) stays."""
    folder = inputs_dir(settings, name)
    private_dir(folder, exist_ok=True)
    target = folder / _stored_name(filename)
    earlier = [p for p in _segments_files(folder) if p != target]
    os.replace(upload, target)
    for path in earlier:
        path.unlink()


def tumour_input_name(settings: UiSettings, comparison: str, results: str, label: str) -> str:
    """The inputs folder name for one tumour of a comparison: the tumour's own analysis folder
    when its results sit under analyses/, else a folder named for the comparison and label."""
    folder = Path(results).resolve().parent
    if folder.parent == analyses_dir(settings).resolve():
        return folder.name
    digest = hashlib.sha256(f"{comparison}|{label}".encode()).hexdigest()[:12]
    return f"comparison-{digest}-{comparison[:50]}-{_UNSAFE.sub('_', label)[:30]}"


def _page_off_note(line: str, labels: list[str]) -> str:
    """The CLI's 'no --input was given' line, worded for the page (the CLI text is unchanged)."""
    for label in labels:
        if line == f"Re-runs are off for {label}: no --input was given for it.":
            return (
                f"{label}: re-runs are off - attach this tumour's segments file below "
                "to enable them."
            )
    return line


def safe_file_name(filename: str | None) -> str:
    """The client's file name as one plain path component."""
    base = re.split(r"[\\/]", filename or "")[-1]
    cleaned = _UNSAFE.sub("_", base).lstrip(".")[:120]
    return cleaned or "input.txt"


def _tokens(audit: AuditLog, ids: list[str]) -> tuple[int, int]:
    if not ids:
        return 0, 0
    wanted = set(ids)
    entries = [e for e in audit.entries() if e.id in wanted]
    return sum(e.input_tokens for e in entries), sum(e.output_tokens for e in entries)


class ChatRegistry:
    def __init__(self, settings: UiSettings) -> None:
        self.settings = settings
        self._chats: dict[str, ChatHandle] = {}
        self._lock = threading.Lock()

    def count(self) -> int:
        with self._lock:
            return len(self._chats)

    def get(self, chat_id: str) -> ChatHandle:
        with self._lock:
            return self._chats[chat_id]

    def _gate(self, holder: list[ChatHandle]) -> tuple[EgressGate, AuditLog]:
        def confirm(request: ModelRequest) -> bool:
            if not holder:
                return False
            if not holder[0].preview:
                return True
            job = holder[0].job
            if job is None:
                return False
            return job.wait_for_decision(request.model_dump(mode="json"), PREVIEW_TIMEOUT_S)

        audit = AuditLog(default_audit_dir())
        return EgressGate(make_adapter(), audit, confirm=confirm), audit

    def _register(self, handle: ChatHandle, holder: list[ChatHandle]) -> ChatHandle:
        holder.append(handle)
        with self._lock:
            self._chats[handle.id] = handle
        return handle

    def open(self, kind: Literal["analysis", "comparison"], name: str, preview: bool) -> ChatHandle:
        if kind == "comparison":
            return self._open_comparison(name, preview)
        entry = analysis_by_name(self.settings, name)
        if key_missing():
            raise ChatOpenError(NO_KEY)
        try:
            reference = load_default_reference(reference_dir(self.settings))
        except ReferenceDataError as exc:
            raise ChatOpenError(f"Reference problem: {exc}") from exc
        holder: list[ChatHandle] = []
        gate, audit = self._gate(holder)
        protect_client_names(self.settings, entry.name, gate)
        try:
            setup = single_session(
                entry.path,
                gate,
                input_file=stored_input(self.settings, entry.name),
                reference=reference,
                workspace=ChatWorkspace(self.settings.data_dir),
                opener=lambda _p: True,  # figures show in the page
            )
        except SessionError as exc:
            notes = [exc.evidence_note] if exc.evidence_note else []
            raise ChatOpenError(str(exc), notes) from exc
        notes = [setup.evidence_note] if setup.evidence_note else []
        if not setup.session.can_rerun:
            why = setup.rerun_off_reason or (
                "attach the segments file this analysis was made from to enable them"
            )
            notes.append(f"Re-runs are off: {why}.")
        rerun_off = None if setup.session.can_rerun else notes[-1]
        if not names_all_saved(self.settings, entry.name):
            notes.append(NAMES_NOT_SCREENED)
        handle = ChatHandle(
            id=uuid.uuid4().hex,
            kind=kind,
            name=entry.name,
            session=setup.session,
            audit=audit,
            preview=preview,
            rerun_off=rerun_off,
            notes=notes,
        )
        return self._register(handle, holder)

    def _open_comparison(self, name: str, preview: bool) -> ChatHandle:
        entry = comparison_by_name(self.settings, name)
        if entry.stale:
            raise ChatOpenError(f"Chat is off for this comparison: {entry.stale}")
        if key_missing():
            raise ChatOpenError(NO_KEY)
        try:
            cf = read_comparison(entry.path)
        except CompareError as exc:
            raise ChatOpenError(str(exc)) from exc
        inputs: dict[str, Path] = {}
        names_known = True
        holder: list[ChatHandle] = []
        gate, audit = self._gate(holder)
        for ref in cf.tumours:
            folder = tumour_input_name(self.settings, entry.name, ref.results, ref.label)
            protect_client_names(self.settings, folder, gate)
            names_known = names_known and names_all_saved(self.settings, folder)
            stored = stored_input(self.settings, folder)
            if stored is not None:
                inputs[ref.label] = stored
        try:
            setup = comparison_session(
                entry.path,
                gate,
                inputs=inputs,
                workspace=ChatWorkspace(self.settings.data_dir),
                opener=lambda _p: True,  # figures show in the page
            )
        except SessionError as exc:
            raise ChatOpenError(str(exc)) from exc
        notes = [
            _page_off_note(line, [ref.label for ref in cf.tumours]) for line in setup.rerun_off
        ]
        handle = ChatHandle(
            id=uuid.uuid4().hex,
            kind="comparison",
            name=entry.name,
            session=setup.session,
            audit=audit,
            preview=preview,
            rerun_off="; ".join(notes) or None,
            notes=notes if names_known else [*notes, NAMES_NOT_SCREENED],
            key_line=setup.key_line,
        )
        return self._register(handle, holder)


def _view(handle: ChatHandle, question: str, turn: TurnResult) -> TurnView:
    drawings: list[DrawingView] = []
    for card in turn.drawings:
        k = len(handle.drawings)
        handle.drawings.append(card)
        drawings.append(
            DrawingView(
                k=k,
                figures=list(card.figures),
                run=card.run,
                zoom=card.zoom,
                options=dict(card.options),
                folder=str(card.folder),
                urls={f: f"/chat/{handle.id}/figure/{k}/{f}" for f in card.figures},
            )
        )
    tokens_in, tokens_out = _tokens(handle.audit, turn.audit_ids)
    return TurnView(
        question=question,
        lead=list(turn.lead),
        claims=[c.text for c in turn.claims],
        closing=list(turn.closing),
        removed=[r.reason for r in turn.removed],
        notes=list(turn.notes),
        runs=list(turn.runs),
        drawings=drawings,
        tokens_in=tokens_in,
        tokens_out=tokens_out,
    )


def run_turn(handle: ChatHandle, question: str, job: Job) -> dict[str, Any]:
    """Answer one question in the job's thread; the caller holds handle.busy, released here."""
    try:
        handle.job = job
        snap = _Snapshot(handle.session.gate)
        try:
            turn = handle.session.ask(question)
        except EgressBlocked as exc:
            # Every EgressBlocked message already says that nothing was sent.
            view = TurnView(question=question, problem=str(exc))
        except ModelError as exc:
            view = TurnView(question=question, problem=f"Model problem: {exc}")
        except OSError as exc:
            view = TurnView(question=question, problem=f"Audit problem: {snap.audit_failure(exc)}")
        else:
            view = _view(handle, question, turn)
        if view.problem is not None:  # what was used and made before the problem still counts
            view.tokens_in, view.tokens_out = handle.session.last_tokens
            view.notes = list(handle.session.last_local.files)
        handle.history.append(view)
        return view.model_dump(mode="json")
    finally:
        handle.job = None
        handle.busy.release()


def usage(handle: ChatHandle) -> dict[str, Any]:
    tokens_in = sum(v.tokens_in for v in handle.history)
    tokens_out = sum(v.tokens_out for v in handle.history)
    return {
        "tokens_in": tokens_in,
        "tokens_out": tokens_out,
        "approx_usd": approx_usd(handle.session.model, tokens_in, tokens_out),
    }
