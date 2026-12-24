"""Chat routes: open a chat, ask (a background job), preview decisions, inline figures,
usage, and attaching an analysis's input file."""

from __future__ import annotations

import shutil
from typing import Annotated, Literal

from fastapi import APIRouter, File, Form, HTTPException, Request, UploadFile
from fastapi.responses import JSONResponse, Response
from pydantic import ValidationError

from onca.agent.sessions import load_matching_profile
from onca.results import read_results
from onca.ui.chat import (
    BUSY,
    ChatHandle,
    ChatOpenError,
    ChatRegistry,
    replace_stored_input,
    run_turn,
    usage,
)
from onca.ui.client_names import NAME_NOT_SAVED, save_client_names
from onca.ui.jobs import Job
from onca.ui.library import analysis_by_name
from onca.ui.uploads import UploadError, store_upload

router = APIRouter()


def _error(message: str, status: int = 400) -> JSONResponse:
    return JSONResponse({"error": message}, status_code=status)


def _handle(request: Request, chat_id: str) -> ChatHandle:
    chats: ChatRegistry = request.app.state.chats
    try:
        return chats.get(chat_id)
    except KeyError:
        raise HTTPException(status_code=404) from None


@router.post("/chat/open", response_model=None)
def open_chat(
    request: Request,
    kind: Annotated[Literal["analysis", "comparison"], Form()],
    name: Annotated[str, Form()],
    preview: Annotated[bool, Form()] = False,
) -> JSONResponse:
    chats: ChatRegistry = request.app.state.chats
    try:
        handle = chats.open(kind, name, preview)
    except ChatOpenError as exc:
        return JSONResponse({"error": str(exc), "notes": exc.notes}, status_code=400)
    return JSONResponse({"chat": handle.id, "notes": handle.notes, "key_line": handle.key_line})


@router.post("/chat/{chat_id}/ask", response_model=None)
def ask(
    request: Request,
    chat_id: str,
    text: Annotated[str, Form()] = "",
    preview: Annotated[bool, Form()] = False,
) -> JSONResponse:
    """`preview` true turns preview on for this chat; false leaves it as it is, so a question
    can never turn it off (only set_preview does)."""
    handle = _handle(request, chat_id)
    if preview:
        handle.preview = True
    question = text.strip()
    if not question:
        return _error("Type a question first.")
    if not handle.busy.acquire(blocking=False):
        return _error(BUSY, 409)
    try:
        job = request.app.state.jobs.submit("chat", lambda j: run_turn(handle, question, j))
    except BaseException:
        handle.busy.release()
        raise
    return JSONResponse({"job": job.id})


@router.post("/chat/{chat_id}/preview")
def set_preview(request: Request, chat_id: str, on: Annotated[bool, Form()]) -> JSONResponse:
    """Turn preview on or off from the next request on, also while a question is running."""
    handle = _handle(request, chat_id)
    handle.preview = on
    return JSONResponse({"preview": handle.preview})


@router.post("/job/{job_id}/decide", response_model=None)
def decide(
    request: Request,
    job_id: str,
    send: Annotated[bool, Form()],
    pending_id: Annotated[str, Form()],
) -> JSONResponse:
    """Send or cancel the request the page showed; ignored (409) unless `pending_id` is the
    request waiting now, so a decision never applies to a request the user did not see."""
    try:
        job: Job = request.app.state.jobs.get(job_id)
    except KeyError:
        raise HTTPException(status_code=404) from None
    if not job.decide(send, pending_id):
        return JSONResponse(
            {"ok": False, "error": "That request is no longer waiting."}, status_code=409
        )
    return JSONResponse({"ok": True})


@router.get("/chat/{chat_id}/history")
def chat_history(request: Request, chat_id: str) -> JSONResponse:
    """The turns answered so far, for a page reopened in the same server run. A turn's view is
    appended before the busy lock is released (which is before its job is marked done), so
    `busy` false means every finished turn is in `turns`. `job` is the running turn's job id
    (null when none, or before its thread has started), so a reloaded page can poll it and show
    a request waiting at preview."""
    handle = _handle(request, chat_id)
    busy = handle.busy.locked()
    running = handle.job
    turns = [view.model_dump(mode="json") for view in handle.history]
    return JSONResponse(
        {
            "turns": turns,
            "busy": busy,
            "job": running.id if busy and running is not None else None,
            "preview": handle.preview,
            "notes": handle.notes,
            "key_line": handle.key_line,
        }
    )


@router.get("/chat/{chat_id}/usage")
def chat_usage(request: Request, chat_id: str) -> JSONResponse:
    return JSONResponse(usage(_handle(request, chat_id)))


@router.get("/chat/{chat_id}/figure/{k}/{figure}")
def chat_figure(request: Request, chat_id: str, k: int, figure: str) -> Response:
    """A drawn figure's Vega-Lite spec, found by its place in this chat's history only."""
    handle = _handle(request, chat_id)
    if not 0 <= k < len(handle.drawings):
        raise HTTPException(status_code=404)
    card = handle.drawings[k]
    path = card.specs.get(figure) if figure in card.figures else None
    root = handle.session.workspace.root.resolve()
    if path is None or not path.resolve().is_relative_to(root) or not path.is_file():
        raise HTTPException(status_code=404)
    return Response(path.read_bytes(), media_type="application/json")


@router.post("/analysis/{name}/input", response_model=None)
def attach_input(request: Request, name: str, file: Annotated[UploadFile, File()]) -> JSONResponse:
    """Store the segments file an analysis was made from, after the CLI's --input check."""
    settings = request.app.state.settings
    entry = analysis_by_name(settings, name)
    try:
        stored = store_upload(settings, file)
    except UploadError as exc:
        return _error(str(exc))
    try:
        try:
            results = read_results(entry.path)
        except (ValidationError, ValueError, OSError):
            return _error(f"This is not an Onca results.json: {entry.name}")
        profile, reason = load_matching_profile(stored, results)
        if profile is None:
            return _error(f"The file was not attached: {reason}.")
        replace_stored_input(settings, entry.name, stored, file.filename)
        try:
            save_client_names(settings, entry.name, files=[file.filename])
        except OSError:  # the file is attached all the same; every chat says so too
            return JSONResponse({"ok": True, "note": NAME_NOT_SAVED})
    finally:
        shutil.rmtree(stored.parent, ignore_errors=True)
    return JSONResponse({"ok": True})
