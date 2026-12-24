"""New comparison form, the comparison page, and attaching a tumour's input file."""

from __future__ import annotations

import shutil
import string
from datetime import datetime
from pathlib import Path
from typing import Annotated, Any

from fastapi import APIRouter, File, Request, UploadFile
from fastapi.concurrency import run_in_threadpool
from fastapi.responses import HTMLResponse, JSONResponse
from pydantic import ValidationError
from starlette.datastructures import FormData

from onca.agent.compare_chat import key_line, load_chat_comparison
from onca.agent.sessions import load_matching_profile
from onca.compare.model import ComparisonFile
from onca.compare.output import (
    PANEL_TITLE,
    SUBCLONAL_TITLE,
    VERDICT_WORDS,
    build_comparison,
    check_out,
    comparison_tables,
    difference_text,
    pair_quality_text,
    panel_table,
    read_comparison,
    side_text,
    status_words,
    subclonal_notes,
    subclonal_table,
    summary_text,
    value_status_words,
    write_comparison,
)
from onca.compare.tumourset import MIN_TUMOURS, CompareError, TumourSet, load_tumour_set
from onca.config import private_dir
from onca.figures.compare_data import load_comparison_input
from onca.figures.data import FigureError
from onca.figures.options import resolve_options
from onca.figures.render import EMBED_ACTIONS
from onca.params import COMPARE_PARAMS, ParamError, number_text, parse_set, resolve_compare_params
from onca.results import read_results
from onca.subclonal_display import STATUS_LABEL
from onca.ui.app import UiSettings, render
from onca.ui.chat import (
    NO_KEY,
    key_missing,
    replace_stored_input,
    stored_input,
    tumour_input_name,
)
from onca.ui.client_names import NAME_NOT_SAVED, save_client_names
from onca.ui.jobs import Job
from onca.ui.library import (
    IMPORTED_NOTE,
    AnalysisEntry,
    comparison_by_name,
    comparisons_dir,
    list_analyses,
    was_imported,
)
from onca.ui.routes_analyse import _name_lock, slugify
from onca.ui.uploads import UploadError, store_upload

router = APIRouter()

MAX_PICKS = 6
PANEL_OLD_COMPARISON = (
    "Not available for comparisons saved before this feature; run the comparison again to see it."
)
PICK_COUNT = "Pick between 2 and 6 analyses."


def unique_labels(entries: list[AnalysisEntry]) -> list[str]:
    """Each analysis's sample label; a repeat gets -2, -3, ... so every label is different."""
    taken: set[str] = set()
    out: list[str] = []
    for entry in entries:
        label, n = entry.sample_label, 1
        while label in taken:
            n += 1
            label = f"{entry.sample_label}-{n}"
        taken.add(label)
        out.append(label)
    return out


def _bad(message: str, status: int = 400) -> JSONResponse:
    return JSONResponse({"error": message}, status_code=status)


@router.get("/compare", response_class=HTMLResponse)
def compare_form(request: Request) -> HTMLResponse:
    entries = list_analyses(request.app.state.settings)
    return render(
        request,
        "compare_new.html",
        rows=list(zip(entries, unique_labels(entries), strict=True)),
        params=list(COMPARE_PARAMS.values()),
        number_text=number_text,
    )


def _comparison_name(settings: UiSettings, labels: list[str]) -> str:
    base = f"{slugify('-'.join(labels))}-{datetime.now().strftime('%Y%m%dT%H%M%S')}"
    name, n = base, 1
    while (comparisons_dir(settings) / name).exists():
        n += 1
        name = f"{base}-{n}"
    return name


def _write(settings: UiSettings, job: Job, ts: TumourSet, params: dict[str, float]) -> object:
    cf = build_comparison(ts, params)
    parent = comparisons_dir(settings)
    private_dir(parent, exist_ok=True)
    with _name_lock:
        name = _comparison_name(settings, [t.label for t in ts.tumours])
        check_out(cf, parent / name)
        try:
            write_comparison(cf, comparison_tables(cf, ts), parent / name)
        except OSError as exc:
            # Same wording as `onca compare`.
            raise CompareError(f"Comparison not written: {exc}") from exc
    job.redirect = f"/comparison/{name}"
    return name


@router.post("/compare", response_model=None)
async def start_comparison(request: Request) -> JSONResponse:
    # In a worker thread: it reads every library entry and loads every picked tumour, which would
    # hold up all other requests on the event loop.
    return await run_in_threadpool(_start_comparison, request, await request.form())


def _start_comparison(request: Request, form: FormData) -> JSONResponse:
    settings: UiSettings = request.app.state.settings
    picks = [str(v) for v in form.getlist("pick")]
    if not MIN_TUMOURS <= len(picks) <= MAX_PICKS or len(set(picks)) != len(picks):
        return _bad(PICK_COUNT)
    by_name = {e.name: e for e in list_analyses(settings)}
    specs: list[tuple[str, Path]] = []
    for pick in picks:
        entry = by_name.get(pick)
        if entry is None:
            return _bad("One of the picked analyses is no longer in the library.")
        specs.append((str(form.get(f"label:{pick}") or "").strip(), entry.path))
    baseline = str(form.get("baseline") or "").strip() or None
    related = str(form.get("related") or "") in ("true", "on", "1")
    try:
        params = resolve_compare_params(parse_set([str(v) for v in form.getlist("set")]))
        ts = load_tumour_set(specs, baseline, related)
    except (CompareError, ParamError) as exc:
        return _bad(str(exc))
    job = request.app.state.jobs.submit("compare", lambda j: _write(settings, j, ts, params))
    return JSONResponse({"job": job.id})


def _verdict(verdict: str, only_in: str | None) -> str:
    return VERDICT_WORDS[verdict] + (f" {only_in}" if only_in else "")


def _pair_views(cf: ComparisonFile) -> list[dict[str, Any]]:
    views: list[dict[str, Any]] = []
    for p in cf.pairs:
        rows = []
        hidden = 0
        for c in p.comparisons:
            if not (c.event or c.verdict in ("not_comparable", "not_assessed")):
                hidden += 1
                continue
            rows.append(
                {
                    "finding": c.title,
                    "kind": c.kind,
                    "verdict": _verdict(c.verdict, c.only_in),
                    "confidence": c.confidence or "",
                    "status": status_words(c),
                    "a": side_text(c, c.a),
                    "b": side_text(c, c.b),
                    "reason": c.reason,
                }
            )
        views.append(
            {
                "a": p.a,
                "b": p.b,
                "baseline": cf.baseline == p.a,
                "caveats": p.caveats,
                "quality": pair_quality_text(p),
                "rows": rows,
                "hidden": hidden,
                "measured": [
                    {
                        "title": v.title,
                        "a": v.a_display,
                        "b": v.b_display,
                        "difference": difference_text(v),
                        "status": value_status_words(p, v),
                        "note": v.note,
                    }
                    for v in p.values
                ],
            }
        )
    return views


def _tumour_inputs(settings: UiSettings, name: str, cf: ComparisonFile) -> list[dict[str, Any]]:
    out = []
    for i, ref in enumerate(cf.tumours):
        folder = tumour_input_name(settings, name, ref.results, ref.label)
        out.append(
            {
                "key": string.ascii_uppercase[i % 26],
                "label": ref.label,
                "has_input": stored_input(settings, folder) is not None,
            }
        )
    return out


@router.get("/comparison/{name}", response_class=HTMLResponse)
def comparison_page(request: Request, name: str) -> HTMLResponse:
    settings: UiSettings = request.app.state.settings
    entry = comparison_by_name(settings, name)
    cf = read_comparison(entry.path)
    keys = [
        {"key": string.ascii_uppercase[i % 26], "label": t.label} for i, t in enumerate(cf.tumours)
    ]
    keys_text = None
    chat_blocked: str | None = None
    if entry.stale:
        chat_blocked = f"Chat is off for this comparison: {entry.stale}"
    else:
        try:
            keys_text = key_line(load_chat_comparison(entry.path)[1])
        except CompareError as exc:
            chat_blocked = str(exc)
        if chat_blocked is None and key_missing():
            chat_blocked = NO_KEY
    figure_problem: str | None = None
    try:
        load_comparison_input(entry.path, resolve_options({}, {}))
    except FigureError as exc:
        figure_problem = str(exc)
    return render(
        request,
        "comparison.html",
        charts=True,
        name=entry.name,
        keys=keys,
        key_line=keys_text,
        cf=cf,
        stale=entry.stale,
        summary=summary_text(cf),
        pairs=_pair_views(cf),
        figure_problem=figure_problem,
        embed_actions=EMBED_ACTIONS,
        chat_blocked=chat_blocked,
        imported=IMPORTED_NOTE.format(what="comparison has an analysis that was")
        if any(was_imported(Path(ref.results)) for ref in cf.tumours)
        else None,
        tumours=_tumour_inputs(settings, entry.name, cf),
        panel_title=PANEL_TITLE,
        panel_rows=panel_table(cf.type_panel),
        panel_sources=list(dict.fromkeys(s.source for s in cf.type_panel if s.source)),
        panel_old=PANEL_OLD_COMPARISON,
        subclonal_title=SUBCLONAL_TITLE,
        subclonal_rows=subclonal_table(cf.subclonal),
        subclonal_status_row=STATUS_LABEL,
        subclonal_notes=subclonal_notes(cf.subclonal),
    )


@router.post("/comparison/{name}/input/{label}", response_model=None)
def attach_tumour_input(
    request: Request, name: str, label: str, file: Annotated[UploadFile, File()]
) -> JSONResponse:
    """Store one tumour's segments file, after the CLI's --input check."""
    settings: UiSettings = request.app.state.settings
    entry = comparison_by_name(settings, name)
    cf = read_comparison(entry.path)
    ref = next((t for t in cf.tumours if t.label == label), None)
    if ref is None:
        return _bad("That tumour is not in this comparison.", 404)
    try:
        stored = store_upload(settings, file)
    except UploadError as exc:
        return _bad(str(exc))
    try:
        try:
            results = read_results(Path(ref.results))
        except (ValidationError, ValueError, OSError):
            return _bad("This tumour's results file can no longer be read.")
        profile, reason = load_matching_profile(stored, results)
        if profile is None:
            return _bad(f"The file was not attached: {reason}.")
        folder = tumour_input_name(settings, entry.name, ref.results, label)
        replace_stored_input(settings, folder, stored, file.filename)
        try:
            save_client_names(settings, folder, files=[file.filename])
        except OSError:  # the file is attached all the same; every chat says so too
            return JSONResponse({"ok": True, "note": NAME_NOT_SAVED})
    finally:
        shutil.rmtree(stored.parent, ignore_errors=True)
    return JSONResponse({"ok": True})
