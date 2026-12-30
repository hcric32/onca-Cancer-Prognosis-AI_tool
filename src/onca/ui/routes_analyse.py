"""The new-analysis form, the job pages, and importing a results folder."""

from __future__ import annotations

import contextlib
import json
import logging
import re
import shutil
import stat
import threading
import uuid
import zipfile
from datetime import UTC, datetime
from pathlib import Path
from typing import Annotated, Any

from fastapi import APIRouter, File, Form, HTTPException, Query, Request, UploadFile
from fastapi.responses import HTMLResponse, JSONResponse

from onca.agent.chat import preview_note
from onca.agent.egress import IMPORTED_FILE
from onca.config import private_dir
from onca.errors import InputError, ReferenceDataError
from onca.evidence.build import run_analysis_with_evidence
from onca.evidence.bundle import EvidenceError, read_bundle, write_bundle
from onca.formatting import ploidy_problem, purity_problem
from onca.genome import GenomeBuild, parse_build
from onca.ingest.annotated import read_annotated
from onca.ingest.formats import SampleChoiceError, load_profile
from onca.ingest.mutations import read_mutations
from onca.params import PARAMS, ParamError, number_text, parse_set, resolve_user_params
from onca.reference.store import PANCAN, load_default_reference
from onca.results import read_results, write_results
from onca.tools.base import Param
from onca.tools.registry import default_tools
from onca.type_panel import load_type_panel
from onca.ui.app import UiSettings, render
from onca.ui.client_names import save_client_names
from onca.ui.jobs import Job
from onca.ui.library import analyses_dir
from onca.ui.uploads import MUTATION_EXTENSIONS, UploadError, store_upload

router = APIRouter()
log = logging.getLogger(__name__)

ASSAYS = {
    "wgs": "Whole genome",
    "exome": "Exome",
    "panel": "Panel",
    "not_stated": "Not stated",
}
REFERENCE_SUBDIR = ("reference", "ascat_tcga_hg19")
CHOOSE_BUILD = "Choose a genome build."
CHOOSE_TYPE = 'Choose a cancer type from the list, or "Not in the list (pan-cancer only)".'
NOT_RESULTS = "This zip is not an Onca results folder."
MAX_UNZIPPED_BYTES = 200_000_000
UNZIPPED_TOO_LARGE = "It is larger than 200 MB once unpacked."
# Where `onca analyse` moves a report or figures that describe an earlier analysis.
EARLIER_OUTPUT = re.compile(r"earlier-\d{8}T\d{6}(-\d+)?")
INPUTS_NOT_KEPT = (
    "The analysis was saved, but Onca could not keep a copy of your input files. Re-runs in the "
    "chat are off until you attach the segments file on the analysis page."
)
NAMES_NOT_SAVED = (
    "The analysis was saved, but Onca could not save the names of your files. Chat questions "
    "will not be checked for those names before they are sent."
)
_CHUNK = 1 << 20
_name_lock = threading.Lock()


def slugify(label: str) -> str:
    slug = re.sub(r"[^a-z0-9]+", "-", label.lower())[:60].strip("-")
    return slug or "sample"


def client_label(filename: str | None) -> str:
    """A display label from the client's file name (never used as a path)."""
    base = re.split(r"[\\/]", filename or "")[-1]
    return base.split(".")[0] or "sample"


def work_dir(settings: UiSettings) -> Path:
    """A fresh private folder for a job's output before it is moved into place."""
    folder = settings.data_dir / "ui" / "work" / uuid.uuid4().hex
    private_dir(folder)
    return folder


def place_analysis(settings: UiSettings, built: Path, label: str) -> str:
    """Move a finished output folder to analyses/<slug>-<timestamp>/; returns its name."""
    parent = analyses_dir(settings)
    private_dir(parent, exist_ok=True)
    base = f"{slugify(label)}-{datetime.now().strftime('%Y%m%dT%H%M%S')}"
    with _name_lock:
        name, n = base, 1
        while (parent / name).exists():
            n += 1
            name = f"{base}-{n}"
        built.rename(parent / name)
    return name


def reference_dir(settings: UiSettings) -> Path:
    return settings.data_dir.joinpath(*REFERENCE_SUBDIR)


def _reference_codes(settings: UiSettings) -> list[str] | None:
    try:
        store = load_default_reference(reference_dir(settings))
    except (ReferenceDataError, OSError, ValueError):
        return None
    return store.cancer_types() if store is not None else None


def _cancer_types(reference: list[str] | None) -> list[str]:
    """The codes the form offers: every type Onca can compare a tumour with."""
    return sorted({*(reference or []), *load_type_panel().types} - {PANCAN})


def _bad(message: str) -> JSONResponse:
    return JSONResponse({"error": message}, status_code=400)


@router.get("/analyse", response_class=HTMLResponse)
def analyse_form(request: Request, from_: Annotated[str, Query(alias="from")] = "") -> HTMLResponse:
    """The empty form, or (`from`: a job id) the form as it was sent for that analysis."""
    settings: UiSettings = request.app.state.settings
    reference = _reference_codes(settings)
    try:
        form = request.app.state.jobs.get(from_).form
    except KeyError:
        form = None
    return render(
        request,
        "analyse.html",
        cancer_types=_cancer_types(reference),
        no_reference=reference is None,
        pancan=PANCAN,
        kept=form is not None,
        form=form or {"assay": "not_stated", "params": {}},
        params=list(PARAMS.values()),
        number_text=number_text,
        # "Not stated" (the default) first, then the rest in ASSAYS order.
        assays=sorted(ASSAYS.items(), key=lambda kv: kv[0] != "not_stated"),
    )


def _optional_float(raw: str, what: str) -> float | None:
    text = raw.strip()
    if not text:
        return None
    try:
        return float(text)
    except ValueError:
        raise InputError(f"{what} must be a number (got {text!r}).") from None


@router.post("/analyse", response_model=None)
def start_analysis(
    request: Request,
    file: Annotated[UploadFile, File()],
    build: Annotated[str, Form()] = "",
    cancer_type: Annotated[str, Form()] = "",
    sample: Annotated[str, Form()] = "",
    purity: Annotated[str, Form()] = "",
    ploidy: Annotated[str, Form()] = "",
    set_: Annotated[list[str] | None, Form(alias="set")] = None,
    mutations: Annotated[UploadFile | None, File()] = None,
    mutation_sample: Annotated[str, Form()] = "",
    assay: Annotated[str, Form()] = "not_stated",
) -> JSONResponse:
    settings: UiSettings = request.app.state.settings
    try:
        if not build.strip():
            raise InputError(CHOOSE_BUILD)
        genome = parse_build(build)
        purity_value = _optional_float(purity, "Purity")
        ploidy_value = _optional_float(ploidy, "Ploidy")
        problem = purity_problem(purity_value) or ploidy_problem(ploidy_value)
        if problem is not None:
            raise InputError(problem)
        code = cancer_type.strip().upper()
        known = code == PANCAN or code in load_type_panel().types
        if not known and code not in (_reference_codes(settings) or []):
            raise InputError(CHOOSE_TYPE)
        user_params = resolve_user_params(parse_set(set_ or []))
        if assay not in ASSAYS:
            raise InputError(
                f"Data type must be one of: {', '.join(ASSAYS.values())} (got {assay!r})."
            )
    except (ValueError, InputError, ParamError) as exc:
        return _bad(str(exc))
    has_mutations = mutations is not None and bool(mutations.filename)
    try:
        stored = store_upload(settings, file)
    except UploadError as exc:
        return _bad(str(exc))
    stored_mutations: Path | None = None
    if has_mutations:
        assert mutations is not None
        try:
            stored_mutations = store_upload(settings, mutations, allowed=MUTATION_EXTENSIONS)
        except UploadError as exc:
            shutil.rmtree(stored.parent, ignore_errors=True)
            return _bad(f"Mutation file: {exc}")
    label = client_label(file.filename)

    def run(job: Job) -> object:
        return _analyse(
            settings,
            job,
            stored,
            genome,
            code,
            sample.strip() or None,
            purity_value,
            ploidy_value,
            user_params,
            label,
            stored_mutations,
            mutation_sample.strip() or None,
            assay,
            (file.filename, mutations.filename if mutations is not None else None),
        )

    form: dict[str, Any] = {
        "build": str(genome),
        "cancer_type": code,
        "sample": sample,
        "purity": purity,
        "ploidy": ploidy,
        "assay": assay,
        "mutation_sample": mutation_sample,
        "mutations": has_mutations,
        "params": dict(item.split("=", 1) for item in set_ or []),
    }
    job = request.app.state.jobs.submit("analyse", run, form=form)
    return JSONResponse({"job": job.id})


def _analyse(
    settings: UiSettings,
    job: Job,
    stored: Path,
    build: GenomeBuild,
    cancer_type: str,
    sample: str | None,
    purity: float | None,
    ploidy: float | None,
    user_params: dict[str, dict[str, Param]],
    label: str,
    stored_mutations: Path | None = None,
    mutation_sample: str | None = None,
    assay: str = "not_stated",
    client_files: tuple[str | None, ...] = (),
) -> object:
    """Run one analysis; the uploads are removed afterwards, whether it worked or not."""
    try:
        return _analyse_stored(
            settings,
            job,
            stored,
            build,
            cancer_type,
            sample,
            purity,
            ploidy,
            user_params,
            label,
            stored_mutations,
            mutation_sample,
            assay,
            client_files,
        )
    finally:
        shutil.rmtree(stored.parent, ignore_errors=True)
        if stored_mutations is not None:
            shutil.rmtree(stored_mutations.parent, ignore_errors=True)


def _analyse_stored(
    settings: UiSettings,
    job: Job,
    stored: Path,
    build: GenomeBuild,
    cancer_type: str,
    sample: str | None,
    purity: float | None,
    ploidy: float | None,
    user_params: dict[str, dict[str, Param]],
    label: str,
    stored_mutations: Path | None = None,
    mutation_sample: str | None = None,
    assay: str = "not_stated",
    client_files: tuple[str | None, ...] = (),
) -> object:
    try:
        profile = load_profile(stored, build, sample, purity, ploidy, unnamed=label)
    except ValueError as exc:
        if isinstance(exc, InputError):
            raise
        raise InputError(str(exc)) from exc
    mutation_set = annotated = None
    if stored_mutations is not None:
        mutation_set = read_mutations(stored_mutations, mutation_sample, build=build)
        annotated = read_annotated(stored_mutations, mutation_sample, build=build)
        # Keep the mutation reader's notes with the analysis notes, as the CLI does.
        profile = profile.model_copy(
            update={"ingest_notes": [*profile.ingest_notes, *mutation_set.notes]}
        )
    try:
        store = load_default_reference(reference_dir(settings))
    except ReferenceDataError as exc:
        raise InputError(f"Reference problem: {exc}") from exc
    results, bundle = run_analysis_with_evidence(
        profile,
        default_tools(),
        cancer_type=cancer_type,
        reference=store,
        params=user_params,
        mutations=mutation_set,
        annotated=annotated,
        assay=assay,
        user_purity=purity is not None,
    )
    built = work_dir(settings)
    try:
        write_results(results, built / "results.json")
        # results.json is complete even if the evidence cannot be written
        with contextlib.suppress(OSError):
            write_bundle(bundle, built, built / "results.json")
        name = place_analysis(settings, built, profile.sample_label)
    except BaseException:
        shutil.rmtree(built, ignore_errors=True)
        raise
    # The analysis is saved: a problem from here on is a note, not a failed job.
    notes: list[str] = []
    try:
        _keep_inputs(settings, name, stored, stored_mutations)
    except OSError:
        log.exception("input files not kept for %s", name)
        notes.append(INPUTS_NOT_KEPT)
    try:
        save_client_names(
            settings,
            name,
            files=client_files,
            samples=(mutation_set.sample if mutation_set is not None else None,),
            all_known=True,
        )
    except OSError:
        log.exception("file names not saved for %s", name)
        notes.append(NAMES_NOT_SAVED)
    job.redirect = f"/analysis/{name}"
    return {"name": name, "notes": notes}


def _keep_inputs(
    settings: UiSettings, name: str, stored: Path, stored_mutations: Path | None
) -> None:
    """Copy the uploads to ui/inputs/<name>/; a failure leaves no part of a copy behind."""
    inputs = settings.data_dir / "ui" / "inputs" / name
    try:
        private_dir(inputs)
        shutil.copy2(stored, inputs / stored.name)
        if stored_mutations is not None:
            shutil.copy2(
                stored_mutations, inputs / stored_mutations.name.replace("input", "mutations", 1)
            )
    except OSError:
        shutil.rmtree(inputs, ignore_errors=True)
        raise


@router.post("/analyse/samples", response_model=None)
def list_samples(
    request: Request,
    file: Annotated[UploadFile, File()],
    build: Annotated[str, Form()] = "",
) -> JSONResponse:
    settings: UiSettings = request.app.state.settings
    try:
        # Only the sample names are read here, so the build may still be unchosen.
        genome = parse_build(build) if build else GenomeBuild.GRCH38
        stored = store_upload(settings, file)
    except (ValueError, UploadError) as exc:
        return _bad(str(exc))
    try:
        load_profile(stored, genome, None, None, None)
    except SampleChoiceError as exc:
        return JSONResponse({"samples": exc.samples})
    except (InputError, ValueError) as exc:
        return _bad(str(exc))
    finally:
        shutil.rmtree(stored.parent, ignore_errors=True)
    return JSONResponse({"samples": []})


def _refused(problem: str) -> InputError:
    return InputError(NOT_RESULTS, [problem])


def _is_clutter(name: str) -> bool:
    """Files a computer's own zip command adds; never part of a results folder."""
    parts = name.split("/")
    return parts[0] == "__MACOSX" or parts[-1] in (".DS_Store", "Thumbs.db", "desktop.ini")


def _wrapping_folder(names: list[str]) -> str:
    """ "folder/" when the zip holds one results folder rather than its contents, else ""."""
    tops = {name.split("/")[0] for name in names}
    if "results.json" in names or len(tops) != 1:
        return ""
    top = f"{tops.pop()}/"
    return top if f"{top}results.json" in names else ""


def _onca_extra(parts: list[str]) -> bool:
    """What Onca itself writes beside results.json that is not imported."""
    if len(parts) == 1:
        return parts[0] in ("report.md", "report.json", "report.html", IMPORTED_FILE)
    return parts[0] == "figures" or EARLIER_OUTPUT.fullmatch(parts[0]) is not None


def _checked_members(zf: zipfile.ZipFile) -> list[tuple[zipfile.ZipInfo, str]]:
    """The members to extract, each with its path inside the results folder, or InputError when
    the zip holds anything else."""
    infos = zf.infolist()
    for info in infos:
        name = info.filename
        if (
            "\\" in name
            or name.startswith("/")
            or re.match(r"^[A-Za-z]:", name)
            or any(p in ("..", ".") for p in name.split("/"))
            or stat.S_ISLNK(info.external_attr >> 16)
        ):
            raise _refused("It holds a file name or link that is not allowed.")
    infos = [i for i in infos if not i.is_dir() and not _is_clutter(i.filename)]
    top = _wrapping_folder([i.filename for i in infos])
    members: list[tuple[zipfile.ZipInfo, str]] = []
    if not any(i.filename == f"{top}results.json" for i in infos):
        raise _refused("There is no results.json at the top of the zip.")
    total = 0
    for info in infos:
        name = info.filename.removeprefix(top)
        parts = name.split("/")
        if _onca_extra(parts):
            continue
        if "" in parts or not (name == "results.json" or (parts[0] == "evidence" and parts[1:])):
            raise _refused(
                f"It also holds {info.filename}. Zip only results.json and its evidence folder."
            )
        total += info.file_size
        if total > MAX_UNZIPPED_BYTES:
            raise _refused(UNZIPPED_TOO_LARGE)
        members.append((info, name))
    names = {name for _, name in members}
    for name in names:
        parts = name.split("/")
        for k in range(1, len(parts)):
            if (folder := "/".join(parts[:k])) in names:
                raise _refused(f"It holds both a file and a folder named {folder}.")
    return members


def _extract(zf: zipfile.ZipFile, members: list[tuple[zipfile.ZipInfo, str]], dest: Path) -> None:
    written = 0
    for info, name in members:
        target = dest.joinpath(*name.split("/"))
        target.parent.mkdir(parents=True, exist_ok=True)
        with zf.open(info) as src, target.open("wb") as out:
            while chunk := src.read(_CHUNK):
                written += len(chunk)
                if written > MAX_UNZIPPED_BYTES:  # headers can lie about sizes
                    raise _refused(UNZIPPED_TOO_LARGE)
                out.write(chunk)


def _import(settings: UiSettings, job: Job, stored: Path) -> object:
    """Import one results zip; the uploaded zip is removed afterwards, whether it worked or not."""
    try:
        return _import_stored(settings, job, stored)
    finally:
        shutil.rmtree(stored.parent, ignore_errors=True)


def _import_stored(settings: UiSettings, job: Job, stored: Path) -> object:
    built = work_dir(settings)
    try:
        try:
            with zipfile.ZipFile(stored) as zf:
                _extract(zf, _checked_members(zf), built)
        except zipfile.BadZipFile as exc:
            raise InputError(NOT_RESULTS) from exc
        results_path = built / "results.json"
        try:
            results = read_results(results_path)
        except (OSError, ValueError) as exc:
            raise InputError(NOT_RESULTS) from exc
        problem: str | None = None
        try:
            read_bundle(built / "evidence", results_path)
        except EvidenceError as exc:
            problem = (
                "This results folder has no evidence bundle." if exc.kind == "missing" else str(exc)
            )
        stamp = datetime.now(UTC).isoformat(timespec="seconds")
        (built / IMPORTED_FILE).write_text(json.dumps({"imported_at": stamp}), encoding="utf-8")
        name = place_analysis(settings, built, results.sample_label)
    except BaseException:
        shutil.rmtree(built, ignore_errors=True)
        raise
    job.redirect = f"/analysis/{name}"
    return {"name": name, "evidence_problem": problem}


@router.post("/import", response_model=None)
def import_results(request: Request, file: Annotated[UploadFile, File()]) -> JSONResponse:
    settings: UiSettings = request.app.state.settings
    try:
        stored = store_upload(settings, file)
    except UploadError as exc:
        return _bad(str(exc))
    job = request.app.state.jobs.submit("import", lambda j: _import(settings, j, stored))
    return JSONResponse({"job": job.id})


def back_link(job: Job) -> tuple[str, str]:
    """Where the job page leads back to, and what the link says."""
    if job.back is not None:
        return job.back, "Back to the analysis"
    if job.form is not None:
        return f"/analyse?from={job.id}", "Back to the form"
    if job.kind in ("analyse", "import"):
        return "/analyse", "Back to the form"
    if job.kind == "compare":
        return "/compare", "Back to the comparison form"
    return "/", "Back to Onca"


@router.get("/job/{job_id}", response_model=None)
def job_status(request: Request, job_id: str) -> JSONResponse:
    job = _job(request, job_id)
    return JSONResponse(
        {
            "back": back_link(job)[0],
            "state": job.state,
            "elapsed_s": round(job.elapsed_s(), 1),
            "error": job.error,
            "problems": job.problems,
            "redirect": job.redirect if job.state == "done" else None,
            "pending": job.pending,
            "pending_id": job.pending_id,
            "pending_note": preview_note((job.pending or {}).get("messages")),
            "result": job.result if job.state == "done" else None,
        }
    )


@router.get("/job/{job_id}/page", response_class=HTMLResponse)
def job_page(request: Request, job_id: str) -> HTMLResponse:
    job = _job(request, job_id)
    href, label = back_link(job)
    return render(request, "job.html", job_id=job.id, kind=job.kind, back=href, back_label=label)


def _job(request: Request, job_id: str) -> Job:
    try:
        job: Job = request.app.state.jobs.get(job_id)
    except KeyError:
        raise HTTPException(status_code=404) from None
    return job
