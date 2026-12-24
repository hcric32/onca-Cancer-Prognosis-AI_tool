"""The new-analysis form, its background job, and importing a results folder."""

from __future__ import annotations

import io
import os
import time
import zipfile
from pathlib import Path

import httpx
import pytest
from fastapi.testclient import TestClient

from onca.evidence.build import run_analysis_with_evidence
from onca.evidence.bundle import write_bundle
from onca.results import write_results
from onca.tools.registry import default_tools
from onca.ui.jobs import Job, JobStore
from onca.ui.routes_analyse import INPUTS_NOT_KEPT, NAMES_NOT_SAVED
from tests.helpers import busy_profile
from tests.test_cli import write_segments


def segments_bytes(tmp_path: Path) -> bytes:
    return write_segments(tmp_path / "seg.tsv", busy_profile()).read_bytes()


def finish(client: TestClient, job_id: str, timeout: float = 60.0) -> Job:
    store: JobStore = client.app.state.jobs  # type: ignore[attr-defined]
    job = store.get(job_id)
    deadline = time.monotonic() + timeout
    while job.state not in {"done", "failed"}:
        assert time.monotonic() < deadline, f"job stuck in {job.state}"
        time.sleep(0.02)
    return job


def post_analysis(
    client: TestClient, content: bytes, filename: str = "tumour.tsv", **fields: object
) -> httpx.Response:
    data: dict[str, object] = {"build": "GRCh38", "cancer_type": "BRCA"}
    data.update(fields)
    return client.post("/analyse", data=data, files={"file": (filename, content)})


def test_analyse_writes_folder_and_input_copy(ui_client: TestClient, tmp_path: Path) -> None:
    resp = post_analysis(ui_client, segments_bytes(tmp_path))
    assert resp.status_code == 200
    job = finish(ui_client, resp.json()["job"])
    assert job.state == "done", job.error
    assert job.redirect is not None and job.redirect.startswith("/analysis/tumour-")
    name = job.redirect.removeprefix("/analysis/")
    folder = tmp_path / "analyses" / name
    assert (folder / "results.json").is_file()
    assert (folder / "evidence" / "manifest.json").is_file()
    copies = list((tmp_path / "ui" / "inputs" / name).iterdir())
    assert [c.name for c in copies] == ["input.tsv"]
    assert copies[0].read_bytes() == segments_bytes(tmp_path)
    # the upload is removed once the input copy is made
    assert list((tmp_path / "ui" / "uploads").iterdir()) == []
    body = ui_client.get(f"/job/{job.id}").json()
    assert body["state"] == "done"
    assert body["redirect"] == job.redirect


def test_analyse_bad_file_shows_ingest_message(ui_client: TestClient, tmp_path: Path) -> None:
    resp = post_analysis(ui_client, b"this is not a segments file\nat all\n")
    assert resp.status_code == 200
    job = finish(ui_client, resp.json()["job"])
    assert job.state == "failed"
    assert list((tmp_path / "ui" / "uploads").iterdir()) == []  # removed on failure too
    assert job.error is not None
    assert not job.error.startswith("Something went wrong")
    assert "columns" in job.error


def test_analyse_bad_param_refused(ui_client: TestClient, tmp_path: Path) -> None:
    resp = post_analysis(ui_client, segments_bytes(tmp_path), set=["region.max_gap=99999999"])
    assert resp.status_code == 400
    assert "region.max_gap" in resp.json()["error"]
    assert not (tmp_path / "analyses").exists()


def test_analyse_accepts_a_changed_param(ui_client: TestClient, tmp_path: Path) -> None:
    resp = post_analysis(ui_client, segments_bytes(tmp_path), set=["arm.gain_offset=0.6"])
    job = finish(ui_client, resp.json()["job"])
    assert job.state == "done", job.error


def test_purity_percent_hint(ui_client: TestClient, tmp_path: Path) -> None:
    resp = post_analysis(ui_client, segments_bytes(tmp_path), purity="50")
    assert resp.status_code == 400
    assert "did you mean 0.5" in resp.json()["error"]


def test_bad_build_cancer_type_and_ploidy_refused(ui_client: TestClient, tmp_path: Path) -> None:
    seg = segments_bytes(tmp_path)
    assert post_analysis(ui_client, seg, build="hg99").status_code == 400
    assert post_analysis(ui_client, seg, cancer_type="").status_code == 400
    assert post_analysis(ui_client, seg, ploidy="abc").status_code == 400


@pytest.mark.parametrize("name", ["../../evil.tsv", "..\\..\\evil.tsv", "/etc/evil.tsv"])
def test_upload_traversal_name_safe(ui_client: TestClient, tmp_path: Path, name: str) -> None:
    resp = post_analysis(ui_client, segments_bytes(tmp_path), filename=name)
    assert resp.status_code == 200
    job = finish(ui_client, resp.json()["job"])
    assert job.state == "done", job.error
    assert list(tmp_path.rglob("evil.*")) == []
    assert len(list((tmp_path / "ui" / "inputs").rglob("input.*"))) == 1


def test_samples_endpoint_lists_samples(ui_client: TestClient) -> None:
    text = "sample\tchromosome\tstart\tend\ttotal_cn\nA1\t1\t1\t1000\t2\nB2\t1\t1\t1000\t3\n"
    resp = ui_client.post(
        "/analyse/samples", data={"build": "GRCh38"}, files={"file": ("m.tsv", text.encode())}
    )
    assert resp.status_code == 200
    assert resp.json() == {"samples": ["A1", "B2"]}
    single = ui_client.post(
        "/analyse/samples",
        data={"build": "GRCh38"},
        files={"file": ("s.tsv", b"chromosome\tstart\tend\ttotal_cn\n1\t1\t1000\t2\n")},
    )
    assert single.json() == {"samples": []}
    bad = ui_client.post(
        "/analyse/samples", data={"build": "GRCh38"}, files={"file": ("x.tsv", b"nope\n")}
    )
    assert bad.status_code == 400


def test_form_page(ui_client: TestClient) -> None:
    html = ui_client.get("/analyse").text
    assert "No reference cohort built" in html
    assert "arm.gain_offset" in html
    assert "GRCh37" in html and "GRCh38" in html


def test_form_offers_reference_cancer_types(
    ui_client: TestClient, monkeypatch: pytest.MonkeyPatch
) -> None:
    class Stub:
        def cancer_types(self) -> list[str]:
            return ["BRCA", "PRAD"]

    monkeypatch.setattr("onca.ui.routes_analyse.load_default_reference", lambda d: Stub())
    html = ui_client.get("/analyse").text
    assert "<select" in html and "PRAD" in html
    assert "No reference cohort built" not in html


def results_folder(tmp_path: Path, label: str = "zipped") -> Path:
    folder = tmp_path / "src_results"
    profile = busy_profile().model_copy(update={"sample_label": label})
    results, bundle = run_analysis_with_evidence(
        profile, default_tools(), cancer_type="BRCA", reference=None
    )
    folder.mkdir()
    write_results(results, folder / "results.json")
    write_bundle(bundle, folder, folder / "results.json")
    return folder


def zip_folder(folder: Path, extra: dict[str, bytes] | None = None) -> bytes:
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w") as zf:
        for path in sorted(folder.rglob("*")):
            if path.is_file():
                zf.write(path, path.relative_to(folder).as_posix())
        for name, data in (extra or {}).items():
            zf.writestr(name, data)
    return buf.getvalue()


def post_import(client: TestClient, content: bytes) -> httpx.Response:
    return client.post("/import", files={"file": ("results.zip", content)})


NOT_RESULTS = "This zip is not an Onca results folder."


def test_import_zip_roundtrip(ui_client: TestClient, tmp_path: Path) -> None:
    folder = results_folder(tmp_path)
    resp = post_import(ui_client, zip_folder(folder))
    assert resp.status_code == 200
    job = finish(ui_client, resp.json()["job"])
    assert job.state == "done", job.error
    assert job.redirect is not None and job.redirect.startswith("/analysis/zipped-")
    dest = tmp_path / "analyses" / job.redirect.removeprefix("/analysis/")
    assert (dest / "results.json").read_bytes() == (folder / "results.json").read_bytes()
    assert (dest / "evidence" / "manifest.json").is_file()
    assert list((tmp_path / "ui" / "uploads").iterdir()) == []  # the zip is removed after use


def test_import_zip_slip_refused(ui_client: TestClient, tmp_path: Path) -> None:
    folder = results_folder(tmp_path)
    for bad in ("evidence/../../escape.txt", "/abs/results2.json", "evidence/..\\x"):
        job = finish(
            ui_client, post_import(ui_client, zip_folder(folder, {bad: b"x"})).json()["job"]
        )
        assert job.state == "failed"
        assert job.error == NOT_RESULTS
    assert list(tmp_path.rglob("escape*")) == []
    analyses = tmp_path / "analyses"
    assert not analyses.exists() or not list(analyses.iterdir())


def test_import_extra_member_refused(ui_client: TestClient, tmp_path: Path) -> None:
    folder = results_folder(tmp_path)
    job = finish(
        ui_client, post_import(ui_client, zip_folder(folder, {"notes.txt": b"hi"})).json()["job"]
    )
    assert job.state == "failed"
    assert job.error == NOT_RESULTS


def test_import_not_a_zip_or_not_results_refused(ui_client: TestClient) -> None:
    job = finish(ui_client, post_import(ui_client, b"plain text").json()["job"])
    assert job.error == NOT_RESULTS
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w") as zf:
        zf.writestr("results.json", "{}")
    job = finish(ui_client, post_import(ui_client, buf.getvalue()).json()["job"])
    assert job.error == NOT_RESULTS


def test_import_keeps_evidence_problem_as_banner(ui_client: TestClient, tmp_path: Path) -> None:
    folder = results_folder(tmp_path)
    (folder / "evidence" / "findings.json").write_text("not json")
    job = finish(ui_client, post_import(ui_client, zip_folder(folder)).json()["job"])
    assert job.state == "done", job.error
    assert isinstance(job.result, dict) and job.result["evidence_problem"]


def test_failed_job_carries_row_problems(ui_client: TestClient) -> None:
    text = b"chromosome\tstart\tend\ttotal_cn\n1\t1\t1000\t2\n1\t1001\t2000\tabc\n2\t1\t1000\t2\n"
    job = finish(ui_client, post_analysis(ui_client, text).json()["job"])
    assert job.state == "failed"
    assert job.error == "Some rows could not be read."
    body = ui_client.get(f"/job/{job.id}").json()
    assert body["problems"] and body["problems"][0].startswith("row 3")


def test_windows_path_file_name_labels_like_the_cli(ui_client: TestClient, tmp_path: Path) -> None:
    resp = post_analysis(
        ui_client, segments_bytes(tmp_path), filename="C:" + chr(92) + "x" + chr(92) + "tumour.tsv"
    )
    job = finish(ui_client, resp.json()["job"])
    assert job.redirect is not None and job.redirect.startswith("/analysis/tumour-")


def _select(html: str, name: str) -> str:
    start = html.index(f'<select id="{name}"')
    return html[start : html.index("</select>", start)]


@pytest.mark.parametrize("name", ["build", "cancer_type"])
def test_form_starts_with_nothing_chosen(ui_client: TestClient, name: str) -> None:
    select = _select(ui_client.get("/analyse").text, name)
    assert " required" in select.split(">")[0]
    first = select.split("<option")[1]
    assert first.startswith(' value=""') and "selected" in first
    assert select.count("selected") == 1


def test_form_offers_not_in_the_list_and_no_free_text(ui_client: TestClient) -> None:
    html = ui_client.get("/analyse").text
    select = _select(html, "cancer_type")
    assert '<option value="PANCAN">Not in the list (pan-cancer only)</option>' in select
    assert '<option value="UVM">UVM</option>' in select
    assert '<input type="text" id="cancer_type"' not in html


def test_unchosen_build_or_cancer_type_refused(ui_client: TestClient, tmp_path: Path) -> None:
    seg = segments_bytes(tmp_path)
    no_build = post_analysis(ui_client, seg, build="")
    assert (no_build.status_code, no_build.json()) == (400, {"error": "Choose a genome build."})
    files = {"file": ("tumour.tsv", seg)}
    left_out = ui_client.post("/analyse", data={"cancer_type": "BRCA"}, files=files)
    assert (left_out.status_code, left_out.json()) == (400, {"error": "Choose a genome build."})
    no_type = post_analysis(ui_client, seg, cancer_type=" ")
    assert no_type.status_code == 400
    assert no_type.json()["error"].startswith("Choose a cancer type")
    assert not (tmp_path / "analyses").exists()


def test_cancer_type_not_in_the_list_refused_without_a_guess(
    ui_client: TestClient, tmp_path: Path
) -> None:
    resp = post_analysis(ui_client, segments_bytes(tmp_path), cancer_type="RCC")
    assert resp.status_code == 400
    assert "Not in the list" in resp.json()["error"]


def test_pan_cancer_choice_runs(ui_client: TestClient, tmp_path: Path) -> None:
    resp = post_analysis(ui_client, segments_bytes(tmp_path), cancer_type="PANCAN")
    job = finish(ui_client, resp.json()["job"])
    assert job.state == "done", job.error
    page = ui_client.get(str(job.redirect)).text
    assert "pan-cancer only (no TCGA cancer type chosen)" in page


def test_failed_analysis_keeps_the_form(ui_client: TestClient) -> None:
    resp = post_analysis(
        ui_client,
        b"this is not a segments file\n",
        build="GRCh37",
        cancer_type="PRAD",
        sample='S"1',
        purity="0.7",
        ploidy="3.1",
        assay="wgs",
        mutation_sample="TUM-9",
        set=["arm.gain_offset=0.6"],
    )
    job = finish(ui_client, resp.json()["job"])
    assert job.state == "failed"
    back = ui_client.get(f"/job/{job.id}").json()["back"]
    assert back == f"/analyse?from={job.id}"
    assert f'href="{back}"' in ui_client.get(f"/job/{job.id}/page").text
    html = ui_client.get(back).text
    assert '<option value="GRCh37" selected>' in _select(html, "build")
    assert '<option value="PRAD" selected>' in _select(html, "cancer_type")
    assert '<option value="wgs" selected>' in _select(html, "assay")
    for name, value in (
        ("sample", "S&#34;1"),
        ("purity", "0.7"),
        ("ploidy", "3.1"),
        ("mutation_sample", "TUM-9"),
    ):
        assert f'name="{name}" value="{value}"' in html
    assert 'data-param="arm.gain_offset" value="0.6"' in html
    assert "Choose the file again" in html
    assert 'id="sample-changed"' in html  # where job.js says that the sample was changed
    # An unknown job gives the empty form.
    assert "selected>GRCh37" not in ui_client.get("/analyse?from=nope").text


def test_samples_listed_before_a_build_is_chosen(ui_client: TestClient) -> None:
    text = "sample\tchromosome\tstart\tend\ttotal_cn\nA1\t1\t1\t1000\t2\nB2\t1\t1\t1000\t3\n"
    resp = ui_client.post(
        "/analyse/samples", data={"build": ""}, files={"file": ("m.tsv", text.encode())}
    )
    assert resp.json() == {"samples": ["A1", "B2"]}


def test_analysis_saved_when_its_input_copy_fails(ui_client: TestClient, tmp_path: Path) -> None:
    (tmp_path / "ui").mkdir()
    (tmp_path / "ui" / "inputs").write_text("in the way")
    (tmp_path / "ui" / "input_names").write_text("in the way")
    job = finish(ui_client, post_analysis(ui_client, segments_bytes(tmp_path)).json()["job"])
    assert job.state == "done", job.error
    [folder] = (tmp_path / "analyses").iterdir()
    assert job.redirect == f"/analysis/{folder.name}"
    assert job.result == {"name": folder.name, "notes": [INPUTS_NOT_KEPT, NAMES_NOT_SAVED]}


def test_a_half_made_input_copy_is_removed(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    def disk_full(src: Path, dst: Path) -> None:
        Path(dst).write_bytes(Path(src).read_bytes()[:10])
        raise OSError("No space left on device")

    monkeypatch.setattr("onca.ui.routes_analyse.shutil.copy2", disk_full)
    job = finish(ui_client, post_analysis(ui_client, segments_bytes(tmp_path)).json()["job"])
    assert job.state == "done" and job.result["notes"] == [INPUTS_NOT_KEPT]  # type: ignore[index]
    assert list((tmp_path / "ui" / "inputs").iterdir()) == []


def _rezip(folder: Path, top: str, extra: dict[str, bytes]) -> bytes:
    """The folder as a zip whose members all sit under `top`, folder entries included."""
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w") as zf:
        zf.writestr(f"{top}/", b"")
        zf.writestr(f"{top}/evidence/", b"")
        for path in sorted(folder.rglob("*")):
            if path.is_file():
                zf.write(path, f"{top}/{path.relative_to(folder).as_posix()}")
        for name, data in extra.items():
            zf.writestr(name, data)
    return buf.getvalue()


ONCA_EXTRAS = {
    "report.md": b"r",
    "report.json": b"r",
    "report.html": b"r",
    "figures/fig1.svg": b"f",
    "figures/tables/fig1.csv": b"f",
    "earlier-20261224T010843/report.md": b"r",
    "earlier-20261224T010843-2/figures/fig1.svg": b"r",
}


@pytest.mark.parametrize("wrapped", [False, True])
def test_import_zip_as_people_make_it(ui_client: TestClient, tmp_path: Path, wrapped: bool) -> None:
    folder = results_folder(tmp_path)
    if wrapped:
        mac = {"__MACOSX/My tumour/._results.json": b"m", "My tumour/.DS_Store": b"m"}
        extras = {f"My tumour/{k}": v for k, v in ONCA_EXTRAS.items()}
        content = _rezip(folder, "My tumour", mac | extras)
    else:
        content = zip_folder(folder, ONCA_EXTRAS)
    job = finish(ui_client, post_import(ui_client, content).json()["job"])
    assert job.state == "done", job.error
    dest = tmp_path / "analyses" / (job.redirect or "").removeprefix("/analysis/")
    assert (dest / "results.json").read_bytes() == (folder / "results.json").read_bytes()
    assert job.result["evidence_problem"] is None  # type: ignore[index]
    assert {p.name for p in dest.iterdir()} == {"results.json", "evidence", "imported.json"}


def test_refused_import_says_what_is_in_the_way(ui_client: TestClient, tmp_path: Path) -> None:
    folder = results_folder(tmp_path)
    (folder / "report.md").write_text("r")

    def problems(content: bytes) -> list[str]:
        job = finish(ui_client, post_import(ui_client, content).json()["job"])
        assert job.state == "failed" and job.error == NOT_RESULTS
        return job.problems

    only = "Zip only results.json and its evidence folder."
    assert problems(zip_folder(folder, {"notes.txt": b"hi"})) == [
        f"It also holds notes.txt. {only}"
    ]
    assert problems(_rezip(folder, "a", {"a/notes.txt": b"hi"})) == [
        f"It also holds a/notes.txt. {only}"
    ]
    # two results folders in one zip: neither is picked for the user
    assert problems(_rezip(folder, "a", {"b/results.json": b"{}"})) == [
        "There is no results.json at the top of the zip."
    ]
    # one name as a file and as a folder
    assert problems(zip_folder(folder, {"evidence/x": b"f", "evidence/x/y": b"f"})) == [
        "It holds both a file and a folder named evidence/x."
    ]
    # a wrapping folder does not get round the path checks
    assert problems(_rezip(folder, "a", {"a/evidence/../../../escape.txt": b"x"}))
    assert problems(_rezip(folder, "a", {"a/figures/../../../escape.txt": b"x"}))
    assert list(tmp_path.rglob("escape*")) == []


def test_import_page_says_reports_and_figures_are_left_out(ui_client: TestClient) -> None:
    assert "Reports and figures in it are not imported." in ui_client.get("/analyse").text


@pytest.mark.parametrize("ploidy", ["0", "-1", "nan", "inf"])
def test_impossible_ploidy_refused_on_the_form(
    ui_client: TestClient, tmp_path: Path, ploidy: str
) -> None:
    resp = post_analysis(ui_client, segments_bytes(tmp_path), ploidy=ploidy)
    assert resp.status_code == 400  # before a job starts, so the form is still there
    assert resp.json()["error"] == f"ploidy must be a number above 0 (got {ploidy})."


@pytest.mark.skipif(os.name == "nt", reason="needs Unix file permissions")
def test_folders_made_by_an_analysis_are_private(ui_client: TestClient, tmp_path: Path) -> None:
    old = os.umask(0o022)
    try:
        resp = post_analysis(ui_client, segments_bytes(tmp_path))
        assert finish(ui_client, resp.json()["job"]).state == "done"
    finally:
        os.umask(old)
    tops = [p for top in ("analyses", "ui") for p in (tmp_path / top).rglob("*") if p.is_dir()]
    made = {p.relative_to(tmp_path).parts[:2] for p in tops}
    assert made >= {("ui", "inputs"), ("ui", "input_names"), ("ui", "uploads"), ("ui", "work")}
    assert [p for p in tops if p.stat().st_mode & 0o077] == []


def _with_samples(tmp_path: Path, *names: str) -> bytes:
    """The test segments once for each sample name, with a sample column."""
    header, *rows = segments_bytes(tmp_path).decode().splitlines()
    columns = header.split("\t")
    if "sample" in columns:
        at = columns.index("sample")
        rows = ["\t".join(c for i, c in enumerate(r.split("\t")) if i != at) for r in rows]
        header = "\t".join(c for c in columns if c != "sample")
    lines = [f"sample\t{header}", *(f"{name}\t{row}" for name in names for row in rows)]
    return ("\n".join(lines) + "\n").encode()


def test_sample_picker_keeps_names_whole(ui_client: TestClient, tmp_path: Path) -> None:
    content = _with_samples(tmp_path, "S, one", "B.")
    resp = ui_client.post("/analyse/samples", files={"file": ("m.tsv", content)})
    assert resp.json() == {"samples": ["B.", "S, one"]}
    for name in resp.json()["samples"]:  # each name offered can be analysed
        done = post_analysis(ui_client, content, sample=name).json()["job"]
        job = finish(ui_client, done)
        assert job.state == "done", job.error


def test_sample_called_input_keeps_its_name(ui_client: TestClient, tmp_path: Path) -> None:
    content = _with_samples(tmp_path, "input")
    job = finish(ui_client, post_analysis(ui_client, content, "cohort.tsv").json()["job"])
    assert (job.redirect or "").startswith("/analysis/input-"), job.error
