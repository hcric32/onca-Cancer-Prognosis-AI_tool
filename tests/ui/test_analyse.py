"""The new-analysis form, its background job, and importing a results folder."""

from __future__ import annotations

import io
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
