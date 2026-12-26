"""The optional mutation upload and data type on the new-analysis form."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import pandas as pd
import pytest
from fastapi.testclient import TestClient
from typer.testing import CliRunner

from onca.cli import app
from onca.results import read_results
from onca.subclonal import backend
from onca.ui.chat import stored_input
from tests.test_analysis_two_hit import OUTSIDE_NOTE, two_hit_maf
from tests.test_cli import analyse_args
from tests.ui.test_analyse import finish, segments_bytes

DATA = Path(__file__).parent.parent / "data"


class Fake:
    def __call__(self, table: pd.DataFrame, *a: Any, **k: Any) -> pd.DataFrame:
        n = len(table)
        k1 = n * 7 // 10
        rows = [
            {
                "mutation_id": mid,
                "sample_id": "t",
                "cluster_id": 0 if i < k1 else 1,
                "cellular_prevalence": 1.0 if i < k1 else 0.5,
                "ccf": 1.0 if i < k1 else 0.5,
            }
            for i, mid in enumerate(table["mutation_id"])
        ]
        return pd.DataFrame(rows)


def maf_bytes(n: int = 150) -> bytes:
    lines = [
        "Hugo_Symbol\tChromosome\tStart_Position\tReference_Allele\tTumor_Seq_Allele2\t"
        "Tumor_Sample_Barcode\tt_ref_count\tt_alt_count"
    ]
    lines += [f"G{i}\tchr1\t{1000 + i}\tA\tC\tT1\t75\t25" for i in range(n)]
    return ("\n".join(lines) + "\n").encode()


def post(
    client: TestClient, tmp_path: Path, mutations: tuple[str, bytes] | None = None, **fields: object
) -> Any:
    data: dict[str, object] = {"build": "GRCh38", "cancer_type": "BRCA"}
    data.update(fields)
    files: dict[str, Any] = {"file": ("tumour.tsv", segments_bytes(tmp_path))}
    if mutations is not None:
        files["mutations"] = mutations
    return client.post("/analyse", data=data, files=files)


def test_form_has_mutation_slot_and_assay(ui_client: TestClient) -> None:
    html = ui_client.get("/analyse").text
    assert 'name="mutations"' in html
    assert "Mutations (optional): MAF or VCF with read depths" in html
    assert "Data type" in html
    for label in ("Not stated", "Whole genome", "Exome", "Panel"):
        assert f">{label}</option>" in html
    assert 'name="assay"' in html


def test_upload_with_mutations_runs(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(backend, "run_pyclone", Fake())
    resp = post(ui_client, tmp_path, ("m.maf", maf_bytes()), assay="wgs", purity="0.6")
    assert resp.status_code == 200, resp.text
    job = finish(ui_client, resp.json()["job"])
    assert job.state == "done", job.error
    name = (job.redirect or "").removeprefix("/analysis/")
    results = read_results(tmp_path / "analyses" / name / "results.json")
    assert results.subclonal is not None
    assert results.subclonal.assay == "wgs"
    assert results.subclonal.purity_source == "user"
    assert results.subclonal.answer == "yes"
    copies = sorted(c.name for c in (tmp_path / "ui" / "inputs" / name).iterdir())
    assert copies == ["input.tsv", "mutations.maf"]


def test_upload_without_mutations_unchanged(ui_client: TestClient, tmp_path: Path) -> None:
    resp = post(ui_client, tmp_path)
    assert resp.status_code == 200
    job = finish(ui_client, resp.json()["job"])
    assert job.state == "done", job.error
    name = (job.redirect or "").removeprefix("/analysis/")
    assert read_results(tmp_path / "analyses" / name / "results.json").subclonal is None
    assert [c.name for c in (tmp_path / "ui" / "inputs" / name).iterdir()] == ["input.tsv"]


def test_mutation_file_removed_after_job(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(backend, "run_pyclone", Fake())
    resp = post(ui_client, tmp_path, ("m.maf", maf_bytes()), purity="0.6")
    job = finish(ui_client, resp.json()["job"])
    assert job.state == "done", job.error
    assert list((tmp_path / "ui" / "uploads").iterdir()) == []
    # and when the job fails (two-sample VCF without a sample name)
    vcf = (DATA / "mutations_mutect2.vcf.txt").read_bytes()
    resp = post(ui_client, tmp_path, ("m.vcf", vcf))
    job = finish(ui_client, resp.json()["job"])
    assert job.state == "failed"
    assert list((tmp_path / "ui" / "uploads").iterdir()) == []


def test_two_sample_vcf_gives_plain_message(ui_client: TestClient, tmp_path: Path) -> None:
    vcf = (DATA / "mutations_mutect2.vcf.txt").read_bytes()
    job = finish(ui_client, post(ui_client, tmp_path, ("m.vcf", vcf)).json()["job"])
    assert job.state == "failed"
    assert job.error is not None
    shown = " ".join([job.error, *job.problems])
    assert "NORMAL" in shown and "TUMOR" in shown
    assert not job.error.startswith("Something went wrong")


def test_mutation_sample_passed_through(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    vcf = (DATA / "mutations_mutect2.vcf.txt").read_bytes()
    resp = post(ui_client, tmp_path, ("m.vcf", vcf), mutation_sample="TUMOR", purity="0.5")
    job = finish(ui_client, resp.json()["job"])
    assert job.state == "done", job.error


def test_bad_assay_value_rejected(ui_client: TestClient, tmp_path: Path) -> None:
    resp = post(ui_client, tmp_path, ("m.maf", maf_bytes()), assay="bogus")
    assert resp.status_code == 400
    error = resp.json()["error"]
    assert "Data type" in error and "bogus" in error
    assert not (tmp_path / "analyses").exists()
    assert not (tmp_path / "ui" / "uploads").exists() or not list(
        (tmp_path / "ui" / "uploads").iterdir()
    )


def test_upload_keeps_mutation_reader_notes(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from onca.ui import routes_analyse

    real = routes_analyse.read_mutations

    def noted(*a: object, **k: object) -> object:
        return real(*a, **k).model_copy(update={"notes": ("Reader note for the test.",)})  # type: ignore[arg-type]

    monkeypatch.setattr(backend, "run_pyclone", Fake())
    monkeypatch.setattr(routes_analyse, "read_mutations", noted)
    resp = post(ui_client, tmp_path, ("m.maf", maf_bytes()), assay="wgs", purity="0.6")
    job = finish(ui_client, resp.json()["job"])
    assert job.state == "done", job.error
    name = (job.redirect or "").removeprefix("/analysis/")
    results = read_results(tmp_path / "analyses" / name / "results.json")
    assert "Reader note for the test." in results.ingest_notes


def test_assay_options_follow_assays(ui_client: TestClient) -> None:
    from onca.ui.routes_analyse import ASSAYS

    html = ui_client.get("/analyse").text
    at = [html.index(f">{label}</option>") for label in ASSAYS.values()]
    assert html.index(">Not stated</option>") == min(at)


def test_mutation_build_mismatch_gives_plain_message(ui_client: TestClient, tmp_path: Path) -> None:
    lines = [
        "Chromosome\tStart_Position\tReference_Allele\tTumor_Seq_Allele2\t"
        "t_ref_count\tt_alt_count\tNCBI_Build"
    ]
    lines += [f"chr1\t{1000 + i}\tA\tC\t75\t25\tGRCh37" for i in range(150)]
    maf = ("\n".join(lines) + "\n").encode()
    job = finish(ui_client, post(ui_client, tmp_path, ("m.maf", maf)).json()["job"])
    assert job.state == "failed"
    assert job.error is not None
    shown = " ".join([job.error, *job.problems])
    assert "GRCh37" in shown and "GRCh38" in shown
    assert not job.error.startswith("Something went wrong")


def test_attaching_a_segments_file_keeps_the_stored_mutations(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("ANTHROPIC_API_KEY", "dummy")  # the attach form is shown only with a key
    monkeypatch.setattr(backend, "run_pyclone", Fake())
    names = []
    for _ in range(2):
        resp = post(ui_client, tmp_path, ("m.maf", maf_bytes()), assay="wgs", purity="0.6")
        job = finish(ui_client, resp.json()["job"])
        names.append((job.redirect or "").removeprefix("/analysis/"))
    form = {"pick": names, f"label:{names[0]}": "p", f"label:{names[1]}": "m"}
    job = finish(ui_client, ui_client.post("/compare", data=form).json()["job"])
    comparison = (job.redirect or "").removeprefix("/comparison/")
    segments = segments_bytes(tmp_path)
    # named so that it sorts after mutations.maf, or would take its name
    for url, name, filename, kept in (
        (f"/analysis/{names[0]}/input", names[0], "tumour.tsv", "tumour.tsv"),
        (f"/comparison/{comparison}/input/m", names[1], "mutations.maf", "input-mutations.maf"),
    ):
        for _ in range(2):  # attaching again replaces only the segments file
            resp = ui_client.post(url, files={"file": (filename, segments)})
            assert resp.json() == {"ok": True}
        folder = tmp_path / "ui" / "inputs" / name
        assert sorted(p.name for p in folder.iterdir()) == sorted([kept, "mutations.maf"])
        assert (folder / "mutations.maf").read_bytes() == maf_bytes()
        used = stored_input(ui_client.app.state.settings, name)  # type: ignore[attr-defined]
        assert used is not None and used.read_bytes() == segments
    assert list((tmp_path / "ui" / "uploads").iterdir()) == []
    # with the segments file gone, the mutation file is not taken for it
    (folder / kept).unlink()
    assert stored_input(ui_client.app.state.settings, name) is None  # type: ignore[attr-defined]
    page = ui_client.get(f"/comparison/{comparison}").text
    assert page.count('<span class="badge">attached</span>') == 1


def test_cli_and_upload_give_the_same_block(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(backend, "run_pyclone", Fake())
    maf = two_hit_maf(tmp_path / "m.maf")
    resp = post(
        ui_client,
        tmp_path,
        ("m.maf", maf.read_bytes()),
        assay="exome",
        purity="0.6",
        mutation_sample="T1",
    )
    assert resp.status_code == 200, resp.text
    job = finish(ui_client, resp.json()["job"])
    assert job.state == "done", job.error
    name = (job.redirect or "").removeprefix("/analysis/")
    uploaded = read_results(tmp_path / "analyses" / name / "results.json")

    seg = tmp_path / "cli.tsv"
    seg.write_bytes(segments_bytes(tmp_path))
    out = tmp_path / "cli-out"
    args = [*analyse_args(seg, out), "--mutations", str(maf), "--mutation-sample", "T1"]
    result = CliRunner().invoke(app, [*args, "--assay", "exome", "--purity", "0.6"])
    assert result.exit_code == 0, result.output
    typed = read_results(out / "results.json")

    assert uploaded.two_hit is not None
    assert uploaded.two_hit.state == "with_mutations"
    assert any(g.events for g in uploaded.two_hit.genes)
    assert uploaded.two_hit == typed.two_hit
    assert OUTSIDE_NOTE in uploaded.ingest_notes and OUTSIDE_NOTE in typed.ingest_notes
