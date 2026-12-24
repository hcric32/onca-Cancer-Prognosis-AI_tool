"""The report page (browser-UI Task 9). Fake model only; synthetic data only."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

from onca.agent.audit import AuditLog, default_audit_dir
from onca.agent.model import FakeModel, text_response
from onca.ui.chat import NO_KEY
from tests.agent.support import claim, draft_json
from tests.ui.test_chat import LABEL, NAME, make_analysis, poll, use_fake

DRAFT = draft_json(
    claim("Ploidy is {ploidy.ploidy}.", ["r1", "ploidy"]),
    claim(
        "CCND1 copy number is {gene_cn.genes.CCND1.copy_number}.",
        ["r1", "ploidy"],
        section="direction",
    ),
)


@pytest.fixture(autouse=True)
def _api_key(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("ANTHROPIC_API_KEY", "test-key-not-real")


def digests(folder: Path) -> dict[str, str]:
    return {
        str(p.relative_to(folder)): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in sorted(folder.rglob("*"))
        if p.is_file()
    }


def write(client: TestClient) -> dict[str, object]:
    r = client.post(f"/analysis/{NAME}/report")
    assert r.status_code == 200, r.text
    body = poll(client, r.json()["job"], {"done", "failed"})
    assert body["state"] == "done", body
    return body  # type: ignore[no-any-return]


def test_report_written_under_ui_reports_and_analysis_untouched(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    results_path, _ = make_analysis(tmp_path)
    before = digests(results_path.parent)
    fake = use_fake(monkeypatch, [text_response(DRAFT)])
    body = write(ui_client)
    redirect = str(body["redirect"])
    prefix = f"/analysis/{NAME}/report/"
    assert redirect.startswith(prefix)
    stamp = redirect[len(prefix) :]
    folder = tmp_path / "ui" / "reports" / NAME / stamp
    assert (folder / "report.md").is_file() and (folder / "report.json").is_file()
    assert digests(results_path.parent) == before  # not one byte written into the analysis
    assert len(fake.requests) == 1
    sent = json.dumps(fake.requests[0].model_dump(mode="json"))
    assert LABEL not in sent and str(results_path) not in sent
    page = ui_client.get(redirect)
    assert page.status_code == 200
    assert "Ploidy is " in page.text
    # the audit log holds the call
    assert AuditLog(default_audit_dir()).entries()
    # the analysis page lists it
    assert stamp in ui_client.get(f"/analysis/{NAME}").text


def test_report_page_escapes_and_downloads(ui_client: TestClient, tmp_path: Path) -> None:
    make_analysis(tmp_path)
    folder = tmp_path / "ui" / "reports" / NAME / "20261023T101010"
    folder.mkdir(parents=True)
    text = "# Report\n\n<script>alert(1)</script> & more\n"
    (folder / "report.md").write_text(text, encoding="utf-8", newline="\n")
    page = ui_client.get(f"/analysis/{NAME}/report/20261023T101010")
    assert page.status_code == 200
    assert "&lt;script&gt;alert(1)&lt;/script&gt; &amp; more" in page.text
    assert "<script>alert(1)" not in page.text
    assert '<pre class="report">' in page.text
    dl = ui_client.get(f"/analysis/{NAME}/report/20261023T101010/report.md")
    assert dl.status_code == 200
    assert dl.content == text.encode()
    assert "attachment" in dl.headers["content-disposition"]
    assert ui_client.get(f"/analysis/{NAME}/report/..%2f..").status_code in (400, 404)
    assert ui_client.get(f"/analysis/{NAME}/report/notastamp").status_code == 404
    assert ui_client.get(f"/analysis/{NAME}/report/20261023T999999").status_code == 404


def test_report_without_api_key_message(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    make_analysis(tmp_path)
    monkeypatch.delenv("ANTHROPIC_API_KEY", raising=False)
    fake = FakeModel([])
    monkeypatch.setattr("onca.ui.chat.make_adapter", lambda: fake)
    r = ui_client.post(f"/analysis/{NAME}/report")
    assert r.status_code == 409
    assert r.json()["error"] == NO_KEY
    assert fake.requests == []
    assert not (tmp_path / "ui" / "reports").exists()
    page = ui_client.get(f"/analysis/{NAME}")
    assert NO_KEY in page.text


def test_browser_shows_rendered_report_and_old_reports_as_text(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    make_analysis(tmp_path)
    use_fake(monkeypatch, [text_response(DRAFT)])
    body = write(ui_client)
    redirect = str(body["redirect"])
    page = ui_client.get(redirect)
    assert page.status_code == 200
    assert '<div class="onca-report">' in page.text and "<details>" in page.text
    assert f'href="/analysis/{NAME}#figures-fig' in page.text
    assert "/charts#fig" not in page.text
    assert '<pre class="report">' not in page.text
    assert f"{redirect}/report.md" in page.text  # the download button stays
    # a report folder written before report.html existed shows report.md as text
    (tmp_path / "ui" / "reports" / NAME / redirect.rsplit("/", 1)[1] / "report.html").unlink()
    old = ui_client.get(redirect)
    assert '<pre class="report">' in old.text and "onca-report" not in old.text


def test_browser_page_falls_back_to_text_when_analysis_changed(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    make_analysis(tmp_path)
    use_fake(monkeypatch, [text_response(DRAFT)])
    redirect = str(write(ui_client)["redirect"])
    folder = tmp_path / "ui" / "reports" / NAME / redirect.rsplit("/", 1)[1]
    import json

    data = json.loads((folder / "report.json").read_text(encoding="utf-8"))
    data["evidence_sha256"] = "0" * 64  # as if the analysis were re-run after the report
    (folder / "report.json").write_text(json.dumps(data), encoding="utf-8")
    page = ui_client.get(redirect)
    assert '<pre class="report">' in page.text and "onca-report" not in page.text


def test_browser_report_rebuilds_from_stored_input(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    import shutil

    results_path, _ = make_analysis(tmp_path)
    shutil.rmtree(results_path.parent / "evidence")
    fake = use_fake(monkeypatch, [text_response(DRAFT)])
    body = write(ui_client)
    assert len(fake.requests) == 1
    assert (results_path.parent / "evidence" / "manifest.json").is_file()
    assert str(body["redirect"]).startswith(f"/analysis/{NAME}/report/")


def test_browser_report_without_stored_input_fails_with_page_message(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    import shutil

    results_path, _ = make_analysis(tmp_path, store_input=False)
    shutil.rmtree(results_path.parent / "evidence")
    fake = use_fake(monkeypatch, [text_response(DRAFT)])
    r = ui_client.post(f"/analysis/{NAME}/report")
    assert r.status_code == 200, r.text
    body = poll(ui_client, r.json()["job"], {"done", "failed"})
    assert body["state"] == "failed"
    assert "attach the segments file on the analysis page" in str(body["error"]).lower()
    assert "--input" not in str(body["error"])
    assert fake.requests == []
    assert not (tmp_path / "ui" / "reports").exists()
    assert AuditLog(default_audit_dir()).entries() == []


# REP-5: the page says when the saved report no longer matches the analysis, or when it
# cannot tell.
CHANGED = (
    "The evidence of this analysis has changed since this report was written, so the report may "
    "not match the current results. Write a new report to update it."
)
UNCHECKED = "Onca could not check this report against the current analysis; it is shown as saved."


def test_report_page_says_when_the_analysis_changed(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    make_analysis(tmp_path)
    use_fake(monkeypatch, [text_response(DRAFT)])
    redirect = str(write(ui_client)["redirect"])
    current = ui_client.get(redirect).text
    assert CHANGED not in current and UNCHECKED not in current
    folder = tmp_path / "ui" / "reports" / NAME / redirect.rsplit("/", 1)[1]
    saved = (folder / "report.json").read_text(encoding="utf-8")
    data = json.loads(saved)
    data["evidence_sha256"] = "0" * 64
    (folder / "report.json").write_text(json.dumps(data), encoding="utf-8")
    assert CHANGED in ui_client.get(redirect).text
    (folder / "report.html").unlink()  # a report from before report.html is checked too
    assert CHANGED in ui_client.get(redirect).text
    (folder / "report.json").write_text(saved, encoding="utf-8")
    page = ui_client.get(redirect).text
    assert '<pre class="report">' in page and CHANGED not in page and UNCHECKED not in page
    (folder / "report.json").unlink()
    assert UNCHECKED in ui_client.get(redirect).text


@pytest.mark.parametrize("when", ["before", "after"])
def test_browser_report_that_cannot_be_built_says_so(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, when: str
) -> None:
    from onca.agent import report as report_mod
    from onca.ui import routes_report

    def broken(*_: object) -> None:
        raise report_mod.ReportError("Changed genes missing from the report: MYC")

    make_analysis(tmp_path)
    fake = use_fake(monkeypatch, [text_response(DRAFT)])
    if when == "before":  # found while building the fixed part: nothing is sent
        monkeypatch.setattr(report_mod, "check_report_genes", broken)
    else:
        monkeypatch.setattr(routes_report, "write_report", broken)
    r = ui_client.post(f"/analysis/{NAME}/report")
    body = poll(ui_client, r.json()["job"], {"done", "failed"})
    assert body["state"] == "failed" and "MYC" in str(body["error"])
    assert len(fake.requests) == (0 if when == "before" else 1)
    assert ("The model call was made" in str(body["error"])) == (when == "after")
