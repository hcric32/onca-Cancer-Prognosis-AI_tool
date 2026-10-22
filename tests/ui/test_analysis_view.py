"""The analysis page: header, key numbers, findings and the evidence fragment."""

from __future__ import annotations

import html
import json
from pathlib import Path

from fastapi.testclient import TestClient

from onca.agent.pseudonyms import Pseudonyms
from onca.agent.summaries import build_summary
from onca.evidence.explain import format_finding
from onca.results import read_results, write_results
from onca.ui.app import UiSettings
from onca.ui.library import analysis_by_name
from onca.ui.views import analysis_view
from tests.compare.helpers import analysed


def settings(tmp_path: Path) -> UiSettings:
    return UiSettings(data_dir=tmp_path, token="t" * 43, port=8765)


def make(tmp_path: Path, name: str = "t1", params: dict[str, object] | None = None) -> Path:
    return analysed(tmp_path / "analyses", name, params=params)


def page(client: TestClient, name: str) -> str:
    resp = client.get(f"/analysis/{name}")
    assert resp.status_code == 200
    return resp.text


def test_header_and_numbers_match_results(ui_client: TestClient, tmp_path: Path) -> None:
    path = make(tmp_path)
    results = read_results(path)
    view = analysis_view(analysis_by_name(settings(tmp_path), "t1"))
    assert view.header["Sample"] == "t1"
    assert view.header["Build"] == "GRCh38"
    assert view.header["Input sha256"] == results.input_sha256
    assert view.header["Changed parameters"].startswith("none")
    _, values = build_summary(results, Pseudonyms())
    shown = {k.display for k in view.key_numbers}
    assert shown
    assert shown <= {v.display for v in values.values()}
    body = page(ui_client, "t1")
    for k in view.key_numbers:
        assert html.escape(k.display) in body


def test_badges_from_evidence(tmp_path: Path) -> None:
    path = make(tmp_path, params={"arm.gain_offset": 0.6})
    findings_path = path.parent / "evidence" / "findings.json"
    data = json.loads(findings_path.read_text(encoding="utf-8"))
    target = next(f for f in data if f["id"].startswith("gene:"))
    target["borderline"] = True
    findings_path.write_text(json.dumps(data), encoding="utf-8")
    view = analysis_view(analysis_by_name(settings(tmp_path), "t1"))
    assert any("not validated" in k.badges for k in view.key_numbers)
    row = next(r for r in view.findings if r.id == target["id"])
    assert row.borderline is True and row.quiet is False
    assert "arm.gain_offset = 0.6" in view.header["Changed parameters"]


def test_quiet_rows_are_the_ones_the_chat_counts(tmp_path: Path) -> None:
    make(tmp_path)
    view = analysis_view(analysis_by_name(settings(tmp_path), "t1"))
    assert any(r.quiet for r in view.findings)
    assert all(r.kind in {"arm", "gene", "region", "cin", "value"} for r in view.findings)


def test_finding_fragment_equals_explain(ui_client: TestClient, tmp_path: Path) -> None:
    from onca.evidence.bundle import read_bundle

    path = make(tmp_path)
    bundle = read_bundle(path.parent / "evidence", path)
    f = next(x for x in bundle.findings if x.id.startswith("gene:"))
    resp = ui_client.get(f"/analysis/t1/finding/{f.id}")
    assert resp.status_code == 200
    assert '<pre class="evidence">' in resp.text
    text = format_finding(f, bundle)
    assert html.unescape(resp.text).count(text) == 1
    if "<" in text or "&" in text or "'" in text:
        assert text not in resp.text  # present only in escaped form


def test_missing_evidence_banner(ui_client: TestClient, tmp_path: Path) -> None:
    import shutil

    path = make(tmp_path)
    shutil.rmtree(path.parent / "evidence")
    body = page(ui_client, "t1")
    assert 'id="evidence-banner"' in body
    assert "No evidence found" in body
    assert 'id="findings-table"' not in body
    assert ui_client.get("/analysis/t1/finding/wgd").status_code == 404


def test_stale_evidence_banner(ui_client: TestClient, tmp_path: Path) -> None:
    path = make(tmp_path)
    write_results(
        read_results(path).model_copy(update={"created_at": "2026-01-01T00:00:00+00:00"}), path
    )
    body = page(ui_client, "t1")
    assert 'id="evidence-banner"' in body
    assert "different analysis" in body
    assert 'id="findings-table"' not in body


def test_unknown_finding_404(ui_client: TestClient, tmp_path: Path) -> None:
    make(tmp_path)
    assert ui_client.get("/analysis/t1/finding/gene:NOPE").status_code == 404
    assert ui_client.get("/analysis/missing/finding/wgd").status_code == 404
    assert ui_client.get("/analysis/missing").status_code == 404


def test_label_is_escaped(ui_client: TestClient, tmp_path: Path) -> None:
    path = make(tmp_path)
    write_results(
        read_results(path).model_copy(update={"sample_label": "<script>x</script>"}), path
    )
    body = page(ui_client, "t1")
    assert "<script>x</script>" not in body
    assert "&lt;script&gt;x&lt;/script&gt;" in body
