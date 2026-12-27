"""The analysis page: header, key numbers, findings and the evidence fragment."""

from __future__ import annotations

import html
import json
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

from onca.agent.pseudonyms import Pseudonyms
from onca.agent.summaries import build_summary
from onca.evidence.explain import format_finding
from onca.results import read_results, write_results
from onca.ui.app import UiSettings
from onca.ui.library import analysis_by_name
from onca.ui.views import KEY_VALUE_IDS, FindingRow, analysis_view
from tests.compare.helpers import analysed
from tests.helpers import drop_checksums


def settings(tmp_path: Path) -> UiSettings:
    return UiSettings(data_dir=tmp_path, token="t" * 43, port=8765)


def known_biology_badges(row: FindingRow) -> list[str]:
    """A row's badges other than the input-quality one, which these tests do not cover."""
    return [b for b in row.badges if b != "quality warning"]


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
    by_id = {k.id: k for k in view.key_numbers}
    expected = [i for i in KEY_VALUE_IDS if i in values]
    assert len(expected) >= 7
    assert [k.id for k in view.key_numbers][: len(expected)] == expected
    for vid in expected:
        assert by_id[vid].display == values[vid].display
        assert ("not validated" in by_id[vid].badges) == (not values[vid].validated)
    cin = [k for k in view.key_numbers if k.id.startswith("cin_signatures.activities.")]
    assert len(cin) <= 3
    for k in cin:
        assert k.display == values[k.id].display
    assert not any(k.id.startswith("percentile:") for k in view.key_numbers)
    body = page(ui_client, "t1")
    for k in view.key_numbers:
        assert html.escape(k.display) in body


def test_badges_from_evidence(tmp_path: Path) -> None:
    path = make(tmp_path, params={"arm.gain_offset": 0.6})
    drop_checksums(path.parent / "evidence")
    findings_path = path.parent / "evidence" / "findings.json"
    data = json.loads(findings_path.read_text(encoding="utf-8"))
    target = next(f for f in data if f["id"].startswith("gene:"))
    target["borderline"] = True
    findings_path.write_text(json.dumps(data), encoding="utf-8")
    view = analysis_view(analysis_by_name(settings(tmp_path), "t1"))
    assert any("custom settings" in b for k in view.key_numbers for b in k.badges)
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


def test_not_validated_badge_on_the_right_values(tmp_path: Path) -> None:
    make(tmp_path, params={"arm.gain_offset": 0.6})
    view = analysis_view(analysis_by_name(settings(tmp_path), "t1"))
    flagged = {k.id for k in view.key_numbers if any("custom settings" in b for b in k.badges)}
    assert "aneuploidy.score" in flagged
    assert flagged != {k.id for k in view.key_numbers}


def test_borderline_wgd_key_number(tmp_path: Path) -> None:
    path = make(tmp_path)
    drop_checksums(path.parent / "evidence")
    findings_path = path.parent / "evidence" / "findings.json"
    data = json.loads(findings_path.read_text(encoding="utf-8"))
    next(f for f in data if f["id"] == "wgd")["borderline"] = True
    findings_path.write_text(json.dumps(data), encoding="utf-8")
    view = analysis_view(analysis_by_name(settings(tmp_path), "t1"))
    wgd = next(k for k in view.key_numbers if k.id == "wgd.wgd")
    assert "borderline" in wgd.badges


def test_reference_line_shows_caveat_text() -> None:
    from onca.formatting import reference_line
    from onca.results import ReferenceComparison

    fields = {
        "feature": "fga",
        "value": 0.25,
        "cohort": "c",
        "cohort_version": "1",
        "cancer_type": "BRCA",
        "percentile": 72.0,
        "cohort_size": 50,
        "small_cohort": False,
        "validated": False,
        "source_result_id": "x",
    }
    plain = ReferenceComparison(**fields)
    assert (
        reference_line(plain, " (note)")
        == "fga = 0.25: 72nd percentile of BRCA (n=50) (not validated)"
    )
    caveated = ReferenceComparison(**fields, caveat="small cohort")
    assert reference_line(caveated, " (caveat: small cohort)").endswith("(caveat: small cohort)")


def test_run_notes_match_cli_lines(
    ui_client: TestClient, tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    from onca.cli import _report

    path = make(tmp_path, params={"arm.gain_offset": 0.6})
    view = analysis_view(analysis_by_name(settings(tmp_path), "t1"))
    assert view.notes[0] == (
        "Note: custom parameters in use: arm.gain_offset = 0.6. "
        "No check covers results made with them."
    )
    _report(read_results(path), show_capability=False)
    cli = capsys.readouterr().out.splitlines()
    # Every note after the custom-parameter one is a line `onca analyse` prints.
    for line in view.notes[1:]:
        assert line in cli
    body = page(ui_client, "t1")
    assert 'id="run-notes"' in body
    for line in view.notes:
        assert html.escape(line) in body


def test_standard_run_has_no_custom_params_note(tmp_path: Path) -> None:
    make(tmp_path)
    view = analysis_view(analysis_by_name(settings(tmp_path), "t1"))
    assert not any("custom parameters" in n for n in view.notes)


def test_failed_known_biology_badge(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from tests.compare.helpers import base_specs
    from tests.helpers import check_outcome, patch_known_biology

    patch_known_biology(
        monkeypatch,
        {
            "gene_cn": [
                check_outcome(
                    statement="CDKN2A deep deletion frequency in GBM",
                    gene="CDKN2A",
                    cancer_type="GBM",
                    status="failed",
                )
            ],
            "ploidy": [check_outcome(output="ploidy", statement="ploidy check")],
            "aneuploidy": [
                check_outcome(output="aneuploidy", statement="aneuploidy fails", status="failed")
            ],
        },
    )
    analysed(tmp_path / "analyses", "t1", specs=base_specs())
    view = analysis_view(analysis_by_name(settings(tmp_path), "t1"))
    rows = {r.id: r for r in view.findings}
    assert "failed known-biology check" in rows["gene:CDKN2A"].badges
    assert known_biology_badges(rows["gene:CCND1"]) == []
    assert known_biology_badges(rows["ploidy"]) == []  # only passed outcomes: no badge
    numbers = {k.id: k for k in view.key_numbers}
    assert "failed known-biology check" in numbers["aneuploidy.score"].badges
    assert "failed known-biology check" not in numbers["ploidy.ploidy"].badges
    assert '<span class="badge">failed known-biology check</span>' in page(ui_client, "t1")


def test_feature_failure_badges_only_that_key_number(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from tests.helpers import check_outcome, patch_known_biology

    patch_known_biology(
        monkeypatch,
        {
            "ploidy.fraction_genome_altered": [
                check_outcome(
                    output="ploidy.fraction_genome_altered", statement="FGA", status="failed"
                )
            ]
        },
    )
    make(tmp_path)
    view = analysis_view(analysis_by_name(settings(tmp_path), "t1"))
    numbers = {k.id: k for k in view.key_numbers}
    assert "failed known-biology check" in numbers["ploidy.fraction_genome_altered"].badges
    assert "failed known-biology check" not in numbers["ploidy.ploidy"].badges


def test_failure_recorded_after_the_analysis_was_saved_is_badged_and_saved_one_stays(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Saved findings show the union of the failures saved with them and the current ones."""
    from tests.compare.helpers import base_specs
    from tests.helpers import check_outcome, patch_known_biology

    analysed(tmp_path / "analyses", "t1", specs=base_specs())  # saved with no failures
    patch_known_biology(
        monkeypatch,
        {
            "gene_cn": [
                check_outcome(
                    statement="CDKN2A deep deletion frequency in GBM",
                    gene="CDKN2A",
                    cancer_type="GBM",
                    status="failed",
                )
            ]
        },
    )
    rows = {r.id: r for r in analysis_view(analysis_by_name(settings(tmp_path), "t1")).findings}
    assert "failed known-biology check" in rows["gene:CDKN2A"].badges
    assert known_biology_badges(rows["gene:CCND1"]) == []
    # Saved with a failure, since passed: the saved failure is still shown.
    patch_known_biology(
        monkeypatch,
        {
            "gene_cn": [
                check_outcome(
                    statement="CDKN2A deep deletion frequency in GBM",
                    gene="CDKN2A",
                    cancer_type="GBM",
                    status="failed",
                )
            ]
        },
    )
    analysed(tmp_path / "analyses", "t2", specs=base_specs())
    patch_known_biology(monkeypatch, {})
    rows = {r.id: r for r in analysis_view(analysis_by_name(settings(tmp_path), "t2")).findings}
    assert "failed known-biology check" in rows["gene:CDKN2A"].badges
