"""The QC verdict shows in the report, CLI output, explain text and figure notes."""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from typer.testing import CliRunner

from onca import cli
from onca.agent.grounding import RULESET_VERSION
from onca.agent.report import Report, deterministic_caveats, render_markdown
from onca.evidence.build import run_analysis_with_evidence
from onca.evidence.bundle import write_bundle
from onca.evidence.explain import format_finding
from onca.figures import data as D
from onca.figures import render
from onca.figures.options import resolve_options
from onca.qc import (
    NOT_RUN,
    QUALITY_NOT_RUN_TEXT,
    assess_quality,
    check_table_markdown,
    not_run_line,
    purity_note_lines,
    shown_level,
    verdict_line,
    verdict_line_with_limits,
)
from onca.results import AnalysisResults, write_results
from onca.tools.registry import default_tools
from tests.helpers import any_bundle, busy_profile
from tests.test_cin_signatures import FakeBackend
from tests.test_qc import many_hds, noisy_cut, total_only_profile, x_only_profile

OLD_RESULTS = Path(__file__).parent / "data" / "results_pre_qc.json"
DRAFT = "draft thresholds, awaiting approval"
UNRELIABLE = "not reliable for instability or evolution conclusions"
runner = CliRunner()


def _report() -> Report:
    return Report(
        claims=[],
        removed=[],
        caveats=[],
        methods="Methods text.",
        model="fake",
        audit_ids=[],
        ruleset_version=RULESET_VERSION,
        generated_at="2026-01-01T00:00:00+00:00",
        evidence_sha256="0" * 64,
    )


def _failing():
    return run_analysis_with_evidence(many_hds(3 * noisy_cut()), default_tools(), sensitivity=False)


def _old() -> AnalysisResults:
    return AnalysisResults.model_validate(json.loads(OLD_RESULTS.read_text(encoding="utf-8")))


def test_verdict_line_for_failing_and_missing():
    results, _ = _failing()
    line = verdict_line(results.qc)
    assert line.startswith("Input quality: fails")
    assert "noisy profile" in line and "homozygous deletions" in line
    assert UNRELIABLE in line and DRAFT not in line
    assert results.qc is not None
    unapproved = results.qc.model_copy(update={"thresholds_approved": False})
    assert DRAFT in verdict_line(unapproved)
    assert verdict_line(None) == "Input quality: quality checks not run"


def test_table_and_not_run_line():
    results, _ = _failing()
    rows = check_table_markdown(results.qc)
    assert len(rows) == 2 + len(results.qc.checks)  # header + rule + one per check
    assert all(c.title in "\n".join(rows) for c in results.qc.checks)
    line = not_run_line()
    for name in NOT_RUN:
        assert name in line
    assert "array noise (MAPD), logR/BAF disagreement" in line


def test_report_has_input_quality_section_after_summary():
    results, _ = _failing()
    md = render_markdown(_report(), results, any_bundle())
    headings = [line for line in md.splitlines() if line.startswith("## ")]
    assert headings[0] == "## Summary" and "## Input quality" in headings
    section = md.split("## Input quality\n")[1].split("\n## ")[0]
    assert verdict_line(results.qc) in section
    assert check_table_markdown(results.qc)[0] in section
    assert not_run_line() in section
    assert UNRELIABLE in md


def test_report_caveats_carry_verdict_and_check_sentences():
    results, _ = _failing()
    caveats = deterministic_caveats(results)
    assert verdict_line(results.qc) in caveats
    noisy = next(c for c in results.qc.checks if c.id == "noisy_profile")
    assert noisy.sentence in caveats


def test_report_for_pre_qc_results():
    md = render_markdown(_report(), _old(), any_bundle())
    assert "## Input quality" in md and QUALITY_NOT_RUN_TEXT in md


def test_explain_shows_each_warning():
    _, bundle = _failing()
    f = next(f for f in bundle.findings if f.tool == "wgii")
    text = format_finding(f, bundle)
    for w in f.qc_warnings:
        assert w in text
    _, clean_bundle = run_analysis_with_evidence(
        busy_profile().model_copy(update={"purity": 0.7}), default_tools(), sensitivity=False
    )
    clean = next(f for f in clean_bundle.findings if not f.qc_warnings)
    assert "Input quality" not in format_finding(clean, clean_bundle)


def test_cli_prints_verdict_line(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path / "data"))
    seg = tmp_path / "t.tsv"
    seg.write_text("chromosome\tstart\tend\ttotal_cn\n1\t1\t248956422\t2\n2\t1\t242193529\t3\n")
    out = tmp_path / "out"
    res = runner.invoke(
        cli.app,
        ["analyse", str(seg), "--build", "hg38", "--cancer-type", "BRCA", "--out", str(out)],
    )
    assert res.exit_code == 0, res.output
    assert "Input quality:" in res.output
    assert DRAFT not in res.output
    assert not_run_line() in res.output


def _render_notes(tmp_path: Path, results: AnalysisResults, bundle) -> str:
    out = tmp_path / "o"
    out.mkdir()
    write_results(results, out / "results.json")
    write_bundle(bundle, out, out / "results.json")
    inp = D.load_figure_input(out / "results.json")
    opts = resolve_options({}, {})
    rep = render.write_figures(D.figure_tables(inp, opts), opts, out / "results.json", ())
    return (rep.folder / "notes.txt").read_text(encoding="utf-8")


def test_figure_notes_include_verdict(tmp_path: Path):
    results, bundle = _failing()
    notes = _render_notes(tmp_path, results, bundle)
    assert verdict_line(results.qc) in notes


def test_figure_notes_pre_qc(tmp_path: Path):
    results, bundle = run_analysis_with_evidence(
        busy_profile(), default_tools(FakeBackend()), sensitivity=False
    )
    results = results.model_copy(update={"qc": None})
    notes = _render_notes(tmp_path, results, bundle)
    assert "Input quality: " + QUALITY_NOT_RUN_TEXT in notes


def _passing_low_purity_note() -> AnalysisResults:
    """Purity 30%: the low-purity check passes but the deep-deletion note is set."""
    results, _ = run_analysis_with_evidence(
        busy_profile().model_copy(update={"purity": 0.3}), default_tools(), sensitivity=False
    )
    assert results.qc is not None and results.qc.deep_deletion_purity_note
    assert next(c for c in results.qc.checks if c.id == "low_purity").status == "passed"
    return results


def test_verdict_with_limits_always_ends_with_not_run_line():
    results, _ = _failing()
    assert verdict_line_with_limits(results.qc).endswith(not_run_line())
    assert verdict_line_with_limits(results.qc).startswith(verdict_line(results.qc))
    assert verdict_line_with_limits(None) == verdict_line(None)


def test_purity_note_shown_in_cli_and_report_caveats(capsys: pytest.CaptureFixture[str]):
    results = _passing_low_purity_note()
    note = purity_note_lines(results.qc)
    assert note and note[0].startswith("Deep deletions may be missed")
    cli._report(results, False)
    assert note[0] in capsys.readouterr().out
    assert note[0] in deterministic_caveats(results)


def test_purity_note_not_repeated_when_low_purity_warns():
    results, _ = run_analysis_with_evidence(
        busy_profile().model_copy(update={"purity": 0.1}), default_tools(), sensitivity=False
    )
    assert purity_note_lines(results.qc) == []  # the warning sentence already carries it


# REF-3: a pass never hides the checks that did not run (QC spec section 4.1)
def test_verdict_line_names_the_checks_that_did_not_run():
    clean = total_only_profile()  # no alleles, no purity
    line = verdict_line(assess_quality(clean, None))
    assert line == (
        "Input quality: passes. Not checked: genome-doubling ambiguity (input has no "
        "allele-specific copy number); low tumour purity (purity not supplied)."
    )
    known = busy_profile().model_copy(update={"purity": 0.7})
    assert "Not checked" not in verdict_line(assess_quality(known, False))


def test_verdict_line_when_no_check_ran():
    verdict = assess_quality(x_only_profile().model_copy(update={"purity": None}), None)
    line = verdict_line(verdict)
    assert "passes" not in line
    assert line == (
        "Input quality: not checked. Not checked: impossible copy-number fit (no autosomal "
        "segments); noisy profile (no autosomal segments); genome-doubling ambiguity (no "
        "autosomal segments); low tumour purity (purity not supplied); near-normal profile (no "
        "autosomal segments)."
    )
    assert shown_level(verdict) is None
    assert shown_level(assess_quality(total_only_profile(), None)) == "passes"
