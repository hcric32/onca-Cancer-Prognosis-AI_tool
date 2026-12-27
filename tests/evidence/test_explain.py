import json
from pathlib import Path

from typer.testing import CliRunner

from onca.cli import app
from onca.evidence.explain import resolve_finding_id
from tests.evidence.test_cli_build import _segments

runner = CliRunner()


def _analysed(tmp_path: Path) -> Path:
    runner.invoke(
        app,
        [
            "analyse",
            str(_segments(tmp_path)),
            "--build",
            "hg38",
            "--cancer-type",
            "BRCA",
            "--out",
            str(tmp_path / "o"),
        ],
    )
    return tmp_path / "o" / "results.json"


def test_resolve_ids() -> None:
    assert resolve_finding_id(["arm", "17p"]) == "arm:17p"
    assert resolve_finding_id(["gene", "ccnd1"]) == "gene:CCND1"
    assert resolve_finding_id(["cin", "3"]) == "cin:CX3"
    assert resolve_finding_id(["CX3"]) == "cin:CX3"
    assert resolve_finding_id(["wgd"]) == "wgd"
    assert resolve_finding_id(["region", "amplification-7-1"]) == "region:amplification-7-1"


def test_explain_wgd_shows_rule_margin_sensitivity_source(tmp_path: Path) -> None:
    out = runner.invoke(app, ["explain", str(_analysed(tmp_path)), "wgd"])
    assert out.exit_code == 0, out.output
    for fragment in (
        "Whole-genome doubling",
        "Rule:",
        "Margin:",
        "Sensitivity:",
        "Evidence:",
        "segments.csv",
        "Source:",
        "Bielski",
    ):
        assert fragment in out.output


def test_explain_arm_and_gene(tmp_path: Path) -> None:
    rp = _analysed(tmp_path)
    assert "Arm 1p" in runner.invoke(app, ["explain", str(rp), "arm", "1p"]).output
    assert "CCND1" in runner.invoke(app, ["explain", str(rp), "gene", "ccnd1"]).output


def test_list_and_json(tmp_path: Path) -> None:
    rp = _analysed(tmp_path)
    listed = runner.invoke(app, ["explain", str(rp), "--list"]).output
    assert "wgd" in listed and "arm:17p" in listed
    js = runner.invoke(app, ["explain", str(rp), "wgd", "--json"]).output
    assert json.loads(js)["id"] == "wgd"


def test_unknown_finding_suggests_list(tmp_path: Path) -> None:
    out = runner.invoke(app, ["explain", str(_analysed(tmp_path)), "gene", "NOTAGENE"])
    assert out.exit_code == 1 and "--list" in out.output and "Traceback" not in out.output


def test_mismatched_evidence_shows_nothing(tmp_path: Path) -> None:
    rp = _analysed(tmp_path)
    rp.write_text(rp.read_text(encoding="utf-8") + " ", encoding="utf-8")
    out = runner.invoke(app, ["explain", str(rp), "wgd"])
    assert out.exit_code == 1 and "different analysis" in out.output
    assert "Rule:" not in out.output


def test_missing_evidence_says_how_to_build(tmp_path: Path) -> None:
    rp = _analysed(tmp_path)
    import shutil

    shutil.rmtree(rp.parent / "evidence")
    out = runner.invoke(app, ["explain", str(rp), "wgd"])
    assert out.exit_code == 1 and "onca evidence build" in out.output
    assert "Traceback" not in out.output


def _out(tmp_path: Path, *words: str) -> str:
    return runner.invoke(app, ["explain", str(_analysed(tmp_path)), *words]).output


def test_measured_names_precision_once(tmp_path: Path) -> None:
    out = _out(tmp_path, "wgd")
    assert "shown as whole percent: a share of the genome" in out
    assert "whole percent: whole percent" not in out
    assert "(full value 0.5;" in out


def test_title_not_repeated_in_heading_or_list(tmp_path: Path) -> None:
    rp = _analysed(tmp_path)
    head = runner.invoke(app, ["explain", str(rp), "arm", "22q"]).output.splitlines()[0]
    assert head.startswith("Arm 22q: neutral  (") and "neutral: neutral" not in head
    listed = runner.invoke(app, ["explain", str(rp), "--list"]).output
    assert "neutral: neutral" not in listed and "not called: not_called" not in listed
    assert "Whole-genome doubling: 50%" in listed


def test_categorical_arm_shows_arm_fractions(tmp_path: Path) -> None:
    out = _out(tmp_path, "arm", "17p")
    assert "Measured: 88% of the arm gained, 0% lost, 100% covered" in out
    assert "category: category" not in out


def test_deciding_value_for_amplified_gene(tmp_path: Path) -> None:
    from onca.evidence.bundle import read_bundle

    rp = _analysed(tmp_path)
    bundle = read_bundle(rp.parent / "evidence", rp)
    from onca.evidence.explain import format_finding

    gene = next(f for f in bundle.findings if f.id == "gene:NADK")
    row = next(r for r in bundle.tables["genes"] if r["symbol"] == "NADK")
    amp = gene.model_copy(update={"call": "amplification"})
    row["min_cn"] = "8.0"
    text = format_finding(amp, bundle)
    assert (
        "Deciding value: lowest overlapping copy number 8.00 (amplification uses the lowest)"
        in text
    )
    assert "Deciding value" not in format_finding(gene, bundle)


def test_no_full_value_none(tmp_path: Path) -> None:
    out = _out(tmp_path, "gene", "ccnd1")
    assert "None" not in out
    assert "Measured: not measured: no input segment overlaps the gene" in out


def test_borderline_wording(tmp_path: Path) -> None:
    out = _out(tmp_path, "wgd")
    assert "(borderline; borderline means within 5.0 points of the cutoff)" in out
    assert "borderline: yes" not in out


def test_format_compact_lines() -> None:
    from onca.evidence.build import run_analysis_with_evidence
    from onca.evidence.explain import format_compact
    from onca.tools.registry import default_tools
    from tests.helpers import busy_profile
    from tests.test_cin_signatures import FakeBackend

    _, bundle = run_analysis_with_evidence(busy_profile(), default_tools(FakeBackend()))
    by_id = {f.id: f for f in bundle.findings}
    assert format_compact(by_id["arm:18p"], bundle) == (
        "Arm 18p: loss — 87% of the arm lost (cutoff 80%, margin +7.0 points); changes under "
        "sensitivity at: ploidy -0.20 (2.4667) (baseline becomes 2 copies at ploidy 2.47) "
        "(evidence/arms.csv)"
    )
    assert format_compact(by_id["wgd"], bundle).startswith(
        "Whole-genome doubling: no — 50% of the autosomal genome doubled (cutoff 50%, "
    )
    assert format_compact(by_id["cin:CX1"], bundle).startswith(
        "CIN signature 1 (CX1) — activity 0.50 (not validated); sensitivity not checked: "
    )
    skipped = by_id["wgd"].model_copy(update={"status": "skipped", "reason": "No alleles."})
    assert format_compact(skipped, bundle) == ("Whole-genome doubling: skipped — No alleles.")


def test_margin_that_rounds_to_zero_shows_as_zero() -> None:
    from onca.evidence.explain import _margin_text

    assert _margin_text(-9.7e-9, "fraction of autosomal genome", signed=True) == "+0.0 points"
    assert _margin_text(-0.0004, None, signed=True) == "+0.0 points"
    assert _margin_text(-0.001, "copies", signed=True) == "+0.00 copies"
    assert _margin_text(-0.002, None, signed=True) == "-0.2 points"
    assert _margin_text(-0.0, "copies", signed=False) == "0.00 copies"


def test_compact_and_full_wgd_lines_never_show_minus_zero() -> None:
    from onca.evidence.build import run_analysis_with_evidence
    from onca.evidence.explain import format_compact, format_finding
    from onca.tools.registry import default_tools
    from tests.helpers import busy_profile
    from tests.test_cin_signatures import FakeBackend

    _, bundle = run_analysis_with_evidence(busy_profile(), default_tools(FakeBackend()))
    wgd = next(f for f in bundle.findings if f.id == "wgd")
    assert wgd.margin is not None and -1e-6 < wgd.margin < 0  # rounds to zero, negative
    assert "margin +0.0 points, borderline)" in format_compact(wgd, bundle)
    assert "Margin: +0.0 points" in format_finding(wgd, bundle)
    assert "-0.0" not in format_compact(wgd, bundle) + format_finding(wgd, bundle)


def test_compact_sensitivity_names_parameters_for_a_biologist() -> None:
    from onca.evidence.build import run_analysis_with_evidence
    from onca.evidence.explain import PARAM_NAMES, format_compact, readable_point
    from onca.params import PARAMS
    from onca.tools.registry import default_tools
    from tests.helpers import busy_profile
    from tests.test_cin_signatures import FakeBackend

    assert set(PARAM_NAMES) == set(PARAMS)
    assert readable_point("wgd.fraction 45%") == "WGD genome-fraction cutoff 45%"
    assert readable_point("ploidy 2.39") == "ploidy 2.39"
    _, bundle = run_analysis_with_evidence(busy_profile(), default_tools(FakeBackend()))
    wgd = next(f for f in bundle.findings if f.id == "wgd")
    line = format_compact(wgd, bundle)
    assert "changes under sensitivity at: WGD genome-fraction cutoff 45%" in line
    assert "wgd.fraction" not in line


def test_compact_refusal_line_has_no_validation_label() -> None:
    from onca.evidence.build import run_analysis_with_evidence
    from onca.evidence.explain import format_compact
    from onca.tools.registry import default_tools
    from tests.helpers import busy_profile
    from tests.test_cin_signatures import FakeBackend

    _, bundle = run_analysis_with_evidence(busy_profile(), default_tools(FakeBackend()))
    withheld = next(f for f in bundle.findings if f.id == "cin:CX7")
    assert withheld.status == "withheld" and not withheld.validation.validated
    line = format_compact(withheld, bundle)
    assert line.startswith("CIN signature 7 (CX7): withheld — ")
    assert "not validated" not in line
    region = withheld.model_copy(update={"id": "region:x", "status": "failed", "reason": "Broke."})
    assert format_compact(region, bundle) == ("CIN signature 7 (CX7): failed — Broke.")


# --- Final fix wave: non-ok findings point at no file; plain filter wording; baseline and
# not-applicable notes ------------------------------------------------------------------


def _busy_bundle():  # type: ignore[no-untyped-def]
    from onca.evidence.build import run_analysis_with_evidence
    from onca.tools.registry import default_tools
    from tests.helpers import busy_profile
    from tests.test_cin_signatures import FakeBackend

    return run_analysis_with_evidence(busy_profile(), default_tools(FakeBackend()))[1]


def test_non_ok_findings_show_no_evidence_file() -> None:
    from onca.evidence.explain import format_compact, format_finding
    from onca.evidence.model import Pointer

    bundle = _busy_bundle()
    cin = next(f for f in bundle.findings if f.id.startswith("cin:"))
    for status in ("skipped", "failed", "withheld"):
        f = cin.model_copy(
            update={
                "status": status,
                "reason": "Not run.",
                "evidence": [Pointer(table="segments", key_column="segment_id", filter="x")],
            }
        )
        assert "evidence/" not in format_compact(f, bundle)
        assert "Evidence:" not in format_finding(f, bundle)


def test_filter_pointers_read_as_plain_words() -> None:
    from onca.evidence.explain import format_finding

    bundle = _busy_bundle()
    by_id = {f.id: f for f in bundle.findings}
    assert "Evidence: segments.csv (all segments)" in format_finding(by_id["cin:CX1"], bundle)
    assert "Evidence: segments.csv (autosomal segments)" in format_finding(by_id["ploidy"], bundle)
    for f in bundle.findings:
        evidence = [ln for ln in format_finding(f, bundle).splitlines() if ln.startswith("Ev")]
        assert not any(" where " in ln for ln in evidence), f.id


def test_explain_states_the_baseline_note_and_what_does_not_apply() -> None:
    from onca.evidence.explain import format_finding

    bundle = _busy_bundle()
    by_id = {f.id: f for f in bundle.findings}
    arm = format_finding(by_id["arm:18p"], bundle)
    assert "baseline becomes 2 copies at ploidy 2.47" in arm
    assert "does not depend on arm neutral-fraction cutoff" in arm
    wgd = format_finding(by_id["wgd"], bundle)
    assert "holds across 2 checks" in wgd or "changes at: WGD" in wgd or "changes at: wgd" in wgd
    assert "does not depend on ploidy" in wgd


def test_a_finding_without_a_result_carries_no_validation_status() -> None:
    from onca.evidence.explain import format_finding

    bundle = _busy_bundle()
    wgd = next(f for f in bundle.findings if f.id == "wgd")
    f = wgd.model_copy(update={"status": "skipped", "reason": "No alleles.", "display": ""})
    text = format_finding(f, bundle)
    assert text.splitlines()[:2] == ["Whole-genome doubling", "Status: skipped — No alleles."]
    assert (
        "(calculated correctly: yes; independent evidence: disagrees (ABSOLUTE)"
        in format_finding(wgd, bundle).splitlines()[0]
    )
