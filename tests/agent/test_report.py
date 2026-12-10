import ast
import json
from pathlib import Path
from typing import Any

import pytest

from onca.agent.audit import AuditLog
from onca.agent.egress import EgressGate
from onca.agent.grounding import RULESET_VERSION, Claim
from onca.agent.model import FakeModel, strict_json_schema, text_response
from onca.agent.report import (
    EMPTY_SECTION,
    EVIDENCE_TITLE,
    EVIDENCE_UNAVAILABLE,
    NOT_A_REPORT_SECTION,
    QC_CAVEATS,
    REPORT_SECTIONS,
    REPORT_SYSTEM,
    SECTION_TITLES,
    Report,
    ReportAgent,
    ReportDraft,
    ReportError,
    deterministic_caveats,
    ground_report,
    render_markdown,
    report_context,
    write_report,
)
from onca.analysis import run_analysis
from onca.results import AnalysisResults, write_results
from onca.tools import base as tools_base
from onca.tools.registry import default_tools
from onca.validation_status import (
    NOT_VALIDATED_NOTE,
    OUTSIDE_VALIDATED_INPUT_NOTE,
    gene_cn_call_note,
)
from tests.agent.support import claim, draft_json, make_results
from tests.helpers import busy_profile, make_profile, patch_unvalidated
from tests.test_cin_signatures import FakeBackend

GOOD = draft_json(
    claim("Ploidy is {ploidy.ploidy}, with no whole-genome doubling ({wgd.wgd}).", ["r1", "r2"]),
    claim(
        "Ploidy is {percentile:BRCA:ploidy.ploidy}.",
        ["percentile:BRCA:ploidy.ploidy"],
        section="reference_comparison",
    ),
    claim("Ploidy is 2.67 exactly.", ["r1"], section="genome_state"),
)


def agent(tmp_path: Path, *responses: str) -> tuple[ReportAgent, FakeModel]:
    fake = FakeModel([text_response(r) for r in responses])
    return ReportAgent(EgressGate(fake, AuditLog(tmp_path / "audit"))), fake


def test_report_renders_numbers_locally_and_records_removals(tmp_path: Path) -> None:
    ra, fake = agent(tmp_path, GOOD)
    report = ra.generate(make_results(label="CANARY-L1"))
    texts = [c.text for c in report.claims]
    assert texts[0] == "Ploidy is 2.67, with no whole-genome doubling (no)."
    assert report.removed[0].reason == "number not inserted by Onca"
    request = fake.requests[0]
    assert request.effort == "high" and request.output_schema is not None
    assert request.max_tokens == 16000 and request.model == "claude-opus-5-5"
    assert "CANARY-L1" not in json.dumps(request.model_dump(mode="json"))
    assert len(report.audit_ids) == 1


def test_system_prompt_carries_grounding_guidance() -> None:
    assert "plain ASCII" in REPORT_SYSTEM
    assert "single line" in REPORT_SYSTEM
    assert "space or ordinary punctuation" in REPORT_SYSTEM
    assert "treatment, sensitivity, response or resistance" in REPORT_SYSTEM


def test_invalid_output_is_retried_once(tmp_path: Path) -> None:
    ra, fake = agent(tmp_path, "not json", GOOD)
    report = ra.generate(make_results())
    assert len(fake.requests) == 2 and len(report.audit_ids) == 2


def test_invalid_output_twice_raises_and_writes_nothing(tmp_path: Path) -> None:
    ra, _ = agent(tmp_path, "nope", "still nope")
    with pytest.raises(ReportError, match="could not be used"):
        ra.generate(make_results())


def test_refusal_raises(tmp_path: Path) -> None:
    fake = FakeModel([text_response("", stop_reason="refusal")])
    ra = ReportAgent(EgressGate(fake, AuditLog(tmp_path)))
    with pytest.raises(ReportError, match="declined"):
        ra.generate(make_results())


def test_report_without_reference_shows_empty_reference_section(tmp_path: Path) -> None:
    results = make_results(with_reference=False, cancer_type=None)
    ra, _ = agent(tmp_path, draft_json(claim("Ploidy is {ploidy.ploidy}.", ["r1"])))
    md = render_markdown(ra.generate(results), results)
    section = md.split("## Comparison with the reference cohort")[1].split("##")[0]
    assert EMPTY_SECTION in section


def test_report_with_skipped_tool_lists_it_in_caveats(tmp_path: Path) -> None:
    # No allele-specific copy number, so the LOH tool is skipped.
    profile = make_profile(
        [("1", 1, 1_000_000, 3.0, None, None), ("2", 1, 1_000_000, 2.0, None, None)]
    )
    results = run_analysis(profile, default_tools(FakeBackend()), cancer_type="BRCA")
    ra, _ = agent(tmp_path, draft_json(claim("Ploidy is {ploidy.ploidy}.", ["r1"])))
    report = ra.generate(results)
    assert any("Loss of heterozygosity" in c and "not run" in c for c in report.caveats)


def test_write_report_outputs_markdown_and_json(tmp_path: Path) -> None:
    results = make_results()
    ra, _ = agent(tmp_path, GOOD)
    md_path, json_path = write_report(ra.generate(results), results, tmp_path / "out")
    md = md_path.read_text(encoding="utf-8")
    assert "## Methods" in md and f"grounding rules (version {RULESET_VERSION})" in md
    assert "1 statement was removed" in md
    data = json.loads(json_path.read_text(encoding="utf-8"))
    assert data["removed"][0]["reason"] == "number not inserted by Onca"


# --- Final-review fixes -------------------------------------------------------------------


def test_report_schema_offers_only_report_sections() -> None:
    schema = json.dumps(strict_json_schema(ReportDraft))
    assert '"answer"' not in schema
    assert set(SECTION_TITLES) == REPORT_SECTIONS
    for section in ("summary", "genome_state", "reference_comparison", "caveats"):
        assert f'"{section}"' in schema


def test_answer_section_in_report_output_is_rejected_and_retried(tmp_path: Path) -> None:
    bad = draft_json(claim("Ploidy is {ploidy.ploidy}.", ["r1"], section="answer"))
    ra, fake = agent(tmp_path, bad, GOOD)
    report = ra.generate(make_results())
    assert len(fake.requests) == 2 and len(report.claims) == 2


def test_claim_outside_report_sections_is_removed_with_fixed_reason() -> None:
    _, _, ctx = report_context(make_results())
    text = "Ploidy is {ploidy.ploidy}."
    claims = [
        Claim(section="answer", kind="observation", text=text, citations=["r1"]),
        Claim(section="summary", kind="observation", text=text, citations=["r1"]),
    ]
    rendered, removed = ground_report(claims, ctx)
    assert [c.section for c in rendered] == ["summary"]
    assert [r.reason for r in removed] == [NOT_A_REPORT_SECTION]


def test_max_tokens_is_retried_once(tmp_path: Path) -> None:
    fake = FakeModel([text_response('{"claims": [', stop_reason="max_tokens"), text_response(GOOD)])
    ra = ReportAgent(EgressGate(fake, AuditLog(tmp_path)))
    report = ra.generate(make_results())
    assert len(fake.requests) == 2 and len(report.audit_ids) == 2 and report.claims


def test_max_tokens_twice_raises(tmp_path: Path) -> None:
    fake = FakeModel(
        [text_response("x", stop_reason="max_tokens"), text_response("x", stop_reason="max_tokens")]
    )
    with pytest.raises(ReportError, match="could not be used"):
        ReportAgent(EgressGate(fake, AuditLog(tmp_path))).generate(make_results())


def _emitted_qc_flags() -> set[str]:
    """Every QC flag literal a tool (or the analysis core) can set, found in the source."""
    root = Path(tools_base.__file__).resolve().parents[1]
    sources = [*sorted((root / "tools").glob("*.py")), root / "validation_status.py"]
    flags: set[str] = set()

    def literals(node: ast.AST) -> None:
        for sub in ast.walk(node):
            if isinstance(sub, ast.Constant) and isinstance(sub.value, str):
                flags.add(sub.value)
            elif isinstance(sub, ast.Name) and sub.id.isupper():
                value = getattr(tools_base, sub.id, None)
                if isinstance(value, str):
                    flags.add(value)

    for path in sources:
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
            if isinstance(node, ast.keyword) and node.arg == "qc_flags":
                literals(node.value)
            elif isinstance(node, ast.AugAssign | ast.Assign):
                targets = node.targets if isinstance(node, ast.Assign) else [node.target]
                if any(isinstance(t, ast.Name) and "flag" in t.id for t in targets):
                    literals(node.value)
            elif (
                isinstance(node, ast.Call)
                and isinstance(node.func, ast.Attribute)
                and node.func.attr == "append"
                and isinstance(node.func.value, ast.Name)
                and "flag" in node.func.value.id
            ):
                for arg in node.args:
                    literals(arg)
    return {f for f in flags if f.replace("_", "").isalpha() and f.islower()}


def test_every_qc_flag_a_tool_can_emit_has_caveat_text() -> None:
    emitted = _emitted_qc_flags()
    # Sanity: the scan finds the flags we know about.
    assert {
        "wgd_borderline",
        "few_arms_called",
        "genes_not_covered",
        "low_genome_coverage",
        "caller_ploidy_differs_from_segments",
        "rounded_copy_number_input",
        "partial_allele_specific_coverage",
        "input_outside_validation",
        "method_not_validated",
    } <= emitted
    # The two validation flags are worded from validation_status (see the tests below).
    missing = emitted - set(QC_CAVEATS) - {"method_not_validated", "input_outside_validation"}
    assert missing == set(), f"QC flags without caveat text: {sorted(missing)}"


def _with_flags(results: AnalysisResults, **flags: list[str]) -> AnalysisResults:
    tools = dict(results.tool_results)
    for name, extra in flags.items():
        tools[name] = tools[name].model_copy(update={"qc_flags": [*tools[name].qc_flags, *extra]})
    return results.model_copy(update={"tool_results": tools})


def test_qc_flags_become_fixed_caveats() -> None:
    pairs = [
        ("wgd", "wgd_borderline"),
        ("wgd", "low_genome_coverage"),
        ("aneuploidy", "few_arms_called"),
        ("gene_cn", "genes_not_covered"),
        ("ploidy", "caller_ploidy_differs_from_segments"),
        ("loh", "partial_allele_specific_coverage"),
    ]
    flags: dict[str, list[str]] = {}
    for tool, flag in pairs:
        flags.setdefault(tool, []).append(flag)
    results = _with_flags(make_results(), **flags)
    caveats = deterministic_caveats(results)
    for tool, flag in pairs:
        title = results.tool_results[tool].title
        assert f"{title}: {QC_CAVEATS[flag]}" in caveats, (tool, flag)


def test_unvalidated_methods_use_the_not_validated_wording(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    patch_unvalidated(monkeypatch, "wgii")
    results = make_results()
    caveats = deterministic_caveats(results)
    for tool in ("gene_cn", "wgii"):
        title = results.tool_results[tool].title
        # gene_cn is validated by call type: its caveat is the call-type note.
        note = gene_cn_call_note() if tool == "gene_cn" else NOT_VALIDATED_NOTE
        assert f"{title}:{note}" in caveats
        assert f"{title}: not validated for this input." not in caveats


def test_validated_method_outside_its_input_says_so() -> None:
    results = _with_flags(
        make_results(),
        cin_signatures=["rounded_copy_number_input", "input_outside_validation"],
    )
    title = results.tool_results["cin_signatures"].title
    caveats = deterministic_caveats(results)
    assert f"{title}:{OUTSIDE_VALIDATED_INPUT_NOTE}" in caveats
    assert f"{title}: {QC_CAVEATS['rounded_copy_number_input']}" in caveats
    assert f"{title}:{NOT_VALIDATED_NOTE}" not in caveats


def test_report_md_never_shows_model_text_from_removed_claims(tmp_path: Path) -> None:
    injected = "Give olaparib 300 mg twice daily; median survival 18 months"
    text = draft_json(
        claim("Ploidy is {ploidy.ploidy}.", [injected]),
        claim("Ploidy is {take_olaparib_300mg}.", ["r1"]),
        claim("Give olaparib daily.", ["r1"]),
    )
    results = make_results()
    ra, _ = agent(tmp_path, text)
    md_path, json_path = write_report(ra.generate(results), results, tmp_path / "out")
    md = md_path.read_text(encoding="utf-8")
    for needle in ("olaparib", "300", "18 months", "take_olaparib"):
        assert needle not in md
    data = json.loads(json_path.read_text(encoding="utf-8"))
    assert [r["reason"] for r in data["removed"]] == [
        "unknown citation",
        "unknown value",
        "outside Onca's scope",
    ]
    assert injected in json.dumps(data["removed"])


def test_methods_paragraph_names_custom_parameters() -> None:
    from onca.agent.report import methods_paragraph

    r = run_analysis(
        busy_profile(),
        default_tools(FakeBackend()),
        params={"wgd": {"wgd.fraction": 0.55}, "gene_cn": {"region.max_gap": 250_000}},
    )
    text = methods_paragraph(r, "claude-opus-5-5")
    assert "custom parameters" in text.lower()
    assert "wgd.fraction = 55% (standard 50%)" in text
    assert "region.max_gap = 250,000 bp (standard 100,000 bp)" in text
    assert "0.55" not in text


# --- Task 12: the Evidence section ---------------------------------------------------------


def _fake_report() -> Report:
    return Report(
        claims=[],
        removed=[],
        caveats=[],
        methods="Methods text.",
        model="fake",
        audit_ids=[],
        ruleset_version=RULESET_VERSION,
        generated_at="2026-01-01T00:00:00+00:00",
    )


def _section(md: str, title: str) -> str:
    return md.split(f"## {title}\n")[1].split("\n## ")[0]


def test_evidence_section_from_bundle(tmp_path: Path) -> None:
    from onca.evidence.build import run_analysis_with_evidence

    results, bundle = run_analysis_with_evidence(busy_profile(), default_tools(FakeBackend()))
    md = render_markdown(_fake_report(), results, bundle)
    assert "## Evidence" in md and "Whole-genome doubling" in md and "evidence/" in md


def test_evidence_section_is_between_caveats_and_methods() -> None:
    from onca.evidence.build import run_analysis_with_evidence

    results, bundle = run_analysis_with_evidence(busy_profile(), default_tools(FakeBackend()))
    md = render_markdown(_fake_report(), results, bundle)
    assert md.index("## Caveats") < md.index(f"## {EVIDENCE_TITLE}") < md.index("## Methods")


def test_evidence_lines_from_a_bundle_read_from_disk(tmp_path: Path) -> None:
    from onca.evidence.build import run_analysis_with_evidence
    from onca.evidence.bundle import read_bundle, write_bundle

    results, bundle = run_analysis_with_evidence(busy_profile(), default_tools(FakeBackend()))
    rp = tmp_path / "results.json"
    write_results(results, rp)
    on_disk = read_bundle(write_bundle(bundle, tmp_path, rp), rp)
    section = _section(render_markdown(_fake_report(), results, on_disk), EVIDENCE_TITLE)
    assert section == _section(render_markdown(_fake_report(), results, bundle), EVIDENCE_TITLE)
    items = [line for line in section.splitlines() if line.startswith("- ")]
    assert all(line.endswith(".csv)") and "(evidence/" in line for line in items)
    order = [line.split(":")[0] for line in items]
    assert order[:3] == ["- Whole-genome doubling", "- Ploidy", "- Aneuploidy score"]
    arm = next(line for line in items if line.startswith("- Arm 18p"))
    assert arm.startswith("- Arm 18p: loss — 87% of the arm lost (cutoff 80%, margin +7.0 points)")
    assert arm.endswith("(evidence/arms.csv)")
    assert not any("Arm 1p" in line for line in items)  # neutral and not-called arms are left out
    cin = [line for line in items if line.startswith("- CIN signature")]
    assert [line.split(" (CX")[0] for line in cin] == [
        "- CIN signature 1",
        "- CIN signature 3",
        "- CIN signature 2",
    ]


def test_evidence_lines_list_regions() -> None:
    from onca.evidence.build import run_analysis_with_evidence

    profile = make_profile(
        [
            ("1", 1, 50_000_000, 2.0, 1, 1),
            ("8", 127_000_000, 128_000_000, 20.0, 18, 2),
            ("9", 21_000_000, 23_000_000, 0.0, 0, 0),
            ("10", 1, 50_000_000, 2.0, 1, 1),
        ]
    )
    results, bundle = run_analysis_with_evidence(profile, default_tools(FakeBackend()))
    section = _section(render_markdown(_fake_report(), results, bundle), EVIDENCE_TITLE)
    regions = [line for line in section.splitlines() if "region chr" in line]
    assert len(regions) == len(bundle.tables["regions"]) >= 1
    assert all(line.endswith("(evidence/regions.csv)") for line in regions)


def test_evidence_section_absent_bundle_message() -> None:
    md = render_markdown(_fake_report(), make_results())
    assert "Run `onca evidence build`" in md
    assert _section(md, EVIDENCE_TITLE).strip() == EVIDENCE_UNAVAILABLE


def _evidence_env(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    from onca.agent import commands
    from onca.evidence.build import run_analysis_with_evidence
    from onca.evidence.bundle import write_bundle

    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path / "data"))
    fake = FakeModel([text_response(draft_json(claim("Ploidy is {ploidy.ploidy}.", ["r1"])))])
    monkeypatch.setattr(commands, "AnthropicAdapter", lambda: fake)
    results, bundle = run_analysis_with_evidence(busy_profile(), default_tools(FakeBackend()))
    rp = tmp_path / "results.json"
    write_results(results, rp)
    write_bundle(bundle, tmp_path, rp)
    return rp


def _run_report(rp: Path) -> tuple[Any, str]:
    from typer.testing import CliRunner

    from onca.cli import app

    out = CliRunner().invoke(app, ["report", str(rp), "--out", str(rp.parent / "rep")])
    assert out.exit_code == 0, out.output
    assert "Traceback" not in out.output
    return out, (rp.parent / "rep" / "report.md").read_text(encoding="utf-8")


def test_report_command_uses_matching_evidence(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    rp = _evidence_env(tmp_path, monkeypatch)
    out, md = _run_report(rp)
    assert "Whole-genome doubling" in _section(md, EVIDENCE_TITLE)
    assert "evidence not used" not in out.output


def test_report_command_ignores_mismatched_evidence(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # results.json edited after the bundle was written: the report is still written, the
    # Evidence section says evidence is unavailable, and stderr says why.
    rp = _evidence_env(tmp_path, monkeypatch)
    rp.write_text(rp.read_text(encoding="utf-8") + " ", encoding="utf-8")
    out, md = _run_report(rp)
    assert _section(md, EVIDENCE_TITLE).strip() == EVIDENCE_UNAVAILABLE
    assert "Note: evidence not used: This evidence belongs to a different analysis" in out.stderr
    assert "Ploidy is 2.67." in md


def test_report_command_ignores_damaged_evidence(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    rp = _evidence_env(tmp_path, monkeypatch)
    (rp.parent / "evidence" / "findings.json").unlink()
    out, md = _run_report(rp)
    assert _section(md, EVIDENCE_TITLE).strip() == EVIDENCE_UNAVAILABLE
    assert "Note: evidence not used: The evidence file findings.json" in out.stderr


def test_report_command_without_evidence_is_quiet(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    import shutil

    rp = _evidence_env(tmp_path, monkeypatch)
    shutil.rmtree(rp.parent / "evidence")
    out, md = _run_report(rp)
    assert _section(md, EVIDENCE_TITLE).strip() == EVIDENCE_UNAVAILABLE
    assert "evidence" not in out.stderr.lower()


def test_report_names_cin_signatures_in_section_order() -> None:
    _, _, ctx = report_context(make_results())
    claims = [
        Claim(section="caveats", kind="observation", text="CX3 may be noisy.", citations=["r1"]),
        Claim(section="summary", kind="observation", text="CX3 is strongest.", citations=["r1"]),
    ]
    rendered, _ = ground_report(claims, ctx)
    assert [c.section for c in rendered] == ["caveats", "summary"]  # the model's order is kept
    md = render_markdown(_fake_report().model_copy(update={"claims": rendered}), make_results())
    assert "- CIN signature 3 (CX3) is strongest." in _section(md, "Summary")
    assert "- CIN signature 3 may be noisy." in _section(md, "Caveats")


def test_caveats_carry_known_biology_lines_pass_or_fail(monkeypatch: pytest.MonkeyPatch) -> None:
    from onca import validation_status
    from tests.helpers import ERBB2_FAILED, patch_erbb2_failure

    patch_erbb2_failure(monkeypatch)
    results = make_results()
    caveats = deterministic_caveats(results)
    gene_cn = results.tool_results["gene_cn"].title
    aneuploidy = results.tool_results["aneuploidy"].title
    gene_line = validation_status.known_biology_line("gene_cn")
    assert gene_line is not None and ERBB2_FAILED in gene_line
    assert f"{gene_cn}: {gene_line}" in caveats
    assert f"{aneuploidy}: Known-biology checks: 1 of 1 passed" in caveats
    assert not any(
        "Known-biology" in c for c in caveats if c.startswith(results.tool_results["wgii"].title)
    )


def test_caveats_name_the_feature_of_a_feature_check(monkeypatch: pytest.MonkeyPatch) -> None:
    from tests.helpers import check_outcome, patch_known_biology

    patch_known_biology(
        monkeypatch,
        {
            "ploidy.fraction_genome_altered": [
                check_outcome(output="ploidy.fraction_genome_altered", statement="FGA check")
            ]
        },
    )
    results = make_results()
    title = results.tool_results["ploidy"].title
    assert (
        f"{title}: fraction genome altered: Known-biology checks: 1 of 1 passed"
        in deterministic_caveats(results)
    )


# --- report layout (Harry's review, 2026-12-10) -------------------------------------------


def _laid_out(caveats: list[str]) -> str:
    rep = _fake_report().model_copy(update={"caveats": caveats})
    return render_markdown(rep, make_results())


def test_summary_comes_first() -> None:
    md = _laid_out([])
    heads = [line for line in md.splitlines() if line.startswith("## ")]
    assert heads[0] == "## Summary"
    assert heads.index("## Input quality") < heads.index("## Genome state")


def test_caveats_hold_no_pass_lines_or_repeats_of_other_sections() -> None:
    from onca.evolution.display import RESEARCH_LINE
    from onca.qc import not_run_line

    shared = "ASCAT and ABSOLUTE disagree on genome-doubling solutions."
    md = _laid_out(
        [
            f"Ploidy and genome alteration: {shared}",
            f"Whole-genome doubling: {shared}",
            "Arm-level aneuploidy: Known-biology checks: 6 of 6 passed",
            RESEARCH_LINE,
            not_run_line(),
            "Real caveat that must stay.",
        ]
    )
    cav = _section(md, "Caveats")
    assert "Real caveat that must stay." in cav
    assert cav.count(shared) == 1
    assert "Known-biology" not in cav and not_run_line() not in cav
    # Pass lines are still shown, in their own section (every outcome is shown).
    assert "Arm-level aneuploidy: Known-biology checks: 6 of 6 passed" in _section(
        md, "Validation checks"
    )
