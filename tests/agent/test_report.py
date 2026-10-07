import ast
import json
from pathlib import Path

import pytest

from onca.agent.audit import AuditLog
from onca.agent.egress import EgressGate
from onca.agent.grounding import RULESET_VERSION, Claim
from onca.agent.model import FakeModel, strict_json_schema, text_response
from onca.agent.report import (
    EMPTY_SECTION,
    NOT_A_REPORT_SECTION,
    QC_CAVEATS,
    REPORT_SECTIONS,
    REPORT_SYSTEM,
    SECTION_TITLES,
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
from onca.results import AnalysisResults
from onca.tools import base as tools_base
from onca.tools.registry import default_tools
from onca.validation_status import NOT_VALIDATED_NOTE, OUTSIDE_VALIDATED_INPUT_NOTE
from tests.agent.support import claim, draft_json, make_results
from tests.helpers import busy_profile, make_profile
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


def test_unvalidated_methods_use_the_not_validated_wording() -> None:
    results = make_results()
    caveats = deterministic_caveats(results)
    for tool in ("gene_cn", "wgii"):
        title = results.tool_results[tool].title
        assert f"{title}:{NOT_VALIDATED_NOTE}" in caveats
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
        busy_profile(), default_tools(FakeBackend()), params={"wgd": {"wgd.fraction": 0.55}}
    )
    text = methods_paragraph(r, "claude-opus-5-5")
    assert "custom parameters" in text.lower()
    assert "wgd.fraction = 0.55 (standard 0.5)" in text
