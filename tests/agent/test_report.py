import ast
import functools
import hashlib
import json
import os
import re
from pathlib import Path
from typing import Any

import pytest

from onca.agent.audit import AuditLog
from onca.agent.egress import EgressGate
from onca.agent.grounding import RULESET_VERSION, Claim, RenderedClaim
from onca.agent.model import FakeModel, strict_json_schema, text_response
from onca.agent.report import (
    DIRECTION_CLOSING,
    EMPTY_SECTION,
    NO_BUNDLE,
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
    document_markdown,
    ground_report,
    render_html,
    render_markdown,
    report_context,
    report_document,
    report_limits,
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
from tests.agent.support import claim, draft_json, make_results, make_results_and_bundle
from tests.helpers import busy_profile, make_profile, patch_unvalidated
from tests.test_cin_signatures import FakeBackend

GOOD = draft_json(
    claim(
        "Ploidy is {ploidy.ploidy}, with no whole-genome doubling ({wgd.wgd}).",
        ["r1", "r2", "ploidy", "wgd"],
    ),
    claim(
        "Ploidy is {percentile:BRCA:ploidy.ploidy}.",
        ["percentile:BRCA:ploidy.ploidy", "ploidy"],
        section="direction",
    ),
    claim("Ploidy is 2.67 exactly.", ["r1", "ploidy"]),
)
PLOIDY = draft_json(claim("Ploidy is {ploidy.ploidy}.", ["r1", "ploidy"]))


@functools.cache
def _pair(
    label: str = "synthetic", with_reference: bool = True, cancer_type: str | None = "BRCA"
) -> tuple[AnalysisResults, Any]:
    """Results and their evidence bundle, built once per argument set. Do not mutate."""
    return make_results_and_bundle(label, with_reference, cancer_type)


RESTS_ON = "rests on calls not marked validated when this analysis was saved"


def agent(tmp_path: Path, *responses: str) -> tuple[ReportAgent, FakeModel]:
    fake = FakeModel([text_response(r) for r in responses])
    return ReportAgent(EgressGate(fake, AuditLog(tmp_path / "audit"))), fake


def test_report_renders_numbers_locally_and_records_removals(tmp_path: Path) -> None:
    ra, fake = agent(tmp_path, GOOD)
    report = ra.generate(*_pair(label="CANARY-L1"))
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
    # the slot rule as the chat states it: what the checks accept (CHAT-09)
    assert "Put a space before every {slot}" in REPORT_SYSTEM
    assert "never letters or digits directly against it" not in REPORT_SYSTEM
    from onca.agent.chat import CHAT_SYSTEM

    rule = REPORT_SYSTEM[REPORT_SYSTEM.index("- Put a space before") :]
    assert rule[: rule.index("directly against a slot.")] in CHAT_SYSTEM
    assert "treatment, sensitivity, response or resistance" in REPORT_SYSTEM


def test_invalid_output_is_retried_once(tmp_path: Path) -> None:
    ra, fake = agent(tmp_path, "not json", GOOD)
    report = ra.generate(*_pair())
    assert len(fake.requests) == 2 and len(report.audit_ids) == 2


def test_invalid_output_twice_raises_and_writes_nothing(tmp_path: Path) -> None:
    ra, _ = agent(tmp_path, "nope", "still nope")
    with pytest.raises(ReportError, match="could not be used"):
        ra.generate(*_pair())


def test_refusal_raises(tmp_path: Path) -> None:
    fake = FakeModel([text_response("", stop_reason="refusal")])
    ra = ReportAgent(EgressGate(fake, AuditLog(tmp_path)))
    with pytest.raises(ReportError, match="declined"):
        ra.generate(*_pair())


def test_report_without_reference_shows_empty_reference_section(tmp_path: Path) -> None:
    results, bundle = _pair(with_reference=False, cancer_type=None)
    ra, _ = agent(tmp_path, PLOIDY)
    md = render_markdown(ra.generate(results, bundle), results, bundle)
    assert "## Comparison with the reference cohort\n" in md
    assert "## Comparison with TCGA" not in md


def test_report_with_skipped_tool_lists_it_in_caveats(tmp_path: Path) -> None:
    # No allele-specific copy number, so the LOH tool is skipped.
    profile = make_profile(
        [("1", 1, 1_000_000, 3.0, None, None), ("2", 1, 1_000_000, 2.0, None, None)]
    )
    from onca.evidence.build import run_analysis_with_evidence

    results, bundle = run_analysis_with_evidence(
        profile, default_tools(FakeBackend()), cancer_type="BRCA", sensitivity=False
    )
    ra, _ = agent(tmp_path, PLOIDY)
    report = ra.generate(results, bundle)
    assert any("Loss of heterozygosity" in c and "not run" in c for c in report.caveats)


def test_write_report_outputs_markdown_and_json(tmp_path: Path) -> None:
    results, bundle = _pair()
    ra, _ = agent(tmp_path, GOOD)
    report = ra.generate(results, bundle)
    md_path, json_path, html_path = write_report(report, results, tmp_path / "out", bundle)
    assert html_path.name == "report.html" and html_path.is_file()
    md = md_path.read_text(encoding="utf-8")
    assert "## Methods" in md and f"grounding rules (version {RULESET_VERSION})" in md
    assert "1 statement was removed" in md
    data = json.loads(json_path.read_text(encoding="utf-8"))
    assert data["removed"][0]["reason"] == "number not inserted by Onca"
    assert (
        data["evidence_sha256"]
        == hashlib.sha256(bundle.model_dump_json().encode("utf-8")).hexdigest()
    )


# --- Final-review fixes -------------------------------------------------------------------


def test_schema_offers_only_summary_and_direction() -> None:
    schema = json.dumps(strict_json_schema(ReportDraft))
    assert set(SECTION_TITLES) == REPORT_SECTIONS == {"summary", "direction"}
    assert '"summary"' in schema and '"direction"' in schema
    for gone in ("answer", "genome_state", "reference_comparison", "caveats"):
        assert f'"{gone}"' not in schema


def test_answer_section_in_report_output_is_rejected_and_retried(tmp_path: Path) -> None:
    bad = draft_json(claim("Ploidy is {ploidy.ploidy}.", ["r1", "ploidy"], section="answer"))
    ra, fake = agent(tmp_path, bad, GOOD)
    report = ra.generate(*_pair())
    assert len(fake.requests) == 2 and len(report.claims) == 2


def test_claim_outside_report_sections_is_removed_with_fixed_reason() -> None:
    _, _, ctx = report_context(*_pair())
    text = "Ploidy is {ploidy.ploidy}."
    claims = [
        Claim(section="answer", kind="observation", text=text, citations=["r1", "ploidy"]),
        Claim(section="summary", kind="observation", text=text, citations=["r1", "ploidy"]),
    ]
    rendered, removed = ground_report(claims, ctx)
    assert [c.section for c in rendered] == ["summary"]
    assert [r.reason for r in removed] == [NOT_A_REPORT_SECTION]


def test_max_tokens_is_retried_once(tmp_path: Path) -> None:
    fake = FakeModel([text_response('{"claims": [', stop_reason="max_tokens"), text_response(GOOD)])
    ra = ReportAgent(EgressGate(fake, AuditLog(tmp_path)))
    report = ra.generate(*_pair())
    assert len(fake.requests) == 2 and len(report.audit_ids) == 2 and report.claims


def test_max_tokens_twice_raises(tmp_path: Path) -> None:
    fake = FakeModel(
        [text_response("x", stop_reason="max_tokens"), text_response("x", stop_reason="max_tokens")]
    )
    with pytest.raises(ReportError, match="could not be used"):
        ReportAgent(EgressGate(fake, AuditLog(tmp_path))).generate(*_pair())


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
        claim("Ploidy is {take_olaparib_300mg}.", ["r1", "ploidy"]),
        claim("Give olaparib daily.", ["r1", "ploidy"]),
    )
    results, bundle = _pair()
    ra, _ = agent(tmp_path, text)
    md_path, json_path, _ = write_report(
        ra.generate(results, bundle), results, tmp_path / "out", bundle
    )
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


# --- Report document (traceable report, Task 4) ------------------------------------------


def _fake_report(claims: list[RenderedClaim] | None = None) -> Report:
    return Report(
        claims=claims or [],
        removed=[],
        caveats=[],
        methods="Methods text.",
        model="fake",
        audit_ids=[],
        ruleset_version=RULESET_VERSION,
        generated_at="2026-01-01T00:00:00+00:00",
        evidence_sha256="0" * 64,
    )


def _section(md: str, title: str) -> str:
    return md.split(f"## {title}\n")[1].split("\n## ")[0]


def test_report_order_matches_spec() -> None:
    results, bundle = _pair()
    md = render_markdown(_fake_report(), results, bundle)
    heads = [line for line in md.splitlines() if line.startswith("## ")]
    assert heads[:5] == [
        "## Summary",
        f"## {SECTION_TITLES['direction']}",
        "## Calls that depend on assumptions",
        "## Findings by genome location",
        "## Evolution path",
    ]
    assert heads[5] in ("## Comparison with TCGA BRCA", "## Comparison with the reference cohort")
    assert heads[6:] == [
        "## Input quality",
        "## Limits of this analysis",
        "## Validation checks",
        "## Methods",
    ]
    header = md.split("## Summary")[0]
    assert "(table under Input quality)" in header and "Input quality: " in header
    # The pointer sits inside the verdict's sentence: "passes (table under Input quality)."
    assert ". (table under" not in header and "(table under Input quality)." in header


def test_direction_section_ends_with_closing_line_even_when_empty() -> None:
    results, bundle = _pair()
    section = _section(
        render_markdown(_fake_report(), results, bundle), SECTION_TITLES["direction"]
    )
    lines = [x for x in section.splitlines() if x]
    assert lines == [EMPTY_SECTION, DIRECTION_CLOSING]
    assert DIRECTION_CLOSING == (
        "This is evidence from one sample, not a forecast. Research use only."
    )


def test_model_line_carries_finding_links_and_one_label(tmp_path: Path) -> None:
    results, bundle = _pair()
    ra, _ = agent(tmp_path, PLOIDY)
    md = render_markdown(ra.generate(results, bundle), results, bundle)
    line = next(x for x in _section(md, "Summary").splitlines() if x.startswith("- "))
    assert line.startswith("- Ploidy is 2.67. [") and ", Fig 1] (" in line
    # Independent evidence disagrees with ploidy, so the line says so.
    assert line.endswith(
        "(independent evidence: disagrees (ABSOLUTE) - Ploidy and genome alteration: ploidy)"
    )
    # A line resting on several unvalidated items names them once, at its end.
    claim_ = RenderedClaim(
        section="direction",
        kind="observation",
        text="Evidence of change.",
        citations=["ploidy", "typepanel:fga", "arm:1p", "r1"],
        not_validated=True,
        unvalidated=["fraction altered", "ploidy"],
    )
    doc = report_document(_fake_report([claim_]), results, bundle)
    item = doc.direction[0]
    labels = [x.label for x in item.links]
    assert labels[0].endswith(", Fig 1") and "TCGA comparison, Fig 8" in labels
    assert len(labels) == len(set(labels))
    md = render_markdown(_fake_report([claim_]), results, bundle)
    line = next(x for x in md.splitlines() if x.startswith("- Evidence of change."))
    assert line.count(f"({RESTS_ON}") == 1
    assert line.endswith(f"] ({RESTS_ON} - fraction altered, ploidy)")


def test_payload_carries_index_not_new_fields(tmp_path: Path) -> None:
    ra, fake = agent(tmp_path, PLOIDY)
    ra.generate(*_pair())
    content = fake.requests[0].messages[0]["content"]
    payload = json.loads(content.split("<analysis>\n")[1].split("\n</analysis>")[0])
    assert set(payload) <= {"analysis", "glossary", "index", "analyses", "comparison"}
    assert payload["index"] and '"ploidy"' in json.dumps(payload["index"])


def test_claim_without_a_finding_link_is_removed(tmp_path: Path) -> None:
    ra, _ = agent(tmp_path, draft_json(claim("Ploidy is {ploidy.ploidy}.", ["r1"])))
    report = ra.generate(*_pair())
    assert not report.claims and [r.reason for r in report.removed] == ["no link to a finding"]


def test_validation_notes_collapse_to_one_limits_line(monkeypatch: pytest.MonkeyPatch) -> None:
    patch_unvalidated(monkeypatch, "wgii")
    results = make_results()
    limits = report_limits(results)
    collapsed = [x for x in limits if x.startswith("No passed check covers: ")]
    assert len(collapsed) == 1
    wgii = results.tool_results["wgii"].title
    # gene_cn is named by its unvalidated call types, not as a whole tool
    assert wgii in collapsed[0] and "gene gain and loss calls" in collapsed[0]
    assert collapsed[0].endswith("; details under Methods and in results.json.")
    for note in (NOT_VALIDATED_NOTE, OUTSIDE_VALIDATED_INPUT_NOTE, gene_cn_call_note()):
        assert not any(note.strip() in x for x in limits)
    assert not any("Known-biology" in x or x.startswith("Evolution path") for x in limits)
    assert len(limits) == len(set(limits))


def test_limit_shared_by_several_tools_is_one_line_naming_them() -> None:
    results = make_results()
    limits = report_limits(results)
    shared = [x for x in limits if "ASCAT and ABSOLUTE disagree" in x]
    assert len(shared) == 1
    for tool in ("ploidy", "wgd"):
        assert results.tool_results[tool].title in shared[0].split(": ")[0]


def test_no_assumptions_sentence_when_none_change() -> None:
    from onca.evidence.model import Sensitivity

    results, bundle = _pair()
    clean = [
        f.model_copy(update={"sensitivity": Sensitivity(status="holds"), "borderline": False})
        for f in bundle.findings
    ]
    bundle = bundle.model_copy(update={"findings": clean})
    md = render_markdown(_fake_report(), results, bundle)
    assert _section(md, "Calls that depend on assumptions").strip() == (
        "No call changed under the sensitivity checks."
    )


def test_report_document_deterministic_except_model_text() -> None:
    results, bundle = _pair()
    other = RenderedClaim(
        section="summary",
        kind="observation",
        text="X.",
        citations=["ploidy"],
        not_validated=False,
    )
    a = report_document(_fake_report(), results, bundle)
    b = report_document(_fake_report([other]), results, bundle)
    assert a == report_document(_fake_report(), results, bundle)
    model_parts = {"summary", "direction"}
    assert a.model_dump(exclude=model_parts) == b.model_dump(exclude=model_parts)
    assert a.summary != b.summary


def test_missing_bundle_is_a_report_error() -> None:
    from onca.agent.report import require_bundle

    with pytest.raises(ReportError, match=NO_BUNDLE):
        require_bundle(None)


def _evidence_env(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    from onca.agent import commands
    from onca.evidence.build import run_analysis_with_evidence
    from onca.evidence.bundle import write_bundle

    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path / "data"))
    fake = FakeModel([text_response(PLOIDY)])
    monkeypatch.setattr(commands, "AnthropicAdapter", lambda: fake)
    results, bundle = run_analysis_with_evidence(busy_profile(), default_tools(FakeBackend()))
    rp = tmp_path / "results.json"
    write_results(results, rp)
    write_bundle(bundle, tmp_path, rp)
    return rp


def _run_report(rp: Path, code: int = 0) -> tuple[Any, str | None]:
    from typer.testing import CliRunner

    from onca.cli import app

    out = CliRunner().invoke(app, ["report", str(rp), "--out", str(rp.parent / "rep")])
    assert out.exit_code == code, out.output
    assert "Traceback" not in out.output
    md = rp.parent / "rep" / "report.md"
    return out, md.read_text(encoding="utf-8") if md.exists() else None


def test_report_command_uses_matching_evidence(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    rp = _evidence_env(tmp_path, monkeypatch)
    out, md = _run_report(rp)
    assert md is not None and "## Findings by genome location" in md
    assert "evidence not used" not in out.output


def test_report_command_refuses_mismatched_evidence(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # results.json edited after the bundle was written: no report, and stderr says why.
    rp = _evidence_env(tmp_path, monkeypatch)
    rp.write_text(rp.read_text(encoding="utf-8") + " ", encoding="utf-8")
    out, md = _run_report(rp, code=1)
    assert md is None and "--input" in out.stderr
    assert "the evidence belongs to a different analysis" in out.stderr


def test_report_command_refuses_damaged_evidence(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    rp = _evidence_env(tmp_path, monkeypatch)
    (rp.parent / "evidence" / "findings.json").unlink()
    out, md = _run_report(rp, code=1)
    assert md is None and "--input" in out.stderr


def test_report_command_without_evidence_writes_nothing(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    import shutil

    rp = _evidence_env(tmp_path, monkeypatch)
    shutil.rmtree(rp.parent / "evidence")
    out, md = _run_report(rp, code=1)
    assert md is None and "--input" in out.stderr


def test_report_names_cin_signatures_in_section_order() -> None:
    results, bundle = _pair()
    _, _, ctx = report_context(results, bundle)
    cite = ["r1", "ploidy"]
    claims = [
        Claim(section="direction", kind="observation", text="CX3 may be noisy.", citations=cite),
        Claim(section="summary", kind="observation", text="CX3 is strongest.", citations=cite),
    ]
    rendered, _ = ground_report(claims, ctx)
    assert [c.section for c in rendered] == ["direction", "summary"]  # model's order is kept
    md = render_markdown(_fake_report(rendered), results, bundle)
    assert "- CIN signature 3 (CX3) is strongest." in _section(md, "Summary")
    assert "- CIN signature 3 may be noisy." in _section(md, SECTION_TITLES["direction"])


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


# --- HTML report (Task 6) -------------------------------------------------------------------


def _html_doc(tmp_path: Path, text: str = "Ploidy is {ploidy.ploidy}.") -> Any:
    results, bundle = _pair()
    ra, _ = agent(tmp_path, draft_json(claim(text, ["r1", "ploidy"])))
    return report_document(ra.generate(results, bundle), results, bundle)


def test_html_folds_detail_and_shows_fragile_line(tmp_path: Path) -> None:
    from onca.findings_display import GeneTrace

    doc = _html_doc(tmp_path)
    e = doc.findings.groups[0].entries[0]
    e.detail = ["rule: x", "Genes: CCND1 6.0"]
    e.fragile = "depends on assumptions: changes at ploidy"
    e.arm_scale = "arm scale line"
    e.genes = [
        GeneTrace(
            symbol="CCND1",
            chromosome="11",
            start=1,
            end=2,
            copy_number=6.0,
            state="amplified",
            segment_ids=["seg1"],
        )
    ]
    html = render_html(doc)
    folded = html.split("<details>")[1].split("</details>")[0]
    assert "<summary>Detail</summary>" in folded and "rule: x" in folded
    for col in ("Gene", "Position", "Segments", "Copy number", "Cutoff", "Call"):
        assert f"<th>{col}</th>" in folded
    assert "<td>CCND1</td>" in folded and "seg1" in folded
    assert "<td>chr11:1-2</td>" in folded and "<td>mean 6.00</td>" in folded
    assert "Genes: CCND1" not in html  # the table replaces the line (markdown keeps it)
    before = html.split("<details>")[0]
    assert "⚠ depends on assumptions" in before and "arm scale line" in before
    assert html.startswith("<!DOCTYPE html>")


def test_html_escapes_model_text(tmp_path: Path) -> None:
    html = render_html(_html_doc(tmp_path, 'Ploidy {ploidy.ploidy} <b>&"'))
    assert "&lt;b&gt;&amp;&#34;" in html
    assert "<b>&" not in html


def test_html_figure_links_only_with_href(tmp_path: Path) -> None:
    doc = _html_doc(tmp_path)
    # Model lines link to entries in the page ("#..."); figures link only with figure_href.
    assert not re.search(r'<a href="[^#]', render_html(doc))
    linked = render_html(doc, figure_href=lambda n: f"/c#fig{n}")
    assert '<a href="/c#fig1">Figure 1 (genome-wide copy number)</a>' in linked
    assert "<style>" not in render_html(doc, fragment=True)


# --- final-review fixes ---------------------------------------------------------------------


@functools.cache
def _amp_pair() -> tuple[AnalysisResults, Any]:
    """Two amplified regions on chromosome 6, each holding panel genes."""
    from onca.evidence.build import run_analysis_with_evidence
    from tests.test_findings_display import _with_pieces

    profile = _with_pieces({"6": [(20_000_000, 21_000_000, 8.0), (43_000_000, 44_000_000, 8.0)]})
    return run_analysis_with_evidence(profile, default_tools(FakeBackend()), sensitivity=False)


def _rendered(citations: list[str], unvalidated: list[str] | None = None) -> RenderedClaim:
    return RenderedClaim(
        section="summary",
        kind="observation",
        text="A line.",
        citations=citations,
        not_validated=bool(unvalidated),
        unvalidated=unvalidated or [],
    )


def test_gene_citations_link_to_their_region_entry_by_name() -> None:
    from onca.agent.report import claim_links
    from onca.findings_display import build_findings

    results, bundle = _amp_pair()
    view = build_findings(bundle, results)
    regions = [r for r in bundle.tables["regions"] if r["type"] == "amplification"]
    assert len(regions) == 2 and all(r["genes"] for r in regions)
    first, second = regions
    a, b = first["genes"][0], second["genes"][0]
    citations = [f"gene:{a}", f"gene:{b}", "r1", "g:ploidy"]
    if len(first["genes"]) > 1:
        citations.insert(1, f"gene:{first['genes'][1]}")
    links = claim_links(_rendered(citations), view, bundle)
    assert [x.finding_id for x in links] == [
        f"region:{first['region_id']}",
        f"region:{second['region_id']}",
    ]
    names = ", ".join(first["genes"][:2]) if len(first["genes"]) > 1 else a
    assert links[0].label == f"{names} (chr6 (6p) amplified region), Fig 3"
    assert links[1].label == f"{b} (chr6 (6p) amplified region), Fig 3"
    # A region cited after one of its genes adds no second link.
    again = claim_links(_rendered([f"gene:{a}", f"region:{first['region_id']}"]), view, bundle)
    assert len(again) == 1


def test_link_labels_never_show_raw_ids() -> None:
    from onca.agent.report import claim_links
    from onca.findings_display import build_findings

    results, bundle = _amp_pair()
    view = build_findings(bundle, results)
    neutral = next(
        f for f in bundle.findings if f.id.startswith("arm:") and f.call not in ("gain", "loss")
    )
    unregioned = next(r["symbol"] for r in bundle.tables["genes"] if not r.get("region_id"))
    links = claim_links(
        _rendered([neutral.id, f"gene:{unregioned}", "cin:CX9", "nonsense:id"]), view, bundle
    )
    labels = [x.label for x in links]
    title = next(f.title for f in bundle.findings if f.id == f"gene:{unregioned}")
    assert labels[:2] == [f"{neutral.title}, Fig 2", f"{title}, Fig 3"]
    assert not any(
        ":" in x.split(",")[0] and x.startswith(("gene:", "arm:", "cin:")) for x in labels
    )
    assert all("nonsense" not in x for x in labels)


def test_closing_label_groups_by_label_and_names_each_tool_once() -> None:
    from onca.agent.report import closing_label

    def note(remarks: dict[str, list[str]], names: list[str] | None = None) -> str | None:
        return closing_label(
            RenderedClaim(
                section="direction",
                kind="observation",
                text="x",
                citations=[],
                not_validated=True,
                unvalidated=list(remarks) if names is None else names,
                remarks=remarks,
            )
        )

    disagrees, untested = (
        "independent evidence: disagrees (GISTIC)",
        "independent evidence: not tested",
    )
    assert note(
        {
            "Gene-level copy number: IRF2": [disagrees],
            "Gene-level copy number: deep deleted": [disagrees],
            "Ploidy": ["supplied by you"],
            "Loss of heterozygosity": [untested],
        }
    ) == (
        f"({disagrees} - Gene-level copy number: IRF2, deep deleted; "
        f"{untested} - Loss of heterozygosity)"
    )
    assert note({"Ploidy": ["supplied by you"]}) is None
    assert note({}) is None
    # A report saved before the labels has names without remarks.
    assert note({}, ["ploidy"]) == f"({RESTS_ON} - ploidy)"


def test_html_model_and_assumption_lines_link_to_entries() -> None:
    from onca.evidence.model import Sensitivity

    results, bundle = _pair()
    arm = next(f for f in bundle.findings if f.id.startswith("arm:") and f.call in ("gain", "loss"))
    changed = Sensitivity(
        status="changes",
        tested=["arm.altered_fraction 75%"],
        changed_at=["arm.altered_fraction 75%"],
    )
    findings = [
        f.model_copy(update={"sensitivity": changed}) if f.id == arm.id else f
        for f in bundle.findings
    ]
    bundle = bundle.model_copy(update={"findings": findings})
    doc = report_document(
        _fake_report([_rendered(["ploidy", "typepanel:fga", arm.id])]), results, bundle
    )
    html = render_html(doc)
    summary = html.split("<h2>Summary</h2>")[1].split("<h2>")[0]
    assert '<a href="#ploidy">Ploidy, Fig 1</a>' in summary
    assert f'<a href="#{arm.id}">' in summary and '<a href="#typepanel">' in summary
    assert 'id="typepanel"' in html
    assumptions = html.split("Calls that depend on assumptions</h2>")[1].split("<h2>")[0]
    assert f'<a href="#{arm.id}">' in assumptions
    assert f'id="{arm.id}"' in html


def test_departures_value_has_no_brackets() -> None:
    from onca.agent.pseudonyms import Pseudonyms
    from onca.agent.summaries import build_summary
    from onca.type_panel_display import departures_line, departures_value

    results = make_results()
    tp = results.type_panel
    assert tp is not None, "the synthetic results have no type panel"
    for departures, doubled in ((0, True), (None, False), (None, None)):
        r = tp.model_copy(update={"departures": departures, "doubled": doubled})
        value = departures_value(r)
        assert "(" not in value and ")" not in value
        assert departures_line(r).startswith("Departures from the type's path: ")
    r = tp.model_copy(update={"departures": 0})
    assert (
        departures_value(r)
        == "0, counting only events with timing of a kind that has passed an independent check"
    )
    assert departures_line(r).endswith(
        "0 (counting only events with timing of a kind that has passed an independent check; "
        "no percentile)"
    )
    _, values = build_summary(results.model_copy(update={"type_panel": r}), Pseudonyms())
    assert (
        values["typepanel:departures"].display
        == "0, counting only events with timing of a kind that has passed an independent check"
    )


def test_whole_number_limit_and_held_fixed_caveat() -> None:
    from onca.agent.report import HELD_FIXED_LIMIT, WHOLE_NUMBER_LIMIT
    from onca.evidence.model import FlipPoint

    results, bundle = _pair()
    segs = [dict(s, total_cn=float(round(s["total_cn"]))) for s in bundle.tables["segments"]]
    whole = bundle.model_copy(update={"tables": {**bundle.tables, "segments": segs}})
    assert WHOLE_NUMBER_LIMIT in report_limits(results, whole)
    segs[0] = dict(segs[0], total_cn=2.5)
    frac = bundle.model_copy(update={"tables": {**bundle.tables, "segments": segs}})
    assert WHOLE_NUMBER_LIMIT not in report_limits(results, frac)
    flipped = [
        f.model_copy(update={"flip_point": FlipPoint(above=2.0001, above_call="")})
        for f in whole.findings
    ]
    limits = report_limits(results, whole.model_copy(update={"findings": flipped}))
    assert limits.count(HELD_FIXED_LIMIT) == 1
    assert HELD_FIXED_LIMIT not in report_limits(results, whole)


def test_report_gene_coverage_fails_on_dropped_gene() -> None:
    from onca.agent.report import check_report_genes
    from onca.findings_display import FindingsView

    _results, bundle = _pair()
    genes = [dict(g) for g in bundle.tables["genes"]]
    genes[0] = dict(genes[0], symbol="TP53", shown_in="region:x")
    b = bundle.model_copy(update={"tables": {**bundle.tables, "genes": genes}})
    from types import SimpleNamespace

    empty = SimpleNamespace(findings=FindingsView(groups=[], quiet_chromosomes=[]))
    with pytest.raises(ReportError, match="TP53"):
        check_report_genes(empty, b)  # type: ignore[arg-type]


def test_region_label_keeps_genes_when_cited_first() -> None:
    from onca.agent.report import RenderedClaim, claim_links
    from onca.evidence.build import run_analysis_with_evidence
    from onca.findings_display import build_findings
    from tests.test_cin_signatures import FakeBackend
    from tests.test_findings_display import _with_pieces

    profile = _with_pieces({"6": [(43_000_000, 44_000_000, 8.0)]})
    results, bundle = run_analysis_with_evidence(profile, default_tools(FakeBackend()))
    view = build_findings(bundle, results)
    entries = {e.finding_id for g in view.groups for e in g.entries}
    row = next(g for g in bundle.tables["genes"] if g.get("region_id"))
    rid = f"region:{row['region_id']}"
    assert rid in entries
    claim = RenderedClaim(
        section="summary",
        kind="observation",
        text="x",
        citations=[rid, f"gene:{row['symbol']}"],
        not_validated=False,
    )
    links = claim_links(claim, view, bundle)
    assert str(row["symbol"]) in links[0].label


def test_render_fails_when_a_changed_gene_is_dropped(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from onca.agent import report as report_mod

    ra, _ = agent(tmp_path, GOOD)
    results, bundle = _pair()
    report = ra.generate(results, bundle)
    report_document(report, results, bundle)  # a normal render passes
    symbol = next(str(g["symbol"]) for g in bundle.tables["genes"] if g.get("shown_in"))
    real = report_mod.build_findings

    def dropping(b, r):  # type: ignore[no-untyped-def]
        view = real(b, r)
        for g in view.groups:
            for e in g.entries:
                e.evidence = e.evidence.replace(symbol, "")
                e.detail = [d.replace(symbol, "") for d in e.detail]
                e.peaks = e.peaks.replace(symbol, "") if e.peaks else e.peaks
        return view

    monkeypatch.setattr(report_mod, "build_findings", dropping)
    with pytest.raises(ReportError, match=symbol):
        report_document(report, results, bundle)


def test_empty_status_has_no_dangling_separator() -> None:
    from onca.agent.report import _entry_markdown
    from onca.findings_display import FindingEntry

    e = FindingEntry(
        finding_id="a",
        title="T",
        location="chr1",
        figures=[],
        evidence="ev",
        status="",
        detail=[],
        genes=[],
    )
    assert _entry_markdown(e)[1] == "  ev"


def test_report_gene_coverage_fails_on_gene_named_in_two_entries() -> None:
    from types import SimpleNamespace

    from onca.agent.report import check_report_genes
    from onca.findings_display import FindingEntry, FindingGroup, FindingsView

    _results, bundle = _pair()
    genes = [dict(g) for g in bundle.tables["genes"]]
    genes[0] = dict(genes[0], symbol="GAB2", shown_in="genes_other:11")
    b = bundle.model_copy(update={"tables": {**bundle.tables, "genes": [genes[0]]}})

    def entry(fid: str, evidence: str) -> FindingEntry:
        return FindingEntry(
            finding_id=fid, title=fid, location="chr11", figures=[], evidence=evidence,
            status="", detail=[], genes=[],
        )  # fmt: skip

    once = FindingsView(
        groups=[FindingGroup(key="11", title="11", entries=[entry("genes_other:11", "GAB2 gain")])],
        quiet_chromosomes=[],
    )
    check_report_genes(SimpleNamespace(findings=once), b)  # type: ignore[arg-type]
    twice = FindingsView(
        groups=[
            FindingGroup(
                key="11",
                title="11",
                entries=[
                    entry("region:amplification-11-1", "also overlaps: GAB2 (gain)"),
                    entry("genes_other:11", "GAB2 gain"),
                ],
            )
        ],
        quiet_chromosomes=[],
    )
    with pytest.raises(ReportError, match="more than one entry: GAB2"):
        check_report_genes(SimpleNamespace(findings=twice), b)  # type: ignore[arg-type]


# ---- Claude Science fix wave: Limits and Validation checks follow the per-state status ----


def test_limits_name_the_unvalidated_gene_call_types_not_the_whole_tool() -> None:
    from onca.validation_status import GENE_CALL_KEYS, feature_method_validated

    results, bundle = _pair()
    line = next(
        x for x in report_limits(results, bundle) if x.startswith("No passed check covers: ")
    )
    gene_cn = results.tool_results["gene_cn"].title
    assert gene_cn not in line
    # the same status the findings' method reads (registry today: amplification validated)
    assert feature_method_validated(GENE_CALL_KEYS["amplification"])
    assert not feature_method_validated(GENE_CALL_KEYS["gain"])
    assert "gene gain and loss calls" in line and "deep-deletion" not in line
    disagrees = next(x for x in report_limits(results, bundle) if x.startswith("Compared with"))
    assert "deep-deletion calls (GISTIC), amplified regions (ABSOLUTE)" in disagrees
    assert "amplification" not in line
    # every gene finding the line leaves out has a validated method, and vice versa
    for f in bundle.findings:
        if f.id.startswith("gene:") and f.call in ("amplification", "gain", "loss"):
            named = f.call in ("gain", "loss")
            assert (f.validation.method == "not_validated") == named, f.id


def test_validation_checks_say_they_are_on_the_method_not_this_sample() -> None:
    from onca.agent.report import CHECKS_NOTE, CHECKS_TITLE

    results, bundle = _pair()
    doc = report_document(_fake_report(), results, bundle)
    md = render_markdown(_fake_report(), results, bundle)
    assert f"## {CHECKS_TITLE}\n\n{CHECKS_NOTE}\n\n- " in md
    assert CHECKS_NOTE == (
        "Checks on each method in reference cohorts, not on this sample's findings; a "
        "finding's status counts only the checks that concern it."
    )
    from markupsafe import escape

    assert str(escape(CHECKS_NOTE)) in render_html(doc)


def test_ingest_notes_shown_under_input_quality() -> None:
    # What Onca dropped or changed while reading the files must reach the report's reader.
    results, bundle = _pair()
    notes = ["Dropped 5 mutations: FILTER was not PASS.", "2 segments <b>x</b>."]
    noted = results.model_copy(update={"ingest_notes": notes})
    section = _section(render_markdown(_fake_report(), noted, bundle), "Input quality")
    assert f"\n- Note: {notes[0]}\n- Note: {notes[1]}\n" in section
    html = render_html(report_document(_fake_report(), noted, bundle))
    assert f"<li>Note: {notes[0]}</li>" in html and "<b>x</b>" not in html
    assert "Note: " not in _section(
        render_markdown(_fake_report(), results, bundle), "Input quality"
    )


def test_report_header_dates_the_report_and_its_analysis() -> None:
    # REP-5: a report left beside newer results must be recognisable from the file itself.
    results, bundle = _pair()
    dated = results.model_copy(update={"created_at": "2025-12-31T09:00:00+00:00"})
    line = "Report written 2026-01-01T00:00:00+00:00 · Analysis run 2025-12-31T09:00:00+00:00"
    doc = report_document(_fake_report(), dated, bundle)
    assert line in render_markdown(_fake_report(), dated, bundle).split("## Summary")[0]
    assert f"<p>{line}</p>" in render_html(doc)


def test_failed_report_write_leaves_the_old_set(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # REP-6: report.html is written last; when it cannot be, .md and .json must stay as they were.
    results, bundle = _pair()
    names = ("report.md", "report.json", "report.html")
    for name in names:
        (tmp_path / name).write_text(f"old {name}")
    real = os.replace

    def failing(src: Any, dst: Any) -> None:
        if Path(dst).name == "report.html" and ".tmp-" in Path(src).name:
            raise PermissionError("file is open")
        real(src, dst)

    monkeypatch.setattr("onca.atomic.os.replace", failing)
    with pytest.raises(PermissionError):
        write_report(_fake_report(), results, tmp_path, bundle)
    assert {p.name: p.read_text() for p in tmp_path.iterdir()} == {n: f"old {n}" for n in names}
    monkeypatch.setattr("onca.atomic.os.replace", real)
    write_report(_fake_report(), results, tmp_path, bundle)
    assert sorted(p.name for p in tmp_path.iterdir()) == sorted(names)
    assert (tmp_path / "report.md").read_text(encoding="utf-8").startswith("# Onca report")


def test_first_report_write_that_fails_leaves_nothing(tmp_path: Path) -> None:
    results, bundle = _pair()
    (tmp_path / "report.html").mkdir()  # cannot be replaced by a file
    with pytest.raises(OSError):
        write_report(_fake_report(), results, tmp_path, bundle)
    assert [p.name for p in tmp_path.iterdir()] == ["report.html"]


def test_prompt_does_not_promise_finding_titles_that_are_not_sent(tmp_path: Path) -> None:
    ra, fake = agent(tmp_path, GOOD)
    ra.generate(*_pair())
    sent = json.dumps(fake.requests[0].messages)
    assert "Whole-genome doubling: no" not in sent
    assert "with their titles" not in REPORT_SYSTEM


def test_claims_past_the_section_limits_are_removed() -> None:
    from onca.agent.report import OVER_LIMIT

    _, _, ctx = report_context(*_pair())
    good = "Ploidy is {ploidy.ploidy}."

    def make(section: str, text: str = good) -> Claim:
        return Claim(section=section, kind="observation", text=text, citations=["r1", "ploidy"])

    # A claim removed for another reason does not use up a place.
    claims = [make("summary", "Ploidy is 9."), *[make("summary")] * 7, *[make("direction")] * 5]
    rendered, removed = ground_report(claims, ctx)
    assert [c.section for c in rendered] == ["summary"] * 5 + ["direction"] * 4
    assert [r.reason for r in removed] == ["number not inserted by Onca"] + [OVER_LIMIT] * 3


def test_methods_hold_the_validation_details_the_limits_point_to(tmp_path: Path) -> None:
    ra, _ = agent(tmp_path, GOOD)
    results, bundle = _pair()
    doc = report_document(ra.generate(results, bundle), results, bundle)
    assert any("details under Methods" in x for x in doc.limits)
    title = results.tool_results["gene_cn"].title
    assert f"{title}:{gene_cn_call_note()}" in doc.methods


# --- the two-hit section ----------------------------------------------------------------------


def test_two_hit_section_follows_the_tcga_comparison() -> None:
    from onca.two_hit_display import SECTION_HEADING
    from tests.test_two_hit_display import _event, _gene, _row, _with

    results, bundle = _pair()
    row = _row(label="clinvar", clinvar="<b>x_y</b>")
    block = _with(_gene(events=[_event(row)])).two_hit
    results = results.model_copy(update={"two_hit": block})
    doc = report_document(_fake_report(), results, bundle)
    md = document_markdown(doc)
    panel, section, quality = (
        md.index(f"## {t}") for t in (doc.panel_title, SECTION_HEADING, "Input quality")
    )
    assert panel < section < quality
    assert r"p.R213\*" in md and r"\<b\>x\_y\</b\>" in md
    html = render_html(doc)
    assert f"<h3>{SECTION_HEADING.replace(chr(39), '&#39;')}</h3>" in html
    assert "p.R213*" in html and "&lt;b&gt;x_y&lt;/b&gt;" in html
    assert "\\*" not in html and "<b>x" not in html


def test_two_hit_section_for_an_old_analysis_is_one_line() -> None:
    from onca.two_hit_display import NOT_AVAILABLE_OLD, SECTION_HEADING

    results, bundle = _pair()
    old = results.model_copy(update={"two_hit": None})
    md = document_markdown(report_document(_fake_report(), old, bundle))
    assert f"### {SECTION_HEADING}\n\n{NOT_AVAILABLE_OLD}\n\n## Input quality" in md
