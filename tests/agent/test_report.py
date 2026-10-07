import json
from pathlib import Path

import pytest

from onca.agent.audit import AuditLog
from onca.agent.egress import EgressGate
from onca.agent.grounding import RULESET_VERSION
from onca.agent.model import FakeModel, text_response
from onca.agent.report import (
    EMPTY_SECTION,
    REPORT_SYSTEM,
    ReportAgent,
    ReportError,
    render_markdown,
    write_report,
)
from onca.analysis import run_analysis
from onca.tools.registry import default_tools
from tests.agent.support import claim, draft_json, make_results
from tests.helpers import make_profile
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
