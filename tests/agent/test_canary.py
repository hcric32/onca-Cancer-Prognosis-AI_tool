"""Canary tests (M1b §9): unique strings planted in every sensitive field must never appear
in any request the model receives — across report, chat, re-runs and reference comparisons."""

import json
from pathlib import Path

from onca.agent.audit import AuditLog
from onca.agent.chat import ChatSession
from onca.agent.egress import EgressGate
from onca.agent.model import FakeModel, ToolCall, text_response, tool_response
from onca.agent.report import ReportAgent
from onca.analysis import run_analysis
from onca.results import AnalysisResults
from onca.tools.base import ToolStatus
from onca.tools.registry import default_tools
from tests.agent.support import answer_json, claim, draft_json, small_store
from tests.helpers import busy_profile
from tests.test_cin_signatures import FakeBackend

CANARIES = {
    "label": "CANARY-LBL-91f2c7",
    "sha": "ca7a" * 16,
    "fmt": "CANARY-FMT-55e1",
    "note": "CANARY-NOTE in /home/canary-user/CANARY-PATH-3b9d.tsv",
    "path": "/tmp/CANARY-INPUT-8d4e/segs.tsv",
}
SKIP_CANARY = "CANARY-SKIP-77aa in /srv/CANARY-SKIPPATH-12bc/x.tsv"


def canary_case() -> tuple:  # type: ignore[type-arg]
    profile = busy_profile().model_copy(
        update={
            "sample_label": CANARIES["label"],
            "input_sha256": CANARIES["sha"],
            "source_format": CANARIES["fmt"],
            "ingest_notes": (CANARIES["note"],),
        }
    )
    results = run_analysis(
        profile, default_tools(FakeBackend()), cancer_type="BRCA", reference=small_store()
    )
    return profile, results


def with_skipped_reason(results: AnalysisResults) -> AnalysisResults:
    loh = results.tool_results["loh"].model_copy(
        update={"status": ToolStatus.SKIPPED, "reason": SKIP_CANARY, "data": {}, "summary": None}
    )
    return results.model_copy(update={"tool_results": {**results.tool_results, "loh": loh}})


def assert_no_canary(fake: FakeModel, *extra: str) -> None:
    blob = "\n".join(json.dumps(r.model_dump(mode="json")) for r in fake.requests)
    for value in (*CANARIES.values(), CANARIES["sha"][:12], "canary-user", *extra):
        assert value not in blob, value


def test_report_requests_carry_no_canary(tmp_path: Path) -> None:
    _, results = canary_case()
    fake = FakeModel([text_response(draft_json(claim("Ploidy {ploidy.ploidy}.", ["r1"])))])
    ReportAgent(EgressGate(fake, AuditLog(tmp_path))).generate(results)
    assert len(fake.requests) == 1
    assert_no_canary(fake)


def test_skipped_reason_canary_never_reaches_report_request(tmp_path: Path) -> None:
    _, results = canary_case()
    results = with_skipped_reason(results)
    fake = FakeModel([text_response(draft_json(claim("Ploidy {ploidy.ploidy}.", ["r1"])))])
    ReportAgent(EgressGate(fake, AuditLog(tmp_path))).generate(results)
    assert len(fake.requests) == 1
    assert_no_canary(fake, "CANARY-SKIP", "CANARY-SKIPPATH", "/srv/")


def test_skipped_reason_canary_never_reaches_chat_request(tmp_path: Path) -> None:
    profile, results = canary_case()
    results = with_skipped_reason(results)
    fake = FakeModel([text_response(answer_json(claim("Ploidy {ploidy.ploidy}.", ["r1"])))])
    session = ChatSession(results, EgressGate(fake, AuditLog(tmp_path)), profile=profile)
    session.ask("What is the ploidy?")
    assert len(fake.requests) == 1
    assert_no_canary(fake, "CANARY-SKIP", "CANARY-SKIPPATH", "/srv/")


def test_chat_reruns_and_comparisons_carry_no_canary(tmp_path: Path) -> None:
    profile, results = canary_case()
    rerun = ToolCall(
        id="a",
        name="rerun_analysis",
        input={"chromosomes": ["8", "17"], "ploidy": 2.0, "tools": None},
    )
    compare = ToolCall(id="b", name="compare_reference", input={"cancer_type": "OV"})
    fake = FakeModel(
        [
            tool_response([rerun]),
            text_response(
                answer_json(claim("Exploratory ploidy {x1:ploidy.ploidy}.", ["x1:ploidy.ploidy"]))
            ),
            tool_response([compare]),
            text_response(answer_json(claim("Versus OV {percentile:OV:ploidy.ploidy}.", ["r1"]))),
        ]
    )
    gate = EgressGate(fake, AuditLog(tmp_path))
    gate.protect(CANARIES["path"])
    session = ChatSession(
        results,
        gate,
        profile=profile,
        reference=small_store(),
        tools_factory=lambda: default_tools(FakeBackend()),
    )
    session.ask("Re-run on chromosomes 8 and 17 with ploidy 2")
    session.ask("And compared with ovarian tumours?")
    assert len(fake.requests) == 4
    assert_no_canary(fake)
