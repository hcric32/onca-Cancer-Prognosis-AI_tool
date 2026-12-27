"""A cancer type that is not a TCGA code is the user's own text: it may be shown on this
computer, but no request on any route may carry it (M1b spec 4.1, 4.2)."""

import json
from pathlib import Path

import pytest
from typer.testing import CliRunner

from onca.agent.audit import AuditLog
from onca.agent.chat import ChatSession
from onca.agent.compare_chat import ComparisonSession, load_chat_comparison
from onca.agent.egress import EgressGate
from onca.agent.lookups import Lookups
from onca.agent.model import FakeModel, ToolCall, text_response, tool_response
from onca.agent.pseudonyms import Pseudonyms
from onca.agent.report import ReportAgent
from onca.cli import app
from onca.evidence.build import run_analysis_with_evidence
from onca.evidence.bundle import write_bundle
from onca.results import read_results, write_results
from onca.tools.registry import default_tools
from onca.type_panel_display import panel_unavailable
from tests.agent.support import answer_json, claim, draft_json, small_store
from tests.agent.test_reruns import rerun
from tests.compare.helpers import base_specs
from tests.helpers import make_profile
from tests.test_cin_signatures import FakeBackend

TYPED = "HGSOC Jane Canary-Doe"
# Every segment at 2+2: doubled, so the evolution stage reaches its cancer-type message.
DOUBLED = [(c, s, e, 4.0, 2.0, 2.0) for c, s, e, *_ in base_specs()]


def _case(label: str = "synthetic"):  # type: ignore[no-untyped-def]
    profile = make_profile(DOUBLED, label=label)
    results, bundle = run_analysis_with_evidence(
        profile,
        default_tools(FakeBackend()),
        cancer_type=TYPED,
        reference=small_store(),
        sensitivity=False,
    )
    # Present locally, so the absences below can bite.
    assert results.cancer_type == TYPED.upper()
    assert results.evolution is not None and TYPED.upper() in results.evolution.message
    assert TYPED.upper() in str(panel_unavailable(results))
    return profile, results, bundle


def _assert_not_sent(fake: FakeModel, n: int) -> None:
    assert len(fake.requests) == n
    blob = "\n".join(json.dumps(r.model_dump(mode="json")) for r in fake.requests).lower()
    for part in ("hgsoc", "jane", "canary-doe"):
        assert part not in blob, part


def test_report_never_sends_the_typed_cancer_type(tmp_path: Path) -> None:
    _, results, bundle = _case()
    fake = FakeModel([text_response(draft_json(claim("Ploidy {ploidy.ploidy}.", ["r1"])))])
    ReportAgent(EgressGate(fake, AuditLog(tmp_path))).generate(results, bundle)
    _assert_not_sent(fake, 1)


def test_chat_lookups_and_rerun_never_send_the_typed_cancer_type(tmp_path: Path) -> None:
    profile, results, bundle = _case()
    calls = [
        ToolCall(id="1", name="evolution_path", input={}),
        ToolCall(id="2", name="evidence", input={"finding": "wgd", "run": None}),
        ToolCall(id="3", name="compare_reference", input={"cancer_type": "OV"}),
        rerun(ploidy=4.0),
    ]
    fake = FakeModel([tool_response(calls), text_response(answer_json(claim("Done.", ["r1"])))])
    session = ChatSession(
        results,
        EgressGate(fake, AuditLog(tmp_path)),
        profile=profile,
        bundle=bundle,
        reference=small_store(),
        tools_factory=lambda: default_tools(FakeBackend()),
    )
    session.ask("How does this tumour compare?")
    returned = fake.requests[1].messages[-1]["content"]
    assert len(returned) == 4 and not any(b.get("is_error") for b in returned), returned
    _assert_not_sent(fake, 2)


@pytest.mark.parametrize("related", [True, False])
def test_comparison_chat_never_sends_the_typed_cancer_type(tmp_path: Path, related: bool) -> None:
    specs, profiles = [], {}
    for label in ("primary", "met"):
        profile, results, bundle = _case(f"CMP-{label}")
        folder = tmp_path / label
        folder.mkdir()
        write_results(results, folder / "results.json")
        write_bundle(bundle, folder, folder / "results.json")
        specs.append(f"{label}={folder / 'results.json'}")
        profiles[label] = profile
    out = tmp_path / "cmp"
    args = ["compare", *specs, "--baseline", "primary", "--out", str(out)]
    r = CliRunner().invoke(app, [*args, "--related"] if related else args)
    assert r.exit_code == 0, r.output
    assert TYPED.upper() in (out / "comparison.json").read_text()
    cf, tumours = load_chat_comparison(out / "comparison.json")
    fake = FakeModel(
        [
            tool_response([rerun(ploidy=4.0, tumour="all")]),
            text_response(answer_json(claim("Done.", ["r1"]))),
        ]
    )
    session = ComparisonSession(
        cf,
        tumours,
        EgressGate(fake, AuditLog(tmp_path / "audit")),
        profiles=profiles,
        tools_factory=lambda: default_tools(FakeBackend()),
    )
    session.ask("What differs?")
    _assert_not_sent(fake, 2)
    # The rest of the evolution lines still go.
    assert "Evolution path" in fake.requests[0].system


def test_evolution_lookup_keeps_a_tcga_code_but_not_other_text() -> None:
    _, results, _ = _case()
    assert results.evolution is not None
    out = Lookups(Pseudonyms()).evolution(results.evolution, labelled=True).model_dump_json()
    assert "CANARY" not in out.upper()
    assert "Cancer-type path not available" in out
    uvm = results.evolution.model_copy(
        update={"cancer_type": "ACC", "message": "Cancer-type path not available: TCGA ACC."}
    )
    assert "TCGA ACC" in Lookups(Pseudonyms()).evolution(uvm, labelled=True).model_dump_json()


def test_local_output_still_shows_the_typed_cancer_type(tmp_path: Path) -> None:
    _, results, _ = _case()
    write_results(results, tmp_path / "results.json")
    assert read_results(tmp_path / "results.json").cancer_type == TYPED.upper()
