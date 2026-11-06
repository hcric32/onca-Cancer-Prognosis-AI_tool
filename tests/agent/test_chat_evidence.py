"""Evidence answers in chat (wider-chat spec §3, §4, §8). Scripted model, no API."""

import json
from pathlib import Path

import pytest

from onca.agent.audit import AuditLog
from onca.agent.chat import MAX_TOOL_CALLS_PER_TURN, ChatSession, LookupArgs
from onca.agent.egress import EgressGate
from onca.agent.index import EVIDENCE_REASONS
from onca.agent.model import (
    FakeModel,
    ModelRequest,
    ModelResponse,
    ToolCall,
    text_response,
    tool_response,
)
from onca.evidence.bundle import EvidenceError, read_bundle
from onca.results import read_results
from tests.agent.support import answer_json, claim
from tests.compare.helpers import analysed


def _session(
    tmp_path: Path, responses: list, *, bundle: bool = True
) -> tuple[ChatSession, FakeModel]:
    results_path = analysed(tmp_path, "CANARY-EVID-1")
    results = read_results(results_path)
    fake = FakeModel(responses)
    gate = EgressGate(fake, AuditLog(tmp_path / "audit"))
    b = read_bundle(results_path.parent / "evidence", results_path) if bundle else None
    return ChatSession(
        results, gate, bundle=b, evidence_unavailable=None if bundle else "missing"
    ), fake


def _evidence(call_id: str, finding: str) -> ToolCall:
    return ToolCall(id=call_id, name="evidence", input={"finding": finding, "tumour": None})


def test_limit_is_six() -> None:
    assert MAX_TOOL_CALLS_PER_TURN == 6


def test_index_is_sent_and_tools_offered(tmp_path: Path) -> None:
    s, fake = _session(tmp_path, [text_response(answer_json(claim("Nothing to add.", ["r1"])))])
    s.ask("Hello")
    req = fake.requests[0]
    assert "<analysis>" in req.system and '"index"' in req.system
    assert {"evidence", "chromosome"} <= {t.name for t in req.tools}
    assert "CANARY" not in json.dumps(req.model_dump(mode="json"))


def test_why_wgd_answer_uses_lookup_values(tmp_path: Path) -> None:
    final = text_response(
        answer_json(
            claim(
                "WGD was not called: the doubled share is {e1:wgd.value}, below the cutoff "
                "{e1:wgd.threshold} by {e1:wgd.margin}.",
                ["r2"],
            )
        )
    )
    s, fake = _session(tmp_path, [tool_response([_evidence("t1", "wgd")]), final])
    turn = s.ask("Why was WGD called or not?")
    assert len(turn.claims) == 1 and turn.removed == []
    assert "{" not in turn.claims[0].text
    sent = fake.requests[1].messages[-1]["content"][0]["content"]
    assert json.loads(sent)["finding"] == "wgd"


def test_value_from_unmade_lookup_is_removed(tmp_path: Path) -> None:
    final = text_response(answer_json(claim("The margin is {e7:wgd.margin}.", ["r1"])))
    s, _ = _session(tmp_path, [final])
    turn = s.ask("What is the WGD margin?")
    assert turn.claims == [] and turn.removed[0].reason == "unknown value"


def test_unknown_finding_returns_error_to_model(tmp_path: Path) -> None:
    final = text_response(answer_json(claim("Not found.", ["r1"])))
    s, fake = _session(tmp_path, [tool_response([_evidence("t1", "gene:NOPE1")]), final])
    s.ask("Tell me about NOPE1")
    block = fake.requests[1].messages[-1]["content"][0]
    assert block.get("is_error") and "No such finding" in block["content"]


def test_closing_line_names_unvalidated_items(tmp_path: Path) -> None:
    final = text_response(
        answer_json(
            claim("Ploidy {ploidy.ploidy} and FGA {ploidy.fraction_genome_altered}.", ["r1"])
        )
    )
    s, _ = _session(tmp_path, [final])
    turn = s.ask("Ploidy and FGA?")
    ids = ["ploidy.ploidy", "ploidy.fraction_genome_altered"]
    vals = [s.values[i].name for i in ids if not s.values[i].validated]
    refs = [] if s.ref_status["r1"].validated else [s.ref_status["r1"].name]
    inline = len(vals) == 1 and not refs
    lines = [c for c in turn.closing if c.startswith("Not yet validated")]
    if inline or not (vals or refs):
        assert lines == []
    else:
        names = "; ".join(dict.fromkeys(vals + refs))
        assert lines == [f"Not yet validated against a truth set: {names}."]


def test_missing_evidence_is_unavailable(tmp_path: Path) -> None:
    s, fake = _session(
        tmp_path, [text_response(answer_json(claim("No evidence.", ["r1"])))], bundle=False
    )
    s.ask("Why WGD?")
    assert "No evidence was built for this analysis." in fake.requests[0].system
    assert "evidence" not in {t.name for t in fake.requests[0].tools}


def test_mismatched_evidence_is_unavailable(tmp_path: Path) -> None:
    results_path = analysed(tmp_path, "CANARY-EVID-2")
    # results.json is changed after the evidence was built: its checksum no longer matches.
    results_path.write_text(results_path.read_text(encoding="utf-8") + "\n", encoding="utf-8")
    with pytest.raises(EvidenceError) as caught:
        read_bundle(results_path.parent / "evidence", results_path)
    assert caught.value.kind == "mismatch"
    fake = FakeModel([text_response(answer_json(claim("No evidence.", ["r1"])))])
    gate = EgressGate(fake, AuditLog(tmp_path / "audit"))
    s = ChatSession(
        read_results(results_path), gate, bundle=None, evidence_unavailable=caught.value.kind
    )
    s.ask("Why WGD?")
    assert EVIDENCE_REASONS["mismatch"] in fake.requests[0].system
    assert "evidence" not in {t.name for t in fake.requests[0].tools}


def test_data_errors_are_not_reported_as_invalid_arguments(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A ValidationError raised while building a lookup's output comes from Onca data, not the
    model's arguments: the model gets fixed text, never pydantic's message (final review I4)."""
    bad = ToolCall(id="t1", name="evidence", input={"finding": "wgd", "extra": 1})
    good = _evidence("t2", "wgd")
    final = text_response(answer_json(claim("Done.", ["r1"])))
    s, fake = _session(tmp_path, [tool_response([bad, good]), final])

    def broken(*_args: object, **_kw: object) -> None:
        LookupArgs.model_validate({"finding": "CANARY-PYDANTIC", "nope": 1})

    monkeypatch.setattr(s.lookups, "evidence", broken)
    s.ask("Why WGD?")
    blocks = fake.requests[1].messages[-1]["content"]
    assert blocks[0]["content"].startswith("Invalid arguments")
    assert blocks[1]["content"] == "The tool failed (RuntimeError)."
    assert "CANARY-PYDANTIC" not in json.dumps(fake.requests[1].model_dump(mode="json"))


def _failed(tool: str, **fields: object) -> dict:  # type: ignore[type-arg]
    from tests.helpers import check_outcome

    return {tool: [check_outcome(id=f"{tool}_fail", output=tool, status="failed", **fields)]}


def _cite_lookup_ref(request: ModelRequest) -> ModelResponse:
    ref = json.loads(request.messages[-1]["content"][0]["content"])["ref"]
    return text_response(answer_json(claim("It was looked at.", [ref])))


def test_evidence_lookup_citations_carry_their_tools_failed_checks(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from tests.helpers import patch_known_biology

    patch_known_biology(monkeypatch, _failed("aneuploidy", arm="8q", statement="8q gain"))
    answers = {
        "ref": _cite_lookup_ref,
        "value": text_response(answer_json(claim("8q was looked at.", ["e1:arm:8q.value"]))),
    }
    for name, final in answers.items():
        call = tool_response([_evidence("t1", "arm:8q")])
        s, _ = _session(tmp_path / name, [call, final])
        turn = s.ask("What about 8q?")
        assert turn.claims, turn.removed
        assert turn.closing[-1].startswith("Failed known-biology checks: 8q gain"), name


def test_evidence_lookup_of_another_tool_gets_no_failed_line(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from tests.helpers import patch_known_biology

    patch_known_biology(monkeypatch, _failed("aneuploidy", arm="8q", statement="8q gain"))
    s, _ = _session(tmp_path, [tool_response([_evidence("t1", "wgd")]), _cite_lookup_ref])
    turn = s.ask("What about WGD?")
    assert turn.claims, turn.removed
    assert not any("known-biology" in line for line in turn.closing)
