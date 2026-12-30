"""`support_of`: Onca's own record of how well the results a question names are supported."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pytest
from typer.testing import CliRunner

from onca.agent.audit import AuditLog
from onca.agent.chat import ChatAnswer, ChatSession, TurnResult
from onca.agent.commands import print_turn
from onca.agent.egress import EgressGate
from onca.agent.model import (
    FakeModel,
    ModelRequest,
    ModelResponse,
    ToolCall,
    strict_json_schema,
    text_response,
    tool_response,
)
from onca.cli import app
from onca.results import AnalysisResults
from onca.tools.registry import default_tools
from onca.validation_wording import LABELS_SCOPE, PREDATES_LABELS, RECORD_HEADING
from tests.agent.support import claim, make_results, make_results_and_bundle
from tests.agent.test_compare_chat import _comparison, _session
from tests.agent.test_draw import amp6_session, draw
from tests.agent.test_evolution_chat import OLD_RESULTS, with_reading
from tests.compare.helpers import analysed, base_specs
from tests.helpers import busy_profile
from tests.test_cin_signatures import FakeBackend
from tests.test_findings_display import _focal_amp

PLOIDY = "Ploidy and genome alteration"
DISAGREES = "calculated correctly: yes; independent evidence: disagrees (ABSOLUTE)"
RANKS = (
    "calculated correctly: not recorded; independent evidence: agrees (Thorsson 2018 (from "
    "ABSOLUTE); cBioPortal), on how tumours rank, not on exact values"
)
PLOIDY_LINE = f"{RECORD_HEADING} {PLOIDY}: ploidy: {DISAGREES}."


def _answer(support_of: list[str], *claims: dict[str, Any]) -> ModelResponse:
    kept = [{k: v for k, v in c.items() if k != "section"} for c in claims]
    return text_response(json.dumps({"claims": kept, "support_of": support_of}))


def _chat(tmp_path: Path, *responses: ModelResponse, results: AnalysisResults | None = None):
    fake = FakeModel(list(responses))
    gate = EgressGate(fake, AuditLog(tmp_path / "audit"))
    return ChatSession(results if results is not None else make_results(), gate), fake


def _ask(tmp_path: Path, support_of: list[str], *claims: dict[str, Any], **kw: Any) -> TurnResult:
    return _chat(tmp_path, _answer(support_of, *claims), **kw)[0].ask("How far can I trust it?")


def _record(turn: TurnResult) -> list[str]:
    """The closing lines from the record's heading to the scope line."""
    start = next(i for i, x in enumerate(turn.closing) if x.startswith(RECORD_HEADING))
    return turn.closing[start : turn.closing.index(LABELS_SCOPE) + 1]


def test_the_record_gives_the_full_label_then_the_scope(tmp_path: Path) -> None:
    turn = _ask(tmp_path, ["ploidy.ploidy"], claim("Ploidy is {ploidy.ploidy}.", ["r1"]))
    assert _record(turn) == [PLOIDY_LINE, LABELS_SCOPE]
    assert "independent evidence" not in turn.claims[0].text
    assert "\n".join(turn.closing).count("disagrees (ABSOLUTE)") == 1


def test_the_record_keeps_a_labels_limit(tmp_path: Path) -> None:
    turn = _ask(tmp_path, ["wgii.wgii"])
    limit = "only in tumours where ASCAT and ABSOLUTE agree on genome doubling."
    assert _record(turn)[0].endswith(limit)


def test_the_glossary_entry_is_printed_without_the_scope(tmp_path: Path) -> None:
    session, _ = _chat(tmp_path, _answer(["g:validation", "g:ploidy"]))
    entry = next(e.text for e in session.glossary if e.id == "g:validation")
    assert session.ask("What does independent evidence mean?").closing == [entry]


def test_results_come_in_the_order_asked_and_once(tmp_path: Path) -> None:
    asked = ["wgii.wgii", "ploidy.ploidy", "wgii.wgii"]
    lines = _record(_ask(tmp_path, asked))
    assert len(lines) == 3 and "wgii" in lines[0]
    assert lines[1] == PLOIDY_LINE.removeprefix(f"{RECORD_HEADING} ")


def test_an_empty_or_absent_list_changes_nothing(tmp_path: Path) -> None:
    c = claim("Ploidy is {ploidy.ploidy}, LOH {loh.loh_fraction}.", ["r1"])
    absent = json.dumps({"claims": [{k: v for k, v in c.items() if k != "section"}]})
    old = _chat(tmp_path, text_response(absent))[0].ask("What is the ploidy?")
    new = _ask(tmp_path, [], c)
    assert (new.claims, new.closing) == (old.claims, old.closing)
    assert "Independent evidence: disagrees (ABSOLUTE) - " in new.closing[0]


def test_other_weak_results_keep_their_note(tmp_path: Path) -> None:
    c = claim("Ploidy is {ploidy.ploidy}, LOH {loh.loh_fraction}.", ["ploidy.ploidy"])
    turn = _ask(tmp_path, ["ploidy.ploidy"], c)
    assert turn.claims[0].text.endswith("(independent evidence: not tested).")
    assert not any("disagrees (ABSOLUTE) - " in x for x in turn.closing)


def test_unusable_ids_are_ignored(tmp_path: Path) -> None:
    ids = ["nope", "", "arm:8q", "ploidy.purity", "ploidy.ploidy_source", "g:ploidy", "r99"]
    turn = _ask(tmp_path, ids, claim("wGII is {wgii.wgii}.", ["wgii.wgii"]))
    assert len(turn.claims) == 1
    assert not any(x == LABELS_SCOPE or x.startswith(RECORD_HEADING) for x in turn.closing)


def _of_the_ref(request: ModelRequest) -> ModelResponse:
    """An answer whose `support_of` is the result reference of the tool call before it."""
    return _answer([json.loads(request.messages[-1]["content"][0]["content"])["ref"]])


def test_a_figure_has_no_record(tmp_path: Path) -> None:
    session, _ = amp6_session(tmp_path, [tool_response([draw(figure="fig1")]), _of_the_ref])
    turn = session.ask("Draw it. Can I trust it?")
    assert turn.drawings and turn.closing == []


def test_the_record_shows_when_every_claim_is_cut(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    c = claim("Ploidy {ploidy.ploidy} is confirmed by ABSOLUTE.", ["r1"])
    turn = _ask(tmp_path, ["ploidy.ploidy"], c)
    assert turn.claims == [] and _record(turn) == [PLOIDY_LINE, LABELS_SCOPE]
    print_turn(turn)
    assert PLOIDY_LINE in capsys.readouterr().out


def test_an_old_analysis_keeps_the_old_word_without_the_scope(tmp_path: Path) -> None:
    old = AnalysisResults.model_validate(json.loads(OLD_RESULTS.read_text(encoding="utf-8")))
    session, _ = _chat(tmp_path, _answer(["ploidy.ploidy"]), results=old)
    word = session.values["ploidy.ploidy"].status
    assert word in ("validated", "not validated")
    closing = session.ask("Can I trust the ploidy?").closing
    assert closing == [f"{RECORD_HEADING} {PLOIDY}: ploidy: {word}.", PREDATES_LABELS]


def test_a_result_of_several_labels_gives_those_of_its_parts(tmp_path: Path) -> None:
    turn = _ask(tmp_path, ["r1", "ploidy.ploidy"], claim("Ploidy is {ploidy.ploidy}.", ["r1"]))
    assert _record(turn) == [
        f"{RECORD_HEADING} {PLOIDY}: fraction genome altered: {RANKS}.",
        f"{PLOIDY}: ploidy, segment weighted ploidy: {DISAGREES}.",
        LABELS_SCOPE,
    ]
    assert "independent evidence" not in turn.claims[0].text
    assert not any("differs by" in x for x in turn.closing)


def test_a_list_of_genes_gives_the_labels_of_those_genes_only(tmp_path: Path) -> None:
    session, _ = _chat(tmp_path, _answer(["gene_cn.amplified"]), results=_focal_amp()[0])
    amplified = session.values["gene_cn.amplified"].display.split(", ")
    deleted = session.values["gene_cn.deep_deleted"].display.split(", ")
    assert "VEGFA" in amplified and "CDKN2A" in deleted
    line, scope = _record(session.ask("Can I trust the amplified genes?"))
    assert scope == LABELS_SCOPE and "differs by" not in line
    assert all(g in line for g in amplified) and not any(g in line for g in deleted)


def test_many_parts_are_named_in_short(tmp_path: Path) -> None:
    lines = _record(_ask(tmp_path, ["r4"]))
    assert any(" others: calculated correctly" in x for x in lines)
    assert all(len(x) < 500 for x in lines[:-1])


def test_a_lookup_and_its_values_are_one_item(tmp_path: Path) -> None:
    results, bundle = make_results_and_bundle()
    call = ToolCall(id="t", name="evidence", input={"finding": "ploidy"})

    def answer(request: ModelRequest) -> ModelResponse:
        ref = json.loads(request.messages[-1]["content"][0]["content"])["ref"]
        return _answer([ref], claim("Ploidy is {e1:ploidy.value}.", [ref]))

    fake = FakeModel([tool_response([call]), answer])
    gate = EgressGate(fake, AuditLog(tmp_path / "audit"))
    turn = ChatSession(results, gate, bundle=bundle).ask("How far can I trust the ploidy?")
    assert turn.claims[0].text == "Ploidy is 2.67."
    assert _record(turn)[0].endswith(f": {DISAGREES}.")
    assert "\n".join(turn.closing).count("disagrees (ABSOLUTE)") == 1


def test_the_evolution_lookup_gives_the_labels_of_its_events(tmp_path: Path) -> None:
    call = ToolCall(id="t", name="evolution_path", input={})
    session, _ = _chat(tmp_path, tool_response([call]), _of_the_ref, results=with_reading())
    closing = session.ask("Can I trust the evolution path?").closing
    assert closing[0] == f"{RECORD_HEADING} Evolution path: 17p loss: not validated."
    assert not any("differs by" in x for x in closing)


def test_the_schema_offers_the_list_and_old_answers_parse() -> None:
    schema = strict_json_schema(ChatAnswer)
    assert schema["properties"]["support_of"] == {"type": "array", "items": {"type": "string"}}
    assert ChatAnswer.model_validate_json('{"claims": []}').support_of == []


def test_each_line_of_a_comparison_names_its_tumour(tmp_path: Path) -> None:
    path = _comparison(tmp_path, a="P017x", b="Q018y")
    c = claim("{t.A} {A:ploidy.ploidy}, {t.B} {B:ploidy.ploidy}.", ["r1"])
    ids = ["A:ploidy.ploidy", "B:ploidy.ploidy", "t.A"]
    session, fake = _session(path, [_answer(ids, c), _answer([])])
    turn = session.ask("How far can I trust the ploidies?")
    assert _record(turn) == [
        f"{RECORD_HEADING} P017x: {PLOIDY}: ploidy: {DISAGREES}.",
        f"Q018y: {PLOIDY}: ploidy: {DISAGREES}.",
        LABELS_SCOPE,
    ]
    assert not any("disagrees (ABSOLUTE) - " in x for x in turn.closing)
    session.ask("And now?")
    sent = json.dumps([r.model_dump(mode="json") for r in fake.requests])
    logs = [p for p in (path.parent.parent / "audit").rglob("*") if p.is_file()]
    assert logs
    for text in (sent, *(p.read_text(encoding="utf-8") for p in logs)):
        assert "P017x" not in text and "Q018y" not in text


def test_one_input_twice_records_only_the_tumour_named(tmp_path: Path) -> None:
    """Both tumours' results share their local ids when they come from the same segments."""
    saved = analysed(tmp_path, "CANARY-CMP-A", base_specs())
    out = tmp_path / "cmp"
    r = CliRunner().invoke(app, ["compare", f"primary={saved}", f"met={saved}", "--out", str(out)])
    assert r.exit_code == 0, r.output
    path = out / "comparison.json"
    session, _ = _session(path, [_answer(["r1"])])
    ids = {session.values[f"{k}:ploidy.ploidy"].result_id for k in "AB"}
    lines = _record(session.ask("Can I trust the primary's ploidy?"))[:-1]
    assert len(ids) == 1 and lines
    assert all("primary: " in x and "met: " not in x for x in lines)


@pytest.mark.parametrize("finding", ["arm:8q", "ploidy"])
def test_a_compared_finding_names_both_tumours(tmp_path: Path, finding: str) -> None:
    call = ToolCall(id="c", name="compare_finding", input={"finding": finding, "pair": None})
    session, _ = _session(_comparison(tmp_path), [tool_response([call]), _of_the_ref])
    lines = _record(session.ask("Is it shared, and can I trust that?"))[:-1]
    assert lines[0].startswith(f"{RECORD_HEADING} primary and met: ")


def test_a_compared_finding_whose_sides_differ_gives_each_side(tmp_path: Path) -> None:
    rest = [x for x in base_specs() if x[0] != "8"]
    gained, amplified = ([*rest, ("8", 1, 145_138_636, n, n - 1, 1.0)] for n in (3.0, 12.0))
    paths = [analysed(tmp_path, "CANARY-A", gained), analysed(tmp_path, "CANARY-B", amplified)]
    out = tmp_path / "cmp"
    named = [f"primary={paths[0]}", f"met={paths[1]}"]
    r = CliRunner().invoke(app, ["compare", *named, "--out", str(out)])
    assert r.exit_code == 0, r.output
    call = ToolCall(id="c", name="compare_finding", input={"finding": "gene:MYC", "pair": None})
    session, _ = _session(out / "comparison.json", [tool_response([call]), _of_the_ref])
    assert _record(session.ask("Can I trust that?")) == [
        f"{RECORD_HEADING} primary: MYC: calculated correctly: not recorded; "
        "independent evidence: not tested.",
        "met: MYC: calculated correctly: not recorded; independent evidence: agrees (GISTIC), "
        "narrowly (kappa 0.529; pass mark 0.50).",
        LABELS_SCOPE,
    ]


def test_a_rerun_and_its_values_say_which_run(tmp_path: Path) -> None:
    call = ToolCall(id="x", name="rerun_analysis", input={"ploidy": 3.0})

    def trusts_it(request: ModelRequest) -> ModelResponse:
        found = json.loads(request.messages[-1]["content"][0]["content"])
        return _answer([found["ref"], "x1:wgii.wgii"])

    fake = FakeModel([tool_response([call]), trusts_it])
    session = ChatSession(
        make_results(),
        EgressGate(fake, AuditLog(tmp_path / "audit")),
        profile=busy_profile(),
        tools_factory=lambda: default_tools(FakeBackend()),
    )
    lines = _record(session.ask("Re-run it. Can I trust that?"))
    assert lines[0].startswith(f"{RECORD_HEADING} Re-run x1: calculated correctly: not recorded")
    assert lines[1].startswith("x1: Weighted genome instability index: wgii: ")
