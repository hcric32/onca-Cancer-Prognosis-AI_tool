import json
import time
from collections.abc import Callable, Mapping
from pathlib import Path

import pytest

from onca.agent import chat as chat_mod
from onca.agent.audit import AuditLog
from onca.agent.chat import CHAT_SYSTEM, MAX_TOOL_CALLS_PER_TURN, ChatSession, derive_profile
from onca.agent.egress import EgressBlocked, EgressGate
from onca.agent.grounding import MODEL_NUMBER, Claim, check_claim
from onca.agent.model import (
    FakeModel,
    ModelError,
    ModelRequest,
    ModelResponse,
    ToolCall,
    text_response,
    tool_response,
)
from onca.analysis import run_analysis
from onca.models import TumourProfile
from onca.results import AnalysisResults
from onca.tools.base import Param, Tool, ToolOutput
from onca.tools.registry import default_tools
from tests.agent.support import answer_json, claim, make_results, small_store
from tests.helpers import busy_profile
from tests.test_cin_signatures import FakeBackend


def tools() -> list[Tool]:
    return default_tools(FakeBackend())


def session(
    tmp_path: Path,
    responses: list[ModelResponse],
    *,
    profile: bool = True,
    tools_factory: Callable[[], list[Tool]] = tools,
    token_budget: int = 400_000,
) -> tuple[ChatSession, FakeModel]:
    fake = FakeModel(responses)
    gate = EgressGate(fake, AuditLog(tmp_path / "audit"))
    s = ChatSession(
        make_results(label="CANARY-CHAT-1"),
        gate,
        profile=busy_profile() if profile else None,
        reference=small_store(),
        tools_factory=tools_factory,
        token_budget=token_budget,
    )
    return s, fake


def test_answer_is_grounded_and_rendered(tmp_path: Path) -> None:
    s, fake = session(
        tmp_path, [text_response(answer_json(claim("Ploidy is {ploidy.ploidy}.", ["r1"])))]
    )
    turn = s.ask("What is the ploidy?")
    assert [c.text for c in turn.claims] == ["Ploidy is 2.67."]
    request = fake.requests[0]
    assert request.effort == "medium"
    assert {t.name for t in request.tools} == {
        "rerun_analysis",
        "compare_reference",
        "evolution_path",
        "evidence",  # these three can look at or draw a re-run, so they are there from the start
        "chromosome",
        "draw",
    }
    assert "CANARY-CHAT-1" not in json.dumps(request.model_dump(mode="json"))


def test_the_prompt_states_the_slot_rule_the_check_applies(tmp_path: Path) -> None:
    s, _ = session(tmp_path, [])
    slot = "{ploidy.ploidy}"
    ctx = s._context()

    def removed(text: str) -> str | None:
        return check_claim(Claim(**claim(text, ["r1"], "answer")), ctx)

    for text in (f"Ploidy ({slot}) is high.", f"It is {slot}, so high.", f"It is {slot}: high."):
        assert removed(text) is None, text
    # "ordinary punctuation" before a slot was allowed by the prompt and removed by the check.
    for text in (f"Cutoff,{slot} here.", f"Cutoff:{slot} here.", f"It is {slot},high."):
        assert removed(text) == MODEL_NUMBER, text
    rule = " ".join(CHAT_SYSTEM.split())
    assert "Put a space before every {slot}, or an opening bracket that follows a space" in rule
    assert "space or ordinary punctuation" not in rule


def test_blocked_user_text_sends_nothing(tmp_path: Path) -> None:
    s, fake = session(tmp_path, [])
    with pytest.raises(EgressBlocked):
        s.ask("Compare with CANARY-CHAT-1 please")
    assert fake.requests == []


def test_rerun_on_one_chromosome_skips_cin_and_is_exploratory(tmp_path: Path) -> None:
    call = ToolCall(
        id="t1", name="rerun_analysis", input={"chromosomes": ["8"], "ploidy": None, "tools": None}
    )
    final = text_response(
        answer_json(claim("On chromosome 8 ploidy is {x1:ploidy.ploidy}.", ["x1:ploidy.ploidy"]))
    )
    s, fake = session(tmp_path, [tool_response([call]), final])
    turn = s.ask("Re-run on chromosome 8 only")
    tool_msg = fake.requests[1].messages[-1]["content"][0]
    payload = json.loads(tool_msg["content"])
    assert payload["exploratory"] is True
    assert "CIN signatures were not re-run" in payload["note"]
    assert not any(k.startswith("x1:cin_signatures") for k in s.values)
    assert turn.claims[0].text.startswith("On chromosome 8 ploidy is ")
    assert any("exploratory" in n for n in turn.notes)


def test_invalid_rerun_args_are_rejected_before_running(tmp_path: Path) -> None:
    call = ToolCall(
        id="t1",
        name="rerun_analysis",
        input={"chromosomes": ["chr8"], "ploidy": 20.0, "tools": None},
    )
    s, fake = session(tmp_path, [tool_response([call]), text_response(answer_json())])
    s.ask("try")
    result = fake.requests[1].messages[-1]["content"][0]
    assert result["is_error"] is True and "Invalid arguments" in result["content"]
    assert not any(k.startswith("x1:") for k in s.values)


def test_without_input_rerun_tool_is_not_offered(tmp_path: Path) -> None:
    s, fake = session(tmp_path, [text_response(answer_json())], profile=False)
    s.ask("hi")
    assert {t.name for t in fake.requests[0].tools} == {"compare_reference", "evolution_path"}
    assert s.can_rerun is False


def test_compare_reference_adds_percentile_values(tmp_path: Path) -> None:
    call = ToolCall(id="t1", name="compare_reference", input={"cancer_type": "OV"})
    final = text_response(
        answer_json(claim("Versus ovarian: {percentile:OV:ploidy.ploidy}.", ["r1"]))
    )
    s, _ = session(tmp_path, [tool_response([call]), final])
    turn = s.ask("Compare with OV")
    assert "percentile:OV:ploidy.ploidy" in s.values
    assert "percentile of OV" in turn.claims[0].text


def test_tool_call_limit_per_turn(tmp_path: Path) -> None:
    calls = [
        ToolCall(id=f"t{i}", name="compare_reference", input={"cancer_type": "OV"})
        for i in range(MAX_TOOL_CALLS_PER_TURN + 1)
    ]
    s, fake = session(tmp_path, [tool_response(calls), text_response(answer_json())])
    turn = s.ask("go")
    results = fake.requests[1].messages[-1]["content"]
    assert sum(1 for r in results if r.get("is_error")) == 1
    assert any("Limit reached" in n for n in turn.notes)
    # Spec section 10: the cap is said plainly, with a suggestion to narrow the question.
    assert any("narrower question" in n for n in turn.notes)
    assert "narrower question" in next(r["content"] for r in results if r.get("is_error"))


def test_token_budget_stops_before_calling(tmp_path: Path) -> None:
    first = text_response(answer_json(), input_tokens=100, output_tokens=10)
    s, fake = session(tmp_path, [first], token_budget=50)
    s.ask("one")
    turn = s.ask("two")
    assert len(fake.requests) == 1
    assert any("token budget" in n for n in turn.notes)


def test_refusal_gives_a_note(tmp_path: Path) -> None:
    s, _ = session(tmp_path, [text_response("", stop_reason="refusal")])
    assert any("declined" in n for n in s.ask("q").notes)


def test_history_is_append_only(tmp_path: Path) -> None:
    s, fake = session(tmp_path, [text_response(answer_json()), text_response(answer_json())])
    s.ask("one")
    s.ask("two")
    first, second = fake.requests
    assert second.messages[: len(first.messages)] == first.messages
    assert first.system == second.system


class SlowTool:
    name = "ploidy"
    title = "Slow"
    version = "1"
    citation = "-"
    requires: frozenset = frozenset()  # type: ignore[type-arg]

    def run(self, profile: TumourProfile, params: Mapping[str, Param]) -> ToolOutput:
        time.sleep(2)
        return ToolOutput(data={}, summary="slow")


def test_rerun_timeout_is_reported(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(chat_mod, "RERUN_TIMEOUT_S", 0.1)
    call = ToolCall(
        id="t1", name="rerun_analysis", input={"chromosomes": ["1"], "ploidy": None, "tools": None}
    )
    s, fake = session(
        tmp_path,
        [tool_response([call]), text_response(answer_json())],
        tools_factory=lambda: [SlowTool()],
    )
    s.ask("go")
    result = fake.requests[1].messages[-1]["content"][0]
    assert result["is_error"] is True and "took too long" in result["content"]


def test_derive_profile_filters_and_tags() -> None:
    p = busy_profile()
    d = derive_profile(p, ["8"], 2.0)
    assert {s.chromosome for s in d.segments} == {"8"}
    assert d.ploidy == 2.0
    assert d.input_sha256 != p.input_sha256
    assert len(d.input_sha256) == 64 and ":" not in d.input_sha256


def test_system_prompt_has_formatting_rules(tmp_path: Path) -> None:
    s, _ = session(tmp_path, [])
    assert "Formatting rules that Onca checks mechanically" in s.system
    assert "single line of plain ASCII English" in s.system
    assert "Avoid treatment, sensitivity, response or resistance wording." in s.system


def test_rerun_real_result_ids_never_leave(tmp_path: Path) -> None:
    call = ToolCall(
        id="t1",
        name="rerun_analysis",
        input={"chromosomes": ["8"], "ploidy": None, "tools": None},
    )
    s, fake = session(
        tmp_path,
        [tool_response([call]), text_response(answer_json()), text_response(answer_json())],
    )
    s.ask("Re-run on chromosome 8 only")
    real = {r.result_id for r in s.results.tool_results.values()}
    derived = derive_profile(busy_profile(), ["8"], None)
    rerun = run_analysis(derived, tools(), cancer_type=s.results.cancer_type)
    real |= {r.result_id for r in rerun.tool_results.values()}
    s.ask("And anything else?")
    for request in fake.requests:
        blob = json.dumps(request.model_dump(mode="json"))
        assert not any(rid in blob for rid in real)
    assert len(fake.requests) == 3


def test_malformed_tool_args_become_error_results(tmp_path: Path) -> None:
    calls = [
        ToolCall(id="t1", name="rerun_analysis", input={"bogus": 1}),
        ToolCall(id="t2", name="compare_reference", input={"cancer_type": 5}),
        ToolCall(id="t3", name="compare_reference", input={"cancer_type": "ZZZ"}),
        ToolCall(id="t4", name="nope", input={}),
    ]
    s, fake = session(tmp_path, [tool_response(calls), text_response(answer_json())])
    s.ask("go")
    results = fake.requests[1].messages[-1]["content"]
    assert all(r["is_error"] is True for r in results)


def _rerun_call(tools_arg: list[str] | None = None) -> ToolCall:
    return ToolCall(
        id="t1",
        name="rerun_analysis",
        input={"chromosomes": ["8"], "ploidy": 2.0, "tools": tools_arg},
    )


def test_rerun_refs_differ_from_originals(tmp_path: Path) -> None:
    s, fake = session(tmp_path, [tool_response([_rerun_call()]), text_response(answer_json())])
    original = set(s.pseudonyms.refs)
    s.ask("rerun")
    payload = json.loads(fake.requests[1].messages[-1]["content"][0]["content"])
    refs = {t["ref"] for t in payload["analysis"]["tools"]}
    assert refs and not refs & original


def test_scope_note_for_subset_without_cin(tmp_path: Path) -> None:
    s, _ = session(
        tmp_path, [tool_response([_rerun_call(["ploidy"])]), text_response(answer_json())]
    )
    turn = s.ask("rerun")
    assert any("chromosomes 8" in n for n in turn.notes)
    assert not any("whole genome" in n for n in turn.notes)


def _pairing_ok(messages: list[dict]) -> bool:  # type: ignore[type-arg]
    for i, m in enumerate(messages):
        if m["role"] == "assistant":
            ids = [b["id"] for b in m["content"] if b.get("type") == "tool_use"]
            if ids:
                nxt = messages[i + 1]["content"]
                if [b["tool_use_id"] for b in nxt] != ids:
                    return False
    return True


def test_exception_in_compare_is_contained_and_session_usable(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    call = ToolCall(id="t1", name="compare_reference", input={"cancer_type": "OV"})
    s, fake = session(
        tmp_path,
        [tool_response([call]), text_response(answer_json()), text_response(answer_json())],
    )

    def boom(*a: object, **k: object) -> None:
        raise RuntimeError("C:/secret/path")

    monkeypatch.setattr(s.reference, "percentile", boom)
    s.ask("compare")
    result = fake.requests[1].messages[-1]["content"][0]
    assert result["is_error"] is True and "RuntimeError" in result["content"]
    assert "secret" not in result["content"]
    s.ask("again")
    assert _pairing_ok(fake.requests[2].messages)


def test_egress_block_mid_turn_restores_history(tmp_path: Path) -> None:
    call = ToolCall(id="t1", name="compare_reference", input={"cancer_type": "OV"})
    s, fake = session(tmp_path, [tool_response([call]), text_response(answer_json())])
    original = s.results.sample_label
    s.gate.protect("SECRETWORD-1234")

    def leak(*a: object, **k: object) -> str:
        return "SECRETWORD-1234"

    s._compare = leak  # type: ignore[method-assign]
    with pytest.raises(EgressBlocked):
        s.ask("compare")
    assert s.messages == []
    assert original == "CANARY-CHAT-1"
    del s._compare
    s.ask("fine now")
    assert len(fake.requests) == 2 and _pairing_ok(fake.requests[1].messages)


def test_model_error_restores_values(tmp_path: Path) -> None:
    call = ToolCall(id="t1", name="compare_reference", input={"cancer_type": "OV"})

    def fail(request: object) -> ModelResponse:
        raise ModelError("server", "down")

    s, _ = session(tmp_path, [tool_response([call]), fail])
    before = set(s.values)
    with pytest.raises(ModelError):
        s.ask("compare")
    assert set(s.values) == before and s.messages == []


def test_tool_use_pairing_on_error_and_limit_paths(tmp_path: Path) -> None:
    calls = [
        ToolCall(id=f"t{i}", name="compare_reference", input={"cancer_type": "OV" if i else "ZZ"})
        for i in range(MAX_TOOL_CALLS_PER_TURN + 1)
    ]
    s, fake = session(tmp_path, [tool_response(calls), text_response(answer_json())])
    s.ask("go")
    results = fake.requests[1].messages[-1]["content"]
    assert [r["tool_use_id"] for r in results] == [c.id for c in calls]
    assert _pairing_ok(fake.requests[1].messages)


def _rerun(chromosomes: list[str], ploidy: float | None = None) -> ToolCall:
    return ToolCall(
        id="t1",
        name="rerun_analysis",
        input={"chromosomes": chromosomes, "ploidy": ploidy, "tools": None},
    )


def test_subset_rerun_is_not_ranked_against_whole_genome_references(tmp_path: Path) -> None:
    s, fake = session(tmp_path, [tool_response([_rerun(["8"])]), text_response(answer_json())])
    s.ask("rerun on 8")
    assert not any(k.startswith("x1:percentile") for k in s.values)
    payload = json.loads(fake.requests[1].messages[-1]["content"][0]["content"])
    assert not any("percentile" in k for k in payload["analysis"]["values"])


def test_whole_genome_rerun_keeps_percentiles_labelled_exploratory(tmp_path: Path) -> None:
    final = text_response(
        answer_json(
            claim(
                "With ploidy fixed, ploidy is {x1:ploidy.ploidy}.",
                ["x1:ploidy.ploidy"],
            ),
            claim(
                "That is the {x1:percentile:BRCA:ploidy.ploidy}.",
                ["x1:percentile:BRCA:ploidy.ploidy"],
            ),
        )
    )
    s, _ = session(tmp_path, [tool_response([_rerun(list(chat_mod.CHROMOSOMES), 3.0)]), final])
    turn = s.ask("rerun with ploidy fixed")
    assert "x1:percentile:BRCA:ploidy.ploidy" in s.values
    assert all(v.exploratory for k, v in s.values.items() if k.startswith("x1:"))
    # The ploidy was supplied; its rank was not, and no check covers that rank.
    assert turn.claims[0].text.endswith("(exploratory, supplied by you).")
    assert turn.claims[1].text.endswith("(exploratory, independent evidence: not tested).")
    assert all(c.exploratory for c in turn.claims)


def test_rerun_value_renders_exploratory_label(tmp_path: Path) -> None:
    final = text_response(
        answer_json(claim("On chromosome 8 ploidy is {x1:ploidy.ploidy}.", ["x1:ploidy.ploidy"]))
    )
    s, _ = session(tmp_path, [tool_response([_rerun(["8"])]), final])
    [rendered] = s.ask("rerun on 8").claims
    assert rendered.text.endswith(" (exploratory, supplied by you).")
    assert rendered.exploratory is True


def test_claim_citing_rerun_ref_is_marked_exploratory(tmp_path: Path) -> None:
    def cite_rerun_ref(request: ModelRequest) -> ModelResponse:
        payload = json.loads(request.messages[2]["content"][0]["content"])
        ref = next(t["ref"] for t in payload["analysis"]["tools"] if t["tool"] == "ploidy")
        return text_response(answer_json(claim("Chromosome 8 looks gained.", [ref])))

    s, _ = session(
        tmp_path,
        [tool_response([_rerun(["8"])]), text_response(answer_json()), cite_rerun_ref],
    )
    s.ask("rerun on 8")
    [rendered] = s.ask("and?").claims
    assert rendered.text == "Chromosome 8 looks gained (exploratory)."


def test_compare_reference_percentiles_are_exploratory(tmp_path: Path) -> None:
    call = ToolCall(id="t1", name="compare_reference", input={"cancer_type": "OV"})
    final = text_response(
        answer_json(claim("Versus ovarian: {percentile:OV:ploidy.ploidy}.", ["r1"]))
    )
    s, _ = session(tmp_path, [tool_response([call]), final])
    [rendered] = s.ask("Compare with OV").claims
    assert s.values["percentile:OV:ploidy.ploidy"].exploratory is True
    assert "(exploratory)" in rendered.text
    # The original comparison keeps its own (non-exploratory) label.
    assert s.values["percentile:BRCA:ploidy.ploidy"].exploratory is False


def test_token_budget_checked_between_rounds(tmp_path: Path) -> None:
    call = ToolCall(id="t1", name="compare_reference", input={"cancer_type": "OV"})
    first = tool_response([call]).model_copy(update={"input_tokens": 100})
    s, fake = session(tmp_path, [first, text_response(answer_json())], token_budget=50)
    turn = s.ask("go")
    assert len(fake.requests) == 1
    assert any("token budget" in n for n in turn.notes)


def test_rerun_keeps_original_parameters(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    custom = {"aneuploidy": {"arm.altered_fraction": 0.7}}
    s, _ = session(tmp_path, [tool_response([_rerun_call()]), text_response(answer_json())])
    s.results = run_analysis(
        busy_profile(), tools(), cancer_type="BRCA", reference=small_store(), params=custom
    )
    seen: list[AnalysisResults] = []
    real = chat_mod.run_analysis_with_evidence

    def spy(*args, **kwargs):  # type: ignore[no-untyped-def]
        out = real(*args, **kwargs)
        seen.append(out[0])
        return out

    monkeypatch.setattr(chat_mod, "run_analysis_with_evidence", spy)
    s.ask("rerun")
    assert len(seen) == 1
    assert seen[0].tool_results["aneuploidy"].provenance.params == {"arm.altered_fraction": 0.7}


def test_system_prompt_describes_rerun_settings_diff_run_and_draw() -> None:
    from onca.agent.chat import CHAT_SYSTEM as RAW

    CHAT_SYSTEM = " ".join(RAW.split())  # independent of line wrapping
    assert "relay" not in CHAT_SYSTEM
    for phrase in (
        "`settings`",
        "never repeat the numbers in the refusal",
        "which option or figure was refused and why",
        "`diff`",
        "never infer a change it does not list",
        "take a `run`",
        "draw result's `figures`, `zoom` and `options`",
        "Never claim a style change that is not in `options`",
    ):
        assert phrase in CHAT_SYSTEM, phrase


def test_system_prompt_warns_against_counts_years_and_treat() -> None:
    from onca.agent.chat import CHAT_SYSTEM as RAW

    CHAT_SYSTEM = " ".join(RAW.split())
    for phrase in (
        "figure names (fig1)",
        'never "two tumours"',
        "Never give publication years",
        'Never use the verb "treat"',
    ):
        assert phrase in CHAT_SYSTEM, phrase


def test_answer_citing_a_tool_with_a_failed_check_closes_with_it(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from tests.helpers import ERBB2_FAILED, patch_erbb2_failure

    patch_erbb2_failure(monkeypatch)
    refs: list[str] = []
    s, _ = session(
        tmp_path,
        [lambda _req: text_response(answer_json(claim("Onca assessed the gene panel.", refs)))],
    )
    refs.append(s.pseudonyms.result_ref(s.results.tool_results["gene_cn"].result_id))
    turn = s.ask("Which genes were assessed?")
    assert turn.claims, turn.removed
    assert turn.closing[-1] == f"Failed known-biology checks: {ERBB2_FAILED}."


def test_answer_citing_only_passed_checks_has_no_failed_line(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from tests.helpers import patch_erbb2_failure

    patch_erbb2_failure(monkeypatch)
    s, _ = session(
        tmp_path,
        [
            text_response(
                answer_json(
                    claim("The aneuploidy score is {aneuploidy.score}.", ["aneuploidy.score"])
                )
            )
        ],
    )
    turn = s.ask("What is the aneuploidy score?")
    assert turn.claims, turn.removed
    assert not any("known-biology" in line for line in turn.closing)
