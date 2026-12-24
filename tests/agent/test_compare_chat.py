"""Chat over a comparison (wider-chat spec §2, §5). Synthetic tumours, scripted model."""

import json
import re
from collections.abc import Callable
from pathlib import Path

import pytest
from typer.testing import CliRunner

from onca.agent.audit import AuditLog
from onca.agent.compare_chat import (
    STANDING,
    CompareFindingArgs,
    ComparisonSession,
    load_chat_comparison,
)
from onca.agent.egress import EgressBlocked, EgressGate
from onca.agent.grounding import REFUSAL, SLOT, has_model_number
from onca.agent.model import (
    FakeModel,
    ModelRequest,
    ModelResponse,
    ToolCall,
    text_response,
    tool_response,
)
from onca.cli import app
from onca.compare.match import AMP_CUTOFF_CAVEAT, LOH_CAVEAT, PURITY_CAVEAT, SAME_INPUT
from onca.compare.tumourset import CompareError
from onca.precision import Kind, display, display_difference
from tests.agent.support import answer_json, claim
from tests.compare.helpers import analysed, base_specs

runner = CliRunner()


def _comparison(tmp_path: Path, a: str = "primary", b: str = "met", *, gained: bool = True) -> Path:
    specs = base_specs()
    pa = analysed(tmp_path, "CANARY-CMP-A", specs)
    other = (
        [s for s in specs if s[0] != "8"] + [("8", 1, 145_138_636, 3.0, 2.0, 1.0)]
        if gained
        else specs
    )
    pb = analysed(tmp_path, "CANARY-CMP-B", other)
    out = tmp_path / "cmp"
    r = runner.invoke(
        app, ["compare", f"{a}={pa}", f"{b}={pb}", "--baseline", a, "--out", str(out)]
    )
    assert r.exit_code == 0, r.output
    return out / "comparison.json"


def _session(path: Path, responses: list) -> tuple[ComparisonSession, FakeModel]:
    cf, tumours = load_chat_comparison(path)
    fake = FakeModel(responses)
    return ComparisonSession(
        cf, tumours, EgressGate(fake, AuditLog(path.parent.parent / "audit"))
    ), fake


def test_tumours_are_slots_and_roles(tmp_path: Path) -> None:
    s, fake = _session(
        _comparison(tmp_path),
        [text_response(answer_json(claim("{t.B} has an 8q gain that {t.A} lacks.", ["r1"])))],
    )
    turn = s.ask("What differs?")
    assert turn.claims[0].text.startswith("met has an 8q gain that primary lacks")
    sent = json.dumps(fake.requests[0].model_dump(mode="json"))
    # The payload is JSON inside the system string (compact, unescaped there).
    assert '"role":"met"' in fake.requests[0].system and "CANARY" not in sent


def test_non_vocabulary_label_never_sent(tmp_path: Path) -> None:
    path = _comparison(tmp_path, a="P017x", b="TCGA-AB-1234-met")
    s, fake = _session(path, [text_response(answer_json(claim("{t.A} vs {t.B}.", ["r1"])))])
    s.ask("What differs?")
    sent = json.dumps(fake.requests[0].model_dump(mode="json"))
    assert "P017x" not in sent and "TCGA-AB-1234" not in sent
    assert '"role":null' in fake.requests[0].system
    with pytest.raises(EgressBlocked):
        s.ask("Tell me about P017x")


def test_compare_finding_side_by_side(tmp_path: Path) -> None:
    call = ToolCall(id="c1", name="compare_finding", input={"finding": "arm:8q", "pair": None})
    final = text_response(answer_json(claim("8q differs.", ["r2"])))
    s, fake = _session(_comparison(tmp_path), [tool_response([call]), final])
    s.ask("Is the 8q gain shared?")
    result = json.loads(fake.requests[1].messages[-1]["content"][0]["content"])
    assert result["verdict"] in ("only_in", "different") and result["pair"] == "A-B"
    assert result["a"]["tumour"] == "A" and result["b"]["tumour"] == "B"
    assert "met" not in result["reason"] or "tumour B" in result["reason"]


def test_evolution_words_removed(tmp_path: Path) -> None:
    final = text_response(answer_json(claim("{t.B} acquired the 8q gain.", ["r1"])))
    s, _ = _session(_comparison(tmp_path), [final])
    turn = s.ask("Did the met acquire 8q?")
    assert turn.claims == [] and turn.removed[0].reason == "evolutionary claim"


def test_comparison_chat_shows_the_refusal(tmp_path: Path) -> None:
    final = text_response(answer_json(claim("The outlook cannot be assessed.", ["r1"])))
    s, _ = _session(_comparison(tmp_path), [final])
    turn = s.ask("Which tumour has the better outlook?")
    assert turn.claims == [] and turn.closing.count(REFUSAL) == 1


def _cite_tool_ref(text: str) -> Callable[[ModelRequest], ModelResponse]:
    def answer(request: ModelRequest) -> ModelResponse:
        ref = json.loads(request.messages[-1]["content"][0]["content"])["ref"]
        return text_response(answer_json(claim(text, [ref])))

    return answer


def test_only_in_answers_end_with_purity_caveat(tmp_path: Path) -> None:
    call = ToolCall(id="c1", name="compare_finding", input={"finding": "arm:8q", "pair": None})
    final = _cite_tool_ref("8q is only in {t.B}.")
    s, _ = _session(_comparison(tmp_path), [tool_response([call]), final])
    turn = s.ask("Is 8q only in the met?")
    assert PURITY_CAVEAT in turn.closing
    # An answer that does not rest on an only-in verdict gets no purity line.
    s2, _ = _session(
        _comparison(tmp_path / "again"), [text_response(answer_json(claim("Hi.", ["r1"])))]
    )
    assert PURITY_CAVEAT not in s2.ask("Anything?").closing


def test_baseline_difference_leads_every_answer(tmp_path: Path) -> None:
    specs = base_specs()
    pa = analysed(tmp_path, "CANARY-BL-A", specs)
    tetra = [(c, s, e, 2 * t, 2 * a, 2 * b) for c, s, e, t, a, b in specs]
    pb = analysed(tmp_path, "CANARY-BL-B", tetra)
    out = tmp_path / "cmp"
    assert (
        runner.invoke(app, ["compare", f"primary={pa}", f"met={pb}", "--out", str(out)]).exit_code
        == 0
    )
    s, _ = _session(out / "comparison.json", [text_response(answer_json(claim("Hello.", ["r1"])))])
    turn = s.ask("Anything?")
    assert turn.lead and "baseline" in turn.lead[0] and "primary" in turn.lead[0]


def test_stale_comparison_refuses(tmp_path: Path) -> None:
    path = _comparison(tmp_path)
    results = tmp_path / "CANARY-CMP-B" / "results.json"
    results.write_text(results.read_text(encoding="utf-8") + " ", encoding="utf-8")
    with pytest.raises(CompareError, match="met"):
        load_chat_comparison(path)


# --- Rulings: local names, letter keys outbound, neutral text, data errors ----------------


def _result(fake: FakeModel, i: int = 1) -> str:
    return str(fake.requests[i].messages[-1]["content"][0]["content"])


def test_closing_names_say_which_tumour(tmp_path: Path) -> None:
    call = ToolCall(id="c1", name="evidence", input={"finding": "arm:8q", "tumour": "B"})
    final = text_response(answer_json(claim("Done.", ["r1"])))
    s, fake = _session(_comparison(tmp_path), [tool_response([call]), final])
    assert s.values["A:ploidy.ploidy"].name.startswith("primary: ")
    assert s.values["B:ploidy.ploidy"].name.startswith("met: ")
    assert s.ref_status["r1"].name.startswith("primary: ")
    # Both synthetic inputs share result IDs; each tumour still gets its own references.
    n = len(s.tumours[0].results.tool_results)
    assert s.ref_status[f"r{n + 1}"].name.startswith("met: ")
    s.ask("Evidence for 8q in the met?")
    out = json.loads(_result(fake))
    assert out["tumour"] == "B"  # the letter key leaves, never the label
    assert s.ref_status[out["ref"]].name.startswith("met: ")
    assert all(s.values[v].name.startswith("met: ") for v in out["values"])


def test_lookup_needs_a_tumour_key(tmp_path: Path) -> None:
    call = ToolCall(id="c1", name="chromosome", input={"chromosome": "8", "tumour": None})
    final = text_response(answer_json(claim("Done.", ["r1"])))
    s, fake = _session(_comparison(tmp_path), [tool_response([call]), final])
    s.ask("Chromosome 8?")
    assert _result(fake) == "Name the tumour: one of A, B."


def test_neutral_replaces_longest_label_first_in_one_pass(tmp_path: Path) -> None:
    s, _ = _session(_comparison(tmp_path, a="P017x", b="TCGA-AB-1234-met"), [])
    assert s._neutral("TCGA-AB-1234-met vs P017x.") == "tumour B vs tumour A."
    # A role word is left as it is; a single letter that is not its own key is rewritten.
    s2, _ = _session(_comparison(tmp_path / "two", a="tumour", b="A"), [])
    assert s2._neutral("tumour has more than A") == "tumour has more than tumour B"


def test_index_caveats_and_reasons_are_neutral(tmp_path: Path) -> None:
    path = _comparison(tmp_path, a="P017x", b="TCGA-AB-1234-met")
    s, _ = _session(path, [])
    assert '"pair":"A-B"' in s.system and '"baseline":"A"' in s.system
    assert "P017x" not in s.system and "TCGA-AB" not in s.system
    pair = s.cf.pairs[0]
    c = pair.comparisons[0].model_copy(
        update={"verdict": "not_assessed", "reason": "P017x: failed at /home/x/P017x/in.tsv"}
    )
    c = c.model_copy(update={"a": c.a.model_copy(update={"call": "not_assessed"})})
    ta, tb = s.tumours
    assert s._reason(c, ta, tb) == (
        "Not assessed in tumour A; the reason is in the local comparison only."
    )


def test_data_errors_are_not_reported_as_invalid_arguments(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    bad = ToolCall(id="c1", name="compare_finding", input={"finding": "arm:8q", "extra": 1})
    good = ToolCall(id="c2", name="compare_finding", input={"finding": "arm:8q", "pair": None})
    final = text_response(answer_json(claim("Done.", ["r1"])))
    s, fake = _session(_comparison(tmp_path), [tool_response([bad, good]), final])

    def broken(_args: object) -> None:
        CompareFindingArgs.model_validate({})  # a ValidationError raised while building output

    monkeypatch.setattr(s, "_compare_finding", broken)
    s.ask("8q?")
    blocks = fake.requests[1].messages[-1]["content"]
    assert blocks[0]["content"].startswith("Invalid arguments")
    assert blocks[1]["content"] == "The tool failed (RuntimeError)."


def test_lookup_ref_leads_with_caveats_of_every_pair_holding_the_tumour(tmp_path: Path) -> None:
    specs = base_specs()
    pa = analysed(tmp_path, "CANARY-3-A", specs)
    tetra = [(c, s, e, 2 * t, 2 * a, 2 * b) for c, s, e, t, a, b in specs]
    pb = analysed(tmp_path, "CANARY-3-B", tetra)
    gained = [s for s in specs if s[0] != "8"] + [("8", 1, 145_138_636, 3.0, 2.0, 1.0)]
    pc = analysed(tmp_path, "CANARY-3-C", gained)
    out = tmp_path / "cmp"
    r = runner.invoke(
        app, ["compare", f"primary={pa}", f"met={pb}", f"relapse={pc}", "--out", str(out)]
    )
    assert r.exit_code == 0, r.output
    call = ToolCall(id="c1", name="evidence", input={"finding": "arm:8q", "tumour": "A"})
    s, _ = _session(out / "comparison.json", [tool_response([call]), _cite_tool_ref("Done.")])
    assert list(s._pairs) == ["A-B", "A-C", "B-C"]
    turn = s.ask("Evidence for 8q in the primary?")
    for key in ("A-B", "A-C"):
        for caveat in s._pairs[key].caveats:
            if caveat not in STANDING:
                assert caveat in turn.lead
    only_bc = [c for c in s._pairs["B-C"].caveats if c not in STANDING]
    assert only_bc and not set(only_bc) & set(turn.lead)
    assert any("primary" in line and "baseline" in line for line in turn.lead)


def test_alphabetic_label_never_leaves_through_tool_results(tmp_path: Path) -> None:
    path = _comparison(tmp_path, a="Smith", b="TCGA-AB-1234-met")
    cf, _ = load_chat_comparison(path)
    region = next(c for c in cf.pairs[0].comparisons if c.kind == "region")
    # The Onca-written reason really names both labels before the chat neutralises it.
    assert "Smith" in region.reason and "TCGA-AB-1234-met" in region.reason
    calls = [
        ToolCall(
            id="c1",
            name="compare_finding",
            input={"finding": f"region:{region.key}", "pair": None},
        ),
        ToolCall(id="c2", name="evidence", input={"finding": "no-such", "tumour": "B"}),
    ]
    final = text_response(answer_json(claim("{t.A} and {t.B}.", ["r1"])))
    s, fake = _session(path, [tool_response(calls), final])
    s.ask("Is the amplified region shared?")
    assert len(fake.requests) == 2
    results = fake.requests[1].messages[-1]["content"]
    assert json.loads(results[0]["content"])["verdict"] in ("shared", "shared_split")
    assert "tumour A" in json.loads(results[0]["content"])["reason"]
    assert all(b.get("is_error") for b in results[1:])
    for request in fake.requests:
        sent = json.dumps(request.model_dump(mode="json"))
        assert "Smith" not in sent and "TCGA-AB-1234" not in sent


@pytest.mark.parametrize(("finding", "kind"), [("fga", "fraction"), ("ploidy", "ploidy")])
def test_value_difference_uses_the_precision_table(
    tmp_path: Path, finding: str, kind: Kind
) -> None:
    """The difference is shown at the same precision as its two values (final review I2):
    FGA 0% vs 5% differs by +5%, never +0.05048."""
    call = ToolCall(id="c1", name="compare_finding", input={"finding": finding, "pair": None})
    final = text_response(answer_json(claim("Done.", ["r1"])))
    s, fake = _session(_comparison(tmp_path), [tool_response([call]), final])
    s.ask(f"How does {finding} differ?")
    out = json.loads(_result(fake))
    vp = next(v for v in s.cf.pairs[0].values if v.key == finding)
    assert vp.difference is not None and vp.difference > 0
    (diff,) = out["values"].values()
    assert diff == "+" + display(kind, vp.difference)
    assert out["a"]["values"] and out["b"]["values"]


def test_value_difference_sign_and_zero() -> None:
    assert display_difference("fraction", 0.10, 0.05) == "-5%"
    assert display_difference("ploidy", 2.0, 2.001) == "0.00"
    assert display_difference("purity", 0.65, 0.7) == "+5%"


def test_compare_finding_text_numbers_are_slots(tmp_path: Path) -> None:
    """Overlap shares and positions in a comparison's title and reason leave as slots
    (final review I3)."""
    path = _comparison(tmp_path)
    cf, _ = load_chat_comparison(path)
    region = next(c for c in cf.pairs[0].comparisons if c.kind == "region")
    assert re.search(r"[0-9]", region.reason) and re.search(r"[0-9]", region.title)
    call = ToolCall(
        id="c1", name="compare_finding", input={"finding": f"region:{region.key}", "pair": None}
    )
    final = text_response(answer_json(claim("Done.", ["r1"])))
    s, fake = _session(path, [tool_response([call]), final])
    s.ask("Is the region shared?")
    out = json.loads(_result(fake))
    for field, original in (("title", region.title), ("reason", s._neutral(region.reason))):
        assert not has_model_number(out[field]), out[field]
        filled = SLOT.sub(lambda m: s.values[m.group(1)].display, out[field])
        assert filled == original
        assert all(out["values"][v] == s.values[v].display for v in SLOT.findall(out[field]))


# --- Labels that identify no one never block a question (final review I1) ----------------


def _answer() -> ModelResponse:
    return text_response(answer_json(claim("{t.A} and {t.B}.", ["r1"])))


def test_single_letter_labels_do_not_block_questions(tmp_path: Path) -> None:
    s, fake = _session(_comparison(tmp_path, a="A", b="B"), [_answer(), _answer()])
    s.ask("What is a gain?")
    s.ask("Tell me about tumour B")
    assert len(fake.requests) == 2


def test_role_labels_do_not_block_questions(tmp_path: Path) -> None:
    s, fake = _session(_comparison(tmp_path, a="baseline", b="relapse"), [_answer()])
    s.ask("Is the baseline copy number different?")
    assert len(fake.requests) == 1


def test_other_labels_block_as_whole_tokens_in_any_case(tmp_path: Path) -> None:
    s, fake = _session(_comparison(tmp_path, a="left", b="right"), [_answer(), _answer()])
    s.ask("What does tumour A have that tumour B lacks?")
    s.ask("Is it leftover or rightmost?")  # other words that contain a label
    assert len(fake.requests) == 2
    for question in ("Is the Left one gained?", "Is the RIGHT one gained?"):
        with pytest.raises(EgressBlocked, match="a tumour label"):
            s.ask(question)
    assert len(fake.requests) == 2
    with pytest.raises(EgressBlocked) as caught:
        s.ask("Is the right one gained?")
    message = str(caught.value)
    assert "a tumour label" in message and "sample name" not in message
    assert "tumour A, tumour B" in message and "right" not in message
    assert len(fake.requests) == 2


def test_name_label_blocks_in_any_case(tmp_path: Path) -> None:
    s, fake = _session(_comparison(tmp_path, a="Smith", b="met"), [])
    for question in ("Tell me about Smith", "tell me about smith", "What about SMITH's 8q?"):
        with pytest.raises(EgressBlocked, match="a tumour label"):
            s.ask(question)
    assert fake.requests == []


def test_identifier_label_still_blocks_in_any_case(tmp_path: Path) -> None:
    s, fake = _session(_comparison(tmp_path, a="P017x", b="met"), [_answer()])
    with pytest.raises(EgressBlocked, match="a tumour label"):
        s.ask("Tell me about P017x")
    with pytest.raises(EgressBlocked):  # the request scan still catches another case
        s.ask("Tell me about p017x")
    assert fake.requests == []


def test_neutral_leaves_role_words_alone(tmp_path: Path) -> None:
    s, _ = _session(_comparison(tmp_path, a="baseline", b="met"), [])
    text = "baseline has a baseline of 2 copies and met has 4"
    assert s._neutral(text) == text
    s2, _ = _session(_comparison(tmp_path / "two", a="A", b="Smith"), [])
    assert s2._neutral("A gain in Smith.") == "A gain in tumour B."


def test_cli_comparison_chat_shows_keys_and_answers(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from onca.agent import commands

    path = _comparison(tmp_path, a="left", b="right")
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path / "data"))
    fake = FakeModel([_answer()])
    monkeypatch.setattr(commands, "AnthropicAdapter", lambda: fake)
    r = runner.invoke(
        app, ["chat", str(path)], input="Is tumour B different?\nIs right gained?\nexit\n"
    )
    assert r.exit_code == 0, r.output
    assert "A = left" in r.output and "B = right" in r.output
    assert "left and right" in r.output  # the answer, slots filled locally
    assert "a tumour label" in r.output and len(fake.requests) == 1


# --- Caveat lines follow every citation that bears on a pair (final review I5) -----------


def _three(tmp_path: Path) -> Path:
    """primary (diploid), met (tetraploid: baseline and WGD differ), relapse (diploid, 8q
    gained): A-B and B-C carry a lead caveat, A-C does not; 8q is only in relapse."""
    specs = base_specs()
    pa = analysed(tmp_path, "CANARY-I5-A", specs)
    tetra = [(c, s, e, 2 * t, 2 * a, 2 * b) for c, s, e, t, a, b in specs]
    pb = analysed(tmp_path, "CANARY-I5-B", tetra)
    gained = [s for s in specs if s[0] != "8"] + [("8", 1, 145_138_636, 3.0, 2.0, 1.0)]
    pc = analysed(tmp_path, "CANARY-I5-C", gained)
    out = tmp_path / "cmp"
    r = runner.invoke(
        app, ["compare", f"primary={pa}", f"met={pb}", f"relapse={pc}", "--out", str(out)]
    )
    assert r.exit_code == 0, r.output
    return out / "comparison.json"


def _leads(s: ComparisonSession, key: str) -> list[str]:
    return [c for c in s._pairs[key].caveats if c not in STANDING]


def _summary_ref(s: ComparisonSession, key: str) -> str:
    label = s._by_key[key].label
    return next(r for r, st in s.ref_status.items() if st.name.startswith(f"{label}: "))


def test_summary_refs_of_two_tumours_lead_with_that_pair(tmp_path: Path) -> None:
    path = _three(tmp_path)
    s, _ = _session(path, [])
    assert _leads(s, "A-B") and _leads(s, "B-C") and not _leads(s, "A-C")
    s.gate._adapter = FakeModel(
        [text_response(answer_json(claim("Done.", [_summary_ref(s, "B"), _summary_ref(s, "C")])))]
    )
    turn = s.ask("How do the met and relapse differ?")
    assert set(_leads(s, "B-C")) <= set(turn.lead)
    assert not set(_leads(s, "A-B")) - set(_leads(s, "B-C")) & set(turn.lead)


def test_tumour_values_and_slots_lead_with_their_pair(tmp_path: Path) -> None:
    s, _ = _session(_three(tmp_path), [])
    gloss = s.glossary[0].id
    text = "{t.A} has ploidy {A:ploidy.ploidy} and {t.B} has {B:ploidy.ploidy}."
    s.gate._adapter = FakeModel([text_response(answer_json(claim(text, [gloss])))])
    turn = s.ask("Ploidy of the primary and the met?")
    assert turn.claims and set(_leads(s, "A-B")) <= set(turn.lead)


def test_one_cited_tumour_leads_with_every_pair_holding_it(tmp_path: Path) -> None:
    s, _ = _session(_three(tmp_path), [])
    s.gate._adapter = FakeModel(
        [text_response(answer_json(claim("Done.", [_summary_ref(s, "B")])))]
    )
    turn = s.ask("What about the met?")
    assert set(_leads(s, "A-B")) | set(_leads(s, "B-C")) <= set(turn.lead)


def test_only_in_answer_from_summary_refs_gets_purity_line(tmp_path: Path) -> None:
    s, _ = _session(_three(tmp_path), [])
    verdicts = {f"{c.kind}:{c.key}": c for c in s._pairs["A-C"].comparisons}
    assert verdicts["arm:8q"].verdict == "only_in" and verdicts["arm:8q"].only_in == "relapse"
    s.gate._adapter = FakeModel(
        [
            text_response(
                answer_json(claim("8q is gained only in {t.C}.", [_summary_ref(s, "C")]))
            ),
            text_response(answer_json(claim("Done.", [_summary_ref(s, "A")]))),
        ]
    )
    assert PURITY_CAVEAT in s.ask("What is only in the relapse?").closing
    # Citing only a tumour that is never the "only in" side gives no purity line.
    assert PURITY_CAVEAT not in s.ask("And the primary?").closing


def test_prompt_names_only_offered_tools_and_allowed_words(tmp_path: Path) -> None:
    s, _ = _session(_comparison(tmp_path), [])
    prompt = s.system.split("<analysis>\n")[0]
    assert "evolution_path" not in prompt and "discuss the evolution path" not in prompt
    offered = {t.name for t in s._tool_specs()}
    assert set(re.findall(r"\b([a-z_]+)\([a-z, ]*\)", prompt)) <= offered
    assert "{A:evolution.departure.8q_gain}" in prompt  # the slots themselves are still described


def test_run_before_any_run_is_refused(tmp_path: Path) -> None:
    call = ToolCall(
        id="c1", name="evidence", input={"finding": "arm:8q", "tumour": "B", "run": "x1"}
    )
    final = text_response(answer_json(claim("Done.", ["r1"])))
    s, fake = _session(_comparison(tmp_path), [tool_response([call]), final])
    s.ask("Evidence for 8q after a re-run?")
    assert _result(fake) == "No such run 'x1'. Runs so far: none."
    for spec in s._tool_specs():
        if spec.name in ("evidence", "chromosome"):
            assert "run" in spec.input_schema["required"]


def _failed_on(tool: str) -> dict:  # type: ignore[type-arg]
    from tests.helpers import check_outcome

    return {tool: [check_outcome(id=f"{tool}_fail", output=tool, status="failed", statement="X")]}


def test_comparison_summary_ref_of_any_tumour_closes_with_failed_checks(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from tests.helpers import patch_known_biology

    path = _comparison(tmp_path)
    first = next(iter(load_chat_comparison(path)[1][0].results.tool_results))
    patch_known_biology(monkeypatch, _failed_on(first))
    for key in ("A", "B"):
        probe, _ = _session(path, [])
        ref = _summary_ref(probe, key)
        s, _ = _session(path, [text_response(answer_json(claim("Hi.", [ref])))])
        turn = s.ask("Anything?")
        assert turn.claims, turn.removed
        assert any("Failed known-biology checks" in c for c in turn.closing), key


def test_compare_finding_and_evidence_citations_close_with_failed_checks(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from tests.helpers import patch_known_biology

    patch_known_biology(monkeypatch, _failed_on("aneuploidy"))
    call = ToolCall(id="c1", name="compare_finding", input={"finding": "arm:8q", "pair": None})
    s, _ = _session(_comparison(tmp_path), [tool_response([call]), _cite_tool_ref("8q differs.")])
    turn = s.ask("Is 8q different?")
    assert turn.claims, turn.removed
    assert any("Failed known-biology checks" in c for c in turn.closing)
    ev = ToolCall(id="c1", name="evidence", input={"finding": "arm:8q", "tumour": "B"})
    s2, _ = _session(
        _comparison(tmp_path / "again"), [tool_response([ev]), _cite_tool_ref("8q in B.")]
    )
    turn = s2.ask("Evidence for 8q in the met?")
    assert turn.claims, turn.removed
    assert any("Failed known-biology checks" in c for c in turn.closing)


def test_index_carries_pair_quality_with_labels_neutral(tmp_path: Path) -> None:
    path = _comparison(tmp_path, a="P017x", b="TCGA-AB-1234-met")
    data = json.loads(path.read_text(encoding="utf-8"))
    data["pairs"][0]["quality"] = (
        "Input quality for this pair: fails (P017x: passes; TCGA-AB-1234-met: fails)"
    )
    path.write_text(json.dumps(data), encoding="utf-8")
    s, _ = _session(path, [])
    assert (
        '"quality":"Input quality for this pair: fails (tumour A: passes; tumour B: fails)"'
        in s.system
    )
    assert "P017x" not in s.system and "TCGA-AB" not in s.system


def test_index_carries_evolution_lines_with_labels_neutral(tmp_path: Path) -> None:
    path = _comparison(tmp_path, a="P017x", b="TCGA-AB-1234-met")
    data = json.loads(path.read_text(encoding="utf-8"))
    data["evolution"] = [
        "P017x: Evolution path: evolution path not run",
        "TCGA-AB-1234-met: Evolution path: evolution path not run",
        "Research inference, not treatment advice.",
    ]
    path.write_text(json.dumps(data), encoding="utf-8")
    s, _ = _session(path, [])
    assert '"evolution":["tumour A: Evolution path: evolution path not run"' in s.system
    assert "tumour B: Evolution path" in s.system
    assert "P017x" not in s.system and "TCGA-AB" not in s.system


def _evolution_session(tmp_path: Path, readings: dict, text: str):
    import dataclasses

    cf, tumours = load_chat_comparison(_comparison(tmp_path))
    tumours = [
        dataclasses.replace(t, results=t.results.model_copy(update={"evolution": readings[t.key]}))
        for t in tumours
    ]
    fake = FakeModel([text_response(answer_json(claim(text, ["r1"])))])
    s = ComparisonSession(cf, tumours, EgressGate(fake, AuditLog(tmp_path / "audit")))
    return s.ask("How does tumour B differ from its type?")


def test_gain_timing_caveat_follows_the_cited_tumour(tmp_path: Path) -> None:
    from onca.evolution.display import GAIN_TIMING_CAVEAT
    from tests.evolution.test_display import _ev, placed
    from tests.evolution.test_display_departures import _reading

    # only B has a timed 8q gain (with its departure): citing B's departure adds the caveat
    turn = _evolution_session(
        tmp_path / "b", {"A": placed(), "B": _reading()}, "8q ({B:evolution.departure.8q_gain})."
    )
    assert not turn.removed and turn.closing.count(GAIN_TIMING_CAVEAT) == 1
    # the baseline has the timed 8q gain, B's is ambiguous: citing B's label adds none
    ambiguous = placed(events=[_ev("8q_gain", "gain", "ambiguous", True, "fits either side")])
    turn = _evolution_session(
        tmp_path / "a", {"A": _reading(), "B": ambiguous}, "8q ({B:evolution.label.8q_gain})."
    )
    assert not turn.removed and GAIN_TIMING_CAVEAT not in turn.closing


def test_evolution_notes_follow_every_cited_tumour(tmp_path: Path) -> None:
    from onca.evolution.display import QC_NOTE, RESEARCH_LINE
    from tests.evolution.test_display import placed
    from tests.evolution.test_display_departures import _reading

    a = placed(draft=False)
    b = _reading().model_copy(update={"draft": False, "qc_unreliable": True})
    # citing only B's value: B's QC note closes the answer, though A is the baseline, and it
    # names B ("met") so the reader knows which tumour it is about
    turn = _evolution_session(
        tmp_path / "b", {"A": a, "B": b}, "8q ({B:evolution.departure.8q_gain})."
    )
    assert not turn.removed and turn.closing.count(f"met: {QC_NOTE}") == 1
    assert not any(line.endswith(QC_NOTE) and line != f"met: {QC_NOTE}" for line in turn.closing)
    # citing only A's value: B's QC note does not appear
    turn = _evolution_session(
        tmp_path / "a", {"A": a, "B": b}, "17p is {A:evolution.label.17p_loss}."
    )
    assert not turn.removed and RESEARCH_LINE in turn.closing
    assert not any(QC_NOTE in line for line in turn.closing)
    # citing both: the note once, still naming only B
    turn = _evolution_session(
        tmp_path / "ab",
        {"A": a, "B": b},
        "17p is {A:evolution.label.17p_loss}; 8q ({B:evolution.departure.8q_gain}).",
    )
    assert not turn.removed and [x for x in turn.closing if QC_NOTE in x] == [f"met: {QC_NOTE}"]


def test_evolution_note_shared_by_two_tumours_names_both_once(tmp_path: Path) -> None:
    from onca.evolution.display import QC_NOTE, RESEARCH_LINE
    from tests.evolution.test_display import placed
    from tests.evolution.test_display_departures import _reading

    a = placed(draft=False).model_copy(update={"qc_unreliable": True})
    b = _reading().model_copy(update={"draft": False, "qc_unreliable": True})
    turn = _evolution_session(
        tmp_path / "ab",
        {"A": a, "B": b},
        "17p is {A:evolution.label.17p_loss}; 8q ({B:evolution.departure.8q_gain}).",
    )
    assert not turn.removed and RESEARCH_LINE in turn.closing
    assert [x for x in turn.closing if QC_NOTE in x] == [f"primary, met: {QC_NOTE}"]


def test_chat_is_told_what_was_not_measured_alike(tmp_path: Path) -> None:
    """CMP-2, CMP-7, CMP-8: a region B's segments do not cover is not assessed, never "only in",
    and a difference between unlike measurements comes with a warning, without its details."""
    full = analysed(tmp_path, "CANARY-M-A")
    # B has no segment on chromosome 11, so its amplified region and three arms are unmeasured.
    part = analysed(tmp_path, "CANARY-M-B", [s for s in base_specs() if s[0] != "11"])
    out = tmp_path / "cmp"
    r = runner.invoke(app, ["compare", f"primary={full}", f"met={part}", "--out", str(out)])
    assert r.exit_code == 0, r.output
    region = "region:amplification-chr11:69000001-70500000"
    calls = [
        ToolCall(id="c1", name="compare_finding", input={"finding": region, "pair": None}),
        ToolCall(
            id="c2", name="compare_finding", input={"finding": "aneuploidy_score", "pair": None}
        ),
    ]
    final = text_response(answer_json(claim("Done.", ["r1"])))
    s, fake = _session(out / "comparison.json", [tool_response(calls), final])
    s.ask("What differs?")
    blocks = [json.loads(b["content"]) for b in fake.requests[1].messages[-1]["content"][:2]]
    assert (blocks[0]["verdict"], blocks[0]["only_in"]) == ("not_assessed", None)
    assert blocks[0]["reason"].startswith("Not assessed in tumour B")
    assert blocks[1]["reason"].startswith("The two values were not measured alike")
    assert LOH_CAVEAT in fake.requests[0].system


def test_one_input_under_two_labels_is_said_locally(tmp_path: Path) -> None:
    """CMP-11: the user sees it above every answer; it adds nothing to what is sent."""
    path = analysed(tmp_path, "CANARY-S")
    out = tmp_path / "cmp"
    r = runner.invoke(app, ["compare", f"primary={path}", f"met={path}", "--out", str(out)])
    assert r.exit_code == 0 and SAME_INPUT in r.output
    final = text_response(answer_json(claim("Done.", ["r1"])))
    s, fake = _session(out / "comparison.json", [final])
    turn = s.ask("Do they match?")
    assert any(SAME_INPUT in line for line in turn.lead)
    assert SAME_INPUT not in json.dumps(fake.requests[0].model_dump(mode="json"))


def test_the_amplification_note_does_not_lead_answers(tmp_path: Path) -> None:
    """CMP-5: it explains a verdict; it is not a warning about the whole pair."""
    full = analysed(tmp_path, "CANARY-N-A", ploidy=2.2)
    flat = [s for s in base_specs() if s[0] != "11"] + [("11", 1, 135_086_622, 2.0, 1.0, 1.0)]
    other = analysed(tmp_path, "CANARY-N-B", flat)
    out = tmp_path / "cmp"
    r = runner.invoke(app, ["compare", f"primary={full}", f"met={other}", "--out", str(out)])
    assert r.exit_code == 0 and AMP_CUTOFF_CAVEAT in r.output
    final = text_response(answer_json(claim("Done.", ["r1"])))
    s, fake = _session(out / "comparison.json", [final])
    turn = s.ask("What differs?")
    assert not any(AMP_CUTOFF_CAVEAT in line for line in turn.lead)
    assert AMP_CUTOFF_CAVEAT in fake.requests[0].system
