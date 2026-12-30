"""What the model is told about support: which results are weak, never their labels."""

from __future__ import annotations

import json
from collections.abc import Iterator
from pathlib import Path
from typing import Any

import pytest

from onca.agent.audit import AuditLog
from onca.agent.chat import CHAT_SYSTEM, ChatSession
from onca.agent.egress import EgressGate
from onca.agent.glossary import glossary_for_model, load_glossary
from onca.agent.lookups import Lookups
from onca.agent.model import FakeModel, ModelRequest, ToolCall, text_response, tool_response
from onca.agent.pseudonyms import Pseudonyms
from onca.agent.report import REPORT_SYSTEM, ReportAgent
from onca.agent.summaries import LABEL_PROMPT, TWO_HIT_PROMPT, build_summary
from onca.agent.support_talk import _SENTENCE_BREAK, model_text, support_words
from onca.compare.output import COUNTED, OLD_COUNTED
from onca.evolution.display import (
    GAIN_LOST_MARK,
    QC_NOTE,
    UNTESTED_BADGE,
    evolution_line,
    without_basis,
)
from onca.qc import FAILS_NOTE
from onca.results import AnalysisResults
from onca.tools.registry import default_tools
from onca.type_panel_display import PANEL_QC_NOTE
from onca.validation_status import (
    CUSTOM_PARAMS_NOTE,
    FAILED_CHECK_NOTE,
    NOT_VALIDATED_NOTE,
    OLD_OUTSIDE_VALIDATED_INPUT_NOTE,
    OUTSIDE_VALIDATED_INPUT_NOTE,
    gene_cn_call_note,
    tool_caveat,
)
from onca.validation_wording import NO_CHECK, SUPPLIED, label_words, varies, weak_for_model
from tests.agent.support import answer_json, claim, make_results_and_bundle, small_store
from tests.agent.test_compare_chat import _comparison, _evolution_session, _session
from tests.agent.test_compare_reruns import compare_session_with_profiles
from tests.agent.test_report import draft_json
from tests.agent.test_reruns import rerun, setting
from tests.evolution.test_display import _ev, placed
from tests.evolution_helpers import ev, labelled
from tests.helpers import busy_profile
from tests.test_cin_signatures import FakeBackend
from tests.test_findings_display import _busy, _focal_amp
from tests.test_two_hit_display import _gene, _with

LABELS = ("calculated correctly:", "independent evidence:")
DISAGREES = "calculated correctly: yes; independent evidence: disagrees (ABSOLUTE)"


def _sent(request: ModelRequest) -> str:
    return json.dumps(request.model_dump(mode="json"), ensure_ascii=False).lower()


def _strings(x: Any) -> Iterator[str]:
    if isinstance(x, str):
        yield x
    elif isinstance(x, dict):
        for k, v in x.items():
            yield k
            yield from _strings(v)
    elif isinstance(x, list):
        for v in x:
            yield from _strings(v)


def _would_be_cut(x: Any) -> list[str]:
    """The sentences in some sent data that would be cut from an answer that copied them."""
    found = [s for text in _strings(x) for s in _SENTENCE_BREAK.split(text) if support_words(s)]
    # The entry a question about the labels names: only its id and its term are sent.
    return [s for s in found if s not in ("g:validation", TERM)]


TERM = next(e.term for e in load_glossary() if e.id == "g:validation")


def _data(system: str) -> Any:
    return json.loads(system.split("<analysis>\n")[1].removesuffix("\n</analysis>"))


# The list


def test_weak_results_are_sorted_by_what_is_wrong() -> None:
    pairs = [
        ("a", DISAGREES),
        ("b", NO_CHECK),
        ("c", "calculated correctly: yes; independent evidence: agrees (ABSOLUTE)"),
        ("d", varies("measure")),
        ("e", SUPPLIED),
        ("f", "not validated"),
        ("g", "validated, see caveat"),
        ("h", "custom parameters, outside validated settings"),
        ("i", UNTESTED_BADGE),
        ("j", label_words("two_hit.likely.tp53_one_copy_wgs")),
        ("k", label_words("ploidy", outside=True)),
        ("l", "not validated: no check covers sex-chromosome regions"),
    ]
    assert weak_for_model(pairs) == {
        "disagrees": ["a"],
        "not tested": ["b", "f", "h", "i", "k", "l"],
    }
    assert weak_for_model([]) == {}


def test_the_summary_lists_ploidy_under_disagrees() -> None:
    summary, values = build_summary(_busy()[0], Pseudonyms())
    assert "ploidy.ploidy" in summary.weak["disagrees"]
    assert "loh.loh_fraction" in summary.weak["not tested"]
    listed = [i for ids in summary.weak.values() for i in ids]
    assert len(listed) == len(set(listed)) and "wgii.wgii" not in listed
    assert not any(i in values and values[i].descriptive for i in listed)


# The prompts


def _chat(tmp_path: Path, *replies: Any, results: AnalysisResults | None = None) -> Any:
    made, bundle = make_results_and_bundle()
    fake = FakeModel([*replies, text_response(answer_json())])
    session = ChatSession(
        results if results is not None else made,
        EgressGate(fake, AuditLog(tmp_path / "audit")),
        profile=busy_profile(),
        tools_factory=lambda: default_tools(FakeBackend()),
        bundle=bundle,
        reference=small_store(),
    )
    return session, fake


def test_both_chats_answer_only_the_question_and_leave_support_to_onca(tmp_path: Path) -> None:
    one, _ = _chat(tmp_path)
    two, _ = _session(_comparison(tmp_path / "two"), [])
    for system in (one.system, two.system):
        rules = " ".join(system.split("<analysis>\n")[0].split())
        assert "Answer only the question that was asked" in rules
        assert "`support_of`" in rules and "g:validation" in rules
        assert "Use the same ID that your claim inserts or cites" in rules
        assert "best or least supported" in rules
        assert "`weak`" in rules and "`labels`" not in rules


def test_the_report_has_no_support_of() -> None:
    assert "support_of" not in REPORT_SYSTEM and "`labels`" not in REPORT_SYSTEM
    assert LABEL_PROMPT in REPORT_SYSTEM and "support_of" not in LABEL_PROMPT


def test_no_prompt_explains_the_labels(tmp_path: Path) -> None:
    one, _ = _chat(tmp_path)
    two, _ = _session(_comparison(tmp_path / "two"), [])
    for text in (one.system, two.system, REPORT_SYSTEM):
        rules = " ".join(text.split("<analysis>\n")[0].lower().split())
        assert "calculated correctly" not in rules and "supported in different" not in rules
        assert "badge" not in rules and "two labels" not in rules
    assert "label" not in TWO_HIT_PROMPT.replace("labelled as damaging", "")


# What is sent


def _calls(tmp_path: Path) -> list[ToolCall]:
    def call(name: str, **kw: Any) -> ToolCall:
        return ToolCall(id=name, name=name, input=kw)

    return [
        call("evidence", finding="ploidy", tumour=None, run=None),
        call("evidence", finding="arm:8q", tumour=None, run=None),
        call("chromosome", chromosome="8", tumour=None, run=None),
        call("evolution_path"),
        call("compare_reference", cancer_type="BRCA"),
        rerun(settings=[setting("gene.amp_ploidy_factor", 3.5)]),
    ]


def test_no_chat_request_holds_a_label(tmp_path: Path) -> None:
    reading = placed(events=[labelled(ev("17p_loss", "before")), labelled(ev("8q_gain"))])
    results = make_results_and_bundle()[0].model_copy(update={"evolution": reading})
    session, fake = _chat(
        tmp_path, *(tool_response([c]) for c in _calls(tmp_path)), results=results
    )
    session.ask("What is known about 8q?")
    assert len(fake.requests) == 7
    found = [m["content"][0] for m in fake.requests[-1].messages[2::2]]
    assert not any(x.get("is_error") for x in found), found
    assert not [x for x in LABELS if x in _sent(fake.requests[-1])]
    data = [json.loads(x["content"]) for x in found]
    assert _would_be_cut([_data(session.system), data]) == []
    ploidy, _, _, path, reference, again = data
    assert ploidy["weak"] == {"disagrees": [ploidy["ref"]]}
    assert "evolution.label.17p_loss" in path["weak"]["not tested"]
    assert any("ploidy.ploidy" in i for i in reference["weak"]["disagrees"])
    assert "x1:ploidy.ploidy" in str(again["analysis"]["weak"])
    # Onca still holds the labels, for its notes and its record.
    assert session.ref_status[ploidy["ref"]].labels == DISAGREES


def test_no_comparison_request_holds_a_label(tmp_path: Path) -> None:
    compare = ToolCall(id="c", name="compare_finding", input={"finding": "arm:8q", "pair": None})
    look = ToolCall(
        id="e", name="evidence", input={"finding": "arm:8q", "tumour": "B", "run": None}
    )
    again = rerun(tumour="all", settings=[setting("gene.amp_ploidy_factor", 3.5)])
    replies = [tool_response([c]) for c in (compare, look, again)]
    s, fake = compare_session_with_profiles(tmp_path, [*replies, text_response(answer_json())])
    s.ask("Is 8q shared?")
    assert not [x for x in LABELS if x in _sent(fake.requests[-1])]
    found = [m["content"][0] for m in fake.requests[-1].messages[2::2]]
    assert not any(x.get("is_error") for x in found), found
    data = _data(s.system)
    assert _would_be_cut([data, [json.loads(x["content"]) for x in found]]) == []
    assert "A:ploidy.ploidy" in data["analyses"]["A"]["weak"]["disagrees"]


@pytest.mark.parametrize("is_new", [True, False])
def test_the_evolution_lines_of_a_comparison_hold_no_label(tmp_path: Path, is_new: bool) -> None:
    events = [_ev("8q_gain", "gain", "before", True), _ev("17p_loss", "loss", "before", True)]
    reading = placed(events=[labelled(e) if is_new else e for e in events])
    path = _comparison(tmp_path)
    saved = json.loads(path.read_text(encoding="utf-8"))
    from onca.compare.output import evolution_lines
    from onca.compare.tumourset import load_tumour_set

    ts = load_tumour_set(
        [(r["label"], Path(r["results"])) for r in saved["tumours"]], saved["baseline"], True
    )
    for t in ts.tumours:
        t.results.evolution = reading
    lines = evolution_lines(ts)
    assert _would_be_cut(lines)  # what the reader sees keeps its labels
    saved["evolution"] = lines
    path.write_text(json.dumps(saved), encoding="utf-8")
    s, _ = _session(path, [])
    sent = _data(s.system)["comparison"]["evolution"]
    assert _would_be_cut(sent) == []
    text = " ".join(sent)
    assert GAIN_LOST_MARK not in text and COUNTED not in text and OLD_COUNTED not in text
    assert "Shared timed events: 8q gain before doubling (" in text
    assert "independent" not in text


def test_the_report_request_holds_no_label(tmp_path: Path) -> None:
    good = claim("Ploidy is {ploidy.ploidy}.", ["ploidy.ploidy", "ploidy"])
    fake = FakeModel([text_response(draft_json(good))])
    ReportAgent(EgressGate(fake, AuditLog(tmp_path))).generate(*make_results_and_bundle())
    sent = _sent(fake.requests[0])
    assert not [x for x in LABELS if x in sent] and "support_of" not in sent
    body = json.dumps(fake.requests[0].messages) + fake.requests[0].system
    assert '"weak"' in body.replace("\\", "")


@pytest.mark.parametrize("assay", ["wgs", "exome", "panel", "not_stated"])
def test_two_hit_lines_hold_no_label(assay: str) -> None:
    genes = [
        _gene("likely", copies_left=1.0, segment_cn=[(1.0, 0.0)]),
        _gene("two_hits", "PTEN"),
        _gene("possible", "BRCA2"),
        _gene("no_hit", "VHL"),
        _gene("cant_tell", "KDM6A", reason="chromosome_x"),
    ]
    summary, values = build_summary(_with(*genes, assay=assay), Pseudonyms())
    text = "\n".join(summary.two_hit)
    assert _would_be_cut(summary.model_dump()) == []
    for words in ("independent", "their check", "its check", "no label", "carry"):
        assert words not in text, words
    assert "likely: TP53 (one parental copy lost; " in text and "possible: BRCA2" in text
    weak = {i for ids in summary.weak.values() for i in ids}
    assert "twohit:PTEN" in weak and "twohit:BRCA2" not in weak
    assert ("twohit:TP53" in weak) == (assay != "wgs")
    assert values["twohit:PTEN"].labels


def test_analyses_of_every_kind_send_nothing_that_would_be_cut() -> None:
    old = [_ev("8q_gain", "gain", "before", True), _ev("17p_loss", "loss", "before", False)]
    readings = [placed(events=e) for e in (old, [labelled(x) for x in old], old[1:])]
    results = _busy()[0]
    cases = [results, _focal_amp()[0]]
    cases += [results.model_copy(update={"evolution": r}) for r in readings]
    for r in cases:
        assert _would_be_cut(build_summary(r, Pseudonyms())[0].model_dump()) == []
    for r in readings:
        for is_new in (True, False):
            out = Lookups(Pseudonyms()).evolution(r, labelled=is_new)
            assert _would_be_cut(out.model_dump()) == []


# Onca's own sentences


def test_sentences_only_about_support_are_not_sent() -> None:
    data = "Amplified: MYC."
    notes = (
        gene_cn_call_note(),
        NOT_VALIDATED_NOTE,
        OUTSIDE_VALIDATED_INPUT_NOTE,
        OLD_OUTSIDE_VALIDATED_INPUT_NOTE,
    )
    for note in notes:
        assert model_text(data + note) == data
    assert model_text(GAIN_LOST_MARK) == ""


def test_caveats_and_failed_known_biology_checks_are_sent() -> None:
    assert model_text(FAILED_CHECK_NOTE.strip()) == "This result failed a known-biology check."
    caveat = tool_caveat("ploidy")
    assert caveat is not None and model_text(caveat) == caveat
    assert "custom parameters (see the methods)" in model_text(CUSTOM_PARAMS_NOTE)
    assert "CX7 and CX14 are withheld" in model_text(tool_caveat("cin_signatures") or "")


def test_quality_lines_keep_their_meaning_in_words_that_are_not_cut() -> None:
    for text, said in (
        (FAILS_NOTE, "are not fit for instability or evolution conclusions."),
        (QC_NOTE, "Not fit for evolution conclusions (input quality fails)."),
        (PANEL_QC_NOTE, "Not fit for this comparison (input quality fails)."),
        ("Purity is low; copy-number calls are less reliable.", "calls are less certain."),
    ):
        assert model_text(text).endswith(said) and support_words(model_text(text)) is None


def test_evolution_lines_say_what_counts_without_saying_why() -> None:
    counted = _ev("8q_gain", "gain", "before", True)
    lone = ev("17p_loss", "before")
    old, new = placed(events=[counted]), placed(events=[labelled(counted)])
    none = placed(events=[labelled(lone)])
    for r in (old, new):
        assert without_basis(evolution_line(r)).endswith("path (1 of its 1 event counts)")
    if "does not have" in evolution_line(none):
        assert without_basis(evolution_line(none)).endswith("(its 1 event does not count)")


def test_the_entry_on_the_labels_is_sent_without_its_text(tmp_path: Path) -> None:
    session, _ = _chat(tmp_path)
    sent = {e["id"]: e for e in _data(session.system)["glossary"]}
    assert sent["g:validation"]["term"] and sent["g:validation"]["text"] == ""
    assert set(sent) == {e.id for e in load_glossary()}
    assert all(e["text"] for i, e in sent.items() if i != "g:validation")
    # The session keeps the full text for Onca's own answer.
    assert next(e.text for e in session.glossary if e.id == "g:validation")
    assert _would_be_cut([e.model_dump() for e in glossary_for_model(load_glossary())]) == []


def test_labelled_values_still_carry_their_note(tmp_path: Path) -> None:
    text = "8q ({B:evolution.label.8q_gain})."
    reading = placed(events=[labelled(_ev("8q_gain", "gain", "before", True))])
    turn = _evolution_session(tmp_path, {"A": placed(), "B": reading}, text)
    assert "independent evidence: " in " ".join([turn.claims[0].text, *turn.closing]).lower()


UNTESTED = "calculated correctly: not recorded; independent evidence: not tested"
AGREES = "calculated correctly: yes; independent evidence: agrees (GISTIC)"
GENES = ("ERBB2", "HLA-A", "MYC", "PTEN", "RB1", "TP53")


def test_genes_that_share_an_answer_are_one_entry() -> None:
    pairs = [(f"x1:gene_cn.genes.{g}.state", UNTESTED) for g in GENES]
    pairs += [(f"gene:{g}", UNTESTED) for g in GENES] + [("loh.fraction", UNTESTED)]
    assert weak_for_model(pairs) == {
        "not tested": ["x1:gene_cn.genes.*.state", "gene:*", "loh.fraction"]
    }


def test_genes_with_another_answer_are_named_as_exceptions() -> None:
    words = {"ERBB2": AGREES, "MYC": DISAGREES}
    pairs = [(f"gene_cn.genes.{g}.state", words.get(g, UNTESTED)) for g in GENES]
    assert weak_for_model(pairs) == {
        "not tested": ["gene_cn.genes.*.state except ERBB2, MYC"],
        "disagrees": ["gene_cn.genes.MYC.state"],
    }


def test_the_weak_list_is_short_for_a_full_gene_panel() -> None:
    summary, values = build_summary(_busy()[0], Pseudonyms())
    assert sum(k.startswith("gene_cn.genes.") for k in values) > 900
    assert len(json.dumps(summary.weak)) < 1000
    assert "with * for every gene" in LABEL_PROMPT


def test_the_rule_behind_a_call_is_explained_only_when_asked() -> None:
    assert "Explain the why" not in CHAT_SYSTEM
    assert "When the question is about why" in CHAT_SYSTEM
