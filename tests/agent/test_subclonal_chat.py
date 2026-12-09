"""Subclonal evidence in the chat: values travel only as slots; POLICY is unchanged."""

from __future__ import annotations

import re

from onca import subclonal_display as sd
from onca.agent.glossary import glossary_ids
from onca.agent.grounding import NUMBER_WORDS, Claim, GroundingContext, check_claim
from onca.agent.pseudonyms import Pseudonyms
from onca.agent.summaries import build_summary
from onca.results import AnalysisResults
from onca.subclonal import evidence as ev
from tests.test_subclonal_display import _ev, _results

SLOT = re.compile(r"\{[^{}]*\}")


def _summary(subclonal: ev.SubclonalEvidence | None, given: bool | None):  # type: ignore[no-untyped-def]
    results: AnalysisResults = _results(subclonal, given)
    return build_summary(results, Pseudonyms())


def _ctx(values) -> GroundingContext:  # type: ignore[no-untyped-def]
    return GroundingContext(
        values=values,
        result_refs=frozenset(),
        glossary_ids=frozenset(),
        gene_symbols=frozenset(),
        ref_status={},
    )


def _claim(text: str) -> Claim:
    return Claim(section="summary", kind="observation", text=text, citations=["subclonal:answer"])


def test_values_are_slots_only() -> None:
    summary, values = _summary(_ev("yes", validated=True, clonal_fraction_validated=True), True)
    assert values["subclonal:answer"].display == "yes"
    assert values["subclonal:clonal_fraction"].display.startswith("0.62")
    assert values["subclonal:nrpcc"].display == "18"
    assert values["subclonal:n_snvs"].display == "3412"
    assert all(values[k].validated for k in values if k.startswith("subclonal:"))
    assert summary.subclonal
    text = " ".join(summary.subclonal)
    assert "{subclonal:n_snvs}" in text and "{subclonal:answer}" in text
    assert not re.search(r"\d", SLOT.sub("", text))
    for shown in ("3412", "0.62", "18"):
        assert shown not in text
    nv = _summary(_ev("no", validated=False), True)[1]
    assert not nv["subclonal:answer"].validated


def test_no_positions_in_payload() -> None:
    e = _ev("yes", notes=["chr7:55191822 dropped"])
    summary, _ = _summary(e, True)
    sent = summary.model_dump_json()
    assert "55191822" not in sent and "chr7" not in sent
    assert "snv_ccfs" not in sent and "0.95" not in sent


def test_refusal_reason_in_lines() -> None:
    e = _ev(
        "not_enough_data",
        reasons=[ev.reason_few_snvs(41, 100), ev.reason_low_depth(4.2, 10), ev.REASON_COLLAPSE],
        n_snvs=41,
        nrpcc=4.2,
    )
    summary, values = _summary(e, True)
    assert summary.subclonal[0] == sd.REFUSAL_HEADING
    assert "Too few SNVs to judge." in summary.subclonal
    assert "Read depth is too low to judge." in summary.subclonal
    assert ev.REASON_COLLAPSE in summary.subclonal
    assert not re.search(r"\d", " ".join(summary.subclonal))
    assert values["subclonal:answer"].display == "not enough data"
    assert "subclonal:clonal_fraction" not in values


def test_no_values_without_evidence() -> None:
    for given, line in ((None, sd.NOT_AVAILABLE_OLD), (False, sd.NO_MUTATIONS)):
        summary, values = _summary(None, given)
        assert summary.subclonal == [line]
        assert not any(k.startswith("subclonal:") for k in values)


def test_glossary_entries() -> None:
    assert {"g:subclonal_evidence", "g:nrpcc"} <= glossary_ids()


def test_clone_count_claim_removed() -> None:
    _, values = _summary(_ev("yes"), True)
    got = check_claim(_claim("There are two clones."), _ctx(values))
    assert got == NUMBER_WORDS


def test_policy_blocks_outlook_with_subclonal() -> None:
    _, values = _summary(_ev("yes"), True)
    got = check_claim(_claim("A subclonal population means a poor outlook."), _ctx(values))
    assert got is not None and got.startswith("outside Onca's scope")


def test_clonal_fraction_value_uses_its_own_flag() -> None:
    _, values = _summary(_ev("yes", validated=True, clonal_fraction_validated=False), True)
    assert values["subclonal:answer"].validated
    assert values["subclonal:nrpcc"].validated and values["subclonal:n_snvs"].validated
    assert not values["subclonal:clonal_fraction"].validated
    _, values = _summary(_ev("yes", validated=True, clonal_fraction_validated=True), True)
    assert values["subclonal:clonal_fraction"].validated


def test_compare_chat_leaves_out_subclonal() -> None:
    import inspect

    from onca.agent import compare_chat

    summary, values = build_summary(_results(_ev("yes"), True), Pseudonyms(), subclonal=False)
    assert summary.subclonal == []
    assert not any("subclonal:" in vid for vid in values)
    src = inspect.getsource(compare_chat)
    calls = src.count("build_summary(")
    assert calls >= 1 and calls == src.count("subclonal=False")


def test_glossary_nrpcc_plain_definition() -> None:
    from onca.agent.glossary import load_glossary

    text = next(e for e in load_glossary() if e.id == "g:nrpcc").text
    assert "per copy of a chromosome" in text and "purity" in text and "ploidy" in text
    assert "clone" not in text.lower() and "outlook" not in text.lower()
