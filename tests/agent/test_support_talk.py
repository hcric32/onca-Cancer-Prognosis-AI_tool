"""Sentences about how well a result is supported are cut from the model's claims (support
statements, 2026-12-30): Onca states support, not the model. The data beside them stays."""

from __future__ import annotations

from functools import cache
from pathlib import Path

import pytest

from onca.agent.chat import ChatSession
from onca.agent.grounding import (
    OVERSTATED,
    TYPED_ANSWER,
    Claim,
    GroundingContext,
    check_claim,
    ground,
)
from onca.agent.model import text_response
from onca.agent.pseudonyms import Pseudonyms
from onca.agent.report import ground_report, report_context
from onca.agent.summaries import build_summary
from onca.agent.support_talk import cut_support, support_words
from onca.evolution.display import GAIN_TIMING_CAVEAT
from tests.agent.support import answer_json, claim, make_results_and_bundle
from tests.agent.test_compare_chat import _evolution_session
from tests.agent.test_reruns import amp6_session
from tests.agent.test_two_hit_chat import _judge
from tests.evolution.test_display import placed
from tests.evolution.test_display_departures import _reading
from tests.test_findings_display import _busy

PLOIDY, WGII, ALTERED = "ploidy.ploidy", "wgii.wgii", "ploidy.fraction_genome_altered"


@cache
def real_context() -> GroundingContext:
    """The values of a real summary: ploidy (evidence disagrees), wGII (agrees), FGA."""
    pseudonyms = Pseudonyms()
    _, values = build_summary(_busy()[0], pseudonyms)
    return GroundingContext(
        values=values,
        result_refs=pseudonyms.refs,
        glossary_ids=frozenset({"g1"}),
        gene_symbols=frozenset({"MDM2", "PTEN"}),
    )


def real(text: str) -> str:
    """The text with [P], [W] and [F] as the slots of real values."""
    for mark, value_id in (("[P]", PLOIDY), ("[W]", WGII), ("[F]", ALTERED)):
        text = text.replace(mark, f"{{{value_id}}}")
    return text


def said(text: str, *cites: str) -> Claim:
    return Claim(section="answer", kind="observation", text=real(text), citations=list(cites))


SUPPORT = [
    # false of these values
    "With a wGII of [W], the gain timing is supported by independent evidence.",
    "Deep-deletion calls are supported by independent evidence.",
    "Ploidy [P] is confirmed by ABSOLUTE.",
    "Ploidy [P] is supported in different tumours.",
    "There is strong independent evidence for ploidy [P].",
    "Independent methods agree with ploidy [P].",
    "Ploidy [P] is, not surprisingly, validated.",
    "Ploidy [P] is, not unexpectedly, supported by independent evidence.",
    "Ploidy is supported by independent evidence.",
    "wGII [W] is not supported by independent evidence. Ploidy [P] is.",
    "wGII [W] is supported by independent evidence. So is ploidy [P].",
    "It is not known whether doubling came first but ploidy [P] is supported by independent "
    "evidence.",
    "Independent evidence agreed with ploidy [P].",
    "Ploidy [P] is consistent with independent evidence.",
    # true of them, and still Onca's to say
    "Independent evidence agrees with wGII [W], only in tumours where ASCAT and ABSOLUTE agree on "
    "genome doubling.",
    "Ploidy [P] was calculated correctly, but ABSOLUTE disagrees, often on genome doubling.",
    "The share of the genome altered is supported by independent evidence.",
    "Independent evidence agrees with wGII [W].",
]


@pytest.mark.parametrize("text", SUPPORT)
def test_statements_of_support_are_cut_whole(text: str) -> None:
    assert cut_support(real(text))[0] == ""
    one = said(text, PLOIDY, WGII)
    rendered, [removed] = ground([one], real_context())
    assert rendered == [] and removed.claim is one and removed.reason == OVERSTATED
    assert removed.detail
    assert check_claim(one, real_context()) == OVERSTATED


@pytest.mark.parametrize(
    "text",
    [
        "The gain is supported by the segment on 8q.",
        "This cannot be confirmed from these inputs.",
        "An only-in verdict does not prove the change is absent.",
        "ASCAT and ABSOLUTE disagree on doubling for a minority of tumours.",
        "A chromosome-only re-run is not supported.",
        "Ploidy is [P]. wGII is [W].",
    ],
)
def test_ordinary_uses_stay_whole(text: str) -> None:
    assert cut_support(real(text)) == (real(text), [])
    assert support_words(real(text)) is None


@pytest.mark.parametrize(
    ("text", "stays", "gone"),
    [
        (
            "MDM2 has {a} copies. The method is not validated.",
            "MDM2 has {a} copies.",
            ["The method is not validated."],
        ),
        # what leans on a cut sentence goes with it, as does one that opens with a pronoun
        (
            "The gene method is not validated. It labels PTEN as deeply deleted.",
            "",
            ["The gene method is not validated.", "It labels PTEN as deeply deleted."],
        ),
        (
            "wGII {w} is validated. So is ploidy. MDM2 is amplified.",
            "MDM2 is amplified.",
            ["wGII {w} is validated.", "So is ploidy."],
        ),
    ],
)
def test_only_support_and_what_leans_on_it_is_cut(text: str, stays: str, gone: list[str]) -> None:
    assert cut_support(text) == (stays, gone)


def test_the_full_stop_inside_a_slot_ends_nothing() -> None:
    text = real("ABSOLUTE gives a ploidy close to [P], in agreement.")
    assert cut_support(text) == ("", [text])


def test_a_partly_cut_claim_is_kept_with_its_citations() -> None:
    one = said("Ploidy is [P]. This is not validated. wGII is [W].", PLOIDY, WGII)
    [kept], [removed] = ground([one], real_context())
    ploidy, wgii = (real_context().values[i].display for i in (PLOIDY, WGII))
    assert f"Ploidy is {ploidy}" in kept.text and f"wGII is {wgii}" in kept.text
    assert "not validated" not in kept.text and kept.citations == [PLOIDY, WGII]
    assert removed.claim.text == "This is not validated." and removed.reason == OVERSTATED
    assert removed.claim is not one  # callers drop a claim that is itself in `removed`
    assert check_claim(one, real_context()) is None


def test_what_stays_is_still_checked() -> None:
    one = said("Ploidy is 9.9. This is not validated.", PLOIDY)
    rendered, [removed] = ground([one], real_context())
    assert rendered == [] and removed.claim is one
    assert removed.reason == "number not inserted by Onca"


def test_a_cut_does_not_hide_a_typed_two_hit_answer() -> None:
    """The cut sentence names the gene that the next one speaks of."""
    assert _judge("The check of TP53 is not validated. Both of its copies are hit.") == TYPED_ANSWER


def _ask(tmp_path: Path, *claims: dict) -> tuple[ChatSession, object]:
    session, _ = amp6_session(tmp_path, [text_response(answer_json(*claims))])
    return session, session.ask("What is the ploidy?")


def test_chat_keeps_the_rest_of_the_answer(tmp_path: Path) -> None:
    text = real("Ploidy is [P]. Ploidy is not validated.")
    _, turn = _ask(tmp_path, claim(text, [PLOIDY]))
    assert len(turn.claims) == 1 and turn.claims[0].text.startswith("Ploidy is ")
    assert [r.claim.text for r in turn.removed] == ["Ploidy is not validated."]


def test_chat_notes_follow_only_the_values_that_stay(tmp_path: Path) -> None:
    readings = {"A": placed(), "B": _reading()}
    slot = "{B:evolution.departure.8q_gain}"
    kept = f"8q ({slot}). This is not validated."
    turn = _evolution_session(tmp_path / "kept", readings, kept)
    assert len(turn.claims) == len(turn.removed) == 1
    assert turn.closing.count(GAIN_TIMING_CAVEAT) == 1
    cut = f"The tumours differ. The timing of 8q ({slot}) is not validated."
    turn = _evolution_session(tmp_path / "cut", readings, cut)
    assert [c.text for c in turn.claims] == ["The tumours differ."] and len(turn.removed) == 1
    assert GAIN_TIMING_CAVEAT not in turn.closing


def test_report_keeps_the_rest_of_the_claim() -> None:
    _, _, ctx = report_context(*make_results_and_bundle())
    text = real("Ploidy is [P]. Ploidy is confirmed by ABSOLUTE.")
    one = Claim(section="summary", kind="observation", text=text, citations=[PLOIDY, "ploidy"])
    [kept], [removed] = ground_report([one], ctx)
    assert kept.text.startswith("Ploidy is ") and "confirmed" not in kept.text
    assert removed.reason == OVERSTATED
