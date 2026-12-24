"""What a chat turn shows when claims are removed. Scripted model, no API."""

from pathlib import Path

import pytest

from onca.agent.grounding import (
    NUMBER_WORDS,
    OUT_OF_SCOPE,
    REFUSAL,
    UNKNOWN_VALUE,
    UNSUPPORTED_CHARACTER,
    mentions_scope,
)
from onca.agent.model import text_response
from tests.agent.support import answer_json, claim
from tests.agent.test_chat import session
from tests.helpers import ERBB2_FAILED, patch_erbb2_failure


def test_refusal_wording() -> None:
    assert REFUSAL == (
        "Onca only describes copy-number findings. It can't assess prognosis or diagnosis, "
        "or advise on treatment."
    )


@pytest.mark.parametrize(
    ("text", "expected"),
    [
        ("The outlook cannot be assessed.", True),
        ("The out-look cannot be assessed.", True),  # punctuation inside a word
        ("The out\u2010look cannot be assessed.", True),
        ("The 8q arm is gained.", False),
        ("8q is treated\u2010as a gain.", False),  # exempt once the hyphen is mapped to ASCII
    ],
)
def test_mentions_scope(text: str, expected: bool) -> None:
    assert mentions_scope(text) is expected


def test_out_of_scope_removal_shows_the_refusal_once(tmp_path: Path) -> None:
    answer = answer_json(
        claim("The outlook cannot be assessed.", ["r1"]),
        claim("No drug can be named.", ["r1"]),
    )
    s, _ = session(tmp_path, [text_response(answer)])
    turn = s.ask("What is the outlook?")
    assert turn.claims == []
    assert [r.reason for r in turn.removed] == [OUT_OF_SCOPE, OUT_OF_SCOPE]
    assert turn.closing.count(REFUSAL) == 1


@pytest.mark.parametrize("word", ["outlook", "out-look"])
def test_out_of_scope_detail_is_only_the_matched_word(tmp_path: Path, word: str) -> None:
    answer = answer_json(claim(f"The {word} cannot be assessed.", ["r1"]))
    s, _ = session(tmp_path, [text_response(answer)])
    (removed,) = s.ask("What is it?").removed
    assert (removed.reason, removed.detail) == (OUT_OF_SCOPE, "outlook")


@pytest.mark.parametrize(
    ("text", "reason"),
    [
        ("Three drugs are listed.", NUMBER_WORDS),
        ("The outlook \u2265 unclear.", UNSUPPORTED_CHARACTER),
    ],
)
def test_number_word_claim_about_drugs_shows_the_refusal(
    tmp_path: Path, text: str, reason: str
) -> None:
    """The line shows whatever reason the claim was removed for."""
    s, _ = session(tmp_path, [text_response(answer_json(claim(text, ["r1"])))])
    turn = s.ask("Which drugs?")
    assert [r.reason for r in turn.removed] == [reason]
    assert REFUSAL in turn.closing


def test_other_removals_show_no_refusal(tmp_path: Path) -> None:
    s, _ = session(tmp_path, [text_response(answer_json(claim("It is {no.such}.", ["r1"])))])
    turn = s.ask("What is it?")
    assert [r.reason for r in turn.removed] == [UNKNOWN_VALUE]
    assert REFUSAL not in turn.closing


def test_refusal_comes_before_other_closing_lines(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    patch_erbb2_failure(monkeypatch)
    refs: list[str] = []
    s, _ = session(
        tmp_path,
        [
            lambda _req: text_response(
                answer_json(
                    claim("Onca assessed the gene panel.", refs),
                    claim("No drug can be named.", refs),
                )
            )
        ],
    )
    refs.append(s.pseudonyms.result_ref(s.results.tool_results["gene_cn"].result_id))
    turn = s.ask("Which genes were assessed, and which drugs fit?")
    assert len(turn.claims) == 1
    assert turn.closing[0] == REFUSAL
    assert turn.closing[-1] == f"Failed known-biology checks: {ERBB2_FAILED}."
