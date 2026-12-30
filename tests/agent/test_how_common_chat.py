"""The chat's use of the comparison with non-doubled TCGA tumours."""

from __future__ import annotations

import re

import pytest

from onca.agent.chat import CHAT_SYSTEM
from onca.agent.glossary import load_glossary
from onca.agent.grounding import (
    DETACHED_LABEL,
    Claim,
    GroundingContext,
    check_claim,
    has_model_number,
    panel_symbols,
    support_record,
)
from onca.agent.pseudonyms import Pseudonyms
from onca.agent.summaries import build_summary
from tests.test_how_common import GAIN, LOSS, analyse, profile_with

RESULTS = analyse(profile_with({"1q": GAIN, "17p": LOSS}, label="PATIENT-7"))
SUMMARY, VALUES = build_summary(RESULTS, Pseudonyms())


def _why(text: str) -> str | None:
    ids = re.findall(r"\{(.+?)\}", text)
    ctx = GroundingContext(
        values=VALUES,
        result_refs=frozenset({"r1"}),
        glossary_ids=frozenset(),
        gene_symbols=panel_symbols(),
    )
    return check_claim(Claim(section="answer", kind="observation", text=text, citations=ids), ctx)


def test_only_this_tumours_changes_are_values() -> None:
    ours = {k: v for k, v in VALUES.items() if k.startswith("howcommon:")}
    assert set(ours) == {"howcommon:1q_gain", "howcommon:17p_loss"}
    assert ours["howcommon:1q_gain"].display == "67%, 133 of 198 tumours, 95% range 60-73%"
    assert "independent evidence: not tested" in ours["howcommon:1q_gain"].labels


def test_a_share_stays_with_its_own_arm() -> None:
    good = "In non-doubled TCGA tumours of the type, gain of 1q ({howcommon:1q_gain}) is recorded."
    assert _why(good) is None
    assert _why(good.replace("of 1q (", "of 8q (")) == DETACHED_LABEL


def test_what_is_sent_holds_no_number_and_no_name() -> None:
    assert SUMMARY.how_common and not any(has_model_number(x) for x in SUMMARY.how_common)
    assert "PATIENT-7" not in SUMMARY.model_dump_json()


@pytest.mark.parametrize("cancer_type", ["ACC", "my own type", None])
def test_other_cases_give_a_reason_and_no_values(cancer_type: str | None) -> None:
    summary, values = build_summary(analyse(profile_with({"1q": GAIN}), cancer_type), Pseudonyms())
    assert not any(k.startswith("howcommon:") for k in values)
    assert len(summary.how_common) == 1 and not has_model_number(summary.how_common[0])
    assert "my own type" not in summary.model_dump_json()


def test_doubled_and_old_analyses_send_nothing() -> None:
    doubled = analyse(profile_with({}, base=(4.0, 2.0, 2.0)))
    old = RESULTS.model_copy(update={"how_common": None})
    assert [build_summary(r, Pseudonyms())[0].how_common for r in (doubled, old)] == [[], []]


def test_asked_for_its_support_onca_prints_its_record() -> None:
    ctx = GroundingContext(
        values=VALUES, result_refs=frozenset(), glossary_ids=frozenset(), gene_symbols=frozenset()
    )
    assert "independent evidence: not tested" in " ".join(
        str(x) for x in support_record(["howcommon:1q_gain"], ctx, load_glossary())
    )


def test_the_chat_is_told_what_a_share_is() -> None:
    text = " ".join(CHAT_SYSTEM.split())
    assert "never an order, a chance or a prediction" in text
    assert "only when the question asks how common" in text


def test_a_rerun_with_another_ploidy_compares_again() -> None:
    profile = profile_with({"1q": GAIN}).model_copy(update={"ploidy": 1.4})
    again = analyse(profile).how_common
    assert again is not None and again.status != "shown" and again.rows == []
