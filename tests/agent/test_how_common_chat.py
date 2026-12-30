"""The chat's use of the comparison with non-doubled TCGA tumours."""

from __future__ import annotations

import re
from pathlib import Path

import pytest

from onca.agent.audit import AuditLog
from onca.agent.chat import CHAT_SYSTEM, ChatSession, derive_profile
from onca.agent.egress import EgressGate
from onca.agent.glossary import load_glossary
from onca.agent.grounding import (
    SHARE_MISPLACED,
    Claim,
    GroundingContext,
    check_claim,
    has_model_number,
    panel_symbols,
    support_record,
)
from onca.agent.model import FakeModel
from onca.agent.pseudonyms import Pseudonyms
from onca.agent.summaries import build_summary
from onca.how_common import ArmShare
from onca.how_common_display import model_words
from onca.tools.registry import default_tools
from tests.test_cin_signatures import FakeBackend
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


@pytest.mark.parametrize(
    "text",
    [
        "Among those tumours, gain of 1q ({howcommon:1q_gain}) is recorded.",
        "1q gain ({howcommon:1q_gain}) and 17p loss ({howcommon:17p_loss}) are both recorded.",
        "17p is lost in {howcommon:17p_loss} of the type.",
        "Chromosome arm 1q is gained here, and that change is seen in {howcommon:1q_gain} .",
    ],
)
def test_a_share_beside_its_own_change_stays(text: str) -> None:
    assert _why(text) is None


@pytest.mark.parametrize(
    "text",
    [
        "Gain of 8q ({howcommon:1q_gain}) is recorded.",
        "Loss of 1q ({howcommon:1q_gain}) is recorded.",
        "Gain of 1q and 8q ({howcommon:1q_gain}) is recorded.",
        "Gain of 8q and 1q ({howcommon:1q_gain}) is recorded.",
        "The 1q arm ({howcommon:1q_gain}) stands out.",  # gain or loss?
        "In {howcommon:1q_gain} of tumours, 1q is gained.",
        "1q gain ({howcommon:1q_gain}) and 8q loss ({howcommon:17p_loss}) are recorded.",
    ],
)
def test_a_share_beside_another_change_is_removed(text: str) -> None:
    assert _why(text) == SHARE_MISPLACED


def test_the_rule_covers_reruns_and_compared_tumours() -> None:
    _, values = build_summary(RESULTS, Pseudonyms(), id_prefix="x1:", exploratory=True)
    ctx = GroundingContext(
        values=values,
        result_refs=frozenset(),
        glossary_ids=frozenset(),
        gene_symbols=panel_symbols(),
    )
    cite = ["x1:howcommon:1q_gain"]
    for word, why in (("Gain", None), ("Loss", SHARE_MISPLACED)):
        text = f"{word} of 1q ({{x1:howcommon:1q_gain}}) is recorded."
        claim = Claim(section="answer", kind="observation", text=text, citations=cite)
        assert check_claim(claim, ctx) == why


def test_the_model_is_told_what_the_table_leaves_out() -> None:
    rows = [ArmShare(arm="1q", change="gain", copies=2.6, k=1, n=2, onca_call="not_called")]
    shares = RESULTS.how_common
    assert shares is not None
    for status, kept in (("shown", rows), ("no_change", [])):
        h = shares.model_copy(
            update={"status": status, "rows": kept, "only_onca_call": ["16p loss"]}
            | {"not_covered": ["9p"]}
        )
        words = " ".join(model_words(h))
        assert "16p loss" in words and "9p" in words and not has_model_number(words)
        assert ("1q gain: no call" in words) is (status == "shown")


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
    assert "Never call a change typical, usual, common, uncommon or rare" in text
    assert "copy number alone can't show which change came first" in text


def test_a_rerun_with_another_ploidy_compares_again() -> None:
    profile = profile_with({"1q": GAIN}).model_copy(update={"ploidy": 1.4})
    again = analyse(profile).how_common
    assert again is not None and (again.status, again.rows) == (
        "qc_failed",
        [],
    )  # an impossible fit


def test_a_rerun_on_some_tools_or_chromosomes_says_why(tmp_path: Path) -> None:
    profile = profile_with({"1q": GAIN})
    gate = EgressGate(FakeModel([]), AuditLog(tmp_path / "audit"))
    chat = ChatSession(RESULTS, gate, profile=profile)
    part = derive_profile(profile, ["1", "2"], None)
    for name, prof, tools, keep, status in (
        ("no doubling", profile, ("ploidy", "aneuploidy"), False, "not_run"),
        ("no arms", profile, ("ploidy", "wgd"), False, "not_run"),
        ("part", part, ("ploidy", "wgd", "aneuploidy"), True, "partial"),
        ("all", profile, ("ploidy", "wgd", "aneuploidy"), False, "shown"),
    ):
        results, _ = chat._run_with_timeout(
            prof,
            [t for t in default_tools(FakeBackend()) if t.name in tools],
            None,
            {},
            cancer_type="LIHC",
            original=RESULTS,
            keep_quality=keep,
        )
        h = results.how_common
        assert h is not None and h.status == status, name
        assert bool(h.rows) is (status == "shown")
