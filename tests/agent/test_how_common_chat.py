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
    SHARE_WORDED,
    Claim,
    GroundingContext,
    check_claim,
    has_model_number,
    panel_symbols,
    support_record,
)
from onca.agent.model import FakeModel
from onca.agent.pseudonyms import Pseudonyms
from onca.agent.report import REPORT_SYSTEM, report_context
from onca.agent.summaries import build_summary
from onca.evidence.model import EvidenceBundle
from onca.how_common import ArmShare
from onca.how_common_display import NOT_RUN, model_words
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
    assert ours["howcommon:1q_gain"].display == (
        "67%, 133 of 198 non-doubled TCGA LIHC tumours, 95% range 60-73%"
    )
    assert "independent evidence: not tested" in ours["howcommon:1q_gain"].labels


@pytest.mark.parametrize(
    "text",
    [
        "Among those tumours, gain of 1q ({howcommon:1q_gain}) is recorded.",
        "1q gain ({howcommon:1q_gain}) and 17p loss ({howcommon:17p_loss}) are both recorded.",
        "17p is lost in {howcommon:17p_loss} of the type.",
        "Chromosome arm 1q is gained here, and that change is seen in {howcommon:1q_gain} .",
        "1q gain ({howcommon:1q_gain}) is recorded and 17p is lost ({aneuploidy.calls.17p}).",
        "Gain of 1q ({howcommon:1q_gain}) is by average; Onca's call is neither gain nor loss.",
        "Gain of 1q ({howcommon:1q_gain}) is by average, but the call is neither gain nor loss.",
        "17p is lost ({aneuploidy.calls.17p}) and 1q gain ({howcommon:1q_gain}) is recorded.",
        "Gain of 1q, with ploidy {ploidy.ploidy} , is seen in {howcommon:1q_gain} .",
        "This tumour has 1q gain and 17p loss. Gain of 1q is seen in {howcommon:1q_gain} .",
        "1q gain is seen in {howcommon:1q_gain} of tumours and 17p loss in {howcommon:17p_loss} .",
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
        "8q gain and 1q gain are both seen in {howcommon:1q_gain} .",
        "Gain of 1q and chromosome 8 ({howcommon:1q_gain}) is recorded.",
        "MYC gain, on 1q, is seen in {howcommon:1q_gain} .",
        "This tumour has 1q gain; {howcommon:1q_gain} of those tumours have 8q gain.",
        "This tumour has 1q gain; {howcommon:1q_gain} of those tumours have 1q loss.",
        "1q gain is seen in {howcommon:1q_gain} of tumours, as is 8q gain.",
        "1q gain is in {howcommon:1q_gain} of tumours, as is 17p loss ({aneuploidy.calls.17p}).",
        "Gain of 1q ({howcommon:1q_gain}) and gain of 8q are each seen in that share.",
        "1q gain ({howcommon:1q_gain}) and 17p loss ({howcommon:1q_gain}) are recorded.",
    ],
)
def test_a_share_beside_another_change_is_removed(text: str) -> None:
    assert _why(text) == SHARE_MISPLACED


@pytest.mark.parametrize(
    "word", ["typical", "common", "rare", "uncommon", "frequently seen", "the rarest", "widespread"]
)
def test_a_share_is_never_put_into_words(word: str) -> None:
    assert _why(f"Gain of 1q ({{howcommon:1q_gain}}) is {word} here.") == SHARE_WORDED


def test_saying_how_common_a_change_is_stays() -> None:
    assert _why("How common 1q gain is: {howcommon:1q_gain} .") is None


def test_a_rating_after_not_say_whether_is_removed() -> None:
    text = "Onca does not say whether it matters, but gain of 1q ({howcommon:1q_gain}) is common."
    assert _why(text) == SHARE_WORDED


def test_words_that_do_not_rate_the_change_stay() -> None:
    assert _why("Both have gain of 1q ({howcommon:1q_gain}) in common.") is None
    assert _why("Onca does not say whether gain of 1q ({howcommon:1q_gain}) is typical.") is None


def test_two_compared_tumours_can_share_one_change() -> None:
    values = {"t.A": VALUES["howcommon:1q_gain"], "t.B": VALUES["howcommon:1q_gain"]}
    for t in ("A:", "B:"):
        values |= build_summary(RESULTS, Pseudonyms(), id_prefix=t)[1]
    ctx = GroundingContext(
        values=values,
        result_refs=frozenset(),
        glossary_ids=frozenset(),
        gene_symbols=panel_symbols(),
    )
    one = "Gain of 1q in {t.A} ({A:howcommon:1q_gain})"
    for text, why in (
        (f"{one} is recorded.", None),
        (f"{one} and {{t.B}} ({{B:howcommon:1q_gain}}).", None),
        (f"{one} and {{t.B}} ({{B:howcommon:17p_loss}}).", SHARE_MISPLACED),
    ):
        claim = Claim(
            section="answer", kind="observation", text=text, citations=["A:howcommon:1q_gain"]
        )
        assert check_claim(claim, ctx) == why, text


def test_the_report_model_is_not_sent_the_shares() -> None:
    summary, _, ctx = report_context(RESULTS, EvidenceBundle.model_construct(findings=[]))
    assert summary.how_common == []
    assert not any("howcommon:" in v for v in ctx.values)
    assert "howcommon" not in REPORT_SYSTEM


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


def test_a_doubled_tumour_sends_nothing_and_an_old_analysis_says_why() -> None:
    doubled = analyse(profile_with({}, base=(4.0, 2.0, 2.0)))
    old = RESULTS.model_copy(update={"how_common": None})
    assert build_summary(doubled, Pseudonyms())[0].how_common == []
    assert NOT_RUN in " ".join(build_summary(old, Pseudonyms())[0].how_common)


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


def test_a_rerun_on_some_chromosomes_of_a_doubled_tumour_stays_doubled(tmp_path: Path) -> None:
    whole = profile_with({}, base=(4.0, 2.0, 2.0))
    doubled = analyse(whole)
    gate = EgressGate(FakeModel([]), AuditLog(tmp_path / "audit"))
    results, _ = ChatSession(doubled, gate, profile=whole)._run_with_timeout(
        derive_profile(whole, ["1", "2"], None),
        [t for t in default_tools(FakeBackend()) if t.name in ("ploidy", "wgd", "aneuploidy")],
        None,
        {},
        cancer_type="LIHC",
        original=doubled,
        keep_quality=True,
    )
    assert results.how_common is not None and results.how_common.status == "doubled"
