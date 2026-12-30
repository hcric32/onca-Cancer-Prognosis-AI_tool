"""Fixes from the paired review of the support statements (2026-12-30), on real values."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pytest

from onca.agent.chat import TurnResult
from onca.agent.summaries import LABEL_PROMPT
from onca.agent.support_talk import cut_support, support_words
from onca.evolution.display import GAIN_TIMING_CAVEAT
from onca.evolution.model import PathEvent
from onca.results import AnalysisResults
from onca.two_hit_display import NARROW
from onca.validation_wording import LABELS_SCOPE, PREDATES_LABELS, PREDATES_SOME, RECORD_HEADING
from tests.agent.support import claim
from tests.agent.test_evolution_chat import OLD_RESULTS, with_reading
from tests.agent.test_support_of import _answer, _ask, _chat, _record
from tests.agent.test_support_talk import real
from tests.agent.test_two_hit_chat import _block
from tests.agent.test_two_hit_chat import _session as two_hit_session
from tests.helpers import ERBB2_FAILED, patch_erbb2_failure
from tests.test_findings_display import _focal_amp
from tests.test_two_hit_display import _gene, _one_of_each

NO_BADGE = "this answer carries no label; that does not mean that it passed a check."
CHECK = "Tumour suppressor check"


@pytest.mark.parametrize(
    ("text", "stays"),
    [
        ("wGII is [W]. The ploidy is not validated. It is [P].", "wGII is [W]."),
        ("TP53 is neutral. MYC is not validated. It is amplified.", "TP53 is neutral."),
        ("wGII is [W]. Ploidy is validated. Both are high. They fit.", "wGII is [W]."),
        ("Ploidy is validated. Its value is [P]. MDM2 is amplified.", "MDM2 is amplified."),
        ("TP53 is neutral. MYC is not validated. However, it is amplified.", "TP53 is neutral."),
        # no sentence was cut before the pronoun
        ("wGII is [W]. It is high.", "wGII is [W]. It is high."),
    ],
)
def test_a_pronoun_after_a_cut_goes_too(text: str, stays: str) -> None:
    assert cut_support(real(text))[0] == real(stays)


@pytest.mark.parametrize(
    "stays",
    [
        "As wGII is [W], much of the genome is gained.",
        "So much of the genome is gained.",
        "As a result, 8q is gained.",
    ],
)
def test_so_and_as_lean_only_before_a_verb(stays: str) -> None:
    assert cut_support(real(f"The ploidy is not validated. {stays}"))[0] == real(stays)
    for lean in ("So is ploidy.", "As does ploidy [P].", "Neither is the ploidy."):
        assert cut_support(real(f"wGII is not validated. {lean}"))[0] == ""


@pytest.mark.parametrize(
    "text",
    [
        "The amplification is supported by the segment data on 8q.",
        "The evidence here is consistent with a focal amplification.",
        "The evidence for TP53 supports one parental copy lost.",
        "Another method is needed to confirm this.",
        "This cannot be confirmed without another method.",
        "If the supplied purity is correct, one copy is left.",
        "ASCAT and ABSOLUTE disagree on doubling for a minority of tumours.",
        "Several arms are gained, e.g. 8q.",
        "The other tumour matches it on 8q.",
    ],
)
def test_interpretation_stays(text: str) -> None:
    assert cut_support(text) == (text, [])


@pytest.mark.parametrize(
    "text",
    [
        "Other programs agree with the ploidy of [P].",
        "Other programs confirm the ploidy of [P].",
        "Other methods confirm this.",
        "Other callers agree with this ploidy.",
        "Another data set does not support it.",
        "The ploidy is consistent with other methods.",
        "The amplification is supported by data from other studies.",
        "The evidence agrees with ploidy [P].",
        "The ploidy of [P] is supported by published data.",
        "This ploidy is backed by TCGA data.",
        "You can trust the ploidy of [P].",
        "The ploidy of [P] is accurate.",
        "The ploidy is correct.",
        "You can be confident in this ploidy.",
        "This ploidy is accurate and robust.",
        "This ploidy is not robust.",
    ],
)
def test_ordinary_ways_of_vouching_are_cut(text: str) -> None:
    assert support_words(real(text)) is not None


def test_an_abbreviation_ends_no_sentence() -> None:
    text = "wGII is high. Several arms are gained, e.g. 8q, which is not validated."
    assert cut_support(text)[0] == "wGII is high."


def _genes(tmp_path: Path, asked: list[str], *claims: dict[str, Any]) -> TurnResult:
    return _ask(tmp_path, asked, *claims, results=_focal_amp()[0])


def test_the_whole_gene_result_keeps_its_note_when_one_gene_is_recorded(tmp_path: Path) -> None:
    session, _ = _chat(tmp_path / "s", results=_focal_amp()[0])
    [ref] = [i for i, r in session._context().ref_status.items() if "call type" in r.status]
    turn = _genes(tmp_path, ["gene_cn.genes.VEGFA.state"], claim("A gene is lost.", [ref]))
    assert any("ndependent evidence: differs by call type - " in x for x in turn.closing)


def test_a_gene_behind_others_keeps_its_note(tmp_path: Path) -> None:
    session, _ = _chat(tmp_path / "s")
    lines = _record(_ask(tmp_path / "r", ["r4"]))[:-1]
    # the first line with a cut list whose label is a weak one
    line = next(x for x in lines if " others: " in x and "evidence: agrees" not in x)
    named, _, label = line.partition(" others: ")
    shown = named.rpartition(" and ")[0].rpartition(": ")[2].split(", ")
    genes = {
        v.name.rpartition(": ")[2]: i
        for i, v in session.values.items()
        if v.status == label.removesuffix(".") and i.startswith("gene_cn.genes.")
    }
    behind = [g for g in genes if g not in shown]
    assert len(shown) == 10 and behind
    for gene, has_note in ((shown[0], False), (behind[0], True)):
        c = claim(f"{gene} is {{{genes[gene]}}}.", [genes[gene]])
        turn = _ask(tmp_path / gene, ["r4"], c)
        assert ("(independent evidence: " in turn.claims[0].text) is has_note, gene
    # Asked about by name as well, it has a line of its own.
    asked = _record(_ask(tmp_path / "both", ["r4", genes[behind[0]]]))
    assert any(f": {behind[0]}: " in x for x in asked)


def _two_hit(tmp_path: Path, asked: list[str], *genes: Any, assay: str = "wgs") -> list[str]:
    session, _ = two_hit_session(tmp_path, _block(*genes, assay=assay), _answer(asked))
    return session.ask("Can I trust it?").closing


def test_an_answer_without_a_label_says_so(tmp_path: Path) -> None:
    asked = ["twohit:RB1", "twohit:PTEN", "twohit:count:no_hit"]
    assert _two_hit(tmp_path, asked, *_one_of_each()) == [
        f"{RECORD_HEADING} {CHECK}: RB1 (one hit): {NO_BADGE}",
        f"{CHECK}: PTEN (uncertain): {NO_BADGE}",
        f"{CHECK}: number of genes, no hit found (1): {NO_BADGE}",
    ]
    assert "A result that is not in `weak` is not therefore supported." in " ".join(
        LABEL_PROMPT.split()
    )


def test_the_supported_tp53_case_comes_with_its_limits(tmp_path: Path) -> None:
    tp53 = _gene(copies_left=1.0, segment_cn=[(1.0, 0.0)])
    line, narrow, scope = _two_hit(tmp_path / "a", ["twohit:TP53"], tp53)
    assert line.startswith(f"{RECORD_HEADING} {CHECK}: TP53: calculated correctly: ")
    assert (narrow, scope) == (NARROW, LABELS_SCOPE)
    assert NARROW not in _two_hit(tmp_path / "b", ["twohit:TP53"], tp53, assay="exome")


def test_genes_whose_labels_differ_are_listed(tmp_path: Path) -> None:
    tp53 = _gene(copies_left=1.0, segment_cn=[(1.0, 0.0)])
    lines = _two_hit(tmp_path, ["twohit:count:likely"], tp53, _gene("likely", "RB1"))
    assert not any("differs by" in x for x in lines)
    assert any(f"{CHECK}: TP53: " in x for x in lines) and NARROW in lines
    assert any(f"{CHECK}: RB1: " in x for x in lines)


def _old() -> AnalysisResults:
    return AnalysisResults.model_validate(json.loads(OLD_RESULTS.read_text(encoding="utf-8")))


def test_an_old_label_is_explained_and_mixed_ages_get_both_lines(tmp_path: Path) -> None:
    closing = _chat(tmp_path / "a", _answer(["wgii.wgii"]), results=_old())[0].ask("Ok?").closing
    assert closing[-1] == PREDATES_LABELS and LABELS_SCOPE not in closing
    mixed = _old()
    new = _ask(tmp_path / "b", ["ploidy.ploidy"])
    assert PREDATES_LABELS not in new.closing
    fresh = _chat(tmp_path / "c")[0].results.tool_results
    mixed = mixed.model_copy(
        update={"tool_results": {**mixed.tool_results, "ploidy": fresh["ploidy"]}}
    )
    asked = _answer(["ploidy.ploidy", "wgii.wgii"])
    closing = _chat(tmp_path / "d", asked, results=mixed)[0].ask("Ok?").closing
    assert closing[-2:] == [LABELS_SCOPE, PREDATES_SOME]
    assert "marked" in PREDATES_SOME and PREDATES_SOME.endswith(PREDATES_LABELS[1:])


def test_failed_checks_follow_the_results_asked_about(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    patch_erbb2_failure(monkeypatch)
    line = f"Failed known-biology checks: {ERBB2_FAILED}."
    cut = claim("The gene calls are not reliable.", ["gene_cn.genes.VEGFA.state"])
    turn = _genes(tmp_path / "a", ["gene_cn.genes.VEGFA.state"], cut)
    assert turn.claims == [] and line in turn.closing
    assert line not in _genes(tmp_path / "b", ["ploidy.ploidy"]).closing


def test_the_timing_caveat_follows_the_results_asked_about(tmp_path: Path) -> None:
    kinds = (("8q_gain", "gain"), ("17p_loss", "loss"))
    events = [
        PathEvent(event_id=i, kind=k, label="before", reason=None, validated=False, counts=False)
        for i, k in kinds
    ]
    for vid, is_shown in (("8q_gain", True), ("17p_loss", False)):
        reply = _answer([f"evolution.label.{vid}"], claim("It is not reliable.", ["r1"]))
        closing = _chat(tmp_path / vid, reply, results=with_reading(events=events))[0].ask("Ok?")
        assert closing.claims == [] and (GAIN_TIMING_CAVEAT in closing.closing) is is_shown
    plain = _chat(tmp_path / "p", _answer(["ploidy.ploidy"]), results=with_reading(events=events))
    assert GAIN_TIMING_CAVEAT not in plain[0].ask("Ok?").closing


def test_coverage_is_not_recorded_as_a_result(tmp_path: Path) -> None:
    lines = _record(_ask(tmp_path, ["r1", "wgii.wgii"]))
    assert not any("coverage" in x for x in lines[:-1])
    alone = _chat(tmp_path / "x", _answer(["ploidy.autosomal_coverage"]))[0].ask("Ok?")
    assert alone.closing == []
