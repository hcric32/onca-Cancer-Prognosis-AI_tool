"""Realistic true sentences that the consistency rules must keep, and plain slips they must
remove. The sources are real analyses of synthetic tumours, so neutral genes, uncalled arms and
re-runs are as the chat has them."""

from __future__ import annotations

import json
from functools import cache
from pathlib import Path

import pytest

from onca.agent.chat import CHAT_SYSTEM
from onca.agent.consistency import source_calls
from onca.agent.grounding import (
    CONTRADICTS,
    MISPLACED_VALUE,
    Claim,
    GroundingContext,
    check_claim,
    panel_symbols,
)
from onca.agent.model import ModelResponse, text_response, tool_response
from onca.agent.report import REPORT_SYSTEM
from onca.agent.summaries import Value
from onca.evidence.build import run_analysis_with_evidence
from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length
from onca.results import AnalysisResults
from onca.tools.registry import default_tools
from tests.agent.test_compare_reruns import compare_session_with_profiles
from tests.agent.test_compare_reruns import rerun as compare_rerun
from tests.agent.test_reruns import amp6_session, rerun
from tests.compare.helpers import base_specs
from tests.helpers import SegmentSpec, make_profile
from tests.test_cin_signatures import FakeBackend

LENGTH = {c: chromosome_length(GenomeBuild.GRCH38, c) for c in AUTOSOMES}


def _analyse(specs: list[SegmentSpec]) -> AnalysisResults:
    return run_analysis_with_evidence(make_profile(specs), default_tools(FakeBackend()))[0]


@cache
def _tumours() -> dict[str, AnalysisResults]:
    """A: CCND1 amplified on a neutral 11q, CDKN2A deep-deleted on a neutral 9p. B: A with all of
    chr8 gained. C: every autosome at 2+2, so doubled. D: 60% of 8q gained, so 8q is not called."""
    a = base_specs()
    rest = [s for s in a if s[0] != "8"]
    end = LENGTH["8"]
    cut = end - 60_000_000
    return {
        "A": _analyse(a),
        "B": _analyse([*rest, ("8", 1, end, 3.0, 2.0, 1.0)]),
        "C": _analyse([(c, 1, LENGTH[c], 4.0, 2.0, 2.0) for c in AUTOSOMES]),
        "D": _analyse([*rest, ("8", 1, cut, 2.0, 1.0, 1.0), ("8", cut + 1, end, 3.0, 2.0, 1.0)]),
    }


def _ctx(keys: str) -> GroundingContext:
    shown = {f"t.{k}": k for k in "ABCD"} | {
        "ploidy.ploidy": "2.10",
        "aneuploidy.score": "0",
        "gene_cn.genes.CCND1.copy_number": "10.00",
        "gene_cn.genes.CDKN2A.copy_number": "0.00",
    }
    return GroundingContext(
        values={k: Value(id=k, display=v, validated=True, result_id="") for k, v in shown.items()},
        result_refs=frozenset({"r1"}),
        glossary_ids=frozenset(),
        gene_symbols=panel_symbols(),
        builds=frozenset({"GRCh38"}),
        calls=tuple(source_calls(_tumours()[k]) for k in keys),
    )


def _reason(text: str, keys: str) -> str | None:
    claim = Claim(section="answer", kind="observation", text=text, citations=["r1"])
    return check_claim(claim, _ctx(keys))


def test_the_sources_are_what_the_sentences_assume() -> None:
    a, b, c, d = (source_calls(r) for r in _tumours().values())
    assert (a.items["11q"], a.items["CCND1"]) == ({"neutral"}, {"amplification"})
    assert (a.items["9p"], a.items["CDKN2A"]) == ({"neutral"}, {"deep deletion"})
    assert (a.items["8q"], a.items["MYC"], a.items["PTEN"]) == ({"neutral"},) * 3
    assert (b.items["8q"], b.items["MYC"]) == ({"gain"}, {"gain"})
    assert (d.items["8q"], d.items["MYC"]) == ({"not called"}, {"gain"})
    assert (a.doubled, c.doubled) == (False, True)


TRUE = [
    # one tumour: a gene named with its arm, focal and part changes
    ("A", "CCND1 on 11q is gained."),
    ("A", "CCND1 on 11q is amplified."),
    ("A", "CDKN2A on 9p is deleted."),
    ("A", "CDKN2A and CDKN2B on 9p are deleted."),
    ("A", "CDKN2A (9p) is deleted."),
    ("A", "CDKN2A, on 9p, is deleted."),
    ("A", "CDKN2A on chromosome arm 9p is lost."),
    ("A", "MTAP on 9p is lost."),
    ("A", "The CDKN2A locus on 9p is deleted."),
    ("A", "A focal region of 9p is deleted."),
    ("A", "CDKN2A sits in a focal 9p loss."),
    ("A", "There is focal loss of 9p around CDKN2A."),
    ("A", "There is loss of 9p material at CDKN2A."),
    ("A", "Loss of 9p material is limited to CDKN2A."),
    ("A", "The region on 11q is gained, but 11q is neutral."),
    ("A", "A small segment on 9p is lost."),
    ("A", "One copy of PTEN is kept and TP53 is neutral."),
    ("A", "PTEN is unchanged and TP53 is neutral."),
    ("A", "CCND1 is amplified, whereas 11q is neutral."),
    ("A", "CCND1, FGF3 and FGF4 are amplified."),
    ("A", "CDKN2A is deep-deleted ({gene_cn.genes.CDKN2A.copy_number} copies)."),
    ("A", "The genome is not doubled."),
    ("A", "There is no evidence of whole-genome doubling."),
    ("A", "Neither 8q nor 11q is gained."),
    ("A", "8q would be gained at a lower ploidy."),
    ("A", "The statement that 8q is gained is wrong."),
    ("A", "The gene next to CCND1 is lost."),
    ("A", "The gene after CDKN2A is at {gene_cn.genes.CCND1.copy_number} copies."),
    ("A", "CCND1 is at {gene_cn.genes.CCND1.copy_number} copies, far above CDKN2A."),
    ("A", "The highest gene is at {gene_cn.genes.CCND1.copy_number} copies, unlike CDKN2A."),
    ("A", "Beside ploidy ({aneuploidy.score} arms altered), the score is low."),
    ("A", "Positions are on GRCh38."),
    ("A", "Lift hg19 positions over before you compare them."),
    # an arm that is not called
    ("D", "8q gain falls short of the arm rule."),
    ("D", "The evidence for 8q gain is weak."),
    ("D", "8q gain was excluded."),
    ("D", "8q gain is ruled out."),
    ("D", "A call of 8q gain needs a larger share."),
    ("D", "8q gain fails the rule."),
    ("D", "The distal end of 8q is gained."),
    ("D", "The far part of 8q is gained."),
    ("D", "MYC on 8q is gained."),
    ("D", "MYC is gained although 8q is not called."),
    ("D", "The fraction of 8q that is gained is below the cutoff."),
    ("D", "Along its lower stretch, 8q is gained."),
    ("D", "From MYC to the telomere, 8q is gained."),
    ("D", "8q is gained over too little of its length."),
    # a doubled tumour
    ("C", "The genome is doubled."),
    ("C", "This tumour has undergone whole-genome doubling."),
    ("C", "No whole-genome doubling setting was changed."),
    ("C", "There is no genome doubling timing for 8q."),
    ("C", "There is no whole-genome doubling call in the re-run."),
    ("C", "Against a diploid genome, 1q is gained."),
    ("C", "In the re-run at the raised cutoff the genome is not doubled."),
    # two and three tumours
    ("AB", "MYC is neutral in {t.A}."),
    ("AB", "MYC is unchanged in {t.A}."),
    ("AB", "MYC is gained in {t.B} and neutral in {t.A}."),
    ("AB", "8q is gained in {t.B}, while 8q is neutral in {t.A}."),
    ("AB", "In {t.B}, 8p and 8q are gained."),
    ("AB", "CCND1 on 11q is gained in both {t.A} and {t.B}."),
    ("AB", "MYC is unchanged between settings."),
    ("ABC", "The genome is doubled in {t.C}."),
    ("ABC", "The genome is not doubled in {t.A}."),
    ("ABC", "CDKN2A is neutral in {t.C} and deleted in {t.A} and {t.B}."),
    ("ABC", "CCND1 is neutral in {t.C}."),
    ("ABD", "MYC is neutral in {t.A}, and gained in {t.B} and {t.D}."),
    # report wording
    ("A", "The profile shows evidence of focal change: CCND1 is amplified and CDKN2A is lost."),
    ("B", "There is a gain of 8p and 8q."),
    ("B", "Gain of 8q is present."),
    ("B", "The profile shows 8q gain."),
]


@pytest.mark.parametrize(("keys", "text"), TRUE)
def test_true_sentences_survive(keys: str, text: str) -> None:
    assert _reason(text, keys) is None


FALSE = [
    ("A", "8q is gained."),
    ("A", "Arm 8q is lost."),
    ("A", "Arms 8p and 8q are gained."),
    ("A", "CCND1 is lost."),
    ("A", "MYC is amplified."),
    ("A", "PTEN is deep-deleted."),
    ("A", "PTEN and TP53 are lost."),
    ("A", "CDKN2A is unchanged."),
    ("A", "CDKN2A is gained, and CCND1 is amplified."),
    ("A", "There is a gain of 8q."),
    ("A", "Gain of 8q is present."),
    ("A", "The profile shows 8q gain."),
    ("A", "PTEN loss is present."),
    ("A", "The genome is doubled."),
    ("A", "There is evidence of whole-genome doubling."),
    ("A", "Positions are on hg19."),
    ("C", "The genome is not doubled."),
    ("C", "There is no whole-genome doubling."),
    ("D", "8q is gained."),
    ("AB", "8q is lost in {t.A}."),
    ("AB", "MYC is amplified in {t.B}."),
    ("ABC", "PTEN is lost in {t.C}."),
]


@pytest.mark.parametrize(("keys", "text"), FALSE)
def test_plain_slips_are_removed(keys: str, text: str) -> None:
    assert _reason(text, keys) == CONTRADICTS


def test_a_value_said_of_another_gene_is_removed() -> None:
    text = "CDKN2A is at {gene_cn.genes.CCND1.copy_number} copies."
    assert _reason(text, "A") == MISPLACED_VALUE


# --- whole chats with re-runs ----------------------------------------------------------------


def _says(text: str) -> ModelResponse:
    claim = {"kind": "observation", "text": text, "citations": ["ID"]}
    return text_response(json.dumps({"claims": [claim]}))


def _cite(responses: list[ModelResponse], cited: str) -> list[ModelResponse]:
    return [
        r.model_copy(update={"text": r.text.replace('"ID"', f'"{cited}"')}) if r.text else r
        for r in responses
    ]


@pytest.mark.parametrize(
    ("change", "text"),
    [
        ({"ploidy": 1.2}, "At the low ploidy setting, 1q is gained in both {t.A} and {t.B}."),
        ({"ploidy": 1.2}, "In the re-run: 1q is gained in both tumours."),
        ({"ploidy": 3.0}, "With the ploidy set higher, MYC is neutral in {t.B}."),
        (
            {"settings": [{"parameter": "arm.gain_offset", "value": 1.5}]},
            "With the larger offset, 8q is neutral in {t.B}.",
        ),
    ],
)
def test_comparison_rerun_calls_may_be_stated(
    tmp_path: Path, change: dict[str, object], text: str
) -> None:
    turns = [tool_response([compare_rerun(tumour="all", **change)]), _says(text)]
    session, _ = compare_session_with_profiles(tmp_path, _cite(turns, "t.A"))
    turn = session.ask("What if?")
    assert [r.reason for r in turn.removed] == [] and len(turn.claims) == 1
    assert set(session.calls) == {"A", "B", "x1:A", "x1:B"}


def test_a_subset_rerun_does_not_change_what_may_be_said(tmp_path: Path) -> None:
    same = "PTEN is unchanged and TP53 is neutral."
    turns = [
        tool_response([rerun(chromosomes=["8"])]),
        _says("The re-run has no whole-genome doubling call: it needs the whole genome."),
        _says(same),
        _says("PTEN is lost."),
    ]
    session, _ = amp6_session(tmp_path, _cite(turns, "r1"))
    for question in ("Chromosome 8 alone?", "And PTEN?"):
        turn = session.ask(question)
        assert turn.removed == [] and len(turn.claims) == 1
    assert [r.reason for r in session.ask("Lost?").removed] == [CONTRADICTS]


def test_the_calls_of_a_failed_question_leave_the_chat(tmp_path: Path) -> None:
    turns = [tool_response([rerun(ploidy=3.0)]), text_response("not json"), text_response("no")]
    session, _ = amp6_session(tmp_path, turns)
    assert session.ask("What if?").claims == []
    assert list(session.calls) == [""]


def test_both_prompts_state_the_two_rules() -> None:
    for prompt in (CHAT_SYSTEM, REPORT_SYSTEM):
        said = " ".join(prompt.split())
        assert "gained, lost, amplified, deleted or neutral" in said
        assert "beside its own name, never beside another's" in said
