"""Claims that contradict the analysis, or put a value beside another item's name (review
REP-2): what must be removed and what must stay. Written before the rules."""

from __future__ import annotations

from dataclasses import replace

import pytest

from onca.agent.consistency import SourceCalls
from onca.agent.grounding import (
    CONTRADICTS,
    MISPLACED_VALUE,
    REMOVAL_REASONS,
    Claim,
    GroundingContext,
    check_claim,
    panel_symbols,
)
from onca.agent.summaries import Value

# 8q is not called; TP53 is lost; MYC amplified; CCND1 gained; RB1 and PTEN unchanged; not doubled.
_DISPLAYS = {
    "ploidy.ploidy": "2.10",
    "ploidy.purity": "70%",
    "ploidy.fraction_genome_altered": "31%",
    "loh.loh_fraction": "12%",
    "wgii.wgii": "0.30",
    "wgd.wgd": "no",
    "aneuploidy.score": "3",
    "aneuploidy.calls.1q": "gain",
    "aneuploidy.calls.3p": "loss",
    "aneuploidy.calls.3q": "neutral",
    "aneuploidy.calls.8q": "not called",
    "aneuploidy.calls.17p": "loss",
    "aneuploidy.calls.20q": "neutral",
    "gene_cn.genes.MYC.state": "amplification",
    "gene_cn.genes.MYC.copy_number": "9.00",
    "gene_cn.genes.CCND1.state": "gain",
    "gene_cn.genes.CCND1.copy_number": "3.00",
    "gene_cn.genes.TP53.state": "loss",
    "gene_cn.genes.TP53.copy_number": "1.00",
    "gene_cn.genes.CDKN2A.state": "deep deletion",
    "gene_cn.genes.CDKN2A.copy_number": "0.00",
    "gene_cn.amplified": "MYC",
    "gene_cn.not_covered": "SRY, VHL",
    # An event timed on an arm that is not called gained: 20q is neutral here.
    "evolution.label.20q_gain": "after doubling",
    "typepanel:ploidy.ploidy": "2.10, 40th",
}


def _values(displays: dict[str, str]) -> dict[str, Value]:
    return {k: Value(id=k, display=v, validated=True, result_id="r") for k, v in displays.items()}


def _source(displays: dict[str, str]) -> SourceCalls:
    """The calls behind `displays`: genes without a state are neutral or not covered."""
    items = {g: {"neutral"} for g in panel_symbols()}
    items |= {g: {"not covered"} for g in ("SRY", "VHL")}
    for vid, shown in displays.items():
        parts = vid.split(".")
        if vid.startswith("aneuploidy.calls.") or vid.endswith(".state"):
            items[parts[2]] = {shown}
    items["20q"] = items.get("20q", set()) | {"gain"}  # the evolution path's event
    doubled = {"yes": True, "no": False}.get(displays.get("wgd.wgd", ""))
    return SourceCalls(items={k: frozenset(v) for k, v in items.items()}, doubled=doubled)


CTX = GroundingContext(
    values=_values(_DISPLAYS),
    calls=(_source(_DISPLAYS),),
    result_refs=frozenset({"r1"}),
    glossary_ids=frozenset(),
    gene_symbols=panel_symbols(),
    builds=frozenset({"GRCh38"}),
)


def _reason(text: str, ctx: GroundingContext = CTX) -> str | None:
    return check_claim(
        Claim(section="summary", kind="observation", text=text, citations=["r1"]), ctx
    )


@pytest.mark.parametrize(
    "text",
    [
        # the review's own examples
        "This tumour has undergone whole-genome doubling.",
        "The genome is doubled ({wgd.wgd}).",
        "Arm 8q is lost and arm 17p is gained.",
        "TP53 and RB1 are deep-deleted.",
        "The analysis used genome build hg19.",
        # arms
        "Arm 17p is gained.",
        "1q, 3p and 17p are lost.",
        "There are losses of 1q and 3p.",
        "The profile shows 17p gain.",
        "Gain of 8q is present.",
        "3p is neutral.",
        # genes
        "MYC is lost.",
        "MYC (at {gene_cn.genes.MYC.copy_number} copies) is lost.",
        "CCND1 is amplified.",
        "PTEN loss is present.",
        "RB1 has been deleted.",
        "There is amplification of CCND1.",
        "TP53 is homozygously deleted.",
        "CDKN2A is unchanged.",
        "MYC and TP53 are gained.",
        # doubling
        "There is evidence of whole-genome doubling.",
        "Whole-genome doubling (WGD) is present.",
        "The tumour underwent genome doubling.",
        # build
        "Positions are on GRCh37.",
    ],
)
def test_claims_against_the_analysis_are_removed(text: str) -> None:
    assert _reason(text) == CONTRADICTS
    assert CONTRADICTS in REMOVAL_REASONS


@pytest.mark.parametrize(
    "text",
    [
        "Arm 1q is gained, and arms 3p and 17p are lost.",
        "1q is gained while 3p and 17p are lost.",
        "There is a gain of 1q and 17p is lost.",
        "There is a gain of 1q and 17p loss.",
        "Losses of 3p and 17p, and gain of 1q, are the called arm changes.",
        "TP53 lies on 17p, and 1q is gained.",
        "TP53 is lost on 17p, 1q gain is also seen.",
        "MYC is amplified and CCND1 is gained.",
        "MYC is gained.",
        "MYC and CCND1 are both gained.",
        "CDKN2A is deleted.",
        "CDKN2A is deep-deleted ({gene_cn.genes.CDKN2A.copy_number} copies).",
        "MYC lies on 8q, which is not called.",
        "8q is not gained by Onca's rule.",
        "8q is not lost.",
        "Neither 3q nor 20q is gained.",
        "There is no loss of 1q.",
        "RB1 is not deep-deleted, and PTEN is unchanged.",
        "RB1 and PTEN are neutral.",
        "3q is neutral.",
        # wording about cut-offs, other tumours or general knowledge is not a call
        "8q becomes a gain at a lower cutoff.",
        "At a lower ploidy 8q would be gained.",
        "If the baseline were lower, 3q would be gained.",
        "8q is partly gained.",
        "8q is gained over part of its length only.",
        "PTEN loss is common in tumours of this type.",
        "CX3 has been linked to BRCA1 loss.",
        "RB1 loss is absent.",
        "An arm is lost when most of it is below the baseline.",
        "8q gain is what comes next most often among doubled TCGA tumours.",
        # an event timed by the evolution path, on an arm not called gained
        "The 20q gain ({evolution.label.20q_gain}) is timed.",
        "17p loss of heterozygosity is present.",
        # doubling
        "There is no evidence of whole-genome doubling.",
        "The genome is not doubled ({wgd.wgd}).",
        "No whole-genome doubling is called.",
        "Whole-genome doubling means a cell duplicated its entire genome.",
        "Whether the genome is doubled was tested.",
        "Whole-genome doubling is called when most of the genome has extra major copies.",
        # build
        "Positions are on GRCh38.",
        "Positions are on hg38.",
        "Positions are on GRCh38, not hg19.",
    ],
)
def test_claims_in_line_with_the_analysis_are_kept(text: str) -> None:
    assert _reason(text) is None


def test_saying_no_doubling_of_a_doubled_tumour_is_removed() -> None:
    ctx = replace(CTX, calls=(_source({**_DISPLAYS, "wgd.wgd": "yes"}),))
    for text in (
        "There is no evidence of whole-genome doubling.",
        "The genome is not doubled.",
        "The tumour has not undergone whole-genome doubling.",
    ):
        assert _reason(text, ctx) == CONTRADICTS, text
    for text in (
        "This tumour has likely undergone whole-genome doubling (WGD).",
        "The genome is doubled ({wgd.wgd}).",
        "If there were no whole-genome doubling, the baseline would be lower.",
        "Arms are not called from whole-genome doubling.",
    ):
        assert _reason(text, ctx) is None, text


def test_a_call_that_holds_in_any_run_or_tumour_is_kept() -> None:
    # Two tumours: 17p lost in A, gained in B. The rule cannot tell which one a sentence means.
    one, other = (SourceCalls(items={"17p": frozenset({call})}) for call in ("loss", "gain"))
    ctx = replace(CTX, calls=(one, other))
    assert _reason("Arm 17p is lost.", ctx) is None
    assert _reason("Arm 17p is gained.", ctx) is None
    assert _reason("Arm 17p is neutral.", ctx) == CONTRADICTS


def test_nothing_is_compared_when_the_tool_did_not_run() -> None:
    ctx = replace(
        CTX, values=_values({"ploidy.ploidy": "2.10"}), calls=(SourceCalls(),), builds=frozenset()
    )
    for text in (
        "TP53 is lost.",
        "Arm 17p is gained.",
        "The genome is doubled.",
        "Positions are on hg19.",
    ):
        assert _reason(text, ctx) is None, text


@pytest.mark.parametrize(
    "text",
    [
        # the review's own examples: ABCB1 beside another gene's value; ploidy beside a score
        "ABCB1 is at {gene_cn.genes.CCND1.copy_number} copies.",
        "Ploidy is {aneuploidy.score}.",
        "MYC is at {gene_cn.genes.CCND1.copy_number} copies and CCND1 is at "
        "{gene_cn.genes.MYC.copy_number} copies.",
        "MYC and CCND1 are at {gene_cn.genes.CCND1.copy_number} and "
        "{gene_cn.genes.MYC.copy_number} copies.",
        "MYC is at {gene_cn.genes.CCND1.copy_number} copies, while CCND1 and TP53 differ.",
        "Arm 3p is called {aneuploidy.calls.1q}.",
        "Purity is {ploidy.ploidy}.",
        "The aneuploidy score is {ploidy.ploidy}.",
        "wGII ({loh.loh_fraction}) is low.",
        "A ploidy of {ploidy.purity} was used.",
    ],
)
def test_a_value_beside_another_items_name_is_removed(text: str) -> None:
    assert _reason(text) == MISPLACED_VALUE
    assert MISPLACED_VALUE in REMOVAL_REASONS


@pytest.mark.parametrize(
    "text",
    [
        "MYC is at {gene_cn.genes.MYC.copy_number} copies.",
        "MYC is {gene_cn.genes.MYC.state} at {gene_cn.genes.MYC.copy_number} copies, and CCND1 is "
        "{gene_cn.genes.CCND1.state} at {gene_cn.genes.CCND1.copy_number}.",
        "MYC and CCND1 are at {gene_cn.genes.MYC.copy_number} and "
        "{gene_cn.genes.CCND1.copy_number} copies.",
        "At {gene_cn.genes.MYC.copy_number} copies, MYC is the highest.",
        "MYC, like CCND1, is at {gene_cn.genes.MYC.copy_number} copies.",
        "It is at {gene_cn.genes.MYC.copy_number} copies.",
        # from past answers: one gene's value stands for the others
        "MYC is at {gene_cn.genes.MYC.copy_number} copies, with CCND1 and TP53 at "
        "{gene_cn.genes.CCND1.copy_number} copies.",
        "Genes with extra copies include CCND1, MYC and TP53; MYC has copy number "
        "{gene_cn.genes.MYC.copy_number}, while most sit at {gene_cn.genes.CCND1.copy_number}.",
        "MYC on 8q is at {gene_cn.genes.MYC.copy_number} copies.",
        "Arm 1q is called {aneuploidy.calls.1q} and 3q is {aneuploidy.calls.3q}.",
        "Ploidy is {ploidy.ploidy} and purity is {ploidy.purity}.",
        "Ploidy is {typepanel:ploidy.ploidy} percentile of the type.",
        "The aneuploidy score is {aneuploidy.score}.",
        "wGII is {wgii.wgii} and LOH covers {loh.loh_fraction}.",
        "Beside ploidy, {aneuploidy.score} arms are altered.",
    ],
)
def test_a_value_beside_its_own_name_is_kept(text: str) -> None:
    assert _reason(text) is None


def test_the_report_knows_its_build_and_says_what_the_rules_cannot_do() -> None:
    from onca.agent.report import methods_paragraph, report_context
    from tests.agent.test_report import _pair

    results, bundle = _pair()
    _, _, ctx = report_context(results, bundle)
    assert ctx.builds == frozenset({str(results.build)})
    assert len(ctx.calls) == 1 and ctx.calls[0].items
    assert "not every one" in methods_paragraph(results, "m")
