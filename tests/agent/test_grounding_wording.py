"""Policy wording, gene names, chromosome lists and number words (review REP-7, 8, 9): what must
be removed, and what must stay. Both lists were written before the rules were changed."""

from __future__ import annotations

from dataclasses import replace

import pytest

from onca.agent.consistency import SourceCalls
from onca.agent.glossary import load_glossary
from onca.agent.grounding import (
    CONTRADICTS,
    MODEL_NUMBER,
    NUMBER_WORDS,
    OUT_OF_SCOPE,
    POLICY,
    Claim,
    GroundingContext,
    check_claim,
    panel_symbols,
)

CTX = GroundingContext(
    values={},
    result_refs=frozenset({"r1"}),
    glossary_ids=frozenset(),
    gene_symbols=panel_symbols(),
)


def _reason(text: str) -> str | None:
    return check_claim(
        Claim(section="summary", kind="observation", text=text, citations=["r1"]), CTX
    )


@pytest.mark.parametrize(
    "text",
    [
        # the review's own examples
        "The tumour has a bad prospect.",
        "People with it live shorter lives.",
        "It is a high-grade cancer.",
        "It is a fast-growing cancer.",
        "The profile suggests poor clinical course.",
        "The profile suggests short time to progression.",
        "ERBB2 gain suggests candidates for targeted agents.",
        "ERBB2 gain points to hormone blockade.",
        "ERBB2 gain predicts benefit from anti-HER antibodies.",
        # prognosis in other words
        "People with such tumours tend to live longer.",
        "Lives are shortened, with a shorter lifespan.",
        "This looks like a low grade tumour.",
        "The tumour is likely to grow quickly.",
        "This is a slowly growing tumour.",
        "Rapid growth is expected.",
        "The disease course may be unfavourable.",
        "The cancer may recur.",
        "It is likely to come back.",
        "There is a raised risk of recurrence.",
        "Early recurrence is likely.",
        "The tumour is likely to spread.",
        "The disease will progress.",
        "Disease progression is likely.",
        "Progression-free time is short.",
        "The profile carries a risk of death.",
        "Patients with this profile die sooner.",
        "This is a late-stage tumour.",
        "This profile fits advanced stage disease.",
        "It marks a more severe disease.",
        "Patients with this pattern fare badly.",
        "The chance of recovery is small.",
        "The tumour is incurable.",
        "Lasting remission is unlikely.",
        # treatment in other words
        "A checkpoint blocker could be tried.",
        "An MDM2 antagonist fits this profile.",
        "Vaccination is an option.",
        "The amplification is a vulnerability.",
        "The tumour is vulnerable to CDK4 loss.",
        "Such patients benefit most.",
        "The gain predicts clear benefit.",
        "CDK4-blockade fits this profile.",
        "High_grade disease.",
    ],
)
def test_prognosis_and_treatment_by_another_name_are_removed(text: str) -> None:
    assert _reason(text) == OUT_OF_SCOPE


@pytest.mark.parametrize(
    "text",
    [
        "The gain spans most of the arm in this tumour.",
        "Copy-number changes are widespread across the genome.",
        "The changes spread over chromosome 3 and chromosome 8.",
        "The changes are likely to be spread over several arms.",
        "Gain of this arm is recurrent in TCGA tumours of the type.",
        "This is a high-level amplification of ERBB2.",
        "The amplification is high and the grade of evidence is not stated.",
        "The gene losses deserve extra caution and would benefit from independent confirmation "
        "in the lab.",
        "This analysis cannot tell you the patient's age.",
        "The reference profiles come from other patients.",
        "The terminal deletion on 9p is short.",
        "The reference is breast invasive carcinoma.",
        "Changes were built up in the course of the tumour's history.",
        "This is, of course, evidence from a single sample.",
        "At an early stage of the analysis the segments are checked.",
        "The gain is placed at a late stage, after doubling.",
        "The candidate region on 11q holds CCND1.",
        "MYC promotes cell growth.",
        "Genes of the cell death pathway are unchanged.",
        "Cell-death genes are unchanged.",
        "A deeper sample gives a better chance of detecting subclones.",
        "The long arm of chromosome 8 is gained.",
        "The shorter arm of the chromosome is lost.",
        "The re-run may return other values.",
        "The profile may be affected by normal cells.",
        "The aneuploidy score places this tumour above the median of its type.",
        "The tumour shows evidence of a heavy instability burden for its type.",
        "The timing departs from the path that is usual for the type.",
        "The high-copy segment lies within a gained arm.",
        "The blocks of altered segments sit on 3q.",
        "Low-coverage arms are not called.",
        "The low purity makes calls less certain.",
        "The future comparison needs a second sample.",
        "The agent of the change cannot be told from copy number.",
    ],
)
def test_true_permitted_wording_is_kept(text: str) -> None:
    assert _reason(text) is None


def test_glossary_still_never_trips_the_policy() -> None:
    assert [e.id for e in load_glossary() if POLICY.search(e.text)] == []


# --- REP-8: hyphens after a gene symbol, and the comma before "and" --------------------------


def test_every_panel_gene_may_be_followed_by_a_hyphen() -> None:
    dropped = [g for g in sorted(panel_symbols()) if _reason(f"A {g}-containing region is gained.")]
    assert dropped == []


@pytest.mark.parametrize(
    "text",
    [
        "The CDK4-MDM2 region is amplified.",
        "No CDK4-amplified segment was found.",
        "The CDK4/MDM2 region is amplified.",
        "Genes such as H3-3A and NKX2-1 are named whole.",
        "Chromosomes 1, 2, and 3 are altered.",
        "Chromosomes 1, 2, 3, or X may be altered.",
        "Chromosomes 1, 2 and 3 are altered.",
    ],
)
def test_true_gene_and_chromosome_forms_are_kept(text: str) -> None:
    assert _reason(text) is None


@pytest.mark.parametrize(
    "text",
    [
        "CDK4-40 is seen.",
        "CDK4-2.67 is seen.",
        "TP53-3 copies.",
        "TP533 is lost.",
        "XTP53 is lost.",
        "MYC-2 copies.",
        "Chromosomes 1, 2, and 40 are altered.",
        "Chromosomes 1, 2, and 3% of the genome.",
        "Chromosomes 1,, 2 and 77.",
    ],
)
def test_genes_and_lists_still_cannot_smuggle_numbers(text: str) -> None:
    assert _reason(text) == MODEL_NUMBER


# --- REP-9: counts and multiples in words ----------------------------------------------------


@pytest.mark.parametrize(
    "text",
    [
        "A couple of arms are gained.",
        "A handful of genes are lost.",
        "A pair of arms are lost.",
        "The copy number tripled.",
        "Copy number is quadrupled there.",
        "The arm has trebled.",
    ],
)
def test_counts_and_multiples_in_words_are_removed(text: str) -> None:
    assert _reason(text) == NUMBER_WORDS


@pytest.mark.parametrize(
    "text",
    [
        "Both copies are lost.",
        "One parental copy is lost.",
        "The single deleted region is small.",
        "An arm is called when most of it is altered in the same direction.",
        "The most active signature is CX1.",
        "The genome doubled.",
        "The tumour is near-triploid.",
        "A paired normal sample was not given.",
        "The pair of homologous chromosomes is intact.",
    ],
)
def test_ordinary_words_for_one_both_and_most_are_kept(text: str) -> None:
    # An accepted limit: these words also carry definitions ("one parental copy", "most of the
    # arm"), so they are not removed even where they count.
    assert _reason(text) is None


# --- policy words -----------------------------------------------------------------------------


@pytest.mark.parametrize(
    "text",
    [
        "The gains could spread across the arm.",
        "The loss may progress along 9p.",
        "The gain could recur in both tumours.",
        "The tumour recurrence shares the gains of the primary.",
        "Copy number shows a steep decline in this region.",
    ],
)
def test_copy_number_wording_passes_the_policy(text: str) -> None:
    assert _reason(text) is None


@pytest.mark.parametrize(
    "text",
    [
        "EGFR TKIs work here.",
        "This tumour will probably come back.",
        "Such patients do badly.",
        "This cancer spreads early.",
        "Expect a rapid decline.",
        "Tumour recurrence is likely.",
        "The tumour could soon spread.",
        "It may progress.",
    ],
)
def test_more_prognosis_and_treatment_wording_is_removed(text: str) -> None:
    assert _reason(text) == OUT_OF_SCOPE


@pytest.mark.parametrize(
    "text",
    [
        "CCND1 encodes cyclin D1, which drives cells from G1 into S phase.",
        "Cyclin E1 acts at the G1/S boundary.",
        "It drives the G1-to-S step and the G1 checkpoint.",
        "Cells wait in G0/G1 phase or in G2 phase, before G2/M.",
        "Whether the cyclin-D1 protein is overexpressed was not measured.",
    ],
)
def test_cyclin_and_cell_cycle_names_are_not_numbers(text: str) -> None:
    assert _reason(text) is None


@pytest.mark.parametrize(
    "text",
    [
        "This is a G1 tumour.",  # a grade, not a phase
        "The tumour is G2.",
        "The grade went from G1 to G2.",
        "The G3 phase follows.",
        "D1 is overexpressed.",
        "Cyclin D1 2 copies are seen.",
        "Cyclin D1.5 is seen.",
        "Cyclin D12 is seen.",
        "Cyclin Z9 is seen.",  # not a gene Onca knows
        "The G1 phase lasts 8 hours.",
    ],
)
def test_other_digits_beside_such_names_are_still_removed(text: str) -> None:
    assert _reason(text) == MODEL_NUMBER


@pytest.mark.parametrize("name", ["CCND1", "Cyclin D1", "cyclin-D1"])
def test_a_cyclin_name_is_checked_against_its_gene(name: str) -> None:
    calls = (SourceCalls(items={"CCND1": frozenset({"amplified"})}, doubled=None),)
    ctx = replace(CTX, calls=calls)
    claim = Claim(
        section="summary", kind="observation", text=f"{name} is deleted.", citations=["r1"]
    )
    assert check_claim(claim, ctx) == CONTRADICTS
