"""The one wording of the two labels (spec 2026-12-27, label split)."""

import pytest

from onca.validation_wording import label_for_model, label_words

DOUBLING = "only in tumours where ASCAT and ABSOLUTE agree on genome doubling"

# spec section 3, row by row
WORDS = {
    "ploidy": "calculated correctly: yes; independent evidence: disagrees (ABSOLUTE)",
    "wgd": "calculated correctly: yes; independent evidence: disagrees (ABSOLUTE)",
    "cin_signatures": "calculated correctly: yes; independent evidence: not tested",
    "loh": "calculated correctly: yes; independent evidence: not tested",
    "evolution.arm_loh": (
        "calculated correctly: not recorded; independent evidence: agrees (ABSOLUTE)"
    ),
    "aneuploidy": (
        "calculated correctly: not recorded; "
        "independent evidence: agrees (Taylor 2018 (from ABSOLUTE))"
    ),
    "gene_cn.amplification": (
        "calculated correctly: not recorded; independent evidence: agrees (GISTIC), "
        "narrowly (kappa 0.529; pass mark 0.50)"
    ),
    "wgii": (
        f"calculated correctly: not recorded; independent evidence: agrees (ABSOLUTE), {DOUBLING}"
    ),
    "ploidy.fraction_genome_altered": (
        "calculated correctly: not recorded; independent evidence: agrees "
        "(Thorsson 2018 (from ABSOLUTE); cBioPortal), on how tumours rank, not on exact values"
    ),
    "wgd.fraction_major_cn_ge_2": (
        f"calculated correctly: not recorded; independent evidence: agrees (ABSOLUTE), {DOUBLING}"
    ),
    "subclonal.presence": (
        "calculated correctly: not recorded; independent evidence: agrees (simulated tumours)"
    ),
    "two_hit.likely.tp53_one_copy_wgs": (
        "calculated correctly: yes; independent evidence: supported in different tumours (PCAWG), "
        "with no separate answer to compare with; a wider TP53 check in TCGA exomes failed"
    ),
    "gene_cn.deep_deletion": (
        "calculated correctly: not recorded; independent evidence: disagrees (GISTIC)"
    ),
    "two_hit.likely": (
        "calculated correctly: yes; independent evidence: disagrees (TP53 in TCGA exomes)"
    ),
    "unknown": "calculated correctly: not recorded; independent evidence: not tested",
}


@pytest.mark.parametrize(("key", "words"), WORDS.items())
def test_words(key: str, words: str) -> None:
    assert label_words(key) == words


@pytest.mark.parametrize("key", ["ploidy", "wgii", "cin_signatures"])
@pytest.mark.parametrize("outside", [False, True])
def test_custom_settings_never_read_as_a_pass(key: str, outside: bool) -> None:
    assert label_words(key, custom=True, outside=outside) == (
        "calculated correctly: not tested; independent evidence: not tested "
        "(custom settings, which no check covers)"
    )


@pytest.mark.parametrize("key", ["ploidy", "subclonal.presence"])
def test_input_no_check_covers(key: str) -> None:
    assert label_words(key, outside=True) == (
        "calculated correctly: not tested; independent evidence: not tested "
        "(input of a kind no check covers)"
    )


@pytest.mark.parametrize("key", ["cin_signatures", "cin_signatures.CX3"])
def test_whole_number_cin_input(key: str) -> None:
    assert label_words(key, outside=True) == (
        "calculated correctly: no (whole-number copy number loses detail the method needs); "
        "independent evidence: not tested"
    )


def test_the_model_gets_a_label_without_numbers_but_with_its_source() -> None:
    assert label_for_model(label_words("two_hit.likely")).endswith(
        "disagrees (TP53 in TCGA exomes)"
    )
    assert label_for_model(label_words("aneuploidy")).endswith("agrees (Taylor (from ABSOLUTE))")
    assert label_for_model(label_words("gene_cn.amplification")).endswith("(GISTIC), narrowly")
