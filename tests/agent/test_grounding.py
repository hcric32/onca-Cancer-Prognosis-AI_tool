# ruff: noqa: RUF001
from typing import Any

import pytest

from onca.agent.glossary import load_glossary
from onca.agent.grounding import (
    NO_LINK,
    POLICY,
    REMOVAL_REASONS,
    Claim,
    GroundingContext,
    RenderedClaim,
    apply_cin_names,
    check_claim,
    ground,
    panel_symbols,
    render_claim,
)
from onca.agent.summaries import RefStatus, Value

VALUES = {
    "ploidy.ploidy": Value(id="ploidy.ploidy", display="2.67", validated=True, result_id="real1"),
    "wgii.wgii": Value(id="wgii.wgii", display="0.83", validated=False, result_id="real2"),
    "n.arms": Value(id="n.arms", display="5", validated=True, result_id="real3"),
}
CTX = GroundingContext(
    values=VALUES,
    result_refs=frozenset({"r1", "r2"}),
    glossary_ids=frozenset({"g:ploidy", "g:wgii"}),
    gene_symbols=frozenset({"CDKN2A", "TP53", "ERBB2"}),
)


def c(text: str, citations: list[str] | None = None, kind: str = "observation") -> Claim:
    return Claim(section="summary", kind=kind, text=text, citations=citations or ["r1"])  # type: ignore[arg-type]


@pytest.mark.parametrize(
    "text",
    [
        "Ploidy is {ploidy.ploidy}.",
        "CX3 and CX14 are the strongest signatures.",
        "Arms 8q and 17p are gained; Xq is lost.",
        "Chromosome 17 and chromosomes 1, 3 and X are affected.",
        "CDKN2A is deleted on GRCh37 and hg38 alike.",
        "One signature dominates.",
    ],
)
def test_allowed_text_passes(text: str) -> None:
    assert check_claim(c(text), CTX) is None


@pytest.mark.parametrize(
    ("text", "reason"),
    [
        ("Ploidy is 2.67.", "number not inserted by Onca"),
        ("About 40% of the genome is altered.", "number not inserted by Onca"),
        ("Gene FOO1 is gained.", "number not inserted by Onca"),
        ("Roughly forty percent is altered.", "number written in words"),
        ("Half the genome is altered.", "number written in words"),
        ("Ploidy is {ploidy.nope}.", "unknown value"),
        ("Fine text.", "unknown citation"),
        ("This suggests PARP inhibitor sensitivity.", "outside Onca's scope"),
        ("The prognosis is poor.", "outside Onca's scope"),
        ("We recommend further testing.", "outside Onca's scope"),
    ],
)
def test_rejected_text_gives_reason(text: str, reason: str) -> None:
    citations = ["r9"] if "unknown citation" in reason else ["r1"]
    got = check_claim(c(text, citations), CTX)
    assert got is not None and got.startswith(reason)


def test_no_citations_is_rejected() -> None:
    assert (
        check_claim(Claim(section="summary", kind="observation", text="x", citations=[]), CTX)
        == "no citations"
    )


def test_render_fills_slots_and_marks_unvalidated() -> None:
    r = render_claim(c("Ploidy {ploidy.ploidy}; wGII {wgii.wgii}.", ["r1", "g:wgii"]), CTX)
    assert r.text == "Ploidy 2.67; wGII 0.83 (not validated)."
    assert r.not_validated is True


def test_ground_splits_rendered_and_removed() -> None:
    rendered, removed = ground([c("Ploidy {ploidy.ploidy}."), c("Ploidy 2.67.")], CTX)
    assert [r.text for r in rendered] == ["Ploidy 2.67."]
    assert removed[0].reason == "number not inserted by Onca"


def test_panel_symbols_include_known_genes() -> None:
    assert {"TP53", "CDKN2A"} <= panel_symbols()


def test_glossary_text_never_trips_policy() -> None:
    assert [e.id for e in load_glossary() if POLICY.search(e.text)] == []


def _reason(text: str, citations: list[str] | None = None, kind: str = "observation") -> str | None:
    return check_claim(c(text, citations, kind), CTX)


@pytest.mark.parametrize(
    "text",
    [
        "chromosome 17 and 40% altered.",
        "Chromosomes 1 and 20% of arms altered.",
        "chromosome 7 or 8% of cells",
        "chromosome 17, 40",
        "chromosomes 1 to 99 are gained.",
        "chromosomes 1-40",
        "chromosome 0 is gained.",
        "chromosome 23 is lost.",
        "8q and 99p are gained.",
        "Arm 50q is gained.",
        "0p is lost.",
    ],
)
def test_allowlisted_tokens_cannot_smuggle_numbers(text: str) -> None:
    assert _reason(text) == "number not inserted by Onca"


@pytest.mark.parametrize(
    "text",
    [
        "Ploidy is ³.",
        "Ploidy ²·⁶⁷",
        "½ of the genome is lost.",
        "Ⅻ copies.",
        "三 copies",
        "Ploidy is ٣.",
        "CX４ is high.",
        "Chromosome １７ is gained.",
    ],
)
def test_non_ascii_numerals_rejected(text: str) -> None:
    assert _reason(text) == "unsupported character"


@pytest.mark.parametrize(
    "text",
    [
        "fourfold gain",
        "A twofold gain.",
        "a fifth of the genome",
        "a dozen genes",
        "one hundredth of arms",
        "thirds of arms",
        "quarters of arms",
        "zero copies",
        "A tenth of arms",
        "billions of reads",
        "halves of arms",
    ],
)
def test_more_number_words_rejected(text: str) -> None:
    assert _reason(text) == "number written in words"


@pytest.mark.parametrize(
    "text",
    [
        "The tumour is diploid.",
        "A triploid genome.",
        "A tetraploid genome.",
        "Whole-genome doubling is present.",
        "One signature dominates.",
        "A single copy is lost.",
        "A double copy is gained.",
        "The genome doubled.",
        "ploidy corresponds to the genome state.",
        "Ploidy is treated as a continuous value.",
    ],
)
def test_benign_wording_still_allowed(text: str) -> None:
    assert _reason(text) is None


@pytest.mark.parametrize(
    "text",
    [
        "Consider olaparib.",
        "cisplatin exposure",
        "carboplatin exposure",
        "trastuzumab target",
        "pembrolizumab target",
        "Radiotherapy may help.",
        "PARPi works.",
        "medication",
        "medicine",
        "Rx",
        "regimen",
        "Patients should get PARPi.",
        "the patient must",
        "Eligible for a clinical trial.",
        "This is clinically actionable.",
        "targetable",
        "standard of care",
        "sensitivity to olaparib",
        "It responds to this.",
        "resistance to this",
        "Life expectancy is short.",
        "mortality",
        "cure",
        "poor outcome",
        "The tumour is malignant.",
        "benign",
        "metastasis",
        "Lynch syndrome",
        "pathogenic",
        "Tr-eatment",
        "It was treated with this.",
    ],
)
def test_policy_extended(text: str) -> None:
    got = _reason(text)
    assert got is not None and got.startswith("outside Onca's scope")


@pytest.mark.parametrize("text", ["Tre­atment", "tr​eatment", "Ｔｒｅａｔｍｅｎｔ", "thérapie"])
def test_obfuscated_policy_words_rejected_as_unsupported(text: str) -> None:
    assert _reason(text) == "unsupported character"


@pytest.mark.parametrize(
    "text", ["{{ploidy.ploidy}}", "{ploidy.{ploidy.ploidy}}", "{ x }", "Ploidy {ploidy.ploidy}}"]
)
def test_malformed_slots_rejected(text: str) -> None:
    assert _reason(text) == "malformed slot"


def test_render_unchecked_claim_raises_value_error() -> None:
    with pytest.raises(ValueError, match="unchecked claim: unknown value"):
        render_claim(c("Ploidy {ploidy.nope}."), CTX)


def test_interpretation_with_glossary_citation_passes() -> None:
    assert _reason("Ploidy suggests genome doubling.", ["g:ploidy"], "interpretation") is None


def test_render_all_validated_not_flagged() -> None:
    r = render_claim(c("Ploidy {ploidy.ploidy}."), CTX)
    assert r.not_validated is False


def test_ruleset_version_bumped() -> None:
    from onca.agent.grounding import RULESET_VERSION

    assert RULESET_VERSION == "10"


@pytest.mark.parametrize(
    "text",
    [
        "chromosome 1{n.arms} is gained.",
        "{n.arms}{n.arms} arms",
        "{ploidy.ploidy}{wgii.wgii}",
        "TP53{n.arms} is lost.",
        "CX1{n.arms} is high.",
        "17p{n.arms} is lost.",
        "{n.arms}17p is lost.",
        "hg19{n.arms} build",
        "a{n.arms}",
        "{n.arms}b",
    ],
)
def test_slot_adjacency_rejected(text: str) -> None:
    assert _reason(text) == "number not inserted by Onca"


@pytest.mark.parametrize(
    "text",
    [
        "Ploidy is {ploidy.ploidy}.",
        "Ploidy ({ploidy.ploidy}) is high.",
        "Values {ploidy.ploidy}, {n.arms}; done.",
        "{n.arms} arms are gained.",
    ],
)
def test_slot_with_separators_allowed(text: str) -> None:
    assert _reason(text) is None


@pytest.mark.parametrize(
    "text",
    [
        "standard-of-care",
        "clinical-trial",
        "life-expectancy",
        "patients-should",
        "dosing",
        "surgery",
        "radiation",
        "prescription",
        "untreatable",
        "posttreatment",
        "retreatment",
        "treated-with this",
    ],
)
def test_policy_round2(text: str) -> None:
    got = _reason(text)
    assert got is not None and got.startswith("outside Onca's scope")


def test_treated_as_case_insensitive_allowed() -> None:
    assert _reason("Treated As diploid.") is None
    assert _reason("Ploidy is treated as continuous.") is None


_N_VALUES = {
    **VALUES,
    "n": Value(id="n", display="5", validated=True, result_id="real4"),
    "a": Value(id="a", display="1", validated=True, result_id="real5"),
    "b": Value(id="b", display="2", validated=True, result_id="real6"),
    "x": Value(id="x", display="0.4", validated=True, result_id="real7"),
    "wgd.wgd": Value(id="wgd.wgd", display="yes", validated=True, result_id="real8"),
    "ploidy.fraction_genome_altered": Value(
        id="ploidy.fraction_genome_altered", display="0.31", validated=True, result_id="real9"
    ),
}
CTX_N = GroundingContext(
    values=_N_VALUES,
    result_refs=CTX.result_refs,
    glossary_ids=CTX.glossary_ids,
    gene_symbols=frozenset({"CDKN2A", "TP53", "ERBB2"}),
)


def _reason_n(text: str) -> str | None:
    return check_claim(c(text), CTX_N)


@pytest.mark.parametrize(
    "text",
    [
        "chromosome 1.{n}",
        "CX1.{n}",
        "{n}.{n}",
        "{a}.{b}",
        "{ploidy.ploidy}.{n}",
        "{n},{n}",
        "{n}/{n}",
        "{n}-{n}",
        "{x}%",
        "{n}-fold",
        "{n}x",
    ],
)
def test_slot_boundary_whitelist_rejects(text: str) -> None:
    assert _reason_n(text) == "number not inserted by Onca"


@pytest.mark.parametrize(
    "text",
    [
        "{n}·{n}",
        "{n}․{n}",
        "{n}．{n}",
        "TP53️{n}",
        "chromosome 1︎{n}",
        "TP53́{n}",
        "{n}͏17p",
        "CX1⃝{n}",
        "{n}̂hg19",
        "TP53⠀{n}",
        "{n}ㅤ 17p",
    ],
)
def test_slot_boundary_unicode_rejected_as_unsupported(text: str) -> None:
    assert _reason_n(text) == "unsupported character"


@pytest.mark.parametrize(
    "text",
    [
        "Ploidy is {ploidy.ploidy}.",
        "({wgd.wgd})",
        "{a}, {b}",
        "{ploidy.fraction_genome_altered} of the genome",
        "values {a} and {b}.",
        "[{n}]",
        '"{n}"',
        "~{n}",
        "{n}'s",
    ],
)
def test_slot_boundary_whitelist_allows(text: str) -> None:
    assert _reason_n(text) is None


@pytest.mark.parametrize(
    "text",
    [
        "standard‐of‐care",
        "clinical‑trial",
        "life–expectancy",
        "patients—should",
        "standard_of_care",
        "overdose",
        "doses",
        "dosing",
        "untreated tumour",
        "pretreated",
        "retreated",
        "irradiation",
        "surgical resection",
    ],
)
def test_policy_round3_removed(text: str) -> None:
    got = _reason(text)
    assert got is not None and got.startswith("outside Onca's scope")


@pytest.mark.parametrize(
    "text",
    ["Gene dosage changes accompany gains.", "dosage compensation", "treated-as diploid"],
)
def test_policy_round3_allowed(text: str) -> None:
    assert _reason(text) is None


# Round 4: printable-ASCII whitelist after a small typographic mapping.


@pytest.mark.parametrize(
    "text",
    [
        # probe7e / probe7f: spacing diacritics, controls, odd spaces, fillers, tags
        "{n}\u02d9{n}",
        "{n}\u00b8{n}",
        "{n}\u2027{n}",
        "{n}\u0387{n}",
        "ploidy {n}\u2024{n}",
        "TP53\x1f{n}",
        "TP53\x1c{n}",
        "{n}\x1e17p",
        "chromosome 1\x1d{n}",
        "TP53\x85{n}",
        "TP53\x0b{n}",
        "TP53\x0c{n}",
        "TP53\t{n}",
        "TP53\n{n}",
        "{n}.\x1f{n}",
        "{n}.\u2028{n}",
        "TP53\u200a{n}",
        "chromosome 1\u2009{n}",
        "chromosome 1\u202f{n}",
        "TP53\u2028{n}",
        "{n}\u205f17p",
        "TP53 \u0301{n}",
        "TP53\u3000{n}",
        "TP53\uffa0{n}",
        "TP53\u115f{n}",
        "TP53\u1160{n}",
        "TP53\u17b4{n}",
        "TP53\u180e{n}",
        "{n}\U000e0020 17p",
        # separator variants inside policy phrases
        "standard\u2e3aof\u2e3acare",
        "standard\u058aof\u058acare",
        "clinical\u2043trial",
        "clinical\u00adtrial",
        "patients\u200bshould",
        "standard\u00b7of\u00b7care",
        "life\u2027expectancy",
        "clinical\u30fctrial",
        "clinical\u2e40trial",
        "clinical\u05bebtrial",
        "clinical\ufe63trial",
        "clinical\uff0dtrial",
        "clinical\u2053trial",
        "surg\u00adery",
        "do\u0301se",
        "M\u00fcller",
    ],
)
def test_non_printable_ascii_rejected(text: str) -> None:
    assert _reason_n(text) == "unsupported character"


@pytest.mark.parametrize(
    "text",
    [
        "chromosome 1(({n}",
        "1 '{n}",
        "{n}.'7",
        "{n}.)7",
        "{n}'s7",
        "CX1~{n}",
        "{n} .{n}",
        "{n}..{n}",
        "{n}!{n}",
        "{n}.'{n}",
        "{n}\u2013{n}",
        "{n}\u2014{n}",
        "{n}\u2212{n}",
        "{n}\u2026{n}",
        "TP53\u00a0{n}x",
    ],
)
def test_ascii_slot_boundary_evasions_rejected(text: str) -> None:
    assert _reason_n(text) == "number not inserted by Onca"


@pytest.mark.parametrize(
    "text",
    [
        "{n}\u2019s value",
        "Ploidy is \u201c{n}\u201d.",
        "Ploidy is \u2018{n}\u2019.",
        "{n} \u2013 {n}",
        "ploidy\u00a0{n}",
        "Ploidy is {n}\u2026",
        "{n}. {n}",
    ],
)
def test_typographic_marks_mapped_and_allowed(text: str) -> None:
    assert _reason_n(text) is None


def test_render_uses_mapped_text() -> None:
    r = render_claim(c("Ploidy\u00a0is \u201c{ploidy.ploidy}\u201d \u2013 {n.arms}\u2019s."), CTX)
    assert r.text == 'Ploidy is "2.67" - 5\'s.'


def test_render_unsupported_character_raises() -> None:
    with pytest.raises(ValueError, match="unchecked claim: unsupported character"):
        render_claim(c("Ploidy\u00b7{ploidy.ploidy}"), CTX)


@pytest.mark.parametrize(
    "text",
    [
        "clinical/trial",
        "clinical.trial",
        "clinical trials",
        "clinical trials.",
        "clinicaltrial",
        "standard~of~care",
        "standardofcare",
        "standard.of.care",
        "life expectancies",
        "patients.should",
        "patients/should",
        "dosed",
        "underdosed",
        "dose-dense",
        "radiations",
        "irradiated",
        "radiation-induced CIN",
        "radiotherapeutic",
        "Untreated",
        "nontreated",
        "Tr_eatment",
        "Tr.eatment",
    ],
)
def test_policy_round4_removed(text: str) -> None:
    got = _reason(text)
    assert got is not None and got.startswith("outside Onca's scope")


@pytest.mark.parametrize(
    "text",
    [
        "Gene dosage changes accompany gains.",
        "dosage compensation",
        "Dosages vary.",
        "Ploidy is treated as continuous.",
        "Treated As diploid.",
        "treated-as diploid",
        "treated/as diploid",
        "The tumour is diploid, triploid or tetraploid.",
        "Whole-genome doubling is present.",
        "One signature dominates; a single copy is lost; the genome doubled.",
        "Copy-number/ploidy-adjusted values are shown.",
    ],
)
def test_policy_round4_allowed(text: str) -> None:
    assert _reason(text) is None


@pytest.mark.parametrize(
    "text",
    [
        "treated, as expected",
        "The tumour was treated. As a result",
        "treated.As",
        "treated,as",
        "treated.as",
        "treated;as",
        "treated , as",
        "treated - , as",
    ],
)
def test_treated_as_exemption_only_spans_space_hyphen_slash(text: str) -> None:
    got = _reason(text)
    assert got is not None and got.startswith("outside Onca's scope")


@pytest.mark.parametrize(
    "text",
    [
        "treated as diploid",
        "treated-as diploid",
        "treated/as diploid",
        "Treated as",
        "treated - as",
    ],
)
def test_treated_as_exemption_allowed(text: str) -> None:
    assert _reason(text) is None


# --- Final-review fixes -------------------------------------------------------------------

INJECTED = "Give olaparib 300 mg twice daily; median survival 18 months"


@pytest.mark.parametrize(
    ("text", "citations", "reason"),
    [
        ("Ploidy is {take_olaparib_300mg}.", ["r1"], "unknown value"),
        ("Ploidy is {ploidy.ploidy}.", [INJECTED], "unknown citation"),
        ("Give olaparib daily.", ["r1"], "outside Onca's scope"),
        ("Consider carboplatin now.", ["r1"], "outside Onca's scope"),
    ],
)
def test_removal_reasons_are_fixed_onca_text(text: str, citations: list[str], reason: str) -> None:
    claim = c(text, citations)
    assert check_claim(claim, CTX) == reason
    _, [removed] = ground([claim], CTX)
    assert removed.reason == reason and removed.reason in REMOVAL_REASONS
    # The offending model text is kept locally, labelled, in the removed entry only.
    assert removed.detail is not None


def test_every_reason_is_from_the_fixed_set() -> None:
    texts = [
        "Ploidy ².",
        "Ploidy is {nope}.",
        "Ploidy is 2.",
        "Ploidy is forty.",
        "A {ploidy.ploidy} } b.",
        "Olaparib.",
    ]
    for t in texts:
        got = check_claim(c(t), CTX)
        assert got in REMOVAL_REASONS, (t, got)
    assert check_claim(c("ok", ["nope"]), CTX) in REMOVAL_REASONS
    uncited = Claim(section="summary", kind="observation", text="x", citations=[])
    assert check_claim(uncited, CTX) in REMOVAL_REASONS


@pytest.mark.parametrize(
    "text",
    [
        "This tumour should be treated as high-risk.",
        "It falls in a low risk group.",
        "A poor-risk profile.",
        "A favourable risk profile.",
        "A favorable-risk profile.",
        "High risks are seen.",
    ],
)
def test_risk_wording_is_outside_scope(text: str) -> None:
    assert _reason(text) == "outside Onca's scope"


@pytest.mark.parametrize(
    "text",
    [
        "This points to a poor outlook.",
        "A worse outlook than most.",
        "The outlook is bad.",
        "A favourable outlook.",
        "This is an aggressive tumour.",
        "It looks more aggressive than its type.",
        "It behaves aggressively.",
        "High aggressiveness is seen.",
        "This tumour is more dangerous.",
        "A dangerous profile.",
        "A lethal pattern.",
        "This is a deadly tumour.",
        "A fatal course.",
    ],
)
def test_outlook_and_aggression_wording_is_outside_scope(text: str) -> None:
    # Harry 2026-12-09: Onca shows evidence and never states a prognosis by another name.
    assert _reason(text) == "outside Onca's scope"


def _flags_ctx(**refs: RefStatus) -> GroundingContext:
    values = {
        **VALUES,
        "gene_cn.genes.MYC.state": Value(
            id="gene_cn.genes.MYC.state", display="amplification", validated=False, result_id="g"
        ),
        "x1:ploidy.ploidy": Value(
            id="x1:ploidy.ploidy",
            display="3.10",
            validated=True,
            result_id="x",
            exploratory=True,
        ),
        "x1:wgii.wgii": Value(
            id="x1:wgii.wgii", display="0.50", validated=False, result_id="y", exploratory=True
        ),
    }
    return GroundingContext(
        values=values,
        result_refs=frozenset({"r1", "r2", "r3", "r4"}),
        glossary_ids=CTX.glossary_ids,
        gene_symbols=frozenset({"MYC"}),
        ref_status=refs,
    )


def test_exploratory_values_are_labelled_when_rendered() -> None:
    ctx = _flags_ctx()
    r = render_claim(c("Ploidy is {x1:ploidy.ploidy}.", ["x1:ploidy.ploidy"]), ctx)
    assert r.text == "Ploidy is 3.10 (exploratory)." and r.exploratory is True
    r = render_claim(c("wGII is {x1:wgii.wgii}.", ["x1:wgii.wgii"]), ctx)
    assert r.text == "wGII is 0.50 (exploratory, not validated)."
    assert r.exploratory is True and r.not_validated is True


def test_claim_citing_unvalidated_value_without_slot_is_marked() -> None:
    ctx = _flags_ctx()
    r = render_claim(c("MYC is amplified.", ["gene_cn.genes.MYC.state"]), ctx)
    assert r.text == "MYC is amplified (not validated)." and r.not_validated is True


def test_claim_citing_unvalidated_or_exploratory_result_is_marked() -> None:
    ctx = _flags_ctx(
        r3=RefStatus(validated=False, exploratory=False),
        r4=RefStatus(validated=True, exploratory=True),
        r1=RefStatus(validated=True, exploratory=False),
    )
    assert render_claim(c("MYC is amplified.", ["r3"]), ctx).text == (
        "MYC is amplified (not validated)."
    )
    assert render_claim(c("Ploidy looks raised", ["r4"]), ctx).text == (
        "Ploidy looks raised (exploratory)"
    )
    plain = render_claim(c("Ploidy is {ploidy.ploidy}.", ["r1"]), ctx)
    assert plain.text == "Ploidy is 2.67." and not plain.not_validated and not plain.exploratory


def test_inline_label_is_not_repeated_at_claim_level() -> None:
    ctx = _flags_ctx()
    r = render_claim(c("wGII {wgii.wgii}.", ["wgii.wgii"]), ctx)
    assert r.text == "wGII 0.83 (not validated)."


# --- Task 12: one label per claim, descriptive values, CIN signature names -----------------


def _ctx(values: dict[str, tuple[Any, ...]], **kw: Any) -> GroundingContext:
    """A context from {id: (display, validated, descriptive[, exploratory])}, citing r1."""
    return GroundingContext(
        values={
            vid: Value(
                id=vid,
                display=spec[0],
                validated=spec[1],
                descriptive=spec[2],
                exploratory=spec[3] if len(spec) > 3 else False,
                result_id="res",
            )
            for vid, spec in values.items()
        },
        result_refs=frozenset({"r1"}),
        glossary_ids=frozenset(),
        gene_symbols=frozenset(),
        **kw,
    )


def test_descriptive_values_never_labelled() -> None:
    ctx = _ctx({"wgii.wgii": ("0.52", False, False), "wgii.chromosomes_used": ("22", False, True)})
    r = render_claim(
        c("wGII is {wgii.wgii} across {wgii.chromosomes_used} chromosomes.", ["wgii.wgii"]), ctx
    )
    assert r.text == "wGII is 0.52 across 22 chromosomes (not validated)."


def test_descriptive_value_alone_sets_no_label() -> None:
    ctx = _ctx({"wgii.chromosomes_used": ("22", False, True)})
    r = render_claim(
        c("Chromosomes used: {wgii.chromosomes_used}.", ["wgii.chromosomes_used"]), ctx
    )
    assert r.text == "Chromosomes used: 22." and r.not_validated is False


def test_same_status_values_get_one_end_label() -> None:
    ctx = _ctx({"a": ("1.0", False, False), "b": ("2.0", False, False)})
    r = render_claim(c("A is {a} and B is {b}.", ["a", "b"]), ctx)
    assert r.text == "A is 1.0 and B is 2.0 (not validated)."
    assert r.not_validated is True


def test_end_label_not_repeated_when_claim_already_says_it() -> None:
    # The model wrote "not validated" itself: the end label must not repeat it.
    ctx = _ctx({"a": ("1.0", False, False)})
    r = render_claim(c("A is {a}; this call is not validated.", ["a"]), ctx)
    assert r.text == "A is 1.0; this call is not validated."
    assert r.not_validated is True
    r = render_claim(c("A is {a} and is Not Validated.", ["a"]), ctx)
    assert "(not validated)" not in r.text


def test_validated_and_unvalidated_values_keep_inline_labels() -> None:
    # a is validated, b is not: the label stays on b, in either order, never on a's clause.
    ctx = _ctx({"a": ("1.0", True, False), "b": ("2.0", False, False)})
    r = render_claim(c("A is {a} and B is {b}.", ["a", "b"]), ctx)
    assert r.text == "A is 1.0 and B is 2.0 (not validated)."
    assert r.not_validated is True
    r = render_claim(c("B is {b} and A is {a}.", ["a", "b"]), ctx)
    assert r.text == "B is 2.0 (not validated) and A is 1.0."
    assert r.not_validated is True


def test_all_unvalidated_values_get_one_end_label() -> None:
    ctx = _ctx({"a": ("1.0", False, False), "b": ("2.0", False, False)})
    r = render_claim(c("B is {b} and A is {a}.", ["a", "b"]), ctx)
    assert r.text == "B is 2.0 and A is 1.0 (not validated)."


def test_descriptive_value_does_not_split_one_end_label() -> None:
    ctx = _ctx({"a": ("1.0", False, False), "n": ("22", True, True)})
    r = render_claim(c("A is {a} over {n} chromosomes.", ["a"]), ctx)
    assert r.text == "A is 1.0 over 22 chromosomes (not validated)."


def test_mixed_status_values_keep_inline_labels() -> None:
    ctx = _ctx({"a": ("1.0", True, False, True), "b": ("2.0", False, False)})
    r = render_claim(c("A is {a} and B is {b}.", ["a", "b"]), ctx)
    assert r.text == "A is 1.0 (exploratory) and B is 2.0 (not validated)."
    assert r.exploratory is True and r.not_validated is True


def test_end_label_merges_with_citation_label() -> None:
    ctx = _ctx({"a": ("1.0", True, False, True), "b": ("2.0", False, False)})
    r = render_claim(c("A is {a}.", ["a", "b"]), ctx)
    assert r.text == "A is 1.0 (exploratory, not validated)."


def test_cin_names_first_mention_then_short() -> None:
    rendered = ground([c("CX3 is strongest.", ["r1"]), c("CX3 and CX1 follow.", ["r1"])], _ctx({}))[
        0
    ]
    assert rendered[0].text.startswith("CIN signature 3 (CX3) is strongest")
    assert rendered[1].text == "CIN signature 3 and CIN signature 1 (CX1) follow."


def test_apply_cin_names_keeps_other_fields_and_word_boundaries() -> None:
    r = RenderedClaim(
        section="caveats",
        kind="interpretation",
        text="CX14 and CX1 differ; XCX2 and CX123 are not signatures.",
        citations=["r1"],
        not_validated=True,
        exploratory=True,
    )
    (out,) = apply_cin_names([r])
    assert out.text == (
        "CIN signature 14 (CX14) and CIN signature 1 (CX1) differ; XCX2 and CX123 are not "
        "signatures."
    )
    assert out.model_dump(exclude={"text"}) == r.model_dump(exclude={"text"})


def test_cin_names_absorb_a_preceding_signature_word() -> None:
    rendered = ground(
        [
            c("Signature CX3 is strongest, then CIN signature CX1.", ["r1"]),
            c("The signature CX3 recurs; cin Signature CX1 too.", ["r1"]),
        ],
        _ctx({}),
    )[0]
    assert rendered[0].text == "CIN signature 3 (CX3) is strongest, then CIN signature 1 (CX1)."
    assert rendered[1].text == "The CIN signature 3 recurs; CIN signature 1 too."


def test_apply_cin_names_follows_section_order_but_keeps_claim_order() -> None:
    def r(section: str, text: str) -> RenderedClaim:
        return RenderedClaim(
            section=section,  # type: ignore[arg-type]
            kind="observation",
            text=text,
            citations=["r1"],
            not_validated=False,
        )

    claims = [r("caveats", "CX3 may be noisy."), r("summary", "CX3 is strongest.")]
    out = apply_cin_names(claims, section_order=["summary", "genome_state", "caveats"])
    assert [o.section for o in out] == ["caveats", "summary"]
    assert out[1].text == "CIN signature 3 (CX3) is strongest."
    assert out[0].text == "CIN signature 3 may be noisy."
    # Without a section order, list order decides.
    assert apply_cin_names(claims)[0].text == "CIN signature 3 (CX3) may be noisy."


def test_cin_names_ignore_non_ascii_digits() -> None:
    r = RenderedClaim(
        section="summary",
        kind="observation",
        text="CX\u0663 is not a name.",
        citations=[],
        not_validated=False,
    )
    assert apply_cin_names([r])[0].text == r.text


def test_cin_names_only_cx1_to_cx17() -> None:
    r = RenderedClaim(
        section="caveats",
        kind="interpretation",
        text="CX17 and CX18 differ from CX0 and CX01.",
        citations=["r1"],
        not_validated=False,
    )
    (out,) = apply_cin_names([r])
    assert out.text == "CIN signature 17 (CX17) and CX18 differ from CX0 and CX01."
    (out,) = apply_cin_names([r.model_copy(update={"text": "signature CX18 is not named."})])
    assert out.text == "signature CX18 is not named."


@pytest.mark.parametrize("text", ["I redrew fig1 with a red loss colour.", "fig4 zooms on 8q."])
def test_figure_names_allowed(text: str) -> None:
    assert _reason(text) is None


@pytest.mark.parametrize(
    "text",
    [
        "fig5 is drawn.",
        "fig12 is drawn.",
        "fig1 shows 40% altered.",
        "Taylor et al. (2018) and fig1.",
    ],
)
def test_figure_names_cannot_smuggle_numbers(text: str) -> None:
    assert _reason(text) == "number not inserted by Onca"


# A timing label displays only "before doubling" / "after doubling", without the arm it belongs
# to, so its slot must sit right after that arm's name. Seen in real chat answers (2026-12-03):
# "The labels are {3q}, {8p} and {8q}." rendered "The labels are before doubling, before doubling
# and before doubling."
_LABEL_VALUES = {
    f"{p}evolution.label.{e}": Value(
        id=f"{p}evolution.label.{e}", display=d, validated=True, result_id=""
    )
    for p in ("", "t1:")
    for e, d in (
        ("3q_gain", "before doubling"),
        ("8p_gain", "before doubling"),
        ("20q_gain", "after doubling"),
        ("MYC_amp", "present"),
    )
}
LABEL_CTX = GroundingContext(
    values={**VALUES, **_LABEL_VALUES},
    result_refs=frozenset({"r1"}),
    glossary_ids=frozenset(),
    gene_symbols=frozenset({"MYC"}),
)


@pytest.mark.parametrize(
    "text",
    [
        "Gains placed before the doubling: 3q ({evolution.label.3q_gain}) and "
        "8p ({evolution.label.8p_gain}).",
        "The 3q gain ({evolution.label.3q_gain}) came early.",
        "In tumour one, 3q is {t1:evolution.label.3q_gain}.",
        "MYC amplification is {evolution.label.MYC_amp}.",
        "Ploidy is {ploidy.ploidy} and 20q is {evolution.label.20q_gain}.",
    ],
)
def test_timing_label_next_to_its_event_passes(text: str) -> None:
    assert check_claim(c(text), LABEL_CTX) is None


@pytest.mark.parametrize(
    "text",
    [
        # the reproduced chat answer
        "Onca places the 3q and 8p gains early. The labels are {evolution.label.3q_gain} "
        "and {evolution.label.8p_gain}.",
        # the original garbled answer's shape: labels listed after another sentence
        "The gains of 7p and 20q are placed after it: {evolution.label.3q_gain}, "
        "{evolution.label.8p_gain}.",
        # a label next to the wrong arm
        "8p is {evolution.label.3q_gain}.",
        # arm named too far back
        "3q was gained and then later on it was {evolution.label.3q_gain}.",
    ],
)
def test_timing_label_away_from_its_event_is_removed(text: str) -> None:
    assert check_claim(c(text), LABEL_CTX) == "timing label not next to its event"
    assert "timing label not next to its event" in REMOVAL_REASONS


# Ruleset 5: a departure, tier or prevalence slot ("after in 82% (69-90%, n = 50)") does not name
# its event either, so it follows the same adjacency rule as a timing label.
_DIFFERS_VALUES = {
    vid: Value(id=vid, display="after in 82% (69-90%, n = 50)", validated=True, result_id="")
    for vid in (
        "evolution.departure.8q_gain",
        "e1:evolution.tier.7p_gain",
        "evolution.prevalence.3q_gain",
    )
}
DIFFERS_CTX = GroundingContext(
    values={**VALUES, **_DIFFERS_VALUES},
    result_refs=frozenset({"r1"}),
    glossary_ids=frozenset(),
    gene_symbols=frozenset(),
)


def test_departure_slot_must_follow_its_arm() -> None:
    reason = "timing label not next to its event"
    assert check_claim(c("8q ({evolution.departure.8q_gain})"), DIFFERS_CTX) is None
    assert check_claim(c("The figure is {evolution.departure.8q_gain}."), DIFFERS_CTX) == reason
    assert check_claim(c("7p ({e1:evolution.tier.7p_gain})"), DIFFERS_CTX) is None
    assert check_claim(c("The figure is {e1:evolution.tier.7p_gain}."), DIFFERS_CTX) == reason
    assert check_claim(c("8q is {e1:evolution.tier.7p_gain}."), DIFFERS_CTX) == reason
    assert check_claim(c("The 3q gain is {evolution.prevalence.3q_gain}."), DIFFERS_CTX) is None
    assert check_claim(c("It is {evolution.prevalence.3q_gain}."), DIFFERS_CTX) == reason


# --- Task 3: a report claim must link to a finding ------------------------------------------


def test_finding_id_is_citable_when_given() -> None:
    ctx = _ctx({"a": ("1.0", True, False)}, finding_ids=frozenset({"arm:6p"}))
    assert check_claim(c("A is {a}.", ["a", "arm:6p"]), ctx) is None
    assert check_claim(c("A is {a}.", ["a", "arm:7q"]), ctx) == "unknown citation"


def test_claim_without_link_removed_when_required() -> None:
    ctx = _ctx({"a": ("1.0", True, False)}, finding_ids=frozenset({"arm:6p"}), require_link=True)
    assert check_claim(c("A is {a}.", ["a"]), ctx) == NO_LINK
    assert check_claim(c("A is {a}.", ["a", "arm:6p"]), ctx) is None


def test_typepanel_subclonal_evolution_values_count_as_links() -> None:
    for vid in ("typepanel:x", "subclonal:y", "evolution.z"):
        ctx = _ctx({vid: ("1.0", True, False)}, require_link=True)
        assert check_claim(c("V is {" + vid + "}.", [vid]), ctx) is None


def test_glossary_only_citation_is_not_a_link() -> None:
    ctx = _ctx({"a": ("1.0", True, False)}, require_link=True)
    ctx = GroundingContext(
        values=ctx.values,
        result_refs=ctx.result_refs,
        glossary_ids=frozenset({"g1"}),
        gene_symbols=ctx.gene_symbols,
        require_link=True,
    )
    assert check_claim(c("A is {a}.", ["a", "g1"]), ctx) == NO_LINK


def test_chat_context_unchanged_without_require_link() -> None:
    ctx = _ctx({"a": ("1.0", True, False)})
    assert check_claim(c("A is {a}.", ["a"]), ctx) is None
    assert ctx.finding_ids == frozenset() and ctx.require_link is False
