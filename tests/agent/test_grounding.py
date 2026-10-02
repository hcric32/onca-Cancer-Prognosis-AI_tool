import pytest

from onca.agent.glossary import load_glossary
from onca.agent.grounding import (
    POLICY,
    Claim,
    GroundingContext,
    check_claim,
    ground,
    panel_symbols,
    render_claim,
)
from onca.agent.summaries import Value

VALUES = {
    "ploidy.ploidy": Value(id="ploidy.ploidy", display="2.67", validated=True, result_id="real1"),
    "wgii.wgii": Value(id="wgii.wgii", display="0.83", validated=False, result_id="real2"),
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
        ("Ploidy is {ploidy.nope}.", "unknown value: ploidy.nope"),
        ("Fine text.", "unknown citation: r9"),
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
