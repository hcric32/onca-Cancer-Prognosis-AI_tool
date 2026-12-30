"""The two labels on the page, in figures, comparisons and the other displays (label split,
2026-12-27, stage 4)."""

from __future__ import annotations

import pytest

from onca.compare.model import ComparisonFile, Pair, ValuePair
from onca.compare.output import _note_words, has_old_labels, summary_text
from onca.evolution.display import event_badge, evidence_table_rows, labels_note, table_notes
from onca.evolution.model import PathEvent
from onca.subclonal.evidence import SubclonalEvidence
from onca.subclonal_display import badge, clonal_fraction_line
from onca.type_panel_compute import PanelRow
from onca.type_panel_display import row_labels
from onca.validation_wording import (
    PREDATES_LABELS,
    PREDATES_SOME,
    is_old_label,
    label_words,
    short_label,
    supported,
)
from tests.evolution_helpers import ev, reading

GAIN = label_words("evolution.timing.gain")


def _event(event_id: str, labels: str | None = GAIN, validated: bool = False) -> PathEvent:
    return ev(event_id, counts=validated).model_copy(update={"labels": labels})


def test_short_label_keeps_the_source_and_never_hides_a_failed_calculation() -> None:
    assert short_label(label_words("ploidy")) == "independent evidence: disagrees (ABSOLUTE)"
    whole = label_words("cin_signatures", outside=True)
    assert short_label(whole) == whole and "calculated correctly: no (" in whole
    assert short_label("not validated") == "not validated"


@pytest.mark.parametrize(
    ("key", "said"),
    [("aneuploidy", True), ("gene_cn.amplification", True), ("ploidy", False), ("loh", False)],
)
def test_only_agreement_goes_unsaid(key: str, said: bool) -> None:
    assert supported(label_words(key)) is said
    assert not supported(label_words(key, custom=True))
    assert not supported(label_words(key, outside=True))


def test_support_in_other_tumours_is_not_agreement() -> None:
    assert not supported(label_words("two_hit.likely.tp53_one_copy_wgs"))


def test_old_labels_are_recognised() -> None:
    assert supported("validated, see caveat") and not supported("not validated")
    assert is_old_label("not validated") and is_old_label("validated")
    assert not is_old_label(GAIN) and not is_old_label("")


def test_evolution_rows_give_the_short_label_and_the_note_gives_both() -> None:
    r = reading(have=[_event("8q_gain"), _event("17p_loss")])
    assert {x["badge"] for x in evidence_table_rows(r)} == {"independent evidence: not tested"}
    assert labels_note(r) == f"Labels for gain timing, loss timing: {GAIN}."
    assert len(table_notes(r)) == 2  # the labels, then the gain-timing caveat


def test_a_reading_saved_before_the_labels_keeps_its_words() -> None:
    old = [_event("8q_gain", None, validated=True), _event("17p_loss", None)]
    assert [event_badge(e) for e in old] == ["validated", "not validated"]
    assert labels_note(reading(have=old)) is None
    assert "labels" not in old[0].model_dump()  # written as it was


def _subclonal(**fields: object) -> SubclonalEvidence:
    base: dict[str, object] = {
        "answer": "yes",
        "reasons": [],
        "clonal_fraction": 0.62,
        "uncertainty": 0.15,
        "n_snvs": 500,
        "nrpcc": 20.0,
        "purity_used": 0.7,
        "purity_source": "user",
        "assay": "wgs",
        "snv_ccfs": [],
        "pyclone_version": None,
        "cutoffs": {},
        "validated": True,
        "qc_flags": [],
    }
    return SubclonalEvidence.model_validate({**base, **fields})


def test_subclonal_labels() -> None:
    fraction = label_words("subclonal.clonal_fraction")
    new = _subclonal(labels=label_words("subclonal.presence"), clonal_fraction_labels=fraction)
    assert badge(new).endswith("agrees (simulated tumours)")
    assert str(clonal_fraction_line(new)).endswith("disagrees (simulated tumours))")
    old = _subclonal()
    assert badge(old) == "validated" and "labels" not in old.model_dump()


def test_panel_row_labels() -> None:
    row = PanelRow(
        measure="wgii.wgii",
        value=0.3,
        percentile=50,
        lo=40,
        hi=60,
        n=100,
        validated=True,
        reason=None,
        source_result_id="r",
    )
    assert row_labels(row) == "validated" and "labels" not in row.model_dump()
    assert row_labels(row.model_copy(update={"labels": label_words("wgii")})).startswith("calc")


def test_comparison_note_names_each_tumour_when_labels_differ() -> None:
    a, b = label_words("ploidy"), label_words("ploidy", custom=True)
    assert _note_words([("A", True, a), ("B", True, a)]) == short_label(a)
    assert _note_words([("A", True, a), ("B", True, b)]) == (
        f"A: {short_label(a)}; B: {short_label(b)}"
    )
    agrees = label_words("aneuploidy")
    assert _note_words([("A", True, agrees), ("B", True, agrees)]) == ""


@pytest.mark.parametrize(("word", "old"), [("not validated", True), (GAIN, False), ("", False)])
def test_a_comparison_with_old_labels_says_so(word: str, old: bool) -> None:
    v = ValuePair(
        key="ploidy", title="Ploidy", a=2.0, b=3.0, a_display="2", b_display="3", difference=1.0
    )
    pair = Pair(
        a="A",
        b="B",
        caveats=[],
        comparisons=[],
        values=[v.model_copy(update={"a_validation": word})],
    )
    cf = ComparisonFile(
        onca_version="t",
        created_at="t",
        related=False,
        relationship="",
        baseline=None,
        params={},
        tumours=[],
        pairs=[pair],
    )
    assert has_old_labels(cf) is old
    assert (PREDATES_LABELS in summary_text(cf)) is old
    # Beside a new label, the note says which analyses it is about.
    mixed = v.model_copy(update={"a_validation": word, "b_validation": GAIN})
    cf.pairs[0] = pair.model_copy(update={"values": [mixed]})
    assert (PREDATES_SOME in summary_text(cf)) is old
    assert PREDATES_LABELS not in summary_text(cf)
