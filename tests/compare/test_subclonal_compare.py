"""Subclonal evidence side by side on the comparison page and summary."""

from __future__ import annotations

from pathlib import Path

from onca.compare.output import (
    SUBCLONAL_TITLE,
    build_comparison,
    subclonal_notes,
    subclonal_table,
    summary_text,
)
from onca.compare.tumourset import load_tumour_set
from onca.evidence.build import run_analysis_with_evidence
from onca.evidence.bundle import write_bundle
from onca.params import resolve_compare_params
from onca.results import write_results
from onca.subclonal_display import CLONAL_FRACTION_NOTE, CREDIT_LINE, NOT_AVAILABLE_OLD
from onca.tools.registry import default_tools
from tests.helpers import busy_profile
from tests.test_cin_signatures import FakeBackend
from tests.test_subclonal_display import _ev


def _tumour(root: Path, label: str, *, subclonal: object, given: bool | None) -> Path:
    results, bundle = run_analysis_with_evidence(
        busy_profile(), default_tools(FakeBackend()), cancer_type="BRCA"
    )
    results = results.model_copy(update={"subclonal": subclonal, "mutations_given": given})
    out = root / "analyses" / label
    out.mkdir(parents=True)
    write_results(results, out / "results.json")
    write_bundle(bundle, out, out / "results.json")
    return out / "results.json"


def test_compare_mixes_old_and_new(tmp_path: Path) -> None:
    new = _tumour(tmp_path, "A", subclonal=_ev("yes"), given=True)
    old = _tumour(tmp_path, "B", subclonal=None, given=None)
    none = _tumour(tmp_path, "C", subclonal=None, given=False)
    ts = load_tumour_set([("A", new), ("B", old), ("C", none)], None, False)
    cf = build_comparison(ts, resolve_compare_params({}))
    a, b, c = cf.subclonal
    assert a.available and a.answer == "yes" and a.badge == "not validated"
    assert (a.clonal_fraction, a.nrpcc, a.n_snvs) == ("0.62", "18", "3412")
    assert not b.available and b.answer == NOT_AVAILABLE_OLD
    assert not c.available and "add a mutation file" in c.answer
    rows = {r["measure"]: [x["text"] for x in r["cells"]] for r in subclonal_table(cf.subclonal)}
    assert rows["Answer"][1] == NOT_AVAILABLE_OLD
    assert rows["nrpcc"] == ["18", "-", "-"]
    text = summary_text(cf)
    assert f"{SUBCLONAL_TITLE}:" in text and NOT_AVAILABLE_OLD in text
    # The reads-high note and the S1 credit line once, after the clonal fractions.
    assert subclonal_notes(cf.subclonal) == [CLONAL_FRACTION_NOTE, CREDIT_LINE]
    assert text.count(CLONAL_FRACTION_NOTE) == 1 and text.count(CREDIT_LINE) == 1
    assert text.index("clonal fraction 0.62") < text.index(CLONAL_FRACTION_NOTE)


def test_no_note_when_no_tumour_has_a_clonal_fraction(tmp_path: Path) -> None:
    old = _tumour(tmp_path, "B", subclonal=None, given=None)
    none = _tumour(tmp_path, "C", subclonal=None, given=False)
    ts = load_tumour_set([("B", old), ("C", none)], None, False)
    cf = build_comparison(ts, resolve_compare_params({}))
    assert subclonal_notes(cf.subclonal) == []
    assert CLONAL_FRACTION_NOTE not in summary_text(cf)


def test_old_comparison_file_still_reads() -> None:
    from onca.compare.model import ComparisonFile

    assert ComparisonFile.model_fields["subclonal"].default_factory is list


def test_compare_clonal_fraction_labelled_by_its_own_flag(tmp_path: Path) -> None:
    e = _ev("yes", validated=True, clonal_fraction_validated=False)
    a = _tumour(tmp_path, "A", subclonal=e, given=True)
    b = _tumour(tmp_path, "B", subclonal=None, given=False)
    cf = build_comparison(
        load_tumour_set([("A", a), ("B", b)], None, False), resolve_compare_params({})
    )
    side = cf.subclonal[0]
    assert side.badge == "validated"
    assert side.clonal_fraction == "0.62 (not validated)"
    assert "clonal fraction 0.62 (not validated)" in summary_text(cf)


def test_refusal_has_no_badge_and_shows_reasons(tmp_path: Path) -> None:
    from onca.subclonal import evidence as ev

    refused = _ev("not_enough_data", reasons=[ev.REASON_COLLAPSE], snv_ccfs=[])
    a = _tumour(tmp_path, "A", subclonal=refused, given=True)
    b = _tumour(tmp_path, "B", subclonal=_ev("yes"), given=True)
    cf = build_comparison(
        load_tumour_set([("A", a), ("B", b)], None, False), resolve_compare_params({})
    )
    side = cf.subclonal[0]
    assert side.badge == ""
    rows = {r["measure"]: r["cells"] for r in subclonal_table(cf.subclonal)}
    assert rows["Status (presence)"][0]["text"] == "-"
    assert rows["Status (presence)"][1]["text"] == "not validated"
    assert rows["Answer"][0]["reasons"] == [ev.REASON_COLLAPSE]
    assert rows["Answer"][1]["reasons"] == []
    text = summary_text(cf)
    a_line = next(x for x in text.splitlines() if x.strip().startswith("A: not enough data"))
    assert "validated" not in a_line
    assert ev.REASON_COLLAPSE in text


def test_no_clone_count_in_compare_summary(tmp_path: Path) -> None:
    from tests.test_subclonal_display import COUNT

    a = _tumour(tmp_path, "A", subclonal=_ev("yes"), given=True)
    b = _tumour(tmp_path, "B", subclonal=_ev("no"), given=True)
    cf = build_comparison(
        load_tumour_set([("A", a), ("B", b)], None, False), resolve_compare_params({})
    )
    assert COUNT.search(summary_text(cf)) is None


def test_old_comparison_json_without_subclonal_loads(tmp_path: Path) -> None:
    from onca.compare.model import ComparisonFile

    a = _tumour(tmp_path, "A", subclonal=_ev("yes"), given=True)
    b = _tumour(tmp_path, "B", subclonal=None, given=False)
    cf = build_comparison(
        load_tumour_set([("A", a), ("B", b)], None, False), resolve_compare_params({})
    )
    data = cf.model_dump(mode="json")
    del data["subclonal"]
    old = ComparisonFile.model_validate(data)
    assert old.subclonal == []


def test_low_overlap_is_said_under_the_answer(tmp_path: Path) -> None:
    from onca.subclonal_display import LOW_OVERLAP

    a = _tumour(tmp_path, "A", subclonal=_ev("yes", qc_flags=["low_snv_overlap"]), given=True)
    b = _tumour(tmp_path, "B", subclonal=_ev("yes"), given=True)
    cf = build_comparison(
        load_tumour_set([("A", a), ("B", b)], None, False), resolve_compare_params({})
    )
    assert [side.reasons for side in cf.subclonal] == [[LOW_OVERLAP], []]
    assert LOW_OVERLAP in summary_text(cf)
