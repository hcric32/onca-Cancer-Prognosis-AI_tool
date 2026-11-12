"""Comparisons carry the worse input-quality verdict of each pair (QC spec §4.4)."""

import json
from dataclasses import replace
from pathlib import Path

from onca.compare.match import compare_pair
from onca.compare.model import ComparisonFile
from onca.compare.output import (
    build_comparison,
    comparison_tables,
    pair_quality_text,
    read_comparison,
    summary_text,
    write_comparison,
)
from onca.compare.tumourset import Tumour, TumourSet, load_tumour_set
from onca.figures.compare_data import comparison_tables as figure_comparison_tables
from onca.figures.compare_data import load_comparison_input
from onca.figures.options import resolve_options
from onca.figures.render import _comparison_notes
from onca.qc import QUALITY_NOT_RUN_TEXT, QCVerdict, not_run_line, worse_verdict
from tests.compare.helpers import analysed

PARAMS = {"compare.region_overlap": 0.5}


def _qc(level: str) -> QCVerdict:
    return QCVerdict(
        verdict=level,  # type: ignore[arg-type]
        checks=[],
        not_run=[],
        thresholds_approved=True,
        registry_version="t",
        purity=None,
        deep_deletion_purity_note=False,
    )


def _tumours(tmp_path: Path, qa: str | None, qb: str | None) -> tuple[Tumour, Tumour]:
    ts = load_tumour_set(
        [("A", analysed(tmp_path, "A")), ("B", analysed(tmp_path, "B"))], "A", True
    )
    a, b = ts.tumours
    return (
        replace(a, results=a.results.model_copy(update={"qc": qa and _qc(qa)})),
        replace(b, results=b.results.model_copy(update={"qc": qb and _qc(qb)})),
    )


def test_worse_verdict_order() -> None:
    p, w, f = _qc("passes"), _qc("passes_with_warnings"), _qc("fails")
    assert worse_verdict(p, p) == "passes"
    assert worse_verdict(p, w) == "passes_with_warnings"
    assert worse_verdict(f, w) == worse_verdict(w, f) == "fails"
    assert worse_verdict(None, p) is None and worse_verdict(p, None) is None


def test_pass_and_fail_pair_says_fails_with_both_shown(tmp_path: Path) -> None:
    a, b = _tumours(tmp_path, "passes", "fails")
    pair = compare_pair(a, b, 0.5)
    assert pair.quality == (
        f"Input quality for this pair: fails (A: passes; B: fails). {not_run_line()}"
    )
    ts = TumourSet((a, b), "A", True)
    assert pair.quality in summary_text(build_comparison(ts, PARAMS))


def test_two_passes_pass(tmp_path: Path) -> None:
    a, b = _tumours(tmp_path, "passes", "passes")
    assert compare_pair(a, b, 0.5).quality == (
        f"Input quality for this pair: passes (A: passes; B: passes). {not_run_line()}"
    )


def test_pre_qc_tumour_is_named_and_does_not_crash(tmp_path: Path) -> None:
    a, b = _tumours(tmp_path, "passes", None)
    pair = compare_pair(a, b, 0.5)
    assert pair.quality == (
        f"Input quality for this pair: {QUALITY_NOT_RUN_TEXT} for B (A: passes). {not_run_line()}"
    )
    reverse = compare_pair(*_tumours(tmp_path, None, "fails"), 0.5)
    assert "for A (B: fails)" in reverse.quality
    both = compare_pair(*_tumours(tmp_path, None, None), 0.5)
    assert both.quality.endswith("for A and B")


def test_old_comparison_without_quality_still_loads(tmp_path: Path) -> None:
    a, b = _tumours(tmp_path, "passes", "fails")
    ts = TumourSet((a, b), "A", True)
    cf = build_comparison(ts, PARAMS)
    path = write_comparison(cf, comparison_tables(cf, ts), tmp_path / "cmp")
    data = json.loads(path.read_text(encoding="utf-8"))
    for p in data["pairs"]:
        del p["quality"]
    path.write_text(json.dumps(data), encoding="utf-8")
    old = read_comparison(path)
    assert isinstance(old, ComparisonFile) and old.pairs[0].quality == ""
    assert f"Input quality for this pair: {QUALITY_NOT_RUN_TEXT}" in summary_text(old)
    assert pair_quality_text(old.pairs[0]) == f"Input quality for this pair: {QUALITY_NOT_RUN_TEXT}"
    opts = resolve_options({}, {})
    t = figure_comparison_tables(load_comparison_input(path, opts), opts)
    assert t.quality == [pair_quality_text(old.pairs[0])]
    assert pair_quality_text(old.pairs[0]) in _comparison_notes(t, opts)
