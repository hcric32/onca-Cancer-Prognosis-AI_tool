"""The TCGA type comparison side by side on the comparison page, summary and figure 6."""

from __future__ import annotations

import json
from pathlib import Path

import vl_convert as vlc

from onca.compare.model import ComparisonFile, PanelSide
from onca.compare.output import (
    PANEL_TITLE,
    build_comparison,
    comparison_tables,
    panel_lines,
    panel_table,
    summary_text,
    write_comparison,
)
from onca.compare.tumourset import TumourSet, load_tumour_set
from onca.evidence.build import run_analysis_with_evidence
from onca.evidence.bundle import write_bundle
from onca.figures import compare_charts as CC
from onca.figures import compare_data as CD
from onca.figures.compare_data import load_comparison_input
from onca.figures.options import resolve_options
from onca.params import resolve_compare_params
from onca.results import write_results
from onca.tools.registry import default_tools
from onca.type_panel_display import NOT_AVAILABLE_OLD, measure_name, ordinal
from tests.helpers import busy_profile
from tests.test_cin_signatures import FakeBackend

OPTS = resolve_options({}, {})


def _tumour(root: Path, label: str, cancer_type: str | None, *, old: bool = False) -> Path:
    results, bundle = run_analysis_with_evidence(
        busy_profile(), default_tools(FakeBackend()), cancer_type=cancer_type
    )
    if old:
        results = results.model_copy(update={"type_panel": None})
    out = root / "analyses" / label
    out.mkdir(parents=True)
    write_results(results, out / "results.json")
    write_bundle(bundle, out, out / "results.json")
    return out / "results.json"


def _set(tmp_path: Path, *tumours: tuple[str, str | None, bool]) -> TumourSet:
    specs = [(label, _tumour(tmp_path, label, ct, old=old)) for label, ct, old in tumours]
    return load_tumour_set(specs, None, False)


def _cf(ts: TumourSet) -> ComparisonFile:
    return build_comparison(ts, resolve_compare_params({}))


def test_side_by_side_rows(tmp_path: Path) -> None:
    ts = _set(tmp_path, ("A", "BRCA", False), ("B", "BRCA", False))
    cf = _cf(ts)
    assert [s.label for s in cf.type_panel] == ["A", "B"]
    a = ts.tumours[0].results.type_panel
    assert a is not None
    assert cf.type_panel[0].header == f"TCGA BRCA (n = {a.n})"
    rows = panel_table(cf.type_panel)
    assert [r["measure"] for r in rows] == [measure_name(x.measure) for x in a.rows]
    first = a.rows[0]
    assert first.percentile is not None and first.lo is not None and first.hi is not None
    cell = rows[0]["cells"][0]
    assert cell["text"] == (
        f"{ordinal(round(first.percentile))} "
        f"({ordinal(round(first.lo))}-{ordinal(round(first.hi))})"
    )
    assert cell["badge"].startswith("calculated correctly: ")
    text = summary_text(cf)
    assert PANEL_TITLE in text and "A: TCGA BRCA" in text


def test_comparison_with_old_result_panel(tmp_path: Path) -> None:
    ts = _set(tmp_path, ("A", "BRCA", False), ("OLD", "BRCA", True))
    cf = _cf(ts)
    old = cf.type_panel[1]
    assert not old.available and old.header == NOT_AVAILABLE_OLD
    rows = panel_table(cf.type_panel)
    assert rows and all(r["cells"][1]["text"] == "-" for r in rows)
    assert f"OLD: {NOT_AVAILABLE_OLD}" in summary_text(cf)
    # an old comparison file (no type_panel key) still reads
    data = json.loads(cf.model_dump_json())
    del data["type_panel"]
    assert ComparisonFile.model_validate(data).type_panel == []


def test_mixed_types_name_their_own_type(tmp_path: Path) -> None:
    ts = _set(tmp_path, ("A", "BRCA", False), ("B", "LUAD", False))
    cf = _cf(ts)
    assert cf.type_panel[0].header.startswith("TCGA BRCA (n = ")
    assert cf.type_panel[1].header.startswith("TCGA LUAD (n = ")
    assert "TCGA BRCA" in cf.type_panel[0].doubling
    assert "TCGA LUAD" in cf.type_panel[1].doubling


def test_comparison_fig6_stacks_each_tumour(tmp_path: Path) -> None:
    ts = _set(tmp_path, ("A", "BRCA", False), ("OLD", "BRCA", True))
    cf = _cf(ts)
    folder = tmp_path / "cmp"
    write_comparison(cf, comparison_tables(cf, ts), folder)
    t = CD.comparison_tables(load_comparison_input(folder / "comparison.json", OPTS), OPTS)
    charts = CC.build_comparison_charts(t, OPTS)
    spec = charts["fig6"].to_dict()
    text = json.dumps(spec)
    assert "A - TCGA BRCA, baseline" in text
    assert f"OLD: {NOT_AVAILABLE_OLD}" in text
    assert vlc.vegalite_to_svg(spec)


def _cin_side(*badges: str) -> PanelSide:
    names = [f"CIN signature CX{i}" for i in range(1, len(badges) + 1)]
    return PanelSide(
        label="A",
        header="TCGA BRCA (n = 9)",
        available=True,
        cells={"LOH fraction": "85th", **dict.fromkeys(names, "10th")},
        badges={"LOH fraction": "not validated", **dict(zip(names, badges, strict=True))},
    )


def test_a_label_shared_by_every_cin_signature_is_said_once_in_the_summary() -> None:
    lines = panel_lines([_cin_side("not validated", "not validated", "not validated")])
    assert "    LOH fraction: 85th (not validated)" in lines
    at = lines.index("    All CIN signatures below: not validated")
    assert lines[at + 1 : at + 4] == [f"    CIN signature CX{i}: 10th" for i in (1, 2, 3)]


def test_cin_signatures_with_different_labels_each_keep_their_own() -> None:
    lines = panel_lines([_cin_side("not validated", "validated", "not validated")])
    assert not any("All CIN signatures" in line for line in lines)
    assert "    CIN signature CX1: 10th (not validated)" in lines
    assert "    CIN signature CX2: 10th" in lines
