from __future__ import annotations

import pytest

from onca import validation_status
from onca.agent.report import Report, deterministic_caveats, render_markdown
from onca.results import ReferenceComparison
from onca.type_panel_compute import PanelRow, TypePanel, reference_label
from onca.type_panel_display import (
    NOT_AVAILABLE_OLD,
    PANEL_QC_NOTE,
    cli_line,
    departures_line,
    departures_value,
    doubling_line,
    old_reference_comparisons,
    ordinal,
    panel_heading,
    panel_markdown,
    panel_rows,
    panel_source,
    panel_unavailable,
)
from onca.validation_wording import supported
from tests.helpers import any_bundle, busy_profile
from tests.test_type_panel_compute import _compute, _run


def _row(measure="wgii.wgii", value=0.42, pct=82.4, lo=55.2, hi=96.1, n=12, **kw) -> PanelRow:
    base = dict(
        measure=measure,
        value=value,
        percentile=pct,
        lo=lo,
        hi=hi,
        n=n,
        validated=True,
        reason=None,
        source_result_id="r1",
    )
    return PanelRow(**(base | kw))


def _tp(**kw) -> TypePanel:
    base = dict(
        cancer_type="UVM",
        n=12,
        panel_version="2026-12-09.1",
        rows=[_row()],
        doubled=True,
        doubled_k=3,
        doubled_n=12,
        departures=2,
        baseline=4,
        arms=[],
    )
    return TypePanel(**(base | kw))


@pytest.fixture
def results():
    prof = busy_profile()
    res, arms, amp = _run(prof)
    tp = _compute(res, prof, arms, amp)
    return res.model_copy(update={"type_panel": tp})


@pytest.mark.parametrize(
    ("n", "text"),
    [
        (0, "0th"),
        (1, "1st"),
        (2, "2nd"),
        (3, "3rd"),
        (4, "4th"),
        (11, "11th"),
        (12, "12th"),
        (13, "13th"),
        (21, "21st"),
        (22, "22nd"),
        (100, "100th"),
        (101, "101st"),
        (111, "111th"),
    ],
)
def test_ordinal(n, text):
    assert ordinal(n) == text


def test_heading_and_source():
    tp = _tp()
    assert panel_heading(tp) == "How this tumour compares with TCGA UVM (n = 12)"
    assert panel_source(tp) == (
        "TCGA group: ASCAT segments from SNP arrays, QC-passing tumours (panel 2026-12-09.1)."
    )


def test_row_copy_with_range():
    (row,) = panel_rows(_tp())
    assert row["measure"] == "wGII"
    assert row["value"] == "0.42"
    assert row["percentile"] == "82nd percentile (55th-96th) of 12 TCGA UVM tumours"
    assert row["badge"] == "validated"
    assert row["text"] == "wGII: 0.42 — 82nd percentile (55th-96th) of 12 TCGA UVM tumours"


def test_row_uses_correct_ordinals_for_range():
    (row,) = panel_rows(_tp(rows=[_row(pct=21.0, lo=1.2, hi=3.4)]))
    assert row["percentile"] == "21st percentile (1st-3rd) of 12 TCGA UVM tumours"


def test_not_validated_row_carries_badge_and_reason():
    note = validation_status.OUTSIDE_VALIDATED_INPUT_NOTE
    (row,) = panel_rows(_tp(rows=[_row(validated=False, reason=note)]))
    assert row["badge"] == "not validated"
    assert row["reason"] == note.strip()


def test_zero_variance_row_has_no_percentile():
    (row,) = panel_rows(_tp(rows=[_row(pct=None, lo=None, hi=None)]))
    assert row["percentile"] == "no percentile (all 12 TCGA UVM tumours have the same value)"


def test_cin_and_count_names_and_values():
    rows = panel_rows(
        _tp(
            rows=[
                _row(measure="regions.amplification_count", value=3.0),
                _row(measure="cin_signatures.CX3", value=0.1234567),
            ]
        )
    )
    assert [r["measure"] for r in rows] == ["Amplification regions", "CIN signature CX3"]
    assert [r["value"] for r in rows] == ["3", "0.1235"]


def test_doubling_line():
    assert doubling_line(_tp()) == (
        "Doubled: yes — 3 of 12 TCGA UVM tumours are doubled (25%, 9-53%)"
    )
    assert doubling_line(_tp(doubled=False)).startswith("Doubled: no — 3 of 12")
    assert doubling_line(_tp(doubled=None)).startswith("Doubled: unknown — 3 of 12")


def test_departures_line():
    assert departures_line(_tp()) == (
        "Departures from the type's path: 2 "
        "(counting only events with timing marked validated when the analysis was "
        "saved; no percentile)"
    )
    assert departures_line(_tp(departures=None)) == (
        "Departures from the type's path: not available"
    )


def test_unavailable_messages(results):
    assert panel_unavailable(results) is None
    old = results.model_copy(update={"type_panel": None})
    assert panel_unavailable(old) == NOT_AVAILABLE_OLD
    none = old.model_copy(update={"cancer_type": None})
    assert panel_unavailable(none) == (
        "How this tumour compares with TCGA: add a cancer type to see this comparison."
    )
    odd = old.model_copy(update={"cancer_type": "XYZ"})
    assert panel_unavailable(odd) == (
        "How this tumour compares with TCGA: no TCGA group for cancer type XYZ."
    )


def test_unavailable_old_analysis_uses_packaged_panel_types(results):
    # BRCA is in the packaged panel, so a BRCA result with no saved panel predates the feature.
    old = results.model_copy(update={"type_panel": None, "cancer_type": "brca"})
    assert panel_unavailable(old) == NOT_AVAILABLE_OLD


def test_markdown_section(results):
    md = panel_markdown(results)
    assert md[0] == f"### {panel_heading(results.type_panel)}"
    assert panel_source(results.type_panel) in md
    assert doubling_line(results.type_panel) in "\n".join(md)
    assert departures_line(results.type_panel) in "\n".join(md)
    assert all(f"- {r['text']}" in "\n".join(md) for r in panel_rows(results.type_panel))


def test_markdown_outside_input_row_says_not_validated_once(results):
    note = validation_status.OUTSIDE_VALIDATED_INPUT_NOTE
    tp = _tp(rows=[_row(validated=False, reason=note)])
    md = "\n".join(panel_markdown(results.model_copy(update={"type_panel": tp})))
    assert (
        "- wGII: 0.42 — 82nd percentile (55th-96th) of 12 TCGA UVM tumours "
        "(not validated: input outside what the method was checked on)"
    ) in md
    assert md.count("not validated") == 1


def test_markdown_section_without_panel(results):
    old = results.model_copy(update={"type_panel": None})
    heading = "### How this tumour compares with TCGA"
    assert panel_markdown(old) == [heading, "", NOT_AVAILABLE_OLD, ""]


def test_markdown_marks_qc_failure(results):
    failed = results.qc.model_copy(update={"verdict": "fails"})
    md = "\n".join(panel_markdown(results.model_copy(update={"qc": failed})))
    assert PANEL_QC_NOTE in md
    assert PANEL_QC_NOTE not in "\n".join(panel_markdown(results))


def test_cli_line(results):
    k = len(results.type_panel.rows)
    assert cli_line(results) == f"Compared with TCGA BRCA: {k} measures, see report"
    old = results.model_copy(update={"type_panel": None})
    assert cli_line(old) == NOT_AVAILABLE_OLD


def _comparison(feature: str, validated: bool = False) -> ReferenceComparison:
    return ReferenceComparison(
        feature=feature,
        value=0.5,
        cohort="TCGA",
        cohort_version="1",
        cancer_type="BRCA",
        percentile=50.0,
        cohort_size=100,
        small_cohort=False,
        validated=validated,
        source_result_id="r1",
    )


def test_old_reference_lines_kept_only_for_features_outside_panel(results):
    covered = results.type_panel.rows[0].measure
    comps = [_comparison(covered), _comparison("other.feature")]
    with_panel = results.model_copy(update={"reference_comparisons": comps})
    assert [c.feature for c in old_reference_comparisons(with_panel)] == ["other.feature"]
    old = with_panel.model_copy(update={"type_panel": None})
    assert [c.feature for c in old_reference_comparisons(old)] == [covered, "other.feature"]


def _report() -> Report:
    return Report(
        claims=[],
        removed=[],
        caveats=[],
        methods="m",
        model="x",
        audit_ids=[],
        ruleset_version="1",
        generated_at="2026-12-09T00:00:00+00:00",
        evidence_sha256="0" * 64,
    )


def test_report_omits_old_reference_lines_when_panel_present(results):
    covered = results.type_panel.rows[0].measure
    unvalidated_old = "Some reference percentiles are not validated (see results.json)."
    with_panel = results.model_copy(update={"reference_comparisons": [_comparison(covered)]})
    assert unvalidated_old not in deterministic_caveats(with_panel)
    old = with_panel.model_copy(update={"type_panel": None})
    new_words = "Independent evidence has not confirmed every measure given a reference percentile"
    assert any(x.startswith(new_words) for x in deterministic_caveats(old)) == (
        not supported(reference_label(results, covered))
    )
    tools = {k: r.model_copy(update={"labels": None}) for k, r in results.tool_results.items()}
    before = old.model_copy(update={"tool_results": tools})
    assert unvalidated_old in deterministic_caveats(before)
    # The report lists the percentiles only when the type has no packaged panel to run again for.
    untyped = {"cancer_type": None}
    [line] = [x for x in panel_markdown(before.model_copy(update=untyped)) if covered in x]
    assert "(not validated)" in line
    [line] = [x for x in panel_markdown(old.model_copy(update=untyped)) if covered in x]
    assert "(not validated)" not in line


def test_report_shows_panel_section(results):
    md = render_markdown(_report(), results, any_bundle())
    assert f"### {panel_heading(results.type_panel)}" in md
    # Its own section, titled with the type (traceable report, spec 5.1).
    heading = f"## Comparison with TCGA {results.type_panel.cancer_type}"
    assert md.index("## Evolution path") < md.index(heading)
    assert md.index(heading) < md.index("### How this tumour compares")
    assert md.index("### How this tumour compares") < md.index("## Input quality")


def test_departures_line_says_why_when_not_doubled():
    line = departures_line(_tp(departures=None, doubled=False))
    assert "not available" in line and "no doubling" in line


def test_report_panel_lists_only_strongest_cin_signatures(results):
    cin = [
        _row(measure=f"cin_signatures.CX{i}", value=v)
        for i, v in [(1, 0.65), (2, 0.14), (3, 0.15), (4, 0.01), (5, 0.0), (6, 0.0)]
    ]
    tp = _tp(rows=[_row(), *cin])
    md = "\n".join(panel_markdown(results.model_copy(update={"type_panel": tp})))
    shown = [line for line in md.splitlines() if line.startswith("- CIN signature")]
    assert len(shown) == 3
    assert any("CX1" in s for s in shown) and any("CX3" in s for s in shown)
    assert any("CX2" in s for s in shown)
    assert "3 other CIN signatures" in md


def test_doubled_tumour_without_a_departures_count_says_why():
    tp = _tp(departures=None, departures_missing="no_validated_label")
    why = (
        "not counted, "
        "because no arm event of this tumour has timing marked validated when the analysis was "
        "saved"
    )
    assert departures_line(tp) == f"Departures from the type's path: {why}"
    assert departures_value(tp) == why
    tp = _tp(departures=None, departures_missing="no_path")
    assert "this cancer type has no evolution path" in departures_line(tp)


def test_signature_rows_say_which_tumours_the_group_leaves_out():
    # 12 of the 264 THCA tumours have signature values: the quiet ones have none (REF-8)
    (row,) = panel_rows(_tp(rows=[_row(measure="cin_signatures.CX3")]))
    group = "12 TCGA UVM tumours with enough copy-number events for CIN signatures"
    assert row["percentile"] == f"82nd percentile (55th-96th) of the {group}"
    (row,) = panel_rows(_tp(rows=[_row(measure="cin_signatures.CX3", pct=None, lo=None, hi=None)]))
    assert row["percentile"] == f"no percentile (all {group} have the same value)"


def test_doubling_with_custom_settings_is_not_set_beside_the_type():
    for doubled, word in ((True, "yes"), (False, "no")):
        assert doubling_line(_tp(doubled=doubled, doubling_custom=True)) == (
            f"Doubled: {word}, by custom genome-doubling settings; not compared with the TCGA UVM "
            "tumours, which were called with the standard ones"
        )
    assert doubling_line(_tp(doubled=None, doubling_custom=True)).startswith("Doubled: unknown — 3")
