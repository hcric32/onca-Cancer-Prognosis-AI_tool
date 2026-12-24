from __future__ import annotations

import json
from pathlib import Path

from onca import validation_status
from onca.annotation import arms as genome_arms
from onca.evidence.build import run_analysis_with_evidence
from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length
from onca.results import AnalysisResults, results_json_schema
from onca.tools.base import INPUT_OUTSIDE_VALIDATION
from onca.tools.registry import default_tools
from onca.type_panel import MEASURE_STATUS_KEY, MEASURES, PanelFile, load_type_panel
from onca.type_panel_compute import ArmBar, TypePanel, amplification_count, compute_type_panel
from onca.type_panel_display import departures_line
from tests.evolution.test_display_departures import _reading
from tests.helpers import busy_profile, make_profile
from tests.test_cin_signatures import FakeBackend

OLD_RESULTS = Path(__file__).parent / "data" / "results_pre_qc.json"
SCHEMA = Path(__file__).parents[1] / "docs" / "contracts" / "results.schema.json"
ALL_MEASURES = [*MEASURES, "cin_signatures.CX9", "cin_signatures.CX1"]


def _panel() -> PanelFile:
    ramp = [float(i) for i in range(20)]
    return PanelFile.model_validate(
        {
            "version": "test-1",
            "built_from": "test",
            "onca_version": "0",
            "approval_commit": None,
            "types": {
                "BRCA": {
                    "n": 20,
                    "measures": {m: ramp for m in ALL_MEASURES},
                    "doubled_k": 5,
                    "doubled_n": 20,
                    "arms": {"1p": {"gain": 5, "loss": 2, "n": 20}},
                }
            },
        }
    )


def _run(profile, cancer_type="BRCA"):
    results, bundle = run_analysis_with_evidence(
        profile, default_tools(FakeBackend()), cancer_type=cancer_type, sensitivity=False
    )
    arms = bundle.tables["arms"]
    amp = amplification_count(bundle.tables["regions"])  # 0 when gene_cn found nothing
    return results, arms, amp


def _tool(measure):
    name = measure.partition(".")[0]
    return "gene_cn" if name == "regions" else name


def _compute(results, profile, arms, amp, panel=None):
    return compute_type_panel(results, profile, arms, amp, panel or _panel())


def test_rows_follow_measure_order_and_badges():
    prof = busy_profile()
    results, arms, amp = _run(prof)
    tp = _compute(results, prof, arms, amp)
    assert isinstance(tp, TypePanel) and tp.cancer_type == "BRCA" and tp.n == 20
    names = [r.measure for r in tp.rows]
    base = [m for m in MEASURES if m in names]
    assert names[: len(base)] == base
    cin = [m for m in names if m.startswith("cin_signatures.")]
    assert cin == sorted(cin) and names[len(base) :] == cin
    for r in tp.rows:
        key = MEASURE_STATUS_KEY.get(r.measure, "cin_signatures")
        flagged = INPUT_OUTSIDE_VALIDATION in results.tool_results[_tool(r.measure)].qc_flags
        assert r.validated == (validation_status.feature_validated(key) and not flagged)
        if flagged:
            assert r.reason == validation_status.OUTSIDE_VALIDATED_INPUT_NOTE
        assert r.n == 20 and r.source_result_id
        if r.measure == "aneuploidy.score":  # this profile has under 30 callable arms
            assert r.percentile is None and r.percentile_withheld
            continue
        assert r.percentile is not None and r.lo <= r.percentile <= r.hi
    assert tp.panel_version == "test-1"
    assert (tp.doubled_k, tp.doubled_n) == (5, 20)


def test_input_outside_validation_marks_row_not_validated_with_reason():
    prof = busy_profile()
    results, arms, amp = _run(prof)
    wgii = results.tool_results["wgii"]
    flagged = wgii.model_copy(update={"qc_flags": [*wgii.qc_flags, INPUT_OUTSIDE_VALIDATION]})
    results = results.model_copy(update={"tool_results": {**results.tool_results, "wgii": flagged}})
    rows = {r.measure: r for r in _compute(results, prof, arms, amp).rows}
    assert not rows["wgii.wgii"].validated
    assert rows["wgii.wgii"].reason == validation_status.OUTSIDE_VALIDATED_INPUT_NOTE


def test_custom_params_give_no_row():
    prof = busy_profile()
    results, arms, amp = _run(prof)
    default = [row.measure for row in _compute(results, prof, arms, amp).rows]
    assert "wgii.wgii" in default and "regions.amplification_count" in default
    for tool, measure in (("wgii", "wgii.wgii"), ("gene_cn", "regions.amplification_count")):
        r = results.tool_results[tool]
        prov = r.provenance.model_copy(update={"params": {"x": 1.0}})
        custom = r.model_copy(update={"provenance": prov})
        results = results.model_copy(
            update={"tool_results": {**results.tool_results, tool: custom}}
        )
        names = [row.measure for row in _compute(results, prof, arms, amp).rows]
        assert measure not in names


def test_amplifications_on_x_and_y_are_not_counted():
    # The TCGA counts are autosomal, so a tumour's X/Y regions must not be compared with them.
    regions = [{"type": "amplification", "chromosome": c} for c in ("8", "17", "X", "Y")]
    regions.append({"type": "deep_deletion", "chromosome": "9"})
    assert amplification_count(regions) == 2


def test_unknown_type_gives_message_not_panel():
    prof = busy_profile()
    results, arms, amp = _run(prof, "brca")
    tp = _compute(results, prof, arms, amp)
    assert tp is not None and tp.cancer_type == "BRCA"
    results, arms, amp = _run(prof, "XYZ")
    assert _compute(results, prof, arms, amp) is None
    results, arms, amp = _run(prof, None)
    assert _compute(results, prof, arms, amp) is None


def test_no_wgd_call():
    prof = busy_profile()
    results, arms, amp = _run(prof)
    tools = {k: v for k, v in results.tool_results.items() if k != "wgd"}
    tp = _compute(results.model_copy(update={"tool_results": tools}), prof, arms, amp)
    assert tp.doubled is None and tp.baseline is None
    assert any(a.delta is None for a in tp.arms) or all(a.state == "not_called" for a in tp.arms)
    assert all(a.state == "not_called" and a.delta is None for a in tp.arms)
    assert not any(a.loh is None for a in tp.arms)


def test_total_cn_only_input():
    prof = make_profile(
        [("1", 1, 100_000_000, 3, None, None), ("2", 1, 100_000_000, 2, None, None)]
    )
    results, arms, amp = _run(prof)
    tp = _compute(results, prof, arms, amp)
    assert "loh.loh_fraction" not in [r.measure for r in tp.rows]
    assert not any(a.loh for a in tp.arms)
    assert tp.doubled is None


def test_arm_bars_carry_type_shares_and_loh():
    prof = busy_profile()
    results, arms, amp = _run(prof)
    tp = _compute(results, prof, arms, amp)
    one_p = next(a for a in tp.arms if a.arm == "1p")
    assert (one_p.type_gain, one_p.type_loss, one_p.type_n) == (0.25, 0.1, 20)
    other = next(a for a in tp.arms if a.arm == "2p")
    assert other.type_gain is None and other.type_n == 0
    assert tp.baseline in (2, 4) and any(a.state != "not_called" for a in tp.arms)


def test_departures_count_validated():
    prof = busy_profile()
    results, arms, amp = _run(prof)
    with_ev = results.model_copy(update={"evolution": _reading()})
    assert _compute(with_ev, prof, arms, amp).departures == 2  # 1 timing + 1 uncommon
    assert (
        _compute(results.model_copy(update={"evolution": None}), prof, arms, amp).departures is None
    )


def test_old_results_without_key_load():
    old = AnalysisResults.model_validate(json.loads(OLD_RESULTS.read_text(encoding="utf-8")))
    assert old.type_panel is None


def test_results_roundtrip_and_real_panel_saved():
    results, _, _ = _run(busy_profile())
    assert results.type_panel is not None
    assert results.type_panel.panel_version == load_type_panel().version
    again = AnalysisResults.model_validate_json(results.model_dump_json())
    assert again.type_panel == results.type_panel


def test_schema_file_is_current():
    assert SCHEMA.read_text(encoding="utf-8") == results_json_schema()


def test_arm_loh_mark_needs_loh_and_no_loss():
    specs = []
    for c in AUTOSOMES:
        n = chromosome_length(GenomeBuild.GRCH38, c)
        # chr1 copy-neutral LOH (2+0); chr2 LOH by loss (1+0); the rest 1+1
        mm = (2.0, 0.0) if c == "1" else (1.0, 0.0) if c == "2" else (1.0, 1.0)
        specs.append((c, 1, n, mm[0] + mm[1], mm[0], mm[1]))
    prof = make_profile(specs)
    results, arms, amp = _run(prof)
    tp = _compute(results, prof, arms, amp)
    loh = {a.arm for a in tp.arms if a.loh}
    assert {"1p", "1q"} <= loh
    assert not loh & {"2p", "2q", "3p"}


def test_arm_loh_uses_displayed_state_not_rounded_ploidy_call():
    # Ploidy ~3 (not doubled): the validated arm call measures against 3 and calls 1p a loss,
    # but the bar measures against 2 (neutral), so the LOH mark must show.
    specs = []
    for c in AUTOSOMES:
        n = chromosome_length(GenomeBuild.GRCH38, c)
        mm = (2.0, 0.0) if c == "1" else (1.4, 1.6)
        specs.append((c, 1, n, mm[0] + mm[1], mm[0], mm[1]))
    prof = make_profile(specs)
    results, arms, amp = _run(prof)
    row = next(a for a in arms if a["arm"] == "1p")
    assert row["call"] == "loss"
    tp = _compute(results, prof, arms, amp)
    assert tp.baseline == 2
    bar = next(a for a in tp.arms if a.arm == "1p")
    assert bar.state == "neutral" and bar.loh is True


def _bars_of(over: dict[str, tuple[int, float, float]]) -> dict[str, ArmBar]:
    """Bars of a 1+1 genome where `over` gives a chromosome's (measured end, major, minor);
    an end of 0 means the whole chromosome."""
    specs = []
    for c in AUTOSOMES:
        n = chromosome_length(GenomeBuild.GRCH38, c)
        end, ma, mi = over.get(c, (0, 1.0, 1.0))
        specs.append((c, 1, end or n, ma + mi, ma, mi))
    prof = make_profile(specs)
    results, arms, amp = _run(prof)
    tp = _compute(results, prof, arms, amp)
    assert tp.baseline == 2
    return {a.arm: a for a in tp.arms}


def test_gained_arm_with_loh_is_not_copy_neutral():
    # chr7 at 3+0: one copy above the baseline of 2, so its LOH is not copy-neutral.
    bars = _bars_of({"7": (0, 3.0, 0.0), "17": (0, 2.0, 0.0)})
    for arm in ("7p", "7q"):
        assert bars[arm].state == "gain" and bars[arm].delta == 1.0
        assert bars[arm].loh is False
    assert bars["17p"].loh and bars["17q"].loh


def test_arm_below_the_minimum_coverage_has_no_state_delta_or_loh():
    # 3 Mb of chr20 (2+1) and 3 Mb of chr10 (2+0) are far below half of any arm.
    bars = _bars_of({"20": (3_000_000, 2.0, 1.0), "10": (3_000_000, 2.0, 0.0)})
    for arm in ("20p", "20q", "10p", "10q"):
        assert bars[arm].state == "not_called"
        assert bars[arm].delta is None and bars[arm].loh is False
    assert bars["1p"].state == "neutral" and bars["1p"].delta == 0.0


def test_reason_for_no_departures_count(monkeypatch):
    n = {c: chromosome_length(GenomeBuild.GRCH38, c) for c in AUTOSOMES}
    prof = make_profile([(c, 1, n[c], 4.0, 2.0, 2.0) for c in AUTOSOMES])
    results, arms, amp = _run(prof)
    # None from a placed tumour means that no label of its arm events is validated.
    monkeypatch.setattr("onca.type_panel_compute.validated_departure_counts", lambda r: None)
    placed = _reading()
    for reading, why in (
        (placed, "no_validated_label"),
        (placed.model_copy(update={"departures": None}), None),
        (placed.model_copy(update={"status": "labels_only"}), "no_path"),
    ):
        tp = _compute(results.model_copy(update={"evolution": reading}), prof, arms, amp)
        assert tp.doubled is True and tp.departures is None
        assert tp.departures_missing == why


def test_custom_doubling_settings_are_marked():
    # REF-6: as for the percentiles, a tool run with custom settings is not set beside TCGA
    prof = busy_profile()
    results, arms, amp = _run(prof)
    assert _compute(results, prof, arms, amp).doubling_custom is False
    custom = run_analysis_with_evidence(
        prof,
        default_tools(FakeBackend()),
        cancer_type="BRCA",
        sensitivity=False,
        params={"wgd": {"wgd.fraction": 0.1}},
    )[0]
    tp = _compute(custom, prof, arms, amp)
    assert tp.doubling_custom is True
    assert tp.doubled is custom.tool_results["wgd"].data["wgd"]


def test_sparse_doubled_tumour_says_no_arm_could_be_called():
    specs = [
        (a.chromosome, a.start, a.start + (a.end - a.start) * 4 // 10, 4.0, 2.0, 2.0)
        for a in genome_arms(GenomeBuild.GRCH38)
        if a.chromosome in AUTOSOMES
    ]
    prof = make_profile(specs)
    results = run_analysis_with_evidence(
        prof, default_tools(FakeBackend()), cancer_type="LUAD", sensitivity=False
    )[0]
    tp = results.type_panel
    assert tp is not None and tp.doubled is True
    assert (tp.departures, tp.departures_missing) == (None, "no_arm_called")
    assert "no chromosome arm of this tumour could be called" in departures_line(tp)


def _flag(results, tool, flag):
    r = results.tool_results[tool]
    r = r.model_copy(update={"qc_flags": [*r.qc_flags, flag]})
    return results.model_copy(update={"tool_results": {**results.tool_results, tool: r}})


def test_no_percentile_when_too_little_was_covered():
    from onca.reference.store import percentile_withheld
    from onca.type_panel_display import PERCENTILE_WITHHELD, panel_rows

    prof = busy_profile()
    results, arms, amp = _run(prof)
    few = _compute(_flag(results, "aneuploidy", "few_arms_called"), prof, arms, amp)
    assert {r.measure for r in few.rows if r.percentile is None} == {"aneuploidy.score"}
    low = _flag(results, "wgii", "low_genome_coverage")
    panel = _compute(low, prof, arms, amp)
    assert panel.rows and all(r.percentile is None and r.percentile_withheld for r in panel.rows)
    assert all(PERCENTILE_WITHHELD in row["text"] for row in panel_rows(panel))
    assert percentile_withheld(low, "ploidy.ploidy")
    assert not percentile_withheld(results, "ploidy.ploidy")
