"""Tests for the labels/tiers vs pooled mutation-timing script (synthetic tables, no real data)."""

import json
import math
from pathlib import Path
from typing import Any

import pandas as pd
import pytest

from onca.annotation import arms
from onca.evolution.paths import CancerTypePath, EvolutionPaths, TierEvent
from onca.evolution.registry import load_evolution_registry
from onca.genome import GenomeBuild
from scripts.validation import mutation_timing_pooled as mp
from scripts.validation import timing_check as m

B = GenomeBuild.GRCH37
NAN = float("nan")
SEG_COLS = [
    "chromosome", "start", "end", "major", "minor", "n_snv", "n_clonal_snv", "n_early", "n_late",
    "time", "time_lo", "time_up", "time_2nd", "time_2nd_lo", "time_2nd_up", "timing_class",
    "timing_tier", "purity",
]  # fmt: skip


def _arm(name: str):  # type: ignore[no-untyped-def]
    return next(a for a in arms(B) if a.name == name)


# ---- pooled tables (mutation_timing_pooled output) -------------------------------------------


def _pool(
    pool_id: str, major: int | None, minor: int | None, n: float, t: float, lo: float, up: float,
    status: str = "ok", t2: tuple[float, float, float] | None = None, r_error: str = "",
) -> dict:  # fmt: skip
    kind = "wgd" if pool_id == "wgd" else "arm"
    t2 = t2 or (NAN, NAN, NAN)
    return dict(
        pool_id=pool_id, kind=kind, arm="" if kind == "wgd" else pool_id[4:], major=major,
        minor=minor, status=status, n_snv_input=n, n_snv=n, n_clonal_snv=n, n_early=0, n_late=0,
        time=t, time_lo=lo, time_up=up, time_2nd=t2[0], time_2nd_lo=t2[1], time_2nd_up=t2[2],
        timing_class="", timing_tier="", purity=0.8, tumour_n_snv=500,
        reads_per_clonal_copy=20.0, r_error=r_error,
    )  # fmt: skip


def _wgd(t: float = 0.5, lo: float = 0.4, up: float = 0.6, n: float = 100) -> dict:
    return _pool("wgd", 2, 2, n, t, lo, up)


def _p(arm: str, major: int, minor: int, n: float, t: float, lo: float, up: float, **kw: Any):  # type: ignore[no-untyped-def]
    return _pool(f"arm:{arm}", major, minor, n, t, lo, up, **kw)


def _write_pooled(dir_: Path, case: str, rows: list[dict]) -> None:
    pd.DataFrame(rows).reindex(columns=mp.OUT_COLUMNS).to_csv(
        dir_ / f"{case}.tsv", sep="\t", index=False
    )


# ---- per-segment tables (mutation_timing output): the fallback source ------------------------


def _seg(arm: str, major: int, minor: int, n: int, t: float, lo: float, up: float, **kw: Any):  # type: ignore[no-untyped-def]
    a = _arm(arm)
    row = dict(
        chromosome=a.chromosome, start=a.start, end=a.end, major=major, minor=minor,
        n_snv=n, n_clonal_snv=n, n_early=0, n_late=0, time=t, time_lo=lo, time_up=up,
        time_2nd=None, time_2nd_lo=None, time_2nd_up=None, timing_class="", timing_tier="",
        purity=0.8,
    )  # fmt: skip
    row.update(kw)
    return row


def _write_seg(dir_: Path, case: str, rows: list[dict]) -> None:
    pd.DataFrame(rows, columns=SEG_COLS).to_csv(dir_ / f"{case}.tsv", sep="\t", index=False)


def test_interval_label() -> None:
    assert m.interval_label(0.05, 0.2, 0.4, 0.6) == "before"
    assert m.interval_label(0.7, 0.9, 0.4, 0.6) == "after"
    assert m.interval_label(0.3, 0.7, 0.4, 0.6) == "ambiguous"
    assert m.interval_label(0.1, 0.4, 0.4, 0.6) == "ambiguous"  # touching is overlapping


def _labels(rows: list[dict]) -> pd.DataFrame:
    return pd.DataFrame(rows).fillna({"excluded": ""})


def _labels_one(*cols: tuple[str, str]) -> pd.DataFrame:
    row: dict = {"case": "T1", "cancer_type": "AAA", "wgd": True, "excluded": ""}
    row.update({f"ev:{c}": lab for c, lab in cols})
    return _labels([row])


def test_event_table_pooled_columns_labels_and_exclusions(tmp_path: Path) -> None:
    rows = [
        _wgd(),
        _p("1q", 4, 2, 50, 0.1, 0.05, 0.2),  # 4:x uses `time`: before
        # 3:x uses `time_2nd` (0.9), never `time` (the doubling, 0.5): after
        _p("2p", 3, 2, 50, 0.5, 0.4, 0.6, t2=(0.9, 0.8, 1.0)),
        _p("3p", 4, 2, 50, 0.5, 0.3, 0.7),  # ambiguous
        _p("4p", 3, 2, 5, 0.5, 0.4, 0.6, t2=(0.9, 0.8, 1.0)),  # too few clonal SNVs
        _p("5p", 2, 0, 50, 0.1, 0.05, 0.2, status="major_not_timed"),  # copy-neutral LOH
        _p("7p", 3, 2, 50, 0.5, 0.4, 0.6),  # no second time
        _p("8p", 4, 2, 50, NAN, NAN, NAN, status="mixed_state"),
        _p("9p", 5, 2, 50, 0.1, 0.05, 0.2, status="major_not_timed"),
    ]
    _write_pooled(tmp_path, "T1", rows)
    labels = _labels(
        [
            {
                "case": "T1", "cancer_type": "AAA", "wgd": True, "excluded": "",
                "ev:1q_gain": "before", "ev:2p_gain": "before", "ev:3p_gain": "before",
                "ev:4p_gain": "after", "ev:5p_loh": "before", "ev:6p_loss": "before",
                "ev:6p_loh": "ambiguous", "ev:7p_gain": "after", "ev:8p_gain": "before",
                "ev:9p_gain": "before", "ev:10p_gain": "before",
            },
            {"case": "T2", "cancer_type": "AAA", "wgd": True, "excluded": ""},  # no timing file
            {"case": "T3", "cancer_type": "AAA", "wgd": False, "excluded": ""},
            {"case": "T4", "cancer_type": "AAA", "wgd": True, "excluded": "qc_fails"},
        ]
    )  # fmt: skip
    ev, tumours = m.build_event_table(labels, tmp_path)
    by = {(r.arm, r.kind): r for r in ev.itertuples()}
    g1, g2 = by[("1q", "gain")], by[("2p", "gain")]
    assert g1.timing_label == "before" and g1.timing_column == "time"
    assert g2.timing_label == "after" and g2.timing_column == "time_2nd"
    assert g2.time == 0.9
    assert g1.time_method == "pooled" and g1.wgd_method == "pooled"
    assert (g1.wgd_time, g1.wgd_lo, g1.wgd_up) == (0.5, 0.4, 0.6)
    assert by[("3p", "gain")].timing_label == "ambiguous"
    assert by[("4p", "gain")].excluded == "too_few_clonal_snv"
    assert by[("5p", "loh")].excluded == "major_not_timed"
    assert by[("6p", "loss")].excluded == "loss_not_timed"
    assert by[("6p", "loh")].excluded == "loh_from_loss_not_timed"
    assert by[("7p", "gain")].excluded == "no_second_time"
    assert by[("8p", "gain")].excluded == "mixed_state"
    assert by[("9p", "gain")].excluded == "major_not_timed"
    assert by[("10p", "gain")].excluded == "no_timing_segments"  # no pool row for this arm
    assert (g1.timing_major, g1.timing_minor) == (4, 2)
    assert tumours["n_labelled_doubled"] == 2 and tumours["no_timing_file"] == 1
    assert tumours["zero_arm_match"] == 0

    s = m.check1(ev)
    assert s["gain"]["n_events"] == 2  # 1q and 2p only
    assert s["gain"]["agreement"] == 0.5
    assert s["gain"]["ambiguous_share"]["onca"] == 0.0
    assert s["gain"]["excluded"]["too_few_clonal_snv"] == 1
    assert "loss" not in s
    assert s["excluded_not_in_check"]["loss_not_timed"] == 1


def test_no_wgd_pool_excludes_every_arm(tmp_path: Path) -> None:
    w = _pool("wgd", 2, 2, 12, NAN, NAN, NAN, status="too_few_clonal_snv")
    _write_pooled(tmp_path, "T1", [w, _p("1q", 4, 2, 50, 0.1, 0.05, 0.2)])
    ev, _ = m.build_event_table(_labels_one(("1q_gain", "before")), tmp_path)
    assert ev["excluded"].tolist() == ["no_wgd_time"]


def test_wgd_pool_clonal_minimum_comes_from_registry(tmp_path: Path) -> None:
    _write_pooled(tmp_path, "T1", [_wgd(n=19), _p("1q", 4, 2, 50, 0.1, 0.05, 0.2)])
    ev, _ = m.build_event_table(_labels_one(("1q_gain", "before")), tmp_path)
    assert ev["excluded"].tolist() == ["no_wgd_time"]
    reg = load_evolution_registry().model_copy(update={"timing_min_clonal_snv_wgd_time": 19})
    assert m._wgd_time(pd.DataFrame([_wgd(n=19)]), None, reg, True) is not None


def test_arm_clonal_minimum_comes_from_registry() -> None:
    reg = load_evolution_registry()
    pools = pd.DataFrame([_p("1q", 4, 2, 30, 0.1, 0.05, 0.2)])
    a = _arm("1q")
    assert m._arm_timing(pools, None, a, reg, True)[1] == ""
    high = reg.model_copy(update={"timing_min_clonal_snv_per_arm": 31})
    assert m._arm_timing(pools, None, a, high, True)[1] == "too_few_clonal_snv"


def test_pooling_failure_uses_labelled_fallback_or_is_excluded(tmp_path: Path) -> None:
    seg_dir = tmp_path / "seg"
    seg_dir.mkdir()
    _write_pooled(
        tmp_path,
        "T1",
        [
            _wgd(),
            _p("1q", 4, 2, 50, NAN, NAN, NAN, r_error="boom"),
            _p("2q", 3, 2, 50, NAN, NAN, NAN, r_error="boom"),
        ],
    )
    _write_seg(
        seg_dir,
        "T1",
        [
            _seg("1q", 4, 2, 50, 0.1, 0.05, 0.2),
            _seg("2q", 3, 2, 50, 0.5, 0.4, 0.6, time_2nd=0.9, time_2nd_lo=0.8, time_2nd_up=1.0),
        ],
    )
    lab = _labels_one(("1q_gain", "before"), ("2q_gain", "after"))
    ev, _ = m.build_event_table(lab, tmp_path, seg_dir=seg_dir)
    by = {r.arm: r for r in ev.itertuples()}
    assert by["1q"].time_method == "weighted_mean_fallback" and by["1q"].timing_label == "before"
    assert by["2q"].timing_column == "time_2nd" and by["2q"].timing_label == "after"
    assert by["1q"].wgd_method == "pooled"
    # no per-segment file, or the registry switches the fallback off: excluded, never rescued
    ev2, _ = m.build_event_table(lab, tmp_path)
    assert set(ev2["excluded"]) == {"pooling_failed"}
    off = load_evolution_registry().model_copy(update={"timing_pooling_fallback": "none"})
    got = m._arm_timing(
        pd.DataFrame([_p("1q", 4, 2, 50, NAN, NAN, NAN, r_error="boom")]),
        pd.read_csv(seg_dir / "T1.tsv", sep="\t", dtype={"chromosome": str}),
        _arm("1q"), off, True,
    )  # fmt: skip
    assert got[1] == "pooling_failed"
    s = m.check1(ev)
    assert s["gain"]["n_fallback_events"] == 2


def test_fallback_not_used_for_too_few_snv_pool(tmp_path: Path) -> None:
    seg_dir = tmp_path / "seg"
    seg_dir.mkdir()
    _write_pooled(tmp_path, "T1", [_wgd(), _p("1q", 4, 2, 8, 0.1, 0.05, 0.2)])
    _write_seg(seg_dir, "T1", [_seg("1q", 4, 2, 50, 0.1, 0.05, 0.2)])
    ev, _ = m.build_event_table(_labels_one(("1q_gain", "before")), tmp_path, seg_dir=seg_dir)
    assert ev["excluded"].tolist() == ["too_few_clonal_snv"]


def test_whole_tumour_failure_falls_back_but_low_reads_does_not(tmp_path: Path) -> None:
    seg_dir = tmp_path / "seg"
    seg_dir.mkdir()
    (tmp_path / "mutation_timing_pooled_summary.json").write_text(
        json.dumps({"failures": {"T1": "boom"}, "skipped_low_reads_per_clonal_copy": {"T2": 3.1}})
    )
    for case in ("T1", "T2"):
        _write_seg(
            seg_dir, case,
            [_seg("10p", 2, 2, 100, 0.5, 0.4, 0.6), _seg("1q", 4, 2, 50, 0.1, 0.05, 0.2)],
        )  # fmt: skip
    labels = _labels(
        [
            {"case": c, "cancer_type": "AAA", "wgd": True, "excluded": "", "ev:1q_gain": "before"}
            for c in ("T1", "T2")
        ]
    )
    ev, tumours = m.build_event_table(labels, tmp_path, seg_dir=seg_dir)
    t1 = ev[ev["case"] == "T1"].iloc[0]
    assert t1["timing_label"] == "before" and t1["time_method"] == "weighted_mean_fallback"
    assert t1["wgd_method"] == "weighted_mean_fallback"
    assert (ev["case"] == "T2").sum() == 0  # filtered tumour is not rescued
    assert tumours["no_timing_file"] == 1
    assert tumours["skipped_low_reads_per_clonal_copy"] == 1


# ---- weighted-mean fallback internals ---------------------------------------------------------


def test_centromere_spanning_segment_is_scaled_by_overlap() -> None:
    p, q = _arm("1p"), _arm("1q")
    start, end = p.end - 1_000_000, q.start + 1_000_000  # 1 Mb each side of the centromere
    span = dict(_seg("1p", 4, 2, 1000, 0.1, 0.05, 0.2), start=start, end=end, chromosome="1")
    other = dict(_seg("1q", 4, 2, 0, 0.1, 0.05, 0.2), start=q.start + 2_000_000)
    seg = pd.DataFrame([span, other])
    reg = load_evolution_registry().model_copy(update={"timing_min_arm_coverage": 0.0})
    got, reason, _ = m._arm_timing_weighted(seg, p, reg)
    assert reason == "" and got is not None
    assert math.isclose(got[3], 1000 * (p.end - start + 1) / (end - start + 1), rel_tol=1e-9)
    assert got[3] < 1000


def test_weighted_low_coverage_and_registry_coverage() -> None:
    a = _arm("1q")
    row = dict(_seg("1q", 4, 2, 100, 0.1, 0.05, 0.2), end=a.start + (a.end - a.start) // 4)
    seg = pd.DataFrame([row])
    reg = load_evolution_registry()
    assert m._arm_timing_weighted(seg, a, reg)[1] == "low_coverage"
    lax = reg.model_copy(update={"timing_min_arm_coverage": 0.1})
    assert m._arm_timing_weighted(seg, a, lax)[1] == ""


def test_weighted_average_over_two_segments_and_column_rule() -> None:
    a = _arm("1q")
    mid = (a.start + a.end) // 2
    s1 = dict(_seg("1q", 4, 2, 30, 0.2, 0.1, 0.3), end=mid)
    s2 = dict(_seg("1q", 4, 2, 10, 0.6, 0.5, 0.7), start=mid + 1)
    got, _, state = m._arm_timing_weighted(pd.DataFrame([s1, s2]), a, load_evolution_registry())
    assert got is not None and state == (4, 2)
    assert math.isclose(got[0], (30 * 0.2 + 10 * 0.6) / 40)
    assert math.isclose(got[3], 40)
    t = dict(time_2nd=0.9, time_2nd_lo=0.8, time_2nd_up=1.0)
    three = pd.DataFrame([dict(_seg("1q", 3, 2, 40, 0.5, 0.4, 0.6), **t)])
    got3, _, _ = m._arm_timing_weighted(three, a, load_evolution_registry())
    assert got3 is not None and got3[0] == 0.9  # major 3 -> time_2nd
    two = pd.DataFrame([_seg("1q", 2, 0, 40, 0.5, 0.4, 0.6)])
    assert m._arm_timing_weighted(two, a, load_evolution_registry())[1] == "major_not_timed"
    none2 = pd.DataFrame([_seg("1q", 3, 2, 40, 0.5, 0.4, 0.6)])
    assert m._arm_timing_weighted(none2, a, load_evolution_registry())[1] == "no_second_time"


def test_mixed_state_at_dominant_boundary() -> None:
    a = _arm("1q")
    cut = a.start + (a.end - a.start) * 4 // 5
    s1 = dict(_seg("1q", 4, 2, 50, 0.1, 0.05, 0.2), end=cut)
    s2 = dict(_seg("1q", 3, 2, 50, 0.9, 0.8, 1.0), start=cut + 1)
    seg = pd.DataFrame([s1, s2])
    top = (cut - a.start + 1) / (a.end - a.start + 1)
    reg = load_evolution_registry()
    at = reg.model_copy(update={"arm_state_dominant_fraction": top})
    assert m._arm_timing_weighted(seg, a, at)[1] == ""
    above = reg.model_copy(update={"arm_state_dominant_fraction": top + 1e-6})
    assert m._arm_timing_weighted(seg, a, above)[1] == "mixed_state"


def test_zero_arm_match_is_counted(tmp_path: Path) -> None:
    rows = [_wgd(), _p("1q", 4, 2, 50, 0.1, 0.05, 0.2)]
    rows[1]["arm"] = "chr1q"  # a naming mismatch would silently exclude every arm
    _write_pooled(tmp_path, "T1", rows)
    _, tum = m.build_event_table(_labels_one(("1q_gain", "before")), tmp_path)
    assert tum["zero_arm_match"] == 1


# ---- check 1 ---------------------------------------------------------------------------------


def _events(onca: list[str], tm: list[str], n_tumours: int | None = None, **extra: Any):  # type: ignore[no-untyped-def]
    n = len(onca)
    nt = n_tumours or n
    return pd.DataFrame(
        {
            "case": [f"T{i % nt}" for i in range(n)],
            "cancer_type": "AAA",
            "arm": [f"{i // nt}q" for i in range(n)],
            "kind": "gain",
            "onca_label": onca,
            "timing_label": tm,
            "n_snv": 50,
            "excluded": "",
            "time_method": "pooled",
            "tumour_n_snv": 400,
            **extra,
        }
    )


def test_known_agreement_and_kappa() -> None:
    onca = ["before"] * 4 + ["after"] * 4
    tm = ["before", "before", "before", "after", "after", "after", "after", "before"]
    s = m.check1(_events(onca, tm))["gain"]
    assert s["n_events"] == 8
    assert s["agreement"] == 0.75
    assert s["kappa"] == 0.5
    assert m.check1(_events(onca, onca))["gain"]["kappa"] == 1.0


def test_check1_wilson_interval_and_class_counts() -> None:
    onca = ["before"] * 50 + ["after"] * 50
    tm = ["before"] * 40 + ["after"] * 10 + ["after"] * 40 + ["before"] * 10
    s = m.check1(_events(onca, tm, n_tumours=25))["gain"]
    assert s["agreement"] == 0.8
    lo, hi = s["agreement_wilson95"]
    assert math.isclose(lo, 0.7112, abs_tol=2e-3) and math.isclose(hi, 0.8666, abs_tol=2e-3)
    assert s["n_by_timing_class"] == {"before": 50, "after": 50}
    assert s["n_tumours"] == 25


def _verdict(onca: list[str], tm: list[str], n_tumours: int | None = None) -> dict:
    return m.check1(_events(onca, tm, n_tumours))["gain"]["verdict"]


def test_check1_verdict_not_enough_data_conditions() -> None:
    both = ["before"] * 60 + ["after"] * 60
    # 120 events but only 10 tumours: below the 20-tumour floor
    v = _verdict(both, both, n_tumours=10)
    assert v["outcome"] == "not_enough_data" and any("tumours" in r for r in v["reasons"])
    # 60 events: below the 100-event floor
    small = ["before"] * 30 + ["after"] * 30
    v = _verdict(small, small, n_tumours=30)
    assert v["outcome"] == "not_enough_data" and any("events" in r for r in v["reasons"])
    # 105 events but only 5 mutation-timing 'after' events: below the per-class floor
    skew = ["before"] * 100 + ["after"] * 5
    v = _verdict(skew, skew, n_tumours=30)
    assert v["outcome"] == "not_enough_data" and any("class" in r for r in v["reasons"])


def test_check1_verdict_pass_and_fail_use_registry_marks() -> None:
    both = ["before"] * 60 + ["after"] * 60
    assert _verdict(both, both, n_tumours=30)["outcome"] == "pass"
    # agreement 0.5, kappa 0: fails
    flipped = ["before"] * 30 + ["after"] * 30 + ["before"] * 30 + ["after"] * 30
    tm = ["before"] * 60 + ["after"] * 60
    v = _verdict(flipped, tm, n_tumours=30)
    assert v["outcome"] == "fail"
    assert v["marks"]["min_agreement"] == 0.8 and v["marks"]["min_kappa"] == 0.6
    # agreement 0.85 passes the agreement mark but kappa 0.70 -> pass; 0.78 fails
    mostly = ["before"] * 60 + ["after"] * 60
    tm2 = ["before"] * 47 + ["after"] * 13 + ["after"] * 47 + ["before"] * 13
    assert _verdict(mostly, tm2, n_tumours=30)["outcome"] == "fail"  # 94/120 = 0.783


def test_check1_loh_is_reported_only() -> None:
    ev = _events(["before"] * 5, ["before"] * 5).assign(kind="loh")
    s = m.check1(ev)["loh"]
    assert s["agreement"] == 1.0
    assert s["kappa"] is None and s["kappa_defined"] is False
    assert s["verdict"]["outcome"] == "reported_only"


def test_qualifying_breakdown_by_cancer_type() -> None:
    ev = pd.concat(
        [
            _events(
                ["before"] * 4, ["before", "after", "before", "ambiguous"], 2, tumour_n_snv=300
            ),
            _events(["before"] * 3, ["before"] * 3, 3, tumour_n_snv=900).assign(
                cancer_type="BBB", case=["B0", "B1", "B2"]
            ),
            _events(["before"], ["ambiguous"], 1, tumour_n_snv=100).assign(
                cancer_type="BBB", case="B9"
            ),
        ],
        ignore_index=True,
    )
    doubled = {
        "AAA": {"doubled": 5, "with_timing_file": 3},
        "BBB": {"doubled": 8, "with_timing_file": 4},
    }
    out = m.qualifying_by_type(ev, doubled)
    assert out["AAA"]["n_doubled"] == 5 and out["AAA"]["n_with_timing_file"] == 3
    assert out["AAA"]["n_qualifying"] == 2 and out["AAA"]["n_clear_events"] == 3
    assert out["AAA"]["median_tumour_n_snv_qualifying"] == 300
    assert out["BBB"]["n_qualifying"] == 3
    assert out["BBB"]["median_tumour_n_snv_qualifying"] == 900
    assert out["BBB"]["median_tumour_n_snv_with_events"] == 900  # per tumour: 900 x3, 100


# ---- check 2 ---------------------------------------------------------------------------------


def _paths(extra: list[tuple[str, str]] | None = None, types: tuple[str, ...] = ("AAA", "BBB")):  # type: ignore[no-untyped-def]
    spec = [("1q_gain", "before"), ("2p_gain", "before"), ("3p_gain", "after"), *(extra or [])]
    ev = [
        TierEvent(event_id=i, kind="gain", tier=t, fraction_in_tier=0.9, ci_low=0.8, ci_high=1.0,
                  prevalence=0.5, n_with_event=10)
        for i, t in spec
    ]  # fmt: skip
    return EvolutionPaths(
        version="t", approval_commit=None, built_from="t", onca_version="t",
        paths={
            c: CancerTypePath(cancer_type=c, n_doubled=20, n_total=20, events=ev) for c in types
        },
    )  # fmt: skip


def _t_rows(arm: str, labs: list[str], ctype: str = "AAA", kind: str = "gain") -> list[dict]:
    return [
        {"case": f"{ctype}{i}", "cancer_type": ctype, "arm": arm, "kind": kind,
         "onca_label": "before", "timing_label": lab, "n_snv": 50, "excluded": ""}
        for i, lab in enumerate(labs)
    ]  # fmt: skip


def test_check2_both_tiers_per_type() -> None:
    ev = pd.DataFrame(
        _t_rows("1q", ["before"] * 8 + ["after"] * 2)  # before-tier event: majority before
        + _t_rows("2p", ["before"] * 3 + ["after"] * 7)  # before-tier event: majority after
        + _t_rows("3p", ["after"] * 6 + ["before"] * 4)  # after-tier event: majority after
        + _t_rows("1q", ["before"] * 4, "BBB")  # BBB: 4 qualifying tumours: below the minimum
    )
    out = m.check2(ev, _paths())
    assert set(out["cancer_types"]) == {"AAA"} and out["types_below_minimum"] == ["BBB"]
    aaa = out["cancer_types"]["AAA"]
    assert aaa["n_qualifying_tumours"] == 10
    assert aaa["n_before_tier_events"] == 2 and aaa["n_majority_before"] == 1
    assert aaa["share_majority_before"] == 0.5
    assert aaa["n_after_tier_events"] == 1 and aaa["n_majority_after"] == 1
    assert aaa["share_majority_after"] == 1.0


def test_check2_skips_few_tumour_events_ties_and_pathless_types() -> None:
    ev = pd.DataFrame(
        _t_rows("1q", ["before"] * 3 + ["after"] * 3)  # tie: not a majority either way
        + _t_rows("2p", ["before"] * 4)  # only 4 clear tumours: skipped
        + _t_rows("3p", ["after"] * 3 + ["before"] * 3)  # tie in the after tier
        + _t_rows("9q", ["before"] * 10)  # filler: 10 qualifying tumours, event not on the path
        + _t_rows("5p", ["before"] * 12, "ZZZ")  # no path
    )
    out = m.check2(ev, _paths())
    aaa = out["cancer_types"]["AAA"]
    assert aaa["n_majority_before"] == 0 and aaa["events_skipped_too_few_tumours"] == 1
    assert aaa["n_before_tier_events"] == 1
    assert aaa["n_after_tier_events"] == 1 and aaa["n_majority_after"] == 0
    assert out["types_without_path"] == ["ZZZ"]


def test_sign_test_p_values() -> None:
    assert math.isclose(m.sign_test_p(10, 10), 0.5**10)
    assert math.isclose(m.sign_test_p(9, 10), 11 / 1024)  # needs 9 of 10 at 0.05
    assert m.sign_test_p(8, 10) > 0.05 > m.sign_test_p(9, 10)
    assert m.sign_test_p(15, 20) < 0.05 < m.sign_test_p(14, 20)
    assert m.sign_test_p(0, 0) == 1.0


def _pooled_events(before_ok: int, before_n: int, after_ok: int, after_n: int) -> pd.DataFrame:
    """One cancer type with `before_n` before-tier and `after_n` after-tier events, 10 tumours."""
    extra: list[tuple[str, str]] = []
    rows: list[dict] = []
    for i in range(before_n):
        arm = f"{i + 4}q"
        extra.append((f"{arm}_gain", "before"))
        rows += _t_rows(arm, ["before"] * 8 + ["after"] * 2 if i < before_ok else ["after"] * 10)
    for i in range(after_n):
        arm = f"{i + 30}q"
        extra.append((f"{arm}_gain", "after"))
        rows += _t_rows(arm, ["after"] * 8 + ["before"] * 2 if i < after_ok else ["before"] * 10)
    ev = pd.DataFrame(rows)
    ev["case"] = ev["case"].str.replace("AAA", "T")
    ev.attrs["paths"] = _paths(extra, types=("AAA",))
    return ev


def test_check2_pooled_verdicts_pass_fail_and_not_enough() -> None:
    ev = _pooled_events(9, 10, 9, 10)  # each tier 9/10: share 0.9, sign p ~ 0.011
    out = m.check2(ev, ev.attrs["paths"])["pooled"]
    b, a = out["before"], out["after"]
    assert b["n_events"] == 10 and b["n_match"] == 9 and b["share"] == 0.9
    assert math.isclose(b["sign_test_p"], 11 / 1024) and b["outcome"] == "pass"
    assert a["outcome"] == "pass"
    ev = _pooled_events(8, 10, 9, 10)  # 8/10: share 0.8 passes the mark, sign p 0.055 fails
    out = m.check2(ev, ev.attrs["paths"])["pooled"]
    assert out["before"]["outcome"] == "fail" and out["after"]["outcome"] == "pass"
    ev = _pooled_events(5, 6, 9, 10)  # fewer than 10 events in the before tier
    out = m.check2(ev, ev.attrs["paths"])["pooled"]
    assert out["before"]["outcome"] == "not_enough_data" and out["after"]["outcome"] == "pass"
    ev = _pooled_events(5, 10, 9, 10)  # 5/10: share 0.5 fails
    assert m.check2(ev, ev.attrs["paths"])["pooled"]["before"]["outcome"] == "fail"


def test_check2_two_sidedness_catches_everything_before() -> None:
    # A timer calling every event "before" matches the before tier but never the after tier.
    ev = _pooled_events(10, 10, 0, 10)
    out = m.check2(ev, ev.attrs["paths"])["pooled"]
    assert out["before"]["outcome"] == "pass" and out["after"]["outcome"] == "fail"


def test_check2_loh_events_are_reported_not_pooled() -> None:
    extra = [("1p_loh", "before")]
    paths = _paths(extra)
    for p in paths.paths.values():
        p.events[-1] = p.events[-1].model_copy(update={"kind": "loh"})
    ev = pd.DataFrame(_t_rows("1p", ["before"] * 10, kind="loh"))
    out = m.check2(ev, paths)
    assert out["pooled"]["before"]["n_events"] == 0
    assert out["pooled_loh_reported"]["before"]["n_events"] == 1


# ---- outputs ---------------------------------------------------------------------------------


def test_write_outputs(tmp_path: Path) -> None:
    ev = _events(["before", "after"], ["before", "after"])
    tumours = {
        "n_labelled_doubled": 2,
        "no_timing_file": 0,
        "doubled_by_type": {"AAA": {"doubled": 2, "with_timing_file": 2}},
    }
    m.write_outputs(ev, tumours, _paths(), tmp_path)
    assert pd.read_csv(tmp_path / "timing_check_events.tsv", sep="\t").shape[0] == 2
    s = json.loads((tmp_path / "timing_check_summary.json").read_text())
    assert s["check1"]["gain"]["kappa"] == 1.0
    assert s["check1"]["gain"]["verdict"]["outcome"] == "not_enough_data"
    assert s["qualifying_by_type"]["AAA"]["n_doubled"] == 2
    assert "check2" in s and "pooled" in s["check2"]
    assert s["timing_methods"]["wgd"] == "pooled_2_2"
    assert s["circular_note"].startswith("Partly circular")


def test_single_class_kappa_is_null_and_json_valid(tmp_path: Path) -> None:
    ev = _events(["before"] * 5, ["before"] * 5)
    m.write_outputs(ev, {"n_labelled_doubled": 5}, _paths(), tmp_path)

    def refuse(token: str) -> None:  # json.loads accepts NaN unless told otherwise
        raise AssertionError(f"{token} is not valid JSON")

    text = (tmp_path / "timing_check_summary.json").read_text()
    s = json.loads(text, parse_constant=refuse)
    assert s["check1"]["gain"]["n_events"] == 5
    assert s["check1"]["gain"]["kappa"] is None


def test_loh_with_gain_is_excluded(tmp_path: Path) -> None:
    _write_pooled(tmp_path, "T1", [_wgd(), _p("1q", 4, 0, 50, 0.1, 0.05, 0.2)])
    ev, _ = m.build_event_table(_labels_one(("1q_gain", "before"), ("1q_loh", "before")), tmp_path)
    assert set(ev["excluded"]) == {"", "loh_with_gain"}
    assert "loh_with_gain" in m.check1(ev)["excluded_not_in_check"]


# ---- review fixes ------------------------------------------------------------------------------


def test_no_time_is_not_pooling_failure_and_failure_is_per_pool(tmp_path: Path) -> None:
    seg_dir = tmp_path / "seg"
    seg_dir.mkdir()
    rows = [
        _wgd(),
        _p("1q", 4, 1, 50, NAN, NAN, NAN),  # R ran, gave no time (major 4): no_time
        _p("2q", 4, 2, 50, NAN, NAN, NAN, r_error="boom"),  # R failed for this pool only
        _p("3q", 4, 2, 50, 0.1, 0.05, 0.2),  # fine
    ]
    _write_pooled(tmp_path, "T1", rows)
    _write_seg(
        seg_dir, "T1", [_seg("1q", 4, 1, 50, 0.1, 0.05, 0.2), _seg("2q", 4, 2, 50, 0.1, 0.05, 0.2)]
    )
    lab = _labels_one(("1q_gain", "before"), ("2q_gain", "before"), ("3q_gain", "before"))
    ev, _ = m.build_event_table(lab, tmp_path, seg_dir=seg_dir)
    by = {r.arm: r for r in ev.itertuples()}
    assert by["1q"].excluded == "no_time"  # never rescued by the fallback
    assert by["2q"].time_method == "weighted_mean_fallback" and by["2q"].excluded == ""
    assert by["3q"].time_method == "pooled"


def test_undefined_kappa_is_its_own_outcome() -> None:
    stats = {
        "n_events": 120, "n_tumours": 30, "n_by_timing_class": {"before": 60, "after": 60},
        "agreement": 1.0, "kappa": None,
    }  # fmt: skip
    v = m._gain_verdict(stats, load_evolution_registry())
    assert v["outcome"] == "kappa_undefined"


def test_failing_agreement_is_reported_before_undefined_kappa() -> None:
    stats = {
        "n_events": 120, "n_tumours": 30, "n_by_timing_class": {"before": 60, "after": 60},
        "agreement": 0.2, "kappa": None,
    }  # fmt: skip
    v = m._gain_verdict(stats, load_evolution_registry())
    assert v["outcome"] == "fail"
    assert any("agreement" in r for r in v["reasons"])


def test_registry_fallbacks_are_logged_and_recorded(tmp_path: Path) -> None:
    reg = load_evolution_registry()
    no_entry = reg.model_copy(update={"checks": [c for c in reg.checks if c.group != "1"]})
    m.FALLBACKS_USED.clear()
    assert m._mark(no_entry, "timing_gain_agreement", "min_n") == 100
    assert any("timing_gain_agreement.min_n" in f for f in m.FALLBACKS_USED)
    broken = reg.model_copy(
        update={
            "checks": [
                c.model_copy(update={"min_n": None}) if c.id == "timing_gain_agreement" else c
                for c in reg.checks
            ]
        }
    )
    import pytest

    with pytest.raises(ValueError):
        m._mark(broken, "timing_gain_agreement", "min_n")
    m.write_outputs(_events(["before"], ["before"]), {"n_labelled_doubled": 1}, _paths(), tmp_path)
    s = json.loads((tmp_path / "timing_check_summary.json").read_text())
    assert isinstance(s["fallbacks_used"], list)
    assert "approximate" in s["check2"]["sign_test_note"]
    assert "n_clonal_snv" in json.dumps(s["field_notes"])


# ---- check 1w: PCAWG cohort option -------------------------------------------------------------


def _pcawg_setup(tmp_path: Path, monkeypatch: Any, gate: dict | None) -> Path:
    """Fixture PCAWG tree under ONCA_DATA_DIR=tmp_path; returns pcawg_dir()."""
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path))
    pdir = tmp_path / "validation" / "pcawg"
    tdir = pdir / "mutation_timing_pooled"
    tdir.mkdir(parents=True)
    _write_pooled(tdir, "A1", [_wgd(), _p("1q", 4, 2, 50, 0.1, 0.05, 0.2), _p("5p", 2, 0, 50,
                  0.1, 0.05, 0.2, status="major_not_timed")])  # fmt: skip
    _write_pooled(tdir, "A2", [_wgd(), _p("2p", 3, 2, 50, 0.5, 0.4, 0.6, t2=(0.9, 0.8, 1.0))])
    _write_pooled(tdir, "A3", [_wgd(), _p("1q", 4, 2, 50, 0.1, 0.05, 0.2)])
    rows = [
        {"case": "A1", "cancer_type": "Liver-HCC", "wgd": True, "excluded": "",
         "ev:1q_gain": "before", "ev:5p_loh": "before",
         "wgd_status_pcawg": "wgd", "wgd_uncertain": False, "grey_listed": False},
        {"case": "A2", "cancer_type": "Panc-AdenoCa", "wgd": True, "excluded": "",
         "ev:2p_gain": "after",
         "wgd_status_pcawg": "wgd", "wgd_uncertain": True, "grey_listed": False},
        {"case": "A3", "cancer_type": "Liver-HCC", "wgd": True, "excluded": "",
         "ev:1q_gain": "after",
         "wgd_status_pcawg": "no_wgd", "wgd_uncertain": False, "grey_listed": False},
    ]  # fmt: skip
    _labels(rows).to_csv(pdir / "evolution_labels_pcawg.tsv", sep="\t", index=False)
    if gate is not None:
        (pdir / "sanity_gate.json").write_text(json.dumps(gate))
    return pdir


def _forbid_event_table(monkeypatch: Any) -> None:
    """Blinding order: no label-timing comparison may happen before the gate has passed."""

    def boom(*a: Any, **k: Any) -> None:
        raise AssertionError("build_event_table called before the sanity gate passed")

    monkeypatch.setattr(m, "build_event_table", boom)


def test_pcawg_limit_needs_out_dir(tmp_path: Path, monkeypatch: Any) -> None:
    pdir = _pcawg_setup(tmp_path, monkeypatch, {"attempt": 1, "outcome": "pass"})
    with pytest.raises(SystemExit):
        m.main(["--cohort", "pcawg", "--limit", "2"])
    assert not (pdir / "timing_check_summary.json").exists()
    out = tmp_path / "smoke"
    assert m.main(["--cohort", "pcawg", "--limit", "2", "--out-dir", str(out)]) == 0


def test_explicit_gate_needs_matching_passing_attempt_file(
    tmp_path: Path, monkeypatch: Any
) -> None:
    pdir = _pcawg_setup(tmp_path, monkeypatch, None)
    _forbid_event_table(monkeypatch)
    gate = tmp_path / "elsewhere" / "gate.json"
    gate.parent.mkdir()
    gate.write_text(json.dumps({"attempt": 2, "outcome": "pass", "rho": 0.8, "n": 300}))
    assert m.main(["--cohort", "pcawg", "--sanity-gate", str(gate)]) == 0
    s = json.loads((pdir / "timing_check_summary.json").read_text())
    assert set(s) == {"cohort", "not_run"} and "attempt2" in s["not_run"]
    twin = gate.parent / "sanity_gate_attempt2.json"
    twin.write_text(json.dumps({"attempt": 2, "outcome": "fail"}))  # attempt file says fail
    assert m.main(["--cohort", "pcawg", "--sanity-gate", str(gate)]) == 0
    s = json.loads((pdir / "timing_check_summary.json").read_text())
    assert set(s) == {"cohort", "not_run"} and "not passed" in s["not_run"]
    assert not (pdir / "timing_check_events.tsv").exists()


def test_explicit_gate_with_passing_attempt_file_runs(tmp_path: Path, monkeypatch: Any) -> None:
    pdir = _pcawg_setup(tmp_path, monkeypatch, None)
    gate = tmp_path / "gate.json"
    gate.write_text(json.dumps({"attempt": 1, "outcome": "pass"}))
    (tmp_path / "sanity_gate_attempt1.json").write_text(json.dumps({"outcome": "pass"}))
    assert m.main(["--cohort", "pcawg", "--sanity-gate", str(gate)]) == 0
    assert "not_run" not in json.loads((pdir / "timing_check_summary.json").read_text())


def test_pcawg_check_refuses_without_sanity_pass(tmp_path: Path, monkeypatch: Any) -> None:
    pdir = _pcawg_setup(tmp_path, monkeypatch, None)
    _forbid_event_table(monkeypatch)
    assert m.main(["--cohort", "pcawg"]) == 0
    s = json.loads((pdir / "timing_check_summary.json").read_text())
    assert set(s) == {"cohort", "not_run"} and s["cohort"] == "pcawg"
    assert "sanity" in s["not_run"]
    assert not (pdir / "timing_check_events.tsv").exists()

    (pdir / "sanity_gate.json").write_text(
        json.dumps({"attempt": 2, "outcome": "fail", "rho": 0.5, "n": 300})
    )
    assert m.main(["--cohort", "pcawg"]) == 0
    s = json.loads((pdir / "timing_check_summary.json").read_text())
    assert set(s) == {"cohort", "not_run"}
    assert "attempt 2" in s["not_run"] and "fail" in s["not_run"]
    assert not (pdir / "timing_check_events.tsv").exists()


def test_pcawg_fail_on_attempt_one_is_not_run(tmp_path: Path, monkeypatch: Any) -> None:
    gate = {"attempt": 1, "outcome": "fail", "rho": 0.5, "n": 300}
    pdir = _pcawg_setup(tmp_path, monkeypatch, gate)
    _forbid_event_table(monkeypatch)
    m.main(["--cohort", "pcawg"])
    s = json.loads((pdir / "timing_check_summary.json").read_text())
    assert "attempt 1" in s["not_run"] and not (pdir / "timing_check_events.tsv").exists()


def test_pcawg_missing_input_is_not_run(tmp_path: Path, monkeypatch: Any) -> None:
    gate = {"attempt": 1, "outcome": "pass", "rho": 0.8, "n": 300}
    pdir = _pcawg_setup(tmp_path, monkeypatch, gate)
    (pdir / "evolution_labels_pcawg.tsv").unlink()
    m.main(["--cohort", "pcawg"])
    s = json.loads((pdir / "timing_check_summary.json").read_text())
    assert set(s) == {"cohort", "not_run"} and "missing input" in s["not_run"]


def test_pcawg_summary_shape(tmp_path: Path, monkeypatch: Any) -> None:
    gate = {"attempt": 1, "outcome": "pass", "rho": 0.8, "n": 300}
    pdir = _pcawg_setup(tmp_path, monkeypatch, gate)
    assert m.main(["--cohort", "pcawg"]) == 0
    s = json.loads((pdir / "timing_check_summary.json").read_text())
    assert s["cohort"] == "pcawg" and "not_run" not in s
    assert s["check2"] == {"skipped": "not run on PCAWG (spec non-goal)"}
    g = s["check1"]["gain"]
    assert g["n_events"] == 3 and g["n_tumours"] == 3
    assert g["agreement"] == 2 / 3 and g["verdict"]["outcome"] == "not_enough_data"
    assert g["n_fallback_events"] == 0  # no per-segment fallback on PCAWG
    assert s["check1"]["loh"]["verdict"]["outcome"] == "reported_only"
    r = s["check1w_reported"]
    assert r["doubling_agree"]["n_events"] == 2  # A1, A2 (A3 is PCAWG no_wgd)
    assert r["doubling_agree_certain"]["n_events"] == 1  # A1 only (A2 wgd_uncertain)
    assert r["doubling_agree_certain"]["agreement"] == 1.0
    assert set(r["by_histology"]) == {"Liver-HCC", "Panc-AdenoCa"}
    assert r["by_histology"]["Liver-HCC"]["n_events"] == 2
    assert r["by_histology"]["Liver-HCC"]["agreement"] == 0.5
    ev = pd.read_csv(pdir / "timing_check_events.tsv", sep="\t")
    assert len(ev) == 4


def test_pcawg_uncertain_as_strings(tmp_path: Path, monkeypatch: Any) -> None:
    gate = {"attempt": 2, "outcome": "pass", "rho": 0.8, "n": 300}
    pdir = _pcawg_setup(tmp_path, monkeypatch, gate)
    lab = pd.read_csv(pdir / "evolution_labels_pcawg.tsv", sep="\t", dtype=str).fillna("")
    lab["wgd_uncertain"] = lab["wgd_uncertain"].str.upper()  # "TRUE" / "FALSE"
    lab.to_csv(pdir / "evolution_labels_pcawg.tsv", sep="\t", index=False)
    m.main(["--cohort", "pcawg"])
    s = json.loads((pdir / "timing_check_summary.json").read_text())
    assert s["check1w_reported"]["doubling_agree_certain"]["n_events"] == 1


def test_tcga_default_unchanged(tmp_path: Path, monkeypatch: Any) -> None:
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path))
    vdir = tmp_path / "validation"
    tdir = vdir / "mutation_timing_pooled"
    tdir.mkdir(parents=True)
    _write_pooled(tdir, "T1", [_wgd(), _p("1q", 4, 2, 50, 0.1, 0.05, 0.2)])
    _labels_one(("1q_gain", "before")).to_csv(vdir / "evolution_labels.tsv", sep="\t", index=False)
    assert m.main(["--timing", str(tdir), "--segment-timing", str(tmp_path / "none")]) == 0
    s = json.loads((vdir / "timing_check_summary.json").read_text())
    assert "pooled" in s["check2"] and "cohort" not in s and "check1w_reported" not in s
    assert s["check1"]["gain"]["n_events"] == 1
    assert (vdir / "timing_check_events.tsv").exists()
