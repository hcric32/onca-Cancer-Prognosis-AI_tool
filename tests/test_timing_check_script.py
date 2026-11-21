"""Tests for the labels/tiers vs mutation-timing script (synthetic tables only, no real data)."""

import json
from pathlib import Path

import pandas as pd

from onca.annotation import arms
from onca.evolution.paths import CancerTypePath, EvolutionPaths, TierEvent
from onca.genome import GenomeBuild
from scripts.validation import timing_check as m

B = GenomeBuild.GRCH37
COLS = [
    "chromosome", "start", "end", "major", "minor", "n_snv", "n_clonal_snv", "n_early", "n_late",
    "time", "time_lo", "time_up", "time_2nd", "time_2nd_lo", "time_2nd_up", "timing_class",
    "timing_tier", "purity",
]  # fmt: skip


def _arm(name: str):  # type: ignore[no-untyped-def]
    return next(a for a in arms(B) if a.name == name)


def _seg(arm: str, major: int, minor: int, n: int, t: float, lo: float, up: float) -> dict:
    a = _arm(arm)
    return dict(
        chromosome=a.chromosome, start=a.start, end=a.end, major=major, minor=minor,
        n_snv=n, n_clonal_snv=n, n_early=0, n_late=0, time=t, time_lo=lo, time_up=up,
        time_2nd=None, time_2nd_lo=None, time_2nd_up=None, timing_class="", timing_tier="",
        purity=0.8,
    )  # fmt: skip


def _write(dir_: Path, case: str, rows: list[dict]) -> None:
    pd.DataFrame(rows, columns=COLS).to_csv(dir_ / f"{case}.tsv", sep="\t", index=False)


def test_interval_label() -> None:
    assert m.interval_label(0.05, 0.2, 0.4, 0.6) == "before"
    assert m.interval_label(0.7, 0.9, 0.4, 0.6) == "after"
    assert m.interval_label(0.3, 0.7, 0.4, 0.6) == "ambiguous"
    assert m.interval_label(0.1, 0.4, 0.4, 0.6) == "ambiguous"  # touching is overlapping


def _labels(rows: list[dict]) -> pd.DataFrame:
    return pd.DataFrame(rows).fillna({"excluded": ""})


def test_event_table_labels_exclusions_and_plain_losses(tmp_path: Path) -> None:
    wgd = [_seg("10p", 2, 2, 100, 0.5, 0.4, 0.6)]
    rows = [
        *wgd,
        _seg("1q", 4, 2, 50, 0.1, 0.05, 0.2),  # before
        _seg("2p", 3, 2, 50, 0.9, 0.8, 1.0),  # after
        _seg("3p", 4, 2, 50, 0.5, 0.3, 0.7),  # ambiguous
        _seg("4p", 3, 2, 5, 0.9, 0.8, 1.0),  # too few clonal SNVs
        _seg("5p", 2, 0, 50, 0.1, 0.05, 0.2),  # copy-neutral LOH before
        _seg("6p", 1, 0, 50, 0.1, 0.05, 0.2),  # loss
    ]
    _write(tmp_path, "T1", rows)
    labels = _labels(
        [
            {
                "case": "T1", "cancer_type": "AAA", "wgd": True, "excluded": "",
                "ev:1q_gain": "before", "ev:2p_gain": "before", "ev:3p_gain": "before",
                "ev:4p_gain": "after", "ev:5p_loh": "before", "ev:6p_loss": "before",
                "ev:6p_loh": "ambiguous",
            },
            {"case": "T2", "cancer_type": "AAA", "wgd": True, "excluded": ""},  # no timing file
            {"case": "T3", "cancer_type": "AAA", "wgd": False, "excluded": ""},
            {"case": "T4", "cancer_type": "AAA", "wgd": True, "excluded": "qc_fails"},
        ]
    )  # fmt: skip
    ev, tumours = m.build_event_table(labels, tmp_path)
    by = {(r.arm, r.kind): r for r in ev.itertuples()}
    assert by[("1q", "gain")].timing_label == "before"
    assert by[("2p", "gain")].timing_label == "after"
    assert by[("3p", "gain")].timing_label == "ambiguous"
    assert by[("4p", "gain")].excluded == "too_few_clonal_snv"
    assert by[("5p", "loh")].timing_label == "before"
    assert by[("6p", "loss")].excluded == "loss_not_timed"
    assert by[("6p", "loh")].excluded == "loh_from_loss_not_timed"
    assert tumours == {"n_labelled_doubled": 2, "no_timing_file": 1}

    s = m.check1(ev)
    assert s["gain"]["n_events"] == 2  # 1q and 2p only; 3p ambiguous, 4p excluded
    assert s["gain"]["agreement"] == 0.5
    assert s["gain"]["ambiguous_share"]["mutation_timing"] == 1 / 3
    assert s["gain"]["ambiguous_share"]["onca"] == 0.0
    assert s["gain"]["excluded"] == {"too_few_clonal_snv": 1}
    assert s["loh"]["n_events"] == 1
    assert "loss" not in s
    assert s["excluded_not_in_check"]["loss_not_timed"] == 1


def test_no_wgd_time_excludes_every_arm(tmp_path: Path) -> None:
    _write(tmp_path, "T1", [_seg("1q", 4, 2, 50, 0.1, 0.05, 0.2)])
    labels = _labels(
        [{"case": "T1", "cancer_type": "AAA", "wgd": True, "excluded": "", "ev:1q_gain": "before"}]
    )
    ev, _ = m.build_event_table(labels, tmp_path)
    assert ev["excluded"].tolist() == ["no_wgd_time"]


def _events(onca: list[str], tm: list[str]) -> pd.DataFrame:
    n = len(onca)
    return pd.DataFrame(
        {
            "case": [f"T{i}" for i in range(n)],
            "cancer_type": "AAA",
            "arm": "1q",
            "kind": "gain",
            "onca_label": onca,
            "timing_label": tm,
            "n_snv": 50,
            "excluded": "",
        }
    )


def test_known_agreement_and_kappa() -> None:
    onca = ["before"] * 4 + ["after"] * 4
    tm = ["before", "before", "before", "after", "after", "after", "after", "before"]
    s = m.check1(_events(onca, tm))["gain"]
    assert s["n_events"] == 8
    assert s["agreement"] == 0.75
    assert s["kappa"] == 0.5
    perfect = m.check1(_events(onca, onca))["gain"]
    assert perfect["kappa"] == 1.0


def _paths() -> EvolutionPaths:
    ev = [
        TierEvent(event_id=i, kind="gain", tier=t, fraction_in_tier=0.9, ci_low=0.8, ci_high=1.0,
                  prevalence=0.5, n_with_event=10)
        for i, t in (("1q_gain", "before"), ("2p_gain", "before"), ("3p_gain", "after"))
    ]  # fmt: skip
    return EvolutionPaths(
        version="t", approval_commit=None, built_from="t", onca_version="t",
        paths={"AAA": CancerTypePath(cancer_type="AAA", n_doubled=20, n_total=20, events=ev)},
    )  # fmt: skip


def test_check2_before_tier_majority_and_minimums() -> None:
    rows = []
    for i in range(10):  # 1q gain: 8 of 10 tumours before -> majority before
        rows.append(("1q", f"T{i}", "before" if i < 8 else "after"))
    for i in range(10):  # 2p gain: 3 of 10 before -> not majority
        rows.append(("2p", f"T{i}", "before" if i < 3 else "after"))
    for i in range(10):  # 3p is an after-tier event: ignored
        rows.append(("3p", f"T{i}", "before"))
    ev = pd.DataFrame(
        [
            {"case": c, "cancer_type": "AAA", "arm": a, "kind": "gain", "onca_label": "before",
             "timing_label": t, "n_snv": 50, "excluded": ""}
            for a, c, t in rows
        ]
    )  # fmt: skip
    ev2 = pd.concat([ev, ev.assign(cancer_type="BBB").head(4)], ignore_index=True)
    out = m.check2(ev2, _paths())
    assert set(out["cancer_types"]) == {"AAA"}  # BBB has under the minimum qualifying tumours
    aaa = out["cancer_types"]["AAA"]
    assert aaa["n_qualifying_tumours"] == 10
    assert aaa["n_before_tier_events"] == 2
    assert aaa["n_majority_before"] == 1
    assert aaa["share_majority_before"] == 0.5
    assert out["types_below_minimum"] == ["BBB"]


def test_write_outputs(tmp_path: Path) -> None:
    ev = _events(["before", "after"], ["before", "after"])
    m.write_outputs(ev, {"n_labelled_doubled": 2, "no_timing_file": 0}, _paths(), tmp_path)
    assert pd.read_csv(tmp_path / "timing_check_events.tsv", sep="\t").shape[0] == 2
    s = json.loads((tmp_path / "timing_check_summary.json").read_text())
    assert s["check1"]["gain"]["kappa"] == 1.0
    assert "check2" in s
