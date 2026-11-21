"""Tests for the relapse check (synthetic readings and segment files, no real data, no network)."""

import json
from pathlib import Path

import pandas as pd

from onca.annotation import arms
from onca.evolution.model import PathEvent
from onca.evolution.paths import CancerTypePath, EvolutionPaths, TierEvent
from onca.evolution.reading import EvolutionReading
from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length
from onca.reference.gdc_pairs import PairPick, PickedFile, picks_json
from scripts.validation import relapse_next_events as rne

AFTER = ["1q_gain", "8q_gain", "5p_gain", "7p_gain", "9q_loh", "20q_gain"]  # prevalence order
TOP5 = AFTER[:5]


def tier(event_id: str, kind: str, which: str, prevalence: float) -> TierEvent:
    return TierEvent.model_validate(
        {
            "event_id": event_id,
            "kind": kind,
            "tier": which,
            "fraction_in_tier": 0.5,
            "ci_low": 0.3,
            "ci_high": 0.7,
            "prevalence": prevalence,
            "n_with_event": 20,
        }
    )


def paths() -> EvolutionPaths:
    events = [
        tier(e, "loh" if "loh" in e else "gain", "after", 0.9 - i / 10) for i, e in enumerate(AFTER)
    ]
    events.append(tier("17p_loss", "loss", "before", 0.8))
    events.append(tier("3p_loss", "loss", "after", 0.99))  # a loss is never a "next" event
    ctype = CancerTypePath(cancer_type="AAA", n_doubled=50, n_total=60, events=events)
    return EvolutionPaths(
        version="t", approval_commit=None, built_from="t", onca_version="t", paths={"AAA": ctype}
    )


def ev(event_id: str, label: str = "after", counts: bool = True) -> PathEvent:
    kind = "loh" if event_id.endswith("loh") else "loss" if event_id.endswith("loss") else "gain"
    return PathEvent.model_validate(
        {
            "event_id": event_id,
            "kind": kind,
            "label": label,
            "reason": None,
            "validated": counts,
            "counts": counts,
        }
    )


def reading(
    status: str = "placed",
    have: list[PathEvent] | None = None,
    next_ids: list[str] | None = None,
    qc_unreliable: bool = False,
) -> EvolutionReading:
    return EvolutionReading.model_validate(
        {
            "status": status,
            "message": "",
            "cancer_type": "AAA",
            "events": [e.model_dump() for e in have or []],
            "before_tier": [],
            "after_tier": [],
            "next_events": [{"event_id": i, "fraction": 0.5, "n": 50} for i in next_ids or []],
            "next_events_exploratory": True,
            "context": [],
            "qc_unreliable": qc_unreliable,
            "draft": True,
            "paths_version": "t",
            "registry_version": "t",
        }
    )


def pick(case: str) -> PairPick:
    return PairPick(
        case,
        "AAA",
        "recurrence",
        PickedFile(f"{case}-01A", "Primary Tumor", f"{case}-p", "0" * 32),
        PickedFile(f"{case}-02A", "Recurrent Tumor", f"{case}-r", "0" * 32),
    )


def touch(raw: Path, p: PairPick) -> None:
    (raw / p.case).mkdir(parents=True)
    (raw / p.case / f"{p.primary.sample}.seg.txt").write_text("x")
    (raw / p.case / f"{p.other.sample}.seg.txt").write_text("x")


def fake_analyse(readings: dict[str, EvolutionReading]) -> rne.Analyse:
    return lambda path, ctype: readings[path.name]


def three_pairs(tmp_path: Path) -> tuple[list[PairPick], rne.Analyse]:
    picks = [pick("TCGA-A1"), pick("TCGA-A2"), pick("TCGA-A3")]
    for p in picks:
        touch(tmp_path, p)
    prim = reading(have=[ev("17p_loss")], next_ids=TOP5)
    readings = {
        # gained a predicted event (1q_gain) -> hit
        "TCGA-A1-02A.seg.txt": reading(have=[ev("17p_loss"), ev("1q_gain")]),
        # gained 20q_gain, which was in the pool but not predicted -> miss
        "TCGA-A2-02A.seg.txt": reading(have=[ev("17p_loss"), ev("20q_gain")]),
        # gained 9q_loh (predicted) but ambiguous, so it does not count -> miss
        "TCGA-A3-02A.seg.txt": reading(have=[ev("17p_loss"), ev("9q_loh", "ambiguous", False)]),
    }
    for p in picks:
        readings[f"{p.case}-01A.seg.txt"] = prim
    return picks, fake_analyse(readings)


def test_known_hit_rate_and_reproducible_baseline(tmp_path: Path) -> None:
    picks, analyse = three_pairs(tmp_path)
    table, summary = rne.run_check(picks, tmp_path, analyse, paths())
    assert summary["n_usable"] == 3 and summary["excluded"] == {}
    assert summary["n_hits"] == 1 and summary["hit_rate"] == 1 / 3
    assert list(table["hit"]) == [True, False, False]
    assert table.loc[0, "gained"] == "1q_gain"
    assert table.loc[0, "predicted"] == ";".join(TOP5)
    # pool = after-tier gain/loh events the primary lacks (6; the after-tier loss is not one)
    assert list(table["pool_size"]) == [6, 6, 6]
    assert summary["seed"] == 2026 and summary["n_draws"] == 1000
    assert rne.run_check(picks, tmp_path, analyse, paths())[1] == summary
    # a 5-of-6 draw contains the one gained event with probability 5/6 for A1, and for A2
    # (gained 20q_gain, the 6th) too; A3 gained nothing countable: expected rate = 2 * (5/6) / 3
    assert abs(summary["baseline_mean"] - 2 * (5 / 6) / 3) < 0.03
    assert 1 / 1001 <= summary["p_value"] <= 1.0


def test_baseline_degenerate_case() -> None:
    r = rne.PairResult("c", "AAA", predicted=TOP5, pool=TOP5, gained=["1q_gain"])
    r.gained_all = {"1q_gain"}
    assert set(rne.baseline_hit_rates([r], 50, 2026)) == {1.0}  # every draw takes the whole pool
    summary = rne.summarise([r], 50, 2026)
    assert summary["hit_rate"] == 1.0 and summary["p_value"] == 1.0


def test_excluded_pairs_are_counted_with_reasons(tmp_path: Path) -> None:
    names = ["ok", "nodbl", "nopath", "qc", "nonext", "rec", "recqc", "missing"]
    picks = [pick(f"TCGA-{n}") for n in names]
    for p in picks[:-1]:
        touch(tmp_path, p)
    good = reading(have=[ev("17p_loss")], next_ids=TOP5)
    rec_ok = reading(have=[ev("17p_loss"), ev("1q_gain")])
    readings: dict[str, EvolutionReading] = {}
    for p in picks:
        readings[f"{p.primary.sample}.seg.txt"] = good
        readings[f"{p.other.sample}.seg.txt"] = rec_ok
    readings["TCGA-nodbl-01A.seg.txt"] = reading("no_doubling")
    readings["TCGA-nopath-01A.seg.txt"] = reading("labels_only")
    readings["TCGA-qc-01A.seg.txt"] = reading(next_ids=TOP5, qc_unreliable=True)
    readings["TCGA-nonext-01A.seg.txt"] = reading()
    readings["TCGA-rec-02A.seg.txt"] = reading("no_doubling")
    readings["TCGA-recqc-02A.seg.txt"] = reading(qc_unreliable=True)
    table, summary = rne.run_check(picks, tmp_path, fake_analyse(readings), paths())
    assert summary["n_pairs"] == 8 and summary["n_usable"] == 1
    assert summary["excluded"] == {
        "primary_labels_only": 1,
        "primary_no_doubling": 1,
        "primary_no_next_events": 1,
        "primary_qc_fails": 1,
        "primary_segment_file_missing": 1,
        "recurrence_no_doubling": 1,
        "recurrence_qc_fails": 1,
    }
    assert summary["hit_rate"] == 1.0
    assert summary["enough_pairs"] is False  # 1 < the draft minimum of 20 pairs
    assert summary["usable_by_cancer_type"] == {"AAA": 1}
    assert table["hit"].notna().sum() == 1


def test_unvalidated_events_count_only_when_asked(tmp_path: Path) -> None:
    p = pick("TCGA-U1")
    touch(tmp_path, p)
    readings = {
        "TCGA-U1-01A.seg.txt": reading(have=[ev("17p_loss")], next_ids=TOP5),
        "TCGA-U1-02A.seg.txt": reading(have=[ev("1q_gain", "after", False)]),
    }
    _, strict = rne.run_check([p], tmp_path, fake_analyse(readings), paths())
    _, loose = rne.run_check([p], tmp_path, fake_analyse(readings), paths(), True)
    assert strict["n_hits"] == 0 and loose["n_hits"] == 1
    assert loose["counted_events"] == "all non-ambiguous"
    assert strict["counted_events"] == "validated only"


def test_events_the_primary_already_had_are_not_gained(tmp_path: Path) -> None:
    p = pick("TCGA-U2")
    touch(tmp_path, p)
    readings = {
        "TCGA-U2-01A.seg.txt": reading(have=[ev("8q_gain", "after", False)], next_ids=TOP5),
        "TCGA-U2-02A.seg.txt": reading(have=[ev("8q_gain")]),
    }
    table, summary = rne.run_check([p], tmp_path, fake_analyse(readings), paths())
    assert summary["n_hits"] == 0 and table.loc[0, "pool_size"] == 5


def gdc_segments(name: str, doubled: bool) -> str:
    p17 = next(a for a in arms(GenomeBuild.GRCH38) if a.name == "17p")
    cn = 2 if doubled else 1
    rows = []
    for c in AUTOSOMES:
        end = chromosome_length(GenomeBuild.GRCH38, c)
        if c == "17":
            rows.append(f"{name}\tchr17\t1\t{p17.end}\t{cn}\t{cn}\t0")
            rows.append(f"{name}\tchr17\t{p17.end + 1}\t{end}\t{2 * cn}\t{cn}\t{cn}")
        else:
            rows.append(f"{name}\tchr{c}\t1\t{end}\t{2 * cn}\t{cn}\t{cn}")
    head = "GDC_Aliquot\tChromosome\tStart\tEnd\tCopy_Number\tMajor_Copy_Number\tMinor_Copy_Number"
    return head + "\n" + "\n".join(rows) + "\n"


def test_analyse_file_runs_onca_on_a_gdc_segment_file(tmp_path: Path) -> None:
    f = tmp_path / "t.seg.txt"
    f.write_text(gdc_segments("al1", True))
    doubled = rne.analyse_file(f, "AAA")
    assert doubled.status in ("placed", "labels_only")
    assert "17p_loss" in {e.event_id for e in doubled.events}
    f.write_text(gdc_segments("al2", False))
    assert rne.analyse_file(f, "AAA").status == "no_doubling"


def test_main_writes_tsv_and_json(tmp_path: Path) -> None:
    raw = tmp_path / "raw"
    p = pick("TCGA-M1")
    (raw / p.case).mkdir(parents=True)
    (raw / p.case / f"{p.primary.sample}.seg.txt").write_text(gdc_segments("a", False))
    (raw / p.case / f"{p.other.sample}.seg.txt").write_text(gdc_segments("b", False))
    pairs = tmp_path / "pairs.json"
    pairs.write_text(picks_json([p]))
    out = tmp_path / "out"
    rc = rne.main(["--pairs", str(pairs), "--raw", str(raw), "--out-dir", str(out)])
    assert rc == 0
    tsv = pd.read_csv(out / "relapse_next_events_pairs.tsv", sep="\t")
    assert list(tsv.columns) == rne.PAIR_COLUMNS
    assert tsv.loc[0, "excluded_reason"] == "primary_no_doubling"
    summary = json.loads((out / "relapse_next_events_summary.json").read_text())
    assert summary["n_pairs"] == 1 and summary["n_usable"] == 0 and summary["hit_rate"] is None
