"""Tests for the relapse check (synthetic readings and segment files, no real data, no network)."""

import json
from pathlib import Path
from typing import Any

import pandas as pd
import pytest

from onca.evolution.model import PathEvent
from onca.evolution.reading import EvolutionReading
from onca.evolution.registry import load_evolution_registry
from onca.reference.gdc_pairs import PairPick, PickedFile, picks_json
from scripts.validation import relapse_next_events as rne
from tests.evolution_helpers import TOP5, ev, gdc_segments, paths, reading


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


def fake_analyse(
    readings: dict[str, EvolutionReading], ploidies: dict[str, float] | None = None
) -> rne.Analyse:
    return lambda path, ctype: rne.Analysed(
        readings[path.name], (ploidies or {}).get(path.name, 4.0)
    )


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
    assert summary["n_pool_informative"] == 3 and summary["evaluable"] is True
    assert summary["n_shuffle_informative"] == 3 and summary["single_pair_types"] == {}
    assert summary["n_counted_recurrence_events"] == 2 + 2 + 1  # A1, A2: 17p_loss + one; A3: 17p
    assert summary["by_cancer_type"]["AAA"]["n"] == 3
    assert summary["by_cancer_type"]["AAA"]["hit_rate"] == 1 / 3
    assert summary["pool_informative"]["n"] == 3
    assert set(summary["question"]) >= {"random_from_pool", "cross_patient_shuffle"}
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
    rp = summary["random_from_pool"]
    assert abs(rp["baseline_mean"] - 2 * (5 / 6) / 3) < 0.03
    assert 1 / 1001 <= rp["p_value"] <= 1.0
    assert 1 / 1001 <= summary["p_value"] <= 1.0  # the headline p is the shuffle p
    assert summary["p_value"] == summary["cross_patient_shuffle"]["p_value"]


def test_baseline_degenerate_case() -> None:
    rs = []
    for case in ("c1", "c2"):
        r = rne.PairResult(case, "AAA", predicted=TOP5, pool=TOP5, gained=["1q_gain"])
        r.gained_all = {"1q_gain"}
        r.counted_recurrence = {"1q_gain"}
        rs.append(r)
    assert set(rne.baseline_hit_rates(rs, 50, 2026)) == {1.0}  # every draw takes the whole pool
    summary = rne.summarise(rs, 50, 2026)
    assert summary["hit_rate"] == 1.0 and summary["p_value"] == 1.0
    assert summary["random_from_pool"]["p_value"] == 1.0


def test_excluded_pairs_are_counted_with_reasons(tmp_path: Path) -> None:
    names = ["ok", "nodbl", "nopath", "qc", "nonext", "rec", "recqc", "missing", "hip", "hir"]
    picks = [pick(f"TCGA-{n}") for n in names]
    for p in picks:
        if p.case != "TCGA-missing":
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
    ploidies = {"TCGA-hip-01A.seg.txt": 6.2, "TCGA-hir-02A.seg.txt": 7.0}
    table, summary = rne.run_check(picks, tmp_path, fake_analyse(readings, ploidies), paths())
    assert summary["n_pairs"] == 10 and summary["n_usable"] == 1
    assert summary["excluded"] == {
        "primary_high_ploidy": 1,
        "primary_labels_only": 1,
        "primary_no_doubling": 1,
        "primary_no_next_events": 1,
        "primary_qc_fails": 1,
        "primary_segment_file_missing": 1,
        "recurrence_high_ploidy": 1,
        "recurrence_no_doubling": 1,
        "recurrence_qc_fails": 1,
    }
    assert summary["n_shuffle_informative"] == 0 and summary["hit_rate"] is None
    assert summary["all_usable"]["hit_rate"] == 1.0 and summary["all_usable"]["n"] == 1
    assert summary["enough_pairs"] is False  # 0 < the registry minimum of 20 pairs
    assert summary["usable_by_cancer_type"] == {"AAA": 1}
    assert table["hit"].notna().sum() == 1


def test_clear_labels_count_by_default_and_validated_only_is_explicit(tmp_path: Path) -> None:
    p = pick("TCGA-U1")
    touch(tmp_path, p)
    readings = {
        "TCGA-U1-01A.seg.txt": reading(have=[ev("17p_loss")], next_ids=TOP5),
        "TCGA-U1-02A.seg.txt": reading(have=[ev("1q_gain", "after", False)]),
    }
    _, loose = rne.run_check([p], tmp_path, fake_analyse(readings), paths())
    _, strict = rne.run_check([p], tmp_path, fake_analyse(readings), paths(), False)
    # the lone pair is not shuffle-informative, so evaluability is not judged (None, not True)
    assert strict["evaluable"] is None and strict["all_usable"]["n_hits"] is None
    assert strict["n_counted_recurrence_events"] == 0
    assert loose["all_usable"]["n_hits"] == 1 and loose["evaluable"] is None
    assert loose["counted_events"] == "all non-ambiguous (regardless of validated status)"
    assert loose["include_unvalidated"] is True
    assert strict["counted_events"] == "validated only" and strict["include_unvalidated"] is False


def test_events_the_primary_already_had_are_not_gained(tmp_path: Path) -> None:
    p = pick("TCGA-U2")
    touch(tmp_path, p)
    readings = {
        "TCGA-U2-01A.seg.txt": reading(have=[ev("8q_gain", "after", False)], next_ids=TOP5),
        "TCGA-U2-02A.seg.txt": reading(have=[ev("8q_gain")]),
    }
    table, summary = rne.run_check([p], tmp_path, fake_analyse(readings), paths())
    assert summary["all_usable"]["n_hits"] == 0 and table.loc[0, "pool_size"] == 5


def test_pool_not_larger_than_prediction_is_not_informative(tmp_path: Path) -> None:
    p = pick("TCGA-U3")
    touch(tmp_path, p)
    readings = {
        "TCGA-U3-01A.seg.txt": reading(have=[ev("20q_gain", "after", False)], next_ids=TOP5),
        "TCGA-U3-02A.seg.txt": reading(have=[ev("1q_gain")]),
    }
    _, summary = rne.run_check([p], tmp_path, fake_analyse(readings), paths())
    assert summary["n_usable"] == 1 and summary["n_pool_informative"] == 0
    assert summary["enough_pairs"] is False
    assert summary["all_usable"]["hit_rate"] == 1.0
    assert summary["pool_informative"]["n"] == 0


def test_not_evaluable_when_no_recurrence_event_counts(tmp_path: Path) -> None:
    picks, _ = three_pairs(tmp_path)
    prim = reading(have=[ev("17p_loss", "before", False)], next_ids=TOP5)
    readings = {}
    for p in picks:
        readings[f"{p.primary.sample}.seg.txt"] = prim
        readings[f"{p.other.sample}.seg.txt"] = reading(have=[ev("1q_gain", "ambiguous", False)])
    table, summary = rne.run_check(picks, tmp_path, fake_analyse(readings), paths())
    assert summary["evaluable"] is False and summary["n_counted_recurrence_events"] == 0
    assert summary["n_usable"] == 3 and summary["hit_rate"] is None
    assert summary["p_value"] is None and "not evaluable" in summary["note"]
    assert summary["enough_pairs"] is False  # 3 shuffle-informative pairs < the registry's 20
    assert list(table["n_counted_recurrence_events"]) == [0, 0, 0]


def two_same_type_pairs(
    tmp_path: Path, rec_a: PathEvent, rec_b: PathEvent
) -> tuple[list[PairPick], rne.Analyse]:
    picks = [pick("TCGA-S1"), pick("TCGA-S2")]
    readings: dict[str, EvolutionReading] = {}
    for p, rec in zip(picks, (rec_a, rec_b), strict=True):
        touch(tmp_path, p)
        readings[f"{p.primary.sample}.seg.txt"] = reading(have=[ev("17p_loss")], next_ids=TOP5)
        readings[f"{p.other.sample}.seg.txt"] = reading(have=[rec])
    return picks, fake_analyse(readings)


def test_cross_patient_shuffle_is_reproducible_and_exact_for_identical_predictions(
    tmp_path: Path,
) -> None:
    picks, analyse = two_same_type_pairs(tmp_path, ev("1q_gain"), ev("17p_loss"))
    results = [rne.assess_pair(p, tmp_path, analyse, paths()) for p in picks]
    rates = rne.shuffle_hit_rates(results, 200, 2026)
    # both primaries predict the same 5 events and only one recurrence gained one of them
    assert set(rates) == {0.5}
    assert (rne.shuffle_hit_rates(results, 200, 2026) == rates).all()
    _, summary = rne.run_check(picks, tmp_path, analyse, paths())
    assert summary["cross_patient_shuffle"]["null_mean"] == 0.5
    assert summary["cross_patient_shuffle"]["p_value"] == 1.0  # observed 0.5, never beaten
    assert rne.stable_seed("TCGA-S1") != rne.stable_seed("TCGA-S2")
    assert rne.stable_seed("TCGA-S1") == rne.stable_seed("TCGA-S1")


def test_baseline_of_a_pair_does_not_depend_on_other_pairs(tmp_path: Path) -> None:
    picks, analyse = two_same_type_pairs(tmp_path, ev("1q_gain"), ev("20q_gain"))
    results = [rne.assess_pair(p, tmp_path, analyse, paths()) for p in picks]
    alone = rne.pair_baseline(results[1], 300)
    assert (rne.pair_baseline(results[1], 300) == alone).all()
    both = rne.baseline_hit_rates(results, 300)
    expected = (rne.pair_baseline(results[0], 300).astype(float) + alone) / 2
    assert (both == expected).all()


def test_recurrence_label_split_and_top_k_vs_rest(tmp_path: Path) -> None:
    picks, analyse = two_same_type_pairs(tmp_path, ev("5p_gain", "before"), ev("1q_gain", "after"))
    table, summary = rne.run_check(picks, tmp_path, analyse, paths())
    assert list(table["gained_labels"]) == ["5p_gain:before", "1q_gain:after"]
    assert summary["gained_predicted_by_label"] == {"after": 1, "before": 1}
    assert summary["hit_rate_all_gains"] == 1.0
    assert summary["hit_rate_after_only"] == 0.5
    rest = summary["top_k_vs_rest"]
    assert rest["n_predicted"] == 10 and rest["predicted_gain_rate"] == 0.2
    assert rest["n_outside"] == 2 and rest["outside_gain_rate"] == 0.0


def test_gain_outside_top_k_is_counted_in_outside_rate(tmp_path: Path) -> None:
    picks, analyse = two_same_type_pairs(tmp_path, ev("20q_gain"), ev("20q_gain"))
    _, summary = rne.run_check(picks, tmp_path, analyse, paths())
    assert summary["hit_rate"] == 0.0
    assert summary["top_k_vs_rest"]["outside_gain_rate"] == 1.0


def test_reference_overlap_is_reported(tmp_path: Path) -> None:
    picks, analyse = two_same_type_pairs(tmp_path, ev("1q_gain"), ev("17p_loss"))
    _, summary = rne.run_check(picks, tmp_path, analyse, paths(), reference={"TCGA-S1"})
    ov = summary["reference_overlap"]
    assert ov["n_in_reference"] == 1 and ov["n_not_in_reference"] == 1
    assert ov["hit_rate_excluding_reference"] == 0.0  # only S2 left, and it missed
    _, plain = rne.run_check(picks, tmp_path, analyse, paths())
    assert plain["reference_overlap"] == {"available": False}


def test_unreadable_segment_file_is_excluded_not_fatal(tmp_path: Path) -> None:
    p = pick("TCGA-B1")
    touch(tmp_path, p)

    def broken(path: Path, ctype: str) -> rne.Analysed:
        raise ValueError("Error tokenizing data")

    _, summary = rne.run_check([p], tmp_path, broken, paths())
    assert summary["excluded"] == {"primary_segment_file_unreadable": 1}


def test_analyse_file_runs_onca_on_a_gdc_segment_file(tmp_path: Path) -> None:
    f = tmp_path / "t.seg.txt"
    f.write_text(gdc_segments("al1", True))
    doubled = rne.analyse_file(f, "AAA")
    assert doubled.reading.status == "labels_only"  # doubled, but AAA has no shipped path
    assert doubled.ploidy == pytest.approx(4.0, abs=0.05)
    assert "17p_loss" in {e.event_id for e in doubled.reading.events}
    f.write_text(gdc_segments("al2", False))
    diploid = rne.analyse_file(f, "AAA")
    assert diploid.reading.status == "no_doubling"
    assert diploid.ploidy is not None and diploid.ploidy < 2.5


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


# ---------------------------------------------------------- registered null and headline


def typed_pick(case: str, ctype: str) -> PairPick:
    base = pick(case)
    return PairPick(base.case, ctype, base.stratum, base.primary, base.other)


def mixed_types(tmp_path: Path, spec: dict[str, list[str]]) -> tuple[list[PairPick], rne.Analyse]:
    """spec: cancer type -> recurrence event id per pair (one pair per entry)."""
    picks: list[PairPick] = []
    readings: dict[str, EvolutionReading] = {}
    n = 0
    for ctype, recs in spec.items():
        for rec in recs:
            p = typed_pick(f"TCGA-{ctype}{n}", ctype)
            n += 1
            touch(tmp_path, p)
            picks.append(p)
            readings[f"{p.primary.sample}.seg.txt"] = reading(have=[ev("17p_loss")], next_ids=TOP5)
            readings[f"{p.other.sample}.seg.txt"] = reading(have=[ev(rec)])
    return picks, fake_analyse(readings)


def multi_paths() -> Any:
    """paths() has a single type AAA; the other cancer types share its path."""
    base = paths()
    path = base.paths["AAA"]
    return base.model_copy(update={"paths": {t: path for t in ("AAA", "BBB", "CCC")}})


def test_single_pair_types_are_left_out_of_n_and_the_headline(tmp_path: Path) -> None:
    picks, analyse = mixed_types(
        tmp_path, {"AAA": ["1q_gain", "20q_gain"], "BBB": ["8q_gain"], "CCC": ["5p_gain"]}
    )
    _, summary = rne.run_check(picks, tmp_path, analyse, multi_paths())
    assert summary["n_usable"] == 4 and summary["n_shuffle_informative"] == 2
    assert summary["shuffle_informative_by_cancer_type"] == {"AAA": 2}
    assert set(summary["single_pair_types"]) == {"BBB", "CCC"}
    assert summary["single_pair_types"]["BBB"]["n"] == 1
    assert summary["single_pair_types"]["BBB"]["hit_rate"] == 1.0
    # headline: AAA only, 1 of 2 hit
    assert summary["n_hits"] == 1 and summary["hit_rate"] == 0.5
    assert summary["cross_patient_shuffle"]["n_pairs"] == 2
    # reported beside it: every usable pair
    assert summary["all_usable"]["n"] == 4 and summary["all_usable"]["hit_rate"] == 0.75
    assert summary["min_pairs_per_cancer_type_for_shuffle"] == 2


def test_pair_floor_and_p_mark_come_from_the_registry(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    picks, analyse = mixed_types(tmp_path, {"AAA": ["1q_gain", "20q_gain", "8q_gain"]})
    _, summary = rne.run_check(picks, tmp_path, analyse, multi_paths())
    assert summary["min_pairs_required"] == 20 and summary["enough_pairs"] is False
    assert summary["max_p"] == 0.05 and summary["registry_check_id"] == rne.CHECK_ID
    reg = load_evolution_registry()
    checks = [c.model_copy(update={"min_n": 3}) if c.id == rne.CHECK_ID else c for c in reg.checks]
    patched = reg.model_copy(update={"checks": checks})
    monkeypatch.setattr(rne, "load_evolution_registry", lambda: patched)
    _, again = rne.run_check(picks, tmp_path, analyse, multi_paths())
    assert again["min_pairs_required"] == 3 and again["enough_pairs"] is True


def test_min_pairs_per_type_is_read_from_the_registry(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    picks, analyse = mixed_types(tmp_path, {"AAA": ["1q_gain", "20q_gain"], "BBB": ["8q_gain"]})
    reg = load_evolution_registry()
    patched = reg.model_copy(update={"check3_min_pairs_per_cancer_type_for_shuffle": 3})
    monkeypatch.setattr(rne, "load_evolution_registry", lambda: patched)
    _, summary = rne.run_check(picks, tmp_path, analyse, multi_paths())
    assert summary["n_shuffle_informative"] == 0
    assert set(summary["single_pair_types"]) == {"AAA", "BBB"}


def test_headline_shuffle_p_is_over_shuffle_informative_pairs(tmp_path: Path) -> None:
    picks, analyse = mixed_types(tmp_path, {"AAA": ["1q_gain", "20q_gain"], "BBB": ["8q_gain"]})
    _, summary = rne.run_check(picks, tmp_path, analyse, multi_paths())
    results = [rne.assess_pair(p, tmp_path, analyse, multi_paths()) for p in picks]
    aaa = [r for r in results if r.cancer_type == "AAA"]
    expected = rne.shuffle_hit_rates(aaa)
    sh = summary["cross_patient_shuffle"]
    assert sh["null_mean"] == pytest.approx(float(expected.mean()))
    assert sh["p_value"] == rne._p(expected, 0.5)
    assert summary["p_value"] == sh["p_value"]


def test_path_cohort_pairs_stay_in_the_headline_and_rate_without_them_is_reported(
    tmp_path: Path,
) -> None:
    picks, analyse = mixed_types(tmp_path, {"AAA": ["1q_gain", "20q_gain"]})
    _, summary = rne.run_check(picks, tmp_path, analyse, multi_paths(), reference={picks[0].case})
    assert summary["n_shuffle_informative"] == 2 and summary["hit_rate"] == 0.5
    ov = summary["reference_overlap"]
    assert ov["n_in_reference"] == 1 and ov["hit_rate_excluding_reference"] == 0.0


def test_check_3_takes_the_3a_verdict_as_input(tmp_path: Path) -> None:
    picks, analyse = mixed_types(tmp_path, {"AAA": ["1q_gain", "20q_gain"]})
    _, none = rne.run_check(picks, tmp_path, analyse, multi_paths())
    assert none["source_concordance"] == {"outcome": None, "interpretable": None}
    _, failed = rne.run_check(
        picks, tmp_path, analyse, multi_paths(), source_concordance_outcome="fail"
    )
    assert failed["source_concordance"] == {"outcome": "fail", "interpretable": False}
    _, ok = rne.run_check(
        picks, tmp_path, analyse, multi_paths(), source_concordance_outcome="pass"
    )
    assert ok["source_concordance"] == {"outcome": "pass", "interpretable": True}


def test_main_reads_3a_summary_and_defaults_to_all_clear_labels(tmp_path: Path) -> None:
    raw = tmp_path / "raw"
    p = pick("TCGA-M1")
    (raw / p.case).mkdir(parents=True)
    (raw / p.case / f"{p.primary.sample}.seg.txt").write_text(gdc_segments("a", False))
    (raw / p.case / f"{p.other.sample}.seg.txt").write_text(gdc_segments("b", False))
    pairs = tmp_path / "pairs.json"
    pairs.write_text(picks_json([p]))
    out = tmp_path / "out"
    sc_path = tmp_path / "source_concordance_summary.json"
    sc_path.write_text(json.dumps({"n_compared": 0}))
    base = ["--pairs", str(pairs), "--raw", str(raw), "--out-dir", str(out)]
    assert rne.main([*base, "--source-concordance", str(sc_path)]) == 0
    summary = json.loads((out / "relapse_next_events_summary.json").read_text())
    assert summary["include_unvalidated"] is True
    assert summary["source_concordance"]["outcome"] == "not_enough_data"
    assert summary["source_concordance"]["interpretable"] is False
    assert rne.main([*base, "--validated-only"]) == 0
    strict = json.loads((out / "relapse_next_events_summary.json").read_text())
    assert strict["include_unvalidated"] is False


def test_zero_usable_pairs_reads_as_not_enough_pairs(tmp_path: Path) -> None:
    from scripts.validation import evolution_verdicts as ev_v

    _, summary = rne.run_check([], tmp_path, fake_analyse({}), paths())
    assert summary["n_usable"] == 0 and summary["n_shuffle_informative"] == 0
    assert summary["enough_pairs"] is False
    assert summary["evaluable"] is not False  # nothing to evaluate is not "no counted event"
    assert "NOT ENOUGH PAIRS" in summary["note"]
    reg = load_evolution_registry()
    verdict = ev_v.decide_all({"3": summary, "3a": None}, reg)
    stats = verdict["groups"]["3"]["statistics"]
    stat = next(s for s in stats if s["id"] == "next_events_vs_relapse_shuffle")
    assert stat["judged_outcome"] == "not_enough_data"
    # with 3a passing, check 3 itself reads not_enough_data (not not_evaluable)
    good_3a = {
        "n_compared": 480,
        "gates": {
            "wgd": {"agreement": 0.95, "kappa": 0.9, "n": 480},
            "events": {
                "agreement": 0.92,
                "kappa": 0.8,
                "n_doubled_both": 220,
                "one_sided": {"max_share": 0.05},
            },
        },
    }
    again = ev_v.decide_all({"3": summary, "3a": good_3a}, reg)
    assert again["groups"]["3"]["outcome"] == "not_enough_data"


def test_few_pairs_with_no_counted_event_is_not_enough_pairs_not_not_evaluable(
    tmp_path: Path,
) -> None:
    from scripts.validation import evolution_verdicts as ev_v

    picks, _ = three_pairs(tmp_path)
    prim = reading(have=[ev("17p_loss", "before", False)], next_ids=TOP5)
    readings = {}
    for p in picks:
        readings[f"{p.primary.sample}.seg.txt"] = prim
        readings[f"{p.other.sample}.seg.txt"] = reading(have=[ev("1q_gain", "ambiguous", False)])
    _, summary = rne.run_check(picks, tmp_path, fake_analyse(readings), paths())
    assert summary["evaluable"] is False  # 3 pairs, none with a counted event
    s = ev_v.judge_statistic(
        next(c for c in load_evolution_registry().checks if c.id == rne.CHECK_ID),
        summary,
        load_evolution_registry(),
    )
    assert s.outcome == "not_enough_data"  # fewer pairs than the floor comes first


def test_evaluable_counts_only_shuffle_informative_pairs(tmp_path: Path) -> None:
    # a lone-type pair with a counted event leaves the headline with none
    picks, analyse = mixed_types(tmp_path, {"AAA": ["1q_gain"], "BBB": []})
    _, summary = rne.run_check(picks, tmp_path, analyse, multi_paths())
    assert summary["n_shuffle_informative"] == 0
    assert summary["n_counted_recurrence_events"] > 0  # a count exists, but not in the headline
    assert summary["evaluable"] is None
    assert "NOT ENOUGH PAIRS" in summary["note"]


def test_missing_registry_floor_is_not_enough_pairs(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    picks, analyse = mixed_types(tmp_path, {"AAA": ["1q_gain", "20q_gain", "8q_gain"]})
    reg = load_evolution_registry()
    checks = [
        c.model_copy(update={"min_n": None}) if c.id == rne.CHECK_ID else c for c in reg.checks
    ]
    patched = reg.model_copy(update={"checks": checks})
    monkeypatch.setattr(rne, "load_evolution_registry", lambda: patched)
    _, summary = rne.run_check(picks, tmp_path, analyse, multi_paths())
    assert summary["min_pairs_required"] is None
    assert summary["enough_pairs"] is False
