"""Tests for the GDC vs hg19 source-concordance check (synthetic data, no real data, no network)."""

import hashlib
import json
import math
from pathlib import Path
from typing import Any

import httpx
import pandas as pd
import pytest

from onca.annotation import arms
from onca.evolution.paths import load_evolution_paths
from onca.evolution.reading import EvolutionReading
from onca.evolution.registry import load_evolution_registry
from onca.genome import GenomeBuild
from onca.reference.gdc_pairs import GDC_FILES
from scripts.validation import relapse_next_events as rne
from scripts.validation import source_concordance as sc
from tests.evolution_helpers import ev, gdc_segments, hit, paths, reading

# ---------------------------------------------------------------- sample selection


def cohort_row(patient: str, ctype: str, qc: str = "Pass", vial: str = "01A") -> dict[str, str]:
    return {
        "name": patient,
        "cancer_type": ctype,
        "barcodeTumour": f"{patient}-{vial}-11D-0001-01",
        "QC": qc,
    }


def listing(cases: dict[str, str]) -> list[dict[str, Any]]:
    """One primary file per case (project from the dict)."""
    return [hit(c, f"TCGA-{t}", f"{c}-01A", "Primary Tumor", f"fp-{c}") for c, t in cases.items()]


def test_selection_is_deterministic_capped_and_prefers_relapse_primaries() -> None:
    cases = {f"TCGA-AA-{i:04d}": "AAA" for i in range(20)}
    cases |= {f"TCGA-BB-{i:04d}": "BBB" for i in range(20)}
    cases |= {f"TCGA-CC-{i:04d}": "CCC" for i in range(3)}
    hits = listing(cases)
    # a relapse pair: its primary must be selected even though AAA is capped
    hits.append(hit("TCGA-AA-0019", "TCGA-AAA", "TCGA-AA-0019-02A", "Recurrent Tumor", "fr"))
    cohort = pd.DataFrame([cohort_row(c, t) for c, t in cases.items()])
    a = sc.select_samples(hits, cohort, n_total=18, per_type_cap=8, seed=7)
    b = sc.select_samples(
        list(reversed(hits)), cohort.iloc[::-1], n_total=18, per_type_cap=8, seed=7
    )
    assert a == b
    assert len(a) == 18
    by_type = pd.Series([s.cancer_type for s in a]).value_counts().to_dict()
    assert max(by_type.values()) <= 8 and by_type["CCC"] == 3  # CCC has only 3 candidates
    relapse = [s for s in a if s.relapse_primary]
    assert [s.case for s in relapse] == ["TCGA-AA-0019"]
    c = sc.select_samples(hits, cohort, n_total=18, per_type_cap=8, seed=8)
    assert [s.case for s in c] != [s.case for s in a]  # the seed matters


def test_selection_only_takes_qc_pass_primary_tumours_found_in_the_cohort() -> None:
    hits = listing({"TCGA-AA-0001": "AAA", "TCGA-AA-0002": "AAA", "TCGA-AA-0003": "AAA"})
    hits.append(hit("TCGA-AA-0004", "TCGA-AAA", "TCGA-AA-0004-06A", "Metastatic", "fm"))
    cohort = pd.DataFrame(
        [
            cohort_row("TCGA-AA-0001", "AAA"),
            cohort_row("TCGA-AA-0002", "AAA", qc="Fail"),
            cohort_row("TCGA-AA-0004", "AAA"),  # in the cohort, but GDC has no primary file
            # TCGA-AA-0003 is not in the cohort at all
        ]
    )
    out = sc.select_samples(hits, cohort, n_total=10, per_type_cap=10, seed=1)
    assert [s.case for s in out] == ["TCGA-AA-0001"]
    assert out[0].sample == "TCGA-AA-0001-01A" and out[0].file_id == "fp-TCGA-AA-0001"
    assert out[0].relapse_primary is False


def test_relapse_primary_missing_from_the_cohort_is_not_selected() -> None:
    hits = listing({"TCGA-AA-0001": "AAA", "TCGA-AA-0002": "AAA"})
    hits.append(hit("TCGA-AA-0002", "TCGA-AAA", "TCGA-AA-0002-02A", "Recurrent Tumor", "fr"))
    cohort = pd.DataFrame([cohort_row("TCGA-AA-0001", "AAA")])  # the relapse primary is absent
    out = sc.select_samples(hits, cohort, n_total=10, per_type_cap=10, seed=1)
    assert [(s.case, s.relapse_primary) for s in out] == [("TCGA-AA-0001", False)]


def test_a_sample_with_several_files_uses_the_lowest_file_id() -> None:
    hits = [
        hit("TCGA-AA-0001", "TCGA-AAA", "TCGA-AA-0001-01A", "Primary Tumor", "f-b"),
        hit("TCGA-AA-0001", "TCGA-AAA", "TCGA-AA-0001-01A", "Primary Tumor", "f-a"),
    ]
    cohort = pd.DataFrame([cohort_row("TCGA-AA-0001", "AAA")])
    for order in (hits, hits[::-1]):
        out = sc.select_samples(order, cohort, n_total=10, per_type_cap=10, seed=1)
        assert [s.file_id for s in out] == ["f-a"]


def test_aliquot_barcode_is_recorded_and_mismatch_is_flagged() -> None:
    h = hit("TCGA-AA-0001", "TCGA-AAA", "TCGA-AA-0001-01A", "Primary Tumor", "f1")
    h["associated_entities"] = [
        {"entity_submitter_id": "TCGA-AA-0001-10A-01D-0001-01"},  # the normal
        {"entity_submitter_id": "TCGA-AA-0001-01A-11D-0001-01"},
    ]
    cohort = pd.DataFrame([cohort_row("TCGA-AA-0001", "AAA")])
    (s,) = sc.select_samples([h], cohort, n_total=5, per_type_cap=5, seed=1)
    assert s.aliquot == "TCGA-AA-0001-01A-11D-0001-01"
    assert s.cohort_barcode == "TCGA-AA-0001-01A-11D-0001-01"
    assert sc.TumourResult(s).aliquot_match is True
    other = sc.Sample(**{**s.__dict__, "aliquot": "TCGA-AA-0001-01A-12D-0001-01"})
    assert sc.TumourResult(other).aliquot_match is False
    assert sc.TumourResult(sc.Sample(**{**s.__dict__, "aliquot": ""})).aliquot_match is None


def test_samples_json_round_trip_and_annotate_keeps_the_same_tumours(tmp_path: Path) -> None:
    h = hit("TCGA-AA-0001", "TCGA-AAA", "TCGA-AA-0001-01A", "Primary Tumor", "f1")
    cohort = pd.DataFrame([cohort_row("TCGA-AA-0001", "AAA")])
    picked = sc.select_samples([h], cohort, n_total=5, per_type_cap=5, seed=1)
    f = tmp_path / "s.json"
    f.write_text(sc.samples_json(picked, 5, 5, 1, "2026-11-21"))
    assert sc.load_samples(f) == picked
    assert sc.load_meta(f)["listing_date"] == "2026-11-21" and sc.load_meta(f)["seed"] == 1
    h["associated_entities"] = [{"entity_submitter_id": "TCGA-AA-0001-01A-11D-0001-01"}]
    (annotated,) = sc.annotate_samples(picked, [h], cohort)
    assert annotated.aliquot and annotated.file_id == picked[0].file_id
    drifted = hit("TCGA-AA-0001", "TCGA-AAA", "TCGA-AA-0001-01A", "Primary Tumor", "f-other")
    with pytest.raises(ValueError, match="no longer matches"):
        sc.annotate_samples(picked, [drifted], cohort)


def test_extension_keeps_every_tumour_and_matches_a_fresh_selection() -> None:
    cases = {f"TCGA-AA-{i:04d}": "AAA" for i in range(10)}
    cases |= {f"TCGA-BB-{i:04d}": "BBB" for i in range(10)}
    cases |= {f"TCGA-CC-{i:04d}": "CCC" for i in range(2)}
    hits = listing(cases)
    hits.append(hit("TCGA-AA-0003", "TCGA-AAA", "TCGA-AA-0003-02A", "Recurrent Tumor", "fr"))
    cohort = pd.DataFrame([cohort_row(c, t) for c, t in cases.items()])
    first = sc.select_samples(hits, cohort, n_total=9, per_type_cap=8, seed=5)
    extended = sc.extend_samples(first, hits, cohort, n_total=15, per_type_cap=8, seed=5)
    fresh = sc.select_samples(hits, cohort, n_total=15, per_type_cap=8, seed=5)
    assert len(extended) == 15
    assert {s.sample for s in extended} == {s.sample for s in fresh}  # the same seeded rule
    by_sample = {s.sample: s for s in extended}
    assert all(by_sample[s.sample] == s for s in first)  # none removed, none changed
    assert sc.extend_samples(extended, hits, cohort, 15, 8, 5) == extended  # idempotent


def test_extension_refuses_when_the_listing_no_longer_matches() -> None:
    cases = {f"TCGA-AA-{i:04d}": "AAA" for i in range(6)}
    hits = listing(cases)
    cohort = pd.DataFrame([cohort_row(c, t) for c, t in cases.items()])
    first = sc.select_samples(hits, cohort, n_total=3, per_type_cap=8, seed=5)
    drifted = [hit(c, "TCGA-AAA", f"{c}-01A", "Primary Tumor", f"new-{c}") for c in cases]
    with pytest.raises(ValueError, match="no longer matches"):
        sc.extend_samples(first, drifted, cohort, 5, 8, 5)


def test_extend_flag_extends_the_list_and_records_the_listing_date(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    cases = {f"TCGA-AA-{i:04d}": "AAA" for i in range(8)}
    hits = listing(cases)
    seen = client_patch(monkeypatch, hits)
    summary_tsv = cohort_file(tmp_path, [cohort_row(c, t) for c, t in cases.items()])
    cohort = pd.read_csv(summary_tsv, sep="	")
    first = sc.select_samples(hits, cohort, 3, 8, 5)
    samples_f = tmp_path / "samples.json"
    samples_f.write_text(sc.samples_json(first, 3, 8, 5, "2026-11-21"))
    rc = sc.main(
        ["--extend", "--n-total", "6", "--samples", str(samples_f),
         "--reference-summary", str(summary_tsv)]
    )  # fmt: skip
    assert rc == 0 and len(seen) == 1  # one read-only listing, no segment download
    out = sc.load_samples(samples_f)
    assert len(out) == 6 and {s.sample for s in first} <= {s.sample for s in out}
    meta = sc.load_meta(samples_f)
    assert meta["n_total"] == 6 and meta["seed"] == 5 and meta["per_type_cap"] == 8
    assert meta["original_listing_date"] == "2026-11-21"
    assert meta["extensions"][-1]["n_before"] == 3 and meta["extensions"][-1]["n_after"] == 6
    assert len(meta["extensions"][-1]["added"]) == 3
    assert meta["extensions"][-1]["listing_date"] == meta["listing_date"]


def test_committed_sample_list_is_the_default_and_is_well_formed() -> None:
    assert sc.COMMITTED_SAMPLES.exists()
    samples = sc.load_samples(sc.COMMITTED_SAMPLES)
    n = load_evolution_registry().source_concordance_sample_size
    assert len(samples) == n == 500 and len({s.sample for s in samples}) == n
    assert all(s.file_id and len(s.md5) == 32 for s in samples)


# ---------------------------------------------------------------- the comparison


def hrow(
    case: str, wgd: Any, ploidy: float, qc: str = "passes", seg: float | None = None, **events: str
) -> dict[str, Any]:
    row: dict[str, Any] = {
        "case": case,
        "cancer_type": "AAA",
        "wgd": wgd,
        "qc_verdict": qc,
        "ploidy": ploidy,
        "segment_weighted_ploidy": ploidy if seg is None else seg,
    }
    row.update({f"ev:{k}": v for k, v in events.items()})
    return row


def fake_hg19(rows: list[dict[str, Any]]) -> sc.Hg19Reader:
    by_case = {r["case"]: pd.Series(r) for r in rows}
    return lambda s: by_case.get(s.case, "hg19_row_missing")


def sample(case: str, relapse: bool = False) -> sc.Sample:
    return sc.Sample(case, case, "AAA", f"{case}-01A", f"f-{case}", "0" * 32, relapse)


def touch(raw: Path, s: sc.Sample) -> None:
    (raw / s.patient).mkdir(parents=True, exist_ok=True)
    (raw / s.patient / f"{s.sample}.seg.txt").write_text("x")


def fake(readings: dict[str, EvolutionReading], ploidies: dict[str, float]) -> sc.Analyse:
    return lambda path, ctype: sc.Analysed(readings[path.name], ploidies[path.name])


def four_tumours(tmp_path: Path) -> tuple[list[sc.Sample], sc.Hg19Reader, sc.Analyse]:
    cases = ["T1", "T2", "T3", "T4"]
    samples = [sample(c, relapse=(c == "T1")) for c in cases]
    for s in samples:
        touch(tmp_path, s)
    h = fake_hg19(
        [
            # T1 doubled both sides; 1q after/after agree, 8q before/after disagree, 9q_loh
            # after/after, 5p_gain ambiguous on the GDC side only, 20q_gain on the GDC side only
            hrow(
                "T1",
                True,
                3.8,
                seg=3.7,
                **{
                    "1q_gain": "after",
                    "8q_gain": "before",
                    "9q_loh": "after",
                    "5p_gain": "after",
                    "3p_loss": "before",
                },
            ),
            hrow("T2", True, 3.0, **{"1q_gain": "after"}),  # GDC says no doubling
            hrow("T3", False, 2.0),  # agree: no doubling
            hrow("T4", True, 6.0, qc="fails", **{"1q_gain": "before"}),  # build-excluded
        ]
    )
    g = {
        "T1": reading(
            have=[
                ev("1q_gain", "after"),
                ev("8q_gain", "after"),
                ev("9q_loh", "after"),
                ev("5p_gain", "ambiguous", False),
                ev("20q_gain", "after"),  # GDC only
            ]
        ),
        "T2": reading("no_doubling"),
        "T3": reading("no_doubling"),
        "T4": reading(have=[ev("1q_gain", "before")], qc_unreliable=True),
    }
    readings = {f"{c}-01A.seg.txt": r for c, r in g.items()}
    ploidies = {
        "T1-01A.seg.txt": 3.6,
        "T2-01A.seg.txt": 2.2,
        "T3-01A.seg.txt": 2.0,
        "T4-01A.seg.txt": 6.4,
    }
    return samples, h, fake(readings, ploidies)


def test_known_concordance_numbers(tmp_path: Path) -> None:
    samples, h, analyse = four_tumours(tmp_path)
    tumours, events, summary = sc.run_check(samples, tmp_path, h, analyse, paths())
    assert summary["n_selected"] == 4 and summary["n_compared"] == 4
    assert summary["by_cancer_type"] == {"AAA": 4}
    assert summary["per_type_table"]["AAA"]["n_doubled_both"] == 2
    assert "descriptive" in summary["per_type_note"]
    wgd = summary["wgd"]
    assert wgd["n"] == 4 and wgd["agree"] == 3 and wgd["agreement"] == 0.75
    assert wgd["counts"] == {"both_doubled": 2, "gdc_only": 0, "hg19_only": 1, "neither": 1}
    assert wgd["kappa"] == pytest.approx(0.5)
    assert wgd["n_undefined_gdc"] == 0 and wgd["n_undefined_hg19"] == 0
    lo, hi = wgd["agreement_ci95"]
    assert 0.0 <= lo <= 0.75 <= hi <= 1.0
    # ploidy differences (gdc - hg19): -0.2, -0.8, 0.0, 0.4
    pl = summary["ploidy"]
    assert pl["n"] == 4 and pl["median_difference"] == pytest.approx(-0.1)
    assert pl["median_abs_difference"] == pytest.approx(0.3)
    # estimator effect (hg19 segment-weighted - ASCAT): -0.1, 0, 0, 0; source effect (GDC
    # segment-weighted - hg19 segment-weighted): -0.1, -0.8, 0, 0.4; they add up to the total
    assert pl["estimator_effect"]["median_difference"] == pytest.approx(0.0)
    assert pl["source_effect"]["median_difference"] == pytest.approx(-0.05)
    hp = summary["high_ploidy"]  # limit 5.5 in the registry: only T4 is high on both sides
    assert hp["agreement"] == 1.0 and hp["counts"]["both_high"] == 1
    assert summary["qc_fails"]["agreement"] == 1.0
    st = summary["placement_status"]  # T2 is placed on the hg19 side, no_doubling on GDC's
    assert st["n"] == 4 and st["agree"] == 3
    assert st["counts"]["placed|no_doubling"] == 1
    # events: only tumours doubled on both sides (T1, T4)
    gain = summary["events"]["gain"]
    assert gain["n_tumours"] == 2
    assert gain["n_both_present"] == 4  # T1: 1q, 8q, 5p; T4: 1q
    assert gain["gdc_only"] == 1 and gain["hg19_only"] == 0  # 20q_gain
    assert gain["n_both_labelled"] == 3 and gain["agree"] == 2  # 5p is ambiguous on GDC's side
    assert gain["agreement"] == pytest.approx(2 / 3)
    assert gain["share_ambiguous_gdc"] == pytest.approx(1 / 4)
    assert gain["share_ambiguous_hg19"] == 0.0
    # union with "absent": 1q (T1) yes, 8q no, 5p no, 20q no (absent vs after), 1q (T4) yes
    n_arms = len(arms(GenomeBuild.GRCH37))  # every autosomal arm, for each doubled-both tumour
    union = gain["union_with_absent"]
    assert union["n"] == 2 * n_arms and union["n_tumours_with_pairs"] == 2
    assert union["agreement"] == pytest.approx((2 * n_arms - 3) / (2 * n_arms))  # 3 disagree
    assert "presence_agreement" not in gain  # no kappa on presence: it is biased
    assert "absent" in gain["union_note"]
    assert gain["presence_jaccard"] == pytest.approx(4 / 5)
    assert gain["gdc_only_rate"] == pytest.approx(1 / 5)
    assert gain["hg19_only_rate"] == 0.0
    # without the tumours the paths build would have left out (T4: high ploidy, QC fails)
    kept = gain["excluding_hg19_build_excluded"]
    assert kept["n_tumours"] == 1 and kept["n_both_labelled"] == 2 and kept["agree"] == 1
    loh = summary["events"]["loh"]
    assert loh["n_both_labelled"] == 1 and loh["agree"] == 1
    assert len(events) == 5 + loh["n_both_present"]  # event rows: 5 gain events + 9q_loh
    assert set(tumours["case"]) == {"T1", "T2", "T3", "T4"}
    assert list(tumours["hg19_build_excluded"]) == [False, False, False, True]


def test_gates_block_holds_the_judged_statistics_and_their_n(tmp_path: Path) -> None:
    samples, h, analyse = four_tumours(tmp_path)
    _, _, summary = sc.run_check(samples, tmp_path, h, analyse, paths())
    gates = summary["gates"]
    assert "pass_marks" not in summary  # marks live in the registry, not in this script
    wgd = gates["wgd"]
    assert wgd["n"] == 4 and wgd["agreement"] == 0.75 and wgd["kappa"] == pytest.approx(0.5)
    assert wgd["n_compared"] == 4
    ev_ = gates["events"]
    n_arms = len(arms(GenomeBuild.GRCH37))
    assert ev_["n_doubled_both"] == 2  # T1 and T4: the n of the event gates
    assert ev_["n_cells"] == 2 * 2 * n_arms  # tumours x kinds (gain, loh) x autosomal arms
    assert ev_["categories"] == ["absent", "before", "after", "ambiguous"]
    # disagreements: 8q before/after, 5p after vs ambiguous, 20q absent vs after
    assert ev_["agreement"] == pytest.approx(1 - 3 / ev_["n_cells"])
    assert ev_["n_ambiguous_vs_clear"] == 1
    assert ev_["kappa"] is not None and 0 < ev_["kappa"] < 1
    one = ev_["one_sided"]
    # events present on either side: gains 1q, 8q, 5p, 20q (T1), 1q (T4) and 9q_loh (T1)
    assert one["n_present_either"] == 6
    assert one["n_gdc_only"] == 1 and one["n_hg19_only"] == 0
    assert one["share_gdc_only"] == pytest.approx(1 / 6) and one["share_hg19_only"] == 0.0
    assert one["max_share"] == pytest.approx(1 / 6)
    json.dumps(gates, allow_nan=False)


def test_ambiguous_against_clear_is_a_disagreement_but_ambiguous_pairs_agree(
    tmp_path: Path,
) -> None:
    samples = [sample("T1")]
    touch(tmp_path, samples[0])
    h = fake_hg19(
        [
            hrow(
                "T1",
                True,
                4.0,
                **{"1q_gain": "ambiguous", "8q_gain": "ambiguous", "5p_gain": "after"},
            )
        ]
    )
    analyse = fake(
        {
            "T1-01A.seg.txt": reading(
                have=[
                    ev("1q_gain", "ambiguous", False),
                    ev("8q_gain", "after"),
                    ev("5p_gain", "after"),
                ]
            )
        },
        {"T1-01A.seg.txt": 4.0},
    )
    _, _, summary = sc.run_check(samples, tmp_path, h, analyse, paths())
    e = summary["gates"]["events"]
    n_cells = e["n_cells"]
    assert e["agree"] == n_cells - 1  # 1q ambiguous/ambiguous agree; 8q ambiguous vs after not
    assert e["n_ambiguous_vs_clear"] == 1
    assert e["one_sided"]["n_present_either"] == 3 and e["one_sided"]["max_share"] == 0.0


def test_event_n_is_tumours_doubled_on_both_sides_not_compared_tumours(tmp_path: Path) -> None:
    samples, h, analyse = four_tumours(tmp_path)
    _, _, summary = sc.run_check(samples, tmp_path, h, analyse, paths())
    assert summary["n_compared"] == 4
    assert summary["gates"]["events"]["n_doubled_both"] == 2 != summary["gates"]["wgd"]["n"]


def test_hg19_only_events_are_counted(tmp_path: Path) -> None:
    s = sample("T1")
    touch(tmp_path, s)
    h = fake_hg19([hrow("T1", True, 4.0, **{"1q_gain": "after", "8q_gain": "before"})])
    analyse = fake(
        {"T1-01A.seg.txt": reading(have=[ev("1q_gain", "after")])}, {"T1-01A.seg.txt": 4.0}
    )
    _, events, summary = sc.run_check([s], tmp_path, h, analyse, paths())
    gain = summary["events"]["gain"]
    assert gain["hg19_only"] == 1 and gain["gdc_only"] == 0
    assert gain["hg19_only_rate"] == pytest.approx(0.5) and gain["gdc_only_rate"] == 0.0
    row = events[events["event_id"] == "8q_gain"].iloc[0]
    assert pd.isna(row["gdc_label"]) and row["hg19_label"] == "before"


def test_losses_are_not_compared_and_event_kinds_match_the_build(tmp_path: Path) -> None:
    samples, h, analyse = four_tumours(tmp_path)
    _, events, summary = sc.run_check(samples, tmp_path, h, analyse, paths())
    assert set(events["kind"]) == {"gain", "loh"}
    assert "loss" not in summary["events"]
    # the hg19 side infers each event's kind from its id (the build's rule); it must agree
    # with the kind Onca assigns to real arm events
    f = tmp_path / "t.seg.txt"
    f.write_text(gdc_segments("al1", True))
    real = rne.analyse_file(f, "AAA").reading.events
    assert {e.kind for e in real} >= {"loh", "loss"}  # 17p (2,0)
    assert sc.event_kind("1q_gain") == "gain" and sc.event_kind("ERBB2_amp") == "amplification"
    for e in real:
        assert sc.event_kind(e.event_id) == e.kind


def test_nan_wgd_on_the_hg19_side_is_not_run_and_json_stays_clean(tmp_path: Path) -> None:
    s = sample("T1")
    touch(tmp_path, s)
    row = hrow("T1", None, 2.0)
    row["wgd"] = float("nan")  # what a saved labels table gives for an uncalled doubling
    assert sc.hg19_side(pd.Series(row), paths()).status == "not_run"
    assert sc.hg19_side(pd.Series(row), paths()).wgd is None
    analyse = fake({"T1-01A.seg.txt": reading("no_doubling")}, {"T1-01A.seg.txt": 2.0})
    _, _, summary = sc.run_check([s], tmp_path, fake_hg19([row]), analyse, paths())
    assert summary["wgd"]["n"] == 0 and summary["wgd"]["n_undefined_hg19"] == 1
    assert summary["wgd"]["n_undefined_gdc"] == 0
    assert summary["wgd"]["agreement"] is None and summary["wgd"]["kappa"] is None
    json.dumps(summary, allow_nan=False)


def test_kappa_is_null_when_undefined_and_json_has_no_nan(tmp_path: Path) -> None:
    samples = [sample("T1")]
    touch(tmp_path, samples[0])
    h = fake_hg19([hrow("T1", True, 4.0, **{"1q_gain": "after"})])
    analyse = fake(
        {"T1-01A.seg.txt": reading(have=[ev("1q_gain", "after")])}, {"T1-01A.seg.txt": 4.0}
    )
    _, _, summary = sc.run_check(samples, tmp_path, h, analyse, paths())
    assert summary["wgd"]["agreement"] == 1.0 and summary["wgd"]["kappa"] is None
    assert summary["wgd"]["agreement_ci95"] is None  # one tumour: no interval
    assert summary["events"]["gain"]["kappa"] is None
    assert summary["events"]["loh"]["agreement"] is None  # no loh events at all
    text = json.dumps(summary, allow_nan=False)
    assert "NaN" not in text
    assert not any(isinstance(v, float) and math.isnan(v) for v in summary["wgd"].values())


def test_bootstrap_is_seeded_and_tumour_level() -> None:
    units = [[("a", "a")]] * 30 + [[("a", "b")]] * 10
    one = sc._agreement(units)
    assert one == sc._agreement(units)
    lo, hi = one["agreement_ci95"]
    assert lo < 0.75 < hi
    # a tumour with several events is resampled as a whole: with one tumour all-agreeing and one
    # all-disagreeing, the only possible agreements are 0, 0.5 and 1
    two = sc._agreement([[("a", "a")] * 4, [("a", "b")] * 4], n_boot=200)
    assert two["agreement"] == 0.5 and two["n_tumours_with_pairs"] == 2


def test_exclusions_are_counted_with_reasons(tmp_path: Path) -> None:
    samples = [sample(c) for c in ["ok", "nofile", "broken", "nolabels", "dup", "unread"]]
    for s in samples:
        if s.case != "nofile":
            touch(tmp_path, s)
    rows = {c: pd.Series(hrow(c, False, 2.0)) for c in ["ok", "nofile", "broken"]}
    reasons = {"dup": "hg19_row_duplicate", "unread": "hg19_unreadable"}

    def hg19(s: sc.Sample) -> Any:
        return reasons.get(s.case) or rows.get(s.case, "hg19_row_missing")

    def analyse(path: Path, ctype: str) -> sc.Analysed:
        if path.name.startswith("broken"):
            raise ValueError("Error tokenizing data")
        return sc.Analysed(reading("no_doubling"), 2.0)

    tumours, _, summary = sc.run_check(samples, tmp_path, hg19, analyse, paths())
    assert summary["n_selected"] == 6 and summary["n_compared"] == 1
    assert summary["excluded"] == {
        "hg19_row_duplicate": 1,
        "hg19_row_missing": 1,
        "hg19_unreadable": 1,
        "segment_file_missing": 1,
        "segment_file_unreadable": 1,
    }
    assert tumours["included"].sum() == 1


# ------------------------------------------------------------- the live hg19 reader

HG19_HEADER = "sample\tchr\tstartpos\tendpos\tnMajor\tnMinor"


def hg19_raw(tmp_path: Path, names: list[str], dup: str | None = None) -> pd.DataFrame:
    from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length

    raw = tmp_path / "hg19"
    (raw / "segments").mkdir(parents=True)
    rows = []
    for n in names:
        rows.append({"name": n, "cancer_type": "AAA", "purity": 0.8, "ploidy": 4.0, "QC": "Pass"})
        if n != "noseg":
            body = [
                f"{n}\t{c}\t1\t{chromosome_length(GenomeBuild.GRCH37, c)}\t2\t2" for c in AUTOSOMES
            ]
            (raw / "segments" / f"{n}.segments.txt").write_text(
                HG19_HEADER + "\n" + "\n".join(body) + "\n"
            )
    if dup:
        rows.append({"name": dup, "cancer_type": "AAA", "purity": 0.8, "ploidy": 4.0, "QC": "Pass"})
    return pd.DataFrame(rows)


def test_live_hg19_reader_reads_with_the_build_row_function(tmp_path: Path) -> None:
    cohort = hg19_raw(tmp_path, ["good", "noseg", "twice"], dup="twice")
    read = sc.live_hg19_reader(tmp_path / "hg19", cohort)
    row = read(sample("good"))
    assert isinstance(row, pd.Series)
    assert row["wgd"] == True  # noqa: E712  (ploidy 4 supplied, all 2:2)
    assert row["ploidy"] == pytest.approx(4.0)  # the supplied ASCAT ploidy
    assert row["segment_weighted_ploidy"] == pytest.approx(4.0)  # 2 + 2 on every arm
    side = sc.hg19_side(row, load_evolution_paths())
    assert side.wgd is True and side.seg_ploidy == pytest.approx(4.0)
    assert read(sample("noseg")) == "hg19_segments_missing"
    assert read(sample("twice")) == "hg19_row_duplicate"
    assert read(sample("absent")) == "hg19_row_missing"


# ------------------------------------------------------------------------------- the CLI


def write_inputs(tmp_path: Path, doubled: bool = False) -> tuple[Path, Path, Path]:
    s = sample("TCGA-M1")
    raw = tmp_path / "gdc"
    (raw / s.patient).mkdir(parents=True)
    (raw / s.patient / f"{s.sample}.seg.txt").write_text(gdc_segments("a", doubled))
    hg19 = tmp_path / "hg19"
    cohort = hg19_raw(tmp_path, ["TCGA-M1"])
    cohort.to_csv(hg19 / "summary.tsv", sep="\t", index=False)
    samples_f = tmp_path / "samples.json"
    samples_f.write_text(sc.samples_json([s], 5, 5, 1, "2026-11-21"))
    return samples_f, raw, hg19


def test_main_writes_tsvs_json_and_records_input_hashes(tmp_path: Path) -> None:
    samples_f, raw, hg19 = write_inputs(tmp_path)
    out = tmp_path / "out"
    rc = sc.main(
        [
            "--samples",
            str(samples_f),
            "--raw",
            str(raw),
            "--hg19-raw",
            str(hg19),
            "--out-dir",
            str(out),
        ]
    )
    assert rc == 0
    tsv = pd.read_csv(out / "source_concordance_tumours.tsv", sep="\t")
    assert list(tsv.columns) == sc.TUMOUR_COLUMNS
    ev_tsv = pd.read_csv(out / "source_concordance_events.tsv", sep="\t")
    assert list(ev_tsv.columns) == sc.EVENT_COLUMNS
    summary = json.loads((out / "source_concordance_summary.json").read_text())
    assert summary["n_compared"] == 1 and summary["wgd"]["n"] == 1
    inputs = summary["inputs"]
    assert inputs["samples_sha256"] == hashlib.sha256(samples_f.read_bytes()).hexdigest()
    assert inputs["samples_meta"]["listing_date"] == "2026-11-21"
    assert "live" in inputs["hg19_source"] and len(inputs["hg19_summary_sha256"]) == 64


def client_patch(monkeypatch: pytest.MonkeyPatch, hits: list[Any]) -> list[httpx.Request]:
    seen: list[httpx.Request] = []

    def handler(request: httpx.Request) -> httpx.Response:
        seen.append(request)
        return httpx.Response(200, json={"data": {"hits": hits}})

    transport = httpx.MockTransport(handler)
    real = httpx.Client
    monkeypatch.setattr(sc.httpx, "Client", lambda: real(transport=transport))
    return seen


def cohort_file(tmp_path: Path, rows: list[dict[str, str]]) -> Path:
    f = tmp_path / "summary.tsv"
    pd.DataFrame(rows).to_csv(f, sep="\t", index=False)
    return f


def test_count_only_lists_selects_and_writes_when_absent(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    seen = client_patch(monkeypatch, listing({"TCGA-AA-0001": "AAA", "TCGA-AA-0002": "AAA"}))
    summary_tsv = cohort_file(
        tmp_path, [cohort_row("TCGA-AA-0001", "AAA"), cohort_row("TCGA-AA-0002", "AAA")]
    )
    samples_f = tmp_path / "out" / "samples.json"
    rc = sc.main(
        ["--count-only", "--samples", str(samples_f), "--reference-summary", str(summary_tsv)]
    )
    assert rc == 0
    assert len(seen) == 1 and str(seen[0].url).startswith(GDC_FILES)
    assert "open" in str(seen[0].url)  # listing filtered to open access
    assert len(sc.load_samples(samples_f)) == 2
    assert sc.load_meta(samples_f)["listing_date"]  # the listing date is recorded


def test_count_only_never_rewrites_an_existing_list_without_force(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    client_patch(monkeypatch, listing({"TCGA-AA-0001": "AAA", "TCGA-AA-0002": "AAA"}))
    summary_tsv = cohort_file(
        tmp_path, [cohort_row("TCGA-AA-0001", "AAA"), cohort_row("TCGA-AA-0002", "AAA")]
    )
    samples_f = tmp_path / "samples.json"
    samples_f.write_text(sc.samples_json([sample("TCGA-AA-0001")], 1, 1, 1, "2026-01-01"))
    before = samples_f.read_bytes()
    args = ["--count-only", "--samples", str(samples_f), "--reference-summary", str(summary_tsv)]
    assert sc.main(args) == 0
    assert samples_f.read_bytes() == before
    assert sc.main([*args, "--force"]) == 0
    assert samples_f.read_bytes() != before


def test_fetch_reads_the_existing_list_and_does_not_regenerate_it(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    seen = client_patch(monkeypatch, [])
    fetched: list[Any] = []
    monkeypatch.setattr(sc, "fetch_pairs", lambda picks, dest: fetched.append((picks, dest)))
    monkeypatch.setattr(sc, "run_check", lambda *a, **k: (pd.DataFrame(), pd.DataFrame(), {"n": 0}))
    samples_f, raw, hg19 = write_inputs(tmp_path)
    before = samples_f.read_bytes()
    rc = sc.main(
        [
            "--fetch",
            "--samples",
            str(samples_f),
            "--raw",
            str(raw),
            "--hg19-raw",
            str(hg19),
            "--out-dir",
            str(tmp_path / "out"),
        ]
    )
    assert rc == 0
    assert seen == []  # no GDC listing: the list is not regenerated
    assert samples_f.read_bytes() == before
    assert len(fetched) == 1 and len(fetched[0][0]) == 1
    assert fetched[0][0][0].primary == fetched[0][0][0].other  # one file, downloaded once
    missing = tmp_path / "none.json"
    rc = sc.main(["--fetch", "--samples", str(missing), "--raw", str(raw), "--hg19-raw", str(hg19)])
    assert rc == 2 and not missing.exists()


def test_annotate_adds_metadata_to_the_same_tumours(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    h = hit("TCGA-AA-0001", "TCGA-AAA", "TCGA-AA-0001-01A", "Primary Tumor", "fp-TCGA-AA-0001")
    h["associated_entities"] = [{"entity_submitter_id": "TCGA-AA-0001-01A-11D-0001-01"}]
    client_patch(monkeypatch, [h])
    summary_tsv = cohort_file(tmp_path, [cohort_row("TCGA-AA-0001", "AAA")])
    cohort = pd.read_csv(summary_tsv, sep="\t")
    picked = sc.select_samples([h], cohort, 5, 5, 1)
    stripped = [sc.Sample(**{**s.__dict__, "aliquot": "", "cohort_barcode": ""}) for s in picked]
    samples_f = tmp_path / "samples.json"
    samples_f.write_text(sc.samples_json(stripped, 5, 5, 1, None))
    rc = sc.main(
        ["--annotate", "--samples", str(samples_f), "--reference-summary", str(summary_tsv)]
    )
    assert rc == 0
    (out,) = sc.load_samples(samples_f)
    assert out.aliquot == "TCGA-AA-0001-01A-11D-0001-01" and out.case == stripped[0].case
    assert sc.load_meta(samples_f)["listing_date"] is not None


def test_union_includes_absent_absent_over_the_whole_arm_universe(tmp_path: Path) -> None:
    """Two doubled tumours, both sources agree on one gain and report nothing else: every other
    arm is (absent, absent), so agreement is (n_arms*2 - 0)/(n_arms*2) = 1 and a single
    disagreement lowers it by exactly 1 / (2 * n_arms)."""
    samples = [sample("T1"), sample("T2")]
    for s in samples:
        touch(tmp_path, s)
    h = fake_hg19([hrow("T1", True, 4.0, **{"1q_gain": "after"}), hrow("T2", True, 4.0)])
    r1 = reading(have=[ev("1q_gain", "after")])
    r2 = reading(have=[ev("8q_gain", "after")])  # GDC-only event: one disagreement
    analyse = fake(
        {"T1-01A.seg.txt": r1, "T2-01A.seg.txt": r2},
        {"T1-01A.seg.txt": 4.0, "T2-01A.seg.txt": 4.0},
    )
    _, _, summary = sc.run_check(samples, tmp_path, h, analyse, paths())
    n = 2 * len(arms(GenomeBuild.GRCH37))
    union = summary["events"]["gain"]["union_with_absent"]
    assert union["n"] == n and union["agree"] == n - 1
    assert union["agreement"] == pytest.approx(1 - 1 / n)
    assert union["kappa"] is not None  # defined now that absent/absent occurs
    assert summary["events"]["gain"]["presence_jaccard"] == pytest.approx(1 / 2)


def _digest(triples: list[tuple[str, str, str]]) -> str:
    return hashlib.sha256(json.dumps(sorted(triples)).encode()).hexdigest()


def test_committed_sample_list_is_pinned() -> None:
    d = json.loads(sc.COMMITTED_SAMPLES.read_text())
    triples = [(s["case"], s["file_id"], s["md5"]) for s in d["samples"]]
    assert len(triples) == 500 == d["n_total"]
    assert _digest(triples) == "3a4de036c2617b9bc5f636774759470dfaa3d7307e72683eee5d9e1290743316"
    # the owner's extension (2026-11-21): the committed 300 kept exactly, 200 added by the same
    # seeded rule; removing the added ones gives back the original pinned list
    (ext,) = d["extensions"]
    assert (ext["n_before"], ext["n_after"], ext["listing_date"]) == (300, 500, "2026-11-21")
    assert d["original_listing_date"] == "2026-11-21" and len(ext["added"]) == 200
    added = set(ext["added"])
    original = [
        (s["case"], s["file_id"], s["md5"]) for s in d["samples"] if s["sample"] not in added
    ]
    assert len(original) == 300
    assert _digest(original) == "7e57c0c53e62fbe23a7ce6cf75b0d2e242a40e66918ab2d83469908cbfa33004"


def test_drift_report_counts_rows_that_differ_from_the_saved_labels(tmp_path: Path) -> None:
    samples, h, analyse = four_tumours(tmp_path)
    saved = pd.DataFrame(
        [
            hrow("T1", True, 3.8, seg=3.7, **{"1q_gain": "after", "8q_gain": "after",
                 "9q_loh": "after", "5p_gain": "after", "3p_loss": "before"}),  # 8q differs
            hrow("T2", True, 3.0, **{"1q_gain": "after"}),
            hrow("T3", False, 2.0),
            # T4 is missing from the saved table
        ]
    )  # fmt: skip
    _, _, summary = sc.run_check(samples, tmp_path, h, analyse, paths(), saved_labels=saved)
    d = summary["hg19_drift"]
    assert d["available"] and d["n_compared"] == 3 and d["n_missing_from_saved"] == 1
    assert d["n_differ"] == 1 and d["differing_cases"] == {"T1": ["ev:8q_gain"]}
    _, _, none = sc.run_check(samples, tmp_path, h, analyse, paths())
    assert none["hg19_drift"] == {"available": False}


def test_aliquot_mismatches_are_listed_and_headline_recomputed_without_them(
    tmp_path: Path,
) -> None:
    samples, h, analyse = four_tumours(tmp_path)
    # T2 (a WGD disagreement) has a mismatching aliquot; the others match
    fixed = []
    for s in samples:
        bc = f"{s.case}-01A-11D-0001-01"
        al = f"{s.case}-01A-12D-0001-01" if s.case == "T2" else bc
        fixed.append(sc.Sample(**{**s.__dict__, "aliquot": al, "cohort_barcode": bc}))
    _, _, summary = sc.run_check(fixed, tmp_path, h, analyse, paths())
    a = summary["aliquot_check"]
    assert a["n_mismatch"] == 1 and a["mismatch_cases"] == ["T2"]
    head = a["headline_excluding_mismatches"]
    assert head["n_tumours"] == 3
    assert head["wgd"]["n"] == 3 and head["wgd"]["agreement"] == 1.0  # T2 was the disagreement
    assert head["gain_labelled"]["n"] == 3  # T1 and T4 events are unaffected
