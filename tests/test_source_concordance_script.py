"""Tests for the GDC vs hg19 source-concordance check (synthetic data, no real data, no network)."""

import json
import math
from pathlib import Path
from typing import Any

import httpx
import pandas as pd
import pytest

from onca.evolution.reading import EvolutionReading
from onca.reference.gdc_pairs import GDC_FILES
from scripts.validation import source_concordance as sc
from tests.test_gdc_pairs import hit
from tests.test_relapse_next_events_script import ev, gdc_segments, paths, reading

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


def test_samples_json_round_trip(tmp_path: Path) -> None:
    hits = listing({"TCGA-AA-0001": "AAA"})
    cohort = pd.DataFrame([cohort_row("TCGA-AA-0001", "AAA")])
    picked = sc.select_samples(hits, cohort, n_total=5, per_type_cap=5, seed=1)
    f = tmp_path / "s.json"
    f.write_text(sc.samples_json(picked, 5, 5, 1))
    assert sc.load_samples(f) == picked
    assert json.loads(f.read_text())["seed"] == 1


# ---------------------------------------------------------------- the comparison


def labels_df(rows: list[dict[str, Any]]) -> pd.DataFrame:
    return pd.DataFrame(rows)


def hrow(case: str, wgd: Any, ploidy: float, qc: str = "passes", **events: str) -> dict[str, Any]:
    row: dict[str, Any] = {
        "case": case,
        "cancer_type": "AAA",
        "wgd": wgd,
        "qc_verdict": qc,
        "ploidy": ploidy,
    }
    row.update({f"ev:{k}": v for k, v in events.items()})
    return row


def sample(case: str, relapse: bool = False) -> sc.Sample:
    return sc.Sample(case, case, "AAA", f"{case}-01A", f"f-{case}", "0" * 32, relapse)


def touch(raw: Path, s: sc.Sample) -> None:
    (raw / s.patient).mkdir(parents=True, exist_ok=True)
    (raw / s.patient / f"{s.sample}.seg.txt").write_text("x")


def fake(readings: dict[str, EvolutionReading], ploidies: dict[str, float]) -> sc.Analyse:
    return lambda path, ctype: sc.Analysed(readings[path.name], ploidies[path.name])


def four_tumours(tmp_path: Path) -> tuple[list[sc.Sample], pd.DataFrame, sc.Analyse]:
    cases = ["T1", "T2", "T3", "T4"]
    samples = [sample(c, relapse=(c == "T1")) for c in cases]
    for s in samples:
        touch(tmp_path, s)
    h = labels_df(
        [
            # T1 doubled both sides; 1q_gain after/after agree, 8q_gain before/after disagree,
            # 9q_loh after/after, 5p_gain ambiguous on GDC side only
            hrow(
                "T1",
                True,
                3.8,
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
            hrow("T4", True, 6.0, qc="fails", **{"1q_gain": "before"}),  # high ploidy + qc fails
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
    wgd = summary["wgd"]
    assert wgd["n"] == 4 and wgd["agree"] == 3 and wgd["agreement"] == 0.75
    assert wgd["counts"] == {"both_doubled": 2, "gdc_only": 0, "hg19_only": 1, "neither": 1}
    assert wgd["kappa"] == pytest.approx(0.5)
    # ploidy differences (gdc - hg19): -0.2, -0.8, 0.0, 0.4
    pl = summary["ploidy"]
    assert pl["n"] == 4 and pl["median_difference"] == pytest.approx(-0.1)
    assert pl["median_abs_difference"] == pytest.approx(0.3)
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
    loh = summary["events"]["loh"]
    assert loh["n_both_labelled"] == 1 and loh["agree"] == 1
    assert len(events) == gain["n_both_present"] + loh["n_both_present"] + 1  # + the GDC-only gain
    assert set(tumours["case"]) == {"T1", "T2", "T3", "T4"}


def test_losses_are_not_compared(tmp_path: Path) -> None:
    samples, h, analyse = four_tumours(tmp_path)
    _, events, summary = sc.run_check(samples, tmp_path, h, analyse, paths())
    assert set(events["kind"]) == {"gain", "loh"}
    assert "loss" not in summary["events"]


def test_kappa_is_null_when_undefined_and_json_has_no_nan(tmp_path: Path) -> None:
    samples = [sample("T1")]
    touch(tmp_path, samples[0])
    h = labels_df([hrow("T1", True, 4.0, **{"1q_gain": "after"})])
    analyse = fake(
        {"T1-01A.seg.txt": reading(have=[ev("1q_gain", "after")])}, {"T1-01A.seg.txt": 4.0}
    )
    _, _, summary = sc.run_check(samples, tmp_path, h, analyse, paths())
    assert summary["wgd"]["agreement"] == 1.0 and summary["wgd"]["kappa"] is None
    assert summary["events"]["gain"]["kappa"] is None
    assert summary["events"]["loh"]["agreement"] is None  # no loh events at all
    text = json.dumps(summary, allow_nan=False)
    assert "NaN" not in text
    assert not any(isinstance(v, float) and math.isnan(v) for v in summary["wgd"].values())


def test_exclusions_are_counted_with_reasons(tmp_path: Path) -> None:
    samples = [sample(c) for c in ["ok", "nofile", "broken", "nolabels"]]
    for s in samples:
        if s.case != "nofile":
            touch(tmp_path, s)
    h = labels_df([hrow("ok", False, 2.0), hrow("nofile", False, 2.0), hrow("broken", False, 2.0)])
    readings = {"ok-01A.seg.txt": reading("no_doubling")}

    def analyse(path: Path, ctype: str) -> sc.Analysed:
        if path.name.startswith("broken"):
            raise ValueError("Error tokenizing data")
        if path.name.startswith("nolabels"):
            return sc.Analysed(reading("no_doubling"), 2.0)
        return sc.Analysed(readings[path.name], 2.0)

    tumours, _, summary = sc.run_check(samples, tmp_path, h, analyse, paths())
    assert summary["n_selected"] == 4 and summary["n_compared"] == 1
    assert summary["excluded"] == {
        "hg19_row_missing": 1,
        "segment_file_missing": 1,
        "segment_file_unreadable": 1,
    }
    assert tumours["included"].sum() == 1


def test_draft_pass_marks_are_labelled_and_overridable(tmp_path: Path) -> None:
    samples, h, analyse = four_tumours(tmp_path)
    _, _, summary = sc.run_check(samples, tmp_path, h, analyse, paths())
    marks = summary["pass_marks"]
    assert marks["draft"] is True and "TODO(Task 12)" in marks["note"]
    assert marks["wgd_agreement_min"] == sc.DRAFT_WGD_AGREEMENT
    assert marks["verdicts"]["enough_tumours"] is False  # 4 < the draft minimum


def test_main_writes_tsvs_and_json(tmp_path: Path) -> None:
    raw = tmp_path / "raw"
    s = sample("TCGA-M1")
    (raw / s.patient).mkdir(parents=True)
    (raw / s.patient / f"{s.sample}.seg.txt").write_text(gdc_segments("a", False))
    samples_f = tmp_path / "samples.json"
    samples_f.write_text(sc.samples_json([s], 5, 5, 1))
    labels_f = tmp_path / "labels.tsv"
    labels_df([hrow("TCGA-M1", False, 2.0)]).to_csv(labels_f, sep="\t", index=False)
    out = tmp_path / "out"
    rc = sc.main(
        ["--samples", str(samples_f), "--raw", str(raw), "--labels", str(labels_f),
         "--out-dir", str(out)]
    )  # fmt: skip
    assert rc == 0
    tsv = pd.read_csv(out / "source_concordance_tumours.tsv", sep="\t")
    assert list(tsv.columns) == sc.TUMOUR_COLUMNS
    ev_tsv = pd.read_csv(out / "source_concordance_events.tsv", sep="\t")
    assert list(ev_tsv.columns) == sc.EVENT_COLUMNS
    summary = json.loads((out / "source_concordance_summary.json").read_text())
    assert summary["n_compared"] == 1 and summary["wgd"]["agreement"] == 1.0


def test_count_only_lists_selects_and_writes_without_downloading(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    hits = listing({"TCGA-AA-0001": "AAA", "TCGA-AA-0002": "AAA"})
    seen: list[httpx.Request] = []

    def handler(request: httpx.Request) -> httpx.Response:
        seen.append(request)
        return httpx.Response(200, json={"data": {"hits": hits}})

    transport = httpx.MockTransport(handler)
    real = httpx.Client
    monkeypatch.setattr(sc.httpx, "Client", lambda: real(transport=transport))
    summary_tsv = tmp_path / "summary.tsv"
    pd.DataFrame([cohort_row("TCGA-AA-0001", "AAA"), cohort_row("TCGA-AA-0002", "AAA")]).to_csv(
        summary_tsv, sep="\t", index=False
    )
    samples_f = tmp_path / "out" / "samples.json"
    rc = sc.main(
        ["--count-only", "--samples", str(samples_f), "--reference-summary", str(summary_tsv)]
    )
    assert rc == 0
    assert len(seen) == 1 and str(seen[0].url).startswith(GDC_FILES)
    assert "open" in str(seen[0].url)  # listing filtered to open access
    assert len(sc.load_samples(samples_f)) == 2


def test_hg19_status_is_derived_from_the_build_row() -> None:
    p = paths()
    assert sc.hg19_side(pd.Series(hrow("a", True, 4.0)), p).status == "placed"
    other = pd.Series({**hrow("b", True, 4.0), "cancer_type": "ZZZ"})
    assert sc.hg19_side(other, p).status == "labels_only"
    assert sc.hg19_side(pd.Series(hrow("c", False, 2.0)), p).status == "no_doubling"
    assert sc.hg19_side(pd.Series(hrow("d", None, 2.0)), p).status == "not_run"
