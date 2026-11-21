"""Tests for the per-arm LOH vs ABSOLUTE script (synthetic tables only, no real data)."""

import json
from pathlib import Path

import pandas as pd

from onca.annotation import arms
from onca.genome import GenomeBuild
from scripts.validation import arm_loh_vs_absolute as m

B = GenomeBuild.GRCH37


def _arm(name: str):  # type: ignore[no-untyped-def]
    return next(a for a in arms(B) if a.name == name)


def _segs(rows: list[tuple[str, int, int, float, float]]) -> pd.DataFrame:
    return pd.DataFrame(rows, columns=["chrom", "start", "end", "hscn1", "hscn2"])


def test_reference_recount_calls_loh_no_loh_and_not_called() -> None:
    p17, q17, p1 = _arm("17p"), _arm("17q"), _arm("1p")
    segs = _segs(
        [
            ("17", p17.start, p17.end, 2.0, 0.0),
            ("17", q17.start, q17.end, 1.0, 1.0),
            ("1", p1.start, p1.start + (p1.end - p1.start) // 4, 1.0, 0.0),
        ]
    )
    calls = m.absolute_arm_calls(segs)
    assert calls["17p"] == "loh"
    assert calls["17q"] == "no_loh"
    assert calls["1p"] == "not_called"  # a quarter of the arm covered
    assert calls["2p"] == "not_called"  # no segments at all


def test_reference_recount_needs_major_at_least_one_and_rounds() -> None:
    p17 = _arm("17p")
    homdel = _segs([("17", p17.start, p17.end, 0.0, 0.0)])
    assert m.absolute_arm_calls(homdel)["17p"] == "no_loh"
    near = _segs([("17", p17.start, p17.end, 1.8, 0.4)])
    assert m.absolute_arm_calls(near)["17p"] == "loh"


def _pairs(onca: list[str], ref: list[str], wgd: bool = True) -> pd.DataFrame:
    n = len(onca)
    return pd.DataFrame(
        {
            "patient": [f"P{i}" for i in range(n)],
            "arm": ["17p"] * n,
            "onca_loh": onca,
            "absolute_loh": ref,
            "onca_wgd": [wgd] * n,
            "absolute_wgd": [wgd] * n,
        }
    )


def test_identical_calls_give_kappa_one_and_exclusions_are_counted() -> None:
    calls = ["loh", "no_loh", "loh", "no_loh", "not_called", "loh"]
    ref = ["loh", "no_loh", "loh", "no_loh", "loh", "not_called"]
    s = m.summarise(_pairs(calls, ref))["all"]
    assert s["kappa"] == 1.0
    assert s["agreement"] == 1.0
    assert s["n_arms"] == 4
    assert s["n_tumours"] == 4
    assert s["excluded_not_called"] == {"onca": 1, "absolute": 1, "either": 2}


def test_disagreement_lowers_kappa_and_doubling_subset_is_separate() -> None:
    p = pd.concat(
        [
            _pairs(["loh", "no_loh", "loh", "no_loh"], ["no_loh", "loh", "loh", "no_loh"]),
            _pairs(["loh", "no_loh"], ["loh", "no_loh"], wgd=False).assign(
                patient=["Q0", "Q1"], absolute_wgd=[True, True]
            ),
        ],
        ignore_index=True,
    )
    out = m.summarise(p)
    assert out["all"]["n_arms"] == 6
    assert out["all"]["kappa"] < 1.0
    assert out["doubling_agree"]["n_arms"] == 4  # the Q tumours disagree on doubling
    assert out["doubling_agree"]["n_tumours"] == 4
    assert out["doubling_agree"]["agreement"] == 0.5
    assert out["doubling_agree"]["coverage_floor"] == 0.75


def test_write_outputs(tmp_path: Path) -> None:
    pairs = _pairs(["loh", "no_loh"], ["loh", "no_loh"])
    m.write_outputs(pairs, tmp_path)
    assert pd.read_csv(tmp_path / "arm_loh_pairs.tsv", sep="\t").shape[0] == 2
    assert json.loads((tmp_path / "arm_loh_summary.json").read_text())["all"]["kappa"] == 1.0


def test_all_one_class_writes_null_kappa_not_nan(tmp_path: Path) -> None:
    pairs = _pairs(["loh", "loh", "loh"], ["loh", "loh", "loh"])
    assert m.summarise(pairs)["all"]["kappa"] is None
    m.write_outputs(pairs, tmp_path)
    text = (tmp_path / "arm_loh_summary.json").read_text()
    assert "NaN" not in text
    assert json.loads(text)["all"]["kappa"] is None
