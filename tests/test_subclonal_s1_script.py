"""Tests for check S1 (scripts/validation/subclonal_s1.py) on small synthetic tables only."""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from onca.subclonal.checks import load_s1
from scripts.validation import subclonal_s1 as s1

SPEC = load_s1()


def test_dominant_segments_keeps_subclonal_with_largest_ccf() -> None:
    cols = ["chromosome", "start", "end", "copy_number", "minor_cn", "major_cn", "ccf"]
    seg = pd.DataFrame(
        [
            (1, 1, 100, 2, 1, 1, 1.0),
            (1, 101, 200, 3, 1, 2, 0.46),  # subclonal segment: two rows
            (1, 101, 200, 2, 1, 1, 1.0),
            (2, 1, 50, 1, 0, 1, 0.3),  # subclonal, neither row at ccf 1
            (2, 1, 50, 4, 2, 2, 0.7),
        ],
        columns=cols,
    )
    out = s1.dominant_segments(seg)
    assert list(out.columns) == ["chr", "startpos", "endpos", "nMajor", "nMinor"]
    assert len(out) == 3  # every segment kept, one row each
    row = out[(out["chr"] == "1") & (out["startpos"] == 101)].iloc[0]
    assert (row["nMajor"], row["nMinor"]) == (1, 1)
    row = out[out["chr"] == "2"].iloc[0]
    assert (row["nMajor"], row["nMinor"]) == (2, 2)


def test_refuses_without_approval_commit(
    monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    unapproved = SPEC.model_copy(update={"approval_commit": None})
    monkeypatch.setattr(s1, "load_s1", lambda: unapproved)

    def boom(*a: object, **k: object) -> None:
        raise AssertionError("no simulation may be read")

    monkeypatch.setattr(s1, "run_set", boom)
    assert s1.main(["tune"]) == 2
    assert "approval" in capsys.readouterr().err
    assert s1.main(["test"]) == 2


def test_thin_reads_expected_depth() -> None:
    rng = np.random.default_rng(1)
    alt = np.full(20_000, 20)
    ref = np.full(20_000, 30)
    a2, r2 = s1.thin_reads(alt, ref, 0.4, rng)
    assert a2.dtype.kind == "i" and r2.dtype.kind == "i"
    assert (a2 <= alt).all() and (r2 <= ref).all()
    assert abs((a2 + r2).mean() - 20.0) < 0.2
    with pytest.raises(ValueError):
        s1.thin_reads(alt, ref, 1.5, rng)


def _case(sim: str, sweep: str, level: int, answer: str, **kw: object) -> dict[str, object]:
    row: dict[str, object] = {
        "sim": sim,
        "sweep": sweep,
        "level": level,
        "draw": kw.get("draw", 0),
        "share": kw.get("share", 0.05),
        "status": "fit",
        "answer": answer,
        "clonal_fraction": kw.get("cf", 0.6 if answer != "not_enough_data" else np.nan),
        "true_cf": kw.get("true_cf", 0.6),
        "truly_clonal": kw.get("clonal", False),
        "clear_subclone": kw.get("clear", True),
        "n_snvs": kw.get("n_snvs", level if sweep == "count" else 500),
        "nrpcc": kw.get("nrpcc", level if sweep == "depth" else 20.0),
    }
    return row


def _good_level(sweep: str, level: int, share: float, n: int = 10) -> list[dict[str, object]]:
    """A grid point that meets every mark: clonal cases say no, subclone cases say yes."""
    rows = []
    for i in range(n):
        rows.append(_case(f"c{i}", sweep, level, "no", share=share, clonal=True, clear=False))
        rows.append(_case(f"s{i}", sweep, level, "yes", share=share))
    return rows


def _bad_level(sweep: str, level: int, share: float, n: int = 10) -> list[dict[str, object]]:
    """A grid point that misses S1b: subclone cases say no."""
    rows = []
    for i in range(n):
        rows.append(_case(f"c{i}", sweep, level, "no", share=share, clonal=True, clear=False))
        rows.append(_case(f"s{i}", sweep, level, "no", share=share))
    return rows


def _tuning(snv_ok: dict[float, int | None], nrpcc_ok: dict[float, int | None]) -> pd.DataFrame:
    rows: list[dict[str, object]] = []
    for share in SPEC.share_options:
        for lv in SPEC.snv_grid:
            ok = snv_ok[share] is not None and lv >= snv_ok[share]  # type: ignore[operator]
            rows += (_good_level if ok else _bad_level)("count", lv, share)
        for lv in SPEC.nrpcc_grid:
            ok = nrpcc_ok[share] is not None and lv >= nrpcc_ok[share]  # type: ignore[operator]
            rows += (_good_level if ok else _bad_level)("depth", lv, share)
    return pd.DataFrame(rows)


def test_choose_cutoffs_smallest_passing_grid_value() -> None:
    t = _tuning({0.05: 200, 0.02: 300}, {0.05: 10, 0.02: 8})
    got = s1.choose_cutoffs(t, SPEC)
    assert got == {"min_snvs": 200, "min_nrpcc": 10, "cluster_share": 0.05}
    t = _tuning({0.05: 300, 0.02: 100}, {0.05: 6, 0.02: 12})
    got = s1.choose_cutoffs(t, SPEC)
    assert got == {"min_snvs": 100, "min_nrpcc": 12, "cluster_share": 0.02}


def test_choose_cutoffs_none_when_nothing_passes() -> None:
    assert s1.choose_cutoffs(_tuning({0.05: None, 0.02: None}, {0.05: 6, 0.02: 6}), SPEC) is None
    # SNV count passes but no depth level does: no cut-offs either.
    assert s1.choose_cutoffs(_tuning({0.05: 50, 0.02: 50}, {0.05: None, 0.02: None}), SPEC) is None


def test_share_tie_prefers_5pct() -> None:
    t = _tuning({0.05: 200, 0.02: 200}, {0.05: 12, 0.02: 6})
    got = s1.choose_cutoffs(t, SPEC)
    assert got is not None and got["cluster_share"] == 0.05 and got["min_nrpcc"] == 12


def test_count_sweep_scored_above_depth_gate() -> None:
    # Low-depth cases at the count level fail S1b, but they sit below the depth cut (10)
    # chosen from the depth sweep, so they are not scored.
    rows = _tuning({0.05: 50, 0.02: None}, {0.05: 10, 0.02: None}).to_dict("records")
    for i in range(10):
        rows.append(_case(f"low{i}", "count", 50, "no", share=0.05, nrpcc=7.0))
    got = s1.choose_cutoffs(pd.DataFrame(rows), SPEC)
    assert got == {"min_snvs": 50, "min_nrpcc": 10, "cluster_share": 0.05}


def test_truth_definitions() -> None:
    def truth(sizes: list[tuple[float, int]]) -> pd.DataFrame:
        rows = []
        for cl, (ccf, k) in enumerate(sizes):
            rows += [{"key": f"1:{cl}_{i}", "cluster": cl, "ccf": ccf} for i in range(k)]
        return pd.DataFrame(rows)

    t = truth([(1.0, 99), (0.5, 1)])  # 1% subclone: truly clonal
    got = s1.truth_of(t["key"], t)
    assert got["truly_clonal"] and not got["clear_subclone"] and got["true_cf"] == 0.99
    t = truth([(1.0, 98), (0.5, 2)])  # 2% subclone: not truly clonal, not clear
    got = s1.truth_of(t["key"], t)
    assert not got["truly_clonal"] and not got["clear_subclone"]
    t = truth([(1.0, 90), (0.5, 10)])  # 10%: clear subclone
    got = s1.truth_of(t["key"], t)
    assert got["clear_subclone"] and not got["truly_clonal"] and got["true_cf"] == 0.9
    # Truth counts only the SNVs that entered the fit.
    got = s1.truth_of(t["key"].iloc[:95], t)
    assert got["n_truth"] == 95 and not got["clear_subclone"]  # 5 of 95 is not 10%
    got = s1.truth_of(pd.concat([t["key"].iloc[:90], t["key"].iloc[90:92]]), t)
    assert not got["clear_subclone"] and not got["truly_clonal"]


def _test_rows(n_clonal_sims: int, n_sub_sims: int, draws: int = 3) -> pd.DataFrame:
    rows = []
    for i in range(n_clonal_sims):
        for d in range(draws):
            rows.append(_case(f"c{i}", "count", 100, "no", draw=d, clonal=True, clear=False))
    for i in range(n_sub_sims):
        for d in range(draws):
            rows.append(_case(f"s{i}", "count", 100, "yes", draw=d))
    for i in range(n_clonal_sims + n_sub_sims):
        sim = f"c{i}" if i < n_clonal_sims else f"s{i - n_clonal_sims}"
        clonal = i < n_clonal_sims
        ans = "no" if clonal else "yes"
        rows.append(_case(sim, "joint", 0, ans, clonal=clonal, clear=not clonal, n_snvs=3000))
    return pd.DataFrame(rows)


CUT = {"min_snvs": 100, "min_nrpcc": 10, "cluster_share": 0.05}


def test_min_data_counts_distinct_sims() -> None:
    # 20 clonal simulations x 4 cases each = 80 cases, but only 20 distinct: not enough.
    got = s1.score_marks(_test_rows(20, 70), CUT, SPEC)
    assert got["n_clonal_sims"] == 20 and got["n_subclone_sims"] == 70
    assert got["s1a"]["n"] == 80
    assert got["verdict"] == "not enough data"
    got = s1.score_marks(_test_rows(25, 60), CUT, SPEC)
    assert got["verdict"] == "pass"


def test_score_marks_counts_collapse_separately() -> None:
    t = _test_rows(30, 70)
    extra = [
        _case("c0", "count", 100, "not_enough_data", draw=5, clonal=True, clear=False),
        _case("s0", "count", 100, "not_enough_data", draw=5),
    ]
    t = pd.concat([t, pd.DataFrame(extra)], ignore_index=True)
    got = s1.score_marks(t, CUT, SPEC)
    n_fit = len(t)
    assert got["s1a"]["n"] == 30 * 4  # the refused case is not in S1a
    assert got["s1a"]["value"] == 0.0
    assert got["s1b"]["n"] == 70 * 4 and got["s1b"]["value"] == 1.0
    assert got["s1c"]["n"] == n_fit - 2
    assert got["s1d"]["n"] == n_fit and got["s1d"]["value"] == pytest.approx(2 / n_fit, abs=1e-4)


def test_score_marks_applies_gate_and_s1e() -> None:
    t = _test_rows(30, 70)
    # Below the SNV cut and below the depth cut: not scored; joint below the gate lowers S1e.
    low = [
        _case("c0", "count", 50, "yes", clonal=True, clear=False),
        _case("s1", "depth", 8, "no"),
        _case("x0", "joint", 0, "yes", clonal=True, clear=False, n_snvs=3000, nrpcc=6.0),
    ]
    t = pd.concat([t, pd.DataFrame(low)], ignore_index=True)
    got = s1.score_marks(t, CUT, SPEC)
    assert got["s1a"]["value"] == 0.0
    assert got["s1e"]["n"] == 101 and got["s1e"]["value"] == pytest.approx(100 / 101)
    assert got["verdict"] == "pass"


def test_score_marks_fail_and_uncertainty() -> None:
    t = _test_rows(30, 70)
    t.loc[t["sim"].str.startswith("s"), "answer"] = "no"  # every subclone missed
    got = s1.score_marks(t, CUT, SPEC)
    assert got["s1b"]["value"] == 0.0 and not got["s1b"]["passed"]
    assert got["verdict"] == "fail"
    good = s1.score_marks(_test_rows(30, 70), CUT, SPEC)
    assert good["uncertainty"] == 0.01  # every gap is 0: the measured interval is tighter


def test_test_run_refuses_second_open(tmp_path: Path) -> None:
    s1.open_test_set(tmp_path, CUT)
    s1.open_test_set(tmp_path, CUT)  # resuming the same unfinished run is allowed
    with pytest.raises(ValueError, match="different cut-offs"):
        s1.open_test_set(tmp_path, {**CUT, "min_snvs": 200})
    s1.close_test_set(tmp_path)
    with pytest.raises(ValueError, match="already run"):
        s1.open_test_set(tmp_path, CUT)
