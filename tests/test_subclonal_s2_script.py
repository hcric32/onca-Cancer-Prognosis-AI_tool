"""Tests for check S2 (scripts/validation/subclonal_s2.py) on small synthetic tables only."""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from onca.subclonal.checks import load_s1, load_s2
from scripts.validation import subclonal_s2 as s2

S1 = load_s1()
SPEC = load_s2()


def test_load_s2() -> None:
    assert SPEC.s2a_max == 0.10 and SPEC.s2a_wilson_upper_max == 0.20
    assert SPEC.s2a_wilson_z == 1.96
    assert SPEC.s2b_min == 0.80 and SPEC.s2d_max == 0.10 and SPEC.s2e_min == 0.50
    assert (SPEC.min_clonal_sims, SPEC.min_subclone_sims) == (25, 60)
    assert SPEC.approval_commit == "be3d803"


def test_refuses_without_approval_commit(
    monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str], tmp_path: Path
) -> None:
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path))
    unapproved = SPEC.model_copy(update={"approval_commit": None})
    monkeypatch.setattr(s2, "load_s2", lambda: unapproved)

    def boom(*a: object, **k: object) -> None:
        raise AssertionError("no simulation may be read")

    monkeypatch.setattr(s2.s1, "run_set", boom)
    monkeypatch.setattr(s2, "read_tuning_rows", boom)
    for cmd in ("tune", "test", "secondary", "pilot"):
        assert s2.main([cmd]) == 2
    assert "approval" in capsys.readouterr().err


def test_wilson_upper() -> None:
    assert s2.wilson_upper(0, 30) == pytest.approx(0.1135, abs=1e-3)  # "about 11%"
    assert s2.wilson_upper(2, 30) == pytest.approx(0.2133, abs=1e-3)  # "about 21%"
    assert s2.wilson_upper(30, 30) == pytest.approx(1.0)
    assert s2.wilson_upper(0, 0) is None


def _case(sim: str, sweep: str, level: int, answer: str, **kw: object) -> dict[str, object]:
    return {
        "sim": sim,
        "sweep": sweep,
        "level": level,
        "draw": kw.get("draw", 0),
        "share": kw.get("share", 0.05),
        "status": "fit",
        "answer": answer,
        # Clonal fraction far from truth everywhere: S2 has no clonal-fraction mark.
        "clonal_fraction": kw.get("cf", 0.95 if answer != "not_enough_data" else np.nan),
        "true_cf": kw.get("true_cf", 0.4),
        "truly_clonal": kw.get("clonal", False),
        "clear_subclone": kw.get("clear", True),
        "n_snvs": kw.get("n_snvs", level if sweep == "count" else 500),
        "nrpcc": kw.get("nrpcc", level if sweep == "depth" else 20.0),
    }


def _level(
    sweep: str, level: int, share: float, good: bool, n: int = 10
) -> list[dict[str, object]]:
    rows = []
    for i in range(n):
        rows.append(_case(f"c{i}", sweep, level, "no", share=share, clonal=True, clear=False))
        rows.append(_case(f"s{i}", sweep, level, "yes" if good else "no", share=share))
    return rows


def _tuning(snv_ok: dict[float, int | None], nrpcc_ok: dict[float, int | None]) -> pd.DataFrame:
    rows: list[dict[str, object]] = []
    for share in S1.share_options:
        for lv in S1.snv_grid:
            ok = snv_ok[share] is not None and lv >= snv_ok[share]  # type: ignore[operator]
            rows += _level("count", lv, share, ok)
        for lv in S1.nrpcc_grid:
            ok = nrpcc_ok[share] is not None and lv >= nrpcc_ok[share]  # type: ignore[operator]
            rows += _level("depth", lv, share, ok)
    return pd.DataFrame(rows)


def test_choose_cutoffs_ignores_clonal_fraction() -> None:
    t = _tuning({0.05: 200, 0.02: 300}, {0.05: 10, 0.02: 8})
    # S1's rule finds nothing (every clonal fraction is 0.55 off); S2 drops that mark.
    from scripts.validation import subclonal_s1

    assert subclonal_s1.choose_cutoffs(t, S1) is None
    got = s2.choose_cutoffs_s2(t, SPEC)
    assert got == {"min_snvs": 200, "min_nrpcc": 10, "cluster_share": 0.05}
    t = _tuning({0.05: 300, 0.02: 100}, {0.05: 6, 0.02: 12})
    got = s2.choose_cutoffs_s2(t, SPEC)
    assert got == {"min_snvs": 100, "min_nrpcc": 12, "cluster_share": 0.02}


def test_choose_cutoffs_tie_and_none() -> None:
    t = _tuning({0.05: 200, 0.02: 200}, {0.05: 12, 0.02: 6})
    got = s2.choose_cutoffs_s2(t, SPEC)
    assert got is not None and got["cluster_share"] == 0.05 and got["min_nrpcc"] == 12
    assert s2.choose_cutoffs_s2(_tuning({0.05: None, 0.02: None}, {0.05: 6, 0.02: 6}), SPEC) is None
    assert (
        s2.choose_cutoffs_s2(_tuning({0.05: 50, 0.02: 50}, {0.05: None, 0.02: None}), SPEC) is None
    )


def test_choose_cutoffs_point_mark_only_no_wilson() -> None:
    # 1 "yes" in 10 truly clonal cases: point 0.10 meets the mark; the Wilson bound (~0.40)
    # is not applied in tuning.
    t = _tuning({0.05: 50, 0.02: None}, {0.05: 6, 0.02: None})
    first = t[(t["sweep"] == "depth") & (t["level"] == 6) & (t["share"] == 0.05)].index[0]
    t.loc[first, "answer"] = "yes"
    got = s2.choose_cutoffs_s2(t, SPEC)
    assert got is not None and got["min_nrpcc"] == 6


def test_count_sweep_scored_above_depth_gate() -> None:
    rows = _tuning({0.05: 50, 0.02: None}, {0.05: 10, 0.02: None}).to_dict("records")
    for i in range(10):
        rows.append(_case(f"low{i}", "count", 50, "no", share=0.05, nrpcc=7.0))
    got = s2.choose_cutoffs_s2(pd.DataFrame(rows), SPEC)
    assert got == {"min_snvs": 50, "min_nrpcc": 10, "cluster_share": 0.05}


def _test_rows(n_clonal_sims: int, n_sub_sims: int, draws: int = 3) -> pd.DataFrame:
    rows = []
    for i in range(n_clonal_sims):
        for d in range(draws):
            rows.append(_case(f"c{i}", "count", 100, "no", draw=d, clonal=True, clear=False))
    for i in range(n_sub_sims):
        for d in range(draws):
            rows.append(_case(f"s{i}", "count", 100, "yes", draw=d))
    for i in range(n_clonal_sims):
        rows.append(_case(f"c{i}", "joint", 0, "no", clonal=True, clear=False, n_snvs=3000))
    for i in range(n_sub_sims):
        rows.append(_case(f"s{i}", "joint", 0, "yes", n_snvs=3000))
    return pd.DataFrame(rows)


CUT = {"min_snvs": 100, "min_nrpcc": 10, "cluster_share": 0.05}


def test_score_pass_and_wilson_on_joint_only() -> None:
    got = s2.score_marks_s2(_test_rows(30, 70), CUT, SPEC)
    assert got["verdict"] == "pass"
    assert got["s2a"]["n"] == 30 * 4 and got["s2a"]["value"] == 0.0
    assert got["s2a"]["joint_k"] == 0 and got["s2a"]["joint_n"] == 30
    assert got["s2a"]["wilson_upper"] == pytest.approx(0.1135, abs=1e-3)
    assert got["s2b"]["value"] == 1.0 and got["s2d"]["value"] == 0.0
    assert got["s2e"]["value"] == 1.0
    assert "s1c" not in got and "s2c" not in got


def test_s2a_fails_on_wilson_even_when_point_passes() -> None:
    t = _test_rows(30, 70)
    # 2 of 30 truly clonal joint fits say yes: pooled point 2/120 passes, upper ~0.21 fails.
    idx = t[(t["sweep"] == "joint") & t["sim"].isin(["c0", "c1"])].index
    t.loc[idx, "answer"] = "yes"
    got = s2.score_marks_s2(t, CUT, SPEC)
    assert got["s2a"]["value"] == pytest.approx(2 / 120, abs=1e-4)
    assert got["s2a"]["point_passed"] and not got["s2a"]["passed"]
    assert got["s2a"]["joint_k"] == 2 and got["s2a"]["joint_n"] == 30
    assert got["verdict"] == "fail"


def test_s2a_wilson_counts_answered_joint_above_gate() -> None:
    t = _test_rows(30, 70)
    extra = [
        # refused by the collapse guard: not in S2a, counts in S2d
        _case("c0", "count", 100, "not_enough_data", draw=5, clonal=True, clear=False),
        # joint fit below the depth gate: not in the Wilson n
        _case("x0", "joint", 0, "yes", clonal=True, clear=False, n_snvs=3000, nrpcc=6.0),
    ]
    t = pd.concat([t, pd.DataFrame(extra)], ignore_index=True)
    got = s2.score_marks_s2(t, CUT, SPEC)
    assert got["s2a"]["joint_n"] == 30 and got["s2a"]["joint_k"] == 0
    assert got["s2a"]["n"] == 30 * 4
    assert got["s2e"]["n"] == 101 and got["s2e"]["value"] == pytest.approx(100 / 101, abs=1e-4)
    assert got["s2d"]["value"] == pytest.approx(1 / (len(t) - 1), abs=1e-4)


def test_min_data_distinct_sims() -> None:
    got = s2.score_marks_s2(_test_rows(20, 70), CUT, SPEC)
    assert got["n_clonal_sims"] == 20 and got["verdict"] == "not enough data"
    got = s2.score_marks_s2(_test_rows(25, 59), CUT, SPEC)
    assert got["n_subclone_sims"] == 59 and got["verdict"] == "not enough data"
    assert s2.score_marks_s2(_test_rows(25, 60), CUT, SPEC)["verdict"] == "pass"


def test_s2b_fail() -> None:
    t = _test_rows(30, 70)
    t.loc[t["sim"].str.startswith("s"), "answer"] = "no"
    got = s2.score_marks_s2(t, CUT, SPEC)
    assert got["s2b"]["value"] == 0.0 and got["verdict"] == "fail"


def test_test_command_needs_committed_cutoffs(
    monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str], tmp_path: Path
) -> None:
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path))
    root = s2.out_root()
    assert root == tmp_path / "validation" / "subclonal_s2"
    root.mkdir(parents=True)
    (root / "tuning_choice.json").write_text('{"cutoffs": ' + __import__("json").dumps(CUT) + "}")
    calls: list[object] = []
    monkeypatch.setattr(s2.s1, "run_set", lambda *a, **k: calls.append(a))
    monkeypatch.setattr(s2, "_committed_log", lambda: "nothing here")
    assert s2.main(["test"]) == 2
    assert "not in the committed" in capsys.readouterr().err
    assert not calls and not (root / "test_opened.json").exists()


def test_test_command_uses_own_root_and_marker(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path))
    root = s2.out_root()
    root.mkdir(parents=True)
    import json

    (root / "tuning_choice.json").write_text(json.dumps({"cutoffs": CUT}))
    monkeypatch.setattr(s2, "_committed_log", lambda: s2.cutoff_line(CUT))
    seen: dict[str, object] = {}

    def fake_run_set(names, set_name, plan, workers, r):  # type: ignore[no-untyped-def]
        seen.update(set_name=set_name, plan=plan, root=r, n=len(names))
        return _test_rows(30, 70)

    monkeypatch.setattr(s2.s1, "run_set", fake_run_set)
    assert s2.main(["test", "--workers", "2"]) == 0
    assert seen["root"] == root and seen["set_name"] == "test" and seen["n"] == 245
    plan = seen["plan"]
    assert plan["joint"] and plan["count"] == [100] and plan["depth"] == [10]  # type: ignore[index]
    assert plan["shares"] == [0.05]  # type: ignore[index]
    marker = json.loads((root / "test_opened.json").read_text())
    assert marker["finished"] and marker["cutoffs"] == CUT
    assert not (tmp_path / "validation" / "subclonal_s1" / "test_opened.json").exists()
    result = json.loads((root / "test_result.json").read_text())
    assert result["verdict"] == "pass"
    # Run once: a second test run is refused.
    with pytest.raises(ValueError, match="already run"):
        s2.main(["test"])


def test_tune_none_met_writes_none(
    monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str], tmp_path: Path
) -> None:
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path))
    import json

    t = _tuning({0.05: None, 0.02: None}, {0.05: 6, 0.02: 6})
    monkeypatch.setattr(s2, "read_tuning_rows", lambda: t)
    # The cached rows must cover exactly the split's tuning simulations.
    assert s2.main(["tune"]) == 1
    assert "tuning simulations" in capsys.readouterr().err
    split = tmp_path / "split.json"
    split.write_text(json.dumps({"tuning": sorted(set(t["sim"])), "test": []}))
    monkeypatch.setattr(s2.s1, "SPLIT", split)
    assert s2.main(["tune"]) == 0
    got = json.loads((s2.out_root() / "tuning_choice.json").read_text())
    assert got["cutoffs"] is None
    assert "S2 cut-offs (tuned): none met" in capsys.readouterr().out
