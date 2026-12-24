"""Tests for the pooled MutationTimeR pass (synthetic tumours, no real data)."""

import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from onca.annotation import arms
from onca.evolution.registry import load_evolution_registry
from onca.genome import GenomeBuild
from onca.tools.r_runner import r_package_installed
from scripts.validation import mutation_timing_pooled as mp

ARMS = arms(GenomeBuild.GRCH37)
REG = load_evolution_registry()


def _arm(name: str):  # type: ignore[no-untyped-def]
    return next(a for a in ARMS if a.name == name)


def _snvs(chrom: str, positions: list[int], depth: int = 60, alt: int = 20) -> pd.DataFrame:
    return pd.DataFrame(
        {
            "chr": chrom,
            "pos": positions,
            "ref": "C",
            "alt": "T",
            "t_ref_count": depth - alt,
            "t_alt_count": alt,
        }
    )


def _seg(rows: list[tuple[str, int, int, int, int]]) -> pd.DataFrame:
    return pd.DataFrame(rows, columns=["chr", "startpos", "endpos", "nMajor", "nMinor"])


def test_reads_per_clonal_copy_formula() -> None:
    # depth * purity / (purity * ploidy + 2 * (1 - purity))
    got = mp.reads_per_clonal_copy(median_depth=60, purity=0.8, ploidy=3.5)
    assert math.isclose(got, 60 * 0.8 / (0.8 * 3.5 + 2 * 0.2))
    assert math.isclose(mp.reads_per_clonal_copy(30, 1.0, 2.0), 15.0)


def test_pools_wgd_pool_takes_all_22_snvs_across_chromosomes() -> None:
    a, b = _arm("1q"), _arm("2p")
    seg = _seg([("1", a.start, a.end, 2, 2), ("2", b.start, b.end, 2, 2), ("3", 1, 10**8, 3, 2)])
    snv = pd.concat(
        [
            _snvs("1", list(range(a.start + 10, a.start + 40))),  # 30 in 2:2
            _snvs("2", list(range(b.start + 10, b.start + 20))),  # 10 in 2:2
            _snvs("3", list(range(100, 130))),  # 3:2: not WGD pool
        ]
    )
    units, pooled = mp.build_pools(snv, seg, ARMS, REG)
    w = units[units["kind"] == "wgd"].iloc[0]
    assert w["status"] == "ok" and w["n_snv_input"] == 40
    assert (w["major"], w["minor"]) == (2, 2)
    p = pooled[pooled["pool_id"] == "wgd"]
    assert len(p) == 40
    assert sorted(p["pos"]) == list(range(1, 41))  # synthetic contiguous positions


def test_wgd_pool_below_minimum_is_not_ok() -> None:
    a = _arm("1q")
    seg = _seg([("1", a.start, a.end, 2, 2)])
    snv = _snvs("1", list(range(a.start + 1, a.start + 1 + REG.timing_min_clonal_snv_wgd_time - 1)))
    units, pooled = mp.build_pools(snv, seg, ARMS, REG)
    assert units[units["kind"] == "wgd"].iloc[0]["status"] == "too_few_clonal_snv"
    assert "wgd" not in set(pooled["pool_id"])


def test_arm_pool_uses_dominant_state_snvs_only_and_status_reasons() -> None:
    a = _arm("1q")
    cut = a.start + (a.end - a.start) * 9 // 10  # 90% 4:2 then 10% 3:2 (dominant >= 0.8)
    seg = _seg([("1", a.start, cut, 4, 2), ("1", cut + 1, a.end, 3, 2)])
    snv = pd.concat(
        [
            _snvs("1", list(range(a.start + 100, a.start + 130))),  # 30 in dominant 4:2
            _snvs("1", list(range(cut + 100, cut + 110))),  # 10 in the minority 3:2: excluded
        ]
    )
    units, pooled = mp.build_pools(snv, seg, ARMS, REG)
    u = units[units["pool_id"] == "arm:1q"].iloc[0]
    assert u["kind"] == "arm" and u["arm"] == "1q"
    assert (u["major"], u["minor"]) == (4, 2)
    assert u["status"] == "ok" and u["n_snv_input"] == 30
    assert len(pooled[pooled["pool_id"] == "arm:1q"]) == 30


def test_arm_status_mixed_major_not_timed_too_few_and_low_coverage() -> None:
    q, r, s, t = _arm("1q"), _arm("2q"), _arm("3q"), _arm("4q")
    mid = (q.start + q.end) // 2
    seg = _seg(
        [
            ("1", q.start, mid, 4, 2),  # 50/50 -> mixed
            ("1", mid + 1, q.end, 3, 2),
            ("2", r.start, r.end, 2, 0),  # dominant major 2: not timed
            ("3", s.start, s.end, 4, 2),  # only 5 SNVs
            ("4", t.start, t.start + (t.end - t.start) // 4, 4, 2),  # covers 25% of the arm
        ]
    )
    snv = pd.concat(
        [
            _snvs("1", list(range(q.start + 1, q.start + 31))),
            _snvs("2", list(range(r.start + 1, r.start + 31))),
            _snvs("3", list(range(s.start + 1, s.start + 6))),
            _snvs("4", list(range(t.start + 1, t.start + 31))),
        ]
    )
    units, _ = mp.build_pools(snv, seg, ARMS, REG)
    st = units.set_index("pool_id")["status"].to_dict()
    assert st["arm:1q"] == "mixed_state"
    assert st["arm:2q"] == "major_not_timed"
    assert st["arm:3q"] == "too_few_clonal_snv"
    assert st["arm:4q"] == "low_coverage"
    assert "arm:5q" not in st or st["arm:5q"] == "no_timing_segments"


def test_gain_state_without_snvs_is_not_ok() -> None:
    q = _arm("1q")
    units, pooled = mp.build_pools(_snvs("9", [5]), _seg([("1", q.start, q.end, 4, 2)]), ARMS, REG)
    assert units[units["pool_id"] == "arm:1q"].iloc[0]["status"] == "too_few_clonal_snv"
    assert pooled.empty or "arm:1q" not in set(pooled["pool_id"])


def _simulate_tumour(rng: np.random.Generator) -> tuple[pd.DataFrame, pd.DataFrame]:
    """2:2 on 1q (120 SNVs on 2 copies, 60 on 1: time 0.8) and 4:2 on 2q (80 early, 30 late)."""
    purity = 0.8
    a, b = _arm("1q"), _arm("2q")
    seg = _seg([("1", a.start, a.end, 2, 2), ("2", b.start, b.end, 4, 2)])
    rows = []
    for chrom, arm, total, n_early, n_late in (("1", a, 4, 120, 60), ("2", b, 6, 80, 30)):
        for i in range(n_early + n_late):
            mult = 2 if i < n_early else 1
            f = mult * purity / (total * purity + 2 * (1 - purity))
            depth = int(rng.poisson(80))
            alt = int(rng.binomial(depth, f))
            if alt < 3:
                continue
            rows.append(
                {
                    "chr": chrom,
                    "pos": int(rng.integers(arm.start + 1, arm.end - 1)),
                    "ref": "C",
                    "alt": "T",
                    "t_ref_count": depth - alt,
                    "t_alt_count": alt,
                }
            )
    return pd.DataFrame(rows), seg


@pytest.mark.r
@pytest.mark.skipif(not r_package_installed("MutationTimeR"), reason="MutationTimeR not installed")
def test_r_pooled_times_wgd_and_arm_pools(tmp_path: Path) -> None:
    snv, seg = _simulate_tumour(np.random.default_rng(11))
    units, pooled = mp.build_pools(snv, seg, ARMS, REG)
    ok = units[units["status"] == "ok"]
    assert set(ok["pool_id"]) == {"wgd", "arm:2q"}  # 2:2 arm: major 2 is not timed
    snv_path, pools_path, out = tmp_path / "snv.tsv", tmp_path / "pools.tsv", tmp_path / "o.tsv"
    pooled.to_csv(snv_path, sep="\t", index=False)
    ok[["pool_id", "major", "minor"]].to_csv(pools_path, sep="\t", index=False)
    mp.run_r(snv_path, pools_path, purity=0.8, sex="female", out=out, n_boot=20)
    table = pd.read_csv(out, sep="\t").set_index("pool_id")
    assert set(table.index) == {"wgd", "arm:2q"}
    w = table.loc["wgd"]
    assert w["n_clonal_snv"] > 100
    assert 0.0 <= w["time_lo"] <= w["time"] <= w["time_up"] <= 1.0
    assert abs(w["time"] - 0.8) < 0.12  # n(2 copies) / (n(2 copies) + n(1 copy) / 2)
    gain = table.loc["arm:2q"]  # 4:2: `time` is the gain (first duplication)
    assert 0.0 <= gain["time_lo"] <= gain["time"] <= gain["time_up"] <= 1.0
    assert gain["time"] < 0.6  # 80 of 110 SNVs sit on 2+ copies: an early gain


def _gain_pool_snvs(
    rng: np.random.Generator,
    pool_id: str,
    total: int,
    mults: list[int],
    weights: list[float],
    n: int = 200,
    purity: float = 0.8,
) -> pd.DataFrame:
    """n SNVs of one pool, each at a multiplicity drawn from ``weights`` (clonal copies of the
    mutation among ``total`` copies), with reads drawn at the expected allele fraction."""
    rows = []
    for i, mult in enumerate(rng.choice(mults, size=n, p=weights)):
        f = mult * purity / (total * purity + 2 * (1 - purity))
        depth = int(rng.poisson(100))
        alt = max(int(rng.binomial(depth, f)), 3)
        rows.append(
            {
                "pool_id": pool_id,
                "pos": i + 1,
                "ref": "C",
                "alt": "T",
                "t_ref_count": max(depth - alt, 0),
                "t_alt_count": alt,
            }
        )
    return pd.DataFrame(rows)


@pytest.mark.r
@pytest.mark.skipif(not r_package_installed("MutationTimeR"), reason="MutationTimeR not installed")
def test_r_gain_pools_early_vs_late_are_ordered_and_bracketed(tmp_path: Path) -> None:
    """Time is molecular time, 0 = conception to 1 = sampling: a gain that happened late has
    most of its mutations already on the duplicated copies (high multiplicity); a gain that
    happened early has most of its mutations accumulated afterwards on one copy (multiplicity 1),
    which is also what the WGD test above shows (mostly 2 copies gives time 0.8)."""
    rng = np.random.default_rng(5)
    snv = pd.concat(
        [
            # 2:1 (one gained copy of three): mult 1 = after the gain, mult 2 = before it
            _gain_pool_snvs(rng, "g21_early", 3, [2, 1], [0.1, 0.9]),
            _gain_pool_snvs(rng, "g21_late", 3, [2, 1], [0.8, 0.2]),
            # 4:2 (two gained copies of six): mult 4 and 2 are before the duplications
            _gain_pool_snvs(rng, "g42_early", 6, [4, 2, 1], [0.05, 0.1, 0.85]),
            _gain_pool_snvs(rng, "g42_late", 6, [4, 2, 1], [0.45, 0.4, 0.15]),
        ]
    )
    pools = pd.DataFrame(
        {
            "pool_id": ["g21_early", "g21_late", "g42_early", "g42_late"],
            "major": [2, 2, 4, 4],
            "minor": [1, 1, 2, 2],
        }
    )
    snv_path, pools_path, out = tmp_path / "snv.tsv", tmp_path / "pools.tsv", tmp_path / "o.tsv"
    snv.to_csv(snv_path, sep="\t", index=False)
    pools.to_csv(pools_path, sep="\t", index=False)
    mp.run_r(snv_path, pools_path, purity=0.8, sex="female", out=out, n_boot=30)
    t = pd.read_csv(out, sep="\t").set_index("pool_id")
    assert (t["r_error"].fillna("") == "").all()
    for pid in t.index:  # the interval brackets the estimate, inside [0, 1]
        r = t.loc[pid]
        assert 0.0 <= r["time_lo"] <= r["time"] <= r["time_up"] <= 1.0, pid
    early, late = t.loc["g21_early"], t.loc["g21_late"]
    assert early["time"] < 0.4 and late["time"] > 0.6
    assert early["time_up"] < late["time_lo"]  # clearly separated, not just ordered
    early, late = t.loc["g42_early"], t.loc["g42_late"]
    assert early["time"] < late["time"] - 0.3  # first of the two duplications
    for r in (early, late):  # 4:2 has a second duplication, also bracketed
        assert 0.0 <= r["time_2nd_lo"] <= r["time_2nd"] <= r["time_2nd_up"] <= 1.0
    assert early["time_2nd"] < late["time_2nd"] - 0.3


def _selected(names: list[str]) -> pd.DataFrame:
    return pd.DataFrame(
        {
            "name": names,
            "barcode16": [f"{n}-01A" for n in names],
            "purity": 0.8,
            "ploidy": 3.0,
            "cancer_type": "BRCA",
            "sex": "XX",
            "n_snv": 100,
        }
    )


def _run_inputs(tmp_path: Path, depths: dict[str, int]):  # type: ignore[no-untyped-def]
    a = _arm("1q")
    names = list(depths)
    seg_dir = tmp_path / "segments"
    seg_dir.mkdir()
    snv_frames = []
    for n, depth in depths.items():
        (seg_dir / f"{n}.segments.txt").write_text(
            f"sample\tchr\tstartpos\tendpos\tnMajor\tnMinor\n{n}\t1\t{a.start}\t{a.end}\t2\t2\n"
        )
        f = _snvs("1", list(range(a.start + 1, a.start + 41)), depth=depth, alt=depth // 3)
        f["barcode16"] = f"{n}-01A"
        snv_frames.append(f)
    return _selected(names), pd.concat(snv_frames), seg_dir


def test_run_all_skips_low_reads_resumes_and_cleans_stale(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    selected, snvs, seg_dir = _run_inputs(
        tmp_path, {"TCGA-AA-0001": 60, "TCGA-AA-0002": 4, "TCGA-AA-0003": 60}
    )
    calls: list[str] = []

    def fake_r(
        snv: Path, pools: Path, purity: float, sex: str, out: Path, n_boot: int = mp.N_BOOT
    ) -> None:
        name = out.name.split(".")[0]
        calls.append(name)
        assert n_boot == 200
        if name == "TCGA-AA-0003":
            raise mp.ToolError("boom")
        p = pd.read_csv(pools, sep="\t")
        pd.DataFrame(
            {
                "pool_id": p["pool_id"],
                "n_snv": 40,
                "n_clonal_snv": 40,
                "time": 0.5,
                "time_lo": 0.4,
                "time_up": 0.6,
            }
        ).to_csv(out, sep="\t", index=False)

    monkeypatch.setattr(mp, "run_r", fake_r)
    out_dir = tmp_path / "out"
    s = mp.run_all(selected, snvs, seg_dir, out_dir)
    assert s["selected"] == 3 and s["run"] == 1 and s["failed"] == 1
    assert list(s["skipped_low_reads_per_clonal_copy"]) == ["TCGA-AA-0002"]
    assert (out_dir / "TCGA-AA-0001.tsv").exists()
    assert not (out_dir / "TCGA-AA-0002.tsv").exists()
    assert not (out_dir / "TCGA-AA-0003.tsv").exists()
    table = pd.read_csv(out_dir / "TCGA-AA-0001.tsv", sep="\t")
    assert {"pool_id", "kind", "arm", "major", "minor", "status", "time", "time_2nd"} <= set(
        table.columns
    )
    assert {"tumour_n_snv", "reads_per_clonal_copy"} <= set(table.columns)
    stored = json.loads((out_dir / "mutation_timing_pooled_summary.json").read_text())
    assert stored["n_boot"] == 200

    before = len(calls)
    again = mp.run_all(selected, snvs, seg_dir, out_dir)
    assert again["skipped_existing"] == 1
    assert calls[before:] == ["TCGA-AA-0003"]  # only the failed tumour retried

    (out_dir / "TCGA-AA-0001.tsv").write_text("")  # crash leftovers are not results
    (out_dir / "TCGA-AA-0009.tsv.part").write_text("partial")
    before = len(calls)
    mp.run_all(selected, snvs, seg_dir, out_dir)
    assert "TCGA-AA-0001" in calls[before:]
    assert (out_dir / "TCGA-AA-0001.tsv").stat().st_size > 0
    assert not (out_dir / "TCGA-AA-0009.tsv.part").exists()


def test_run_all_reruns_a_tumour_whose_inputs_changed(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    names = ["TCGA-AA-0001", "TCGA-AA-0002", "TCGA-AA-0003", "TCGA-AA-0004", "TCGA-AA-0005"]
    selected, snvs, seg_dir = _run_inputs(tmp_path, dict.fromkeys(names, 60))
    calls: list[str] = []

    def fake_r(
        snv: Path, pools: Path, purity: float, sex: str, out: Path, n_boot: int = mp.N_BOOT
    ) -> None:
        calls.append(out.name.split(".")[0])
        p = pd.read_csv(pools, sep="\t")
        pd.DataFrame({"pool_id": p["pool_id"], "time": purity}).to_csv(out, sep="\t", index=False)

    monkeypatch.setattr(mp, "run_r", fake_r)
    out_dir = tmp_path / "out"
    assert mp.run_all(selected, snvs, seg_dir, out_dir)["run"] == 5
    calls.clear()

    # 0001 purity, 0002 one SNV's reads, 0003 segments; 0004 unchanged; 0005 has no record
    selected.loc[selected["name"] == names[0], "purity"] = 0.6
    snvs = snvs.reset_index(drop=True)
    first = snvs.index[snvs["barcode16"] == f"{names[1]}-01A"][0]
    snvs.loc[first, "t_alt_count"] += 1
    seg = seg_dir / f"{names[2]}.segments.txt"
    seg.write_text(seg.read_text().replace("\t2\t2\n", "\t3\t2\n"))
    (out_dir / f"{names[4]}.inputs").unlink()
    s = mp.run_all(selected, snvs, seg_dir, out_dir)
    assert sorted(calls) == names[:3]
    assert s["rerun_inputs_changed"] == names[:3]
    assert s["kept_without_input_record"] == [names[4]]
    assert s["skipped_existing"] == 2 and s["result_files"] == 5
    new = pd.read_csv(out_dir / f"{names[0]}.tsv", sep="\t")["time"].dropna()
    old = pd.read_csv(out_dir / f"{names[0]}.tsv.old", sep="\t")["time"].dropna()
    assert set(new) == {0.6} and set(old) == {0.8}

    # A changed cut-off reruns every recorded tumour; one now under it leaves no old result behind.
    calls.clear()
    reg = REG.model_copy(update={"timing_min_reads_per_clonal_copy": 1000.0})
    monkeypatch.setattr(mp, "load_evolution_registry", lambda: reg)
    s = mp.run_all(selected, snvs, seg_dir, out_dir)
    assert s["rerun_inputs_changed"] == names[:4] and calls == []
    assert [p.name for p in out_dir.glob("*.tsv")] == [f"{names[4]}.tsv"]


def test_run_all_writes_status_table_without_r_when_no_pool_is_ok(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    selected, snvs, seg_dir = _run_inputs(tmp_path, {"TCGA-AA-0001": 60})
    snvs = snvs.head(5)  # far under 20 SNVs: nothing to time

    def boom(*a: object, **k: object) -> None:
        raise AssertionError("R must not be called")

    monkeypatch.setattr(mp, "run_r", boom)
    mp.run_all(selected, snvs, seg_dir, tmp_path / "out")
    t = pd.read_csv(tmp_path / "out" / "TCGA-AA-0001.tsv", sep="\t")
    assert (t["status"] != "ok").all() and t["time"].isna().all()


# ---- review fixes ------------------------------------------------------------------------------


def _x_and_y_snvs() -> tuple[pd.DataFrame, pd.DataFrame]:
    a = _arm("1q")
    seg = _seg([("1", a.start, a.end, 2, 2), ("X", 1, 10**8, 2, 2), ("Y", 1, 10**7, 2, 2)])
    snv = pd.concat(
        [
            _snvs("1", list(range(a.start + 1, a.start + 31))),
            _snvs("X", list(range(100, 125))),
            _snvs("Y", list(range(100, 115))),
        ]
    )
    return snv, seg


def test_sex_chromosomes_are_excluded_from_the_wgd_pool() -> None:
    snv, seg = _x_and_y_snvs()
    n_in = {}
    for sex in ("female", "male", None):
        units, _ = mp.build_pools(snv, seg, ARMS, REG, sex=sex)
        n_in[sex] = int(units[units["kind"] == "wgd"].iloc[0]["n_snv_input"])
    assert n_in["female"] == 55  # autosome 30 + X 25; chrY never
    assert n_in["male"] == 30
    assert n_in[None] == 30  # unknown sex excludes X, never defaults to female


def test_x_and_y_arms_are_sex_chr_excluded(monkeypatch: pytest.MonkeyPatch) -> None:
    from onca.annotation import Arm

    snv, seg = _x_and_y_snvs()
    xarms = [Arm("X", "p", 1, 60_000_000), Arm("X", "q", 60_000_001, 155_000_000)]
    yarm = [Arm("Y", "q", 1, 10_000_000)]
    for sex, expect_x in (
        ("female", "ok"),
        ("male", "sex_chr_excluded"),
        (None, "sex_chr_excluded"),
    ):
        units, _ = mp.build_pools(snv, seg, [*xarms, *yarm], REG, sex=sex)
        st = units.set_index("pool_id")["status"].to_dict()
        assert st["arm:Yq"] == "sex_chr_excluded"
        if expect_x == "sex_chr_excluded":
            assert st["arm:Xp"] == st["arm:Xq"] == "sex_chr_excluded"
        else:
            assert st["arm:Xp"] != "sex_chr_excluded"  # female X is judged like any arm


def test_unknown_sex_reaches_build_pools_as_none(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    selected, snvs, seg_dir = _run_inputs(tmp_path, {"TCGA-AA-0001": 60})
    seen: list[object] = []
    real = mp.build_pools

    def spy(*a: object, **k: object):  # type: ignore[no-untyped-def]
        seen.append(a[4] if len(a) > 4 else k.get("sex"))
        return real(*a, **k)  # type: ignore[arg-type]

    monkeypatch.setattr(mp, "build_pools", spy)
    monkeypatch.setattr(mp, "run_r", lambda *a, **k: (_ for _ in ()).throw(AssertionError))
    mp.run_all(selected.assign(sex=float("nan")), snvs.head(5), seg_dir, tmp_path / "o")
    mp.run_all(selected.assign(sex="XY"), snvs.head(5), seg_dir, tmp_path / "o2")
    assert seen == [None, "male"]


def test_nan_purity_and_unexpected_errors_are_recorded_not_raised(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    selected, snvs, seg_dir = _run_inputs(tmp_path, {"TCGA-AA-0001": 60, "TCGA-AA-0002": 60})
    selected.loc[0, "purity"] = float("nan")
    real = mp.build_pools

    def boom(*a: object, **k: object):  # type: ignore[no-untyped-def]
        raise KeyError("surprise")

    monkeypatch.setattr(mp, "build_pools", boom)
    s = mp.run_all(selected, snvs, seg_dir, tmp_path / "out")
    assert s["failed"] == 2 and s["run"] == 0
    assert "NaN" in s["failures"]["TCGA-AA-0001"]
    assert "KeyError" in s["failures"]["TCGA-AA-0002"]
    assert real is not None
    assert "n_clonal_snv" in s["field_notes"]
