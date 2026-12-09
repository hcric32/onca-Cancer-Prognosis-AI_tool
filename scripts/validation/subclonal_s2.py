"""Check S2, presence only (docs/validation/subclonal-checks.md, approved section): choose the
cut-offs from the cached S1 tuning rows, then run the test set once.

Approved by Harry (``s2.approval_commit`` in src/onca/data/subclonal_checks.json). Everything
except the marks is S1's, unchanged, and is imported from `scripts/validation/subclonal_s1.py`:
pool, split, fixed method, subclonal copy-number rule, truth definitions, cases, sweeps, grids,
draws, seed, collapse guard, the joint test, the scoring helpers and the shipped reading rules
(`evidence.read_fit`, used inside `subclonal_s1.run_sim`).

Marks (test set, tuned cut-offs, cases above the gate, pooled as in S1):

- S2a: "yes" when truly clonal <= 10%, and the 95% Wilson upper bound <= 20%; the bound is
  computed on the joint test only (one fit per truly clonal simulation);
- S2b: "yes" with a clear subclone >= 80%;
- S2d: collapse-guard refusals <= 10%;
- S2e: joint-test simulations passing the whole gate >= 50%.

No clonal-fraction mark. Cut-off rule: S1's with S1c removed (point mark of S2a only; the Wilson
bound is not applied in tuning).

Subcommands: `tune` (reads ONCA_DATA_DIR/validation/subclonal_s1/tuning_rows.tsv as it is; no
fit), `pilot` (times the test plan on the first N *tuning* simulations; never the test set),
`test` (the test set, once, only after the chosen cut-offs are committed in
docs/methods-and-changes-log.md) and `secondary` (held-out PCAWG tumours against the Dentro
consensus; descriptive agreement only). Outputs go under ONCA_DATA_DIR/validation/subclonal_s2,
with their own one-time test marker.
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import math
import os
import sys
import time
from collections.abc import Sequence
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Any

import pandas as pd

from onca.config import data_dir
from onca.subclonal.checks import S1Spec, S2Spec, load_s1, load_s2
from scripts.validation import subclonal_s1 as s1

EPS = s1.EPS
METHODS_LOG = s1.METHODS_LOG


def out_root() -> Path:
    return data_dir() / "validation" / "subclonal_s2"


def read_tuning_rows() -> pd.DataFrame:
    """The cached S1 tuning rows, as they are."""
    return pd.read_csv(s1.out_root() / "tuning_rows.tsv", sep="\t")


# --- marks ---------------------------------------------------------------------------------


def wilson_upper(k: int, n: int, z: float = 1.96) -> float | None:
    """Upper end of the Wilson score interval for k successes in n trials (None when n = 0)."""
    if n <= 0:
        return None
    p = k / n
    z2 = z * z
    centre = p + z2 / (2 * n)
    half = z * math.sqrt(p * (1 - p) / n + z2 / (4 * n * n))
    return min(1.0, (centre + half) / (1 + z2 / n))


def _as_s1(spec: S2Spec, grids: S1Spec) -> S1Spec:
    """S1's spec with S2's bounds, so S1's scoring code scores S2a, S2b and S2d."""
    return grids.model_copy(
        update={"s1a_max": spec.s2a_max, "s1b_min": spec.s2b_min, "s1d_max": spec.s2d_max}
    )


def marks_s2(rows: pd.DataFrame, spec: S2Spec, grids: S1Spec) -> dict[str, dict[str, Any]]:
    """S2a (point only), S2b and S2d over fitted cases, by S1's scoring with S1c dropped."""
    m = s1.marks_s1a_to_d(rows, _as_s1(spec, grids))
    return {"s2a": m["s1a"], "s2b": m["s1b"], "s2d": m["s1d"]}


def _meets(m: dict[str, dict[str, Any]]) -> bool:
    return all(v["passed"] for v in m.values())


def _smallest_passing(
    rows: pd.DataFrame, grid: Sequence[int], spec: S2Spec, grids: S1Spec
) -> int | None:
    for lv in sorted(grid):
        if _meets(marks_s2(rows[rows["level"] == lv], spec, grids)):
            return int(lv)
    return None


def choose_cutoffs_s2(
    tuning: pd.DataFrame, spec: S2Spec, grids: S1Spec | None = None
) -> dict[str, Any] | None:
    """S1's rule with S1c removed, on the tuning rows.

    Per share option: minimum nrpcc = the smallest depth-sweep level meeting S2a (point mark),
    S2b and S2d; minimum SNVs = the smallest count-sweep level meeting them, scored on cases at
    or above that depth cut. The share with the lower minimum SNVs wins; ties go to 5%. None
    when no share gives both."""
    g = grids or load_s1()
    found = []
    for share in g.share_options:
        rows = s1._share_rows(tuning, share)
        min_nrpcc = _smallest_passing(rows[rows["sweep"] == "depth"], g.nrpcc_grid, spec, g)
        if min_nrpcc is None:
            continue
        count = rows[(rows["sweep"] == "count") & (rows["nrpcc"].astype(float) >= min_nrpcc)]
        min_snvs = _smallest_passing(count, g.snv_grid, spec, g)
        if min_snvs is None:
            continue
        found.append((min_snvs, -share, min_nrpcc, share))
    if not found:
        return None
    min_snvs, _, min_nrpcc, share = min(found)
    return {"min_snvs": min_snvs, "min_nrpcc": min_nrpcc, "cluster_share": share}


def tuning_table_s2(tuning: pd.DataFrame, spec: S2Spec, grids: S1Spec) -> list[dict[str, Any]]:
    """S2a (point), S2b and S2d per share, sweep and level (count sweep above the depth cut)."""
    out = []
    for share in grids.share_options:
        rows = s1._share_rows(tuning, share)
        cut = _smallest_passing(rows[rows["sweep"] == "depth"], grids.nrpcc_grid, spec, grids)
        for sweep, grid in (("depth", grids.nrpcc_grid), ("count", grids.snv_grid)):
            part = rows[rows["sweep"] == sweep]
            if sweep == "count" and cut is not None:
                part = part[part["nrpcc"].astype(float) >= cut]
            for lv in grid:
                g = part[part["level"] == lv]
                m = marks_s2(g, spec, grids)
                out.append(
                    {
                        "share": share,
                        "sweep": sweep,
                        "level": lv,
                        "depth_cut_applied": cut if sweep == "count" else None,
                        "sims": int(g.loc[g["status"] == "fit", "sim"].nunique()),
                        "fits": int((g["status"] == "fit").sum()),
                        **{k: v["value"] for k, v in m.items()},
                        **{f"{k}_n": v["n"] for k, v in m.items()},
                        "meets": _meets(m),
                    }
                )
    return out


def score_marks_s2(
    test: pd.DataFrame, cutoffs: dict[str, Any], spec: S2Spec, grids: S1Spec | None = None
) -> dict[str, Any]:
    """The S2 marks on the test set at the tuned cut-offs (joint test and both sweeps pooled).

    A case counts only above the gate (SNVs >= min_snvs and nrpcc >= min_nrpcc). S2a passes on
    its pooled point mark AND the Wilson upper bound over joint-test fits of truly clonal
    simulations that are above the gate and answered (one fit per simulation). S2e and minimum
    data as in S1."""
    g = grids or load_s1()
    t = s1._share_rows(test, float(cutoffs["cluster_share"]))
    gate = (t["n_snvs"].astype(float) >= cutoffs["min_snvs"]) & (
        t["nrpcc"].astype(float) >= cutoffs["min_nrpcc"] - EPS
    )
    above = t[gate & (t["status"] == "fit")]
    m = marks_s2(above, spec, g)
    ans = above[above["answer"] != "not_enough_data"]
    jc = ans[(ans["sweep"] == "joint") & s1._flag(ans, "truly_clonal")].drop_duplicates("sim")
    k, n = int((jc["answer"] == "yes").sum()), len(jc)
    upper = wilson_upper(k, n, spec.s2a_wilson_z)
    wilson_ok = upper is not None and upper <= spec.s2a_wilson_upper_max + EPS
    point_ok = bool(m["s2a"]["passed"])
    m["s2a"] = {
        **m["s2a"],
        "point_passed": point_ok,
        "joint_k": k,
        "joint_n": n,
        "wilson_upper": None if upper is None else round(upper, 4),
        "wilson_passed": wilson_ok,
        "passed": point_ok and wilson_ok,
    }
    joint = t[t["sweep"] == "joint"]
    jpass = gate[joint.index] & (joint["status"] == "fit")
    jpass &= joint["answer"].isin(["yes", "no"])
    m["s2e"] = s1._mark(jpass, spec.s2e_min, "min")
    n_clonal = int(ans.loc[s1._flag(ans, "truly_clonal"), "sim"].nunique())
    n_sub = int(ans.loc[s1._flag(ans, "clear_subclone"), "sim"].nunique())
    enough = n_clonal >= spec.min_clonal_sims and n_sub >= spec.min_subclone_sims
    if not enough:
        verdict = "not enough data"
    elif all(v["passed"] for v in m.values()):
        verdict = "pass"
    else:
        verdict = "fail"
    signed = ans["clonal_fraction"].astype(float) - ans["true_cf"].astype(float)
    return {
        **m,
        "n_clonal_sims": n_clonal,
        "n_subclone_sims": n_sub,
        "n_cases_above_gate": len(above),
        "n_failed_fits": int((t["status"] == "failed").sum()),
        "n_skipped": int((t["status"] == "skipped").sum()),
        "verdict": verdict,
        "by_sweep": {
            sw: marks_s2(above[above["sweep"] == sw], spec, g) for sw in ("joint", "count", "depth")
        },
        "clonal_fraction_signed_gap_descriptive_only": {
            "mean": round(float(signed.mean()), 4) if len(signed) else None,
            "median": round(float(signed.median()), 4) if len(signed) else None,
            "n": len(signed),
        },
    }


# --- one-time test set ---------------------------------------------------------------------


def cutoff_line(c: dict[str, Any] | None) -> str:
    if c is None:
        return "S2 cut-offs (tuned): none met"
    return (
        f"S2 cut-offs (tuned): min_snvs {c['min_snvs']}, min_nrpcc {c['min_nrpcc']}, "
        f"cluster_share {c['cluster_share']}"
    )


def _committed_log() -> str:
    return s1._committed_log()


def _test_plan(grids: S1Spec, cutoffs: dict[str, Any]) -> dict[str, Any]:
    """S1's test plan: the joint test plus both sweeps at the tuned values."""
    return s1._plan(
        grids,
        count=[cutoffs["min_snvs"]],
        depth=[cutoffs["min_nrpcc"]],
        joint=True,
        shares=[cutoffs["cluster_share"]],
    )


# --- command line --------------------------------------------------------------------------


def _refuse_unapproved(spec: S2Spec) -> bool:
    if spec.approval_commit is None:
        print(
            "refusing to run: check S2 (subclonal_checks.json, s2) has no approval_commit; it "
            "must be approved before it is run",
            file=sys.stderr,
        )
        return True
    return False


def _tune(grids: S1Spec, spec: S2Spec, split: dict[str, Any], root: Path) -> int:
    rows = read_tuning_rows()
    sims = set(rows["sim"])
    if sims != set(split["tuning"]):
        print(
            f"refusing: the cached S1 tuning rows hold {len(sims)} simulations, not the "
            f"{len(split['tuning'])} tuning simulations of the split",
            file=sys.stderr,
        )
        return 1
    table = tuning_table_s2(rows, spec, grids)
    choice = choose_cutoffs_s2(rows, spec, grids)
    root.mkdir(parents=True, exist_ok=True)
    out = {"cutoffs": choice, "n_sims": len(sims), "n_rows": len(rows), "table": table}
    (root / "tuning_choice.json").write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
    with pd.option_context("display.width", 250, "display.max_columns", 30):
        print(pd.DataFrame(table).to_string(index=False))
    print(cutoff_line(choice))
    return 0


def _secondary(spec: S2Spec, grids: S1Spec, cutoffs: dict[str, Any], root: Path, w: int) -> int:
    marker = root / "test_opened.json"
    if not marker.exists() or not json.loads(marker.read_text(encoding="utf-8"))["finished"]:
        print("run the test set before the secondary comparison", file=sys.stderr)
        return 1
    ref_dir = data_dir() / "validation" / "clone_test" / "ref"
    summary = pd.read_csv(ref_dir / s1.DENTRO_SUMMARY, sep="\t")
    structures = pd.read_csv(ref_dir / s1.DENTRO_STRUCTURES, sep="\t")
    cohort = pd.read_csv(
        data_dir() / "validation" / "pcawg" / "cohort" / "cohort.tsv", sep="\t", dtype={"name": str}
    )
    clone_sel = pd.read_csv(data_dir() / "validation" / "clone_test" / "selection.tsv", sep="\t")
    names = s1.select_secondary(cohort, summary, set(clone_sel["name"]), s1.SECONDARY_N, grids.seed)
    info = cohort.set_index("name")
    out_rows = []
    with ProcessPoolExecutor(max_workers=w) as ex:
        futs = [
            ex.submit(
                s1.run_secondary_one,
                n,
                float(info.at[n, "purity"]),
                float(info.at[n, "ploidy"]),
                cutoffs,
                root,
            )
            for n in names
        ]
        for i, fut in enumerate(as_completed(futs), 1):
            out_rows.append(fut.result())
            print(f"[{dt.datetime.now():%H:%M:%S}] secondary {i}/{len(names)}", flush=True)
    rows_df = pd.DataFrame(out_rows).sort_values("name")
    rows_df.to_csv(root / "secondary_rows.tsv", sep="\t", index=False)
    res = s1.secondary_summary(rows_df, summary, structures, float(cutoffs["cluster_share"]))
    res = {"descriptive_only": "agreement with the Dentro consensus, not accuracy", **res}
    (root / "secondary_result.json").write_text(json.dumps(res, indent=1) + "\n", encoding="utf-8")
    print(json.dumps(res, indent=1))
    return 0


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("tune", help="choose the S2 cut-offs from the cached S1 tuning rows")
    p = sub.add_parser("pilot", help="time the test plan on the first N tuning simulations")
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--limit", type=int, default=8)
    x = sub.add_parser("test", help="the test set, once, at the committed S2 cut-offs")
    x.add_argument("--workers", type=int, default=4)
    s = sub.add_parser("secondary", help="held-out PCAWG tumours vs the Dentro consensus")
    s.add_argument("--workers", type=int, default=4)
    a = ap.parse_args(argv)
    spec = load_s2()
    if _refuse_unapproved(spec):
        return 2
    grids = load_s1()
    for var in ("OMP_NUM_THREADS", "NUMBA_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
        os.environ.setdefault(var, "1")
    split = json.loads(s1.SPLIT.read_text(encoding="utf-8"))
    root = out_root()
    if a.cmd == "tune":
        return _tune(grids, spec, split, root)
    choice_path = root / "tuning_choice.json"
    if not choice_path.exists():
        print("run `tune` first", file=sys.stderr)
        return 1
    cutoffs = json.loads(choice_path.read_text(encoding="utf-8"))["cutoffs"]
    if cutoffs is None:
        print("no cut-offs met the S2 marks on the tuning set: S2 stops here", file=sys.stderr)
        return 1
    if a.cmd == "pilot":
        names = split["tuning"][: a.limit]
        start = time.monotonic()
        s1.run_set(names, "pilot_tuning", _test_plan(grids, cutoffs), a.workers, root)
        secs = time.monotonic() - start
        print(f"pilot: {len(names)} tuning sims, {a.workers} workers, {secs:.0f} s")
        return 0
    if a.cmd == "test":
        if cutoff_line(cutoffs) not in _committed_log():
            print(
                f"refusing to open the test set: '{cutoff_line(cutoffs)}' is not in the "
                f"committed {METHODS_LOG}",
                file=sys.stderr,
            )
            return 2
        s1.open_test_set(root, cutoffs)
        start = time.monotonic()
        rows = s1.run_set(split["test"], "test", _test_plan(grids, cutoffs), a.workers, root)
        rows.to_csv(root / "test_rows.tsv", sep="\t", index=False)
        result = score_marks_s2(rows, cutoffs, spec, grids)
        result["cutoffs"] = cutoffs
        result["run_seconds"] = round(time.monotonic() - start)
        (root / "test_result.json").write_text(json.dumps(result, indent=1) + "\n", "utf-8")
        s1.close_test_set(root)
        print(json.dumps(result, indent=1))
        return 0
    return _secondary(spec, grids, cutoffs, root, a.workers)


if __name__ == "__main__":
    sys.exit(main())
