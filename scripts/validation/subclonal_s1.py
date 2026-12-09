"""Check S1 (docs/validation/subclonal-checks.md): tune the subclonal cut-offs, then test them once.

Pre-registered and approved by Harry (approval_commit in src/onca/data/subclonal_checks.json).
Data: PhylogicNDT500 simulations (Dentro et al. 2021, CC BY 4.0), split into a tuning set and a
test set by docs/validation/subclonal_s1_split.json. Per simulation:

- SNVs from the simulation's MAF (>= 3 alt reads), joined to *every* segment; where copy number
  is subclonal the segment takes the row with the largest CCF (`dominant_segments`, Harry's
  choice), so no SNV is dropped for sitting in a subclonal region;
- the clone-test conversion (`convert.pyclone_table`), PyClone-VI through `backend.run_pyclone`,
  read by the shipped reading rules (`evidence.read_fit`, collapse guard included);
- purity and ploidy from the simulation's purity/ploidy table; nrpcc by `convert.nrpcc`;
- truth on the SNVs that entered each fit: truly clonal = no true cluster with CCF < 0.9 holding
  >= 2% of them; clear subclone = a true cluster with CCF < 0.9 holding >= 10%; true clonal
  fraction = share with true CCF >= 0.9.

Sweeps (3 seeded draws each; PyClone-VI seed 20261209 + draw):

- count: subsample to each SNV level at the simulation's own depth (skipped where it has fewer);
- depth: reads binomially thinned to each nrpcc level, SNVs with no alt read left dropped (the
  shipped filter), then 500 SNVs drawn; skipped where its own nrpcc is below the level (never
  inflated) or fewer than 500 SNVs remain. A depth case sits at its nominal level;
- joint (test set only): full count (capped at 10,000 by the shipped seeded draw), own depth,
  one fit with the shipped seed.

Subcommands: `tune` (tuning set only; chooses the cut-offs by the pre-registered rule and
writes them to ONCA_DATA_DIR/validation/subclonal_s1/tuning_choice.json), `test` (the test set,
once, only after the chosen cut-offs are committed in docs/methods-and-changes-log.md) and
`secondary` (held-out PCAWG tumours against the Dentro consensus; descriptive agreement only).
Fits and per-simulation rows are cached under ONCA_DATA_DIR, so a stopped run resumes.
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import math
import os
import subprocess
import sys
from collections.abc import Sequence
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from onca.config import data_dir
from onca.errors import ToolError
from onca.subclonal import backend
from onca.subclonal.checks import S1Spec, load_s1
from onca.subclonal.convert import nrpcc as nrpcc_of
from onca.subclonal.convert import pyclone_table
from onca.subclonal.evidence import CLONAL_CCF, FIT_CAP, read_fit
from scripts.validation.clone_test_sim import read_sim, sim_dir

REPO = Path(__file__).resolve().parents[2]
SPLIT = REPO / "docs" / "validation" / "subclonal_s1_split.json"
METHODS_LOG = "docs/methods-and-changes-log.md"
CLONAL_TRUTH_SHARE = 0.02
CLEAR_TRUTH_SHARE = 0.10
DEPTH_SWEEP_SNVS = 500
SWEEP_CODE = {"count": 1, "depth": 2, "joint": 3}
EPS = 1e-9


def out_root() -> Path:
    return data_dir() / "validation" / "subclonal_s1"


# --- inputs -------------------------------------------------------------------------------


def dominant_segments(seg: pd.DataFrame) -> pd.DataFrame:
    """Every segment once, in the shape `pyclone_table` reads.

    A segment with subclonal copy number has one row per state; the row with the largest CCF
    (the state carried by the most cells) is kept. Ties keep the first row in file order."""
    key = ["chromosome", "start", "end"]
    s = seg.reset_index(drop=True)
    s = s.assign(_order=np.arange(len(s))).sort_values(
        ["ccf", "_order"], ascending=[False, True], kind="stable"
    )
    s = s.drop_duplicates(key).sort_values("_order")
    return pd.DataFrame(
        {
            "chr": s["chromosome"].astype(str),
            "startpos": s["start"].astype(int),
            "endpos": s["end"].astype(int),
            "nMajor": s["major_cn"].astype(int),
            "nMinor": s["minor_cn"].astype(int),
        }
    ).reset_index(drop=True)


def thin_reads(
    alt: np.ndarray, ref: np.ndarray, factor: float, rng: np.random.Generator
) -> tuple[np.ndarray, np.ndarray]:
    """Keep each read independently with probability ``factor`` (binomial thinning)."""
    if not 0 < factor <= 1:
        raise ValueError(f"thinning factor must be in (0, 1], got {factor}")
    a = rng.binomial(np.asarray(alt, dtype=np.int64), factor)
    r = rng.binomial(np.asarray(ref, dtype=np.int64), factor)
    return a.astype(np.int64), r.astype(np.int64)


def load_sim(name: str) -> tuple[pd.DataFrame, float, float, pd.DataFrame]:
    """(PyClone-VI table, purity, ploidy, per-SNV truth with ``key``) for one simulation."""
    snvs, _clonal_only, purity, truth = read_sim(name)
    d = sim_dir()
    seg = pd.read_csv(d / "Segments" / f"{name}.segments.txt", sep="\t", index_col=False)
    pp = pd.read_csv(d / "PP_Table" / f"{name}.purity_ploidy_table.txt", sep="\t")
    table = pyclone_table(snvs, dominant_segments(seg), purity)
    return table, purity, float(pp["ploidy"].iloc[0]), truth


def snv_keys(mutation_ids: pd.Series) -> pd.Series:
    return mutation_ids.astype(str).str.rsplit(":", n=1).str[0]


def truth_of(keys: pd.Series, truth: pd.DataFrame) -> dict[str, Any]:
    """Truth over the SNVs that entered a fit (``keys`` as chr:pos)."""
    m = truth[truth["key"].isin(set(keys))].drop_duplicates("key")
    n = len(m)
    if n == 0:
        return {"n_truth": 0, "truly_clonal": False, "clear_subclone": False, "true_cf": np.nan}
    share = m.groupby("cluster").agg(k=("key", "size"), ccf=("ccf", "first"))
    share["share"] = share["k"] / n
    sub = share[share["ccf"] < CLONAL_CCF]
    return {
        "n_truth": n,
        "truly_clonal": not bool((sub["share"] >= CLONAL_TRUTH_SHARE - EPS).any()),
        "clear_subclone": bool((sub["share"] >= CLEAR_TRUTH_SHARE - EPS).any()),
        "true_cf": round(float((m["ccf"] >= CLONAL_CCF).mean()), 4),
    }


# --- running one simulation ----------------------------------------------------------------


def _fit_cached(table: pd.DataFrame, seed: int, path: Path) -> pd.DataFrame:
    if path.exists():
        return pd.read_csv(path, sep="\t")
    res = backend.run_pyclone(table, seed=seed)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".part")
    res.to_csv(tmp, sep="\t", index=False)
    tmp.replace(path)
    return res


def _cases(
    name: str, table: pd.DataFrame, purity: float, ploidy: float, plan: dict[str, Any]
) -> list[dict[str, Any]]:
    """The fits to run for one simulation: sub-tables with their sweep, level and draw."""
    num = int(name.rsplit("_", 1)[1])
    seed = int(plan["seed"])
    own = nrpcc_of(table, purity, ploidy)
    out: list[dict[str, Any]] = []
    for lv in plan.get("count", []):
        for d in range(int(plan["draws"])):
            base = {"sweep": "count", "level": int(lv), "draw": d, "own_nrpcc": own}
            if lv > len(table):
                out.append({**base, "status": "skipped", "skip": "fewer SNVs than the level"})
                continue
            rng = np.random.default_rng([seed, num, SWEEP_CODE["count"], int(lv), d])
            sub = table.sample(n=int(lv), random_state=int(rng.integers(2**31)))
            depth = nrpcc_of(sub, purity, ploidy)
            out.append({**base, "table": sub, "pyclone_seed": seed + d, "nrpcc": depth,
                        "nrpcc_measured": depth, "n_snvs": len(sub)})  # fmt: skip
    for lv in plan.get("depth", []):
        for d in range(int(plan["draws"])):
            base = {"sweep": "depth", "level": int(lv), "draw": d, "own_nrpcc": own}
            if own < lv:
                out.append({**base, "status": "skipped", "skip": "own nrpcc below the level"})
                continue
            rng = np.random.default_rng([seed, num, SWEEP_CODE["depth"], int(lv), d])
            a, r = thin_reads(
                table["alt_counts"].to_numpy(), table["ref_counts"].to_numpy(), lv / own, rng
            )
            thin = table.assign(alt_counts=a, ref_counts=r)
            thin = thin[thin["alt_counts"] >= 1]
            if len(thin) < DEPTH_SWEEP_SNVS:
                out.append({**base, "status": "skipped", "skip": "under 500 SNVs after thinning"})
                continue
            sub = thin.sample(n=DEPTH_SWEEP_SNVS, random_state=int(rng.integers(2**31)))
            out.append({**base, "table": sub, "pyclone_seed": seed + d, "nrpcc": float(lv),
                        "nrpcc_measured": nrpcc_of(sub, purity, ploidy),
                        "n_snvs": len(sub)})  # fmt: skip
    if plan.get("joint"):
        sub = table
        if len(table) > FIT_CAP:
            sub = table.sample(n=FIT_CAP, random_state=backend.SEED)
        out.append({"sweep": "joint", "level": 0, "draw": 0, "own_nrpcc": own, "table": sub,
                    "pyclone_seed": backend.SEED, "nrpcc": own, "nrpcc_measured": own,
                    "n_snvs": len(table)})  # fmt: skip
    return out


def run_sim(name: str, set_name: str, plan: dict[str, Any], root: Path) -> list[dict[str, Any]]:
    """All cases for one simulation, one row per case and cluster-share option. Cached."""
    cache = root / "rows" / set_name / f"{name}.json"
    if cache.exists():
        rows: list[dict[str, Any]] = json.loads(cache.read_text(encoding="utf-8"))
        return rows
    table, purity, ploidy, truth = load_sim(name)
    rows = []
    for c in _cases(name, table, purity, ploidy, plan):
        base = {k: v for k, v in c.items() if k not in ("table", "pyclone_seed")}
        base = {"sim": name, "purity": purity, "ploidy": ploidy, **base}
        if c.get("status") == "skipped":
            rows += [{**base, "share": s} for s in plan["shares"]]
            continue
        path = root / "fits" / set_name / name / f"{c['sweep']}_{c['level']}_{c['draw']}.tsv"
        try:
            res = _fit_cached(c["table"], c["pyclone_seed"], path)
        except ToolError as exc:
            rows += [
                {**base, "share": s, "status": "failed", "error": str(exc)} for s in plan["shares"]
            ]
            continue
        tr = truth_of(snv_keys(res["mutation_id"]), truth)
        for s in plan["shares"]:
            answer, cf, _reason = read_fit(res, s)
            rows.append({**base, **tr, "share": s, "status": "fit", "n_fit": len(res),
                         "answer": answer, "clonal_fraction": cf})  # fmt: skip
    cache.parent.mkdir(parents=True, exist_ok=True)
    tmp = cache.with_suffix(".part")
    tmp.write_text(json.dumps(rows, default=float), encoding="utf-8")
    tmp.replace(cache)
    return rows


def run_set(
    names: list[str], set_name: str, plan: dict[str, Any], workers: int, root: Path
) -> pd.DataFrame:
    rows: list[dict[str, Any]] = []
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futs = {ex.submit(run_sim, n, set_name, plan, root): n for n in names}
        for i, fut in enumerate(as_completed(futs), 1):
            rows.extend(fut.result())
            print(f"[{dt.datetime.now():%H:%M:%S}] {i}/{len(names)} {futs[fut]}", flush=True)
    return pd.DataFrame(rows)


# --- marks ---------------------------------------------------------------------------------


def _mark(hits: pd.Series, bound: float, kind: str) -> dict[str, Any]:
    n = len(hits)
    value = float(hits.mean()) if n else None
    if value is None:
        passed = False
    elif kind == "max":
        passed = value <= bound + EPS
    else:
        passed = value >= bound - EPS
    return {"value": None if value is None else round(value, 4), "n": n, "passed": passed}


def _flag(rows: pd.DataFrame, col: str) -> pd.Series:
    return rows[col].fillna(False).astype(bool)


def marks_s1a_to_d(rows: pd.DataFrame, spec: S1Spec) -> dict[str, dict[str, Any]]:
    """S1a-S1d over fitted cases. S1a-S1c leave out cases the collapse guard refused; S1d is
    the share it refused."""
    fit = rows[rows["status"] == "fit"]
    ans = fit[fit["answer"] != "not_enough_data"]
    a = ans[_flag(ans, "truly_clonal")]
    b = ans[_flag(ans, "clear_subclone")]
    gap = (ans["clonal_fraction"].astype(float) - ans["true_cf"].astype(float)).abs()
    return {
        "s1a": _mark(a["answer"] == "yes", spec.s1a_max, "max"),
        "s1b": _mark(b["answer"] == "yes", spec.s1b_min, "min"),
        "s1c": _mark(gap <= spec.s1c_within + EPS, spec.s1c_share, "min"),
        "s1d": _mark(fit["answer"] == "not_enough_data", spec.s1d_max, "max"),
    }


def _meets(m: dict[str, dict[str, Any]]) -> bool:
    return all(v["passed"] for v in m.values())


def _share_rows(rows: pd.DataFrame, share: float) -> pd.DataFrame:
    return rows[np.isclose(rows["share"].astype(float), share)]


def _smallest_passing(rows: pd.DataFrame, grid: Sequence[int], spec: S1Spec) -> int | None:
    for lv in sorted(grid):
        if _meets(marks_s1a_to_d(rows[rows["level"] == lv], spec)):
            return int(lv)
    return None


def choose_cutoffs(tuning: pd.DataFrame, spec: S1Spec) -> dict[str, Any] | None:
    """The pre-registered rule on the tuning set.

    Per cluster-share option: minimum nrpcc = the smallest depth-sweep level meeting S1a-S1d;
    minimum SNVs = the smallest count-sweep level meeting S1a-S1d, scored on cases at or above
    that depth cut. The share with the lower minimum SNVs wins; on a tie, 5%. None when no
    share gives both."""
    found = []
    for share in spec.share_options:
        rows = _share_rows(tuning, share)
        min_nrpcc = _smallest_passing(rows[rows["sweep"] == "depth"], spec.nrpcc_grid, spec)
        if min_nrpcc is None:
            continue
        count = rows[(rows["sweep"] == "count") & (rows["nrpcc"].astype(float) >= min_nrpcc)]
        min_snvs = _smallest_passing(count, spec.snv_grid, spec)
        if min_snvs is None:
            continue
        found.append((min_snvs, -share, min_nrpcc, share))
    if not found:
        return None
    min_snvs, _, min_nrpcc, share = min(found)
    return {"min_snvs": min_snvs, "min_nrpcc": min_nrpcc, "cluster_share": share}


def tuning_table(tuning: pd.DataFrame, spec: S1Spec) -> list[dict[str, Any]]:
    """S1a-S1d per share, sweep and level (count sweep shown above that share's depth cut)."""
    out = []
    for share in spec.share_options:
        rows = _share_rows(tuning, share)
        depth = rows[rows["sweep"] == "depth"]
        cut = _smallest_passing(depth, spec.nrpcc_grid, spec)
        for sweep, grid in (("depth", spec.nrpcc_grid), ("count", spec.snv_grid)):
            part = rows[rows["sweep"] == sweep]
            if sweep == "count" and cut is not None:
                part = part[part["nrpcc"].astype(float) >= cut]
            for lv in grid:
                g = part[part["level"] == lv]
                m = marks_s1a_to_d(g, spec)
                out.append(
                    {
                        "share": share,
                        "sweep": sweep,
                        "level": lv,
                        "depth_cut_applied": cut if sweep == "count" else None,
                        "sims": int(g.loc[g["status"] == "fit", "sim"].nunique()),
                        "fits": int((g["status"] == "fit").sum()),
                        "failed": int((g["status"] == "failed").sum()),
                        "skipped": int((g["status"] == "skipped").sum()),
                        **{k: v["value"] for k, v in m.items()},
                        **{f"{k}_n": v["n"] for k, v in m.items()},
                        "meets": _meets(m),
                    }
                )
    return out


def _uncertainty(gap: pd.Series, spec: S1Spec) -> tuple[float | None, float]:
    """(80th-percentile gap, printed uncertainty): the mark's ±, or the measured interval
    rounded up to 0.01 if tighter (at least 0.01)."""
    if gap.empty:
        return None, spec.s1c_within
    q80 = float(gap.quantile(spec.s1c_share))
    up = max(0.01, math.ceil(q80 * 100 - EPS) / 100)
    return round(q80, 4), min(spec.s1c_within, up)


def score_marks(test: pd.DataFrame, cutoffs: dict[str, Any], spec: S1Spec) -> dict[str, Any]:
    """The marks on the test set at the tuned cut-offs, pooling the joint test and both sweeps.

    A case counts only above the gate (SNVs >= min_snvs and nrpcc >= min_nrpcc). S1e is the
    share of joint-test simulations that pass the whole gate (collapse guard included) and get
    a yes/no answer. Minimum data counts distinct simulations in S1a and S1b."""
    t = _share_rows(test, float(cutoffs["cluster_share"]))
    gate = (t["n_snvs"].astype(float) >= cutoffs["min_snvs"]) & (
        t["nrpcc"].astype(float) >= cutoffs["min_nrpcc"] - EPS
    )
    above = t[gate & (t["status"] == "fit")]
    m = marks_s1a_to_d(above, spec)
    joint = t[t["sweep"] == "joint"]
    jpass = gate[joint.index] & (joint["status"] == "fit")
    jpass &= joint["answer"].isin(["yes", "no"])
    m["s1e"] = _mark(jpass, spec.s1e_min, "min")
    ans = above[above["answer"] != "not_enough_data"]
    n_clonal = int(ans.loc[_flag(ans, "truly_clonal"), "sim"].nunique())
    n_sub = int(ans.loc[_flag(ans, "clear_subclone"), "sim"].nunique())
    enough = n_clonal >= spec.min_clonal_sims and n_sub >= spec.min_subclone_sims
    if not enough:
        verdict = "not enough data"
    elif all(v["passed"] for v in m.values()):
        verdict = "pass"
    else:
        verdict = "fail"
    gap = (ans["clonal_fraction"].astype(float) - ans["true_cf"].astype(float)).abs()
    q80, u = _uncertainty(gap, spec)
    by_sweep = {
        sw: marks_s1a_to_d(above[above["sweep"] == sw], spec) for sw in ("joint", "count", "depth")
    }
    return {
        **m,
        "n_clonal_sims": n_clonal,
        "n_subclone_sims": n_sub,
        "n_cases_above_gate": len(above),
        "n_failed_fits": int((t["status"] == "failed").sum()),
        "n_skipped": int((t["status"] == "skipped").sum()),
        "s1c_gap_q80": q80,
        "verdict": verdict,
        "uncertainty": u if verdict == "pass" else spec.s1c_within,
        "by_sweep": by_sweep,
    }


# --- one-time test set ---------------------------------------------------------------------


def open_test_set(root: Path, cutoffs: dict[str, Any]) -> None:
    """Record that the test set is opened with these cut-offs. A stopped run may resume with
    the same cut-offs; a finished run, or different cut-offs, is refused."""
    marker = root / "test_opened.json"
    if marker.exists():
        got = json.loads(marker.read_text(encoding="utf-8"))
        if got.get("finished"):
            raise ValueError(f"the test set was already run (finished {got['finished']})")
        if got["cutoffs"] != cutoffs:
            raise ValueError(f"the test set was opened with different cut-offs: {got['cutoffs']}")
        return
    root.mkdir(parents=True, exist_ok=True)
    marker.write_text(
        json.dumps({"cutoffs": cutoffs, "opened": dt.datetime.now().isoformat(), "finished": None})
        + "\n",
        encoding="utf-8",
    )


def close_test_set(root: Path) -> None:
    marker = root / "test_opened.json"
    got = json.loads(marker.read_text(encoding="utf-8"))
    got["finished"] = dt.datetime.now().isoformat()
    marker.write_text(json.dumps(got) + "\n", encoding="utf-8")


def cutoff_line(c: dict[str, Any]) -> str:
    return (
        f"S1 cut-offs (tuned): min_snvs {c['min_snvs']}, min_nrpcc {c['min_nrpcc']}, "
        f"cluster_share {c['cluster_share']}"
    )


def _committed_log() -> str:
    proc = subprocess.run(
        ["git", "show", f"HEAD:{METHODS_LOG}"],
        cwd=REPO,
        capture_output=True,
        text=True,
        check=True,
        encoding="utf-8",
    )
    return proc.stdout


# --- secondary: held-out PCAWG tumours (descriptive) ---------------------------------------

SECONDARY_N = 100
DENTRO_SUMMARY = "consensus_subclonal_reconstruction_v1.1_20181121_summary_table.txt.gz"
DENTRO_STRUCTURES = "consensus_subclonal_reconstruction_v1.1_20181121_structures.txt.gz"


def select_secondary(
    cohort: pd.DataFrame, summary: pd.DataFrame, clone_test: set[str], n: int, seed: int
) -> list[str]:
    """Seeded draw of held-out tumours: not grey-listed, in the consensus, not in the clone test."""
    c = cohort[~cohort["grey_listed"].astype(bool)]
    c = c[c["name"].isin(set(summary["samplename"])) & ~c["name"].isin(clone_test)]
    names = sorted(c["name"])
    rng = np.random.default_rng(seed)
    return sorted(rng.choice(names, size=min(n, len(names)), replace=False).tolist())


def run_secondary_one(
    name: str, purity: float, ploidy: float, cutoffs: dict[str, Any], root: Path
) -> dict[str, Any]:
    cohort_dir = data_dir() / "validation" / "pcawg" / "cohort"
    snvs = pd.read_parquet(cohort_dir / "pcawg_snvs.parquet", filters=[("barcode16", "==", name)])
    segs = pd.read_csv(cohort_dir / "segments" / f"{name}.segments.txt", sep="\t")
    table = pyclone_table(snvs, segs, purity)
    row: dict[str, Any] = {"name": name, "n_snvs": len(table), "purity": purity}
    if len(table) < cutoffs["min_snvs"]:
        return {**row, "answer": "not_enough_data", "refused": "few_snvs"}
    depth = nrpcc_of(table, purity, ploidy)
    row["nrpcc"] = round(depth, 2)
    if depth < cutoffs["min_nrpcc"]:
        return {**row, "answer": "not_enough_data", "refused": "low_depth"}
    sub = table.sample(n=FIT_CAP, random_state=backend.SEED) if len(table) > FIT_CAP else table
    try:
        res = _fit_cached(sub, backend.SEED, root / "secondary_fits" / f"{name}.tsv")
    except ToolError as exc:
        return {**row, "answer": "not_enough_data", "refused": f"fit failed: {exc}"}
    answer, cf, reason = read_fit(res, float(cutoffs["cluster_share"]))
    return {**row, "answer": answer, "clonal_fraction": cf, "refused": "collapse" if reason else ""}


def secondary_summary(
    rows: pd.DataFrame, summary: pd.DataFrame, structures: pd.DataFrame, share: float
) -> dict[str, Any]:
    st = structures.copy()
    st["share"] = st["n_snvs"] / st.groupby("samplename")["n_snvs"].transform("sum")
    sub = st[st["fraction_cancer_cells"] < CLONAL_CCF]
    ref = pd.DataFrame({"name": summary["samplename"], "ref_cf": summary["frac_clonal"]})
    ref["ref_any_subclone"] = ref["name"].isin(set(sub["samplename"]))
    ref["ref_subclone_at_share"] = ref["name"].isin(
        set(sub.loc[sub["share"] >= share - EPS, "samplename"])
    )
    m = rows.merge(ref, on="name", how="left")
    ans = m[m["answer"].isin(["yes", "no"])]
    yes = ans["answer"] == "yes"
    gap = (ans["clonal_fraction"].astype(float) - ans["ref_cf"].astype(float)).abs()

    def agree(col: str) -> dict[str, Any]:
        r = ans[col].astype(bool)
        return {
            "agreement": round(float((yes == r).mean()), 4) if len(ans) else None,
            "yes_when_ref_has_subclone": f"{int((yes & r).sum())}/{int(r.sum())}",
            "no_when_ref_has_none": f"{int((~yes & ~r).sum())}/{int((~r).sum())}",
        }

    return {
        "tumours": len(m),
        "answered": len(ans),
        "refused": m.loc[m["answer"] == "not_enough_data", "refused"].value_counts().to_dict(),
        "vs_any_consensus_subclone": agree("ref_any_subclone"),
        "vs_consensus_subclone_at_share": agree("ref_subclone_at_share"),
        "clonal_fraction_gap_median": round(float(gap.median()), 4) if len(gap) else None,
        "clonal_fraction_within_015": round(float((gap <= 0.15 + EPS).mean()), 4)
        if len(gap)
        else None,
    }


# --- command line --------------------------------------------------------------------------


def _refuse_unapproved(spec: S1Spec) -> bool:
    if spec.approval_commit is None:
        print(
            "refusing to run: check S1 (subclonal_checks.json) has no approval_commit; it must be "
            "approved before any simulation is fitted",
            file=sys.stderr,
        )
        return True
    return False


def _plan(spec: S1Spec, **kw: Any) -> dict[str, Any]:
    return {"seed": spec.seed, "draws": spec.draws, **kw}


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    t = sub.add_parser("tune", help="sweeps on the tuning set; choose the cut-offs")
    t.add_argument("--workers", type=int, default=4)
    t.add_argument("--limit", type=int, default=None, help="only the first N tuning sims (pilot)")
    x = sub.add_parser("test", help="the test set, once, at the committed cut-offs")
    x.add_argument("--workers", type=int, default=4)
    s = sub.add_parser("secondary", help="held-out PCAWG tumours vs the Dentro consensus")
    s.add_argument("--workers", type=int, default=4)
    a = ap.parse_args(argv)
    spec = load_s1()
    if _refuse_unapproved(spec):
        return 2
    for var in ("OMP_NUM_THREADS", "NUMBA_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
        os.environ.setdefault(var, "1")
    split = json.loads(SPLIT.read_text(encoding="utf-8"))
    root = out_root()
    if a.cmd == "tune":
        names = split["tuning"][: a.limit] if a.limit else split["tuning"]
        plan = _plan(spec, count=spec.snv_grid, depth=spec.nrpcc_grid, shares=spec.share_options)
        rows = run_set(names, "tuning", plan, a.workers, root)
        tag = "_pilot" if a.limit else ""
        rows.to_csv(root / f"tuning_rows{tag}.tsv", sep="\t", index=False)
        table = tuning_table(rows, spec)
        choice = choose_cutoffs(rows, spec)
        out = {"cutoffs": choice, "n_sims": len(names), "table": table}
        (root / f"tuning_choice{tag}.json").write_text(json.dumps(out, indent=1) + "\n")
        with pd.option_context("display.width", 250, "display.max_columns", 30):
            print(pd.DataFrame(table).to_string(index=False))
        print("chosen:", choice if choice is None else cutoff_line(choice))
        return 0
    choice_path = root / "tuning_choice.json"
    cutoffs = json.loads(choice_path.read_text(encoding="utf-8"))["cutoffs"]
    if cutoffs is None:
        print("no cut-offs met the marks on the tuning set: S1 stops here", file=sys.stderr)
        return 1
    if a.cmd == "test":
        if cutoff_line(cutoffs) not in _committed_log():
            print(
                f"refusing to open the test set: '{cutoff_line(cutoffs)}' is not in the "
                f"committed {METHODS_LOG}",
                file=sys.stderr,
            )
            return 2
        open_test_set(root, cutoffs)
        plan = _plan(
            spec,
            count=[cutoffs["min_snvs"]],
            depth=[cutoffs["min_nrpcc"]],
            joint=True,
            shares=[cutoffs["cluster_share"]],
        )
        rows = run_set(split["test"], "test", plan, a.workers, root)
        rows.to_csv(root / "test_rows.tsv", sep="\t", index=False)
        result = score_marks(rows, cutoffs, spec)
        result["cutoffs"] = cutoffs
        (root / "test_result.json").write_text(json.dumps(result, indent=1) + "\n")
        close_test_set(root)
        print(json.dumps(result, indent=1))
        return 0
    marker = root / "test_opened.json"
    if not marker.exists() or not json.loads(marker.read_text())["finished"]:
        print("run the test set before the secondary comparison", file=sys.stderr)
        return 1
    ref_dir = data_dir() / "validation" / "clone_test" / "ref"
    summary = pd.read_csv(ref_dir / DENTRO_SUMMARY, sep="\t")
    structures = pd.read_csv(ref_dir / DENTRO_STRUCTURES, sep="\t")
    cohort = pd.read_csv(
        data_dir() / "validation" / "pcawg" / "cohort" / "cohort.tsv", sep="\t", dtype={"name": str}
    )
    clone_sel = pd.read_csv(data_dir() / "validation" / "clone_test" / "selection.tsv", sep="\t")
    names = select_secondary(cohort, summary, set(clone_sel["name"]), SECONDARY_N, spec.seed)
    info = cohort.set_index("name")
    out_rows = []
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        futs = [
            ex.submit(
                run_secondary_one,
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
    res = secondary_summary(rows_df, summary, structures, float(cutoffs["cluster_share"]))
    (root / "secondary_result.json").write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps(res, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
