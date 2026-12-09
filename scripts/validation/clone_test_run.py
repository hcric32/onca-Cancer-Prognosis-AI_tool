"""Throwaway clone test (spec 2026-12-08 §5.3), step 2: run PyClone-VI on the selected tumours.

Settings fixed before any fit was run (2026-12-09):

- input: the open PCAWG cohort (validation/pcawg/cohort/), tumours from selection.tsv;
- mutations: autosomal single-base SNVs with >= 1 alt read, inside a consensus segment with total
  copy number >= 1; normal copy number 2; tumour content = the consensus purity;
- full fit: all such SNVs, capped at 10,000 by a seeded random draw;
- downsampled fits: 25, 50, 100, 200 and 500 SNVs, 5 seeded draws each;
- PyClone-VI 0.2.0: beta-binomial density, at most 10 clusters, 10 restarts, fixed seed;
- reading a fit: a cluster counts if it holds >= 5% of the SNVs and >= 2 SNVs; its cancer-cell
  fraction (CCF) is the mean cellular prevalence of its SNVs; a counted cluster is clonal if
  CCF >= 0.9; subclones = counted clusters with CCF < 0.9; clonal fraction = share of all SNVs in
  clonal clusters.

Run in the `clone` pixi environment. Writes validation/clone_test/fits/ and fits.tsv. Downloaded
inputs are read as data only.
"""

from __future__ import annotations

import argparse
import subprocess
import sys
import tempfile
from collections.abc import Sequence
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

from onca.config import data_dir

SEED = 20261209
FULL_CAP = 10_000
LEVELS = (25, 50, 100, 200, 500)
REPS = 5
MAX_CLUSTERS = 10
RESTARTS = 10
MIN_CLUSTER_SHARE = 0.05
MIN_CLUSTER_SNVS = 2
CLONAL_CCF = 0.9
AUTOSOMES = {str(i) for i in range(1, 23)}


def pyclone_input(snvs: pd.DataFrame, segs: pd.DataFrame, purity: float) -> pd.DataFrame:
    """Attach each eligible SNV to its consensus segment and shape PyClone-VI's input table."""
    s = snvs[
        snvs["chr"].astype(str).isin(AUTOSOMES)
        & (snvs["ref"].astype(str).str.len() == 1)
        & (snvs["alt"].astype(str).str.len() == 1)
        & (snvs["t_alt_count"] > 0)
    ].copy()
    s["chr"] = s["chr"].astype(str)
    g = segs.copy()
    g["chr"] = g["chr"].astype(str)
    rows = []
    for chrom, part in s.groupby("chr", observed=True):
        gs = g[g["chr"] == chrom].sort_values("startpos")
        if gs.empty:
            continue
        idx = np.searchsorted(gs["startpos"].to_numpy(), part["pos"].to_numpy(), side="right") - 1
        ok = idx >= 0
        hit = gs.iloc[np.clip(idx, 0, None)]
        ok &= part["pos"].to_numpy() <= hit["endpos"].to_numpy()
        p = part[ok].copy()
        h = hit[ok]
        p["major_cn"] = h["nMajor"].to_numpy()
        p["minor_cn"] = h["nMinor"].to_numpy()
        rows.append(p)
    if not rows:
        return pd.DataFrame()
    m = pd.concat(rows)
    m = m[(m["major_cn"] + m["minor_cn"]) >= 1].dropna(subset=["major_cn", "minor_cn"])
    return pd.DataFrame(
        {
            "mutation_id": m["chr"] + ":" + m["pos"].astype(str) + ":" + m["ref"].astype(str)
            + ">" + m["alt"].astype(str),
            "sample_id": "t",
            "ref_counts": m["t_ref_count"].astype(int),
            "alt_counts": m["t_alt_count"].astype(int),
            "major_cn": m["major_cn"].astype(int),
            "minor_cn": m["minor_cn"].astype(int),
            "normal_cn": 2,
            "tumour_content": purity,
        }
    ).drop_duplicates("mutation_id")  # fmt: skip


def summarise(res: pd.DataFrame) -> dict[str, float | int]:
    """Read one PyClone-VI result table by the fixed rules above."""
    n = len(res)
    cl = res.groupby("cluster_id").agg(
        k=("mutation_id", "size"), ccf=("cellular_prevalence", "mean")
    )
    counted = cl[(cl["k"] >= MIN_CLUSTER_SHARE * n) & (cl["k"] >= MIN_CLUSTER_SNVS)]
    sub = counted[counted["ccf"] < CLONAL_CCF].sort_values("k", ascending=False)
    clonal_k = int(counted.loc[counted["ccf"] >= CLONAL_CCF, "k"].sum())
    return {
        "n_snv_fit": n,
        "n_clusters_raw": len(cl),
        "n_clusters_counted": len(counted),
        "n_subclones": len(sub),
        "frac_clonal": round(clonal_k / n, 4) if n else float("nan"),
        "largest_subclone_ccf": round(float(sub["ccf"].iloc[0]), 4) if len(sub) else float("nan"),
        "subclone_ccfs": ";".join(f"{x:.3f}" for x in sub["ccf"]),
    }


def fit_one(table: pd.DataFrame, seed: int, out: Path) -> pd.DataFrame:
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as td:
        inp, h5 = Path(td) / "in.tsv", Path(td) / "fit.h5"
        table.to_csv(inp, sep="\t", index=False)
        base = ["pyclone-vi"]
        subprocess.run(
            [*base, "fit", "-i", str(inp), "-o", str(h5), "-c", str(MAX_CLUSTERS),
             "-d", "beta-binomial", "-r", str(RESTARTS), "--seed", str(seed)],
            check=True, capture_output=True,
        )  # fmt: skip
        subprocess.run(
            [*base, "write-results-file", "-i", str(h5), "-o", str(out)],
            check=True,
            capture_output=True,
        )
    return pd.read_csv(out, sep="\t")


def run_tumour(name: str, purity: float, root: Path) -> list[dict[str, object]]:
    cohort = root / "pcawg" / "cohort"
    snvs = pd.read_parquet(cohort / "pcawg_snvs.parquet", filters=[("barcode16", "==", name)])
    segs = pd.read_csv(cohort / "segments" / f"{name}.segments.txt", sep="\t")
    table = pyclone_input(snvs, segs, purity)
    fits_dir = root / "clone_test" / "fits" / name
    rng = np.random.default_rng(SEED)
    jobs = [("full", 0, min(len(table), FULL_CAP))]
    jobs += [(str(lv), r, lv) for lv in LEVELS for r in range(REPS) if lv < len(table)]
    rows = []
    for level, rep, k in jobs:
        sub = table.sample(n=k, random_state=int(rng.integers(2**31))) if k < len(table) else table
        res = fit_one(sub, SEED + rep, fits_dir / f"{level}_{rep}.tsv")
        rows.append(
            {"name": name, "level": level, "rep": rep, "n_eligible": len(table), **summarise(res)}
        )
    return rows


def main(argv: Sequence[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--only", nargs="*", help="aliquot names to run (default: whole selection)")
    a = p.parse_args(argv)
    root = data_dir() / "validation"
    sel = pd.read_csv(root / "clone_test" / "selection.tsv", sep="\t")
    if a.only:
        sel = sel[sel["name"].isin(a.only)]
    rows: list[dict[str, object]] = []
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        futs = {
            ex.submit(run_tumour, r.name, float(r.purity), root): r.name for r in sel.itertuples()
        }
        for f in as_completed(futs):
            got = f.result()
            rows.extend(got)
            print(f"done {futs[f]}: {len(got)} fits", flush=True)
    out = root / "clone_test" / ("fits_partial.tsv" if a.only else "fits.tsv")
    pd.DataFrame(rows).sort_values(["name", "level", "rep"]).to_csv(out, sep="\t", index=False)
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
