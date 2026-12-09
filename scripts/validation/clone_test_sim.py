"""Throwaway clone test (spec 2026-12-08 §5.3), step 4: simulated tumours with per-mutation truth.

Data: PhylogicNDT500 simulations (Dentro et al. 2021; Mendeley by4gbgr9gd v2, CC BY 4.0,
`training_PhylogicNDT500_simulations_12_16.tar.gz`, sha256 09df91525c5e...), text folders
extracted to validation/clone_test/sim/x/ (the >= 3 alt read sets, never the `_all` folders).

Settings fixed before any simulation was fitted (2026-12-09):

- 20 simulations: 4 at each true cluster count 1-5 (`number_of_clusters.txt`), seeded draw;
- mutations: the simulation's MAF with read counts, then the same filters and PyClone-VI settings
  as the real tumours (`clone_test_run`); only segments with clonal copy number (every row of the
  segment has ccf 1) are used, so mutations in subclonal copy number segments are left out;
- the same full fit and downsampling (25-500 SNVs, 5 draws) and the same cluster reading;
- truth: a mutation is clonal if its true cluster's CCF >= 0.9; true subclones are clusters with
  CCF < 0.9 counted over the mutations that entered the fit;
- per fit, per mutation: clonal/subclonal accuracy (fit side: the mutation's cluster mean CCF
  >= 0.9, no cluster-size rule) and the adjusted Rand index of fit clusters against true clusters.

Run in the `clone` environment with PYTHONPATH=. Writes validation/clone_test/sim_fits.tsv,
sim_by_level.tsv and prints the level table.
"""

from __future__ import annotations

import argparse
import sys
from collections.abc import Sequence
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import comb

from onca.config import data_dir
from scripts.validation.clone_test_run import (
    CLONAL_CCF,
    FULL_CAP,
    LEVELS,
    MIN_CLUSTER_SHARE,
    MIN_CLUSTER_SNVS,
    REPS,
    SEED,
    fit_one,
    pyclone_input,
    summarise,
)

PER_COUNT = 4
LEVEL_ORDER = [str(x) for x in LEVELS] + ["full"]


def sim_dir() -> Path:
    return data_dir() / "validation" / "clone_test" / "sim" / "x"


def choose(n_clusters: pd.DataFrame, seed: int = SEED) -> list[str]:
    rng = np.random.default_rng(seed)
    out: list[str] = []
    for k in sorted(n_clusters["clusters"].unique()):
        names = sorted(n_clusters.loc[n_clusters["clusters"] == k, "sample"])
        out += list(rng.choice(names, size=min(PER_COUNT, len(names)), replace=False))
    return out


def clonal_segments(seg: pd.DataFrame) -> pd.DataFrame:
    """Keep segments whose every row has ccf 1, in the shape `pyclone_input` reads."""
    key = ["chromosome", "start", "end"]
    ok = seg.groupby(key)["ccf"].transform(lambda s: bool((s == 1).all()))
    s = seg[ok.astype(bool)].drop_duplicates(key)
    return pd.DataFrame(
        {
            "chr": s["chromosome"].astype(str),
            "startpos": s["start"].astype(int),
            "endpos": s["end"].astype(int),
            "nMajor": s["major_cn"].astype(int),
            "nMinor": s["minor_cn"].astype(int),
        }
    )


def read_sim(name: str) -> tuple[pd.DataFrame, pd.DataFrame, float, pd.DataFrame]:
    d = sim_dir()
    maf = pd.read_csv(d / "Mafs_Real_Info" / f"{name}.truth_vals.maf.tsv", sep="\t")
    snvs = pd.DataFrame(
        {
            "chr": maf["Chromosome"].astype(str),
            "pos": maf["Start_position"].astype(int),
            "ref": maf["Reference_Allele"].astype(str),
            "alt": maf["Tumor_Seq_Allele2"].astype(str),
            "t_ref_count": maf["t_ref_count"].astype(int),
            "t_alt_count": maf["t_alt_count"].astype(int),
        }
    )
    seg = pd.read_csv(d / "Segments" / f"{name}.segments.txt", sep="\t", index_col=False)
    pp = pd.read_csv(d / "PP_Table" / f"{name}.purity_ploidy_table.txt", sep="\t")
    assign = pd.read_csv(d / "Mut_Assign" / f"{name}.mutation_assignments.txt", sep="\t")
    struct = pd.read_csv(d / "Subclonal_Structure" / f"{name}.subclonal_structure.txt", sep="\t")
    truth = assign.merge(struct[["cluster", "ccf"]], on="cluster", how="left")
    truth["key"] = truth["chr"].astype(str) + ":" + truth["pos"].astype(str)
    return snvs, clonal_segments(seg), float(pp["purity"].iloc[0]), truth


def ari(a: Sequence[object], b: Sequence[object]) -> float:
    """Adjusted Rand index (Hubert & Arabie 1985) from the contingency table."""
    t = pd.crosstab(pd.Series(list(a)), pd.Series(list(b))).to_numpy()
    n = t.sum()
    s_ij = comb(t, 2).sum()
    s_a = comb(t.sum(axis=1), 2).sum()
    s_b = comb(t.sum(axis=0), 2).sum()
    expected = s_a * s_b / comb(n, 2) if n > 1 else 0.0
    top = 0.5 * (s_a + s_b) - expected
    return float((s_ij - expected) / top) if top else 1.0


def truth_summary(t: pd.DataFrame) -> dict[str, float | int]:
    n = len(t)
    cl = t.groupby("cluster").agg(k=("key", "size"), ccf=("ccf", "first"))
    counted = cl[(cl["k"] >= MIN_CLUSTER_SHARE * n) & (cl["k"] >= MIN_CLUSTER_SNVS)]
    sub = counted[counted["ccf"] < CLONAL_CCF]
    return {
        "true_n_subclones_all": int((cl["ccf"] < CLONAL_CCF).sum()),
        "true_n_subclones": len(sub),
        "true_frac_clonal": round(float((t["ccf"] >= CLONAL_CCF).mean()), 4),
    }


def score(res: pd.DataFrame, truth: pd.DataFrame) -> dict[str, float | int]:
    r = res.copy()
    r["key"] = r["mutation_id"].str.rsplit(":", n=1).str[0]
    ccf = r.groupby("cluster_id")["cellular_prevalence"].transform("mean")
    r["fit_clonal"] = ccf >= CLONAL_CCF
    m = r.merge(truth[["key", "cluster", "ccf"]], on="key", how="inner")
    true_clonal = m["ccf"] >= CLONAL_CCF
    sub_true = ~true_clonal
    return {
        **truth_summary(truth[truth["key"].isin(r["key"])]),
        "n_scored": len(m),
        "clonal_call_accuracy": round(float((m["fit_clonal"] == true_clonal).mean()), 4),
        "subclonal_recall": round(float((~m.loc[sub_true, "fit_clonal"]).mean()), 4)
        if sub_true.any()
        else float("nan"),
        "ari": round(ari(m["cluster_id"], m["cluster"]), 4),
    }


def run_sim(name: str, root: Path) -> list[dict[str, object]]:
    snvs, segs, purity, truth = read_sim(name)
    table = pyclone_input(snvs, segs, purity)
    rng = np.random.default_rng(SEED)
    jobs = [("full", 0, min(len(table), FULL_CAP))]
    jobs += [(str(lv), r, lv) for lv in LEVELS for r in range(REPS) if lv < len(table)]
    rows = []
    for level, rep, k in jobs:
        sub = table.sample(n=k, random_state=int(rng.integers(2**31))) if k < len(table) else table
        res = fit_one(sub, SEED + rep, root / "sim_fits" / name / f"{level}_{rep}.tsv")
        base = {"name": name, "level": level, "rep": rep, "purity": purity}
        rows.append({**base, "n_eligible": len(table), **summarise(res), **score(res, truth)})
    return rows


def by_level(f: pd.DataFrame) -> pd.DataFrame:
    def q(s: pd.Series) -> str:
        s = s.dropna()
        return f"{s.median():.3f} ({s.quantile(0.25):.3f}-{s.quantile(0.75):.3f})"

    rows = []
    for lv in LEVEL_ORDER:
        g = f[f["level"].astype(str) == lv]
        if g.empty:
            continue
        has = g["true_n_subclones"] > 0
        rows.append(
            {
                "level": lv,
                "fits": len(g),
                "subclones_exact": f"{(g['n_subclones'] == g['true_n_subclones']).mean():.0%}",
                "within1": f"{((g['n_subclones'] - g['true_n_subclones']).abs() <= 1).mean():.0%}",
                "found_when_true_has_one": f"{(g.loc[has, 'n_subclones'] > 0).mean():.0%}",
                "none_when_true_none": f"{(g.loc[~has, 'n_subclones'] == 0).mean():.0%}",
                "frac_clonal_absdiff": q((g["frac_clonal"] - g["true_frac_clonal"]).abs()),
                "clonal_call_accuracy": q(g["clonal_call_accuracy"]),
                "subclonal_recall": q(g["subclonal_recall"]),
                "ari": q(g["ari"]),
            }
        )
    return pd.DataFrame(rows)


def main(argv: Sequence[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--only", nargs="*")
    a = p.parse_args(argv)
    root = data_dir() / "validation" / "clone_test"
    names = a.only or choose(pd.read_csv(sim_dir() / "number_of_clusters.txt", sep="\t"))
    print("simulations:", " ".join(names), flush=True)
    rows: list[dict[str, object]] = []
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        futs = {ex.submit(run_sim, n, root): n for n in names}
        for fut in as_completed(futs):
            rows.extend(fut.result())
            print(f"done {futs[fut]}", flush=True)
    fits = pd.DataFrame(rows).sort_values(["name", "level", "rep"])
    tag = "_partial" if a.only else ""
    fits.to_csv(root / f"sim_fits{tag}.tsv", sep="\t", index=False)
    lv = by_level(fits)
    lv.to_csv(root / f"sim_by_level{tag}.tsv", sep="\t", index=False)
    with pd.option_context("display.width", 250, "display.max_columns", 20):
        print(lv.to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
