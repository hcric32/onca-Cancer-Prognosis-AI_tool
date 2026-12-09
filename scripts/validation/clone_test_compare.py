"""Throwaway clone test (spec 2026-12-08 §5.3), step 3: compare the PyClone-VI fits with Dentro.

Reference: the PCAWG consensus (Dentro et al. 2021, open v1.1_20181121 summary and structures).
Per tumour, the consensus subclones are its clusters with cancer-cell fraction < 0.9 (the same
cut as the fits) and its clonal fraction is the summary table's `frac_clonal`. Exploration only:
no pass mark (spec §5.3). Writes validation/clone_test/compare_by_tumour.tsv and
compare_by_level.tsv and prints the level table.
"""

from __future__ import annotations

import sys
from collections.abc import Sequence

import numpy as np
import pandas as pd

from onca.config import data_dir
from scripts.validation.clone_test_run import CLONAL_CCF, LEVELS
from scripts.validation.clone_test_select import DENTRO_SUMMARY

STRUCTURES = "consensus_subclonal_reconstruction_v1.1_20181121_structures.txt.gz"
LEVEL_ORDER = [str(x) for x in LEVELS] + ["full"]


def dentro_reference(summary: pd.DataFrame, structures: pd.DataFrame) -> pd.DataFrame:
    sub = structures[structures["fraction_cancer_cells"] < CLONAL_CCF]
    largest = (
        sub.sort_values("n_snvs", ascending=False)
        .groupby("samplename")
        .first()["fraction_cancer_cells"]
        .rename("ref_largest_subclone_ccf")
    )
    n_sub = sub.groupby("samplename").size().rename("ref_n_subclones")
    ref = summary.set_index("samplename")[["frac_clonal"]].rename(
        columns={"frac_clonal": "ref_frac_clonal"}
    )
    ref = ref.join(n_sub).join(largest)
    ref["ref_n_subclones"] = ref["ref_n_subclones"].fillna(0).astype(int)
    return ref.rename_axis("name").reset_index()


def by_tumour(fits: pd.DataFrame, ref: pd.DataFrame) -> pd.DataFrame:
    m = fits.merge(ref, on="name", how="left")
    m["subclones_exact"] = m["n_subclones"] == m["ref_n_subclones"]
    m["subclones_within1"] = (m["n_subclones"] - m["ref_n_subclones"]).abs() <= 1
    m["frac_clonal_absdiff"] = (m["frac_clonal"] - m["ref_frac_clonal"]).abs()
    m["largest_ccf_absdiff"] = (m["largest_subclone_ccf"] - m["ref_largest_subclone_ccf"]).abs()
    full = m[m["level"] == "full"].set_index("name")["n_subclones"].rename("full_n_subclones")
    m = m.join(full, on="name")
    m["agrees_with_full"] = m["n_subclones"] == m["full_n_subclones"]
    return m


def by_level(m: pd.DataFrame) -> pd.DataFrame:
    def q(s: pd.Series) -> str:
        s = s.dropna()
        if s.empty:
            return "-"
        return f"{s.median():.3f} ({s.quantile(0.25):.3f}-{s.quantile(0.75):.3f})"

    rows = []
    for lv in LEVEL_ORDER:
        g = m[m["level"].astype(str) == lv]
        if g.empty:
            continue
        has_sub = g["ref_n_subclones"] > 0
        found = (g.loc[has_sub, "n_subclones"] > 0).mean()
        none_ok = (g.loc[~has_sub, "n_subclones"] == 0).mean()
        rows.append(
            {
                "level": lv,
                "fits": len(g),
                "tumours": g["name"].nunique(),
                "subclones_exact": f"{g['subclones_exact'].mean():.0%}",
                "subclones_within1": f"{g['subclones_within1'].mean():.0%}",
                "subclone_found_when_ref_has_one": f"{found:.0%}",
                "none_found_when_ref_has_none": f"{none_ok:.0%}",
                "frac_clonal_absdiff_median_iqr": q(g["frac_clonal_absdiff"]),
                "largest_ccf_absdiff_median_iqr": q(g["largest_ccf_absdiff"]),
                "agrees_with_full": f"{g['agrees_with_full'].mean():.0%}",
            }
        )
    return pd.DataFrame(rows)


def main(argv: Sequence[str] | None = None) -> int:
    root = data_dir() / "validation" / "clone_test"
    fits = pd.read_csv(root / "fits.tsv", sep="\t", dtype={"level": str})
    ref = dentro_reference(
        pd.read_csv(root / "ref" / DENTRO_SUMMARY, sep="\t"),
        pd.read_csv(root / "ref" / STRUCTURES, sep="\t"),
    )
    m = by_tumour(fits, ref)
    m.to_csv(root / "compare_by_tumour.tsv", sep="\t", index=False)
    lv = by_level(m)
    lv.to_csv(root / "compare_by_level.tsv", sep="\t", index=False)
    with pd.option_context("display.width", 250, "display.max_columns", 20):
        print(lv.to_string(index=False))
        full = m[m["level"] == "full"][
            ["name", "n_snv_fit", "n_subclones", "ref_n_subclones", "frac_clonal",
             "ref_frac_clonal", "largest_subclone_ccf", "ref_largest_subclone_ccf"]
        ]  # fmt: skip
        print(full.round(3).to_string(index=False))
    print(f"median eligible SNVs: {int(np.median(m.groupby('name')['n_eligible'].first()))}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
