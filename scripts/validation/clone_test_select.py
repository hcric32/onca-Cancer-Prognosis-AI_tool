"""Throwaway clone test (spec 2026-12-08 §5.3), step 1: choose about 20 open ICGC PCAWG tumours.

Rule, fixed before any clone estimate is run (Harry approved the test 2026-12-09):

- start from the open PCAWG cohort built for the WGS timing check (one ICGC aliquot per donor,
  ONCA_DATA_DIR/validation/pcawg/cohort/), dropping grey-listed aliquots;
- keep aliquots in the Dentro consensus summary table with nrpcc >= 10 (so the consensus itself
  has power) and 1,000-50,000 SNVs in the cohort SNV file (enough to downsample to 500);
- three strata by consensus subclone count: 0 -> 6 tumours, 1 -> 7, >=2 -> 7;
- within a stratum, split by purity into as many equal-count bins as tumours wanted and draw one
  tumour per bin with a fixed seed: at most one per cancer type within a stratum, preferring types
  not yet picked in any stratum (the 0-subclone stratum has too few types for one per type
  overall; changed 2026-12-09 before any clone estimate was run).

Inputs are read as data only. Output: ONCA_DATA_DIR/validation/clone_test/selection.tsv.
"""

from __future__ import annotations

import argparse
import sys
from collections.abc import Sequence

import numpy as np
import pandas as pd

from onca.config import data_dir

SEED = 20261209
STRATA = (("0", 0, 0, 6), ("1", 1, 1, 7), ("2+", 2, 99, 7))
MIN_NRPCC = 10.0
SNV_RANGE = (1_000, 50_000)
DENTRO_SUMMARY = "consensus_subclonal_reconstruction_v1.1_20181121_summary_table.txt.gz"
ANNOTATIONS = "icgc_sample_annotations_summary_table.txt"


def candidates(
    cohort: pd.DataFrame, summary: pd.DataFrame, notes: pd.DataFrame, snv_counts: pd.Series
) -> pd.DataFrame:
    """Join the cohort to the consensus and apply the fixed filters."""
    c = cohort[~cohort["grey_listed"].astype(bool)].copy()
    c["n_snv"] = c["name"].map(snv_counts).fillna(0).astype(int)
    s = summary[["samplename", "num_subclones", "frac_clonal"]].rename(
        columns={"samplename": "name", "num_subclones": "dentro_num_subclones"}
    )
    n = notes[["tumour_aliquot_id", "nrpcc", "histology_abbreviation"]].rename(
        columns={"tumour_aliquot_id": "name"}
    )
    c = c.merge(s, on="name", how="inner").merge(n, on="name", how="inner")
    keep = (c["nrpcc"] >= MIN_NRPCC) & c["n_snv"].between(*SNV_RANGE)
    return c[keep].reset_index(drop=True)


def select(cands: pd.DataFrame, seed: int = SEED) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    used_types: set[str] = set()
    picked = []
    hist = cands["histology_abbreviation"]
    for label, lo, hi, want in STRATA:
        st = cands[cands["dentro_num_subclones"].between(lo, hi)].sort_values("purity")
        if len(st) < want:
            raise SystemExit(f"stratum {label}: only {len(st)} candidates for {want}")
        in_stratum: set[str] = set()
        for b in np.array_split(st.index.to_numpy(), want):
            # One per type within the stratum; prefer types not used in any stratum yet.
            ok = [i for i in b if hist[i] not in in_stratum]
            fresh = [i for i in ok if hist[i] not in used_types]
            pool = fresh or ok
            if not pool:  # every type in this purity bin already used in the stratum
                raise SystemExit(f"stratum {label}: no unused cancer type in a purity bin")
            i = int(rng.choice(pool))
            in_stratum.add(hist[i])
            used_types.add(hist[i])
            picked.append({**cands.loc[i].to_dict(), "stratum": label})
    return pd.DataFrame(picked)


def main(argv: Sequence[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--seed", type=int, default=SEED)
    a = p.parse_args(argv)
    root = data_dir() / "validation"
    ref = root / "clone_test" / "ref"
    cohort = pd.read_csv(root / "pcawg" / "cohort" / "cohort.tsv", sep="\t")
    snvs = pd.read_parquet(root / "pcawg" / "cohort" / "pcawg_snvs.parquet", columns=["barcode16"])
    counts = snvs["barcode16"].value_counts()
    summary = pd.read_csv(ref / DENTRO_SUMMARY, sep="\t")
    notes = pd.read_csv(ref / ANNOTATIONS, sep="\t")
    cands = candidates(cohort, summary, notes, counts)
    print(f"cohort {len(cohort)}; candidates after filters {len(cands)}")
    print(cands["dentro_num_subclones"].value_counts().sort_index().to_string())
    sel = select(cands, a.seed)
    cols = ["stratum", "name", "histology_abbreviation", "purity", "ploidy", "wgd_status",
            "nrpcc", "n_snv", "dentro_num_subclones", "frac_clonal"]  # fmt: skip
    out = root / "clone_test" / "selection.tsv"
    out.parent.mkdir(parents=True, exist_ok=True)
    sel[cols].to_csv(out, sep="\t", index=False)
    print(sel[cols].to_string(index=False))
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
