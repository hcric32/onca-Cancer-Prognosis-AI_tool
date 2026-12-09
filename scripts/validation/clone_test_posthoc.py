"""Throwaway clone test, post-hoc check (not pre-set): re-read the fits with lower cluster cuts.

The pre-set rule counts a cluster only if it holds >= 5% of the SNVs. At the full fit, most
consensus subclones that PyClone-VI "missed" held < 6% of the SNVs, so this re-reads the saved fits
at 5%, 2% and 1% to see whether the misses come from the rule or from the clustering. Run with
PYTHONPATH=. in the `clone` environment; prints one table per cut-off.
"""

from __future__ import annotations

import sys

import pandas as pd

import scripts.validation.clone_test_run as run
from onca.config import data_dir
from scripts.validation.clone_test_compare import (
    STRUCTURES,
    by_level,
    by_tumour,
    dentro_reference,
)
from scripts.validation.clone_test_select import DENTRO_SUMMARY

SHARES = (0.05, 0.02, 0.01)
COLS = [
    "level",
    "subclones_exact",
    "subclones_within1",
    "subclone_found_when_ref_has_one",
    "none_found_when_ref_has_none",
    "agrees_with_full",
]


def main() -> int:
    root = data_dir() / "validation" / "clone_test"
    fits = pd.read_csv(root / "fits.tsv", sep="\t", dtype={"level": str})
    ref = dentro_reference(
        pd.read_csv(root / "ref" / DENTRO_SUMMARY, sep="\t"),
        pd.read_csv(root / "ref" / STRUCTURES, sep="\t"),
    )
    for share in SHARES:
        run.MIN_CLUSTER_SHARE = share
        rows = []
        for r in fits.itertuples():
            res = pd.read_csv(root / "fits" / r.name / f"{r.level}_{r.rep}.tsv", sep="\t")
            base = {"name": r.name, "level": r.level, "rep": r.rep, "n_eligible": r.n_eligible}
            rows.append({**base, **run.summarise(res)})
        lv = by_level(by_tumour(pd.DataFrame(rows), ref))
        print(f"\n== min cluster share {share:.0%}")
        print(lv[COLS].to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
