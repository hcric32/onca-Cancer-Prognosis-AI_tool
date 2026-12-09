"""Check S1 (spec 2026-12-09 §5): the seeded, stratified tuning/test split of the simulations.

Pool: the PhylogicNDT500 simulations not used in the clone test, minus the trial simulation
Sim_500_1. Stratified by true cluster count; the 1-cluster stratum puts 30 simulations in the
test set (the rest tuning); other strata split half and half, an odd remainder going to tuning.
Output: docs/validation/subclonal_s1_split.json (committed).
"""

from __future__ import annotations

import json
import sys
from collections.abc import Sequence
from pathlib import Path

import numpy as np
import pandas as pd

from scripts.validation.clone_test_sim import choose, sim_dir

SEED = 20261209
CLONAL_TEST = 30
TRIAL = "Sim_500_1"
OUT = Path(__file__).resolve().parents[2] / "docs" / "validation" / "subclonal_s1_split.json"


def split_simulations(
    n_clusters: pd.DataFrame, excluded: set[str], seed: int = SEED
) -> dict[str, list[str]]:
    """Return {"tuning": [...], "test": [...]} (sorted names)."""
    pool = n_clusters[~n_clusters["sample"].isin(excluded)]
    rng = np.random.default_rng(seed)
    tuning: list[str] = []
    test: list[str] = []
    for k in sorted(pool["clusters"].unique()):
        names = sorted(pool.loc[pool["clusters"] == k, "sample"])
        order = [names[i] for i in rng.permutation(len(names))]
        if k == 1:
            if len(order) <= CLONAL_TEST:
                raise ValueError(f"only {len(order)} one-cluster simulations; need > {CLONAL_TEST}")
            n_test = CLONAL_TEST
        else:
            n_test = len(order) // 2
        test += order[:n_test]
        tuning += order[n_test:]
    return {"tuning": sorted(tuning), "test": sorted(test)}


def main(argv: Sequence[str] | None = None) -> int:
    n_clusters = pd.read_csv(sim_dir() / "number_of_clusters.txt", sep="\t")
    excluded = set(choose(n_clusters)) | {TRIAL}
    out = split_simulations(n_clusters, excluded, SEED)
    OUT.write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
    byk = n_clusters.set_index("sample")["clusters"]
    for part in ("tuning", "test"):
        print(part, len(out[part]), byk.loc[out[part]].value_counts().sort_index().to_dict())
    print(f"wrote {OUT}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
