"""Investigation: Onca ploidy / WGD vs TCGA ABSOLUTE (concordance log, 2026-09-25 entry).

Reproduces the numbers behind the ploidy (r = 0.504) and WGD (agreement 0.826) failures: the
same comparison for ASCAT's own summary ploidy, the Onca/ABSOLUTE ploidy ratio classes, the
correlation once doubled/halved solutions are excluded, the correlation within cases whose WGD
calls agree, and the WGD confusion table. Prints only; reads from ONCA_DATA_DIR.

    pixi run python scripts/validation/ploidy_wgd_vs_absolute.py [--reference DIR]
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import _common as c

ONCA = "ploidy.segment_weighted_ploidy"
# Ratio classes, +/-15% around each target ratio.
CLASSES = {"~1": (0.85, 1.15), "~2": (1.70, 2.30), "~0.5": (0.425, 0.575)}
# Cases kept as "same genome-doubling solution": ratio strictly between these bounds.
SAME_SOLUTION = (0.6, 1.6)


def main() -> None:
    args = c.parser(__doc__).parse_args()
    s = c.scalars(c.reference_values(args.reference))
    primary = c.by_patient(s, c.case_to_patient(c.ascat_summary()))
    both = primary[[ONCA, "ascat.ploidy", "wgd.wgd"]].join(c.absolute(), how="inner").dropna()
    n = len(both)
    print(f"Primary-tumour cases with ABSOLUTE calls: n = {n}")
    r_onca = c.pearson(both[ONCA], both["ploidy"])
    r_ascat = c.pearson(both["ascat.ploidy"], both["ploidy"])
    print(f"Pearson r, Onca segment-weighted ploidy vs ABSOLUTE: {r_onca:.3f}")
    print(f"Pearson r, ASCAT summary ploidy vs ABSOLUTE:        {r_ascat:.3f}")

    ratio = both[ONCA] / both["ploidy"]
    print("Onca/ABSOLUTE ploidy ratio classes:")
    for name, (lo, hi) in CLASSES.items():
        k = (ratio >= lo) & (ratio <= hi)
        print(f"  {name:>4} [{lo}, {hi}]: {int(k.sum())} cases ({k.mean():.1%})")

    in_class = pd.Series(False, index=both.index)
    for name in ("~2", "~0.5"):
        lo, hi = CLASSES[name]
        in_class |= (ratio >= lo) & (ratio <= hi)
    keep = ~in_class
    r_keep = c.pearson(both.loc[keep, ONCA], both.loc[keep, "ploidy"])
    print(f"Excluding the ~2 and ~0.5 classes: r = {r_keep:.3f} (n = {int(keep.sum())})")
    lo, hi = SAME_SOLUTION
    same = (ratio > lo) & (ratio < hi)
    r_same = c.pearson(both.loc[same, ONCA], both.loc[same, "ploidy"])
    print(
        f"Keeping only {lo} < ratio < {hi} (no doubled/halved solution): "
        f"r = {r_same:.3f} (n = {int(same.sum())})"
    )

    abs_wgd = both["genome_doublings"] >= 1
    onca_wgd = both["wgd.wgd"] == 1
    agree = abs_wgd == onca_wgd
    print(f"WGD agreement (ABSOLUTE doublings >= 1): {agree.mean():.3f} (n = {n})")
    r_agree = c.pearson(both.loc[agree, ONCA], both.loc[agree, "ploidy"])
    print(f"Within cases whose WGD calls agree: r = {r_agree:.3f} (n = {int(agree.sum())})")
    print("WGD confusion table (rows Onca, columns ABSOLUTE):")
    table = pd.crosstab(
        onca_wgd.map({True: "Onca WGD", False: "Onca none"}),
        abs_wgd.map({True: "ABSOLUTE doubled", False: "ABSOLUTE none"}),
    )
    print(table.to_string())


if __name__ == "__main__":
    main()
