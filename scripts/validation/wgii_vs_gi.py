"""Investigation: Onca wGII vs ASCAT `GI` (concordance log, 2026-09-25 entry).

Recomputes, directly from the raw ASCAT segments and without Onca's tool code:
- an independent Burrell wGII (per autosome, the fraction of its segment length whose total
  copy number differs from round(ASCAT ploidy); unweighted mean over autosomes);
- the fraction of the autosomal genome not in ASCAT's modal allelic state
  (nMajor, nMinor) != (mode_majA, mode_minA), genome-length weighted and per-chromosome mean;
and compares each, and Onca's reference wGII, with ASCAT's `GI`, overall and split by ASCAT WGD.
`--sample N --seed S` restricts to a random sample of cases (default: every reference case).
Prints only; reads from ONCA_DATA_DIR.

    pixi run python scripts/validation/wgii_vs_gi.py [--reference DIR] [--sample N --seed S]
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import _common as c

AUTOSOMES = [str(i) for i in range(1, 23)]


def recompute(case: str, ploidy: float, mode_maj: int, mode_min: int) -> dict[str, float]:
    seg = pd.read_csv(c.raw_dir() / "segments" / f"{case}.segments.txt", sep="\t")
    seg["chr"] = seg["chr"].astype(str)
    seg = seg[seg["chr"].isin(AUTOSOMES)]
    seg = seg.assign(
        length=seg["endpos"] - seg["startpos"] + 1, total=seg["nMajor"] + seg["nMinor"]
    )
    base = round(ploidy)
    non_modal = (seg["nMajor"] != mode_maj) | (seg["nMinor"] != mode_min)
    seg = seg.assign(
        altered_len=seg["length"] * (seg["total"] != base),
        non_modal_len=seg["length"] * non_modal,
    )
    per_chrom = seg.groupby("chr")[["length", "altered_len", "non_modal_len"]].sum()
    return {
        "wgii_recomputed": float((per_chrom["altered_len"] / per_chrom["length"]).mean()),
        "non_modal_genome": float(seg["non_modal_len"].sum() / seg["length"].sum()),
        "non_modal_chrom_mean": float((per_chrom["non_modal_len"] / per_chrom["length"]).mean()),
    }


def report(frame: pd.DataFrame, label: str) -> None:
    print(f"{label} (n = {len(frame)}):")
    for col in ("wgii.wgii", "wgii_recomputed", "non_modal_genome", "non_modal_chrom_mean"):
        diff = float(np.median(np.abs(frame[col] - frame["GI"])))
        r = c.pearson(frame[col], frame["GI"])
        print(f"  {col:<22} vs GI: r = {r:.3f}, median |diff| = {diff:.4f}")


def main() -> None:
    ap = c.parser(__doc__)
    ap.add_argument("--sample", type=int, default=None, help="random sample size")
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()
    s = c.scalars(c.reference_values(args.reference))
    summary = c.ascat_summary().set_index("name")
    cases = s.index[s["wgii.wgii"].notna()].intersection(summary.index)
    if args.sample is not None:
        cases = pd.Index(np.random.default_rng(args.seed).choice(cases, args.sample, replace=False))
    rows = []
    for case in cases:
        rec = summary.loc[case]
        out = recompute(case, float(rec["ploidy"]), int(rec["mode_majA"]), int(rec["mode_minA"]))
        out.update(
            case=case,
            GI=float(rec["GI"]),
            wgd=str(rec["WGD"]).strip().startswith("1"),
            **{"wgii.wgii": float(s.loc[case, "wgii.wgii"])},
        )
        rows.append(out)
    frame = pd.DataFrame(rows).set_index("case")
    wgii = s["wgii.wgii"].dropna()
    r_all = c.pearson(wgii, summary.loc[wgii.index, "GI"])
    print(f"Onca wGII vs ASCAT GI over all {len(wgii)} reference cases: r = {r_all:.3f}")
    report(frame, "Cases analysed")
    report(frame[~frame["wgd"]], "ASCAT non-WGD")
    report(frame[frame["wgd"]], "ASCAT WGD")


if __name__ == "__main__":
    main()
