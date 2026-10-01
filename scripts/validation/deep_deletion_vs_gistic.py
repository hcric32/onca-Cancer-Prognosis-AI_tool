"""Investigation: gene_cn deep deletion vs GISTIC2 -2 (concordance log, 2026-09-25 entry).

Reproduces the numbers behind the deep-deletion failure (kappa 0.291 on 2026-09-25): call
frequencies, precision, how GISTIC -2 pairs are called by Onca, kappa by ABSOLUTE purity and
ploidy strata, per-gene and tumour-suppressor-only kappa, and -- from the raw ASCAT segments --
the minimum copy number behind the pairs GISTIC calls -2 but Onca does not ("misses").

`--legacy-symbol-join` reproduces the 2026-09-25 join (panel symbols only; 598 genes); the
default is the corrected join. `--panel-version v1` takes gene spans for the raw-segment
breakdown from panel v1 (GENCODE v19 on GRCh37) to match a reference built with that panel.
Prints only; reads from ONCA_DATA_DIR.

    pixi run python scripts/validation/deep_deletion_vs_gistic.py [--reference DIR]
        [--legacy-symbol-join] [--panel-version v1]
"""

from __future__ import annotations

import sys
from importlib.resources import files
from io import StringIO
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import _common as c

from onca.annotation import PANEL_VERSION_FILE

DEEP, LOSS = -2, -1
PURITY_BINS = [0.0, 0.4, 0.6, 0.8, 1.0]
PLOIDY_SPLIT = 2.5
GENES = ("CDKN2A", "CDKN2B", "MTAP", "PTEN", "RB1", "SMAD4", "WWOX", "LRP1B", "FHIT")


def panel_spans(version: str | None) -> pd.DataFrame:
    name = f"gene_panel_{version}" if version else PANEL_VERSION_FILE
    text = files("onca").joinpath("data", f"{name}.tsv").read_text()
    panel = pd.read_csv(StringIO(text), sep="\t", dtype={"chromosome": str})
    return panel.set_index("gene")[["role", "chromosome", "start_GRCh37", "end_GRCh37"]]


def min_cn_of_misses(misses: pd.DataFrame, spans: pd.DataFrame, ploidy: pd.Series) -> pd.DataFrame:
    """Per missed (case, gene): min total CN over overlapping raw ASCAT segments, the number of
    overlapping segments, and min CN minus round(ASCAT ploidy)."""
    out = []
    for case, rows in misses.groupby("case"):
        seg = pd.read_csv(c.raw_dir() / "segments" / f"{case}.segments.txt", sep="\t")
        seg["chr"] = seg["chr"].astype(str)
        seg["total"] = seg["nMajor"] + seg["nMinor"]
        base = round(float(ploidy[case]))
        for gene in rows["gene"]:
            chrom, start, end = spans.loc[gene, ["chromosome", "start_GRCh37", "end_GRCh37"]]
            hit = seg[(seg["chr"] == chrom) & (seg["startpos"] <= end) & (seg["endpos"] >= start)]
            if hit.empty:
                continue
            m = float(hit["total"].min())
            out.append(
                {
                    "case": case,
                    "gene": gene,
                    "min_cn": m,
                    "n_segments": len(hit),
                    "relative": m - base,
                }
            )
    return pd.DataFrame(out)


def main() -> None:
    ap = c.parser(__doc__)
    ap.add_argument("--legacy-symbol-join", action="store_true")
    ap.add_argument("--panel-version", default=None, help="panel spans for raw segments (e.g. v1)")
    args = ap.parse_args()
    values = c.reference_values(args.reference)
    summary = c.ascat_summary()
    c2p = c.case_to_patient(summary)
    pairs = c.gene_pairs(values, c2p, legacy_join=args.legacy_symbol_join)
    ours, theirs = pairs["onca"] == DEEP, pairs["gistic"] == DEEP
    print(
        f"(case, gene) pairs: {len(pairs)}; genes {pairs['gene'].nunique()}; "
        f"cases {pairs['patient'].nunique()}"
    )
    print(f"Amplification kappa: {c.kappa(pairs['onca'] == 2, pairs['gistic'] == 2):.3f}")
    n_ours, n_theirs = int(ours.sum()), int(theirs.sum())
    print(f"Deep deletion kappa: {c.kappa(ours, theirs):.3f} (Onca {n_ours}; GISTIC -2 {n_theirs})")
    print(f"GISTIC -2 / Onca deep_deletion: {theirs.sum() / ours.sum():.2f}x")
    print(f"Onca deep deletions that are GISTIC -2: {(theirs[ours]).mean():.1%}")
    other = pairs[ours & ~theirs]
    print(
        f"Onca deep deletions not GISTIC -2: {len(other)}, of which GISTIC -1: "
        f"{int((other['gistic'] == LOSS).sum())}"
    )
    as_loss = (pairs.loc[theirs, "onca"] == LOSS).mean()
    print(f"GISTIC -2 pairs that Onca calls loss (-1): {as_loss:.1%}")

    absolute = c.absolute()
    pairs = pairs.join(absolute[["purity", "ploidy"]], on="patient")
    print("Kappa by ABSOLUTE purity:")
    bins = pd.cut(pairs["purity"], PURITY_BINS, include_lowest=True)
    for interval, grp in pairs.groupby(bins, observed=True):
        k = c.kappa(grp["onca"] == DEEP, grp["gistic"] == DEEP)
        print(f"  purity {interval}: kappa {k:.3f} (pairs {len(grp)})")
    print("Kappa by ABSOLUTE ploidy:")
    for label, mask in (
        (f"< {PLOIDY_SPLIT}", pairs["ploidy"] < PLOIDY_SPLIT),
        (f">= {PLOIDY_SPLIT}", pairs["ploidy"] >= PLOIDY_SPLIT),
    ):
        grp = pairs[mask]
        g2 = grp["gistic"] == DEEP
        print(
            f"  ploidy {label}: kappa {c.kappa(grp['onca'] == DEEP, g2):.3f}; GISTIC -2 called "
            f"loss by Onca {(grp.loc[g2, 'onca'] == LOSS).mean():.1%} (pairs {len(grp)})"
        )

    spans = panel_spans(args.panel_version)
    print("Per-gene kappa:")
    for gene in GENES:
        grp = pairs[pairs["gene"] == gene]
        if len(grp):
            o, t = grp["onca"] == DEEP, grp["gistic"] == DEEP
            print(f"  {gene}: {c.kappa(o, t):.3f} (Onca {int(o.sum())}, GISTIC -2 {int(t.sum())})")
    tsg = pairs[pairs["gene"].map(spans["role"]) == "tumour_suppressor"]
    tsg_kappa = c.kappa(tsg["onca"] == DEEP, tsg["gistic"] == DEEP)
    print(f"Tumour-suppressor genes only: kappa {tsg_kappa:.3f}")

    misses = pairs[theirs & ~ours]
    ascat_ploidy = summary.set_index("name")["ploidy"]
    cn = min_cn_of_misses(misses, spans, ascat_ploidy)
    n = len(cn)
    print(f"Misses (GISTIC -2, Onca not deep_deletion): {len(misses)}; with raw segments: {n}")
    bucket = np.where(cn["min_cn"] >= 3, ">=3", cn["min_cn"].astype(int).astype(str))
    for value, count in pd.Series(bucket).value_counts().sort_index().items():
        print(f"  ASCAT min total CN {value}: {count} ({count / n:.1%})")
    print("  min CN relative to round(ASCAT ploidy):")
    for value, count in cn["relative"].astype(int).value_counts().sort_index().items():
        print(f"    {value:+d}: {count}")
    print(f"  gene inside a single ASCAT segment: {(cn['n_segments'] == 1).mean():.1%}")
    m = misses.drop_duplicates(["case", "gene"])
    print(f"  median ABSOLUTE purity of misses: {m['purity'].median():.2f}")
    high = (m["ploidy"].dropna() >= PLOIDY_SPLIT).mean()
    print(f"  misses with ABSOLUTE ploidy >= {PLOIDY_SPLIT}: {high:.1%}")
    print(
        f"  misses with ASCAT ploidy >= {PLOIDY_SPLIT}: "
        f"{(m['case'].map(ascat_ploidy) >= PLOIDY_SPLIT).mean():.1%}"
    )


if __name__ == "__main__":
    main()
