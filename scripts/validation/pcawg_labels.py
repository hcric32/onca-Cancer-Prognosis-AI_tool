"""Onca evolution labels on the PCAWG consensus copy number.

Runs the same per-tumour reading as the TCGA build (ploidy, wgd, aneuploidy, gene_cn) on each PCAWG
aliquot's ASCAT-format consensus segments from the Task 2 cohort, with no TCGA `QC == Pass`
prefilter (the PCAWG exclusion list already ran there). Writes
ONCA_DATA_DIR/validation/pcawg/evolution_labels_pcawg.tsv: the TCGA label layout plus the PCAWG
consensus WGD call and its flags. It does not write evolution_paths.json.
"""

from __future__ import annotations

import argparse
import gc
import logging
import sys
from collections.abc import Iterable, Sequence
from pathlib import Path
from typing import Any, cast

import pandas as pd

from onca.errors import InputError
from onca.evolution.registry import load_evolution_registry
from onca.genome import GenomeBuild
from onca.ingest.formats import load_profile
from scripts.validation.build_evolution_paths import META, _excluded, _row, _tools
from scripts.validation.pcawg_gate import pcawg_dir

log = logging.getLogger(__name__)

PROGRESS_EVERY = 100
EXTRA = ("wgd_status_pcawg", "wgd_uncertain", "grey_listed")


def load_pcawg_rows(cohort: pd.DataFrame, seg_dir: Path, limit: int | None = None) -> pd.DataFrame:
    if limit is not None:
        cohort = cohort.head(limit)
    tools = _tools()
    rows: list[dict[str, object]] = []
    for i, rec in enumerate(cast("Iterable[Any]", cohort.itertuples(index=False)), 1):
        name = str(rec.name)
        seg_file = seg_dir / f"{name}.segments.txt"
        if not seg_file.exists():
            log.warning("Skipping aliquot %s: no segments file", name)
            continue
        try:
            profile = load_profile(
                seg_file, GenomeBuild.GRCH37, purity=float(rec.purity), ploidy=float(rec.ploidy)
            )
        except InputError as exc:
            log.warning("Skipping aliquot %s: %s %s", name, exc, exc.problems)
            continue
        row = _row(name, str(rec.cancer_type), profile, tools)
        row["wgd_status_pcawg"] = rec.wgd_status
        row["wgd_uncertain"] = rec.wgd_uncertain
        row["grey_listed"] = rec.grey_listed
        rows.append(row)
        del profile
        if i % PROGRESS_EVERY == 0:
            gc.collect()
            print(f"progress {i}/{len(cohort)}", flush=True)
    df = pd.DataFrame(rows)
    if df.empty:
        return df
    df["excluded"] = _excluded(df, load_evolution_registry().high_ploidy)
    meta = [c for c in META if c in df.columns]
    rest = sorted(c for c in df.columns if c not in META and c not in EXTRA)
    return df[[*meta, *rest, *EXTRA]]


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--src", type=Path, default=pcawg_dir())
    ap.add_argument("--limit", type=int, default=None)
    args = ap.parse_args(argv)
    cohort = pd.read_csv(args.src / "cohort" / "cohort.tsv", sep="\t", dtype={"name": str})
    df = load_pcawg_rows(cohort, args.src / "cohort" / "segments", args.limit)
    df.to_csv(args.src / "evolution_labels_pcawg.tsv", sep="\t", index=False)
    print(f"wrote {len(df)} tumours")
    ok = df[(df["wgd"] == True) & (df["excluded"] == "")]  # noqa: E712
    print("onca-doubled, not excluded, by cancer type:")
    print(ok["cancer_type"].value_counts().sort_index().to_string())
    barcodes = pd.read_parquet(args.src / "cohort" / "pcawg_snvs.parquet", columns=["barcode16"])
    with_snv = set(barcodes["barcode16"].astype(str).unique())
    print(f"onca-doubled usable total {len(ok)}")
    print(f"onca-doubled usable with >=1 SNV {int(ok['case'].isin(with_snv).sum())}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
