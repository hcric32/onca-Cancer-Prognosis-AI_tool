"""Export Onca's focal regions (default gene_cn parameters) for every QC-pass TCGA reference case.

Onca's side of the focal-region validation: one row per amplified or deep-deleted region, every
chromosome. Cases are read exactly as `onca.reference.build.build_reference` reads them.
Writes ONCA_DATA_DIR/validation/onca_regions.tsv and onca_regions.meta.json.
"""

from __future__ import annotations

import argparse
import json
import logging
import subprocess
import sys
from collections.abc import Iterable, Sequence
from datetime import UTC, datetime
from pathlib import Path
from typing import Any, cast

import pandas as pd

from onca.config import data_dir
from onca.errors import InputError
from onca.genome import GenomeBuild
from onca.ingest.formats import load_profile
from onca.reference.build import QC_PASS
from onca.tools.base import execute_tool_with_evidence
from onca.tools.gene_cn import GeneCnTool
from scripts.validation._common import raw_dir

COLUMNS = ["case", "type", "chromosome", "start", "end", "peak_cn"]

log = logging.getLogger(__name__)


def onca_regions(raw: Path, limit: int | None = None) -> pd.DataFrame:
    summary = pd.read_csv(raw / "summary.tsv", sep="\t")
    if "QC" not in summary.columns:
        raise InputError("The reference summary has no QC column; re-run `onca reference fetch`.")
    summary = summary[summary["QC"].astype(str).str.strip() == QC_PASS]
    if limit is not None:
        summary = summary.head(limit)
    rows: list[dict[str, object]] = []
    for rec in cast("Iterable[Any]", summary.itertuples(index=False)):
        name = str(rec.name)
        seg_file = raw / "segments" / f"{name}.segments.txt"
        if not seg_file.exists():
            log.warning("Skipping reference case %s: no segments file", name)
            continue
        try:
            profile = load_profile(
                seg_file, GenomeBuild.GRCH37, purity=float(rec.purity), ploidy=float(rec.ploidy)
            )
        except InputError as exc:
            log.warning("Skipping reference case %s: %s %s", name, exc, exc.problems)
            continue
        _, evidence = execute_tool_with_evidence(GeneCnTool(), profile)
        if evidence is None:
            continue
        for region in evidence.regions:
            rows.append(
                {
                    "case": name,
                    "type": region["type"],
                    "chromosome": region["chromosome"],
                    "start": region["start"],
                    "end": region["end"],
                    "peak_cn": region["peak_cn"],
                }
            )
    return pd.DataFrame(rows, columns=COLUMNS)


def _git_commit() -> str | None:
    try:
        return subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=Path(__file__).resolve().parent,
            capture_output=True,
            text=True,
            check=True,
        ).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return None


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--raw", type=Path, default=raw_dir())
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--out", type=Path, default=data_dir() / "validation" / "onca_regions.tsv")
    args = ap.parse_args(argv)
    df = onca_regions(args.raw, args.limit)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(args.out, sep="\t", index=False)
    meta = {
        "git_commit": _git_commit(),
        "date": datetime.now(UTC).date().isoformat(),
        "n_cases_with_regions": int(df["case"].nunique()),
        "n_regions": len(df),
    }
    args.out.with_suffix(".meta.json").write_text(json.dumps(meta, indent=2) + "\n")
    n = meta["n_cases_with_regions"]
    print(f"wrote {len(df)} regions for {n} cases with at least one region to {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
