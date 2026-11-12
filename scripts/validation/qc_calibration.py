"""Calibrate the input-quality (QC) checks on every QC-pass TCGA reference case.

One row per tumour: every check's status and value, the homozygous-deletion counts, and the
verdict. Cases are read exactly as `onca_regions.py` reads them, one at a time (no profile is kept
in memory). Onca's own doubling call comes from the WGD tool, as in a real analysis.
Writes ONCA_DATA_DIR/validation/qc_calibration.tsv and qc_calibration_summary.json.
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
from collections.abc import Iterable, Sequence
from pathlib import Path
from typing import Any, cast

import pandas as pd

from onca.config import data_dir
from onca.errors import InputError
from onca.genome import GenomeBuild
from onca.ingest.formats import load_profile
from onca.qc import assess_quality, hd_summary
from onca.reference.build import QC_PASS
from onca.tools.base import ToolStatus, execute_tool_with_evidence
from onca.tools.genome_state import WgdTool
from scripts.validation._common import raw_dir

log = logging.getLogger(__name__)

CHECK_IDS = ["impossible_fit", "noisy_profile", "doubling_ambiguity", "low_purity", "near_normal"]
QUANTILES = [0.5, 0.9, 0.95, 0.98, 0.99, 0.995, 0.999]
CUTOFFS = list(range(10, 31))
FAIL_MULTIPLE = 3
NOISY_TOTAL_MB = 25  # the noisy check's size rule (registry noisy_profile.hd_total_mb), "more than"
MB = 1_000_000
OUTLIERS = ["TCGA-AG-A02G", "TCGA-AA-A01K", "TCGA-AG-A01J", "TCGA-AG-A02X", "TCGA-AA-A029"]
FLAGGED = ("warning", "failed")


def _wgd_call(profile: Any) -> bool | None:
    result, _ = execute_tool_with_evidence(WgdTool(), profile)
    if result.status is ToolStatus.OK and result.data is not None:
        call = result.data.get("wgd")
        return call if isinstance(call, bool) else None
    return None


def _row(name: str, cancer_type: str, profile: Any) -> dict[str, object]:
    verdict = assess_quality(profile, _wgd_call(profile))
    hd = hd_summary(profile)
    row: dict[str, object] = {"case": name, "cancer_type": cancer_type}
    for c in verdict.checks:
        row[f"{c.id}_status"] = c.status
        row[f"{c.id}_value"] = c.value
    row.update(
        hd_count=hd.count,
        hd_count_non_fragile=hd.count_non_fragile,
        hd_total_bp=hd.total_bp,
        hd_largest_bp=hd.largest_bp,
        verdict=verdict.verdict,
    )
    return row


def _rates(df: pd.DataFrame) -> dict[str, dict[str, float]]:
    """Per check: share warning-or-failed, share failed, share not checked."""
    out: dict[str, dict[str, float]] = {}
    for cid in CHECK_IDS:
        s = df[f"{cid}_status"]
        out[cid] = {
            "flagged": float(s.isin(FLAGGED).mean()),
            "failed": float((s == "failed").mean()),
            "not_checked": float((s == "not_checked").mean()),
        }
    out["verdict_fails"] = {"flagged": float((df["verdict"] == "fails").mean())}
    return out


def summarise(df: pd.DataFrame) -> dict[str, Any]:
    n = len(df)
    counts = df["hd_count_non_fragile"]
    total_hd_mb = df["hd_total_bp"] / MB
    flat = {
        cid: {"flagged": r["flagged"], "failed": r.get("failed", 0.0)}
        for cid, r in _rates(df).items()
    }
    outliers: dict[str, Any] = {}
    for o in OUTLIERS:
        hit = df[df["case"].astype(str).str.startswith(o)]
        if hit.empty:
            outliers[o] = "not_in_cohort"
        else:
            r = hit.iloc[0]
            outliers[o] = {
                "case": str(r["case"]),
                "hd_count_non_fragile": int(r["hd_count_non_fragile"]),
                "noisy_profile_status": str(r["noisy_profile_status"]),
                "verdict": str(r["verdict"]),
            }
    return {
        "n_tumours": n,
        "flag_rate_overall": {k: v["flagged"] for k, v in flat.items()},
        "fail_rate_overall": {k: v["failed"] for k, v in flat.items()},
        "not_checked_rate_overall": {
            k: v["not_checked"] for k, v in _rates(df).items() if "not_checked" in v
        },
        "flag_rate_by_cancer_type": {
            str(t): {"n": len(g), **{k: v["flagged"] for k, v in _rates(g).items()}}
            for t, g in df.groupby("cancer_type")
        },
        "hd_count_non_fragile_quantiles": {str(q): float(counts.quantile(q)) for q in QUANTILES},
        "hd_count_non_fragile_max": int(counts.max()) if n else 0,
        # count rule only
        "noisy_flag_rate_at_cutoff": {str(c): float((counts >= c).mean()) for c in CUTOFFS},
        # the noisy check as a whole: count rule OR total HD over the size rule (25 Mb)
        "noisy_combined_flag_rate_at_cutoff": {
            str(c): float(((counts >= c) | (total_hd_mb > NOISY_TOTAL_MB)).mean())
            for c in CUTOFFS
        },
        "noisy_fail_rate_at_cutoff": {
            str(c): float((counts >= FAIL_MULTIPLE * c).mean()) for c in CUTOFFS
        },
        "outliers": outliers,
    }


def calibrate(raw: Path, limit: int | None = None) -> tuple[pd.DataFrame, dict[str, Any]]:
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
        rows.append(_row(name, str(rec.cancer_type), profile))
    df = pd.DataFrame(rows)
    return df, summarise(df)


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--raw", type=Path, default=raw_dir())
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--out-dir", type=Path, default=data_dir() / "validation")
    args = ap.parse_args(argv)
    df, summary = calibrate(args.raw, args.limit)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    df.to_csv(args.out_dir / "qc_calibration.tsv", sep="\t", index=False)
    (args.out_dir / "qc_calibration_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(f"wrote {len(df)} tumours to {args.out_dir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
