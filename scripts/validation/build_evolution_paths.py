"""Build the per-cancer-type before/after-doubling event paths from the TCGA ASCAT cohort.

One QC-pass tumour at a time (no results object is kept): run only the tools the evolution reading
needs (ploidy, wgd, aneuploidy, gene_cn; not the CIN signature tool), take every event's timing
label from the reading whether or not its kind is validated (validation gates display, not this
build), and aggregate the doubled tumours of each cancer type into tiers.
Writes ONCA_DATA_DIR/validation/evolution_labels.tsv and the packaged evolution_paths.json.
"""

from __future__ import annotations

import argparse
import gc
import hashlib
import logging
import math
import sys
from collections import Counter
from collections.abc import Iterable, Sequence
from pathlib import Path
from typing import Any, cast

import pandas as pd

from onca import __version__
from onca.config import data_dir
from onca.errors import InputError
from onca.evidence.build import run_analysis_with_evidence
from onca.evolution.model import EventKind
from onca.evolution.paths import CancerTypePath, EvolutionPaths, TierEvent
from onca.evolution.registry import load_evolution_registry
from onca.genome import GenomeBuild
from onca.ingest.formats import load_profile
from onca.reference.build import QC_PASS
from onca.tools.aneuploidy import AneuploidyTool
from onca.tools.base import Tool, ToolStatus
from onca.tools.gene_cn import GeneCnTool
from onca.tools.genome_state import PloidyTool, WgdTool
from scripts.validation._common import raw_dir

log = logging.getLogger(__name__)

VERSION = "2026-11-28.2"
PROGRESS_EVERY = 500
Z95 = 1.959964
PACKAGED_PATHS = Path(__file__).resolve().parents[2] / "src/onca/data/evolution_paths.json"
META = ("case", "cancer_type", "wgd", "qc_verdict", "ploidy", "excluded")
EV = "ev:"


def wilson(k: int, n: int, z: float = Z95) -> tuple[float, float]:
    p = k / n
    d = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / d
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    # Float noise can put the bound a hair on the wrong side of k/n at k == 0 or k == n.
    return max(0.0, min(p, centre - half)), min(1.0, max(p, centre + half))


def _kind(event_id: str) -> EventKind:
    if event_id.endswith("_loh"):
        return "loh"
    if event_id.endswith("_loss"):
        return "loss"
    if event_id.endswith("_gain"):
        return "gain"
    return "amplification"


def _tools() -> list[Tool]:
    return [PloidyTool(), WgdTool(), AneuploidyTool(), GeneCnTool()]


def _row(name: str, cancer_type: str, profile: Any, tools: list[Tool]) -> dict[str, object]:
    results, _ = run_analysis_with_evidence(
        profile, tools, cancer_type=cancer_type, sensitivity=False, bundle=False
    )
    wgd_r = results.tool_results.get("wgd")
    wgd: bool | None = None
    if wgd_r is not None and wgd_r.status is ToolStatus.OK and wgd_r.data is not None:
        call = wgd_r.data.get("wgd")
        wgd = call if isinstance(call, bool) else None
    ploidy_r = results.tool_results.get("ploidy")
    ploidy = None
    if ploidy_r is not None and ploidy_r.status is ToolStatus.OK and ploidy_r.data is not None:
        ploidy = float(ploidy_r.data["ploidy"])
    row: dict[str, object] = {
        "case": name,
        "cancer_type": cancer_type,
        "wgd": wgd,
        "qc_verdict": results.qc.verdict if results.qc is not None else None,
        "ploidy": ploidy,
    }
    if results.evolution is not None:
        for e in results.evolution.events:
            row[EV + e.event_id] = e.label
    return row


def load_rows(raw: Path, limit: int | None = None) -> pd.DataFrame:
    summary = pd.read_csv(raw / "summary.tsv", sep="\t")
    if "QC" not in summary.columns:
        raise InputError("The reference summary has no QC column; re-run `onca reference fetch`.")
    summary = summary[summary["QC"].astype(str).str.strip() == QC_PASS]
    if limit is not None:
        summary = summary.head(limit)
    tools = _tools()
    rows: list[dict[str, object]] = []
    for i, rec in enumerate(cast("Iterable[Any]", summary.itertuples(index=False)), 1):
        name = str(rec.name)
        seg_file = raw / "segments" / f"{name}.segments.txt"
        if not seg_file.exists():
            log.warning("Skipping case %s: no segments file", name)
            continue
        try:
            profile = load_profile(
                seg_file, GenomeBuild.GRCH37, purity=float(rec.purity), ploidy=float(rec.ploidy)
            )
        except InputError as exc:
            log.warning("Skipping case %s: %s %s", name, exc, exc.problems)
            continue
        rows.append(_row(name, str(rec.cancer_type), profile, tools))
        del profile
        if i % PROGRESS_EVERY == 0:
            gc.collect()
            print(f"progress {i}/{len(summary)}", flush=True)
    return pd.DataFrame(rows)


def _excluded(df: pd.DataFrame, high_ploidy: float) -> pd.Series:
    reason = pd.Series("", index=df.index, dtype=object)
    reason[df["ploidy"] > high_ploidy] = "high_ploidy"
    reason[df["qc_verdict"] == "fails"] = "qc_fails"
    return reason


def aggregate(df: pd.DataFrame) -> tuple[dict[str, CancerTypePath], dict[str, dict[str, int]]]:
    """Paths for cancer types with enough doubled tumours, and counts for every type."""
    reg = load_evolution_registry()
    df = df.copy()
    df["excluded"] = _excluded(df, reg.high_ploidy)
    paths: dict[str, CancerTypePath] = {}
    stats: dict[str, dict[str, int]] = {}
    ev_cols = [c for c in df.columns if c.startswith(EV)]
    for ctype, g in df.groupby("cancer_type"):
        doubled_all = g[g["wgd"] == True]  # noqa: E712
        d = doubled_all[doubled_all["excluded"] == ""]
        n_doubled = len(d)
        dropped = tied = 0
        events: list[TierEvent] = []
        for col in ev_cols:
            labels = d[col].dropna()
            if labels.empty:
                continue
            c = Counter(labels)
            n_b, n_a = c.get("before", 0), c.get("after", 0)
            n_vote = n_b + n_a
            if n_vote == 0:
                dropped += 1
                continue
            if n_b == n_a:  # a tie has no majority side: no tier, like an event with no vote
                tied += 1
                continue
            k = max(n_b, n_a)
            lo, hi = wilson(k, n_vote)
            events.append(
                TierEvent(
                    event_id=col[len(EV) :],
                    kind=_kind(col[len(EV) :]),
                    tier="before" if n_b > n_a else "after",
                    fraction_in_tier=k / n_vote,
                    ci_low=lo,
                    ci_high=hi,
                    prevalence=len(labels) / n_doubled,
                    n_with_event=len(labels),
                )
            )
        built = n_doubled >= reg.min_doubled_per_cancer_type
        stats[str(ctype)] = {
            "n_total": len(g),
            "n_doubled_all": len(doubled_all),
            "excluded_qc_fails": int((doubled_all["excluded"] == "qc_fails").sum()),
            "excluded_high_ploidy": int((doubled_all["excluded"] == "high_ploidy").sum()),
            "n_doubled": n_doubled,
            "events_no_timed_label": dropped,
            "events_tied_no_tier": tied,
            "path_built": int(built),
        }
        if built:
            events.sort(key=lambda t: t.event_id)
            paths[str(ctype)] = CancerTypePath(
                cancer_type=str(ctype), n_doubled=n_doubled, n_total=len(g), events=events
            )
    return paths, stats


def paths_from_rows(df: pd.DataFrame, raw: Path) -> tuple[EvolutionPaths, pd.DataFrame]:
    reg = load_evolution_registry()
    df = df.copy()
    df["excluded"] = _excluded(df, reg.high_ploidy)
    paths, stats = aggregate(df)
    for ctype, s in stats.items():
        log.info("%s: %s", ctype, s)
    sha = hashlib.sha256((raw / "summary.tsv").read_bytes()).hexdigest()[:12]
    built = EvolutionPaths(
        version=VERSION,
        # the registry approval covers the path-building parameters
        approval_commit=reg.approval_commit,
        built_from=f"ASCAT TCGA hg19 release (raw summary.tsv sha256 {sha})",
        onca_version=__version__,
        paths=paths,
    )
    meta = [c for c in META if c in df.columns]
    rest = sorted(c for c in df.columns if c not in META)
    return built, df[[*meta, *rest]]


def build_paths(raw: Path, limit: int | None = None) -> tuple[EvolutionPaths, pd.DataFrame]:
    return paths_from_rows(load_rows(raw, limit), raw)


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--raw", type=Path, default=raw_dir())
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--out-dir", type=Path, default=data_dir() / "validation")
    ap.add_argument("--paths-out", type=Path, default=PACKAGED_PATHS)
    args = ap.parse_args(argv)
    built, labels = build_paths(args.raw, args.limit)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    labels.to_csv(args.out_dir / "evolution_labels.tsv", sep="\t", index=False)
    args.paths_out.write_text(built.model_dump_json(indent=2) + "\n")
    _, stats = aggregate(labels)
    pd.DataFrame.from_dict(stats, orient="index").rename_axis("cancer_type").to_csv(
        args.out_dir / "evolution_path_counts.tsv", sep="\t"
    )
    print(f"wrote {len(labels)} tumours, {len(built.paths)} cancer-type paths")
    return 0


if __name__ == "__main__":
    sys.exit(main())
