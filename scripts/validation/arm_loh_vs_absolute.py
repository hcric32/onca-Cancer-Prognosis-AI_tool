"""Check 0: Onca's per-arm LOH call against ABSOLUTE's allele copy numbers.

Onca's call is recomputed from the raw ASCAT folder (arm_states, registry thresholds). The
reference is recounted per arm from ABSOLUTE's clonal modal allele copy numbers, with the same
rule and thresholds but its own code path: LOH share = covered length with minor copy number 0
(rounded) and major >= 1, over the arm's covered length; at or above loh_altered is loh, below
loh_neutral is no_loh, otherwise (or under half the arm covered) not_called.
Reports Cohen's kappa over arms called by both, overall and on tumours whose doubling call agrees
with ABSOLUTE's. Writes ONCA_DATA_DIR/validation/arm_loh_pairs.tsv and arm_loh_summary.json.
"""

from __future__ import annotations

import argparse
import gc
import json
import logging
import math
import sys
from collections.abc import Iterable, Sequence
from pathlib import Path
from typing import Any, cast

import pandas as pd

from onca.annotation import arms
from onca.config import data_dir
from onca.errors import InputError
from onca.evolution.labels import arm_states
from onca.evolution.registry import load_evolution_registry
from onca.genome import AUTOSOMES, GenomeBuild
from onca.ingest.formats import load_profile
from onca.reference.build import QC_PASS
from onca.tools.aneuploidy import AneuploidyTool
from onca.tools.base import ToolStatus, execute_tool_with_evidence
from onca.tools.genome_state import WgdTool
from scripts.validation import _common, independent_recount

log = logging.getLogger(__name__)

MIN_COVERAGE = 0.5
COVERAGE_FLOOR = 0.75  # the independent-reference stage's doubling-agreement floor
CALLED = ("loh", "no_loh")
PAIR_COLUMNS = [
    "patient",
    "arm",
    "onca_loh",
    "absolute_loh",
    "onca_wgd",
    "absolute_wgd",
]
SEG_COLUMNS = ["Sample", "Chromosome", "Start", "End", "Modal_HSCN_1", "Modal_HSCN_2"]


def _overlap(s: int, e: int, a: int, b: int) -> int:
    return max(0, min(e, b) - max(s, a) + 1)


def absolute_arm_calls(segs: pd.DataFrame) -> dict[str, str]:
    """Per-arm LOH call from ABSOLUTE segments (columns chrom, start, end, hscn1, hscn2)."""
    reg = load_evolution_registry()
    chrom = segs["chrom"].map(independent_recount.normalise_chrom)
    out: dict[str, str] = {}
    for arm in arms(GenomeBuild.GRCH37):
        if arm.chromosome not in AUTOSOMES:
            continue
        sub = segs.loc[chrom == arm.chromosome]
        covered = loh_len = 0
        for s, e, h1, h2 in zip(sub["start"], sub["end"], sub["hscn1"], sub["hscn2"], strict=True):
            ov = _overlap(int(s), int(e), arm.start, arm.end)
            if ov == 0:
                continue
            covered += ov
            if pd.isna(h1) or pd.isna(h2):
                continue
            lo, hi = sorted((round(float(h1)), round(float(h2))))
            if lo == 0 and hi >= 1:
                loh_len += ov
        call = "not_called"
        if covered and covered / arm.length >= MIN_COVERAGE:
            share = loh_len / covered
            if share >= reg.loh_altered:
                call = "loh"
            elif share < reg.loh_neutral:
                call = "no_loh"
        out[arm.name] = call
    return out


def _load_absolute_segments(path: Path, wanted: set[str]) -> dict[str, pd.DataFrame]:
    parts = []
    for chunk in pd.read_csv(path, sep="\t", usecols=SEG_COLUMNS, chunksize=500_000):
        chunk = chunk.loc[chunk["Sample"].isin(wanted)]
        if len(chunk):
            parts.append(chunk)
    if not parts:
        return {}
    df = pd.concat(parts, ignore_index=True).rename(
        columns={
            "Sample": "sample",
            "Chromosome": "chrom",
            "Start": "start",
            "End": "end",
            "Modal_HSCN_1": "hscn1",
            "Modal_HSCN_2": "hscn2",
        }
    )
    for c in ("start", "end", "hscn1", "hscn2"):
        df[c] = pd.to_numeric(df[c], errors="coerce")
    df = df.dropna(subset=["start", "end"])
    return {str(k): g.reset_index(drop=True) for k, g in df.groupby("sample")}


def absolute_table(segments: Path, tables: Path, patients: set[str] | None = None) -> pd.DataFrame:
    """One row per (patient, arm): ABSOLUTE LOH call and ABSOLUTE doubling (>= 1)."""
    chosen = independent_recount.choose_samples(pd.read_csv(tables, sep="\t", low_memory=False))
    if patients is not None:
        chosen = chosen[chosen["patient"].isin(patients)]
    by_sample = _load_absolute_segments(segments, set(chosen["sample"]))
    rows = []
    for rec in chosen.to_dict("records"):
        seg = by_sample.get(rec["sample"])
        if seg is None:
            continue
        gd = rec["genome_doublings"]
        wgd = None if pd.isna(gd) else bool(gd >= 1)
        for arm, call in absolute_arm_calls(seg).items():
            rows.append(
                {"patient": rec["patient"], "arm": arm, "absolute_loh": call, "absolute_wgd": wgd}
            )
    return pd.DataFrame(rows, columns=["patient", "arm", "absolute_loh", "absolute_wgd"])


def onca_table(raw: Path, c2p: pd.Series, limit: int | None = None) -> pd.DataFrame:
    """One row per (patient, arm): Onca LOH call and Onca doubling call, primary tumours."""
    reg = load_evolution_registry()
    summary = pd.read_csv(raw / "summary.tsv", sep="\t")
    summary = summary[summary["QC"].astype(str).str.strip() == QC_PASS]
    summary = summary[summary["name"].isin(c2p.index)]
    if limit is not None:
        summary = summary.head(limit)
    rows: list[dict[str, object]] = []
    for rec in cast("Iterable[Any]", summary.itertuples(index=False)):
        name = str(rec.name)
        seg_file = raw / "segments" / f"{name}.segments.txt"
        if not seg_file.exists():
            continue
        try:
            profile = load_profile(
                seg_file, GenomeBuild.GRCH37, purity=float(rec.purity), ploidy=float(rec.ploidy)
            )
        except InputError as exc:
            log.warning("Skipping case %s: %s", name, exc)
            continue
        aneu, _ = execute_tool_with_evidence(AneuploidyTool(), profile)
        wgd_r, _ = execute_tool_with_evidence(WgdTool(), profile)
        if aneu.status is not ToolStatus.OK or aneu.data is None:
            continue
        wgd: bool | None = None
        if wgd_r.status is ToolStatus.OK and wgd_r.data is not None:
            call = wgd_r.data.get("wgd")
            wgd = call if isinstance(call, bool) else None
        states = arm_states(
            profile,
            aneu.data["calls"],
            reg.arm_state_dominant_fraction,
            reg.loh_altered,
            reg.loh_neutral,
        )
        for s in states:
            rows.append(
                {
                    "patient": c2p.loc[name],
                    "arm": s.arm,
                    "onca_loh": s.loh_call,
                    "onca_wgd": wgd,
                }
            )
        del profile
        gc.collect()
    return pd.DataFrame(rows, columns=["patient", "arm", "onca_loh", "onca_wgd"])


def _finite(x: float) -> float | None:
    """None for NaN (kappa is undefined when both callers use a single class)."""
    return x if math.isfinite(x) else None


def _stats(p: pd.DataFrame) -> dict[str, Any]:
    both = p[p["onca_loh"].isin(CALLED) & p["absolute_loh"].isin(CALLED)]
    n = len(both)
    return {
        "n_arms": n,
        "n_tumours": int(both["patient"].nunique()),
        "kappa": _finite(_common.kappa(both["onca_loh"], both["absolute_loh"])) if n else None,
        "agreement": float((both["onca_loh"] == both["absolute_loh"]).mean()) if n else None,
        "excluded_not_called": {
            "onca": int((p["onca_loh"] == "not_called").sum()),
            "absolute": int((p["absolute_loh"] == "not_called").sum()),
            "either": int(
                ((p["onca_loh"] == "not_called") | (p["absolute_loh"] == "not_called")).sum()
            ),
        },
    }


def summarise(pairs: pd.DataFrame) -> dict[str, Any]:
    known = pairs[pairs["onca_wgd"].notna() & pairs["absolute_wgd"].notna()]
    agree = known[known["onca_wgd"].astype(bool) == known["absolute_wgd"].astype(bool)]
    sub = _stats(agree)
    sub["coverage_floor"] = COVERAGE_FLOOR
    n_t = known["patient"].nunique()
    share = agree["patient"].nunique() / n_t if n_t else None
    sub["doubling_agree_share_of_tumours"] = share
    sub["meets_coverage_floor"] = None if share is None else share >= COVERAGE_FLOOR
    return {"all": _stats(pairs), "doubling_agree": sub}


def write_outputs(pairs: pd.DataFrame, out_dir: Path) -> dict[str, Any]:
    out_dir.mkdir(parents=True, exist_ok=True)
    pairs.to_csv(out_dir / "arm_loh_pairs.tsv", sep="\t", index=False)
    summary = summarise(pairs)
    (out_dir / "arm_loh_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    return summary


def main(argv: Sequence[str] | None = None) -> int:
    pancan = _common.pancan_dir()
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--raw", type=Path, default=_common.raw_dir())
    ap.add_argument(
        "--segments", type=Path, default=pancan / "TCGA_mastercalls.abs_segtabs.fixed.txt"
    )
    ap.add_argument(
        "--tables", type=Path, default=pancan / "TCGA_mastercalls.abs_tables_JSedit.fixed.txt"
    )
    ap.add_argument("--limit", type=int, default=None, help="smoke test: first N Onca tumours")
    ap.add_argument("--out-dir", type=Path, default=data_dir() / "validation")
    args = ap.parse_args(argv)
    c2p = _common.case_to_patient(pd.read_csv(args.raw / "summary.tsv", sep="\t"))
    onca = onca_table(args.raw, c2p, args.limit)
    ref = absolute_table(args.segments, args.tables, set(onca["patient"]))
    pairs = onca.merge(ref, on=["patient", "arm"], how="inner")[PAIR_COLUMNS]
    write_outputs(pairs, args.out_dir)
    print(f"wrote {len(pairs)} arm pairs for {pairs['patient'].nunique()} tumours")
    return 0


if __name__ == "__main__":
    sys.exit(main())
