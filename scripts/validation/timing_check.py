"""Checks 1-2: Onca's before/after-doubling labels and tiers against mutation-based timing.

Truth: MutationTimeR per-segment timing on TCGA tumours Onca calls doubled
(scripts/validation/mutation_timing.py). Onca side: the per-arm labels in evolution_labels.tsv
(scripts/validation/build_evolution_paths.py) and the packaged cancer-type paths.

Mutation-timing label of one arm (all inputs are ASCAT hg19 and Onca's own arm coordinates):
  1. Take the timing segments overlapping the arm. The dominant (major, minor) state is the state
     covering the largest share of those segments' overlap; it must cover at least the registry's
     arm_state_dominant_fraction, else the arm is excluded ("mixed_state").
  2. The arm's timing is the clonal-SNV-weighted mean of `time`, `time_lo` and `time_up` over the
     dominant-state segments that have all three (weights = n_clonal_snv). The arm needs at least
     timing_min_clonal_snv_per_arm clonal SNVs over those segments, else "too_few_clonal_snv".
  3. WGD time of the tumour = median `time` of its timing_wgd_state (2:2) segments, with the
     interval [median time_lo, median time_up] of the same segments (so the WGD time's own
     uncertainty widens the "ambiguous" zone instead of being ignored). The 2:2 segments need at
     least timing_min_clonal_snv_wgd_time clonal SNVs in total, else every arm of that tumour is
     excluded ("no_wgd_time"). DRAFT: the definition (median of 2:2 segment timings) is to be
     verified against Gerstung et al. 2020 in Task 12.
  4. Interval logic: arm interval entirely below the WGD interval -> before; entirely above ->
     after; otherwise (including touching) -> ambiguous. Exome data are sparse (many segments with
     time = 1.0 and wide intervals), so the intervals, not the point estimates, decide.

Segments crossing an arm edge contribute only their overlap (weight and SNV count scaled by
overlap / segment length); an arm needs covered share >= timing_min_arm_coverage (draft 0.5, equal
to evolution.labels.MIN_COVERAGE) else "low_coverage".

Which Onca events enter: arm gains, and copy-neutral LOH (an LOH event on an arm with no gain or
loss event). Plain losses never enter (no duplicated allele to time); LOH on a lost arm and LOH on a
gained arm are listed with an exclusion reason and are not in the check. Every threshold is read
from src/onca/data/evolution_checks.json (draft until Task 12).
Copy-neutral LOH APPROXIMATION: evolution_labels.tsv carries only event labels, not Onca's
loh_call/arm_call, so "LOH event on an arm with no gain or loss event" stands in for Onca's
"loh_call == loh and arm_call == neutral". They differ only for arms Onca could not call
(arm_call == not_called): those have no gain/loss event, so this script treats their LOH as
copy-neutral while Onca does not.

Check 1: per kind (gain, copy-neutral LOH, reported separately) agreement and Cohen's kappa on
events both sides label non-ambiguously, the share each side left ambiguous, the number of
tumours and arms, and the excluded counts by reason.
Check 2: per cancer type with at least timing_min_tumours_per_cancer_type qualifying tumours
(a tumour with at least one non-ambiguous mutation-timing label), the share of Onca's before-tier
path events (gain and LOH kinds; events with fewer than timing_min_tumours_per_event
non-ambiguous tumours are skipped and counted) whose mutation-timing majority is also before
(strictly more before than after).
Writes ONCA_DATA_DIR/validation/timing_check_events.tsv and timing_check_summary.json.
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from onca.annotation import Arm, arms
from onca.config import data_dir
from onca.evolution.paths import EvolutionPaths, load_evolution_paths
from onca.evolution.registry import EvolutionRegistry, load_evolution_registry
from onca.genome import GenomeBuild
from scripts.validation import _common
from scripts.validation.mutation_timing import timing_dir

log = logging.getLogger(__name__)

EV = "ev:"
TIMED_KINDS = ("gain", "loh")
NOT_IN_CHECK = ("loss_not_timed", "loh_from_loss_not_timed", "loh_with_gain", "kind_not_timed")
LABELLED = ("before", "after")
EVENT_COLUMNS = [
    "case", "cancer_type", "arm", "kind", "onca_label", "timing_label", "n_snv",
    "time", "time_lo", "time_up", "wgd_time", "wgd_lo", "wgd_up", "timing_major", "timing_minor",
    "excluded",
]  # fmt: skip
SEG_COLUMNS = ["chromosome", "start", "end", "major", "minor", "n_clonal_snv", "time",
               "time_lo", "time_up"]  # fmt: skip


def interval_label(lo: float, up: float, wgd_lo: float, wgd_up: float) -> str:
    if up < wgd_lo:
        return "before"
    if lo > wgd_up:
        return "after"
    return "ambiguous"


def _wgd_time(seg: pd.DataFrame, reg: EvolutionRegistry) -> tuple[float, float, float] | None:
    major, minor = reg.timing_wgd_state
    s = seg[(seg["major"] == major) & (seg["minor"] == minor)]
    s = s.dropna(subset=["time", "time_lo", "time_up"])
    s = s[s["n_clonal_snv"] > 0]
    if s.empty or s["n_clonal_snv"].sum() < reg.timing_min_clonal_snv_wgd_time:
        return None
    return float(s["time"].median()), float(s["time_lo"].median()), float(s["time_up"].median())


def _arm_timing(
    seg: pd.DataFrame, arm: Arm, reg: EvolutionRegistry
) -> tuple[tuple[float, float, float, float] | None, str, tuple[int, int] | None]:
    """((time, lo, up, clonal SNVs), exclusion reason, dominant state) for one arm.

    A segment that crosses the arm edge (e.g. the centromere) contributes only its overlap with the
    arm: both its weight and its clonal SNV count are scaled by overlap / segment length. The arm
    needs covered bp / arm length >= timing_min_arm_coverage (else "low_coverage").
    """
    s = seg[seg["chromosome"].astype(str) == arm.chromosome].copy()
    s["ov"] = np.minimum(s["end"], arm.end) - np.maximum(s["start"], arm.start) + 1
    s = s[s["ov"] > 0]
    if s.empty:
        return None, "no_timing_segments", None
    if s["ov"].sum() / arm.length < reg.timing_min_arm_coverage:
        return None, "low_coverage", None
    s = s.dropna(subset=["major", "minor"])
    if s.empty:
        return None, "no_timing_segments", None
    share = s.groupby(["major", "minor"])["ov"].sum()
    top: Any = share.idxmax()
    state = (int(top[0]), int(top[1]))
    if share.max() / share.sum() < reg.arm_state_dominant_fraction:
        return None, "mixed_state", state
    d = s[(s["major"] == top[0]) & (s["minor"] == top[1])]
    d = d.dropna(subset=["time", "time_lo", "time_up"])
    d = d[d["n_clonal_snv"] > 0]
    w = (d["n_clonal_snv"] * d["ov"] / (d["end"] - d["start"] + 1)).to_numpy(dtype=float)
    n = float(w.sum())
    if n < reg.timing_min_clonal_snv_per_arm:
        return None, "too_few_clonal_snv", state
    t, lo, up = (float(np.average(d[c].to_numpy(dtype=float), weights=w)) for c in
                 ("time", "time_lo", "time_up"))  # fmt: skip
    return (t, lo, up, n), "", state


def _split(col: str) -> tuple[str, str]:
    arm, kind = col[len(EV) :].rsplit("_", 1)
    return arm, kind


def _is_true(v: object) -> bool:
    return v is True or str(v) == "True"


def build_event_table(
    labels: pd.DataFrame, tdir: Path, limit: int | None = None
) -> tuple[pd.DataFrame, dict[str, int]]:
    """One row per Onca arm event of every doubled, non-excluded tumour that has a timing file."""
    reg = load_evolution_registry()
    arm_by_name = {a.name: a for a in arms(GenomeBuild.GRCH37)}
    ev_cols = [c for c in labels.columns if c.startswith(EV)]
    doubled = labels[labels["wgd"].map(_is_true) & (labels["excluded"].fillna("") == "")]
    if limit is not None:
        doubled = doubled.head(limit)
    rows: list[dict[str, Any]] = []
    no_file = zero_match = 0
    arm_chroms = {a.chromosome for a in arm_by_name.values()}
    for rec in doubled.to_dict("records"):
        case = str(rec["case"])
        path = tdir / f"{case}.tsv"
        if not path.exists() or path.stat().st_size == 0:
            no_file += 1
            continue
        seg = pd.read_csv(path, sep="\t", usecols=SEG_COLUMNS, dtype={"chromosome": str})
        wgd = _wgd_time(seg, reg)
        if not set(seg["chromosome"].astype(str)) & set(arm_chroms):
            zero_match += 1
            log.warning("timing file for %s matches no arm chromosome (chr-prefixed names?)", case)
        have = {c: rec[c] for c in ev_cols if isinstance(rec.get(c), str)}
        kinds_by_arm: dict[str, set[str]] = {}
        for c in have:
            arm, kind = _split(c)
            kinds_by_arm.setdefault(arm, set()).add(kind)
        for c, onca in have.items():
            arm, kind = _split(c)
            row: dict[str, Any] = {
                "case": case, "cancer_type": rec["cancer_type"], "arm": arm, "kind": kind,
                "onca_label": onca, "timing_label": None, "n_snv": None, "time": None,
                "time_lo": None, "time_up": None, "wgd_time": None, "wgd_lo": None,
                "wgd_up": None, "timing_major": None, "timing_minor": None, "excluded": "",
            }  # fmt: skip
            others = kinds_by_arm[arm]
            if kind not in TIMED_KINDS:
                row["excluded"] = "loss_not_timed" if kind == "loss" else "kind_not_timed"
            elif kind == "loh" and "loss" in others:
                row["excluded"] = "loh_from_loss_not_timed"
            elif kind == "loh" and "gain" in others:
                row["excluded"] = "loh_with_gain"
            elif wgd is None:
                row["excluded"] = "no_wgd_time"
            else:
                got, reason, state = _arm_timing(seg, arm_by_name[arm], reg)
                if state is not None:
                    row["timing_major"], row["timing_minor"] = state
                if got is None:
                    row["excluded"] = reason
                else:
                    t, lo, up, n = got
                    row.update(
                        timing_label=interval_label(lo, up, wgd[1], wgd[2]),
                        n_snv=n, time=t, time_lo=lo, time_up=up,
                        wgd_time=wgd[0], wgd_lo=wgd[1], wgd_up=wgd[2],
                    )  # fmt: skip
            rows.append(row)
    table = pd.DataFrame(rows, columns=EVENT_COLUMNS)
    return table, {
        "n_labelled_doubled": len(doubled),
        "no_timing_file": no_file,
        "zero_arm_match": zero_match,
    }


def _kind_stats(k: pd.DataFrame) -> dict[str, Any]:
    timed = k[k["timing_label"].notna()]
    both = timed[timed["onca_label"].isin(LABELLED) & timed["timing_label"].isin(LABELLED)]
    n, nt = len(both), len(timed)
    classes = {
        "onca": int(both["onca_label"].nunique()),
        "mutation_timing": int(both["timing_label"].nunique()),
    }
    kappa = _common.kappa(both["onca_label"], both["timing_label"]) if n else None
    kappa_defined = kappa is not None and not np.isnan(kappa)
    excluded = k[k["excluded"] != ""]["excluded"].value_counts()
    return {
        "n_events": n,
        "n_tumours": int(both["case"].nunique()),
        "n_arms": int(both["arm"].nunique()),
        "n_timed_events": nt,
        "agreement": float((both["onca_label"] == both["timing_label"]).mean()) if n else None,
        "kappa": float(kappa) if kappa_defined and kappa is not None else None,
        "kappa_defined": bool(kappa_defined),
        "n_classes": classes,
        "ambiguous_share": {
            "onca": float((timed["onca_label"] == "ambiguous").sum() / nt) if nt else None,
            "mutation_timing": float((timed["timing_label"] == "ambiguous").sum() / nt)
            if nt
            else None,
        },
        "excluded": {str(r): int(c) for r, c in excluded.items()},
    }


def check1(events: pd.DataFrame) -> dict[str, Any]:
    out: dict[str, Any] = {}
    in_check = events[~events["excluded"].isin(NOT_IN_CHECK)]
    for kind in TIMED_KINDS:
        out[kind] = _kind_stats(in_check[in_check["kind"] == kind])
    out["excluded_not_in_check"] = {
        str(r): int(c) for r, c in events[events["excluded"].isin(NOT_IN_CHECK)]["excluded"]
        .value_counts().items()
    }  # fmt: skip
    return out


def check2(events: pd.DataFrame, paths: EvolutionPaths) -> dict[str, Any]:
    reg = load_evolution_registry()
    t = events[events["kind"].isin(TIMED_KINDS) & events["timing_label"].isin(LABELLED)]
    result: dict[str, Any] = {}
    below: list[str] = []
    no_path: list[str] = []
    for ctype, g in t.groupby("cancer_type"):
        n_q = int(g["case"].nunique())
        if str(ctype) not in paths.paths:
            no_path.append(str(ctype))
            continue
        if n_q < reg.timing_min_tumours_per_cancer_type:
            below.append(str(ctype))
            continue
        before_events = [
            e for e in paths.paths[str(ctype)].events
            if e.tier == "before" and e.kind in TIMED_KINDS
        ]  # fmt: skip
        majority = skipped = 0
        for e in before_events:
            arm, kind = e.event_id.rsplit("_", 1)
            lab = g[(g["arm"] == arm) & (g["kind"] == kind)]["timing_label"]
            if len(lab) < reg.timing_min_tumours_per_event:
                skipped += 1
                continue
            majority += int((lab == "before").sum() > (lab == "after").sum())
        n_ev = len(before_events) - skipped
        result[str(ctype)] = {
            "n_qualifying_tumours": n_q,
            "n_before_tier_events": n_ev,
            "n_majority_before": majority,
            "share_majority_before": majority / n_ev if n_ev else None,
            "events_skipped_too_few_tumours": skipped,
        }
    return {
        "cancer_types": result,
        "types_below_minimum": sorted(below),
        "types_without_path": sorted(no_path),
    }


def write_outputs(
    events: pd.DataFrame, tumours: dict[str, int], paths: EvolutionPaths, out_dir: Path
) -> dict[str, Any]:
    out_dir.mkdir(parents=True, exist_ok=True)
    events.to_csv(out_dir / "timing_check_events.tsv", sep="\t", index=False)
    summary = {
        "draft_note": load_evolution_registry().timing_check_draft_note,
        "tumours": tumours,
        "check1": check1(events),
        "check2": check2(events, paths),
    }
    (out_dir / "timing_check_summary.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False) + "\n"
    )
    return summary


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--labels", type=Path, default=data_dir() / "validation/evolution_labels.tsv")
    ap.add_argument("--timing", type=Path, default=timing_dir())
    ap.add_argument("--limit", type=int, default=None, help="smoke test: first N doubled tumours")
    ap.add_argument(
        "--out-dir", type=Path, default=data_dir() / "validation",
        help="use a temp dir for smoke runs",
    )  # fmt: skip
    args = ap.parse_args(argv)
    labels = pd.read_csv(args.labels, sep="\t", low_memory=False)
    events, tumours = build_event_table(labels, args.timing, args.limit)
    write_outputs(events, tumours, load_evolution_paths(), args.out_dir)
    print(f"wrote {len(events)} events for {events['case'].nunique()} tumours")
    return 0


if __name__ == "__main__":
    sys.exit(main())
