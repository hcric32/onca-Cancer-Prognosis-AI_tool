"""Checks 1-2: Onca's before/after-doubling labels and tiers against mutation-based timing.

Truth: POOLED MutationTimeR timing (scripts/validation/mutation_timing_pooled.py), PCAWG-style, on
TCGA tumours Onca calls doubled. Onca side: the per-arm labels in evolution_labels.tsv
(scripts/validation/build_evolution_paths.py) and the packaged cancer-type paths.

Mutation-timing label of one arm (ASCAT hg19 and Onca's own arm coordinates):
  1. The pooled run decides, per arm, coverage (registry timing_min_arm_coverage), the dominant
     (major, minor) state (registry arm_state_dominant_fraction, else "mixed_state"), whether the
     state is timed (registry timing_gain_column_by_major, else "major_not_timed") and whether it
     holds enough SNVs; this script reads that as the pool's status. The arm's SNVs of the
     dominant state were pooled into ONE segment and timed once.
  2. Column by the dominant major copy number (the CN state, never Onca's label): major 3 uses
     `time_2nd` (the gain after doubling), major 4 uses `time` (the gain before doubling); other
     majors are not timed. A missing `time_2nd` is excluded as "no_second_time". The pool needs
     at least timing_min_clonal_snv_per_arm clonal SNVs, else "too_few_clonal_snv".
  3. WGD time of the tumour = the time of the pooled 2:2 pool (all clonal SNVs inside 2:2
     segments, timed once) with MutationTimeR's own interval. It needs at least
     timing_min_clonal_snv_wgd_time clonal SNVs, else every arm of that tumour is excluded
     ("no_wgd_time").
  4. Interval logic: arm interval entirely below the WGD interval -> before; entirely above ->
     after; otherwise (including touching) -> ambiguous. Exome data are sparse, so the intervals,
     not the point estimates, decide.
  FALLBACK (registry timing_pooling_fallback = "snv_weighted"): only when pooling itself failed
  (the pool is "ok" but MutationTimeR returned no time, or the whole tumour's pooled run failed and
  is listed in the pooled summary's failures), the SNV-weighted mean of the per-segment results
  (scripts/validation/mutation_timing.py output, --segment-timing) is used and the row is labelled
  time_method / wgd_method = "weighted_mean_fallback". A pool with too few SNVs, and a tumour
  filtered out for low reads per clonal copy, are never rescued.

CAVEAT "clonal": the pooled table's n_clonal_snv counts SNVs with a defined posterior in
MutationTimeR's single-cluster model, not verified clonal SNVs; subclonal SNVs are forced to
multiplicity 1, which biases times early (also written to the summary's field_notes).

Which Onca events enter: arm gains, and copy-neutral LOH (an LOH event on an arm with no gain or
loss event). Plain losses never enter (no duplicated allele to time); LOH on a lost arm and LOH on a
gained arm are listed with an exclusion reason and are not in the check. Copy-neutral LOH is a
2:0 state (major 2), which is not timed, so it appears as "major_not_timed"; LOH is reported only
and never decides a verdict. Every threshold is read from src/onca/data/evolution_checks.json.
Copy-neutral LOH APPROXIMATION: evolution_labels.tsv carries only event labels, not Onca's
loh_call/arm_call, so "LOH event on an arm with no gain or loss event" stands in for Onca's
"loh_call == loh and arm_call == neutral" (they differ only for arms Onca could not call).

Check 1: per kind (gain, copy-neutral LOH, reported separately) agreement (with a Wilson interval)
and Cohen's kappa on events both sides label non-ambiguously, the share each side left ambiguous,
the number of tumours and arms, the excluded counts by reason, and, for gains, a verdict against
the registry marks: "not_enough_data" unless there are at least min_n clear events (registry),
20 tumours and 10 events in each mutation-timing class; else pass or fail. A breakdown of
qualifying tumours by cancer type (with SNV counts) is written beside it.
Check 2 (two-sided): per cancer type with at least timing_min_tumours_per_cancer_type qualifying
tumours, the share of Onca's before-tier (and after-tier) path gain events whose mutation-timing
majority (strictly more of that label than the other) matches the tier; events with fewer than
timing_min_tumours_per_event clear tumours are skipped. Pooled over types, each tier gets a
one-sided sign test against 0.5 and a verdict (share mark, sign p < 0.05, at least min_n events).
Writes ONCA_DATA_DIR/validation/timing_check_events.tsv and timing_check_summary.json.

Check 1w (`--cohort pcawg`, docs/validation/evolution-checks.md "Check 1w" step 6): the same event
table and check 1 logic on the PCAWG labels (pcawg/evolution_labels_pcawg.tsv) and pooled timings
(pcawg/mutation_timing_pooled), with NO per-segment fallback input, and check 2 skipped (spec
non-goal). It runs only when pcawg/sanity_gate.json says outcome "pass"; a missing or non-passing
gate, or a missing input, writes only {"cohort": "pcawg", "not_run": "<reason>"} and no events
file. Reported only (never decide), under "check1w_reported": gain events where PCAWG also calls
the tumour doubled (doubling_agree), the same without wgd_uncertain tumours
(doubling_agree_certain), and per histology. Writes into ONCA_DATA_DIR/validation/pcawg/.
"""

from __future__ import annotations

import argparse
import json
import logging
import math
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
from scripts.validation.build_evolution_paths import wilson
from scripts.validation.mutation_timing import timing_dir
from scripts.validation.mutation_timing_pooled import ARM_PREFIX, WGD_POOL, pooled_dir
from scripts.validation.pcawg_gate import pcawg_dir

log = logging.getLogger(__name__)

EV = "ev:"
TIMED_KINDS = ("gain", "loh")
NOT_IN_CHECK = ("loss_not_timed", "loh_from_loss_not_timed", "loh_with_gain", "kind_not_timed")
LABELLED = ("before", "after")
CIRCULAR_NOTE = (
    "Partly circular: the mutation-timing model assumes the same order of events as Onca's rule, "
    "so it confirms which side of doubling a gain falls on, not that the simplest history is the "
    "true one."
)
SIGN_TEST_NOTE = (
    "The sign-test p is approximate: events from the same tumours share tumours (and the same "
    "event can enter once per cancer type), so the events are not fully independent."
)
FIELD_NOTES = {
    "n_snv / n_clonal_snv": (
        "n_clonal_snv in the pooled table is the number of SNVs with a defined posterior in "
        "MutationTimeR's single-cluster model (the SNVs that entered the timing), not a verified "
        "clonal count; subclonal SNVs are forced to multiplicity 1, which biases times early."
    ),
}
POOLED = "pooled"
FALLBACK = "weighted_mean_fallback"
POOLED_SUMMARY = "mutation_timing_pooled_summary.json"
EVENT_COLUMNS = [
    "case", "cancer_type", "arm", "kind", "onca_label", "timing_label", "n_snv",
    "time", "time_lo", "time_up", "wgd_time", "wgd_lo", "wgd_up", "timing_major", "timing_minor",
    "timing_column", "time_method", "wgd_method", "tumour_n_snv", "excluded",
]  # fmt: skip
SEG_COLUMNS = ["chromosome", "start", "end", "major", "minor", "n_clonal_snv", "time",
               "time_lo", "time_up", "time_2nd", "time_2nd_lo", "time_2nd_up"]  # fmt: skip

# Thresholds the registry does not (yet) carry as keys: read with getattr under these names, so
# adding the key to the registry changes behaviour without a code change. Listed in the report.
CHECK1_MIN_TUMOURS_FALLBACK = 20  # registry key `check1_min_tumours` (n_definition text only)
CHECK1_MIN_PER_CLASS_FALLBACK = 10  # registry key `check1_min_events_per_class`
SIGN_TEST_ALPHA_FALLBACK = 0.05  # registry key `check2_sign_test_alpha`
# Marks read from the check entries by id; the fallback is used only if the entry is missing.
MARK_FALLBACKS = {
    ("timing_gain_agreement", "min_value"): 0.8,
    ("timing_gain_agreement", "min_n"): 100,
    ("timing_gain_kappa", "min_value"): 0.6,
    ("tiers_before_majority", "min_value"): 0.7,
    ("tiers_before_majority", "min_n"): 10,
    ("tiers_after_majority", "min_value"): 0.7,
    ("tiers_after_majority", "min_n"): 10,
}


FALLBACKS_USED: set[str] = set()  # reset by write_outputs, written to the summary


def _use_fallback(name: str, value: Any) -> Any:
    log.warning("registry has no %s: using the code fallback %r", name, value)
    FALLBACKS_USED.add(f"{name}={value}")
    return value


def _mark(reg: EvolutionRegistry, check_id: str, field: str) -> Any:
    """Mark from the registry check entry. A missing entry uses the logged code fallback; an
    entry that exists but lacks the value is a registry error and fails loudly."""
    entry = next((c for c in reg.checks if c.id == check_id), None)
    if entry is None:
        return _use_fallback(f"{check_id}.{field}", MARK_FALLBACKS[(check_id, field)])
    value = getattr(entry, field, None)
    if value is None:
        raise ValueError(f"registry check {check_id!r} has no {field}")
    return value


def _threshold(reg: EvolutionRegistry, key: str, fallback: float) -> Any:
    if hasattr(reg, key):
        return getattr(reg, key)
    return _use_fallback(key, fallback)


def interval_label(lo: float, up: float, wgd_lo: float, wgd_up: float) -> str:
    if up < wgd_lo:
        return "before"
    if lo > wgd_up:
        return "after"
    return "ambiguous"


def sign_test_p(k: int, n: int) -> float:
    """One-sided exact sign test: P(X >= k) for X ~ Binomial(n, 0.5)."""
    if n <= 0:
        return 1.0
    return float(sum(math.comb(n, i) for i in range(k, n + 1)) / 2**n)


def _fallback_on(reg: EvolutionRegistry, allowed: bool) -> bool:
    return allowed and getattr(reg, "timing_pooling_fallback", "snv_weighted") == "snv_weighted"


def _f(v: Any) -> float | None:
    return None if v is None or pd.isna(v) else float(v)


def _errored(row: Any) -> bool:
    """True when the pooled run recorded an R failure for this pool (r_error column)."""
    v = row.get("r_error")
    return isinstance(v, str) and v != ""


def _gain_cols(reg: EvolutionRegistry, major: int) -> tuple[str, str, str] | None:
    col = reg.timing_gain_column_by_major.get(str(major))
    return None if col is None else (col, f"{col}_lo", f"{col}_up")


# ---- weighted-mean fallback (per-segment table of mutation_timing.py) --------------------------


def _wgd_time_weighted(
    seg: pd.DataFrame, reg: EvolutionRegistry
) -> tuple[float, float, float] | None:
    major, minor = reg.timing_wgd_state
    s = seg[(seg["major"] == major) & (seg["minor"] == minor)]
    s = s.dropna(subset=["time", "time_lo", "time_up"])
    s = s[s["n_clonal_snv"] > 0]
    if s.empty or s["n_clonal_snv"].sum() < reg.timing_min_clonal_snv_wgd_time:
        return None
    w = s["n_clonal_snv"].to_numpy(dtype=float)
    t, lo, up = (float(np.average(s[c].to_numpy(dtype=float), weights=w)) for c in
                 ("time", "time_lo", "time_up"))  # fmt: skip
    return t, lo, up


def arm_dominant_segments(
    seg: pd.DataFrame, arm: Arm, reg: EvolutionRegistry
) -> tuple[pd.DataFrame | None, str, tuple[int, int] | None]:
    """(segments of the dominant state with overlap column `ov`, exclusion reason, state).

    The dominant-state rule of one arm: segments (columns chromosome, start, end, major, minor)
    overlapping the arm must cover at least registry timing_min_arm_coverage of it, and one
    (major, minor) state must hold at least registry arm_state_dominant_fraction of the overlap.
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
    return s[(s["major"] == top[0]) & (s["minor"] == top[1])], "", state


def _arm_timing_weighted(
    seg: pd.DataFrame, arm: Arm, reg: EvolutionRegistry
) -> tuple[tuple[float, float, float, float] | None, str, tuple[int, int] | None]:
    """((time, lo, up, clonal SNVs), exclusion reason, dominant state) for one arm: FALLBACK only.

    A segment that crosses the arm edge contributes only its overlap with the arm: weight and
    clonal SNV count are scaled by overlap / segment length. Column by the dominant major copy
    number (registry timing_gain_column_by_major).
    """
    d, reason, state = arm_dominant_segments(seg, arm, reg)
    if d is None or state is None:
        return None, reason, state
    cols = _gain_cols(reg, state[0])
    if cols is None:
        return None, "major_not_timed", state
    if cols[0] == "time_2nd" and d["time_2nd"].isna().all():
        return None, "no_second_time", state
    if d[cols[0]].isna().all():
        return None, "no_time", state
    d = d.dropna(subset=list(cols))
    d = d[d["n_clonal_snv"] > 0]
    w = (d["n_clonal_snv"] * d["ov"] / (d["end"] - d["start"] + 1)).to_numpy(dtype=float)
    n = float(w.sum())
    if n < reg.timing_min_clonal_snv_per_arm:
        return None, "too_few_clonal_snv", state
    t, lo, up = (float(np.average(d[c].to_numpy(dtype=float), weights=w)) for c in cols)
    return (t, lo, up, n), "", state


# ---- pooled results (mutation_timing_pooled.py output) -----------------------------------------


def _wgd_time(
    pools: pd.DataFrame | None, seg: pd.DataFrame | None, reg: EvolutionRegistry, fallback: bool
) -> tuple[tuple[float, float, float], str] | None:
    """(time, lo, up), method for the tumour's doubling; None -> every arm "no_wgd_time".

    `pools` None means the tumour's whole pooled run failed (fallback only).
    """
    use_fallback = pools is None
    if pools is not None:
        row = pools[pools["pool_id"] == WGD_POOL]
        if row.empty or row.iloc[0]["status"] != "ok":
            return None
        r = row.iloc[0]
        n = _f(r["n_clonal_snv"])
        t, lo, up = _f(r["time"]), _f(r["time_lo"]), _f(r["time_up"])
        if n is not None and n < reg.timing_min_clonal_snv_wgd_time:
            return None
        if t is not None and lo is not None and up is not None:
            return (t, lo, up), POOLED
        use_fallback = _errored(r) or n is None  # R failed for this pool: pooling failed
    if use_fallback and _fallback_on(reg, fallback) and seg is not None:
        got = _wgd_time_weighted(seg, reg)
        if got is not None:
            return got, FALLBACK
    return None


def _arm_timing(
    pools: pd.DataFrame | None,
    seg: pd.DataFrame | None,
    arm: Arm,
    reg: EvolutionRegistry,
    fallback: bool,
) -> tuple[tuple[float, float, float, float] | None, str, tuple[int, int] | None, str]:
    """((time, lo, up, clonal SNVs), exclusion reason, dominant state, method) for one arm."""

    def weighted() -> tuple[Any, str, Any, str]:
        if seg is None or not _fallback_on(reg, fallback):
            return None, "pooling_failed", None, ""
        got, reason, state = _arm_timing_weighted(seg, arm, reg)
        return got, reason, state, FALLBACK

    if pools is None:
        return weighted()
    row = pools[pools["pool_id"] == ARM_PREFIX + arm.name]
    if row.empty:
        return None, "no_timing_segments", None, ""
    r = row.iloc[0]
    state = None if pd.isna(r["major"]) else (int(r["major"]), int(r["minor"]))
    if r["status"] != "ok" or state is None:
        return None, str(r["status"]), state, ""
    cols = _gain_cols(reg, state[0])
    if cols is None:
        return None, "major_not_timed", state, ""
    n = _f(r["n_clonal_snv"])
    if n is not None and n < reg.timing_min_clonal_snv_per_arm:
        return None, "too_few_clonal_snv", state, ""
    if n is None or _errored(r):  # R failed for this pool: pooling failed, not "no time"
        got, reason, st, method = weighted()
        return got, reason, st or state, method
    vals = [_f(r[c]) for c in cols]
    if any(v is None for v in vals):
        # MutationTimeR ran but gave no time: say which one is missing
        second = cols[0] == "time_2nd" and _f(r["time"]) is not None
        return None, "no_second_time" if second else "no_time", state, ""
    return (vals[0], vals[1], vals[2], n), "", state, POOLED  # type: ignore[return-value]


def _split(col: str) -> tuple[str, str]:
    arm, kind = col[len(EV) :].rsplit("_", 1)
    return arm, kind


def _is_true(v: object) -> bool:
    return v is True or str(v) == "True"


def _read_summary(tdir: Path) -> dict[str, Any]:
    path = tdir / POOLED_SUMMARY
    try:
        return json.loads(path.read_text()) if path.exists() else {}
    except (ValueError, OSError):
        return {}


def build_event_table(
    labels: pd.DataFrame, tdir: Path, limit: int | None = None, seg_dir: Path | None = None
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """One row per Onca arm event of every doubled, non-excluded tumour with a pooled result.

    `tdir` holds the pooled files; `seg_dir` (optional) the per-segment files used only for the
    labelled weighted-mean fallback.
    """
    reg = load_evolution_registry()
    arm_by_name = {a.name: a for a in arms(GenomeBuild.GRCH37)}
    ev_cols = [c for c in labels.columns if c.startswith(EV)]
    doubled = labels[labels["wgd"].map(_is_true) & (labels["excluded"].fillna("") == "")]
    if limit is not None:
        doubled = doubled.head(limit)
    summary = _read_summary(tdir)
    failed = set(summary.get("failures", {}))
    rows: list[dict[str, Any]] = []
    no_file = zero_match = 0
    by_type: dict[str, dict[str, int]] = {}
    for rec in doubled.to_dict("records"):
        case = str(rec["case"])
        counts = by_type.setdefault(str(rec["cancer_type"]), {"doubled": 0, "with_timing_file": 0})
        counts["doubled"] += 1
        seg: pd.DataFrame | None = None
        seg_path = seg_dir / f"{case}.tsv" if seg_dir is not None else None
        if seg_path is not None and seg_path.exists() and seg_path.stat().st_size > 0:
            seg = pd.read_csv(seg_path, sep="\t", usecols=SEG_COLUMNS, dtype={"chromosome": str})
        path = tdir / f"{case}.tsv"
        pools: pd.DataFrame | None = None
        if path.exists() and path.stat().st_size > 0:
            pools = pd.read_csv(path, sep="\t", dtype={"pool_id": str, "arm": str})
            arm_rows = pools[pools["kind"] == "arm"]
            if not arm_rows.empty and not set(arm_rows["arm"].astype(str)) & set(arm_by_name):
                zero_match += 1
                log.warning("pooled file for %s matches no Onca arm (naming mismatch?)", case)
        elif not (case in failed and seg is not None and _fallback_on(reg, True)):
            no_file += 1
            continue
        counts["with_timing_file"] += 1
        wgd_got = _wgd_time(pools, seg, reg, True)
        n_snv = None if pools is None else _f(pools["tumour_n_snv"].iloc[0])
        have = {c: rec[c] for c in ev_cols if isinstance(rec.get(c), str)}
        kinds_by_arm: dict[str, set[str]] = {}
        for c in have:
            arm, kind = _split(c)
            kinds_by_arm.setdefault(arm, set()).add(kind)
        for c, onca in have.items():
            arm, kind = _split(c)
            row: dict[str, Any] = dict.fromkeys(EVENT_COLUMNS)
            row.update(
                case=case, cancer_type=rec["cancer_type"], arm=arm, kind=kind, onca_label=onca,
                tumour_n_snv=n_snv, excluded="",
            )  # fmt: skip
            others = kinds_by_arm[arm]
            if kind not in TIMED_KINDS:
                row["excluded"] = "loss_not_timed" if kind == "loss" else "kind_not_timed"
            elif kind == "loh" and "loss" in others:
                row["excluded"] = "loh_from_loss_not_timed"
            elif kind == "loh" and "gain" in others:
                row["excluded"] = "loh_with_gain"
            elif wgd_got is None:
                row["excluded"] = "no_wgd_time"
            else:
                got, reason, state, method = _arm_timing(pools, seg, arm_by_name[arm], reg, True)
                if state is not None:
                    row["timing_major"], row["timing_minor"] = state
                if got is None:
                    row["excluded"] = reason
                else:
                    t, lo, up, n = got
                    wgd, wgd_method = wgd_got
                    cols = _gain_cols(reg, state[0]) if state else None
                    row.update(
                        timing_label=interval_label(lo, up, wgd[1], wgd[2]),
                        n_snv=n, time=t, time_lo=lo, time_up=up,
                        wgd_time=wgd[0], wgd_lo=wgd[1], wgd_up=wgd[2],
                        timing_column=cols[0] if cols else None,
                        time_method=method, wgd_method=wgd_method,
                    )  # fmt: skip
            rows.append(row)
    table = pd.DataFrame(rows, columns=EVENT_COLUMNS)
    tumours: dict[str, Any] = {
        "n_labelled_doubled": len(doubled),
        "no_timing_file": no_file,
        "zero_arm_match": zero_match,
        "doubled_by_type": by_type,
    }
    if "skipped_low_reads_per_clonal_copy" in summary:
        tumours["skipped_low_reads_per_clonal_copy"] = len(
            summary["skipped_low_reads_per_clonal_copy"]
        )
    return table, tumours


# ---- check 1 ----------------------------------------------------------------------------------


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
    agree_k = int((both["onca_label"] == both["timing_label"]).sum()) if n else 0
    methods = timed["time_method"] if "time_method" in timed.columns else pd.Series(dtype=object)
    return {
        "n_events": n,
        "n_tumours": int(both["case"].nunique()),
        "n_arms": int(both["arm"].nunique()),
        "n_timed_events": nt,
        "n_fallback_events": int((methods == FALLBACK).sum()),
        "agreement": float(agree_k / n) if n else None,
        "agreement_wilson95": [float(x) for x in wilson(agree_k, n)] if n else None,
        "kappa": float(kappa) if kappa_defined and kappa is not None else None,
        "kappa_defined": bool(kappa_defined),
        "n_classes": classes,
        "n_by_timing_class": {c: int((both["timing_label"] == c).sum()) for c in LABELLED},
        "ambiguous_share": {
            "onca": float((timed["onca_label"] == "ambiguous").sum() / nt) if nt else None,
            "mutation_timing": float((timed["timing_label"] == "ambiguous").sum() / nt)
            if nt
            else None,
        },
        "excluded": {str(r): int(c) for r, c in excluded.items()},
    }


def _gain_verdict(stats: dict[str, Any], reg: EvolutionRegistry) -> dict[str, Any]:
    """pass / fail / not_enough_data for gains, from the registry's check-1 entries."""
    marks = {
        "min_agreement": _mark(reg, "timing_gain_agreement", "min_value"),
        "min_kappa": _mark(reg, "timing_gain_kappa", "min_value"),
        "min_events": _mark(reg, "timing_gain_agreement", "min_n"),
        "min_tumours": _threshold(reg, "check1_min_tumours", CHECK1_MIN_TUMOURS_FALLBACK),
        "min_events_per_class": _threshold(
            reg, "check1_min_events_per_class", CHECK1_MIN_PER_CLASS_FALLBACK
        ),
    }
    reasons: list[str] = []
    if stats["n_events"] < marks["min_events"]:
        reasons.append(f"{stats['n_events']} clear events, need {marks['min_events']}")
    if stats["n_tumours"] < marks["min_tumours"]:
        reasons.append(f"{stats['n_tumours']} tumours, need {marks['min_tumours']}")
    for label, count in stats["n_by_timing_class"].items():
        if count < marks["min_events_per_class"]:
            reasons.append(
                f"{count} events in mutation-timing class '{label}', "
                f"need {marks['min_events_per_class']} per class"
            )
    if reasons:
        return {"outcome": "not_enough_data", "reasons": reasons, "marks": marks}
    if stats["agreement"] is not None and stats["agreement"] < marks["min_agreement"]:
        # a failing agreement is reported as such, even when kappa is also undefined
        return {
            "outcome": "fail",
            "reasons": [f"agreement {stats['agreement']:.3f} below {marks['min_agreement']:g}"],
            "marks": marks,
        }
    if stats["kappa"] is None:  # one class on a side: kappa is undefined, not a failure
        return {"outcome": "kappa_undefined", "reasons": ["kappa undefined"], "marks": marks}
    ok = (
        stats["agreement"] is not None
        and stats["agreement"] >= marks["min_agreement"]
        and stats["kappa"] is not None
        and stats["kappa"] >= marks["min_kappa"]
    )
    return {"outcome": "pass" if ok else "fail", "reasons": [], "marks": marks}


def check1(events: pd.DataFrame, reg: EvolutionRegistry | None = None) -> dict[str, Any]:
    reg = reg or load_evolution_registry()
    out: dict[str, Any] = {}
    in_check = events[~events["excluded"].isin(NOT_IN_CHECK)]
    for kind in TIMED_KINDS:
        stats = _kind_stats(in_check[in_check["kind"] == kind])
        stats["verdict"] = (
            _gain_verdict(stats, reg) if kind == "gain" else {"outcome": "reported_only"}
        )
        out[kind] = stats
    out["excluded_not_in_check"] = {
        str(r): int(c) for r, c in events[events["excluded"].isin(NOT_IN_CHECK)]["excluded"]
        .value_counts().items()
    }  # fmt: skip
    return out


def _median(values: pd.Series) -> float | None:
    v = values.dropna()
    return float(v.median()) if len(v) else None


def qualifying_by_type(
    events: pd.DataFrame, doubled_by_type: dict[str, dict[str, int]]
) -> dict[str, Any]:
    """Per cancer type: doubled tumours, tumours with a timing result, qualifying tumours (at
    least one gain event both sides label clearly) and clear events, with median tumour SNV counts
    (qualifying vs all tumours that have event rows), so the result's reach is visible."""
    gain = events[events["kind"] == "gain"]
    clear = gain[gain["onca_label"].isin(LABELLED) & gain["timing_label"].isin(LABELLED)]
    timing_clear = gain[gain["timing_label"].isin(LABELLED)]
    has_snv = "tumour_n_snv" in events.columns
    out: dict[str, Any] = {}
    for ctype in sorted(set(doubled_by_type) | set(events["cancer_type"].astype(str))):
        d = doubled_by_type.get(ctype, {})
        sel = events["cancer_type"].astype(str) == ctype
        cl = clear[clear["cancer_type"].astype(str) == ctype]
        per_tumour = events[sel].groupby("case")["tumour_n_snv"].first() if has_snv else None
        qual = sorted(cl["case"].unique())
        out[ctype] = {
            "n_doubled": int(d.get("doubled", 0)),
            "n_with_timing_file": int(d.get("with_timing_file", 0)),
            "n_qualifying": len(qual),
            "n_clear_events": len(cl),
            "n_timing_clear_tumours": int(
                timing_clear[timing_clear["cancer_type"].astype(str) == ctype]["case"].nunique()
            ),
            "median_tumour_n_snv_qualifying": None
            if per_tumour is None
            else _median(per_tumour.reindex(qual)),
            "median_tumour_n_snv_with_events": None if per_tumour is None else _median(per_tumour),
        }
    return out


# ---- check 2 ----------------------------------------------------------------------------------


def _tier_counts(
    g: pd.DataFrame, path: Any, tier: str, kinds: tuple[str, ...], min_event: int
) -> tuple[int, int, int]:
    """(events evaluated, events whose mutation-timing majority matches the tier, skipped)."""
    other = "after" if tier == "before" else "before"
    evaluated = match = skipped = 0
    for e in path.events:
        if e.tier != tier or e.kind not in kinds:
            continue
        arm, kind = e.event_id.rsplit("_", 1)
        lab = g[(g["arm"] == arm) & (g["kind"] == kind)]["timing_label"]
        if len(lab) < min_event:
            skipped += 1
            continue
        evaluated += 1
        match += int((lab == tier).sum() > (lab == other).sum())
    return evaluated, match, skipped


def _tier_result(n: int, k: int, tier: str, reg: EvolutionRegistry) -> dict[str, Any]:
    cid = f"tiers_{tier}_majority"
    marks = {
        "min_share": _mark(reg, cid, "min_value"),
        "min_events": _mark(reg, cid, "min_n"),
        "sign_test_alpha": _threshold(reg, "check2_sign_test_alpha", SIGN_TEST_ALPHA_FALLBACK),
    }
    p = sign_test_p(k, n)
    share = k / n if n else None
    if n < marks["min_events"]:
        outcome = "not_enough_data"
    else:
        ok = share is not None and share >= marks["min_share"] and p < marks["sign_test_alpha"]
        outcome = "pass" if ok else "fail"
    return {
        "n_events": n, "n_match": k, "share": share, "sign_test_p": p,
        "wilson95": [float(x) for x in wilson(k, n)] if n else None,
        "outcome": outcome, "marks": marks,
    }  # fmt: skip


def _check2_kinds(
    events: pd.DataFrame, paths: EvolutionPaths, kinds: tuple[str, ...], reg: EvolutionRegistry
) -> tuple[dict[str, Any], list[str], list[str], dict[str, list[int]]]:
    t = events[events["kind"].isin(kinds) & events["timing_label"].isin(LABELLED)]
    per_type: dict[str, Any] = {}
    below: list[str] = []
    no_path: list[str] = []
    pooled = {"before": [0, 0], "after": [0, 0]}
    for ctype, g in t.groupby("cancer_type"):
        n_q = int(g["case"].nunique())
        if str(ctype) not in paths.paths:
            no_path.append(str(ctype))
            continue
        if n_q < reg.timing_min_tumours_per_cancer_type:
            below.append(str(ctype))
            continue
        path = paths.paths[str(ctype)]
        res: dict[str, Any] = {"n_qualifying_tumours": n_q}
        skipped_total = 0
        for tier in ("before", "after"):
            n, k, skipped = _tier_counts(g, path, tier, kinds, reg.timing_min_tumours_per_event)
            skipped_total += skipped
            res[f"n_{tier}_tier_events"] = n
            res[f"n_majority_{tier}"] = k
            res[f"share_majority_{tier}"] = k / n if n else None
            pooled[tier][0] += n
            pooled[tier][1] += k
        res["events_skipped_too_few_tumours"] = skipped_total
        per_type[str(ctype)] = res
    return per_type, below, no_path, pooled


def check2(
    events: pd.DataFrame, paths: EvolutionPaths, reg: EvolutionRegistry | None = None
) -> dict[str, Any]:
    reg = reg or load_evolution_registry()
    per_type, below, no_path, pooled = _check2_kinds(events, paths, ("gain",), reg)
    _, _, _, loh = _check2_kinds(events, paths, ("loh",), reg)
    return {
        "sign_test_note": SIGN_TEST_NOTE,
        "cancer_types": per_type,
        "types_below_minimum": sorted(below),
        "types_without_path": sorted(no_path),
        "pooled": {tier: _tier_result(n, k, tier, reg) for tier, (n, k) in pooled.items()},
        "pooled_loh_reported": {
            tier: {"n_events": n, "n_match": k, "share": k / n if n else None}
            for tier, (n, k) in loh.items()
        },
    }


# ---- check 1w (PCAWG) ---------------------------------------------------------------------------

CHECK2_SKIPPED_PCAWG = {"skipped": "not run on PCAWG (spec non-goal)"}
SUMMARY_FILE = "timing_check_summary.json"
EVENTS_FILE = "timing_check_events.tsv"


def attempt_file_block(path: Path, gate: dict[str, Any]) -> str | None:
    """An explicit gate file counts only with a passing sanity_gate_attempt{N}.json beside it."""
    attempt = gate.get("attempt")
    twin = path.parent / f"sanity_gate_attempt{attempt}.json"
    try:
        said = json.loads(twin.read_text()).get("outcome")
    except (ValueError, OSError, AttributeError):
        return (
            f"sanity gate {path.name} has no readable matching {twin.name}; treated as not passed"
        )
    if said != "pass":
        return f"sanity gate {twin.name} outcome {said}; treated as not passed"
    return None


def sanity_gate_block(path: Path, explicit: bool = False) -> str | None:
    """None when the sanity gate passed; else the not_run reason (check 1w step 5).

    `explicit` (a --sanity-gate override) also requires the matching attempt file."""
    if not path.exists():
        return f"sanity gate not run ({path.name} missing); check 1w needs a passing gate"
    try:
        gate = json.loads(path.read_text())
    except (ValueError, OSError) as exc:
        return f"sanity gate result unreadable ({path.name}: {exc})"
    outcome = gate.get("outcome")
    if outcome == "pass":
        return attempt_file_block(path, gate) if explicit else None
    reason = f"sanity gate attempt {gate.get('attempt')} outcome {outcome}"
    if gate.get("not_run_reason"):
        reason += f" ({gate['not_run_reason']})"
    return reason + "; check 1w runs only after a passing gate"


def write_not_run(out_dir: Path, cohort: str, reason: str) -> dict[str, Any]:
    """Only the not_run summary; a stale events file from an earlier run is removed."""
    out_dir.mkdir(parents=True, exist_ok=True)
    stale = out_dir / EVENTS_FILE
    if stale.exists():
        log.warning("removing stale %s (check not run)", stale)
        stale.unlink()
    summary = {"cohort": cohort, "not_run": reason}
    (out_dir / SUMMARY_FILE).write_text(json.dumps(summary, indent=2) + "\n")
    return summary


def _true_flag(v: object) -> bool:
    return str(v).strip().lower() == "true"


def check1w_reported(events: pd.DataFrame, labels: pd.DataFrame) -> dict[str, Any]:
    """Reported-only subsets of the in-check gain events (never decide)."""
    gain = events[~events["excluded"].isin(NOT_IN_CHECK) & (events["kind"] == "gain")]
    lab = labels.assign(case=labels["case"].astype(str)).drop_duplicates("case").set_index("case")
    case = gain["case"].astype(str)
    pcawg_wgd = case.map(lab["wgd_status_pcawg"].astype(str)) == "wgd"
    known = case.map(lab["wgd_uncertain"].notna() & (lab["wgd_uncertain"].astype(str) != ""))
    uncertain = case.map(lab["wgd_uncertain"].map(_true_flag))
    certain = pcawg_wgd & known.fillna(False).astype(bool) & ~uncertain.fillna(True).astype(bool)
    return {
        "note": "reported only; never decides the check 1w outcome",
        "doubling_agree": _kind_stats(gain[pcawg_wgd]),
        "doubling_agree_certain": _kind_stats(gain[certain]),
        "by_histology": {
            str(h): _kind_stats(g) for h, g in gain.groupby(gain["cancer_type"].astype(str))
        },
    }


def write_outputs(
    events: pd.DataFrame,
    tumours: dict[str, Any],
    paths: EvolutionPaths,
    out_dir: Path,
    run_check2: bool = True,
    cohort: str | None = None,
    reported: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """`cohort` / `reported` are written only when given (PCAWG); the TCGA summary is unchanged."""
    out_dir.mkdir(parents=True, exist_ok=True)
    reg = load_evolution_registry()
    FALLBACKS_USED.clear()
    events.to_csv(out_dir / EVENTS_FILE, sep="\t", index=False)
    summary: dict[str, Any] = {} if cohort is None else {"cohort": cohort}
    summary |= {
        "draft_note": reg.timing_check_draft_note,
        "circular_note": CIRCULAR_NOTE,
        "field_notes": FIELD_NOTES,
        "timing_methods": {
            "wgd": reg.timing_wgd_time_method,
            "arm": reg.timing_arm_time_method,
            "fallback": getattr(reg, "timing_pooling_fallback", "snv_weighted"),
            "gain_column_by_major": reg.timing_gain_column_by_major,
        },
        "tumours": tumours,
        "check1": check1(events, reg),
        "qualifying_by_type": qualifying_by_type(events, tumours.get("doubled_by_type", {})),
        "check2": check2(events, paths, reg) if run_check2 else CHECK2_SKIPPED_PCAWG,
    }
    if reported is not None:
        summary["check1w_reported"] = reported
    summary["fallbacks_used"] = sorted(FALLBACKS_USED)
    (out_dir / SUMMARY_FILE).write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    return summary


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--cohort", choices=("tcga", "pcawg"), default="tcga",
        help="pcawg = check 1w (PCAWG defaults, sanity gate required, no fallback, no check 2)",
    )  # fmt: skip
    ap.add_argument("--labels", type=Path, default=None)
    ap.add_argument("--timing", type=Path, default=None, help="pooled results directory")
    ap.add_argument(
        "--segment-timing", type=Path, default=None,
        help="per-segment results, used only for the labelled weighted-mean fallback (TCGA only)",
    )  # fmt: skip
    ap.add_argument("--limit", type=int, default=None, help="smoke test: first N doubled tumours")
    ap.add_argument("--out-dir", type=Path, default=None, help="use a temp dir for smoke runs")
    ap.add_argument(
        "--sanity-gate", type=Path, default=None,
        help="PCAWG only: sanity gate result (default pcawg/sanity_gate.json)",
    )  # fmt: skip
    args = ap.parse_args(argv)
    if args.cohort == "tcga":
        labels_path = args.labels or data_dir() / "validation/evolution_labels.tsv"
        labels = pd.read_csv(labels_path, sep="\t", low_memory=False)
        seg_dir = args.segment_timing or timing_dir()
        events, tumours = build_event_table(
            labels, args.timing or pooled_dir(), args.limit, seg_dir
        )
        out_dir = args.out_dir or data_dir() / "validation"
        write_outputs(events, tumours, load_evolution_paths(), out_dir)
        print(f"wrote {len(events)} events for {events['case'].nunique()} tumours")
        return 0
    if args.segment_timing is not None:
        ap.error("--segment-timing is not allowed with --cohort pcawg (no fallback timing input)")
    if args.limit is not None and args.out_dir is None:
        ap.error("--limit with --cohort pcawg needs --out-dir (a smoke run must not overwrite)")
    pdir = pcawg_dir()
    labels_path = args.labels or pdir / "evolution_labels_pcawg.tsv"
    tdir = args.timing or pdir / "mutation_timing_pooled"
    out_dir = args.out_dir or pdir
    # the sanity gate decides before any label-timing comparison (build_event_table)
    reason = sanity_gate_block(
        args.sanity_gate or pdir / "sanity_gate.json", explicit=args.sanity_gate is not None
    )
    if reason is None:
        missing = [str(p) for p in (labels_path, tdir) if not p.exists()]
        reason = f"missing input: {', '.join(missing)}" if missing else None
    if reason is not None:
        write_not_run(out_dir, "pcawg", reason)
        print(f"check 1w not run: {reason}")
        return 0
    labels = pd.read_csv(labels_path, sep="\t", low_memory=False)
    events, tumours = build_event_table(labels, tdir, args.limit, None)
    write_outputs(
        events, tumours, load_evolution_paths(), out_dir, run_check2=False, cohort="pcawg",
        reported=check1w_reported(events, labels),
    )  # fmt: skip
    print(f"check 1w: wrote {len(events)} events for {events['case'].nunique()} tumours")
    return 0


if __name__ == "__main__":
    sys.exit(main())
