"""Check 1w step 7: GRITIC cross-check of Onca's and MutationTimeR's gain labels (reported only).

GRITIC (Baker et al., Cancer Discovery 2024; Zenodo 12010145, CC-BY-4.0) times each gain node of
every possible route to a segment's copy-number state, with a posterior probability per route.
Its PCAWG route table (`complete_route_table_PCAWG.tsv` inside `PCAWG_timing_data.zip`, ~386 MB,
GRCh37) is streamed from the zip in chunks; it is never extracted or loaded whole. One row is one
gain node of one route of one segment.

Route class ("gain before WGD"), per docs/validation/evolution-checks.md "Check 1w" step 7:
  - A gain node is before the WGD when its `Timing` < `WGD_Timing` (strict; a tie is not before).
    The WGD itself is not a node in the route table, so only gains are compared.
  - Main rule, as gritic_analysis/arm_pre_post.py reads it: its Pre_WGD_Gain comes from
    pre_post_non_gain.py (get_pre_post_sum_table_wgd_absolute), which flags a route pre-WGD when
    ANY of its gain nodes has Timing < WGD_Timing. So a route is "before" if at least one gain
    node is before the WGD and "after" if every gain node is at or after it. For Onca this is the
    question "did this arm gain before doubling?", which is what an Onca "before" asserts; an
    Onca "after" asserts the arm's extra copy came after doubling with no earlier gain needed.
  - Sensitivity (reported, never instead): a route is "before" only if ALL its gain nodes are
    before the WGD (the latest gain decides), under `sensitivity_all_gains_before`.
  - Route probabilities are normalised per segment (routes with no gain node have no rows, so
    they cannot enter). Tumours GRITIC does not call doubled (no `WGD_Timing`) give no call.
Arm call: segments are mapped to Onca's GRCh37 arms with timing_check's dominant-state rule
(registry timing_min_arm_coverage, arm_state_dominant_fraction; only segments present in the route
table, i.e. segments with a gain, count). The arm's p_before is the overlap-weighted mean of its
dominant-state segments' p_before. Clear rule (addendum `gritic.clear_posterior`): before if
p_before >= clear, after if 1 - p_before >= clear, else ambiguous.
Join: `Sample_ID` = `icgc_sample_id` of 2018-07-24-wgdMrcaTiming.txt, whose `uuid` is the case
(aliquot) of the check 1w events table (pcawg/timing_check_events.tsv).
Compared on gain events: Onca vs GRITIC, and MutationTimeR vs GRITIC, with timing_check's
_kind_stats on events both sides label before/after. In each stats block the first rater is
reported under the "onca" key and GRITIC under "mutation_timing" (the _kind_stats key names).
Build GRCh37 is checked from the coordinates; a different build, no joined tumour or a missing
input writes not_run with the reason. GRITIC never changes any check outcome.
Writes ONCA_DATA_DIR/validation/pcawg/gritic_crosscheck_summary.json.
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
import zipfile
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from onca.annotation import Arm, arms
from onca.evolution.registry import EvolutionRegistry, load_evolution_registry, load_wgs_addendum
from onca.genome import GenomeBuild, chromosome_length
from scripts.validation.pcawg_gate import GRITIC_FILE, pcawg_dir
from scripts.validation.timing_check import (
    EVENTS_FILE,
    LABELLED,
    _kind_stats,
    arm_dominant_segments,
)

log = logging.getLogger(__name__)

ROUTE_TABLE = "complete_route_table_PCAWG.tsv"
SUMMARY_FILE = "gritic_crosscheck_summary.json"
TIMING_TABLE = "evolution_and_heterogeneity/2018-07-24-wgdMrcaTiming.txt"
USECOLS = [
    "Segment_ID", "Chromosome", "Segment_Start", "Segment_End", "Major_CN", "Minor_CN", "Route",
    "Probability", "Timing", "WGD_Timing", "Sample_ID",
]  # fmt: skip
SEG_KEYS = ["case", "Segment_ID", "Chromosome", "Segment_Start", "Segment_End", "Major_CN",
            "Minor_CN"]  # fmt: skip
ROUTE_KEYS = [*SEG_KEYS, "Route"]
CALL_COLUMNS = ["case", "arm", "p_before", "gritic_label"]
ROUND_KB = 1000  # GRITIC coordinates are rounded to 1 kb
NOTE = "reported only; GRITIC never changes any check outcome"
ROUTE_RULE = (
    "gain node before WGD iff Timing < WGD_Timing; a route is 'before' iff ANY of its gain nodes "
    "is before WGD (GRITIC pre_post_non_gain.py, used by arm_pre_post.py); route Probability "
    "normalised per segment; arm = overlap-weighted mean over dominant-state segments"
)
SIDES = "first rater under 'onca', GRITIC under 'mutation_timing' (timing_check._kind_stats keys)"


def reduce_routes(nodes: pd.DataFrame) -> pd.DataFrame:
    """Node rows -> one row per (segment, route) with flags `any_before` (at least one gain node
    before the WGD) and `all_before` (every one), plus `n_nodes`. Rows without a WGD time (GRITIC
    calls the tumour not doubled) are dropped."""
    n = nodes.dropna(subset=["WGD_Timing", "Timing"]).copy()
    n["pre"] = n["Timing"] < n["WGD_Timing"]
    g = n.groupby(ROUTE_KEYS, dropna=False, sort=False)
    out = g.agg(
        Probability=("Probability", "first"), any_before=("pre", "any"), all_before=("pre", "all"),
        n_nodes=("pre", "size"),
    )  # fmt: skip
    return out.reset_index()


def merge_route_parts(parts: pd.DataFrame) -> pd.DataFrame:
    """Recombine reduced routes whose node rows fell into different chunks."""
    g = parts.groupby(ROUTE_KEYS, dropna=False, sort=False)
    out = g.agg(
        Probability=("Probability", "first"), any_before=("any_before", "any"),
        all_before=("all_before", "all"), n_nodes=("n_nodes", "sum"),
    )  # fmt: skip
    return out.reset_index()


def _segment_p(routes: pd.DataFrame, flag: str) -> pd.DataFrame:
    r = routes.assign(w=routes["Probability"].astype(float))
    r["wf"] = r["w"] * r[flag].astype(float)
    seg = r.groupby(SEG_KEYS, dropna=False, sort=False)[["w", "wf"]].sum().reset_index()
    seg = seg[seg["w"] > 0]
    seg["p_before"] = seg["wf"] / seg["w"]
    return seg.rename(
        columns={"Chromosome": "chromosome", "Segment_Start": "start", "Segment_End": "end",
                 "Major_CN": "major", "Minor_CN": "minor"}
    )  # fmt: skip


def _label(p: float, clear: float) -> str:
    if p >= clear:
        return "before"
    if 1.0 - p >= clear:
        return "after"
    return "ambiguous"


def arm_calls(
    routes: pd.DataFrame,
    arm_list: Sequence[Arm],
    reg: EvolutionRegistry,
    clear: float,
    flag: str = "any_before",
) -> pd.DataFrame:
    """One row per (case, arm) GRITIC can call: p_before and before / after / ambiguous.

    `routes` is reduce_routes output (with `case`); `flag` picks the route class column
    ("any_before" = GRITIC's own pre flag, the main rule; "all_before" = the sensitivity).
    """
    if routes.empty:
        return pd.DataFrame(columns=CALL_COLUMNS)
    seg = _segment_p(routes, flag)
    seg["chromosome"] = seg["chromosome"].astype(str).str.removeprefix("chr")
    rows: list[dict[str, Any]] = []
    for case, s in seg.groupby("case", sort=True):
        chroms = set(s["chromosome"])
        for arm in arm_list:
            if arm.chromosome not in chroms:
                continue
            d, _reason, _state = arm_dominant_segments(s, arm, reg)
            if d is None:
                continue
            p = float(np.average(d["p_before"].to_numpy(float), weights=d["ov"].to_numpy(float)))
            rows.append(dict(case=case, arm=arm.name, p_before=p, gritic_label=_label(p, clear)))
    return pd.DataFrame(rows, columns=CALL_COLUMNS)


def infer_build(max_end: dict[str, int]) -> str:
    """GRCh37 / GRCh38 from the largest segment end per chromosome (1 kb rounding allowed):
    every end must fit the build and at least one must exceed the other build's length."""

    def fits(b: GenomeBuild) -> bool:
        return all(e <= chromosome_length(b, c) + ROUND_KB for c, e in max_end.items())

    def beyond(b: GenomeBuild) -> bool:
        return any(e > chromosome_length(b, c) + ROUND_KB for c, e in max_end.items())

    known = {c: e for c, e in max_end.items() if c in {str(i) for i in range(1, 23)} | {"X"}}
    if not known:
        return "unknown"
    max_end = known
    g37, g38 = GenomeBuild.GRCH37, GenomeBuild.GRCH38
    if fits(g37) and beyond(g38):
        return "GRCh37"
    if fits(g38) and beyond(g37):
        return "GRCh38"
    return "unknown"


def read_routes(
    zip_path: Path, sample_to_case: dict[str, str], chunksize: int
) -> tuple[pd.DataFrame, dict[str, int], dict[str, int]]:
    """(reduced routes of joined samples, max segment end per chromosome over ALL rows, counts:
    samples in the table and joined samples with any row), streaming the zip in chunks."""
    parts: list[pd.DataFrame] = []
    max_end: dict[str, int] = {}
    samples: set[str] = set()
    joined: set[str] = set()
    with zipfile.ZipFile(zip_path) as z:
        name = next(n for n in z.namelist() if n.endswith(ROUTE_TABLE))
        with z.open(name) as fh:
            reader = pd.read_csv(
                fh, sep="\t", usecols=USECOLS, chunksize=chunksize,
                dtype={"Chromosome": str, "Sample_ID": str, "Route": str, "Segment_ID": str},
            )  # fmt: skip
            for chunk in reader:
                chunk["Chromosome"] = chunk["Chromosome"].str.removeprefix("chr")
                for c, e in chunk.groupby("Chromosome")["Segment_End"].max().items():
                    max_end[str(c)] = max(max_end.get(str(c), 0), int(e))
                samples.update(chunk["Sample_ID"].unique())
                keep = chunk[chunk["Sample_ID"].isin(sample_to_case)]
                if keep.empty:
                    continue
                joined.update(keep["Sample_ID"].unique())
                keep = keep.assign(case=keep["Sample_ID"].map(sample_to_case))
                parts.append(reduce_routes(keep))
    counts = {"n_route_table_samples": len(samples), "n_joined_any": len(joined)}
    if not parts:
        empty = pd.DataFrame(columns=[*ROUTE_KEYS, "Probability", "any_before", "all_before"])
        return empty, max_end, counts
    return merge_route_parts(pd.concat(parts, ignore_index=True)), max_end, counts


def _compare(gain: pd.DataFrame, first: str) -> dict[str, Any]:
    """_kind_stats with `first` as the first rater and GRITIC's label as the second."""
    k = pd.DataFrame(
        {
            "case": gain["case"], "arm": gain["arm"], "onca_label": gain[first],
            "timing_label": gain["gritic_label"],
            "excluded": np.where(gain["gritic_label"].isna(), "no_gritic_call", ""),
        }
    )  # fmt: skip
    return _kind_stats(k)


def summarise(
    events: pd.DataFrame,
    calls: pd.DataFrame,
    n_joined: int,
    build: str,
    sensitivity_calls: pd.DataFrame | None = None,
) -> dict[str, Any]:
    out: dict[str, Any] = {
        "note": NOTE, "onca_vs_gritic": None, "mutationtimer_vs_gritic": None,
        "n_joined": int(n_joined), "build": build, "not_run": None,
    }  # fmt: skip
    if build != "GRCh37":
        out["not_run"] = f"GRITIC route table build is {build}, not GRCh37"
        return out
    if n_joined == 0:
        out["not_run"] = "no check 1w tumour could be joined to the GRITIC route table"
        return out
    gain = events[events["kind"] == "gain"].copy()
    gain["case"] = gain["case"].astype(str)
    gain = gain.merge(calls, on=["case", "arm"], how="left")
    mtr = gain[gain["timing_label"].isin(LABELLED)]
    out |= {
        "onca_vs_gritic": _compare(gain, "onca_label"),
        "mutationtimer_vs_gritic": _compare(mtr, "timing_label"),
        "route_rule": ROUTE_RULE,
        "sides": SIDES,
        "gritic_labels_on_gain_events": {
            str(k): int(v) for k, v in gain["gritic_label"].fillna("no_call").value_counts().items()
        },
    }
    if sensitivity_calls is not None:
        sg = events[events["kind"] == "gain"].assign(case=lambda d: d["case"].astype(str))
        sg = sg.merge(sensitivity_calls, on=["case", "arm"], how="left")
        out["sensitivity_all_gains_before"] = {
            "rule": "route 'before' only if ALL its gain nodes are before WGD (latest gain "
            "decides)",
            "onca_vs_gritic": _compare(sg, "onca_label"),
            "mutationtimer_vs_gritic": _compare(sg[sg["timing_label"].isin(LABELLED)],
                                                "timing_label"),
        }  # fmt: skip
    return out


def _write(path: Path, summary: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--zip", type=Path, default=None)
    ap.add_argument("--timing-table", type=Path, default=None)
    ap.add_argument("--events", type=Path, default=None)
    ap.add_argument("--out", type=Path, default=None)
    ap.add_argument("--chunksize", type=int, default=200_000)
    args = ap.parse_args(argv)
    pdir = pcawg_dir()
    zip_path = args.zip or pdir / "gritic" / GRITIC_FILE
    timing_path = args.timing_table or pdir / TIMING_TABLE
    events_path = args.events or pdir / EVENTS_FILE
    out = args.out or pdir / SUMMARY_FILE
    clear = float(load_wgs_addendum().gritic["clear_posterior"])
    missing = [str(p) for p in (zip_path, timing_path, events_path) if not p.exists()]
    if missing:
        summary = summarise(pd.DataFrame(), pd.DataFrame(), 0, "unknown")
        summary["not_run"] = f"missing input: {', '.join(missing)}"
        _write(out, summary)
        print(f"GRITIC cross-check not run: {summary['not_run']}")
        return 0
    events = pd.read_csv(events_path, sep="\t", dtype={"case": str}, keep_default_na=True)
    events["excluded"] = events["excluded"].fillna("")
    ids = pd.read_csv(timing_path, sep="\t", usecols=["uuid", "icgc_sample_id"], dtype=str)
    cases = set(events["case"].astype(str))
    ids = ids[ids["uuid"].isin(cases)].dropna()
    sample_to_case = dict(zip(ids["icgc_sample_id"], ids["uuid"], strict=True))
    routes, max_end, counts = read_routes(zip_path, sample_to_case, args.chunksize)
    build = infer_build(max_end)
    n_joined = int(routes["case"].nunique()) if not routes.empty else 0
    reg = load_evolution_registry()
    arm_list = list(arms(GenomeBuild.GRCH37))
    calls = arm_calls(routes, arm_list, reg, clear)
    sens = arm_calls(routes, arm_list, reg, clear, flag="all_before")
    summary = summarise(events, calls, n_joined, build, sens)
    summary |= {
        "clear_posterior": clear,
        "n_check1w_tumours": len(cases),
        **counts,
        "n_joined_definition": "check 1w tumours with at least one GRITIC route row with a "
        "WGD_Timing (GRITIC calls them doubled); n_joined_any counts any route row",
        "n_arm_calls": len(calls),
    }
    _write(out, summary)
    if summary["not_run"]:
        print(f"GRITIC cross-check not run: {summary['not_run']}")
    else:
        for key in ("onca_vs_gritic", "mutationtimer_vs_gritic"):
            s = summary[key]
            print(f"{key}: agreement {s['agreement']} kappa {s['kappa']} "
                  f"n_events {s['n_events']} n_tumours {s['n_tumours']}")  # fmt: skip
        print(f"n_joined {n_joined}, build {build}")
    return 0


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    sys.exit(main())
