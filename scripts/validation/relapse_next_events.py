"""Check 3: did the recurrence gain the events Onca expected? (evolution spec 4.6, check 3)

For each TCGA case with an open primary and recurrent allele-specific copy-number file (both
GDC ASCAT2, GRCh38), Onca's own pipeline (the tools the evolution reading needs, then
``assess_evolution``) reads both samples with the case's cancer type. The primary's top-5 "next
events" (what the comparison feature and the report show) are the prediction. An event is "gained
in the recurrence" when Onca's reading of the recurrence counts it (validated, not ambiguous)
and the primary's reading does not have it at all.

Hit rate = pairs whose recurrence gained at least one predicted event, among pairs with a doubled,
placed primary and a doubled recurrence. Baseline = 1,000 random draws of as many events as were
predicted (5) from the same pool the prediction ranks (the path's after-tier events of a kind
that can count, which the primary lacks), seed 2026, one pair at a time; the one-sided permutation
p is (1 + draws with a baseline hit rate >= the observed one) / (1 + draws).

Pairs left out are listed with a reason. Writes relapse_next_events_pairs.tsv and
relapse_next_events_summary.json to the out dir (default ONCA_DATA_DIR/validation).
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
from collections import Counter
from collections.abc import Callable, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import httpx
import numpy as np
import pandas as pd

from onca.config import data_dir
from onca.errors import InputError
from onca.evidence.build import run_analysis_with_evidence
from onca.evolution.paths import (
    NEXT_EVENT_KINDS,
    EvolutionPaths,
    load_evolution_paths,
)
from onca.evolution.reading import EvolutionReading
from onca.genome import GenomeBuild
from onca.ingest.formats import load_profile
from onca.reference.gdc_pairs import (
    PairPick,
    fetch_listing,
    fetch_pairs,
    load_picks,
    picks_json,
    select_recurrence_pairs,
)
from onca.tools.aneuploidy import AneuploidyTool
from onca.tools.gene_cn import GeneCnTool
from onca.tools.genome_state import PloidyTool, WgdTool

log = logging.getLogger(__name__)

SEED = 2026
N_DRAWS = 1000
# DRAFT, TODO(Task 12): the pass mark (usable pairs needed) belongs in the approved registry;
# this is the plan's draft value, used here only to state whether the check is feasible.
MIN_USABLE_PAIRS_DRAFT = 20
PAIR_COLUMNS = [
    "case",
    "cancer_type",
    "included",
    "excluded_reason",
    "primary_status",
    "recurrence_status",
    "predicted",
    "gained",
    "hit",
    "pool_size",
]
Analyse = Callable[[Path, str], EvolutionReading]


def analyse_file(seg_file: Path, cancer_type: str) -> EvolutionReading:
    """Onca's evolution reading of one GDC segment file, as the comparison feature produces it.

    Same loader and build as tests/compare/test_real_data.py; only the tools the evolution
    reading needs are run (the paths were built the same way), and CIN signatures are not needed
    (GDC copy numbers are whole numbers)."""
    profile = load_profile(seg_file, GenomeBuild.GRCH38)
    results, _ = run_analysis_with_evidence(
        profile,
        [PloidyTool(), WgdTool(), AneuploidyTool(), GeneCnTool()],
        cancer_type=cancer_type,
        sensitivity=False,
        bundle=False,
    )
    assert results.evolution is not None
    return results.evolution


def counted_ids(reading: EvolutionReading, include_unvalidated: bool = False) -> set[str]:
    """Events Onca counts in a reading. ``include_unvalidated`` keeps the non-ambiguous events of
    kinds whose validation status is still false (needed to run the check before the statuses it
    informs are set); it never counts an ambiguous label."""
    if include_unvalidated:
        return {e.event_id for e in reading.events if e.label != "ambiguous"}
    return {e.event_id for e in reading.events if e.counts}


@dataclass
class PairResult:
    case: str
    cancer_type: str
    primary_status: str = ""
    recurrence_status: str = ""
    excluded_reason: str = ""
    predicted: list[str] = field(default_factory=list)
    gained: list[str] = field(default_factory=list)  # predicted events gained
    gained_all: set[str] = field(default_factory=set)  # every event gained (baseline uses this)
    pool: list[str] = field(default_factory=list)

    @property
    def included(self) -> bool:
        return not self.excluded_reason

    @property
    def hit(self) -> bool | None:
        return bool(self.gained) if self.included else None

    def row(self) -> dict[str, Any]:
        return {
            "case": self.case,
            "cancer_type": self.cancer_type,
            "included": self.included,
            "excluded_reason": self.excluded_reason,
            "primary_status": self.primary_status,
            "recurrence_status": self.recurrence_status,
            "predicted": ";".join(self.predicted),
            "gained": ";".join(self.gained),
            "hit": self.hit,
            "pool_size": len(self.pool) if self.included else None,
        }


def _read(path: Path, cancer_type: str, analyse: Analyse) -> EvolutionReading | str:
    if not path.exists():
        return "segment_file_missing"
    try:
        return analyse(path, cancer_type)
    except InputError as exc:
        log.warning("%s: %s", path.name, exc)
        return "segment_file_unreadable"


def assess_pair(
    pick: PairPick,
    raw: Path,
    analyse: Analyse,
    paths: EvolutionPaths,
    include_unvalidated: bool = False,
) -> PairResult:
    res = PairResult(pick.case, pick.cancer_type)
    primary = _read(raw / pick.case / f"{pick.primary.sample}.seg.txt", pick.cancer_type, analyse)
    other = _read(raw / pick.case / f"{pick.other.sample}.seg.txt", pick.cancer_type, analyse)
    for who, r in (("primary", primary), ("recurrence", other)):
        if isinstance(r, str):
            res.excluded_reason = f"{who}_{r}"
            return res
    assert not isinstance(primary, str) and not isinstance(other, str)
    res.primary_status, res.recurrence_status = primary.status, other.status
    if primary.status != "placed":
        res.excluded_reason = f"primary_{primary.status}"
    elif primary.qc_unreliable:
        res.excluded_reason = "primary_qc_fails"
    elif not primary.next_events:
        res.excluded_reason = "primary_no_next_events"
    elif other.status not in ("placed", "labels_only"):
        res.excluded_reason = f"recurrence_{other.status}"  # no doubling call, so no events
    elif other.qc_unreliable:
        res.excluded_reason = "recurrence_qc_fails"
    if res.excluded_reason:
        return res
    have = {e.event_id for e in primary.events}
    path = paths.paths[pick.cancer_type]  # placed, so the path exists
    res.pool = sorted(
        t.event_id
        for t in path.events
        if t.tier == "after" and t.kind in NEXT_EVENT_KINDS and t.event_id not in have
    )
    res.predicted = [n.event_id for n in primary.next_events]
    res.gained_all = counted_ids(other, include_unvalidated) - have
    res.gained = [e for e in res.predicted if e in res.gained_all]
    return res


def baseline_hit_rates(
    included: Sequence[PairResult], n_draws: int = N_DRAWS, seed: int = SEED
) -> np.ndarray:
    """Hit rate of each random draw: per pair, as many pool events as were predicted."""
    rng = np.random.default_rng(seed)
    rates = np.zeros(n_draws)
    for i in range(n_draws):
        hits = 0
        for r in included:
            k = min(len(r.predicted), len(r.pool))
            drawn = rng.choice(r.pool, size=k, replace=False)
            hits += any(str(e) in r.gained_all for e in drawn)
        rates[i] = hits / len(included)
    return rates


def summarise(
    results: Sequence[PairResult], n_draws: int = N_DRAWS, seed: int = SEED
) -> dict[str, Any]:
    included = [r for r in results if r.included]
    excluded = Counter(r.excluded_reason for r in results if not r.included)
    out: dict[str, Any] = {
        "n_pairs": len(results),
        "n_usable": len(included),
        "excluded": dict(sorted(excluded.items())),
        "usable_by_cancer_type": dict(sorted(Counter(r.cancer_type for r in included).items())),
        "min_usable_pairs_draft": MIN_USABLE_PAIRS_DRAFT,
        "enough_pairs": len(included) >= MIN_USABLE_PAIRS_DRAFT,
        "n_draws": n_draws,
        "seed": seed,
        "n_hits": None,
        "hit_rate": None,
        "baseline_mean": None,
        "p_value": None,
    }
    if not included:
        return out
    n_hits = sum(bool(r.hit) for r in included)
    observed = n_hits / len(included)
    rates = baseline_hit_rates(included, n_draws, seed)
    out.update(
        n_hits=n_hits,
        hit_rate=observed,
        baseline_mean=float(rates.mean()),
        p_value=float((1 + np.sum(rates >= observed - 1e-12)) / (1 + n_draws)),
    )
    return out


def run_check(
    picks: Sequence[PairPick],
    raw: Path,
    analyse: Analyse = analyse_file,
    paths: EvolutionPaths | None = None,
    include_unvalidated: bool = False,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    loaded = paths if paths is not None else load_evolution_paths()
    results = [assess_pair(p, raw, analyse, loaded, include_unvalidated) for p in picks]
    table = pd.DataFrame([r.row() for r in results], columns=PAIR_COLUMNS)
    summary = summarise(results)
    summary["counted_events"] = "all non-ambiguous" if include_unvalidated else "validated only"
    return table, summary


def write_outputs(table: pd.DataFrame, summary: dict[str, Any], out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    table.to_csv(out_dir / "relapse_next_events_pairs.tsv", sep="\t", index=False)
    (out_dir / "relapse_next_events_summary.json").write_text(json.dumps(summary, indent=2) + "\n")


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    base = data_dir() / "validation"
    ap.add_argument("--pairs", type=Path, default=base / "relapse_pairs.json")
    ap.add_argument("--raw", type=Path, default=base / "relapse_pairs")
    ap.add_argument("--out-dir", type=Path, default=base)
    ap.add_argument(
        "--count-only",
        action="store_true",
        help="query GDC for open primary + recurrent pairs, write --pairs, print the count",
    )
    ap.add_argument("--fetch", action="store_true", help="also download the segment files")
    ap.add_argument(
        "--include-unvalidated",
        action="store_true",
        help="count non-ambiguous events whose kind is not yet validated",
    )
    args = ap.parse_args(argv)
    if args.count_only or args.fetch:
        with httpx.Client() as client:
            picks = select_recurrence_pairs(fetch_listing(client, open_only=True))
        args.pairs.parent.mkdir(parents=True, exist_ok=True)
        args.pairs.write_text(picks_json(picks), encoding="utf-8")
        print(f"{len(picks)} cases with an open primary and recurrent segment file")
        if args.count_only:
            return 0
        fetch_pairs(picks, args.raw)
    table, summary = run_check(
        load_picks(args.pairs), args.raw, include_unvalidated=args.include_unvalidated
    )
    write_outputs(table, summary, args.out_dir)
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
