"""Check 3: did the recurrence gain the events Onca expected? (evolution spec 4.6, check 3)

For each TCGA case with an open primary and recurrent allele-specific copy-number file (both
GDC ASCAT2, GRCh38), Onca's own pipeline (the tools the evolution reading needs, then
``assess_evolution``) reads both samples with the case's cancer type. The primary's top-5 "next
events" (what the comparison feature and the report show) are the prediction. An event is "gained
in the recurrence" when Onca's reading of the recurrence counts it (validated, not ambiguous)
and the primary's reading does not have it at all.

Hit rate = pairs whose recurrence gained at least one predicted event, among pairs with a doubled,
placed primary and a doubled recurrence (neither above the high-ploidy limit nor failing QC).
Pass/fail is not decided here; the human registers the null at Task 12. Reported nulls:
- random_from_pool (the plan's baseline): 1,000 random draws of as many events as were predicted
  (5) from the pool the prediction ranks (the path's after-tier events of a kind that can count,
  which the primary lacks), each pair on its own seed (2026 + stable hash of the case id); the
  one-sided permutation p is (1 + draws with a baseline hit rate >= observed) / (1 + draws).
- cross_patient_shuffle: within a cancer type, recurrences are permuted across primaries.
Also reported: gain rate of pool events outside the top 5, hit rate with after-tier gains only,
and overlap of the pair primaries with the TCGA cohort the paths were built from.

Pairs left out are listed with a reason. Writes relapse_next_events_pairs.tsv and
relapse_next_events_summary.json to the out dir (default ONCA_DATA_DIR/validation).
"""

from __future__ import annotations

import argparse
import hashlib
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
from onca.evolution.paths import NEXT_EVENT_KINDS, EvolutionPaths, load_evolution_paths
from onca.evolution.reading import EvolutionReading
from onca.evolution.registry import load_evolution_registry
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
from onca.reference.pancanatlas import patient_barcode
from onca.tools.aneuploidy import AneuploidyTool
from onca.tools.base import ToolStatus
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
    "gained_labels",
    "n_counted_recurrence_events",
    "hit",
    "pool_size",
    "in_reference",
]
QUESTION = {
    "random_from_pool": (
        "Does the primary's top-5 list beat a random 5 from the same candidate events (after-tier "
        "events the primary lacks)? Tests the ranking only."
    ),
    "cross_patient_shuffle": (
        "Does a recurrence gain the events predicted for its own primary more often than events "
        "predicted for other patients of the same cancer type? Tests patient-specific "
        "information; a common-event effect would show up in this null too."
    ),
    "outside_top_k": (
        "Are pool events outside the top 5 gained as often as the predicted ones? Equal rates "
        "mean the ranking adds nothing."
    ),
    "after_only": (
        "Hit rate when only gains Onca labels 'after' doubling in the recurrence count."
    ),
    "reference_overlap": (
        "Hit rate without primaries that are in the TCGA cohort the paths were built from."
    ),
}


@dataclass(frozen=True)
class Analysed:
    reading: EvolutionReading
    ploidy: float | None


Analyse = Callable[[Path, str], Analysed]


def analyse_file(seg_file: Path, cancer_type: str) -> Analysed:
    """Onca's evolution reading of one GDC segment file, as the comparison feature produces it.

    Same loader and build as tests/compare/test_real_data.py; only the tools the evolution
    reading needs are run (the paths were built the same way), and CIN signatures are not needed
    (GDC copy numbers are whole numbers). The ploidy is the ploidy tool's, which is what the
    paths build uses for its high-ploidy exclusion."""
    profile = load_profile(seg_file, GenomeBuild.GRCH38)
    results, _ = run_analysis_with_evidence(
        profile,
        [PloidyTool(), WgdTool(), AneuploidyTool(), GeneCnTool()],
        cancer_type=cancer_type,
        sensitivity=False,
        bundle=False,
    )
    if results.evolution is None:
        raise ValueError(f"{seg_file.name}: the analysis produced no evolution reading")
    ploidy: float | None = None
    pr = results.tool_results.get("ploidy")
    if pr is not None and pr.status is ToolStatus.OK and pr.data is not None:
        ploidy = float(pr.data["ploidy"])
    return Analysed(results.evolution, ploidy)


def counted_ids(reading: EvolutionReading, include_unvalidated: bool = False) -> set[str]:
    """Events Onca counts in a reading. ``include_unvalidated`` keeps the non-ambiguous events of
    kinds whose validation status is still false (needed to run the check before the statuses it
    informs are set); it never counts an ambiguous label."""
    if include_unvalidated:
        return {e.event_id for e in reading.events if e.label != "ambiguous"}
    return {e.event_id for e in reading.events if e.counts}


def stable_seed(key: str, seed: int = SEED) -> int:
    """seed + a stable hash of the key, so a pair's draws do not depend on the other pairs."""
    return seed + int(hashlib.sha256(key.encode()).hexdigest()[:8], 16)


@dataclass
class PairResult:
    case: str
    cancer_type: str
    primary_status: str = ""
    recurrence_status: str = ""
    excluded_reason: str = ""
    in_reference: bool | None = None
    predicted: list[str] = field(default_factory=list)
    gained: list[str] = field(default_factory=list)  # predicted events gained
    gained_all: set[str] = field(default_factory=set)  # every event gained (baseline uses this)
    gained_labels: dict[str, str] = field(default_factory=dict)  # recurrence label of each
    have: set[str] = field(default_factory=set)  # every event of the primary
    counted_recurrence: set[str] = field(default_factory=set)
    pool: list[str] = field(default_factory=list)

    @property
    def included(self) -> bool:
        return not self.excluded_reason

    @property
    def hit(self) -> bool | None:
        return bool(self.gained) if self.included else None

    @property
    def hit_after_only(self) -> bool:
        return any(self.gained_labels.get(e) == "after" for e in self.gained)

    @property
    def informative(self) -> bool:
        """The pool is larger than the number predicted, so a random draw can miss."""
        return self.included and len(self.pool) > len(self.predicted)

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
            "gained_labels": ";".join(f"{e}:{self.gained_labels[e]}" for e in self.gained),
            "n_counted_recurrence_events": len(self.counted_recurrence) if self.included else None,
            "hit": self.hit,
            "pool_size": len(self.pool) if self.included else None,
            "in_reference": self.in_reference,
        }


def _read(path: Path, cancer_type: str, analyse: Analyse) -> Analysed | str:
    if not path.exists():
        return "segment_file_missing"
    try:
        return analyse(path, cancer_type)
    except (InputError, ValueError, OSError) as exc:  # pandas parse errors are ValueErrors
        log.warning("%s: unreadable (%s: %s)", path, type(exc).__name__, exc)
        return "segment_file_unreadable"


def assess_pair(
    pick: PairPick,
    raw: Path,
    analyse: Analyse,
    paths: EvolutionPaths,
    include_unvalidated: bool = False,
    reference_patients: set[str] | None = None,
) -> PairResult:
    res = PairResult(pick.case, pick.cancer_type)
    if reference_patients is not None:
        res.in_reference = pick.case in reference_patients
    primary = _read(raw / pick.case / f"{pick.primary.sample}.seg.txt", pick.cancer_type, analyse)
    other = _read(raw / pick.case / f"{pick.other.sample}.seg.txt", pick.cancer_type, analyse)
    if isinstance(primary, str):
        res.excluded_reason = f"primary_{primary}"
        return res
    if isinstance(other, str):
        res.excluded_reason = f"recurrence_{other}"
        return res
    p, r = primary.reading, other.reading
    res.primary_status, res.recurrence_status = p.status, r.status
    limit = load_evolution_registry().high_ploidy  # the paths build's rule: ploidy > limit
    if p.status != "placed":
        res.excluded_reason = f"primary_{p.status}"
    elif p.qc_unreliable:
        res.excluded_reason = "primary_qc_fails"
    elif primary.ploidy is not None and primary.ploidy > limit:
        res.excluded_reason = "primary_high_ploidy"
    elif not p.next_events:
        res.excluded_reason = "primary_no_next_events"
    elif r.status not in ("placed", "labels_only"):
        res.excluded_reason = f"recurrence_{r.status}"  # no doubling call, so no events
    elif r.qc_unreliable:
        res.excluded_reason = "recurrence_qc_fails"
    elif other.ploidy is not None and other.ploidy > limit:
        res.excluded_reason = "recurrence_high_ploidy"
    if res.excluded_reason:
        return res
    res.have = {e.event_id for e in p.events}
    path = paths.paths[pick.cancer_type]  # placed, so the path exists
    res.pool = sorted(
        t.event_id
        for t in path.events
        if t.tier == "after" and t.kind in NEXT_EVENT_KINDS and t.event_id not in res.have
    )
    res.predicted = [n.event_id for n in p.next_events]
    res.counted_recurrence = counted_ids(r, include_unvalidated)
    res.gained_all = res.counted_recurrence - res.have
    res.gained = [e for e in res.predicted if e in res.gained_all]
    labels = {e.event_id: str(e.label) for e in r.events}
    res.gained_labels = {e: labels[e] for e in res.gained}
    return res


def pair_baseline(r: PairResult, n_draws: int = N_DRAWS, seed: int = SEED) -> np.ndarray:
    """For each draw, whether a random draw from the pair's pool hits (own seed per pair)."""
    rng = np.random.default_rng(stable_seed(r.case, seed))
    k = min(len(r.predicted), len(r.pool))
    out = np.zeros(n_draws, dtype=bool)
    for i in range(n_draws):
        out[i] = any(str(e) in r.gained_all for e in rng.choice(r.pool, size=k, replace=False))
    return out


def baseline_hit_rates(
    included: Sequence[PairResult], n_draws: int = N_DRAWS, seed: int = SEED
) -> np.ndarray:
    """Hit rate of each random draw: per pair, as many pool events as were predicted."""
    return np.mean([pair_baseline(r, n_draws, seed) for r in included], axis=0)


def shuffle_hit_rates(
    included: Sequence[PairResult], n_draws: int = N_DRAWS, seed: int = SEED
) -> np.ndarray:
    """Hit rate when, within each cancer type, recurrences are permuted across primaries."""
    groups: dict[str, list[PairResult]] = {}
    for r in included:
        groups.setdefault(r.cancer_type, []).append(r)
    hits = np.zeros(n_draws)
    for ctype, rs in sorted(groups.items()):
        rng = np.random.default_rng(stable_seed(ctype, seed))
        for i in range(n_draws):
            perm = rng.permutation(len(rs))
            hits[i] += sum(
                bool(set(r.predicted) & (rs[j].counted_recurrence - r.have))
                for r, j in zip(rs, perm, strict=True)
            )
    return hits / len(included)


def _p(rates: np.ndarray, observed: float) -> float:
    return float((1 + np.sum(rates >= observed - 1e-12)) / (1 + len(rates)))


def _group(rs: Sequence[PairResult], n_draws: int, seed: int) -> dict[str, Any]:
    out: dict[str, Any] = {
        "n": len(rs),
        "n_informative": sum(r.informative for r in rs),
        "n_hits": None,
        "hit_rate": None,
        "baseline_mean": None,
        "p_value": None,
    }
    if rs:
        n_hits = sum(bool(r.hit) for r in rs)
        rates = baseline_hit_rates(rs, n_draws, seed)
        out.update(
            n_hits=n_hits,
            hit_rate=n_hits / len(rs),
            baseline_mean=float(rates.mean()),
            p_value=_p(rates, n_hits / len(rs)),
        )
    return out


def summarise(
    results: Sequence[PairResult], n_draws: int = N_DRAWS, seed: int = SEED
) -> dict[str, Any]:
    included = [r for r in results if r.included]
    informative = [r for r in included if r.informative]
    excluded = Counter(r.excluded_reason for r in results if not r.included)
    n_counted = sum(len(r.counted_recurrence) for r in included)
    out: dict[str, Any] = {
        "question": QUESTION,
        "n_pairs": len(results),
        "n_usable": len(included),
        "n_informative": len(informative),
        "excluded": dict(sorted(excluded.items())),
        "usable_by_cancer_type": dict(sorted(Counter(r.cancer_type for r in included).items())),
        "min_usable_pairs_draft": MIN_USABLE_PAIRS_DRAFT,
        "enough_pairs": len(informative) >= MIN_USABLE_PAIRS_DRAFT,
        "n_counted_recurrence_events": n_counted,
        "evaluable": n_counted > 0,
        "n_draws": n_draws,
        "seed": seed,
        "n_hits": None,
        "hit_rate": None,
        "baseline_mean": None,
        "p_value": None,
    }
    if not included or n_counted == 0:
        out["note"] = (
            "not evaluable: no counted event in any recurrence (check the validation status of "
            "the event kinds or run with --include-unvalidated); this is not a failure"
            if included
            else "no usable pairs"
        )
        return out
    pooled = _group(included, n_draws, seed)
    out.update({k: pooled[k] for k in ("n_hits", "hit_rate", "baseline_mean", "p_value")})
    out["informative"] = _group(informative, n_draws, seed)
    by_type: dict[str, list[PairResult]] = {}
    for r in included:
        by_type.setdefault(r.cancer_type, []).append(r)
    out["by_cancer_type"] = {t: _group(rs, n_draws, seed) for t, rs in sorted(by_type.items())}
    shuffle = shuffle_hit_rates(included, n_draws, seed)
    out["cross_patient_shuffle"] = {
        "null_mean": float(shuffle.mean()),
        "p_value": _p(shuffle, pooled["hit_rate"]),
    }
    n_pred = sum(len(r.predicted) for r in included)
    n_pred_gained = sum(len(r.gained) for r in included)
    n_out = sum(len(r.pool) - len(r.predicted) for r in included)
    n_out_gained = sum(len((set(r.pool) - set(r.predicted)) & r.gained_all) for r in included)
    out["top_k_vs_rest"] = {
        "n_predicted": n_pred,
        "predicted_gain_rate": n_pred_gained / n_pred,
        "n_outside": n_out,
        "outside_gain_rate": (n_out_gained / n_out) if n_out else None,
    }
    out["gained_predicted_by_label"] = dict(
        sorted(Counter(lab for r in included for lab in r.gained_labels.values()).items())
    )
    out["hit_rate_all_gains"] = pooled["hit_rate"]
    out["hit_rate_after_only"] = sum(r.hit_after_only for r in included) / len(included)
    flagged = [r for r in included if r.in_reference is not None]
    if flagged:
        outside = [r for r in flagged if not r.in_reference]
        out["reference_overlap"] = {
            "n_in_reference": len(flagged) - len(outside),
            "n_not_in_reference": len(outside),
            "hit_rate_excluding_reference": (
                sum(bool(r.hit) for r in outside) / len(outside) if outside else None
            ),
        }
    else:
        out["reference_overlap"] = {"available": False}
    return out


def reference_patients(summary: Path) -> set[str] | None:
    """Patients of the QC-pass TCGA ASCAT cohort the paths are built from, or None if the
    reference summary is not on disk."""
    if not summary.exists():
        return None
    df = pd.read_csv(summary, sep="\t")
    if "QC" in df.columns:
        df = df[df["QC"].astype(str).str.strip() == "Pass"]
    return {patient_barcode(str(b)) for b in df["barcodeTumour"]}


def run_check(
    picks: Sequence[PairPick],
    raw: Path,
    analyse: Analyse = analyse_file,
    paths: EvolutionPaths | None = None,
    include_unvalidated: bool = False,
    reference: set[str] | None = None,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    loaded = paths if paths is not None else load_evolution_paths()
    results = [assess_pair(p, raw, analyse, loaded, include_unvalidated, reference) for p in picks]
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
        "--reference-summary",
        type=Path,
        default=data_dir() / "reference" / "raw" / "ascat_tcga_hg19" / "summary.tsv",
        help="the TCGA ASCAT summary the paths were built from (for the overlap report)",
    )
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
            # the listing is filtered to open access on the server, so a hit without an
            # access field is open
            listing = fetch_listing(client, open_only=True)
        picks = select_recurrence_pairs(listing, assume_open=True)
        args.pairs.parent.mkdir(parents=True, exist_ok=True)
        args.pairs.write_text(picks_json(picks), encoding="utf-8")
        print(f"{len(picks)} cases with an open primary and recurrent segment file")
        if args.count_only:
            return 0
        fetch_pairs(picks, args.raw)
    table, summary = run_check(
        load_picks(args.pairs),
        args.raw,
        include_unvalidated=args.include_unvalidated,
        reference=reference_patients(args.reference_summary),
    )
    write_outputs(table, summary, args.out_dir)
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
