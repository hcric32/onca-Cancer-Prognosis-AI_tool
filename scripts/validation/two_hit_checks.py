"""Run the registered two-hit checks H1-H5 (docs/validation/two-hit-checks.md) on TCGA.

Every definition and mark comes from that file; the constants below are its marks, one name each.
The script refuses to run unless `--approved-definitions` names a commit that is in the current
history, holds the file, and since which the file has not changed.

One streaming pass over MC3 keeps the rows Onca or the recount could use. Each tumour is then judged
once, in a worker process, by Onca (ABSOLUTE and ASCAT copy number) and by the independent recount
(ABSOLUTE). The checks and the resampling only read the saved answers.

Writes to ONCA_DATA_DIR/validation/two_hit: summary.json and results.md (no sample barcodes), and
h1_differences.tsv, which names tumours so that each difference can be traced. It never overwrites
an earlier run: the first full run is the registered result.

    python -m scripts.validation.two_hit_checks --approved-definitions <git commit>
"""

from __future__ import annotations

import argparse
import datetime as dt
import gzip
import hashlib
import json
import math
import multiprocessing
import os
import subprocess
import sys
import tempfile
import time
from collections import Counter, defaultdict
from collections.abc import Callable, Iterable, Mapping, Sequence
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, field
from functools import cached_property
from pathlib import Path
from typing import Any, NamedTuple, get_args

import numpy as np
import pandas as pd
from pydantic import ValidationError

from onca.annotation import gene_panel
from onca.config import data_dir
from onca.errors import InputError
from onca.genome import AUTOSOMES, GenomeBuild
from onca.ingest import annotated as reader
from onca.ingest.formats import load_profile
from onca.ingest.mutations import _BUILD_WORDS, _MAF_FILTER_KEPT, _maf_fields, _strip_chr
from onca.models import TumourProfile
from onca.qc import assess_quality
from onca.reference.build import QC_PASS
from onca.reference.pancanatlas import is_primary, patient_barcode, read_taylor
from onca.two_hit import rules
from onca.two_hit.model import Answer, CopyState, GeneTwoHit, TwoHitBlock
from scripts.validation import _common, independent_recount, two_hit_recount

ROOT = Path(__file__).resolve().parents[2]
DEFINITIONS = "docs/validation/two-hit-checks.md"

# --- the marks and numbers of the definitions, each once ------------------------------------
MAX_PASS_MUTATIONS = 1000  # more than this: left out of H2, H4 and H5
RESAMPLES = 1000
SEED = 20261225
LIMITS = (0.025, 0.975)
H1_MIN_EQUAL = 0.999
H2_GENE = "TP53"
H2_MIN_LIKELY = 0.75
H2_MIN_DIFFERENCE = 0.30
H2_MAX_LEFT_OUT = 0.5  # more than this share without a comparison group: not enough data
H3_MIN_KAPPA = 0.70
H3_MIN_PAIRS = 500
H4_GENES = ("TP53", "RB1", "PTEN", "APC", "VHL", "NF1", "SMAD4", "BAP1")
H4_MIN_ODDS = 1.0  # the odds ratio must be above this
H4_MAX_P = 0.001  # and the one-sided p below this
H4_MIN_GENES = 6
H5_MAX_UPPER = 1.25
H5_MIN_PAIRS = 1000
OTHER_CUTS = (0.65, 0.85)  # reported beside Onca's own cut, without a mark
# --------------------------------------------------------------------------------------------

BUILD = GenomeBuild.GRCH37
ASSAY = "exome"
PANEL = tuple(g for g in gene_panel(BUILD) if g.role == "tumour_suppressor")
GENES = tuple(g.gene for g in PANEL)
INDEX = {gene: i for i, gene in enumerate(GENES)}
AUTOSOMAL = np.array([g.chromosome in AUTOSOMES for g in PANEL])
ANSWERS: tuple[str, ...] = get_args(Answer)
STATES: tuple[str, ...] = get_args(CopyState)
LIKELY, CANT_TELL = ANSWERS.index("likely"), ANSWERS.index("cant_tell")
DELETED, PARTLY, LOST, NOT_LOST, UNKNOWN = (
    STATES.index(s) for s in ("deleted", "partly_deleted", "copy_lost", "no_copy_lost", "unknown")
)
# "silent, intron, UTR or flanking" in the definition of H2's comparison group
HARMLESS = frozenset({"Silent", "Intron", "3'UTR", "5'UTR", "3'Flank", "5'Flank"})
MAF_COLUMNS = (*reader._COLUMNS, "Tumor_Sample_Barcode", "NCBI_Build")

PASS, FAIL, NO_DATA = "pass", "fail", "not enough data"
TO_EXPLAIN = "mark met; every difference must still be explained"

MAX_WORKERS = 8
FREE_CORES = 2
FREE_MEMORY_MB = 4000  # left for everything else
WORKER_MB = 400

Table = tuple[int, int, int, int]


# --- statistics -----------------------------------------------------------------------------


def informative(tables: np.ndarray) -> np.ndarray:
    """Which 2x2 tables (rows of a, b, c, d) have no empty row or column."""
    a, b, c, d = tables.T
    return (a + b > 0) & (c + d > 0) & (a + c > 0) & (b + d > 0)


def _odds_parts(tables: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    a, b, c, d = tables.astype(float).T
    n = np.maximum(a + b + c + d, 1)
    return a * d / n, b * c / n


def pooled_odds(tables: np.ndarray) -> float:
    """Mantel-Haenszel odds ratio; NaN when no table adds information."""
    r, s = (float(x.sum()) for x in _odds_parts(tables))
    if s == 0:
        return math.inf if r > 0 else math.nan
    return r / s


def mantel_haenszel(tables: Sequence[Table] | np.ndarray) -> tuple[float, float, float, float]:
    """(odds ratio, lower and upper 95% limit, one-sided p for a ratio above 1).

    Each table is (a, b, c, d): with the mutation and LOH, with and no LOH, without and LOH, without
    and no LOH. Limits: Robins, Breslow and Greenland 1986. p: no continuity correction. A limit
    that the formula cannot give is NaN.
    """
    t = np.asarray(tables, dtype=float).reshape(-1, 4)
    t = t[informative(t)]
    if len(t) == 0:
        return math.nan, math.nan, math.nan, math.nan
    a, b, c, d = t.T
    n = a + b + c + d
    r, s = _odds_parts(t)
    p, q = (a + d) / n, (b + c) / n
    big_r, big_s = float(r.sum()), float(s.sum())
    odds = pooled_odds(t)
    low = high = math.nan
    if big_r > 0 and big_s > 0:
        variance = (
            (p * r).sum() / (2 * big_r**2)
            + (p * s + q * r).sum() / (2 * big_r * big_s)
            + (q * s).sum() / (2 * big_s**2)
        )
        half = 1.959963984540054 * math.sqrt(float(variance))
        low, high = odds * math.exp(-half), odds * math.exp(half)
    expected = (a + b) * (a + c) / n
    spread = (a + b) * (c + d) * (a + c) * (b + d) / (n**2 * (n - 1))
    z = float((a - expected).sum()) / math.sqrt(float(spread.sum()))
    return odds, low, high, math.erfc(z / math.sqrt(2)) / 2


def kappa(both_no: float, only_second: float, only_first: float, both_yes: float) -> float:
    """Cohen's kappa of a yes/no table; NaN when chance agreement is complete."""
    n = both_no + only_second + only_first + both_yes
    if n == 0:
        return math.nan
    first, second = (only_first + both_yes) / n, (only_second + both_yes) / n
    chance = first * second + (1 - first) * (1 - second)
    return ((both_no + both_yes) / n - chance) / (1 - chance) if chance < 1 else math.nan


def resampled_limits(n: int, statistic: Callable[[np.ndarray], float]) -> tuple[float, float, int]:
    """(low, high, resamples with no value). ``statistic`` gets how often each of the n tumours
    was drawn."""
    if n == 0:
        return math.nan, math.nan, RESAMPLES
    rng = np.random.default_rng(SEED)
    drawn = np.array(
        [statistic(np.bincount(rng.integers(0, n, n), minlength=n)) for _ in range(RESAMPLES)]
    )
    values = drawn[~np.isnan(drawn)]
    if len(values) == 0:
        return math.nan, math.nan, RESAMPLES
    # Infinite ratios cannot be interpolated: then the next higher value is taken.
    method = "linear" if np.isfinite(values).all() else "higher"
    low, high = np.quantile(values, LIMITS, method=method)
    return float(low), float(high), RESAMPLES - len(values)


def thirds(groups: np.ndarray, values: np.ndarray, barcodes: Sequence[str]) -> np.ndarray:
    """floor(3 x (rank - 1) / n) within each group; equal values are ordered by barcode."""
    out = np.zeros(len(values), dtype=np.int64)
    order = np.lexsort((np.asarray(barcodes, dtype=str), values))
    for group in np.unique(groups):
        members = order[groups[order] == group]
        out[members] = 3 * np.arange(len(members)) // len(members)
    return out


def stratified(stratum: np.ndarray, exposed: np.ndarray, lost: np.ndarray) -> np.ndarray:
    """One (a, b, c, d) row per stratum that occurs."""
    names, code = np.unique(stratum, return_inverse=True)
    cell = 4 * code + np.where(exposed, 0, 2) + np.where(lost, 0, 1)
    return np.bincount(cell, minlength=4 * len(names)).reshape(-1, 4)


# --- the judged tumours ---------------------------------------------------------------------


@dataclass
class Calls:
    """Onca's output for one copy-number source, tumours x genes."""

    answer: np.ndarray  # index in ANSWERS
    state: np.ndarray  # index in STATES
    counted: np.ndarray  # a counted mutation
    breaking: np.ndarray  # a counted breaking change
    share_high: np.ndarray  # best upper limit of a counted event in the LOH; inf: not tested

    def likely(self, cut: float | None = None) -> np.ndarray:
        """The answer "two hits, likely" from LOH and a mutation, so not for a partly deleted gene.
        ``cut`` replaces Onca's own mutated-copy cut."""
        if cut is None:
            return (self.answer == LIKELY) & (self.state == LOST)
        return AUTOSOMAL & (self.state == LOST) & self.counted & (self.share_high >= cut)


CALL_FIELDS = tuple(Calls.__dataclass_fields__)


@dataclass
class Cohort:
    """Everything the checks read. Barcodes only settle ties and are never written."""

    barcodes: list[str]
    cancer_type: np.ndarray  # "" when not known
    purity: np.ndarray
    n_pass: np.ndarray
    main: Calls
    main_no_clinvar: Calls  # mutations counted only by a ClinVar label made uncertain
    ascat: Calls  # rows outside in_ascat mean nothing
    ascat_no_clinvar: Calls
    in_ascat: np.ndarray
    recount: np.ndarray  # tumours x genes, index in ANSWERS
    event: np.ndarray  # a counted or uncertain mutation
    silent: np.ndarray
    filtered: np.ndarray  # a filtered mutation that would have counted
    unreadable: np.ndarray
    tp53_other: np.ndarray  # per tumour: a PASS TP53 row outside HARMLESS
    loh_bp: np.ndarray  # tumours x 22 autosomes
    known_bp: np.ndarray  # length with known alleles
    left_out: dict[str, Any] = field(default_factory=dict)

    @cached_property
    def eligible(self) -> np.ndarray:
        """Tumours used in H2, H4 and H5."""
        return (self.n_pass <= MAX_PASS_MUTATIONS) & (self.cancer_type != "")

    def _thirds(self, values: np.ndarray, usable: np.ndarray) -> np.ndarray:
        out = np.full(len(self.barcodes), -1, dtype=np.int64)
        at = np.flatnonzero(usable)
        out[at] = thirds(self.cancer_type[at], values[at], [self.barcodes[i] for i in at])
        return out

    @cached_property
    def purity_third(self) -> np.ndarray:
        return self._thirds(self.purity, self.eligible)

    @cached_property
    def mutation_third(self) -> np.ndarray:
        return self._thirds(self.n_pass, self.eligible)

    def loh_third(self, gene: str) -> np.ndarray:
        """Thirds by the share of the other autosomes' length (known alleles) in LOH."""
        others = np.array([c != PANEL[INDEX[gene]].chromosome for c in AUTOSOMES])
        known = self.known_bp[:, others].sum(axis=1)
        share = self.loh_bp[:, others].sum(axis=1) / np.maximum(known, 1)
        return self._thirds(share, self.eligible & (known > 0))

    def strata(self, *, mutations: bool, loh_gene: str | None = None) -> np.ndarray:
        """Cancer type x purity third, and more if asked; -1 for a tumour without a stratum."""
        _, code = np.unique(self.cancer_type, return_inverse=True)
        parts = [self.purity_third]
        if mutations:
            parts.append(self.mutation_third)
        if loh_gene is not None:
            parts.append(self.loh_third(loh_gene))
        placed = self.eligible.copy()
        for part in parts:
            code = 3 * code + part
            placed &= part >= 0
        return np.where(placed, code, -1)


def _leave_out(
    start: np.ndarray, reasons: Sequence[tuple[str, np.ndarray]]
) -> tuple[np.ndarray, dict[str, int]]:
    """What is left of ``start``, and how many each reason removed (first matching reason)."""
    kept, counts = start.copy(), {}
    for name, mask in reasons:
        counts[name] = int((kept & mask).sum())
        kept &= ~mask
    return kept, counts


def _at_least(value: float, mark: float) -> bool:
    return round(value, 12) >= mark  # 0.7 - 0.4 must reach 0.3


# --- the checks -----------------------------------------------------------------------------


def check_h1(c: Cohort) -> dict[str, Any]:
    onca = c.main.answer
    equal = c.recount == onca
    pairs = equal.size
    share = float(equal.mean()) if pairs else math.nan
    mutated = int(c.event.sum())
    kinds = Counter(
        (GENES[g], ANSWERS[onca[t, g]], STATES[c.main.state[t, g]], ANSWERS[c.recount[t, g]])
        for t, g in np.argwhere(~equal)
    )
    if not pairs:
        status = NO_DATA
    elif share < H1_MIN_EQUAL:
        status = FAIL
    else:
        status = PASS if equal.all() else TO_EXPLAIN
    return {
        "status": status,
        "pairs": pairs,
        "different": int((~equal).sum()),
        "equal_share": share,
        "pairs_with_a_mutation": mutated,
        "equal_share_with_a_mutation": float(equal[c.event].mean()) if mutated else math.nan,
        "differences": [
            {"gene": g, "onca": a, "copy_state": s, "recount": b, "tumours": n}
            for (g, a, s, b), n in kinds.most_common()
        ],
    }


def check_h2(
    c: Cohort, calls: Calls, *, cut: float | None = None, by_loh: bool = False
) -> dict[str, Any]:
    g = INDEX[H2_GENE]
    state, breaking = calls.state[:, g], calls.breaking[:, g]
    strata = c.strata(mutations=False, loh_gene=H2_GENE if by_loh else None)
    no_stratum = ("no known alleles on the other autosomes", strata < 0)
    unknown = ("copy-number state unknown", state == UNKNOWN)
    mutated, mutated_out = _leave_out(c.eligible & breaking, [unknown, no_stratum])
    other = c.tp53_other | c.unreadable[:, g]
    compared, compared_out = _leave_out(
        c.eligible & ~breaking,
        [
            ("another PASS TP53 mutation", other),
            ("a filtered TP53 mutation that would have counted", c.filtered[:, g]),
            unknown,
            ("deleted", state == DELETED),
            ("partly deleted", state == PARTLY),
            no_stratum,
        ],
    )
    size = int(strata.max(initial=0)) + 1
    likely = calls.likely(cut)[:, g]
    n_mutated = np.bincount(strata[mutated], minlength=size)
    n_likely = np.bincount(strata[mutated & likely], minlength=size)
    n_compared = np.bincount(strata[compared], minlength=size)
    n_loh = np.bincount(strata[compared & (state == LOST)], minlength=size)
    matched = (n_mutated > 0) & (n_compared > 0)
    total, kept = int(n_mutated.sum()), int(n_mutated[matched].sum())
    share = float(n_likely.sum() / total) if total else math.nan
    lost_share = 1 - kept / total if total else math.nan
    matched_share = background = math.nan
    if kept:
        matched_share = float(n_likely[matched].sum() / kept)
        rates = n_loh[matched] / n_compared[matched]
        background = float((n_mutated[matched] * rates).sum() / kept)
    difference = matched_share - background
    if not kept or lost_share > H2_MAX_LEFT_OUT:
        status = NO_DATA
    else:
        met = _at_least(share, H2_MIN_LIKELY) and _at_least(difference, H2_MIN_DIFFERENCE)
        status = PASS if met else FAIL
    return {
        "status": status,
        "mutated_tumours": total,
        "likely": int(n_likely.sum()),
        "likely_share": share,
        "comparison_tumours": int(compared.sum()),
        "comparison_tumours_used": int(n_compared[matched].sum()),
        "likely_share_where_compared": matched_share,
        "comparison_loh_share": background,
        "difference": difference,
        "mutated_without_comparison": total - kept,
        "mutated_without_comparison_share": lost_share,
        "left_out_mutated": mutated_out,
        "left_out_comparison": compared_out,
    }


def check_h3(c: Cohort, first: Calls, second: Calls, *, cut: float | None = None) -> dict[str, Any]:
    start = c.in_ascat[:, None] & AUTOSOMAL & first.counted
    kept, left_out = _leave_out(
        start,
        [
            ("can't tell in either", (first.answer == CANT_TELL) | (second.answer == CANT_TELL)),
            ("partly deleted in either", (first.state == PARTLY) | (second.state == PARTLY)),
        ],
    )
    cells = 2 * first.likely(cut) + second.likely(cut)
    per_tumour = np.stack([(kept & (cells == k)).sum(axis=1) for k in range(4)], axis=1)
    per_tumour = per_tumour[c.in_ascat]
    table = per_tumour.sum(axis=0)
    pairs = int(table.sum())
    value = kappa(*table)
    low, high, undefined = resampled_limits(
        len(per_tumour), lambda drawn: kappa(*(drawn @ per_tumour))
    )
    if pairs < H3_MIN_PAIRS or math.isnan(value):
        status = NO_DATA
    else:
        status = PASS if _at_least(value, H3_MIN_KAPPA) else FAIL
    return {
        "status": status,
        "tumours_in_both": int(c.in_ascat.sum()),
        "pairs": pairs,
        "kappa": value,
        "kappa_low": low,
        "kappa_high": high,
        "resamples_without_a_value": undefined,
        "table": dict(
            zip(
                ("neither_likely", "ascat_only", "absolute_only", "both_likely"),
                map(int, table),
                strict=True,
            )
        ),
        "left_out": left_out,
    }


def _state_reasons(state: np.ndarray) -> list[tuple[str, np.ndarray]]:
    return [
        ("copy-number state unknown", state == UNKNOWN),
        ("deleted", state == DELETED),
        ("partly deleted", state == PARTLY),
    ]


def check_h4(c: Cohort, calls: Calls, *, by_loh: bool = False) -> dict[str, Any]:
    genes: dict[str, dict[str, Any]] = {}
    for gene in H4_GENES:
        g = INDEX[gene]
        strata = c.strata(mutations=True, loh_gene=gene if by_loh else None)
        state, breaking = calls.state[:, g], calls.breaking[:, g]
        kept, left_out = _leave_out(
            c.eligible,
            [
                *_state_reasons(state),
                ("only a ClinVar label counts the mutation", calls.counted[:, g] & ~breaking),
                ("no known alleles on the other autosomes", strata < 0),
            ],
        )
        tables = stratified(strata[kept], breaking[kept], state[kept] == LOST)
        used = tables[informative(tables)]
        odds, low, high, p = mantel_haenszel(tables)
        with_loh, with_none, without_loh, without_none = map(int, tables.sum(axis=0))
        genes[gene] = {
            "passes": bool(odds > H4_MIN_ODDS and p < H4_MAX_P),
            "odds_ratio": odds,
            "low": low,
            "high": high,
            "p_one_sided": p,
            "breaking_and_loh": with_loh,
            "breaking_no_loh": with_none,
            "none_counted_and_loh": without_loh,
            "none_counted_no_loh": without_none,
            "strata": len(tables),
            "strata_used": len(used),
            "tumours_used": int(used.sum()),
            "left_out": left_out,
        }
    passed = sum(r["passes"] for r in genes.values())
    if not any(r["strata_used"] for r in genes.values()):
        status = NO_DATA
    else:
        status = PASS if passed >= H4_MIN_GENES else FAIL
    return {"status": status, "genes_passing": passed, "genes": genes}


def check_h5(c: Cohort, calls: Calls) -> dict[str, Any]:
    start = c.eligible[:, None] & AUTOSOMAL
    kept, left_out = _leave_out(
        start, [("counted mutation in the gene", calls.counted), *_state_reasons(calls.state)]
    )
    tumour, gene = np.nonzero(kept)
    stratum = c.strata(mutations=True)[tumour] * len(GENES) + gene
    silent, lost = c.silent[kept], calls.state[kept] == LOST
    tables = stratified(stratum, silent, lost)
    odds, low, high, p = mantel_haenszel(tables)
    good = informative(tables)

    # A stratum with an empty row or column stays so in every resample, so only the others count.
    _, code = np.unique(stratum, return_inverse=True)
    used = good[code]
    renumber = np.cumsum(good) - 1
    cell = (4 * renumber[code] + np.where(silent, 0, 2) + np.where(lost, 0, 1))[used]
    drawn_tumour = (np.cumsum(c.eligible) - 1)[tumour][used]
    pairs_used = int(tables[good][:, :2].sum())

    def odds_of(drawn: np.ndarray) -> float:
        counts = np.bincount(cell, weights=drawn[drawn_tumour], minlength=4 * int(good.sum()))
        return pooled_odds(counts.reshape(-1, 4))

    re_low = re_high = math.nan
    undefined = RESAMPLES
    if good.any():
        re_low, re_high, undefined = resampled_limits(int(c.eligible.sum()), odds_of)
    upper = math.nan if math.isnan(high) or math.isnan(re_high) else max(high, re_high)
    if pairs_used < H5_MIN_PAIRS or math.isnan(upper):
        status = NO_DATA
    else:
        status = PASS if upper <= H5_MAX_UPPER else FAIL
    return {
        "status": status,
        "odds_ratio": odds,
        "low": low,
        "high": high,
        "resampled_low": re_low,
        "resampled_high": re_high,
        "upper_limit_used": upper,
        "p_one_sided": p,
        "resamples_without_a_value": undefined,
        "silent_pairs_used": pairs_used,
        "silent_pairs_in_uninformative_strata": int(silent.sum()) - pairs_used,
        "pairs_in_uninformative_strata": int((~used).sum()),
        "pairs_used": int(used.sum()),
        "left_out": left_out,
    }


def answer_counts(calls: Calls) -> dict[str, dict[str, int]]:
    return {
        gene: {a: int((calls.answer[:, g] == k).sum()) for k, a in enumerate(ANSWERS)}
        for gene, g in INDEX.items()
    }


def run_checks(c: Cohort) -> dict[str, Any]:
    checks = {
        "H1": check_h1(c),
        "H2": check_h2(c, c.main),
        "H3": check_h3(c, c.main, c.ascat),
        "H4": check_h4(c, c.main),
        "H5": check_h5(c, c.main),
    }
    return {
        "all_pass": all(r["status"] == PASS for r in checks.values()),
        "checks": checks,
        "without_a_mark": {
            "other_cuts": {
                f"{cut:g}": {
                    "H2": check_h2(c, c.main, cut=cut),
                    "H3": check_h3(c, c.main, c.ascat, cut=cut),
                }
                for cut in OTHER_CUTS
            },
            "without_clinvar_only": {
                "H2": check_h2(c, c.main_no_clinvar),
                "H3": check_h3(c, c.main_no_clinvar, c.ascat_no_clinvar),
                "H4": check_h4(c, c.main_no_clinvar),
                "H5": check_h5(c, c.main_no_clinvar),
                "answers_per_gene": answer_counts(c.main_no_clinvar),
            },
            "by_loh_elsewhere": {
                "H2": check_h2(c, c.main, by_loh=True),
                "H4": check_h4(c, c.main, by_loh=True),
            },
            "answers_per_gene": answer_counts(c.main),
        },
    }


# --- judging one tumour ---------------------------------------------------------------------


class Job(NamedTuple):
    maf: pd.DataFrame  # text cells, MAF column names
    segments: pd.DataFrame  # chromosome, start, end, total, hscn1, hscn2
    purity: float
    ascat_file: Path | None = None
    ascat_purity: float = math.nan


class Judged(NamedTuple):
    refused: str | None  # why Onca could not read the tumour; the rest is then empty
    calls: dict[str, dict[str, np.ndarray]] = {}  # noqa: RUF012
    ascat_refused: bool = False
    marks: dict[str, np.ndarray] = {}  # noqa: RUF012


def _calls(block: TwoHitBlock) -> dict[str, np.ndarray]:
    def best(gene: GeneTwoHit) -> float:
        highs = [
            math.inf if e.mutated_share_high is None else e.mutated_share_high
            for e in gene.events
            if e.counted and e.in_loh
        ]
        return max(highs, default=-math.inf)

    genes = block.genes
    return {
        "answer": np.array([ANSWERS.index(g.answer) for g in genes], dtype=np.int8),
        "state": np.array([STATES.index(g.copy_state) for g in genes], dtype=np.int8),
        "counted": np.array([any(e.counted for e in g.events) for g in genes]),
        "breaking": np.array(
            [any(r.label == "breaking" for e in g.events for r in e.rows) for g in genes]
        ),
        "share_high": np.array([best(g) for g in genes]),
    }


def _without_clinvar(found: reader.AnnotatedSet) -> reader.AnnotatedSet:
    return found.model_copy(
        update={
            "mutations": tuple(
                m.model_copy(update={"label": "uncertain"}) if m.label == "clinvar" else m
                for m in found.mutations
            )
        }
    )


_BY_NAME = {g.gene.upper(): g for g in PANEL}


def _named(symbol: str) -> tuple[Any, bool]:
    """(panel gene a symbol means or None, whether by the panel's own name), as the reader does."""
    if symbol.upper() in _BY_NAME:
        return _BY_NAME[symbol.upper()], True
    return _BY_NAME.get(reader.gene_aliases().get(symbol, "").upper()), False


def silent_and_tp53(maf: pd.DataFrame) -> tuple[np.ndarray, bool]:
    """Genes with a silent change, and whether TP53 has a PASS row outside HARMLESS.

    Onca ignores silent rows, so they are matched here with its own name and position rules. A row
    naming TP53 counts as a TP53 mutation wherever it lies.
    """
    silent, other = np.zeros(len(GENES), dtype=bool), False
    for row in maf.to_dict("records"):
        v = {k: str(x).strip() for k, x in row.items()}
        gene, own = _named(v["Hugo_Symbol"])
        effect = v["Variant_Classification"]
        if gene is None or v.get("FILTER", "") not in _MAF_FILTER_KEPT:
            continue
        start = reader._whole_number(v["Start_Position"])
        end = reader._whole_number(v["End_Position"])
        if start is None:
            continue
        if end is None or end < start:
            end = start + max(len(v["Reference_Allele"]), 1) - 1
        inside = reader._in_gene(gene, _strip_chr(v["Chromosome"]), start, end, reader.FLANK)
        if effect == "Silent" and inside:
            silent[INDEX[gene.gene]] = True
        if gene.gene == H2_GENE and effect not in HARMLESS and (own or inside):
            other = True
    return silent, other


def _loh_lengths(profile: TumourProfile) -> tuple[np.ndarray, np.ndarray]:
    loh, known = np.zeros(len(AUTOSOMES)), np.zeros(len(AUTOSOMES))
    for s in profile.segments:
        if s.chromosome in AUTOSOMES and s.minor_cn is not None:
            i = AUTOSOMES.index(s.chromosome)
            known[i] += s.length
            loh[i] += s.length * rules._is_loh(s)
    return loh, known


def recount_genes() -> pd.DataFrame:
    old: dict[str, list[str]] = defaultdict(list)
    for name, gene in reader.gene_aliases().items():
        old[gene].append(name)
    return pd.DataFrame(
        [
            {
                "gene": g.gene,
                "chromosome": g.chromosome,
                "start": g.start,
                "end": g.end,
                "aliases": old[g.gene],
            }
            for g in PANEL
        ]
    )


def judge(job: Job) -> Judged:
    """Both programs' answers for one tumour, read through Onca's own file readers."""
    raw = job.segments
    generic = pd.DataFrame(
        {
            "chromosome": raw["chromosome"],
            "start": raw["start"],
            "end": raw["end"],
            "total_cn": raw["total"],
            "major_cn": raw[["hscn1", "hscn2"]].max(axis=1, skipna=False),
            "minor_cn": raw[["hscn1", "hscn2"]].min(axis=1, skipna=False),
        }
    )
    with tempfile.TemporaryDirectory() as folder:
        maf_file, segment_file = Path(folder) / "tumour.maf", Path(folder) / "segments.tsv"
        # Written by hand: a stray quote in a field must reach the reader as it is.
        lines = ["\t".join(job.maf.columns), *map("\t".join, job.maf.to_numpy().tolist())]
        maf_file.write_text("\n".join(lines) + "\n", encoding="utf-8")
        generic.to_csv(segment_file, sep="\t", index=False)
        try:
            profile = load_profile(segment_file, BUILD, purity=job.purity)
        except (InputError, ValidationError):
            return Judged("ABSOLUTE segments refused by Onca's reader")
        try:
            found = reader.read_annotated(maf_file, None, build=BUILD)
        except InputError:
            return Judged("MC3 rows refused by Onca's reader")
    strict = _without_clinvar(found)
    changed = any(m.label == "clinvar" for m in found.mutations)

    def both(p: TumourProfile, name: str) -> tuple[TwoHitBlock, dict[str, dict[str, np.ndarray]]]:
        qc = assess_quality(p, None)
        block = rules.compute_two_hit(p, found, ASSAY, qc)
        calls = _calls(block)
        less = _calls(rules.compute_two_hit(p, strict, ASSAY, qc)) if changed else calls
        return block, {name: calls, f"{name}_no_clinvar": less}

    block, calls = both(profile, "main")
    ascat_refused = False
    if job.ascat_file is not None:
        try:
            second = load_profile(job.ascat_file, BUILD, purity=job.ascat_purity)
        except (InputError, ValidationError):
            ascat_refused = True
        else:
            calls |= both(second, "ascat")[1]
    counted_again = two_hit_recount.recount(
        job.maf,
        generic.rename(columns={"total_cn": "total", "minor_cn": "minor"}),
        job.purity,
        recount_genes(),
        input_fails=assess_quality(profile, None).verdict == "fails",
    )
    if tuple(counted_again["gene"]) != GENES or tuple(g.gene for g in block.genes) != GENES:
        raise RuntimeError("the two programs do not list the same genes")
    silent, tp53_other = silent_and_tp53(job.maf)
    loh, known = _loh_lengths(profile)
    return Judged(
        None,
        calls,
        ascat_refused,
        {
            "recount": np.array([ANSWERS.index(a) for a in counted_again["answer"]], dtype=np.int8),
            "event": np.array([bool(g.events) for g in block.genes]),
            "silent": silent,
            "filtered": np.array([g.filtered_hit for g in block.genes]),
            "unreadable": np.array([g.unreadable_mutation for g in block.genes]),
            "tp53_other": np.array(tp53_other),
            "loh_bp": loh,
            "known_bp": known,
        },
    )


# --- reading the data -----------------------------------------------------------------------


@dataclass
class Aliquot:
    n_pass: int = 0
    other_kept: int = 0  # FILTER ".", empty or NA, which Onca also keeps
    rows: list[list[str]] = field(default_factory=list)
    has_kept: bool = False
    has_judged: bool = False


def _could_matter(symbol: str) -> bool:
    """A superset of the names either program uses, rows without a gene symbol included."""
    name = symbol.strip()
    return (
        _named(name)[0] is not None
        or name.lower() in reader._NO_SYMBOL | {"null"}
        or name.upper().startswith("ENS")
    )


def read_mc3(path: Path, wanted: set[str]) -> tuple[list[str], dict[str, Aliquot]]:
    """(column names, aliquot -> its counts and rows) for aliquots of the wanted samples.

    Kept: rows that could matter to a panel gene; rows that would make Onca refuse the file; and,
    so that "no usable mutation" is judged as on the whole file, the first PASS row and the first
    one with a gene symbol and an effect Onca knows.
    """
    found: dict[str, Aliquot] = defaultdict(Aliquot)
    names_seen: dict[str, bool] = {}
    # Only text that Onca does not use could hold a character that is not UTF-8.
    with gzip.open(path, "rt", encoding="utf-8", errors="replace", newline="\n") as text:
        header = next(line for line in text if line.strip() and not line.startswith("#"))
        names = _maf_fields(header)
        columns = [c for c in MAF_COLUMNS if c in names]
        needed = (
            *("Hugo_Symbol", "Variant_Classification", "FILTER"),
            *("Tumor_Sample_Barcode", "Start_Position", "NCBI_Build"),
        )
        if missing := [c for c in needed if c not in columns]:
            raise ValueError(f"MC3 lacks columns: {', '.join(missing)}")
        i_name, i_effect, i_filter, i_sample, i_start, i_build = map(names.index, needed)
        at = [names.index(c) for c in columns]
        last = max(at)
        for number, line in enumerate(text, 2):
            if not line.strip() or line.startswith("#"):
                continue
            f = _maf_fields(line) if '"' in line else line.rstrip("\r\n").split("\t")
            if len(f) <= last:
                raise ValueError(f"MC3 data line {number} is shorter than the header")
            sample = f[i_sample].strip()
            if sample[:15] not in wanted:
                continue
            aliquot = found[sample]
            status, symbol = f[i_filter].strip(), f[i_name].strip()
            kept = status in _MAF_FILTER_KEPT
            aliquot.n_pass += status == "PASS"
            aliquot.other_kept += kept and status != "PASS"
            matters = names_seen.get(symbol)
            if matters is None:
                matters = names_seen[symbol] = _could_matter(symbol)
            judged = (
                kept
                and symbol.lower() not in reader._NO_SYMBOL
                and f[i_effect].strip() in reader._RECOGNISED
            )
            witness = (kept and not aliquot.has_kept) or (judged and not aliquot.has_judged)
            aliquot.has_kept |= kept
            aliquot.has_judged |= judged
            refused = (kept and reader._whole_number(f[i_start].strip()) is None) or (
                _BUILD_WORDS.get(f[i_build].strip().lower()) is not BUILD
                and f[i_build].strip() not in {"", "NA", "."}
            )
            if matters or witness or refused:
                aliquot.rows.append([f[i] for i in at])
    return columns, dict(found)


def read_absolute_segments(path: Path, wanted: set[str]) -> tuple[dict[str, pd.DataFrame], int]:
    """(segments by sample, rows left out for want of a place or a total)."""
    use = {
        "Sample": "sample",
        "Chromosome": "chromosome",
        "Start": "start",
        "End": "end",
        "Modal_Total_CN": "total",
        "Modal_HSCN_1": "hscn1",
        "Modal_HSCN_2": "hscn2",
    }
    parts = []
    for chunk in pd.read_csv(
        path, sep="\t", usecols=list(use), dtype={"Chromosome": str}, chunksize=500_000
    ):
        parts.append(chunk[chunk["Sample"].astype(str).str[:15].isin(wanted)])
    table = pd.concat(parts, ignore_index=True).rename(columns=use)
    for column in ("start", "end", "total", "hscn1", "hscn2"):
        table[column] = pd.to_numeric(table[column], errors="coerce")
    complete = table[["chromosome", "start", "end", "total"]].notna().all(axis=1)
    dropped = int((~complete).sum())
    table = table[complete].astype({"start": "int64", "end": "int64"})
    chromosomes = {c: independent_recount.normalise_chrom(c) for c in table["chromosome"].unique()}
    table["chromosome"] = table["chromosome"].map(chromosomes)
    table["sample"] = table["sample"].str[:15]
    return {str(k): g.drop(columns="sample") for k, g in table.groupby("sample")}, dropped


def choose_ascat(summary: pd.DataFrame, folder: Path) -> tuple[dict[str, tuple[Path, float]], int]:
    """Patient -> (segment file, purity) of its first primary QC-pass case by barcode; and how many
    further cases were not used."""
    s = summary[summary["QC"].astype(str).str.strip() == QC_PASS]
    s = s[s["barcodeTumour"].astype(str).map(is_primary)].sort_values("barcodeTumour")
    first = s.assign(patient=s["barcodeTumour"].map(patient_barcode)).drop_duplicates("patient")
    cases = {
        str(patient): (folder / f"{name}.segments.txt", float(purity))
        for patient, name, purity in zip(
            first["patient"], first["name"], first["purity"], strict=True
        )
    }
    return cases, len(s) - len(first)


@dataclass(frozen=True)
class Inputs:
    mc3: Path
    segments: Path
    tables: Path
    types: Path
    ascat_summary: Path
    ascat_segments: Path

    @classmethod
    def standard(cls) -> Inputs:
        pancan, ascat = _common.pancan_dir(), _common.raw_dir()
        return cls(
            data_dir() / "validation" / "mc3" / "mc3.v0.2.8.PUBLIC.maf.gz",
            pancan / "TCGA_mastercalls.abs_segtabs.fixed.txt",
            pancan / "TCGA_mastercalls.abs_tables_JSedit.fixed.txt",
            pancan / "PANCAN_ArmCallsAndAneuploidyScore_092817.txt",
            ascat / "summary.tsv",
            ascat / "segments",
        )

    def files(self) -> dict[str, Path]:
        return {k: v for k, v in vars(self).items() if k != "ascat_segments"}


def usable_purity(value: float) -> bool:
    return 0 < value <= 1  # False for NaN


def _empty_calls() -> dict[str, np.ndarray]:
    n = len(GENES)
    return {
        "answer": np.full(n, CANT_TELL, dtype=np.int8),
        "state": np.full(n, UNKNOWN, dtype=np.int8),
        "counted": np.zeros(n, dtype=bool),
        "breaking": np.zeros(n, dtype=bool),
        "share_high": np.full(n, -math.inf),
    }


def assemble(
    barcodes: list[str],
    cancer_type: Sequence[str],
    purity: Sequence[float],
    n_pass: Sequence[int],
    judged: Sequence[Judged],
    left_out: dict[str, Any],
) -> Cohort:
    """The cohort of the tumours Onca could read; ``judged`` may hold none that were refused."""
    empty = _empty_calls()

    def calls(name: str) -> Calls:
        rows = [j.calls.get(name, empty) for j in judged]
        return Calls(**{f: np.array([r[f] for r in rows]) for f in CALL_FIELDS})

    return Cohort(
        barcodes=barcodes,
        cancer_type=np.array(cancer_type, dtype=str),
        purity=np.array(purity, dtype=float),
        n_pass=np.array(n_pass, dtype=np.int64),
        main=calls("main"),
        main_no_clinvar=calls("main_no_clinvar"),
        ascat=calls("ascat"),
        ascat_no_clinvar=calls("ascat_no_clinvar"),
        in_ascat=np.array(["ascat" in j.calls for j in judged], dtype=bool),
        **{k: np.array([j.marks[k] for j in judged]) for k in judged[0].marks},
        left_out=left_out,
    )


def worker_count(asked: int | None) -> int:
    """At most MAX_WORKERS, leaving FREE_CORES cores and FREE_MEMORY_MB of memory."""
    if asked is not None:
        return max(asked, 1)
    free = FREE_MEMORY_MB + WORKER_MB
    for line in Path("/proc/meminfo").read_text().splitlines():
        if line.startswith("MemAvailable:"):
            free = int(line.split()[1]) // 1024
    room = (free - FREE_MEMORY_MB) // WORKER_MB
    return max(1, min(MAX_WORKERS, (os.cpu_count() or 1) - FREE_CORES, room))


def judge_all(jobs: Iterable[Job], workers: int) -> list[Judged]:
    if workers == 1:
        return [judge(job) for job in jobs]
    # Not forked from here: numpy and pandas have started threads, and a fork could then hang.
    context = multiprocessing.get_context("forkserver")
    with ProcessPoolExecutor(max_workers=workers, mp_context=context) as pool:
        return list(pool.map(judge, jobs, chunksize=20))


def build_cohort(inputs: Inputs, workers: int) -> Cohort:
    chosen = independent_recount.choose_samples(
        pd.read_csv(inputs.tables, sep="\t", low_memory=False)
    )
    types = read_taylor(inputs.types)["cancer_type"].str.strip().to_dict()
    ascat, ascat_repeats = choose_ascat(
        pd.read_csv(inputs.ascat_summary, sep="\t"), inputs.ascat_segments
    )
    purity_of = {
        str(s)[:15]: float(p)
        for s, p in zip(chosen["sample"], chosen["absolute_purity"], strict=True)
    }
    print(f"{len(purity_of)} tumours chosen; reading MC3", flush=True)
    columns, aliquots = read_mc3(inputs.mc3, set(purity_of))
    by_sample: dict[str, list[str]] = defaultdict(list)
    for barcode in sorted(aliquots):
        by_sample[barcode[:15]].append(barcode)
    print("reading ABSOLUTE segments", flush=True)
    segments, no_total = read_absolute_segments(inputs.segments, set(purity_of))

    out: Counter[str] = Counter()
    notes: Counter[str] = Counter()
    ascat_out: Counter[str] = Counter()
    samples: list[str] = []
    jobs: list[Job] = []
    for sample in sorted(purity_of):
        names = by_sample.get(sample, [])
        purity = purity_of[sample]
        if not names:
            out["not in MC3"] += 1
            continue
        notes["samples with several MC3 aliquots"] += len(names) > 1
        aliquot = aliquots[names[0]]
        if aliquot.n_pass == 0:
            out["no PASS mutation in MC3"] += 1
            notes["of these, another aliquot has a PASS mutation"] += any(
                aliquots[n].n_pass for n in names[1:]
            )
            continue
        if not usable_purity(purity):
            out["no ABSOLUTE purity"] += 1
            continue
        if sample not in segments:
            out["no ABSOLUTE segments"] += 1
            continue
        notes["MC3 rows with FILTER '.', empty or NA, not counted as PASS"] += aliquot.other_kept
        file, ascat_purity = ascat.get(patient_barcode(sample), (None, math.nan))
        if file is None:
            ascat_out["no primary ASCAT case with QC Pass"] += 1
        elif not usable_purity(ascat_purity):
            ascat_out["no ASCAT purity"] += 1
            file = None
        elif not file.exists():
            ascat_out["no ASCAT segments file"] += 1
            file = None
        samples.append(sample)
        maf = pd.DataFrame(aliquot.rows, columns=columns, dtype=object)
        jobs.append(Job(maf, segments[sample], purity, file, ascat_purity))
    n_pass = {s: aliquots[by_sample[s][0]].n_pass for s in samples}
    del aliquots, segments
    print(f"judging {len(jobs)} tumours in {workers} processes", flush=True)
    results = judge_all(jobs, workers)
    del jobs

    kept = [(s, j) for s, j in zip(samples, results, strict=True) if j.refused is None]
    out.update(j.refused for j in results if j.refused is not None)
    if not kept:
        raise SystemExit("No tumour is left to check.")
    ascat_out["ASCAT segments refused by Onca's reader"] = sum(j.ascat_refused for _, j in kept)
    kinds = [types.get(patient_barcode(s)) or "" for s, _ in kept]
    counts = [n_pass[s] for s, _ in kept]
    many = [n > MAX_PASS_MUTATIONS for n in counts]
    return assemble(
        [s for s, _ in kept],
        kinds,
        [purity_of[s] for s, _ in kept],
        counts,
        [j for _, j in kept],
        {
            "chosen_from_absolute": len(purity_of),
            "left_out": dict(out),
            "used": len(kept),
            "left_out_of_h2_h4_h5": {
                f"more than {MAX_PASS_MUTATIONS} PASS mutations": sum(many),
                "no cancer type": sum(not k and not m for k, m in zip(kinds, many, strict=True)),
            },
            "not_in_h3": dict(ascat_out),
            "notes": {
                **notes,
                "further ASCAT cases of the same patient, not used": ascat_repeats,
                "ABSOLUTE rows without a place or a total, not used": no_total,
            },
        },
    )


# --- approval and output --------------------------------------------------------------------


def _git(root: Path, *args: str) -> subprocess.CompletedProcess[bytes]:
    return subprocess.run(["git", "-C", str(root), *args], capture_output=True, check=False)


def approved_commit(commit: str, root: Path) -> str:
    """The full hash of the approved commit, or a refusal."""
    name = f"{commit}^{{commit}}"
    found = _git(root, "rev-parse", "--verify", "--quiet", "--end-of-options", name)
    if found.returncode:
        raise SystemExit(f"Refused: {commit!r} is not a commit in this repository.")
    full = found.stdout.decode().strip()
    if _git(root, "merge-base", "--is-ancestor", full, "HEAD").returncode:
        raise SystemExit("Refused: the approved commit is not in the current history.")
    then = _git(root, "show", f"{full}:{DEFINITIONS}")
    if then.returncode:
        raise SystemExit(f"Refused: the approved commit does not contain {DEFINITIONS}.")
    later = _git(root, "log", "--format=%H", f"{full}..HEAD", "--", DEFINITIONS).stdout.strip()
    file = root / DEFINITIONS
    now = file.read_bytes().replace(b"\r\n", b"\n") if file.exists() else b""
    if later or now != then.stdout.replace(b"\r\n", b"\n"):
        raise SystemExit(f"Refused: {DEFINITIONS} has changed since the approved commit.")
    return full


def _sha256(path: Path) -> str:
    with path.open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()


def _plain(value: Any) -> Any:
    """For JSON: NaN becomes null and infinity a word."""
    if isinstance(value, Mapping):
        return {str(k): _plain(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_plain(v) for v in value]
    if isinstance(value, np.generic):
        value = value.item()
    if isinstance(value, float) and not math.isfinite(value):
        return None if math.isnan(value) else "infinite"
    return value


def _num(value: float, digits: int = 2) -> str:
    if math.isnan(value):
        return "none"
    return "infinite" if math.isinf(value) else f"{value:.{digits}f}"


def _pct(value: float) -> str:
    return "none" if math.isnan(value) else f"{100 * value:.1f}%"


def _p(value: float) -> str:
    return "none" if math.isnan(value) else f"{value:.1e}"


def _h2_text(r: Mapping[str, Any]) -> str:
    return (
        f"{_pct(r['likely_share'])} likely ({r['likely']} of {r['mutated_tumours']}); where "
        f"compared {_pct(r['likely_share_where_compared'])} against "
        f"{_pct(r['comparison_loh_share'])}, difference "
        f"{_num(100 * r['difference'], 1)} points; {r['mutated_without_comparison']} mutated "
        f"tumours ({_pct(r['mutated_without_comparison_share'])}) had no comparison group"
    )


def _h3_text(r: Mapping[str, Any]) -> str:
    return (
        f"kappa {_num(r['kappa'], 3)} ({_num(r['kappa_low'], 3)} to {_num(r['kappa_high'], 3)}), "
        f"{r['pairs']} pairs"
    )


def _h4_text(r: Mapping[str, Any]) -> str:
    return f"{r['genes_passing']} of {len(r['genes'])} genes pass"


def _h5_text(r: Mapping[str, Any]) -> str:
    return (
        f"odds ratio {_num(r['odds_ratio'])}; upper limit {_num(r['high'], 3)} usual, "
        f"{_num(r['resampled_high'], 3)} resampled; {r['silent_pairs_used']} pairs with a silent "
        "mutation"
    )


def _rows(header: Sequence[str], rows: Iterable[Sequence[object]]) -> list[str]:
    return [
        "| " + " | ".join(header) + " |",
        "|" + "---|" * len(header),
        *("| " + " | ".join(map(str, r)) + " |" for r in rows),
        "",
    ]


def _gene_rows(r: Mapping[str, Any]) -> list[str]:
    return _rows(
        ("Gene", "Odds ratio (95%)", "p", "Breaking: LOH / not", "None: LOH / not", "Passes"),
        (
            (
                gene,
                f"{_num(v['odds_ratio'])} ({_num(v['low'])} to {_num(v['high'])})",
                _p(v["p_one_sided"]),
                f"{v['breaking_and_loh']} / {v['breaking_no_loh']}",
                f"{v['none_counted_and_loh']} / {v['none_counted_no_loh']}",
                "yes" if v["passes"] else "no",
            )
            for gene, v in r["genes"].items()
        ),
    )


def markdown(summary: Mapping[str, Any]) -> str:
    """Text to paste under "Results" in the definitions file."""
    checks, extra, tumours = summary["checks"], summary["without_a_mark"], summary["tumours"]
    h1 = checks["H1"]
    h1_text = (  # four decimals: 99.96% must not read as 100.0%
        f"{_num(100 * h1['equal_share'], 4)}% of {h1['pairs']} pairs equal, {h1['different']} "
        f"different; {_num(100 * h1['equal_share_with_a_mutation'], 4)}% of "
        f"{h1['pairs_with_a_mutation']} pairs with a mutation"
    )
    lines = [
        f"Run {summary['date']}, definitions approved in {summary['approved_definitions'][:7]}, "
        f"code {summary['head'][:7]}. {tumours['used']} tumours.",
        "",
        *_rows(
            ("Check", "Mark", "Result", "Status"),
            [
                ("H1 recount", "at least 99.9% equal, all explained", h1_text, h1["status"]),
                (
                    "H2 TP53",
                    "at least 75% likely and 30 points above",
                    _h2_text(checks["H2"]),
                    checks["H2"]["status"],
                ),
                (
                    "H3 repeatability",
                    "kappa at least 0.70, 500 pairs",
                    _h3_text(checks["H3"]),
                    checks["H3"]["status"],
                ),
                (
                    "H4 enrichment",
                    "6 of 8 genes",
                    _h4_text(checks["H4"]),
                    checks["H4"]["status"],
                ),
                (
                    "H5 control",
                    "upper limit at most 1.25, 1,000 pairs",
                    _h5_text(checks["H5"]),
                    checks["H5"]["status"],
                ),
            ],
        ),
        f"All five pass: {'yes' if summary['all_pass'] else 'no'}.",
        "",
        "H4, gene by gene:",
        "",
        *_gene_rows(checks["H4"]),
        "Left out:",
        "",
    ]
    left = [
        ("All checks", tumours["left_out"], "tumours"),
        ("H2, H4, H5", tumours["left_out_of_h2_h4_h5"], "tumours"),
        ("H3", tumours["not_in_h3"], "tumours"),
        ("H2, mutated", checks["H2"]["left_out_mutated"], "tumours"),
        ("H2, comparison", checks["H2"]["left_out_comparison"], "tumours"),
        ("H3", checks["H3"]["left_out"], "pairs"),
        *((f"H4, {g}", v["left_out"], "tumours") for g, v in checks["H4"]["genes"].items()),
        (
            "H5",
            {
                **checks["H5"]["left_out"],
                "stratum adds no information": checks["H5"]["pairs_in_uninformative_strata"],
            },
            "pairs",
        ),
        ("Notes", tumours["notes"], "see each"),
    ]
    lines += _rows(
        ("From", "Counted in", "Reason and number"),
        (
            (where, unit, "; ".join(f"{why}: {n}" for why, n in d.items()) or "none")
            for where, d, unit in left
        ),
    )
    less, by_loh = extra["without_clinvar_only"], extra["by_loh_elsewhere"]
    lines += ["Reported without a mark:", ""]
    lines += _rows(
        ("Variant", "Check", "Result"),
        [
            *(
                (f"mutated-copy cut {cut}", name, text(r[name]))
                for cut, r in extra["other_cuts"].items()
                for name, text in (("H2", _h2_text), ("H3", _h3_text))
            ),
            *(
                ("ClinVar-only mutations not counted", name, text(less[name]))
                for name, text in (
                    ("H2", _h2_text),
                    ("H3", _h3_text),
                    ("H4", _h4_text),
                    ("H5", _h5_text),
                )
            ),
            ("also split by LOH elsewhere", "H2", _h2_text(by_loh["H2"])),
            ("also split by LOH elsewhere", "H4", _h4_text(by_loh["H4"])),
        ],
    )
    lines += ["H4 also split by LOH elsewhere:", "", *_gene_rows(by_loh["H4"])]
    totals: Counter[str] = Counter()
    for counts in extra["answers_per_gene"].values():
        totals.update(counts)
    lines += ["Answers over all genes and tumours (each gene's counts are in summary.json):", ""]
    lines += _rows(("Answer", "Pairs"), ((a, totals[a]) for a in ANSWERS))
    return "\n".join(lines)


def write_differences(c: Cohort, path: Path) -> None:
    """The tumours behind H1's differences, for tracing. This file names samples: keep it local."""
    rows = [
        (
            c.barcodes[t],
            GENES[g],
            ANSWERS[c.main.answer[t, g]],
            STATES[c.main.state[t, g]],
            ANSWERS[c.recount[t, g]],
        )
        for t, g in np.argwhere(c.recount != c.main.answer)
    ]
    columns = ["sample", "gene", "onca", "copy_state", "recount"]
    pd.DataFrame(rows, columns=columns).to_csv(path, sep="\t", index=False)


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Run the registered two-hit checks H1-H5.")
    ap.add_argument(
        "--approved-definitions",
        required=True,
        metavar="COMMIT",
        help=f"the commit of {DEFINITIONS} that Harry approved",
    )
    ap.add_argument("--workers", type=int, default=None, help="default: by free cores and memory")
    ap.add_argument("--out", type=Path, default=data_dir() / "validation" / "two_hit")
    args = ap.parse_args(argv)
    commit = approved_commit(args.approved_definitions, ROOT)
    if (args.out / "summary.json").exists():
        raise SystemExit("Refused: an earlier result exists; give another folder with --out.")
    inputs = Inputs.standard()
    absent = [k for k, p in inputs.files().items() if not p.is_file()]
    if absent:
        raise SystemExit(f"Refused: input files not found: {', '.join(absent)}.")

    started = time.time()
    cohort = build_cohort(inputs, worker_count(args.workers))
    print("running the checks", flush=True)
    code = [Path(__file__), Path(two_hit_recount.__file__), Path(rules.__file__)]
    summary = {
        "date": dt.date.today().isoformat(),
        "approved_definitions": commit,
        "head": _git(ROOT, "rev-parse", "HEAD").stdout.decode().strip(),
        "sha256": {
            **{k: _sha256(p) for k, p in inputs.files().items()},
            **{p.name: _sha256(p) for p in [*code, Path(reader.__file__)]},
        },
        "tumours": cohort.left_out,
        **run_checks(cohort),
        "seconds": round(time.time() - started),
    }
    text = json.dumps(_plain(summary), indent=2, allow_nan=False) + "\n"
    table = markdown(summary)
    if "TCGA-" in text + table:
        raise RuntimeError("a sample barcode reached the output; nothing was written")
    args.out.mkdir(parents=True, exist_ok=True)
    write_differences(cohort, args.out / "h1_differences.tsv")
    (args.out / "results.md").write_text(table, encoding="utf-8")
    (args.out / "summary.json").write_text(text, encoding="utf-8")
    print(f"done in {summary['seconds']} s: {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
