"""Source concordance: does Onca read the same TCGA tumour the same way from GDC and from hg19?

Check 3 (relapse_next_events.py) runs Onca on GDC open ASCAT2 allele-specific segments (GRCh38,
no purity or ploidy supplied: Onca derives them). The cancer-type paths were built from the TCGA
ASCAT hg19 cohort with purity and ploidy supplied (build_evolution_paths.py). This check reads
the SAME tumours both ways and measures how far the two readings agree, so a mismatch between
sources cannot silently distort check 3.

Sample: TCGA primary tumours with an open GDC ASCAT2 segment file that are QC-pass in the hg19
cohort. Deterministic (seeded) stratified sample with a per-cancer-type cap; the primaries of
the relapse pairs check 3 uses are taken first. The sample list is written by --count-only and
committed before any comparison is run.

Both readings come from the build's own code: the GDC side from relapse_next_events.analyse_file,
the hg19 side from the build's evolution_labels.tsv row (the paths' source of truth; its
placement status is derived from the doubling call and whether the cancer type has a path).
Only whole-arm gain and copy-neutral LOH events are compared (losses are not validated), and
only in tumours called doubled by both sources, on events both sides report. Pass/fail is not
decided by this script's author: marks come from the registry when it has them, else DRAFT
constants below (TODO(Task 12)).

Run as `python -m scripts.validation.source_concordance` (--count-only, then --fetch, then the default run).
Outputs (default ONCA_DATA_DIR/validation/source_concordance/): source_concordance_tumours.tsv,
source_concordance_events.tsv, source_concordance_summary.json.
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
from collections import Counter
from collections.abc import Callable, Sequence
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

import httpx
import numpy as np
import pandas as pd

from onca.config import data_dir
from onca.evolution.paths import EvolutionPaths, load_evolution_paths
from onca.evolution.registry import load_evolution_registry
from onca.reference.gdc_pairs import (
    PairPick,
    PickedFile,
    fetch_listing,
    fetch_pairs,
    select_recurrence_pairs,
)
from scripts.validation._common import kappa
from scripts.validation.build_evolution_paths import _kind as event_kind
from scripts.validation.relapse_next_events import (
    Analyse,
    Analysed,
    _read,
    analyse_file,
    stable_seed,
)

log = logging.getLogger(__name__)

__all__ = ["Analyse", "Analysed", "analyse_file"]

SEED = 2026
# DRAFT sample size and cap, TODO(Task 12): confirm with the human before the sample list is
# committed. 300 tumours, at most 30 per cancer type (relapse-pair primaries count toward the cap
# but are never dropped for it).
N_TOTAL = 300
PER_TYPE_CAP = 30
# DRAFT pass marks, TODO(Task 12): used only when the approved registry has no check with the
# id given beside each (its min_value). Reasoning: the WGD and event marks mirror the arm-call
# bar used for check 0 (agreement 0.85, kappa 0.70); WGD is a single clean call so a higher draft.
DRAFT_WGD_AGREEMENT = 0.90  # registry id: source_concordance_wgd_agreement
DRAFT_WGD_KAPPA = 0.80  # source_concordance_wgd_kappa
DRAFT_EVENT_AGREEMENT = 0.85  # source_concordance_event_agreement
DRAFT_EVENT_KAPPA = 0.70  # source_concordance_event_kappa
DRAFT_MIN_TUMOURS = 100  # source_concordance_min_tumours (compared tumours)
COMPARED_KINDS = ("gain", "loh")

TUMOUR_COLUMNS = [
    "case",
    "cancer_type",
    "relapse_primary",
    "included",
    "excluded_reason",
    "gdc_status",
    "hg19_status",
    "gdc_wgd",
    "hg19_wgd",
    "gdc_ploidy",
    "hg19_ploidy",
    "gdc_high_ploidy",
    "hg19_high_ploidy",
    "gdc_qc_fails",
    "hg19_qc_fails",
]
EVENT_COLUMNS = ["case", "cancer_type", "event_id", "kind", "gdc_label", "hg19_label"]


@dataclass(frozen=True)
class Sample:
    case: str  # the hg19 cohort's name for the tumour (its row in evolution_labels.tsv)
    patient: str  # GDC case submitter id (also the download folder)
    cancer_type: str
    sample: str  # GDC sample submitter id, e.g. TCGA-AB-1234-01A
    file_id: str
    md5: str
    relapse_primary: bool


# ------------------------------------------------------------------------ sample selection


def _sample_key(barcode: str) -> str:
    return barcode[:16]  # TCGA-XX-XXXX-01A: patient, sample type and vial


def select_samples(
    hits: Sequence[Any],
    cohort: pd.DataFrame,
    n_total: int = N_TOTAL,
    per_type_cap: int = PER_TYPE_CAP,
    seed: int = SEED,
) -> list[Sample]:
    """Primary tumours with an open GDC file that are QC-pass in the hg19 cohort.

    Relapse-pair primaries (as check 3 selects them) come first, then each cancer type (name
    order) contributes one tumour per round, drawn in a seeded random order, until ``n_total``
    or every type has reached ``per_type_cap``. Independent of the order of the inputs."""
    ok = cohort[cohort["QC"].astype(str).str.strip() == "Pass"]
    by_sample = {
        _sample_key(str(r.barcodeTumour)): (str(r.name), str(r.cancer_type))
        for r in ok.sort_values("barcodeTumour").itertuples(index=False)
        if str(r.barcodeTumour)[13:15] == "01"
    }
    found: dict[str, Sample] = {}
    for h in hits:
        if h.get("access", "open") != "open":
            continue
        for case in h["cases"]:
            for s in case["samples"]:
                if s["tissue_type"] != "Tumor" or s["sample_type"] != "Primary Tumor":
                    continue
                match = by_sample.get(_sample_key(s["submitter_id"]))
                if match is None:
                    continue
                cur = found.get(s["submitter_id"])
                if cur is None or h["file_id"] < cur.file_id:
                    found[s["submitter_id"]] = Sample(
                        match[0],
                        case["submitter_id"],
                        match[1],
                        s["submitter_id"],
                        h["file_id"],
                        h["md5sum"],
                        False,
                    )
    relapse = {
        p.primary.sample for p in select_recurrence_pairs(list(hits), assume_open=True)
    } & set(found)
    chosen = [Sample(**{**asdict(found[s]), "relapse_primary": True}) for s in sorted(relapse)]
    count = Counter(s.cancer_type for s in chosen)
    queues: dict[str, list[Sample]] = {}
    for key in sorted(found):
        if key not in relapse:
            queues.setdefault(found[key].cancer_type, []).append(found[key])
    for ctype, q in queues.items():
        rng = np.random.default_rng(stable_seed(ctype, seed))
        q[:] = [q[i] for i in rng.permutation(len(q))]
    progress = True
    while len(chosen) < n_total and progress:
        progress = False
        for ctype in sorted(queues):
            if len(chosen) < n_total and queues[ctype] and count[ctype] < per_type_cap:
                chosen.append(queues[ctype].pop(0))
                count[ctype] += 1
                progress = True
    return sorted(chosen, key=lambda s: (s.cancer_type, s.case))


def samples_json(samples: Sequence[Sample], n_total: int, per_type_cap: int, seed: int) -> str:
    doc = {
        "seed": seed,
        "n_total": n_total,
        "per_type_cap": per_type_cap,
        "samples": [asdict(s) for s in samples],
    }
    return json.dumps(doc, indent=2) + "\n"


def load_samples(path: Path) -> list[Sample]:
    doc = json.loads(path.read_text(encoding="utf-8"))
    return [Sample(**d) for d in doc["samples"]]


# ------------------------------------------------------------------------------ the two sides


@dataclass
class Side:
    """One source's reading of a tumour."""

    status: str
    wgd: bool | None
    ploidy: float | None
    qc_fails: bool
    events: dict[str, tuple[str, str]] = field(default_factory=dict)  # id -> (kind, label)


def gdc_side(a: Analysed) -> Side:
    r = a.reading
    wgd: bool | None
    if r.status == "no_doubling":
        wgd = False
    elif r.status in ("placed", "labels_only"):
        wgd = True
    else:
        wgd = None  # no allele data, or the doubling call did not run
    events = {e.event_id: (str(e.kind), str(e.label)) for e in r.events}
    return Side(r.status, wgd, a.ploidy, r.qc_unreliable, events)


def hg19_side(row: pd.Series, paths: EvolutionPaths) -> Side:
    raw = row["wgd"]
    wgd = None if pd.isna(raw) else bool(raw)
    if wgd is None:
        status = "not_run"
    elif not wgd:
        status = "no_doubling"
    else:
        status = "placed" if str(row["cancer_type"]) in paths.paths else "labels_only"
    ploidy = None if pd.isna(row["ploidy"]) else float(row["ploidy"])
    events = {
        str(c)[3:]: (event_kind(str(c)[3:]), str(v))
        for c, v in row.items()
        if str(c).startswith("ev:") and not pd.isna(v)
    }
    return Side(status, wgd, ploidy, str(row["qc_verdict"]) == "fails", events)


@dataclass
class TumourResult:
    sample: Sample
    excluded_reason: str = ""
    gdc: Side | None = None
    hg19: Side | None = None

    @property
    def included(self) -> bool:
        return not self.excluded_reason

    def row(self, high_ploidy: float) -> dict[str, Any]:
        g, h = self.gdc, self.hg19
        return {
            "case": self.sample.case,
            "cancer_type": self.sample.cancer_type,
            "relapse_primary": self.sample.relapse_primary,
            "included": self.included,
            "excluded_reason": self.excluded_reason,
            "gdc_status": g.status if g else None,
            "hg19_status": h.status if h else None,
            "gdc_wgd": g.wgd if g else None,
            "hg19_wgd": h.wgd if h else None,
            "gdc_ploidy": g.ploidy if g else None,
            "hg19_ploidy": h.ploidy if h else None,
            "gdc_high_ploidy": _high(g, high_ploidy),
            "hg19_high_ploidy": _high(h, high_ploidy),
            "gdc_qc_fails": g.qc_fails if g else None,
            "hg19_qc_fails": h.qc_fails if h else None,
        }


def _high(side: Side | None, limit: float) -> bool | None:
    return None if side is None or side.ploidy is None else side.ploidy > limit


def assess_sample(
    s: Sample, raw: Path, labels: pd.DataFrame, analyse: Analyse, paths: EvolutionPaths
) -> TumourResult:
    res = TumourResult(s)
    rows = labels[labels["case"] == s.case]
    if rows.empty:
        res.excluded_reason = "hg19_row_missing"
        return res
    read = _read(raw / s.patient / f"{s.sample}.seg.txt", s.cancer_type, analyse)
    if isinstance(read, str):
        res.excluded_reason = read
        return res
    res.gdc = gdc_side(read)
    res.hg19 = hg19_side(rows.iloc[0], paths)
    return res


# -------------------------------------------------------------------------------- statistics


def _kappa(a: Sequence[object], b: Sequence[object]) -> float | None:
    if len(a) == 0:
        return None
    k = kappa(a, b)
    return None if np.isnan(k) else float(k)


def _agreement(a: Sequence[object], b: Sequence[object]) -> dict[str, Any]:
    """n, agreement and kappa of two paired label lists (null when undefined)."""
    n = len(a)
    agree = sum(x == y for x, y in zip(a, b, strict=True))
    return {
        "n": n,
        "agree": agree,
        "agreement": agree / n if n else None,
        "kappa": _kappa(a, b),
    }


def _paired(rs: Sequence[TumourResult], get: Callable[[Side], Any]) -> tuple[list[Any], list[Any]]:
    """(gdc, hg19) values for tumours where both sides have one."""
    pairs = [
        (get(r.gdc), get(r.hg19))
        for r in rs
        if r.gdc and r.hg19 and get(r.gdc) is not None and get(r.hg19) is not None
    ]
    return [p[0] for p in pairs], [p[1] for p in pairs]


def _event_rows(rs: Sequence[TumourResult]) -> list[dict[str, Any]]:
    out: list[dict[str, Any]] = []
    for r in rs:
        if not (r.gdc and r.hg19 and r.gdc.wgd and r.hg19.wgd):
            continue
        for eid in sorted(set(r.gdc.events) | set(r.hg19.events)):
            kind = (r.gdc.events.get(eid) or r.hg19.events[eid])[0]
            if kind not in COMPARED_KINDS:
                continue
            out.append(
                {
                    "case": r.sample.case,
                    "cancer_type": r.sample.cancer_type,
                    "event_id": eid,
                    "kind": kind,
                    "gdc_label": (r.gdc.events.get(eid) or (None, None))[1],
                    "hg19_label": (r.hg19.events.get(eid) or (None, None))[1],
                }
            )
    return out


def _event_summary(rows: pd.DataFrame, kind: str, n_tumours: int) -> dict[str, Any]:
    k = rows[rows["kind"] == kind]
    both = k[k["gdc_label"].notna() & k["hg19_label"].notna()]
    lab = both[(both["gdc_label"] != "ambiguous") & (both["hg19_label"] != "ambiguous")]
    out: dict[str, Any] = {
        "n_tumours": n_tumours,
        "n_both_present": len(both),
        "gdc_only": int((k["gdc_label"].notna() & k["hg19_label"].isna()).sum()),
        "hg19_only": int((k["gdc_label"].isna() & k["hg19_label"].notna()).sum()),
        "n_both_labelled": len(lab),
        "share_ambiguous_gdc": (
            float((both["gdc_label"] == "ambiguous").mean()) if len(both) else None
        ),
        "share_ambiguous_hg19": (
            float((both["hg19_label"] == "ambiguous").mean()) if len(both) else None
        ),
        "confusion": {
            f"hg19:{a}|gdc:{b}": int(n)
            for (a, b), n in lab.groupby(["hg19_label", "gdc_label"]).size().items()
        },
    }
    a = _agreement(list(lab["gdc_label"]), list(lab["hg19_label"]))
    out.update(agree=a["agree"], agreement=a["agreement"], kappa=a["kappa"])
    return out


def _registry_mark(check_id: str, draft: float) -> float:
    for c in load_evolution_registry().checks:
        if c.id == check_id and c.min_value is not None:
            return float(c.min_value)
    return draft


def _meets(value: float | None, mark: float) -> bool | None:
    return None if value is None else value >= mark


def summarise(
    results: Sequence[TumourResult], high_ploidy: float, event_table: pd.DataFrame
) -> dict[str, Any]:
    inc = [r for r in results if r.included]
    out: dict[str, Any] = {
        "n_selected": len(results),
        "n_compared": len(inc),
        "excluded": dict(
            sorted(Counter(r.excluded_reason for r in results if r.excluded_reason).items())
        ),
        "by_cancer_type": dict(sorted(Counter(r.sample.cancer_type for r in inc).items())),
        "n_relapse_primaries": sum(r.sample.relapse_primary for r in inc),
        "high_ploidy_limit": high_ploidy,
        "event_scope": (
            "whole-arm gains and copy-neutral LOH; tumours called doubled by both sources; "
            "events reported by both sources"
        ),
    }
    g, h = _paired(inc, lambda s: s.wgd)
    wgd = _agreement(g, h)
    wgd["counts"] = {
        "both_doubled": sum(a and b for a, b in zip(g, h, strict=True)),
        "gdc_only": sum(a and not b for a, b in zip(g, h, strict=True)),
        "hg19_only": sum(b and not a for a, b in zip(g, h, strict=True)),
        "neither": sum(not a and not b for a, b in zip(g, h, strict=True)),
    }
    out["wgd"] = wgd
    gp, hp = _paired(inc, lambda s: s.ploidy)
    diff = np.array(gp, dtype=float) - np.array(hp, dtype=float)
    out["ploidy"] = {
        "n": len(diff),
        "median_difference": float(np.median(diff)) if len(diff) else None,
        "median_abs_difference": float(np.median(np.abs(diff))) if len(diff) else None,
        "p90_abs_difference": float(np.percentile(np.abs(diff), 90)) if len(diff) else None,
        "share_within_0.5": float((np.abs(diff) <= 0.5).mean()) if len(diff) else None,
        "difference_definition": "GDC-derived ploidy minus hg19 ASCAT ploidy",
    }
    gh = [x > high_ploidy for x in gp]
    hh = [x > high_ploidy for x in hp]
    out["high_ploidy"] = _agreement(gh, hh) | {
        "counts": {
            "both_high": sum(a and b for a, b in zip(gh, hh, strict=True)),
            "gdc_only": sum(a and not b for a, b in zip(gh, hh, strict=True)),
            "hg19_only": sum(b and not a for a, b in zip(gh, hh, strict=True)),
        }
    }
    gq, hq = _paired(inc, lambda s: s.qc_fails)
    out["qc_fails"] = _agreement(gq, hq)
    gs, hs = _paired(inc, lambda s: s.status)
    st = _agreement(gs, hs)
    st["counts"] = dict(sorted(Counter(f"{b}|{a}" for a, b in zip(gs, hs, strict=True)).items()))
    st["counts_key"] = "hg19_status|gdc_status"
    out["placement_status"] = st
    n_both = sum(bool(r.gdc and r.hg19 and r.gdc.wgd and r.hg19.wgd) for r in inc)
    out["events"] = {k: _event_summary(event_table, k, n_both) for k in COMPARED_KINDS}
    marks = {
        "wgd_agreement_min": _registry_mark(
            "source_concordance_wgd_agreement", DRAFT_WGD_AGREEMENT
        ),
        "wgd_kappa_min": _registry_mark("source_concordance_wgd_kappa", DRAFT_WGD_KAPPA),
        "event_agreement_min": _registry_mark(
            "source_concordance_event_agreement", DRAFT_EVENT_AGREEMENT
        ),
        "event_kappa_min": _registry_mark("source_concordance_event_kappa", DRAFT_EVENT_KAPPA),
        "min_tumours": int(_registry_mark("source_concordance_min_tumours", DRAFT_MIN_TUMOURS)),
    }
    gain = out["events"]["gain"]
    out["pass_marks"] = {
        "draft": True,
        "note": (
            "DRAFT marks, TODO(Task 12): the registry (evolution_checks.json) sets the real ones; "
            "a registry check with the id named in the source overrides each draft. Verdicts "
            "are informational until then."
        ),
        **marks,
        "verdicts": {
            "enough_tumours": len(inc) >= marks["min_tumours"],
            "wgd_agreement": _meets(wgd["agreement"], marks["wgd_agreement_min"]),
            "wgd_kappa": _meets(wgd["kappa"], marks["wgd_kappa_min"]),
            "gain_agreement": _meets(gain["agreement"], marks["event_agreement_min"]),
            "gain_kappa": _meets(gain["kappa"], marks["event_kappa_min"]),
        },
    }
    return out


def run_check(
    samples: Sequence[Sample],
    raw: Path,
    labels: pd.DataFrame,
    analyse: Analyse = analyse_file,
    paths: EvolutionPaths | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    loaded = paths if paths is not None else load_evolution_paths()
    limit = load_evolution_registry().high_ploidy
    results = [assess_sample(s, raw, labels, analyse, loaded) for s in samples]
    tumours = pd.DataFrame([r.row(limit) for r in results], columns=TUMOUR_COLUMNS)
    events = pd.DataFrame(_event_rows([r for r in results if r.included]), columns=EVENT_COLUMNS)
    return tumours, events, summarise(results, limit, events)


def write_outputs(
    tumours: pd.DataFrame, events: pd.DataFrame, summary: dict[str, Any], out_dir: Path
) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    tumours.to_csv(out_dir / "source_concordance_tumours.tsv", sep="\t", index=False)
    events.to_csv(out_dir / "source_concordance_events.tsv", sep="\t", index=False)
    text = json.dumps(summary, indent=2, allow_nan=False) + "\n"
    (out_dir / "source_concordance_summary.json").write_text(text)


def _as_pair(s: Sample) -> PairPick:
    f = PickedFile(s.sample, "Primary Tumor", s.file_id, s.md5)
    return PairPick(s.patient, s.cancer_type, "recurrence", f, f)  # one file, downloaded once


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    base = data_dir() / "validation" / "source_concordance"
    ap.add_argument("--samples", type=Path, default=base / "samples.json")
    ap.add_argument("--raw", type=Path, default=base / "gdc")
    ap.add_argument("--out-dir", type=Path, default=base)
    ap.add_argument(
        "--labels",
        type=Path,
        default=data_dir() / "validation" / "evolution_labels.tsv",
        help="the paths build's per-tumour readings (the hg19 side)",
    )
    ap.add_argument(
        "--reference-summary",
        type=Path,
        default=data_dir() / "reference" / "raw" / "ascat_tcga_hg19" / "summary.tsv",
        help="the TCGA ASCAT summary the paths were built from (QC and barcodes)",
    )
    ap.add_argument("--n-total", type=int, default=N_TOTAL)
    ap.add_argument("--per-type-cap", type=int, default=PER_TYPE_CAP)
    ap.add_argument("--seed", type=int, default=SEED)
    ap.add_argument(
        "--count-only",
        action="store_true",
        help="list open GDC primaries, select the sample, write --samples, print the counts",
    )
    ap.add_argument("--fetch", action="store_true", help="also download the segment files")
    args = ap.parse_args(argv)
    if args.count_only or args.fetch:
        cohort = pd.read_csv(args.reference_summary, sep="\t")
        with httpx.Client() as client:
            listing = fetch_listing(client, open_only=True)
        picked = select_samples(listing, cohort, args.n_total, args.per_type_cap, args.seed)
        every = select_samples(listing, cohort, 10**9, 10**9, args.seed)
        args.samples.parent.mkdir(parents=True, exist_ok=True)
        args.samples.write_text(
            samples_json(picked, args.n_total, args.per_type_cap, args.seed), encoding="utf-8"
        )
        print(
            f"{len(every)} QC-pass cohort primaries have an open GDC ASCAT2 file; "
            f"{len(picked)} selected ({sum(s.relapse_primary for s in picked)} relapse-pair "
            f"primaries); written to {args.samples}"
        )
        if args.count_only:
            return 0
        fetch_pairs([_as_pair(s) for s in picked], args.raw)
    labels = pd.read_csv(args.labels, sep="\t")
    tumours, events, summary = run_check(load_samples(args.samples), args.raw, labels)
    write_outputs(tumours, events, summary, args.out_dir)
    print(json.dumps(summary, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
