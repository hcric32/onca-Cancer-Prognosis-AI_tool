"""Source concordance: does Onca read the same TCGA tumour the same way from GDC and from hg19?

Check 3 (relapse_next_events.py) runs Onca on GDC open ASCAT2 allele-specific segments (GRCh38,
no purity or ploidy supplied: Onca derives them). The cancer-type paths were built from the TCGA
ASCAT hg19 cohort with purity and ploidy supplied (build_evolution_paths.py). This check reads
the SAME tumours both ways and measures how far the two readings agree, so a mismatch between
sources cannot silently distort check 3. The ``gates`` block of the summary holds the statistics
the registry judges (doubling agreement and kappa; event agreement and kappa over all autosomal
arms with four categories; one-sided event shares) with their n; the pass marks live in the
registry and are applied by evolution_verdicts.py, not here. Everything else is reported.

Sample: TCGA primary tumours with an open GDC ASCAT2 segment file that are QC-pass in the hg19
cohort. Seeded stratified sample; the primaries of the relapse pairs check 3 uses are taken
first. The sample list is committed (tests/compare/source_concordance_samples.json) before any
comparison and is the default --samples; --fetch and the default run only READ it. Regenerating
it needs --force. --annotate adds metadata (listing date, aliquot barcodes) to the committed list
without changing which tumours are in it. --extend raises the committed list to the registry's
``source_concordance_sample_size`` by the same seeded rule (the fresh selection at the larger
size is a superset: round-robin is a prefix sequence); no tumour already in the list is removed
or changed, and it refuses if one no longer matches the listing.

Both readings are made live with the current code: the GDC side by relapse_next_events.
analyse_file, the hg19 side by the paths build's own row function on the cohort's raw ASCAT
segments with purity and ploidy supplied. (The saved evolution_labels.tsv is not used, so code
drift cannot pass for a source difference.)

Compared: WGD call; ploidy (total difference, split into an estimator effect on the hg19
segments and a source effect between the two segment sets); high-ploidy and QC-fails exclusion;
placement status; whole-arm gains and copy-neutral LOH (losses are not validated) in tumours
doubled on both sides. The gated event statistic is over every (tumour, autosomal arm, kind)
cell of those tumours with four categories (absent / before / after / ambiguous): a clear label
against an ambiguous one is a disagreement, and so is a label against absent. Also reported:
agreement on events both sides labelled clearly, presence agreement (Jaccard), and the
one-sided shares (events present on one side only, as a share of events present on either).
Tumour-level bootstrap 95% intervals (seeded) accompany every agreement and kappa; kappa is null
when undefined.

Run as `python -m scripts.validation.source_concordance` (--count-only, then --fetch, then the
default run). Outputs (default ONCA_DATA_DIR/validation/source_concordance/):
source_concordance_tumours.tsv, source_concordance_events.tsv, source_concordance_summary.json.
"""

from __future__ import annotations

import argparse
import datetime
import hashlib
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

from onca.annotation import arms
from onca.config import data_dir
from onca.errors import InputError
from onca.evolution.paths import EvolutionPaths, load_evolution_paths
from onca.evolution.registry import load_evolution_registry
from onca.genome import GenomeBuild
from onca.ingest.formats import load_profile
from onca.reference.gdc_pairs import (
    PairPick,
    PickedFile,
    fetch_listing,
    fetch_pairs,
    select_recurrence_pairs,
)
from onca.tools.genome_state import autosomal_segments, segment_weighted_ploidy
from scripts.validation._common import kappa, raw_dir
from scripts.validation.build_evolution_paths import _kind as event_kind
from scripts.validation.build_evolution_paths import _row as build_row
from scripts.validation.build_evolution_paths import _tools as build_tools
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
COMMITTED_SAMPLES = (
    Path(__file__).resolve().parents[2] / "tests/compare/source_concordance_samples.json"
)
# Sample size: the registry's source_concordance_sample_size (500, owner decision 2026-11-21).
# The cap applies to the round-robin fill only; the relapse-pair primaries are taken first and are
# exempt from it (a type could exceed the cap through them).
N_TOTAL = load_evolution_registry().source_concordance_sample_size
PER_TYPE_CAP = 30
COMPARED_KINDS = ("gain", "loh")
N_BOOT = 1000
ABSENT = "absent"

TUMOUR_COLUMNS = [
    "case",
    "cancer_type",
    "relapse_primary",
    "included",
    "excluded_reason",
    "gdc_aliquot",
    "cohort_barcode",
    "aliquot_match",
    "gdc_status",
    "hg19_status",
    "gdc_wgd",
    "hg19_wgd",
    "gdc_ploidy",
    "hg19_ploidy",
    "gdc_seg_ploidy",
    "hg19_seg_ploidy",
    "gdc_high_ploidy",
    "hg19_high_ploidy",
    "gdc_qc_fails",
    "hg19_qc_fails",
    "hg19_build_excluded",
]
EVENT_COLUMNS = [
    "case",
    "cancer_type",
    "event_id",
    "kind",
    "gdc_label",
    "hg19_label",
    "hg19_build_excluded",
]


@dataclass(frozen=True)
class Sample:
    case: str  # the hg19 cohort's name for the tumour
    patient: str  # GDC case submitter id (also the download folder)
    cancer_type: str
    sample: str  # GDC sample submitter id, e.g. TCGA-AB-1234-01A
    file_id: str
    md5: str
    relapse_primary: bool
    aliquot: str = ""  # GDC tumour aliquot barcode ("" until annotated)
    cohort_barcode: str = ""  # the hg19 cohort's barcodeTumour


# ------------------------------------------------------------------------ sample selection


def _sample_key(barcode: str) -> str:
    return barcode[:16]  # TCGA-XX-XXXX-01A: patient, sample type and vial


def _aliquot(h: Any, sample: str) -> str:
    for e in h.get("associated_entities") or []:
        sid = str(e.get("entity_submitter_id", ""))
        if sid.startswith(sample) and sid[13:15] == "01":
            return sid
    return ""


def _found(hits: Sequence[Any], cohort: pd.DataFrame) -> dict[str, Sample]:
    ok = cohort[cohort["QC"].astype(str).str.strip() == "Pass"]
    by_sample = {
        _sample_key(str(r.barcodeTumour)): (str(r.name), str(r.cancer_type), str(r.barcodeTumour))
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
                if cur is None or h["file_id"] < cur.file_id:  # several files: lowest id
                    found[s["submitter_id"]] = Sample(
                        match[0],
                        case["submitter_id"],
                        match[1],
                        s["submitter_id"],
                        h["file_id"],
                        h["md5sum"],
                        False,
                        _aliquot(h, s["submitter_id"]),
                        match[2],
                    )
    return found


def select_samples(
    hits: Sequence[Any],
    cohort: pd.DataFrame,
    n_total: int = N_TOTAL,
    per_type_cap: int = PER_TYPE_CAP,
    seed: int = SEED,
) -> list[Sample]:
    """Primary tumours with an open GDC file that are QC-pass in the hg19 cohort.

    Relapse-pair primaries (as check 3 selects them) come first and are exempt from the cap; then
    each cancer type (name order) contributes one tumour per round, drawn in a seeded random
    order, until ``n_total`` or every type has reached ``per_type_cap``. Independent of the
    order of the inputs."""
    found = _found(hits, cohort)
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


def annotate_samples(
    existing: Sequence[Sample], hits: Sequence[Any], cohort: pd.DataFrame
) -> list[Sample]:
    """The same tumours with aliquot and cohort barcodes filled in from a fresh listing. Refuses
    if any tumour's file id or checksum no longer matches the listing (the list must not change)."""
    found = _found(hits, cohort)
    out: list[Sample] = []
    for s in existing:
        fresh = found.get(s.sample)
        if fresh is None or (fresh.file_id, fresh.md5, fresh.case) != (s.file_id, s.md5, s.case):
            raise ValueError(f"{s.sample}: no longer matches the GDC listing; list not changed")
        out.append(
            Sample(
                **{**asdict(s), "aliquot": fresh.aliquot, "cohort_barcode": fresh.cohort_barcode}
            )
        )
    return out


def extend_samples(
    existing: Sequence[Sample],
    hits: Sequence[Any],
    cohort: pd.DataFrame,
    n_total: int,
    per_type_cap: int = PER_TYPE_CAP,
    seed: int = SEED,
) -> list[Sample]:
    """The list raised to ``n_total`` tumours by the same seeded rule, with every existing tumour
    kept exactly as it is. Round-robin over seeded per-type orders is a prefix sequence, so a
    fresh selection at the larger size contains the old one; refuses (nothing changes) if an
    existing tumour no longer matches the listing or is absent from that selection."""
    found = _found(hits, cohort)
    for s in existing:
        fresh_s = found.get(s.sample)
        if fresh_s is None or (fresh_s.file_id, fresh_s.md5, fresh_s.case) != (
            s.file_id,
            s.md5,
            s.case,
        ):
            raise ValueError(f"{s.sample}: no longer matches the GDC listing; list not changed")
    fresh = select_samples(hits, cohort, n_total, per_type_cap, seed)
    have = {s.sample for s in existing}
    lost = sorted(have - {s.sample for s in fresh})
    if lost:
        raise ValueError(f"{lost[0]}: not in the fresh selection of {n_total}; list not changed")
    added = [s for s in fresh if s.sample not in have]
    return sorted([*existing, *added], key=lambda s: (s.cancer_type, s.case))


def samples_json(
    samples: Sequence[Sample],
    n_total: int,
    per_type_cap: int,
    seed: int,
    listing_date: str | None = None,
    extra_meta: dict[str, Any] | None = None,
) -> str:
    doc = {
        "seed": seed,
        "n_total": n_total,
        "per_type_cap": per_type_cap,
        "listing_date": listing_date,
        **(extra_meta or {}),
        "samples": [asdict(s) for s in samples],
    }
    return json.dumps(doc, indent=2) + "\n"


def load_samples(path: Path) -> list[Sample]:
    doc = json.loads(path.read_text(encoding="utf-8"))
    return [Sample(**d) for d in doc["samples"]]


def load_meta(path: Path) -> dict[str, Any]:
    doc = json.loads(path.read_text(encoding="utf-8"))
    return {k: v for k, v in doc.items() if k != "samples"}


def file_sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


# ------------------------------------------------------------------------------ the two sides


@dataclass
class Side:
    """One source's reading of a tumour."""

    status: str
    wgd: bool | None
    ploidy: float | None  # the ploidy Onca used (hg19: ASCAT's, supplied; GDC: estimated)
    seg_ploidy: float | None  # Onca's segment-weighted estimate from this side's segments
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
    # no ploidy is supplied for GDC files, so the ploidy used IS the segment-weighted estimate
    return Side(r.status, wgd, a.ploidy, a.ploidy, r.qc_unreliable, events)


def _num(v: Any) -> float | None:
    return None if v is None or pd.isna(v) else float(v)


def hg19_side(row: pd.Series, paths: EvolutionPaths) -> Side:
    raw = row["wgd"]
    wgd = None if pd.isna(raw) else bool(raw)
    if wgd is None:
        status = "not_run"
    elif not wgd:
        status = "no_doubling"
    else:
        status = "placed" if str(row["cancer_type"]) in paths.paths else "labels_only"
    events: dict[str, tuple[str, str]] = {
        str(c)[3:]: (event_kind(str(c)[3:]), str(v))
        for c, v in row.items()
        if str(c).startswith("ev:") and not pd.isna(v)
    }
    return Side(
        status,
        wgd,
        _num(row["ploidy"]),
        _num(row.get("segment_weighted_ploidy")),
        str(row["qc_verdict"]) == "fails",
        events,
    )


Hg19Reader = Callable[[Sample], "pd.Series[Any] | str"]


def live_hg19_reader(raw: Path, cohort: pd.DataFrame) -> Hg19Reader:
    """Reads a sampled tumour's hg19 ASCAT segments with the CURRENT code, exactly as the paths
    build does (GRCh37, the cohort's purity and ploidy supplied, the build's tools and row
    function). Returns an exclusion reason string instead of a row when that is not possible."""
    tools = build_tools()
    names = cohort["name"].astype(str)

    def read(s: Sample) -> pd.Series[Any] | str:
        rows = cohort[names == s.case]
        if rows.empty:
            return "hg19_row_missing"
        if len(rows) > 1:
            return "hg19_row_duplicate"
        rec = rows.iloc[0]
        seg_file = raw / "segments" / f"{s.case}.segments.txt"
        if not seg_file.exists():
            return "hg19_segments_missing"
        try:
            profile = load_profile(
                seg_file,
                GenomeBuild.GRCH37,
                purity=float(rec["purity"]),
                ploidy=float(rec["ploidy"]),
            )
            row = build_row(s.case, str(rec["cancer_type"]), profile, tools)
            row["segment_weighted_ploidy"] = segment_weighted_ploidy(autosomal_segments(profile))
        except (InputError, ValueError, OSError) as exc:
            log.warning("%s: hg19 unreadable (%s: %s)", s.case, type(exc).__name__, exc)
            return "hg19_unreadable"
        return pd.Series(row)

    return read


@dataclass
class TumourResult:
    sample: Sample
    excluded_reason: str = ""
    gdc: Side | None = None
    hg19: Side | None = None
    hg19_row: pd.Series[Any] | None = None  # the live hg19 row, for the drift report

    @property
    def included(self) -> bool:
        return not self.excluded_reason

    @property
    def aliquot_match(self) -> bool | None:
        s = self.sample
        return s.aliquot[:28] == s.cohort_barcode[:28] if s.aliquot and s.cohort_barcode else None

    def hg19_build_excluded(self, high_ploidy: float) -> bool | None:
        """Would the paths build have left this tumour out (high ploidy or QC fails)?"""
        h = self.hg19
        if h is None:
            return None
        return bool(h.qc_fails or (h.ploidy is not None and h.ploidy > high_ploidy))

    def row(self, high_ploidy: float) -> dict[str, Any]:
        g, h = self.gdc, self.hg19
        return {
            "case": self.sample.case,
            "cancer_type": self.sample.cancer_type,
            "relapse_primary": self.sample.relapse_primary,
            "included": self.included,
            "excluded_reason": self.excluded_reason,
            "gdc_aliquot": self.sample.aliquot or None,
            "cohort_barcode": self.sample.cohort_barcode or None,
            "aliquot_match": self.aliquot_match,
            "gdc_status": g.status if g else None,
            "hg19_status": h.status if h else None,
            "gdc_wgd": g.wgd if g else None,
            "hg19_wgd": h.wgd if h else None,
            "gdc_ploidy": g.ploidy if g else None,
            "hg19_ploidy": h.ploidy if h else None,
            "gdc_seg_ploidy": g.seg_ploidy if g else None,
            "hg19_seg_ploidy": h.seg_ploidy if h else None,
            "gdc_high_ploidy": _high(g, high_ploidy),
            "hg19_high_ploidy": _high(h, high_ploidy),
            "gdc_qc_fails": g.qc_fails if g else None,
            "hg19_qc_fails": h.qc_fails if h else None,
            "hg19_build_excluded": self.hg19_build_excluded(high_ploidy),
        }


def _high(side: Side | None, limit: float) -> bool | None:
    return None if side is None or side.ploidy is None else side.ploidy > limit


def assess_sample(
    s: Sample, raw: Path, hg19: Hg19Reader, analyse: Analyse, paths: EvolutionPaths
) -> TumourResult:
    res = TumourResult(s)
    row = hg19(s)
    if isinstance(row, str):
        res.excluded_reason = row
        return res
    read = _read(raw / s.patient / f"{s.sample}.seg.txt", s.cancer_type, analyse)
    if isinstance(read, str):
        res.excluded_reason = read
        return res
    res.gdc = gdc_side(read)
    res.hg19 = hg19_side(row, paths)
    res.hg19_row = row
    return res


# -------------------------------------------------------------------------------- statistics

Units = Sequence[Sequence[tuple[Any, Any]]]  # per tumour, its (gdc, hg19) pairs


def _kappa(a: Sequence[object], b: Sequence[object]) -> float | None:
    if len(a) == 0:
        return None
    k = kappa(a, b)
    return None if np.isnan(k) else float(k)


def _stat(pairs: Sequence[tuple[Any, Any]]) -> tuple[float | None, float | None]:
    a = [p[0] for p in pairs]
    b = [p[1] for p in pairs]
    n = len(pairs)
    return (sum(x == y for x, y in pairs) / n if n else None), _kappa(a, b)


def _ci(values: list[float]) -> list[float] | None:
    if len(values) < 20:  # too few defined replicates to give an interval
        return None
    lo, hi = np.percentile(values, [2.5, 97.5])
    return [float(lo), float(hi)]


def _agreement(units: Units, seed: int = SEED, n_boot: int = N_BOOT) -> dict[str, Any]:
    """n, agreement, kappa and tumour-level bootstrap 95% intervals of paired labels."""
    pairs = [p for u in units for p in u]
    agreement, k = _stat(pairs)
    out: dict[str, Any] = {
        "n": len(pairs),
        "agree": sum(x == y for x, y in pairs),
        "agreement": agreement,
        "kappa": k,
        "agreement_ci95": None,
        "kappa_ci95": None,
        "n_tumours_with_pairs": len(units),
    }
    if len(units) >= 2 and pairs:
        rng = np.random.default_rng(seed)
        ag: list[float] = []
        kp: list[float] = []
        for _ in range(n_boot):
            idx = rng.integers(0, len(units), len(units))
            a, kk = _stat([p for i in idx for p in units[i]])
            if a is not None:
                ag.append(a)
            if kk is not None:
                kp.append(kk)
        out["agreement_ci95"] = _ci(ag)
        out["kappa_ci95"] = _ci(kp)
    return out


def _tumour_units(
    rs: Sequence[TumourResult], get: Callable[[Side], Any]
) -> tuple[list[Any], list[Any], int, int]:
    """(gdc, hg19) values for tumours where both sides have one, and how many tumours lack one
    on the GDC side and on the hg19 side."""
    pairs = []
    n_gdc = n_hg = 0
    for r in rs:
        if not (r.gdc and r.hg19):
            continue
        a, b = get(r.gdc), get(r.hg19)
        n_gdc += a is None
        n_hg += b is None
        if a is not None and b is not None:
            pairs.append((a, b))
    return [p[0] for p in pairs], [p[1] for p in pairs], n_gdc, n_hg


def _tumour_stat(rs: Sequence[TumourResult], get: Callable[[Side], Any]) -> dict[str, Any]:
    g, h, n_gdc, n_hg = _tumour_units(rs, get)
    out = _agreement([[p] for p in zip(g, h, strict=True)])
    out["n_undefined_gdc"] = n_gdc
    out["n_undefined_hg19"] = n_hg
    return out


def _doubled_both(r: TumourResult) -> bool:
    return bool(r.gdc and r.hg19 and r.gdc.wgd and r.hg19.wgd)


def _event_rows(rs: Sequence[TumourResult], high_ploidy: float) -> list[dict[str, Any]]:
    out: list[dict[str, Any]] = []
    for r in rs:
        if not (r.gdc and r.hg19 and _doubled_both(r)):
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
                    "hg19_build_excluded": r.hg19_build_excluded(high_ploidy),
                }
            )
    return out


def _by_case(df: pd.DataFrame, a: str, b: str) -> list[list[tuple[Any, Any]]]:
    return [
        list(zip(g[a], g[b], strict=True)) for _, g in df.groupby("case", sort=True) if len(g) > 0
    ]


def _union_units(k: pd.DataFrame, kind: str, cases: Sequence[str]) -> list[list[tuple[Any, Any]]]:
    """Per doubled-both tumour (name order), the (gdc, hg19) label of every autosomal arm for
    the one kind in ``k``, "absent" where a side reports no event. Rows only exist where at
    least one source reports the event, so the arm universe supplies the (absent, absent)
    cells."""
    seen = {
        (c, e): (g, h)
        for c, e, g, h in zip(
            k["case"], k["event_id"], k["gdc_label"], k["hg19_label"], strict=True
        )
    }
    universe = sorted({f"{a.name}_{kind}" for a in arms(GenomeBuild.GRCH37)} | set(k["event_id"]))
    units: list[list[tuple[Any, Any]]] = []
    for case in sorted(cases):
        pairs = []
        for eid in universe:
            g, h = seen.get((case, eid), (None, None))
            pairs.append((ABSENT if pd.isna(g) else g, ABSENT if pd.isna(h) else h))
        units.append(pairs)
    return units


def _event_summary(rows: pd.DataFrame, kind: str, cases: Sequence[str]) -> dict[str, Any]:
    k = rows[rows["kind"] == kind]
    gp = k["gdc_label"].notna()
    hp = k["hg19_label"].notna()
    both = k[gp & hp]
    lab = both[(both["gdc_label"] != "ambiguous") & (both["hg19_label"] != "ambiguous")]
    union_units = _union_units(k, kind, cases)
    out: dict[str, Any] = {
        "n_tumours": len(cases),
        "n_both_present": len(both),
        "gdc_only": int((gp & ~hp).sum()),
        "hg19_only": int((~gp & hp).sum()),
        "n_gdc_present": int(gp.sum()),
        "n_hg19_present": int(hp.sum()),
        "n_both_labelled": len(lab),
        "share_ambiguous_gdc": (
            float((both["gdc_label"] == "ambiguous").mean()) if len(both) else None
        ),
        "share_ambiguous_hg19": (
            float((both["hg19_label"] == "ambiguous").mean()) if len(both) else None
        ),
        "gdc_only_rate": float((gp & ~hp).sum() / gp.sum()) if gp.sum() else None,
        "hg19_only_rate": float((~gp & hp).sum() / hp.sum()) if hp.sum() else None,
        "presence_jaccard": len(both) / len(k) if len(k) else None,
        "confusion": {
            f"hg19:{key[0]}|gdc:{key[1]}": int(n)  # type: ignore[index]
            for key, n in lab.groupby(["hg19_label", "gdc_label"]).size().items()
        },
        "labelled": _agreement(_by_case(lab, "gdc_label", "hg19_label")),
        "union_with_absent": _agreement(union_units),
        "union_note": (
            "union_with_absent is over every doubled-both tumour x every autosomal arm, so "
            "(absent, absent) pairs dominate it: read it beside presence_jaccard and the "
            "labelled agreement, not alone"
        ),
    }
    out.update({x: out["labelled"][x] for x in ("agree", "agreement", "kappa")})
    return out


def _event_block(
    rows: pd.DataFrame,
    results: Sequence[TumourResult],
    kind: str,
    key: Callable[[TumourResult], bool],
) -> dict[str, Any]:
    cases = [r.sample.case for r in results if _doubled_both(r) and key(r)]
    return _event_summary(rows, kind, cases)


def _gates(
    event_table: pd.DataFrame, inc: Sequence[TumourResult], wgd: dict[str, Any]
) -> dict[str, Any]:
    """The statistics the registry judges (check 3a). Doubling: tumours with a call on both
    sides. Events: every (tumour, autosomal arm, kind) cell of the tumours doubled on both sides,
    for gains and copy-neutral LOH together, four categories (absent / before / after /
    ambiguous); a clear label against ambiguous or against absent is a disagreement. One-sided
    shares: cells with an event on one side only, over cells with an event on either side."""
    cases = sorted(r.sample.case for r in inc if _doubled_both(r))
    per_kind = {
        k: _union_units(event_table[event_table["kind"] == k], k, cases) for k in COMPARED_KINDS
    }
    units = [[p for k in COMPARED_KINDS for p in per_kind[k][i]] for i in range(len(cases))]
    cells = [p for u in units for p in u]
    gdc_only = sum(a != ABSENT and b == ABSENT for a, b in cells)
    hg19_only = sum(a == ABSENT and b != ABSENT for a, b in cells)
    either = sum(a != ABSENT or b != ABSENT for a, b in cells)
    shares = {
        "gdc_only": gdc_only / either if either else None,
        "hg19_only": hg19_only / either if either else None,
    }
    defined = [x for x in shares.values() if x is not None]
    agree = _agreement(units)
    return {
        "wgd": {x: wgd[x] for x in ("n", "agree", "agreement", "kappa", "agreement_ci95")}
        | {"n_compared": len(inc), "kappa_ci95": wgd["kappa_ci95"]},
        "events": {
            "n_doubled_both": len(cases),
            "n_cells": agree["n"],
            "categories": [ABSENT, "before", "after", "ambiguous"],
            "kinds": list(COMPARED_KINDS),
            "agree": agree["agree"],
            "agreement": agree["agreement"],
            "kappa": agree["kappa"],
            "agreement_ci95": agree["agreement_ci95"],
            "kappa_ci95": agree["kappa_ci95"],
            "n_ambiguous_vs_clear": sum(
                (a == "ambiguous") != (b == "ambiguous") and a != ABSENT and b != ABSENT
                for a, b in cells
            ),
            "one_sided": {
                "n_present_either": either,
                "n_gdc_only": gdc_only,
                "n_hg19_only": hg19_only,
                "share_gdc_only": shares["gdc_only"],
                "share_hg19_only": shares["hg19_only"],
                "max_share": max(defined) if defined else None,
            },
        },
        "note": (
            "judged pooled over cancer types and over gains and copy-neutral LOH; marks come from "
            "the registry (evolution_verdicts.py), not from this script"
        ),
    }


def _diff_stats(values: list[float], label: str) -> dict[str, Any]:
    d = np.array(values, dtype=float)
    return {
        "n": len(d),
        "median_difference": float(np.median(d)) if len(d) else None,
        "median_abs_difference": float(np.median(np.abs(d))) if len(d) else None,
        "p90_abs_difference": float(np.percentile(np.abs(d), 90)) if len(d) else None,
        "share_within_0.5": float((np.abs(d) <= 0.5).mean()) if len(d) else None,
        "definition": label,
    }


def _both(
    rs: Sequence[TumourResult], f: Callable[[Side], float | None]
) -> list[tuple[float, float]]:
    out = []
    for r in rs:
        if r.gdc and r.hg19 and f(r.gdc) is not None and f(r.hg19) is not None:
            out.append((float(f(r.gdc) or 0.0), float(f(r.hg19) or 0.0)))
    return out


def _per_type(inc: Sequence[TumourResult], events: pd.DataFrame) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for ctype in sorted({r.sample.cancer_type for r in inc}):
        rs = [r for r in inc if r.sample.cancer_type == ctype]
        g, h, _, _ = _tumour_units(rs, lambda s: s.wgd)
        ev = events[events["cancer_type"] == ctype]
        gain = ev[
            (ev["kind"] == "gain")
            & ev["gdc_label"].notna()
            & ev["hg19_label"].notna()
            & (ev["gdc_label"] != "ambiguous")
            & (ev["hg19_label"] != "ambiguous")
        ]
        out[ctype] = {
            "n_compared": len(rs),
            "n_doubled_both": sum(_doubled_both(r) for r in rs),
            "n_wgd_agree": sum(a == b for a, b in zip(g, h, strict=True)),
            "n_gain_events_both_labelled": len(gain),
            "n_gain_events_agree": int((gain["gdc_label"] == gain["hg19_label"]).sum()),
        }
    return out


def _same(a: Any, b: Any) -> bool:
    if pd.isna(a) and pd.isna(b):
        return True
    if isinstance(a, int | float) and isinstance(b, int | float) and not isinstance(a, bool):
        return bool(abs(float(a) - float(b)) < 1e-3)
    return bool(a == b)


def drift_report(results: Sequence[TumourResult], saved: pd.DataFrame | None) -> dict[str, Any]:
    """How many sampled tumours' live hg19 rows differ from the saved evolution_labels.tsv row
    (a code-drift detector; reported only, the live row is what the comparison uses)."""
    if saved is None:
        return {"available": False}
    by_case = saved.drop_duplicates("case").set_index("case")
    differ: dict[str, list[str]] = {}
    n = missing = 0
    for r in results:
        if not r.included or r.hg19_row is None:
            continue
        if r.sample.case not in by_case.index:
            missing += 1
            continue
        n += 1
        old = by_case.loc[r.sample.case]
        live = r.hg19_row
        ev_keys = sorted({str(k) for k in [*live.index, *old.index] if str(k).startswith("ev:")})
        keys = ["wgd", "qc_verdict", "ploidy", *ev_keys]
        bad = [k for k in keys if not _same(live.get(k), old.get(k))]
        if bad:
            differ[r.sample.case] = bad
    return {
        "available": True,
        "n_compared": n,
        "n_missing_from_saved": missing,
        "n_differ": len(differ),
        "differing_cases": {c: differ[c][:10] for c in sorted(differ)[:50]},
    }


def _aliquot_block(inc: Sequence[TumourResult], event_table: pd.DataFrame) -> dict[str, Any]:
    bad = sorted(r.sample.case for r in inc if r.aliquot_match is False)
    keep = [r for r in inc if r.aliquot_match is not False]
    wgd = _tumour_stat(keep, lambda s: s.wgd)
    kept_events = event_table[~event_table["case"].isin(bad)]
    gain = _event_summary(kept_events, "gain", [r.sample.case for r in keep if _doubled_both(r)])[
        "labelled"
    ]
    pick = ("n", "agreement", "agreement_ci95", "kappa", "kappa_ci95")
    return {
        "mismatch_cases": bad,
        "headline_excluding_mismatches": {
            "n_tumours": len(keep),
            "wgd": {k: wgd[k] for k in pick},
            "gain_labelled": {k: gain[k] for k in pick},
        },
    }


def summarise(
    results: Sequence[TumourResult],
    high_ploidy: float,
    event_table: pd.DataFrame,
    saved_labels: pd.DataFrame | None = None,
) -> dict[str, Any]:
    inc = [r for r in results if r.included]
    out: dict[str, Any] = {
        "n_selected": len(results),
        "n_compared": len(inc),
        "excluded": dict(
            sorted(Counter(r.excluded_reason for r in results if r.excluded_reason).items())
        ),
        "by_cancer_type": dict(sorted(Counter(r.sample.cancer_type for r in inc).items())),
        "per_type_table": _per_type(inc, event_table),
        "per_type_note": (
            "Per-type n is small (a few to a few dozen tumours, fewer still doubled on both "
            "sides): per-type rows are descriptive, not estimates."
        ),
        "n_relapse_primaries": sum(r.sample.relapse_primary for r in inc),
        "aliquot_check": {
            "n_match": sum(r.aliquot_match is True for r in inc),
            "n_mismatch": sum(r.aliquot_match is False for r in inc),
            "n_unknown": sum(r.aliquot_match is None for r in inc),
            "rule": "GDC tumour aliquot barcode[:28] equals the hg19 cohort barcodeTumour[:28]",
            **_aliquot_block(inc, event_table),
        },
        "high_ploidy_limit": high_ploidy,
        "bootstrap": {"unit": "tumour", "n": N_BOOT, "seed": SEED},
        "n_tumours_with_pairs_note": (
            "n_tumours_with_pairs = tumours contributing at least one compared pair (events: "
            "tumours with at least one event row; union_with_absent: every doubled-both tumour)"
        ),
        "hg19_drift": drift_report(results, saved_labels),
        "event_scope": (
            "whole-arm gains and copy-neutral LOH; tumours called doubled by both sources; "
            "'labelled' = events both sources report and neither calls ambiguous; "
            "'union_with_absent' = every event either source reports, 'absent' a category"
        ),
    }
    wgd = _tumour_stat(inc, lambda s: s.wgd)
    g, h, _, _ = _tumour_units(inc, lambda s: s.wgd)
    wgd["counts"] = {
        "both_doubled": sum(a and b for a, b in zip(g, h, strict=True)),
        "gdc_only": sum(a and not b for a, b in zip(g, h, strict=True)),
        "hg19_only": sum(b and not a for a, b in zip(g, h, strict=True)),
        "neither": sum(not a and not b for a, b in zip(g, h, strict=True)),
    }
    out["wgd"] = wgd
    total = _both(inc, lambda s: s.ploidy)
    est = [
        (r.hg19.seg_ploidy, r.hg19.ploidy)
        for r in inc
        if r.hg19 and r.hg19.seg_ploidy is not None and r.hg19.ploidy is not None
    ]
    src = _both(inc, lambda s: s.seg_ploidy)
    out["ploidy"] = {
        **_diff_stats([a - b for a, b in total], "GDC-derived ploidy minus hg19 ASCAT ploidy"),
        "estimator_effect": _diff_stats(
            [a - b for a, b in est],
            "Onca segment-weighted ploidy minus ASCAT ploidy, both on the hg19 segments",
        ),
        "source_effect": _diff_stats(
            [a - b for a, b in src],
            "Onca segment-weighted ploidy of the GDC segments minus that of the hg19 segments",
        ),
        "note": "total difference = source effect + estimator effect, per tumour",
    }
    gp, hp, _, _ = _tumour_units(inc, lambda s: s.ploidy)
    gh = [x > high_ploidy for x in gp]
    hh = [x > high_ploidy for x in hp]
    out["high_ploidy"] = _tumour_stat(
        inc, lambda s: None if s.ploidy is None else s.ploidy > high_ploidy
    )
    out["high_ploidy"]["counts"] = {
        "both_high": sum(a and b for a, b in zip(gh, hh, strict=True)),
        "gdc_only": sum(a and not b for a, b in zip(gh, hh, strict=True)),
        "hg19_only": sum(b and not a for a, b in zip(gh, hh, strict=True)),
    }
    out["qc_fails"] = _tumour_stat(inc, lambda s: s.qc_fails)
    gs, hs, _, _ = _tumour_units(inc, lambda s: s.status)
    st = _tumour_stat(inc, lambda s: s.status)
    st["counts"] = dict(sorted(Counter(f"{b}|{a}" for a, b in zip(gs, hs, strict=True)).items()))
    st["counts_key"] = "hg19_status|gdc_status"
    out["placement_status"] = st
    ev: dict[str, Any] = {}
    kept = event_table[event_table["hg19_build_excluded"] == False]  # noqa: E712
    for k in COMPARED_KINDS:
        block = _event_block(event_table, inc, k, lambda r: True)
        block["excluding_hg19_build_excluded"] = _event_block(
            kept, inc, k, lambda r: r.hg19_build_excluded(high_ploidy) is False
        )
        ev[k] = block
    out["events"] = ev
    out["gates"] = _gates(event_table, inc, wgd)
    return out


def run_check(
    samples: Sequence[Sample],
    raw: Path,
    hg19: Hg19Reader,
    analyse: Analyse = analyse_file,
    paths: EvolutionPaths | None = None,
    saved_labels: pd.DataFrame | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    loaded = paths if paths is not None else load_evolution_paths()
    limit = load_evolution_registry().high_ploidy
    results = [assess_sample(s, raw, hg19, analyse, loaded) for s in samples]
    tumours = pd.DataFrame([r.row(limit) for r in results], columns=TUMOUR_COLUMNS)
    events = pd.DataFrame(
        _event_rows([r for r in results if r.included], limit), columns=EVENT_COLUMNS
    )
    return tumours, events, summarise(results, limit, events, saved_labels)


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


EXTRA_FIELDS = "associated_entities.entity_submitter_id"


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    base = data_dir() / "validation" / "source_concordance"
    ap.add_argument("--samples", type=Path, default=COMMITTED_SAMPLES)
    ap.add_argument("--raw", type=Path, default=base / "gdc", help="GDC segment files")
    ap.add_argument("--hg19-raw", type=Path, default=raw_dir(), help="TCGA ASCAT hg19 release")
    ap.add_argument("--out-dir", type=Path, default=base)
    ap.add_argument(
        "--reference-summary",
        type=Path,
        default=None,
        help="the TCGA ASCAT summary (default: summary.tsv in --hg19-raw)",
    )
    ap.add_argument(
        "--labels",
        type=Path,
        default=data_dir() / "validation" / "evolution_labels.tsv",
        help="saved build labels, used only for the drift report when the file exists",
    )
    ap.add_argument("--n-total", type=int, default=N_TOTAL)
    ap.add_argument("--per-type-cap", type=int, default=PER_TYPE_CAP)
    ap.add_argument("--seed", type=int, default=SEED)
    ap.add_argument(
        "--count-only",
        action="store_true",
        help="list open GDC primaries and report the counts; writes --samples only if absent "
        "or with --force",
    )
    ap.add_argument("--fetch", action="store_true", help="also download the segment files")
    ap.add_argument(
        "--annotate",
        action="store_true",
        help="add listing date and aliquot barcodes to --samples without changing the tumours",
    )
    ap.add_argument(
        "--extend",
        action="store_true",
        help="raise --samples to --n-total by the same seeded rule (read-only GDC listing; "
        "no tumour in the list is removed or changed)",
    )
    ap.add_argument("--force", action="store_true", help="allow regenerating --samples")
    args = ap.parse_args(argv)
    summary_path = args.reference_summary or args.hg19_raw / "summary.tsv"
    cohort = pd.read_csv(summary_path, sep="\t")
    if args.extend:
        if not args.samples.exists():
            print(f"no sample list at {args.samples}; nothing to extend", file=sys.stderr)
            return 2
        with httpx.Client() as client:
            listing = fetch_listing(client, open_only=True, extra_fields=EXTRA_FIELDS)
        today = datetime.date.today().isoformat()
        meta = load_meta(args.samples)
        before = load_samples(args.samples)
        # the rule (seed, cap) is the list's own, so the extension is by "the same rule"
        grown = extend_samples(
            before, listing, cohort, args.n_total, meta["per_type_cap"], meta["seed"]
        )
        extensions = [
            *meta.get("extensions", []),
            {
                "n_before": len(before),
                "n_after": len(grown),
                "added": sorted({x.sample for x in grown} - {x.sample for x in before}),
                "listing_date": today,
                "rule": "select_samples: relapse primaries first, then seeded per-type round-robin",
            },
        ]
        extra = {
            "original_listing_date": meta.get("original_listing_date", meta.get("listing_date")),
            "extensions": extensions,
        }
        args.samples.write_text(
            samples_json(grown, args.n_total, meta["per_type_cap"], meta["seed"], today, extra),
            encoding="utf-8",
        )
        print(f"extended {len(before)} -> {len(grown)} samples (GDC listing {today})")
        return 0
    if args.count_only or args.annotate or (args.fetch and args.force):
        with httpx.Client() as client:
            listing = fetch_listing(client, open_only=True, extra_fields=EXTRA_FIELDS)
        today = datetime.date.today().isoformat()
        every = select_samples(listing, cohort, 10**9, 10**9, args.seed)
        print(
            f"{len(every)} QC-pass cohort primaries have an open GDC ASCAT2 file "
            f"(GDC listing {today})"
        )
        have = args.samples.exists()
        if have and args.annotate:
            kept = annotate_samples(load_samples(args.samples), listing, cohort)
            meta = load_meta(args.samples)
            args.samples.write_text(
                samples_json(
                    kept,
                    meta["n_total"],
                    meta["per_type_cap"],
                    meta["seed"],
                    today,
                    {k: v for k, v in meta.items() if k in ("original_listing_date", "extensions")},
                ),
                encoding="utf-8",
            )
            print(f"annotated {len(kept)} samples in {args.samples}")
        elif have and not args.force:
            current = {s.sample for s in load_samples(args.samples)}
            fresh = {
                s.sample
                for s in select_samples(listing, cohort, args.n_total, args.per_type_cap, args.seed)
            }
            print(
                f"{args.samples} exists and is kept ({len(current)} samples); a fresh selection "
                f"would {'match' if current == fresh else 'DIFFER from'} it"
            )
        else:
            picked = select_samples(listing, cohort, args.n_total, args.per_type_cap, args.seed)
            args.samples.parent.mkdir(parents=True, exist_ok=True)
            args.samples.write_text(
                samples_json(picked, args.n_total, args.per_type_cap, args.seed, today),
                encoding="utf-8",
            )
            print(f"{len(picked)} selected; written to {args.samples}")
        if args.count_only or args.annotate:
            return 0
    if not args.samples.exists():
        print(f"no sample list at {args.samples}; run --count-only first", file=sys.stderr)
        return 2
    samples = load_samples(args.samples)
    if args.fetch:
        fetch_pairs([_as_pair(s) for s in samples], args.raw)
    saved = pd.read_csv(args.labels, sep="	") if args.labels.exists() else None
    tumours, events, summary = run_check(
        samples, args.raw, live_hg19_reader(args.hg19_raw, cohort), saved_labels=saved
    )
    summary["inputs"] = {
        "samples_file": str(args.samples),
        "samples_sha256": file_sha256(args.samples),
        "samples_meta": load_meta(args.samples),
        "hg19_source": "read live with the current code (not evolution_labels.tsv)",
        "hg19_summary_sha256": file_sha256(summary_path),
        "labels_file_sha256": file_sha256(args.labels) if saved is not None else None,
    }
    write_outputs(tumours, events, summary, args.out_dir)
    print(json.dumps(summary, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
