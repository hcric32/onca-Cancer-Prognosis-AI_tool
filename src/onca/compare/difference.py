"""Where two tumours' copy number differs along the genome (comparison spec §6).

A visual aid only: it is not a finding and has no validation. Each tumour's copy number is
taken relative to its own baseline (rounded ploidy), so a genome doubling alone shows little
or no difference. It is not always none: a 2.6-ploidy tumour has baseline 3 and its doubled
copy (ploidy 5.2) baseline 5, so a segment at 3 copies (relative 0) doubles to 6 (relative +1).
When a tumour has no baseline recorded the track is blank and the pair carries a note."""

from __future__ import annotations

from collections.abc import Sequence
from itertools import pairwise
from typing import Any

from onca.compare.tumourset import Tumour
from onca.genome import CHROMOSOMES

Seg = tuple[int, int, float]  # start, end (1-based inclusive), total copy number

DIFFERENCE_COLUMNS: dict[str, str] = {
    "a": "label of the first tumour of the pair",
    "b": "label of the second tumour of the pair",
    "chromosome": "chromosome name",
    "start": "interval start, 1-based inclusive",
    "end": "interval end, 1-based inclusive",
    "a_cn": "total copy number in a over the interval, empty where a has no segment",
    "b_cn": "total copy number in b over the interval, empty where b has no segment",
    "a_baseline": "baseline copy number of a (rounded ploidy)",
    "b_baseline": "baseline copy number of b (rounded ploidy)",
    "a_relative": "a_cn - a_baseline",
    "b_relative": "b_cn - b_baseline",
    "difference": "b_relative - a_relative; empty where either tumour has no data. "
    "A visual aid, not a finding; no check covers it",
}


def _at(segs: Sequence[Seg], start: int, end: int) -> float | None:
    for s, e, cn in segs:
        if s <= start and e >= end:
            return cn
    return None


def intervals(
    a: Sequence[Seg], b: Sequence[Seg]
) -> list[tuple[int, int, float | None, float | None]]:
    """One chromosome cut at every breakpoint of either tumour: (start, end, a_cn, b_cn).
    Stretches neither tumour measured are left out."""
    cuts = sorted({p for s, e, _ in (*a, *b) for p in (s, e + 1)})
    out: list[tuple[int, int, float | None, float | None]] = []
    for start, nxt in pairwise(cuts):
        end = nxt - 1
        ca, cb = _at(a, start, end), _at(b, start, end)
        if ca is not None or cb is not None:
            out.append((start, end, ca, cb))
    return out


def _segments(t: Tumour) -> dict[str, list[Seg]]:
    out: dict[str, list[Seg]] = {}
    for r in t.bundle.tables.get("segments", []):
        if r.get("total_cn") in (None, ""):
            continue
        out.setdefault(str(r["chromosome"]), []).append(
            (int(float(r["start"])), int(float(r["end"])), float(r["total_cn"]))
        )
    return out


def difference_rows(a: Tumour, b: Tumour) -> list[dict[str, Any]]:
    seg_a, seg_b = _segments(a), _segments(b)
    base_a, base_b = a.baseline(), b.baseline()
    rows: list[dict[str, Any]] = []
    for chrom in CHROMOSOMES:
        for start, end, ca, cb in intervals(seg_a.get(chrom, []), seg_b.get(chrom, [])):
            rel_a = None if ca is None or base_a is None else ca - base_a
            rel_b = None if cb is None or base_b is None else cb - base_b
            rows.append(
                {
                    "a": a.label,
                    "b": b.label,
                    "chromosome": chrom,
                    "start": start,
                    "end": end,
                    "a_cn": ca,
                    "b_cn": cb,
                    "a_baseline": base_a,
                    "b_baseline": base_b,
                    "a_relative": rel_a,
                    "b_relative": rel_b,
                    "difference": None if rel_a is None or rel_b is None else rel_b - rel_a,
                }
            )
    return rows
