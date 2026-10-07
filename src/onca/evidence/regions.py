"""Merged amplified and deep-deleted regions (evidence-layer spec §3, regions table)."""

from __future__ import annotations

from bisect import bisect_right
from collections.abc import Sequence
from typing import TYPE_CHECKING, Any

from onca.evidence.segments import segment_id
from onca.genome import CHROMOSOMES
from onca.models import TumourProfile

if TYPE_CHECKING:  # gene_cn imports this module; avoid the import cycle at run time
    from onca.annotation import PanelGene
    from onca.tools.gene_cn import GeneCuts

_RANK = {c: i for i, c in enumerate(CHROMOSOMES)}


def region_type(cn: float, ploidy: float, cuts: GeneCuts) -> str | None:
    """ "deep_deletion", "amplification" or None for one segment's copy number."""
    if cn < cuts.deep_cn:
        return "deep_deletion"
    if cn >= cuts.amp_factor * ploidy:
        return "amplification"
    return None


def regions(
    profile: TumourProfile, ploidy: float, cuts: GeneCuts, panel: Sequence[PanelGene]
) -> list[dict[str, Any]]:
    """Runs of touching amplified (or deep-deleted) segments on one chromosome, with the panel
    genes each run overlaps. Any gap between segments, or a change of type, starts a new region."""
    order = sorted(
        range(len(profile.segments)),
        key=lambda i: (
            _RANK.get(profile.segments[i].chromosome, len(_RANK)),
            profile.segments[i].chromosome,
            profile.segments[i].start,
        ),
    )
    runs: list[dict[str, Any]] = []
    cur: dict[str, Any] | None = None
    for i in order:
        s = profile.segments[i]
        kind = region_type(s.total_cn, ploidy, cuts)
        if kind is None:
            cur = None
            continue
        if (
            cur is not None
            and cur["type"] == kind
            and cur["chromosome"] == s.chromosome
            and s.start <= cur["end"] + 1
        ):
            cur["end"] = max(cur["end"], s.end)
            cur["segment_ids"].append(segment_id(i))
            pick = max if kind == "amplification" else min
            cur["peak_cn"] = pick(cur["peak_cn"], s.total_cn)
        else:
            cur = {
                "region_id": f"{kind}-{s.chromosome}-{s.start}",
                "type": kind,
                "chromosome": s.chromosome,
                "start": s.start,
                "end": s.end,
                "peak_cn": s.total_cn,
                "segment_ids": [segment_id(i)],
                "genes": [],
            }
            runs.append(cur)
    by_chrom: dict[str, list[PanelGene]] = {}
    for g in sorted(panel, key=lambda g: g.start):
        by_chrom.setdefault(g.chromosome, []).append(g)
    starts = {c: [g.start for g in gs] for c, gs in by_chrom.items()}
    for r in runs:
        gs = by_chrom.get(r["chromosome"], [])
        upto = bisect_right(starts.get(r["chromosome"], []), r["end"])
        r["genes"] = [g.gene for g in gs[:upto] if g.end >= r["start"]]
    return runs
