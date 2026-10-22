"""Merged amplified and deep-deleted regions (evidence-layer spec §3, regions table)."""

from __future__ import annotations

from bisect import bisect_right
from collections.abc import Sequence
from functools import cache
from typing import TYPE_CHECKING, Any

from onca.annotation import arms
from onca.evidence.segments import segment_id
from onca.genome import CHROMOSOMES, GenomeBuild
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


# Centromeres missing from the aneuploidy arm table (which has no X and no p arm for the
# acrocentric chromosomes): (UCSC acen start (0-based), first q-arm base), from the same pinned UCSC
# cytoBand acen bands that table is built from (scripts/build_arms.py). Arrays have probes
# inside these bands, so only a gap covering the band's midpoint counts as crossing it: across
# all 10,674 TCGA ASCAT tumours this splits no same-type neighbours at the default max_gap.
_EXTRA_CENTROMERES = {
    GenomeBuild.GRCH37: {
        "X": (58_100_000, 63_000_001),
        "13": (16_300_000, 19_500_001),
        "14": (16_100_000, 19_100_001),
        "15": (15_800_000, 20_700_001),
        "21": (10_900_000, 14_300_001),
        "22": (12_200_000, 17_900_001),
    },
    GenomeBuild.GRCH38: {
        "X": (58_100_000, 63_800_001),
        "13": (16_500_000, 18_900_001),
        "14": (16_100_000, 18_200_001),
        "15": (17_500_000, 20_500_001),
        "21": (10_900_000, 13_000_001),
        "22": (13_700_000, 17_400_001),
    },
}


@cache
def _centromeres(build: GenomeBuild) -> dict[str, tuple[int, int]]:
    """(lo, hi) per chromosome but Y: an unmeasured gap crosses the centromere when it starts
    before hi and ends after lo. For arm-table chromosomes these are the last p-arm and first
    q-arm bases; for the others, the bases either side of the acen band's midpoint."""
    p_end = {a.chromosome: a.end for a in arms(build) if a.arm == "p"}
    q_start = {a.chromosome: a.start for a in arms(build) if a.arm == "q"}
    out = {c: (p_end[c], q_start[c]) for c in p_end if c in q_start}
    for c, (acen_start, q) in _EXTRA_CENTROMERES[build].items():
        mid = (acen_start + q) // 2
        out[c] = (mid - 1, mid + 1)
    return out


def crosses_centromere(build: GenomeBuild, chromosome: str, gap_start: int, gap_end: int) -> bool:
    """True when the unmeasured gap gap_start..gap_end spans the p/q arm boundary: it starts
    before the q arm and ends after the p arm."""
    bounds = _centromeres(build).get(chromosome)
    return bounds is not None and gap_start < bounds[1] and gap_end > bounds[0]


def regions(
    profile: TumourProfile,
    ploidy: float,
    cuts: GeneCuts,
    panel: Sequence[PanelGene],
    max_gap: float,
) -> list[dict[str, Any]]:
    """Runs of neighbouring amplified (or deep-deleted) segments on one chromosome, with the
    panel genes each run's segments overlap. Two same-type segments are merged when nothing
    lies between them but an unmeasured gap of at most `max_gap` bp that does not cross the
    centromere; any other segment in between, a longer gap, the centromere, or a change of type
    starts a new region."""
    order = sorted(
        range(len(profile.segments)),
        key=lambda i: (
            _RANK.get(profile.segments[i].chromosome, len(_RANK)),
            profile.segments[i].chromosome,
            profile.segments[i].start,
        ),
    )
    runs: list[dict[str, Any]] = []
    spans: list[list[tuple[int, int]]] = []  # member segment spans of each run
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
            and s.start - cur["end"] - 1 <= max_gap
            and not crosses_centromere(profile.build, s.chromosome, cur["end"] + 1, s.start - 1)
        ):
            cur["end"] = max(cur["end"], s.end)
            cur["segment_ids"].append(segment_id(i))
            spans[-1].append((s.start, s.end))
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
            spans.append([(s.start, s.end)])
    by_chrom: dict[str, list[PanelGene]] = {}
    for g in sorted(panel, key=lambda g: g.start):
        by_chrom.setdefault(g.chromosome, []).append(g)
    starts = {c: [g.start for g in gs] for c, gs in by_chrom.items()}
    for r, members in zip(runs, spans, strict=True):
        gs = by_chrom.get(r["chromosome"], [])
        upto = bisect_right(starts.get(r["chromosome"], []), r["end"])
        # A gene lying only in a bridged gap has no measurement there, so it is not listed.
        r["genes"] = [
            g.gene
            for g in gs[:upto]
            if g.end >= r["start"] and any(a <= g.end and g.start <= b for a, b in members)
        ]
    return runs
