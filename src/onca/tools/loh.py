"""LOH fraction and homozygous deletions from allele-specific copy number (M1a+ spec §4.3)."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import TypedDict

from onca.annotation import gene_panel
from onca.errors import InsufficientDataError
from onca.models import CopyNumberSegment, InputField, TumourProfile
from onca.precision import display
from onca.tools.aneuploidy import overlap
from onca.tools.base import Param, ToolOutput
from onca.tools.genome_state import LOW_COVERAGE, autosomal_coverage, autosomal_segments

ZERO_CN = 0.5


class HomdelRegion(TypedDict):
    """A homozygous deletion region with overlapping genes."""

    chromosome: str
    start: int
    end: int
    genes: list[str]


def loh_fractions(segs: Sequence[CopyNumberSegment]) -> tuple[float, float]:
    """(LOH fraction, homozygous-deletion fraction) of autosomal segments.

    LOH: minor copy number < ZERO_CN with total >= ZERO_CN, over the length with known alleles.
    Homozygous deletion: total copy number < ZERO_CN, over the length of all segments.
    """
    known = [s for s in segs if s.minor_cn is not None]
    if not known:
        raise InsufficientDataError("No autosomal segment has allele-specific copy number.")
    known_len = sum(s.length for s in known)
    loh_len = sum(
        s.length
        for s in known
        if s.minor_cn is not None and s.minor_cn < ZERO_CN and s.total_cn >= ZERO_CN
    )
    homdel_len = sum(s.length for s in segs if s.total_cn < ZERO_CN)
    return loh_len / known_len, homdel_len / sum(s.length for s in segs)


class LohTool:
    name = "loh"
    title = "Loss of heterozygosity and homozygous deletions"
    version = "1.0.0"
    citation = (
        "LOH: minor-allele copy number 0 with total ≥ 0.5, as a fraction of the autosomal "
        "genome with known alleles; homozygous deletion: total copy number < 0.5."
    )
    requires = frozenset({InputField.ALLELE_SPECIFIC_CN})

    def run(self, profile: TumourProfile, params: Mapping[str, Param]) -> ToolOutput:
        segs = autosomal_segments(profile)
        loh_fraction, homdel_fraction = loh_fractions(segs)
        panel = gene_panel(profile.build)
        regions: list[HomdelRegion] = [
            {
                "chromosome": s.chromosome,
                "start": s.start,
                "end": s.end,
                "genes": [
                    g.gene
                    for g in panel
                    if g.chromosome == s.chromosome and overlap(s.start, s.end, g.start, g.end) > 0
                ],
            }
            for s in segs
            if s.total_cn < ZERO_CN
        ]
        homdel_bp = sum(r["end"] - r["start"] + 1 for r in regions)
        genes = sorted({g for r in regions for g in r["genes"]})
        hd = (
            f"{len(regions)} homozygously deleted segment(s) totalling "
            + display("megabases", homdel_bp)
            + (f" (affecting {', '.join(genes)})" if genes else "")
            if regions
            else "no homozygous deletions"
        )
        # As for WGD: only segments with known alleles count towards the LOH coverage.
        coverage = autosomal_coverage(profile, [s for s in segs if s.minor_cn is not None])
        low = coverage < LOW_COVERAGE
        flags = ["low_genome_coverage"] if low else []
        if profile.allele_specific_fraction < 1.0:
            flags.append("partial_allele_specific_coverage")
        part = "covered part of the " if low else ""
        note = (
            f" Segments with known alleles cover {display('fraction', coverage)} of the "
            "autosomal genome."
            if low
            else ""
        )
        return ToolOutput(
            data={
                "loh_fraction": round(loh_fraction, 4),
                "homdel_regions": regions,
                "homdel_size_bp": homdel_bp,
                "homdel_fraction": round(homdel_fraction, 6),
            },
            summary=(
                f"{display('fraction', loh_fraction)} of the {part}autosomal genome shows loss of "
                f"heterozygosity; {hd}.{note}"
            ),
            qc_flags=flags,
        )
