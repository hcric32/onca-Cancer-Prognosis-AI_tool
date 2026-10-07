"""Weighted genome instability index (Burrell et al., Nature 2013)."""

from __future__ import annotations

from collections.abc import Mapping, Sequence

from onca.genome import AUTOSOMES
from onca.models import CopyNumberSegment, InputField, TumourProfile
from onca.precision import display
from onca.tools.base import Param, ToolOutput
from onca.tools.genome_state import autosomal_segments, ploidy_and_baseline

MIN_CHROMOSOMES = 20


def wgii_value(segs: Sequence[CopyNumberSegment], baseline: int) -> tuple[float, int]:
    """wGII and the number of autosomes it averages over: per autosome, the share of its
    length whose rounded copy number differs from the baseline, averaged with equal weight."""
    fractions = []
    for c in AUTOSOMES:
        mine = [s for s in segs if s.chromosome == c]
        if not mine:
            continue
        covered = sum(s.length for s in mine)
        altered = sum(s.length for s in mine if round(s.total_cn) != baseline)
        fractions.append(altered / covered)
    return sum(fractions) / len(fractions), len(fractions)


class WgiiTool:
    name = "wgii"
    title = "Weighted genome instability index"
    version = "1.0.0"
    citation = (
        "Burrell et al., Nature 2013: per autosome, the fraction with copy number "
        "different from the rounded ploidy, averaged over autosomes with equal weight."
    )
    requires = frozenset({InputField.ABSOLUTE_CN})

    def run(self, profile: TumourProfile, params: Mapping[str, Param]) -> ToolOutput:
        segs = autosomal_segments(profile)
        _, baseline = ploidy_and_baseline(profile)
        wgii, used = wgii_value(segs, baseline)
        return ToolOutput(
            data={"wgii": round(wgii, 4), "chromosomes_used": used},
            summary=(
                f"Weighted genome instability index (wGII) is {display('wgii', wgii)}: on average "
                f"{display('fraction', wgii)} of each chromosome differs from the baseline of "
                f"{baseline} copies."
            ),
            qc_flags=(["low_genome_coverage"] if used < MIN_CHROMOSOMES else []),
        )
