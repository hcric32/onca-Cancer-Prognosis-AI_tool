"""Synthetic tumour profiles for tests. No real patient data."""

from __future__ import annotations

from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length
from onca.models import CopyNumberSegment, TumourProfile

SegmentSpec = tuple[str, int, int, float, float | None, float | None]


def make_profile(
    specs: list[SegmentSpec],
    build: GenomeBuild = GenomeBuild.GRCH38,
    purity: float | None = None,
    ploidy: float | None = None,
    label: str = "synthetic",
) -> TumourProfile:
    segments = tuple(
        CopyNumberSegment(chromosome=c, start=s, end=e, total_cn=t, major_cn=ma, minor_cn=mi)
        for c, s, e, t, ma, mi in specs
    )
    return TumourProfile(
        sample_label=label,
        build=build,
        source_format="synthetic",
        segments=segments,
        input_sha256="0" * 64,
        purity=purity,
        ploidy=ploidy,
    )


def uniform_profile(
    major: float, minor: float, build: GenomeBuild = GenomeBuild.GRCH38
) -> TumourProfile:
    """Every autosome as one segment with the given allele-specific copy number."""
    specs: list[SegmentSpec] = [
        (c, 1, chromosome_length(build, c), major + minor, major, minor) for c in AUTOSOMES
    ]
    return make_profile(specs, build=build)


def busy_profile(build: GenomeBuild = GenomeBuild.GRCH38) -> TumourProfile:
    """A profile with many copy-number events (≥20 non-diploid segments), deterministic."""
    specs: list[SegmentSpec] = []
    cn_cycle = [(1.0, 1.0), (2.0, 1.0), (1.0, 0.0), (3.0, 1.0), (2.0, 2.0), (1.0, 1.0)]
    for c in AUTOSOMES:
        length = chromosome_length(build, c)
        step = length // 6
        for i, (ma, mi) in enumerate(cn_cycle):
            start = i * step + 1
            end = length if i == 5 else (i + 1) * step
            specs.append((c, start, end, ma + mi, ma, mi))
    return make_profile(specs, build=build)
