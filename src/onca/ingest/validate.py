"""Structural validation of copy-number segments against a genome build."""

from __future__ import annotations

from collections.abc import Sequence
from itertools import pairwise

from onca.errors import InputError
from onca.genome import CHROMOSOMES, GenomeBuild, chromosome_length
from onca.models import CopyNumberSegment


def _other(build: GenomeBuild) -> GenomeBuild:
    return GenomeBuild.GRCH38 if build is GenomeBuild.GRCH37 else GenomeBuild.GRCH37


def validate_segments(
    segments: Sequence[CopyNumberSegment], build: GenomeBuild
) -> tuple[CopyNumberSegment, ...]:
    if not segments:
        raise InputError("The file contains no copy-number segments.")
    ordered = sorted(segments, key=lambda s: (CHROMOSOMES.index(s.chromosome), s.start))
    problems: list[str] = []
    for s in ordered:
        limit = chromosome_length(build, s.chromosome)
        if s.end > limit:
            other = _other(build)
            hint = (
                f" This position is valid on {other.value}; check the genome build."
                if s.end <= chromosome_length(other, s.chromosome)
                else ""
            )
            problems.append(
                f"Segment on chromosome {s.chromosome} ends at {s.end:,}, past the end of "
                f"chromosome {s.chromosome} in {build.value} ({limit:,}).{hint}"
            )
    for prev, cur in pairwise(ordered):
        if prev.chromosome == cur.chromosome and cur.start <= prev.end:
            problems.append(
                f"Segments overlap on chromosome {cur.chromosome}: {prev.start:,}-{prev.end:,} "
                f"and {cur.start:,}-{cur.end:,}."
            )
    if problems:
        raise InputError("The copy-number segments failed validation.", problems)
    return tuple(ordered)
