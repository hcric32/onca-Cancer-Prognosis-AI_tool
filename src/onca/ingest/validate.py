"""Structural validation of copy-number segments against a genome build."""

from __future__ import annotations

from collections.abc import Sequence
from itertools import pairwise

from onca.errors import InputError
from onca.genome import CHROMOSOMES, GenomeBuild, chromosome_length
from onca.models import CopyNumberSegment


def _other(build: GenomeBuild) -> GenomeBuild:
    return GenomeBuild.GRCH38 if build is GenomeBuild.GRCH37 else GenomeBuild.GRCH37


def _resolve_shared_boundaries(
    ordered: Sequence[CopyNumberSegment],
) -> list[CopyNumberSegment]:
    """Some callers (e.g. ASCAT) emit adjacent segments that share a single base position:
    one segment's end equals the next segment's start. Treat that shared position as
    belonging to the earlier segment, unless doing so would leave the next segment empty."""
    resolved: list[CopyNumberSegment] = []
    for s in ordered:
        if resolved:
            prev = resolved[-1]
            if prev.chromosome == s.chromosome and s.start == prev.end and prev.end + 1 <= s.end:
                s = s.model_copy(update={"start": prev.end + 1})
        resolved.append(s)
    return resolved


def validate_segments(
    segments: Sequence[CopyNumberSegment], build: GenomeBuild
) -> tuple[CopyNumberSegment, ...]:
    if not segments:
        raise InputError("The file contains no copy-number segments.")
    ordered = sorted(segments, key=lambda s: (CHROMOSOMES.index(s.chromosome), s.start))
    ordered = _resolve_shared_boundaries(ordered)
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
