import pytest

from onca.errors import InputError
from onca.genome import GenomeBuild
from onca.ingest.validate import validate_segments
from onca.models import CopyNumberSegment


def seg(chrom: str, start: int, end: int) -> CopyNumberSegment:
    return CopyNumberSegment(chromosome=chrom, start=start, end=end, total_cn=2)


def test_sorts_by_chromosome_then_start() -> None:
    out = validate_segments(
        [seg("2", 1, 10), seg("1", 50, 60), seg("1", 1, 10)], GenomeBuild.GRCH38
    )
    assert [(s.chromosome, s.start) for s in out] == [("1", 1), ("1", 50), ("2", 1)]


def test_rejects_empty() -> None:
    with pytest.raises(InputError, match="no copy-number segments"):
        validate_segments([], GenomeBuild.GRCH38)


def test_rejects_overlaps() -> None:
    with pytest.raises(InputError) as exc:
        validate_segments([seg("1", 1, 100), seg("1", 50, 200)], GenomeBuild.GRCH38)
    assert any("overlap" in p for p in exc.value.problems)


def test_accepts_shared_one_bp_boundary() -> None:
    out = validate_segments([seg("1", 1, 100), seg("1", 100, 200)], GenomeBuild.GRCH38)
    assert [(s.start, s.end) for s in out] == [(1, 100), (101, 200)]


def test_rejects_shared_boundary_that_would_empty_segment() -> None:
    with pytest.raises(InputError) as exc:
        validate_segments([seg("1", 1, 100), seg("1", 100, 100)], GenomeBuild.GRCH38)
    assert any("overlap" in p for p in exc.value.problems)


def test_build_mismatch_names_chromosome_and_suggests_other_build() -> None:
    # 249,000,000 is valid on GRCh37 chr1 (249,250,621) but past the end of GRCh38 chr1.
    with pytest.raises(InputError) as exc:
        validate_segments([seg("1", 248_000_000, 249_000_000)], GenomeBuild.GRCH38)
    msg = " ".join(exc.value.problems)
    assert "chromosome 1" in msg
    assert "GRCh37" in msg


def test_rejects_two_bp_overlap() -> None:
    with pytest.raises(InputError) as exc:
        validate_segments([seg("1", 1, 100), seg("1", 99, 200)], GenomeBuild.GRCH38)
    assert any("overlap" in p for p in exc.value.problems)


def test_shared_boundary_chain_of_three_segments() -> None:
    out = validate_segments(
        [seg("1", 1, 100), seg("1", 100, 200), seg("1", 200, 300)], GenomeBuild.GRCH38
    )
    assert [(s.start, s.end) for s in out] == [(1, 100), (101, 200), (201, 300)]


def test_adjacent_positions_on_different_chromosomes_are_not_shifted() -> None:
    out = validate_segments([seg("1", 1, 100), seg("2", 100, 200)], GenomeBuild.GRCH38)
    assert [(s.chromosome, s.start, s.end) for s in out] == [("1", 1, 100), ("2", 100, 200)]
