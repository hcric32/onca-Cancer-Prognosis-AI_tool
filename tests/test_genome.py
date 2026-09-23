import pytest

from onca.genome import (
    AUTOSOMES,
    GenomeBuild,
    autosomal_length,
    chromosome_length,
    normalise_chromosome,
    parse_build,
    to_ucsc,
)


@pytest.mark.parametrize(
    ("raw", "expected"),
    [
        ("1", "1"),
        ("chr1", "1"),
        ("CHR22", "22"),
        (7, "7"),
        ("23", "X"),
        ("24", "Y"),
        ("x", "X"),
        ("chrX", "X"),
    ],
)
def test_normalise_chromosome(raw: object, expected: str) -> None:
    assert normalise_chromosome(raw) == expected


@pytest.mark.parametrize("raw", ["chrM", "MT", "25", "1_random", ""])
def test_normalise_rejects_unknown(raw: str) -> None:
    with pytest.raises(ValueError, match="Unrecognised chromosome"):
        normalise_chromosome(raw)


def test_lengths_differ_between_builds() -> None:
    assert chromosome_length(GenomeBuild.GRCH37, "1") == 249_250_621
    assert chromosome_length(GenomeBuild.GRCH38, "1") == 248_956_422
    assert len(AUTOSOMES) == 22
    assert autosomal_length(GenomeBuild.GRCH38) == sum(
        chromosome_length(GenomeBuild.GRCH38, c) for c in AUTOSOMES
    )


@pytest.mark.parametrize(
    ("raw", "expected"),
    [
        ("hg19", GenomeBuild.GRCH37),
        ("GRCh37", GenomeBuild.GRCH37),
        ("b37", GenomeBuild.GRCH37),
        ("hg38", GenomeBuild.GRCH38),
        ("grch38", GenomeBuild.GRCH38),
    ],
)
def test_parse_build(raw: str, expected: GenomeBuild) -> None:
    assert parse_build(raw) == expected
    assert to_ucsc(expected) in {"hg19", "hg38"}


def test_parse_build_rejects_unknown() -> None:
    with pytest.raises(ValueError, match="Unknown genome build"):
        parse_build("hg18")
