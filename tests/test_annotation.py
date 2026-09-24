import pytest

from onca.annotation import TAYLOR_ARMS, arms
from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length


def test_taylor_arms_are_39() -> None:
    assert len(TAYLOR_ARMS) == 39
    assert TAYLOR_ARMS[:2] == ("1p", "1q")
    assert "13p" not in TAYLOR_ARMS and "13q" in TAYLOR_ARMS
    assert TAYLOR_ARMS[-1] == "22q"


@pytest.mark.parametrize("build", list(GenomeBuild))
def test_arms_match_taylor_order_and_tile_chromosomes(build: GenomeBuild) -> None:
    a = arms(build)
    assert tuple(x.name for x in a) == TAYLOR_ARMS
    for chrom in AUTOSOMES:
        mine = [x for x in a if x.chromosome == chrom]
        assert mine[-1].end == chromosome_length(build, chrom)
        assert all(x.start >= 1 and x.start <= x.end for x in mine)
        if len(mine) == 2:
            assert mine[0].end < mine[1].start  # p before q, centromere gap between


def test_grch37_chr1_matches_ucsc() -> None:
    p, q = arms(GenomeBuild.GRCH37)[:2]
    assert (p.start, p.end, q.start, q.end) == (1, 121_500_000, 128_900_001, 249_250_621)
    assert p.length == 121_500_000


def test_builds_differ() -> None:
    assert arms(GenomeBuild.GRCH37)[0].end != arms(GenomeBuild.GRCH38)[0].end
