import hashlib

import pytest

from onca.annotation import TAYLOR_ARMS, arms, gene_panel, gistic_symbol_matches, panel_version
from onca.genome import AUTOSOMES, CHROMOSOMES, GenomeBuild, chromosome_length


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


@pytest.mark.parametrize("build", list(GenomeBuild))
def test_panel_invariants(build: GenomeBuild) -> None:
    panel = gene_panel(build)
    assert 60 <= len(panel) <= 700  # controller ruling: v1 = 620 genes under the approved rule
    assert {g.role for g in panel} == {"oncogene", "tumour_suppressor"}
    for g in panel:
        assert 1 <= g.start <= g.end <= chromosome_length(build, g.chromosome)
        assert g.inclusion in {"tcga_recurrence", "civic_evidence", "both"}
    by = {g.gene: g for g in panel}
    assert by["ERBB2"].role == "oncogene" and by["MYC"].role == "oncogene"
    assert by["CDKN2A"].role == "tumour_suppressor" and by["PTEN"].role == "tumour_suppressor"
    assert panel_version() == "v1.1"


@pytest.mark.parametrize("build", list(GenomeBuild))
def test_panel_sorted_by_chromosome_then_start(build: GenomeBuild) -> None:
    order = {c: i for i, c in enumerate(CHROMOSOMES)}
    keys = [(order[g.chromosome], g.start) for g in gene_panel(build)]
    assert keys == sorted(keys)


def test_panel_coordinates_differ_between_builds() -> None:
    b37 = {g.gene: g.start for g in gene_panel(GenomeBuild.GRCH37)}
    b38 = {g.gene: g.start for g in gene_panel(GenomeBuild.GRCH38)}
    assert b37.keys() == b38.keys()
    assert b37["ERBB2"] != b38["ERBB2"]


def test_both_builds_use_one_gene_model() -> None:
    """Panel v1.1: GRCh37 spans are the GENCODE v46 (lift37) spans of the same Ensembl genes
    as GRCh38, so a gene's length does not depend on the build (review M5)."""
    b37 = {g.gene: g for g in gene_panel(GenomeBuild.GRCH37)}
    b38 = {g.gene: g for g in gene_panel(GenomeBuild.GRCH38)}
    assert len(b37) == len(b38) == 620  # same gene list as v1
    rb1_37, rb1_38 = b37["RB1"], b38["RB1"]
    assert rb1_37.end - rb1_37.start == rb1_38.end - rb1_38.start  # 178 kb in GENCODE v19
    close = sum(
        b37[g].chromosome == b38[g].chromosome
        and abs((b37[g].end - b37[g].start) - (b38[g].end - b38[g].start))
        <= 0.01 * (b38[g].end - b38[g].start + 1)
        for g in b38
    )
    assert close >= 0.99 * len(b38)  # a few genes map only partially in the liftover


def test_gistic_symbol_matches_map_panel_genes_to_gistic_rows() -> None:
    matches = gistic_symbol_matches()
    panel = {g.gene for g in gene_panel(GenomeBuild.GRCH37)}
    assert matches["NSD2"] == "WHSC1" and matches["PRKN"] == "PARK2"
    assert matches["EMSY"] == "C11orf30"
    assert len(set(matches.values())) == len(matches)  # one GISTIC row per panel gene
    assert sum(g in matches for g in panel) == 22  # final review I2: 22 panel genes renamed


@pytest.mark.parametrize(
    ("build", "p_end", "q_start", "q_end"),
    [
        # UCSC cytoBand: p ends where the 8p11.1 centromere band starts, q starts after 8q11.1.
        (GenomeBuild.GRCH37, 43_100_000, 48_100_001, 146_364_022),
        (GenomeBuild.GRCH38, 43_200_000, 47_200_001, 145_138_636),
    ],
)
def test_chr8_arms_match_ucsc(build: GenomeBuild, p_end: int, q_start: int, q_end: int) -> None:
    by = {a.name: a for a in arms(build)}
    assert (by["8p"].start, by["8p"].end) == (1, p_end)
    assert (by["8q"].start, by["8q"].end) == (q_start, q_end)


@pytest.mark.parametrize(
    ("build", "digest"),
    [
        (GenomeBuild.GRCH37, "c2caf070d3dfefeaac1b8a8bd072537c022059f9fdc6d53bd6fe351c04267088"),
        (GenomeBuild.GRCH38, "f552a04968069d3d2752d971f64a6e74f97191242c2f7e4b0fc4908fe27f6b77"),
    ],
)
def test_arm_table_is_unchanged(build: GenomeBuild, digest: str) -> None:
    """Any moved boundary changes arm calls: change this only with a new, checked arm table."""
    text = "\n".join(f"{a.name} {a.chromosome} {a.start} {a.end}" for a in arms(build))
    assert hashlib.sha256(text.encode()).hexdigest() == digest
