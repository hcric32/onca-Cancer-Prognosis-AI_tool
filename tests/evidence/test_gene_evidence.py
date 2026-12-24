import re

import pytest

from onca.annotation import gene_panel
from onca.genome import GenomeBuild
from onca.tools.gene_cn import GeneCnTool
from tests.helpers import make_profile


def _gene(sym: str):  # type: ignore[no-untyped-def]
    return next(g for g in gene_panel(GenomeBuild.GRCH38) if g.gene == sym)


def _amplicon_profile():  # type: ignore[no-untyped-def]
    genes = [_gene(s) for s in ("CCND1", "FGF19", "FGF3", "FGF4")]
    lo, hi = min(g.start for g in genes) - 1000, max(g.end for g in genes) + 1000
    mid = (lo + hi) // 2
    return make_profile(
        [
            ("11", 1, lo - 1, 2.0, 1.0, 1.0),
            ("11", lo, mid, 9.0, 8.0, 1.0),  # two adjacent amplified segments
            ("11", mid + 1, hi, 10.0, 9.0, 1.0),
            ("11", hi + 1, 135_000_000, 2.0, 1.0, 1.0),
            ("2", 1, 240_000_000, 2.0, 1.0, 1.0),
        ]
    )


def test_adjacent_amplified_segments_merge_into_one_region_with_genes() -> None:
    out = GeneCnTool().run(_amplicon_profile(), {})
    regs = [r for r in out.evidence.regions if r["type"] == "amplification"]
    assert len(regs) == 1
    assert {"CCND1", "FGF19", "FGF3", "FGF4"} <= set(regs[0]["genes"])
    assert regs[0]["peak_cn"] == 10.0 and len(regs[0]["segment_ids"]) == 2
    rid = regs[0]["region_id"]
    assert rid.startswith("amplification-11-")
    ccnd1 = next(g for g in out.evidence.genes if g["symbol"] == "CCND1")
    assert ccnd1["region_id"] == rid and ccnd1["state"] == "amplification"
    assert ccnd1["margin"] > 0


def _amp_pair(gap: int, first_end: int = 2000):  # type: ignore[no-untyped-def]
    return make_profile(
        [
            ("11", 1000, first_end, 9.0, 8.0, 1.0),
            ("11", first_end + gap + 1, first_end + gap + 1000, 9.0, 8.0, 1.0),
            ("2", 1, 240_000_000, 2.0, 1.0, 1.0),
        ]
    )


def _amp_regions(prof, params=None):  # type: ignore[no-untyped-def]
    out = GeneCnTool().run(prof, params or {})
    return [r for r in out.evidence.regions if r["type"] == "amplification"]


@pytest.mark.parametrize(("cn", "n_regions"), [(4.0, 1), (3.99, 0)])
def test_region_amplification_starts_at_exactly_twice_the_ploidy(cn: float, n_regions: int) -> None:
    prof = make_profile(
        [("11", 1000, 2000, cn, cn - 1, 1.0), ("2", 1, 240_000_000, 2.0, 1.0, 1.0)], ploidy=2.0
    )
    assert len(_amp_regions(prof)) == n_regions


def test_small_unmeasured_gap_is_bridged() -> None:
    regs = _amp_regions(_amp_pair(gap=5_000))
    assert len(regs) == 1 and len(regs[0]["segment_ids"]) == 2
    assert (regs[0]["start"], regs[0]["end"]) == (1000, 2000 + 5_000 + 1000)


def test_gap_longer_than_max_gap_splits_regions() -> None:
    assert len(_amp_regions(_amp_pair(gap=200_000))) == 2
    # The cutoff is the user parameter: a 5 kb gap splits when max_gap is below it.
    assert len(_amp_regions(_amp_pair(gap=5_000), {"region.max_gap": 1_000})) == 2
    assert len(_amp_regions(_amp_pair(gap=5_000), {"region.max_gap": 5_000})) == 1


def test_gap_across_the_centromere_is_never_bridged() -> None:
    from onca.annotation import arms

    p, q = (a for a in arms(GenomeBuild.GRCH38) if a.chromosome == "11")
    # Segments end at the last p-arm base and start at the first q-arm base: the gap is the
    # centromere, smaller than max_gap here.
    gap = q.start - p.end - 1
    prof = make_profile(
        [
            ("11", p.end - 999, p.end, 9.0, 8.0, 1.0),
            ("11", q.start, q.start + 999, 9.0, 8.0, 1.0),
            ("2", 1, 240_000_000, 2.0, 1.0, 1.0),
        ]
    )
    assert len(_amp_regions(prof, {"region.max_gap": max(gap, 1) + 1})) == 2


@pytest.mark.parametrize(
    ("build", "chrom", "p_end", "q_start"),
    [
        # UCSC cytoBand acen bands (the arm tables' pinned source): X p11.1-q11.1.
        (GenomeBuild.GRCH37, "X", 58_100_000, 63_000_001),
        (GenomeBuild.GRCH38, "X", 58_100_000, 63_800_001),
        # Acrocentric: no p arm in the arm table; a p-arm segment must not join the q arm.
        (GenomeBuild.GRCH38, "13", 16_000_000, 18_900_001),
        (GenomeBuild.GRCH37, "21", 10_000_000, 14_300_001),
    ],
)
def test_x_and_acrocentric_centromeres_are_never_bridged(
    build: GenomeBuild, chrom: str, p_end: int, q_start: int
) -> None:
    prof = make_profile(
        [
            (chrom, p_end - 999, p_end, 9.0, 8.0, 1.0),
            (chrom, q_start, q_start + 999, 9.0, 8.0, 1.0),
            ("2", 1, 240_000_000, 2.0, 1.0, 1.0),
        ],
        build=build,
    )
    big = {"region.max_gap": 5_000_000}  # the largest allowed setting
    gap = q_start - p_end - 1
    if gap <= big["region.max_gap"]:
        assert len(_amp_regions(prof, big)) == 2
    # Two q-arm segments the same distance apart still merge: only the centromere splits.
    inside = make_profile(
        [
            (chrom, q_start, q_start + 999, 9.0, 8.0, 1.0),
            (chrom, q_start + 1000 + 50_000, q_start + 1000 + 50_999, 9.0, 8.0, 1.0),
            ("2", 1, 240_000_000, 2.0, 1.0, 1.0),
        ],
        build=build,
    )
    assert len(_amp_regions(inside, big)) == 1


def test_regions_never_cross_chromosomes() -> None:
    prof = make_profile(
        [
            ("11", 1000, 2000, 9.0, 8.0, 1.0),
            ("12", 1, 1000, 9.0, 8.0, 1.0),
            ("2", 1, 240_000_000, 2.0, 1.0, 1.0),
        ]
    )
    assert {r["chromosome"] for r in _amp_regions(prof)} == {"11", "12"}


def test_a_segment_in_between_breaks_a_region() -> None:
    prof = make_profile(
        [
            ("11", 1000, 2000, 9.0, 8.0, 1.0),
            ("11", 2001, 3000, 2.0, 1.0, 1.0),
            ("11", 3001, 4000, 9.0, 8.0, 1.0),
            ("2", 1, 240_000_000, 2.0, 1.0, 1.0),
        ]
    )
    assert len(_amp_regions(prof)) == 2


def test_a_gene_only_in_a_bridged_gap_is_not_listed() -> None:
    g = _gene("CCND1")
    prof = make_profile(
        [
            ("11", 1, g.start - 20_001, 2.0, 1.0, 1.0),
            ("11", g.start - 20_000, g.start - 1, 9.0, 8.0, 1.0),
            ("11", g.end + 1, g.end + 20_000, 9.0, 8.0, 1.0),
            ("11", g.end + 20_001, 135_000_000, 2.0, 1.0, 1.0),
            ("2", 1, 240_000_000, 2.0, 1.0, 1.0),
        ]
    )
    regs = _amp_regions(prof)
    assert len(regs) == 1 and "CCND1" not in regs[0]["genes"]


def test_region_title_uses_exact_coordinates_with_separators() -> None:
    out = GeneCnTool().run(_amplicon_profile(), {})
    f = next(f for f in out.evidence.findings if f.id.startswith("region:amplification"))
    assert re.fullmatch(r"Amplification region chr11:\d{1,3}(,\d{3})+-\d{1,3}(,\d{3})+", f.title)
    assert "100,000 bp" in f.rule and "centromere" in f.rule


def test_gain_exactly_on_cutoff_has_zero_margin() -> None:
    g = _gene("MYC")
    prof = make_profile(
        [
            ("8", 1, 145_000_000, 2.5, 2.0, 0.5),
            ("2", 1, 240_000_000, 2.0, 1.0, 1.0),
            ("3", 1, 198_000_000, 2.0, 1.0, 1.0),
        ]
    )
    out = GeneCnTool().run(prof, {})
    row = next(r for r in out.evidence.genes if r["symbol"] == g.gene)
    assert row["state"] == out.data["genes"]["MYC"]["state"] == "gain"
    assert row["margin"] == pytest.approx(0.0) and row["borderline"] is True


def test_gene_findings_match_data_and_full_precision() -> None:
    out = GeneCnTool().run(_amplicon_profile(), {})
    by_id = {f.id: f for f in out.evidence.findings}
    assert len([i for i in by_id if i.startswith("gene:")]) == len(out.data["genes"])
    for sym, info in out.data["genes"].items():
        assert by_id[f"gene:{sym}"].call == info["state"]
    amp = {r["symbol"] for r in out.evidence.genes if r["state"] == "amplification"}
    assert amp == set(out.data["amplified"])
    assert any(i.startswith("region:amplification-11-") for i in by_id)


def test_not_covered_gene_has_no_margin() -> None:
    out = GeneCnTool().run(_amplicon_profile(), {})
    row = next(r for r in out.evidence.genes if r["state"] == "not_covered")
    assert row["margin"] is None and row["copy_number"] is None
    f = next(f for f in out.evidence.findings if f.id == f"gene:{row['symbol']}")
    assert f.status == "ok" and f.call == "not_covered" and f.value is None
    assert f.display == "not covered" and f.margin is None


def test_deep_deletion_margin_and_region() -> None:
    g = _gene("CDKN2A")
    prof = make_profile(
        [
            ("9", 1, g.start - 1, 2.0, 1.0, 1.0),
            ("9", g.start, g.end, 0.1, 0.1, 0.0),
            ("9", g.end + 1, 138_000_000, 2.0, 1.0, 1.0),
            ("2", 1, 240_000_000, 2.0, 1.0, 1.0),
        ]
    )
    out = GeneCnTool().run(prof, {})
    row = next(r for r in out.evidence.genes if r["symbol"] == "CDKN2A")
    assert row["state"] == "deep_deletion" and row["min_cn"] == pytest.approx(0.1)
    assert row["margin"] == pytest.approx(0.4)
    reg = next(r for r in out.evidence.regions if r["type"] == "deep_deletion")
    assert row["region_id"] == reg["region_id"] and reg["peak_cn"] == pytest.approx(0.1)
    f = next(f for f in out.evidence.findings if f.id == "gene:CDKN2A")
    assert f.threshold == 0.5 and f.margin_units == "copies"
    assert [p.table for p in f.evidence] == ["genes", "segments"]


def test_sex_chromosome_gene_not_assessed_has_no_margin() -> None:
    g = _gene("KDM6A")
    prof = make_profile(
        [
            ("X", g.start - 10, g.end + 10, 1.0, 1.0, 0.0),
            ("2", 1, 240_000_000, 2.0, 1.0, 1.0),
        ]
    )
    out = GeneCnTool().run(prof, {})
    row = next(r for r in out.evidence.genes if r["symbol"] == "KDM6A")
    assert row["state"] == "not_assessed" and row["margin"] is None
    assert row["borderline"] is None


def test_custom_cutoff_is_noted_in_rule() -> None:
    out = GeneCnTool().run(_amplicon_profile(), {"gene.amp_ploidy_factor": 3.0})
    f = next(f for f in out.evidence.findings if f.id == "gene:CCND1")
    assert "custom; standard 2" in f.rule and f.call == "amplification"


def test_region_id_only_for_genes_in_the_regions_state() -> None:
    g = _gene("CCND1")
    half = (g.start + g.end) // 2
    prof = make_profile(
        [
            ("11", 1, g.start - 1001, 2.0, 1.0, 1.0),
            ("11", g.start - 1000, half, 9.0, 8.0, 1.0),
            ("11", half + 1, 135_000_000, 2.0, 1.0, 1.0),
            ("2", 1, 240_000_000, 2.0, 1.0, 1.0),
        ]
    )
    out = GeneCnTool().run(prof, {})
    reg = next(r for r in out.evidence.regions if r["type"] == "amplification")
    row = next(r for r in out.evidence.genes if r["symbol"] == "CCND1")
    assert "CCND1" in reg["genes"]
    assert row["state"] == "gain" and row["region_id"] is None
    kinds = {r["region_id"]: r["type"] for r in out.evidence.regions}
    for r in out.evidence.genes:
        if r["state"] in ("amplification", "deep_deletion"):
            assert kinds[r["region_id"]] == r["state"]
        else:
            assert r["region_id"] is None


def test_extra_centromeres_agree_with_the_arm_table() -> None:
    from onca.annotation import arms
    from onca.evidence.regions import _EXTRA_CENTROMERES

    for build, extra in _EXTRA_CENTROMERES.items():
        q_start = {a.chromosome: a.start for a in arms(build) if a.arm == "q"}
        for chrom, (acen_start, q) in extra.items():
            assert acen_start < q
            if chrom in q_start:  # acrocentric: same q-arm start as the arm table
                assert q == q_start[chrom], (build, chrom)


def test_neighbours_inside_an_acen_band_on_one_side_of_its_midpoint_still_merge() -> None:
    # TCGA arrays have probes inside UCSC acen bands (e.g. chr22 16-18 Mb on GRCh37).
    prof = make_profile(
        [
            ("22", 16_052_528, 17_238_270, 9.0, 8.0, 1.0),
            ("22", 17_238_335, 18_305_797, 15.0, 14.0, 1.0),
            ("2", 1, 240_000_000, 2.0, 1.0, 1.0),
        ],
        build=GenomeBuild.GRCH37,
    )
    assert len(_amp_regions(prof)) == 1


@pytest.mark.parametrize("build", [GenomeBuild.GRCH37, GenomeBuild.GRCH38])
def test_x_gap_over_the_acen_midpoint_splits_even_at_the_default_gap(build: GenomeBuild) -> None:
    from onca.evidence.regions import _EXTRA_CENTROMERES

    acen_start, q_start = _EXTRA_CENTROMERES[build]["X"]
    mid = (acen_start + q_start) // 2
    prof = make_profile(
        [
            ("X", mid - 41_000, mid - 40_000, 9.0, 8.0, 1.0),
            ("X", mid + 40_000, mid + 41_000, 9.0, 8.0, 1.0),  # 80 kb gap, under 100 kb
            ("2", 1, 240_000_000, 2.0, 1.0, 1.0),
        ],
        build=build,
    )
    assert len(_amp_regions(prof)) == 2
