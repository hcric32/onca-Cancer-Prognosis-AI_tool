import pytest

from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length
from onca.tools.base import ToolStatus, execute_tool
from onca.tools.loh import LohTool
from tests.helpers import SegmentSpec, make_profile, uniform_profile

B = GenomeBuild.GRCH38


def test_no_loh_in_balanced_genome() -> None:
    r = execute_tool(LohTool(), uniform_profile(1, 1))
    assert r.data["loh_fraction"] == 0.0 and r.data["homdel_regions"] == []


def test_copy_neutral_loh_counts() -> None:
    specs: list[SegmentSpec] = [
        (c, 1, chromosome_length(B, c), 2.0, 2.0 if c == "17" else 1.0, 0.0 if c == "17" else 1.0)
        for c in AUTOSOMES
    ]
    r = execute_tool(LohTool(), make_profile(specs))
    total = sum(chromosome_length(B, c) for c in AUTOSOMES)
    assert r.data["loh_fraction"] == pytest.approx(chromosome_length(B, "17") / total, abs=1e-4)


def test_homozygous_deletion_region_lists_genes() -> None:
    specs: list[SegmentSpec] = []
    for c in AUTOSOMES:
        length = chromosome_length(B, c)
        if c == "9":  # CDKN2A region on GRCh38 chr9 ~21.97 Mb
            specs += [
                (c, 1, 21_000_000, 2.0, 1.0, 1.0),
                (c, 21_000_001, 23_000_000, 0.0, 0.0, 0.0),
                (c, 23_000_001, length, 2.0, 1.0, 1.0),
            ]
        else:
            specs.append((c, 1, length, 2.0, 1.0, 1.0))
    r = execute_tool(LohTool(), make_profile(specs))
    region = r.data["homdel_regions"][0]
    assert region["chromosome"] == "9" and "CDKN2A" in region["genes"]
    assert r.data["homdel_size_bp"] == 2_000_000
    assert r.data["loh_fraction"] == 0.0  # total 0 is homdel, not LOH


def test_requires_allele_specific() -> None:
    prof = make_profile([("1", 1, 1000, 2.0, None, None)])
    assert execute_tool(LohTool(), prof).status is ToolStatus.SKIPPED


def test_partially_missing_alleles_use_known_length_denominator() -> None:
    # chr1 and chr3 lack allele-specific copy number (~15% of the autosomal genome, so the
    # 80% allele-specific gate is still met); chr2 is copy-neutral LOH, chr13 is single-copy
    # LOH, everything else is balanced.
    missing = {"1", "3"}
    specs: list[SegmentSpec] = []
    for c in AUTOSOMES:
        length = chromosome_length(B, c)
        if c in missing:
            specs.append((c, 1, length, 2.0, None, None))
        elif c == "2":
            specs.append((c, 1, length, 2.0, 2.0, 0.0))
        elif c == "13":
            specs.append((c, 1, length, 1.0, 1.0, 0.0))
        else:
            specs.append((c, 1, length, 2.0, 1.0, 1.0))
    profile = make_profile(specs)
    covered = sum(chromosome_length(B, c) for c in AUTOSOMES)
    known_len = covered - sum(chromosome_length(B, c) for c in missing)
    loh_len = chromosome_length(B, "2") + chromosome_length(B, "13")
    assert 0.8 <= known_len / covered <= 0.9  # ~85% allele-known
    r = execute_tool(LohTool(), profile)
    assert r.status is ToolStatus.OK
    assert r.data["loh_fraction"] == round(loh_len / known_len, 4)
    assert r.data["loh_fraction"] != round(loh_len / covered, 4)  # not over covered length
    assert "partial_allele_specific_coverage" in r.qc_flags


def test_low_coverage_is_flagged_and_stated() -> None:
    specs: list[SegmentSpec] = [(c, 30_000_001, 32_000_000, 2.0, 1.0, 1.0) for c in AUTOSOMES]
    r = execute_tool(LohTool(), make_profile(specs))  # 44 Mb of about 2,875 Mb
    assert "low_genome_coverage" in r.qc_flags
    assert "0% of the covered part of the autosomal genome shows loss" in r.summary
    assert "Segments with known alleles cover 2% of the autosomal genome." in r.summary
    full = execute_tool(LohTool(), uniform_profile(1, 1))
    assert full.qc_flags == [] and "cover" not in full.summary


def test_summary_counts_deleted_segments_not_deletions() -> None:
    """TOOL-8: two adjacent deleted segments are one deletion, so the summary says segments."""
    length = chromosome_length(B, "9")
    specs: list[SegmentSpec] = [
        (c, 1, chromosome_length(B, c), 2.0, 1.0, 1.0) for c in AUTOSOMES if c != "9"
    ] + [
        ("9", 1, 20_000_000, 2.0, 1.0, 1.0),
        ("9", 20_000_001, 21_000_000, 0.1, 0.1, 0.0),
        ("9", 21_000_001, 23_000_000, 0.3, 0.3, 0.0),
        ("9", 23_000_001, length, 2.0, 1.0, 1.0),
    ]
    r = execute_tool(LohTool(), make_profile(specs))
    assert "2 homozygously deleted segment(s) totalling 3.0 Mb" in r.summary
