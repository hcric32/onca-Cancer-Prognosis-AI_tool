"""Tests for weighted genome instability index (wGII) tool."""

import pytest

from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length
from onca.tools.base import execute_tool
from onca.tools.wgii import WgiiTool
from tests.helpers import SegmentSpec, make_profile, uniform_profile

B = GenomeBuild.GRCH38


def test_diploid_is_zero() -> None:
    assert execute_tool(WgiiTool(), uniform_profile(1, 1)).data["wgii"] == 0.0


def test_each_chromosome_weighted_equally() -> None:
    # chr21 (small) fully gained: wGII = 1/22 regardless of its size.
    specs: list[SegmentSpec] = [
        (
            c,
            1,
            chromosome_length(B, c),
            3.0 if c == "21" else 2.0,
            None,
            None,
        )
        for c in AUTOSOMES
    ]
    r = execute_tool(WgiiTool(), make_profile(specs))
    assert r.data["wgii"] == pytest.approx(1 / 22, abs=1e-4)
    assert r.data["chromosomes_used"] == 22


# Review Focus 1: tetraploid baseline
def test_tetraploid_uniform_is_zero() -> None:
    assert execute_tool(WgiiTool(), uniform_profile(2, 2)).data["wgii"] == 0.0


def test_few_chromosomes_flagged() -> None:
    r = execute_tool(WgiiTool(), make_profile([("1", 1, 1_000_000, 3.0, None, None)]))
    assert "low_genome_coverage" in r.qc_flags and r.data["chromosomes_used"] == 1


def _targets(cn: float = 2.0) -> list[SegmentSpec]:
    """2 Mb on every autosome: 44 Mb of about 2,875 Mb, so about 2% of the autosomal genome."""
    return [(c, 30_000_001, 32_000_000, cn, 1.0, cn - 1.0) for c in AUTOSOMES]


def test_all_chromosomes_touched_but_barely_covered_is_flagged() -> None:
    r = execute_tool(WgiiTool(), make_profile(_targets()))
    assert r.data["chromosomes_used"] == 22 and "low_genome_coverage" in r.qc_flags
    assert "Segments cover 2% of the autosomal genome." in r.summary


def test_full_coverage_has_no_coverage_note() -> None:
    r = execute_tool(WgiiTool(), uniform_profile(1, 1))
    assert r.qc_flags == [] and "Segments cover" not in r.summary


def test_average_is_over_the_chromosomes_measured_not_all_22() -> None:
    # Two chromosomes, one half gained and one unaltered: (0.5 + 0) / 2 = 0.25.
    r = execute_tool(
        WgiiTool(),
        make_profile(
            [
                ("1", 1, 50_000_000, 3.0, None, None),
                ("1", 50_000_001, 100_000_000, 2.0, None, None),
                ("2", 1, 100_000_000, 2.0, None, None),
            ],
            ploidy=2.0,
        ),
    )
    assert r.data["wgii"] == 0.25 and r.data["chromosomes_used"] == 2
