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
