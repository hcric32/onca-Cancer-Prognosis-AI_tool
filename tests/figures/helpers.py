"""Synthetic analysed tumours written to disk, so figures read real bundles (strings)."""

from __future__ import annotations

from pathlib import Path

from onca.evidence.build import run_analysis_with_evidence
from onca.evidence.bundle import write_bundle
from onca.figures.data import FigureInput, load_figure_input
from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length
from onca.models import TumourProfile
from onca.results import write_results
from onca.tools.registry import default_tools
from tests.helpers import SegmentSpec, busy_profile, make_profile
from tests.test_cin_signatures import FakeBackend


def focal_profile(label: str = "synthetic", alleles: bool = True) -> TumourProfile:
    """Diploid genome with an amplification over CCND1 (chr11) and a homozygous deletion over
    CDKN2A (chr9), hg38, plus chrX."""
    b = GenomeBuild.GRCH38

    def seg(c: str, s: int, e: int, ma: float, mi: float) -> SegmentSpec:
        return (c, s, e, ma + mi, ma if alleles else None, mi if alleles else None)

    specs: list[SegmentSpec] = []
    for c in (*AUTOSOMES, "X"):
        n = chromosome_length(b, c)
        if c == "11":
            specs += [
                seg(c, 1, 69_000_000, 1, 1),
                seg(c, 69_000_001, 70_500_000, 8, 2),
                seg(c, 70_500_001, n, 1, 1),
            ]
        elif c == "9":
            specs += [
                seg(c, 1, 21_900_000, 1, 1),
                seg(c, 21_900_001, 22_100_000, 0, 0),
                seg(c, 22_100_001, n, 1, 1),
            ]
        else:
            specs.append(seg(c, 1, n, 1, 1))
    return make_profile(specs, build=b, label=label)


def written(
    tmp_path: Path, profile: TumourProfile | None = None, cancer_type: str | None = None
) -> Path:
    results, bundle = run_analysis_with_evidence(
        profile or busy_profile(), default_tools(FakeBackend()), cancer_type=cancer_type
    )
    out = tmp_path / "o"
    out.mkdir(parents=True, exist_ok=True)
    write_results(results, out / "results.json")
    write_bundle(bundle, out, out / "results.json")
    return out / "results.json"


def figure_input(tmp_path: Path, profile: TumourProfile | None = None) -> FigureInput:
    return load_figure_input(written(tmp_path, profile))
