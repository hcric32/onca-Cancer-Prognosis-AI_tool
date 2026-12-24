"""Synthetic analysed tumours for comparison tests. No real patient data."""

from __future__ import annotations

import hashlib
from pathlib import Path

from onca.evidence.build import run_analysis_with_evidence
from onca.evidence.bundle import write_bundle
from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length
from onca.params import resolve_user_params
from onca.results import write_results
from onca.tools.registry import default_tools
from tests.helpers import SegmentSpec, make_profile
from tests.test_cin_signatures import FakeBackend

AMP = ("11", 69_000_001, 70_500_000)  # covers CCND1
DEL = ("9", 21_900_001, 22_100_000)  # covers CDKN2A


def base_specs(build: GenomeBuild = GenomeBuild.GRCH38) -> list[SegmentSpec]:
    """Diploid genome with one amplification (chr11, over CCND1) and one homozygous deletion
    (chr9, over CDKN2A)."""
    specs: list[SegmentSpec] = []
    for c in (*AUTOSOMES, "X"):
        n = chromosome_length(build, c)
        if c == AMP[0]:
            specs += [
                (c, 1, AMP[1] - 1, 2.0, 1.0, 1.0),
                (c, AMP[1], AMP[2], 10.0, 8.0, 2.0),
                (c, AMP[2] + 1, n, 2.0, 1.0, 1.0),
            ]
        elif c == DEL[0]:
            specs += [
                (c, 1, DEL[1] - 1, 2.0, 1.0, 1.0),
                (c, DEL[1], DEL[2], 0.0, 0.0, 0.0),
                (c, DEL[2] + 1, n, 2.0, 1.0, 1.0),
            ]
        else:
            specs.append((c, 1, n, 2.0, 1.0, 1.0))
    return specs


def analysed(
    tmp_path: Path,
    name: str,
    specs: list[SegmentSpec] | None = None,
    params: dict[str, object] | None = None,
    build: GenomeBuild = GenomeBuild.GRCH38,
    ploidy: float | None = None,
    input_name: str | None = None,
) -> Path:
    """Each name stands for its own input file, unless `input_name` says they share one."""
    profile = make_profile(specs or base_specs(build), build=build, label=name, ploidy=ploidy)
    digest = hashlib.sha256((input_name or name).encode()).hexdigest()
    profile = profile.model_copy(update={"input_sha256": digest})
    results, bundle = run_analysis_with_evidence(
        profile, default_tools(FakeBackend()), params=resolve_user_params(params or {})
    )
    out = tmp_path / name
    out.mkdir(parents=True, exist_ok=True)
    write_results(results, out / "results.json")
    write_bundle(bundle, out, out / "results.json")
    return out / "results.json"
