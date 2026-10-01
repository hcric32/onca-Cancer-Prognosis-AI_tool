"""CIN unrounded-input check (registered 2026-10-01, docs/validation/concordance-thresholds.md).

Runs Onca's complete CIN back-end path on the Drews et al. authors' own unrounded TCGA input
segments and compares with their published activities. Requires
`scripts/validation/convert_drews_segments.R` to have written the segment TSV, and the R
package CINSignatureQuantification.
"""

import pandas as pd
import pytest

from onca.config import data_dir
from onca.genome import GenomeBuild
from onca.models import CopyNumberSegment, TumourProfile
from onca.tools.cin_signatures import DrewsBackend
from tests.concordance.metrics import signature_concordance

pytestmark = pytest.mark.reference

SEGMENTS = data_dir() / "validation" / "drews2022_tcga_segments.tsv"
PUBLISHED = data_dir() / "validation" / "drews2022_tcga_activities.tsv"
BATCH = 200  # as reference/build.py's CIN_BATCH


def _profiles(segs: pd.DataFrame) -> list[TumourProfile]:
    return [
        TumourProfile(
            sample_label=str(sample),
            build=GenomeBuild.GRCH37,
            source_format="drews2022_segments",
            segments=tuple(
                CopyNumberSegment(chromosome=str(c), start=int(s), end=int(e), total_cn=float(v))
                for c, s, e, v in zip(g.chromosome, g.start, g.end, g.segVal, strict=True)
            ),
            input_sha256="drews2022_tcga_segments",
        )
        for sample, g in segs.groupby("sample", sort=True)
    ]


def test_cin_unrounded_input_matches_published() -> None:
    for path in (SEGMENTS, PUBLISHED):
        if not path.exists():
            pytest.skip(f"Validation input not found at {path}.")
    backend = DrewsBackend(timeout_s=7200)
    if not backend.available():
        pytest.skip(backend.unavailable_reason)
    segs = pd.read_csv(SEGMENTS, sep="\t", dtype={"chromosome": str, "sample": str})
    profiles = _profiles(segs)
    activities: dict[str, dict[str, float]] = {}
    excluded: list[str] = []
    for i in range(0, len(profiles), BATCH):
        result = backend.quantify_many(profiles[i : i + BATCH])
        activities.update(result.activities)
        excluded.extend(result.excluded)
    ours = pd.DataFrame.from_dict(activities, orient="index")
    ours.index = ours.index.str[:12]
    published = pd.read_csv(PUBLISHED, sep="\t").set_index("case")
    result = signature_concordance(ours, published)
    for line in result.report_lines():
        print(f"  {line}")
    print(
        f"CX median Spearman rho={result.median_rho:.3f} over {result.n_cases} cases "
        f"({len(profiles)} input samples, {len(excluded)} excluded by the package), "
        f"{len(result.rhos)} correlatable signatures ({len(result.constant)} constant)"
    )
    assert result.n_cases >= 1000
    assert not result.collapsed, f"constant in Onca output only: {result.collapsed}"
    assert result.median_rho >= 0.80
