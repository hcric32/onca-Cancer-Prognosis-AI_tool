"""Synthetic mutations, profiles and PyClone-VI result tables for subclonal tests."""

from __future__ import annotations

import pandas as pd

from onca.ingest.mutations import SNV, MutationSet
from onca.models import TumourProfile
from tests.helpers import make_profile


def profile(
    purity: float | None = 0.5, ploidy: float | None = 2.0, chrom: str = "1"
) -> TumourProfile:
    return make_profile([(chrom, 1, 200_000_000, 2.0, 1.0, 1.0)], purity=purity, ploidy=ploidy)


def mutations(
    n: int, depth: int = 100, chrom: str = "1", start: int = 1000, alt: int = 25
) -> MutationSet:
    snvs = tuple(
        SNV(
            chromosome=chrom,
            position=start + i,
            ref="A",
            alt="C",
            ref_count=depth - alt,
            alt_count=alt,
        )
        for i in range(n)
    )
    return MutationSet(snvs=snvs, source_format="maf", sample="t", input_sha256="0" * 64, notes=())


def fit_table(*clusters: tuple[int, float]) -> pd.DataFrame:
    """A PyClone-VI results table: (SNV count, CCF) per cluster."""
    rows = []
    for cid, (k, ccf) in enumerate(clusters):
        rows += [
            {"mutation_id": f"1:{cid}_{i}:A>C", "sample_id": "t", "cluster_id": cid,
             "cellular_prevalence": ccf, "ccf": ccf}
            for i in range(k)
        ]  # fmt: skip
    return pd.DataFrame(rows)
