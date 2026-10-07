"""Deterministic gold-set selection (pre-registered)."""

from __future__ import annotations

from collections.abc import Iterable
from pathlib import Path
from typing import cast

import pandas as pd

from onca.genome import GenomeBuild
from onca.ingest.formats import load_profile
from onca.models import CopyNumberSegment, TumourProfile

GOLD_TYPES = ("BRCA", "OV", "LUAD", "PRAD", "COAD", "GBM")


def gold_names(summary: pd.DataFrame) -> list[tuple[str, str, int]]:
    """First QC-Pass case by name per cancer type, with WGD exactly "1" then exactly "0".

    The summary's WGD column mixes "0", "1" and "1+", so it is compared as text.
    """
    qc = summary[summary["QC"] == "Pass"].sort_values("name")
    wgd_text = qc["WGD"].astype(str)
    picks: list[tuple[str, str, int]] = []
    for ct in GOLD_TYPES:
        in_type = qc["cancer_type"] == ct
        for wgd in (1, 0):
            sub = qc[in_type & (wgd_text == str(wgd))]
            picks.append((str(sub.iloc[0]["name"]), ct, wgd))
    return picks


def ascat_profile(raw_dir: Path, summary: pd.DataFrame, name: str) -> TumourProfile:
    rec = summary.set_index("name").loc[name]
    return load_profile(
        raw_dir / "segments" / f"{name}.segments.txt",
        GenomeBuild.GRCH37,
        purity=float(cast(str, rec["purity"])),
        ploidy=float(cast(str, rec["ploidy"])),
    )


def pick_unrounded_sample(samples: Iterable[str], summary: pd.DataFrame) -> str:
    """First sample (by name) in the Drews segments that is a QC-Pass BRCA case with ASCAT
    WGD = 0 (amended rule, docs/validation/agent-eval-thresholds.md)."""
    ok = summary[
        (summary["cancer_type"] == "BRCA")
        & (summary["QC"] == "Pass")
        & (summary["WGD"].astype(str) == "0")
    ]
    names = set(ok["name"].astype(str))
    return sorted(s for s in samples if s[:12] in names)[0]


def unrounded_brca(segments_tsv: Path, summary: pd.DataFrame) -> TumourProfile:
    segs = pd.read_csv(segments_tsv, sep="\t", dtype={"chromosome": str, "sample": str})
    sample = pick_unrounded_sample(segs["sample"].unique(), summary)
    g = segs[segs["sample"] == sample]
    return TumourProfile(
        sample_label=str(sample),
        build=GenomeBuild.GRCH37,
        source_format="drews2022_segments",
        segments=tuple(
            CopyNumberSegment(chromosome=c, start=int(s), end=int(e), total_cn=float(v))
            for c, s, e, v in zip(g.chromosome, g.start, g.end, g.segVal, strict=True)
        ),
        input_sha256=f"drews-unrounded-{sample}",
    )
