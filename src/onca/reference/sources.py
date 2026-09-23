"""Pinned reference data sources. Checksums verified 2026-09-24."""

from __future__ import annotations

from dataclasses import dataclass

ASCAT_COHORT = "ascat_v3_tcga_snp6"
ASCAT_VERSION = "penalty70-hg19"
_BASE = "https://raw.githubusercontent.com/VanLoo-lab/ascat/master/ReleasedData/TCGA_SNP6_hg19"


@dataclass(frozen=True)
class Source:
    key: str
    url: str
    filename: str
    sha256: str


ASCAT_TCGA_HG19: tuple[Source, ...] = (
    Source(
        "summary",
        f"{_BASE}/summary.ascatv3TCGA.penalty70.hg19.tsv",
        "summary.tsv",
        "4e0cc0c8948dc70b41c6301badc581d1829fa23aa11e7c3803295c862a126d4b",
    ),
    Source(
        "segments",
        f"{_BASE}/segments.tar.gz",
        "segments.tar.gz",
        "49ac0584423a16d246a597fab6db7e62e0a424a399ab0b555d8274df4d500c47",
    ),
)
