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

_GDC = "https://api.gdc.cancer.gov/data"

PANCANATLAS: tuple[Source, ...] = (
    Source(
        "taylor_arms",
        f"{_GDC}/4c35f34f-b0f3-4891-8794-4840dd748aad",
        "PANCAN_ArmCallsAndAneuploidyScore_092817.txt",
        "c8a7f3dd059a5dc3b66b85ba53c0a6d0cd6c20be71e72b843b0eff7318e8a23c",
    ),
    Source(
        "absolute",
        f"{_GDC}/4f277128-f793-4354-a13d-30cc7fe9f6b5",
        "TCGA_mastercalls.abs_tables_JSedit.fixed.txt",
        "f430a975433d82e0098d7405619d4f12a0c765fcd97e7d63cc9b1de7f2d763cd",
    ),
    Source(
        "gistic_thresholded",
        f"{_GDC}/7d64377f-2cea-4ee3-917f-8fcfbcd999e7",
        "all_thresholded.by_genes_whitelisted.tsv",
        "2385dbf568458ae943c51b6f29b1e933ebb5b83acb03e783cb89ccaf241abfb1",
    ),
    Source(
        "absolute_segments",
        f"{_GDC}/0f4f5701-7b61-41ae-bda9-2805d1ca9781",
        "TCGA_mastercalls.abs_segtabs.fixed.txt",
        "04080d7705471dc6988326cb64457c9e59bad7e9af3d7562ae9a7a615ab238ea",
    ),
)
