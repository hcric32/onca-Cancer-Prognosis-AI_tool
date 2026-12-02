"""GDC open somatic MAFs for TCGA tumours that the MC3 public MAF leaves without SNVs.

Lists open-access WXS Masked Somatic Mutation files on the Genomic Data Commons and picks, for each
QC-pass, Onca-doubled tumour with no MC3 PASS SNVs, one DNA (analyte D) MAF of its primary tumour.
Whole-genome-amplified aliquots (W, G, X) are dropped: amplification distorts variant allele
fractions, which mutation timing depends on.
"""

from __future__ import annotations

import json
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Any

import httpx
import pandas as pd

from onca.reference.build import QC_PASS
from scripts.validation.mutation_timing import barcode16

GDC_FILES = "https://api.gdc.cancer.gov/files"
DATA_TYPE = "Masked Somatic Mutation"
KEEP_ANALYTE = "D"
AMPLIFIED_ANALYTES = frozenset("WGX")
PRIMARY = "Primary Tumor"
_FIELDS = (
    "file_id,file_name,file_size,cases.submitter_id,cases.project.project_id,"
    "cases.samples.submitter_id,cases.samples.sample_type,"
    "cases.samples.portions.analytes.aliquots.submitter_id"
)
DROP_KEYS = ("not_target", "not_primary", "amplified_dna", "other_analyte", "duplicate")


@dataclass(frozen=True)
class MafPick:
    case: str
    barcode16: str
    aliquot: str
    file_id: str
    file_name: str
    project: str


def analyte(barcode: str) -> str:
    return barcode[19] if len(barcode) > 19 else ""


def fetch_maf_listing(client: httpx.Client) -> list[dict[str, Any]]:
    def eq(field: str, value: str) -> dict[str, Any]:
        return {"op": "=", "content": {"field": field, "value": value}}

    filters = {
        "op": "and",
        "content": [
            eq("cases.project.program.name", "TCGA"),
            eq("data_type", DATA_TYPE),
            eq("access", "open"),
            eq("experimental_strategy", "WXS"),
            eq("data_format", "MAF"),
        ],
    }
    resp = client.get(
        GDC_FILES,
        params={
            "filters": json.dumps(filters),
            "fields": _FIELDS,
            "format": "JSON",
            "size": "20000",
        },
        timeout=300,
    )
    resp.raise_for_status()
    hits: list[dict[str, Any]] = resp.json()["data"]["hits"]
    return hits


def _aliquots(sample: Mapping[str, Any]) -> list[str]:
    return [
        a["submitter_id"]
        for p in sample.get("portions", [])
        for an in p.get("analytes", [])
        for a in an.get("aliquots", [])
    ]


def select_mafs(
    hits: Sequence[Mapping[str, Any]], targets: set[str]
) -> tuple[list[MafPick], dict[str, int]]:
    """One open MAF per target tumour (barcode16), plus counts of what was dropped and why.

    Each hit lists the tumour and its matched normal; normal samples are ignored. A tumour sample
    that is not a primary tumour counts as not_primary. A hit with several tumour aliquots yields
    one candidate per aliquot. Of several MAFs for one tumour the lowest file_id is kept."""
    drops = dict.fromkeys(DROP_KEYS, 0)
    best: dict[str, MafPick] = {}
    for h in hits:
        for case in h["cases"]:
            project = case["project"]["project_id"]
            for s in case["samples"]:
                stype = s.get("sample_type", "")
                if "Normal" in stype:
                    continue
                if stype != PRIMARY:
                    drops["not_primary"] += 1
                    continue
                for aliquot in _aliquots(s):
                    code = barcode16(aliquot)
                    if code not in targets:
                        drops["not_target"] += 1
                        continue
                    letter = analyte(aliquot)
                    if letter in AMPLIFIED_ANALYTES:
                        drops["amplified_dna"] += 1
                        continue
                    if letter != KEEP_ANALYTE:
                        drops["other_analyte"] += 1
                        continue
                    pick = MafPick(
                        case["submitter_id"], code, aliquot, h["file_id"], h["file_name"], project
                    )
                    current = best.get(code)
                    if current is None:
                        best[code] = pick
                    else:
                        drops["duplicate"] += 1
                        if pick.file_id < current.file_id:
                            best[code] = pick
    return [best[k] for k in sorted(best)], drops


def untimed_targets(
    labels: pd.DataFrame, summary: pd.DataFrame, mc3_snvs: pd.DataFrame
) -> pd.DataFrame:
    """ASCAT QC-pass, Onca-doubled, non-excluded tumours with no MC3 PASS SNVs.

    Columns: case, barcode16, cancer_type."""
    excluded = labels["excluded"].fillna("").astype(str).str.strip() != ""
    doubled = labels["wgd"].astype(str).str.strip() == "True"
    wanted = set(labels.loc[doubled & ~excluded, "case"])
    s = summary[summary["QC"].astype(str).str.strip() == QC_PASS].copy()
    s = s[s["name"].isin(wanted)]
    s["barcode16"] = s["barcodeTumour"].map(barcode16)
    with_snvs = set(mc3_snvs["barcode16"].astype(str))
    s = s[~s["barcode16"].isin(with_snvs)].drop_duplicates("barcode16")
    out = s.rename(columns={"name": "case"})[["case", "barcode16", "cancer_type"]]
    return out.sort_values("case").reset_index(drop=True)
