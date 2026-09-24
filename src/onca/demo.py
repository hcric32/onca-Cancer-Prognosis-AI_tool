"""A public TCGA tumour so new users see a full analysis immediately (spec §6.11)."""

from __future__ import annotations

from pathlib import Path
from typing import cast

import pandas as pd

from onca.errors import InputError
from onca.genome import GenomeBuild
from onca.ingest.formats import load_profile
from onca.models import TumourProfile

DEMO_CANCER_TYPE = "BRCA"


def pick_demo_case(summary: pd.DataFrame) -> str:
    """Select the alphabetically first BRCA case with QC == Pass and WGD == 1 or 1+.

    Handles WGD column that may be strings ('0', '1', '1+') or ints.
    """
    # Handle WGD column that may contain string values like '1+' or ints like 1
    # Use str conversion and startswith check to match '1' and '1+'
    pool = summary[
        (summary["cancer_type"] == DEMO_CANCER_TYPE)
        & (summary["QC"] == "Pass")
        & (summary["WGD"].astype(str).str.startswith("1"))
    ]
    if pool.empty:
        raise InputError(
            f"No {DEMO_CANCER_TYPE} tumour in the downloaded reference release passes QC with "
            "whole-genome doubling, so the demo cannot run. The release may be incomplete or "
            "corrupted; re-run `onca reference fetch`."
        )
    return str(sorted(pool["name"])[0])


def demo_profile(raw_dir: Path) -> tuple[TumourProfile, str]:
    """Load the demo tumour profile and its cancer type."""
    summary = pd.read_csv(raw_dir / "summary.tsv", sep="\t")
    name = pick_demo_case(summary)
    rec = summary.set_index("name").loc[name]
    profile = load_profile(
        raw_dir / "segments" / f"{name}.segments.txt",
        GenomeBuild.GRCH37,
        purity=float(cast(str, rec["purity"])),
        ploidy=float(cast(str, rec["ploidy"])),
    )
    return profile, DEMO_CANCER_TYPE
