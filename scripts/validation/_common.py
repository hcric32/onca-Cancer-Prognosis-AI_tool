"""Shared loaders for the validation investigation scripts (code only; no data in the repo).

Every input is read from ONCA_DATA_DIR (default ~/onca-data), exactly as the reference-marked
concordance tests read them: the built reference (values.parquet), the raw ASCAT release and the
TCGA PanCanAtlas files from `onca validation fetch`. Results are printed, never written.
"""

from __future__ import annotations

import argparse
from collections.abc import Sequence
from pathlib import Path

import numpy as np
import pandas as pd

from onca.annotation import gene_panel, gistic_symbol_matches
from onca.config import data_dir
from onca.genome import GenomeBuild
from onca.reference.pancanatlas import (
    is_primary,
    patient_barcode,
    read_absolute,
    read_gistic_thresholded,
)
from onca.reference.store import ReferenceStore

GENE_PREFIX = "gene_cn.state."
ARM_PREFIX = "aneuploidy.arm_call."


def raw_dir() -> Path:
    return data_dir() / "reference" / "raw" / "ascat_tcga_hg19"


def pancan_dir() -> Path:
    return data_dir() / "validation" / "pancanatlas"


def parser(description: str | None) -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(description=description)
    ap.add_argument(
        "--reference",
        type=Path,
        default=data_dir() / "reference" / "ascat_tcga_hg19",
        help="built reference directory (default: ONCA_DATA_DIR/reference/ascat_tcga_hg19)",
    )
    return ap


def reference_values(reference: Path) -> pd.DataFrame:
    return ReferenceStore.load(reference, all_features=True).values


def scalars(values: pd.DataFrame) -> pd.DataFrame:
    """Scalar features, one row per reference case."""
    mask = ~values["feature"].str.startswith((ARM_PREFIX, GENE_PREFIX))
    return values[mask].pivot_table(index="case", columns="feature", values="value")


def ascat_summary() -> pd.DataFrame:
    return pd.read_csv(raw_dir() / "summary.tsv", sep="\t")


def case_to_patient(summary: pd.DataFrame) -> pd.Series:
    """Reference case name -> patient barcode, primary (01) tumours only, first per patient
    (the join used by tests/concordance/test_pancanatlas_concordance.py)."""
    s = summary[["name", "barcodeTumour"]]
    s = s[s["barcodeTumour"].map(is_primary)]
    s = s.assign(patient=s["barcodeTumour"].map(patient_barcode))
    s = s.sort_values("barcodeTumour").drop_duplicates("patient")
    return s.set_index("name")["patient"]


def by_patient(frame: pd.DataFrame, c2p: pd.Series) -> pd.DataFrame:
    shared = frame.index.intersection(c2p.index)
    out = frame.loc[shared]
    out.index = pd.Index(c2p.loc[shared].to_numpy())
    return out


def absolute() -> pd.DataFrame:
    return read_absolute(pancan_dir() / "TCGA_mastercalls.abs_tables_JSedit.fixed.txt")


def gene_pairs(values: pd.DataFrame, c2p: pd.Series, legacy_join: bool) -> pd.DataFrame:
    """(patient, gene, onca, gistic) pairs present in both Onca gene_cn and GISTIC.

    `legacy_join` reproduces the 2026-09-25 join on panel symbols only, which dropped the 22
    panel genes whose GISTIC (2015-era) symbol differs; the default maps them through the
    panel meta's Entrez-ID matches, as the concordance test does since 2026-10-01.
    """
    genes = {g.gene for g in gene_panel(GenomeBuild.GRCH37)}
    to_gistic = {} if legacy_join else gistic_symbol_matches()
    from_gistic = {to_gistic[g]: g for g in genes if g in to_gistic}
    gistic = read_gistic_thresholded(
        pancan_dir() / "all_thresholded.by_genes_whitelisted.tsv",
        genes={to_gistic.get(g, g) for g in genes},
    )
    gistic.index = pd.Index([from_gistic.get(s, s) for s in gistic.index])
    theirs = gistic.stack().reset_index()
    theirs.columns = pd.Index(["gene", "patient", "gistic"])
    rows = values[values["feature"].str.startswith(GENE_PREFIX)]
    rows = rows[rows["case"].isin(c2p.index)]
    ours = pd.DataFrame(
        {
            "case": rows["case"].to_numpy(),
            "patient": rows["case"].map(c2p).to_numpy(),
            "gene": rows["feature"].str.removeprefix(GENE_PREFIX).to_numpy(),
            "onca": rows["value"].astype(int).to_numpy(),
        }
    )
    return ours.merge(theirs, on=["patient", "gene"], how="inner")


def kappa(
    a: Sequence[object] | pd.Series | np.ndarray, b: Sequence[object] | pd.Series | np.ndarray
) -> float:
    """Cohen's kappa (vectorised; same definition as tests/concordance/metrics.cohen_kappa)."""
    x, y = np.asarray(a), np.asarray(b)
    po = float((x == y).mean())
    pe = sum(float((x == c).mean()) * float((y == c).mean()) for c in np.union1d(x, y))
    return (po - pe) / (1 - pe) if pe < 1 else float("nan")


def pearson(a: pd.Series, b: pd.Series) -> float:
    return float(np.corrcoef(a.to_numpy(dtype=float), b.to_numpy(dtype=float))[0, 1])
