"""Parsers for TCGA PanCanAtlas validation files (Taylor 2018, ABSOLUTE, GISTIC2)."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from onca.annotation import TAYLOR_ARMS
from onca.config import data_dir

THORSSON_TABLE = data_dir() / "validation" / "thorsson_2018_table_s1.xlsx"
THORSSON_SHA256 = "86fd9fc2b1eacbb8f24a6a382464b33f65d5be727beb4a177780eb4a3dc609c1"


def patient_barcode(sample: str) -> str:
    return sample[:12]


def is_primary(sample: str) -> bool:
    return sample[13:15] == "01"


def _first_per_patient(df: pd.DataFrame, id_col: str) -> pd.DataFrame:
    df = df[df[id_col].map(is_primary)].copy()
    df["patient"] = df[id_col].map(patient_barcode)
    return df.sort_values(id_col).drop_duplicates("patient").set_index("patient")


def read_taylor(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", lineterminator="\r", dtype=str, keep_default_na=False)
    df = df[df["Sample"].str.len() > 0]
    df.columns = [c.split(" (")[-1].rstrip(")") if "(" in c else c for c in df.columns]
    df = _first_per_patient(df, "Sample")
    out = pd.DataFrame(index=df.index)
    out["cancer_type"] = df["Type"]
    out["aneuploidy_score"] = pd.to_numeric(df["Aneuploidy Score"], errors="coerce")
    for arm in TAYLOR_ARMS:
        out[arm] = pd.to_numeric(df[arm], errors="coerce")
    return out


def read_absolute(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t")
    df = df[df["call status"] == "called"]
    df = _first_per_patient(df, "array")
    return pd.DataFrame(
        {
            "ploidy": df["ploidy"].astype(float),
            "genome_doublings": df["Genome doublings"].astype(float),
            "purity": df["purity"].astype(float),
        }
    )


def read_gistic_thresholded(
    path: Path, genes: set[str] | None = None, chunksize: int = 2000
) -> pd.DataFrame:
    header = pd.read_csv(path, sep="\t", nrows=0).columns.tolist()
    samples = sorted(c for c in header[3:] if is_primary(c))
    keep: dict[str, str] = {}
    for s in samples:
        keep.setdefault(patient_barcode(s), s)
    cols = ["Gene Symbol", *keep.values()]
    parts = []
    for chunk in pd.read_csv(
        path,
        sep="\t",
        usecols=cols,
        chunksize=chunksize,
        dtype={c: "int8" for c in keep.values()},
    ):
        if genes is not None:
            chunk = chunk[chunk["Gene Symbol"].isin(genes)]
        parts.append(chunk)
    df = pd.concat(parts).drop_duplicates("Gene Symbol").set_index("Gene Symbol")
    df.columns = [patient_barcode(c) for c in df.columns]
    return df


def read_thorsson(path: Path) -> pd.Series:
    """Thorsson 2018 Table S1 (sheet PanImmune_MS): fraction altered per participant."""
    df = pd.read_excel(
        path,
        sheet_name="PanImmune_MS",
        usecols=["TCGA Participant Barcode", "Fraction Altered"],
        dtype=object,
        keep_default_na=False,
    )
    df["Fraction Altered"] = pd.to_numeric(df["Fraction Altered"], errors="coerce")
    df = df.dropna(subset=["Fraction Altered"])
    barcodes = df["TCGA Participant Barcode"].astype(str)
    dup = barcodes[barcodes.duplicated()].unique().tolist()
    if dup:
        raise ValueError(f"duplicate participant barcodes in Thorsson table: {dup[:5]}")
    return pd.Series(
        df["Fraction Altered"].astype(float).to_numpy(),
        index=pd.Index(barcodes.to_numpy(), name="patient"),
        name="fraction_altered",
    )


def read_cbioportal_fga(path: Path) -> pd.Series:
    """cBioPortal FRACTION_GENOME_ALTERED, primary samples, first per patient."""
    df = pd.read_csv(path, sep="	", dtype={"sample_id": str})
    df = df.dropna(subset=["fraction_genome_altered"])
    values = pd.to_numeric(df["fraction_genome_altered"], errors="raise").astype(float)
    bad = df.loc[~np.isfinite(values), "sample_id"].tolist()
    if bad:
        raise ValueError(f"non-finite fraction_genome_altered in cBioPortal table: {bad[:5]}")
    df = _first_per_patient(df, "sample_id")
    return df["fraction_genome_altered"].astype(float).rename("fraction_genome_altered")
