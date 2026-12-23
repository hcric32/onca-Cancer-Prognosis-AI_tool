"""Turn a tumour's mutations and copy-number segments into PyClone-VI's input table."""

from __future__ import annotations

import numpy as np
import pandas as pd

from onca.ingest.mutations import MutationSet
from onca.models import TumourProfile

AUTOSOMES = {str(i) for i in range(1, 23)}
NORMAL_CN = 2
LOW_OVERLAP_FRACTION = 0.5

# The columns PyClone-VI reads.
PYCLONE_COLUMNS = [
    "mutation_id",
    "sample_id",
    "ref_counts",
    "alt_counts",
    "major_cn",
    "minor_cn",
    "normal_cn",
    "tumour_content",
]
TABLE_COLUMNS = [*PYCLONE_COLUMNS, "chromosome", "position"]


def _strip_chr(name: object) -> str:
    s = str(name).strip()
    return s[3:] if s.lower().startswith("chr") else s


def _join(
    snvs: pd.DataFrame, segs: pd.DataFrame, purity: float
) -> tuple[pd.DataFrame, int, int, int, int]:
    """Attach each eligible SNV to its segment.

    ``snvs`` has chr, pos, ref, alt, t_ref_count, t_alt_count; ``segs`` has chr, startpos,
    endpos, nMajor, nMinor. Returns the table and the counts: eligible SNVs, SNVs with no
    covering segment, SNVs in a segment whose major or minor copy number is missing, SNVs in a
    segment of total copy number 0."""
    s = snvs.copy()
    s["chr"] = s["chr"].astype(str).map(_strip_chr)
    s = s[
        s["chr"].isin(AUTOSOMES)
        & (s["ref"].astype(str).str.len() == 1)
        & (s["alt"].astype(str).str.len() == 1)
        & (s["t_alt_count"] > 0)
    ]
    n_eligible = len(s)
    g = segs.copy()
    g["chr"] = g["chr"].astype(str).map(_strip_chr)
    rows = []
    for chrom, part in s.groupby("chr", observed=True):
        gs = g[g["chr"] == chrom].sort_values("startpos")
        if gs.empty:
            continue
        idx = np.searchsorted(gs["startpos"].to_numpy(), part["pos"].to_numpy(), side="right") - 1
        ok = idx >= 0
        hit = gs.iloc[np.clip(idx, 0, None)]
        ok &= part["pos"].to_numpy() <= hit["endpos"].to_numpy()
        p = part[ok].copy()
        h = hit[ok]
        p["major_cn"] = h["nMajor"].to_numpy()
        p["minor_cn"] = h["nMinor"].to_numpy()
        rows.append(p)
    if not rows:
        return pd.DataFrame(columns=TABLE_COLUMNS), n_eligible, n_eligible, 0, 0
    m = pd.concat(rows)
    n_no_segment = n_eligible - len(m)
    m = m.dropna(subset=["major_cn", "minor_cn"])
    n_no_alleles = n_eligible - n_no_segment - len(m)
    nonzero = (m["major_cn"] + m["minor_cn"]) >= 1
    n_zero = int((~nonzero).sum())
    m = m[nonzero]
    table = pd.DataFrame(
        {
            "mutation_id": m["chr"] + ":" + m["pos"].astype(str) + ":" + m["ref"].astype(str)
            + ">" + m["alt"].astype(str),
            "sample_id": "t",
            "ref_counts": m["t_ref_count"].astype(int),
            "alt_counts": m["t_alt_count"].astype(int),
            "major_cn": m["major_cn"].astype(int),
            "minor_cn": m["minor_cn"].astype(int),
            "normal_cn": NORMAL_CN,
            "tumour_content": purity,
            "chromosome": m["chr"],
            "position": m["pos"].astype(int),
        }
    ).drop_duplicates("mutation_id")  # fmt: skip
    return table.reset_index(drop=True), n_eligible, n_no_segment, n_no_alleles, n_zero


def pyclone_table(snvs: pd.DataFrame, segs: pd.DataFrame, purity: float) -> pd.DataFrame:
    """The clone-test entry point: frames in the clone-test column names, PyClone-VI columns out."""
    table, *_ = _join(snvs, segs, purity)
    return table[PYCLONE_COLUMNS]


def join_with_overlap(
    ms: MutationSet, profile: TumourProfile, purity: float | None = None
) -> tuple[pd.DataFrame, list[str], float | None]:
    """Join a tumour's SNVs to its copy-number segments for PyClone-VI.

    ``purity`` defaults to the profile's. SNVs in segments without major and minor copy number
    are dropped and counted: guessing the alleles can turn a clonal tumour into a subclonal
    one. Chromosome names are compared without a
    ``chr`` prefix. Returns the table (PyClone-VI's columns plus chromosome and position) and
    the notes (dropped counts and the low-overlap note) and the share of eligible SNVs that fall
    inside a segment (None when there are no SNVs)."""
    p = purity if purity is not None else profile.purity
    snvs = pd.DataFrame(
        {
            "chr": [v.chromosome for v in ms.snvs],
            "pos": [v.position for v in ms.snvs],
            "ref": [v.ref for v in ms.snvs],
            "alt": [v.alt for v in ms.snvs],
            "t_ref_count": [v.ref_count for v in ms.snvs],
            "t_alt_count": [v.alt_count for v in ms.snvs],
        }
    )
    segs = pd.DataFrame(
        {
            "chr": [s.chromosome for s in profile.segments],
            "startpos": [s.start for s in profile.segments],
            "endpos": [s.end for s in profile.segments],
            "nMajor": [
                round(s.major_cn) if s.major_cn is not None else float("nan")
                for s in profile.segments
            ],
            "nMinor": [
                round(s.minor_cn) if s.minor_cn is not None else float("nan")
                for s in profile.segments
            ],
        }
    )
    if snvs.empty:
        return pd.DataFrame(columns=TABLE_COLUMNS), [], None
    table, n_eligible, n_no_segment, n_no_alleles, n_zero = _join(
        snvs, segs, float("nan") if p is None else p
    )
    notes: list[str] = []
    if n_no_segment:
        noun = "SNV" if n_no_segment == 1 else "SNVs"
        notes.append(f"Dropped {n_no_segment} {noun}: not inside any copy-number segment.")
    if n_no_alleles:
        noun = "SNV" if n_no_alleles == 1 else "SNVs"
        notes.append(
            f"Dropped {n_no_alleles} {noun}: their segment has no major and minor copy number."
        )
    if n_zero:
        noun = "SNV" if n_zero == 1 else "SNVs"
        notes.append(f"Dropped {n_zero} {noun}: inside a segment with total copy number 0.")
    in_segment = n_eligible - n_no_segment
    overlap = in_segment / n_eligible if n_eligible else None
    if overlap is not None and overlap < LOW_OVERLAP_FRACTION:
        pct = round(100 * overlap)
        notes.append(
            f"Only {pct}% of SNVs fall inside the copy-number segments; check that both files "
            "are from the same tumour and genome build."
        )
    return table, notes, overlap


def join_segments(
    ms: MutationSet, profile: TumourProfile, purity: float | None = None
) -> tuple[pd.DataFrame, list[str]]:
    """``join_with_overlap`` without the overlap share: the table and the notes."""
    table, notes, _ = join_with_overlap(ms, profile, purity)
    return table, notes


def nrpcc(table: pd.DataFrame, purity: float, ploidy: float) -> float:
    """Reads per tumour chromosome copy: depth x purity / (purity x ploidy + 2 (1 - purity))."""
    depth = float((table["alt_counts"] + table["ref_counts"]).median())
    return depth * purity / (purity * ploidy + 2 * (1 - purity))
