"""Independent recount of wGII and the major copy-number fraction from ABSOLUTE.

Written from the papers' definitions only; imports nothing from the project.
Only ABSOLUTE's clonal modal copy numbers are used (subclonal columns ignored).

Definitions
-----------
wGII (Burrell et al. 2013): for each autosome, the share of its usable length
(segments with a non-missing total copy number) whose total copy number differs
from the tumour's baseline ploidy; the result is the unweighted mean over the
autosomes that have usable length. Baseline = Python ``round(ploidy)``, which
rounds halves to even (2.5 -> 2, 3.5 -> 4). This rounding choice is ours; the
definition only requires an integer baseline.

Major-CN fraction (Bielski et al. 2018): major = max(hscn1, hscn2); the share
of usable autosomal length (both allele values present) with major >= 2.

Both return None when no usable autosomal length remains.
"""

from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

AUTOSOMES = [str(i) for i in range(1, 23)]

OUT_COLUMNS = [
    "patient",
    "sample",
    "absolute_ploidy",
    "absolute_purity",
    "genome_doublings",
    "wgii_burrell",
    "major_cn_fraction",
    "wgii_burrell_rescaled",
    "major_cn_fraction_rescaled",
]


def normalise_chrom(value: object) -> str:
    """Map '1.0', 'chr1', '23.0', 'X' ... to '1'..'22', 'X', 'Y' or the raw string."""
    s = str(value).strip()
    if s.lower().startswith("chr"):
        s = s[3:]
    try:
        f = float(s)
    except ValueError:
        return s.upper()
    if f != int(f):
        return s
    n = int(f)
    if n == 23:
        return "X"
    if n == 24:
        return "Y"
    return str(n)


def _autosomal(segs: pd.DataFrame) -> pd.DataFrame:
    if len(segs) == 0:
        return segs
    chrom = segs["chrom"].map(normalise_chrom)
    keep = chrom.isin(AUTOSOMES)
    return segs.loc[keep].assign(chrom=chrom[keep])


def wgii_burrell(segs: pd.DataFrame, ploidy: float) -> float | None:
    """Burrell 2013 wGII; baseline is round(ploidy), half to even."""
    if ploidy is None or pd.isna(ploidy):
        return None
    baseline = round(float(ploidy))
    a = _autosomal(segs)
    if len(a) == 0:
        return None
    a = a.loc[a["total"].notna() & a["length"].notna()]
    shares = []
    for _, g in a.groupby("chrom"):
        total_len = float(g["length"].sum())
        if total_len <= 0:
            continue
        altered = float(g.loc[g["total"] != baseline, "length"].sum())
        shares.append(altered / total_len)
    if not shares:
        return None
    return float(sum(shares) / len(shares))


def major_cn_fraction(segs: pd.DataFrame) -> float | None:
    """Bielski 2018: length share of autosomes with max(hscn1, hscn2) >= 2."""
    a = _autosomal(segs)
    if len(a) == 0:
        return None
    a = a.loc[a["hscn1"].notna() & a["hscn2"].notna() & a["length"].notna()]
    total_len = float(a["length"].sum())
    if total_len <= 0:
        return None
    major = np.maximum(a["hscn1"], a["hscn2"])
    return float(a.loc[major >= 2, "length"].sum()) / total_len


def rescale(segs: pd.DataFrame, factor: float) -> pd.DataFrame:
    """Scale allele copy numbers by factor, round half to even; total = sum."""
    out = segs.copy()
    out["hscn1"] = np.round(segs["hscn1"].astype(float) * factor)
    out["hscn2"] = np.round(segs["hscn2"].astype(float) * factor)
    out["total"] = out["hscn1"] + out["hscn2"]
    return out


def choose_samples(tables: pd.DataFrame) -> pd.DataFrame:
    """One primary-tumour (-01) called sample per patient, first by sorted id."""
    t = tables.loc[tables["call status"] == "called"].copy()
    t["array"] = t["array"].astype(str)
    t = t.loc[t["array"].str[13:15] == "01"].sort_values("array", kind="stable")
    t["patient"] = t["array"].str[:12]
    t = t.drop_duplicates("patient", keep="first")
    return pd.DataFrame(
        {
            "patient": t["patient"].to_numpy(),
            "sample": t["array"].to_numpy(),
            "absolute_ploidy": pd.to_numeric(t["ploidy"], errors="coerce").to_numpy(),
            "absolute_purity": pd.to_numeric(t["purity"], errors="coerce").to_numpy(),
            "genome_doublings": pd.to_numeric(t["Genome doublings"], errors="coerce").to_numpy(),
        }
    ).reset_index(drop=True)


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def _load_segments(path: Path, wanted: set[str]) -> dict[str, pd.DataFrame]:
    cols = ["Sample", "Chromosome", "Length", "Modal_HSCN_1", "Modal_HSCN_2", "Modal_Total_CN"]
    parts = []
    for chunk in pd.read_csv(path, sep="\t", usecols=cols, chunksize=500_000, low_memory=False):
        chunk = chunk.loc[chunk["Sample"].isin(wanted)]
        if len(chunk):
            parts.append(chunk)
    if not parts:
        return {}
    df = pd.concat(parts, ignore_index=True).rename(
        columns={
            "Sample": "sample",
            "Chromosome": "chrom",
            "Length": "length",
            "Modal_HSCN_1": "hscn1",
            "Modal_HSCN_2": "hscn2",
            "Modal_Total_CN": "total",
        }
    )
    for c in ("length", "hscn1", "hscn2", "total"):
        df[c] = pd.to_numeric(df[c], errors="coerce")
    return {str(k): g.reset_index(drop=True) for k, g in df.groupby("sample")}


def build_table(segments: Path, tables: Path, ascat_ploidy: Path | None) -> pd.DataFrame:
    chosen = choose_samples(pd.read_csv(tables, sep="\t", low_memory=False))
    by_sample = _load_segments(segments, set(chosen["sample"]))
    ascat: dict[str, float] = {}
    if ascat_ploidy is not None:
        a = pd.read_csv(ascat_ploidy, sep="\t")
        pairs = zip(a["patient"], a["ascat_ploidy"], strict=True)
        ascat = {str(p): float(v) for p, v in pairs if pd.notna(v)}
    rows = []
    for rec in chosen.to_dict("records"):
        seg = by_sample.get(rec["sample"])
        if seg is None:
            continue
        ploidy = rec["absolute_ploidy"]
        rec["wgii_burrell"] = wgii_burrell(seg, ploidy)
        rec["major_cn_fraction"] = major_cn_fraction(seg)
        rec["wgii_burrell_rescaled"] = None
        rec["major_cn_fraction_rescaled"] = None
        target = ascat.get(rec["patient"])
        if target is not None and pd.notna(ploidy) and ploidy > 0:
            rs = rescale(seg, target / ploidy)
            rec["wgii_burrell_rescaled"] = wgii_burrell(rs, target)
            rec["major_cn_fraction_rescaled"] = major_cn_fraction(rs)
        rows.append(rec)
    return pd.DataFrame(rows, columns=OUT_COLUMNS)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Independent ABSOLUTE recount.")
    ap.add_argument("--segments", type=Path, required=True)
    ap.add_argument("--tables", type=Path, required=True)
    ap.add_argument("--ascat-ploidy", type=Path, default=None)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args(argv)
    ascat = args.ascat_ploidy
    if ascat is not None and not ascat.exists():
        ap.error(f"--ascat-ploidy file not found: {ascat}")
    out = build_table(args.segments, args.tables, ascat)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.out, sep="\t", index=False)
    meta = {
        "date": dt.date.today().isoformat(),
        "rows": len(out),
        "inputs_sha256": {
            "segments": _sha256(args.segments),
            "tables": _sha256(args.tables),
            "ascat_ploidy": _sha256(ascat) if ascat else None,
        },
    }
    args.out.with_suffix(".meta.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(f"wrote {len(out)} rows to {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
