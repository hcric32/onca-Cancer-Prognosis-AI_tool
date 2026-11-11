"""Independent recount of focal amplification / deep-deletion regions from ABSOLUTE.

Written from the definition below only; imports nothing from ``onca``.

Definition
----------
* Per tumour, using ABSOLUTE clonal ``Modal_Total_CN`` (subclonal columns unused),
  autosomes 1-22 only. Positions are 1-based inclusive.
* A segment is *amplified* when total CN >= 2.0 x the tumour's ABSOLUTE ploidy;
  *deep-deleted* when total CN < 0.5.
* A *region* is a run of segments of the same kind on one chromosome, sorted by
  start. The next segment of that kind joins the current run only if nothing lies
  between them except an unmeasured gap of at most 100 000 bp
  (``gap = next.start - current.end - 1``) that does not cross the centromere.
  Any other segment in between (including one with a missing total CN), a longer
  gap, the centromere or a change of kind starts a new run.
* Centromere: a gap ``gap_start..gap_end`` crosses it when ``gap_start < q_start``
  and ``gap_end > p_end``, where ``p_end`` is the ``end`` of the chromosome's ``p``
  row and ``q_start`` the ``start`` of its ``q`` row in ``arms_GRCh37.tsv``. For
  chromosomes with no ``p`` row (13, 14, 15, 21, 22) the UCSC hg19 acen bands
  ``(acen_start, first_q_base)`` 13 (16 300 000, 19 500 001), 14 (16 100 000,
  19 100 001), 15 (15 800 000, 20 700 001), 21 (10 900 000, 14 300 001),
  22 (12 200 000, 17 900 001) are used, with ``mid = (acen_start + first_q_base)
  // 2``, ``p_end = mid - 1``, ``q_start = mid + 1``.
* Region value: highest total CN for amplification, lowest for deep deletion.
* A third kind, ``homdel_flag``: the same run rule applied to segments with ABSOLUTE
  ``Homozygous_deletion == 1`` (CN is irrelevant to membership; a segment whose flag
  is not 1 or is missing breaks the run). Its value is the lowest total CN in the
  run (NaN-safe; NaN when every CN in the run is missing).

Our own interpretation choices (not in the definition above)
------------------------------------------------------------
* A tumour whose ABSOLUTE ploidy is missing or <= 0 produces no amplification
  regions; deep deletion and homdel_flag are still computed.
* An empty gap (``gap <= 0``: abutting or overlapping segments) never crosses the
  centromere, since nothing unmeasured lies between them.
"""

from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

AUTOSOMES = {str(i) for i in range(1, 23)}
MAX_GAP = 100_000
AMP_FACTOR = 2.0
DEEP_DEL_BELOW = 0.5
# (acen_start, first_q_base) for chromosomes with no p row in the arms table.
ACROCENTRIC_ACEN = {
    "13": (16_300_000, 19_500_001),
    "14": (16_100_000, 19_100_001),
    "15": (15_800_000, 20_700_001),
    "21": (10_900_000, 14_300_001),
    "22": (12_200_000, 17_900_001),
}

REGION_COLUMNS = ["patient", "sample", "type", "chromosome", "start", "end", "value"]
SAMPLE_COLUMNS = ["patient", "sample", "absolute_ploidy", "absolute_purity", "genome_doublings"]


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


def centromere_bounds(arms: pd.DataFrame) -> dict[str, tuple[int, int]]:
    """Per autosome: (p_end, q_start) from the arms table, acen midpoints for acrocentrics."""
    chrom = arms["chromosome"].map(normalise_chrom)
    out: dict[str, tuple[int, int]] = {}
    for ch in sorted(AUTOSOMES, key=int):
        rows = arms.loc[chrom == ch]
        p = rows.loc[rows["arm"] == "p"]
        q = rows.loc[rows["arm"] == "q"]
        if len(p) and len(q):
            out[ch] = (int(p["end"].iloc[0]), int(q["start"].iloc[0]))
        elif ch in ACROCENTRIC_ACEN:
            a, b = ACROCENTRIC_ACEN[ch]
            mid = (a + b) // 2
            out[ch] = (mid - 1, mid + 1)
        else:
            raise ValueError(f"no centromere bounds for chromosome {ch}")
    return out


def _runs(
    chrom: str,
    kind: str,
    start: np.ndarray,
    end: np.ndarray,
    total: np.ndarray,
    member: np.ndarray,
    bounds: tuple[int, int],
) -> list[dict]:
    """Build runs over one chromosome's sorted segments; non-members break runs."""
    p_end, q_start = bounds
    regions: list[dict] = []
    cur: dict | None = None

    def close(run: dict | None) -> None:
        if run is None:
            return
        vals = np.array(run["vals"], dtype=float)
        vals = vals[~np.isnan(vals)]
        if len(vals) == 0:
            value = float("nan")
        elif kind == "amplification":
            value = float(vals.max())
        else:
            value = float(vals.min())
        regions.append(
            {
                "type": kind,
                "chromosome": chrom,
                "start": run["start"],
                "end": run["end"],
                "value": value,
            }
        )

    for i in range(len(start)):
        if not member[i]:
            close(cur)
            cur = None
            continue
        s, e, v = int(start[i]), int(end[i]), float(total[i])
        if cur is not None:
            gap = s - cur["end"] - 1
            gap_start, gap_end = cur["end"] + 1, s - 1
            crosses = gap > 0 and gap_start < q_start and gap_end > p_end
            if gap <= MAX_GAP and not crosses:
                cur["end"] = max(cur["end"], e)
                cur["vals"].append(v)
                continue
            close(cur)
        cur = {"start": s, "end": e, "vals": [v]}
    close(cur)
    return regions


def recount_regions(segs: pd.DataFrame, ploidy: float, arms: pd.DataFrame) -> list[dict]:
    """Regions for one tumour.

    ``segs`` needs columns chrom, start, end, total and (optionally) homdel.
    """
    if len(segs) == 0:
        return []
    bounds = centromere_bounds(arms)
    df = segs.copy()
    df["chrom"] = df["chrom"].map(normalise_chrom)
    df = df.loc[df["chrom"].isin(AUTOSOMES)]
    if "homdel" not in df:
        df["homdel"] = 0
    ploidy_ok = ploidy is not None and not pd.isna(ploidy) and float(ploidy) > 0
    out: list[dict] = []
    for ch in sorted(df["chrom"].unique(), key=int):
        g = df.loc[df["chrom"] == ch].sort_values(["start", "end"], kind="stable")
        start = g["start"].to_numpy(dtype=float)
        end = g["end"].to_numpy(dtype=float)
        total = pd.to_numeric(g["total"], errors="coerce").to_numpy(dtype=float)
        flag = pd.to_numeric(g["homdel"], errors="coerce").to_numpy(dtype=float)
        has_cn = ~np.isnan(total)
        members = {
            "amplification": (
                has_cn & (total >= AMP_FACTOR * float(ploidy))
                if ploidy_ok
                else np.zeros(len(g), dtype=bool)
            ),
            "deep_deletion": has_cn & (total < DEEP_DEL_BELOW),
            "homdel_flag": flag == 1,
        }
        for kind, member in members.items():
            out.extend(_runs(ch, kind, start, end, total, member, bounds[ch]))
    return out


def _load_segments(path: Path, wanted: set[str]) -> dict[str, pd.DataFrame]:
    cols = ["Sample", "Chromosome", "Start", "End", "Modal_Total_CN", "Homozygous_deletion"]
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
            "Start": "start",
            "End": "end",
            "Modal_Total_CN": "total",
            "Homozygous_deletion": "homdel",
        }
    )
    for c in ("start", "end", "total", "homdel"):
        df[c] = pd.to_numeric(df[c], errors="coerce")
    return {str(k): g.reset_index(drop=True) for k, g in df.groupby("sample")}


def build_sample_table(segments: Path, tables: Path, arms: Path) -> pd.DataFrame:
    """Every chosen sample (including those with no regions)."""
    del segments, arms
    chosen = choose_samples(pd.read_csv(tables, sep="\t", low_memory=False))
    return chosen[SAMPLE_COLUMNS].reset_index(drop=True)


def build_region_table(segments: Path, tables: Path, arms: Path) -> pd.DataFrame:
    chosen = choose_samples(pd.read_csv(tables, sep="\t", low_memory=False))
    by_sample = _load_segments(segments, set(chosen["sample"]))
    arms_df = pd.read_csv(arms, sep="\t", comment="#")
    rows = []
    for rec in chosen.to_dict("records"):
        seg = by_sample.get(rec["sample"])
        if seg is None:
            continue
        for r in recount_regions(seg, rec["absolute_ploidy"], arms_df):
            rows.append({"patient": rec["patient"], "sample": rec["sample"], **r})
    return pd.DataFrame(rows, columns=REGION_COLUMNS)


def main(argv: list[str] | None = None) -> int:
    base = Path(os.environ.get("ONCA_DATA_DIR", Path.home() / "onca-data")).expanduser()
    pan = base / "validation" / "pancanatlas"
    ap = argparse.ArgumentParser(description="Independent ABSOLUTE region recount.")
    ap.add_argument("--segments", type=Path, default=pan / "TCGA_mastercalls.abs_segtabs.fixed.txt")
    ap.add_argument(
        "--tables", type=Path, default=pan / "TCGA_mastercalls.abs_tables_JSedit.fixed.txt"
    )
    ap.add_argument(
        "--arms",
        type=Path,
        default=Path(__file__).resolve().parents[2] / "src" / "onca" / "data" / "arms_GRCh37.tsv",
    )
    ap.add_argument("--out", type=Path, default=base / "validation" / "absolute_regions.tsv")
    args = ap.parse_args(argv)
    regions = build_region_table(args.segments, args.tables, args.arms)
    samples = build_sample_table(args.segments, args.tables, args.arms)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    regions.to_csv(args.out, sep="\t", index=False)
    sample_path = args.out.with_name("absolute_region_samples.tsv")
    samples.to_csv(sample_path, sep="\t", index=False)
    meta = {
        "date": dt.date.today().isoformat(),
        "regions": len(regions),
        "samples": len(samples),
        "inputs_sha256": {
            "segments": _sha256(args.segments),
            "tables": _sha256(args.tables),
            "arms": _sha256(args.arms),
        },
    }
    args.out.with_suffix(".meta.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(f"wrote {len(regions)} regions for {len(samples)} samples to {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
