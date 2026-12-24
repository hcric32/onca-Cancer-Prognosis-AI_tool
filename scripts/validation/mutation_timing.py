"""Mutation-timing truth table: MutationTimeR on TCGA tumours Onca calls genome-doubled.

Independent of Onca's copy-number-only before/after-doubling labels. For every ASCAT QC-pass TCGA
tumour that Onca calls doubled and that has SNVs in the open MC3 public MAF, run MutationTimeR
(Gerstung et al., Nature 2020) on the tumour's PASS SNVs with its ASCAT allele-specific segments and
purity, one tumour at a time in a subprocess. Writes ONCA_DATA_DIR/validation/mutation_timing/
<case>.tsv per tumour and mutation_timing_summary.json. Resumable: a tumour with a result file is
skipped if its inputs are unchanged, so a stopped run continues where it ended (`split_todo`).

SNV rule: MC3 rows with Variant_Type == "SNP", FILTER == "PASS" and both t_ref_count and
t_alt_count present. Barcodes match on the first 16 characters (TCGA-XX-XXXX-01A).
"""

from __future__ import annotations

import argparse
import hashlib
import json
import logging
import os
import sys
import tempfile
import time
from collections.abc import Mapping, Sequence
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any

import pandas as pd

from onca.config import data_dir
from onca.errors import ToolError
from onca.reference.build import QC_PASS
from onca.tools.r_runner import run_rscript
from scripts.validation._common import raw_dir

log = logging.getLogger(__name__)

SNV_FILTER = "PASS"
MAF_COLUMNS = [
    "Tumor_Sample_Barcode",
    "Chromosome",
    "Start_Position",
    "Reference_Allele",
    "Tumor_Seq_Allele2",
    "Variant_Type",
    "t_ref_count",
    "t_alt_count",
    "FILTER",
]
SNV_COLUMNS = ["chr", "pos", "ref", "alt", "t_ref_count", "t_alt_count"]
R_SCRIPT = Path(__file__).with_name("mutation_timing.R")
R_TIMEOUT_S = 1800
CHUNK_ROWS = 250_000
LOG_EVERY = 25
# Summary entries that name tumours: written to the summary file, not printed.
NAME_LISTS = ("failures", "rerun_inputs_changed", "kept_without_input_record")
SEX = {"XX": "female", "XY": "male"}


def barcode16(barcode: str) -> str:
    return str(barcode)[:16]


def mc3_dir() -> Path:
    return data_dir() / "validation" / "mc3"


def timing_dir() -> Path:
    return data_dir() / "validation" / "mutation_timing"


def read_mc3(path: Path, chunk_rows: int = CHUNK_ROWS) -> pd.DataFrame:
    """PASS SNVs of the MC3 public MAF, read in chunks keeping only the needed columns.

    Returns barcode16, chr, pos, ref, alt, t_ref_count, t_alt_count (categoricals for the
    repetitive columns to keep the ~3M rows small).
    """
    parts: list[pd.DataFrame] = []
    reader = pd.read_csv(
        path,
        sep="\t",
        comment="#",
        usecols=MAF_COLUMNS,
        dtype=str,
        chunksize=chunk_rows,
        low_memory=True,
    )
    for chunk in reader:
        keep = (chunk["Variant_Type"] == "SNP") & (chunk["FILTER"] == SNV_FILTER)
        c = chunk[keep]
        counts = c[["t_ref_count", "t_alt_count"]].apply(pd.to_numeric, errors="coerce")
        c = c[counts.notna().all(axis=1)]
        counts = counts.loc[c.index]
        parts.append(
            pd.DataFrame(
                {
                    "barcode16": c["Tumor_Sample_Barcode"].str[:16].astype("category"),
                    "chr": c["Chromosome"].astype("category"),
                    "pos": c["Start_Position"].astype("int64"),
                    "ref": c["Reference_Allele"].astype("category"),
                    "alt": c["Tumor_Seq_Allele2"].astype("category"),
                    "t_ref_count": counts["t_ref_count"].astype("int32"),
                    "t_alt_count": counts["t_alt_count"].astype("int32"),
                }
            )
        )
    if not parts:
        return pd.DataFrame(
            columns=["barcode16", "chr", "pos", "ref", "alt", "t_ref_count", "t_alt_count"]
        )
    return pd.concat(parts, ignore_index=True)


def select_tumours(summary: pd.DataFrame, maf: pd.DataFrame, wgd_calls: pd.Series) -> pd.DataFrame:
    """ASCAT QC-pass tumours Onca calls doubled, matched to MC3 SNVs on the first 16 characters.

    `maf` needs Tumor_Sample_Barcode (or barcode16), Variant_Type (optional once reduced to SNVs),
    t_alt_count and t_ref_count. `wgd_calls` is indexed by ASCAT case name (True = doubled).
    """
    s = summary[summary["QC"].astype(str).str.strip() == QC_PASS].copy()
    s["barcode16"] = s["barcodeTumour"].map(barcode16)
    s = s[s["name"].map(wgd_calls).eq(True)]

    m = maf
    if "Variant_Type" in m.columns:
        m = m[m["Variant_Type"] == "SNP"]
    m = m[m["t_alt_count"].notna() & m["t_ref_count"].notna()]
    if "barcode16" in m.columns:
        codes = m["barcode16"].astype(str)
    else:
        codes = m["Tumor_Sample_Barcode"].map(barcode16)
    counts = codes.value_counts()
    s["n_snv"] = s["barcode16"].map(counts).fillna(0).astype(int)
    s = s[s["n_snv"] > 0]
    s = s.drop_duplicates("barcode16")
    keep = ["name", "barcode16", "purity", "ploidy", "cancer_type", "n_snv"]
    if "sex" in s.columns:
        keep.append("sex")
    return s[keep].sort_values("name").reset_index(drop=True)


def run_r(snv: Path, seg: Path, purity: float, sex: str, out: Path) -> None:
    run_rscript(R_SCRIPT, [str(snv), str(seg), f"{purity}", sex, str(out)], timeout_s=R_TIMEOUT_S)


def inputs_hash(rec: Any, t: pd.DataFrame | None, seg_file: Path, settings: Any) -> str:
    """SHA-256 of everything one tumour's timing depends on: its SNVs, segments file, purity,
    ploidy, sex, the settings and the R script (given in `settings`)."""
    h = hashlib.sha256()
    fields = {k: str(rec.get(k)) for k in ("name", "purity", "ploidy", "sex")}
    h.update(json.dumps([fields, settings], sort_keys=True).encode())
    h.update(seg_file.read_bytes() if seg_file.exists() else b"no segments file")
    if t is not None:
        h.update(t[SNV_COLUMNS].astype(str).to_csv(index=False).encode())
    return h.hexdigest()


def split_todo(
    selected: pd.DataFrame,
    groups: Mapping[str, pd.DataFrame],
    seg_dir: Path,
    out_dir: Path,
    settings: Any,
) -> tuple[list[Any], dict[str, Any]]:
    """(tumours to run, counts for the summary). A saved result is kept when the inputs recorded
    beside it (<case>.inputs) are today's. If they changed, it is set aside as <case>.tsv.old and
    the tumour is run again. A result with no record (made before 2026-12-24) cannot be checked:
    it is kept, and named in the summary."""
    todo: list[Any] = []
    kept = 0
    changed: list[str] = []
    unrecorded: list[str] = []
    for _, rec in selected.iterrows():
        name = str(rec["name"])
        out, record = out_dir / f"{name}.tsv", out_dir / f"{name}.inputs"
        if out.exists() and not record.exists():
            unrecorded.append(name)
            continue
        now = inputs_hash(
            rec, groups.get(str(rec["barcode16"])), seg_dir / f"{name}.segments.txt", settings
        )
        if out.exists():
            if record.read_text().strip() == now:
                kept += 1
                continue
            changed.append(name)
            out.replace(out_dir / f"{name}.tsv.old")
        # Recorded before the run: no result file can then exist without the inputs it was made of.
        record.write_text(now + "\n")
        todo.append(rec)
    if unrecorded:
        log.warning("%d saved results have no record of their inputs; kept", len(unrecorded))
    return todo, {
        "skipped_existing": kept + len(unrecorded),
        "rerun_inputs_changed": changed,
        "kept_without_input_record": unrecorded,
    }


def _segments_for_r(seg_file: Path, dest: Path) -> int:
    seg = pd.read_csv(seg_file, sep="\t")
    seg = seg[(seg["nMajor"] + seg["nMinor"]) > 0]  # homozygous deletions carry no SNVs
    out = pd.DataFrame(
        {
            "chr": seg["chr"].astype(str),
            "start": seg["startpos"],
            "end": seg["endpos"],
            "major": seg["nMajor"],
            "minor": seg["nMinor"],
        }
    )
    out.to_csv(dest, sep="\t", index=False)
    return len(out)


def _one(
    rec: Any, t: pd.DataFrame | None, seg_dir: Path, out: Path, work: Path
) -> tuple[str, str | None]:
    name = str(rec["name"])
    seg_file = seg_dir / f"{name}.segments.txt"
    if not seg_file.exists():
        return name, "no ASCAT segments file"
    if t is None or t.empty:
        return name, "no SNVs for this tumour"
    snv_path = work / f"{name}.snv.tsv"
    seg_path = work / f"{name}.seg.tsv"
    try:
        t[["chr", "pos", "ref", "alt", "t_ref_count", "t_alt_count"]].astype(
            {"chr": str, "ref": str, "alt": str}
        ).to_csv(snv_path, sep="\t", index=False)
        if _segments_for_r(seg_file, seg_path) == 0:
            return name, "no segments with copy number > 0"
        tmp = out.with_name(out.name + ".part")
        sex = SEX.get(str(rec.get("sex", "XX")), "female")
        run_r(snv_path, seg_path, float(rec["purity"]), sex, tmp)
        with tmp.open("rb") as fh:  # flush to disk so a crash cannot leave an empty result
            os.fsync(fh.fileno())
        tmp.replace(out)
    except ToolError as exc:
        return name, str(exc)[-300:]
    finally:
        snv_path.unlink(missing_ok=True)
        seg_path.unlink(missing_ok=True)
    return name, None


def run_all(
    selected: pd.DataFrame,
    snvs: pd.DataFrame,
    seg_dir: Path,
    out_dir: Path,
    workers: int = 1,
) -> dict[str, Any]:
    """Run MutationTimeR for each selected tumour without an up-to-date result file."""
    out_dir.mkdir(parents=True, exist_ok=True)
    # an interrupted run can leave empty or partial files; they are not results
    for stale in [*out_dir.glob("*.tsv.part"), *out_dir.glob("*.tsv")]:
        if stale.suffix == ".part" or stale.stat().st_size == 0:
            stale.unlink()
    started = time.time()
    keyed = snvs[snvs["barcode16"].astype(str).isin(set(selected["barcode16"].astype(str)))]
    groups = {str(k): g for k, g in keyed.groupby("barcode16", observed=True)}
    todo, resumed = split_todo(
        selected, groups, seg_dir, out_dir, {"r_script": R_SCRIPT.read_text()}
    )
    failures: dict[str, str] = {}
    done = 0
    with tempfile.TemporaryDirectory() as tmp, ThreadPoolExecutor(max_workers=workers) as pool:
        futures = [
            pool.submit(
                _one,
                rec,
                groups.get(str(rec["barcode16"])),
                seg_dir,
                out_dir / f"{rec['name']}.tsv",
                Path(tmp),
            )
            for rec in todo
        ]
        for i, fut in enumerate(as_completed(futures), 1):
            name, err = fut.result()
            if err is None:
                done += 1
            else:
                failures[name] = err
                log.warning("tumour %s failed: %s", name, err)
            if i % LOG_EVERY == 0:
                rate = (time.time() - started) / i
                print(
                    f"progress {i}/{len(todo)} ok={done} failed={len(failures)} {rate:.1f}s/tumour",
                    flush=True,
                )
    elapsed = time.time() - started
    existing = sorted(out_dir.glob("*.tsv"))
    with_timing = 0
    for f in existing:
        try:
            t = pd.read_csv(f, sep="\t", usecols=["time"])
        except (ValueError, pd.errors.EmptyDataError):
            continue
        with_timing += int(t["time"].notna().any())
    summary: dict[str, Any] = {
        "selected": len(selected),
        "run": done,
        "failed": len(failures),
        **resumed,
        "with_timing": with_timing,
        "result_files": len(existing),
        "elapsed_s": round(elapsed, 1),
        "failures": failures,
    }
    (out_dir / "mutation_timing_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    return summary


def wgd_calls_from_labels(path: Path) -> pd.Series:
    labels = pd.read_csv(path, sep="\t", usecols=["case", "wgd"])
    wgd = labels["wgd"].map({True: True, False: False, "True": True, "False": False})
    return pd.Series(wgd.to_numpy(), index=labels["case"].to_numpy())


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--maf", type=Path, default=mc3_dir() / "mc3.v0.2.8.PUBLIC.maf.gz")
    ap.add_argument("--labels", type=Path, default=data_dir() / "validation/evolution_labels.tsv")
    ap.add_argument("--out", type=Path, default=timing_dir())
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--limit", type=int, default=None, help="only the first N selected tumours")
    args = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO)

    snv_cache = args.maf.with_name("mc3_pass_snvs.parquet")
    if snv_cache.exists():
        snvs = pd.read_parquet(snv_cache)
    else:
        print("reading MC3 MAF (chunked)...", flush=True)
        snvs = read_mc3(args.maf)
        for col in ("barcode16", "chr", "ref", "alt"):
            snvs[col] = snvs[col].astype(str)
        snvs.to_parquet(snv_cache)
    print(f"MC3 PASS SNVs: {len(snvs)} in {snvs['barcode16'].nunique()} tumours", flush=True)

    summary = pd.read_csv(raw_dir() / "summary.tsv", sep="\t")
    selected = select_tumours(summary, snvs, wgd_calls_from_labels(args.labels))
    if args.limit is not None:
        selected = selected.head(args.limit)
    print(f"selected {len(selected)} tumours", flush=True)
    result = run_all(selected, snvs, raw_dir() / "segments", args.out, workers=args.workers)
    print(json.dumps({k: v for k, v in result.items() if k not in NAME_LISTS}), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
