"""Pooled mutation-timing truth table (PCAWG-style), the pass checks 1-2 are judged on.

Same tumours and SNV rule as scripts/validation/mutation_timing.py (imported, not copied), but the
SNVs are POOLED before timing, as PCAWG does (gerstung-lab/PCAWG-11, computeWgdParamDeam):
  * WGD time: all clonal SNVs inside the tumour's registry `timing_wgd_state` (2:2) segments form
    one pool, timed once as one segment of that state.
  * Arm time: the SNVs of an arm's dominant-state segments form one pool per arm, timed once as
    one segment of that state. Dominant state, coverage and the "mixed state" rule are those of
    timing_check.py (registry arm_state_dominant_fraction, timing_min_arm_coverage), on Onca's
    GRCh37 arm boundaries. Only states whose major copy number is in the registry's
    timing_gain_column_by_major are timed (2 and >= 5 are not).
  * A pool needs at least timing_min_clonal_snv_wgd_time / timing_min_clonal_snv_per_arm SNVs
    (GRITIC, Baker 2024); smaller pools are written with a status and not timed.
NOTE n_clonal_snv: with a single cluster at purity this is the number of SNVs with a defined
posterior (the SNVs that entered the timing), not a verified clonal count; subclonal SNVs are
forced to multiplicity 1, which biases times early. Sex chromosomes: the synthetic contigs bypass
MutationTimeR's X/Y handling, so chrY SNVs are never pooled and chrX SNVs only for female tumours
(unknown sex excludes X; X arms get status "sex_chr_excluded").
Each pool is timed in its own tryCatch (R side): a failed pool gets NA times and r_error set.
Tumours whose reads per clonal copy fall under timing_min_reads_per_clonal_copy (GRITIC Methods:
median MC3 depth x purity / (purity x ploidy + 2 x (1 - purity))) are skipped and counted.

Writes ONCA_DATA_DIR/validation/mutation_timing_pooled/<case>.tsv (one row per pool, with a status
column) and mutation_timing_pooled_summary.json. Resumable, like mutation_timing.py: a tumour with
a non-empty result file is skipped if its inputs are unchanged; empty and .part files are re-run.
"""

from __future__ import annotations

import argparse
import json
import logging
import os
import sys
import tempfile
import time
from collections.abc import Sequence
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from onca.annotation import Arm, arms
from onca.config import data_dir
from onca.errors import ToolError
from onca.evolution.registry import EvolutionRegistry, load_evolution_registry
from onca.genome import GenomeBuild
from onca.tools.r_runner import run_rscript
from scripts.validation._common import raw_dir
from scripts.validation.mutation_timing import (
    LOG_EVERY,
    NAME_LISTS,
    R_TIMEOUT_S,
    SEX,
    SNV_COLUMNS,
    mc3_dir,
    read_mc3,
    select_tumours,
    split_todo,
    wgd_calls_from_labels,
)

log = logging.getLogger(__name__)

R_SCRIPT = Path(__file__).with_name("mutation_timing_pooled.R")
N_BOOT = 200  # MutationTimeR's default (the per-segment pass used 50)
WGD_POOL = "wgd"
ARM_PREFIX = "arm:"
RESULT_COLUMNS = [
    "n_snv", "n_clonal_snv", "n_early", "n_late", "time", "time_lo", "time_up", "time_2nd",
    "time_2nd_lo", "time_2nd_up", "timing_class", "timing_tier", "purity", "r_error",
]  # fmt: skip
FIELD_NOTES = {
    "n_clonal_snv": (
        "SNVs with a defined posterior in MutationTimeR's single-cluster model (cluster at "
        "purity), i.e. the SNVs that entered the timing. NOT a verified clonal count: subclonal "
        "SNVs are forced to multiplicity 1, which biases times early."
    ),
    "r_error": "non-empty when MutationTimeR failed for this pool (time columns are then NA)",
    "sex_chr_excluded": (
        "chrY SNVs are never pooled; chrX SNVs only for female tumours. The synthetic contigs "
        "bypass MutationTimeR's own X/Y handling (normal copy number 1 in males)."
    ),
}
UNIT_COLUMNS = ["pool_id", "kind", "arm", "major", "minor", "status", "n_snv_input"]
OUT_COLUMNS = [*UNIT_COLUMNS, *RESULT_COLUMNS, "tumour_n_snv", "reads_per_clonal_copy"]
POOLED_SNV_COLUMNS = ["pool_id", "pos", "ref", "alt", "t_ref_count", "t_alt_count"]
# The registry values a tumour's pooled result depends on.
TIMING_SETTINGS = (
    "arm_state_dominant_fraction",
    "timing_min_arm_coverage",
    "timing_gain_column_by_major",
    "timing_min_clonal_snv_per_arm",
    "timing_min_clonal_snv_wgd_time",
    "timing_min_reads_per_clonal_copy",
    "timing_wgd_state",
)


def pooled_dir() -> Path:
    return data_dir() / "validation" / "mutation_timing_pooled"


def reads_per_clonal_copy(median_depth: float, purity: float, ploidy: float) -> float:
    """GRITIC (Baker 2024) filter quantity: expected reads on one clonal copy of an SNV."""
    return median_depth * purity / (purity * ploidy + 2 * (1 - purity))


def _in_segments(snv: pd.DataFrame, seg: pd.DataFrame, lo: int = 0, hi: int = 2**62) -> np.ndarray:
    """Mask of SNVs inside any of `seg`'s rows (same chromosome), clipped to [lo, hi]."""
    mask = np.zeros(len(snv), dtype=bool)
    chrom = snv["chr"].astype(str).to_numpy()
    pos = snv["pos"].to_numpy()
    for r in seg.itertuples():
        mask |= (chrom == str(r.chr)) & (pos >= max(r.startpos, lo)) & (pos <= min(r.endpos, hi))
    return mask


def _unit(pool_id: str, kind: str, arm: str, state: tuple[Any, Any], status: str, n: int) -> dict:
    major, minor = state
    return {
        "pool_id": pool_id, "kind": kind, "arm": arm, "major": major, "minor": minor,
        "status": status, "n_snv_input": n,
    }  # fmt: skip


def _arm_unit(
    snv: pd.DataFrame, seg: pd.DataFrame, arm: Arm, reg: EvolutionRegistry
) -> tuple[dict | None, np.ndarray | None]:
    """(unit row, SNV mask) of one arm; None when no segment overlaps the arm."""
    pid = ARM_PREFIX + arm.name
    s = seg[seg["chr"].astype(str) == arm.chromosome].copy()
    s["ov"] = np.minimum(s["endpos"], arm.end) - np.maximum(s["startpos"], arm.start) + 1
    s = s[s["ov"] > 0]
    if s.empty:
        return None, None
    nan: tuple[Any, Any] = (None, None)
    if s["ov"].sum() / arm.length < reg.timing_min_arm_coverage:
        return _unit(pid, "arm", arm.name, nan, "low_coverage", 0), None
    share = s.groupby(["nMajor", "nMinor"])["ov"].sum()
    top: Any = share.idxmax()
    state = (int(top[0]), int(top[1]))
    if share.max() / share.sum() < reg.arm_state_dominant_fraction:
        return _unit(pid, "arm", arm.name, state, "mixed_state", 0), None
    if str(state[0]) not in reg.timing_gain_column_by_major:
        return _unit(pid, "arm", arm.name, state, "major_not_timed", 0), None
    dom = s[(s["nMajor"] == top[0]) & (s["nMinor"] == top[1])]
    mask = _in_segments(snv, dom, arm.start, arm.end)
    n = int(mask.sum())
    status = "ok" if n >= reg.timing_min_clonal_snv_per_arm else "too_few_clonal_snv"
    return _unit(pid, "arm", arm.name, state, status, n), mask


def _sex_ok(chrom: str, sex: str | None) -> bool:
    c = str(chrom).removeprefix("chr")
    return c != "Y" and (c != "X" or sex == "female")


def _sex_ok_mask(snv: pd.DataFrame, sex: str | None) -> np.ndarray:
    chrom = snv["chr"].astype(str).str.removeprefix("chr")
    return ~(chrom.eq("Y") | (chrom.eq("X") & (sex != "female"))).to_numpy()


def build_pools(
    snv: pd.DataFrame,
    seg: pd.DataFrame,
    arm_list: Sequence[Arm],
    reg: EvolutionRegistry,
    sex: str | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """(units, pooled SNVs) of one tumour.

    `seg` has chr, startpos, endpos, nMajor, nMinor (ASCAT, copy number > 0); `snv` has
    SNV_COLUMNS. `sex` is "female", "male" or None (unknown): chrY SNVs are never pooled and chrX
    SNVs only for "female" (unknown sex excludes X too); X/Y arms get status "sex_chr_excluded".
    `units` lists every pool with its status (only "ok" pools have SNVs in the second
    frame, whose `pos` is a synthetic 1..n per pool). Arms no segment overlaps get no row.
    """
    snv = snv.reset_index(drop=True)
    units: list[dict] = []
    members: list[tuple[str, np.ndarray]] = []
    wm, wn = reg.timing_wgd_state
    wseg = seg[(seg["nMajor"] == wm) & (seg["nMinor"] == wn)]
    wmask = _in_segments(snv, wseg) & _sex_ok_mask(snv, sex)
    n = int(wmask.sum())
    ok = n >= reg.timing_min_clonal_snv_wgd_time
    units.append(_unit(WGD_POOL, "wgd", "", (wm, wn), "ok" if ok else "too_few_clonal_snv", n))
    if ok:
        members.append((WGD_POOL, wmask))
    for arm in arm_list:
        if not _sex_ok(arm.chromosome, sex):
            units.append(
                _unit(ARM_PREFIX + arm.name, "arm", arm.name, (None, None), "sex_chr_excluded", 0)
            )
            continue
        unit, mask = _arm_unit(snv, seg, arm, reg)
        if unit is None:
            continue
        units.append(unit)
        if unit["status"] == "ok" and mask is not None:
            members.append((unit["pool_id"], mask))
    frames = []
    for pid, mask in members:
        f = snv[mask][["ref", "alt", "t_ref_count", "t_alt_count"]].copy()
        f.insert(0, "pos", np.arange(1, len(f) + 1))
        f.insert(0, "pool_id", pid)
        frames.append(f)
    pooled = (
        pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(columns=POOLED_SNV_COLUMNS)
    )
    return pd.DataFrame(units, columns=UNIT_COLUMNS), pooled[POOLED_SNV_COLUMNS]


def run_r(snv: Path, pools: Path, purity: float, sex: str, out: Path, n_boot: int = N_BOOT) -> None:
    run_rscript(
        R_SCRIPT, [str(snv), str(pools), f"{purity}", sex, str(out), str(n_boot)],
        timeout_s=R_TIMEOUT_S,
    )  # fmt: skip


def _read_ascat_segments(seg_file: Path) -> pd.DataFrame:
    seg = pd.read_csv(seg_file, sep="\t", dtype={"chr": str})
    return seg[(seg["nMajor"] + seg["nMinor"]) > 0].reset_index(drop=True)  # homdels: no SNVs


def _one(
    rec: Any, t: pd.DataFrame | None, seg_dir: Path, out: Path, work: Path, reg: EvolutionRegistry
) -> tuple[str, str | None, float | None]:
    """(name, error, reads per clonal copy). Error "low_reads" marks a filtered tumour."""
    name = str(rec["name"])
    seg_file = seg_dir / f"{name}.segments.txt"
    if not seg_file.exists():
        return name, "no ASCAT segments file", None
    if t is None or t.empty:
        return name, "no SNVs for this tumour", None
    purity, ploidy = float(rec["purity"]), float(rec["ploidy"])
    depth = float((t["t_ref_count"] + t["t_alt_count"]).median())
    rpcc = reads_per_clonal_copy(depth, purity, ploidy)
    if any(pd.isna(v) for v in (purity, ploidy, depth, rpcc)):
        return name, "invalid purity, ploidy or depth (NaN)", None
    if rpcc < reg.timing_min_reads_per_clonal_copy:
        return name, "low_reads", rpcc
    snv_path, pools_path, r_out = work / f"{name}.snv.tsv", work / f"{name}.pools.tsv", None
    try:
        sex = SEX.get(str(rec.get("sex")))  # unknown sex -> None: chrX excluded, not "female"
        seg = _read_ascat_segments(seg_file)
        units, pooled = build_pools(
            t[SNV_COLUMNS].astype({"chr": str, "ref": str, "alt": str}),
            seg, arms(GenomeBuild.GRCH37), reg, sex,
        )  # fmt: skip
        ok = units[units["status"] == "ok"]
        results = pd.DataFrame(columns=["pool_id", *RESULT_COLUMNS])
        if not ok.empty:
            r_out = work / f"{name}.r.tsv"
            pooled.to_csv(snv_path, sep="\t", index=False)
            ok[["pool_id", "major", "minor"]].astype({"major": int, "minor": int}).to_csv(
                pools_path, sep="\t", index=False
            )
            run_r(snv_path, pools_path, purity, sex or "female", r_out)
            results = pd.read_csv(r_out, sep="\t")
        table = units.merge(results, on="pool_id", how="left")
        table["tumour_n_snv"] = len(t)
        table["reads_per_clonal_copy"] = rpcc
        tmp = out.with_name(out.name + ".part")
        table.reindex(columns=OUT_COLUMNS).to_csv(tmp, sep="\t", index=False)
        with tmp.open("rb") as fh:  # flush to disk so a crash cannot leave an empty result
            os.fsync(fh.fileno())
        tmp.replace(out)
    except ToolError as exc:
        return name, str(exc)[-300:], rpcc
    except Exception as exc:  # one bad tumour must not stop the run: record it as a failure
        return name, f"{type(exc).__name__}: {exc}"[-300:], rpcc
    finally:
        snv_path.unlink(missing_ok=True)
        pools_path.unlink(missing_ok=True)
        if r_out is not None:
            r_out.unlink(missing_ok=True)
    return name, None, rpcc


def run_all(
    selected: pd.DataFrame,
    snvs: pd.DataFrame,
    seg_dir: Path,
    out_dir: Path,
    workers: int = 1,
) -> dict[str, Any]:
    """Pooled timing of each selected tumour without an up-to-date result file."""
    reg = load_evolution_registry()
    out_dir.mkdir(parents=True, exist_ok=True)
    for stale in [*out_dir.glob("*.tsv.part"), *out_dir.glob("*.tsv")]:
        if stale.suffix == ".part" or stale.stat().st_size == 0:
            stale.unlink()
    started = time.time()
    keyed = snvs[snvs["barcode16"].astype(str).isin(set(selected["barcode16"].astype(str)))]
    groups = {str(k): g for k, g in keyed.groupby("barcode16", observed=True)}
    settings = {
        "r_script": R_SCRIPT.read_text(),
        "n_boot": N_BOOT,
        "registry": reg.model_dump(mode="json", include=set(TIMING_SETTINGS)),
    }
    todo, resumed = split_todo(selected, groups, seg_dir, out_dir, settings)
    failures: dict[str, str] = {}
    low_reads: dict[str, float] = {}
    done = 0
    with tempfile.TemporaryDirectory() as tmp, ThreadPoolExecutor(max_workers=workers) as pool:
        futures = [
            pool.submit(
                _one, rec, groups.get(str(rec["barcode16"])), seg_dir,
                out_dir / f"{rec['name']}.tsv", Path(tmp), reg,
            )
            for rec in todo
        ]  # fmt: skip
        for i, fut in enumerate(as_completed(futures), 1):
            name, err, rpcc = fut.result()
            if err is None:
                done += 1
            elif err == "low_reads":
                low_reads[name] = round(float(rpcc or 0.0), 3)
            else:
                failures[name] = err
                log.warning("tumour %s failed: %s", name, err)
            if i % LOG_EVERY == 0:
                rate = (time.time() - started) / i
                print(
                    f"progress {i}/{len(todo)} ok={done} failed={len(failures)} {rate:.1f}s/tumour",
                    flush=True,
                )
    summary: dict[str, Any] = {
        "selected": len(selected),
        "run": done,
        "failed": len(failures),
        **resumed,
        "skipped_low_reads_per_clonal_copy": low_reads,
        "min_reads_per_clonal_copy": reg.timing_min_reads_per_clonal_copy,
        "n_boot": N_BOOT,
        "result_files": len(list(out_dir.glob("*.tsv"))),
        "elapsed_s": round(time.time() - started, 1),
        "failures": failures,
        "field_notes": FIELD_NOTES,
    }
    prior = out_dir / "mutation_timing_pooled_summary.json"
    prior.write_text(json.dumps(summary, indent=2) + "\n")
    return summary


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--maf", type=Path, default=mc3_dir() / "mc3.v0.2.8.PUBLIC.maf.gz")
    ap.add_argument("--labels", type=Path, default=data_dir() / "validation/evolution_labels.tsv")
    ap.add_argument("--out", type=Path, default=pooled_dir())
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
    print(
        json.dumps(
            {
                k: v
                for k, v in result.items()
                if k not in (*NAME_LISTS, "skipped_low_reads_per_clonal_copy")
            }
            | {"n_low_reads": len(result["skipped_low_reads_per_clonal_copy"])}
        ),
        flush=True,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
