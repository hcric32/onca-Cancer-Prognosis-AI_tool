"""Check 1w steps 4-5: pooled MutationTimeR on PCAWG ICGC whole genomes; blinded sanity gate.

`run` times the Onca-doubled, not-excluded PCAWG tumours with at least one SNV, using
scripts/validation/mutation_timing_pooled.run_all unchanged (same pooling, filters and n.boot as
check 1). Outputs go to ONCA_DATA_DIR/validation/pcawg/mutation_timing_pooled/ (resumable: a
tumour with a non-empty result file is skipped unless its inputs changed).

`sanity --attempt {1,2}` is the pipeline sanity gate (docs/validation/evolution-checks.md, check 1w
step 5; addendum `sanity_gate`): Spearman rho between OUR WGD-pool `time` and the published
`WGD.time` after the approved transform (1 - WGD.time / age), joined on published uuid = aliquot
name. It reads only the WGD-pool rows of the timing files; it never reads Onca labels or arm rows
(that is the blinding). Writes ONCA_DATA_DIR/validation/pcawg/sanity_gate.json.

Both commands refuse to run unless the check 1w addendum carries an approval_commit.
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from onca.evolution.registry import load_wgs_addendum
from scripts.validation.mutation_timing import NAME_LISTS
from scripts.validation.mutation_timing_pooled import run_all
from scripts.validation.pcawg_gate import pcawg_dir

log = logging.getLogger(__name__)

SELECT_COLUMNS = ["name", "barcode16", "purity", "ploidy", "cancer_type", "n_snv", "sex"]
SUPPORTED_TRANSFORM = "1 - WGD.time / age"
NOT_ENOUGH_REASON = "sanity gate not enough data"


def timing_dir() -> Path:
    return pcawg_dir() / "mutation_timing_pooled"


def _true(s: pd.Series) -> pd.Series:
    return s.astype(str).str.strip().str.lower().eq("true")


def select_pcawg(cohort: pd.DataFrame, labels: pd.DataFrame, snvs: pd.DataFrame) -> pd.DataFrame:
    """Onca-doubled (`wgd` True), not-excluded PCAWG tumours with >= 1 SNV carrying both counts.

    `barcode16` is set to the aliquot name (the PCAWG SNV table is keyed by aliquot uuid).
    """
    lab = labels.copy()
    lab["excluded"] = lab["excluded"].fillna("").astype(str).str.strip()
    keep = set(lab.loc[_true(lab["wgd"]) & lab["excluded"].eq(""), "case"].astype(str))
    s = cohort.copy()
    s["name"] = s["name"].astype(str)
    s = s[s["name"].isin(keep)]
    m = snvs[snvs["t_alt_count"].notna() & snvs["t_ref_count"].notna()]
    counts = m["barcode16"].astype(str).value_counts()
    s["barcode16"] = s["name"]
    s["n_snv"] = s["barcode16"].map(counts).fillna(0).astype(int)
    s = s[s["n_snv"] > 0].drop_duplicates("name")
    return s[SELECT_COLUMNS].sort_values("name").reset_index(drop=True)


def _our_wgd_times(pooled_dir: Path, selected: set[str] | None = None) -> tuple[pd.DataFrame, int]:
    """((name, time) of every tumour whose WGD pool was timed, number dropped for > 1 such row).

    BLINDING: only rows with kind == "wgd" and status == "ok" are kept, and only the kind, status
    and time columns are read. Arm rows and Onca labels are never read here, so the gate cannot
    see how any label compares with any timing. `selected` (tumour names) limits the files read
    to the tumours selected for timing; it carries names only, no labels.
    """
    rows = []
    n_multi = 0
    for f in sorted(pooled_dir.glob("*.tsv")):
        if f.stat().st_size == 0 or (selected is not None and f.stem not in selected):
            continue
        t = pd.read_csv(f, sep="	", usecols=["kind", "status", "time"])
        w = t[(t["kind"] == "wgd") & (t["status"] == "ok")]
        if len(w) == 1:
            rows.append({"name": f.stem, "time": float(w["time"].iloc[0])})
        elif len(w) > 1:
            n_multi += 1
    return pd.DataFrame(rows, columns=["name", "time"]), n_multi


def _published_value(published: pd.DataFrame, cfg: dict[str, Any]) -> pd.Series:
    col = cfg["published_column"]
    raw = pd.Series(pd.to_numeric(published[col], errors="coerce"), index=published.index)
    transform = cfg.get("transform")
    if not transform:
        return raw
    if transform != SUPPORTED_TRANSFORM:
        raise ValueError(f"unsupported sanity-gate transform: {transform!r}")
    age = pd.Series(pd.to_numeric(published["age"], errors="coerce"), index=published.index)
    return pd.Series(1 - raw / age.where(age > 0), index=published.index)


def _rho(a: pd.Series, b: pd.Series) -> float | None:
    """Unrounded Spearman rho; None when it is undefined. Round only for output."""
    if len(a) < 3 or a.nunique() < 2 or b.nunique() < 2:
        return None
    r = float(spearmanr(a, b).statistic)
    return None if np.isnan(r) else r


def _r4(x: float | None) -> float | None:
    return None if x is None else round(x, 4)


def _check_attempt(out: Path, attempt: int, max_attempts: int) -> None:
    """Enforce the approved attempt limit (addendum sanity_gate.max_attempts) before any work."""
    if attempt < 1 or attempt > max_attempts:
        raise ValueError(f"sanity gate attempt {attempt} not allowed (1..{max_attempts})")
    mine = out.with_name(f"{out.stem}_attempt{attempt}.json")
    if mine.exists():
        raise ValueError(f"sanity gate attempt {attempt} already run ({mine}); refusing to re-run")
    if attempt > 1:
        prev = out.with_name(f"{out.stem}_attempt{attempt - 1}.json")
        if not prev.exists():
            raise ValueError(f"sanity gate attempt {attempt} needs attempt {attempt - 1} first")
        prior = json.loads(prev.read_text()).get("outcome")
        if prior not in ("fail", "not_enough_data"):
            raise ValueError(
                f"sanity gate attempt {attempt} allowed only after attempt {attempt - 1} "
                f"failed or had not enough data (it was {prior!r})"
            )


def sanity_gate(
    pooled_dir: Path,
    published: pd.DataFrame,
    cfg: dict[str, Any],
    attempt: int,
    out: Path | None = None,
    selected: set[str] | None = None,
) -> dict[str, Any]:
    """Blinded pipeline sanity gate (check 1w step 5); writes and returns the result.

    Raises ValueError, writing nothing, if the attempt is out of range, was already run, or is
    attempt 2 without a failed / not-enough-data attempt 1.
    """
    out = out or pcawg_dir() / "sanity_gate.json"
    _check_attempt(out, attempt, int(cfg["max_attempts"]))
    ours, n_multi = _our_wgd_times(pooled_dir, selected)
    pub = pd.DataFrame(
        {
            "name": published["uuid"].astype(str),
            "published": _published_value(published, cfg),
            "accel": published["accel"].astype(str) if "accel" in published else "",
        }
    )
    joined_all = ours.merge(pub, on="name", how="inner")
    bad_pub = ~np.isfinite(joined_all["published"])  # missing / <= 0 age, non-numeric WGD.time
    bad_ours = ~np.isfinite(joined_all["time"]) & ~bad_pub
    joined = joined_all[~bad_pub & ~bad_ours]
    n = len(joined)
    rho = _rho(joined["time"], joined["published"])
    if n < int(cfg["min_n"]):
        outcome = "not_enough_data"
    elif rho is not None and rho >= float(cfg["min_rho"]):
        outcome = "pass"
    else:
        outcome = "fail"
    by_accel = {
        str(g): {"n": len(d), "rho": _r4(_rho(d["time"], d["published"]))}
        for g, d in joined.groupby("accel")
        if g not in ("", "nan")
    }
    result: dict[str, Any] = {
        "attempt": attempt,
        "n": n,
        "rho": _r4(rho),
        "outcome": outcome,
        "column": cfg["published_column"],
        "transform": cfg.get("transform"),
        "min_rho": cfg["min_rho"],
        "min_n": cfg["min_n"],
        "n_our_wgd_ok": len(ours),
        "n_joined": len(joined_all),
        "n_excluded_invalid": int(bad_pub.sum()),
        "n_excluded_our_time_missing": int(bad_ours.sum()),
        "n_multi_wgd_dropped": n_multi,
        "n_selected": None if selected is None else len(selected),
        "n_published": int(pub["published"].notna().sum()),
        "rho_by_accel": by_accel,
        "rho_by_accel_note": "reported only (addendum sanity_gate.reported_only); never decides",
        "blinding": "read only kind == 'wgd', status == 'ok' rows; no labels, no arm rows",
    }
    if outcome == "not_enough_data":
        # check 1w is then not_run with this reason
        result["not_run_reason"] = NOT_ENOUGH_REASON
    out.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(result, indent=2) + "\n"
    out.with_name(f"{out.stem}_attempt{attempt}.json").write_text(text)
    out.write_text(text)
    return result


def _refuse_unapproved() -> bool:
    if load_wgs_addendum().approval_commit is None:
        print(
            "refusing to run: the check 1w addendum (evolution_checks_addendum_wgs.json) has no "
            "approval_commit; it must be approved before any SNV is timed",
            file=sys.stderr,
        )
        return True
    return False


def _cohort_and_labels(src: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    cohort = pd.read_csv(src / "cohort" / "cohort.tsv", sep="	", dtype={"name": str})
    labels = pd.read_csv(src / "evolution_labels_pcawg.tsv", sep="	", dtype={"case": str})
    return cohort, labels


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run", help="pooled MutationTimeR on the selected PCAWG tumours")
    r.add_argument("--workers", type=int, default=4)
    r.add_argument("--limit", type=int, default=None, help="only the first N selected tumours")
    s = sub.add_parser("sanity", help="blinded sanity gate (WGD-pool time vs published)")
    s.add_argument("--attempt", type=int, choices=[1, 2], required=True)
    args = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO)
    if _refuse_unapproved():
        return 2
    src = pcawg_dir()
    if args.cmd == "run":
        cohort, labels = _cohort_and_labels(src)
        snvs = pd.read_parquet(src / "cohort" / "pcawg_snvs.parquet")
        print(f"PCAWG SNVs: {len(snvs)} in {snvs['barcode16'].nunique()} tumours", flush=True)
        selected = select_pcawg(cohort, labels, snvs)
        if args.limit is not None:
            selected = selected.head(args.limit)
        print(f"selected {len(selected)} tumours", flush=True)
        result = run_all(selected, snvs, src / "cohort" / "segments", timing_dir(), args.workers)
        brief = {
            k: v
            for k, v in result.items()
            if k not in (*NAME_LISTS, "skipped_low_reads_per_clonal_copy", "field_notes")
        }
        brief["n_low_reads"] = len(result["skipped_low_reads_per_clonal_copy"])
        print(json.dumps(brief), flush=True)
        return 0
    cfg = load_wgs_addendum().sanity_gate
    published = pd.read_csv(src / cfg["published_file"], sep="\t")
    cohort, labels = _cohort_and_labels(src)
    snvs = pd.read_parquet(
        src / "cohort" / "pcawg_snvs.parquet", columns=["barcode16", "t_ref_count", "t_alt_count"]
    )
    # names of the tumours selected for timing (same rule as `run`); no label reaches the gate
    names = set(select_pcawg(cohort, labels, snvs)["name"].astype(str))
    del snvs
    try:
        res = sanity_gate(timing_dir(), published, cfg, args.attempt, selected=names)
    except ValueError as exc:
        print(f"refusing to run: {exc}", file=sys.stderr)
        return 2
    print(json.dumps(res, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
