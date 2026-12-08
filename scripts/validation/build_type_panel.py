"""Build the per-cancer-type TCGA comparison panel from the ASCAT cohort.

One QC-pass tumour at a time (no results object is kept): run the ploidy, wgd, aneuploidy, wgii,
loh and gene_cn tools, read the five panel measures, the per-arm copy number and the doubling call,
and aggregate each cancer type's tumours (those whose Onca QC verdict is not "fails") into sorted
value lists. CIN signatures are joined from the built reference store when it is present.
Writes ONCA_DATA_DIR/validation/type_panel_rows.tsv and the packaged type_panel.json.
"""

from __future__ import annotations

import argparse
import gc
import hashlib
import logging
import sys
from collections.abc import Iterable, Sequence
from pathlib import Path
from typing import Any, cast

import pandas as pd

from onca import __version__
from onca.cli import reference_dir
from onca.config import data_dir
from onca.errors import InputError
from onca.genome import AUTOSOMES, GenomeBuild
from onca.ingest.formats import load_profile
from onca.qc import assess_quality
from onca.reference.build import QC_PASS
from onca.reference.store import ReferenceStore
from onca.tools.aneuploidy import AneuploidyTool
from onca.tools.base import Tool, ToolResult, ToolStatus, execute_tool_with_evidence
from onca.tools.gene_cn import GeneCnTool
from onca.tools.genome_state import PloidyTool, WgdTool
from onca.tools.loh import LohTool
from onca.tools.wgii import WgiiTool
from onca.type_panel import MEASURES, ArmCounts, PanelFile, TypeDistribution, arm_state
from scripts.validation._common import raw_dir

log = logging.getLogger(__name__)

VERSION = "2026-12-09.1"
PROGRESS_EVERY = 500
PACKAGED_PANEL = Path(__file__).resolve().parents[2] / "src/onca/data/type_panel.json"
ARM = "arm."
CIN = "cin_signatures."
META = ("case", "cancer_type", "wgd", "qc_verdict", "qc_failed_checks")
QC_EXCLUDED = "fails"


def _tools() -> list[Tool]:
    return [PloidyTool(), WgdTool(), AneuploidyTool(), WgiiTool(), LohTool(), GeneCnTool()]


def _ok_data(result: ToolResult) -> dict[str, Any] | None:
    if result.status is ToolStatus.OK and result.data is not None:
        return result.data
    return None


def row_for(
    name: str, cancer_type: str, profile: Any, tools: list[Tool] | None = None
) -> dict[str, Any]:
    """One tumour's panel row: measures, wgd call, QC verdict and `arm.<arm>` states."""
    run = {t.name: execute_tool_with_evidence(t, profile) for t in tools or _tools()}
    data = {k: _ok_data(r) for k, (r, _) in run.items()}
    wgd: bool | None = None
    wgd_data = data.get("wgd")
    if wgd_data is not None:
        call = wgd_data.get("wgd")
        wgd = call if isinstance(call, bool) else None
    qc = assess_quality(profile, wgd)
    row: dict[str, Any] = {
        "case": name,
        "cancer_type": cancer_type,
        "wgd": wgd,
        "qc_verdict": qc.verdict,
        "qc_failed_checks": ",".join(c.id for c in qc.checks if c.status == "failed"),
    }
    for measure in MEASURES:
        tool_name, _, key = measure.partition(".")
        if tool_name == "regions":
            continue
        d = data.get(tool_name)
        if d is not None and d.get(key) is not None:
            row[measure] = float(d[key])
    gene_ev = run["gene_cn"][1] if "gene_cn" in run else None
    if data.get("gene_cn") is not None and gene_ev is not None:
        row["regions.amplification_count"] = sum(
            1
            for r in gene_ev.regions
            if r["type"] == "amplification" and r["chromosome"] in AUTOSOMES
        )
    aneu_ev = run["aneuploidy"][1] if "aneuploidy" in run else None
    if wgd is not None and aneu_ev is not None:
        baseline = 4 if wgd else 2
        for arm_row in aneu_ev.arms:
            row[ARM + str(arm_row["arm"])] = arm_state(arm_row["weighted_cn"], baseline)
    return row


def load_rows(raw: Path, limit: int | None = None) -> pd.DataFrame:
    summary = pd.read_csv(raw / "summary.tsv", sep="\t")
    if "QC" not in summary.columns:
        raise InputError("The reference summary has no QC column; re-run `onca reference fetch`.")
    summary = summary[summary["QC"].astype(str).str.strip() == QC_PASS]
    if limit is not None:
        summary = summary.head(limit)
    tools = _tools()
    rows: list[dict[str, Any]] = []
    for i, rec in enumerate(cast("Iterable[Any]", summary.itertuples(index=False)), 1):
        name = str(rec.name)
        seg_file = raw / "segments" / f"{name}.segments.txt"
        if not seg_file.exists():
            log.warning("Skipping case %s: no segments file", name)
            continue
        try:
            profile = load_profile(
                seg_file, GenomeBuild.GRCH37, purity=float(rec.purity), ploidy=float(rec.ploidy)
            )
        except InputError as exc:
            log.warning("Skipping case %s: %s %s", name, exc, exc.problems)
            continue
        rows.append(row_for(name, str(rec.cancer_type), profile, tools))
        del profile
        if i % PROGRESS_EVERY == 0:
            gc.collect()
            print(f"progress {i}/{len(summary)}", flush=True)
    return pd.DataFrame(rows)


def join_cin(df: pd.DataFrame, store: ReferenceStore) -> pd.DataFrame:
    """Add `cin_signatures.*` columns from the reference store, on case. A case with no
    reference value gets NaN (absent), never zero."""
    v = store.values
    v = v[v["feature"].astype(str).str.startswith(CIN)]
    if v.empty:
        return df
    wide = v.pivot_table(index="case", columns="feature", values="value", aggfunc="first")
    return df.merge(wide, how="left", left_on="case", right_index=True)


def _round(values: Iterable[float]) -> list[float]:
    return sorted(round(float(x), 4) for x in values)


def aggregate(df: pd.DataFrame) -> dict[str, TypeDistribution]:
    """Per-cancer-type distributions of the tumours whose QC verdict is not "fails"."""
    kept = df[df["qc_verdict"] != QC_EXCLUDED]
    value_cols = [c for c in kept.columns if c in MEASURES or c.startswith(CIN)]
    arm_cols = [c for c in kept.columns if c.startswith(ARM)]
    out: dict[str, TypeDistribution] = {}
    for ctype, g in kept.groupby("cancer_type"):
        measures = {c: _round(g[c].dropna()) for c in value_cols if g[c].notna().any()}
        known = g[g["wgd"].notna()]
        arms: dict[str, ArmCounts] = {}
        for c in arm_cols:
            states = g[c].dropna()
            if states.empty:
                continue
            arms[c[len(ARM) :]] = ArmCounts(
                gain=int((states == 1).sum()), loss=int((states == -1).sum()), n=len(states)
            )
        out[str(ctype)] = TypeDistribution(
            n=len(g),
            measures=measures,
            doubled_k=int((known["wgd"] == True).sum()),  # noqa: E712
            doubled_n=len(known),
            arms=arms,
        )
    return out


def exclusion_counts(df: pd.DataFrame) -> dict[str, int]:
    """How many tumours the QC verdict excludes, and how many each failed check was named on."""
    failed = df[df["qc_verdict"] == QC_EXCLUDED]
    counts = {"total_qc_fails": len(failed)}
    for ids in failed["qc_failed_checks"].fillna(""):
        for cid in filter(None, str(ids).split(",")):
            counts[cid] = counts.get(cid, 0) + 1
    return counts


def build_panel(
    raw: Path, limit: int | None = None, store: ReferenceStore | None = None
) -> tuple[PanelFile, pd.DataFrame]:
    df = load_rows(raw, limit)
    sha = hashlib.sha256((raw / "summary.tsv").read_bytes()).hexdigest()[:12]
    cin_note = "no CIN signatures (reference store not found)"
    if store is not None:
        df = join_cin(df, store)
        cin_note = f"CIN signatures from reference {store.manifest.cohort} {store.manifest.version}"
    panel = PanelFile(
        version=VERSION,
        built_from=f"ASCAT TCGA hg19 release (raw summary.tsv sha256 {sha}); {cin_note}",
        onca_version=__version__,
        approval_commit=None,
        types=aggregate(df),
    )
    return panel, df


def _load_store() -> ReferenceStore | None:
    try:
        return ReferenceStore.load(reference_dir(), all_features=True)
    except (FileNotFoundError, OSError) as exc:
        log.warning("No reference store, building without CIN signatures: %s", exc)
        return None


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--raw", type=Path, default=raw_dir())
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--out", type=Path, default=PACKAGED_PANEL)
    ap.add_argument(
        "--rows-out", type=Path, default=data_dir() / "validation" / "type_panel_rows.tsv"
    )
    args = ap.parse_args(argv)
    panel, rows = build_panel(args.raw, args.limit, _load_store())
    args.rows_out.parent.mkdir(parents=True, exist_ok=True)
    rows.to_csv(args.rows_out, sep="\t", index=False)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(panel.model_dump_json() + "\n")
    print(f"wrote {len(rows)} tumours, {len(panel.types)} cancer types")
    print("built_from:", panel.built_from)
    print("excluded:", exclusion_counts(rows))
    for ctype, d in sorted(panel.types.items()):
        print(f"  {ctype}: n={d.n} doubled={d.doubled_k}/{d.doubled_n}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
