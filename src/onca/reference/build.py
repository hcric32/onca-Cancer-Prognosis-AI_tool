"""Compute reference values for every case in a raw ASCAT release."""

from __future__ import annotations

import json
import logging
import subprocess
from collections.abc import Iterable
from datetime import UTC, datetime
from pathlib import Path
from typing import Any, cast

import pandas as pd

from onca import __version__
from onca.errors import InputError
from onca.genome import GenomeBuild
from onca.ingest.formats import load_profile
from onca.models import TumourProfile
from onca.reference.manifest import ReferenceManifest
from onca.reference.sources import ASCAT_COHORT, ASCAT_TCGA_HG19, ASCAT_VERSION
from onca.tools.aneuploidy import AneuploidyTool
from onca.tools.base import ToolStatus, execute_tool, execute_tool_with_evidence
from onca.tools.cin_signatures import (
    MIN_CN_EVENTS,
    WITHHELD_ON_ROUNDED_INPUT,
    CinBackend,
    count_cn_events,
    has_rounded_copy_number,
    is_partly_rounded,
)
from onca.tools.gene_cn import STATE_CODE, GeneCnTool
from onca.tools.genome_state import PloidyTool, WgdTool
from onca.tools.loh import LohTool
from onca.tools.wgii import WgiiTool

CIN_BATCH = 200
QC_PASS = "Pass"
ARM_CALL_CODE = {"gain": 1, "neutral": 0, "loss": -1}
# ASCAT summary columns to carry through verbatim, when present, under an "ascat." prefix.
ASCAT_PASSTHROUGH_COLUMNS = ("LOH", "homdel_fraction", "GI")

log = logging.getLogger(__name__)


def _parse_ascat_wgd(raw: object) -> float:
    """ASCAT's WGD column is '0', '1', or '1+' (WGD with further rounds); collapse to 0/1."""
    return 1.0 if str(raw).strip().startswith("1") else 0.0


def _git_commit() -> str | None:
    """HEAD of the repository the onca package lives in ('-dirty' if uncommitted changes)."""
    repo = Path(__file__).resolve().parent
    try:
        head = subprocess.run(
            ["git", "rev-parse", "HEAD"], cwd=repo, capture_output=True, text=True, check=True
        ).stdout.strip()
        status = subprocess.run(
            ["git", "status", "--porcelain"], cwd=repo, capture_output=True, text=True, check=True
        ).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return None
    if not head:
        return None
    return f"{head}-dirty" if status else head


def build_reference(
    raw_dir: Path, out_dir: Path, cin_backend: CinBackend | None, limit: int | None = None
) -> ReferenceManifest:
    summary = pd.read_csv(raw_dir / "summary.tsv", sep="\t")
    if "QC" not in summary.columns:
        raise InputError(
            "The reference summary has no QC column, so failed or likely-normal cases cannot "
            "be excluded. Re-run `onca reference fetch`."
        )
    passed = summary["QC"].astype(str).str.strip() == QC_PASS
    n_dropped_qc = int((~passed).sum())
    summary = summary[passed]
    log.info("Excluded %d reference cases whose QC is not %r", n_dropped_qc, QC_PASS)
    if limit is not None:
        summary = summary.head(limit)
    rows: list[dict[str, object]] = []
    profiles: list[tuple[TumourProfile, str]] = []
    n_missing = 0

    for rec in cast("Iterable[Any]", summary.itertuples(index=False)):
        name, cancer = str(rec.name), str(rec.cancer_type)
        seg_file = raw_dir / "segments" / f"{name}.segments.txt"
        if not seg_file.exists():
            log.warning("Skipping reference case %s: no segments file", name)
            n_missing += 1
            continue
        try:
            profile = load_profile(
                seg_file, GenomeBuild.GRCH37, purity=float(rec.purity), ploidy=float(rec.ploidy)
            )
        except InputError as exc:
            log.warning("Skipping reference case %s: %s %s", name, exc, exc.problems)
            continue
        rows.append(
            {
                "case": name,
                "cancer_type": cancer,
                "feature": "ascat.wgd",
                "value": _parse_ascat_wgd(rec.WGD),
            }
        )
        rows.append(
            {
                "case": name,
                "cancer_type": cancer,
                "feature": "ascat.ploidy",
                "value": float(rec.ploidy),
            }
        )
        for column in ASCAT_PASSTHROUGH_COLUMNS:
            if column in summary.columns:
                raw = getattr(rec, column)
                if pd.notna(raw):
                    rows.append(
                        {
                            "case": name,
                            "cancer_type": cancer,
                            "feature": f"ascat.{column}",
                            "value": float(raw),
                        }
                    )
        for tool, keys in (
            (PloidyTool(), ("ploidy", "segment_weighted_ploidy", "fraction_genome_altered")),
            (WgdTool(), ("fraction_major_cn_ge_2", "wgd")),
            (WgiiTool(), ("wgii",)),
            (LohTool(), ("loh_fraction", "homdel_fraction")),
        ):
            r = execute_tool(tool, profile)
            if r.status is ToolStatus.OK:
                for k in keys:
                    rows.append(
                        {
                            "case": name,
                            "cancer_type": cancer,
                            "feature": f"{tool.name}.{k}",
                            "value": float(r.data[k]),
                        }
                    )

        aneuploidy = execute_tool(AneuploidyTool(), profile)
        if aneuploidy.status is ToolStatus.OK:
            rows.append(
                {
                    "case": name,
                    "cancer_type": cancer,
                    "feature": "aneuploidy.score",
                    "value": float(aneuploidy.data["score"]),
                }
            )
            for arm, call in cast("dict[str, str]", aneuploidy.data["calls"]).items():
                code = ARM_CALL_CODE.get(call)
                if code is not None:
                    rows.append(
                        {
                            "case": name,
                            "cancer_type": cancer,
                            "feature": f"aneuploidy.arm_call.{arm}",
                            "value": float(code),
                        }
                    )

        gene_cn, gene_cn_evidence = execute_tool_with_evidence(GeneCnTool(), profile)
        if gene_cn.status is ToolStatus.OK:
            genes = cast("dict[str, dict[str, object]]", gene_cn.data["genes"])
            for gene, info in genes.items():
                state = cast("str", info["state"])
                code = STATE_CODE.get(state)
                if code is not None:
                    rows.append(
                        {
                            "case": name,
                            "cancer_type": cancer,
                            "feature": f"gene_cn.state.{gene}",
                            "value": float(code),
                        }
                    )
            if gene_cn_evidence is not None:
                for region in gene_cn_evidence.regions:
                    length = float(region["end"] - region["start"])
                    for sym in region["genes"]:
                        rows.append(
                            {
                                "case": name,
                                "cancer_type": cancer,
                                "feature": f"regions.{region['type']}.{sym}",
                                "value": length,
                            }
                        )

        if count_cn_events(profile) >= MIN_CN_EVENTS:
            profiles.append((profile, cancer))

    if n_missing:
        log.warning(
            "%d of %d reference cases have no segments file, so the cohort is incomplete; run "
            "`onca reference fetch` to repair the download, then build again",
            n_missing,
            len(summary),
        )

    if cin_backend is not None:
        for i in range(0, len(profiles), CIN_BATCH):
            batch = profiles[i : i + CIN_BATCH]
            result = cin_backend.quantify_many([p for p, _ in batch])
            excluded = set(result.excluded)
            for label in result.excluded:
                log.warning(
                    "CIN signatures excluded reference case %s "
                    "(too few copy-number events after smoothing)",
                    label,
                )
            for p, cancer in batch:
                activities = result.activities.get(p.sample_label)
                if activities is None:
                    if p.sample_label not in excluded:
                        log.warning(
                            "CIN signatures produced no result for reference case %s "
                            "(not marked excluded)",
                            p.sample_label,
                        )
                    continue
                rounded = has_rounded_copy_number(p) or is_partly_rounded(p)
                withheld = WITHHELD_ON_ROUNDED_INPUT if rounded else ()
                for sig, val in activities.items():
                    if sig in withheld:
                        continue
                    rows.append(
                        {
                            "case": p.sample_label,
                            "cancer_type": cancer,
                            "feature": f"cin_signatures.{sig}",
                            "value": float(val),
                        }
                    )

    out_dir.mkdir(parents=True, exist_ok=True)
    values = pd.DataFrame(rows, columns=["case", "cancer_type", "feature", "value"])
    manifest = ReferenceManifest(
        cohort=ASCAT_COHORT,
        version=ASCAT_VERSION,
        onca_version=__version__,
        built_at=datetime.now(UTC).isoformat(timespec="seconds"),
        sources={s.filename: s.sha256 for s in ASCAT_TCGA_HG19},
        n_cases=int(values["case"].nunique()),
        qc_filter=QC_PASS,
        n_dropped_qc=n_dropped_qc,
        n_missing_segments=n_missing,
        limit=limit,
        cin_signatures=cin_backend is not None,
        git_commit=_git_commit(),
    )
    # Write both files in full before replacing either, so a stopped build keeps the old reference.
    new_values, new_manifest = out_dir / "values.parquet.part", out_dir / "manifest.json.part"
    values.to_parquet(new_values, index=False)
    new_manifest.write_text(json.dumps(manifest.model_dump(), indent=2))
    new_values.replace(out_dir / "values.parquet")
    new_manifest.replace(out_dir / "manifest.json")
    return manifest
