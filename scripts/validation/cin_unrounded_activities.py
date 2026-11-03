"""CIN signature activities from the Drews et al. authors' unrounded TCGA segments.

Runs Onca's DrewsBackend over `~/onca-data/validation/drews2022_tcga_segments.tsv` (written by
`convert_drews_segments.R`), joins the cancer type from the raw ASCAT summary on the 12-character
TCGA barcode, and writes `~/onca-data/validation/cin_unrounded_activities.tsv` in long format
(case, cancer_type, feature, value) with features `cin_signatures.CX1..CX17`. Long runs (hours).

    pixi run python scripts/validation/cin_unrounded_activities.py
"""

from __future__ import annotations

import sys

import pandas as pd

from onca.config import data_dir
from onca.genome import GenomeBuild
from onca.models import CopyNumberSegment, TumourProfile
from onca.tools.cin_signatures import DrewsBackend

BATCH = 200  # as reference/build.py's CIN_BATCH
BARCODE_LEN = 12


def _profiles(segs: pd.DataFrame) -> list[TumourProfile]:
    return [
        TumourProfile(
            sample_label=str(sample),
            build=GenomeBuild.GRCH37,
            source_format="drews2022_segments",
            segments=tuple(
                CopyNumberSegment(chromosome=str(c), start=int(s), end=int(e), total_cn=float(v))
                for c, s, e, v in zip(g.chromosome, g.start, g.end, g.segVal, strict=True)
            ),
            input_sha256="drews2022_tcga_segments",
        )
        for sample, g in segs.groupby("sample", sort=True)
    ]


def cancer_types_by_case(summary: pd.DataFrame) -> dict[str, str]:
    """Map 12-character TCGA case barcode to cancer type from the raw ASCAT summary."""
    cases = summary["name"].astype(str).str[:BARCODE_LEN]
    return dict(zip(cases, summary["cancer_type"].astype(str), strict=True))


def to_long(
    activities: dict[str, dict[str, float]], cancer_by_case: dict[str, str]
) -> pd.DataFrame:
    """Long format (case, cancer_type, feature, value); cases without a known cancer type are
    dropped. Sample labels are cut to the 12-character case barcode."""
    rows = []
    for sample, acts in activities.items():
        case = sample[:BARCODE_LEN]
        cancer = cancer_by_case.get(case)
        if cancer is None:
            continue
        for sig, val in acts.items():
            rows.append((case, cancer, f"cin_signatures.{sig}", float(val)))
    return pd.DataFrame(rows, columns=["case", "cancer_type", "feature", "value"])


def main() -> int:
    segments = data_dir() / "validation" / "drews2022_tcga_segments.tsv"
    summary_path = data_dir() / "reference" / "raw" / "ascat_tcga_hg19" / "summary.tsv"
    out = data_dir() / "validation" / "cin_unrounded_activities.tsv"
    backend = DrewsBackend(timeout_s=7200)
    if not backend.available():
        print(backend.unavailable_reason, file=sys.stderr)
        return 1
    segs = pd.read_csv(segments, sep="\t", dtype={"chromosome": str, "sample": str})
    summary = pd.read_csv(summary_path, sep="\t", usecols=["name", "cancer_type"])
    profiles = _profiles(segs)
    activities: dict[str, dict[str, float]] = {}
    excluded: list[str] = []
    for i in range(0, len(profiles), BATCH):
        result = backend.quantify_many(profiles[i : i + BATCH])
        activities.update(result.activities)
        excluded.extend(result.excluded)
        print(f"{min(i + BATCH, len(profiles))}/{len(profiles)} samples", flush=True)
    long = to_long(activities, cancer_types_by_case(summary))
    long.to_csv(out, sep="\t", index=False)
    print(
        f"Wrote {out}: {long['case'].nunique()} cases, {len(excluded)} excluded by the package, "
        f"{len(activities) - long['case'].nunique()} without a cancer type"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
