"""Fail if any genomic/patient data file is tracked by git (spec §5.2)."""

from __future__ import annotations

import os
import re
import subprocess
import sys
from collections.abc import Iterable

# Each ending is also refused with .gz after it.
FORBIDDEN_SUFFIXES: tuple[str, ...] = (
    ".vcf",
    ".vcf.gz.tbi",
    ".bcf",
    ".bam",
    ".bai",
    ".cram",
    ".crai",
    ".fastq",
    ".fq",
    ".seg",
    ".bedpe",
    ".maf",
    ".segments.txt",
    # Copy-number caller outputs (CNVkit, FACETS, PURPLE) and Onca's own results
    ".cns",
    ".cnr",
    ".cncf",
    ".cncf.txt",
    ".cnv.somatic.tsv",
    "results.json",
    "comparison.json",
    ".parquet",
)


EVIDENCE_FILES = frozenset(
    {
        "segments.csv",
        "arms.csv",
        "genes.csv",
        "regions.csv",
        "sensitivity.csv",
        "snvs.csv",
        "findings.json",
        "manifest.json",
    }
)


def _is_evidence(p: str) -> bool:
    parts = p.replace("\\", "/").lower().split("/")
    return len(parts) >= 2 and parts[-2] == "evidence" and parts[-1] in EVIDENCE_FILES


COMPARISON_TABLES = frozenset(
    {"arms.tsv", "genes.tsv", "regions.tsv", "values.tsv", "difference.tsv", "columns.json"}
)


def _is_comparison_table(p: str) -> bool:
    parts = p.replace("\\", "/").lower().split("/")
    return len(parts) >= 2 and parts[-2] == "tables" and parts[-1] in COMPARISON_TABLES


FIGURE_FILE = re.compile(r"^(index\.html|figures\.json|notes\.txt|fig\d+\.(svg|png|pdf|vl\.json))$")


def _is_figure_output(p: str) -> bool:
    parts = p.replace("\\", "/").lower().split("/")
    return len(parts) >= 2 and parts[-2] == "figures" and bool(FIGURE_FILE.match(parts[-1]))


# Onca's written reports (they name the sample), and the one tracked file with such a name.
REPORT_FILES = frozenset({"report.md", "report.json", "report.html"})
REPORT_TEMPLATE = "src/onca/ui/templates/report.html"


def _is_report(p: str) -> bool:
    path = p.replace("\\", "/")
    return path != REPORT_TEMPLATE and path.lower().split("/")[-1] in REPORT_FILES


def find_forbidden(paths: Iterable[str]) -> list[str]:
    return [
        p
        for p in paths
        if p.lower().removesuffix(".gz").endswith(FORBIDDEN_SUFFIXES)
        or _is_report(p)
        or _is_evidence(p)
        or _is_figure_output(p)
        or _is_comparison_table(p)
    ]


def main() -> int:
    # -z: without it git quotes names that are not plain ASCII, and no ending would match.
    listed = subprocess.run(["git", "ls-files", "-z"], capture_output=True, check=True).stdout
    tracked = [os.fsdecode(name) for name in listed.split(b"\0") if name]
    bad = find_forbidden(tracked)
    for path in bad:
        print(f"FORBIDDEN: genomic data file is tracked by git: {path!r}", file=sys.stderr)
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
