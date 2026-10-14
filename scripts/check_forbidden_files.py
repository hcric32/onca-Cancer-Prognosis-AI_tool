"""Fail if any genomic/patient data file is tracked by git (spec §5.2)."""

from __future__ import annotations

import re
import subprocess
import sys
from collections.abc import Iterable

FORBIDDEN_SUFFIXES: tuple[str, ...] = (
    ".vcf",
    ".vcf.gz",
    ".bcf",
    ".bam",
    ".bai",
    ".cram",
    ".crai",
    ".fastq",
    ".fastq.gz",
    ".fq",
    ".fq.gz",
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
)


EVIDENCE_FILES = frozenset(
    {
        "segments.csv",
        "arms.csv",
        "genes.csv",
        "regions.csv",
        "sensitivity.csv",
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


def find_forbidden(paths: Iterable[str]) -> list[str]:
    return [
        p
        for p in paths
        if p.lower().endswith(FORBIDDEN_SUFFIXES)
        or _is_evidence(p)
        or _is_figure_output(p)
        or _is_comparison_table(p)
    ]


def main() -> int:
    tracked = subprocess.run(
        ["git", "ls-files"], capture_output=True, text=True, check=True
    ).stdout.splitlines()
    bad = find_forbidden(tracked)
    for path in bad:
        print(f"FORBIDDEN: genomic data file is tracked by git: {path}", file=sys.stderr)
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
