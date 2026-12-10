"""Build a worked subclonal example from one PCAWG tumour (inputs only; Onca does the analysis).

Writes the tumour's SNVs (from the cohort SNV table) to a MAF that states its build (GRCh37,
matching the hg19 PCAWG consensus segments), takes the purity from the cohort table, and prints
the `onca analyse` command to run. Everything is read from ONCA_DATA_DIR; nothing is written
inside the repository.

The demo shown to Harry on 2026-12-10:

    pixi run python -m scripts.validation.subclonal_example \\
        eb1792ee-6946-4e0d-bdd1-c924328dba5d --cancer-type LIHC

(PCAWG Liver-HCC, compared with TCGA LIHC. This tumour was in the S2 secondary comparison, so
it is a demonstration, not a fresh test.)
"""

from __future__ import annotations

import argparse
import shlex
import sys
from dataclasses import dataclass
from pathlib import Path

import pandas as pd
import pyarrow.parquet as pq

from onca.config import data_dir


@dataclass(frozen=True)
class Example:
    segments: Path
    maf: Path
    purity: float
    command: str


def build_example(root: Path, name: str, cancer_type: str, out: Path) -> Example:
    cohort_dir = root / "validation" / "pcawg" / "cohort"
    cohort = pd.read_csv(cohort_dir / "cohort.tsv", sep="\t")
    row = cohort[cohort["name"] == name]
    segments = cohort_dir / "segments" / f"{name}.segments.txt"
    if row.empty or not segments.is_file():
        sys.exit(f"{name}: not in the PCAWG cohort table, or its segments file is missing.")
    purity = float(row["purity"].iloc[0])
    snvs = pq.read_table(
        cohort_dir / "pcawg_snvs.parquet", filters=[("barcode16", "=", name)]
    ).to_pandas()
    maf = pd.DataFrame(
        {
            "Hugo_Symbol": "Unknown",
            "Chromosome": snvs["chr"].astype(str),
            "Start_Position": snvs["pos"],
            "Reference_Allele": snvs["ref"].astype(str),
            "Tumor_Seq_Allele2": snvs["alt"].astype(str),
            "Tumor_Sample_Barcode": name,
            "t_ref_count": snvs["t_ref_count"],
            "t_alt_count": snvs["t_alt_count"],
            "NCBI_Build": "GRCh37",
        }
    )
    out.mkdir(parents=True, exist_ok=True)
    maf_path = out / f"{name}.maf"
    maf.to_csv(maf_path, sep="\t", index=False)
    command = shlex.join(
        [
            "pixi", "run", "onca", "analyse", str(segments),
            "--build", "hg19", "--cancer-type", cancer_type, "--purity", f"{purity:g}",
            "--mutations", str(maf_path), "--assay", "wgs", "--out", str(out / "analysis"),
        ]
    )  # fmt: skip
    return Example(segments=segments, maf=maf_path, purity=purity, command=command)


def main(argv: list[str] | None = None) -> None:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("name", help="PCAWG tumour (aliquot) name, as in the cohort table")
    p.add_argument("--cancer-type", required=True, help="TCGA study code to compare with")
    p.add_argument("--out", type=Path, help="Output folder (default: scratch/subclonal_demo)")
    args = p.parse_args(argv)
    root = data_dir()
    out = args.out or root / "scratch" / "subclonal_demo" / args.name
    ex = build_example(root, args.name, args.cancer_type, out)
    print(f"MAF written to {ex.maf} (purity {ex.purity:g} from the cohort table)")
    print("Run:")
    print(f"  {ex.command}")


if __name__ == "__main__":
    main()
