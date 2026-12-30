"""Count arm gains and losses in TCGA tumours without genome doubling, per cancer type.

Reads what earlier builds saved in ONCA_DATA_DIR (the type panel's per-tumour rows, the reference
store and the ABSOLUTE recount) and writes the packaged not_doubled_arms.json. Nothing is analysed
again. A tumour is counted only when it would itself get this comparison: not doubled, the doubling
call not borderline, input quality not failing, and a ploidy that rounds to 2.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

from onca.config import data_dir
from onca.how_common import BASELINE, NotDoubledArms, TypeArms
from onca.tools.genome_state import WGD_BORDERLINE, WGD_THRESHOLD
from onca.type_panel import ArmCounts, load_type_panel
from scripts.validation.build_type_panel import ARM, QC_EXCLUDED, aggregate

VERSION = "2026-12-31.1"
PACKAGED = Path(__file__).resolve().parents[2] / "src/onca/data/not_doubled_arms.json"
FRACTION = "wgd.fraction_major_cn_ge_2"
PLOIDY = "ploidy.ploidy"
CHECKED = ("LIHC", "BRCA")  # the types a test recounts with separate code
PATIENT = 12  # characters of a TCGA barcode that name the patient


def doubling_values() -> pd.DataFrame:
    """Each case's saved doubling fraction and ploidy."""
    v = pd.read_parquet(data_dir() / "reference/ascat_tcga_hg19/values.parquet")
    v = v[v["feature"].isin([FRACTION, PLOIDY])]
    return v.pivot_table(index="case", columns="feature", values="value", aggfunc="first")


def matched_group(rows: pd.DataFrame) -> pd.DataFrame:
    if rows[[FRACTION, PLOIDY]].isna().any(axis=None):
        raise ValueError("Some cases have no doubling fraction or ploidy in the reference store.")
    keep = (
        (rows["wgd"].astype(str) == "False")
        & ((rows[FRACTION] - WGD_THRESHOLD).abs() > WGD_BORDERLINE)
        & (rows["qc_verdict"] != QC_EXCLUDED)
        & (rows[PLOIDY].round() == BASELINE)
    )
    return rows[keep]


def count(rows: pd.DataFrame) -> dict[str, TypeArms]:
    cols = [c for c in rows.columns if c.startswith(ARM)]
    out: dict[str, TypeArms] = {}
    for ctype, g in rows.groupby("cancer_type"):
        out[str(ctype)] = TypeArms(
            n=len(g),
            no_change=int((g[cols] == 0).all(axis=1).sum()),
            arms={
                c.removeprefix(ARM): ArmCounts(
                    gain=int((g[c] == 1).sum()),
                    loss=int((g[c] == -1).sum()),
                    n=int(g[c].notna().sum()),
                )
                for c in cols
            },
        )
    return out


def main() -> int:
    rows = pd.read_csv(data_dir() / "validation/type_panel_rows.tsv", sep="\t", low_memory=False)
    shipped = load_type_panel()
    if any(t.arms != shipped.types[k].arms for k, t in aggregate(rows).items()):
        print("The saved rows do not give the shipped type panel's arm counts.", file=sys.stderr)
        return 1
    rows = rows.merge(doubling_values(), left_on="case", right_index=True, how="left")
    group = matched_group(rows)
    absolute = pd.read_csv(data_dir() / "validation/absolute_recount.tsv", sep="\t")
    absolute = absolute.drop_duplicates("patient").set_index("patient")["genome_doublings"]
    doublings = group["case"].str[:PATIENT].map(absolute).dropna()
    data = NotDoubledArms(
        version=VERSION,
        built_from=f"the tumours of type panel {shipped.version}: {shipped.built_from}",
        absolute_known=len(doublings),
        absolute_doubled=int((doublings >= 1).sum()),
        types=count(group),
    )
    PACKAGED.write_text(data.model_dump_json() + "\n", encoding="utf-8", newline="\n")
    print(f"{len(group)} tumours, {len(data.types)} types; ABSOLUTE: {data.absolute_doubled} of")
    print(f"{data.absolute_known} doubled")
    return 0


if __name__ == "__main__":
    sys.exit(main())
