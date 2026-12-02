"""PCAWG open cohort adapter: turn open ICGC PCAWG files into the shapes the TCGA pipeline reads.

Picks one tumour aliquot per donor from the ICGC aliquots with consensus copy number, purity and
PASS SNVs (exclusion list dropped, grey list kept and flagged), writes each aliquot's consensus
segments in ASCAT format, the SNVs keyed on `barcode16` (= aliquot uuid), and the cohort table with
donor sex as "XX"/"XY". Everything goes to ONCA_DATA_DIR/validation/pcawg/cohort/.

Downloaded files are untrusted data: they are only parsed (pandas/openpyxl, tar members read as
data, never extracted to disk).
"""

from __future__ import annotations

import argparse
import json
import sys
import tarfile
from collections.abc import Iterator, Sequence
from pathlib import Path
from typing import Any

import pandas as pd
from pandas.api.types import union_categoricals

from scripts.validation.pcawg_gate import pcawg_dir

PURITY_FILE = "consensus_cnv/consensus.20170217.purity.ploidy.txt.gz"
CN_TAR = "consensus_cnv/consensus.20170119.somatic.cna.icgc.public.tar.gz"
TIMING_FILE = "evolution_and_heterogeneity/2018-07-24-wgdMrcaTiming.txt"
MAF_FILE = "consensus_snv_indel/final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz"
SAMPLE_SHEET = "donors_and_biospecimens/pcawg_sample_sheet.tsv"
EXCLUSION_XLSX = "donors_and_biospecimens/pcawg-exclusion-list.xlsx"
GREY_XLSX = "donors_and_biospecimens/pcawg-grey-list.xlsx"
CLINICAL_XLSX = "clinical_and_histology/pcawg_donor_clinical_August2016_v9.xlsx"

PRIMARY_PREFIX = "Primary tumour"
DROP_KEYS = ("no_cn", "no_purity", "no_snvs", "excluded_list", "not_kept_for_donor")
ASCAT_COLUMNS = ["sample", "chr", "startpos", "endpos", "nMajor", "nMinor"]
SNV_COLUMNS = ["barcode16", "chr", "pos", "ref", "alt", "t_ref_count", "t_alt_count"]
COHORT_COLUMNS = [
    "name",
    "donor",
    "cancer_type",
    "purity",
    "ploidy",
    "sex",
    "wgd_status",
    "wgd_uncertain",
    "grey_listed",
    "star_mean",
    "n_na_segments",
]
# MAF column (lower-cased) -> output column
MAF_MAP = {
    "tumor_sample_barcode": "barcode16",
    "chromosome": "chr",
    "start_position": "pos",
    "reference_allele": "ref",
    "tumor_seq_allele2": "alt",
    "t_ref_count": "t_ref_count",
    "t_alt_count": "t_alt_count",
    "variant_type": "variant_type",
}
SEX_CODE = {"female": "XX", "male": "XY"}


def _strip_chr(s: pd.Series) -> pd.Series:
    return s.astype(str).str.strip().str.replace(r"^chr", "", regex=True, case=False)


def select_aliquots(
    cn_ids: set[str],
    purity: pd.DataFrame,
    maf_ids: set[str],
    sample_sheet: pd.DataFrame,
    timing: pd.DataFrame,
    exclusion: set[str],
    grey: set[str],
) -> tuple[pd.DataFrame, dict[str, int]]:
    """One aliquot per donor. Drops are counted in order: no ICGC CN, no purity, no SNVs, on the
    exclusion list (by aliquot or donor id), not the donor's chosen aliquot. Per donor the choice
    is: in the timing table, then a "Primary tumour..." specimen, then the smallest aliquot id."""
    pur: dict[str, dict[Any, Any]] = {str(r["samplename"]): r for r in purity.to_dict("records")}
    sheet = sample_sheet.drop_duplicates("aliquot_id").set_index("aliquot_id")
    tim = timing.drop_duplicates("uuid").set_index("uuid")
    drops = dict.fromkeys(DROP_KEYS, 0)
    rows: list[dict[str, Any]] = []
    for name in sorted(set(cn_ids) | set(pur)):
        if name not in cn_ids:
            drops["no_cn"] += 1
            continue
        if name not in pur:
            drops["no_purity"] += 1
            continue
        if name not in maf_ids:
            drops["no_snvs"] += 1
            continue
        if name in sheet.index:
            donor = str(sheet.at[name, "icgc_donor_id"])
        elif name in tim.index:
            donor = str(tim.at[name, "icgc_donor_id"])
        else:
            donor = name
        if name in exclusion or donor in exclusion:
            drops["excluded_list"] += 1
            continue
        spec = str(sheet.at[name, "dcc_specimen_type"]) if name in sheet.index else ""
        tissue = tim.at[name, "tissue"] if name in tim.index else None
        if tissue is not None and pd.notna(tissue) and str(tissue).strip():
            cancer_type, source = str(tissue), "timing_tissue"
        elif name in sheet.index and pd.notna(sheet.at[name, "dcc_project_code"]):
            cancer_type, source = str(sheet.at[name, "dcc_project_code"]), "dcc_project_code"
        else:
            cancer_type, source = "unknown", "none"
        rows.append(
            {
                "name": name,
                "donor": donor,
                "cancer_type": cancer_type,
                "cancer_type_source": source,
                "purity": float(pur[name]["purity"]),
                "ploidy": float(pur[name]["ploidy"]),
                "wgd_status": pur[name]["wgd_status"],
                "wgd_uncertain": pur[name]["wgd_uncertain"],
                "grey_listed": name in grey or donor in grey,
                "specimen_type": spec,
                "in_timing": name in tim.index,
                "primary": spec.startswith(PRIMARY_PREFIX),
            }
        )
    cols = [
        "name",
        "donor",
        "cancer_type",
        "cancer_type_source",
        "purity",
        "ploidy",
        "wgd_status",
        "wgd_uncertain",
        "grey_listed",
        "specimen_type",
        "in_timing",
        "primary",
    ]
    cand = pd.DataFrame(rows, columns=cols)
    if cand.empty:
        return cand.assign(selected_by=pd.Series(dtype=str)), drops
    cand["_t"] = ~cand["in_timing"].astype(bool)
    cand["_p"] = ~cand["primary"].astype(bool)
    cand = cand.sort_values(["donor", "_t", "_p", "name"])
    kept_rows = []
    for _, grp in cand.groupby("donor", sort=True):
        first = grp.iloc[0]
        if len(grp) == 1:
            rule = "only"
        elif first["_t"] != grp.iloc[1]["_t"]:
            rule = "timing_table"
        elif first["_p"] != grp.iloc[1]["_p"]:
            rule = "primary"
        else:
            rule = "smallest_id"
        kept_rows.append(first.to_dict() | {"selected_by": rule})
    cohort = pd.DataFrame(kept_rows).drop(columns=["_t", "_p"]).reset_index(drop=True)
    drops["not_kept_for_donor"] = len(cand) - len(cohort)
    return cohort, drops


def segments_to_ascat(seg: pd.DataFrame, name: str) -> tuple[pd.DataFrame, int]:
    """PCAWG consensus segments -> ASCAT columns; NA copy-number rows are dropped and counted."""
    na = seg[["total_cn", "major_cn", "minor_cn"]].isna().any(axis=1)
    ok = seg[~na]
    out = pd.DataFrame(
        {
            "sample": name,
            "chr": _strip_chr(ok["chromosome"]).to_numpy(),
            "startpos": ok["start"].astype("int64").to_numpy(),
            "endpos": ok["end"].astype("int64").to_numpy(),
            "nMajor": ok["major_cn"].astype("int64").to_numpy(),
            "nMinor": ok["minor_cn"].astype("int64").to_numpy(),
        },
        columns=ASCAT_COLUMNS,
    )
    return out, int(na.sum())


def star_mean(seg: pd.DataFrame) -> float:
    """Length-weighted mean consensus `star` (reported only)."""
    s = seg[seg["star"].notna()]
    w = s["end"].astype(float) - s["start"].astype(float) + 1
    return float((s["star"].astype(float) * w).sum() / w.sum()) if w.sum() > 0 else float("nan")


def iter_segment_members(
    tar_path: Path, keep: set[str] | None
) -> Iterator[tuple[str, pd.DataFrame]]:
    """Stream per-aliquot segment files from the CN tarball (read as data, never extracted)."""
    with tarfile.open(tar_path, "r:gz") as tar:
        for member in tar:
            if not member.isfile():
                continue
            base = Path(member.name).name
            if not base.endswith(".txt"):
                continue
            name = base.split(".", 1)[0]
            if keep is not None and name not in keep:
                continue
            fh = tar.extractfile(member)
            if fh is None:
                continue
            yield name, pd.read_csv(fh, sep="\t", dtype={"chromosome": str})


def parse_maf(path: Path, keep: set[str], chunksize: int = 500_000) -> pd.DataFrame:
    """PASS-only consensus MAF -> SNVs (Variant_Type SNP, aliquot in `keep`, both counts present).
    Column names are matched case-insensitively (PCAWG spells `Start_position`)."""
    parts: list[pd.DataFrame] = []
    reader = pd.read_csv(
        path,
        sep="\t",
        usecols=lambda c: c.strip().lower() in MAF_MAP,
        dtype=str,
        chunksize=chunksize,
        comment=None,
    )
    for chunk in reader:
        chunk = chunk.rename(columns=lambda c: MAF_MAP[c.strip().lower()])
        chunk = chunk[(chunk["variant_type"] == "SNP") & chunk["barcode16"].isin(keep)]
        tref = pd.to_numeric(chunk["t_ref_count"], errors="coerce")
        talt = pd.to_numeric(chunk["t_alt_count"], errors="coerce")
        ok = tref.notna() & talt.notna()
        chunk = chunk[ok]
        part = pd.DataFrame(
            {
                "barcode16": chunk["barcode16"].astype("category"),
                "chr": _strip_chr(chunk["chr"]).astype("category"),
                "pos": chunk["pos"].astype("int64"),
                "ref": chunk["ref"].astype("category"),
                "alt": chunk["alt"].astype("category"),
                "t_ref_count": tref[ok].astype("int64"),
                "t_alt_count": talt[ok].astype("int64"),
            },
            columns=SNV_COLUMNS,
        )
        parts.append(part)
    if not parts:
        return pd.DataFrame(columns=SNV_COLUMNS)
    out: dict[str, Any] = {}
    for col in SNV_COLUMNS:
        if col in ("barcode16", "chr", "ref", "alt"):
            out[col] = union_categoricals([p[col] for p in parts])
        else:
            out[col] = pd.concat([p[col] for p in parts], ignore_index=True).to_numpy()
    return pd.DataFrame(out, columns=SNV_COLUMNS)


def donor_sex(clinical: pd.DataFrame) -> dict[str, str]:
    """icgc_donor_id -> "XX"/"XY"; unknown or missing sex is left out."""
    out: dict[str, str] = {}
    for donor, sex in zip(clinical["icgc_donor_id"], clinical["donor_sex"], strict=True):
        code = SEX_CODE.get(str(sex).strip().lower()) if pd.notna(sex) else None
        if code is not None and pd.notna(donor):
            out[str(donor)] = code
    return out


def read_id_lists(path: Path) -> tuple[set[str], list[str]]:
    """Ids from an exclusion/grey xlsx: donor sheets give icgc_donor_id, sample sheets aliquot_id.
    RNA-Seq sheets are skipped. Returns the ids and which id type came from which sheet."""
    ids: set[str] = set()
    used: list[str] = []
    for sheet, df in pd.read_excel(path, sheet_name=None).items():
        if "rna" in sheet.lower():
            continue
        if "icgc_donor_id" in df.columns:
            vals = {str(v).strip() for v in df["icgc_donor_id"].dropna()}
            used.append(f"icgc_donor_id from sheet {sheet!r} ({len(vals)})")
        elif "aliquot_id" in df.columns:
            vals = {str(v).strip() for v in df["aliquot_id"].dropna()}
            used.append(f"aliquot_id from sheet {sheet!r} ({len(vals)})")
        else:
            continue
        ids |= vals
    return ids, used


def _write_atomic_text(path: Path, text: str) -> None:
    part = path.with_name(path.name + ".part")
    part.write_text(text)
    part.replace(path)


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--chunksize", type=int, default=500_000)
    args = parser.parse_args(argv)
    src = pcawg_dir()
    out = src / "cohort"
    seg_dir = out / "segments"
    seg_dir.mkdir(parents=True, exist_ok=True)

    purity = pd.read_csv(src / PURITY_FILE, sep="\t")
    sheet = pd.read_csv(src / SAMPLE_SHEET, sep="\t", dtype=str)
    sheet = sheet[sheet["library_strategy"] == "WGS"]
    timing = pd.read_csv(src / TIMING_FILE, sep="\t", dtype={"uuid": str})
    clinical = pd.read_excel(src / CLINICAL_XLSX)
    exclusion, excl_used = read_id_lists(src / EXCLUSION_XLSX)
    grey, grey_used = read_id_lists(src / GREY_XLSX)

    segments = dict(iter_segment_members(src / CN_TAR, keep=None))
    cn_ids = set(segments)
    keep = cn_ids & set(purity["samplename"].astype(str))
    print(f"ICGC CN aliquots {len(cn_ids)}; with purity {len(keep)}; reading MAF", flush=True)
    snvs = parse_maf(src / MAF_FILE, keep, chunksize=args.chunksize)
    maf_ids = set(snvs["barcode16"].astype(str).unique())

    cohort, drops = select_aliquots(cn_ids, purity, maf_ids, sheet, timing, exclusion, grey)
    sexes = donor_sex(clinical)
    cohort["sex"] = cohort["donor"].map(sexes)
    stars: list[float] = []
    n_nas: list[int] = []
    for name in cohort["name"]:
        seg = segments[name]
        ascat, n_na = segments_to_ascat(seg, name)
        stars.append(star_mean(seg))
        n_nas.append(n_na)
        _write_atomic_text(seg_dir / f"{name}.segments.txt", ascat.to_csv(sep="\t", index=False))
    cohort["star_mean"] = stars
    cohort["n_na_segments"] = n_nas
    _write_atomic_text(out / "cohort.tsv", cohort[COHORT_COLUMNS].to_csv(sep="\t", index=False))

    kept = set(cohort["name"])
    snvs = snvs[snvs["barcode16"].astype(str).isin(kept)].reset_index(drop=True)
    for col in ("barcode16", "chr", "ref", "alt"):
        snvs[col] = snvs[col].cat.remove_unused_categories()
    part = out / "pcawg_snvs.parquet.part"
    snvs.to_parquet(part, index=False)
    part.replace(out / "pcawg_snvs.parquet")

    per = snvs.groupby("barcode16", observed=True).size()
    primary_strings = sorted(
        s for s in sheet["dcc_specimen_type"].dropna().unique() if s.startswith(PRIMARY_PREFIX)
    )
    counts = {
        "icgc_cn_aliquots": len(cn_ids),
        "candidates_considered": len(cn_ids | set(purity["samplename"].astype(str))),
        "drops": drops,
        "kept_aliquots": len(cohort),
        "kept_by_cancer_type": {
            str(k): int(v) for k, v in cohort["cancer_type"].value_counts().sort_index().items()
        },
        "cancer_type_source": {
            str(k): int(v) for k, v in cohort["cancer_type_source"].value_counts().items()
        },
        "selected_by": {str(k): int(v) for k, v in cohort["selected_by"].value_counts().items()},
        "grey_listed_kept": int(cohort["grey_listed"].sum()),
        "sex_unknown": int(cohort["sex"].isna().sum()),
        "sex": {str(k): int(v) for k, v in cohort["sex"].value_counts().items()},
        "na_segments_total": int(sum(n_nas)),
        "aliquots_with_na_segments": int(sum(1 for n in n_nas if n)),
        "snvs_total": len(snvs),
        "snvs_per_aliquot": {
            "min": int(per.min()),
            "q1": float(per.quantile(0.25)),
            "median": float(per.median()),
            "q3": float(per.quantile(0.75)),
            "max": int(per.max()),
        },
        "exclusion_ids_used": excl_used,
        "grey_ids_used": grey_used,
        "exclusion_rule": "aliquot dropped if its aliquot id or icgc_donor_id is listed",
        "primary_specimen_types_matched": primary_strings,
        "selection_rule": "per donor: in timing table, then 'Primary tumour*' specimen, then "
        "smallest aliquot id",
    }
    _write_atomic_text(out / "cohort_counts.json", json.dumps(counts, indent=2) + "\n")
    print(json.dumps(counts, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
