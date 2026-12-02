"""GDC open somatic MAFs for TCGA tumours that the MC3 public MAF leaves without SNVs.

Lists open-access WXS Masked Somatic Mutation files on the Genomic Data Commons and picks, for each
QC-pass, Onca-doubled tumour with no MC3 PASS SNVs, one DNA (analyte D) MAF of its primary tumour.
Whole-genome-amplified aliquots (W, G, X) are dropped: amplification distorts variant allele
fractions, which mutation timing depends on. The picked MAFs are downloaded, filtered to PASS SNVs
with at least two callers, lifted hg38 to hg19 and written as a parquet in the MC3 cache layout.
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import time
from collections import Counter
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import httpx
import pandas as pd

from onca.config import data_dir
from onca.reference.build import QC_PASS
from scripts.validation import _common
from scripts.validation.fetch_mc3 import sha256_file
from scripts.validation.mutation_timing import barcode16

GDC_FILES = "https://api.gdc.cancer.gov/files"
GDC_DATA = "https://api.gdc.cancer.gov/data"
DATA_TYPE = "Masked Somatic Mutation"
KEEP_ANALYTE = "D"
AMPLIFIED_ANALYTES = frozenset("WGX")
PRIMARY = "Primary Tumor"
MIN_CALLERS = 2
CHAIN_URL = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz"
CHAIN_NAME = "hg38ToHg19.over.chain.gz"
SNV_RULE = (
    'Variant_Type == "SNP", GDC_FILTER empty (open masked MAFs have no FILTER column; GDC_FILTER '
    'flags gdc_pon and NonExonic), numeric t_ref_count and t_alt_count, '
    f">= {MIN_CALLERS} callers (callers split on ';')"
)
REQUIRED_COLUMNS = ("callers", "GDC_FILTER", "t_ref_count", "t_alt_count")
SNV_COLUMNS = ["chr", "pos", "ref", "alt", "t_ref_count", "t_alt_count"]
LIFT_DROPS = ("unmapped", "other_chromosome", "minus_strand")
_FIELDS = (
    "file_id,file_name,file_size,cases.submitter_id,cases.project.project_id,"
    "cases.samples.submitter_id,cases.samples.sample_type,"
    "cases.samples.portions.analytes.aliquots.submitter_id"
)
DROP_KEYS = ("not_target", "not_primary", "amplified_dna", "other_analyte", "duplicate")


@dataclass(frozen=True)
class MafPick:
    case: str
    barcode16: str
    aliquot: str
    file_id: str
    file_name: str
    project: str


def analyte(barcode: str) -> str:
    return barcode[19] if len(barcode) > 19 else ""


def fetch_maf_listing(client: httpx.Client) -> list[dict[str, Any]]:
    def eq(field: str, value: str) -> dict[str, Any]:
        return {"op": "=", "content": {"field": field, "value": value}}

    filters = {
        "op": "and",
        "content": [
            eq("cases.project.program.name", "TCGA"),
            eq("data_type", DATA_TYPE),
            eq("access", "open"),
            eq("experimental_strategy", "WXS"),
            eq("data_format", "MAF"),
        ],
    }
    resp = client.get(
        GDC_FILES,
        params={
            "filters": json.dumps(filters),
            "fields": _FIELDS,
            "format": "JSON",
            "size": "20000",
        },
        timeout=300,
    )
    resp.raise_for_status()
    data = resp.json()["data"]
    hits: list[dict[str, Any]] = data["hits"]
    total = data.get("pagination", {}).get("total", len(hits))
    if total > len(hits):
        raise RuntimeError(
            f"GDC listing truncated: {len(hits)} of {total} files returned; "
            "raise the size or page the request"
        )
    return hits


def _aliquots(sample: Mapping[str, Any]) -> list[str]:
    return [
        a["submitter_id"]
        for p in sample.get("portions", [])
        for an in p.get("analytes", [])
        for a in an.get("aliquots", [])
    ]


def select_mafs(
    hits: Sequence[Mapping[str, Any]], targets: set[str], all_candidates: bool = False
) -> tuple[list[MafPick], dict[str, int]]:
    """One open MAF per target tumour (barcode16), plus counts of what was dropped and why.

    Each hit lists the tumour and its matched normal; normal samples are ignored. Target
    membership is checked first, so a non-target sample is always not_target. A target tumour
    sample that is not a primary tumour counts as not_primary. A hit with several tumour
    aliquots yields one candidate per aliquot. Of several MAFs for one tumour the lowest file_id
    is kept; with all_candidates every one is returned (sorted by barcode16, file_id) so the
    caller can choose by SNV count (see build_snv_parquet)."""
    drops = dict.fromkeys(DROP_KEYS, 0)
    best: dict[str, MafPick] = {}
    every: list[MafPick] = []
    for h in hits:
        for case in h["cases"]:
            project = case["project"]["project_id"]
            for s in case["samples"]:
                stype = s.get("sample_type", "")
                if "Normal" in stype:
                    continue
                for aliquot in _aliquots(s):
                    code = barcode16(aliquot)
                    if code not in targets:
                        drops["not_target"] += 1
                        continue
                    if stype != PRIMARY:
                        drops["not_primary"] += 1
                        continue
                    letter = analyte(aliquot)
                    if letter in AMPLIFIED_ANALYTES:
                        drops["amplified_dna"] += 1
                        continue
                    if letter != KEEP_ANALYTE:
                        drops["other_analyte"] += 1
                        continue
                    pick = MafPick(
                        case["submitter_id"], code, aliquot, h["file_id"], h["file_name"], project
                    )
                    if all_candidates:
                        every.append(pick)
                        continue
                    current = best.get(code)
                    if current is None:
                        best[code] = pick
                    else:
                        drops["duplicate"] += 1
                        if pick.file_id < current.file_id:
                            best[code] = pick
    if all_candidates:
        return sorted(every, key=lambda p: (p.barcode16, p.file_id)), drops
    return [best[k] for k in sorted(best)], drops


def untimed_targets(
    labels: pd.DataFrame, summary: pd.DataFrame, mc3_snvs: pd.DataFrame
) -> pd.DataFrame:
    """ASCAT QC-pass, Onca-doubled, non-excluded tumours with no MC3 PASS SNVs.

    Columns: case, barcode16, cancer_type."""
    excluded = labels["excluded"].fillna("").astype(str).str.strip() != ""
    doubled = labels["wgd"].astype(str).str.strip() == "True"
    wanted = set(labels.loc[doubled & ~excluded, "case"])
    s = summary[summary["QC"].astype(str).str.strip() == QC_PASS].copy()
    s = s[s["name"].isin(wanted)]
    s["barcode16"] = s["barcodeTumour"].map(barcode16)
    with_snvs = set(mc3_snvs["barcode16"].astype(str))
    s = s[~s["barcode16"].isin(with_snvs)].drop_duplicates("barcode16")
    out = s.rename(columns={"name": "case"})[["case", "barcode16", "cancer_type"]]
    return out.sort_values("case").reset_index(drop=True)


def parse_maf(path: Path) -> pd.DataFrame:
    """Unflagged SNVs called by at least MIN_CALLERS callers, hg38, chr prefix stripped."""
    maf = pd.read_csv(path, sep="\t", comment="#", dtype=str, low_memory=False)
    missing = [c for c in REQUIRED_COLUMNS if c not in maf.columns]
    if missing:
        raise ValueError(f"missing columns: {', '.join(missing)}")
    ref = pd.to_numeric(maf["t_ref_count"], errors="coerce")
    alt = pd.to_numeric(maf["t_alt_count"], errors="coerce")
    n_callers = maf["callers"].fillna("").str.split(";").map(lambda c: len([x for x in c if x]))
    keep = (
        (maf["Variant_Type"] == "SNP")
        & maf["GDC_FILTER"].fillna("").isin(["", "PASS"])
        & ref.notna()
        & alt.notna()
        & (n_callers >= MIN_CALLERS)
    )
    m = maf[keep]
    out = pd.DataFrame(
        {
            "chr": m["Chromosome"].str.removeprefix("chr").to_numpy(),
            "pos": m["Start_Position"].astype("int64").to_numpy(),
            "ref": m["Reference_Allele"].to_numpy(),
            "alt": m["Tumor_Seq_Allele2"].to_numpy(),
            "t_ref_count": ref[keep].astype("int64").to_numpy(),
            "t_alt_count": alt[keep].astype("int64").to_numpy(),
        }
    )
    return out.reset_index(drop=True)


def lift_to_hg19(snv: pd.DataFrame, lifter: Any) -> tuple[pd.DataFrame, dict[str, int]]:
    """Lift 1-based hg38 SNVs to hg19; drop unmapped, other-chromosome and minus-strand ones.

    pyliftover works in 0-based coordinates, so positions are converted in and back out."""
    drops = dict.fromkeys(LIFT_DROPS, 0)
    poss: list[int] = []
    keep: list[int] = []
    for i, (chrom, pos) in enumerate(zip(snv["chr"], snv["pos"], strict=True)):
        res = lifter.convert_coordinate(f"chr{chrom}", int(pos) - 1)
        if not res:
            drops["unmapped"] += 1
            continue
        new_chrom, new_pos0, strand = res[0][0], res[0][1], res[0][2]
        if new_chrom.removeprefix("chr") != chrom:
            drops["other_chromosome"] += 1
            continue
        if strand != "+":
            drops["minus_strand"] += 1
            continue
        keep.append(i)
        poss.append(int(new_pos0) + 1)
    out = snv.iloc[keep].copy().reset_index(drop=True)
    out["pos"] = pd.Series(poss, dtype="int64")
    return out, drops


def build_snv_parquet(
    picks: Sequence[MafPick],
    maf_dir: Path,
    out: Path,
    lifter: Any,
    chain_path: Path | None = None,
    select_drops: Mapping[str, int] | None = None,
) -> dict[str, Any]:
    """Parse and lift every pick's MAF, keep the MAF with most PASS SNVs per tumour (ties by
    lowest file_id), write the hg19 parquet and a .meta.json beside it."""
    parsed: dict[str, tuple[MafPick, pd.DataFrame]] = {}
    duplicates = 0
    for pick in sorted(picks, key=lambda p: (p.barcode16, p.file_id)):
        snv = parse_maf(maf_dir / f"{pick.file_id}.maf.gz")
        cur = parsed.get(pick.barcode16)
        if cur is None:
            parsed[pick.barcode16] = (pick, snv)
            continue
        duplicates += 1
        if len(snv) > len(cur[1]):
            parsed[pick.barcode16] = (pick, snv)
    frames: list[pd.DataFrame] = []
    tumours: dict[str, dict[str, Any]] = {}
    lift_totals = dict.fromkeys(LIFT_DROPS, 0)
    for code in sorted(parsed):
        pick, snv = parsed[code]
        lifted, drops = lift_to_hg19(snv, lifter)
        for k, v in drops.items():
            lift_totals[k] += v
        tumours[code] = {
            "file_id": pick.file_id,
            "aliquot": pick.aliquot,
            "project": pick.project,
            "n_snv_hg38": len(snv),
            "n_snv_hg19": len(lifted),
            "drops": drops,
        }
        frames.append(lifted.assign(barcode16=code))
    cols = ["barcode16", *SNV_COLUMNS]
    df = pd.concat(frames, ignore_index=True)[cols] if frames else pd.DataFrame(columns=cols)
    out.parent.mkdir(parents=True, exist_ok=True)
    df.to_parquet(out, index=False)
    meta: dict[str, Any] = {
        "n_tumours": len(tumours),
        "n_snv_hg19": len(df),
        "listing_date": dt.date.today().isoformat(),
        "chain_sha256": sha256_file(chain_path) if chain_path else None,
        "snv_rule": SNV_RULE,
        "select_drops": dict(select_drops or {}),
        "duplicate_mafs_dropped": duplicates,
        "liftover_drops": lift_totals,
        "tumours": tumours,
    }
    out.with_suffix(".meta.json").write_text(json.dumps(meta, indent=2))
    return meta


def _download(
    url: str, target: Path, client: httpx.Client, attempts: int = 4, backoff: float = 5.0
) -> None:
    """Stream to target.part then rename; an existing non-empty target is kept."""
    if target.exists() and target.stat().st_size > 0:
        return
    target.parent.mkdir(parents=True, exist_ok=True)
    partial = target.with_suffix(target.suffix + ".part")
    for attempt in range(attempts):
        try:
            with client.stream("GET", url, follow_redirects=True, timeout=300) as resp:
                resp.raise_for_status()
                with partial.open("wb") as fh:
                    for block in resp.iter_bytes(1 << 20):
                        fh.write(block)
            partial.replace(target)
            return
        except httpx.HTTPError:
            if attempt == attempts - 1:
                raise
            time.sleep(backoff * 2**attempt)


def _load_lifter(chain_path: Path) -> Any:
    # imported late: only needed when lifting
    from pyliftover import LiftOver  # type: ignore[import-untyped]

    return LiftOver(str(chain_path))


def _targets(args: argparse.Namespace, summary: pd.DataFrame) -> pd.DataFrame:
    if args.targets == "untimed":
        labels = pd.read_csv(data_dir() / "validation" / "evolution_labels.tsv", sep="\t")
        mc3 = pd.read_parquet(
            data_dir() / "validation" / "mc3" / "mc3_pass_snvs.parquet", columns=["barcode16"]
        )
        return untimed_targets(labels, summary, mc3)
    if not args.gate_cases:
        raise SystemExit("--targets gate needs --gate-cases <tsv with a 'case' column>")
    cases = set(pd.read_csv(args.gate_cases, sep="\t")["case"])
    s = summary[summary["QC"].astype(str).str.strip() == QC_PASS]
    s = s[s["name"].isin(cases)].copy()
    s["barcode16"] = s["barcodeTumour"].map(barcode16)
    s = s.rename(columns={"name": "case"})[["case", "barcode16", "cancer_type"]]
    return s.drop_duplicates("barcode16").sort_values("case").reset_index(drop=True)


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--targets", choices=["untimed", "gate"], required=True)
    ap.add_argument("--gate-cases", type=Path)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args(argv)

    summary = pd.read_csv(_common.raw_dir() / "summary.tsv", sep="\t")
    targets = _targets(args, summary)
    print(f"targets: {len(targets)}")
    maf_dir = data_dir() / "validation" / "gdc_mafs"
    chain = data_dir() / "reference" / CHAIN_NAME
    with httpx.Client() as client:
        hits = fetch_maf_listing(client)
        picks, drops = select_mafs(hits, set(targets["barcode16"]), all_candidates=True)
        n_tumours = len({p.barcode16 for p in picks})
        print(f"listing: {len(hits)} files; {n_tumours} target tumours with a D MAF")
        print(f"select drops: {drops}")
        if not picks:
            raise SystemExit("BLOCKED: no target tumour has an open D MAF")
        _download(CHAIN_URL, chain, client)
        for i, p in enumerate(picks, 1):
            _download(f"{GDC_DATA}/{p.file_id}", maf_dir / f"{p.file_id}.maf.gz", client)
            if i % 25 == 0:
                print(f"downloaded {i}/{len(picks)}", flush=True)
    meta = build_snv_parquet(picks, maf_dir, args.out, _load_lifter(chain), chain, drops)
    by_type = Counter(
        targets.set_index("barcode16").loc[list(meta["tumours"]), "cancer_type"].tolist()
    )
    print(f"picked tumours: {meta['n_tumours']}; by cancer type: {dict(by_type)}")
    print(f"hg19 SNVs: {meta['n_snv_hg19']}; liftover drops: {meta['liftover_drops']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
