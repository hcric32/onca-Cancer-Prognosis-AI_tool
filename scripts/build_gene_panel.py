"""Generate src/onca/data/gene_panel_v1.{tsv,meta.json} from OncoKB + TCGA GISTIC + CIViC (spec §3).

Downloads the source databases into <data_dir>/panel_sources/ (never into the repo), records
URL, sha256 and UTC download time for each, applies the inclusion rule in `onca.panel`, adds
GENCODE gene spans for GRCh37 (v19) and GRCh38 (v46 basic) and writes the versioned panel.

TCGA inputs come from <data_dir>/validation/pancanatlas/ (`onca validation fetch`).
OncoKB genes are matched to GISTIC rows by Entrez ID (GISTIC uses 2015-era symbols, e.g. WHSC1
for NSD2), and to GENCODE by symbol, falling back to the GISTIC-era symbol and then to a unique
OncoKB alias. Published panel versions are never edited: existing outputs need --force.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import re
import shutil
import sys
from datetime import UTC, datetime
from pathlib import Path

import httpx
import pandas as pd

sys.path.insert(0, str(Path(__file__).parents[1] / "src"))
from onca.config import data_dir
from onca.genome import CHROMOSOMES, GenomeBuild, chromosome_length
from onca.panel import (
    AMP_TYPES,
    DEL_TYPES,
    MIN_TYPE_SIZE,
    PANCAN_MIN_FREQ,
    PER_TYPE_MIN_FREQ,
    civic_cn_genes,
    count_pancan_qualified,
    recurrence,
    select_panel,
)
from onca.reference.pancanatlas import read_gistic_thresholded, read_taylor

VERSION = "v1"
_GENCODE = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human"
_CIVIC = "https://civicdb.org/downloads"
_CIVIC_RELEASE = "01-Sep-2026"
ARCHIVED = ("oncokb_cancer_gene_list", "civic_variant_summaries")  # mutable upstream inputs
SOURCES = {
    "oncokb_cancer_gene_list": "https://www.oncokb.org/api/v1/utils/cancerGeneList.txt",
    # Dated monthly CIViC release (pinned); update deliberately for a new panel version.
    "civic_variant_summaries": f"{_CIVIC}/{_CIVIC_RELEASE}/{_CIVIC_RELEASE}-VariantSummaries.tsv",
    "gencode_v19_GRCh37": f"{_GENCODE}/release_19/gencode.v19.annotation.gtf.gz",
    "gencode_v46_basic_GRCh38": f"{_GENCODE}/release_46/gencode.v46.basic.annotation.gtf.gz",
}
GTF = {
    GenomeBuild.GRCH37: "gencode_v19_GRCh37",
    GenomeBuild.GRCH38: "gencode_v46_basic_GRCh38",
}
TCGA = {
    "gistic_thresholded": "all_thresholded.by_genes_whitelisted.tsv",
    "taylor_arm_calls": "PANCAN_ArmCallsAndAneuploidyScore_092817.txt",
}
OUT = Path(__file__).parents[1] / "src" / "onca" / "data"
CHUNK = 1 << 20
RETRIES = 20
_GENE_NAME = re.compile(r'gene_name "([^"]+)"')

Span = tuple[str, int, int]


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(CHUNK), b""):
            h.update(block)
    return h.hexdigest()


def _utc(ts: float | None = None) -> str:
    when = datetime.now(UTC) if ts is None else datetime.fromtimestamp(ts, UTC)
    return when.strftime("%Y-%m-%dT%H:%M:%SZ")


def download(url: str, dest: Path, client: httpx.Client, reuse: bool) -> dict[str, str]:
    """Stream `url` to `dest`, resuming a partial `.part` file (HTTP Range) on dropped connections.

    `reuse` keeps an already-complete `dest` (used for immutable GENCODE releases); its
    `downloaded_at` is then the file's modification time.
    """
    dest.parent.mkdir(parents=True, exist_ok=True)
    if reuse and dest.exists():
        return {"url": url, "sha256": sha256(dest), "downloaded_at": _utc(dest.stat().st_mtime)}
    part = dest.with_suffix(dest.suffix + ".part")
    if not reuse:
        part.unlink(missing_ok=True)
    for attempt in range(1, RETRIES + 1):
        have = part.stat().st_size if part.exists() else 0
        headers = {"Range": f"bytes={have}-"} if have else {}
        try:
            with client.stream(
                "GET", url, headers=headers, follow_redirects=True, timeout=300
            ) as resp:
                if resp.status_code == 416:  # already complete
                    break
                resp.raise_for_status()
                mode = "ab" if have and resp.status_code == 206 else "wb"
                with part.open(mode) as fh:
                    for chunk in resp.iter_bytes(CHUNK):
                        fh.write(chunk)
            break
        except httpx.TransportError as exc:
            print(f"{dest.name}: attempt {attempt}/{RETRIES} interrupted ({exc}); resuming")
    else:
        raise SystemExit(f"{url}: download failed after {RETRIES} attempts")
    part.replace(dest)
    return {"url": url, "sha256": sha256(dest), "downloaded_at": _utc()}


def archive(path: Path, digest: str, src_dir: Path) -> Path:
    """Keep an immutable copy at <src_dir>/archive/<sha256>/<filename> (outside the repo)."""
    if sha256(path) != digest:
        raise SystemExit(f"{path}: sha256 does not match {digest}")
    dest = src_dir / "archive" / digest / path.name
    if not dest.exists():
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(path, dest)
    return dest


def generic_notes(n_pancan: int, n_recur: int) -> list[str]:
    return [
        f"{n_pancan} of {n_recur} recurrence-included genes (inclusion tcga_recurrence or "
        f"both) qualify via the {PANCAN_MIN_FREQ:.1%} pan-cancer threshold alone (computed from "
        f"unrounded frequencies); the other {n_recur - n_pancan} qualify only via >= "
        f"{PER_TYPE_MIN_FREQ:.0%} in a cancer type with >= {MIN_TYPE_SIZE} tumours.",
        "tcga_pancan_freq in the TSV is rounded to 4 dp (tcga_top_cancer_types to 3 dp); a "
        "rounded value equal to a threshold does not imply the unrounded value meets it.",
        "OncoKB genes with a blank Gene Type (and INSUFFICIENT_EVIDENCE / NEITHER) are "
        "ineligible; only ONCOGENE, TSG and ONCOGENE_AND_TSG enter the rule "
        "(see inputs.oncokb_gene_type_counts).",
        "OncoKB genes are matched to GISTIC rows by Entrez ID (OncoKB 'Entrez Gene ID' = "
        "GISTIC 'Locus ID'), falling back to the symbol, because GISTIC uses older symbols "
        "(see inputs.gistic_symbol_matches).",
        "Raw OncoKB and CIViC inputs are archived locally at "
        "<data_dir>/panel_sources/archive/<sha256>/<filename> (outside the repo).",
    ]


def gtf_gene_spans(path: Path) -> dict[str, Span]:
    """gene_name -> (chromosome, start, end) from `gene` lines on chr1-22/X/Y; longest span wins."""
    spans: dict[str, Span] = {}
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if "\tgene\t" not in line:
                continue
            f = line.split("\t", 9)
            chrom = f[0].removeprefix("chr")
            if f[2] != "gene" or chrom not in CHROMOSOMES:
                continue
            m = _GENE_NAME.search(f[8])
            if m is None:
                continue
            start, end = int(f[3]), int(f[4])
            old = spans.get(m.group(1))
            if old is None or end - start > old[2] - old[1]:
                spans[m.group(1)] = (chrom, start, end)
    return spans


def gistic_symbols(path: Path, oncokb: pd.DataFrame) -> dict[str, str]:
    """OncoKB Hugo symbol -> GISTIC row symbol, matched by Entrez ID, then by symbol."""
    ids = pd.read_csv(path, sep="\t", usecols=[0, 1], dtype=str)
    by_locus: dict[str, list[str]] = {}
    for sym, locus in zip(ids["Gene Symbol"], ids["Locus ID"], strict=True):
        by_locus.setdefault(locus, []).append(sym)
    symbols = set(ids["Gene Symbol"])
    out: dict[str, str] = {}
    for hugo, entrez in zip(oncokb["Hugo Symbol"], oncokb["Entrez Gene ID"], strict=True):
        cands = by_locus.get(entrez, [])
        if hugo in cands or (not cands and hugo in symbols):
            out[hugo] = hugo
        elif cands:
            out[hugo] = sorted(cands)[0]
    return out


def resolve_span(
    gene: str, names: list[str], spans: dict[str, Span], taken: set[str]
) -> tuple[Span | None, str | None]:
    for name in names:
        if name in spans and (name == gene or name not in taken):
            return spans[name], name
    return None, None


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--force", action="store_true", help="overwrite an existing panel version")
    args = ap.parse_args()
    tsv, meta_path = OUT / f"gene_panel_{VERSION}.tsv", OUT / f"gene_panel_{VERSION}.meta.json"
    if (tsv.exists() or meta_path.exists()) and not args.force:
        raise SystemExit(f"{tsv.name} exists; published panel versions are never edited (--force)")

    src_dir = data_dir() / "panel_sources"
    paths = {name: src_dir / url.rsplit("/", 1)[-1] for name, url in SOURCES.items()}
    with httpx.Client() as client:
        sources = {
            name: download(url, paths[name], client, reuse=name.startswith("gencode_"))
            for name, url in SOURCES.items()
        }
        for name, info in sources.items():
            print(f"downloaded {name}: {info['sha256']}")
    for name in ARCHIVED:
        print(f"archived {name}: {archive(paths[name], sources[name]['sha256'], src_dir)}")

    tcga_dir = data_dir() / "validation" / "pancanatlas"
    for name, fname in TCGA.items():
        sources[name] = {"url": str(fname), "sha256": sha256(tcga_dir / fname), "downloaded_at": ""}

    oncokb = pd.read_csv(
        paths["oncokb_cancer_gene_list"], sep="\t", dtype=str, keep_default_na=False
    )
    type_counts = {str(k): int(v) for k, v in oncokb["Gene Type"].value_counts().items()}
    eligible = oncokb[oncokb["Gene Type"].isin(AMP_TYPES | DEL_TYPES)]
    to_gistic = gistic_symbols(tcga_dir / TCGA["gistic_thresholded"], eligible)
    gistic = read_gistic_thresholded(
        tcga_dir / TCGA["gistic_thresholded"], genes=set(to_gistic.values())
    )
    back = {g: h for h, g in to_gistic.items()}
    if len(back) != len(to_gistic):
        raise SystemExit("two OncoKB genes map to the same GISTIC row")
    gistic = gistic.loc[[g for g in gistic.index if g in back]]
    gistic.index = pd.Index([back[g] for g in gistic.index])
    taylor = read_taylor(tcga_dir / TCGA["taylor_arm_calls"])
    typed = [p for p in gistic.columns if p in taylor.index]
    rec = recurrence(gistic, taylor["cancer_type"])
    civic_df = pd.read_csv(
        paths["civic_variant_summaries"], sep="\t", dtype=str, keep_default_na=False
    )
    civic = civic_cn_genes(civic_df)
    panel = select_panel(eligible, rec, civic)

    # Coordinates.
    aliases = {
        h: [a.strip() for a in al.split(",") if a.strip()]
        for h, al in zip(oncokb["Hugo Symbol"], oncokb["Gene Aliases"], strict=True)
    }
    taken = set(oncokb["Hugo Symbol"])
    coords: dict[GenomeBuild, dict[str, Span]] = {b: {} for b in GTF}
    fallbacks: dict[str, dict[str, str]] = {b.value: {} for b in GTF}
    for build, key in GTF.items():
        spans = gtf_gene_spans(paths[key])
        for gene in panel["gene"]:
            era = to_gistic.get(gene, gene).split("|")[0]
            names = list(dict.fromkeys([gene, era, *aliases.get(gene, [])]))
            span, used = resolve_span(gene, names, spans, taken)
            if span is not None and used is not None:
                coords[build][gene] = span
                if used != gene:
                    fallbacks[build.value][gene] = used
    dropped: list[dict[str, str]] = []
    keep = []
    for gene in panel["gene"]:
        c37, c38 = coords[GenomeBuild.GRCH37].get(gene), coords[GenomeBuild.GRCH38].get(gene)
        if c37 is None or c38 is None:
            missing = [
                b.value
                for b, c in ((GenomeBuild.GRCH37, c37), (GenomeBuild.GRCH38, c38))
                if c is None
            ]
            dropped.append({"gene": gene, "reason": "no coordinates in " + ",".join(missing)})
        elif c37[0] != c38[0]:
            dropped.append({"gene": gene, "reason": f"chromosome differs ({c37[0]} vs {c38[0]})"})
        elif any(
            c[2] > chromosome_length(b, c[0])
            for b, c in ((GenomeBuild.GRCH37, c37), (GenomeBuild.GRCH38, c38))
        ):
            dropped.append({"gene": gene, "reason": "span beyond chromosome end"})
        else:
            keep.append(gene)
    panel = panel[panel["gene"].isin(keep)].copy()
    for build in GTF:
        panel[f"start_{build.value}"] = [coords[build][g][1] for g in panel["gene"]]
        panel[f"end_{build.value}"] = [coords[build][g][2] for g in panel["gene"]]
    panel["chromosome"] = [coords[GenomeBuild.GRCH38][g][0] for g in panel["gene"]]
    order = {c: i for i, c in enumerate(CHROMOSOMES)}
    panel["_o"] = panel["chromosome"].map(order)
    panel = panel.sort_values(["_o", "start_GRCh38", "gene"])
    cols = [
        "gene", "role", "chromosome", "start_GRCh37", "end_GRCh37", "start_GRCh38",
        "end_GRCh38", "inclusion", "tcga_pancan_freq", "tcga_top_cancer_types", "civic_ids",
    ]  # fmt: skip
    OUT.mkdir(parents=True, exist_ok=True)
    panel[cols].to_csv(tsv, sep="\t", index=False, lineterminator="\n")

    roles = panel["role"].value_counts()
    n_recur = int((panel["inclusion"] != "civic_evidence").sum())
    n_pancan = count_pancan_qualified(panel, rec)  # unrounded frequencies
    inclusion = {
        f"{r}/{i}": int(n) for (r, i), n in panel.groupby(["role", "inclusion"]).size().items()
    }
    meta = {
        "version": VERSION,
        "generated_at": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "sources": sources,
        "thresholds": {
            "per_type_min_freq": PER_TYPE_MIN_FREQ,
            "pancan_min_freq": PANCAN_MIN_FREQ,
            "min_type_size": MIN_TYPE_SIZE,
        },
        "counts": {
            "oncogene": int(roles.get("oncogene", 0)),
            "tumour_suppressor": int(roles.get("tumour_suppressor", 0)),
            "total": len(panel),
            "by_role_and_inclusion": inclusion,
            "recurrence_genes": n_recur,
            "recurrence_genes_meeting_pancan_threshold": n_pancan,
            "dropped_no_coordinates": dropped,
        },
        "inputs": {
            "oncokb_gene_type_counts": type_counts,
            "oncokb_eligible_genes": len(eligible),
            "oncokb_genes_without_gistic_row": sorted(
                set(eligible["Hugo Symbol"]) - set(rec.index)
            ),
            "tcga_patients_with_cancer_type": len(typed),
            "tcga_cancer_types_used": sorted(next(iter(rec["amp_by_type"]), {})),
            "gistic_symbol_matches": {h: g for h, g in sorted(to_gistic.items()) if h != g},
            "coordinate_symbol_fallbacks": fallbacks,
        },
        "notes": generic_notes(n_pancan, n_recur),
    }
    meta_path.write_text(json.dumps(meta, indent=2) + "\n")

    print(f"panel {VERSION}: {len(panel)} genes {dict(roles)}; dropped {len(dropped)}")
    print(json.dumps(inclusion))
    for gene, direction, ctype in (("ERBB2", "amp", "BRCA"), ("CDKN2A", "del", "GBM")):
        freq = rec.loc[gene, f"{direction}_by_type"][ctype]
        print(f"sanity {gene} {direction} {ctype}: {freq:.3f}")
    myc = sorted(rec.loc["MYC", "amp_by_type"].items(), key=lambda x: -x[1])[:5]
    print("sanity MYC amp top types:", ", ".join(f"{t}:{f:.3f}" for t, f in myc))


if __name__ == "__main__":
    main()
