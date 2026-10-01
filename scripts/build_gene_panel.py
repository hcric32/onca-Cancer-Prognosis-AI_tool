"""Generate src/onca/data/gene_panel_<version>.{tsv,meta.json} from OncoKB + TCGA GISTIC + CIViC
(spec §3).

Downloads the source databases into <data_dir>/panel_sources/ (never into the repo), records
URL, sha256 and UTC download time for each, applies the inclusion rule in `onca.panel`, adds
gene spans from ONE gene model (GENCODE release 46 basic) for both builds and writes the
versioned panel: GRCh38 spans from the v46 basic GTF, GRCh37 spans from the v46 lift37 basic GTF
for the same Ensembl gene ID, so a gene's span does not depend on the build (panel v1 used
GENCODE v19 for GRCh37; see review M5).

`--from-panel v1 --version v1.1` re-derives only the coordinates of an existing panel (same gene
list, roles and inclusion data) without re-downloading the mutable OncoKB / CIViC inputs.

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

VERSION = "v2"  # default for a full regeneration; v1 and v1.1 are published
GENCODE_RELEASE = "46"
_GENCODE = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human"
_CIVIC = "https://civicdb.org/downloads"
_CIVIC_RELEASE = "01-Sep-2026"
ARCHIVED = ("oncokb_cancer_gene_list", "civic_variant_summaries")  # mutable upstream inputs
SOURCES = {
    "oncokb_cancer_gene_list": "https://www.oncokb.org/api/v1/utils/cancerGeneList.txt",
    # Dated monthly CIViC release (pinned); update deliberately for a new panel version.
    "civic_variant_summaries": f"{_CIVIC}/{_CIVIC_RELEASE}/{_CIVIC_RELEASE}-VariantSummaries.tsv",
    "gencode_v46_basic_GRCh38": (
        f"{_GENCODE}/release_{GENCODE_RELEASE}/gencode.v{GENCODE_RELEASE}.basic.annotation.gtf.gz"
    ),
    "gencode_v46lift37_basic_GRCh37": (
        f"{_GENCODE}/release_{GENCODE_RELEASE}/GRCh37_mapping/"
        f"gencode.v{GENCODE_RELEASE}lift37.basic.annotation.gtf.gz"
    ),
}
GTF38, GTF37 = "gencode_v46_basic_GRCh38", "gencode_v46lift37_basic_GRCh37"
GENCODE_SOURCES = (GTF38, GTF37)
TCGA = {
    "gistic_thresholded": "all_thresholded.by_genes_whitelisted.tsv",
    "taylor_arm_calls": "PANCAN_ArmCallsAndAneuploidyScore_092817.txt",
}
COORDINATES = {
    "gene_model": f"GENCODE release {GENCODE_RELEASE} basic",
    "GRCh38": f"{GTF38}: gene span by symbol (longest span wins)",
    "GRCh37": f"{GTF37}: span of the same Ensembl gene ID as the GRCh38 span, same chromosome",
}
OUT = Path(__file__).parents[1] / "src" / "onca" / "data"
CHUNK = 1 << 20
RETRIES = 20
_GENE_NAME = re.compile(r'gene_name "([^"]+)"')
_GENE_ID = re.compile(r'gene_id "(ENSG\d+)')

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


def gtf_gene_records(path: Path) -> list[tuple[str, str, Span]]:
    """(unversioned Ensembl gene ID, gene_name, span) for `gene` lines on chr1-22/X/Y."""
    out: list[tuple[str, str, Span]] = []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if "\tgene\t" not in line:
                continue
            f = line.split("\t", 9)
            chrom = f[0].removeprefix("chr")
            if f[2] != "gene" or chrom not in CHROMOSOMES:
                continue
            name, gid = _GENE_NAME.search(f[8]), _GENE_ID.search(f[8])
            if name is None or gid is None:
                continue
            out.append((gid.group(1), name.group(1), (chrom, int(f[3]), int(f[4]))))
    return out


def gene_spans(records: list[tuple[str, str, Span]]) -> tuple[dict[str, Span], dict[str, str]]:
    """gene_name -> span (longest span wins) and gene_name -> Ensembl ID of that span."""
    spans: dict[str, Span] = {}
    ids: dict[str, str] = {}
    for gid, name, span in records:
        old = spans.get(name)
        if old is None or span[2] - span[1] > old[2] - old[1]:
            spans[name], ids[name] = span, gid
    return spans, ids


def spans_by_id(records: list[tuple[str, str, Span]]) -> dict[str, list[Span]]:
    out: dict[str, list[Span]] = {}
    for gid, _, span in records:
        out.setdefault(gid, []).append(span)
    return out


def lift_span(gid: str, chrom: str, lifted: dict[str, list[Span]]) -> Span | None:
    """The GRCh37 (lift37) span of Ensembl gene `gid` on `chrom`; longest if several."""
    cands = [s for s in lifted.get(gid, []) if s[0] == chrom]
    return max(cands, key=lambda s: s[2] - s[1]) if cands else None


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


def _outputs(version: str, force: bool) -> tuple[Path, Path]:
    tsv, meta_path = OUT / f"gene_panel_{version}.tsv", OUT / f"gene_panel_{version}.meta.json"
    if (tsv.exists() or meta_path.exists()) and not force:
        raise SystemExit(f"{tsv.name} exists; published panel versions are never edited (--force)")
    return tsv, meta_path


def recoordinate(from_version: str, version: str, force: bool) -> None:
    """Write panel `version`: panel `from_version` with GRCh37 spans re-derived from GENCODE
    v46 lift37 for the Ensembl gene of each GRCh38 span. Gene list, roles, inclusion data and
    GRCh38 spans are unchanged (asserted); only the GENCODE GTFs are downloaded."""
    tsv, meta_path = _outputs(version, force)
    old = pd.read_csv(
        OUT / f"gene_panel_{from_version}.tsv", sep="\t", dtype=str, keep_default_na=False
    )
    old_meta = json.loads((OUT / f"gene_panel_{from_version}.meta.json").read_text())
    src_dir = data_dir() / "panel_sources"
    paths = {n: src_dir / SOURCES[n].rsplit("/", 1)[-1] for n in GENCODE_SOURCES}
    with httpx.Client() as client:
        gencode = {n: download(SOURCES[n], paths[n], client, reuse=True) for n in GENCODE_SOURCES}
    spans38, ids38 = gene_spans(gtf_gene_records(paths[GTF38]))
    lifted = spans_by_id(gtf_gene_records(paths[GTF37]))
    used38: dict[str, str] = old_meta["inputs"]["coordinate_symbol_fallbacks"].get("GRCh38", {})
    new = old.copy()
    partial: dict[str, dict[str, int]] = {}
    for i, row in old.iterrows():
        gene, chrom = str(row["gene"]), str(row["chromosome"])
        name = used38.get(gene, gene)
        span38 = (chrom, int(row["start_GRCh38"]), int(row["end_GRCh38"]))
        if spans38.get(name) != span38:
            raise SystemExit(f"{gene}: GRCh38 span {spans38.get(name)} != published {span38}")
        span37 = lift_span(ids38[name], chrom, lifted)
        if span37 is None or span37[2] > chromosome_length(GenomeBuild.GRCH37, chrom):
            raise SystemExit(f"{gene}: no usable GRCh37 lift37 span for {ids38[name]}")
        new.loc[i, "start_GRCh37"], new.loc[i, "end_GRCh37"] = str(span37[1]), str(span37[2])
        len37, len38 = span37[2] - span37[1] + 1, span38[2] - span38[1] + 1
        if len37 != len38:
            partial[gene] = {"length_GRCh37": len37, "length_GRCh38": len38}
    moved = (new["start_GRCh37"] != old["start_GRCh37"]) | (new["end_GRCh37"] != old["end_GRCh37"])
    changed = int(moved.sum())
    new.to_csv(tsv, sep="\t", index=False, lineterminator="\n")
    sources = {k: v for k, v in old_meta["sources"].items() if not k.startswith("gencode_")}
    sources.update({n: {**gencode[n], "release": GENCODE_RELEASE} for n in GENCODE_SOURCES})
    old37 = [v["url"] for k, v in old_meta["sources"].items() if k.endswith("GRCh37")]
    meta = {
        "version": version,
        "derived_from": from_version,
        "generated_at": _utc(),
        "sources": sources,
        "coordinates": COORDINATES,
        "coordinate_changes": {
            "from_version": from_version,
            "from_GRCh37_source": old37[0] if old37 else None,
            "genes_with_changed_GRCh37_span": changed,
            "length_differs_between_builds": partial,
        },
        "thresholds": old_meta["thresholds"],
        "counts": old_meta["counts"],
        "inputs": {**old_meta["inputs"], "coordinate_symbol_fallbacks": {"GRCh38": used38}},
        "notes": [
            f"{version} is {from_version} with only the GRCh37 coordinates re-derived (same "
            f"{len(new)} genes, roles, inclusion and TCGA/CIViC fields; GRCh38 spans unchanged): "
            f"both builds now use one gene model, GENCODE release {GENCODE_RELEASE} basic "
            "(GRCh37 via the official lift37 mapping of the same Ensembl gene ID).",
            f"{changed} of {len(new)} GRCh37 spans changed relative to {from_version} "
            "(GENCODE v19).",
            "coordinate_changes.length_differs_between_builds lists genes whose lift37 span "
            "length differs from GRCh38 (partial liftover).",
            *old_meta["notes"],
        ],
    }
    meta_path.write_text(json.dumps(meta, indent=2) + "\n")
    print(f"panel {version}: {len(new)} genes; {changed} GRCh37 spans changed; partial {partial}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--force", action="store_true", help="overwrite an existing panel version")
    ap.add_argument("--version", default=VERSION, help=f"panel version to write ({VERSION})")
    ap.add_argument(
        "--from-panel",
        metavar="VERSION",
        help="only re-derive the coordinates of this published panel (v1 -> --version v1.1)",
    )
    args = ap.parse_args()
    if args.from_panel:
        recoordinate(args.from_panel, args.version, args.force)
        return
    tsv, meta_path = _outputs(args.version, args.force)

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
    spans38, ids38 = gene_spans(gtf_gene_records(paths[GTF38]))
    lifted = spans_by_id(gtf_gene_records(paths[GTF37]))
    coords: dict[GenomeBuild, dict[str, Span]] = {b: {} for b in GenomeBuild}
    fallbacks: dict[str, str] = {}
    for gene in panel["gene"]:
        era = to_gistic.get(gene, gene).split("|")[0]
        names = list(dict.fromkeys([gene, era, *aliases.get(gene, [])]))
        span, used = resolve_span(gene, names, spans38, taken)
        if span is None or used is None:
            continue
        coords[GenomeBuild.GRCH38][gene] = span
        if used != gene:
            fallbacks[gene] = used
        if (span37 := lift_span(ids38[used], span[0], lifted)) is not None:
            coords[GenomeBuild.GRCH37][gene] = span37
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
    for build in GenomeBuild:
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
        "version": args.version,
        "generated_at": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "sources": sources,
        "coordinates": COORDINATES,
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
            "coordinate_symbol_fallbacks": {"GRCh38": fallbacks},
        },
        "notes": generic_notes(n_pancan, n_recur),
    }
    meta_path.write_text(json.dumps(meta, indent=2) + "\n")

    print(f"panel {args.version}: {len(panel)} genes {dict(roles)}; dropped {len(dropped)}")
    print(json.dumps(inclusion))
    for gene, direction, ctype in (("ERBB2", "amp", "BRCA"), ("CDKN2A", "del", "GBM")):
        freq = rec.loc[gene, f"{direction}_by_type"][ctype]
        print(f"sanity {gene} {direction} {ctype}: {freq:.3f}")
    myc = sorted(rec.loc["MYC", "amp_by_type"].items(), key=lambda x: -x[1])[:5]
    print("sanity MYC amp top types:", ", ".join(f"{t}:{f:.3f}" for t, f in myc))


if __name__ == "__main__":
    main()
