"""Data gate for the evolution path: what open PCAWG timing and copy-number files exist.

Lists the open PCAWG bucket (unauthenticated S3 ListObjectsV2 over HTTPS), saves the listing, and
downloads the small open files the validation needs (README files, WGD/MRCA timing per tumour, the
consensus copy-number tarballs and purity/ploidy). Per-segment timing ("allSegmentsTime") is looked
for in the listing and reported as present or absent. Everything goes to
ONCA_DATA_DIR/validation/pcawg/ with a sha256 manifest and gate.json.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
import xml.etree.ElementTree as ET
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import httpx

from onca.config import data_dir

BUCKET_URL = "https://object.genomeinformatics.org/icgc25k-open"
PREFIXES = [
    "PCAWG/evolution_and_heterogeneity/",
    "PCAWG/consensus_cnv/",
    "PCAWG/subclonal_reconstruction/",
    "PCAWG/consensus_snv_indel/",
    "PCAWG/donors_and_biospecimens/",
    "PCAWG/clinical_and_histology/",
]
GRITIC_RECORD_URL = "https://zenodo.org/api/records/12010145"
GRITIC_FILE = "PCAWG_timing_data.zip"
S3_NS = "{http://s3.amazonaws.com/doc/2006-03-01/}"
MAX_DOWNLOAD_BYTES = 5_000_000_000

# Files the validation needs, matched on the end of the key (all are open in the bucket).
WANTED_SUFFIXES = [
    "evolution_and_heterogeneity/README.md",
    "evolution_and_heterogeneity/2018-07-24-wgdMrcaTiming.txt",
    "evolution_and_heterogeneity/2018-07-25-timelineInfo.zip",
    "evolution_and_heterogeneity/icgc_sample_annotations_summary_table.txt",
    "consensus_cnv/README.md",
    "consensus_cnv/consensus.20170217.purity.ploidy.txt.gz",
    "consensus_cnv/consensus.20170119.somatic.cna.icgc.public.tar.gz",
    "consensus_cnv/consensus.20170119.somatic.cna.tcga.public.tar.gz",
    "consensus_cnv/consensus.20170119.somatic.cna.annotated.tar.gz",
    "subclonal_reconstruction/README.md",
    "consensus_snv_indel/final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz",
    "consensus_snv_indel/README.md",
    "donors_and_biospecimens/pcawg_sample_sheet.tsv",
    "donors_and_biospecimens/pcawg-exclusion-list.xlsx",
    "donors_and_biospecimens/pcawg-grey-list.xlsx",
    "clinical_and_histology/pcawg_donor_clinical_August2016_v9.xlsx",
    "clinical_and_histology/README.md",
]
PER_SEGMENT_TIMING_MARKER = "allSegmentsTime"


class GateError(Exception):
    """The PCAWG bucket could not be listed or a download failed."""


def pcawg_dir() -> Path:
    return data_dir() / "validation" / "pcawg"


def list_open_prefix(client: httpx.Client, prefix: str) -> list[dict[str, Any]]:
    """Every object under `prefix` as {key, size}, following continuation tokens."""
    rows: list[dict[str, Any]] = []
    token: str | None = None
    while True:
        params = {"list-type": "2", "prefix": prefix}
        if token:
            params["continuation-token"] = token
        resp = client.get(BUCKET_URL, params=params)
        if resp.status_code != 200:
            raise GateError(f"PCAWG open bucket refused the listing (HTTP {resp.status_code})")
        root = ET.fromstring(resp.text)
        for item in root.findall(f"{S3_NS}Contents"):
            rows.append(
                {
                    "key": item.findtext(f"{S3_NS}Key") or "",
                    "size": int(item.findtext(f"{S3_NS}Size") or 0),
                }
            )
        if (root.findtext(f"{S3_NS}IsTruncated") or "").lower() != "true":
            return rows
        token = root.findtext(f"{S3_NS}NextContinuationToken")
        if not token:
            raise GateError("PCAWG listing was truncated without a continuation token")


def select_downloads(listing: Sequence[dict[str, Any]]) -> list[dict[str, Any]]:
    return [r for r in listing if any(r["key"].endswith(s) for s in WANTED_SUFFIXES)]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def download(
    client: httpx.Client, key: str, dest: Path, attempts: int = 30, url: str | None = None
) -> None:
    """Stream one object to `dest` via a .part file, resuming (HTTP Range) after a dropped link.

    The open bucket often closes long transfers early, so a partial file is continued, not redone.
    """
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_name(dest.name + ".part")
    part.unlink(missing_ok=True)
    for attempt in range(1, attempts + 1):
        have = part.stat().st_size if part.exists() else 0
        headers = {"Range": f"bytes={have}-"} if have else {}
        try:
            with client.stream("GET", url or f"{BUCKET_URL}/{key}", headers=headers) as resp:
                if resp.status_code == 416:  # nothing left to fetch
                    part.replace(dest)
                    return
                if resp.status_code not in (200, 206):
                    raise GateError(f"download of {key} failed (HTTP {resp.status_code})")
                mode = "ab" if resp.status_code == 206 else "wb"
                with part.open(mode) as fh:
                    for chunk in resp.iter_bytes(1 << 20):
                        fh.write(chunk)
            part.replace(dest)
            return
        except httpx.TransportError as exc:
            if attempt == attempts:
                raise GateError(f"download of {key} failed: {exc}") from exc


def md5_file(path: Path) -> str:
    h = hashlib.md5()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def fetch_gritic(client: httpx.Client, dest_dir: Path) -> Path:
    """Download the GRITIC PCAWG timing zip from Zenodo and verify its published md5."""
    resp = client.get(GRITIC_RECORD_URL)
    if resp.status_code != 200:
        raise GateError(f"Zenodo record refused (HTTP {resp.status_code})")
    entry = next((f for f in resp.json().get("files", []) if f.get("key") == GRITIC_FILE), None)
    if entry is None:
        raise GateError(f"{GRITIC_FILE} not found in Zenodo record")
    expected = str(entry.get("checksum", "")).removeprefix("md5:")
    dest = dest_dir / "gritic" / GRITIC_FILE
    if not (dest.exists() and md5_file(dest) == expected):
        download(client, GRITIC_FILE, dest, url=entry["links"]["self"])
    if md5_file(dest) != expected:
        dest.unlink(missing_ok=True)
        raise GateError(f"{GRITIC_FILE} checksum mismatch (expected md5 {expected})")
    return dest


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gritic", action=argparse.BooleanOptionalAction, default=True)
    args = parser.parse_args(argv)
    out = pcawg_dir()
    out.mkdir(parents=True, exist_ok=True)
    with httpx.Client(timeout=120, follow_redirects=True) as client:
        listing: dict[str, list[dict[str, Any]]] = {
            p: list_open_prefix(client, p) for p in PREFIXES
        }
        (out / "listing.json").write_text(json.dumps(listing, indent=2) + "\n")
        flat = [r for rows in listing.values() for r in rows]
        wanted = select_downloads(flat)
        total = sum(r["size"] for r in wanted)
        if total > MAX_DOWNLOAD_BYTES:
            print(f"needed files total {total} bytes (> 5 GB); not downloading")
            return 2
        manifest: dict[str, Any] = {}
        for r in wanted:
            dest = out / r["key"].removeprefix("PCAWG/")
            if not dest.exists() or dest.stat().st_size != r["size"]:
                download(client, r["key"], dest)
            manifest[r["key"]] = {"size": r["size"], "sha256": sha256_file(dest)}
        if args.gritic:
            gritic = fetch_gritic(client, out)
            manifest[f"gritic/{GRITIC_FILE}"] = {
                "size": gritic.stat().st_size,
                "sha256": sha256_file(gritic),
            }
    per_segment = [r["key"] for r in flat if PER_SEGMENT_TIMING_MARKER in r["key"]]
    gate = {
        "per_segment_timing_open": bool(per_segment),
        "per_segment_timing_keys": per_segment,
        "downloaded": manifest,
    }
    (out / "gate.json").write_text(json.dumps(gate, indent=2) + "\n")
    print(json.dumps(gate, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
