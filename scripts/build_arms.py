"""Generate src/onca/data/arms_<build>.tsv from UCSC cytoBand (centromere = acen bands)."""

from __future__ import annotations

import gzip
import hashlib
import io
import sys
from pathlib import Path

import httpx

sys.path.insert(0, str(Path(__file__).parents[1] / "src"))
from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length

SOURCES = {
    GenomeBuild.GRCH37: (
        "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/cytoBand.txt.gz",
        "f9b82309b2bca1eb9d91a5cb2c6aa0528351158e6e20b51d82cca36d01735cba",
    ),
    GenomeBuild.GRCH38: (
        "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cytoBand.txt.gz",
        "e514e48b0a12a516fd5231b44241a20a282f290bdd6131cadcddc6276ee26082",
    ),
}
ACROCENTRIC = {"13", "14", "15", "21", "22"}
OUT = Path(__file__).parents[1] / "src" / "onca" / "data"


def centromeres(text: str) -> dict[str, tuple[int, int]]:
    cen: dict[str, tuple[int, int]] = {}
    for line in text.splitlines():
        chrom, start, end, _band, stain = line.split("\t")
        if stain != "acen":
            continue
        c = chrom.removeprefix("chr")
        s, e = int(start), int(end)
        lo, hi = cen.get(c, (s, e))
        cen[c] = (min(lo, s), max(hi, e))
    return cen


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    for build, (url, sha) in SOURCES.items():
        raw = httpx.get(url, follow_redirects=True, timeout=120).content
        actual = hashlib.sha256(raw).hexdigest()
        if actual != sha:
            raise SystemExit(f"{url}: checksum {actual} != pinned {sha}")
        with gzip.open(io.BytesIO(raw)) as f:
            cen = centromeres(f.read().decode())
        lines = [f"# source: {url}", f"# sha256: {sha}", "chromosome\tarm\tstart\tend"]
        for c in AUTOSOMES:
            acen_start, acen_end = cen[c]
            if c not in ACROCENTRIC:
                lines.append(f"{c}\tp\t1\t{acen_start}")
            lines.append(f"{c}\tq\t{acen_end + 1}\t{chromosome_length(build, c)}")
        (OUT / f"arms_{build.value}.tsv").write_text("\n".join(lines) + "\n")
        print(f"wrote arms_{build.value}.tsv")


if __name__ == "__main__":
    main()
