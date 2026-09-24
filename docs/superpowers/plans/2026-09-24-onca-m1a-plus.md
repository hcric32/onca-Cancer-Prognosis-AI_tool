# Onca M1a+ — Extended Genome-State Analyses Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Add the aneuploidy score and arm calls, gene-level copy-number states for a panel built from databases, LOH fraction and homozygous deletions, and wGII to Onca. Validate each against independent published TCGA data using thresholds registered in advance. Derive every result's `validated` status from a committed validation-status file.

**Architecture:** This follows M1a's pattern exactly: one tool per analysis, each implementing the existing tool contract (`onca.tools.base`).
- A new `onca.annotation` module serves committed, versioned data files: 39-arm boundaries per genome build, and a gene panel generated reproducibly from OncoKB, TCGA GISTIC recurrence and CIViC.
- A new `onca.validation_status` module replaces the hard-coded CIN "unvalidated" rule.
- PanCanAtlas files are downloaded with pinned checksums: Taylor 2018 arm calls, ABSOLUTE, and GISTIC2 thresholded gene calls. They feed the panel generator and the new concordance tests.

**Tech Stack:** Python 3.12, pydantic v2, pandas, httpx, typer, pytest, mypy --strict, ruff; pixi on WSL2 (linux-64). No new dependencies.

**Spec:** `docs/superpowers/specs/2026-09-24-onca-m1a-plus-design.md`. Parent: `docs/superpowers/specs/2026-09-24-onca-design.md`.

## Global Constraints

- Python `3.12.*`; `mypy --strict` on `src/` passes; `ruff check` and `ruff format --check` pass; `pixi run test`, `test-r`, `check-files` pass.
- Git runs in Windows Git Bash. pixi, python and R run in WSL: `wsl -e bash -lc "cd /mnt/c/Users/Harry/OneDrive/Desktop/ideas/onca && ~/.pixi/bin/pixi run <cmd>"`.
- **Never commit genomic or validation data.** Downloads go under `ONCA_DATA_DIR` (default `~/onca-data`). Only derived annotation files go under `src/onca/data/`: arm boundaries, the gene panel and its metadata, and the validation status.
- Every tool implements the existing contract. Tools never skip or fail silently. `data` is deterministic for identical inputs and versions.
- The baseline copy number for every new tool is `round(ploidy)`, where ploidy is the caller-supplied value if present, otherwise the length-weighted mean autosomal copy number (identical to `PloidyTool`). Segment length is inclusive (`end - start + 1`).
- **39 autosomal arms**: 1p…12q, 13q, 14q, 15q, 16p…20q, 21q, 22q. Chromosomes 13, 14, 15, 21 and 22 have q arms only. Chromosome X is not called.
- The gene-panel inclusion rule is exactly as in spec §3: OncoKB ONCOGENE/TSG, plus TCGA recurrence in the matching direction (≥ 2% in at least one cancer type with ≥ 50 primary tumours, or ≥ 0.5% pan-cancer) **or** CIViC copy-number evidence.
- Pre-registered thresholds (spec §6) are committed **before** any concordance run and are never changed after results are seen.
- Commit messages end with a Co-Authored-By trailer naming the authoring model.

## Review Focus

1. **A tumour with WGD** (ploidy ≈ 4): arm, gene and wGII calls must be relative to baseline 4, not 2. A 4-copy arm in a tetraploid genome is *neutral*. *Pinned in Tasks 5, 6, 8.*
2. **Partial or sparse input** (a panel gene or arm only partly covered by segments): expect `not_called`/`not_covered` or a `partial` flag, never a confident call. *Pinned in Tasks 5 and 6.*
3. **A deep deletion inside an otherwise gained gene** (a focal homozygous deletion of part of CDKN2A): expect `deep_deletion`, the clinically meaningful call. *Pinned in Task 6.*
4. **Input on GRCh37 vs GRCh38**: arm boundaries and gene coordinates must come from the matching build. *Pinned in Tasks 1, 3, 6.*
5. **A tool that fails validation**: its `validated` flag and user-facing caveat must follow the status file with no code change. *Pinned in Task 4.*

---

## File Structure

```
scripts/build_arms.py                         # generator: UCSC cytoBand → arms_*.tsv
scripts/build_gene_panel.py                   # generator: OncoKB + GISTIC + CIViC + GENCODE → gene_panel_v1.*
src/onca/data/arms_GRCh37.tsv                 # committed, derived
src/onca/data/arms_GRCh38.tsv
src/onca/data/gene_panel_v1.tsv               # committed, derived
src/onca/data/gene_panel_v1.meta.json         # sources, checksums, dates, thresholds, counts
src/onca/data/validation_status.json          # committed; feature → validated/evidence/date
src/onca/annotation.py                        # arms(build), gene_panel(build), panel_version()
src/onca/panel.py                             # pure panel-selection functions (tested)
src/onca/reference/pancanatlas.py             # parsers for Taylor / ABSOLUTE / GISTIC files
src/onca/validation_status.py                 # load status, tool_validated(), feature_validated()
src/onca/tools/aneuploidy.py                  # AneuploidyTool
src/onca/tools/gene_cn.py                     # GeneCnTool
src/onca/tools/loh.py                         # LohTool
src/onca/tools/wgii.py                        # WgiiTool
(modified) src/onca/tools/genome_state.py     # + ploidy_and_baseline()
(modified) src/onca/reference/sources.py, fetch.py, build.py, store.py
(modified) src/onca/analysis.py, cli.py, tools/registry.py, tools/cin_signatures.py
(modified) docs/validation/concordance-thresholds.md, docs/contracts/results.schema.json
tests/test_annotation.py, test_panel.py, test_pancanatlas.py, test_validation_status.py,
tests/test_aneuploidy.py, test_gene_cn.py, test_loh.py, test_wgii.py
tests/concordance/test_pancanatlas_concordance.py
```

---

### Task 1: Arm boundaries (annotation, part 1)

**Files:**
- Create: `scripts/build_arms.py`, `src/onca/data/arms_GRCh37.tsv`, `src/onca/data/arms_GRCh38.tsv`, `src/onca/annotation.py`
- Test: `tests/test_annotation.py`

**Interfaces:**
- Consumes: `onca.genome.GenomeBuild`, `chromosome_length`, `AUTOSOMES`.
- Produces:
  - `annotation.TAYLOR_ARMS: tuple[str, ...]` (the 39 arm names in order)
  - `annotation.Arm` (frozen dataclass: `chromosome: str`, `arm: str` (`"p"|"q"`), `start: int`, `end: int`; properties `name` → e.g. `"8q"`, `length`)
  - `annotation.arms(build: GenomeBuild) -> tuple[Arm, ...]` (in `TAYLOR_ARMS` order)

UCSC `cytoBand` is 0-based half-open. For each chromosome the centromere is the union of its `acen` bands, `[acen_start, acen_end)`. The 1-based p arm is `1 … acen_start` and the q arm is `acen_end + 1 … chromosome_length`. For example, GRCh37 chr1 gives p = 1–121,500,000 and q = 128,900,001–249,250,621.

- [ ] **Step 1: Write the generator `scripts/build_arms.py`**

```python
"""Generate src/onca/data/arms_<build>.tsv from UCSC cytoBand (centromere = acen bands)."""

from __future__ import annotations

import gzip
import hashlib
import io
import sys
from pathlib import Path

import httpx

sys.path.insert(0, str(Path(__file__).parents[1] / "src"))
from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length  # noqa: E402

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
        cen = centromeres(gzip.open(io.BytesIO(raw)).read().decode())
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
```

- [ ] **Step 2: Run the generator** — `pixi run python scripts/build_arms.py`.
Expected output: `wrote arms_GRCh37.tsv` and `wrote arms_GRCh38.tsv`. Check `grep -P "^1\t" src/onca/data/arms_GRCh37.tsv`, which should give `1 p 1 121500000` and `1 q 128900001 249250621`.

- [ ] **Step 3: Write failing tests** — `tests/test_annotation.py`

```python
import pytest

from onca.annotation import TAYLOR_ARMS, arms
from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length


def test_taylor_arms_are_39() -> None:
    assert len(TAYLOR_ARMS) == 39
    assert TAYLOR_ARMS[:2] == ("1p", "1q")
    assert "13p" not in TAYLOR_ARMS and "13q" in TAYLOR_ARMS
    assert TAYLOR_ARMS[-1] == "22q"


@pytest.mark.parametrize("build", list(GenomeBuild))
def test_arms_match_taylor_order_and_tile_chromosomes(build: GenomeBuild) -> None:
    a = arms(build)
    assert tuple(x.name for x in a) == TAYLOR_ARMS
    for chrom in AUTOSOMES:
        mine = [x for x in a if x.chromosome == chrom]
        assert mine[-1].end == chromosome_length(build, chrom)
        assert all(x.start >= 1 and x.start <= x.end for x in mine)
        if len(mine) == 2:
            assert mine[0].end < mine[1].start  # p before q, centromere gap between


def test_grch37_chr1_matches_ucsc() -> None:
    p, q = arms(GenomeBuild.GRCH37)[:2]
    assert (p.start, p.end, q.start, q.end) == (1, 121_500_000, 128_900_001, 249_250_621)
    assert p.length == 121_500_000


def test_builds_differ() -> None:
    assert arms(GenomeBuild.GRCH37)[0].end != arms(GenomeBuild.GRCH38)[0].end
```

- [ ] **Step 4: Run to verify failure** — `pixi run pytest tests/test_annotation.py -v`. Expected: `ModuleNotFoundError: onca.annotation`.

- [ ] **Step 5: Implement `src/onca/annotation.py`**

```python
"""Genome annotation: chromosome arms and the copy-number gene panel (M1a+ spec §3)."""

from __future__ import annotations

from dataclasses import dataclass
from functools import cache
from importlib.resources import files

from onca.genome import GenomeBuild

TAYLOR_ARMS: tuple[str, ...] = (
    *(f"{c}{a}" for c in range(1, 13) for a in "pq"),
    "13q", "14q", "15q",
    *(f"{c}{a}" for c in range(16, 21) for a in "pq"),
    "21q", "22q",
)


@dataclass(frozen=True)
class Arm:
    chromosome: str
    arm: str
    start: int
    end: int

    @property
    def name(self) -> str:
        return f"{self.chromosome}{self.arm}"

    @property
    def length(self) -> int:
        return self.end - self.start + 1


def _data_text(name: str) -> str:
    return files("onca").joinpath("data", name).read_text()


@cache
def arms(build: GenomeBuild) -> tuple[Arm, ...]:
    rows = [
        line.split("\t")
        for line in _data_text(f"arms_{build.value}.tsv").splitlines()
        if line and not line.startswith("#") and not line.startswith("chromosome")
    ]
    by_name = {f"{c}{a}": Arm(c, a, int(s), int(e)) for c, a, s, e in rows}
    return tuple(by_name[n] for n in TAYLOR_ARMS)
```

- [ ] **Step 6: Run tests, lint, typecheck** — PASS. Confirm the package data ships: `pixi run python -c "from onca.annotation import arms; from onca.genome import GenomeBuild; print(len(arms(GenomeBuild.GRCH38)))"` prints `39`.

- [ ] **Step 7: Commit** — `feat: chromosome-arm annotation (39 Taylor arms, GRCh37/38)`.

---

### Task 2: PanCanAtlas validation data — download and parsers

**Files:**
- Modify: `src/onca/reference/sources.py`, `src/onca/reference/fetch.py`, `src/onca/cli.py`
- Create: `src/onca/reference/pancanatlas.py`
- Test: `tests/test_pancanatlas.py`

**Interfaces:**
- Produces:
  - `sources.PANCANATLAS: tuple[Source, ...]` with keys `taylor_arms`, `absolute`, `gistic_thresholded`
  - `fetch.fetch_pancanatlas(dest_dir: Path, client: httpx.Client | None = None) -> Path`
  - CLI `onca validation fetch`, writing to `data_dir()/validation/pancanatlas`
  - `pancanatlas.patient_barcode(sample: str) -> str` (first 12 characters)
  - `pancanatlas.is_primary(sample: str) -> bool` (characters 14–15 == `"01"`)
  - `pancanatlas.read_taylor(path) -> pd.DataFrame`: index = patient; columns `cancer_type`, `aneuploidy_score` (float) and one column per `TAYLOR_ARMS` name (float −1/0/1, NaN = not called); primary tumours only; first sample per patient
  - `pancanatlas.read_absolute(path) -> pd.DataFrame`: index = patient; columns `ploidy`, `genome_doublings`, `purity`; `call status == "called"`; primary only
  - `pancanatlas.read_gistic_thresholded(path, genes: set[str] | None = None, chunksize: int = 2000) -> pd.DataFrame`: index = gene symbol, columns = patient barcodes (primary, first aliquot per patient), int8 values −2…2

File facts (verified 2026-09-24):
- **Taylor file** uses `\r` line endings. Its header is `Sample, Type, Aneuploidy Score, 1p, …, 12q, 13 (13q), 14 (14q), 15 (15q), 16p, …, 20q, 21 (21q), 22 (22q)`. Sample IDs are 15 characters (e.g. `TCGA-18-3406-01`). Arm values are −1, 0, 1 or blank.
- **ABSOLUTE table** columns: `array, sample, call status, purity, ploidy, Genome doublings, …`. `array` is the 15-character sample ID.
- **GISTIC** header: `Gene Symbol, Locus ID, Cytoband, <aliquot barcodes>`.

- [ ] **Step 1: Add sources** — append to `src/onca/reference/sources.py`:

```python
_GDC = "https://api.gdc.cancer.gov/data"

PANCANATLAS: tuple[Source, ...] = (
    Source(
        "taylor_arms",
        f"{_GDC}/4c35f34f-b0f3-4891-8794-4840dd748aad",
        "PANCAN_ArmCallsAndAneuploidyScore_092817.txt",
        "c8a7f3dd059a5dc3b66b85ba53c0a6d0cd6c20be71e72b843b0eff7318e8a23c",
    ),
    Source(
        "absolute",
        f"{_GDC}/4f277128-f793-4354-a13d-30cc7fe9f6b5",
        "TCGA_mastercalls.abs_tables_JSedit.fixed.txt",
        "f430a975433d82e0098d7405619d4f12a0c765fcd97e7d63cc9b1de7f2d763cd",
    ),
    Source(
        "gistic_thresholded",
        f"{_GDC}/7d64377f-2cea-4ee3-917f-8fcfbcd999e7",
        "all_thresholded.by_genes_whitelisted.tsv",
        "2385dbf568458ae943c51b6f29b1e933ebb5b83acb03e783cb89ccaf241abfb1",
    ),
)
```
The controller replaces `f430a975433d82e0098d7405619d4f12a0c765fcd97e7d63cc9b1de7f2d763cd` and `2385dbf568458ae943c51b6f29b1e933ebb5b83acb03e783cb89ccaf241abfb1` with the verified values before dispatch.

- [ ] **Step 2: Write failing tests** — `tests/test_pancanatlas.py`

```python
from pathlib import Path

import numpy as np

from onca.annotation import TAYLOR_ARMS
from onca.reference.pancanatlas import (
    is_primary, patient_barcode, read_absolute, read_gistic_thresholded, read_taylor,
)

ARM_HEADER = ["1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q", "5p", "5q", "6p", "6q", "7p",
              "7q", "8p", "8q", "9p", "9q", "10p", "10q", "11p", "11q", "12p", "12q",
              "13 (13q)", "14 (14q)", "15 (15q)", "16p", "16q", "17p", "17q", "18p", "18q",
              "19p", "19q", "20p", "20q", "21 (21q)", "22 (22q)"]


def test_barcodes() -> None:
    assert patient_barcode("TCGA-18-3406-01A-01D-1234-01") == "TCGA-18-3406"
    assert is_primary("TCGA-18-3406-01") and not is_primary("TCGA-18-3406-11")


def test_read_taylor_handles_cr_line_endings_and_blanks(tmp_path: Path) -> None:
    header = "\t".join(["Sample", "Type", "Aneuploidy Score", *ARM_HEADER])
    row1 = "\t".join(["TCGA-AA-0001-01", "BRCA", "2", "-1", "", *["0"] * 37])
    row2 = "\t".join(["TCGA-AA-0001-11", "BRCA", "9", *["1"] * 39])  # normal: dropped
    p = tmp_path / "t.txt"
    p.write_text("\r".join([header, row1, row2]) + "\r")
    t = read_taylor(p)
    assert list(t.index) == ["TCGA-AA-0001"]
    assert t.loc["TCGA-AA-0001", "cancer_type"] == "BRCA"
    assert t.loc["TCGA-AA-0001", "aneuploidy_score"] == 2
    assert t.loc["TCGA-AA-0001", "1p"] == -1 and np.isnan(t.loc["TCGA-AA-0001", "1q"])
    assert set(TAYLOR_ARMS) <= set(t.columns)


def test_read_absolute_keeps_called_primaries(tmp_path: Path) -> None:
    p = tmp_path / "a.txt"
    p.write_text(
        "array\tsample\tcall status\tpurity\tploidy\tGenome doublings\n"
        "TCGA-AA-0001-01\tx\tcalled\t0.6\t3.8\t1.0\n"
        "TCGA-AA-0002-01\tx\tlow purity\t0.1\t2.0\t0.0\n"
    )
    a = read_absolute(p)
    assert list(a.index) == ["TCGA-AA-0001"]
    assert a.loc["TCGA-AA-0001", "genome_doublings"] == 1.0


def test_read_gistic_filters_genes_and_primaries(tmp_path: Path) -> None:
    p = tmp_path / "g.tsv"
    p.write_text(
        "Gene Symbol\tLocus ID\tCytoband\tTCGA-AA-0001-01A-11D-X-01\tTCGA-AA-0001-10A-01D-X-01\n"
        "MYC\t4609\t8q24.21\t2\t0\n"
        "GAPDH\t2597\t12p13.31\t0\t0\n"
    )
    g = read_gistic_thresholded(p, genes={"MYC"})
    assert list(g.index) == ["MYC"] and list(g.columns) == ["TCGA-AA-0001"]
    assert int(g.loc["MYC", "TCGA-AA-0001"]) == 2
```

- [ ] **Step 3: Run to verify failure** — `ModuleNotFoundError: onca.reference.pancanatlas`.

- [ ] **Step 4: Implement `src/onca/reference/pancanatlas.py`**

```python
"""Parsers for TCGA PanCanAtlas validation files (Taylor 2018, ABSOLUTE, GISTIC2)."""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from onca.annotation import TAYLOR_ARMS


def patient_barcode(sample: str) -> str:
    return sample[:12]


def is_primary(sample: str) -> bool:
    return sample[13:15] == "01"


def _first_per_patient(df: pd.DataFrame, id_col: str) -> pd.DataFrame:
    df = df[df[id_col].map(is_primary)].copy()
    df["patient"] = df[id_col].map(patient_barcode)
    return df.sort_values(id_col).drop_duplicates("patient").set_index("patient")


def read_taylor(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", lineterminator="\r", dtype=str, keep_default_na=False)
    df = df[df["Sample"].str.len() > 0]
    df.columns = [c.split(" (")[-1].rstrip(")") if "(" in c else c for c in df.columns]
    df = _first_per_patient(df, "Sample")
    out = pd.DataFrame(index=df.index)
    out["cancer_type"] = df["Type"]
    out["aneuploidy_score"] = pd.to_numeric(df["Aneuploidy Score"], errors="coerce")
    for arm in TAYLOR_ARMS:
        out[arm] = pd.to_numeric(df[arm], errors="coerce")
    return out


def read_absolute(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t")
    df = df[df["call status"] == "called"]
    df = _first_per_patient(df, "array")
    return pd.DataFrame(
        {
            "ploidy": df["ploidy"].astype(float),
            "genome_doublings": df["Genome doublings"].astype(float),
            "purity": df["purity"].astype(float),
        }
    )


def read_gistic_thresholded(
    path: Path, genes: set[str] | None = None, chunksize: int = 2000
) -> pd.DataFrame:
    header = pd.read_csv(path, sep="\t", nrows=0).columns.tolist()
    samples = sorted(c for c in header[3:] if is_primary(c))
    keep: dict[str, str] = {}
    for s in samples:
        keep.setdefault(patient_barcode(s), s)
    cols = ["Gene Symbol", *keep.values()]
    parts = []
    for chunk in pd.read_csv(
        path, sep="\t", usecols=cols, chunksize=chunksize,
        dtype={c: "int8" for c in keep.values()},
    ):
        if genes is not None:
            chunk = chunk[chunk["Gene Symbol"].isin(genes)]
        parts.append(chunk)
    df = pd.concat(parts).drop_duplicates("Gene Symbol").set_index("Gene Symbol")
    df.columns = [patient_barcode(c) for c in df.columns]
    return df
```

- [ ] **Step 5: Add `fetch_pancanatlas`** to `src/onca/reference/fetch.py`:

```python
def fetch_pancanatlas(dest_dir: Path, client: httpx.Client | None = None) -> Path:
    own = client is None
    http = client or httpx.Client()
    try:
        for s in PANCANATLAS:
            download(s, dest_dir, http)
    finally:
        if own:
            http.close()
    return dest_dir
```
Import `PANCANATLAS` from `onca.reference.sources`. Add a CLI sub-app `validation` with a `fetch` command, mirroring `reference fetch` (location warnings, `data_dir()/validation/pancanatlas`, echo the directory).

- [ ] **Step 6: Tests** — add to `tests/test_fetch.py` a `fetch_pancanatlas` test with `httpx.MockTransport` and monkeypatched `PANCANATLAS` (two tiny sources with correct sha256), asserting both files are written. Run `pixi run test`, `lint`, `typecheck` → PASS.

- [ ] **Step 7: Real download** — `pixi run onca validation fetch`. Expected: three files in `~/onca-data/validation/pancanatlas`, checksums matching. Report the sizes.

- [ ] **Step 8: Commit** — `feat: PanCanAtlas validation data sources, parsers and 'onca validation fetch'`.

---

### Task 3: Gene panel built from databases (annotation, part 2)

**Files:**
- Create: `src/onca/panel.py`, `scripts/build_gene_panel.py`, `src/onca/data/gene_panel_v1.tsv`, `src/onca/data/gene_panel_v1.meta.json`
- Modify: `src/onca/annotation.py`
- Test: `tests/test_panel.py`, extend `tests/test_annotation.py`

**Interfaces:**
- Produces:
  - `panel.PER_TYPE_MIN_FREQ = 0.02`, `panel.PANCAN_MIN_FREQ = 0.005`, `panel.MIN_TYPE_SIZE = 50`
  - `panel.recurrence(gistic: pd.DataFrame, cancer_type: pd.Series) -> pd.DataFrame`. Index = gene; columns `amp_pancan`, `del_pancan` (fractions over all patients with a type), `amp_by_type`, `del_by_type` (dict of type → fraction, only types with ≥ `MIN_TYPE_SIZE` patients).
  - `panel.civic_cn_genes(civic: pd.DataFrame) -> dict[str, dict[str, list[str]]]`: gene → `{"amp": [variant_ids], "del": [...]}`. Uses rows with `feature_type == "Gene"` and upper-cased `variant` in `CIVIC_AMP = {"AMPLIFICATION"}` or `CIVIC_DEL = {"DELETION", "LOSS", "COPY NUMBER LOSS", "HOMOZYGOUS DELETION", "DEEP DELETION"}`.
  - `panel.select_panel(oncokb: pd.DataFrame, rec: pd.DataFrame, civic: dict[...]) -> pd.DataFrame`, with columns `gene, role, inclusion, tcga_pancan_freq, tcga_top_cancer_types, civic_ids`.
  - `annotation.PanelGene` (frozen dataclass: `gene, role, chromosome, start, end, inclusion`)
  - `annotation.gene_panel(build) -> tuple[PanelGene, ...]` (sorted by chromosome order then start)
  - `annotation.panel_version() -> str` (`"v1"`)

**Selection rule** (spec §3). OncoKB `Gene Type` is one of `ONCOGENE`, `TSG`, `ONCOGENE_AND_TSG`, `NEITHER`, `INSUFFICIENT_EVIDENCE`.
- The **amplification candidate** is met if the type is ONCOGENE or ONCOGENE_AND_TSG, and either (`amp_pancan ≥ 0.005` or any `amp_by_type ≥ 0.02`) or CIViC amp evidence exists.
- The **deletion candidate** is the same but for TSG / ONCOGENE_AND_TSG with `del_*` values and CIViC del evidence.
- If exactly one candidate is met, `role` is `oncogene` or `tumour_suppressor` accordingly. If both are met, the role is the direction with the higher pan-cancer frequency. Ties or CIViC-only-both go to `oncogene`.
- `inclusion` is `tcga_recurrence`, `civic_evidence` or `both`, for the chosen direction.
- `tcga_top_cancer_types` is `"TYPE:0.123;TYPE:0.045"`: types ≥ 0.02 in the chosen direction, descending, rounded to 3 dp. It is `""` if none.

- [ ] **Step 1: Write failing tests** — `tests/test_panel.py`

```python
import pandas as pd

from onca.panel import civic_cn_genes, recurrence, select_panel


def _gistic() -> tuple[pd.DataFrame, pd.Series]:
    patients = [f"P{i:03d}" for i in range(100)]
    g = pd.DataFrame(0, index=["ERBB2", "CDKN2A", "TP53", "GENEX"], columns=patients, dtype="int8")
    g.loc["ERBB2", patients[:5]] = 2          # 10% of BRCA (first 50), 5% pan-cancer
    g.loc["CDKN2A", patients[60:70]] = -2     # 20% of GBM (last 50), 10% pan-cancer
    g.loc["GENEX", patients[:1]] = 2          # 2% BRCA, 1% pan-cancer (but not an OncoKB gene)
    types = pd.Series(["BRCA"] * 50 + ["GBM"] * 50, index=patients)
    return g, types


def test_recurrence_by_type_and_pancan() -> None:
    g, t = _gistic()
    rec = recurrence(g, t)
    assert rec.loc["ERBB2", "amp_pancan"] == 0.05
    assert rec.loc["ERBB2", "amp_by_type"]["BRCA"] == 0.10
    assert rec.loc["CDKN2A", "del_by_type"]["GBM"] == 0.20


def test_small_types_excluded_from_by_type() -> None:
    g, _ = _gistic()
    t = pd.Series(["BRCA"] * 60 + ["TINY"] * 40, index=g.columns)  # TINY has 40 < 50
    rec = recurrence(g, t)
    assert set(rec.loc["ERBB2", "amp_by_type"]) == {"BRCA"}


def test_civic_cn_genes_ignores_exon_deletions() -> None:
    civic = pd.DataFrame({
        "feature_type": ["Gene"] * 4,
        "gene": ["ERBB2", "EGFR", "PTEN", "CDKN2A"],
        "variant": ["AMPLIFICATION", "EXON 19 DELETION", "LOSS", "Deletion"],
        "variant_id": [1, 2, 3, 4],
    })
    got = civic_cn_genes(civic)
    assert got["ERBB2"]["amp"] == ["1"]
    assert "EGFR" not in got
    assert got["PTEN"]["del"] == ["3"] and got["CDKN2A"]["del"] == ["4"]


def test_select_panel_applies_rule() -> None:
    g, t = _gistic()
    oncokb = pd.DataFrame({
        "Hugo Symbol": ["ERBB2", "CDKN2A", "TP53", "GENEX", "KRAS"],
        "Gene Type": ["ONCOGENE", "TSG", "TSG", "NEITHER", "ONCOGENE"],
    })
    civic = {"KRAS": {"amp": ["9"], "del": []}}
    panel = select_panel(oncokb, recurrence(g, t), civic).set_index("gene")
    assert panel.loc["ERBB2", "role"] == "oncogene"
    assert panel.loc["ERBB2", "inclusion"] == "tcga_recurrence"
    assert panel.loc["ERBB2", "tcga_top_cancer_types"] == "BRCA:0.100"
    assert panel.loc["CDKN2A", "role"] == "tumour_suppressor"
    assert panel.loc["KRAS", "inclusion"] == "civic_evidence"
    assert "TP53" not in panel.index      # no deletions, no CIViC evidence
    assert "GENEX" not in panel.index     # not an OncoKB oncogene/TSG
```

- [ ] **Step 2: Run to verify failure**, then **implement `src/onca/panel.py`**

```python
"""Database-derived copy-number gene panel selection (M1a+ spec §3). Pure functions."""

from __future__ import annotations

import pandas as pd

PER_TYPE_MIN_FREQ = 0.02
PANCAN_MIN_FREQ = 0.005
MIN_TYPE_SIZE = 50
CIVIC_AMP = frozenset({"AMPLIFICATION"})
CIVIC_DEL = frozenset({"DELETION", "LOSS", "COPY NUMBER LOSS", "HOMOZYGOUS DELETION", "DEEP DELETION"})
AMP_TYPES = frozenset({"ONCOGENE", "ONCOGENE_AND_TSG"})
DEL_TYPES = frozenset({"TSG", "ONCOGENE_AND_TSG"})


def recurrence(gistic: pd.DataFrame, cancer_type: pd.Series) -> pd.DataFrame:
    patients = [p for p in gistic.columns if p in cancer_type.index]
    g = gistic[patients]
    types = cancer_type.loc[patients]
    sizes = types.value_counts()
    big = [t for t, n in sizes.items() if n >= MIN_TYPE_SIZE]
    amp, dele = (g == 2), (g == -2)
    out = pd.DataFrame(index=g.index)
    out["amp_pancan"] = amp.mean(axis=1)
    out["del_pancan"] = dele.mean(axis=1)
    amp_by = {t: amp.loc[:, (types == t).to_numpy()].mean(axis=1) for t in big}
    del_by = {t: dele.loc[:, (types == t).to_numpy()].mean(axis=1) for t in big}
    out["amp_by_type"] = [{t: float(amp_by[t][gene]) for t in big} for gene in g.index]
    out["del_by_type"] = [{t: float(del_by[t][gene]) for t in big} for gene in g.index]
    return out


def civic_cn_genes(civic: pd.DataFrame) -> dict[str, dict[str, list[str]]]:
    out: dict[str, dict[str, list[str]]] = {}
    rows = civic[civic["feature_type"] == "Gene"]
    for gene, variant, vid in zip(rows["gene"], rows["variant"], rows["variant_id"], strict=True):
        v = str(variant).strip().upper()
        kind = "amp" if v in CIVIC_AMP else "del" if v in CIVIC_DEL else None
        if kind is None:
            continue
        out.setdefault(str(gene), {"amp": [], "del": []})[kind].append(str(vid))
    return out


def _top(by_type: dict[str, float]) -> str:
    hits = sorted(((t, f) for t, f in by_type.items() if f >= PER_TYPE_MIN_FREQ), key=lambda x: -x[1])
    return ";".join(f"{t}:{f:.3f}" for t, f in hits)


def select_panel(
    oncokb: pd.DataFrame, rec: pd.DataFrame, civic: dict[str, dict[str, list[str]]]
) -> pd.DataFrame:
    rows = []
    for gene, gtype in zip(oncokb["Hugo Symbol"], oncokb["Gene Type"], strict=True):
        ev = civic.get(gene, {"amp": [], "del": []})
        has = gene in rec.index
        amp_p = float(rec.loc[gene, "amp_pancan"]) if has else 0.0
        del_p = float(rec.loc[gene, "del_pancan"]) if has else 0.0
        amp_t = rec.loc[gene, "amp_by_type"] if has else {}
        del_t = rec.loc[gene, "del_by_type"] if has else {}
        amp_rec = amp_p >= PANCAN_MIN_FREQ or any(f >= PER_TYPE_MIN_FREQ for f in amp_t.values())
        del_rec = del_p >= PANCAN_MIN_FREQ or any(f >= PER_TYPE_MIN_FREQ for f in del_t.values())
        amp_ok = gtype in AMP_TYPES and (amp_rec or bool(ev["amp"]))
        del_ok = gtype in DEL_TYPES and (del_rec or bool(ev["del"]))
        if not (amp_ok or del_ok):
            continue
        is_amp = amp_ok and (not del_ok or amp_p >= del_p)
        recur, civ = (amp_rec, ev["amp"]) if is_amp else (del_rec, ev["del"])
        inclusion = "both" if recur and civ else "tcga_recurrence" if recur else "civic_evidence"
        rows.append({
            "gene": gene,
            "role": "oncogene" if is_amp else "tumour_suppressor",
            "inclusion": inclusion,
            "tcga_pancan_freq": round(amp_p if is_amp else del_p, 4),
            "tcga_top_cancer_types": _top(amp_t if is_amp else del_t),
            "civic_ids": ",".join(civ),
        })
    return pd.DataFrame(rows).sort_values("gene").reset_index(drop=True)
```

- [ ] **Step 3: Run `tests/test_panel.py`** → PASS.

- [ ] **Step 4: Write `scripts/build_gene_panel.py`**, which orchestrates the build and prints a summary. It must:
  1. Download to `data_dir()/panel_sources/`, recording the URL, sha256 and UTC download date for each file:
     - OncoKB list `https://www.oncokb.org/api/v1/utils/cancerGeneList.txt`
     - CIViC `https://civicdb.org/downloads/nightly/nightly-VariantSummaries.tsv`
     - GENCODE v19 GTF `https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_19/gencode.v19.annotation.gtf.gz`
     - GENCODE v46 basic GTF `https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_46/gencode.v46.basic.annotation.gtf.gz`
  2. Read GISTIC and Taylor from `data_dir()/validation/pancanatlas/` using the Task 2 parsers. `cancer_type` = Taylor `cancer_type` by patient.
  3. `select_panel(...)`.
  4. Add coordinates from each GTF. Use `feature == "gene"` lines only, on chromosomes chr1–22/X/Y; take `gene_name` from attributes; on duplicates keep the longest span. Record genes missing from either build in the meta file and drop them.
  5. Write `src/onca/data/gene_panel_v1.tsv` with columns `gene, role, chromosome, start_GRCh37, end_GRCh37, start_GRCh38, end_GRCh38, inclusion, tcga_pancan_freq, tcga_top_cancer_types, civic_ids`, sorted by chromosome order then GRCh38 start.
  6. Write `gene_panel_v1.meta.json` containing `{"version": "v1", "generated_at", "sources": {name: {url, sha256, downloaded_at}}, "thresholds": {per_type_min_freq, pancan_min_freq, min_type_size}, "counts": {oncogene, tumour_suppressor, total, dropped_no_coordinates: [...]}}`.
  7. Refuse to overwrite an existing `gene_panel_v1.*` unless run with `--force`, because published versions are never edited.

- [ ] **Step 5: Run the generator** — `pixi run python scripts/build_gene_panel.py`. Report the counts. The expected total is about 100–200. If the total is outside 60–300, stop and report it before committing, because that indicates a parsing problem.

- [ ] **Step 6: Extend annotation + tests.** In `annotation.py` add `PanelGene`, `gene_panel(build)` (reads the TSV and picks the build's coordinate columns) and `panel_version()` (from the meta file). Add tests to `tests/test_annotation.py`:

```python
from onca.annotation import gene_panel, panel_version


@pytest.mark.parametrize("build", list(GenomeBuild))
def test_panel_invariants(build: GenomeBuild) -> None:
    panel = gene_panel(build)
    assert 60 <= len(panel) <= 300
    assert {g.role for g in panel} == {"oncogene", "tumour_suppressor"}
    for g in panel:
        assert 1 <= g.start <= g.end <= chromosome_length(build, g.chromosome)
        assert g.inclusion in {"tcga_recurrence", "civic_evidence", "both"}
    by = {g.gene: g for g in panel}
    assert by["ERBB2"].role == "oncogene" and by["MYC"].role == "oncogene"
    assert by["CDKN2A"].role == "tumour_suppressor" and by["PTEN"].role == "tumour_suppressor"
    assert panel_version() == "v1"
```

- [ ] **Step 7: Run all checks → PASS. Commit** — `feat: database-derived copy-number gene panel v1 (OncoKB + TCGA recurrence + CIViC)`.

---

### Task 4: Validation-status mechanism

**Files:**
- Create: `src/onca/validation_status.py`, `src/onca/data/validation_status.json`
- Modify: `src/onca/reference/store.py`, `src/onca/analysis.py`, `src/onca/tools/cin_signatures.py`, `src/onca/cli.py`
- Test: `tests/test_validation_status.py`; update `tests/test_cin_signatures.py`, `tests/test_cli.py`, `tests/test_reference_store.py` where they pinned the old hard-coded behaviour

**Interfaces:**
- Produces:
  - `validation_status.FeatureStatus(validated: bool, evidence: str, date: str)`
  - `validation_status.load_validation_status() -> dict[str, FeatureStatus]` (cached; keyed by **tool name**)
  - `validation_status.tool_validated(tool_name: str) -> bool` (unknown tool → False)
  - `validation_status.feature_validated(feature: str) -> bool` (`tool_validated(feature.split(".", 1)[0])`)
  - `validation_status.NOT_VALIDATED_NOTE = " This method has not yet passed its pre-registered validation (see docs/validation/concordance-thresholds.md)."`
  - `validation_status.mark_unvalidated(result: ToolResult) -> ToolResult`: for OK results it adds `method_not_validated` to `qc_flags` and appends the note to `summary`, if not already present.

- [ ] **Step 1: Create `src/onca/data/validation_status.json`**

```json
{
  "ploidy": {"validated": true, "evidence": "M1a ASCAT ploidy check PASS (r=0.999, MAD 0.043), docs/validation/concordance-thresholds.md", "date": "2026-09-24"},
  "wgd": {"validated": true, "evidence": "M1a ASCAT WGD check PASS (agreement 0.996), docs/validation/concordance-thresholds.md", "date": "2026-09-24"},
  "cin_signatures": {"validated": false, "evidence": "M1a Drews 2022 check FAIL (median rho 0.764; CX7/CX14 constant)", "date": "2026-09-24"},
  "aneuploidy": {"validated": false, "evidence": "Pending M1a+ validation", "date": "2026-09-24"},
  "gene_cn": {"validated": false, "evidence": "Pending M1a+ validation", "date": "2026-09-24"},
  "loh": {"validated": false, "evidence": "Pending M1a+ validation", "date": "2026-09-24"},
  "wgii": {"validated": false, "evidence": "Pending M1a+ validation", "date": "2026-09-24"}
}
```

- [ ] **Step 2: Write failing tests** — `tests/test_validation_status.py`

```python
import pytest

from onca import validation_status as vs
from onca.analysis import run_analysis
from onca.tools.genome_state import PloidyTool, WgdTool
from tests.helpers import uniform_profile


def test_status_file_drives_flags(monkeypatch: pytest.MonkeyPatch) -> None:
    assert vs.tool_validated("ploidy") and not vs.tool_validated("cin_signatures")
    assert not vs.tool_validated("no_such_tool")
    assert vs.feature_validated("wgd.fraction_major_cn_ge_2")
    res = run_analysis(uniform_profile(2, 2), [PloidyTool(), WgdTool()])
    assert "method_not_validated" not in res.tool_results["wgd"].qc_flags
    # Flip wgd to unvalidated without code changes:
    status = dict(vs.load_validation_status())
    status["wgd"] = vs.FeatureStatus(validated=False, evidence="test", date="2026-01-01")
    monkeypatch.setattr(vs, "load_validation_status", lambda: status)
    res2 = run_analysis(uniform_profile(2, 2), [PloidyTool(), WgdTool()])
    assert "method_not_validated" in res2.tool_results["wgd"].qc_flags
    assert res2.tool_results["wgd"].summary.endswith(vs.NOT_VALIDATED_NOTE)
    assert "method_not_validated" not in res2.tool_results["ploidy"].qc_flags


def test_mark_unvalidated_is_idempotent() -> None:
    r = run_analysis(uniform_profile(1, 1), [PloidyTool()]).tool_results["ploidy"]
    once = vs.mark_unvalidated(r)
    assert vs.mark_unvalidated(once) == once
```
Because `tool_validated` must read through the module attribute, implement it as `load_validation_status().get(...)` referenced at call time, and have `analysis.py` call `validation_status.tool_validated` via the module (`from onca import validation_status`), so the monkeypatch takes effect.

- [ ] **Step 3: Implement `src/onca/validation_status.py`**

```python
"""Which tools' methods have passed their pre-registered validation (M1a+ spec §5)."""

from __future__ import annotations

import json
from functools import cache
from importlib.resources import files

from pydantic import BaseModel

from onca.tools.base import ToolResult, ToolStatus

NOT_VALIDATED_NOTE = (
    " This method has not yet passed its pre-registered validation "
    "(see docs/validation/concordance-thresholds.md)."
)


class FeatureStatus(BaseModel):
    validated: bool
    evidence: str
    date: str


@cache
def _load() -> dict[str, FeatureStatus]:
    raw = json.loads(files("onca").joinpath("data", "validation_status.json").read_text())
    return {k: FeatureStatus.model_validate(v) for k, v in raw.items()}


def load_validation_status() -> dict[str, FeatureStatus]:
    return _load()


def tool_validated(tool_name: str) -> bool:
    entry = load_validation_status().get(tool_name)
    return entry is not None and entry.validated


def feature_validated(feature: str) -> bool:
    return tool_validated(feature.split(".", 1)[0])


def mark_unvalidated(result: ToolResult) -> ToolResult:
    if result.status is not ToolStatus.OK:
        return result
    flags = result.qc_flags if "method_not_validated" in result.qc_flags else [
        "method_not_validated", *result.qc_flags
    ]
    summary = result.summary or ""
    if not summary.endswith(NOT_VALIDATED_NOTE):
        summary += NOT_VALIDATED_NOTE
    return result.model_copy(update={"qc_flags": flags, "summary": summary})
```

- [ ] **Step 4: Wire it in**
  - `analysis.run_analysis`: after executing the tools, replace each result `r` with `validation_status.mark_unvalidated(r)` when `not validation_status.tool_validated(r.tool_name)`.
  - `store.py`: delete `UNVALIDATED_FEATURE_PREFIXES`/`is_validated_feature`; `percentile` uses `validation_status.feature_validated(feature)`.
  - `cin_signatures.py`: remove `NOT_VALIDATED_NOTE`, the hard-coded `method_not_validated` flag and the note appending. Keep `rounded_copy_number_input` and its note.
  - `cli._report`: replace the CIN-specific caveat with one line per OK tool carrying `method_not_validated`: `f"Not yet validated: {r.title} (see docs/validation/concordance-thresholds.md)"`. Keep printing the CIN licence notice.
  - Update tests that pinned the old CIN behaviour: tests calling `execute_tool` on `CinSignatureTool` directly now expect **no** `method_not_validated` flag and no not-validated note (e.g. `["rounded_copy_number_input"]`); tests going through `run_analysis` expect `method_not_validated` prepended and the note appended by `mark_unvalidated`.
  - Update the ReferenceComparison `validated` field description to point at the status file.
  - Regenerate the schema: `pixi run schema`.

- [ ] **Step 5: Run the full suite, test-r, lint, typecheck → PASS. Commit** — `feat: data-driven validation status replaces hard-coded CIN caveat`.

---

### Task 5: Aneuploidy tool (arm calls + score)

**Files:**
- Modify: `src/onca/tools/genome_state.py` (add `ploidy_and_baseline`)
- Create: `src/onca/tools/aneuploidy.py`
- Test: `tests/test_aneuploidy.py`

**Interfaces:**
- Produces:
  - `genome_state.ploidy_and_baseline(profile: TumourProfile) -> tuple[float, int]` (the caller's ploidy if set, else the length-weighted autosomal mean; baseline = `round(ploidy)`)
  - `aneuploidy.AneuploidyTool` (name `"aneuploidy"`, title `"Arm-level aneuploidy"`, version `"1.0.0"`, requires `{ABSOLUTE_CN}`)
  - data keys `score, arms_called, calls, gained_arms, lost_arms`
  - constants `ARM_ALTERED = 0.8`, `ARM_NEUTRAL = 0.2`, `ARM_MIN_COVERAGE = 0.5`, `FEW_ARMS = 30`
  - `aneuploidy.overlap(seg_start, seg_end, start, end) -> int` (inclusive overlap length, ≥ 0), reused by Tasks 6–8

- [ ] **Step 1: Write failing tests** — `tests/test_aneuploidy.py`

```python
from onca.annotation import arms
from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length
from onca.tools.aneuploidy import AneuploidyTool, overlap
from onca.tools.base import ToolStatus, execute_tool
from tests.helpers import SegmentSpec, make_profile, uniform_profile

B = GenomeBuild.GRCH38


def arm_profile(cn_by_arm: dict[str, float], default: float = 2.0, ploidy: float | None = None):
    specs: list[SegmentSpec] = []
    for a in arms(B):
        cn = cn_by_arm.get(a.name, default)
        specs.append((a.chromosome, a.start, a.end, cn, None, None))
    return make_profile(specs, ploidy=ploidy)


def test_overlap() -> None:
    assert overlap(1, 100, 50, 60) == 11 and overlap(1, 10, 11, 20) == 0


def test_diploid_genome_scores_zero() -> None:
    r = execute_tool(AneuploidyTool(), uniform_profile(1, 1))
    assert r.status is ToolStatus.OK
    assert r.data["score"] == 0 and r.data["arms_called"] == 39
    assert set(r.data["calls"].values()) == {"neutral"}


def test_gains_and_losses_are_called() -> None:
    r = execute_tool(AneuploidyTool(), arm_profile({"8q": 3, "13q": 1, "20q": 4}))
    assert r.data["calls"]["8q"] == "gain" and r.data["calls"]["13q"] == "loss"
    assert r.data["score"] == 3
    assert r.data["gained_arms"] == ["8q", "20q"] and r.data["lost_arms"] == ["13q"]
    assert "8q" in r.summary and "13q" in r.summary


# Review Focus 1: relative to a WGD baseline
def test_tetraploid_baseline() -> None:
    r = execute_tool(AneuploidyTool(), arm_profile({"8q": 6, "13q": 2}, default=4.0))
    assert r.data["calls"]["1p"] == "neutral"
    assert r.data["calls"]["8q"] == "gain" and r.data["calls"]["13q"] == "loss"


def test_partial_arm_alteration_is_not_called() -> None:
    a = next(x for x in arms(B) if x.name == "5p")
    mid = a.start + a.length // 2
    specs: list[SegmentSpec] = [
        (x.chromosome, x.start, x.end, 2.0, None, None) for x in arms(B) if x.name != "5p"
    ] + [("5", a.start, mid, 3.0, None, None), ("5", mid + 1, a.end, 2.0, None, None)]
    r = execute_tool(AneuploidyTool(), make_profile(specs))
    assert r.data["calls"]["5p"] == "not_called"


# Review Focus 2: sparse coverage
def test_low_coverage_arm_is_not_called_and_flagged() -> None:
    specs: list[SegmentSpec] = [("1", 1, 1_000_000, 3.0, None, None)] + [
        (c, 1, chromosome_length(B, c), 2.0, None, None) for c in AUTOSOMES if c != "1"
    ]
    r = execute_tool(AneuploidyTool(), make_profile(specs))
    assert r.data["calls"]["1p"] == "not_called" and r.data["calls"]["1q"] == "not_called"
    only_chr1 = make_profile([("1", 1, 50_000_000, 3.0, None, None)])
    r2 = execute_tool(AneuploidyTool(), only_chr1)
    assert "few_arms_called" in r2.qc_flags
```

- [ ] **Step 2: Run to verify failure**, then add to `genome_state.py`:

```python
def ploidy_and_baseline(profile: TumourProfile) -> tuple[float, int]:
    """Caller ploidy if supplied, else length-weighted autosomal mean; baseline = round()."""
    segs = autosomal_segments(profile)
    estimated = sum(s.length * s.total_cn for s in segs) / sum(s.length for s in segs)
    ploidy = profile.ploidy if profile.ploidy is not None else estimated
    return ploidy, round(ploidy)
```

- [ ] **Step 3: Implement `src/onca/tools/aneuploidy.py`**

```python
"""Arm-level copy-number calls and aneuploidy score (Taylor et al., Cancer Cell 2018)."""

from __future__ import annotations

from collections.abc import Mapping

from onca.annotation import TAYLOR_ARMS, arms
from onca.models import InputField, TumourProfile
from onca.tools.base import Param, ToolOutput
from onca.tools.genome_state import ploidy_and_baseline

ARM_ALTERED = 0.8
ARM_NEUTRAL = 0.2
ARM_MIN_COVERAGE = 0.5
FEW_ARMS = 30
SHOWN = 5


def overlap(seg_start: int, seg_end: int, start: int, end: int) -> int:
    return max(0, min(seg_end, end) - max(seg_start, start) + 1)


class AneuploidyTool:
    name = "aneuploidy"
    title = "Arm-level aneuploidy"
    version = "1.0.0"
    citation = (
        "Taylor et al., Cancer Cell 2018: an arm is gained or lost when ≥80% of it is altered "
        "in one direction and neutral when <20% is altered; the aneuploidy score counts "
        "altered arms (0-39)."
    )
    requires = frozenset({InputField.ABSOLUTE_CN})

    def run(self, profile: TumourProfile, params: Mapping[str, Param]) -> ToolOutput:
        _, baseline = ploidy_and_baseline(profile)
        calls: dict[str, str] = {}
        for arm in arms(profile.build):
            covered = gained = lost = 0
            for s in profile.segments:
                if s.chromosome != arm.chromosome:
                    continue
                ov = overlap(s.start, s.end, arm.start, arm.end)
                covered += ov
                if s.total_cn >= baseline + 0.5:
                    gained += ov
                elif s.total_cn <= baseline - 0.5:
                    lost += ov
            g, lo = gained / arm.length, lost / arm.length
            if covered / arm.length < ARM_MIN_COVERAGE:
                calls[arm.name] = "not_called"
            elif g >= ARM_ALTERED:
                calls[arm.name] = "gain"
            elif lo >= ARM_ALTERED:
                calls[arm.name] = "loss"
            elif g < ARM_NEUTRAL and lo < ARM_NEUTRAL:
                calls[arm.name] = "neutral"
            else:
                calls[arm.name] = "not_called"
        gained_arms = [a for a in TAYLOR_ARMS if calls[a] == "gain"]
        lost_arms = [a for a in TAYLOR_ARMS if calls[a] == "loss"]
        called = sum(1 for v in calls.values() if v != "not_called")
        score = len(gained_arms) + len(lost_arms)
        parts = []
        if gained_arms:
            parts.append("gains of " + ", ".join(gained_arms[:SHOWN]))
        if lost_arms:
            parts.append("losses of " + ", ".join(lost_arms[:SHOWN]))
        detail = f", including {' and '.join(parts)}" if parts else ""
        return ToolOutput(
            data={
                "score": score,
                "arms_called": called,
                "calls": calls,
                "gained_arms": gained_arms,
                "lost_arms": lost_arms,
            },
            summary=(
                f"{score} of {called} callable chromosome arms are altered relative to a "
                f"baseline of {baseline} copies (aneuploidy score {score}){detail}."
            ),
            qc_flags=["few_arms_called"] if called < FEW_ARMS else [],
        )
```

- [ ] **Step 4: Run tests, lint, typecheck → PASS. Commit** — `feat: arm-level aneuploidy tool (Taylor 2018)`.

---

### Task 6: Gene-level copy-number tool

**Files:** Create `src/onca/tools/gene_cn.py`; Test `tests/test_gene_cn.py`

**Interfaces:**
- Produces:
  - `gene_cn.GeneCnTool` (name `"gene_cn"`, title `"Gene-level copy number"`, version `"1.0.0"`, requires `{ABSOLUTE_CN}`)
  - data keys `panel_version, genes, amplified, deep_deleted, not_covered`
  - `genes[g] = {"state", "copy_number", "role", "partial"}`
  - states `amplification|gain|neutral|loss|deep_deletion|not_covered`
  - `gene_cn.STATE_CODE = {"deep_deletion": -2, "loss": -1, "neutral": 0, "gain": 1, "amplification": 2}` (GISTIC-aligned; used by Task 9)
  - constants `DEEP_DELETION_CN = 0.5`, `AMP_PLOIDY_FACTOR = 2.0`

- [ ] **Step 1: Write failing tests** — `tests/test_gene_cn.py`

```python
from onca.annotation import gene_panel
from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length
from onca.tools.base import execute_tool
from onca.tools.gene_cn import GeneCnTool
from tests.helpers import SegmentSpec, make_profile

B = GenomeBuild.GRCH38
PANEL = {g.gene: g for g in gene_panel(B)}


def genome_with(chrom: str, start: int, end: int, cn: float, base: float = 2.0):
    specs: list[SegmentSpec] = []
    for c in AUTOSOMES:
        length = chromosome_length(B, c)
        if c != chrom:
            specs.append((c, 1, length, base, None, None))
            continue
        if start > 1:
            specs.append((c, 1, start - 1, base, None, None))
        specs.append((c, start, end, cn, None, None))
        if end < length:
            specs.append((c, end + 1, length, base, None, None))
    return make_profile(specs)


def test_focal_amplification() -> None:
    myc = PANEL["MYC"]
    r = execute_tool(GeneCnTool(), genome_with(myc.chromosome, myc.start - 1000, myc.end + 1000, 9.0))
    assert r.data["genes"]["MYC"]["state"] == "amplification"
    assert "MYC" in r.data["amplified"] and "MYC is amplified" in r.summary


# Review Focus 3: deep deletion within a gained region
def test_partial_deep_deletion_wins() -> None:
    g = PANEL["CDKN2A"]
    mid = (g.start + g.end) // 2
    specs = genome_with(g.chromosome, g.start - 5_000_000, g.end + 5_000_000, 3.0).segments
    seg = [s for s in specs if s.chromosome == g.chromosome and s.total_cn == 3.0][0]
    others = [s for s in specs if s is not seg]
    new = [
        (seg.chromosome, seg.start, mid, 3.0, None, None),
        (seg.chromosome, mid + 1, g.end, 0.0, None, None),
        (seg.chromosome, g.end + 1, seg.end, 3.0, None, None),
    ]
    prof = make_profile([(s.chromosome, s.start, s.end, s.total_cn, None, None) for s in others] + new)
    d = execute_tool(GeneCnTool(), prof).data["genes"]["CDKN2A"]
    assert d["state"] == "deep_deletion" and d["partial"] is True


# Review Focus 1: amplification relative to WGD ploidy
def test_amplification_threshold_scales_with_ploidy() -> None:
    erbb2 = PANEL["ERBB2"]
    wgd = genome_with(erbb2.chromosome, erbb2.start - 1000, erbb2.end + 1000, 6.0, base=4.0)
    d = execute_tool(GeneCnTool(), wgd).data["genes"]["ERBB2"]
    assert d["state"] == "gain"  # 6 < 2 × ploidy(≈4)


# Review Focus 2/4: not covered
def test_uncovered_gene_is_not_covered() -> None:
    prof = make_profile([("1", 1, 1_000_000, 2.0, None, None)])
    r = execute_tool(GeneCnTool(), prof)
    assert r.data["genes"]["MYC"]["state"] == "not_covered"
    assert "MYC" in r.data["not_covered"]


def test_quiet_genome_summary() -> None:
    prof = make_profile([(c, 1, chromosome_length(B, c), 2.0, None, None) for c in AUTOSOMES])
    r = execute_tool(GeneCnTool(), prof)
    assert r.data["amplified"] == [] and r.data["deep_deleted"] == []
    assert r.summary.startswith("No amplifications or deep deletions")
```

- [ ] **Step 2: Run to verify failure**, then **implement `src/onca/tools/gene_cn.py`**

```python
"""Gene-level copy-number states for the database-derived panel (M1a+ spec §4.2)."""

from __future__ import annotations

from collections.abc import Mapping

from onca.annotation import gene_panel, panel_version
from onca.models import CopyNumberSegment, InputField, TumourProfile
from onca.tools.aneuploidy import overlap
from onca.tools.base import Param, ToolOutput
from onca.tools.genome_state import ploidy_and_baseline

DEEP_DELETION_CN = 0.5
AMP_PLOIDY_FACTOR = 2.0
STATE_CODE = {"deep_deletion": -2, "loss": -1, "neutral": 0, "gain": 1, "amplification": 2}


def _state(cn: float, ploidy: float, baseline: int) -> str:
    if cn < DEEP_DELETION_CN:
        return "deep_deletion"
    if cn >= AMP_PLOIDY_FACTOR * ploidy:
        return "amplification"
    if cn >= baseline + 0.5:
        return "gain"
    if cn <= baseline - 0.5:
        return "loss"
    return "neutral"


class GeneCnTool:
    name = "gene_cn"
    title = "Gene-level copy number"
    version = "1.0.0"
    citation = (
        "Onca gene panel (OncoKB + TCGA PanCanAtlas GISTIC recurrence + CIViC); deep deletion "
        "< 0.5 copies, amplification ≥ 2 × ploidy, GISTIC-style five-level states."
    )
    requires = frozenset({InputField.ABSOLUTE_CN})

    def run(self, profile: TumourProfile, params: Mapping[str, Param]) -> ToolOutput:
        ploidy, baseline = ploidy_and_baseline(profile)
        genes: dict[str, dict[str, object]] = {}
        amplified: list[str] = []
        deep: list[str] = []
        uncovered: list[str] = []
        for g in gene_panel(profile.build):
            hits: list[tuple[CopyNumberSegment, int]] = [
                (s, ov)
                for s in profile.segments
                if s.chromosome == g.chromosome and (ov := overlap(s.start, s.end, g.start, g.end)) > 0
            ]
            if not hits:
                genes[g.gene] = {"state": "not_covered", "copy_number": None, "role": g.role, "partial": False}
                uncovered.append(g.gene)
                continue
            weighted = sum(s.total_cn * ov for s, ov in hits) / sum(ov for _, ov in hits)
            per_seg = {_state(s.total_cn, ploidy, baseline) for s, _ in hits}
            if any(s.total_cn < DEEP_DELETION_CN for s, _ in hits):
                state = "deep_deletion"
            elif min(s.total_cn for s, _ in hits) >= AMP_PLOIDY_FACTOR * ploidy:
                state = "amplification"
            else:
                state = _state(weighted, ploidy, baseline)
            genes[g.gene] = {
                "state": state,
                "copy_number": round(weighted, 2),
                "role": g.role,
                "partial": len(per_seg) > 1,
            }
            if state == "amplification":
                amplified.append(g.gene)
            elif state == "deep_deletion":
                deep.append(g.gene)
        return ToolOutput(
            data={
                "panel_version": panel_version(),
                "genes": genes,
                "amplified": amplified,
                "deep_deleted": deep,
                "not_covered": uncovered,
            },
            summary=_summary(genes, amplified, deep, len(genes)),
            qc_flags=["genes_not_covered"] if uncovered else [],
        )


def _summary(genes: dict[str, dict[str, object]], amp: list[str], deep: list[str], n: int) -> str:
    if not amp and not deep:
        return f"No amplifications or deep deletions were found in the {n}-gene panel."
    first = [g for g in amp if genes[g]["role"] == "oncogene"] + [g for g in amp if genes[g]["role"] != "oncogene"]
    parts = [f"{g} is amplified ({genes[g]['copy_number']} copies)" for g in first]
    tsg = [g for g in deep if genes[g]["role"] == "tumour_suppressor"] + [g for g in deep if genes[g]["role"] != "tumour_suppressor"]
    parts += [f"{g} is deeply deleted" for g in tsg]
    return "; ".join(parts) + "."
```

- [ ] **Step 3: Run tests, lint (wrap long lines), typecheck → PASS. Commit** — `feat: gene-level copy-number tool over the database-derived panel`.

---

### Task 7: LOH and homozygous-deletion tool

**Files:** Create `src/onca/tools/loh.py`; Test `tests/test_loh.py`

**Interfaces:**
- Produces:
  - `loh.LohTool` (name `"loh"`, title `"Loss of heterozygosity and homozygous deletions"`, version `"1.0.0"`, requires `{ALLELE_SPECIFIC_CN}`)
  - data keys `loh_fraction, homdel_regions, homdel_size_bp, homdel_fraction`
  - each region is `{"chromosome", "start", "end", "genes"}`

- [ ] **Step 1: Write failing tests** — `tests/test_loh.py`

```python
import pytest

from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length
from onca.tools.base import ToolStatus, execute_tool
from onca.tools.loh import LohTool
from tests.helpers import SegmentSpec, make_profile, uniform_profile

B = GenomeBuild.GRCH38


def test_no_loh_in_balanced_genome() -> None:
    r = execute_tool(LohTool(), uniform_profile(1, 1))
    assert r.data["loh_fraction"] == 0.0 and r.data["homdel_regions"] == []


def test_copy_neutral_loh_counts() -> None:
    specs: list[SegmentSpec] = [
        (c, 1, chromosome_length(B, c), 2.0, 2.0 if c == "17" else 1.0, 0.0 if c == "17" else 1.0)
        for c in AUTOSOMES
    ]
    r = execute_tool(LohTool(), make_profile(specs))
    total = sum(chromosome_length(B, c) for c in AUTOSOMES)
    assert r.data["loh_fraction"] == pytest.approx(chromosome_length(B, "17") / total, abs=1e-4)


def test_homozygous_deletion_region_lists_genes() -> None:
    specs: list[SegmentSpec] = []
    for c in AUTOSOMES:
        length = chromosome_length(B, c)
        if c == "9":  # CDKN2A region on GRCh38 chr9 ~21.97 Mb
            specs += [(c, 1, 21_000_000, 2.0, 1.0, 1.0), (c, 21_000_001, 23_000_000, 0.0, 0.0, 0.0),
                      (c, 23_000_001, length, 2.0, 1.0, 1.0)]
        else:
            specs.append((c, 1, length, 2.0, 1.0, 1.0))
    r = execute_tool(LohTool(), make_profile(specs))
    region = r.data["homdel_regions"][0]
    assert region["chromosome"] == "9" and "CDKN2A" in region["genes"]
    assert r.data["homdel_size_bp"] == 2_000_000
    assert r.data["loh_fraction"] == 0.0  # total 0 is homdel, not LOH


def test_requires_allele_specific() -> None:
    prof = make_profile([("1", 1, 1000, 2.0, None, None)])
    assert execute_tool(LohTool(), prof).status is ToolStatus.SKIPPED
```

- [ ] **Step 2: Run to verify failure**, then **implement `src/onca/tools/loh.py`**

```python
"""LOH fraction and homozygous deletions from allele-specific copy number (M1a+ spec §4.3)."""

from __future__ import annotations

from collections.abc import Mapping

from onca.annotation import gene_panel
from onca.errors import InsufficientDataError
from onca.models import InputField, TumourProfile
from onca.tools.aneuploidy import overlap
from onca.tools.base import Param, ToolOutput
from onca.tools.genome_state import autosomal_segments

ZERO_CN = 0.5


class LohTool:
    name = "loh"
    title = "Loss of heterozygosity and homozygous deletions"
    version = "1.0.0"
    citation = (
        "LOH: minor-allele copy number 0 with total ≥ 0.5, as a fraction of the autosomal "
        "genome with known alleles; homozygous deletion: total copy number < 0.5."
    )
    requires = frozenset({InputField.ALLELE_SPECIFIC_CN})

    def run(self, profile: TumourProfile, params: Mapping[str, Param]) -> ToolOutput:
        segs = autosomal_segments(profile)
        known = [s for s in segs if s.minor_cn is not None]
        if not known:
            raise InsufficientDataError("No autosomal segment has allele-specific copy number.")
        known_len = sum(s.length for s in known)
        loh_len = sum(
            s.length for s in known
            if s.minor_cn is not None and s.minor_cn < ZERO_CN and s.total_cn >= ZERO_CN
        )
        panel = gene_panel(profile.build)
        regions = [
            {
                "chromosome": s.chromosome,
                "start": s.start,
                "end": s.end,
                "genes": [g.gene for g in panel
                          if g.chromosome == s.chromosome and overlap(s.start, s.end, g.start, g.end) > 0],
            }
            for s in segs if s.total_cn < ZERO_CN
        ]
        homdel_bp = sum(r["end"] - r["start"] + 1 for r in regions)  # type: ignore[operator]
        covered = sum(s.length for s in segs)
        loh_fraction = loh_len / known_len
        genes = sorted({g for r in regions for g in r["genes"]})  # type: ignore[union-attr]
        hd = (f"{len(regions)} homozygous deletion(s) totalling {homdel_bp / 1e6:.1f} Mb"
              + (f" (affecting {', '.join(genes)})" if genes else "")) if regions else "no homozygous deletions"
        return ToolOutput(
            data={
                "loh_fraction": round(loh_fraction, 4),
                "homdel_regions": regions,
                "homdel_size_bp": homdel_bp,
                "homdel_fraction": round(homdel_bp / covered, 6),
            },
            summary=f"{loh_fraction:.0%} of the autosomal genome shows loss of heterozygosity; {hd}.",
            qc_flags=(["partial_allele_specific_coverage"] if profile.allele_specific_fraction < 1.0 else []),
        )
```
Replace the two `type: ignore` comments with a small typed `HomdelRegion` TypedDict if mypy allows it cleanly (preferred); do not change behaviour.

- [ ] **Step 3: Run tests, lint, typecheck → PASS. Commit** — `feat: LOH fraction and homozygous-deletion tool`.

---

### Task 8: wGII tool

**Files:** Create `src/onca/tools/wgii.py`; Test `tests/test_wgii.py`

**Interfaces:**
- Produces `wgii.WgiiTool` (name `"wgii"`, title `"Weighted genome instability index"`, version `"1.0.0"`, requires `{ABSOLUTE_CN}`), with data keys `wgii, chromosomes_used`. Constant `MIN_CHROMOSOMES = 20`.

- [ ] **Step 1: Write failing tests** — `tests/test_wgii.py`

```python
import pytest

from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length
from onca.tools.base import execute_tool
from onca.tools.wgii import WgiiTool
from tests.helpers import SegmentSpec, make_profile, uniform_profile

B = GenomeBuild.GRCH38


def test_diploid_is_zero() -> None:
    assert execute_tool(WgiiTool(), uniform_profile(1, 1)).data["wgii"] == 0.0


def test_each_chromosome_weighted_equally() -> None:
    # chr21 (small) fully gained: wGII = 1/22 regardless of its size.
    specs: list[SegmentSpec] = [
        (c, 1, chromosome_length(B, c), 3.0 if c == "21" else 2.0, None, None) for c in AUTOSOMES
    ]
    r = execute_tool(WgiiTool(), make_profile(specs))
    assert r.data["wgii"] == pytest.approx(1 / 22, abs=1e-4)
    assert r.data["chromosomes_used"] == 22


# Review Focus 1: tetraploid baseline
def test_tetraploid_uniform_is_zero() -> None:
    assert execute_tool(WgiiTool(), uniform_profile(2, 2)).data["wgii"] == 0.0


def test_few_chromosomes_flagged() -> None:
    r = execute_tool(WgiiTool(), make_profile([("1", 1, 1_000_000, 3.0, None, None)]))
    assert "low_genome_coverage" in r.qc_flags and r.data["chromosomes_used"] == 1
```

- [ ] **Step 2: Implement `src/onca/tools/wgii.py`**

```python
"""Weighted genome instability index (Burrell et al., Nature 2013)."""

from __future__ import annotations

from collections.abc import Mapping

from onca.genome import AUTOSOMES
from onca.models import InputField, TumourProfile
from onca.tools.base import Param, ToolOutput
from onca.tools.genome_state import autosomal_segments, ploidy_and_baseline

MIN_CHROMOSOMES = 20


class WgiiTool:
    name = "wgii"
    title = "Weighted genome instability index"
    version = "1.0.0"
    citation = (
        "Burrell et al., Nature 2013: per autosome, the fraction with copy number different "
        "from the rounded ploidy, averaged over autosomes with equal weight."
    )
    requires = frozenset({InputField.ABSOLUTE_CN})

    def run(self, profile: TumourProfile, params: Mapping[str, Param]) -> ToolOutput:
        segs = autosomal_segments(profile)
        _, baseline = ploidy_and_baseline(profile)
        fractions = []
        for c in AUTOSOMES:
            mine = [s for s in segs if s.chromosome == c]
            if not mine:
                continue
            covered = sum(s.length for s in mine)
            altered = sum(s.length for s in mine if round(s.total_cn) != baseline)
            fractions.append(altered / covered)
        wgii = sum(fractions) / len(fractions)
        return ToolOutput(
            data={"wgii": round(wgii, 4), "chromosomes_used": len(fractions)},
            summary=(
                f"Weighted genome instability index (wGII) is {wgii:.2f}: on average "
                f"{wgii:.0%} of each chromosome differs from the baseline of {baseline} copies."
            ),
            qc_flags=["low_genome_coverage"] if len(fractions) < MIN_CHROMOSOMES else [],
        )
```

- [ ] **Step 3: Run tests, lint, typecheck → PASS. Commit** — `feat: wGII tool (Burrell 2013)`.

---

### Task 9: Integration — registry, reference build, comparisons, CLI, contract

**Files:** Modify `src/onca/tools/registry.py`, `src/onca/reference/build.py`, `src/onca/reference/store.py`, `tests/test_results_contract.py`, `tests/test_reference_build.py`, `tests/test_reference_store.py`, `docs/contracts/results.schema.json` (regenerated)

**Interfaces:**
- `default_tools()` returns, in order: `PloidyTool, WgdTool, AneuploidyTool, GeneCnTool, LohTool, WgiiTool, CinSignatureTool`.
- The reference build adds, per case:
  - comparable features `aneuploidy.score`, `wgii.wgii`, `loh.loh_fraction`, `loh.homdel_fraction`;
  - reference-only features `aneuploidy.arm_call.<ARM>` (gain 1 / neutral 0 / loss −1; not_called omitted) and `gene_cn.state.<GENE>` (`STATE_CODE`; not_covered omitted);
  - ASCAT columns `ascat.LOH`, `ascat.homdel_fraction`, `ascat.GI`.
- `comparable_features` adds the four comparable features above (never the `arm_call`/`state` ones).

- [ ] **Step 1: Tests first.**
  - `test_results_contract.py`: extend `GOLDEN_DATA_KEYS` with `aneuploidy: {score, arms_called, calls, gained_arms, lost_arms}`, `gene_cn: {panel_version, genes, amplified, deep_deleted, not_covered}`, `loh: {loh_fraction, homdel_regions, homdel_size_bp, homdel_fraction}`, `wgii: {wgii, chromosomes_used}`, and include the new tools in the tool list (using `busy_profile()`, which has alleles).
  - `test_reference_build.py`: extend the synthetic summary with `LOH`, `homdel_fraction`, `GI` columns, and assert the new features (including one `aneuploidy.arm_call.1p` and one `gene_cn.state.<gene>` row) are present.
  - `test_reference_store.py`: assert `comparable_features` includes `aneuploidy.score` and excludes `aneuploidy.arm_call.*`.

- [ ] **Step 2: Run to verify failure; implement.**
  - In `build.py`, run `AneuploidyTool, GeneCnTool, LohTool, WgiiTool` via `execute_tool` per case alongside ploidy/WGD, appending rows as described. Add the ASCAT columns only when present in the summary.
  - Encode arm calls as `{"gain": 1, "neutral": 0, "loss": -1}`, and gene states via `STATE_CODE`.

- [ ] **Step 3: Regenerate the schema** (`pixi run schema`), and run the full suite, test-r, lint and typecheck → PASS.

- [ ] **Step 4: Smoke run** — `pixi run onca analyse <one ASCAT case file> --build hg19 --cancer-type BRCA --out ~/onca-data/runs/m1aplus-smoke`. Report the printed lines for the four new tools; each carries the "Not yet validated" note until Task 10. Do **not** rebuild the full reference; the controller does that.

- [ ] **Step 5: Commit** — `feat: integrate M1a+ tools into analysis, reference build and results contract`.

---

### Task 10: Pre-registered independent validation

**Files:** Modify `docs/validation/concordance-thresholds.md`, `tests/concordance/metrics.py`; Create `tests/concordance/test_pancanatlas_concordance.py`; Create (proposal) `docs/validation/proposed_validation_status.json`

**Prerequisites (controller):** `onca validation fetch` done (Task 2); full reference rebuilt with the M1a+ tools (after Task 9).

- [ ] **Step 1: Append and COMMIT the pre-registered thresholds first** (before any run). Append to `concordance-thresholds.md` a new section, `## M1a+ pre-registered thresholds (registered <date>, before any run)`, containing spec §6's two tables verbatim. Include the rules: patient-barcode join; primary tumours; arm agreement computed over (case, arm) pairs called by both; gene κ over (case, panel gene) pairs present in both; the panel selection/validation overlap disclosure. Commit: `docs: pre-register M1a+ concordance thresholds`.

- [ ] **Step 2: Add a `cohen_kappa(a, b) -> float` helper to `tests/concordance/metrics.py`** (a pure function over two equal-length label sequences; κ = (p_o − p_e) / (1 − p_e); returns `nan` when p_e == 1). Unit-test it in `tests/concordance/test_metrics.py` against a hand-computed 2×2 example (e.g. a=[1,1,0,0], b=[1,0,0,0] → κ = 0.5).

- [ ] **Step 3: Write `tests/concordance/test_pancanatlas_concordance.py`** (marked `reference`). Load the reference `values.parquet` (pivoted by case) plus the parsed Taylor, ABSOLUTE and GISTIC files (GISTIC restricted to panel genes). Implement one test per spec §6 row, each printing its metric(s) and asserting exactly the pre-registered thresholds:
  - aneuploidy Spearman ρ and median |diff|
  - arm agreement and κ (3-class)
  - WGD agreement vs `genome_doublings ≥ 1`
  - ploidy Pearson vs ABSOLUTE
  - amplification κ (binary: Onca state code 2 vs GISTIC +2)
  - deep-deletion κ (binary: −2 vs −2)
  - LOH Pearson + median |diff| vs `ascat.LOH`
  - homdel Pearson vs `ascat.homdel_fraction`
  - wGII Pearson vs `ascat.GI`

  Each test skips with a clear message if its data is missing.

- [ ] **Step 4: Run** `pixi run pytest -m reference -v -s`. Append a dated results entry (metrics, n, PASS/FAIL per row, Onca version) to `concordance-thresholds.md`. For any FAIL, investigate (e.g. baseline conventions, purity strata for GISTIC deletions) and document the cause and next action. **Never change a threshold.**

- [ ] **Step 5: Write `docs/validation/proposed_validation_status.json`**: the full status map with `validated: true` for a tool only if **every** check covering it passed (aneuploidy: score + arm calls; gene_cn: amp + deep-del; loh: LOH + homdel; wgii: wGII; ploidy: all ploidy checks incl. ABSOLUTE; wgd: all WGD checks incl. ABSOLUTE; cin_signatures unchanged). Use evidence strings that cite the new log entry. **Do not** modify `src/onca/data/validation_status.json`; applying the proposal is a human decision (spec §5).

- [ ] **Step 6: Commit** — `test: independent PanCanAtlas validation of M1a+ and existing metrics`.

---

## M1a+ exit criteria
- All unit tests, R tests, lint, typecheck and check-files pass. The gene panel v1 is committed with its meta file.
- `onca analyse` reports the four new analyses with plain-language summaries and percentiles.
- The pre-registered independent validation has run, with results logged honestly. `proposed_validation_status.json` is ready for Harrison's decision.
