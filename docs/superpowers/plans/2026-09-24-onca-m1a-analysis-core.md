# Onca M1a — Analysis Core Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** A command-line tool that takes a tumour's copy-number segments, validates them, runs ploidy, WGD and CIN-signature analyses through a uniform tool contract, compares results against a TCGA reference cohort, and writes a reproducible `results.json` — validated against published calls.

**Architecture:** Milestone M1 (spec §10) is split into three plans that each produce working software: **M1a analysis core (this plan)**, M1b agent + egress gate + chat (consumes `results.json`), M1c local web UI. This plan builds the deterministic foundation everything else stands on: typed models (pydantic), format-specific parsers, a capability check, a tool contract with provenance, three tools (ploidy, WGD, CIN signatures via an R subprocess), a reference store built from the open ASCAT TCGA release, pre-registered concordance tests, and a `typer` CLI.

**Tech Stack:** Python 3.12, pydantic v2, pandas, pyarrow, httpx, typer, pytest, mypy (strict), ruff; R 4.4 + CINSignatureQuantification v1.2.0 (commit `9cd18c73eea407c7e191a1895a896559ca560a41`); pixi (conda-forge + bioconda) on WSL2 Ubuntu; GitHub Actions.

**Spec:** `docs/superpowers/specs/2026-09-24-onca-design.md`

## Global Constraints

- Python `3.12.*`; `mypy --strict` must pass on `src/`; `ruff check` + `ruff format --check` must pass.
- Environments are managed by **pixi**; `pixi.lock` is committed; pixi environments are **detached** (stored outside the repo, never in OneDrive).
- Development runs inside **WSL2 Ubuntu**; pixi platform `linux-64`.
- **Genomic data must never be committed.** `.gitignore` blocks genomic formats and CI fails if any are tracked (spec §5.2).
- All data, reference files and outputs live under the data directory `ONCA_DATA_DIR` (default `~/onca-data`), **outside OneDrive**.
- Every tool implements the tool contract (spec §6.2): `status ∈ {ok, skipped, failed}`, reason, schema'd data, one-sentence plain-language summary, `qc_flags`, provenance. Tools never skip or fail silently.
- Tools are deterministic: identical inputs and versions ⇒ identical `data`.
- The Drews 2022 back-end (CINSignatureQuantification) is under an **academic non-commercial licence**: it is **not bundled** and is installed onto the user's own machine by an explicit install task that prints the licence notice (spec §6.3).
- Reference cohorts: no age cutoff; every reference build is versioned with source checksums (spec §6.4).
- Research-use-only: tool summaries describe data; they never recommend treatment.
- Commit messages end with: `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

## Review Focus

1. **CNVkit `.cns` log2-ratio file uploaded** (the most common CNV output, and the tool the target user likely ran) → expect a clear rejection explaining absolute copy number is required and how to get it (`cnvkit.py call`), not a crash or silent nonsense. *Pinned in Task 3.*
2. **Multi-sample file with no sample chosen** (ASCAT/FACETS batch outputs) → expect an error listing the available sample names. *Pinned in Task 3.*
3. **Chromosome naming variants** (`chr1`, `23`/`24` for X/Y, lowercase `x`) → expect normalisation, not rejection. *Pinned in Task 2.*
4. **Build mismatch** (a GRCh37 file declared as GRCh38 with coordinates past chromosome ends) → expect an error naming the offending chromosome and suggesting the other build. *Pinned in Task 2.*
5. **Quiet, near-diploid tumour** (fewer than 20 copy-number events) → expect CIN signatures `skipped` with a plain explanation, while ploidy/WGD still succeed. *Pinned in Task 7.*

---

## File Structure

```
onca/
├── pixi.toml                      # environments + tasks (Python + R)
├── pyproject.toml                 # package metadata, pytest/mypy/ruff config
├── .gitattributes                 # LF line endings
├── .gitignore                     # (exists) genomic formats blocked
├── .github/workflows/ci.yml       # lint, types, tests, forbidden-file check, R tests
├── README.md
├── docs/
│   ├── dev-setup.md               # WSL2 + pixi + first run
│   └── validation/concordance-thresholds.md   # pre-registered thresholds
├── scripts/
│   ├── check_forbidden_files.py   # CI guard: no genomic files tracked
│   └── install_drews.R            # installs CINSignatureQuantification (licence notice)
├── src/onca/
│   ├── __init__.py                # __version__
│   ├── errors.py                  # InputError, ToolError, InsufficientDataError
│   ├── genome.py                  # builds, chromosome names/lengths
│   ├── models.py                  # InputField, CopyNumberSegment, TumourProfile
│   ├── config.py                  # data directory resolution + safety warnings
│   ├── capability.py              # CapabilityReport
│   ├── results.py                 # AnalysisResults, ReferenceComparison, read/write
│   ├── analysis.py                # run_analysis orchestration
│   ├── cli.py                     # `onca` command
│   ├── ingest/
│   │   ├── __init__.py
│   │   ├── validate.py            # validate_segments
│   │   └── formats.py             # detect + parse ASCAT/FACETS/PURPLE/CNVkit/generic
│   ├── tools/
│   │   ├── __init__.py
│   │   ├── base.py                # tool contract + execute_tool
│   │   ├── genome_state.py        # PloidyTool, WgdTool
│   │   ├── r_runner.py            # Rscript subprocess wrapper
│   │   ├── cin_signatures.py      # CinSignatureTool + DrewsBackend
│   │   ├── registry.py            # default_tools()
│   │   └── r/cin_signatures_drews.R
│   └── reference/
│       ├── __init__.py
│       ├── sources.py             # pinned URLs + sha256
│       ├── fetch.py               # download + verify + extract
│       ├── build.py               # compute reference values
│       └── store.py               # ReferenceStore + compare_results
└── tests/
    ├── helpers.py                 # synthetic profile builders
    ├── test_*.py                  # unit tests per module
    └── concordance/test_ascat_concordance.py
```

---

### Task 1: Project scaffold, environments, CI guard

**Files:**
- Create: `pixi.toml`, `pyproject.toml`, `.gitattributes`, `README.md`, `docs/dev-setup.md`, `src/onca/__init__.py`, `scripts/check_forbidden_files.py`, `.github/workflows/ci.yml`
- Modify: `.gitignore` (add ASCAT segment files)
- Test: `tests/test_version.py`, `tests/test_forbidden_files.py`

**Interfaces:**
- Produces: `onca.__version__: str`; `scripts/check_forbidden_files.py::find_forbidden(paths: Iterable[str]) -> list[str]`; pixi tasks `test`, `test-r`, `test-reference`, `lint`, `typecheck`, `check-files`, `install-drews`.

- [ ] **Step 1: One-time machine setup (inside WSL2 Ubuntu)**

```bash
curl -fsSL https://pixi.sh/install.sh | sh
exec $SHELL
pixi config set --global detached-environments true
cd /mnt/c/Users/Harry/OneDrive/Desktop/ideas/onca
git config core.autocrlf input
```
Expected: `pixi --version` prints a version. Detached environments keep multi-GB envs out of OneDrive.

- [ ] **Step 2: Create `.gitattributes` and renormalise line endings**

```
* text=auto eol=lf
*.png binary
*.parquet binary
```
Run: `git add --renormalize . && git status --short`
Expected: previously committed files may show as modified (CRLF→LF); that is intended.

- [ ] **Step 3: Add ASCAT segment files to `.gitignore`** — append:

```
*.segments.txt
*.parquet
```

- [ ] **Step 4: Create `pyproject.toml`**

```toml
[build-system]
requires = ["hatchling"]
build-backend = "hatchling.build"

[project]
name = "onca"
version = "0.1.0"
description = "Genome instability and tumour evolution analyst (research use only)"
requires-python = ">=3.12"
dependencies = []

[project.scripts]
onca = "onca.cli:app"

[tool.hatch.build.targets.wheel]
packages = ["src/onca"]

[tool.pytest.ini_options]
testpaths = ["tests"]
addopts = "--strict-markers"
markers = [
    "r: requires the R environment with CINSignatureQuantification installed",
    "reference: requires the downloaded and built TCGA reference data",
]

[tool.mypy]
strict = true
plugins = ["pydantic.mypy"]
mypy_path = "src"

[[tool.mypy.overrides]]
module = ["pyarrow.*"]
ignore_missing_imports = true

[tool.ruff]
line-length = 100
target-version = "py312"

[tool.ruff.lint]
select = ["E", "F", "I", "B", "UP", "SIM", "RUF"]
```

- [ ] **Step 5: Create `pixi.toml`**

```toml
[workspace]
name = "onca"
channels = ["conda-forge", "bioconda"]
platforms = ["linux-64"]

[dependencies]
python = "3.12.*"
pydantic = ">=2.8"
pandas = ">=2.2"
numpy = ">=2.0"
pyarrow = ">=17"
httpx = ">=0.27"
typer = ">=0.12"
scipy = ">=1.13"

[feature.dev.dependencies]
pytest = ">=8"
pytest-cov = "*"
mypy = ">=1.11"
ruff = ">=0.6"
pandas-stubs = "*"

[feature.r.dependencies]
r-base = "4.4.*"
r-remotes = "*"
r-jsonlite = "*"
"r-data.table" = "*"
r-stringr = "*"
r-limsolve = "*"
bioconductor-biobase = "*"

[pypi-dependencies]
onca = { path = ".", editable = true }

[environments]
default = { features = ["dev", "r"], solve-group = "main" }

[tasks]
test = "pytest -m 'not r and not reference'"
test-r = "pytest -m 'r and not reference'"
test-reference = "pytest -m reference"
lint = "ruff check src tests scripts && ruff format --check src tests scripts"
typecheck = "mypy src"
check-files = "python scripts/check_forbidden_files.py"
install-drews = "Rscript scripts/install_drews.R"
```
The R feature lists CINSignatureQuantification's `Imports` (Biobase, data.table, limSolve, stringr; the rest are base R) as conda packages so they are locked by `pixi.lock`; the package itself is installed separately (Task 7) because of its licence.

- [ ] **Step 6: Create `src/onca/__init__.py`**

```python
"""Onca: genome instability and tumour evolution analyst (research use only)."""

__version__ = "0.1.0"
```

- [ ] **Step 7: Write failing tests**

`tests/test_version.py`:
```python
import onca


def test_version_is_semver() -> None:
    parts = onca.__version__.split(".")
    assert len(parts) == 3
    assert all(p.isdigit() for p in parts)
```

`tests/test_forbidden_files.py`:
```python
import importlib.util
from pathlib import Path

_spec = importlib.util.spec_from_file_location(
    "check_forbidden_files", Path(__file__).parents[1] / "scripts" / "check_forbidden_files.py"
)
assert _spec is not None and _spec.loader is not None
cff = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(cff)


def test_flags_genomic_files() -> None:
    paths = ["src/onca/models.py", "data/tumour.vcf.gz", "x/TCGA-01.segments.txt", "a/b.BAM"]
    assert cff.find_forbidden(paths) == ["data/tumour.vcf.gz", "x/TCGA-01.segments.txt", "a/b.BAM"]


def test_allows_code_and_docs() -> None:
    assert cff.find_forbidden(["README.md", "tests/helpers.py", "pixi.lock"]) == []
```

- [ ] **Step 8: Install and verify the tests fail**

Run: `pixi install && pixi run pytest tests/test_version.py tests/test_forbidden_files.py -v`
Expected: `test_version_is_semver` PASSES; forbidden-file tests FAIL (script missing).

- [ ] **Step 9: Create `scripts/check_forbidden_files.py`**

```python
"""Fail if any genomic/patient data file is tracked by git (spec §5.2)."""

from __future__ import annotations

import subprocess
import sys
from collections.abc import Iterable

FORBIDDEN_SUFFIXES: tuple[str, ...] = (
    ".vcf", ".vcf.gz", ".bcf", ".bam", ".bai", ".cram", ".crai",
    ".fastq", ".fastq.gz", ".fq", ".fq.gz", ".seg", ".bedpe", ".maf",
    ".segments.txt",
)


def find_forbidden(paths: Iterable[str]) -> list[str]:
    return [p for p in paths if p.lower().endswith(FORBIDDEN_SUFFIXES)]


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
```

- [ ] **Step 10: Run tests, lint, types**

Run: `pixi run test && pixi run lint && pixi run typecheck && pixi run check-files`
Expected: all pass (run `pixi run ruff format src tests scripts` first if formatting differs).

- [ ] **Step 11: Create `.github/workflows/ci.yml`**

```yaml
name: ci
on:
  push:
  pull_request:

jobs:
  checks:
    runs-on: ubuntu-latest
    steps:
      - uses: actions/checkout@v4
      - uses: prefix-dev/setup-pixi@v0.8.1
        with:
          cache: true
      - run: pixi run check-files
      - run: pixi run lint
      - run: pixi run typecheck
      - run: pixi run test

  r-tools:
    runs-on: ubuntu-latest
    needs: checks
    steps:
      - uses: actions/checkout@v4
      - uses: prefix-dev/setup-pixi@v0.8.1
        with:
          cache: true
      - run: pixi run install-drews
        env:
          ONCA_ACCEPT_DREWS_LICENCE: "academic"
      - run: pixi run test-r
```
(The `r-tools` job only passes once Task 7 exists; until then it is expected to fail at `install-drews`. If a newer `setup-pixi` release exists, pin that tag instead.)

- [ ] **Step 12: Write `README.md` and `docs/dev-setup.md`**

`README.md`:
```markdown
# Onca

Genome-instability and tumour-evolution analyst for cancer researchers. **Research use only.**

Design: `docs/superpowers/specs/2026-09-24-onca-design.md`. Developer setup: `docs/dev-setup.md`.
```

`docs/dev-setup.md`:
```markdown
# Developer setup (WSL2)

1. Install pixi inside WSL2: `curl -fsSL https://pixi.sh/install.sh | sh`
2. Keep environments out of OneDrive: `pixi config set --global detached-environments true`
3. `cd /mnt/c/Users/Harry/OneDrive/Desktop/ideas/onca && pixi install`
4. Checks: `pixi run lint && pixi run typecheck && pixi run test`
5. Data lives in `ONCA_DATA_DIR` (default `~/onca-data`) — never inside the repo or OneDrive.
6. R back-end (academic licence): `ONCA_ACCEPT_DREWS_LICENCE=academic pixi run install-drews`
```

- [ ] **Step 13: Commit**

```bash
git add -A
git commit -m "chore: scaffold onca package, pixi environments, CI and forbidden-file guard

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>"
```

---

### Task 2: Genome definitions, core models, segment validation

**Files:**
- Create: `src/onca/errors.py`, `src/onca/genome.py`, `src/onca/models.py`, `src/onca/ingest/__init__.py`, `src/onca/ingest/validate.py`, `tests/helpers.py`
- Test: `tests/test_genome.py`, `tests/test_models.py`, `tests/test_validate.py`

**Interfaces:**
- Produces:
  - `errors.InputError(message: str, problems: list[str] | None = None)` with `.problems: list[str]`; `errors.ToolError(Exception)`; `errors.InsufficientDataError(ToolError)`
  - `genome.GenomeBuild` (StrEnum: `GRCH37="GRCh37"`, `GRCH38="GRCh38"`), `genome.CHROMOSOMES: tuple[str, ...]`, `genome.AUTOSOMES: tuple[str, ...]`, `genome.chromosome_length(build: GenomeBuild, chrom: str) -> int`, `genome.autosomal_length(build: GenomeBuild) -> int`, `genome.normalise_chromosome(raw: object) -> str`, `genome.parse_build(raw: str) -> GenomeBuild`, `genome.to_ucsc(build: GenomeBuild) -> str` (`"hg19"`/`"hg38"`)
  - `models.InputField` (StrEnum: `ABSOLUTE_CN`, `ALLELE_SPECIFIC_CN`, `PURITY`), `models.CopyNumberSegment(chromosome, start, end, total_cn, major_cn=None, minor_cn=None)` with `.length: int`, `models.TumourProfile(sample_label, build, source_format, segments, input_sha256, purity=None, ploidy=None)` with `.available_fields() -> frozenset[InputField]`, `.has_allele_specific: bool`
  - `ingest.validate.validate_segments(segments: Sequence[CopyNumberSegment], build: GenomeBuild) -> tuple[CopyNumberSegment, ...]` (sorted; raises `InputError`)
  - `tests/helpers.py`: `make_profile(...)`, `uniform_profile(...)`

- [ ] **Step 1: Write failing tests**

`tests/test_genome.py`:
```python
import pytest

from onca.genome import (
    AUTOSOMES, GenomeBuild, autosomal_length, chromosome_length, normalise_chromosome,
    parse_build, to_ucsc,
)


@pytest.mark.parametrize(
    ("raw", "expected"),
    [("1", "1"), ("chr1", "1"), ("CHR22", "22"), (7, "7"), ("23", "X"), ("24", "Y"),
     ("x", "X"), ("chrX", "X")],
)
def test_normalise_chromosome(raw: object, expected: str) -> None:
    assert normalise_chromosome(raw) == expected


@pytest.mark.parametrize("raw", ["chrM", "MT", "25", "1_random", ""])
def test_normalise_rejects_unknown(raw: str) -> None:
    with pytest.raises(ValueError, match="Unrecognised chromosome"):
        normalise_chromosome(raw)


def test_lengths_differ_between_builds() -> None:
    assert chromosome_length(GenomeBuild.GRCH37, "1") == 249_250_621
    assert chromosome_length(GenomeBuild.GRCH38, "1") == 248_956_422
    assert len(AUTOSOMES) == 22
    assert autosomal_length(GenomeBuild.GRCH38) == sum(
        chromosome_length(GenomeBuild.GRCH38, c) for c in AUTOSOMES
    )


@pytest.mark.parametrize(
    ("raw", "expected"),
    [("hg19", GenomeBuild.GRCH37), ("GRCh37", GenomeBuild.GRCH37), ("b37", GenomeBuild.GRCH37),
     ("hg38", GenomeBuild.GRCH38), ("grch38", GenomeBuild.GRCH38)],
)
def test_parse_build(raw: str, expected: GenomeBuild) -> None:
    assert parse_build(raw) == expected
    assert to_ucsc(expected) in {"hg19", "hg38"}


def test_parse_build_rejects_unknown() -> None:
    with pytest.raises(ValueError, match="Unknown genome build"):
        parse_build("hg18")
```

`tests/test_models.py`:
```python
import pytest
from pydantic import ValidationError

from onca.models import CopyNumberSegment, InputField
from tests.helpers import make_profile


def test_segment_length_is_inclusive() -> None:
    assert CopyNumberSegment(chromosome="1", start=1, end=100, total_cn=2).length == 100


def test_segment_rejects_end_before_start() -> None:
    with pytest.raises(ValidationError):
        CopyNumberSegment(chromosome="1", start=100, end=50, total_cn=2)


def test_segment_requires_both_alleles_or_neither() -> None:
    with pytest.raises(ValidationError, match="both"):
        CopyNumberSegment(chromosome="1", start=1, end=10, total_cn=2, major_cn=1)


def test_segment_rejects_inconsistent_alleles() -> None:
    with pytest.raises(ValidationError, match="major_cn \\+ minor_cn"):
        CopyNumberSegment(chromosome="1", start=1, end=10, total_cn=2, major_cn=3, minor_cn=1)


def test_available_fields() -> None:
    total_only = make_profile([("1", 1, 1000, 2.0, None, None)])
    assert total_only.available_fields() == frozenset({InputField.ABSOLUTE_CN})
    full = make_profile([("1", 1, 1000, 2.0, 1.0, 1.0)], purity=0.6)
    assert full.available_fields() == frozenset(
        {InputField.ABSOLUTE_CN, InputField.ALLELE_SPECIFIC_CN, InputField.PURITY}
    )
```

`tests/test_validate.py`:
```python
import pytest

from onca.errors import InputError
from onca.genome import GenomeBuild
from onca.ingest.validate import validate_segments
from onca.models import CopyNumberSegment


def seg(chrom: str, start: int, end: int) -> CopyNumberSegment:
    return CopyNumberSegment(chromosome=chrom, start=start, end=end, total_cn=2)


def test_sorts_by_chromosome_then_start() -> None:
    out = validate_segments([seg("2", 1, 10), seg("1", 50, 60), seg("1", 1, 10)], GenomeBuild.GRCH38)
    assert [(s.chromosome, s.start) for s in out] == [("1", 1), ("1", 50), ("2", 1)]


def test_rejects_empty() -> None:
    with pytest.raises(InputError, match="no copy-number segments"):
        validate_segments([], GenomeBuild.GRCH38)


def test_rejects_overlaps() -> None:
    with pytest.raises(InputError) as exc:
        validate_segments([seg("1", 1, 100), seg("1", 50, 200)], GenomeBuild.GRCH38)
    assert any("overlap" in p for p in exc.value.problems)


def test_build_mismatch_names_chromosome_and_suggests_other_build() -> None:
    # 249,000,000 is valid on GRCh37 chr1 (249,250,621) but past the end of GRCh38 chr1.
    with pytest.raises(InputError) as exc:
        validate_segments([seg("1", 248_000_000, 249_000_000)], GenomeBuild.GRCH38)
    msg = " ".join(exc.value.problems)
    assert "chromosome 1" in msg
    assert "GRCh37" in msg
```

- [ ] **Step 2: Run tests to verify they fail**

Run: `pixi run pytest tests/test_genome.py tests/test_models.py tests/test_validate.py -v`
Expected: FAIL with `ModuleNotFoundError: No module named 'onca.genome'`.

- [ ] **Step 3: Create `src/onca/errors.py`**

```python
"""Error types. Messages are written for non-expert users."""

from __future__ import annotations


class InputError(Exception):
    """The user's input files cannot be used as supplied."""

    def __init__(self, message: str, problems: list[str] | None = None) -> None:
        super().__init__(message)
        self.problems: list[str] = problems or []


class ToolError(Exception):
    """A tool could not complete."""


class InsufficientDataError(ToolError):
    """The input is valid but does not contain enough information for this analysis."""
```

- [ ] **Step 4: Create `src/onca/genome.py`**

```python
"""Reference genome builds and chromosome definitions."""

from __future__ import annotations

from enum import StrEnum


class GenomeBuild(StrEnum):
    GRCH37 = "GRCh37"
    GRCH38 = "GRCh38"


AUTOSOMES: tuple[str, ...] = tuple(str(i) for i in range(1, 23))
CHROMOSOMES: tuple[str, ...] = (*AUTOSOMES, "X", "Y")

_LENGTHS: dict[GenomeBuild, dict[str, int]] = {
    GenomeBuild.GRCH37: {
        "1": 249_250_621, "2": 243_199_373, "3": 198_022_430, "4": 191_154_276,
        "5": 180_915_260, "6": 171_115_067, "7": 159_138_663, "8": 146_364_022,
        "9": 141_213_431, "10": 135_534_747, "11": 135_006_516, "12": 133_851_895,
        "13": 115_169_878, "14": 107_349_540, "15": 102_531_392, "16": 90_354_753,
        "17": 81_195_210, "18": 78_077_248, "19": 59_128_983, "20": 63_025_520,
        "21": 48_129_895, "22": 51_304_566, "X": 155_270_560, "Y": 59_373_566,
    },
    GenomeBuild.GRCH38: {
        "1": 248_956_422, "2": 242_193_529, "3": 198_295_559, "4": 190_214_555,
        "5": 181_538_259, "6": 170_805_979, "7": 159_345_973, "8": 145_138_636,
        "9": 138_394_717, "10": 133_797_422, "11": 135_086_622, "12": 133_275_309,
        "13": 114_364_328, "14": 107_043_718, "15": 101_991_189, "16": 90_338_345,
        "17": 83_257_441, "18": 80_373_285, "19": 58_617_616, "20": 64_444_167,
        "21": 46_709_983, "22": 50_818_468, "X": 156_040_895, "Y": 57_227_415,
    },
}

_BUILD_ALIASES: dict[str, GenomeBuild] = {
    "hg19": GenomeBuild.GRCH37, "grch37": GenomeBuild.GRCH37, "b37": GenomeBuild.GRCH37,
    "hg38": GenomeBuild.GRCH38, "grch38": GenomeBuild.GRCH38,
}


def parse_build(raw: str) -> GenomeBuild:
    try:
        return _BUILD_ALIASES[raw.strip().lower()]
    except KeyError:
        raise ValueError(
            f"Unknown genome build {raw!r}. Use hg19/GRCh37 or hg38/GRCh38."
        ) from None


def to_ucsc(build: GenomeBuild) -> str:
    return "hg19" if build is GenomeBuild.GRCH37 else "hg38"


def chromosome_length(build: GenomeBuild, chrom: str) -> int:
    return _LENGTHS[build][chrom]


def autosomal_length(build: GenomeBuild) -> int:
    return sum(_LENGTHS[build][c] for c in AUTOSOMES)


def normalise_chromosome(raw: object) -> str:
    text = str(raw).strip()
    if text.lower().startswith("chr"):
        text = text[3:]
    text = {"23": "X", "24": "Y"}.get(text, text).upper()
    if text not in CHROMOSOMES:
        raise ValueError(f"Unrecognised chromosome: {raw!r}")
    return text
```

- [ ] **Step 5: Create `src/onca/models.py`**

```python
"""Canonical, validated representations of the user's tumour data."""

from __future__ import annotations

from enum import StrEnum

from pydantic import BaseModel, ConfigDict, Field, model_validator

from onca.genome import GenomeBuild

ALLELE_SUM_TOLERANCE = 0.5


class InputField(StrEnum):
    ABSOLUTE_CN = "absolute_copy_number"
    ALLELE_SPECIFIC_CN = "allele_specific_copy_number"
    PURITY = "purity"


class CopyNumberSegment(BaseModel):
    model_config = ConfigDict(frozen=True)

    chromosome: str
    start: int = Field(ge=1)
    end: int = Field(ge=1)
    total_cn: float = Field(ge=0)
    major_cn: float | None = Field(default=None, ge=0)
    minor_cn: float | None = Field(default=None, ge=0)

    @model_validator(mode="after")
    def _check(self) -> CopyNumberSegment:
        if self.end < self.start:
            raise ValueError(f"segment end {self.end} is before start {self.start}")
        if (self.major_cn is None) != (self.minor_cn is None):
            raise ValueError("major_cn and minor_cn must both be given or both be missing")
        if self.major_cn is not None and self.minor_cn is not None:
            if abs(self.major_cn + self.minor_cn - self.total_cn) > ALLELE_SUM_TOLERANCE:
                raise ValueError(
                    f"major_cn + minor_cn ({self.major_cn + self.minor_cn}) does not match "
                    f"total_cn ({self.total_cn})"
                )
        return self

    @property
    def length(self) -> int:
        return self.end - self.start + 1


class TumourProfile(BaseModel):
    model_config = ConfigDict(frozen=True)

    sample_label: str
    build: GenomeBuild
    source_format: str
    segments: tuple[CopyNumberSegment, ...]
    input_sha256: str
    purity: float | None = Field(default=None, gt=0, le=1)
    ploidy: float | None = Field(default=None, gt=0)

    @property
    def has_allele_specific(self) -> bool:
        return bool(self.segments) and all(s.major_cn is not None for s in self.segments)

    def available_fields(self) -> frozenset[InputField]:
        fields = {InputField.ABSOLUTE_CN}
        if self.has_allele_specific:
            fields.add(InputField.ALLELE_SPECIFIC_CN)
        if self.purity is not None:
            fields.add(InputField.PURITY)
        return frozenset(fields)
```

- [ ] **Step 6: Create `src/onca/ingest/__init__.py` (empty docstring) and `src/onca/ingest/validate.py`**

```python
"""Ingest: turn user files into validated TumourProfiles."""
```

```python
"""Structural validation of copy-number segments against a genome build."""

from __future__ import annotations

from collections.abc import Sequence

from onca.errors import InputError
from onca.genome import CHROMOSOMES, GenomeBuild, chromosome_length
from onca.models import CopyNumberSegment


def _other(build: GenomeBuild) -> GenomeBuild:
    return GenomeBuild.GRCH38 if build is GenomeBuild.GRCH37 else GenomeBuild.GRCH37


def validate_segments(
    segments: Sequence[CopyNumberSegment], build: GenomeBuild
) -> tuple[CopyNumberSegment, ...]:
    if not segments:
        raise InputError("The file contains no copy-number segments.")
    ordered = sorted(segments, key=lambda s: (CHROMOSOMES.index(s.chromosome), s.start))
    problems: list[str] = []
    for s in ordered:
        limit = chromosome_length(build, s.chromosome)
        if s.end > limit:
            other = _other(build)
            hint = (
                f" This position is valid on {other.value}; check the genome build."
                if s.end <= chromosome_length(other, s.chromosome)
                else ""
            )
            problems.append(
                f"Segment on chromosome {s.chromosome} ends at {s.end:,}, past the end of "
                f"chromosome {s.chromosome} in {build.value} ({limit:,}).{hint}"
            )
    for prev, cur in zip(ordered, ordered[1:], strict=False):
        if prev.chromosome == cur.chromosome and cur.start <= prev.end:
            problems.append(
                f"Segments overlap on chromosome {cur.chromosome}: {prev.start:,}-{prev.end:,} "
                f"and {cur.start:,}-{cur.end:,}."
            )
    if problems:
        raise InputError("The copy-number segments failed validation.", problems)
    return tuple(ordered)
```

- [ ] **Step 7: Create `tests/helpers.py`** (also add an empty `tests/__init__.py`)

```python
"""Synthetic tumour profiles for tests. No real patient data."""

from __future__ import annotations

from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length
from onca.models import CopyNumberSegment, TumourProfile

SegmentSpec = tuple[str, int, int, float, float | None, float | None]


def make_profile(
    specs: list[SegmentSpec],
    build: GenomeBuild = GenomeBuild.GRCH38,
    purity: float | None = None,
    ploidy: float | None = None,
    label: str = "synthetic",
) -> TumourProfile:
    segments = tuple(
        CopyNumberSegment(
            chromosome=c, start=s, end=e, total_cn=t, major_cn=ma, minor_cn=mi
        )
        for c, s, e, t, ma, mi in specs
    )
    return TumourProfile(
        sample_label=label, build=build, source_format="synthetic", segments=segments,
        input_sha256="0" * 64, purity=purity, ploidy=ploidy,
    )


def uniform_profile(
    major: float, minor: float, build: GenomeBuild = GenomeBuild.GRCH38
) -> TumourProfile:
    """Every autosome as one segment with the given allele-specific copy number."""
    specs: list[SegmentSpec] = [
        (c, 1, chromosome_length(build, c), major + minor, major, minor) for c in AUTOSOMES
    ]
    return make_profile(specs, build=build)


def busy_profile(build: GenomeBuild = GenomeBuild.GRCH38) -> TumourProfile:
    """A profile with many copy-number events (≥20 non-diploid segments), deterministic."""
    specs: list[SegmentSpec] = []
    cn_cycle = [(1.0, 1.0), (2.0, 1.0), (1.0, 0.0), (3.0, 1.0), (2.0, 2.0), (1.0, 1.0)]
    for c in AUTOSOMES:
        length = chromosome_length(build, c)
        step = length // 6
        for i, (ma, mi) in enumerate(cn_cycle):
            start = i * step + 1
            end = length if i == 5 else (i + 1) * step
            specs.append((c, start, end, ma + mi, ma, mi))
    return make_profile(specs, build=build)
```

- [ ] **Step 8: Run tests to verify they pass**

Run: `pixi run pytest tests/test_genome.py tests/test_models.py tests/test_validate.py -v && pixi run typecheck && pixi run lint`
Expected: all PASS.

- [ ] **Step 9: Commit**

```bash
git add src/onca tests
git commit -m "feat: genome builds, core models and segment validation

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>"
```

---

### Task 3: Segment file parsers with format auto-detection

**Files:**
- Create: `src/onca/ingest/formats.py`
- Test: `tests/test_formats.py`

**Interfaces:**
- Consumes: `CopyNumberSegment`, `TumourProfile`, `validate_segments`, `normalise_chromosome`, `InputError`, `GenomeBuild`.
- Produces: `formats.SegmentFormat` (StrEnum: `ASCAT`, `FACETS`, `PURPLE`, `CNVKIT`, `GENERIC`), `formats.detect_format(columns: Iterable[str]) -> SegmentFormat`, `formats.load_profile(path: Path, build: GenomeBuild, sample: str | None = None, purity: float | None = None, ploidy: float | None = None) -> TumourProfile`.

Coordinate conventions: ASCAT, FACETS, PURPLE and generic are 1-based inclusive; CNVkit is 0-based half-open (BED-like), so `start + 1`.

- [ ] **Step 1: Write failing tests** — `tests/test_formats.py`:

```python
from pathlib import Path

import pytest

from onca.errors import InputError
from onca.genome import GenomeBuild
from onca.ingest.formats import SegmentFormat, detect_format, load_profile


def write(tmp_path: Path, name: str, text: str) -> Path:
    p = tmp_path / name
    p.write_text(text)
    return p


ASCAT = (
    "sample\tchr\tstartpos\tendpos\tnMajor\tnMinor\n"
    "T1\t1\t1\t1000\t2\t1\n"
    "T1\tchr2\t1\t5000\t1\t1\n"
)


def test_detects_each_format() -> None:
    assert detect_format(["sample", "chr", "startpos", "endpos", "nMajor", "nMinor"]) is SegmentFormat.ASCAT
    assert detect_format(["chrom", "start", "end", "tcn.em", "lcn.em"]) is SegmentFormat.FACETS
    assert detect_format(
        ["chromosome", "start", "end", "copyNumber", "majorAlleleCopyNumber", "minorAlleleCopyNumber"]
    ) is SegmentFormat.PURPLE
    assert detect_format(["chromosome", "start", "end", "gene", "log2", "cn"]) is SegmentFormat.CNVKIT
    assert detect_format(["chromosome", "start", "end", "total_cn"]) is SegmentFormat.GENERIC


def test_parses_ascat(tmp_path: Path) -> None:
    prof = load_profile(write(tmp_path, "a.txt", ASCAT), GenomeBuild.GRCH38)
    assert prof.source_format == "ascat"
    assert prof.sample_label == "T1"
    assert [(s.chromosome, s.total_cn, s.major_cn, s.minor_cn) for s in prof.segments] == [
        ("1", 3.0, 2.0, 1.0), ("2", 2.0, 1.0, 1.0),
    ]
    assert len(prof.input_sha256) == 64


def test_parses_facets_with_missing_minor(tmp_path: Path) -> None:
    text = "ID\tchrom\tstart\tend\ttcn.em\tlcn.em\nT1\t1\t1\t1000\t3\t1\nT1\t23\t1\t500\t1\tNA\n"
    prof = load_profile(write(tmp_path, "f.tsv", text), GenomeBuild.GRCH38)
    first, second = prof.segments
    assert (first.total_cn, first.major_cn, first.minor_cn) == (3.0, 2.0, 1.0)
    assert (second.chromosome, second.major_cn, second.minor_cn) == ("X", None, None)
    assert not prof.has_allele_specific


def test_parses_purple_and_clamps_tiny_negatives(tmp_path: Path) -> None:
    text = (
        "chromosome\tstart\tend\tcopyNumber\tmajorAlleleCopyNumber\tminorAlleleCopyNumber\n"
        "chr1\t1\t1000\t2.02\t2.03\t-0.01\n"
    )
    seg = load_profile(write(tmp_path, "p.tsv", text), GenomeBuild.GRCH38).segments[0]
    assert seg.minor_cn == 0.0


def test_parses_cnvkit_call_output_zero_based(tmp_path: Path) -> None:
    text = "chromosome\tstart\tend\tgene\tlog2\tcn\tcn1\tcn2\nchr1\t0\t1000\t-\t0.58\t3\t2\t1\n"
    seg = load_profile(write(tmp_path, "c.call.cns", text), GenomeBuild.GRCH38).segments[0]
    assert (seg.start, seg.end, seg.total_cn, seg.major_cn, seg.minor_cn) == (1, 1000, 3.0, 2.0, 1.0)


def test_parses_comma_separated_generic(tmp_path: Path) -> None:
    text = "chromosome,start,end,total_cn\n1,1,1000,2\n"
    prof = load_profile(write(tmp_path, "g.csv", text), GenomeBuild.GRCH38)
    assert prof.segments[0].total_cn == 2.0


# Review Focus 1: log2 ratio input (e.g. CNVkit .cns before `cnvkit.py call`)
def test_rejects_log2_ratio_file_with_remedy(tmp_path: Path) -> None:
    text = "chromosome\tstart\tend\tgene\tlog2\tdepth\tweight\nchr1\t0\t1000\t-\t0.3\t50\t1\n"
    with pytest.raises(InputError) as exc:
        load_profile(write(tmp_path, "x.cns", text), GenomeBuild.GRCH38)
    msg = str(exc.value) + " ".join(exc.value.problems)
    assert "log2" in msg
    assert "absolute copy number" in msg
    assert "cnvkit.py call" in msg


# Review Focus 2: multi-sample file with no sample chosen
def test_multi_sample_file_requires_choice(tmp_path: Path) -> None:
    text = ASCAT + "T2\t1\t1\t1000\t1\t1\n"
    path = write(tmp_path, "multi.txt", text)
    with pytest.raises(InputError) as exc:
        load_profile(path, GenomeBuild.GRCH38)
    assert "T1" in " ".join(exc.value.problems) and "T2" in " ".join(exc.value.problems)
    assert load_profile(path, GenomeBuild.GRCH38, sample="T2").sample_label == "T2"


def test_unknown_sample_is_reported(tmp_path: Path) -> None:
    with pytest.raises(InputError, match="not found"):
        load_profile(write(tmp_path, "a.txt", ASCAT), GenomeBuild.GRCH38, sample="NOPE")


def test_unrecognised_columns_list_supported_formats(tmp_path: Path) -> None:
    with pytest.raises(InputError) as exc:
        load_profile(write(tmp_path, "u.tsv", "a\tb\n1\t2\n"), GenomeBuild.GRCH38)
    assert "ASCAT" in " ".join(exc.value.problems)


def test_bad_rows_are_reported_with_row_numbers(tmp_path: Path) -> None:
    text = "chromosome\tstart\tend\ttotal_cn\n1\t1\t1000\t2\nchrM\t1\t100\t2\n"
    with pytest.raises(InputError) as exc:
        load_profile(write(tmp_path, "bad.tsv", text), GenomeBuild.GRCH38)
    assert any("row 3" in p for p in exc.value.problems)
```

- [ ] **Step 2: Run to verify failure**

Run: `pixi run pytest tests/test_formats.py -v`
Expected: FAIL with `ModuleNotFoundError: No module named 'onca.ingest.formats'`.

- [ ] **Step 3: Implement `src/onca/ingest/formats.py`**

```python
"""Detect and parse copy-number segment files from common callers."""

from __future__ import annotations

import hashlib
from collections.abc import Iterable
from dataclasses import dataclass
from enum import StrEnum
from pathlib import Path

import pandas as pd

from onca.errors import InputError
from onca.genome import GenomeBuild, normalise_chromosome
from onca.ingest.validate import validate_segments
from onca.models import CopyNumberSegment, TumourProfile

NEGATIVE_CLAMP_LIMIT = -0.5


class SegmentFormat(StrEnum):
    ASCAT = "ascat"
    FACETS = "facets"
    PURPLE = "purple"
    CNVKIT = "cnvkit"
    GENERIC = "generic"


@dataclass(frozen=True)
class _Spec:
    required: frozenset[str]
    chrom: str
    start: str
    end: str
    sample: str | None
    zero_based: bool


_SPECS: dict[SegmentFormat, _Spec] = {
    SegmentFormat.PURPLE: _Spec(
        frozenset({"chromosome", "start", "end", "copyNumber",
                   "majorAlleleCopyNumber", "minorAlleleCopyNumber"}),
        "chromosome", "start", "end", None, False),
    SegmentFormat.FACETS: _Spec(
        frozenset({"chrom", "start", "end", "tcn.em", "lcn.em"}),
        "chrom", "start", "end", "ID", False),
    SegmentFormat.ASCAT: _Spec(
        frozenset({"chr", "startpos", "endpos", "nMajor", "nMinor"}),
        "chr", "startpos", "endpos", "sample", False),
    SegmentFormat.CNVKIT: _Spec(
        frozenset({"chromosome", "start", "end", "log2", "cn"}),
        "chromosome", "start", "end", None, True),
    SegmentFormat.GENERIC: _Spec(
        frozenset({"chromosome", "start", "end", "total_cn"}),
        "chromosome", "start", "end", "sample", False),
}

_LOG2_COLUMNS = frozenset({"log2", "seg.mean", "Segment_Mean"})

SUPPORTED_HELP = (
    "Supported absolute copy-number formats: ASCAT segments, FACETS cncf, PURPLE "
    "somatic CNV, CNVkit `call` output (.call.cns), or a generic table with columns "
    "chromosome, start, end, total_cn (optionally major_cn, minor_cn, sample)."
)


def detect_format(columns: Iterable[str]) -> SegmentFormat:
    cols = set(columns)
    for fmt, spec in _SPECS.items():
        if spec.required <= cols:
            return fmt
    if cols & _LOG2_COLUMNS:
        raise InputError(
            "This file contains log2 copy-number ratios, but Onca needs absolute copy number.",
            [
                "Log2 ratios describe relative change, not how many copies are present, so "
                "ploidy, genome doubling and CIN signatures cannot be computed from them.",
                "If you used CNVkit, run `cnvkit.py call` (ideally with --purity and a VCF of "
                "heterozygous SNPs) and upload the resulting .call.cns file.",
                SUPPORTED_HELP,
            ],
        )
    raise InputError(
        "Onca did not recognise the columns in this file.",
        [f"Columns found: {', '.join(sorted(cols))}.", SUPPORTED_HELP],
    )


def _read_table(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    if df.shape[1] == 1:
        df = pd.read_csv(path, sep=",", dtype=str, keep_default_na=False)
    return df


def _num(value: str) -> float | None:
    v = value.strip()
    if v == "" or v.upper() in {"NA", "NAN", "NULL"}:
        return None
    return float(v)


def _clamp(value: float | None) -> float | None:
    if value is not None and NEGATIVE_CLAMP_LIMIT <= value < 0:
        return 0.0
    return value


def _alleles(fmt: SegmentFormat, row: pd.Series) -> tuple[float | None, float | None, float | None]:
    """Return (total, major, minor) for one row."""
    if fmt is SegmentFormat.ASCAT:
        ma, mi = _num(row["nMajor"]), _num(row["nMinor"])
        total = None if ma is None or mi is None else ma + mi
        return total, ma, mi
    if fmt is SegmentFormat.FACETS:
        total, lcn = _num(row["tcn.em"]), _num(row["lcn.em"])
        if total is None or lcn is None:
            return total, None, None
        return total, total - lcn, lcn
    if fmt is SegmentFormat.PURPLE:
        return (
            _clamp(_num(row["copyNumber"])),
            _clamp(_num(row["majorAlleleCopyNumber"])),
            _clamp(_num(row["minorAlleleCopyNumber"])),
        )
    if fmt is SegmentFormat.CNVKIT:
        total = _num(row["cn"])
        a = _num(row["cn1"]) if "cn1" in row.index else None
        b = _num(row["cn2"]) if "cn2" in row.index else None
        if a is None or b is None:
            return total, None, None
        return total, max(a, b), min(a, b)
    total = _num(row["total_cn"])
    ma = _num(row["major_cn"]) if "major_cn" in row.index else None
    mi = _num(row["minor_cn"]) if "minor_cn" in row.index else None
    return total, ma, mi


def _select_sample(df: pd.DataFrame, column: str | None, sample: str | None) -> tuple[pd.DataFrame, str | None]:
    if column is None or column not in df.columns:
        if sample is not None:
            raise InputError(f"Sample {sample!r} not found: this file has no sample column.")
        return df, None
    names = sorted(df[column].unique().tolist())
    if sample is None:
        if len(names) > 1:
            raise InputError(
                "This file contains more than one sample; choose which one to analyse.",
                [f"Samples in file: {', '.join(names)}."],
            )
        return df, names[0]
    if sample not in names:
        raise InputError(
            f"Sample {sample!r} not found in this file.", [f"Samples in file: {', '.join(names)}."]
        )
    return df[df[column] == sample], sample


def load_profile(
    path: Path,
    build: GenomeBuild,
    sample: str | None = None,
    purity: float | None = None,
    ploidy: float | None = None,
) -> TumourProfile:
    raw = path.read_bytes()
    df = _read_table(path)
    fmt = detect_format(df.columns)
    spec = _SPECS[fmt]
    df, chosen = _select_sample(df, spec.sample, sample)

    segments: list[CopyNumberSegment] = []
    problems: list[str] = []
    for i, (_, row) in enumerate(df.iterrows()):
        line = i + 2  # header is row 1
        try:
            total, ma, mi = _alleles(fmt, row)
            if total is None:
                raise ValueError("missing total copy number")
            start = int(float(row[spec.start])) + (1 if spec.zero_based else 0)
            segments.append(
                CopyNumberSegment(
                    chromosome=normalise_chromosome(row[spec.chrom]),
                    start=start, end=int(float(row[spec.end])),
                    total_cn=total, major_cn=ma, minor_cn=mi,
                )
            )
        except ValueError as exc:
            problems.append(f"row {line}: {exc}")
    if problems:
        raise InputError("Some rows could not be read.", problems)

    return TumourProfile(
        sample_label=chosen or path.name.split(".")[0],
        build=build,
        source_format=fmt.value,
        segments=validate_segments(segments, build),
        input_sha256=hashlib.sha256(raw).hexdigest(),
        purity=purity,
        ploidy=ploidy,
    )
```
Note: pydantic's `ValidationError` subclasses `ValueError`, so model validation failures are reported per row.

- [ ] **Step 4: Run tests**

Run: `pixi run pytest tests/test_formats.py -v && pixi run typecheck && pixi run lint`
Expected: all PASS.

- [ ] **Step 5: Commit**

```bash
git add src/onca/ingest/formats.py tests/test_formats.py
git commit -m "feat: parse ASCAT, FACETS, PURPLE, CNVkit and generic segment files

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>"
```

---

### Task 4: Tool contract

**Files:**
- Create: `src/onca/tools/__init__.py`, `src/onca/tools/base.py`
- Test: `tests/test_tool_base.py`

**Interfaces:**
- Consumes: `TumourProfile`, `InputField`, `ToolError`, `InsufficientDataError`, `onca.__version__`.
- Produces: `ToolStatus` (StrEnum `OK="ok"`, `SKIPPED="skipped"`, `FAILED="failed"`), `Param = str | int | float | bool`, `ToolOutput(data: dict[str, Any], summary: str, qc_flags: list[str] = [], dependencies: dict[str, str] = {}, backend: str | None = None)`, `Provenance(tool_name, tool_version, backend, dependencies, params, input_sha256, onca_version, runtime_seconds)`, `ToolResult(result_id, tool_name, title, status, reason, data, summary, qc_flags, provenance)`, `Tool` (Protocol: `name`, `title`, `version`, `citation`, `requires: frozenset[InputField]`, `run(profile, params) -> ToolOutput`), `execute_tool(tool: Tool, profile: TumourProfile, params: Mapping[str, Param] | None = None) -> ToolResult`, `MISSING_FIELD_REMEDIES: dict[InputField, str]`.

- [ ] **Step 1: Write failing tests** — `tests/test_tool_base.py`:

```python
from collections.abc import Mapping

from onca.errors import InsufficientDataError, ToolError
from onca.models import InputField, TumourProfile
from onca.tools.base import Param, ToolOutput, ToolStatus, execute_tool
from tests.helpers import make_profile

PROFILE = make_profile([("1", 1, 1000, 2.0, None, None)])


class FakeTool:
    name = "fake"
    title = "Fake tool"
    version = "1.0.0"
    citation = "none"

    def __init__(self, requires: frozenset[InputField], behaviour: str = "ok") -> None:
        self.requires = requires
        self.behaviour = behaviour

    def run(self, profile: TumourProfile, params: Mapping[str, Param]) -> ToolOutput:
        if self.behaviour == "insufficient":
            raise InsufficientDataError("too few events")
        if self.behaviour == "tool_error":
            raise ToolError("R crashed")
        if self.behaviour == "bug":
            raise ZeroDivisionError("division by zero")
        return ToolOutput(data={"x": 1, "p": params.get("p")}, summary="Fine.")


def test_ok_result_has_provenance() -> None:
    r = execute_tool(FakeTool(frozenset({InputField.ABSOLUTE_CN})), PROFILE, {"p": 3})
    assert r.status is ToolStatus.OK
    assert r.data == {"x": 1, "p": 3}
    assert r.result_id == "fake:" + PROFILE.input_sha256[:12]
    assert r.provenance.params == {"p": 3}
    assert r.provenance.tool_version == "1.0.0"


def test_missing_inputs_skip_with_remedy() -> None:
    r = execute_tool(FakeTool(frozenset({InputField.ALLELE_SPECIFIC_CN})), PROFILE)
    assert r.status is ToolStatus.SKIPPED
    assert r.reason is not None and "allele-specific" in r.reason


def test_insufficient_data_is_skipped_not_failed() -> None:
    r = execute_tool(FakeTool(frozenset({InputField.ABSOLUTE_CN}), "insufficient"), PROFILE)
    assert r.status is ToolStatus.SKIPPED
    assert r.reason == "too few events"


def test_tool_error_is_failed_with_reason() -> None:
    r = execute_tool(FakeTool(frozenset({InputField.ABSOLUTE_CN}), "tool_error"), PROFILE)
    assert (r.status, r.reason) == (ToolStatus.FAILED, "R crashed")


def test_unexpected_exception_never_escapes() -> None:
    r = execute_tool(FakeTool(frozenset({InputField.ABSOLUTE_CN}), "bug"), PROFILE)
    assert r.status is ToolStatus.FAILED
    assert r.reason is not None and "ZeroDivisionError" in r.reason
```

- [ ] **Step 2: Run to verify failure**

Run: `pixi run pytest tests/test_tool_base.py -v`
Expected: FAIL with `ModuleNotFoundError: No module named 'onca.tools'`.

- [ ] **Step 3: Implement** — `src/onca/tools/__init__.py`: `"""Deterministic analysis tools (spec §6.2)."""`; `src/onca/tools/base.py`:

```python
"""The tool contract every analysis implements (spec §6.2)."""

from __future__ import annotations

import logging
import time
from collections.abc import Mapping
from enum import StrEnum
from typing import Any, Protocol

from pydantic import BaseModel, Field

from onca import __version__
from onca.errors import InsufficientDataError, ToolError
from onca.models import InputField, TumourProfile

log = logging.getLogger(__name__)

Param = str | int | float | bool

MISSING_FIELD_REMEDIES: dict[InputField, str] = {
    InputField.ABSOLUTE_CN: "absolute copy-number segments",
    InputField.ALLELE_SPECIFIC_CN: (
        "allele-specific copy number (major/minor alleles), e.g. from ASCAT, FACETS, PURPLE, "
        "or `cnvkit.py call` run with a VCF of heterozygous SNPs"
    ),
    InputField.PURITY: "tumour purity (from your copy-number caller or a pathology estimate)",
}


class ToolStatus(StrEnum):
    OK = "ok"
    SKIPPED = "skipped"
    FAILED = "failed"


class ToolOutput(BaseModel):
    data: dict[str, Any]
    summary: str
    qc_flags: list[str] = Field(default_factory=list)
    dependencies: dict[str, str] = Field(default_factory=dict)
    backend: str | None = None


class Provenance(BaseModel):
    tool_name: str
    tool_version: str
    backend: str | None
    dependencies: dict[str, str]
    params: dict[str, Param]
    input_sha256: str
    onca_version: str
    runtime_seconds: float


class ToolResult(BaseModel):
    result_id: str
    tool_name: str
    title: str
    status: ToolStatus
    reason: str | None
    data: dict[str, Any]
    summary: str | None
    qc_flags: list[str]
    provenance: Provenance


class Tool(Protocol):
    name: str
    title: str
    version: str
    citation: str
    requires: frozenset[InputField]

    def run(self, profile: TumourProfile, params: Mapping[str, Param]) -> ToolOutput: ...


def execute_tool(
    tool: Tool, profile: TumourProfile, params: Mapping[str, Param] | None = None
) -> ToolResult:
    params = dict(params or {})
    started = time.perf_counter()
    output: ToolOutput | None = None
    status = ToolStatus.OK
    reason: str | None = None

    missing = sorted(tool.requires - profile.available_fields())
    if missing:
        status = ToolStatus.SKIPPED
        reason = "Requires " + "; ".join(MISSING_FIELD_REMEDIES[f] for f in missing) + "."
    else:
        try:
            output = tool.run(profile, params)
        except InsufficientDataError as exc:
            status, reason = ToolStatus.SKIPPED, str(exc)
        except ToolError as exc:
            status, reason = ToolStatus.FAILED, str(exc)
        except Exception as exc:  # noqa: BLE001 — a tool bug must never crash an analysis
            log.exception("Unexpected error in tool %s", tool.name)
            status = ToolStatus.FAILED
            reason = f"Unexpected error in {tool.name}: {type(exc).__name__}: {exc}"

    return ToolResult(
        result_id=f"{tool.name}:{profile.input_sha256[:12]}",
        tool_name=tool.name,
        title=tool.title,
        status=status,
        reason=reason,
        data=output.data if output else {},
        summary=output.summary if output else None,
        qc_flags=output.qc_flags if output else [],
        provenance=Provenance(
            tool_name=tool.name,
            tool_version=tool.version,
            backend=output.backend if output else None,
            dependencies=output.dependencies if output else {},
            params=params,
            input_sha256=profile.input_sha256,
            onca_version=__version__,
            runtime_seconds=round(time.perf_counter() - started, 3),
        ),
    )
```

- [ ] **Step 4: Run tests** — `pixi run pytest tests/test_tool_base.py -v && pixi run typecheck && pixi run lint` → PASS.

- [ ] **Step 5: Commit**

```bash
git add src/onca/tools tests/test_tool_base.py
git commit -m "feat: tool contract with provenance and non-silent skip/fail

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>"
```

---

### Task 5: Capability report

**Files:**
- Create: `src/onca/capability.py`
- Test: `tests/test_capability.py`

**Interfaces:**
- Consumes: `Tool`, `MISSING_FIELD_REMEDIES`, `TumourProfile`, `InputField`.
- Produces: `CapabilityItem(tool_name: str, title: str, available: bool, missing: list[InputField], message: str)`, `CapabilityReport(items: list[CapabilityItem])` with `.available_tool_names() -> set[str]`, `assess_capabilities(profile: TumourProfile, tools: Sequence[Tool]) -> CapabilityReport`.

- [ ] **Step 1: Write failing test** — `tests/test_capability.py`:

```python
from collections.abc import Mapping

from onca.capability import assess_capabilities
from onca.models import InputField, TumourProfile
from onca.tools.base import Param, ToolOutput
from tests.helpers import make_profile


class Needs:
    version = "1"
    citation = "-"

    def __init__(self, name: str, requires: set[InputField]) -> None:
        self.name = name
        self.title = name.title()
        self.requires = frozenset(requires)

    def run(self, profile: TumourProfile, params: Mapping[str, Param]) -> ToolOutput:
        raise NotImplementedError


def test_reports_available_and_unlockable_tools() -> None:
    profile = make_profile([("1", 1, 1000, 2.0, None, None)])
    report = assess_capabilities(
        profile,
        [Needs("ploidy", {InputField.ABSOLUTE_CN}), Needs("wgd", {InputField.ALLELE_SPECIFIC_CN})],
    )
    assert report.available_tool_names() == {"ploidy"}
    wgd = next(i for i in report.items if i.tool_name == "wgd")
    assert wgd.missing == [InputField.ALLELE_SPECIFIC_CN]
    assert wgd.message.startswith("To unlock Wgd, provide allele-specific copy number")
    ploidy = next(i for i in report.items if i.tool_name == "ploidy")
    assert ploidy.message == "Ploidy can run with the files provided."
```

- [ ] **Step 2: Run to verify failure** — `pixi run pytest tests/test_capability.py -v` → FAIL (module missing).

- [ ] **Step 3: Implement `src/onca/capability.py`**

```python
"""What can be analysed with the files the user supplied (spec §6.1)."""

from __future__ import annotations

from collections.abc import Sequence

from pydantic import BaseModel

from onca.models import InputField, TumourProfile
from onca.tools.base import MISSING_FIELD_REMEDIES, Tool


class CapabilityItem(BaseModel):
    tool_name: str
    title: str
    available: bool
    missing: list[InputField]
    message: str


class CapabilityReport(BaseModel):
    items: list[CapabilityItem]

    def available_tool_names(self) -> set[str]:
        return {i.tool_name for i in self.items if i.available}


def assess_capabilities(profile: TumourProfile, tools: Sequence[Tool]) -> CapabilityReport:
    have = profile.available_fields()
    items: list[CapabilityItem] = []
    for tool in tools:
        missing = sorted(tool.requires - have)
        if missing:
            needs = "; and ".join(MISSING_FIELD_REMEDIES[f] for f in missing)
            message = f"To unlock {tool.title}, provide {needs}."
        else:
            message = f"{tool.title} can run with the files provided."
        items.append(
            CapabilityItem(
                tool_name=tool.name, title=tool.title, available=not missing,
                missing=missing, message=message,
            )
        )
    return CapabilityReport(items=items)
```

- [ ] **Step 4: Run tests** — PASS; typecheck and lint pass.

- [ ] **Step 5: Commit**

```bash
git add src/onca/capability.py tests/test_capability.py
git commit -m "feat: capability report explains what the user's files unlock

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>"
```

---

### Task 6: Ploidy and WGD tools

**Files:**
- Create: `src/onca/tools/genome_state.py`
- Test: `tests/test_genome_state.py`

**Interfaces:**
- Consumes: tool contract, `TumourProfile`, `AUTOSOMES`, `autosomal_length`, `InsufficientDataError`.
- Produces: `PloidyTool` (name `"ploidy"`; data keys `ploidy`, `ploidy_source` ∈ {`"caller"`, `"segments"`}, `segment_weighted_ploidy`, `fraction_genome_altered`, `purity`, `autosomal_coverage`); `WgdTool` (name `"wgd"`; data keys `wgd: bool`, `fraction_major_cn_ge_2`, `criterion="bielski_2018"`); helper `autosomal_segments(profile) -> list[CopyNumberSegment]`; constant `COUNTED_MAJOR_CN = 1.5` (major copy number ≥ 1.5 counts as ≥2, tolerating subclonal/fractional callers).

- [ ] **Step 1: Write failing tests** — `tests/test_genome_state.py`:

```python
import pytest

from onca.tools.base import ToolStatus, execute_tool
from onca.tools.genome_state import PloidyTool, WgdTool
from tests.helpers import make_profile, uniform_profile


def test_diploid_genome() -> None:
    r = execute_tool(PloidyTool(), uniform_profile(1, 1))
    assert r.status is ToolStatus.OK
    assert r.data["ploidy"] == pytest.approx(2.0)
    assert r.data["ploidy_source"] == "segments"
    assert r.data["fraction_genome_altered"] == 0.0
    assert r.data["autosomal_coverage"] == pytest.approx(1.0)


def test_doubled_genome_is_wgd() -> None:
    profile = uniform_profile(2, 2)
    assert execute_tool(PloidyTool(), profile).data["ploidy"] == pytest.approx(4.0)
    r = execute_tool(WgdTool(), profile)
    assert r.data["wgd"] is True
    assert r.data["fraction_major_cn_ge_2"] == pytest.approx(1.0)


def test_non_doubled_genome_is_not_wgd() -> None:
    assert execute_tool(WgdTool(), uniform_profile(1, 1)).data["wgd"] is False


def test_caller_ploidy_takes_precedence_and_disagreement_is_flagged() -> None:
    base = uniform_profile(1, 1)
    profile = base.model_copy(update={"ploidy": 3.1})
    r = execute_tool(PloidyTool(), profile)
    assert r.data["ploidy"] == pytest.approx(3.1)
    assert r.data["ploidy_source"] == "caller"
    assert "caller_ploidy_differs_from_segments" in r.qc_flags


def test_partial_coverage_is_flagged() -> None:
    profile = make_profile([("1", 1, 50_000_000, 2.0, 1.0, 1.0)])
    r = execute_tool(PloidyTool(), profile)
    assert "low_genome_coverage" in r.qc_flags


def test_only_sex_chromosomes_is_insufficient() -> None:
    profile = make_profile([("X", 1, 1_000_000, 1.0, 1.0, 0.0)])
    r = execute_tool(PloidyTool(), profile)
    assert r.status is ToolStatus.SKIPPED
    assert r.reason is not None and "autosom" in r.reason


def test_wgd_skipped_without_allele_specific_data() -> None:
    profile = make_profile([("1", 1, 1000, 4.0, None, None)])
    assert execute_tool(WgdTool(), profile).status is ToolStatus.SKIPPED


def test_deterministic() -> None:
    p = uniform_profile(2, 1)
    assert execute_tool(PloidyTool(), p).data == execute_tool(PloidyTool(), p).data
```

- [ ] **Step 2: Run to verify failure** — `pixi run pytest tests/test_genome_state.py -v` → FAIL (module missing).

- [ ] **Step 3: Implement `src/onca/tools/genome_state.py`**

```python
"""Ploidy, fraction genome altered, and whole-genome doubling."""

from __future__ import annotations

from collections.abc import Mapping

from onca.errors import InsufficientDataError
from onca.genome import AUTOSOMES, autosomal_length
from onca.models import CopyNumberSegment, InputField, TumourProfile
from onca.tools.base import Param, ToolOutput

LOW_COVERAGE = 0.8
PLOIDY_DISAGREEMENT = 0.3
COUNTED_MAJOR_CN = 1.5
WGD_THRESHOLD = 0.5
WGD_BORDERLINE = 0.05


def autosomal_segments(profile: TumourProfile) -> list[CopyNumberSegment]:
    segs = [s for s in profile.segments if s.chromosome in AUTOSOMES]
    if not segs:
        raise InsufficientDataError(
            "No autosomal segments were found (only sex chromosomes), so genome-wide "
            "measures cannot be calculated."
        )
    return segs


class PloidyTool:
    name = "ploidy"
    title = "Ploidy and genome alteration"
    version = "1.0.0"
    citation = (
        "Length-weighted mean autosomal copy number; fraction of the autosomal genome whose "
        "rounded copy number differs from the rounded ploidy."
    )
    requires = frozenset({InputField.ABSOLUTE_CN})

    def run(self, profile: TumourProfile, params: Mapping[str, Param]) -> ToolOutput:
        segs = autosomal_segments(profile)
        covered = sum(s.length for s in segs)
        estimated = sum(s.length * s.total_cn for s in segs) / covered
        ploidy = profile.ploidy if profile.ploidy is not None else estimated
        source = "caller" if profile.ploidy is not None else "segments"
        baseline = round(ploidy)
        altered = sum(s.length for s in segs if round(s.total_cn) != baseline) / covered
        coverage = covered / autosomal_length(profile.build)

        flags: list[str] = []
        if coverage < LOW_COVERAGE:
            flags.append("low_genome_coverage")
        if profile.ploidy is not None and abs(profile.ploidy - estimated) > PLOIDY_DISAGREEMENT:
            flags.append("caller_ploidy_differs_from_segments")

        return ToolOutput(
            data={
                "ploidy": round(ploidy, 4),
                "ploidy_source": source,
                "segment_weighted_ploidy": round(estimated, 4),
                "fraction_genome_altered": round(altered, 4),
                "purity": profile.purity,
                "autosomal_coverage": round(coverage, 4),
            },
            summary=(
                f"Estimated ploidy is {ploidy:.2f} (from {source}); {altered:.0%} of the "
                f"autosomal genome differs from the baseline copy number of {baseline}."
            ),
            qc_flags=flags,
        )


class WgdTool:
    name = "wgd"
    title = "Whole-genome doubling"
    version = "1.0.0"
    citation = (
        "Bielski et al., Nature Genetics 2018: WGD when the major-allele copy number is ≥2 "
        "across more than 50% of the autosomal genome."
    )
    requires = frozenset({InputField.ALLELE_SPECIFIC_CN})

    def run(self, profile: TumourProfile, params: Mapping[str, Param]) -> ToolOutput:
        segs = autosomal_segments(profile)
        covered = sum(s.length for s in segs)
        doubled = sum(
            s.length for s in segs if s.major_cn is not None and s.major_cn >= COUNTED_MAJOR_CN
        )
        fraction = doubled / covered
        wgd = fraction > WGD_THRESHOLD
        flags = ["wgd_borderline"] if abs(fraction - WGD_THRESHOLD) <= WGD_BORDERLINE else []
        verdict = "has likely undergone" if wgd else "shows no evidence of"
        return ToolOutput(
            data={
                "wgd": wgd,
                "fraction_major_cn_ge_2": round(fraction, 4),
                "criterion": "bielski_2018",
            },
            summary=(
                f"This tumour {verdict} whole-genome doubling: the major allele has two or more "
                f"copies across {fraction:.0%} of the autosomal genome (threshold 50%)."
            ),
            qc_flags=flags,
        )
```

- [ ] **Step 4: Run tests** — PASS; typecheck and lint pass.

- [ ] **Step 5: Commit**

```bash
git add src/onca/tools/genome_state.py tests/test_genome_state.py
git commit -m "feat: ploidy and whole-genome doubling tools

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>"
```

---

### Task 7: R runner, Drews back-end, CIN signature tool

**Files:**
- Create: `scripts/install_drews.R`, `src/onca/tools/r_runner.py`, `src/onca/tools/r/cin_signatures_drews.R`, `src/onca/tools/cin_signatures.py`
- Test: `tests/test_cin_signatures.py`, `tests/test_r_runner.py`

**Interfaces:**
- Consumes: tool contract, `TumourProfile`, `to_ucsc`, `ToolError`, `InsufficientDataError`.
- Produces:
  - `r_runner.run_rscript(script: Path, args: Sequence[str], timeout_s: int = 1800) -> None` (raises `ToolError`), `r_runner.r_script(name: str) -> Path`
  - `cin_signatures.BatchResult(package_version: str, activities: dict[str, dict[str, float]], excluded: list[str])`
  - `cin_signatures.CinBackend` (Protocol: `name`, `citation`, `licence_notice`, `quantify_many(profiles: Sequence[TumourProfile]) -> BatchResult`)
  - `cin_signatures.DrewsBackend(timeout_s: int = 1800)`
  - `cin_signatures.CinSignatureTool(backend: CinBackend)` — name `"cin_signatures"`; data keys `backend`, `activities: dict[str, float]`, `licence_notice`
  - `cin_signatures.count_cn_events(profile) -> int`, `MIN_CN_EVENTS = 20`

The Drews package drops "quiet" samples with fewer than 20 segments whose copy number ≠ 2 (`removeQuietSamples`, `DCIN = 20L`). Onca checks this up front so the user gets a clear explanation instead of an opaque R result.

- [ ] **Step 1: Create `scripts/install_drews.R`**

```r
# Installs CINSignatureQuantification (Drews et al., Nature 2022) into the active R library.
# Licence: Available Source Licence (ASL) — academic, non-commercial use only.
# Commercial use requires a licence from the copyright holders (University of Cambridge / CNIO).
pinned <- "9cd18c73eea407c7e191a1895a896559ca560a41"  # tag v1.2.0

cat(paste(
  "CINSignatureQuantification is licensed for ACADEMIC, NON-COMMERCIAL use only.",
  "Commercial use requires a separate licence from the copyright holders.",
  sep = "\n"), "\n")
if (Sys.getenv("ONCA_ACCEPT_DREWS_LICENCE") != "academic") {
  stop("Set ONCA_ACCEPT_DREWS_LICENCE=academic to confirm academic, non-commercial use.")
}
remotes::install_github(
  "markowetzlab/CINSignatureQuantification",
  ref = pinned, dependencies = FALSE, upgrade = "never"
)
suppressPackageStartupMessages(library(CINSignatureQuantification))
stopifnot(as.character(packageVersion("CINSignatureQuantification")) == "1.2.0")
cat("Installed CINSignatureQuantification", as.character(packageVersion("CINSignatureQuantification")), "\n")
```

- [ ] **Step 2: Install and confirm the R interface matches this plan**

Run:
```bash
ONCA_ACCEPT_DREWS_LICENCE=academic pixi run install-drews
pixi run Rscript -e 'library(CINSignatureQuantification); print(args(quantifyCNSignatures)); print(showMethods("getActivities"))'
```
Expected: installs v1.2.0; `quantifyCNSignatures` shows arguments `object, experimentName, method, cores, build, cancer.subset`. If installation fails on a missing R dependency, add it to `[feature.r.dependencies]` in `pixi.toml` as `r-<name>` (CRAN) or `bioconductor-<name>` (Bioconductor), `pixi install`, and retry.

- [ ] **Step 3: Create `src/onca/tools/r/cin_signatures_drews.R`**

```r
# Usage: Rscript cin_signatures_drews.R <input.tsv> <output.json> <hg19|hg38>
# Input columns: chromosome, start, end, segVal, sample (absolute copy number).
args <- commandArgs(trailingOnly = TRUE)
input <- args[1]; output <- args[2]; build <- args[3]
suppressPackageStartupMessages({
  library(jsonlite)
  library(CINSignatureQuantification)
})
result <- tryCatch({
  segs <- read.table(input, header = TRUE, sep = "\t", stringsAsFactors = FALSE,
                     colClasses = c("character", "numeric", "numeric", "numeric", "character"))
  requested <- unique(segs$sample)
  quant <- quantifyCNSignatures(segs, experimentName = "onca", method = "drews",
                                cores = 1, build = build)
  act <- getActivities(quant)
  kept <- intersect(requested, rownames(act))
  activities <- lapply(setNames(kept, kept), function(s) as.list(act[s, ]))
  list(package_version = as.character(packageVersion("CINSignatureQuantification")),
       activities = activities,
       excluded = I(setdiff(requested, kept)))
}, error = function(e) list(error = conditionMessage(e)))
write_json(result, output, auto_unbox = TRUE, digits = NA)
```

- [ ] **Step 4: Write failing tests**

`tests/test_r_runner.py`:
```python
from pathlib import Path

import pytest

from onca.errors import ToolError
from onca.tools import r_runner


def test_missing_rscript_gives_actionable_error(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(r_runner.shutil, "which", lambda _: None)
    with pytest.raises(ToolError, match="pixi"):
        r_runner.run_rscript(Path("x.R"), [])


def test_bundled_script_exists() -> None:
    assert r_runner.r_script("cin_signatures_drews.R").is_file()
```

`tests/test_cin_signatures.py`:
```python
from collections.abc import Sequence

import pytest

from onca.models import TumourProfile
from onca.tools.base import ToolStatus, execute_tool
from onca.tools.cin_signatures import (
    MIN_CN_EVENTS, BatchResult, CinSignatureTool, DrewsBackend, count_cn_events,
)
from tests.helpers import busy_profile, uniform_profile


class FakeBackend:
    name = "fake"
    citation = "Fake 2024"
    licence_notice = "test only"

    def __init__(self, exclude: bool = False) -> None:
        self.exclude = exclude

    def quantify_many(self, profiles: Sequence[TumourProfile]) -> BatchResult:
        label = profiles[0].sample_label
        if self.exclude:
            return BatchResult(package_version="0", activities={}, excluded=[label])
        return BatchResult(
            package_version="0",
            activities={label: {"CX1": 0.5, "CX2": 0.1, "CX3": 0.3, "CX4": 0.1}},
            excluded=[],
        )


def test_top_signatures_summarised() -> None:
    r = execute_tool(CinSignatureTool(FakeBackend()), busy_profile())
    assert r.status is ToolStatus.OK
    assert r.data["activities"]["CX1"] == 0.5
    assert r.summary == "Strongest CIN signatures: CX1 (0.50), CX3 (0.30), CX2 (0.10)."
    assert r.provenance.backend == "fake"


# Review Focus 5: quiet near-diploid tumour
def test_quiet_tumour_is_skipped_with_explanation() -> None:
    quiet = uniform_profile(1, 1)
    assert count_cn_events(quiet) < MIN_CN_EVENTS
    r = execute_tool(CinSignatureTool(FakeBackend()), quiet)
    assert r.status is ToolStatus.SKIPPED
    assert r.reason is not None and "20" in r.reason


def test_backend_exclusion_is_skipped() -> None:
    r = execute_tool(CinSignatureTool(FakeBackend(exclude=True)), busy_profile())
    assert r.status is ToolStatus.SKIPPED


@pytest.mark.r
def test_drews_backend_end_to_end() -> None:
    r = execute_tool(CinSignatureTool(DrewsBackend()), busy_profile())
    assert r.status is ToolStatus.OK, r.reason
    assert set(r.data["activities"]) == {f"CX{i}" for i in range(1, 18)}
    assert all(v >= 0 for v in r.data["activities"].values())
    assert r.provenance.dependencies["CINSignatureQuantification"] == "1.2.0"
    again = execute_tool(CinSignatureTool(DrewsBackend()), busy_profile())
    assert again.data == r.data
```

- [ ] **Step 5: Run to verify failure** — `pixi run pytest tests/test_r_runner.py tests/test_cin_signatures.py -v -m "not r"` → FAIL (modules missing).

- [ ] **Step 6: Implement `src/onca/tools/r_runner.py`**

```python
"""Run bundled R scripts as isolated subprocesses."""

from __future__ import annotations

import shutil
import subprocess
from collections.abc import Sequence
from importlib.resources import files
from pathlib import Path

from onca.errors import ToolError

STDERR_TAIL = 2000


def r_script(name: str) -> Path:
    return Path(str(files("onca.tools").joinpath("r", name)))


def run_rscript(script: Path, args: Sequence[str], timeout_s: int = 1800) -> None:
    rscript = shutil.which("Rscript")
    if rscript is None:
        raise ToolError(
            "R is not available. Run Onca inside its environment (`pixi run onca ...`)."
        )
    try:
        proc = subprocess.run(
            [rscript, "--vanilla", str(script), *args],
            capture_output=True, text=True, timeout=timeout_s, check=False,
        )
    except subprocess.TimeoutExpired as exc:
        raise ToolError(f"R analysis timed out after {timeout_s} seconds.") from exc
    if proc.returncode != 0:
        raise ToolError(f"R analysis failed: {proc.stderr[-STDERR_TAIL:].strip()}")
```

- [ ] **Step 7: Implement `src/onca/tools/cin_signatures.py`**

```python
"""Chromosomal-instability signatures with pluggable back-ends (spec §6.3)."""

from __future__ import annotations

import json
import tempfile
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Protocol

from pydantic import BaseModel

from onca.errors import InsufficientDataError, ToolError
from onca.genome import to_ucsc
from onca.models import InputField, TumourProfile
from onca.tools.base import Param, ToolOutput
from onca.tools.r_runner import r_script, run_rscript

MIN_CN_EVENTS = 20
TOP_N = 3


class BatchResult(BaseModel):
    package_version: str
    activities: dict[str, dict[str, float]]
    excluded: list[str]


class CinBackend(Protocol):
    name: str
    citation: str
    licence_notice: str

    def quantify_many(self, profiles: Sequence[TumourProfile]) -> BatchResult: ...


def count_cn_events(profile: TumourProfile) -> int:
    """Segments whose copy number differs from 2 — the Drews 'quiet sample' criterion."""
    return sum(1 for s in profile.segments if round(s.total_cn) != 2)


class DrewsBackend:
    name = "drews2022"
    citation = "Drews et al., A pan-cancer compendium of chromosomal instability, Nature 2022"
    licence_notice = (
        "CIN signatures computed with CINSignatureQuantification (academic, non-commercial "
        "licence; commercial use requires a licence from the copyright holders)."
    )

    def __init__(self, timeout_s: int = 1800) -> None:
        self.timeout_s = timeout_s

    def quantify_many(self, profiles: Sequence[TumourProfile]) -> BatchResult:
        builds = {p.build for p in profiles}
        if len(builds) != 1:
            raise ToolError("All profiles in one batch must share a genome build.")
        with tempfile.TemporaryDirectory(prefix="onca-cin-") as tmp:
            inp, out = Path(tmp) / "segments.tsv", Path(tmp) / "result.json"
            with inp.open("w") as fh:
                fh.write("chromosome\tstart\tend\tsegVal\tsample\n")
                for p in profiles:
                    for s in p.segments:
                        fh.write(f"{s.chromosome}\t{s.start}\t{s.end}\t{s.total_cn}\t{p.sample_label}\n")
            run_rscript(
                r_script("cin_signatures_drews.R"),
                [str(inp), str(out), to_ucsc(builds.pop())],
                timeout_s=self.timeout_s,
            )
            payload = json.loads(out.read_text())
        if "error" in payload:
            raise ToolError(f"CIN signature quantification failed: {payload['error']}")
        activities = payload.get("activities") or {}
        return BatchResult(
            package_version=payload["package_version"],
            activities={k: {sig: float(v) for sig, v in a.items()} for k, a in activities.items()},
            excluded=list(payload.get("excluded") or []),
        )


class CinSignatureTool:
    name = "cin_signatures"
    title = "Chromosomal instability (CIN) signatures"
    version = "1.0.0"
    requires = frozenset({InputField.ABSOLUTE_CN})

    def __init__(self, backend: CinBackend) -> None:
        self.backend = backend
        self.citation = backend.citation

    def run(self, profile: TumourProfile, params: Mapping[str, Param]) -> ToolOutput:
        events = count_cn_events(profile)
        if events < MIN_CN_EVENTS:
            raise InsufficientDataError(
                f"This tumour has {events} copy-number events; CIN signatures need at least "
                f"{MIN_CN_EVENTS} to be estimated reliably (Drews et al. 2022). A quiet, "
                "near-diploid genome is itself informative and is described in the ploidy results."
            )
        batch = self.backend.quantify_many([profile])
        activities = batch.activities.get(profile.sample_label)
        if activities is None:
            raise InsufficientDataError(
                "The CIN signature method excluded this sample because it has too few "
                "copy-number events after segment smoothing."
            )
        top = sorted(activities.items(), key=lambda kv: (-kv[1], kv[0]))[:TOP_N]
        return ToolOutput(
            data={
                "backend": self.backend.name,
                "activities": activities,
                "licence_notice": self.backend.licence_notice,
            },
            summary="Strongest CIN signatures: "
            + ", ".join(f"{k} ({v:.2f})" for k, v in top) + ".",
            dependencies={"CINSignatureQuantification": batch.package_version},
            backend=self.backend.name,
        )
```

- [ ] **Step 8: Run unit tests, then the R integration test**

Run: `pixi run pytest tests/test_r_runner.py tests/test_cin_signatures.py -v -m "not r"` → PASS.
Run: `pixi run test-r` → PASS (`test_drews_backend_end_to_end`). If activities keys differ from `CX1..CX17`, print `r.data` and correct the test to the package's actual signature names — they are the package's contract, not ours.
Run: `pixi run typecheck && pixi run lint` → PASS.

- [ ] **Step 9: Commit**

```bash
git add scripts/install_drews.R src/onca/tools tests/test_r_runner.py tests/test_cin_signatures.py
git commit -m "feat: CIN signature tool with licence-aware Drews back-end via R subprocess

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>"
```

---

### Task 8: Results model, analysis orchestration, `onca analyse` CLI

**Files:**
- Create: `src/onca/results.py`, `src/onca/analysis.py`, `src/onca/tools/registry.py`, `src/onca/cli.py`
- Test: `tests/test_analysis.py`, `tests/test_cli.py`

**Interfaces:**
- Consumes: everything above.
- Produces:
  - `results.ReferenceComparison(feature: str, value: float, cohort: str, cohort_version: str, cancer_type: str, percentile: float, cohort_size: int, small_cohort: bool)`
  - `results.AnalysisResults(schema_version: Literal["1"], onca_version, created_at: str, sample_label, cancer_type: str | None, build: GenomeBuild, source_format, input_sha256, capability: CapabilityReport, tool_results: dict[str, ToolResult], reference_comparisons: list[ReferenceComparison])`
  - `results.write_results(results: AnalysisResults, path: Path) -> None`, `results.read_results(path: Path) -> AnalysisResults`
  - `analysis.run_analysis(profile: TumourProfile, tools: Sequence[Tool], cancer_type: str | None = None, created_at: str | None = None) -> AnalysisResults`
  - `registry.default_tools(cin_backend: CinBackend | None = None) -> list[Tool]` (defaults to `DrewsBackend()`)
  - CLI: `onca analyse SEGMENTS --build hg38 --cancer-type BRCA --out DIR [--sample S] [--purity P] [--ploidy X]`; exit code 2 on input errors.

- [ ] **Step 1: Write failing tests**

`tests/test_analysis.py`:
```python
from pathlib import Path

from onca.analysis import run_analysis
from onca.results import read_results, write_results
from onca.tools.base import ToolStatus
from onca.tools.cin_signatures import CinSignatureTool
from onca.tools.genome_state import PloidyTool, WgdTool
from tests.helpers import busy_profile
from tests.test_cin_signatures import FakeBackend


def test_runs_all_tools_and_round_trips(tmp_path: Path) -> None:
    tools = [PloidyTool(), WgdTool(), CinSignatureTool(FakeBackend())]
    res = run_analysis(busy_profile(), tools, cancer_type="brca", created_at="2026-01-01T00:00:00Z")
    assert set(res.tool_results) == {"ploidy", "wgd", "cin_signatures"}
    assert all(r.status is ToolStatus.OK for r in res.tool_results.values())
    assert res.cancer_type == "BRCA"
    assert res.capability.available_tool_names() == {"ploidy", "wgd", "cin_signatures"}
    path = tmp_path / "results.json"
    write_results(res, path)
    assert read_results(path) == res
```

`tests/test_cli.py`:
```python
import json
from pathlib import Path

import pytest
from typer.testing import CliRunner

from onca.cli import app

runner = CliRunner()


def test_analyse_writes_results_and_explains_skips(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path / "data"))  # hermetic: no real reference
    seg = tmp_path / "t.tsv"
    seg.write_text("chromosome\tstart\tend\ttotal_cn\n1\t1\t248956422\t2\n2\t1\t242193529\t3\n")
    out = tmp_path / "out"
    result = runner.invoke(
        app, ["analyse", str(seg), "--build", "hg38", "--cancer-type", "BRCA", "--out", str(out)]
    )
    assert result.exit_code == 0, result.output
    data = json.loads((out / "results.json").read_text())
    assert data["tool_results"]["ploidy"]["status"] == "ok"
    assert data["tool_results"]["wgd"]["status"] == "skipped"
    assert data["tool_results"]["cin_signatures"]["status"] == "skipped"  # < 20 events; no R needed
    assert "To unlock Whole-genome doubling" in result.output


def test_analyse_input_error_exit_code(tmp_path: Path) -> None:
    seg = tmp_path / "bad.cns"
    seg.write_text("chromosome\tstart\tend\tlog2\n1\t0\t100\t0.2\n")
    result = runner.invoke(
        app, ["analyse", str(seg), "--build", "hg38", "--cancer-type", "BRCA", "--out", str(tmp_path)]
    )
    assert result.exit_code == 2
    assert "absolute copy number" in result.output
```

- [ ] **Step 2: Run to verify failure** — `pixi run pytest tests/test_analysis.py tests/test_cli.py -v` → FAIL (modules missing).

- [ ] **Step 3: Implement `src/onca/results.py`**

```python
"""The results.json contract consumed by the agent (M1b) and UI (M1c)."""

from __future__ import annotations

from pathlib import Path
from typing import Literal

from pydantic import BaseModel

from onca.capability import CapabilityReport
from onca.genome import GenomeBuild
from onca.tools.base import ToolResult


class ReferenceComparison(BaseModel):
    feature: str
    value: float
    cohort: str
    cohort_version: str
    cancer_type: str
    percentile: float
    cohort_size: int
    small_cohort: bool


class AnalysisResults(BaseModel):
    schema_version: Literal["1"] = "1"
    onca_version: str
    created_at: str
    sample_label: str
    cancer_type: str | None
    build: GenomeBuild
    source_format: str
    input_sha256: str
    capability: CapabilityReport
    tool_results: dict[str, ToolResult]
    reference_comparisons: list[ReferenceComparison] = []


def write_results(results: AnalysisResults, path: Path) -> None:
    path.write_text(results.model_dump_json(indent=2))


def read_results(path: Path) -> AnalysisResults:
    return AnalysisResults.model_validate_json(path.read_text())
```

- [ ] **Step 4: Implement `src/onca/analysis.py`**

```python
"""Run every tool over one tumour and assemble results."""

from __future__ import annotations

from collections.abc import Sequence
from datetime import UTC, datetime

from onca import __version__
from onca.capability import assess_capabilities
from onca.models import TumourProfile
from onca.results import AnalysisResults
from onca.tools.base import Tool, execute_tool


def run_analysis(
    profile: TumourProfile,
    tools: Sequence[Tool],
    cancer_type: str | None = None,
    created_at: str | None = None,
) -> AnalysisResults:
    return AnalysisResults(
        onca_version=__version__,
        created_at=created_at or datetime.now(UTC).isoformat(timespec="seconds"),
        sample_label=profile.sample_label,
        cancer_type=cancer_type.upper() if cancer_type else None,
        build=profile.build,
        source_format=profile.source_format,
        input_sha256=profile.input_sha256,
        capability=assess_capabilities(profile, tools),
        tool_results={t.name: execute_tool(t, profile) for t in tools},
    )
```

- [ ] **Step 5: Implement `src/onca/tools/registry.py`**

```python
"""The default tool set for an analysis."""

from __future__ import annotations

from onca.tools.base import Tool
from onca.tools.cin_signatures import CinBackend, CinSignatureTool, DrewsBackend
from onca.tools.genome_state import PloidyTool, WgdTool


def default_tools(cin_backend: CinBackend | None = None) -> list[Tool]:
    return [PloidyTool(), WgdTool(), CinSignatureTool(cin_backend or DrewsBackend())]
```

- [ ] **Step 6: Implement `src/onca/cli.py`**

```python
"""Command-line interface. Research use only."""

from __future__ import annotations

from pathlib import Path
from typing import Annotated

import typer

from onca.analysis import run_analysis
from onca.errors import InputError
from onca.genome import parse_build
from onca.ingest.formats import load_profile
from onca.results import write_results
from onca.tools.registry import default_tools

app = typer.Typer(help="Onca — genome instability and tumour evolution (research use only).")


@app.callback()
def main() -> None:
    """Onca command-line interface."""


@app.command()
def analyse(
    segments: Annotated[Path, typer.Argument(exists=True, dir_okay=False, readable=True)],
    build: Annotated[str, typer.Option(help="hg19/GRCh37 or hg38/GRCh38")],
    cancer_type: Annotated[str, typer.Option(help="TCGA study code, e.g. BRCA, PRAD")],
    out: Annotated[Path, typer.Option(help="Output directory")],
    sample: Annotated[str | None, typer.Option(help="Sample to analyse in a multi-sample file")] = None,
    purity: Annotated[float | None, typer.Option(help="Tumour purity (0-1]")] = None,
    ploidy: Annotated[float | None, typer.Option(help="Ploidy reported by your caller")] = None,
) -> None:
    """Analyse one tumour's copy-number segments."""
    try:
        profile = load_profile(segments, parse_build(build), sample, purity, ploidy)
    except (InputError, ValueError) as exc:
        typer.echo(f"Input problem: {exc}", err=False)
        for problem in getattr(exc, "problems", []):
            typer.echo(f"  - {problem}")
        raise typer.Exit(code=2) from exc

    tools = default_tools()
    results = run_analysis(profile, tools, cancer_type=cancer_type)
    out.mkdir(parents=True, exist_ok=True)
    write_results(results, out / "results.json")

    for item in results.capability.items:
        typer.echo(("✓ " if item.available else "✗ ") + item.message)
    for r in results.tool_results.values():
        typer.echo(f"[{r.status.value}] {r.title}: {r.summary or r.reason}")
    typer.echo(f"Results written to {out / 'results.json'}")
```

- [ ] **Step 7: Run tests** — `pixi run test && pixi run typecheck && pixi run lint` → PASS. Also try it: `pixi run onca --help`.

- [ ] **Step 8: Commit**

```bash
git add src/onca tests/test_analysis.py tests/test_cli.py
git commit -m "feat: analysis orchestration, results.json contract and onca analyse CLI

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>"
```

---

### Task 9: Data directory and reference data download

**Files:**
- Create: `src/onca/config.py`, `src/onca/reference/__init__.py`, `src/onca/reference/sources.py`, `src/onca/reference/fetch.py`
- Modify: `src/onca/cli.py` (add `reference fetch` sub-command)
- Test: `tests/test_config.py`, `tests/test_fetch.py`

**Interfaces:**
- Produces:
  - `config.data_dir() -> Path` (env `ONCA_DATA_DIR`, default `~/onca-data`), `config.data_dir_warnings(path: Path) -> list[str]`
  - `sources.Source(key: str, url: str, filename: str, sha256: str)`, `sources.ASCAT_TCGA_HG19: tuple[Source, ...]`, `sources.ASCAT_COHORT = "ascat_v3_tcga_snp6"`, `sources.ASCAT_VERSION = "penalty70-hg19"`
  - `fetch.download(source: Source, dest_dir: Path, client: httpx.Client) -> Path` (verifies sha256; raises `ValueError` on mismatch), `fetch.fetch_ascat(dest_dir: Path, client: httpx.Client | None = None) -> Path` (returns directory containing `summary.tsv` and `segments/`)
  - CLI `onca reference fetch`

The hg19 release is used because the hg38 release is a lift-over (per its README).

- [ ] **Step 1: Write failing tests**

`tests/test_config.py`:
```python
from pathlib import Path

import pytest

from onca.config import data_dir, data_dir_warnings


def test_env_override(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path))
    assert data_dir() == tmp_path


def test_default_is_home(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.delenv("ONCA_DATA_DIR", raising=False)
    assert data_dir() == Path.home() / "onca-data"


def test_warns_about_cloud_synced_locations() -> None:
    assert data_dir_warnings(Path("/mnt/c/Users/Harry/OneDrive/data"))
    assert data_dir_warnings(Path("/home/harry/onca-data")) == []
```

`tests/test_fetch.py`:
```python
import hashlib
from pathlib import Path

import httpx
import pytest

from onca.reference.fetch import download
from onca.reference.sources import Source

BODY = b"hello"


def client() -> httpx.Client:
    return httpx.Client(transport=httpx.MockTransport(lambda req: httpx.Response(200, content=BODY)))


def test_download_verifies_checksum(tmp_path: Path) -> None:
    src = Source("k", "https://example.org/f", "f.txt", hashlib.sha256(BODY).hexdigest())
    path = download(src, tmp_path, client())
    assert path.read_bytes() == BODY


def test_download_rejects_tampered_file(tmp_path: Path) -> None:
    src = Source("k", "https://example.org/f", "f.txt", "0" * 64)
    with pytest.raises(ValueError, match="checksum"):
        download(src, tmp_path, client())
    assert not (tmp_path / "f.txt").exists()


def test_download_skips_when_already_verified(tmp_path: Path) -> None:
    src = Source("k", "https://example.org/f", "f.txt", hashlib.sha256(BODY).hexdigest())
    (tmp_path / "f.txt").write_bytes(BODY)
    failing = httpx.Client(transport=httpx.MockTransport(lambda req: httpx.Response(500)))
    assert download(src, tmp_path, failing).read_bytes() == BODY
```

- [ ] **Step 2: Run to verify failure** — `pixi run pytest tests/test_config.py tests/test_fetch.py -v` → FAIL (modules missing).

- [ ] **Step 3: Implement `src/onca/config.py`**

```python
"""Where Onca keeps data. Always outside the repository and cloud-synced folders."""

from __future__ import annotations

import os
from pathlib import Path

_SYNCED_MARKERS = ("onedrive", "dropbox", "google drive", "icloud")


def data_dir() -> Path:
    return Path(os.environ.get("ONCA_DATA_DIR", str(Path.home() / "onca-data"))).expanduser()


def data_dir_warnings(path: Path) -> list[str]:
    lowered = str(path).lower()
    return [
        f"The data directory {path} appears to be inside a cloud-synced folder ({m}); genomic "
        "data there would be uploaded to that cloud service. Set ONCA_DATA_DIR to a local path."
        for m in _SYNCED_MARKERS
        if m in lowered
    ]
```

- [ ] **Step 4: Implement `src/onca/reference/__init__.py` and `sources.py`**

```python
"""Reference cohorts (spec §6.4)."""
```

```python
"""Pinned reference data sources. Checksums verified 2026-09-24."""

from __future__ import annotations

from dataclasses import dataclass

ASCAT_COHORT = "ascat_v3_tcga_snp6"
ASCAT_VERSION = "penalty70-hg19"
_BASE = "https://raw.githubusercontent.com/VanLoo-lab/ascat/master/ReleasedData/TCGA_SNP6_hg19"


@dataclass(frozen=True)
class Source:
    key: str
    url: str
    filename: str
    sha256: str


ASCAT_TCGA_HG19: tuple[Source, ...] = (
    Source(
        "summary",
        f"{_BASE}/summary.ascatv3TCGA.penalty70.hg19.tsv",
        "summary.tsv",
        "4e0cc0c8948dc70b41c6301badc581d1829fa23aa11e7c3803295c862a126d4b",
    ),
    Source(
        "segments",
        f"{_BASE}/segments.tar.gz",
        "segments.tar.gz",
        "49ac0584423a16d246a597fab6db7e62e0a424a399ab0b555d8274df4d500c47",
    ),
)
```

- [ ] **Step 5: Implement `src/onca/reference/fetch.py`**

```python
"""Download reference data with checksum verification."""

from __future__ import annotations

import hashlib
import tarfile
from pathlib import Path

import httpx

from onca.reference.sources import ASCAT_TCGA_HG19, Source

CHUNK = 1 << 20


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(CHUNK), b""):
            h.update(block)
    return h.hexdigest()


def download(source: Source, dest_dir: Path, client: httpx.Client) -> Path:
    dest_dir.mkdir(parents=True, exist_ok=True)
    target = dest_dir / source.filename
    if target.exists() and _sha256(target) == source.sha256:
        return target
    partial = target.with_suffix(target.suffix + ".part")
    with client.stream("GET", source.url, follow_redirects=True, timeout=120) as resp:
        resp.raise_for_status()
        with partial.open("wb") as fh:
            for chunk in resp.iter_bytes(CHUNK):
                fh.write(chunk)
    actual = _sha256(partial)
    if actual != source.sha256:
        partial.unlink()
        raise ValueError(
            f"{source.filename}: checksum mismatch (expected {source.sha256}, got {actual}). "
            "The upstream file changed; review it before updating the pinned checksum."
        )
    partial.replace(target)
    return target


def fetch_ascat(dest_dir: Path, client: httpx.Client | None = None) -> Path:
    own = client is None
    http = client or httpx.Client()
    try:
        paths = {s.key: download(s, dest_dir, http) for s in ASCAT_TCGA_HG19}
    finally:
        if own:
            http.close()
    if not (dest_dir / "segments").is_dir():
        with tarfile.open(paths["segments"]) as tar:
            tar.extractall(dest_dir, filter="data")
    return dest_dir
```

- [ ] **Step 6: Add the CLI sub-command** — append to `src/onca/cli.py`:

```python
from onca.config import data_dir, data_dir_warnings  # noqa: E402  (group with imports at top)
from onca.reference.fetch import fetch_ascat  # noqa: E402

reference_app = typer.Typer(help="Reference cohort data.")
app.add_typer(reference_app, name="reference")


@reference_app.command("fetch")
def reference_fetch() -> None:
    """Download and verify the ASCAT TCGA reference release."""
    root = data_dir()
    for warning in data_dir_warnings(root):
        typer.echo(f"WARNING: {warning}")
    dest = fetch_ascat(root / "reference" / "raw" / "ascat_tcga_hg19")
    typer.echo(f"Reference data ready in {dest}")
```
(Move the two imports into the top import block and drop the `noqa` comments; they are shown here only to make the addition obvious.)

- [ ] **Step 7: Run tests** — `pixi run test && pixi run typecheck && pixi run lint` → PASS. Then for real: `pixi run onca reference fetch` → prints the directory; `ls ~/onca-data/reference/raw/ascat_tcga_hg19/segments | wc -l` ≈ 10,677.

- [ ] **Step 8: Commit**

```bash
git add src/onca tests/test_config.py tests/test_fetch.py
git commit -m "feat: data directory safety and checksum-verified ASCAT TCGA reference download

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>"
```

---

### Task 10: Reference build, reference store, percentile comparisons

**Files:**
- Create: `src/onca/reference/build.py`, `src/onca/reference/store.py`
- Modify: `src/onca/analysis.py` (optional `reference` argument), `src/onca/cli.py` (add `reference build`; `analyse` uses the store when present)
- Test: `tests/test_reference_store.py`, `tests/test_reference_build.py`

**Interfaces:**
- Consumes: `load_profile`, `SegmentFormat`, tools, `CinBackend.quantify_many`, `ReferenceComparison`, `AnalysisResults`.
- Produces:
  - `store.ReferenceManifest(cohort: str, version: str, onca_version: str, built_at: str, sources: dict[str, str], n_cases: int)`
  - `store.ReferenceStore(values: pd.DataFrame, manifest: ReferenceManifest)`; columns of `values`: `case, cancer_type, feature, value`
  - `store.ReferenceStore.load(directory: Path) -> ReferenceStore`, `.percentile(feature: str, value: float, cancer_type: str) -> ReferenceComparison | None` (`cancer_type="PANCAN"` = all cases)
  - `store.comparable_features(results: AnalysisResults) -> dict[str, float]` — maps `ploidy.ploidy`, `ploidy.fraction_genome_altered`, `wgd.fraction_major_cn_ge_2`, and each `cin_signatures.<CXn>` to its value (only for tools with status ok)
  - `store.compare_results(results: AnalysisResults, store: ReferenceStore) -> list[ReferenceComparison]` (cancer type first, then PANCAN)
  - `build.build_reference(raw_dir: Path, out_dir: Path, cin_backend: CinBackend | None, limit: int | None = None) -> ReferenceManifest` — writes `values.parquet` + `manifest.json`
  - `analysis.run_analysis(..., reference: ReferenceStore | None = None)`
  - Constants: `SMALL_COHORT = 30`, `CIN_BATCH = 200`

Percentile uses the mid-rank definition: `100 * (n_below + 0.5 * n_equal) / n`.

- [ ] **Step 1: Write failing tests**

`tests/test_reference_store.py`:
```python
import pandas as pd
import pytest

from onca.analysis import run_analysis
from onca.reference.store import ReferenceManifest, ReferenceStore, compare_results
from onca.tools.genome_state import PloidyTool, WgdTool
from tests.helpers import uniform_profile


def make_store() -> ReferenceStore:
    rows = [
        {"case": f"B{i}", "cancer_type": "BRCA", "feature": "ploidy.ploidy", "value": float(v)}
        for i, v in enumerate([2, 2, 3, 4])
    ] + [
        {"case": f"O{i}", "cancer_type": "OV", "feature": "ploidy.ploidy", "value": 3.0}
        for i in range(40)
    ]
    manifest = ReferenceManifest(
        cohort="test", version="1", onca_version="0.1.0", built_at="2026-01-01",
        sources={}, n_cases=44,
    )
    return ReferenceStore(pd.DataFrame(rows), manifest)


def test_mid_rank_percentile() -> None:
    c = make_store().percentile("ploidy.ploidy", 2.0, "BRCA")
    assert c is not None
    assert c.percentile == pytest.approx(25.0)  # (0 below + 0.5*2 equal)/4
    assert c.cohort_size == 4
    assert c.small_cohort is True


def test_pancancer_and_unknown() -> None:
    s = make_store()
    pan = s.percentile("ploidy.ploidy", 3.0, "PANCAN")
    assert pan is not None and pan.cohort_size == 44 and pan.small_cohort is False
    assert s.percentile("ploidy.ploidy", 3.0, "LUAD") is None
    assert s.percentile("no.such", 1.0, "BRCA") is None


def test_compare_results_orders_cancer_type_then_pancan() -> None:
    res = run_analysis(uniform_profile(1, 1), [PloidyTool(), WgdTool()], cancer_type="BRCA")
    comps = compare_results(res, make_store())
    assert [(c.feature, c.cancer_type) for c in comps] == [
        ("ploidy.ploidy", "BRCA"), ("ploidy.ploidy", "PANCAN"),
    ]
```

`tests/test_reference_build.py`:
```python
from collections.abc import Sequence
from pathlib import Path

import pandas as pd

from onca.models import TumourProfile
from onca.reference.build import build_reference
from onca.reference.store import ReferenceStore
from onca.tools.cin_signatures import BatchResult


class FakeBackend:
    name = "fake"
    citation = "-"
    licence_notice = "-"

    def quantify_many(self, profiles: Sequence[TumourProfile]) -> BatchResult:
        return BatchResult(
            package_version="0",
            activities={p.sample_label: {"CX1": 0.7, "CX2": 0.3} for p in profiles},
            excluded=[],
        )


def write_raw(root: Path) -> None:
    (root / "segments").mkdir(parents=True)
    pd.DataFrame(
        {"name": ["TCGA-A", "TCGA-B"], "cancer_type": ["BRCA", "OV"],
         "purity": [0.5, 0.7], "ploidy": [2.0, 4.0], "WGD": [0, 1]}
    ).to_csv(root / "summary.tsv", sep="\t", index=False)
    for name, (ma, mi) in {"TCGA-A": (1, 1), "TCGA-B": (2, 2)}.items():
        lines = ["sample\tchr\tstartpos\tendpos\tnMajor\tnMinor"]
        lines += [f"{name}\t{c}\t1\t40000000\t{ma}\t{mi}" for c in range(1, 23)]
        (root / "segments" / f"{name}.segments.txt").write_text("\n".join(lines) + "\n")


def test_build_writes_values_and_manifest(tmp_path: Path) -> None:
    raw, out = tmp_path / "raw", tmp_path / "ref"
    write_raw(raw)
    manifest = build_reference(raw, out, FakeBackend())
    assert manifest.n_cases == 2
    store = ReferenceStore.load(out)
    features = set(store.values["feature"])
    assert {"ploidy.ploidy", "wgd.fraction_major_cn_ge_2", "ascat.wgd", "cin_signatures.CX1"} <= features
    b = store.values[(store.values.case == "TCGA-B") & (store.values.feature == "wgd.fraction_major_cn_ge_2")]
    assert float(b.value.iloc[0]) == 1.0
```

- [ ] **Step 2: Run to verify failure** — `pixi run pytest tests/test_reference_store.py tests/test_reference_build.py -v` → FAIL.

- [ ] **Step 3: Implement `src/onca/reference/store.py`**

```python
"""Reference distributions and percentile comparison (spec §6.4)."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
from pydantic import BaseModel

from onca.results import AnalysisResults, ReferenceComparison
from onca.tools.base import ToolStatus

SMALL_COHORT = 30
PANCAN = "PANCAN"


class ReferenceManifest(BaseModel):
    cohort: str
    version: str
    onca_version: str
    built_at: str
    sources: dict[str, str]
    n_cases: int


class ReferenceStore:
    def __init__(self, values: pd.DataFrame, manifest: ReferenceManifest) -> None:
        self.values = values
        self.manifest = manifest

    @classmethod
    def load(cls, directory: Path) -> ReferenceStore:
        manifest = ReferenceManifest.model_validate_json((directory / "manifest.json").read_text())
        return cls(pd.read_parquet(directory / "values.parquet"), manifest)

    def percentile(self, feature: str, value: float, cancer_type: str) -> ReferenceComparison | None:
        rows = self.values[self.values["feature"] == feature]
        if cancer_type != PANCAN:
            rows = rows[rows["cancer_type"] == cancer_type]
        if rows.empty:
            return None
        v = rows["value"].to_numpy(dtype=float)
        n = len(v)
        pct = 100.0 * (float((v < value).sum()) + 0.5 * float((v == value).sum())) / n
        return ReferenceComparison(
            feature=feature, value=value, cohort=self.manifest.cohort,
            cohort_version=self.manifest.version, cancer_type=cancer_type,
            percentile=round(pct, 1), cohort_size=n, small_cohort=n < SMALL_COHORT,
        )


def comparable_features(results: AnalysisResults) -> dict[str, float]:
    out: dict[str, float] = {}
    tr = results.tool_results
    if (p := tr.get("ploidy")) and p.status is ToolStatus.OK:
        out["ploidy.ploidy"] = float(p.data["ploidy"])
        out["ploidy.fraction_genome_altered"] = float(p.data["fraction_genome_altered"])
    if (w := tr.get("wgd")) and w.status is ToolStatus.OK:
        out["wgd.fraction_major_cn_ge_2"] = float(w.data["fraction_major_cn_ge_2"])
    if (c := tr.get("cin_signatures")) and c.status is ToolStatus.OK:
        for sig, val in sorted(c.data["activities"].items()):
            out[f"cin_signatures.{sig}"] = float(val)
    return out


def compare_results(results: AnalysisResults, store: ReferenceStore) -> list[ReferenceComparison]:
    cohorts = [results.cancer_type, PANCAN] if results.cancer_type else [PANCAN]
    comps: list[ReferenceComparison] = []
    for feature, value in comparable_features(results).items():
        for cohort in cohorts:
            if cohort and (c := store.percentile(feature, value, cohort)):
                comps.append(c)
    return comps
```

- [ ] **Step 4: Implement `src/onca/reference/build.py`**

```python
"""Compute reference values for every case in a raw ASCAT release."""

from __future__ import annotations

import json
import logging
from datetime import UTC, datetime
from pathlib import Path

import pandas as pd

from onca import __version__
from onca.errors import InputError
from onca.genome import GenomeBuild
from onca.ingest.formats import load_profile
from onca.models import TumourProfile
from onca.reference.sources import ASCAT_COHORT, ASCAT_TCGA_HG19, ASCAT_VERSION
from onca.reference.store import ReferenceManifest
from onca.tools.base import ToolStatus, execute_tool
from onca.tools.cin_signatures import MIN_CN_EVENTS, CinBackend, count_cn_events
from onca.tools.genome_state import PloidyTool, WgdTool

CIN_BATCH = 200

log = logging.getLogger(__name__)


def build_reference(
    raw_dir: Path, out_dir: Path, cin_backend: CinBackend | None, limit: int | None = None
) -> ReferenceManifest:
    summary = pd.read_csv(raw_dir / "summary.tsv", sep="\t")
    if limit is not None:
        summary = summary.head(limit)
    rows: list[dict[str, object]] = []
    profiles: list[tuple[TumourProfile, str]] = []

    for rec in summary.itertuples(index=False):
        name, cancer = str(rec.name), str(rec.cancer_type)
        seg_file = raw_dir / "segments" / f"{name}.segments.txt"
        if not seg_file.exists():
            continue
        try:
            profile = load_profile(
                seg_file, GenomeBuild.GRCH37, purity=float(rec.purity), ploidy=float(rec.ploidy)
            )
        except InputError as exc:
            log.warning("Skipping reference case %s: %s %s", name, exc, exc.problems)
            continue
        rows.append({"case": name, "cancer_type": cancer, "feature": "ascat.wgd", "value": float(rec.WGD)})
        rows.append({"case": name, "cancer_type": cancer, "feature": "ascat.ploidy", "value": float(rec.ploidy)})
        for tool, keys in ((PloidyTool(), ("ploidy", "segment_weighted_ploidy", "fraction_genome_altered")),
                           (WgdTool(), ("fraction_major_cn_ge_2", "wgd"))):
            r = execute_tool(tool, profile)
            if r.status is ToolStatus.OK:
                for k in keys:
                    rows.append({"case": name, "cancer_type": cancer,
                                 "feature": f"{tool.name}.{k}", "value": float(r.data[k])})
        if count_cn_events(profile) >= MIN_CN_EVENTS:
            profiles.append((profile, cancer))

    if cin_backend is not None:
        for i in range(0, len(profiles), CIN_BATCH):
            batch = profiles[i : i + CIN_BATCH]
            result = cin_backend.quantify_many([p for p, _ in batch])
            for p, cancer in batch:
                for sig, val in (result.activities.get(p.sample_label) or {}).items():
                    rows.append({"case": p.sample_label, "cancer_type": cancer,
                                 "feature": f"cin_signatures.{sig}", "value": float(val)})

    out_dir.mkdir(parents=True, exist_ok=True)
    values = pd.DataFrame(rows, columns=["case", "cancer_type", "feature", "value"])
    values.to_parquet(out_dir / "values.parquet", index=False)
    manifest = ReferenceManifest(
        cohort=ASCAT_COHORT, version=ASCAT_VERSION, onca_version=__version__,
        built_at=datetime.now(UTC).isoformat(timespec="seconds"),
        sources={s.filename: s.sha256 for s in ASCAT_TCGA_HG19},
        n_cases=int(values["case"].nunique()),
    )
    (out_dir / "manifest.json").write_text(json.dumps(manifest.model_dump(), indent=2))
    return manifest
```

- [ ] **Step 5: Wire the store into analysis** — in `src/onca/analysis.py`, add the parameter and the comparison step:

```python
from onca.reference.store import ReferenceStore, compare_results
```
Change the signature to add `reference: ReferenceStore | None = None`, build the `AnalysisResults` into a local `results`, then:
```python
    if reference is not None:
        results = results.model_copy(
            update={"reference_comparisons": compare_results(results, reference)}
        )
    return results
```

- [ ] **Step 6: Add CLI commands** — in `src/onca/cli.py`:

```python
from onca.reference.build import build_reference
from onca.reference.store import ReferenceStore
from onca.tools.cin_signatures import DrewsBackend


def reference_dir() -> Path:
    return data_dir() / "reference" / "ascat_tcga_hg19"


@reference_app.command("build")
def reference_build(
    limit: Annotated[int | None, typer.Option(help="Only the first N cases (for testing)")] = None,
    skip_cin: Annotated[bool, typer.Option(help="Skip CIN signatures (no R needed)")] = False,
) -> None:
    """Compute reference distributions from the downloaded release."""
    raw = data_dir() / "reference" / "raw" / "ascat_tcga_hg19"
    manifest = build_reference(raw, reference_dir(), None if skip_cin else DrewsBackend(), limit)
    typer.echo(f"Built reference for {manifest.n_cases} cases in {reference_dir()}")
```
and in `analyse`, before `run_analysis`:
```python
    store = ReferenceStore.load(reference_dir()) if (reference_dir() / "manifest.json").exists() else None
    if store is None:
        typer.echo("Note: no reference cohort built; run `onca reference build` for comparisons.")
    results = run_analysis(profile, tools, cancer_type=cancer_type, reference=store)
```
and after the tool summaries:
```python
    for c in results.reference_comparisons:
        typer.echo(f"  {c.feature} = {c.value:g}: {c.percentile:.0f}th percentile of {c.cancer_type} (n={c.cohort_size})")
```

- [ ] **Step 7: Run tests** — `pixi run test && pixi run typecheck && pixi run lint` → PASS.

- [ ] **Step 8: Build the real reference** (slow: CIN on ~10k cases in batches of 200)

Run: `pixi run onca reference build --limit 50` → completes; then `pixi run onca reference build` (expect roughly an hour or more; run in a separate terminal).
Expected: `Built reference for ~10,6xx cases`.

- [ ] **Step 9: Commit**

```bash
git add src/onca tests/test_reference_store.py tests/test_reference_build.py
git commit -m "feat: TCGA reference distributions and percentile comparisons

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>"
```

---

### Task 11: Pre-registered concordance validation

**Files:**
- Create: `docs/validation/concordance-thresholds.md`, `tests/concordance/__init__.py`, `tests/concordance/test_ascat_concordance.py`

**Interfaces:**
- Consumes: `ReferenceStore.load`, `cli.reference_dir()` layout (`values.parquet` features `ascat.wgd`, `ascat.ploidy`, `wgd.wgd`, `ploidy.segment_weighted_ploidy`, `cin_signatures.CX*`).

Thresholds are written and committed **before** the tests are run (spec §8). If a test fails, investigate and document the cause; never loosen a threshold to pass.

- [ ] **Step 1: Write and commit `docs/validation/concordance-thresholds.md` first**

```markdown
# Pre-registered concordance thresholds (M1a)

Registered: 2026-09-24, before any concordance test was run.
Cohort: ASCAT v3 TCGA SNP6 release (penalty 70, hg19), all released cases.

| Check | Onca output | Ground truth | Metric | Pass threshold |
|---|---|---|---|---|
| WGD | `wgd.wgd` (Bielski 2018) | ASCAT summary `WGD` | Agreement (accuracy) | ≥ 0.90 |
| Ploidy | `ploidy.segment_weighted_ploidy` | ASCAT summary `ploidy` | Pearson r | ≥ 0.95 |
| Ploidy | same | same | Median absolute difference | ≤ 0.10 |
| CIN signatures | `cin_signatures.CX*` | Drews et al. 2022 published TCGA activities (Supplementary data) | Median per-signature Spearman ρ over shared cases | ≥ 0.80 |

Rules: thresholds are not changed after results are seen. Failures are investigated and
documented below with cause and action.

## Results log
(Append dated results here.)
```

```bash
git add docs/validation/concordance-thresholds.md
git commit -m "docs: pre-register M1a concordance thresholds

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>"
```

- [ ] **Step 2: Obtain the Drews published activities**

From the Drews et al. 2022 Nature article page (doi:10.1038/s41586-022-04789-9), download the supplementary table containing TCGA CX signature activities. Convert it to a TSV at `~/onca-data/validation/drews2022_tcga_activities.tsv` with columns `case` (12-character TCGA patient barcode, e.g. `TCGA-02-0001`) and `CX1`…`CX17`. Record the source file name and its sha256 in the results log of `concordance-thresholds.md`.

- [ ] **Step 3: Write the concordance tests** — `tests/concordance/test_ascat_concordance.py`:

```python
"""Published-concordance tests (spec §8). Require `onca reference build` to have run."""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy.stats import pearsonr, spearmanr

from onca.config import data_dir
from onca.reference.store import ReferenceStore

pytestmark = pytest.mark.reference

REF_DIR = data_dir() / "reference" / "ascat_tcga_hg19"
DREWS = data_dir() / "validation" / "drews2022_tcga_activities.tsv"


@pytest.fixture(scope="module")
def wide() -> pd.DataFrame:
    if not (REF_DIR / "manifest.json").exists():
        pytest.skip("Reference not built; run `pixi run onca reference build`.")
    values = ReferenceStore.load(REF_DIR).values
    return values.pivot_table(index="case", columns="feature", values="value")


def test_wgd_agreement(wide: pd.DataFrame) -> None:
    both = wide[["wgd.wgd", "ascat.wgd"]].dropna()
    agreement = float((both["wgd.wgd"] == both["ascat.wgd"]).mean())
    print(f"WGD agreement: {agreement:.3f} over {len(both)} cases")
    assert agreement >= 0.90


def test_ploidy_concordance(wide: pd.DataFrame) -> None:
    both = wide[["ploidy.segment_weighted_ploidy", "ascat.ploidy"]].dropna()
    r = float(pearsonr(both.iloc[:, 0], both.iloc[:, 1]).statistic)
    mad = float(np.median(np.abs(both.iloc[:, 0] - both.iloc[:, 1])))
    print(f"Ploidy Pearson r={r:.3f}, median |diff|={mad:.3f} over {len(both)} cases")
    assert r >= 0.95
    assert mad <= 0.10


def test_cin_signatures_match_published(wide: pd.DataFrame) -> None:
    if not DREWS.exists():
        pytest.skip(f"Published activities not found at {DREWS}.")
    published = pd.read_csv(DREWS, sep="\t").set_index("case")
    ours = wide[[c for c in wide.columns if c.startswith("cin_signatures.")]]
    ours.columns = [c.removeprefix("cin_signatures.") for c in ours.columns]
    shared = ours.index.intersection(published.index)
    rhos = []
    for sig in sorted(set(ours.columns) & set(published.columns)):
        pair = pd.concat([ours.loc[shared, sig], published.loc[shared, sig]], axis=1).dropna()
        rhos.append(float(spearmanr(pair.iloc[:, 0], pair.iloc[:, 1]).statistic))
    median_rho = float(np.median(rhos))
    print(f"CX median Spearman rho={median_rho:.3f} over {len(shared)} cases, {len(rhos)} signatures")
    assert len(shared) >= 1000
    assert median_rho >= 0.80
```

- [ ] **Step 4: Run** — `pixi run pytest -m reference -v -s`
Expected: all three PASS, with printed metrics. Append the printed metrics, date, and Onca version to the results log in `concordance-thresholds.md`. If any check fails, do not change thresholds: investigate (e.g. WGD criterion differences vs ASCAT's own definition, ASCAT version differences vs Drews's inputs), document cause and next action in the log, and raise it for review.

- [ ] **Step 5: Commit**

```bash
git add tests/concordance docs/validation/concordance-thresholds.md
git commit -m "test: published-concordance validation for ploidy, WGD and CIN signatures

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>"
```

---

### Task 12: Demo tumour command

**Files:**
- Create: `src/onca/demo.py`
- Modify: `src/onca/cli.py` (add `demo` command), `README.md` (usage)
- Test: `tests/test_demo.py`

**Interfaces:**
- Consumes: raw reference layout (`summary.tsv`, `segments/`), `load_profile`, `run_analysis`, `default_tools`, `ReferenceStore`.
- Produces: `demo.pick_demo_case(summary: pd.DataFrame) -> str` (deterministic: the alphabetically first `BRCA` case with `QC == "Pass"` and `WGD == 1`), `demo.demo_profile(raw_dir: Path) -> tuple[TumourProfile, str]` (profile + cancer type); CLI `onca demo --out DIR`.

- [ ] **Step 1: Write failing test** — `tests/test_demo.py`:

```python
import pandas as pd

from onca.demo import pick_demo_case


def test_pick_is_deterministic_and_prefers_wgd_brca() -> None:
    summary = pd.DataFrame({
        "name": ["TCGA-Z", "TCGA-B", "TCGA-A", "TCGA-C"],
        "cancer_type": ["BRCA", "BRCA", "OV", "BRCA"],
        "QC": ["Pass", "Pass", "Pass", "Likely normal"],
        "WGD": [1, 1, 1, 1],
    })
    assert pick_demo_case(summary) == "TCGA-B"
```

- [ ] **Step 2: Run to verify failure** — FAIL (module missing).

- [ ] **Step 3: Implement `src/onca/demo.py`**

```python
"""A public TCGA tumour so new users see a full analysis immediately (spec §6.11)."""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from onca.genome import GenomeBuild
from onca.ingest.formats import load_profile
from onca.models import TumourProfile

DEMO_CANCER_TYPE = "BRCA"


def pick_demo_case(summary: pd.DataFrame) -> str:
    pool = summary[
        (summary["cancer_type"] == DEMO_CANCER_TYPE) & (summary["QC"] == "Pass") & (summary["WGD"] == 1)
    ]
    return str(sorted(pool["name"])[0])


def demo_profile(raw_dir: Path) -> tuple[TumourProfile, str]:
    summary = pd.read_csv(raw_dir / "summary.tsv", sep="\t")
    name = pick_demo_case(summary)
    rec = summary.set_index("name").loc[name]
    profile = load_profile(
        raw_dir / "segments" / f"{name}.segments.txt", GenomeBuild.GRCH37,
        purity=float(rec["purity"]), ploidy=float(rec["ploidy"]),
    )
    return profile, DEMO_CANCER_TYPE
```

- [ ] **Step 4: Add the CLI command** — in `src/onca/cli.py` (import `demo_profile` at top):

```python
@app.command()
def demo(out: Annotated[Path, typer.Option(help="Output directory")]) -> None:
    """Analyse a public TCGA breast tumour to see what Onca produces."""
    raw = data_dir() / "reference" / "raw" / "ascat_tcga_hg19"
    if not (raw / "summary.tsv").exists():
        typer.echo("Run `onca reference fetch` first.")
        raise typer.Exit(code=1)
    profile, cancer = demo_profile(raw)
    store = ReferenceStore.load(reference_dir()) if (reference_dir() / "manifest.json").exists() else None
    results = run_analysis(profile, default_tools(), cancer_type=cancer, reference=store)
    out.mkdir(parents=True, exist_ok=True)
    write_results(results, out / "results.json")
    typer.echo(f"Demo tumour {profile.sample_label} ({cancer})")
    for r in results.tool_results.values():
        typer.echo(f"[{r.status.value}] {r.title}: {r.summary or r.reason}")
    typer.echo(f"Results written to {out / 'results.json'}")
```

- [ ] **Step 5: Run tests and the demo**

Run: `pixi run test && pixi run typecheck && pixi run lint` → PASS.
Run: `pixi run onca demo --out ~/onca-data/runs/demo` → prints ok results for ploidy, WGD (true) and CIN signatures, plus percentiles.

- [ ] **Step 6: Update `README.md`** — append:

```markdown
## Quick start (M1a CLI)

    pixi run onca reference fetch        # download + verify the TCGA reference release
    pixi run onca reference build        # compute reference distributions (slow, once)
    pixi run onca demo --out ~/onca-data/runs/demo
    pixi run onca analyse my_segments.tsv --build hg38 --cancer-type PRAD --out ~/onca-data/runs/mine

Outputs are written to `results.json`, the contract used by the Onca agent and UI.
```

- [ ] **Step 7: Commit**

```bash
git add src/onca/demo.py src/onca/cli.py tests/test_demo.py README.md
git commit -m "feat: onca demo on a public TCGA tumour

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>"
```

---

## M1a exit criteria

- `pixi run lint`, `typecheck`, `test`, `test-r`, `check-files` all pass locally and in CI.
- `pixi run pytest -m reference` passes all pre-registered thresholds (or failures are documented and escalated).
- `onca demo` and `onca analyse` produce a valid `results.json` with capability report, three tool results with provenance, and reference percentiles.

Next plans: **M1b** (egress gate, model adapter, grounded report + verification, chat over `results.json`) and **M1c** (local web UI with privacy badge and first-run confidentiality screen).
