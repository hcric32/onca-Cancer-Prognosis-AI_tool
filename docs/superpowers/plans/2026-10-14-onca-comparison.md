# Onca Multi-Tumour Comparison Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Compare two or more already-analysed tumours call by call (`onca compare`), with clear/borderline verdicts, tables and four stacked figures.

**Architecture:** A new package `onca.compare` reads each tumour's `results.json` and evidence bundle, matches findings by id (regions by reciprocal overlap), and writes `comparison.json` plus tables. `onca.figures` gains a comparison data step and four charts, reached through the existing `onca plot`. Nothing is re-analysed and no single-tumour output changes.

**Tech Stack:** Python 3.12, pydantic v2, typer, Altair/Vega-Lite with vl-convert, httpx, pytest, ruff, mypy strict. Environment and commands run through pixi **inside WSL** (`~/.pixi/bin/pixi run test`); pixi is not installed on Windows.

**Spec:** `docs/superpowers/specs/2026-10-14-onca-comparison-design.md` (read §4 and §12 before any task).

## Global Constraints

- Branch: `m1c-comparison`. Do not merge; the owner decides.
- `onca compare` never re-analyses a tumour and never writes to a tumour's own folder.
- Single-tumour `results.json` must stay byte-identical on the 12 evaluation tumours.
- Wording: use "only in <label>", "in both"; never "acquired", "gained later" or "lost in". Relatedness is "declared related by the user".
- Ploidy, wGII, LOH fraction, FGA, aneuploidy score and CIN activities get both values and a difference, never a "same"/"different" label.
- Verdicts are exactly: `shared`, `only_in`, `different`, `partly_overlapping`, `shared_split`, `not_comparable`, `not_assessed`.
- A verdict is `clear` only when neither side is borderline and both sides' sensitivity status is `holds`.
- `compare.region_overlap` default 0.5, range 0.1 to 1.0. `fig.max_tumours` default 6, range 2 to 12.
- Import walls: `onca.compare` must not import `onca.agent` or `onca.figures`; `onca.agent` must not import `onca.compare`; `onca.figures` must not import `onca.agent`.
- Comparison output is local data: `comparison.json` and its tables must be refused by `scripts/check_forbidden_files.py` and ignored by git.
- The difference track's title must contain: `visual aid, not a finding, not validated`.
- Errors are plain sentences without a traceback and name the tumour label concerned.
- Commit messages end with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.
- Before each commit: `pixi run lint`, `pixi run typecheck`, `pixi run check-files`.
- If a planted-change test (Task 7) fails, find the cause. Do not loosen the assertion.

## Review Focus

1. **A label typed with odd characters** (spaces at the ends, `=`, a slash, 200 characters, or empty because `results.json` sits at a drive root): expect a plain refusal naming the label rule. Test in Task 3.
2. **The same `results.json` given twice under two labels:** expect it to compare (everything shared), not crash on duplicate paths. Test in Task 7.
3. **A tumour with no regions, or two tumours with none:** expect an empty regions table and a regions figure that says so, not an error. Tests in Tasks 5 and 10.
4. **A tumour without allele data or with a failed tool** (WGD skipped, gene tool failed): expect `not_assessed` with the tool's reason, and the other findings still compared. Test in Task 5.
5. **`onca plot` on a comparison whose tumour folder was moved or deleted:** expect a plain message naming the tumour and saying to re-run `onca compare`. Test in Task 9.

## File Structure

| File | Responsibility |
|---|---|
| `src/onca/ingest/formats.py` (modify) | add the `gdc_ascat` segment format |
| `src/onca/params.py` (modify) | `COMPARE_PARAMS` registry and `resolve_compare_params` |
| `src/onca/compare/__init__.py` | empty |
| `src/onca/compare/model.py` | pydantic models of `comparison.json` |
| `src/onca/compare/tumourset.py` | parse labels, read tumours, door checks |
| `src/onca/compare/regions.py` | reciprocal-overlap region matching |
| `src/onca/compare/match.py` | verdicts, confidence, value pairs, caveats |
| `src/onca/compare/difference.py` | common intervals and baseline-relative difference |
| `src/onca/compare/output.py` | build the file, tables, summary text, write the folder |
| `src/onca/compare/cli.py` | `onca compare` |
| `src/onca/figures/compare_data.py` | load a comparison for plotting; stacked tables |
| `src/onca/figures/compare_charts.py` | the four comparison charts |
| `src/onca/figures/render.py` (modify) | shared writer; `write_comparison_figures` |
| `src/onca/figures/cli.py` (modify) | `onca plot` detects a comparison |
| `src/onca/reference/gdc_pairs.py` | pair selection rule and fetch |
| `tests/compare/` | tests and `helpers.py` |

---

### Task 1: Record the GDC data-use terms (gate)

**Files:**
- Modify: `docs/methods-and-changes-log.md` (append a dated entry)

**Interfaces:**
- Consumes: nothing.
- Produces: a recorded decision. Tasks 11 and 12 must not start until this task is committed.

- [ ] **Step 1: Read the terms**

Read the NCI Genomic Data Commons data access and use policies (start at `https://gdc.cancer.gov/access-data/data-access-policies` and the page it links for open-access data) and the TCGA publication guidelines. Find the answers to: may open-access files be downloaded without an account; may they be used for research and method testing; what citation is asked for; is there any restriction on storing derived results locally.

- [ ] **Step 2: Decide**

If any term forbids downloading open-access files to a local machine for research and testing, STOP and report to the owner; do not continue to Task 11. Tasks 2-10 do not depend on this and may proceed.

- [ ] **Step 3: Record**

Append to `docs/methods-and-changes-log.md` under a heading `## 2026-10-14 — M1c comparison: GDC data-use terms`: the URLs read, the date read, each answer in one line with the quoted sentence it rests on, and the citation to use. State plainly that no GDC file is committed to the repository.

- [ ] **Step 4: Commit**

```bash
git add docs/methods-and-changes-log.md
git commit -m "docs: methods log records the GDC data-use terms for the comparison pairs"
```

---

### Task 2: Read GDC allele-specific segment files

**Files:**
- Modify: `src/onca/ingest/formats.py`
- Test: `tests/test_formats.py`

**Interfaces:**
- Consumes: existing `_Spec`, `_SPECS`, `_alleles`, `_num`, `load_profile`.
- Produces: `SegmentFormat.GDC_ASCAT` (value `"gdc_ascat"`); `load_profile(path, GenomeBuild.GRCH38)` accepts a GDC file.

- [ ] **Step 1: Write the failing tests** (append to `tests/test_formats.py`)

```python
GDC = (
    "GDC_Aliquot\tChromosome\tStart\tEnd\tCopy_Number\tMajor_Copy_Number\tMinor_Copy_Number\n"
    "a1\tchr1\t62920\t121705338\t2\t1\t1\n"
    "a1\tchr1\t143541857\t208745550\t4\t3\t1\n"
)


def test_detects_gdc_ascat() -> None:
    cols = GDC.splitlines()[0].split("\t")
    assert detect_format(cols) is SegmentFormat.GDC_ASCAT


def test_parses_gdc_ascat(tmp_path: Path) -> None:
    p = load_profile(write(tmp_path, "x.seg.txt", GDC), GenomeBuild.GRCH38)
    assert p.source_format == "gdc_ascat"
    assert p.sample_label == "a1"
    s = p.segments[1]
    assert (s.chromosome, s.start, s.end) == ("1", 143541857, 208745550)
    assert (s.total_cn, s.major_cn, s.minor_cn) == (4.0, 3.0, 1.0)


def test_gdc_ascat_total_must_equal_major_plus_minor(tmp_path: Path) -> None:
    bad = GDC.replace("4\t3\t1", "5\t3\t1")
    with pytest.raises(InputError) as e:
        load_profile(write(tmp_path, "x.seg.txt", bad), GenomeBuild.GRCH38)
    assert "row 3" in " ".join(e.value.problems)
```

- [ ] **Step 2: Run to verify they fail**

Run: `pixi run pytest tests/test_formats.py -k gdc -v`
Expected: FAIL with `AttributeError: GDC_ASCAT`.

- [ ] **Step 3: Implement**

In `SegmentFormat` add `GDC_ASCAT = "gdc_ascat"`. In `_SPECS`, add this entry **before** `SegmentFormat.GENERIC`:

```python
    SegmentFormat.GDC_ASCAT: _Spec(
        frozenset(
            {
                "Chromosome",
                "Start",
                "End",
                "Copy_Number",
                "Major_Copy_Number",
                "Minor_Copy_Number",
            }
        ),
        "Chromosome",
        "Start",
        "End",
        "GDC_Aliquot",
        False,
    ),
```

In `_alleles`, before the final generic lines, add:

```python
    if fmt is SegmentFormat.GDC_ASCAT:
        total = _num(row["Copy_Number"])
        ma, mi = _num(row["Major_Copy_Number"]), _num(row["Minor_Copy_Number"])
        if total is not None and ma is not None and mi is not None and total != ma + mi:
            raise ValueError(
                f"Copy_Number {total:g} is not Major_Copy_Number + Minor_Copy_Number "
                f"({ma:g} + {mi:g})"
            )
        return total, ma, mi
```

In `SUPPORTED_HELP`, add "GDC allele-specific copy number segment files," after "ASCAT segments,".

- [ ] **Step 4: Run to verify they pass**

Run: `pixi run pytest tests/test_formats.py -v`
Expected: all PASS, including the existing `test_detects_each_format`.

- [ ] **Step 5: Commit**

```bash
git add src/onca/ingest/formats.py tests/test_formats.py
git commit -m "feat: read GDC allele-specific copy number segment files"
```

---

### Task 3: Comparison models, the tumour set and its door checks

**Files:**
- Create: `src/onca/compare/__init__.py` (empty), `src/onca/compare/model.py`, `src/onca/compare/tumourset.py`
- Create: `tests/compare/__init__.py` (empty), `tests/compare/helpers.py`, `tests/compare/test_tumourset.py`
- Modify: `tests/agent/test_structure.py` (import walls)

**Interfaces:**
- Consumes: `onca.results.read_results`, `onca.evidence.bundle.read_bundle`, `EvidenceError`, `onca.genome.to_ucsc`.
- Produces:
  - `model.py`: `Kind`, `Verdict`, `Confidence`, `Side`, `Comparison`, `ValuePair`, `Pair`, `TumourRef`, `ComparisonFile` (fields below).
  - `tumourset.py`: `CompareError(Exception)`; `Tumour(label: str, results_path: Path, results: AnalysisResults, bundle: EvidenceBundle, sha256: str)` with `.findings() -> dict[str, Finding]` and `.baseline() -> int | None`; `TumourSet(tumours: tuple[Tumour, ...], baseline: str | None, related: bool)` with `.pairs() -> list[tuple[Tumour, Tumour]]`; `parse_specs(items: Sequence[str]) -> list[tuple[str, Path]]`; `load_set_file(path: Path) -> tuple[list[tuple[str, Path]], str | None, bool]`; `load_tumour_set(specs: Sequence[tuple[str, Path]], baseline: str | None, related: bool) -> TumourSet`.
  - `tests/compare/helpers.py`: `base_specs() -> list[SegmentSpec]`, `analysed(tmp_path: Path, name: str, specs: list[SegmentSpec] | None = None, params: dict[str, object] | None = None, build: GenomeBuild = GenomeBuild.GRCH38) -> Path` (returns the `results.json` path in `tmp_path/name/`).

- [ ] **Step 1: Write the test helpers** (`tests/compare/helpers.py`)

```python
"""Synthetic analysed tumours for comparison tests. No real patient data."""

from __future__ import annotations

from pathlib import Path

from onca.evidence.build import run_analysis_with_evidence
from onca.evidence.bundle import write_bundle
from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length
from onca.params import resolve_user_params
from onca.results import write_results
from onca.tools.registry import default_tools
from tests.helpers import SegmentSpec, make_profile
from tests.test_cin_signatures import FakeBackend

AMP = ("11", 69_000_001, 70_500_000)  # covers CCND1
DEL = ("9", 21_900_001, 22_100_000)  # covers CDKN2A


def base_specs(build: GenomeBuild = GenomeBuild.GRCH38) -> list[SegmentSpec]:
    """Diploid genome with one amplification (chr11, over CCND1) and one homozygous deletion
    (chr9, over CDKN2A)."""
    specs: list[SegmentSpec] = []
    for c in (*AUTOSOMES, "X"):
        n = chromosome_length(build, c)
        if c == AMP[0]:
            specs += [
                (c, 1, AMP[1] - 1, 2.0, 1.0, 1.0),
                (c, AMP[1], AMP[2], 10.0, 8.0, 2.0),
                (c, AMP[2] + 1, n, 2.0, 1.0, 1.0),
            ]
        elif c == DEL[0]:
            specs += [
                (c, 1, DEL[1] - 1, 2.0, 1.0, 1.0),
                (c, DEL[1], DEL[2], 0.0, 0.0, 0.0),
                (c, DEL[2] + 1, n, 2.0, 1.0, 1.0),
            ]
        else:
            specs.append((c, 1, n, 2.0, 1.0, 1.0))
    return specs


def analysed(
    tmp_path: Path,
    name: str,
    specs: list[SegmentSpec] | None = None,
    params: dict[str, object] | None = None,
    build: GenomeBuild = GenomeBuild.GRCH38,
) -> Path:
    profile = make_profile(specs or base_specs(build), build=build, label=name)
    results, bundle = run_analysis_with_evidence(
        profile, default_tools(FakeBackend()), params=resolve_user_params(params or {})
    )
    out = tmp_path / name
    out.mkdir(parents=True, exist_ok=True)
    write_results(results, out / "results.json")
    write_bundle(bundle, out, out / "results.json")
    return out / "results.json"
```

- [ ] **Step 2: Write the failing tests** (`tests/compare/test_tumourset.py`)

```python
import shutil
from pathlib import Path

import pytest

from onca.compare.tumourset import (
    CompareError,
    load_set_file,
    load_tumour_set,
    parse_specs,
)
from onca.genome import GenomeBuild
from tests.compare.helpers import analysed


def test_label_defaults_to_the_folder_name(tmp_path: Path) -> None:
    p = analysed(tmp_path, "primary")
    assert parse_specs([str(p)]) == [("primary", p)]


def test_label_can_be_given(tmp_path: Path) -> None:
    p = analysed(tmp_path, "run7")
    assert parse_specs([f"met={p}"]) == [("met", p)]


def test_loads_two_tumours_and_pairs_them(tmp_path: Path) -> None:
    a, b = analysed(tmp_path, "a"), analysed(tmp_path, "b")
    ts = load_tumour_set([("a", a), ("b", b)], baseline=None, related=False)
    assert [t.label for t in ts.tumours] == ["a", "b"]
    assert [(x.label, y.label) for x, y in ts.pairs()] == [("a", "b")]
    assert ts.tumours[0].baseline() == 2
    assert "wgd" in ts.tumours[0].findings()


def test_baseline_pairs_every_other_tumour_with_it(tmp_path: Path) -> None:
    paths = [(n, analysed(tmp_path, n)) for n in ("p", "m1", "m2")]
    ts = load_tumour_set(paths, baseline="m1", related=True)
    assert [(x.label, y.label) for x, y in ts.pairs()] == [("m1", "p"), ("m1", "m2")]


def test_without_baseline_every_pair_is_compared(tmp_path: Path) -> None:
    paths = [(n, analysed(tmp_path, n)) for n in ("a", "b", "c")]
    ts = load_tumour_set(paths, baseline=None, related=False)
    assert [(x.label, y.label) for x, y in ts.pairs()] == [("a", "b"), ("a", "c"), ("b", "c")]


def test_fewer_than_two_is_refused(tmp_path: Path) -> None:
    with pytest.raises(CompareError, match="at least two"):
        load_tumour_set([("a", analysed(tmp_path, "a"))], None, False)


def test_duplicate_labels_are_refused(tmp_path: Path) -> None:
    a, b = analysed(tmp_path, "a"), analysed(tmp_path, "b")
    with pytest.raises(CompareError, match="both labelled x"):
        load_tumour_set([("x", a), ("x", b)], None, False)


def test_unknown_baseline_lists_the_labels(tmp_path: Path) -> None:
    a, b = analysed(tmp_path, "a"), analysed(tmp_path, "b")
    with pytest.raises(CompareError, match="a, b"):
        load_tumour_set([("a", a), ("b", b)], "primary", False)


@pytest.mark.parametrize("label", ["", " a", "a=b", "a/b", "x" * 41, "café"])
def test_odd_labels_are_refused(tmp_path: Path, label: str) -> None:
    a, b = analysed(tmp_path, "a"), analysed(tmp_path, "b")
    with pytest.raises(CompareError, match="label"):
        load_tumour_set([(label, a), ("b", b)], None, False)


def test_different_builds_are_refused(tmp_path: Path) -> None:
    a = analysed(tmp_path, "a")
    b = analysed(tmp_path, "b", build=GenomeBuild.GRCH37)
    with pytest.raises(CompareError, match="hg38.*hg19|hg19.*hg38"):
        load_tumour_set([("a", a), ("b", b)], None, False)


def test_missing_evidence_names_the_tumour_and_the_command(tmp_path: Path) -> None:
    a, b = analysed(tmp_path, "a"), analysed(tmp_path, "b")
    shutil.rmtree(b.parent / "evidence")
    with pytest.raises(CompareError) as e:
        load_tumour_set([("a", a), ("b", b)], None, False)
    assert str(e.value).startswith("b: ") and "onca evidence build" in str(e.value)


def test_missing_results_names_the_tumour(tmp_path: Path) -> None:
    a = analysed(tmp_path, "a")
    with pytest.raises(CompareError, match="^gone: "):
        load_tumour_set([("a", a), ("gone", tmp_path / "gone" / "results.json")], None, False)


def test_set_file_gives_labels_baseline_and_relation(tmp_path: Path) -> None:
    analysed(tmp_path, "p")
    analysed(tmp_path, "m")
    f = tmp_path / "cmp.toml"
    f.write_text(
        'related = true\nbaseline = "primary"\n'
        '[[tumour]]\nlabel = "primary"\nresults = "p/results.json"\n'
        '[[tumour]]\nlabel = "met"\nresults = "m/results.json"\n',
        encoding="utf-8",
    )
    specs, baseline, related = load_set_file(f)
    assert specs == [("primary", tmp_path / "p" / "results.json"), ("met", tmp_path / "m" / "results.json")]
    assert baseline == "primary" and related is True


def test_set_file_problems_are_plain(tmp_path: Path) -> None:
    f = tmp_path / "cmp.toml"
    f.write_text("[[tumour]]\nlabel = 'a'\n", encoding="utf-8")
    with pytest.raises(CompareError, match="results"):
        load_set_file(f)
    f.write_text("not toml =", encoding="utf-8")
    with pytest.raises(CompareError, match="cmp.toml"):
        load_set_file(f)
```

- [ ] **Step 3: Run to verify they fail**

Run: `pixi run pytest tests/compare/test_tumourset.py -v`
Expected: FAIL with `ModuleNotFoundError: No module named 'onca.compare'`.

- [ ] **Step 4: Implement `src/onca/compare/model.py`**

```python
"""The comparison.json contract: verdicts for two or more analysed tumours (comparison spec
§4-§5). Local data: it names samples and points at results files."""

from __future__ import annotations

from typing import Literal

from pydantic import BaseModel, ConfigDict, Field

from onca.evidence.model import FindingValue

Kind = Literal["wgd", "arm", "gene", "region"]
Verdict = Literal[
    "shared",
    "only_in",
    "different",
    "partly_overlapping",
    "shared_split",
    "not_comparable",
    "not_assessed",
]
Confidence = Literal["clear", "borderline"]


class Side(BaseModel):
    """One tumour's half of a comparison."""

    model_config = ConfigDict(extra="forbid")

    label: str
    finding_ids: list[str] = Field(default_factory=list)
    call: str | None = None
    display: str = ""
    value: FindingValue = None
    margin: float | None = None
    margin_units: str | None = None
    unsteady: str | None = None  # why this side makes the verdict borderline, else None


class Comparison(BaseModel):
    model_config = ConfigDict(extra="forbid")

    kind: Kind
    key: str
    title: str
    a: Side
    b: Side
    verdict: Verdict
    only_in: str | None = None
    event: bool  # False when both sides are neutral ("shared" but nothing happened)
    confidence: Confidence | None = None  # None for not_comparable and not_assessed
    reason: str = ""


class ValuePair(BaseModel):
    """A number in both tumours and its difference (b - a). Never a verdict."""

    model_config = ConfigDict(extra="forbid")

    key: str
    title: str
    a: float | None
    b: float | None
    a_display: str
    b_display: str
    difference: float | None
    note: str = ""


class Pair(BaseModel):
    model_config = ConfigDict(extra="forbid")

    a: str
    b: str
    caveats: list[str]
    comparisons: list[Comparison]
    values: list[ValuePair]


class TumourRef(BaseModel):
    model_config = ConfigDict(extra="forbid")

    label: str
    results: str  # absolute path of the tumour's results.json when compared
    results_sha256: str
    build: str
    onca_version: str


class ComparisonFile(BaseModel):
    model_config = ConfigDict(extra="forbid")

    kind: Literal["onca-comparison"] = "onca-comparison"
    schema_version: Literal["1"] = "1"
    onca_version: str
    created_at: str
    related: bool
    relationship: str
    baseline: str | None
    params: dict[str, float]
    tumours: list[TumourRef]
    pairs: list[Pair]
```

- [ ] **Step 5: Implement `src/onca/compare/tumourset.py`**

```python
"""Read the tumours to compare and refuse sets that cannot be compared (spec §3, §8)."""

from __future__ import annotations

import hashlib
import re
import tomllib
from collections.abc import Sequence
from dataclasses import dataclass
from itertools import combinations
from pathlib import Path

from onca.evidence.bundle import EvidenceError, read_bundle
from onca.evidence.model import EvidenceBundle, Finding
from onca.genome import to_ucsc
from onca.results import AnalysisResults, read_results

MIN_TUMOURS = 2
_LABEL = re.compile(r"^[A-Za-z0-9][A-Za-z0-9 _.\-]{0,39}$")
LABEL_RULE = (
    "A label is 1 to 40 characters: letters, digits, space, dot, underscore or hyphen, "
    "starting with a letter or digit. Give one with label=path."
)


class CompareError(Exception):
    """The tumours cannot be compared as given; the message is for the user."""


@dataclass(frozen=True)
class Tumour:
    label: str
    results_path: Path
    results: AnalysisResults
    bundle: EvidenceBundle
    sha256: str

    def findings(self) -> dict[str, Finding]:
        return {f.id: f for f in self.bundle.findings}

    def baseline(self) -> int | None:
        """Baseline copy number (rounded ploidy) recorded on the segments, if any."""
        for row in self.bundle.tables.get("segments", []):
            raw = row.get("baseline")
            if raw not in (None, ""):
                return int(float(raw))
        return None


@dataclass(frozen=True)
class TumourSet:
    tumours: tuple[Tumour, ...]
    baseline: str | None
    related: bool

    def pairs(self) -> list[tuple[Tumour, Tumour]]:
        """Baseline against each other tumour, or every pair when there is no baseline."""
        if self.baseline is None:
            return list(combinations(self.tumours, 2))
        base = next(t for t in self.tumours if t.label == self.baseline)
        return [(base, t) for t in self.tumours if t is not base]


def parse_specs(items: Sequence[str]) -> list[tuple[str, Path]]:
    """`label=path`, or a bare path whose label is the name of the folder holding it."""
    out: list[tuple[str, Path]] = []
    for item in items:
        label, sep, rest = item.partition("=")
        if sep and not Path(item).exists():
            out.append((label, Path(rest)))
        else:
            path = Path(item)
            out.append((path.resolve().parent.name, path))
    return out


def load_set_file(path: Path) -> tuple[list[tuple[str, Path]], str | None, bool]:
    try:
        data = tomllib.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, tomllib.TOMLDecodeError) as exc:
        raise CompareError(f"Cannot read the tumour-set file {path.name} ({exc}).") from exc
    tumours = data.get("tumour")
    if not isinstance(tumours, list) or not tumours:
        raise CompareError(f"{path.name} lists no tumours. Add a [[tumour]] entry for each one.")
    specs: list[tuple[str, Path]] = []
    for i, entry in enumerate(tumours, start=1):
        label = entry.get("label") if isinstance(entry, dict) else None
        results = entry.get("results") if isinstance(entry, dict) else None
        if not isinstance(label, str) or not isinstance(results, str):
            raise CompareError(
                f"{path.name}: tumour {i} needs a label and a results path, both as text."
            )
        specs.append((label, (path.parent / results)))
    baseline = data.get("baseline")
    if baseline is not None and not isinstance(baseline, str):
        raise CompareError(f"{path.name}: baseline must be one of the tumour labels.")
    related = data.get("related", False)
    if not isinstance(related, bool):
        raise CompareError(f"{path.name}: related must be true or false.")
    return specs, baseline, related


def _read(label: str, path: Path) -> Tumour:
    try:
        results = read_results(path)
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
    except (OSError, ValueError) as exc:  # pydantic's ValidationError is a ValueError
        raise CompareError(
            f"{label}: cannot read {path} ({exc}). Give the results.json written by "
            "`onca analyse`."
        ) from exc
    try:
        bundle = read_bundle(path.parent / "evidence", path)
    except EvidenceError as exc:
        raise CompareError(f"{label}: {exc}") from exc
    return Tumour(label, path.resolve(), results, bundle, digest)


def load_tumour_set(
    specs: Sequence[tuple[str, Path]], baseline: str | None, related: bool
) -> TumourSet:
    if len(specs) < MIN_TUMOURS:
        raise CompareError(f"Give at least two tumours to compare (got {len(specs)}).")
    labels = [label for label, _ in specs]
    for label in labels:
        if not _LABEL.match(label):
            raise CompareError(f"{label!r} cannot be used as a tumour label. {LABEL_RULE}")
    for label in labels:
        if labels.count(label) > 1:
            raise CompareError(
                f"Two tumours are both labelled {label}. Give each a different label with "
                "label=path."
            )
    if baseline is not None and baseline not in labels:
        raise CompareError(
            f"The baseline {baseline!r} is not one of the tumours: {', '.join(labels)}."
        )
    tumours = tuple(_read(label, path) for label, path in specs)
    first = tumours[0]
    for t in tumours[1:]:
        if t.results.build is not first.results.build:
            raise CompareError(
                f"{first.label} is on {to_ucsc(first.results.build)} and {t.label} is on "
                f"{to_ucsc(t.results.build)}. Onca does not convert coordinates between "
                "builds; analyse both tumours on the same build."
            )
    return TumourSet(tumours, baseline, related)
```

- [ ] **Step 6: Run to verify they pass**

Run: `pixi run pytest tests/compare/test_tumourset.py -v`
Expected: all PASS.

- [ ] **Step 7: Add the import-wall tests** (append to `tests/agent/test_structure.py`, which already defines `_imports_module`, `SRC`, `ROOT`, `AGENT`)

```python
# --- Comparison stays out of model requests (M1c sub-project 3) ---------------------------


def _offenders(folder: Path, forbidden: str) -> list[str]:
    return [
        p.relative_to(ROOT).as_posix()
        for p in folder.rglob("*.py")
        if _imports_module(
            ast.parse(p.read_text("utf-8")),
            forbidden,
            ".".join(["onca", *p.relative_to(SRC).parts[:-1]]),
        )
    ]


def test_agent_never_imports_compare() -> None:
    assert not _offenders(AGENT, "onca.compare")


def test_compare_imports_neither_agent_nor_figures() -> None:
    compare = SRC / "compare"
    assert compare.exists()
    assert not _offenders(compare, "onca.agent")
    assert not _offenders(compare, "onca.figures")
```

Run: `pixi run pytest tests/agent/test_structure.py -v`
Expected: all PASS.

- [ ] **Step 8: Commit**

```bash
git add src/onca/compare tests/compare tests/agent/test_structure.py
git commit -m "feat: comparison models and tumour-set loading with door checks"
```

---

### Task 4: Region matching by reciprocal overlap

**Files:**
- Create: `src/onca/compare/regions.py`
- Test: `tests/compare/test_regions.py`

**Interfaces:**
- Consumes: `onca.genome.CHROMOSOMES`.
- Produces: `Span(region_id: str, type: str, chromosome: str, start: int, end: int)` with `.length`; `span_of(row: Mapping[str, Any]) -> Span`; `RegionMatch(verdict: Literal["shared", "shared_split", "partly_overlapping", "only_a", "only_b"], a: tuple[Span, ...], b: tuple[Span, ...], cover_a: float | None, cover_b: float | None)`; `match_regions(a: Sequence[Span], b: Sequence[Span], min_overlap: float) -> list[RegionMatch]`.

- [ ] **Step 1: Write the failing tests** (`tests/compare/test_regions.py`)

```python
from onca.compare.regions import Span, match_regions, span_of


def amp(start: int, end: int, chrom: str = "11", kind: str = "amplification") -> Span:
    return Span(f"{kind}-{chrom}-{start}", kind, chrom, start, end)


def verdicts(a: list[Span], b: list[Span], f: float = 0.5) -> list[str]:
    return [m.verdict for m in match_regions(a, b, f)]


def test_span_of_reads_string_cells() -> None:
    row = {"region_id": "amplification-11-5", "type": "amplification", "chromosome": "11",
           "start": "5", "end": "14.0"}
    s = span_of(row)
    assert (s.start, s.end, s.length) == (5, 14, 10)


def test_identical_regions_are_shared() -> None:
    m = match_regions([amp(1, 100)], [amp(1, 100)], 0.5)
    assert [x.verdict for x in m] == ["shared"]
    assert m[0].cover_a == 1.0 and m[0].cover_b == 1.0


def test_overlap_exactly_at_the_fraction_counts() -> None:
    assert verdicts([amp(1, 100)], [amp(51, 150)]) == ["shared"]  # 50 of 100 each way


def test_overlap_just_below_is_partial() -> None:
    m = match_regions([amp(1, 100)], [amp(52, 151)], 0.5)  # 49 of 100
    assert m[0].verdict == "partly_overlapping" and m[0].cover_a == 0.49


def test_one_sided_cover_is_partial() -> None:
    # b sits wholly inside a but covers only 20% of it
    assert verdicts([amp(1, 100)], [amp(41, 60)]) == ["partly_overlapping"]


def test_no_overlap_is_only_in_each() -> None:
    assert verdicts([amp(1, 100)], [amp(201, 300)]) == ["only_a", "only_b"]


def test_adjacent_regions_do_not_overlap() -> None:
    assert verdicts([amp(1, 100)], [amp(101, 200)]) == ["only_a", "only_b"]


def test_one_region_against_two_pieces_is_shared_split() -> None:
    m = match_regions([amp(1, 100)], [amp(1, 40), amp(61, 100)], 0.5)
    assert [x.verdict for x in m] == ["shared_split"]
    assert m[0].cover_a == 0.8 and m[0].cover_b == 1.0
    assert len(m[0].a) == 1 and len(m[0].b) == 2


def test_type_and_chromosome_must_agree() -> None:
    a = [amp(1, 100)]
    assert verdicts(a, [amp(1, 100, kind="deep_deletion")]) == ["only_a", "only_b"]
    assert verdicts(a, [amp(1, 100, chrom="12")]) == ["only_a", "only_b"]


def test_empty_sides() -> None:
    assert match_regions([], [], 0.5) == []
    assert verdicts([amp(1, 100)], []) == ["only_a"]


def test_order_is_by_chromosome_then_start() -> None:
    a = [amp(500, 600, chrom="X"), amp(1, 100, chrom="2"), amp(1, 100, chrom="10")]
    m = match_regions(a, [], 0.5)
    assert [x.a[0].chromosome for x in m] == ["2", "10", "X"]


def test_swapping_sides_mirrors_the_result() -> None:
    a, b = [amp(1, 100), amp(300, 400)], [amp(52, 151)]
    ab, ba = match_regions(a, b, 0.5), match_regions(b, a, 0.5)
    flip = {"only_a": "only_b", "only_b": "only_a"}
    assert [flip.get(m.verdict, m.verdict) for m in ab] == [m.verdict for m in ba]
    assert [(m.cover_a, m.cover_b) for m in ab] == [(m.cover_b, m.cover_a) for m in ba]
```

- [ ] **Step 2: Run to verify they fail**

Run: `pixi run pytest tests/compare/test_regions.py -v`
Expected: FAIL with `ModuleNotFoundError: No module named 'onca.compare.regions'`.

- [ ] **Step 3: Implement `src/onca/compare/regions.py`**

```python
"""Match amplified and deep-deleted regions between two tumours by reciprocal overlap
(comparison spec §4). Each tumour was segmented separately, so boundaries never match exactly."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Any, Literal

from onca.genome import CHROMOSOMES

RegionVerdict = Literal["shared", "shared_split", "partly_overlapping", "only_a", "only_b"]
_RANK = {c: i for i, c in enumerate(CHROMOSOMES)}


@dataclass(frozen=True)
class Span:
    region_id: str
    type: str
    chromosome: str
    start: int
    end: int

    @property
    def length(self) -> int:
        return self.end - self.start + 1


def span_of(row: Mapping[str, Any]) -> Span:
    """A regions-table row (cells may be strings) as a Span."""
    return Span(
        str(row["region_id"]),
        str(row["type"]),
        str(row["chromosome"]),
        int(float(row["start"])),
        int(float(row["end"])),
    )


@dataclass(frozen=True)
class RegionMatch:
    verdict: RegionVerdict
    a: tuple[Span, ...]
    b: tuple[Span, ...]
    cover_a: float | None  # share of the a-side regions' length that the b side overlaps
    cover_b: float | None


def _overlap(x: Span, y: Span) -> int:
    if x.type != y.type or x.chromosome != y.chromosome:
        return 0
    return max(0, min(x.end, y.end) - max(x.start, y.start) + 1)


def _order(s: Span) -> tuple[int, str, int]:
    return (_RANK.get(s.chromosome, len(_RANK)), s.chromosome, s.start)


def match_regions(a: Sequence[Span], b: Sequence[Span], min_overlap: float) -> list[RegionMatch]:
    """Group regions that overlap (same type, same chromosome) into matches. A group is shared
    when the overlap covers at least `min_overlap` of each side's total length; a group of more
    than two regions that meets it is shared_split; otherwise it is partly_overlapping."""
    nodes: list[tuple[str, Span]] = [("a", s) for s in a] + [("b", s) for s in b]
    parent = list(range(len(nodes)))

    def find(i: int) -> int:
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for i, (side_i, s) in enumerate(nodes):
        for j in range(i + 1, len(nodes)):
            side_j, t = nodes[j]
            if side_i != side_j and _overlap(s, t) > 0:
                parent[find(i)] = find(j)

    groups: dict[int, list[tuple[str, Span]]] = {}
    for i, node in enumerate(nodes):
        groups.setdefault(find(i), []).append(node)

    out: list[RegionMatch] = []
    for members in groups.values():
        in_a = tuple(sorted((s for side, s in members if side == "a"), key=_order))
        in_b = tuple(sorted((s for side, s in members if side == "b"), key=_order))
        if not in_b:
            out.append(RegionMatch("only_a", in_a, (), None, None))
            continue
        if not in_a:
            out.append(RegionMatch("only_b", (), in_b, None, None))
            continue
        shared_bp = sum(_overlap(x, y) for x in in_a for y in in_b)
        cover_a = shared_bp / sum(s.length for s in in_a)
        cover_b = shared_bp / sum(s.length for s in in_b)
        if cover_a >= min_overlap and cover_b >= min_overlap:
            verdict: RegionVerdict = (
                "shared" if len(in_a) == 1 and len(in_b) == 1 else "shared_split"
            )
        else:
            verdict = "partly_overlapping"
        out.append(RegionMatch(verdict, in_a, in_b, cover_a, cover_b))
    out.sort(key=lambda m: (_order((m.a or m.b)[0]), m.verdict))
    return out
```

- [ ] **Step 4: Run to verify they pass**

Run: `pixi run pytest tests/compare/test_regions.py -v`
Expected: all PASS.

- [ ] **Step 5: Commit**

```bash
git add src/onca/compare/regions.py tests/compare/test_regions.py
git commit -m "feat: match regions between tumours by reciprocal overlap"
```

---

### Task 5: Verdicts, confidence, value pairs and caveats

**Files:**
- Modify: `src/onca/params.py`, `src/onca/evidence/cli.py` (`params show`)
- Create: `src/onca/compare/match.py`
- Test: `tests/compare/test_match.py`, `tests/test_params.py` (append)

**Interfaces:**
- Consumes: `Tumour`, `Side`, `Comparison`, `ValuePair`, `Pair`, `Span`, `span_of`, `match_regions`, `onca.evidence.model.Finding`, `onca.precision.display`, `onca.tools.base.ToolStatus`.
- Produces:
  - `params.py`: `COMPARE_PARAMS: dict[str, ParamSpec]` (one key, `compare.region_overlap`); `resolve_compare_params(raw: Mapping[str, object]) -> dict[str, float]` (defaults filled in; raises `ParamError`).
  - `match.py`: `SEGMENTED_CAVEAT`, `PURITY_CAVEAT`, `ARM_BASELINE_CAVEAT` (str constants); `unsteady(f: Finding) -> str | None`; `incomparable(fa: Finding, fb: Finding, va: str, vb: str) -> str | None`; `compare_calls(kind: Kind, key: str, title: str, fa: Finding | None, fb: Finding | None, la: str, lb: str, va: str, vb: str) -> Comparison`; `compare_pair(a: Tumour, b: Tumour, region_overlap: float) -> Pair`.

- [ ] **Step 1: Write the failing parameter tests** (append to `tests/test_params.py`)

```python
def test_compare_params_have_their_own_registry() -> None:
    from onca.params import COMPARE_PARAMS, PARAMS, resolve_compare_params

    assert set(COMPARE_PARAMS) == {"compare.region_overlap"}
    assert not set(COMPARE_PARAMS) & set(PARAMS)
    assert resolve_compare_params({}) == {"compare.region_overlap": 0.5}
    assert resolve_compare_params({"compare.region_overlap": 0.8}) == {
        "compare.region_overlap": 0.8
    }


@pytest.mark.parametrize("raw", [{"compare.region_overlap": 0.05}, {"compare.region_overlap": "x"},
                                 {"compare.nope": 1.0}, {"wgd.fraction": 0.4}])
def test_compare_params_refuse_bad_values(raw: dict[str, object]) -> None:
    from onca.params import ParamError, resolve_compare_params

    with pytest.raises(ParamError):
        resolve_compare_params(raw)


def test_analysis_refuses_a_compare_parameter() -> None:
    from onca.params import ParamError, resolve_user_params

    with pytest.raises(ParamError, match="unknown parameter compare.region_overlap"):
        resolve_user_params({"compare.region_overlap": 0.8})
```

- [ ] **Step 2: Implement the parameter registry** (append to `src/onca/params.py`)

```python
_ONCA_COMPARE = (
    "Onca convention, not from the literature (comparison spec 2026-10-14; owner confirmed)"
)

# Comparison parameters. Kept apart from PARAMS: they are not analysis parameters, so
# `onca analyse` does not accept them and they can never mark a result as custom.
COMPARE_PARAMS: dict[str, ParamSpec] = {
    s.key: s
    for s in (
        _spec(
            "compare.region_overlap",
            "compare",
            0.5,
            0.1,
            1.0,
            "fraction of region length",
            "two tumours' regions of the same type match when the overlap covers at least "
            "this share of each tumour's region",
            _ONCA_COMPARE,
        ),
    )
}


def resolve_compare_params(raw: Mapping[str, object]) -> dict[str, float]:
    """Every comparison parameter with the user's value or its default."""
    problems: list[str] = []
    out = {k: s.default for k, s in COMPARE_PARAMS.items()}
    for key, val in raw.items():
        spec = COMPARE_PARAMS.get(key)
        if spec is None:
            problems.append(f"unknown comparison parameter {key} (see `onca params show`)")
            continue
        number = _finite(val)
        if number is None:
            problems.append(f"{key} must be a number")
        elif not spec.minimum <= number <= spec.maximum:
            problems.append(
                f"{key} must be between {number_text(spec.minimum)} and "
                f"{number_text(spec.maximum)} {spec.units} (got {number_text(number)})"
            )
        else:
            out[key] = number
    if problems:
        raise ParamError(problems)
    return out
```

In `src/onca/evidence/cli.py`, change the import to `from onca.params import COMPARE_PARAMS, PARAMS, number_text` and replace the body of `params_show` with:

```python
    for heading, specs in (("", PARAMS), ("Comparison parameters (onca compare --set):", COMPARE_PARAMS)):
        if heading:
            typer.echo("")
            typer.echo(heading)
        for s in specs.values():
            default, lo, hi = (number_text(x) for x in (s.default, s.minimum, s.maximum))
            typer.echo(f"{s.key} = {default}  [{lo} to {hi}] {s.units}")
            typer.echo(f"    {s.meaning}. Source: {s.source}.")
```

Run: `pixi run pytest tests/test_params.py tests/test_cli.py -v`
Expected: all PASS.

- [ ] **Step 3: Write the failing match tests** (`tests/compare/test_match.py`)

```python
from pathlib import Path

import pytest

from onca.compare.match import (
    ARM_BASELINE_CAVEAT,
    PURITY_CAVEAT,
    SEGMENTED_CAVEAT,
    compare_calls,
    compare_pair,
    incomparable,
    unsteady,
)
from onca.compare.tumourset import load_tumour_set
from onca.evidence.model import Finding, Sensitivity, Source
from tests.compare.helpers import analysed

HOLDS = Sensitivity(status="holds", tested=["ploidy 2.1"])


def finding(call: str, **kw: object) -> Finding:
    fields: dict[str, object] = {
        "id": "arm:17p", "title": "Arm 17p", "tool": "aneuploidy", "tool_version": "1",
        "call": call, "value": call, "display": call, "margin": 0.3,
        "margin_units": "fraction of arm length", "borderline": False, "sensitivity": HOLDS,
    }
    return Finding(**{**fields, **kw})  # type: ignore[arg-type]


def cmp(fa: Finding | None, fb: Finding | None, kind: str = "arm"):  # type: ignore[no-untyped-def]
    return compare_calls(kind, "17p", "Arm 17p", fa, fb, "p", "m", "0.1.0", "0.1.0")  # type: ignore[arg-type]


def test_same_event_is_shared_and_clear() -> None:
    c = cmp(finding("loss"), finding("loss"))
    assert (c.verdict, c.only_in, c.event, c.confidence) == ("shared", None, True, "clear")


def test_two_neutral_calls_are_shared_but_not_an_event() -> None:
    c = cmp(finding("neutral"), finding("neutral"))
    assert (c.verdict, c.event) == ("shared", False)


def test_event_against_neutral_is_only_in_that_tumour() -> None:
    assert cmp(finding("neutral"), finding("gain")).only_in == "m"
    c = cmp(finding("loss"), finding("neutral"))
    assert (c.verdict, c.only_in, c.event) == ("only_in", "p", True)


def test_two_different_events_are_different() -> None:
    c = cmp(finding("gain"), finding("loss"))
    assert (c.verdict, c.only_in) == ("different", None)


def test_wgd_uses_yes_and_no() -> None:
    c = cmp(finding("no", id="wgd"), finding("yes", id="wgd"), kind="wgd")
    assert (c.verdict, c.only_in) == ("only_in", "m")


@pytest.mark.parametrize(
    ("change", "word"),
    [
        ({"borderline": True}, "borderline margin"),
        ({"sensitivity": Sensitivity(status="changes", changed_at=["ploidy 2.4"])}, "changes"),
        ({"sensitivity": Sensitivity(status="not_checked", note="x")}, "not checked"),
    ],
)
def test_an_unsteady_side_makes_the_verdict_borderline(change: dict[str, object], word: str) -> None:
    c = cmp(finding("neutral"), finding("gain", **change))
    assert c.verdict == "only_in" and c.confidence == "borderline"
    assert c.reason.startswith("m: ") and word in c.reason
    assert c.b.unsteady is not None and c.a.unsteady is None
    assert unsteady(finding("gain")) is None


@pytest.mark.parametrize("call", ["not_called", "not_assessed", "not_covered"])
def test_unassessed_calls_give_not_assessed(call: str) -> None:
    c = cmp(finding("gain"), finding(call))
    assert (c.verdict, c.confidence) == ("not_assessed", None)
    assert "m" in c.reason


def test_missing_or_failed_findings_give_not_assessed_with_the_reason() -> None:
    assert cmp(finding("gain"), None).verdict == "not_assessed"
    failed = finding("gain", status="skipped", reason="no allele-specific copy number")
    c = cmp(finding("gain"), failed)
    assert c.verdict == "not_assessed" and "no allele-specific copy number" in c.reason


def test_different_parameters_are_not_comparable() -> None:
    custom = finding("gain", source=Source(input_columns=[], citation="",
                                           params={"arm.altered_fraction": 0.7}))
    c = cmp(finding("gain"), custom)
    assert (c.verdict, c.confidence) == ("not_comparable", None)
    assert "arm.altered_fraction" in c.reason


def test_different_versions_are_not_comparable() -> None:
    assert incomparable(finding("gain"), finding("gain"), "0.1.0", "0.2.0") is not None
    other_tool = finding("gain", tool_version="2")
    assert "aneuploidy" in (incomparable(finding("gain"), other_tool, "0.1.0", "0.1.0") or "")
    assert incomparable(finding("gain"), finding("gain"), "0.1.0", "0.1.0") is None


def test_pair_of_identical_tumours_shares_everything(tmp_path: Path) -> None:
    ts = load_tumour_set([("a", analysed(tmp_path, "a")), ("b", analysed(tmp_path, "b"))], None, False)
    pair = compare_pair(*ts.pairs()[0], 0.5)
    assert {c.verdict for c in pair.comparisons} <= {"shared", "not_assessed"}
    kinds = {c.kind for c in pair.comparisons}
    assert kinds == {"wgd", "arm", "gene", "region"}
    regions = [c for c in pair.comparisons if c.kind == "region"]
    assert len(regions) == 2 and all(c.verdict == "shared" for c in regions)
    assert pair.caveats[:3] == [SEGMENTED_CAVEAT, PURITY_CAVEAT, ARM_BASELINE_CAVEAT]
    ploidy = next(v for v in pair.values if v.key == "ploidy")
    assert ploidy.difference == 0.0 and ploidy.a_display == ploidy.b_display


def test_every_finding_gets_exactly_one_verdict(tmp_path: Path) -> None:
    ts = load_tumour_set([("a", analysed(tmp_path, "a")), ("b", analysed(tmp_path, "b"))], None, False)
    a, b = ts.pairs()[0]
    pair = compare_pair(a, b, 0.5)
    for t, side in ((a, "a"), (b, "b")):
        wanted = sorted(i for i in t.findings() if i == "wgd" or i.split(":")[0] in ("arm", "gene", "region"))
        got = sorted(i for c in pair.comparisons for i in getattr(c, side).finding_ids)
        assert got == wanted


def test_a_tumour_without_regions_compares(tmp_path: Path) -> None:
    from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length

    flat = [(c, 1, chromosome_length(GenomeBuild.GRCH38, c), 2.0, 1.0, 1.0) for c in AUTOSOMES]
    ts = load_tumour_set(
        [("a", analysed(tmp_path, "a")), ("flat", analysed(tmp_path, "flat", flat))], None, False
    )
    pair = compare_pair(*ts.pairs()[0], 0.5)
    regions = [c for c in pair.comparisons if c.kind == "region"]
    assert [c.verdict for c in regions] == ["only_in", "only_in"]
    assert {c.only_in for c in regions} == {"a"}
    both_flat = load_tumour_set(
        [("x", analysed(tmp_path, "x", flat)), ("y", analysed(tmp_path, "y", flat))], None, False
    )
    assert not [c for c in compare_pair(*both_flat.pairs()[0], 0.5).comparisons if c.kind == "region"]


def test_a_tumour_without_alleles_has_wgd_not_assessed(tmp_path: Path) -> None:
    from tests.compare.helpers import base_specs

    bare = [(c, s, e, t, None, None) for c, s, e, t, _, _ in base_specs()]
    ts = load_tumour_set(
        [("a", analysed(tmp_path, "a")), ("bare", analysed(tmp_path, "bare", bare))], None, False
    )
    pair = compare_pair(*ts.pairs()[0], 0.5)
    wgd = next(c for c in pair.comparisons if c.kind == "wgd")
    assert wgd.verdict == "not_assessed" and "bare" in wgd.reason
    assert any(c.kind == "arm" and c.verdict == "shared" for c in pair.comparisons)


def test_custom_parameters_touch_only_the_affected_tool(tmp_path: Path) -> None:
    ts = load_tumour_set(
        [
            ("a", analysed(tmp_path, "a")),
            ("b", analysed(tmp_path, "b", params={"arm.altered_fraction": 0.7})),
        ],
        None,
        False,
    )
    pair = compare_pair(*ts.pairs()[0], 0.5)
    by_kind = {k: {c.verdict for c in pair.comparisons if c.kind == k} for k in ("arm", "gene", "wgd")}
    assert by_kind["arm"] == {"not_comparable"}
    assert "not_comparable" not in by_kind["gene"] | by_kind["wgd"]
    score = next(v for v in pair.values if v.key == "aneuploidy_score")
    assert score.difference is None and "not comparable" in score.note
```

- [ ] **Step 4: Run to verify they fail**

Run: `pixi run pytest tests/compare/test_match.py -v`
Expected: FAIL with `ModuleNotFoundError: No module named 'onca.compare.match'`.

- [ ] **Step 5: Implement `src/onca/compare/match.py`**

```python
"""Compare two analysed tumours finding by finding (comparison spec §4).

Calls are compared as they were made; nothing is re-analysed. A verdict is clear only when
neither tumour's call is borderline or unstable under its own sensitivity checks."""

from __future__ import annotations

from collections.abc import Sequence

from onca.compare.model import Comparison, Confidence, Kind, Pair, Side, ValuePair, Verdict
from onca.compare.regions import RegionMatch, Span, match_regions, span_of
from onca.compare.tumourset import Tumour
from onca.evidence.model import Finding
from onca.genome import CHROMOSOMES
from onca.precision import display
from onca.tools.base import ToolStatus

SEGMENTED_CAVEAT = (
    "Each tumour was segmented separately, so breakpoints are not expected to match exactly."
)
PURITY_CAVEAT = (
    '"Only in" can reflect lower tumour purity or sampling in the other sample, not a real '
    "absence."
)
ARM_BASELINE_CAVEAT = "Arm calls are relative to each tumour's own baseline copy number."

# Calls that mean "nothing happened here", per kind.
EVENT_FREE: dict[str, frozenset[str]] = {
    "wgd": frozenset({"no"}),
    "arm": frozenset({"neutral"}),
    "gene": frozenset({"neutral"}),
}
UNASSESSED = frozenset({"not_called", "not_assessed", "not_covered"})
VALUE_IDS = ("ploidy", "fga", "wgii", "loh_fraction", "homdel_fraction", "aneuploidy_score")
REGION_TOOL = "gene_cn"
_RANK = {c: i for i, c in enumerate(CHROMOSOMES)}


def unsteady(f: Finding) -> str | None:
    """Why this call cannot support a clear verdict, or None when it can."""
    if f.borderline:
        return "within its borderline margin of the cutoff"
    if f.sensitivity.status == "changes":
        return "the call changes under sensitivity checks"
    if f.sensitivity.status == "not_checked":
        return "sensitivity was not checked"
    return None


def incomparable(fa: Finding, fb: Finding, va: str, vb: str) -> str | None:
    """Why two findings were not made under the same rules, or None when they were."""
    if va != vb:
        return f"made with different Onca versions ({va} and {vb})"
    if fa.tool_version != fb.tool_version:
        return (
            f"made with different versions of the {fa.tool} tool "
            f"({fa.tool_version} and {fb.tool_version})"
        )
    pa, pb = fa.source.params, fb.source.params
    if pa != pb:
        keys = sorted(k for k in set(pa) | set(pb) if pa.get(k) != pb.get(k))
        return f"analysed with different parameters ({', '.join(keys)})"
    return None


def _side(label: str, f: Finding | None) -> Side:
    if f is None:
        return Side(label=label)
    return Side(
        label=label,
        finding_ids=[f.id],
        call=f.call,
        display=f.display,
        value=f.value,
        margin=f.margin,
        margin_units=f.margin_units,
        unsteady=unsteady(f) if f.status == "ok" else None,
    )


def _why_unassessed(label: str, f: Finding | None) -> str | None:
    if f is None:
        return f"{label}: no result"
    if f.status != "ok":
        return f"{label}: {f.reason or f.status}"
    if f.call is None or f.call in UNASSESSED:
        return f"{label}: {(f.call or 'no call').replace('_', ' ')}"
    return None


def _confidence(sides: Sequence[Side]) -> tuple[Confidence, str]:
    reasons = [f"{s.label}: {s.unsteady}" for s in sides if s.unsteady]
    return ("borderline" if reasons else "clear"), "; ".join(reasons)


def compare_calls(
    kind: Kind,
    key: str,
    title: str,
    fa: Finding | None,
    fb: Finding | None,
    la: str,
    lb: str,
    va: str,
    vb: str,
) -> Comparison:
    a, b = _side(la, fa), _side(lb, fb)

    def result(verdict: Verdict, reason: str, **kw: object) -> Comparison:
        return Comparison(
            kind=kind, key=key, title=title, a=a, b=b, verdict=verdict, reason=reason, **kw  # type: ignore[arg-type]
        )

    missing = [w for w in (_why_unassessed(la, fa), _why_unassessed(lb, fb)) if w]
    if missing or fa is None or fb is None or fa.call is None or fb.call is None:
        return result("not_assessed", "; ".join(missing), event=False)
    why = incomparable(fa, fb, va, vb)
    if why:
        return result("not_comparable", why, event=False)
    free = EVENT_FREE[kind]
    event = fa.call not in free or fb.call not in free
    confidence, reason = _confidence((a, b))
    if fa.call == fb.call:
        return result("shared", reason, event=event, confidence=confidence)
    if fa.call in free:
        return result("only_in", reason, event=True, confidence=confidence, only_in=lb)
    if fb.call in free:
        return result("only_in", reason, event=True, confidence=confidence, only_in=la)
    return result("different", reason, event=True, confidence=confidence)


def _arm_order(key: str) -> tuple[int, str]:
    return (_RANK.get(key[:-1], len(_RANK)), key[-1])


def _keys(a: Tumour, b: Tumour, prefix: str) -> list[str]:
    ids = {i for t in (a, b) for i in t.findings() if i.startswith(prefix)}
    return [i[len(prefix) :] for i in ids]


def _where(spans: Sequence[Span]) -> str:
    return "; ".join(
        f"chr{s.chromosome}:{display('coordinate', s.start)}-{display('coordinate', s.end)}"
        for s in spans
    )


def _region_side(t: Tumour, spans: Sequence[Span]) -> Side:
    found = t.findings()
    hits = [f for s in spans if (f := found.get(f"region:{s.region_id}")) is not None]
    reasons = [u for f in hits if (u := unsteady(f)) is not None]
    return Side(
        label=t.label,
        finding_ids=[f.id for f in hits],
        call=spans[0].type if spans else None,
        display=_where(spans),
        value=hits[0].value if len(hits) == 1 else None,
        unsteady=reasons[0] if reasons else None,
    )


def _tool_problem(t: Tumour, tool: str) -> str | None:
    r = t.results.tool_results.get(tool)
    if r is None:
        return f"{t.label}: the {tool} tool was not run"
    if r.status is not ToolStatus.OK:
        return f"{t.label}: {r.reason or r.status.value}"
    return None


def _region_comparisons(a: Tumour, b: Tumour, overlap: float) -> list[Comparison]:
    spans_a = [span_of(r) for r in a.bundle.tables.get("regions", [])]
    spans_b = [span_of(r) for r in b.bundle.tables.get("regions", [])]
    problems = [p for p in (_tool_problem(a, REGION_TOOL), _tool_problem(b, REGION_TOOL)) if p]
    fa = next((f for f in a.findings().values() if f.tool == REGION_TOOL), None)
    fb = next((f for f in b.findings().values() if f.tool == REGION_TOOL), None)
    why = (
        incomparable(fa, fb, a.results.onca_version, b.results.onca_version)
        if fa is not None and fb is not None
        else None
    )
    out: list[Comparison] = []
    for m in match_regions(spans_a, spans_b, overlap):
        out.append(_region_comparison(a, b, m, overlap, "; ".join(problems), why))
    return out


def _region_comparison(
    a: Tumour, b: Tumour, m: RegionMatch, overlap: float, problem: str, why: str | None
) -> Comparison:
    side_a, side_b = _region_side(a, m.a), _region_side(b, m.b)
    first = (m.a or m.b)[0]
    spans = [*m.a, *m.b]
    key = (
        f"{first.type}-chr{first.chromosome}:"
        f"{min(s.start for s in spans)}-{max(s.end for s in spans)}"
    )
    title = f"{first.type.replace('_', ' ').capitalize()} region {_where(m.a or m.b)}"

    def result(verdict: Verdict, reason: str, **kw: object) -> Comparison:
        return Comparison(
            kind="region", key=key, title=title, a=side_a, b=side_b, verdict=verdict,
            reason=reason, **kw,  # type: ignore[arg-type]
        )

    if problem:
        return result("not_assessed", problem, event=False)
    if why:
        return result("not_comparable", why, event=False)
    confidence, reason = _confidence((side_a, side_b))
    if m.verdict == "only_a":
        return result("only_in", reason, event=True, confidence=confidence, only_in=a.label)
    if m.verdict == "only_b":
        return result("only_in", reason, event=True, confidence=confidence, only_in=b.label)
    assert m.cover_a is not None and m.cover_b is not None
    cover = (
        f"the overlap covers {display('fraction', m.cover_a)} of the {a.label} region(s) and "
        f"{display('fraction', m.cover_b)} of the {b.label} region(s); "
        f"{display('fraction', overlap)} of each is needed to match"
    )
    return result(
        m.verdict, "; ".join(x for x in (cover, reason) if x), event=True, confidence=confidence
    )


def _number(f: Finding | None) -> float | None:
    if f is None or f.status != "ok" or isinstance(f.value, bool):
        return None
    return float(f.value) if isinstance(f.value, int | float) else None


def _value_pair(key: str, a: Tumour, b: Tumour) -> ValuePair | None:
    fa, fb = a.findings().get(key), b.findings().get(key)
    if fa is None and fb is None:
        return None
    va, vb = _number(fa), _number(fb)
    notes = [
        f"{t.label}: {f.reason or f.status if f else 'no result'}"
        for t, f, v in ((a, fa, va), (b, fb, vb))
        if v is None
    ]
    difference = None if va is None or vb is None else vb - va
    if fa is not None and fb is not None and va is not None and vb is not None:
        why = incomparable(fa, fb, a.results.onca_version, b.results.onca_version)
        if why:
            notes.append(f"not comparable: {why}")
            difference = None
    title = (fa or fb).title  # type: ignore[union-attr]
    return ValuePair(
        key=key,
        title=title,
        a=va,
        b=vb,
        a_display=fa.display if fa and va is not None else "not available",
        b_display=fb.display if fb and vb is not None else "not available",
        difference=difference,
        note="; ".join(notes),
    )


def _caveats(a: Tumour, b: Tumour) -> list[str]:
    out = [SEGMENTED_CAVEAT, PURITY_CAVEAT, ARM_BASELINE_CAVEAT]
    base_a, base_b = a.baseline(), b.baseline()
    if base_a is not None and base_b is not None and base_a != base_b:
        out.append(
            f"{a.label} has a baseline of {base_a} copies and {b.label} has {base_b}: a gain "
            "or loss is measured from a different starting point in each."
        )
    wa, wb = a.findings().get("wgd"), b.findings().get("wgd")
    if wa and wb and wa.status == wb.status == "ok" and wa.call != wb.call:
        out.append(
            f"Whole-genome doubling differs ({a.label}: {wa.call}; {b.label}: {wb.call}), "
            "so the two tumours' arm and gene calls start from different genome states."
        )
    return out


def compare_pair(a: Tumour, b: Tumour, region_overlap: float) -> Pair:
    fa, fb = a.findings(), b.findings()
    va, vb = a.results.onca_version, b.results.onca_version
    comparisons = [
        compare_calls(
            "wgd", "wgd", "Whole-genome doubling", fa.get("wgd"), fb.get("wgd"),
            a.label, b.label, va, vb,
        )
    ]
    for arm in sorted(_keys(a, b, "arm:"), key=_arm_order):
        comparisons.append(
            compare_calls(
                "arm", arm, f"Arm {arm}", fa.get(f"arm:{arm}"), fb.get(f"arm:{arm}"),
                a.label, b.label, va, vb,
            )
        )
    for gene in sorted(_keys(a, b, "gene:")):
        comparisons.append(
            compare_calls(
                "gene", gene, gene, fa.get(f"gene:{gene}"), fb.get(f"gene:{gene}"),
                a.label, b.label, va, vb,
            )
        )
    comparisons += _region_comparisons(a, b, region_overlap)
    cin = sorted(
        {i for t in (a, b) for i in t.findings() if i.startswith("cin:")},
        key=lambda i: (len(i), i),
    )
    values = [v for key in (*VALUE_IDS, *cin) if (v := _value_pair(key, a, b)) is not None]
    return Pair(
        a=a.label, b=b.label, caveats=_caveats(a, b), comparisons=comparisons, values=values
    )
```

- [ ] **Step 6: Run to verify they pass**

Run: `pixi run pytest tests/compare -v`
Expected: all PASS. If `test_every_finding_gets_exactly_one_verdict` fails on region ids, check that a region with no finding is impossible (every regions-table row has a `region:<id>` finding); if not, report it instead of weakening the test.

- [ ] **Step 7: Commit**

```bash
git add src/onca/params.py src/onca/evidence/cli.py src/onca/compare/match.py tests/compare/test_match.py tests/test_params.py
git commit -m "feat: comparison verdicts with clear/borderline labels, value pairs and caveats"
```

---

### Task 6: The difference track's data

**Files:**
- Create: `src/onca/compare/difference.py`
- Test: `tests/compare/test_difference.py`

**Interfaces:**
- Consumes: `Tumour` (`.bundle.tables["segments"]`, `.baseline()`), `onca.genome.CHROMOSOMES`.
- Produces: `DIFFERENCE_COLUMNS: dict[str, str]`; `intervals(a: Sequence[Seg], b: Sequence[Seg]) -> list[tuple[int, int, float | None, float | None]]` where `Seg = tuple[int, int, float]` (start, end, copy number) on one chromosome; `difference_rows(a: Tumour, b: Tumour) -> list[dict[str, Any]]` with keys `a, b, chromosome, start, end, a_cn, b_cn, a_baseline, b_baseline, a_relative, b_relative, difference` (`difference = b_relative - a_relative`, `None` when either side has no data or no baseline).

- [ ] **Step 1: Write the failing tests** (`tests/compare/test_difference.py`)

```python
from pathlib import Path

from onca.compare.difference import difference_rows, intervals
from onca.compare.tumourset import load_tumour_set
from tests.compare.helpers import analysed, base_specs


def test_intervals_cut_at_every_breakpoint_of_either() -> None:
    a = [(1, 100, 2.0), (101, 200, 3.0)]
    b = [(1, 150, 2.0), (151, 200, 1.0)]
    assert intervals(a, b) == [
        (1, 100, 2.0, 2.0),
        (101, 150, 3.0, 2.0),
        (151, 200, 3.0, 1.0),
    ]


def test_intervals_keep_gaps_as_missing() -> None:
    a = [(1, 100, 2.0)]
    b = [(51, 150, 4.0)]
    assert intervals(a, b) == [(1, 50, 2.0, None), (51, 100, 2.0, 4.0), (101, 150, None, 4.0)]


def test_intervals_skip_stretches_neither_measured() -> None:
    assert intervals([(1, 10, 2.0)], [(21, 30, 2.0)]) == [(1, 10, 2.0, None), (21, 30, None, 2.0)]
    assert intervals([], []) == []


def test_a_tumour_against_itself_has_zero_difference(tmp_path: Path) -> None:
    ts = load_tumour_set([("a", analysed(tmp_path, "a")), ("b", analysed(tmp_path, "b"))], None, False)
    rows = difference_rows(*ts.pairs()[0])
    assert rows and all(r["difference"] == 0.0 for r in rows)
    assert {r["a"] for r in rows} == {"a"} and {r["b"] for r in rows} == {"b"}


def test_a_doubled_genome_does_not_differ_everywhere(tmp_path: Path) -> None:
    doubled = [(c, s, e, t * 2, ma * 2, mi * 2) for c, s, e, t, ma, mi in base_specs()]  # type: ignore[operator]
    ts = load_tumour_set(
        [("a", analysed(tmp_path, "a")), ("d", analysed(tmp_path, "d", doubled))], None, False
    )
    a, d = ts.pairs()[0]
    assert (a.baseline(), d.baseline()) == (2, 4)
    rows = difference_rows(a, d)
    flat = [r for r in rows if r["a_cn"] == 2.0]
    assert flat and all(r["difference"] == 0.0 for r in flat)
    amp = next(r for r in rows if r["a_cn"] == 10.0)
    assert (amp["a_relative"], amp["b_relative"], amp["difference"]) == (8.0, 16.0, 8.0)


def test_rows_follow_chromosome_order(tmp_path: Path) -> None:
    ts = load_tumour_set([("a", analysed(tmp_path, "a")), ("b", analysed(tmp_path, "b"))], None, False)
    chroms = [r["chromosome"] for r in difference_rows(*ts.pairs()[0])]
    assert chroms.index("2") < chroms.index("10") < chroms.index("X")
```

- [ ] **Step 2: Run to verify they fail**

Run: `pixi run pytest tests/compare/test_difference.py -v`
Expected: FAIL with `ModuleNotFoundError`.

- [ ] **Step 3: Implement `src/onca/compare/difference.py`**

```python
"""Where two tumours' copy number differs along the genome (comparison spec §6).

A visual aid only: it is not a finding and has no validation. Each tumour's copy number is
taken relative to its own baseline, so a genome doubling does not differ everywhere."""

from __future__ import annotations

from collections.abc import Sequence
from typing import Any

from onca.compare.tumourset import Tumour
from onca.genome import CHROMOSOMES

Seg = tuple[int, int, float]  # start, end (1-based inclusive), total copy number

DIFFERENCE_COLUMNS: dict[str, str] = {
    "a": "label of the first tumour of the pair",
    "b": "label of the second tumour of the pair",
    "chromosome": "chromosome name",
    "start": "interval start, 1-based inclusive",
    "end": "interval end, 1-based inclusive",
    "a_cn": "total copy number in a over the interval, empty where a has no segment",
    "b_cn": "total copy number in b over the interval, empty where b has no segment",
    "a_baseline": "baseline copy number of a (rounded ploidy)",
    "b_baseline": "baseline copy number of b (rounded ploidy)",
    "a_relative": "a_cn - a_baseline",
    "b_relative": "b_cn - b_baseline",
    "difference": "b_relative - a_relative; empty where either tumour has no data. "
    "A visual aid, not a finding, not validated",
}


def _at(segs: Sequence[Seg], start: int, end: int) -> float | None:
    for s, e, cn in segs:
        if s <= start and e >= end:
            return cn
    return None


def intervals(a: Sequence[Seg], b: Sequence[Seg]) -> list[tuple[int, int, float | None, float | None]]:
    """One chromosome cut at every breakpoint of either tumour: (start, end, a_cn, b_cn).
    Stretches neither tumour measured are left out."""
    cuts = sorted({p for s, e, _ in (*a, *b) for p in (s, e + 1)})
    out: list[tuple[int, int, float | None, float | None]] = []
    for start, nxt in zip(cuts, cuts[1:], strict=False):
        end = nxt - 1
        ca, cb = _at(a, start, end), _at(b, start, end)
        if ca is not None or cb is not None:
            out.append((start, end, ca, cb))
    return out


def _segments(t: Tumour) -> dict[str, list[Seg]]:
    out: dict[str, list[Seg]] = {}
    for r in t.bundle.tables.get("segments", []):
        if r.get("total_cn") in (None, ""):
            continue
        out.setdefault(str(r["chromosome"]), []).append(
            (int(float(r["start"])), int(float(r["end"])), float(r["total_cn"]))
        )
    return out


def difference_rows(a: Tumour, b: Tumour) -> list[dict[str, Any]]:
    seg_a, seg_b = _segments(a), _segments(b)
    base_a, base_b = a.baseline(), b.baseline()
    rows: list[dict[str, Any]] = []
    for chrom in CHROMOSOMES:
        for start, end, ca, cb in intervals(seg_a.get(chrom, []), seg_b.get(chrom, [])):
            rel_a = None if ca is None or base_a is None else ca - base_a
            rel_b = None if cb is None or base_b is None else cb - base_b
            rows.append(
                {
                    "a": a.label,
                    "b": b.label,
                    "chromosome": chrom,
                    "start": start,
                    "end": end,
                    "a_cn": ca,
                    "b_cn": cb,
                    "a_baseline": base_a,
                    "b_baseline": base_b,
                    "a_relative": rel_a,
                    "b_relative": rel_b,
                    "difference": None if rel_a is None or rel_b is None else rel_b - rel_a,
                }
            )
    return rows
```

- [ ] **Step 4: Run to verify they pass**

Run: `pixi run pytest tests/compare/test_difference.py -v`
Expected: all PASS.

- [ ] **Step 5: Commit**

```bash
git add src/onca/compare/difference.py tests/compare/test_difference.py
git commit -m "feat: baseline-relative copy-number difference between two tumours"
```

---

### Task 7: Write the comparison, the `onca compare` command and the planted-change checks

**Files:**
- Create: `src/onca/compare/output.py`, `src/onca/compare/cli.py`
- Modify: `src/onca/cli.py`, `scripts/check_forbidden_files.py`, `.gitignore`
- Test: `tests/compare/test_output.py`, `tests/compare/test_cli.py`, `tests/compare/test_planted.py`, `tests/test_forbidden_files.py` (append)

**Interfaces:**
- Consumes: `TumourSet`, `Tumour`, `compare_pair`, `difference_rows`, `DIFFERENCE_COLUMNS`, `ComparisonFile`, `TumourRef`, `resolve_compare_params`, `parse_set`, `onca.atomic.write_directory`, `onca.config.location_warnings`.
- Produces:
  - `output.py`: `RELATED_TEXT`, `UNRELATED_TEXT`; `TABLE_COLUMNS: dict[str, dict[str, str]]` (tables `arms`, `genes`, `regions`, `values`, `difference`); `build_comparison(ts: TumourSet, params: Mapping[str, float], created_at: str | None = None) -> ComparisonFile`; `comparison_tables(cf: ComparisonFile, ts: TumourSet) -> dict[str, list[dict[str, Any]]]`; `summary_text(cf: ComparisonFile) -> str`; `read_comparison(path: Path) -> ComparisonFile` (raises `CompareError`); `made_by_onca_compare(folder: Path) -> bool`; `write_comparison(cf: ComparisonFile, tables: Mapping[str, list[dict[str, Any]]], out: Path) -> Path` (returns `out / "comparison.json"`; raises `CompareError` when `out` exists and was not made by `onca compare`).
  - `cli.py`: `compare_command` (typer command function).

- [ ] **Step 1: Write the failing output tests** (`tests/compare/test_output.py`)

```python
import csv
import json
from pathlib import Path

import pytest

from onca.compare.output import (
    RELATED_TEXT,
    TABLE_COLUMNS,
    UNRELATED_TEXT,
    build_comparison,
    comparison_tables,
    made_by_onca_compare,
    read_comparison,
    summary_text,
    write_comparison,
)
from onca.compare.tumourset import CompareError, TumourSet, load_tumour_set
from tests.compare.helpers import analysed

PARAMS = {"compare.region_overlap": 0.5}


def two(tmp_path: Path, related: bool = True, baseline: str | None = "p") -> TumourSet:
    return load_tumour_set(
        [("p", analysed(tmp_path, "p")), ("m", analysed(tmp_path, "m"))], baseline, related
    )


def test_file_records_tumours_checksums_and_relationship(tmp_path: Path) -> None:
    ts = two(tmp_path)
    cf = build_comparison(ts, PARAMS, created_at="2026-10-14T00:00:00+00:00")
    assert cf.kind == "onca-comparison" and cf.baseline == "p" and cf.related is True
    assert cf.relationship == RELATED_TEXT and "declared related by the user" in RELATED_TEXT
    assert [t.label for t in cf.tumours] == ["p", "m"]
    assert cf.tumours[0].results_sha256 == ts.tumours[0].sha256
    assert Path(cf.tumours[0].results).is_absolute()
    assert cf.params == PARAMS and len(cf.pairs) == 1
    assert build_comparison(two(tmp_path, related=False), PARAMS).relationship == UNRELATED_TEXT


def test_tables_have_every_documented_column(tmp_path: Path) -> None:
    ts = two(tmp_path)
    tables = comparison_tables(build_comparison(ts, PARAMS), ts)
    assert set(tables) == set(TABLE_COLUMNS) == {"arms", "genes", "regions", "values", "difference"}
    for name, rows in tables.items():
        assert rows, name
        assert all(list(r) == list(TABLE_COLUMNS[name]) for r in rows), name
    assert len(tables["regions"]) == 2


def test_write_and_read_round_trip(tmp_path: Path) -> None:
    ts = two(tmp_path)
    cf = build_comparison(ts, PARAMS)
    path = write_comparison(cf, comparison_tables(cf, ts), tmp_path / "cmp")
    assert path == tmp_path / "cmp" / "comparison.json"
    assert read_comparison(path) == cf
    assert made_by_onca_compare(tmp_path / "cmp")
    with (tmp_path / "cmp" / "tables" / "arms.tsv").open(encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert rows[0]["arm"] == "1p" and rows[0]["verdict"] == "shared"
    columns = json.loads((tmp_path / "cmp" / "tables" / "columns.json").read_text("utf-8"))
    assert columns == TABLE_COLUMNS


def test_rewriting_replaces_its_own_folder_only(tmp_path: Path) -> None:
    ts = two(tmp_path)
    cf = build_comparison(ts, PARAMS)
    tables = comparison_tables(cf, ts)
    write_comparison(cf, tables, tmp_path / "cmp")
    write_comparison(cf, tables, tmp_path / "cmp")  # its own folder: replaced
    mine = tmp_path / "mine"
    mine.mkdir()
    (mine / "thesis.docx").write_text("x", encoding="utf-8")
    with pytest.raises(CompareError, match="was not made by onca compare"):
        write_comparison(cf, tables, mine)
    assert (mine / "thesis.docx").exists()
    with pytest.raises(CompareError, match="was not made by onca compare"):
        write_comparison(cf, tables, ts.tumours[0].results_path.parent)


def test_summary_puts_caveats_first_and_counts_events(tmp_path: Path) -> None:
    text = summary_text(build_comparison(two(tmp_path), PARAMS))
    lines = text.splitlines()
    assert lines[0] == "Comparison of p (baseline) and m"
    assert RELATED_TEXT in lines[1]
    assert text.index("segmented separately") < text.index("Regions")
    assert "acquired" not in text.lower()
    regions_line = next(x for x in lines if x.startswith("Regions:"))
    assert "shared" in regions_line and "only in" not in regions_line
    assert "CCND1" in text  # altered genes are listed
    assert "Ploidy" in text and "difference" in text


def test_unreadable_comparison_is_plain(tmp_path: Path) -> None:
    p = tmp_path / "comparison.json"
    p.write_text("{", encoding="utf-8")
    with pytest.raises(CompareError, match="onca compare"):
        read_comparison(p)
```

- [ ] **Step 2: Run to verify they fail**

Run: `pixi run pytest tests/compare/test_output.py -v`
Expected: FAIL with `ModuleNotFoundError`.

- [ ] **Step 3: Implement `src/onca/compare/output.py`**

```python
"""Build, describe and write a comparison (comparison spec §5). The folder holds local data
only and is written atomically; a folder onca compare did not make is never replaced."""

from __future__ import annotations

import csv
import json
from collections import Counter
from collections.abc import Mapping
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from pydantic import ValidationError

from onca import __version__
from onca.atomic import write_directory
from onca.compare.difference import DIFFERENCE_COLUMNS, difference_rows
from onca.compare.match import compare_pair
from onca.compare.model import Comparison, ComparisonFile, Pair, TumourRef
from onca.compare.tumourset import CompareError, TumourSet
from onca.genome import to_ucsc

RELATED_TEXT = "Declared related by the user; Onca has not tested this."
UNRELATED_TEXT = "Not declared related."
ALTERED = frozenset({"amplification", "deep_deletion"})
KIND_WORDS = {"wgd": "Whole-genome doubling", "arm": "Arms", "gene": "Genes", "region": "Regions"}
VERDICT_WORDS = {
    "shared": "shared",
    "only_in": "only in",
    "different": "different",
    "partly_overlapping": "partly overlapping",
    "shared_split": "shared, split differently",
    "not_comparable": "not comparable",
    "not_assessed": "not assessed",
}

_PAIR = {"a": "label of the first tumour of the pair", "b": "label of the second tumour of the pair"}
_CALLS = {
    "a_call": "call in a",
    "b_call": "call in b",
    "a_value": "measured value in a (full precision)",
    "b_value": "measured value in b (full precision)",
    "a_margin": "a's signed distance from its deciding cutoff",
    "b_margin": "b's signed distance from its deciding cutoff",
}
_VERDICT = {
    "verdict": "shared, only_in, different, partly_overlapping, shared_split, not_comparable "
    "or not_assessed",
    "only_in": "label of the tumour that has the call, for an only_in verdict",
    "confidence": "clear, or borderline when either call is near its cutoff or unstable; "
    "empty for not_comparable and not_assessed",
    "reason": "why the verdict is borderline, not comparable or not assessed",
}
TABLE_COLUMNS: dict[str, dict[str, str]] = {
    "arms": {**_PAIR, "arm": "chromosome arm", **_CALLS, **_VERDICT},
    "genes": {**_PAIR, "gene": "gene symbol (Onca panel)", **_CALLS, **_VERDICT},
    "regions": {
        **_PAIR,
        "region": "type and span of the matched regions",
        "a_regions": "a's region ids in this match, separated by ;",
        "b_regions": "b's region ids in this match, separated by ;",
        "a_where": "a's region coordinates",
        "b_where": "b's region coordinates",
        **_VERDICT,
    },
    "values": {
        **_PAIR,
        "key": "finding id",
        "title": "what was measured",
        "a_value": "value in a (full precision)",
        "b_value": "value in b (full precision)",
        "difference": "b_value - a_value; no same/different label is given",
        "note": "why a value or the difference is missing",
    },
    "difference": DIFFERENCE_COLUMNS,
}


def build_comparison(
    ts: TumourSet, params: Mapping[str, float], created_at: str | None = None
) -> ComparisonFile:
    overlap = params["compare.region_overlap"]
    return ComparisonFile(
        onca_version=__version__,
        created_at=created_at or datetime.now(UTC).isoformat(timespec="seconds"),
        related=ts.related,
        relationship=RELATED_TEXT if ts.related else UNRELATED_TEXT,
        baseline=ts.baseline,
        params=dict(params),
        tumours=[
            TumourRef(
                label=t.label,
                results=str(t.results_path),
                results_sha256=t.sha256,
                build=to_ucsc(t.results.build),
                onca_version=t.results.onca_version,
            )
            for t in ts.tumours
        ],
        pairs=[compare_pair(a, b, overlap) for a, b in ts.pairs()],
    )


def _call_row(p: Pair, c: Comparison, name: str) -> dict[str, Any]:
    return {
        "a": p.a,
        "b": p.b,
        name: c.key,
        "a_call": c.a.call,
        "b_call": c.b.call,
        "a_value": c.a.value,
        "b_value": c.b.value,
        "a_margin": c.a.margin,
        "b_margin": c.b.margin,
        "verdict": c.verdict,
        "only_in": c.only_in,
        "confidence": c.confidence,
        "reason": c.reason,
    }


def _region_row(p: Pair, c: Comparison) -> dict[str, Any]:
    return {
        "a": p.a,
        "b": p.b,
        "region": c.key,
        "a_regions": [i.removeprefix("region:") for i in c.a.finding_ids],
        "b_regions": [i.removeprefix("region:") for i in c.b.finding_ids],
        "a_where": c.a.display,
        "b_where": c.b.display,
        "verdict": c.verdict,
        "only_in": c.only_in,
        "confidence": c.confidence,
        "reason": c.reason,
    }


def comparison_tables(cf: ComparisonFile, ts: TumourSet) -> dict[str, list[dict[str, Any]]]:
    by_label = {t.label: t for t in ts.tumours}
    out: dict[str, list[dict[str, Any]]] = {name: [] for name in TABLE_COLUMNS}
    for p in cf.pairs:
        for c in p.comparisons:
            if c.kind == "arm":
                out["arms"].append(_call_row(p, c, "arm"))
            if c.kind == "gene":
                out["genes"].append(_call_row(p, c, "gene"))
            if c.kind == "region":
                out["regions"].append(_region_row(p, c))
        for v in p.values:
            out["values"].append(
                {
                    "a": p.a,
                    "b": p.b,
                    "key": v.key,
                    "title": v.title,
                    "a_value": v.a,
                    "b_value": v.b,
                    "difference": v.difference,
                    "note": v.note,
                }
            )
        out["difference"] += difference_rows(by_label[p.a], by_label[p.b])
    return out


def _counts(items: list[Comparison]) -> str:
    events = [c for c in items if c.event or c.verdict in ("not_comparable", "not_assessed")]
    tally = Counter((c.verdict, c.only_in, c.confidence) for c in events)
    parts: list[str] = []
    for verdict in VERDICT_WORDS:
        for (v, only_in, confidence), n in sorted(tally.items(), key=str):
            if v != verdict:
                continue
            word = VERDICT_WORDS[v] + (f" {only_in}" if only_in else "")
            parts.append(f"{n} {word}" + (f" ({confidence})" if confidence else ""))
    return ", ".join(parts) or "no events in either tumour"


def _line(c: Comparison) -> str:
    word = VERDICT_WORDS[c.verdict] + (f" {c.only_in}" if c.only_in else "")
    both = f"{c.a.label}: {c.a.display or 'not available'}; {c.b.label}: {c.b.display or 'not available'}"
    tail = f" [{c.confidence}]" if c.confidence else ""
    return f"  {c.title}: {word}{tail} ({both})" + (f" - {c.reason}" if c.reason else "")


def _pair_text(p: Pair, baseline: str | None) -> list[str]:
    mark = " (baseline)" if baseline == p.a else ""
    lines = [f"Comparison of {p.a}{mark} and {p.b}"]
    lines += [f"  Note: {c}" for c in p.caveats]
    for kind, heading in KIND_WORDS.items():
        items = [c for c in p.comparisons if c.kind == kind]
        if kind == "wgd":
            lines += [_line(c) for c in items]
            continue
        lines.append(f"{heading}: {_counts(items)}")
        if kind == "region":
            shown = items  # every region, shared or not
        elif kind == "gene":
            shown = [c for c in items if ALTERED & {c.a.call, c.b.call}]
        else:
            shown = [c for c in items if c.verdict != "shared"]
        lines += [_line(c) for c in shown]
    lines.append("Measured values (both shown with the difference; no same/different label):")
    for v in p.values:
        diff = "not available" if v.difference is None else f"{v.difference:+.4g}"
        note = f" ({v.note})" if v.note else ""
        lines.append(f"  {v.title}: {p.a} {v.a_display}; {p.b} {v.b_display}; difference {diff}{note}")
    return lines


def summary_text(cf: ComparisonFile) -> str:
    lines: list[str] = []
    for i, p in enumerate(cf.pairs):
        block = _pair_text(p, cf.baseline)
        if i == 0:
            block.insert(1, f"  {cf.relationship}")
        lines += block + [""]
    return "\n".join(lines).rstrip() + "\n"


def read_comparison(path: Path) -> ComparisonFile:
    try:
        return ComparisonFile.model_validate_json(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, ValidationError, ValueError) as exc:
        raise CompareError(
            f"Cannot read {path.name} as a comparison ({type(exc).__name__}). "
            "Re-run `onca compare` to write it again."
        ) from exc


def made_by_onca_compare(folder: Path) -> bool:
    try:
        read_comparison(folder / "comparison.json")
    except CompareError:
        return False
    return True


def _cell(value: Any) -> str:
    if value is None:
        return ""
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, float):
        return repr(value)
    if isinstance(value, list | tuple):
        return ";".join(str(v) for v in value)
    return str(value)


def write_comparison(
    cf: ComparisonFile, tables: Mapping[str, list[dict[str, Any]]], out: Path
) -> Path:
    if out.exists() and not (out.is_dir() and made_by_onca_compare(out)):
        raise CompareError(
            f"{out} exists and was not made by onca compare. Choose a new folder for --out."
        )

    def fill(tmp: Path) -> None:
        (tmp / "comparison.json").write_text(
            json.dumps(cf.model_dump(mode="json"), indent=2, ensure_ascii=False) + "\n",
            encoding="utf-8",
        )
        folder = tmp / "tables"
        folder.mkdir()
        for name, columns in TABLE_COLUMNS.items():
            with (folder / f"{name}.tsv").open("w", encoding="utf-8", newline="") as fh:
                writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
                writer.writerow(list(columns))
                for row in tables.get(name, []):
                    writer.writerow([_cell(row.get(k)) for k in columns])
        (folder / "columns.json").write_text(
            json.dumps(TABLE_COLUMNS, indent=2) + "\n", encoding="utf-8"
        )

    return write_directory(out, fill) / "comparison.json"
```

- [ ] **Step 4: Run to verify they pass**

Run: `pixi run pytest tests/compare/test_output.py -v`
Expected: all PASS.

- [ ] **Step 5: Write the failing CLI tests** (`tests/compare/test_cli.py`)

```python
from pathlib import Path

from typer.testing import CliRunner

from onca.cli import app
from onca.compare.output import read_comparison
from tests.compare.helpers import analysed

runner = CliRunner()


def test_compare_two_tumours(tmp_path: Path) -> None:
    p, m = analysed(tmp_path, "primary"), analysed(tmp_path, "met")
    out = tmp_path / "cmp"
    r = runner.invoke(
        app, ["compare", str(p), str(m), "--baseline", "primary", "--related", "--out", str(out)]
    )
    assert r.exit_code == 0, r.output
    assert "Comparison of primary (baseline) and met" in r.output
    assert f"onca plot {out / 'comparison.json'}" in r.output
    cf = read_comparison(out / "comparison.json")
    assert cf.baseline == "primary" and cf.related is True
    assert (out / "tables" / "regions.tsv").exists()


def test_compare_does_not_touch_the_tumour_folders(tmp_path: Path) -> None:
    p, m = analysed(tmp_path, "p"), analysed(tmp_path, "m")
    before = {f: f.read_bytes() for f in tmp_path.rglob("*") if f.is_file()}
    assert runner.invoke(app, ["compare", str(p), str(m), "--out", str(tmp_path / "cmp")]).exit_code == 0
    assert all(f.read_bytes() == data for f, data in before.items())


def test_labels_can_be_given_and_overlap_set(tmp_path: Path) -> None:
    p, m = analysed(tmp_path, "run1"), analysed(tmp_path, "run2")
    out = tmp_path / "cmp"
    r = runner.invoke(
        app,
        ["compare", f"before={p}", f"after={m}", "--out", str(out), "--set", "compare.region_overlap=0.8"],
    )
    assert r.exit_code == 0, r.output
    cf = read_comparison(out / "comparison.json")
    assert [t.label for t in cf.tumours] == ["before", "after"]
    assert cf.params == {"compare.region_overlap": 0.8}


def test_set_file(tmp_path: Path) -> None:
    analysed(tmp_path, "p")
    analysed(tmp_path, "m")
    f = tmp_path / "cmp.toml"
    f.write_text(
        'related = true\nbaseline = "primary"\n'
        '[[tumour]]\nlabel = "primary"\nresults = "p/results.json"\n'
        '[[tumour]]\nlabel = "met"\nresults = "m/results.json"\n',
        encoding="utf-8",
    )
    r = runner.invoke(app, ["compare", str(f), "--out", str(tmp_path / "cmp")])
    assert r.exit_code == 0, r.output
    assert "Declared related by the user" in r.output


def test_input_problems_exit_2_without_a_traceback(tmp_path: Path) -> None:
    p = analysed(tmp_path, "p")
    out = tmp_path / "cmp"
    for args in (
        ["compare", str(p), "--out", str(out)],
        ["compare", str(p), str(p), "--out", str(out)],
        ["compare", str(p), str(tmp_path / "nope" / "results.json"), "--out", str(out)],
        ["compare", f"a={p}", f"b={p}", "--baseline", "c", "--out", str(out)],
        ["compare", f"a={p}", f"b={p}", "--set", "compare.region_overlap=7", "--out", str(out)],
    ):
        r = runner.invoke(app, args)
        assert r.exit_code == 2, (args, r.output)
        assert "Traceback" not in r.output and r.output.startswith("Not compared:")
    assert not out.exists()


def test_the_same_results_under_two_labels_compares(tmp_path: Path) -> None:
    p = analysed(tmp_path, "p")
    r = runner.invoke(app, ["compare", f"x={p}", f"y={p}", "--out", str(tmp_path / "cmp")])
    assert r.exit_code == 0, r.output
    cf = read_comparison(tmp_path / "cmp" / "comparison.json")
    assert {c.verdict for c in cf.pairs[0].comparisons} <= {"shared", "not_assessed"}


def test_a_folder_onca_did_not_make_is_refused(tmp_path: Path) -> None:
    p, m = analysed(tmp_path, "p"), analysed(tmp_path, "m")
    mine = tmp_path / "mine"
    mine.mkdir()
    (mine / "notes.txt").write_text("x", encoding="utf-8")
    r = runner.invoke(app, ["compare", str(p), str(m), "--out", str(mine)])
    assert r.exit_code == 2 and "was not made by onca compare" in r.output
    assert (mine / "notes.txt").exists()
```

- [ ] **Step 6: Implement `src/onca/compare/cli.py`**

```python
"""CLI: `onca compare` (comparison spec §3). Local only; nothing here builds a model request."""

from __future__ import annotations

from pathlib import Path
from typing import Annotated

import typer

from onca.compare.output import build_comparison, comparison_tables, summary_text, write_comparison
from onca.compare.tumourset import CompareError, load_set_file, load_tumour_set, parse_specs
from onca.config import location_warnings
from onca.params import ParamError, parse_set, resolve_compare_params


def compare_command(
    tumours: Annotated[
        list[str],
        typer.Argument(
            help="Two or more results.json files (optionally label=path), or one tumour-set "
            ".toml file"
        ),
    ],
    out: Annotated[Path, typer.Option(help="Folder for comparison.json and its tables")],
    baseline: Annotated[
        str | None, typer.Option(help="Label of the tumour the others are compared with")
    ] = None,
    related: Annotated[
        bool, typer.Option("--related", help="Declare that the tumours come from one patient")
    ] = False,
    set_: Annotated[
        list[str] | None,
        typer.Option("--set", help="Comparison parameter, e.g. compare.region_overlap=0.6"),
    ] = None,
) -> None:
    """Compare two or more analysed tumours call by call."""
    for warning in location_warnings(out):
        typer.echo(f"WARNING: {warning}", err=True)
    try:
        params = resolve_compare_params(parse_set(set_ or []))
        if len(tumours) == 1 and tumours[0].lower().endswith(".toml"):
            specs, file_baseline, file_related = load_set_file(Path(tumours[0]))
            baseline = baseline or file_baseline
            related = related or file_related
        else:
            specs = parse_specs(tumours)
        ts = load_tumour_set(specs, baseline, related)
        cf = build_comparison(ts, params)
        path = write_comparison(cf, comparison_tables(cf, ts), out)
    except (CompareError, ParamError) as exc:
        typer.echo(f"Not compared: {exc}", err=True)
        raise typer.Exit(code=2) from exc
    except OSError as exc:
        typer.echo(f"Comparison not written: {exc}", err=True)
        raise typer.Exit(code=1) from exc
    typer.echo(summary_text(cf))
    typer.echo(f"Comparison written to {path}")
    typer.echo(f"Figures: onca plot {path}")
```

In `src/onca/cli.py` add `from onca.compare.cli import compare_command` with the other imports and `app.command("compare")(compare_command)` after the `plot` registration.

Note: `CliRunner` mixes stderr into `r.output` by default in this project's tests; if it does not, assert on `r.stderr` in `test_input_problems_exit_2_without_a_traceback` to match how `tests/figures/test_cli_plot.py` does it.

- [ ] **Step 7: Run to verify they pass**

Run: `pixi run pytest tests/compare/test_cli.py -v`
Expected: all PASS.

- [ ] **Step 8: Guard the output files** 

Append to `tests/test_forbidden_files.py`:

```python
def test_comparison_output_forbidden() -> None:
    paths = ["cmp/comparison.json", "out/tables/arms.tsv", "x/tables/difference.tsv",
             "x/tables/columns.json"]
    assert cff.find_forbidden(paths) == paths
    assert cff.find_forbidden(["docs/tables/arms.md", "docs/arms.tsv"]) == []


def test_gitignore_blocks_comparison_output() -> None:
    patterns = set((Path(__file__).parents[1] / ".gitignore").read_text().splitlines())
    assert "comparison.json" in patterns
```

In `scripts/check_forbidden_files.py` add `"comparison.json"` to `FORBIDDEN_SUFFIXES`, and add:

```python
COMPARISON_TABLES = frozenset(
    {"arms.tsv", "genes.tsv", "regions.tsv", "values.tsv", "difference.tsv", "columns.json"}
)


def _is_comparison_table(p: str) -> bool:
    parts = p.replace("\\", "/").lower().split("/")
    return len(parts) >= 2 and parts[-2] == "tables" and parts[-1] in COMPARISON_TABLES
```

and add `or _is_comparison_table(p)` to `find_forbidden`. In `.gitignore`, add the line `comparison.json` after `results.json`.

Run: `pixi run pytest tests/test_forbidden_files.py -v && pixi run check-files`
Expected: PASS, exit 0.

- [ ] **Step 9: Write the planted-change tests** (`tests/compare/test_planted.py`)

```python
"""A tumour against an edited copy of itself: the comparison must report exactly the planted
change. If one of these fails, find the cause; do not loosen the assertion."""

from pathlib import Path

from onca.annotation import arms
from onca.compare.match import compare_pair
from onca.compare.model import Pair
from onca.compare.tumourset import Tumour, load_tumour_set
from onca.genome import GenomeBuild, chromosome_length
from tests.compare.helpers import AMP, analysed, base_specs
from tests.helpers import SegmentSpec

B = GenomeBuild.GRCH38


def pair_of(tmp_path: Path, edited: list[SegmentSpec]) -> tuple[Pair, Tumour, Tumour]:
    ts = load_tumour_set(
        [("orig", analysed(tmp_path, "orig")), ("edit", analysed(tmp_path, "edit", edited))],
        "orig",
        True,
    )
    a, b = ts.pairs()[0]
    return compare_pair(a, b, 0.5), a, b


def changed(pair: Pair, kind: str) -> set[tuple[str, str, str | None]]:
    return {
        (c.key, c.verdict, c.only_in)
        for c in pair.comparisons
        if c.kind == kind and c.verdict != "shared"
    }


def replace_chromosome(chrom: str, new: list[SegmentSpec]) -> list[SegmentSpec]:
    return [s for s in base_specs() if s[0] != chrom] + new


def test_an_added_arm_loss_is_the_only_arm_change(tmp_path: Path) -> None:
    p17 = next(a for a in arms(B) if a.name == "17p")
    n = chromosome_length(B, "17")
    pair, _, edit = pair_of(
        tmp_path,
        replace_chromosome(
            "17", [("17", 1, p17.end, 1.0, 1.0, 0.0), ("17", p17.end + 1, n, 2.0, 1.0, 1.0)]
        ),
    )
    assert changed(pair, "arm") == {("17p", "only_in", "edit")}
    assert changed(pair, "wgd") == set() and changed(pair, "region") == set()
    on_17p = {
        str(r["symbol"])
        for r in edit.bundle.tables["genes"]
        if r["chromosome"] == "17" and int(float(r["end"])) <= p17.end
    }
    assert {key for key, _, _ in changed(pair, "gene")} <= on_17p


def test_a_removed_amplification_is_only_in_the_original(tmp_path: Path) -> None:
    n = chromosome_length(B, "11")
    pair, _, _ = pair_of(tmp_path, replace_chromosome("11", [("11", 1, n, 2.0, 1.0, 1.0)]))
    regions = changed(pair, "region")
    assert len(regions) == 1
    key, verdict, only_in = next(iter(regions))
    assert key.startswith("amplification-chr11:") and (verdict, only_in) == ("only_in", "orig")
    assert ("CCND1", "only_in", "orig") in changed(pair, "gene")
    assert changed(pair, "arm") == set() and changed(pair, "wgd") == set()


def amp_at(*pieces: tuple[int, int]) -> list[SegmentSpec]:
    """chr11 at two copies with the given stretches amplified to ten."""
    n = chromosome_length(B, "11")
    specs: list[SegmentSpec] = []
    cursor = 1
    for start, end in pieces:
        specs.append(("11", cursor, start - 1, 2.0, 1.0, 1.0))
        specs.append(("11", start, end, 10.0, 8.0, 2.0))
        cursor = end + 1
    specs.append(("11", cursor, n, 2.0, 1.0, 1.0))
    return specs


def test_a_shifted_region_is_still_shared(tmp_path: Path) -> None:
    pair, _, _ = pair_of(
        tmp_path, replace_chromosome("11", amp_at((AMP[1] + 300_000, AMP[2] + 300_000)))
    )
    assert changed(pair, "region") == set()  # 80% overlap each way


def test_a_split_region_is_shared_split(tmp_path: Path) -> None:
    pair, _, _ = pair_of(
        tmp_path,
        replace_chromosome("11", amp_at((AMP[1], AMP[1] + 299_999), (AMP[1] + 500_000, AMP[2]))),
    )
    regions = changed(pair, "region")
    assert {(v, o) for _, v, o in regions} == {("shared_split", None)}
    assert changed(pair, "gene") == set()  # CCND1 lies in the second piece


def test_a_barely_overlapping_region_is_partial(tmp_path: Path) -> None:
    pair, _, _ = pair_of(
        tmp_path, replace_chromosome("11", amp_at((AMP[2] - 499_999, AMP[2] + 1_500_000)))
    )
    assert {(v, o) for _, v, o in changed(pair, "region")} == {("partly_overlapping", None)}


def test_a_genome_doubling_changes_wgd_and_is_flagged(tmp_path: Path) -> None:
    doubled = [(c, s, e, t * 2, ma * 2, mi * 2) for c, s, e, t, ma, mi in base_specs()]  # type: ignore[operator]
    pair, _, _ = pair_of(tmp_path, doubled)
    assert changed(pair, "wgd") == {("wgd", "only_in", "edit")}
    assert changed(pair, "arm") == set() and changed(pair, "region") == set()
    assert any("baseline of 2 copies" in c for c in pair.caveats)
    assert any("Whole-genome doubling differs" in c for c in pair.caveats)


def test_swapping_the_tumours_mirrors_every_verdict(tmp_path: Path) -> None:
    n = chromosome_length(B, "11")
    ts = load_tumour_set(
        [
            ("x", analysed(tmp_path, "x")),
            ("y", analysed(tmp_path, "y", replace_chromosome("11", [("11", 1, n, 2.0, 1.0, 1.0)]))),
        ],
        None,
        False,
    )
    x, y = ts.tumours
    xy, yx = compare_pair(x, y, 0.5), compare_pair(y, x, 0.5)
    assert [(c.kind, c.key, c.verdict, c.only_in, c.confidence) for c in xy.comparisons] == [
        (c.kind, c.key, c.verdict, c.only_in, c.confidence) for c in yx.comparisons
    ]
    assert [(c.a.call, c.b.call) for c in xy.comparisons] == [
        (c.b.call, c.a.call) for c in yx.comparisons
    ]
    assert [v.difference for v in xy.values] == [
        None if v.difference is None else -v.difference for v in yx.values
    ]
```

- [ ] **Step 10: Run the planted-change tests**

Run: `pixi run pytest tests/compare/test_planted.py -v`
Expected: all PASS. A failure here is a finding about the comparison logic or about the synthetic profile; work out which, fix the cause, and say what it was in the task report.

- [ ] **Step 11: Check single-tumour output is untouched, then commit**

Run: `pixi run test`
Expected: all PASS (the suite includes the results-contract and byte-identity checks).

```bash
git add src/onca/compare/output.py src/onca/compare/cli.py src/onca/cli.py scripts/check_forbidden_files.py .gitignore tests/compare tests/test_forbidden_files.py
git commit -m "feat: onca compare writes comparison.json and tables; planted-change checks"
```

---

### Task 8: Share the figure writer

A behaviour-preserving refactor so comparison figures reuse the page, exports and manifest code.

**Files:**
- Modify: `src/onca/figures/render.py`, `src/onca/figures/charts.py`
- Test: existing `tests/figures/` (must stay green unchanged)

**Interfaces:**
- Consumes: existing `write_figures`, `copy_number_chart`.
- Produces:
  - `render.py`: `write_folder(folder: Path, specs: dict[str, dict[str, Any]], title: str, notes: str, source: Path, onca_version: str, opts: Options, formats: Sequence[str], extra: Mapping[str, object]) -> RenderReport`. `write_figures` keeps its signature and calls it.
  - `charts.py`: `cn_layer(t: D.FigureTables, opts: Options, *, interactive: bool = True) -> tuple[alt.LayerChart, alt.Scale]` returning the main copy-number layer (bands, segments, capped markers and text, reference lines, chromosome labels) and its x scale. `copy_number_chart` calls it.

- [ ] **Step 1: Record the current chart specifications**

Run this before changing anything, to compare afterwards:

```bash
pixi run python - <<'EOF'
import json, tempfile
from pathlib import Path
from onca.figures.data import figure_tables
from onca.figures.options import resolve_options
from onca.figures.render import build_charts
from tests.figures.helpers import figure_input, focal_profile
tmp = Path(tempfile.mkdtemp())
opts = resolve_options({}, {})
charts = build_charts(figure_tables(figure_input(tmp, focal_profile()), opts), opts)
Path("/tmp/onca-specs-before.json").write_text(json.dumps({k: c.to_dict() for k, c in charts.items()}, sort_keys=True))
EOF
```

- [ ] **Step 2: Extract `cn_layer` in `charts.py`**

Move the lines of `copy_number_chart` from `cap = _f(opts, "fig.cn_cap")` through the construction of `main` into:

```python
def cn_layer(
    t: D.FigureTables, opts: Options, *, interactive: bool = True
) -> tuple[alt.LayerChart, alt.Scale]:
    """The copy-number track of one tumour and its x scale. `interactive` adds mouse pan and
    zoom; stacked comparison rows leave it off (comparison spec §12)."""
```

with the body unchanged except: build `zoom` and call `.add_params(zoom)` only when `interactive`, and `return main, xscale`. `copy_number_chart` then starts with `main, xscale = cn_layer(t, opts)` and `segs = t.segments`, and continues from `h = t.header` exactly as before.

- [ ] **Step 3: Extract `write_folder` in `render.py`**

```python
def write_folder(
    folder: Path,
    specs: dict[str, dict[str, Any]],
    title: str,
    notes: str,
    source: Path,
    onca_version: str,
    opts: Options,
    formats: Sequence[str],
    extra: Mapping[str, object],
) -> RenderReport:
    """Write one figures folder atomically: the offline page, each chart's specification and
    exports, notes.txt and the figures.json manifest (which marks the folder as Onca's)."""
    unknown = [f for f in formats if f not in FORMATS]
    if unknown:
        raise ValueError(
            f"Unknown figure format {unknown[0]!r}. Choose from: {', '.join(FORMATS)}."
        )
    check_replaceable(folder)
    written: list[str] = []
    failed: list[str] = []
    scale = float(opts["fig.png_scale"])  # type: ignore[arg-type]

    def fill(tmp: Path) -> None:
        written.clear()
        failed.clear()

        def put(name: str, payload: str | bytes) -> None:
            path = tmp / name
            try:
                if isinstance(payload, bytes):
                    path.write_bytes(payload)
                else:
                    path.write_text(payload, encoding="utf-8")
            except BaseException:
                path.unlink(missing_ok=True)  # never leave a half-written, unlisted file
                raise
            written.append(name)

        put("index.html", html_page(specs, title))
        for name, spec in specs.items():
            put(f"{name}.vl.json", json.dumps(spec, indent=2) + "\n")
            for fmt in formats:
                try:
                    if fmt == "svg":
                        put(f"{name}.svg", vlc.vegalite_to_svg(spec))
                    elif fmt == "png":
                        put(f"{name}.png", vlc.vegalite_to_png(spec, scale=scale))
                    elif fmt == "pdf":
                        put(f"{name}.pdf", vlc.vegalite_to_pdf(spec))
                except (ValueError, RuntimeError, OSError) as exc:
                    failed.append(f"{name}.{fmt}: {exc}")
        put("notes.txt", notes)
        manifest = {
            "schema_version": "1",
            "onca_version": onca_version,
            "created_at": datetime.now(UTC).isoformat(timespec="seconds"),
            "results_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
            "options": {k: list(v) if isinstance(v, tuple) else v for k, v in opts.items()},
            **extra,
            "files": sorted([*written, "figures.json"]),
            "failed": failed,
        }
        (tmp / "figures.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    folder = write_directory(folder, fill)
    return RenderReport(folder, sorted([*written, "figures.json"]), list(failed))


def write_figures(
    t: D.FigureTables,
    opts: Options,
    results_path: Path,
    formats: Sequence[str],
) -> RenderReport:
    charts = build_charts(t, opts)
    return write_folder(
        results_path.parent / "figures",
        {name: chart.to_dict() for name, chart in charts.items()},
        f"Onca figures - {t.header['sample']}",
        _notes(t, opts),
        results_path,
        t.header["onca_version"],
        opts,
        formats,
        {"zoom": t.window.title if t.window else None},
    )
```

Add `Mapping` to the `collections.abc` import. Note the order of validation changes slightly (format check now before `build_charts`); the existing test for an unknown format must still pass.

- [ ] **Step 4: Confirm nothing changed**

```bash
pixi run python - <<'EOF'
import json, tempfile
from pathlib import Path
from onca.figures.data import figure_tables
from onca.figures.options import resolve_options
from onca.figures.render import build_charts
from tests.figures.helpers import figure_input, focal_profile
tmp = Path(tempfile.mkdtemp())
opts = resolve_options({}, {})
charts = build_charts(figure_tables(figure_input(tmp, focal_profile()), opts), opts)
after = json.dumps({k: c.to_dict() for k, c in charts.items()}, sort_keys=True)
assert after == Path("/tmp/onca-specs-before.json").read_text(), "chart specifications changed"
print("identical")
EOF
pixi run pytest tests/figures -v
```

Expected: `identical`, and every figures test PASS with no test edited.

- [ ] **Step 5: Commit**

```bash
git add src/onca/figures/render.py src/onca/figures/charts.py
git commit -m "refactor: share the figure folder writer and the copy-number layer"
```

---

### Task 9: Comparison figure data

**Files:**
- Create: `src/onca/figures/compare_data.py`
- Modify: `src/onca/figures/data.py` (`FigureErrorKind`), `src/onca/figures/options.py`, `src/onca/figures/theme.py`
- Test: `tests/figures/test_compare_data.py`, `tests/figures/test_options.py` (append)

**Interfaces:**
- Consumes: `read_comparison`, `ComparisonFile`, `CompareError`, `difference_rows`-shaped rows from `tables/difference.tsv`, `load_figure_input`, `figure_tables`, `FigureInput`, `FigureTables`, `FigureError`, `Gap`, `genome_axis`.
- Produces:
  - `options.py`/`theme.py`: option `fig.max_tumours` (integer, 2 to 12, default 6).
  - `data.py`: `FigureErrorKind` gains `"comparison"`, `"stale"` and `"cap"`.
  - `compare_data.py`: `is_comparison(path: Path) -> bool`; `ComparisonInput(file: ComparisonFile, path: Path, tumours: tuple[tuple[str, FigureInput], ...])`; `load_comparison_input(path: Path, opts: Options) -> ComparisonInput` (raises `FigureError`); `comparison_chromosome(text: str) -> str` (parses `chr11`; raises `FigureError("zoom", ...)` for `region:`); `ComparisonTables` dataclass with fields `build`, `chromosomes: tuple[str, ...]`, `labels: tuple[str, ...]`, `baseline: str | None`, `relationship: str`, `onca_version: str`, `caveats: list[str]`, `per_tumour: dict[str, FigureTables]`, `arms: list[dict[str, Any]]`, `regions: list[dict[str, Any]]`, `genes: list[dict[str, Any]]`, `difference: dict[str, list[dict[str, Any]]]` (keyed by `"<a> vs <b>"`); `comparison_tables(inp: ComparisonInput, opts: Options) -> ComparisonTables`.

Row shapes:
- `arms`: `{"label", "arm", "chromosome", "call", "borderline": bool, "differs": bool, "tooltip"}`. `differs` is True when any comparison of that arm involving this tumour has verdict `only_in` or `different`.
- `regions`: `{"label", "region_id", "type", "x", "x2", "verdict", "match", "tooltip"}`. `verdict` is this region's verdict in the first pair it appears in; `match` is the comparison key.
- `genes`: `{"label", "symbol", "x", "state", "verdict", "tooltip"}` for genes amplified or deep-deleted in at least one tumour of a pair.
- `difference[...]`: `{"x", "x2", "difference", "sign": "higher"|"lower"|"equal", "where", "text"}`; rows whose difference is missing are dropped.

- [ ] **Step 1: Write the failing tests** (`tests/figures/test_compare_data.py`)

```python
import shutil
from pathlib import Path

import pytest

from onca.compare.output import build_comparison, comparison_tables as tables_of, write_comparison
from onca.compare.tumourset import load_tumour_set
from onca.figures.compare_data import (
    comparison_chromosome,
    comparison_tables,
    is_comparison,
    load_comparison_input,
)
from onca.figures.data import FigureError
from onca.figures.options import resolve_options
from onca.genome import GenomeBuild, chromosome_length
from tests.compare.helpers import analysed, base_specs

OPTS = resolve_options({}, {})


def written(tmp_path: Path, specs_by_label: dict[str, object], baseline: str | None = None) -> Path:
    paths = [(label, analysed(tmp_path, label, specs)) for label, specs in specs_by_label.items()]  # type: ignore[arg-type]
    ts = load_tumour_set(paths, baseline, True)
    cf = build_comparison(ts, {"compare.region_overlap": 0.5})
    return write_comparison(cf, tables_of(cf, ts), tmp_path / "cmp")


def no_amp() -> list[object]:
    n = chromosome_length(GenomeBuild.GRCH38, "11")
    return [s for s in base_specs() if s[0] != "11"] + [("11", 1, n, 2.0, 1.0, 1.0)]


def test_detects_a_comparison_file(tmp_path: Path) -> None:
    path = written(tmp_path, {"p": None, "m": None})
    assert is_comparison(path)
    assert not is_comparison(tmp_path / "p" / "results.json")
    bad = tmp_path / "bad.json"
    bad.write_text("{", encoding="utf-8")
    assert not is_comparison(bad)


def test_tables_stack_one_set_per_tumour(tmp_path: Path) -> None:
    path = written(tmp_path, {"p": None, "m": no_amp()}, baseline="p")
    t = comparison_tables(load_comparison_input(path, OPTS), OPTS)
    assert t.labels == ("p", "m") and t.baseline == "p"
    assert set(t.per_tumour) == {"p", "m"}
    assert {r["label"] for r in t.arms} == {"p", "m"}
    assert not any(r["differs"] for r in t.arms)
    region = next(r for r in t.regions if r["type"] == "amplification")
    assert (region["label"], region["verdict"]) == ("p", "only_in")
    assert "only in p" in region["tooltip"]
    ccnd1 = [g for g in t.genes if g["symbol"] == "CCND1"]
    assert {g["label"] for g in ccnd1} == {"p", "m"} and {g["verdict"] for g in ccnd1} == {"only_in"}
    diff = t.difference["p vs m"]
    assert [d for d in diff if d["sign"] == "lower"] and all(d["difference"] is not None for d in diff)
    assert any("segmented separately" in c for c in t.caveats)


def test_a_moved_tumour_is_reported_plainly(tmp_path: Path) -> None:
    path = written(tmp_path, {"p": None, "m": None})
    shutil.rmtree(tmp_path / "m")
    with pytest.raises(FigureError) as e:
        load_comparison_input(path, OPTS)
    assert e.value.kind == "stale" and "m" in str(e.value) and "onca compare" in str(e.value)


def test_changed_results_are_refused(tmp_path: Path) -> None:
    path = written(tmp_path, {"p": None, "m": None})
    analysed(tmp_path, "m", no_amp())  # re-analysed after the comparison was made
    with pytest.raises(FigureError) as e:
        load_comparison_input(path, OPTS)
    assert e.value.kind == "stale" and "re-run `onca compare`" in str(e.value)


def test_too_many_tumours_for_a_stacked_figure(tmp_path: Path) -> None:
    path = written(tmp_path, {"a": None, "b": None, "c": None})
    with pytest.raises(FigureError) as e:
        load_comparison_input(path, resolve_options({}, {"fig.max_tumours": "2"}))
    assert e.value.kind == "cap" and "3 tumours" in str(e.value) and "fig.max_tumours" in str(e.value)


def test_zoom_takes_a_chromosome_only() -> None:
    assert comparison_chromosome("chr11") == "11"
    assert comparison_chromosome("x") == "X"
    with pytest.raises(FigureError, match="belongs to one tumour"):
        comparison_chromosome("region:amplification-11-69000001")
    with pytest.raises(FigureError, match="chr"):
        comparison_chromosome("chr99")


def test_two_tumours_with_no_regions_give_empty_tables(tmp_path: Path) -> None:
    flat = [s for s in base_specs() if s[0] not in ("9", "11")] + [
        (c, 1, chromosome_length(GenomeBuild.GRCH38, c), 2.0, 1.0, 1.0) for c in ("9", "11")
    ]
    path = written(tmp_path, {"x": flat, "y": flat})
    t = comparison_tables(load_comparison_input(path, OPTS), OPTS)
    assert t.regions == [] and t.genes == []
```

Append to `tests/figures/test_options.py`:

```python
def test_max_tumours_option() -> None:
    assert resolve_options({}, {})["fig.max_tumours"] == 6
    assert resolve_options({}, {"fig.max_tumours": "3"})["fig.max_tumours"] == 3
    with pytest.raises(OptionError, match="between 2 and 12"):
        resolve_options({}, {"fig.max_tumours": "1"})
```

(Import `OptionError`, `resolve_options` and `pytest` there if the file does not already.)

- [ ] **Step 2: Run to verify they fail**

Run: `pixi run pytest tests/figures/test_compare_data.py tests/figures/test_options.py -v`
Expected: FAIL (`ModuleNotFoundError`, and `KeyError: 'fig.max_tumours'`).

- [ ] **Step 3: Add the option and the error kinds**

In `theme.py` `DEFAULTS`, add `"fig.max_tumours": 6,` after `"fig.png_scale"`. In `options.py` `OPTIONS`, add after `fig.png_scale`:

```python
        _o(
            "fig.max_tumours",
            "integer",
            "most tumours drawn in a stacked comparison figure",
            minimum=2,
            maximum=12,
        ),
```

In `data.py`, change the literal to:

```python
FigureErrorKind = Literal[
    "missing", "mismatch", "damaged", "results", "zoom", "folder", "comparison", "stale", "cap"
]
```

- [ ] **Step 4: Implement `src/onca/figures/compare_data.py`**

```python
"""Figure data for a comparison: each tumour's own tables stacked, plus the verdicts from
comparison.json (comparison spec §6). No plotting library is imported here."""

from __future__ import annotations

import csv
import hashlib
import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from onca.compare.model import Comparison, ComparisonFile
from onca.compare.output import VERDICT_WORDS, read_comparison
from onca.compare.tumourset import CompareError
from onca.figures.data import (
    FigureError,
    FigureInput,
    FigureTables,
    Gap,
    figure_tables,
    genome_axis,
    load_figure_input,
)
from onca.figures.options import PLOTTABLE, Options
from onca.genome import GenomeBuild
from onca.precision import display

RERUN = "Re-run `onca compare` to make the comparison again."
ALTERED = frozenset({"amplification", "deep_deletion"})
DIFFERING = frozenset({"only_in", "different"})


def is_comparison(path: Path) -> bool:
    """True when the file is a comparison.json rather than a tumour's results.json."""
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, ValueError):
        return False
    return isinstance(data, dict) and data.get("kind") == "onca-comparison"


@dataclass(frozen=True)
class ComparisonInput:
    file: ComparisonFile
    path: Path
    tumours: tuple[tuple[str, FigureInput], ...]


def load_comparison_input(path: Path, opts: Options) -> ComparisonInput:
    try:
        cf = read_comparison(path)
    except CompareError as exc:
        raise FigureError("comparison", str(exc)) from exc
    limit = int(opts["fig.max_tumours"])  # type: ignore[call-overload]
    if len(cf.tumours) > limit:
        raise FigureError(
            "cap",
            f"This comparison has {len(cf.tumours)} tumours and stacked figures draw at most "
            f"{limit} (fig.max_tumours, up to 12). The tables in {path.parent / 'tables'} "
            "hold every tumour.",
        )
    loaded: list[tuple[str, FigureInput]] = []
    for ref in cf.tumours:
        results = Path(ref.results)
        try:
            digest = hashlib.sha256(results.read_bytes()).hexdigest()
        except OSError as exc:
            raise FigureError(
                "stale",
                f"{ref.label}: its results file is no longer at {results} "
                f"({exc.strerror or exc}). {RERUN}",
            ) from exc
        if digest != ref.results_sha256:
            raise FigureError(
                "stale",
                f"{ref.label}: {results} has changed since the comparison was made; "
                "re-run `onca compare`.",
            )
        try:
            loaded.append((ref.label, load_figure_input(results)))
        except FigureError as exc:
            raise FigureError(exc.kind, f"{ref.label}: {exc}") from exc
    return ComparisonInput(cf, path, tuple(loaded))


def comparison_chromosome(text: str) -> str:
    """`--zoom` for a comparison: one chromosome, drawn for every tumour."""
    word = text.strip()
    if word.lower().startswith("region"):
        raise FigureError(
            "zoom",
            "A region id belongs to one tumour, so a comparison cannot zoom on it. "
            "Use --zoom chr<N> (e.g. chr11).",
        )
    name = word[3:] if word.lower().startswith("chr") else word
    name = name.upper()
    if name not in PLOTTABLE:
        raise FigureError("zoom", f"chr{name} cannot be drawn. Use --zoom chr1 to chr22 or chrX.")
    return name


@dataclass(frozen=True)
class ComparisonTables:
    build: GenomeBuild
    chromosomes: tuple[str, ...]
    labels: tuple[str, ...]
    baseline: str | None
    relationship: str
    onca_version: str
    caveats: list[str]
    per_tumour: dict[str, FigureTables]
    arms: list[dict[str, Any]]
    regions: list[dict[str, Any]]
    genes: list[dict[str, Any]]
    difference: dict[str, list[dict[str, Any]]]


def _verdict_text(c: Comparison) -> str:
    word = VERDICT_WORDS[c.verdict] + (f" {c.only_in}" if c.only_in else "")
    return word + (f", {c.confidence}" if c.confidence else "")


def _arm_rows(cf: ComparisonFile, per: dict[str, FigureTables]) -> list[dict[str, Any]]:
    differs: set[tuple[str, str]] = set()
    notes: dict[tuple[str, str], list[str]] = {}
    for p in cf.pairs:
        for c in p.comparisons:
            if c.kind != "arm":
                continue
            for label, other in ((p.a, p.b), (p.b, p.a)):
                notes.setdefault((label, c.key), []).append(f"with {other}: {_verdict_text(c)}")
                if c.verdict in DIFFERING:
                    differs.add((label, c.key))
    rows: list[dict[str, Any]] = []
    for label, t in per.items():
        if isinstance(t.arms, Gap):
            continue
        for r in t.arms:
            key = (label, str(r["arm"]))
            rows.append(
                {
                    "label": label,
                    "arm": r["arm"],
                    "chromosome": r["chromosome"],
                    "call": r["call"],
                    "borderline": bool(r["borderline"]),
                    "differs": key in differs,
                    "tooltip": f"{label} - {r['tooltip']}"
                    + "".join(f"; {n}" for n in notes.get(key, [])),
                }
            )
    return rows


def _region_rows(cf: ComparisonFile, per: dict[str, FigureTables]) -> list[dict[str, Any]]:
    verdict: dict[tuple[str, str], tuple[str, str, str]] = {}
    for p in cf.pairs:
        for c in p.comparisons:
            if c.kind != "region":
                continue
            for side in (c.a, c.b):
                for fid in side.finding_ids:
                    verdict.setdefault(
                        (side.label, fid.removeprefix("region:")),
                        (c.verdict, c.key, f"{p.a} and {p.b}: {_verdict_text(c)}"),
                    )
    rows: list[dict[str, Any]] = []
    for label, t in per.items():
        if isinstance(t.regions, Gap):
            continue
        for r in t.regions:
            v, match, text = verdict.get(
                (label, str(r["region_id"])), ("not_assessed", "", "not compared")
            )
            rows.append(
                {
                    "label": label,
                    "region_id": r["region_id"],
                    "type": r["type"],
                    "x": r["x"],
                    "x2": r["x2"],
                    "verdict": v,
                    "match": match,
                    "tooltip": f"{label} - {r['title']}; {text}",
                }
            )
    return rows


def _gene_rows(
    cf: ComparisonFile, inputs: dict[str, FigureInput], chromosomes: tuple[str, ...]
) -> list[dict[str, Any]]:
    build = next(iter(inputs.values())).results.build
    axis = {a.chromosome: a for a in genome_axis(build, chromosomes)}
    rows: list[dict[str, Any]] = []
    seen: set[tuple[str, str]] = set()
    for p in cf.pairs:
        for c in p.comparisons:
            if c.kind != "gene" or not ALTERED & {c.a.call, c.b.call}:
                continue
            for side in (c.a, c.b):
                if (side.label, c.key) in seen:
                    continue
                seen.add((side.label, c.key))
                row = next(
                    (
                        g
                        for g in inputs[side.label].bundle.tables.get("genes", [])
                        if str(g["symbol"]) == c.key
                    ),
                    None,
                )
                a = axis.get(str(row["chromosome"])) if row else None
                if row is None or a is None:
                    continue
                mid = (int(float(row["start"])) + int(float(row["end"]))) // 2
                rows.append(
                    {
                        "label": side.label,
                        "symbol": c.key,
                        "x": a.offset + mid,
                        "state": side.call,
                        "verdict": c.verdict,
                        "tooltip": f"{side.label} - {c.key}: "
                        f"{(side.call or 'no call').replace('_', ' ')}, {side.display}; "
                        f"{p.a} and {p.b}: {_verdict_text(c)}",
                    }
                )
    return rows


def _difference_rows(
    path: Path, build: GenomeBuild, chromosomes: tuple[str, ...]
) -> dict[str, list[dict[str, Any]]]:
    axis = {a.chromosome: a for a in genome_axis(build, chromosomes)}
    out: dict[str, list[dict[str, Any]]] = {}
    try:
        with (path.parent / "tables" / "difference.tsv").open(encoding="utf-8", newline="") as fh:
            raw = list(csv.DictReader(fh, delimiter="\t"))
    except (OSError, csv.Error, UnicodeDecodeError) as exc:
        raise FigureError(
            "comparison", f"Cannot read the comparison's difference table ({exc}). {RERUN}"
        ) from exc
    try:
        for r in raw:
            a = axis.get(r["chromosome"])
            if a is None or r["difference"] == "":
                continue
            start, end, diff = int(r["start"]), int(r["end"]), float(r["difference"])
            where = f"chr{r['chromosome']}:{display('coordinate', start)}-{display('coordinate', end)}"
            out.setdefault(f"{r['a']} vs {r['b']}", []).append(
                {
                    "x": a.offset + start - 1,
                    "x2": a.offset + end,
                    "difference": diff,
                    "sign": "higher" if diff > 0 else "lower" if diff < 0 else "equal",
                    "where": where,
                    "text": f"{r['b']} is {abs(diff):g} copies "
                    f"{'higher' if diff > 0 else 'lower'} than {r['a']}, each relative to its "
                    "own baseline"
                    if diff
                    else f"{r['a']} and {r['b']} are equal relative to their baselines",
                }
            )
    except (KeyError, ValueError) as exc:
        raise FigureError(
            "comparison", f"The comparison's difference table looks damaged ({exc}). {RERUN}"
        ) from exc
    return out


def comparison_tables(inp: ComparisonInput, opts: Options) -> ComparisonTables:
    chroms = opts["fig.chromosomes"]
    assert isinstance(chroms, tuple)
    per = {label: figure_tables(fi, opts) for label, fi in inp.tumours}
    inputs = dict(inp.tumours)
    build = inp.tumours[0][1].results.build
    caveats: list[str] = []
    for p in inp.file.pairs:
        for c in p.caveats:
            if c not in caveats:
                caveats.append(c)
    return ComparisonTables(
        build=build,
        chromosomes=chroms,
        labels=tuple(label for label, _ in inp.tumours),
        baseline=inp.file.baseline,
        relationship=inp.file.relationship,
        onca_version=inp.file.onca_version,
        caveats=caveats,
        per_tumour=per,
        arms=_arm_rows(inp.file, per),
        regions=_region_rows(inp.file, per),
        genes=_gene_rows(inp.file, inputs, chroms),
        # Without a baseline the track is drawn only for exactly two tumours (spec §6).
        difference=_difference_rows(inp.path, build, chroms)
        if inp.file.baseline is not None or len(inp.tumours) == 2
        else {},
    )
```

- [ ] **Step 5: Run to verify they pass**

Run: `pixi run pytest tests/figures -v`
Expected: all PASS. `tests/figures/test_options.py` has a test asserting `set(OPTIONS) == set(DEFAULTS)`; it must still hold.

- [ ] **Step 6: Commit**

```bash
git add src/onca/figures tests/figures
git commit -m "feat: comparison figure data with stale-results and tumour-cap checks"
```

---

### Task 10: The four comparison figures and `onca plot`

**Files:**
- Create: `src/onca/figures/compare_charts.py`
- Modify: `src/onca/figures/render.py`, `src/onca/figures/cli.py`, `src/onca/figures/theme.py`
- Test: `tests/figures/test_compare_charts.py`, `tests/figures/test_cli_plot.py` (append)

**Interfaces:**
- Consumes: `ComparisonTables`, `cn_layer`, `write_folder`, `C._inline`, `C._f`, `C._axis_layers`, `C._label_expr`, `C.class_scale`, `C.gap_chart`, `is_comparison`, `load_comparison_input`, `comparison_chromosome`, `comparison_tables`.
- Produces:
  - `compare_charts.py`: `DIFFERENCE_TITLE = "Difference track (visual aid, not a finding, not validated)"`; `NO_REGIONS_EITHER = "No amplified or deep-deleted regions were called in any tumour"`; `stacked_copy_number_chart(t, opts)`, `arm_comparison_chart(t, opts)`, `regions_comparison_chart(t, opts)`, `difference_chart(t, opts)` (each `-> Chart`); `build_comparison_charts(t: ComparisonTables, opts: Options) -> dict[str, Chart]` with keys `fig1`..`fig4` (`fig4` omitted when `t.difference` is empty).
  - `render.py`: `write_comparison_figures(t: ComparisonTables, opts: Options, comparison_path: Path, formats: Sequence[str]) -> RenderReport`, writing `comparison_path.parent / "figures"`.
  - `cli.py`: `plot_command` branches to the comparison path when `is_comparison(results_path)`.

- [ ] **Step 1: Write the failing chart tests** (`tests/figures/test_compare_charts.py`)

```python
import json
from pathlib import Path

import vl_convert as vlc

from onca.figures.compare_charts import (
    DIFFERENCE_TITLE,
    NO_REGIONS_EITHER,
    build_comparison_charts,
)
from onca.figures.compare_data import comparison_tables, load_comparison_input
from onca.figures.options import resolve_options
from onca.figures.render import write_comparison_figures
from tests.figures.test_compare_data import no_amp, written

OPTS = resolve_options({}, {})


def specs(tmp_path: Path, tumours: dict[str, object], baseline: str | None = "p") -> dict[str, dict]:  # type: ignore[type-arg]
    path = written(tmp_path, tumours, baseline)
    t = comparison_tables(load_comparison_input(path, OPTS), OPTS)
    return {k: c.to_dict() for k, c in build_comparison_charts(t, OPTS).items()}


def text_of(spec: dict) -> str:  # type: ignore[type-arg]
    return json.dumps(spec)


def test_four_figures_that_render(tmp_path: Path) -> None:
    s = specs(tmp_path, {"p": None, "m": no_amp()})
    assert sorted(s) == ["fig1", "fig2", "fig3", "fig4"]
    for spec in s.values():
        svg = vlc.vegalite_to_svg(spec)
        assert svg.lstrip().startswith("<svg") and len(svg) > 1000


def test_stacked_figure_has_one_row_per_tumour_named_by_label(tmp_path: Path) -> None:
    s = specs(tmp_path, {"p": None, "m": no_amp()})
    rows = s["fig1"]["vconcat"]
    assert [r["title"]["text"] for r in rows] == ["p (baseline)", "m"]
    assert "zoom_x" not in text_of(s["fig1"])  # stacked rows do not pan or zoom


def test_every_figure_carries_the_caveats_and_relationship(tmp_path: Path) -> None:
    for spec in specs(tmp_path, {"p": None, "m": no_amp()}).values():
        text = text_of(spec)
        assert "Declared related by the user" in text
        assert "segmented separately" in text
        assert "acquired" not in text.lower()


def test_difference_track_says_it_is_not_a_finding(tmp_path: Path) -> None:
    s = specs(tmp_path, {"p": None, "m": no_amp()})
    assert DIFFERENCE_TITLE in text_of(s["fig4"])
    assert "visual aid, not a finding, not validated" in DIFFERENCE_TITLE
    assert "each relative to its own baseline" in text_of(s["fig4"])


def test_difference_track_needs_a_baseline_or_exactly_two(tmp_path: Path) -> None:
    three = {"a": None, "b": None, "c": no_amp()}
    assert "fig4" not in specs(tmp_path / "x", three, baseline=None)
    with_base = specs(tmp_path / "y", three, baseline="a")
    assert len(with_base["fig4"]["vconcat"]) == 2
    assert "fig4" in specs(tmp_path / "z", {"a": None, "b": None}, baseline=None)


def test_arm_figure_marks_borderline_and_differing(tmp_path: Path) -> None:
    text = text_of(specs(tmp_path, {"p": None, "m": no_amp()})["fig2"])
    assert "datum.borderline" in text and "datum.differs" in text


def test_regions_figure_says_when_there_are_none(tmp_path: Path) -> None:
    from onca.genome import GenomeBuild, chromosome_length
    from tests.compare.helpers import base_specs

    flat = [s for s in base_specs() if s[0] not in ("9", "11")] + [
        (c, 1, chromosome_length(GenomeBuild.GRCH38, c), 2.0, 1.0, 1.0) for c in ("9", "11")
    ]
    s = specs(tmp_path, {"p": flat, "m": flat})
    assert NO_REGIONS_EITHER in text_of(s["fig3"])
    vlc.vegalite_to_svg(s["fig3"])


def test_figures_folder_is_written_next_to_the_comparison(tmp_path: Path) -> None:
    path = written(tmp_path, {"p": None, "m": no_amp()}, "p")
    t = comparison_tables(load_comparison_input(path, OPTS), OPTS)
    report = write_comparison_figures(t, OPTS, path, ("svg",))
    assert report.folder == path.parent / "figures" and not report.failed
    names = {f.name for f in report.folder.iterdir()}
    assert {"index.html", "figures.json", "notes.txt", "fig1.svg", "fig4.vl.json"} <= names
    page = (report.folder / "index.html").read_text(encoding="utf-8")
    assert "http://" not in page.split("<script>")[0] and "https://" not in page.split("<script>")[0]
    notes = (report.folder / "notes.txt").read_text(encoding="utf-8")
    assert "only in p" in notes and "segmented separately" in notes
    manifest = json.loads((report.folder / "figures.json").read_text(encoding="utf-8"))
    assert manifest["comparison"] == ["p", "m"]
```

- [ ] **Step 2: Run to verify they fail**

Run: `pixi run pytest tests/figures/test_compare_charts.py -v`
Expected: FAIL with `ModuleNotFoundError`.

- [ ] **Step 3: Implement `src/onca/figures/compare_charts.py`**

Add to `theme.py`:

```python
COMPARE_ROW_RATIO = 0.6  # height of each stacked tumour row as a share of fig.height
DIFFERS_MARKER_SHAPE = "circle"
DIFFERS_MARKER_SIZE = 18.0
DIFFERS_MARKER_COLOUR = "black"
REGION_ROW_HEIGHT = 34.0  # one tumour's row in the regions comparison
ONLY_IN_STROKE = "black"
ONLY_IN_STROKE_WIDTH = 2.0
PARTIAL_DASH = [3, 2]
```

```python
"""The four comparison figures (comparison spec §6, §12). No data logic here: tables come
from onca.figures.compare_data, constants from theme.py or the user's options."""

from __future__ import annotations

import altair as alt

from onca.figures import charts as C
from onca.figures import theme as T
from onca.figures.compare_data import ComparisonTables
from onca.figures.data import STATE_WORDS, Gap
from onca.figures.options import Options

Chart = alt.TopLevelMixin
DIFFERENCE_TITLE = "Difference track (visual aid, not a finding, not validated)"
NO_REGIONS_EITHER = "No amplified or deep-deleted regions were called in any tumour"
ARM_DIFFERS_NOTE = "Dot: this arm's call is not shared with a compared tumour"
REGION_STYLE_NOTE = (
    "Filled: shared; dashed outline: partly overlapping or split differently; "
    "solid outline: only in that tumour"
)
DIFFERENCE_NOTE = (
    "Copy number of the second tumour minus the first, each relative to its own baseline, "
    "so a genome doubling alone shows no difference"
)


def _row_name(t: ComparisonTables, label: str) -> str:
    return f"{label} (baseline)" if label == t.baseline else label


def _title(t: ComparisonTables, opts: Options, default: str, extra: list[str]) -> alt.TitleParams:
    custom = str(opts["fig.title"])
    build = next(iter(t.per_tumour.values())).header["build"]
    sub = [
        *extra,
        t.relationship,
        *t.caveats,
        f"{', '.join(_row_name(t, x) for x in t.labels)}; {build}, Onca {t.onca_version}",
    ]
    return alt.TitleParams(
        text=f"{custom}: {default}" if custom else default,
        subtitle=sub,
        anchor="start",
        font=T.FONT,
        fontSize=C._f(opts, "fig.font_size") + T.TITLE_FONT_EXTRA,
    )


def stacked_copy_number_chart(t: ComparisonTables, opts: Options) -> Chart:
    height = C._f(opts, "fig.height") * T.COMPARE_ROW_RATIO
    rows = []
    for label in t.labels:
        layer, _ = C.cn_layer(t.per_tumour[label], opts, interactive=False)
        rows.append(
            layer.properties(
                height=height,
                title=alt.TitleParams(
                    text=_row_name(t, label), anchor="start", orient="left", font=T.FONT
                ),
            )
        )
    first = t.per_tumour[t.labels[0]]
    chart: alt.VConcatChart = alt.vconcat(*rows).properties(
        title=_title(t, opts, "Copy number of each tumour", [first.colour_rule])
    )
    return chart


def arm_comparison_chart(t: ComparisonTables, opts: Options) -> Chart:
    title = _title(
        t, opts, "Chromosome-arm calls compared", [C.ARM_OUTLINE_NOTE, ARM_DIFFERS_NOTE]
    )
    rows = [r for r in t.arms if r["chromosome"] in t.chromosomes]
    if not rows:
        return C.gap_chart(Gap("arm calls not available in any tumour"), opts).properties(
            title=title
        )
    order = list(dict.fromkeys(r["arm"] for r in rows))
    size = T.ARM_TILE_SIZE
    calls = ["gain", "loss", "neutral", "not_called"]
    colours = [
        str(opts["fig.colours.gain"]),
        str(opts["fig.colours.loss"]),
        str(opts["fig.colours.neutral"]),
        T.NOT_CALLED_COLOUR,
    ]
    for r in rows:
        r["row"] = _row_name(t, r["label"])
    tip = [alt.Tooltip("tooltip:N", title="arm")]
    base = alt.Chart(C._inline(rows)).encode(
        x=alt.X("arm:O", sort=order, title="Chromosome arm"),
        y=alt.Y("row:O", sort=[_row_name(t, x) for x in t.labels], title=None),
    )
    tiles = base.mark_rect(stroke=T.ARM_TILE_STROKE).encode(
        color=alt.Color(
            "call:N",
            scale=alt.Scale(domain=calls, range=colours),
            title="Call",
            legend=alt.Legend(
                labelExpr=C._label_expr(calls, [STATE_WORDS[c] for c in calls])
            ),
        ),
        strokeWidth=alt.condition(
            "datum.borderline",
            alt.value(T.BORDERLINE_STROKE_WIDTH),
            alt.value(T.PLAIN_STROKE_WIDTH),
        ),
        tooltip=tip,
    )
    dots = (
        base.transform_filter("datum.differs")
        .mark_point(
            shape=T.DIFFERS_MARKER_SHAPE,
            filled=True,
            size=T.DIFFERS_MARKER_SIZE,
            color=T.DIFFERS_MARKER_COLOUR,
        )
        .encode(tooltip=tip)
    )
    chart: alt.LayerChart = alt.layer(tiles, dots).properties(
        width=size * len(order), height=size * len(t.labels), title=title
    )
    return chart


def regions_comparison_chart(t: ComparisonTables, opts: Options) -> Chart:
    title = _title(t, opts, "Amplified and deleted regions compared", [REGION_STYLE_NOTE])
    if not t.regions and not t.genes:
        return C.gap_chart(Gap(NO_REGIONS_EITHER), opts).properties(title=title)
    first = t.per_tumour[t.labels[0]]
    bands, labels, total = C._axis_layers(first, opts, 0)
    xscale = alt.Scale(domain=[0, total], nice=False)
    order = [_row_name(t, x) for x in t.labels]
    regions = [{**r, "row": _row_name(t, r["label"])} for r in t.regions]
    genes = [{**g, "row": _row_name(t, g["label"])} for g in t.genes]
    y = alt.Y("row:O", sort=order, title=None, scale=alt.Scale(domain=order))
    kinds = ["amplification", "deep_deletion"]
    marks = (
        alt.Chart(C._inline(regions))
        .mark_bar(height=T.REGION_ROW_HEIGHT * 0.5)
        .encode(
            x=alt.X("x:Q", scale=xscale, axis=None),
            x2="x2:Q",
            y=y,
            color=alt.Color(
                "type:N",
                scale=C.class_scale(opts, kinds),
                title="Region",
                legend=alt.Legend(
                    labelExpr=C._label_expr(kinds, [STATE_WORDS[k] for k in kinds])
                ),
            ),
            fillOpacity=alt.condition(
                "datum.verdict == 'shared'", alt.value(1.0), alt.value(T.REGION_SHADE_OPACITY)
            ),
            stroke=alt.condition(
                "datum.verdict != 'shared'", alt.value(T.ONLY_IN_STROKE), alt.value(None)
            ),
            strokeWidth=alt.value(T.ONLY_IN_STROKE_WIDTH),
            strokeDash=alt.condition(
                "datum.verdict == 'only_in'", alt.value([1, 0]), alt.value(T.PARTIAL_DASH)
            ),
            tooltip=[alt.Tooltip("tooltip:N", title="region")],
        )
    )
    ticks = (
        alt.Chart(C._inline(genes))
        .mark_tick(color=T.GENE_TICK_COLOUR, thickness=1.5, size=T.REGION_ROW_HEIGHT * 0.8)
        .encode(
            x=alt.X("x:Q", scale=xscale, axis=None),
            y=y,
            tooltip=[alt.Tooltip("tooltip:N", title="gene")],
        )
    )
    names = (
        alt.Chart(C._inline(genes))
        .mark_text(
            dy=T.GENE_NAME_DY,
            fontSize=C._f(opts, "fig.font_size") - T.GENE_NAME_FONT_LESS,
            font=T.FONT,
        )
        .encode(x=alt.X("x:Q", scale=xscale, axis=None), y=y, text="symbol:N")
    )
    chart: alt.LayerChart = (
        alt.layer(bands, marks, ticks, names)
        .resolve_scale(color="independent", y="independent")
        .properties(
            width=C._f(opts, "fig.width"),
            height=T.REGION_ROW_HEIGHT * len(order),
            title=title,
        )
    )
    return chart


def difference_chart(t: ComparisonTables, opts: Options) -> Chart:
    cap = C._f(opts, "fig.cn_cap")
    first = t.per_tumour[t.labels[0]]
    signs = ["higher", "lower", "equal"]
    colours = [
        str(opts["fig.colours.gain"]),
        str(opts["fig.colours.loss"]),
        str(opts["fig.colours.neutral"]),
    ]
    rows = []
    for name, data in t.difference.items():
        bands, _, total = C._axis_layers(first, opts, cap)
        xscale = alt.Scale(domain=[0, total], nice=False)
        yscale = alt.Scale(domain=[-cap, cap], nice=False, clamp=True)
        line = (
            alt.Chart(C._inline(data))
            .mark_rule(strokeWidth=T.SEGMENT_WIDTH)
            .encode(
                x=alt.X("x:Q", scale=xscale, axis=None),
                x2="x2:Q",
                y=alt.Y("difference:Q", scale=yscale, title=f"{name} (copies)"),
                color=alt.Color(
                    "sign:N", scale=alt.Scale(domain=signs, range=colours), title="Second tumour is"
                ),
                tooltip=[
                    alt.Tooltip("where:N", title="where"),
                    alt.Tooltip("text:N", title="difference"),
                ],
            )
        )
        zero = (
            alt.Chart(C._inline([{"y": 0}]))
            .mark_rule(color=T.REFERENCE_COLOUR, strokeDash=T.REFERENCE_DASH)
            .encode(y=alt.Y("y:Q", scale=yscale))
        )
        rows.append(
            alt.layer(bands, zero, line)
            .resolve_scale(color="independent")
            .properties(
                width=C._f(opts, "fig.width"),
                height=C._f(opts, "fig.height") * T.COMPARE_ROW_RATIO,
            )
        )
    chart: alt.VConcatChart = alt.vconcat(*rows).properties(
        title=_title(t, opts, DIFFERENCE_TITLE, [DIFFERENCE_NOTE])
    )
    return chart


def build_comparison_charts(t: ComparisonTables, opts: Options) -> dict[str, Chart]:
    out: dict[str, Chart] = {
        "fig1": stacked_copy_number_chart(t, opts),
        "fig2": arm_comparison_chart(t, opts),
        "fig3": regions_comparison_chart(t, opts),
    }
    if t.difference:
        out["fig4"] = difference_chart(t, opts)
    return out
```

If Vega-Lite rejects `stroke=alt.condition(..., alt.value(None))`, use `alt.value("transparent")` for the shared case. If a row title with `orient="left"` does not render in vl-convert, keep the row title but use `orient="top"`; the row-name test in Step 1 reads the title text and holds either way.

- [ ] **Step 4: Add `write_comparison_figures` to `render.py`**

```python
def _comparison_notes(t: CD.ComparisonTables, opts: Options) -> str:
    cap_text = display("copy_number", opts["fig.cn_cap"])
    lines = [f"Comparison figures for {', '.join(t.labels)}", t.relationship, ""]
    lines += [f"Note: {c}" for c in t.caveats]
    lines += ["", "Figure 1 - copy number of each tumour"]
    for label in t.labels:
        capped = _capped_lines(t.per_tumour[label].segments, cap_text)
        lines += [f"  {label}:"] + (capped or ["    no value above the copy-number cap"])
    lines += ["", "Figure 2 - chromosome-arm calls compared"]
    lines += [f"  {r['tooltip']}" for r in t.arms if r["differs"]] or ["  no arm call differs"]
    lines += ["", "Figure 3 - amplified and deleted regions compared"]
    lines += [f"  {r['tooltip']}" for r in t.regions] or [f"  {CC.NO_REGIONS_EITHER}"]
    lines += [f"  {g['tooltip']}" for g in t.genes]
    if t.difference:
        lines += ["", f"Figure 4 - {CC.DIFFERENCE_TITLE}", f"  {CC.DIFFERENCE_NOTE}"]
    return "\n".join(lines) + "\n"


def write_comparison_figures(
    t: CD.ComparisonTables,
    opts: Options,
    comparison_path: Path,
    formats: Sequence[str],
) -> RenderReport:
    charts = CC.build_comparison_charts(t, opts)
    return write_folder(
        comparison_path.parent / "figures",
        {name: chart.to_dict() for name, chart in charts.items()},
        f"Onca comparison - {', '.join(t.labels)}",
        _comparison_notes(t, opts),
        comparison_path,
        t.onca_version,
        opts,
        formats,
        {"comparison": list(t.labels), "baseline": t.baseline},
    )
```

with imports `from onca.figures import compare_charts as CC` and `from onca.figures import compare_data as CD`.

- [ ] **Step 5: Run the chart tests**

Run: `pixi run pytest tests/figures/test_compare_charts.py -v`
Expected: all PASS.

- [ ] **Step 6: Write the failing CLI tests** (append to `tests/figures/test_cli_plot.py`; reuse that file's `runner` and `app` imports)

```python
def test_plot_draws_a_comparison(tmp_path: Path) -> None:
    from tests.figures.test_compare_data import no_amp, written

    path = written(tmp_path, {"p": None, "m": no_amp()}, "p")
    r = runner.invoke(app, ["plot", str(path), "--format", "svg"])
    assert r.exit_code == 0, r.output
    assert (path.parent / "figures" / "fig4.svg").exists()
    assert (path.parent / "figures" / "index.html").exists()


def test_plot_comparison_zoom_is_one_chromosome(tmp_path: Path) -> None:
    import json

    from tests.figures.test_compare_data import no_amp, written

    path = written(tmp_path, {"p": None, "m": no_amp()}, "p")
    r = runner.invoke(app, ["plot", str(path), "--format", "none", "--zoom", "chr11"])
    assert r.exit_code == 0, r.output
    manifest = json.loads((path.parent / "figures" / "figures.json").read_text("utf-8"))
    assert manifest["options"]["fig.chromosomes"] == ["11"]
    r = runner.invoke(app, ["plot", str(path), "--zoom", "region:amplification-11-69000001"])
    assert r.exit_code == 1 and "belongs to one tumour" in r.output


def test_plot_comparison_reports_stale_results(tmp_path: Path) -> None:
    import shutil

    from tests.figures.test_compare_data import written

    path = written(tmp_path, {"p": None, "m": None})
    shutil.rmtree(tmp_path / "m")
    r = runner.invoke(app, ["plot", str(path)])
    assert r.exit_code == 1 and r.output.startswith("Figures not drawn: m:")
    assert "Traceback" not in r.output
```

- [ ] **Step 7: Branch `plot_command`**

In `src/onca/figures/cli.py`, import `comparison_chromosome`, `comparison_tables`, `is_comparison`, `load_comparison_input` from `onca.figures.compare_data` and `write_comparison_figures` from `onca.figures.render`. Update the `plot_command` docstring to "Draw the figures for an analysis, or for a comparison, into a figures/ folder next to the file." Replace the first `try` block's body so the two cases share the error handling:

```python
    comparison = is_comparison(results_path)
    try:
        overrides = parse_option_set(set_items or [])
        if comparison and zoom is not None:
            overrides["fig.chromosomes"] = comparison_chromosome(zoom)
        opts = resolve_options(load_style_file(style) if style else {}, overrides)
        fmts = _formats(formats)
        if comparison:
            ctables = comparison_tables(load_comparison_input(results_path, opts), opts)
        else:
            inp = load_figure_input(results_path)
            window = zoom_window(inp, parse_zoom(_zoom_words(zoom))) if zoom is not None else None
            tables = figure_tables(inp, opts, window)
```

and in the second `try`, `report = write_comparison_figures(ctables, opts, results_path, fmts) if comparison else write_figures(tables, opts, results_path, fmts)`. Keep every `except` clause as it is.

- [ ] **Step 8: Run everything for figures**

Run: `pixi run pytest tests/figures tests/compare tests/agent/test_structure.py -v`
Expected: all PASS, including `test_figures_never_import_the_agent`.

- [ ] **Step 9: Look at the figures**

```bash
pixi run python - <<'EOF'
from pathlib import Path
import tempfile
from tests.figures.test_compare_data import no_amp, written
tmp = Path(tempfile.mkdtemp())
print(written(tmp, {"primary": None, "met": no_amp()}, "primary"))
EOF
pixi run onca plot <printed path>
```

Open `figures/index.html` from the printed folder in a browser. Check by eye: two stacked rows named `primary (baseline)` and `met`; the arm grid has two rows; the chr11 amplification shows an outline in the `primary` row only; the difference track dips on chr11; the page makes no network request (browser developer tools, Network tab). Record what you saw in the task report, including anything that looks wrong.

- [ ] **Step 10: Commit**

```bash
git add src/onca/figures tests/figures
git commit -m "feat: four comparison figures drawn by onca plot"
```

---

### Task 11: GDC pairs: selection rule, fetch and the real-data check

**Do not start until Task 1 is committed and permits it.**

**Files:**
- Create: `src/onca/reference/gdc_pairs.py`, `docs/validation/comparison-pairs.md`, `tests/compare/gdc_pairs.json`
- Modify: `src/onca/cli.py` (`onca validation fetch-pairs`)
- Test: `tests/test_gdc_pairs.py`, `tests/compare/test_real_data.py`

**Interfaces:**
- Consumes: `httpx`, `load_profile`, `run_analysis_with_evidence`, `load_tumour_set`, `build_comparison`, `comparison_tables` (compare), `write_comparison`, `load_comparison_input`, `comparison_tables` (figures), `build_comparison_charts`.
- Produces: `PickedFile(sample: str, sample_type: str, file_id: str, md5: str)`; `PairPick(case: str, cancer_type: str, stratum: Literal["metastasis", "recurrence"], primary: PickedFile, other: PickedFile)`; `PER_STRATUM = 6`; `select_pairs(hits: Sequence[Mapping[str, Any]]) -> list[PairPick]`; `fetch_listing(client: httpx.Client) -> list[dict[str, Any]]`; `load_picks(path: Path) -> list[PairPick]`; `fetch_pairs(picks: Sequence[PairPick], dest: Path, client: httpx.Client | None = None) -> Path` (files at `dest/<case>/<sample>.seg.txt`, MD5 verified).

- [ ] **Step 1: Write the failing selection tests** (`tests/test_gdc_pairs.py`)

```python
import hashlib
from pathlib import Path

import httpx
import pytest

from onca.reference.gdc_pairs import PER_STRATUM, fetch_pairs, select_pairs


def hit(case: str, project: str, sample: str, kind: str, file_id: str) -> dict[str, object]:
    return {
        "file_id": file_id,
        "md5sum": "0" * 32,
        "cases": [
            {
                "submitter_id": case,
                "project": {"project_id": project},
                "samples": [
                    {"submitter_id": f"{case}-10A", "sample_type": "Blood Derived Normal",
                     "tissue_type": "Normal"},
                    {"submitter_id": sample, "sample_type": kind, "tissue_type": "Tumor"},
                ],
            }
        ],
    }


def pair(case: str, project: str, other: str, n: int = 0) -> list[dict[str, object]]:
    code = "06A" if other == "Metastatic" else "02A"
    return [
        hit(case, project, f"{case}-01A", "Primary Tumor", f"f{n}a-{case}"),
        hit(case, project, f"{case}-{code}", other, f"f{n}b-{case}"),
    ]


def test_picks_six_of_each_stratum_round_robin_by_project() -> None:
    hits: list[dict[str, object]] = []
    for i in range(4):
        hits += pair(f"TCGA-AA-000{i}", "TCGA-BRCA", "Metastatic")
        hits += pair(f"TCGA-BB-000{i}", "TCGA-SKCM", "Metastatic")
        hits += pair(f"TCGA-CC-000{i}", "TCGA-OV", "Recurrent Tumor")
        hits += pair(f"TCGA-DD-000{i}", "TCGA-GBM", "Recurrent Tumor")
    picks = select_pairs(hits)
    met = [p for p in picks if p.stratum == "metastasis"]
    rec = [p for p in picks if p.stratum == "recurrence"]
    assert len(met) == len(rec) == PER_STRATUM
    assert [p.case for p in met] == [
        "TCGA-AA-0000", "TCGA-BB-0000", "TCGA-AA-0001", "TCGA-BB-0001", "TCGA-AA-0002", "TCGA-BB-0002",
    ]
    assert met[0].cancer_type == "BRCA" and met[0].primary.sample.endswith("-01A")
    assert met[0].other.sample_type == "Metastatic"


def test_selection_ignores_input_order() -> None:
    hits = pair("TCGA-AA-0002", "TCGA-BRCA", "Metastatic") + pair("TCGA-AA-0001", "TCGA-BRCA", "Metastatic")
    assert [p.case for p in select_pairs(hits)] == [p.case for p in select_pairs(hits[::-1])]


def test_excluded_cases() -> None:
    two_primaries = [
        hit("TCGA-EE-0001", "TCGA-BRCA", "TCGA-EE-0001-01A", "Primary Tumor", "x1"),
        hit("TCGA-EE-0001", "TCGA-BRCA", "TCGA-EE-0001-01B", "Primary Tumor", "x2"),
    ]
    three = pair("TCGA-EE-0002", "TCGA-BRCA", "Metastatic") + [
        hit("TCGA-EE-0002", "TCGA-BRCA", "TCGA-EE-0002-02A", "Recurrent Tumor", "x3")
    ]
    new_primary = [
        hit("TCGA-EE-0003", "TCGA-BRCA", "TCGA-EE-0003-01A", "Primary Tumor", "x4"),
        hit("TCGA-EE-0003", "TCGA-BRCA", "TCGA-EE-0003-05A", "Additional - New Primary", "x5"),
    ]
    assert select_pairs(two_primaries + three + new_primary) == []


def test_a_sample_with_two_files_uses_the_first_file_id() -> None:
    hits = pair("TCGA-AA-0001", "TCGA-BRCA", "Metastatic") + [
        hit("TCGA-AA-0001", "TCGA-BRCA", "TCGA-AA-0001-01A", "Primary Tumor", "a-earlier")
    ]
    assert select_pairs(hits)[0].primary.file_id == "a-earlier"


def test_fetch_verifies_md5(tmp_path: Path) -> None:
    body = b"GDC_Aliquot\tChromosome\n"
    good = hashlib.md5(body).hexdigest()  # noqa: S324 - GDC publishes MD5 checksums
    hits = pair("TCGA-AA-0001", "TCGA-BRCA", "Metastatic")
    for h in hits:
        h["md5sum"] = good
    picks = select_pairs(hits)
    client = httpx.Client(transport=httpx.MockTransport(lambda req: httpx.Response(200, content=body)))
    dest = fetch_pairs(picks, tmp_path, client)
    assert (dest / "TCGA-AA-0001" / "TCGA-AA-0001-01A.seg.txt").read_bytes() == body
    for h in hits:
        h["md5sum"] = "f" * 32
    with pytest.raises(ValueError, match="checksum mismatch"):
        fetch_pairs(select_pairs(hits), tmp_path / "bad", client)
    assert not list((tmp_path / "bad").rglob("*.seg.txt"))
```

- [ ] **Step 2: Run to verify they fail**

Run: `pixi run pytest tests/test_gdc_pairs.py -v`
Expected: FAIL with `ModuleNotFoundError`.

- [ ] **Step 3: Implement `src/onca/reference/gdc_pairs.py`**

```python
"""TCGA patients with two tumour samples, from the Genomic Data Commons (comparison spec §9).

The selection rule is fixed here and its output is committed before any pair is analysed, so
the real-data check cannot be tuned to its results. Files are open access and stay outside
the repository."""

from __future__ import annotations

import hashlib
import json
from collections.abc import Mapping, Sequence
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any, Literal

import httpx

GDC_FILES = "https://api.gdc.cancer.gov/files"
GDC_DATA = "https://api.gdc.cancer.gov/data"
WORKFLOW = "ASCAT2"  # the only GDC allele-specific workflow with two tumours per patient
PER_STRATUM = 6
Stratum = Literal["metastasis", "recurrence"]
OTHER_TYPE: dict[str, Stratum] = {"Metastatic": "metastasis", "Recurrent Tumor": "recurrence"}
PRIMARY = "Primary Tumor"
_FIELDS = (
    "file_id,md5sum,cases.submitter_id,cases.project.project_id,"
    "cases.samples.submitter_id,cases.samples.sample_type,cases.samples.tissue_type"
)


@dataclass(frozen=True)
class PickedFile:
    sample: str
    sample_type: str
    file_id: str
    md5: str


@dataclass(frozen=True)
class PairPick:
    case: str
    cancer_type: str
    stratum: Stratum
    primary: PickedFile
    other: PickedFile


def select_pairs(hits: Sequence[Mapping[str, Any]]) -> list[PairPick]:
    """Patients with exactly two tumour samples, a primary and a metastasis or recurrence.

    Per stratum: projects in name order, one patient at a time from each in turn (patients in
    identifier order), until PER_STRATUM are chosen. A sample with several files uses the file
    with the lowest file id. Patients with two primaries, an additional new primary, or three
    or more tumour samples are left out."""
    by_case: dict[str, dict[str, PickedFile]] = {}
    project: dict[str, str] = {}
    for h in hits:
        for case in h["cases"]:
            project[case["submitter_id"]] = case["project"]["project_id"]
            for s in case["samples"]:
                if s["tissue_type"] != "Tumor":
                    continue
                picked = PickedFile(s["submitter_id"], s["sample_type"], h["file_id"], h["md5sum"])
                samples = by_case.setdefault(case["submitter_id"], {})
                current = samples.get(picked.sample)
                if current is None or picked.file_id < current.file_id:
                    samples[picked.sample] = picked
    queues: dict[Stratum, dict[str, list[PairPick]]] = {"metastasis": {}, "recurrence": {}}
    for case in sorted(by_case):
        files = list(by_case[case].values())
        if len(files) != 2:
            continue
        primary = [f for f in files if f.sample_type == PRIMARY]
        other = [f for f in files if f.sample_type in OTHER_TYPE]
        if len(primary) != 1 or len(other) != 1:
            continue
        stratum = OTHER_TYPE[other[0].sample_type]
        pick = PairPick(
            case, project[case].removeprefix("TCGA-"), stratum, primary[0], other[0]
        )
        queues[stratum].setdefault(project[case], []).append(pick)
    out: list[PairPick] = []
    for stratum in ("metastasis", "recurrence"):
        by_project = queues[stratum]
        chosen: list[PairPick] = []
        while len(chosen) < PER_STRATUM and any(by_project.values()):
            for name in sorted(by_project):
                if by_project[name] and len(chosen) < PER_STRATUM:
                    chosen.append(by_project[name].pop(0))
        out += chosen
    return out


def fetch_listing(client: httpx.Client) -> list[dict[str, Any]]:
    filters = {
        "op": "and",
        "content": [
            {"op": "=", "content": {"field": "cases.project.program.name", "value": "TCGA"}},
            {
                "op": "=",
                "content": {
                    "field": "data_type",
                    "value": "Allele-specific Copy Number Segment",
                },
            },
            {"op": "=", "content": {"field": "analysis.workflow_type", "value": WORKFLOW}},
        ],
    }
    resp = client.get(
        GDC_FILES,
        params={"filters": json.dumps(filters), "fields": _FIELDS, "format": "JSON", "size": "20000"},
        timeout=300,
    )
    resp.raise_for_status()
    hits: list[dict[str, Any]] = resp.json()["data"]["hits"]
    return hits


def picks_json(picks: Sequence[PairPick]) -> str:
    return json.dumps([asdict(p) for p in picks], indent=2) + "\n"


def load_picks(path: Path) -> list[PairPick]:
    return [
        PairPick(
            d["case"],
            d["cancer_type"],
            d["stratum"],
            PickedFile(**d["primary"]),
            PickedFile(**d["other"]),
        )
        for d in json.loads(path.read_text(encoding="utf-8"))
    ]


def _download(f: PickedFile, target: Path, client: httpx.Client) -> None:
    if target.exists() and hashlib.md5(target.read_bytes()).hexdigest() == f.md5:  # noqa: S324
        return
    target.parent.mkdir(parents=True, exist_ok=True)
    resp = client.get(f"{GDC_DATA}/{f.file_id}", follow_redirects=True, timeout=120)
    resp.raise_for_status()
    actual = hashlib.md5(resp.content).hexdigest()  # noqa: S324 - GDC publishes MD5 checksums
    if actual != f.md5:
        raise ValueError(
            f"{f.sample}: checksum mismatch (expected {f.md5}, got {actual}). The upstream "
            "file changed; review it before updating the committed pair list."
        )
    partial = target.with_suffix(target.suffix + ".part")
    partial.write_bytes(resp.content)
    partial.replace(target)


def fetch_pairs(
    picks: Sequence[PairPick], dest: Path, client: httpx.Client | None = None
) -> Path:
    own = client is None
    http = client or httpx.Client()
    try:
        for p in picks:
            for f in (p.primary, p.other):
                _download(f, dest / p.case / f"{f.sample}.seg.txt", http)
    finally:
        if own:
            http.close()
    return dest
```

- [ ] **Step 4: Run to verify they pass**

Run: `pixi run pytest tests/test_gdc_pairs.py -v`
Expected: all PASS.

- [ ] **Step 5: Freeze the pair list before analysing anything**

```bash
pixi run python - <<'EOF'
import hashlib, httpx, json
from pathlib import Path
from onca.reference.gdc_pairs import fetch_listing, picks_json, select_pairs
with httpx.Client() as c:
    hits = fetch_listing(c)
picks = select_pairs(hits)
Path("tests/compare/gdc_pairs.json").write_text(picks_json(picks), encoding="utf-8")
print(len(hits), "files listed;", len(picks), "pairs chosen")
print("listing sha256", hashlib.sha256(json.dumps(hits, sort_keys=True).encode()).hexdigest())
for p in picks: print(p.stratum, p.cancer_type, p.case, p.primary.sample, p.other.sample)
EOF
```

Write `docs/validation/comparison-pairs.md`: the selection rule in plain words (copied from the `select_pairs` docstring), the date, the number of files listed, the listing checksum printed above, and the table of chosen pairs (stratum, cancer type, patient, the two sample identifiers). State that the list was fixed before any pair was analysed, and that if a stratum has fewer than 6 eligible patients the smaller number stands. If fewer than 12 pairs were chosen, say how many and why.

Commit now, before running any analysis on these files:

```bash
git add src/onca/reference/gdc_pairs.py tests/test_gdc_pairs.py tests/compare/gdc_pairs.json docs/validation/comparison-pairs.md
git commit -m "feat: pre-registered selection of TCGA tumour pairs from the GDC"
```

- [ ] **Step 6: Add the fetch command**

In `src/onca/cli.py`, add under `validation_fetch`:

```python
@validation_app.command("fetch-pairs")
def validation_fetch_pairs(
    pairs: Annotated[
        Path,
        typer.Option(exists=True, dir_okay=False, help="The committed pair list (JSON)"),
    ] = Path("tests/compare/gdc_pairs.json"),
) -> None:
    """Download and verify the pre-registered TCGA tumour pairs from the GDC."""
    from onca.reference.gdc_pairs import fetch_pairs, load_picks

    try:
        dest = fetch_pairs(load_picks(pairs), data_dir() / "validation" / "gdc_pairs")
    except (ValueError, httpx.HTTPError) as exc:
        typer.echo(f"Pairs not fetched: {exc}", err=True)
        raise typer.Exit(code=1) from exc
    typer.echo(f"Tumour pairs ready in {dest}")
```

with `import httpx` at the top. Run `pixi run onca validation fetch-pairs` and confirm it reports the folder. `tests/agent/test_structure.py::test_network_imports_are_confined_to_the_allowlist` governs which modules may import `httpx`; if it flags `onca/cli.py`, catch the errors inside `fetch_pairs` as `ValueError` instead and drop the `httpx` import from `cli.py`.

- [ ] **Step 7: Write the real-data check** (`tests/compare/test_real_data.py`)

```python
"""Comparison of the pre-registered TCGA tumour pairs (needs ~/onca-data; marked reference).

Asserts structure, not biology: no truth set exists for these pairs. Their copy numbers are
whole numbers, so CIN signatures are withheld; reference percentiles are not compared."""

import json
from pathlib import Path

import pytest
import vl_convert as vlc

from onca.compare.output import build_comparison, write_comparison
from onca.compare.output import comparison_tables as compare_tables
from onca.compare.tumourset import load_tumour_set
from onca.config import data_dir
from onca.evidence.build import run_analysis_with_evidence
from onca.evidence.bundle import write_bundle
from onca.figures.compare_charts import build_comparison_charts
from onca.figures.compare_data import comparison_tables, load_comparison_input
from onca.figures.options import resolve_options
from onca.genome import GenomeBuild
from onca.ingest.formats import load_profile
from onca.reference.gdc_pairs import PairPick, load_picks
from onca.results import write_results
from onca.tools.registry import default_tools
from tests.test_cin_signatures import FakeBackend

pytestmark = pytest.mark.reference

PICKS = load_picks(Path(__file__).parent / "gdc_pairs.json")
RAW = data_dir() / "validation" / "gdc_pairs"
VERDICTS = {"shared", "only_in", "different", "partly_overlapping", "shared_split",
            "not_comparable", "not_assessed"}


def analyse(pick: PairPick, sample: str, out: Path) -> Path:
    profile = load_profile(RAW / pick.case / f"{sample}.seg.txt", GenomeBuild.GRCH38)
    results, bundle = run_analysis_with_evidence(
        profile, default_tools(FakeBackend()), cancer_type=pick.cancer_type
    )
    out.mkdir(parents=True)
    write_results(results, out / "results.json")
    write_bundle(bundle, out, out / "results.json")
    return out / "results.json"


@pytest.mark.parametrize("pick", PICKS, ids=[p.case for p in PICKS])
def test_pair_compares_and_draws(pick: PairPick, tmp_path: Path) -> None:
    primary = analyse(pick, pick.primary.sample, tmp_path / "primary")
    other = analyse(pick, pick.other.sample, tmp_path / "other")
    ts = load_tumour_set([("primary", primary), ("other", other)], "primary", True)
    cf = build_comparison(ts, {"compare.region_overlap": 0.5})
    pair = cf.pairs[0]
    assert {c.verdict for c in pair.comparisons} <= VERDICTS
    for t, side in ((ts.tumours[0], "a"), (ts.tumours[1], "b")):
        wanted = sorted(
            i for i in t.findings() if i == "wgd" or i.split(":")[0] in ("arm", "gene", "region")
        )
        got = sorted(i for c in pair.comparisons for i in getattr(c, side).finding_ids)
        assert got == wanted  # every finding has exactly one verdict
    for c in pair.comparisons:
        assert (c.confidence is None) == (c.verdict in ("not_comparable", "not_assessed"))
        assert (c.only_in is not None) == (c.verdict == "only_in")
        assert "acquired" not in c.reason.lower()
    tables = compare_tables(cf, ts)
    assert len(tables["arms"]) == sum(c.kind == "arm" for c in pair.comparisons)
    assert len(tables["genes"]) == sum(c.kind == "gene" for c in pair.comparisons)
    assert len(tables["regions"]) == sum(c.kind == "region" for c in pair.comparisons)
    path = write_comparison(cf, tables, tmp_path / "cmp")
    opts = resolve_options({}, {})
    charts = build_comparison_charts(
        comparison_tables(load_comparison_input(path, opts), opts), opts
    )
    assert sorted(charts) == ["fig1", "fig2", "fig3", "fig4"]
    for chart in charts.values():
        spec = chart.to_dict()
        json.dumps(spec)
        svg = vlc.vegalite_to_svg(spec)
        assert svg.lstrip().startswith("<svg") and len(svg) > 1000
```

- [ ] **Step 8: Run the real-data check**

Run: `pixi run pytest tests/compare/test_real_data.py -m reference -v`
Expected: one PASS per pair. Record in the task report, per pair and without interpreting it biologically: counts of each verdict split into clear and borderline, how many arm verdicts are borderline because of sensitivity, and whether baselines differ. If a file fails to load (for example an X/Y or contig naming the loader does not accept), report the exact message; do not edit the selection.

- [ ] **Step 9: Commit**

```bash
git add src/onca/cli.py tests/compare/test_real_data.py
git commit -m "test: real-data check compares and draws the pre-registered TCGA pairs"
```

---

### Task 12: Documentation and the full check

**Files:**
- Modify: `README.md`, `docs/methods-and-changes-log.md`, `docs/dev-setup.md`

**Interfaces:**
- Consumes: everything above.
- Produces: user-facing documentation.

- [ ] **Step 1: README**

Add a "Comparing tumours" section after the figures section, in the README's existing indented-command style:

```
    pixi run onca compare primary/results.json met/results.json --baseline primary --related --out cmp
    pixi run onca compare before=runs/a/results.json after=runs/b/results.json --out cmp   # give labels
    pixi run onca compare cmp.toml --out cmp                  # three or more tumours, or a saved setup
    pixi run onca compare ... --set compare.region_overlap=0.6
    pixi run onca plot cmp/comparison.json                    # four stacked figures in cmp/figures/
    pixi run onca plot cmp/comparison.json --zoom chr11
```

Below it, in plain sentences: each tumour must already be analysed; what the verdicts mean (one line each, all seven); what clear and borderline mean; that measured values get a difference and no label; that relatedness is the user's declaration; the two "only in" cautions (purity, separate segmentation); that re-running `onca compare` replaces its own output folder including its figures; and that a comparison across different genome builds is refused. Add `gdc_ascat` to the list of supported input formats.

- [ ] **Step 2: Methods log**

Append `## 2026-10-14 — M1c comparison built` to `docs/methods-and-changes-log.md` in the log's existing style, covering: what is compared and how findings are matched; the verdicts and the clear/borderline rule; the region rule and its 0.5 default (owner confirmed 2026-10-14); why measured values get no verdict; the difference track's method and its "visual aid" status; the source and selection of the TCGA pairs, with the listing checksum; the real-data result (n of n, with the verdict counts recorded in Task 11); the amendments in spec §12; and open items for the owner. Open items must include: how often arm verdicts are borderline on real pairs because of the ploidy sensitivity check; the "primary + primary" patients left out; and any visual rough edge seen in Task 10 Step 9.

- [ ] **Step 3: Developer notes**

In `docs/dev-setup.md`, add `pixi run onca validation fetch-pairs` beside the other fetch commands and note that `tests/compare/test_real_data.py` needs it.

- [ ] **Step 4: Full check**

```bash
pixi run test
pixi run pytest -m reference tests/compare tests/figures tests/evidence
pixi run lint
pixi run typecheck
pixi run check-files
```

Expected: all pass; `check-files` exits 0. Report the test counts.

- [ ] **Step 5: Commit**

```bash
git add README.md docs
git commit -m "docs: comparing tumours, methods log entry and developer notes"
```
