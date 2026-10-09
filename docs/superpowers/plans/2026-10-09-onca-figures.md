# Onca Figures (M1c sub-project 2) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** `onca plot results.json` draws four figures from the evidence bundle: genome-wide copy number, the arm map, regions with genes, and a zoom view.
- Outputs: an offline interactive HTML page, SVG/PNG/PDF exports, the chart specifications and a reproducibility manifest.
- Every visual property is a typed, user-settable figure option.

**Architecture:** a new package `src/onca/figures/` in four layers.
1. `data.py` turns `results.json` and the evidence bundle into tidy plotting tables. It is pure Python and holds all the logic.
2. `options.py` and `theme.py` hold the validated user options and the default look.
3. `charts.py` builds one Altair (Vega-Lite) chart per figure and contains no data logic.
4. `render.py` writes HTML (with Vega inlined), exports and a manifest, atomically.

The CLI wires them together.

**Tech Stack:**
- Python 3.12, pydantic and Typer (existing).
- Altair 6 from conda-forge.
- `vl-convert-python==1.9.0.post1` from PyPI, for SVG/PNG/PDF and the inline JavaScript bundle.

**Spec:** `docs/superpowers/specs/2026-10-09-onca-figures-design.md` (the binding authority; read it first).

## Global Constraints

- **Python and quality gates:**
  - Python `3.12.*`; `mypy --strict` on `src/` passes.
  - `ruff check` and `ruff format --check` pass on `src tests scripts`, with line length 100.
  - `pixi run test`, `test-r` and `check-files` pass.
- **Where commands run:**
  - Git runs in Windows Git Bash: `cd "/c/Users/Harry/OneDrive/Desktop/ideas/onca" && git ...`.
  - pixi, python and pytest run in WSL: `wsl -e bash -lc "cd /mnt/c/Users/Harry/OneDrive/Desktop/ideas/onca && ~/.pixi/bin/pixi run <cmd>"`.
  - A focused test run is `pixi run pytest <files> -q -p no:cacheprovider`. Never add `-m` to `pixi run test`.
  - Write files as UTF-8 with LF line endings.
- **Dependencies:**
  - `altair = "6.*"` goes in pixi `[dependencies]`.
  - `vl-convert-python = "==1.9.0.post1"` goes in pixi `[pypi-dependencies]`.
  - No other new runtime dependencies.
- **Never commit** genomic data, `results.json`, evidence bundles, `figures/` output, audit logs or eval outputs.
- **Figures never change analysis results:**
  - `results.json`, the evidence bundle and `docs/contracts/results.schema.json` are untouched (`pixi run schema` gives no diff).
  - Figure options never mark a result as custom or outside validated settings (spec §5).
- **Confidentiality** (spec §8):
  - Figures are local data.
  - No module under `src/onca/agent/` imports `onca.figures`, and `onca.figures` imports nothing from `onca.agent`.
  - The HTML loads nothing from the network.
  - The vega-embed menu has `editor`, `source` and `compiled` off: "Open in Vega Editor" would upload the chart and its data to a public website.
- **Honesty** (spec §7):
  - Values come from the full-precision evidence. Displayed numbers use `onca.precision.display`.
  - A capped value always shows its true value.
  - Validation wording comes from `onca.evidence.explain.validation_word` (made public in Task 2).
- **Copy rules:**
  - User-facing text is plain English and names things the way a biologist would.
  - Errors say what went wrong and what to do.
  - No raw tracebacks on expected failures.
- **No live API calls.** Never run `llm`-marked tests or `pixi run eval-agent`.
- **Commits:** messages end with `Co-Authored-By: <authoring model> <noreply@anthropic.com>`.
- **Visual details are first-pass defaults** (owner, 2026-10-09). Keep every visual constant in `theme.py` or in an option, never inline in `charts.py`.

## Review Focus

1. **A sample label with HTML or JSON special characters** (`<b>&"x</b>`, or one containing `</script>`). It must be escaped in the HTML title and in the inline chart JSON, and must not break or inject into the page. Tested in Task 6.
2. **A tumour with no amplified or deep-deleted regions.** Figure 3 shows "No amplified or deep-deleted regions were called", not an empty or broken chart. Tested in Task 5.
3. **Segments without allele data** (`major_cn`/`minor_cn` missing). The allele track shows "Allele-specific copy number not available", with no crash and no zero-height lines. Tested in Task 4.
4. **A large segment count** (5,000 segments, as from WGS). The figure-data and chart building finish, and the HTML stays a single self-contained file. Tested in Task 6.
5. **Re-running `onca plot` without `--zoom` after a run with it.** The old `fig4.*` files must not be left behind, which the atomic replace guarantees. Tested in Task 7.

---

## File structure

| File | Responsibility |
|---|---|
| `src/onca/figures/__init__.py` | Empty package marker |
| `src/onca/figures/theme.py` | Default look: palette (colour-blind safe), sizes, band colours, font, label density |
| `src/onca/figures/options.py` | Typed figure options: specifications, coercion, validation, style files, precedence |
| `src/onca/figures/data.py` | `FigureInput`, genome axis, segment, arm, region and gene rows, cutoffs, reference lines, header facts, zoom, gaps |
| `src/onca/figures/charts.py` | One Altair chart per figure; no data logic |
| `src/onca/figures/render.py` | HTML page, exports, `figures.json`, `notes.txt`, atomic write |
| `src/onca/figures/cli.py` | `plot_command`, `figures_app` (`options`) |
| `src/onca/atomic.py` | `write_directory`, shared atomic directory replacement (extracted from the evidence bundle writer) |
| `src/onca/evidence/bundle.py` | Uses `write_directory` (behaviour unchanged) |
| `src/onca/evidence/explain.py` | `_validation_word` renamed to public `validation_word` |
| `src/onca/cli.py` | Registers `plot` and `figures`; "Next:" lines mention `onca plot` |
| `scripts/check_forbidden_files.py` | Refuses committed figure output |
| `tests/figures/` | `helpers.py`, `test_options.py`, `test_data.py`, `test_data_calls.py`, `test_charts.py`, `test_render.py`, `test_cli_plot.py`, `test_real_data.py` |

---

### Task 1: Dependencies, theme and figure options

**Files:**
- Modify: `pixi.toml` (dependencies), `pyproject.toml` (a mypy override only if `vl_convert` has no type information)
- Create: `src/onca/figures/__init__.py` (empty), `src/onca/figures/theme.py`, `src/onca/figures/options.py`
- Test: `tests/figures/__init__.py` (empty), `tests/figures/test_options.py`

**Interfaces:**
- Produces:
  - `theme.DEFAULTS: dict[str, object]`, the default value for every option key.
  - Theme constants:
    - `BAND_COLOURS: tuple[str, str]`
    - `FONT: str`
    - `SEGMENT_WIDTH: float`
    - `REFERENCE_DASH: list[int]`
    - `ALLELE_TRACK_RATIO: float`
    - `NOT_CALLED_COLOUR: str`
    - `CAPPED_MARKER: str`
  - `options.OptionSpec` (frozen dataclass: `key`, `kind`, `meaning`, `minimum`, `maximum`, `choices`).
  - `options.OPTIONS: dict[str, OptionSpec]`
  - `options.OptionError(Exception)`, with `.problems: list[str]` (a message per problem).
  - `options.Options = dict[str, object]`
  - `options.resolve_options(style: Mapping[str, object], overrides: Mapping[str, object]) -> Options`
  - `options.load_style_file(path: Path) -> dict[str, object]`
  - `options.parse_option_set(items: list[str]) -> dict[str, str]`
  - `options.parse_chromosomes(text: str) -> tuple[str, ...]`
- Value types after resolution:
  - number → `float`
  - integer → `int`
  - colour → `str` (`#rrggbb`, lower case)
  - choice → `str`
  - flag → `bool`
  - text → `str`
  - chromosomes → `tuple[str, ...]` (canonical order, from `1`–`22` and `X`)

- [ ] **Step 1: Add the dependencies and confirm they import**

In `pixi.toml` `[dependencies]` add `altair = "6.*"`. In `[pypi-dependencies]` add `vl-convert-python = "==1.9.0.post1"`. Then run:

`wsl -e bash -lc "cd /mnt/c/Users/Harry/OneDrive/Desktop/ideas/onca && ~/.pixi/bin/pixi install && ~/.pixi/bin/pixi run python -c 'import altair, vl_convert; print(altair.__version__)'"`

Expected: `6.x`. Commit `pixi.lock` with the change. If `mypy src` later reports `vl_convert` as missing type information, add this to `pyproject.toml`:

```toml
[[tool.mypy.overrides]]
module = ["vl_convert.*", "vl_convert"]
ignore_missing_imports = true
```

- [ ] **Step 2: Write the failing tests**

`tests/figures/test_options.py`:

```python
from pathlib import Path

import pytest

from onca.figures.options import (
    OPTIONS,
    OptionError,
    load_style_file,
    parse_chromosomes,
    parse_option_set,
    resolve_options,
)
from onca.figures.theme import DEFAULTS


def test_every_option_has_a_default_and_every_default_an_option() -> None:
    assert set(OPTIONS) == set(DEFAULTS)
    assert all(k.startswith("fig.") for k in OPTIONS)


def test_defaults_resolve_to_typed_values() -> None:
    o = resolve_options({}, {})
    assert o["fig.cn_cap"] == 8.0
    assert o["fig.max_gene_labels"] == 6 and isinstance(o["fig.max_gene_labels"], int)
    assert o["fig.show_allele_track"] is True
    assert o["fig.genes"] == "altered"
    assert o["fig.chromosomes"] == tuple([str(i) for i in range(1, 23)] + ["X"])
    assert str(o["fig.colours.loss"]).startswith("#")


def test_set_overrides_style_overrides_defaults() -> None:
    o = resolve_options({"fig.cn_cap": 6, "fig.title": "House"}, {"fig.cn_cap": "5"})
    assert o["fig.cn_cap"] == 5.0 and o["fig.title"] == "House"


@pytest.mark.parametrize(
    ("key", "raw", "fragment"),
    [
        ("fig.cn_cap", "1", "between"),
        ("fig.cn_cap", "lots", "must be a number"),
        ("fig.colours.loss", "blue", "#rrggbb"),
        ("fig.genes", "most", "one of"),
        ("fig.show_allele_track", "maybe", "true or false"),
        ("fig.chromosomes", "1-30", "chromosome"),
        ("fig.title", "x" * 200, "at most"),
        ("fig.title", "café", "plain"),
    ],
)
def test_bad_values_are_refused_before_drawing(key: str, raw: str, fragment: str) -> None:
    with pytest.raises(OptionError) as e:
        resolve_options({}, {key: raw})
    assert fragment in " ".join(e.value.problems)


def test_unknown_key_suggests_the_closest() -> None:
    with pytest.raises(OptionError) as e:
        resolve_options({}, {"fig.cn_capp": "6"})
    assert "fig.cn_cap" in " ".join(e.value.problems)


def test_parse_chromosomes_orders_and_dedupes() -> None:
    assert parse_chromosomes("X,3,1-2,2") == ("1", "2", "3", "X")
    assert parse_chromosomes("chr7") == ("7",)


def test_style_file_flattens_tables(tmp_path: Path) -> None:
    p = tmp_path / "lab.toml"
    p.write_text('[fig]\ncn_cap = 6\n[fig.colours]\nloss = "#112233"\n', encoding="utf-8")
    assert load_style_file(p) == {"fig.cn_cap": 6, "fig.colours.loss": "#112233"}


def test_bad_style_file_is_a_clean_error(tmp_path: Path) -> None:
    p = tmp_path / "bad.toml"
    p.write_text("[fig\n", encoding="utf-8")
    with pytest.raises(OptionError) as e:
        load_style_file(p)
    assert "bad.toml" in " ".join(e.value.problems)


def test_parse_option_set() -> None:
    assert parse_option_set(["fig.cn_cap=6", "fig.title = My tumour"]) == {
        "fig.cn_cap": "6",
        "fig.title": "My tumour",
    }
    with pytest.raises(OptionError):
        parse_option_set(["fig.cn_cap"])
```

- [ ] **Step 3: Run them to see them fail**

Run: `pixi run pytest tests/figures/test_options.py -q -p no:cacheprovider`
Expected: collection error, `ModuleNotFoundError: onca.figures`.

- [ ] **Step 4: Implement `theme.py`**

```python
"""The default look of every figure (figures spec §5). First-pass defaults: the owner will tune
them later, so every visual constant lives here or in an option, never inline in charts.py."""

from __future__ import annotations

# Okabe-Ito colour-blind-safe palette.
DEFAULTS: dict[str, object] = {
    "fig.cn_cap": 8.0,
    "fig.colours.gain": "#d55e00",
    "fig.colours.loss": "#56b4e9",
    "fig.colours.neutral": "#999999",
    "fig.colours.amplification": "#cc79a7",
    "fig.colours.deep_deletion": "#0072b2",
    "fig.colours.loh": "#009e73",
    "fig.genes": "altered",
    "fig.max_gene_labels": 6,
    "fig.chromosomes": "1-22,X",
    "fig.show_allele_track": True,
    "fig.show_reference_lines": True,
    "fig.width": 1200.0,
    "fig.height": 300.0,
    "fig.font_size": 11.0,
    "fig.title": "",
    "fig.png_scale": 2.0,
}

BAND_COLOURS: tuple[str, str] = ("#ffffff", "#f2f2f2")
NOT_CALLED_COLOUR = "#dddddd"
REFERENCE_COLOUR = "#555555"
FONT = "Helvetica, Arial, sans-serif"
SEGMENT_WIDTH = 3.0
REFERENCE_DASH = [4, 4]
ALLELE_TRACK_RATIO = 0.5
CAPPED_MARKER = "triangle-up"
ARM_TILE_SIZE = 26.0
```

- [ ] **Step 5: Implement `options.py`**

```python
"""Typed figure options (figures spec §5). They change how a figure looks, never what was
called, so they never mark a result as custom or outside validated settings."""

from __future__ import annotations

import difflib
import re
import tomllib
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path
from typing import Literal

from onca.figures.theme import DEFAULTS
from onca.genome import AUTOSOMES

OptionKind = Literal["number", "integer", "colour", "choice", "flag", "text", "chromosomes"]
Options = dict[str, object]
PLOTTABLE: tuple[str, ...] = (*AUTOSOMES, "X")
_COLOUR = re.compile(r"^#[0-9a-fA-F]{6}$")
_TEXT_MAX = 120


class OptionError(Exception):
    def __init__(self, problems: list[str]) -> None:
        super().__init__("; ".join(problems))
        self.problems = problems


@dataclass(frozen=True)
class OptionSpec:
    key: str
    kind: OptionKind
    meaning: str
    minimum: float | None = None
    maximum: float | None = None
    choices: tuple[str, ...] = ()


def _o(key: str, kind: OptionKind, meaning: str, **kw: object) -> OptionSpec:
    return OptionSpec(key, kind, meaning, **kw)  # type: ignore[arg-type]


OPTIONS: dict[str, OptionSpec] = {
    s.key: s
    for s in (
        _o("fig.cn_cap", "number", "copy number at which the axis is capped (higher values are "
           "drawn at the cap and labelled with their true value)", minimum=2, maximum=50),
        _o("fig.colours.gain", "colour", "colour of gained segments"),
        _o("fig.colours.loss", "colour", "colour of lost segments"),
        _o("fig.colours.neutral", "colour", "colour of segments at the baseline"),
        _o("fig.colours.amplification", "colour", "colour of amplified segments and regions"),
        _o("fig.colours.deep_deletion", "colour", "colour of deep-deleted segments and regions"),
        _o("fig.colours.loh", "colour", "colour marking loss of heterozygosity"),
        _o("fig.genes", "choice", "which panel genes are labelled",
           choices=("altered", "amplified", "deleted", "changed", "none")),
        _o("fig.max_gene_labels", "integer", "most gene labels per chromosome (the rest are "
           "listed in hover text and notes.txt)", minimum=0, maximum=50),
        _o("fig.chromosomes", "chromosomes", "chromosomes to draw, e.g. 1-22,X or 8,11,17"),
        _o("fig.show_allele_track", "flag", "draw the major/minor copy-number track"),
        _o("fig.show_reference_lines", "flag", "draw baseline and cutoff lines"),
        _o("fig.width", "number", "figure width in pixels", minimum=300, maximum=4000),
        _o("fig.height", "number", "main track height in pixels", minimum=100, maximum=2000),
        _o("fig.font_size", "number", "font size in points", minimum=6, maximum=32),
        _o("fig.title", "text", "title text (empty: Onca writes one)"),
        _o("fig.png_scale", "number", "PNG resolution multiplier", minimum=1, maximum=8),
    )
}


def parse_chromosomes(text: str) -> tuple[str, ...]:
    wanted: set[str] = set()
    for part in (p.strip() for p in text.split(",")):
        name = part.removeprefix("chr").upper() if part.lower().startswith("chr") else part.upper()
        if "-" in name:
            lo, _, hi = name.partition("-")
            if not (lo.isdigit() and hi.isdigit()) or not 1 <= int(lo) <= int(hi) <= 22:
                raise ValueError(f"{part!r} is not a chromosome range within 1-22")
            wanted.update(str(i) for i in range(int(lo), int(hi) + 1))
        elif name in PLOTTABLE:
            wanted.add(name)
        else:
            raise ValueError(f"{part!r} is not a chromosome (use 1-22 and X)")
    return tuple(c for c in PLOTTABLE if c in wanted)


def _coerce(spec: OptionSpec, raw: object) -> object:
    k = spec.kind
    if k in ("number", "integer"):
        try:
            x = float(raw)  # type: ignore[arg-type]
        except (TypeError, ValueError, OverflowError):
            raise ValueError(f"{spec.key} must be a number") from None
        if isinstance(raw, bool) or x != x or x in (float("inf"), float("-inf")):
            raise ValueError(f"{spec.key} must be a number")
        if k == "integer" and x != int(x):
            raise ValueError(f"{spec.key} must be a whole number")
        lo, hi = spec.minimum, spec.maximum
        if lo is not None and hi is not None and not lo <= x <= hi:
            raise ValueError(f"{spec.key} must be between {lo:g} and {hi:g}")
        return int(x) if k == "integer" else x
    if k == "colour":
        if not isinstance(raw, str) or not _COLOUR.match(raw.strip()):
            raise ValueError(f"{spec.key} must be a colour written #rrggbb")
        return raw.strip().lower()
    if k == "choice":
        if raw not in spec.choices:
            raise ValueError(f"{spec.key} must be one of {', '.join(spec.choices)}")
        return raw
    if k == "flag":
        if isinstance(raw, bool):
            return raw
        if isinstance(raw, str) and raw.strip().lower() in ("true", "false"):
            return raw.strip().lower() == "true"
        raise ValueError(f"{spec.key} must be true or false")
    if k == "text":
        text = str(raw)
        if len(text) > _TEXT_MAX:
            raise ValueError(f"{spec.key} must be at most {_TEXT_MAX} characters")
        if not text.isascii() or not text.isprintable():
            raise ValueError(f"{spec.key} must be plain text (ASCII letters, digits, punctuation)")
        return text
    try:
        return parse_chromosomes(str(raw))
    except ValueError as exc:
        raise ValueError(f"{spec.key}: {exc}") from None


def resolve_options(style: Mapping[str, object], overrides: Mapping[str, object]) -> Options:
    """Defaults, then the style file, then --set; every problem is reported at once."""
    merged: dict[str, object] = {**DEFAULTS, **style, **overrides}
    problems: list[str] = []
    out: Options = {}
    for key, raw in merged.items():
        spec = OPTIONS.get(key)
        if spec is None:
            close = difflib.get_close_matches(key, list(OPTIONS), n=1)
            hint = f" Did you mean {close[0]}?" if close else ""
            problems.append(f"{key} is not a figure option.{hint} "
                            "Run `onca figures options` to list them.")
            continue
        try:
            out[key] = _coerce(spec, raw)
        except ValueError as exc:
            problems.append(str(exc))
    if problems:
        raise OptionError(problems)
    return out


def _flatten(prefix: str, table: Mapping[str, object], out: dict[str, object]) -> None:
    for k, v in table.items():
        key = f"{prefix}.{k}" if prefix else k
        if isinstance(v, Mapping):
            _flatten(key, v, out)
        else:
            out[key] = v


def load_style_file(path: Path) -> dict[str, object]:
    try:
        data = tomllib.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, tomllib.TOMLDecodeError) as exc:
        raise OptionError([f"Cannot read style file {path.name}: {exc}"]) from exc
    out: dict[str, object] = {}
    _flatten("", data, out)
    return out


def parse_option_set(items: list[str]) -> dict[str, str]:
    out: dict[str, str] = {}
    for item in items:
        key, sep, raw = item.partition("=")
        if not sep or not key.strip():
            raise OptionError([f"--set expects key=value, got {item!r}"])
        out[key.strip()] = raw.strip()
    return out
```

(Format with `ruff format`. If ruff reflows `_o(...)` calls, that is fine.)

- [ ] **Step 6: Run the tests until they pass**

Run: `pixi run pytest tests/figures/test_options.py -q -p no:cacheprovider`
Expected: all pass.

- [ ] **Step 7: Gates and commit**

Run `pixi run lint && pixi run typecheck && pixi run test`.

```bash
git add pixi.toml pixi.lock pyproject.toml src/onca/figures tests/figures
git commit -m "feat: figure options and default theme; add altair and vl-convert"
```

---

### Task 2: Figure input, genome axis, segments, cutoffs, reference lines and header facts

**Files:**
- Modify: `src/onca/evidence/explain.py` (rename `_validation_word` to `validation_word` and update every call site in the file)
- Create: `src/onca/figures/data.py`, `tests/figures/helpers.py`
- Test: `tests/figures/test_data.py`

**Interfaces:**
- Consumes:
  - `read_bundle(evidence_dir, results_path)` and `EvidenceError` (`.kind`: missing/mismatch/damaged).
  - `read_results(path)`, `params_from_results(results) -> dict[str, dict[str, Param]]`.
  - `PARAMS[key].tool`, `value(params, key)`.
  - `chromosome_length(build, chrom)`, `to_ucsc(build)`.
  - `display(kind, value)`.
  - `Options`, from Task 1.
- Produces (in `onca.figures.data`):
  - `FigureError(Exception)`, with `.kind: Literal["missing", "mismatch", "damaged", "results", "zoom"]`.
  - `FigureInput` (frozen dataclass: `results: AnalysisResults`, `bundle: EvidenceBundle`).
  - `load_figure_input(results_path: Path) -> FigureInput`.
  - `AxisChrom` (frozen dataclass: `chromosome: str`, `offset: int`, `length: int`, `band: int`).
  - `genome_axis(build: GenomeBuild, chromosomes: Sequence[str]) -> list[AxisChrom]`.
  - `Cutoffs` (frozen dataclass: `ploidy: float | None`, `baseline: int | None`, `gain: float | None`, `loss: float | None`, `amplification: float | None`, `deep: float`).
  - `cutoffs(inp: FigureInput) -> Cutoffs`.
  - `segment_rows(inp: FigureInput, opts: Options) -> list[dict[str, Any]]`.
    - Keys: `segment_id`, `chromosome`, `start`, `end`, `x`, `x2`, `total_cn`, `shown_cn`, `capped`, `major_cn`, `minor_cn`, `shown_major`, `shown_minor`, `loh`, `cls`, `where`, `cn_text`.
  - `reference_lines(inp: FigureInput) -> list[dict[str, Any]]`.
    - Keys: `name`, `value`, `label`.
  - `header_facts(inp: FigureInput) -> dict[str, str]`.
    - Keys: `sample`, `build`, `onca_version`, `custom`, `ploidy`, `wgd`, `fga`, `aneuploidy_score`.
  - `finding_text(f: Finding) -> str`.
  - `has_allele_data(inp: FigureInput) -> bool`.
- Bundle table cells are strings when read from disk ("" means missing; "true"/"false" are flags). Convert them with `_num` and `_flag`.

- [ ] **Step 1: Make `validation_word` public**

In `src/onca/evidence/explain.py`, rename `def _validation_word(` to `def validation_word(` and replace every `_validation_word(` call in that file. Run `pixi run pytest tests/evidence tests/agent -q -p no:cacheprovider`. Expected: all pass.

- [ ] **Step 2: Write the test helpers**

`tests/figures/helpers.py`:

```python
"""Synthetic analysed tumours written to disk, so figures read real bundles (strings)."""

from __future__ import annotations

from pathlib import Path

from onca.evidence.build import run_analysis_with_evidence
from onca.evidence.bundle import write_bundle
from onca.figures.data import FigureInput, load_figure_input
from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length
from onca.models import TumourProfile
from onca.results import write_results
from onca.tools.registry import default_tools
from tests.helpers import SegmentSpec, busy_profile, make_profile
from tests.test_cin_signatures import FakeBackend


def focal_profile(label: str = "synthetic", alleles: bool = True) -> TumourProfile:
    """Diploid genome with an amplification over CCND1 (chr11) and a homozygous deletion over
    CDKN2A (chr9), hg38, plus chrX."""
    b = GenomeBuild.GRCH38

    def seg(c: str, s: int, e: int, ma: float, mi: float) -> SegmentSpec:
        return (c, s, e, ma + mi, ma if alleles else None, mi if alleles else None)

    specs: list[SegmentSpec] = []
    for c in (*AUTOSOMES, "X"):
        n = chromosome_length(b, c)
        if c == "11":
            specs += [seg(c, 1, 69_000_000, 1, 1), seg(c, 69_000_001, 70_500_000, 8, 2),
                      seg(c, 70_500_001, n, 1, 1)]
        elif c == "9":
            specs += [seg(c, 1, 21_900_000, 1, 1), seg(c, 21_900_001, 22_100_000, 0, 0),
                      seg(c, 22_100_001, n, 1, 1)]
        else:
            specs.append(seg(c, 1, n, 1, 1))
    return make_profile(specs, build=b, label=label)


def written(tmp_path: Path, profile: TumourProfile | None = None) -> Path:
    results, bundle = run_analysis_with_evidence(
        profile or busy_profile(), default_tools(FakeBackend())
    )
    out = tmp_path / "o"
    out.mkdir(parents=True, exist_ok=True)
    write_results(results, out / "results.json")
    write_bundle(bundle, out, out / "results.json")
    return out / "results.json"


def figure_input(tmp_path: Path, profile: TumourProfile | None = None) -> FigureInput:
    return load_figure_input(written(tmp_path, profile))
```

(If `run_analysis_with_evidence` needs `cancer_type=` to run the tools, pass `cancer_type="BRCA"`; match `tests/evidence/test_bundle.py`.)

- [ ] **Step 3: Write the failing tests**

`tests/figures/test_data.py`:

```python
import shutil
from pathlib import Path

import pytest

from onca.figures.data import (
    FigureError,
    cutoffs,
    genome_axis,
    has_allele_data,
    header_facts,
    load_figure_input,
    reference_lines,
    segment_rows,
)
from onca.figures.options import resolve_options
from onca.genome import GenomeBuild, chromosome_length
from tests.figures.helpers import figure_input, focal_profile, written


def test_axis_lays_chromosomes_end_to_end_in_order() -> None:
    axis = genome_axis(GenomeBuild.GRCH38, ("1", "2", "X"))
    assert [a.chromosome for a in axis] == ["1", "2", "X"]
    assert axis[1].offset == chromosome_length(GenomeBuild.GRCH38, "1")
    assert axis[2].offset == axis[1].offset + axis[1].length
    assert [a.band for a in axis] == [0, 1, 0]


def test_axis_lengths_follow_the_build() -> None:
    a19 = genome_axis(GenomeBuild.GRCH37, ("1",))[0].length
    a38 = genome_axis(GenomeBuild.GRCH38, ("1",))[0].length
    assert a19 != a38


def test_missing_evidence_is_a_figure_error(tmp_path: Path) -> None:
    results = written(tmp_path)
    shutil.rmtree(results.parent / "evidence")
    with pytest.raises(FigureError) as e:
        load_figure_input(results)
    assert e.value.kind == "missing" and "onca evidence build" in str(e.value)


def test_unreadable_results_is_a_figure_error(tmp_path: Path) -> None:
    p = tmp_path / "results.json"
    p.write_text("{not json", encoding="utf-8")
    with pytest.raises(FigureError) as e:
        load_figure_input(p)
    assert e.value.kind == "results"


def test_segments_get_genome_positions_and_classes(tmp_path: Path) -> None:
    inp = figure_input(tmp_path, focal_profile())
    rows = segment_rows(inp, resolve_options({}, {}))
    amp = next(r for r in rows if r["chromosome"] == "11" and r["total_cn"] == 10.0)
    axis = {a.chromosome: a for a in genome_axis(GenomeBuild.GRCH38, ("1", "11"))}
    assert amp["x"] == axis["11"].offset + 69_000_000 and amp["x2"] == axis["11"].offset + 70_500_000
    assert amp["cls"] == "amplification"
    deep = next(r for r in rows if r["chromosome"] == "9" and r["total_cn"] == 0.0)
    assert deep["cls"] == "deep_deletion" and deep["loh"] is False
    assert amp["where"] == "chr11:69,000,001-70,500,000"


def test_cap_keeps_the_true_value(tmp_path: Path) -> None:
    inp = figure_input(tmp_path, focal_profile())
    rows = segment_rows(inp, resolve_options({}, {"fig.cn_cap": "6"}))
    amp = next(r for r in rows if r["total_cn"] == 10.0)
    assert amp["shown_cn"] == 6.0 and amp["capped"] is True and amp["cn_text"] == "10.00"
    assert amp["shown_major"] == 6.0


def test_chromosome_selection_filters_segments(tmp_path: Path) -> None:
    inp = figure_input(tmp_path, focal_profile())
    rows = segment_rows(inp, resolve_options({}, {"fig.chromosomes": "11"}))
    assert {r["chromosome"] for r in rows} == {"11"}
    assert rows[0]["x"] == 0  # chr11 is now first on the axis


def test_reference_lines_use_the_values_actually_used(tmp_path: Path) -> None:
    inp = figure_input(tmp_path, focal_profile())
    lines = {r["name"]: r for r in reference_lines(inp)}
    cut = cutoffs(inp)
    assert lines["baseline"]["value"] == cut.baseline == 2
    assert lines["amplification"]["value"] == pytest.approx(2 * cut.ploidy)
    assert lines["deep_deletion"]["value"] == 0.5
    assert "custom" not in lines["gain"]["label"]


def test_header_facts_name_the_sample_and_validation(tmp_path: Path) -> None:
    inp = figure_input(tmp_path, focal_profile(label="T1"))
    h = header_facts(inp)
    assert h["sample"] == "T1" and h["build"] == "hg38"
    assert "validated" in h["wgd"] and h["custom"] == ""


def test_allele_data_detection(tmp_path: Path) -> None:
    assert has_allele_data(figure_input(tmp_path / "a", focal_profile()))
    assert not has_allele_data(figure_input(tmp_path / "b", focal_profile(alleles=False)))
```

- [ ] **Step 4: Run them to see them fail**

Run: `pixi run pytest tests/figures/test_data.py -q -p no:cacheprovider`
Expected: ImportError for `onca.figures.data`.

- [ ] **Step 5: Implement `data.py` (part 1)**

```python
"""Figure data: tidy plotting tables built only from results.json and the evidence bundle
(figures spec §3-§4). No plotting library is imported here; charts.py draws these tables."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Literal

from onca.analysis import params_from_results
from onca.evidence.bundle import EvidenceError, read_bundle
from onca.evidence.explain import validation_word
from onca.evidence.model import EvidenceBundle, Finding
from onca.figures.options import Options
from onca.genome import GenomeBuild, chromosome_length, to_ucsc
from onca.params import PARAMS, value
from onca.precision import display
from onca.results import AnalysisResults, read_results

FigureErrorKind = Literal["missing", "mismatch", "damaged", "results", "zoom"]


class FigureError(Exception):
    def __init__(self, kind: FigureErrorKind, message: str) -> None:
        super().__init__(message)
        self.kind: FigureErrorKind = kind


@dataclass(frozen=True)
class FigureInput:
    results: AnalysisResults
    bundle: EvidenceBundle


def load_figure_input(results_path: Path) -> FigureInput:
    try:
        results = read_results(results_path)
    except (OSError, ValueError) as exc:  # pydantic's ValidationError is a ValueError
        raise FigureError(
            "results", f"Cannot read {results_path.name} ({exc}). Re-run `onca analyse`."
        ) from exc
    try:
        bundle = read_bundle(results_path.parent / "evidence", results_path)
    except EvidenceError as exc:
        raise FigureError(exc.kind, str(exc)) from exc
    return FigureInput(results, bundle)


def _num(x: object) -> float | None:
    if x is None or x == "":
        return None
    return float(x)  # type: ignore[arg-type]


def _flag(x: object) -> bool | None:
    if x is None or x == "":
        return None
    if isinstance(x, bool):
        return x
    return str(x).strip().lower() == "true"


@dataclass(frozen=True)
class AxisChrom:
    chromosome: str
    offset: int
    length: int
    band: int


def genome_axis(build: GenomeBuild, chromosomes: Sequence[str]) -> list[AxisChrom]:
    """Chromosomes end to end, in the given (canonical) order; offsets are 0-based bp."""
    out: list[AxisChrom] = []
    offset = 0
    for i, c in enumerate(chromosomes):
        n = chromosome_length(build, c)
        out.append(AxisChrom(c, offset, n, i % 2))
        offset += n
    return out


def _findings(inp: FigureInput) -> dict[str, Finding]:
    return {f.id: f for f in inp.bundle.findings}


def _param(inp: FigureInput, key: str) -> tuple[float, bool]:
    """(value used, whether it was a custom value)."""
    overrides = params_from_results(inp.results).get(PARAMS[key].tool, {})
    return value(overrides, key), key in overrides


@dataclass(frozen=True)
class Cutoffs:
    ploidy: float | None
    baseline: int | None
    gain: float | None
    loss: float | None
    amplification: float | None
    deep: float


def cutoffs(inp: FigureInput) -> Cutoffs:
    ploidy_f = _findings(inp).get("ploidy")
    ploidy = _num(ploidy_f.value) if ploidy_f and ploidy_f.status == "ok" else None
    segs = inp.bundle.tables.get("segments", [])
    base_raw = _num(segs[0]["baseline"]) if segs else None
    baseline = int(base_raw) if base_raw is not None else None
    deep, _ = _param(inp, "gene.deep_deletion_cn")
    factor, _ = _param(inp, "gene.amp_ploidy_factor")
    gain_off, _ = _param(inp, "arm.gain_offset")
    loss_off, _ = _param(inp, "arm.loss_offset")
    return Cutoffs(
        ploidy=ploidy,
        baseline=baseline,
        gain=None if baseline is None else baseline + gain_off,
        loss=None if baseline is None else baseline - loss_off,
        amplification=None if ploidy is None else factor * ploidy,
        deep=deep,
    )


def _class(total: float, state: str, cut: Cutoffs) -> str:
    if total < cut.deep:
        return "deep_deletion"
    if cut.amplification is not None and total >= cut.amplification:
        return "amplification"
    return state


def _where(chrom: str, start: int, end: int) -> str:
    return f"chr{chrom}:{display('coordinate', start)}-{display('coordinate', end)}"


def segment_rows(inp: FigureInput, opts: Options) -> list[dict[str, Any]]:
    chroms = opts["fig.chromosomes"]
    assert isinstance(chroms, tuple)
    axis = {a.chromosome: a for a in genome_axis(inp.results.build, chroms)}
    cap = float(opts["fig.cn_cap"])  # type: ignore[arg-type]
    cut = cutoffs(inp)
    rows: list[dict[str, Any]] = []
    for r in inp.bundle.tables.get("segments", []):
        a = axis.get(str(r["chromosome"]))
        total = _num(r["total_cn"])
        if a is None or total is None:
            continue
        start, end = int(float(r["start"])), int(float(r["end"]))
        major, minor = _num(r["major_cn"]), _num(r["minor_cn"])
        rows.append(
            {
                "segment_id": str(r["segment_id"]),
                "chromosome": a.chromosome,
                "start": start,
                "end": end,
                "x": a.offset + start - 1,
                "x2": a.offset + end,
                "total_cn": total,
                "shown_cn": min(total, cap),
                "capped": total > cap,
                "major_cn": major,
                "minor_cn": minor,
                "shown_major": None if major is None else min(major, cap),
                "shown_minor": None if minor is None else min(minor, cap),
                "loh": _flag(r["loh"]),
                "cls": _class(total, str(r["state"]), cut),
                "where": _where(a.chromosome, start, end),
                "cn_text": display("copy_number", total),
            }
        )
    return rows


def has_allele_data(inp: FigureInput) -> bool:
    return any(_num(r["major_cn"]) is not None for r in inp.bundle.tables.get("segments", []))


def reference_lines(inp: FigureInput) -> list[dict[str, Any]]:
    cut = cutoffs(inp)
    out: list[dict[str, Any]] = []

    def add(name: str, val: float | None, label: str, *keys: str) -> None:
        if val is None:
            return
        custom = any(_param(inp, k)[1] for k in keys)
        out.append({"name": name, "value": val, "label": label + (" (custom)" if custom else "")})

    if cut.baseline is not None:
        add("baseline", cut.baseline, f"baseline {cut.baseline} copies")
        add("gain", cut.gain, f"arm gain cutoff {display('copy_number', cut.gain)}",
            "arm.gain_offset")
        add("loss", cut.loss, f"arm loss cutoff {display('copy_number', cut.loss)}",
            "arm.loss_offset")
    if cut.amplification is not None and cut.ploidy is not None:
        factor, _ = _param(inp, "gene.amp_ploidy_factor")
        add("amplification", cut.amplification,
            f"amplification cutoff {factor:g} x ploidy = "
            f"{display('copy_number', cut.amplification)}", "gene.amp_ploidy_factor")
    add("deep_deletion", cut.deep, f"deep-deletion cutoff {display('copy_number', cut.deep)}",
        "gene.deep_deletion_cn")
    return out


def finding_text(f: Finding) -> str:
    if f.status != "ok":
        return f"{f.title}: not available ({f.reason or f.status})"
    shown = f.display if not f.call or f.call in f.display else f"{f.call}, {f.display}"
    return f"{f.title}: {shown} ({validation_word(f)})"


def header_facts(inp: FigureInput) -> dict[str, str]:
    r = inp.results
    found = _findings(inp)
    facts = {
        "sample": r.sample_label,
        "build": to_ucsc(r.build),
        "onca_version": r.onca_version,
        "custom": "custom parameters" if params_from_results(r) else "",
    }
    for fid in ("ploidy", "wgd", "fga", "aneuploidy_score"):
        f = found.get(fid)
        facts[fid] = finding_text(f) if f else "not available"
    return facts
```

- [ ] **Step 6: Run the tests until they pass**

Run: `pixi run pytest tests/figures/test_data.py -q -p no:cacheprovider`
Expected: all pass.
- If the WGD finding's `call`/`display` wording differs, keep `finding_text` as written. The test only checks that "validated" appears.
- If the segments table names the column differently from the code, use the real name from `COLUMNS["segments"]` in `onca/evidence/model.py`. Do not change the bundle.

- [ ] **Step 7: Gates and commit**

Run `pixi run lint && pixi run typecheck && pixi run test`.

```bash
git add src/onca/evidence/explain.py src/onca/figures/data.py tests/figures
git commit -m "feat: figure data for the genome axis, segments, cutoffs and header facts"
```

---

### Task 3: Arms, regions, genes, gaps and zoom (figure data, part 2)

**Files:**
- Modify: `src/onca/figures/data.py`
- Test: `tests/figures/test_data_calls.py`

**Interfaces:**
- Consumes: Task 2's `FigureInput`, `_num`, `_flag`, `_findings`, `_where`, `genome_axis`, `cutoffs`, and `Options`.
- Produces (in `onca.figures.data`):
  - `Gap` (frozen dataclass: `message: str`).
  - `arm_rows(inp) -> list[dict[str, Any]] | Gap`.
    - Keys: `arm`, `chromosome`, `side`, `call`, `pct_text`, `borderline`, `changes`, `tooltip`.
  - `region_rows(inp, opts) -> list[dict[str, Any]] | Gap`.
    - Keys: `region_id`, `type`, `chromosome`, `start`, `end`, `x`, `x2`, `peak_cn`, `genes`, `title`, `label`.
  - `gene_rows(inp, opts) -> list[dict[str, Any]] | Gap`.
    - Keys: `symbol`, `chromosome`, `start`, `end`, `x`, `state`, `copy_number`, `region_id`, `label`, `tooltip`.
  - `Zoom` (frozen dataclass: `kind: Literal["chromosome", "region"]`, `target: str`).
  - `parse_zoom(words: Sequence[str]) -> Zoom`.
  - `Window` (frozen dataclass: `chromosome: str`, `start: int`, `end: int`, `title: str`).
  - `zoom_window(inp, zoom) -> Window`, raising `FigureError("zoom", ...)` that lists the valid choices.
  - `zoom_rows(inp, window, opts) -> dict[str, list[dict[str, Any]]]`.
    - Keys: `segments`, `genes`, `regions`. Positions are in bp on the window's chromosome (`x`, `x2`); every panel gene in the window is included.
- `GENE_SELECTION: dict[str, frozenset[str]]`:
  - `altered` → amplification, deep_deletion
  - `amplified` → amplification
  - `deleted` → deep_deletion
  - `changed` → those two plus gain and loss
  - `none` → empty
- Label thinning: within each chromosome, rank the selected genes by:
  1. amplification or deep deletion first;
  2. then larger `abs(copy_number - baseline)`;
  3. then symbol.

  The first `fig.max_gene_labels` get `label: True`.
- Gaps: a tool missing, skipped or failed gives `Gap("<what> not available: <reason>")`.
  - arms ← `aneuploidy`;
  - regions and genes ← `gene_cn`.

- [ ] **Step 1: Write the failing tests**

`tests/figures/test_data_calls.py`:

```python
from pathlib import Path

import pytest

from onca.figures.data import (
    FigureError,
    FigureInput,
    Gap,
    arm_rows,
    gene_rows,
    parse_zoom,
    region_rows,
    zoom_rows,
    zoom_window,
)
from onca.figures.options import resolve_options
from onca.tools.base import ToolStatus
from tests.figures.helpers import figure_input, focal_profile
from tests.helpers import busy_profile

DEFAULT = resolve_options({}, {})


def test_arms_carry_call_percent_and_flags(tmp_path: Path) -> None:
    rows = arm_rows(figure_input(tmp_path, busy_profile()))
    assert not isinstance(rows, Gap)
    assert len(rows) >= 39 - 5  # acrocentric p arms may be absent
    one = rows[0]
    assert {"arm", "side", "call", "pct_text", "borderline", "changes"} <= set(one)
    assert one["call"] in {"gain", "loss", "neutral", "not_called"}
    assert one["side"] in {"p", "q"}


def test_regions_and_genes_match_the_bundle(tmp_path: Path) -> None:
    inp = figure_input(tmp_path, focal_profile())
    regions = region_rows(inp, DEFAULT)
    assert not isinstance(regions, Gap)
    types = {r["type"] for r in regions}
    assert types == {"amplification", "deep_deletion"}
    genes = gene_rows(inp, DEFAULT)
    assert not isinstance(genes, Gap)
    by = {g["symbol"]: g for g in genes}
    assert by["CCND1"]["state"] == "amplification" and by["CCND1"]["label"] is True
    assert by["CDKN2A"]["state"] == "deep_deletion"
    assert by["CCND1"]["region_id"] in {r["region_id"] for r in regions}


def test_gene_selection_option(tmp_path: Path) -> None:
    inp = figure_input(tmp_path, focal_profile())
    amp_only = gene_rows(inp, resolve_options({}, {"fig.genes": "amplified"}))
    assert not isinstance(amp_only, Gap)
    assert {g["state"] for g in amp_only} == {"amplification"}
    assert gene_rows(inp, resolve_options({}, {"fig.genes": "none"})) == []


def test_label_thinning_keeps_the_most_extreme(tmp_path: Path) -> None:
    inp = figure_input(tmp_path, focal_profile())
    rows = gene_rows(inp, resolve_options({}, {"fig.max_gene_labels": "1"}))
    assert not isinstance(rows, Gap)
    per_chrom: dict[str, int] = {}
    for g in rows:
        per_chrom[g["chromosome"]] = per_chrom.get(g["chromosome"], 0) + int(g["label"])
    assert max(per_chrom.values()) == 1


def test_no_regions_called_is_an_empty_list(tmp_path: Path) -> None:
    assert region_rows(figure_input(tmp_path, busy_profile()), DEFAULT) == []


def test_skipped_tool_becomes_a_labelled_gap(tmp_path: Path) -> None:
    inp = figure_input(tmp_path, focal_profile())
    r = inp.results.tool_results["aneuploidy"]
    skipped = r.model_copy(update={"status": ToolStatus.SKIPPED, "reason": "too few arms"})
    results = inp.results.model_copy(
        update={"tool_results": {**inp.results.tool_results, "aneuploidy": skipped}}
    )
    gap = arm_rows(FigureInput(results, inp.bundle))
    assert isinstance(gap, Gap) and gap.message == "arm calls not available: too few arms"


@pytest.mark.parametrize(
    ("words", "kind", "target"),
    [(["chr11"], "chromosome", "11"), (["X"], "chromosome", "X"), (["region", "r1"], "region", "r1")],
)
def test_parse_zoom(words: list[str], kind: str, target: str) -> None:
    z = parse_zoom(words)
    assert (z.kind, z.target) == (kind, target)


def test_zoom_region_pads_and_lists_all_genes(tmp_path: Path) -> None:
    inp = figure_input(tmp_path, focal_profile())
    regions = region_rows(inp, DEFAULT)
    assert not isinstance(regions, Gap)
    amp = next(r for r in regions if r["type"] == "amplification")
    w = zoom_window(inp, parse_zoom(["region", amp["region_id"]]))
    assert w.chromosome == "11" and w.start < amp["start"] and w.end > amp["end"]
    rows = zoom_rows(inp, w, DEFAULT)
    assert "CCND1" in {g["symbol"] for g in rows["genes"]}
    assert all(w.start <= s["x2"] and s["x"] <= w.end for s in rows["segments"])


def test_unknown_zoom_target_lists_choices(tmp_path: Path) -> None:
    inp = figure_input(tmp_path, focal_profile())
    with pytest.raises(FigureError) as e:
        zoom_window(inp, parse_zoom(["chr99"]))
    assert e.value.kind == "zoom" and "chr1" in str(e.value)
    with pytest.raises(FigureError) as e2:
        zoom_window(inp, parse_zoom(["region", "nope"]))
    assert "onca explain" in str(e2.value)
```

- [ ] **Step 2: Run them to see them fail**

Run: `pixi run pytest tests/figures/test_data_calls.py -q -p no:cacheprovider`
Expected: ImportError (the names do not exist yet).

- [ ] **Step 3: Implement (append to `data.py`)**

```python
from onca.tools.base import ToolStatus  # add to the imports at the top

GENE_SELECTION: dict[str, frozenset[str]] = {
    "altered": frozenset({"amplification", "deep_deletion"}),
    "amplified": frozenset({"amplification"}),
    "deleted": frozenset({"deep_deletion"}),
    "changed": frozenset({"amplification", "deep_deletion", "gain", "loss"}),
    "none": frozenset(),
}
_STATE_WORDS = {
    "amplification": "amplification",
    "deep_deletion": "deep deletion",
    "gain": "gain",
    "loss": "loss",
    "neutral": "neutral",
    "not_called": "not called",
}


@dataclass(frozen=True)
class Gap:
    message: str


def _gap(inp: FigureInput, tool: str, what: str) -> Gap | None:
    r = inp.results.tool_results.get(tool)
    if r is None:
        return Gap(f"{what} not available: the {tool} tool was not run")
    if r.status is not ToolStatus.OK:
        return Gap(f"{what} not available: {r.reason or r.status.value}")
    return None


def arm_rows(inp: FigureInput) -> list[dict[str, Any]] | Gap:
    gap = _gap(inp, "aneuploidy", "arm calls")
    if gap:
        return gap
    found = _findings(inp)
    rows: list[dict[str, Any]] = []
    for r in inp.bundle.tables.get("arms", []):
        arm = str(r["arm"])
        call = str(r["call"]) or "not_called"
        gained, lost = _num(r["gained_fraction"]), _num(r["lost_fraction"])
        if call == "gain":
            measured = gained
        elif call == "loss":
            measured = lost
        else:
            measured = max(gained or 0.0, lost or 0.0) if gained is not None else None
        f = found.get(f"arm:{arm}")
        changes = f is not None and f.sensitivity.status == "changes"
        pct = display("fraction", measured) if measured is not None else ""
        rows.append(
            {
                "arm": arm,
                "chromosome": str(r["chromosome"]),
                "side": arm[-1],
                "call": call,
                "pct_text": pct,
                "borderline": _flag(r["borderline"]) is True,
                "changes": changes,
                "tooltip": f"Arm {arm}: {_STATE_WORDS.get(call, call)}"
                + (f", {pct} of the arm" if pct else "")
                + (" (borderline)" if _flag(r["borderline"]) else "")
                + (" (changes under sensitivity)" if changes else ""),
            }
        )
    return rows


def region_rows(inp: FigureInput, opts: Options) -> list[dict[str, Any]] | Gap:
    gap = _gap(inp, "gene_cn", "amplified and deleted regions")
    if gap:
        return gap
    chroms = opts["fig.chromosomes"]
    assert isinstance(chroms, tuple)
    axis = {a.chromosome: a for a in genome_axis(inp.results.build, chroms)}
    found = _findings(inp)
    rows: list[dict[str, Any]] = []
    for r in inp.bundle.tables.get("regions", []):
        a = axis.get(str(r["chromosome"]))
        if a is None:
            continue
        start, end = int(float(r["start"])), int(float(r["end"]))
        rid = str(r["region_id"])
        f = found.get(f"region:{rid}")
        word = validation_word(f) if f else "not validated"
        genes = [g for g in str(r.get("genes", "")).split(";") if g]
        rows.append(
            {
                "region_id": rid,
                "type": str(r["type"]),
                "chromosome": a.chromosome,
                "start": start,
                "end": end,
                "x": a.offset + start - 1,
                "x2": a.offset + end,
                "peak_cn": _num(r["peak_cn"]),
                "genes": ", ".join(genes) if genes else "no panel genes",
                "title": f"{_STATE_WORDS.get(str(r['type']), str(r['type']))} region "
                f"{_where(a.chromosome, start, end)} ({word})",
                "label": rid,
            }
        )
    return rows


def gene_rows(inp: FigureInput, opts: Options) -> list[dict[str, Any]] | Gap:
    gap = _gap(inp, "gene_cn", "gene calls")
    if gap:
        return gap
    chroms = opts["fig.chromosomes"]
    assert isinstance(chroms, tuple)
    axis = {a.chromosome: a for a in genome_axis(inp.results.build, chroms)}
    wanted = GENE_SELECTION[str(opts["fig.genes"])]
    baseline = cutoffs(inp).baseline or 2
    rows: list[dict[str, Any]] = []
    for r in inp.bundle.tables.get("genes", []):
        state = str(r["state"])
        a = axis.get(str(r["chromosome"]))
        if a is None or state not in wanted:
            continue
        start, end = int(float(r["start"])), int(float(r["end"]))
        cn = _num(r["copy_number"])
        rows.append(
            {
                "symbol": str(r["symbol"]),
                "chromosome": a.chromosome,
                "start": start,
                "end": end,
                "x": a.offset + (start + end) // 2,
                "state": state,
                "copy_number": cn,
                "region_id": str(r["region_id"]) or None,
                "label": False,
                "tooltip": f"{r['symbol']}: {_STATE_WORDS.get(state, state)}, "
                f"{display('copy_number', cn)} copies (not validated)",
            }
        )
    limit = int(opts["fig.max_gene_labels"])  # type: ignore[call-overload]
    by_chrom: dict[str, list[dict[str, Any]]] = {}
    for g in rows:
        by_chrom.setdefault(g["chromosome"], []).append(g)
    for genes in by_chrom.values():
        genes.sort(
            key=lambda g: (
                g["state"] not in ("amplification", "deep_deletion"),
                -abs((g["copy_number"] or baseline) - baseline),
                g["symbol"],
            )
        )
        for g in genes[:limit]:
            g["label"] = True
    return rows


@dataclass(frozen=True)
class Zoom:
    kind: Literal["chromosome", "region"]
    target: str


def parse_zoom(words: Sequence[str]) -> Zoom:
    if len(words) == 2 and words[0].lower() == "region":
        return Zoom("region", words[1])
    if len(words) == 1:
        w = words[0]
        name = w[3:] if w.lower().startswith("chr") else w
        return Zoom("chromosome", name.upper() if name.lower() == "x" else name)
    raise FigureError("zoom", "Use --zoom chr<N> (e.g. chr11) or --zoom region <region id>.")


@dataclass(frozen=True)
class Window:
    chromosome: str
    start: int
    end: int
    title: str


def zoom_window(inp: FigureInput, zoom: Zoom) -> Window:
    build = inp.results.build
    if zoom.kind == "chromosome":
        present = sorted(
            {str(r["chromosome"]) for r in inp.bundle.tables.get("segments", [])},
            key=lambda c: (not c.isdigit(), int(c) if c.isdigit() else 0, c),
        )
        if zoom.target not in present:
            choices = ", ".join(f"chr{c}" for c in present)
            raise FigureError(
                "zoom",
                f"chr{zoom.target} is not in this analysis. Choose one of: {choices}.",
            )
        n = chromosome_length(build, zoom.target)
        return Window(zoom.target, 1, n, f"Chromosome {zoom.target}")
    regions = {str(r["region_id"]): r for r in inp.bundle.tables.get("regions", [])}
    r = regions.get(zoom.target)
    if r is None:
        raise FigureError(
            "zoom",
            f"No region called {zoom.target}. Run `onca explain <results.json> --list` "
            "to see the region ids.",
        )
    chrom, start, end = str(r["chromosome"]), int(float(r["start"])), int(float(r["end"]))
    pad = max(1_000_000, (end - start) // 2)
    n = chromosome_length(build, chrom)
    return Window(
        chrom, max(1, start - pad), min(n, end + pad), f"Region {zoom.target}"
    )


def zoom_rows(inp: FigureInput, window: Window, opts: Options) -> dict[str, list[dict[str, Any]]]:
    cap = float(opts["fig.cn_cap"])  # type: ignore[arg-type]
    cut = cutoffs(inp)

    def inside(r: dict[str, Any]) -> bool:
        return (
            str(r["chromosome"]) == window.chromosome
            and int(float(r["start"])) <= window.end
            and int(float(r["end"])) >= window.start
        )

    segments = []
    for r in inp.bundle.tables.get("segments", []):
        total = _num(r["total_cn"])
        if not inside(r) or total is None:
            continue
        start, end = int(float(r["start"])), int(float(r["end"]))
        segments.append(
            {
                "segment_id": str(r["segment_id"]),
                "x": max(start, window.start),
                "x2": min(end, window.end),
                "total_cn": total,
                "shown_cn": min(total, cap),
                "capped": total > cap,
                "cls": _class(total, str(r["state"]), cut),
                "where": _where(window.chromosome, start, end),
                "cn_text": display("copy_number", total),
            }
        )
    genes = []
    for r in inp.bundle.tables.get("genes", []):
        if not inside(r):
            continue
        start, end = int(float(r["start"])), int(float(r["end"]))
        state = str(r["state"])
        cn = _num(r["copy_number"])
        genes.append(
            {
                "symbol": str(r["symbol"]),
                "x": (start + end) // 2,
                "state": state,
                "copy_number": cn,
                "label": f"{r['symbol']} ({_STATE_WORDS.get(state, state)})",
                "tooltip": f"{r['symbol']} {_where(window.chromosome, start, end)}: "
                f"{_STATE_WORDS.get(state, state)}, {display('copy_number', cn)} copies",
            }
        )
    regions = [
        {
            "region_id": str(r["region_id"]),
            "type": str(r["type"]),
            "x": max(int(float(r["start"])), window.start),
            "x2": min(int(float(r["end"])), window.end),
        }
        for r in inp.bundle.tables.get("regions", [])
        if inside(r)
    ]
    return {"segments": segments, "genes": genes, "regions": regions}
```

Note: a deleted arm's `call` cell may be empty when the arm is not called. That is why `call = ... or "not_called"`. Verify the real values of the arms `call` and `called` columns against `COLUMNS["arms"]` and adjust if they differ.

- [ ] **Step 4: Run the tests until they pass**

Run: `pixi run pytest tests/figures -q -p no:cacheprovider`
Expected: all pass. If CDKN2A or CCND1 sit at slightly different hg38 coordinates in the gene panel, widen the synthetic segments in `focal_profile` until both genes lie fully inside them. Do not change the assertions.

- [ ] **Step 5: Gates and commit**

Run `pixi run lint && pixi run typecheck && pixi run test`.

```bash
git add src/onca/figures/data.py tests/figures/test_data_calls.py tests/figures/helpers.py
git commit -m "feat: figure data for arms, regions, genes, zoom windows and labelled gaps"
```

---

### Task 4: Charts for figure 1 (genome-wide copy number) and figure 2 (arm map)

**Files:**
- Create: `src/onca/figures/charts.py`
- Test: `tests/figures/test_charts.py`

**Interfaces:**
- Consumes: everything from `onca.figures.data` (Tasks 2–3), plus `theme` and `Options`.
- Produces:
  - `charts.Chart = alt.TopLevelMixin`
  - `charts.title_block(inp, opts, default: str, extra: list[str]) -> alt.TitleParams`. The title comes from `fig.title`, or `default + " - " + sample`. The subtitle lines:
    - extra facts;
    - `"<build>, Onca <version>"`;
    - `"custom parameters"` when present.
  - `charts.class_scale(opts) -> alt.Scale`. The domain is `["amplification", "gain", "neutral", "loss", "deep_deletion"]`, with the option colours as the range.
  - `charts.gap_chart(gap: Gap, opts) -> alt.Chart`: a text mark showing `gap.message`.
  - `charts.copy_number_chart(inp, opts) -> Chart` (figure 1).
  - `charts.arm_map_chart(inp, opts) -> Chart` (figure 2).
- Every chart uses inline data (`alt.Data(values=rows)`), never URLs.
- Visual constants come only from `theme` or `opts`.
- Figure 1 adds `alt.selection_interval(bind="scales", encodings=["x"])`, named `zoom_x`, for interactive zoom along the genome.

- [ ] **Step 1: Write the failing tests**

`tests/figures/test_charts.py`:

```python
import json
from pathlib import Path
from typing import Any

from onca.figures.charts import arm_map_chart, copy_number_chart
from onca.figures.options import resolve_options
from tests.figures.helpers import figure_input, focal_profile

DEFAULT = resolve_options({}, {})


def _spec(chart: Any) -> dict[str, Any]:
    spec: dict[str, Any] = chart.to_dict()
    return spec


def _text(spec: dict[str, Any]) -> str:
    return json.dumps(spec)


def test_figure1_has_segments_reference_lines_and_zoom(tmp_path: Path) -> None:
    spec = _spec(copy_number_chart(figure_input(tmp_path, focal_profile(label="T1")), DEFAULT))
    s = _text(spec)
    assert "shown_cn" in s and "baseline 2 copies" in s and "zoom_x" in s
    assert "T1" in s and "hg38" in s
    assert '"url"' not in s  # data inline only


def test_figure1_marks_capped_segments_with_true_value(tmp_path: Path) -> None:
    opts = resolve_options({}, {"fig.cn_cap": "6"})
    s = _text(_spec(copy_number_chart(figure_input(tmp_path, focal_profile()), opts)))
    assert '"capped": true' in s and "10.00" in s


def test_figure1_without_allele_data_says_so(tmp_path: Path) -> None:
    inp = figure_input(tmp_path, focal_profile(alleles=False))
    s = _text(_spec(copy_number_chart(inp, DEFAULT)))
    assert "Allele-specific copy number not available" in s


def test_figure1_allele_track_can_be_turned_off(tmp_path: Path) -> None:
    opts = resolve_options({}, {"fig.show_allele_track": "false"})
    s = _text(_spec(copy_number_chart(figure_input(tmp_path, focal_profile()), opts)))
    assert "shown_major" not in s


def test_figure1_uses_option_colours(tmp_path: Path) -> None:
    opts = resolve_options({}, {"fig.colours.loss": "#123456"})
    s = _text(_spec(copy_number_chart(figure_input(tmp_path, focal_profile()), opts)))
    assert "#123456" in s


def test_figure2_tiles_have_call_and_validation(tmp_path: Path) -> None:
    s = _text(_spec(arm_map_chart(figure_input(tmp_path, focal_profile()), DEFAULT)))
    assert "pct_text" in s and "Aneuploidy score" in s and "validated" in s
```

- [ ] **Step 2: Run them to see them fail**

Run: `pixi run pytest tests/figures/test_charts.py -q -p no:cacheprovider`
Expected: ImportError.

- [ ] **Step 3: Implement `charts.py` (figures 1 and 2)**

```python
"""One Altair (Vega-Lite) chart per figure (figures spec §3). No data logic here: every table
comes from onca.figures.data, every visual constant from theme.py or the user's options."""

from __future__ import annotations

from typing import Any

import altair as alt

from onca.figures import data as D
from onca.figures import theme as T
from onca.figures.options import Options

Chart = alt.TopLevelMixin
CLASSES = ["amplification", "gain", "neutral", "loss", "deep_deletion"]
CLASS_WORDS = ["amplification", "gain", "neutral", "loss", "deep deletion"]


def _f(opts: Options, key: str) -> float:
    v = opts[key]
    assert isinstance(v, (int, float))
    return float(v)


def class_scale(opts: Options) -> alt.Scale:
    return alt.Scale(domain=CLASSES, range=[str(opts[f"fig.colours.{c}"]) for c in CLASSES])


def title_block(inp: D.FigureInput, opts: Options, default: str, extra: list[str]) -> alt.TitleParams:
    h = D.header_facts(inp)
    text = str(opts["fig.title"]) or f"{default} - {h['sample']}"
    sub = [*extra, f"{h['build']}, Onca {h['onca_version']}"]
    if h["custom"]:
        sub.append(h["custom"])
    return alt.TitleParams(text=text, subtitle=sub, anchor="start", font=T.FONT,
                           fontSize=_f(opts, "fig.font_size") + 3)


def gap_chart(gap: D.Gap, opts: Options) -> alt.Chart:
    return (
        alt.Chart(alt.Data(values=[{"message": gap.message}]))
        .mark_text(align="left", fontSize=_f(opts, "fig.font_size"), font=T.FONT)
        .encode(text="message:N")
        .properties(width=_f(opts, "fig.width"), height=40)
    )


def _axis_layers(inp: D.FigureInput, opts: Options, y_top: float) -> tuple[alt.Chart, alt.Chart, float]:
    chroms = opts["fig.chromosomes"]
    assert isinstance(chroms, tuple)
    axis = D.genome_axis(inp.results.build, chroms)
    total = float(axis[-1].offset + axis[-1].length) if axis else 1.0
    rows = [
        {"x": a.offset, "x2": a.offset + a.length, "mid": a.offset + a.length / 2,
         "band": a.band, "label": f"chr{a.chromosome}" if a.chromosome != "X" else "chrX"}
        for a in axis
    ]
    x = alt.X("x:Q", scale=alt.Scale(domain=[0, total], nice=False), axis=None)
    bands = (
        alt.Chart(alt.Data(values=rows))
        .mark_rect()
        .encode(x=x, x2="x2:Q",
                color=alt.Color("band:N", scale=alt.Scale(domain=[0, 1], range=list(T.BAND_COLOURS)),
                                legend=None))
    )
    labels = (
        alt.Chart(alt.Data(values=rows))
        .mark_text(baseline="bottom", fontSize=_f(opts, "fig.font_size") - 2, font=T.FONT)
        .encode(x=alt.X("mid:Q", scale=alt.Scale(domain=[0, total], nice=False), axis=None),
                y=alt.datum(y_top), text="label:N")
    )
    return bands, labels, total


def _reference_layer(inp: D.FigureInput, opts: Options, scale: alt.Scale) -> list[alt.Chart]:
    if not opts["fig.show_reference_lines"]:
        return []
    cap = _f(opts, "fig.cn_cap")
    lines = [r for r in D.reference_lines(inp) if r["value"] <= cap]
    base = alt.Chart(alt.Data(values=lines))
    rule = base.mark_rule(strokeDash=T.REFERENCE_DASH, color=T.REFERENCE_COLOUR).encode(
        y=alt.Y("value:Q", scale=scale), tooltip=["label:N"])
    text = base.mark_text(align="left", dx=4, dy=-4, fontSize=_f(opts, "fig.font_size") - 2,
                          color=T.REFERENCE_COLOUR, font=T.FONT).encode(
        x=alt.datum(0), y=alt.Y("value:Q", scale=scale), text="label:N")
    return [rule, text]


def copy_number_chart(inp: D.FigureInput, opts: Options) -> Chart:
    cap = _f(opts, "fig.cn_cap")
    width, height = _f(opts, "fig.width"), _f(opts, "fig.height")
    segs = D.segment_rows(inp, opts)
    bands, labels, total = _axis_layers(inp, opts, cap)
    xscale = alt.Scale(domain=[0, total], nice=False)
    yscale = alt.Scale(domain=[0, cap], nice=False)
    zoom = alt.selection_interval(bind="scales", encodings=["x"], name="zoom_x")
    tip = [alt.Tooltip("where:N", title="segment"), alt.Tooltip("cn_text:N", title="copy number"),
           alt.Tooltip("cls:N", title="state"), alt.Tooltip("segment_id:N", title="id")]
    seg_base = alt.Chart(alt.Data(values=segs))
    seg = seg_base.mark_rule(strokeWidth=T.SEGMENT_WIDTH).encode(
        x=alt.X("x:Q", scale=xscale, axis=None), x2="x2:Q",
        y=alt.Y("shown_cn:Q", scale=yscale, title="Total copy number"),
        color=alt.Color("cls:N", scale=class_scale(opts), title="State",
                        legend=alt.Legend(labelExpr=_legend_expr())),
        tooltip=tip,
    )
    capped = seg_base.transform_filter("datum.capped").mark_point(
        shape=T.CAPPED_MARKER, filled=True, color=T.REFERENCE_COLOUR).encode(
        x=alt.X("x:Q", scale=xscale), y=alt.Y("shown_cn:Q", scale=yscale), tooltip=tip)
    capped_text = seg_base.transform_filter("datum.capped").mark_text(
        dy=-10, fontSize=_f(opts, "fig.font_size") - 2, font=T.FONT).encode(
        x=alt.X("x:Q", scale=xscale), y=alt.Y("shown_cn:Q", scale=yscale), text="cn_text:N")
    main = alt.layer(bands, seg, capped, capped_text, *_reference_layer(inp, opts, yscale),
                     labels).properties(width=width, height=height).add_params(zoom)
    h = D.header_facts(inp)
    title = title_block(inp, opts, "Genome-wide copy number", [h["ploidy"], h["wgd"], h["fga"]])
    if not opts["fig.show_allele_track"]:
        return main.properties(title=title)
    return alt.vconcat(main, _allele_track(inp, opts, segs, xscale)).resolve_scale(
        x="shared").properties(title=title)


def _legend_expr() -> str:
    pairs = " : ".join(f"datum.label == '{c}' ? '{w}'" for c, w in zip(CLASSES, CLASS_WORDS))
    return f"{pairs} : datum.label"


def _allele_track(inp: D.FigureInput, opts: Options, segs: list[dict[str, Any]],
                  xscale: alt.Scale) -> alt.Chart:
    width = _f(opts, "fig.width")
    height = _f(opts, "fig.height") * T.ALLELE_TRACK_RATIO
    if not D.has_allele_data(inp):
        return gap_chart(D.Gap("Allele-specific copy number not available"), opts)
    cap = _f(opts, "fig.cn_cap")
    yscale = alt.Scale(domain=[0, cap], nice=False)
    base = alt.Chart(alt.Data(values=segs))
    loh = base.transform_filter("datum.loh").mark_rect(
        opacity=0.25, color=str(opts["fig.colours.loh"])).encode(
        x=alt.X("x:Q", scale=xscale, axis=None), x2="x2:Q", y=alt.datum(0), y2=alt.datum(cap))
    major = base.mark_rule(strokeWidth=T.SEGMENT_WIDTH, color=str(opts["fig.colours.gain"])).encode(
        x=alt.X("x:Q", scale=xscale, axis=None), x2="x2:Q",
        y=alt.Y("shown_major:Q", scale=yscale, title="Major / minor"))
    minor = base.mark_rule(strokeWidth=T.SEGMENT_WIDTH, color=str(opts["fig.colours.loss"])).encode(
        x=alt.X("x:Q", scale=xscale, axis=None), x2="x2:Q",
        y=alt.Y("shown_minor:Q", scale=yscale))
    return alt.layer(loh, major, minor).properties(width=width, height=height)


def arm_map_chart(inp: D.FigureInput, opts: Options) -> Chart:
    h = D.header_facts(inp)
    title = title_block(inp, opts, "Chromosome-arm calls", [h["aneuploidy_score"]])
    rows = D.arm_rows(inp)
    if isinstance(rows, D.Gap):
        return gap_chart(rows, opts).properties(title=title)
    chroms = opts["fig.chromosomes"]
    assert isinstance(chroms, tuple)
    rows = [r for r in rows if r["chromosome"] in chroms]
    order = [c for c in chroms if any(r["chromosome"] == c for r in rows)]
    size = T.ARM_TILE_SIZE
    calls = ["gain", "loss", "neutral", "not_called"]
    colours = [str(opts["fig.colours.gain"]), str(opts["fig.colours.loss"]),
               str(opts["fig.colours.neutral"]), T.NOT_CALLED_COLOUR]
    base = alt.Chart(alt.Data(values=rows)).encode(
        x=alt.X("chromosome:O", sort=order, title="Chromosome"),
        y=alt.Y("side:O", sort=["p", "q"], title="Arm"),
    )
    tiles = base.mark_rect(stroke="black").encode(
        color=alt.Color("call:N", scale=alt.Scale(domain=calls, range=colours), title="Call"),
        strokeWidth=alt.condition("datum.borderline", alt.value(2.5), alt.value(0)),
        tooltip=["tooltip:N"])
    text = base.mark_text(fontSize=_f(opts, "fig.font_size") - 3, font=T.FONT).encode(
        text="pct_text:N")
    marks = base.transform_filter("datum.changes").mark_point(
        shape="diamond", filled=True, size=20, yOffset=-size / 3, color="black").encode(
        tooltip=["tooltip:N"])
    return alt.layer(tiles, text, marks).properties(
        width=size * len(order), height=size * 2, title=title)
```

Notes:
- If an Altair 6 call above has a different keyword name (for example `yOffset` on `mark_point`), use the documented Altair 6 equivalent. The test asserts structure, not exact keywords.
- Line length must stay at 100, so let `ruff format` reflow.

- [ ] **Step 4: Run the tests until they pass**

Run: `pixi run pytest tests/figures/test_charts.py -q -p no:cacheprovider`
Expected: all pass.

- [ ] **Step 5: Gates and commit**

Run `pixi run lint && pixi run typecheck && pixi run test`.

```bash
git add src/onca/figures/charts.py tests/figures/test_charts.py
git commit -m "feat: genome-wide copy-number and arm-map charts"
```

---

### Task 5: Charts for figure 3 (regions and genes) and figure 4 (zoom)

**Files:**
- Modify: `src/onca/figures/charts.py`
- Test: `tests/figures/test_charts.py` (append)

**Interfaces:**
- Consumes: Task 4's `title_block`, `gap_chart`, `class_scale`, `_axis_layers`, `_reference_layer`, `_f`; Task 3's `region_rows`, `gene_rows`, `Window`, `zoom_rows`.
- Produces:
  - `charts.regions_chart(inp, opts) -> Chart` (figure 3);
  - `charts.zoom_chart(inp, window: D.Window, opts) -> Chart` (figure 4);
  - `charts.NO_REGIONS = "No amplified or deep-deleted regions were called"`.

- [ ] **Step 1: Write the failing tests (append to `tests/figures/test_charts.py`)**

Merge these imports into the import block at the top of the file. Ruff rejects imports in the middle of a file.

```python
from onca.figures.charts import NO_REGIONS, regions_chart, zoom_chart
from onca.figures.data import parse_zoom, zoom_window
from tests.helpers import busy_profile
```

Then append the tests:

```python

def test_figure3_has_regions_genes_and_labels(tmp_path: Path) -> None:
    s = _text(_spec(regions_chart(figure_input(tmp_path, focal_profile()), DEFAULT)))
    assert "CCND1" in s and "CDKN2A" in s and "region_id" in s and "not validated" in s


def test_figure3_with_no_regions_says_so(tmp_path: Path) -> None:
    s = _text(_spec(regions_chart(figure_input(tmp_path, busy_profile()), DEFAULT)))
    assert NO_REGIONS in s


def test_figure4_zoom_on_a_chromosome(tmp_path: Path) -> None:
    inp = figure_input(tmp_path, focal_profile())
    w = zoom_window(inp, parse_zoom(["chr11"]))
    s = _text(_spec(zoom_chart(inp, w, DEFAULT)))
    assert "Chromosome 11" in s and "CCND1 (amplification)" in s
```

- [ ] **Step 2: Run them to see them fail**

Run: `pixi run pytest tests/figures/test_charts.py -q -p no:cacheprovider`
Expected: ImportError for `regions_chart`.

- [ ] **Step 3: Implement (append to `charts.py`)**

```python
NO_REGIONS = "No amplified or deep-deleted regions were called"
_REGION_ROWS = ["amplification", "deep_deletion"]


def regions_chart(inp: D.FigureInput, opts: Options) -> Chart:
    title = title_block(inp, opts, "Amplified and deleted regions",
                        ["gene calls and regions are not validated"])
    regions = D.region_rows(inp, opts)
    genes = D.gene_rows(inp, opts)
    for part in (regions, genes):
        if isinstance(part, D.Gap):
            return gap_chart(part, opts).properties(title=title)
    assert not isinstance(regions, D.Gap) and not isinstance(genes, D.Gap)
    if not regions:
        return gap_chart(D.Gap(NO_REGIONS), opts).properties(title=title)
    width, height = _f(opts, "fig.width"), _f(opts, "fig.height") * 0.6
    bands, labels, total = _axis_layers(inp, opts, 0)
    xscale = alt.Scale(domain=[0, total], nice=False)
    y = alt.Y("type:N", sort=_REGION_ROWS, title=None,
              axis=alt.Axis(labelExpr="datum.label == 'deep_deletion' ? 'deep deletion' : datum.label"))
    zoom = alt.selection_interval(bind="scales", encodings=["x"], name="zoom_x3")
    blocks = alt.Chart(alt.Data(values=regions)).mark_rect().encode(
        x=alt.X("x:Q", scale=xscale, axis=None), x2="x2:Q", y=y,
        color=alt.Color("type:N", scale=class_scale(opts), legend=None),
        tooltip=[alt.Tooltip("title:N", title="region"), alt.Tooltip("region_id:N", title="id"),
                 alt.Tooltip("genes:N", title="genes")])
    gene_rows = [g | {"type": g["state"] if g["state"] in _REGION_ROWS else "amplification"}
                 for g in genes]
    gbase = alt.Chart(alt.Data(values=gene_rows))
    ticks = gbase.mark_tick(color="black").encode(
        x=alt.X("x:Q", scale=xscale), y=y, tooltip=["tooltip:N"])
    names = gbase.transform_filter("datum.label").mark_text(
        dy=-12, fontSize=_f(opts, "fig.font_size") - 1, font=T.FONT).encode(
        x=alt.X("x:Q", scale=xscale), y=y, text="symbol:N")
    return alt.layer(bands, blocks, ticks, names).properties(
        width=width, height=height, title=title).add_params(zoom)


def zoom_chart(inp: D.FigureInput, window: D.Window, opts: Options) -> Chart:
    rows = D.zoom_rows(inp, window, opts)
    cap = _f(opts, "fig.cn_cap")
    width, height = _f(opts, "fig.width"), _f(opts, "fig.height")
    title = title_block(inp, opts, window.title,
                        [f"chr{window.chromosome}:{window.start:,}-{window.end:,}"])
    xscale = alt.Scale(domain=[window.start, window.end], nice=False)
    yscale = alt.Scale(domain=[0, cap], nice=False)
    x = alt.X("x:Q", scale=xscale, title=f"Position on chr{window.chromosome} (bp)",
              axis=alt.Axis(format=",d"))
    layers: list[alt.Chart] = []
    if rows["regions"]:
        layers.append(alt.Chart(alt.Data(values=rows["regions"])).mark_rect(opacity=0.15).encode(
            x=x, x2="x2:Q", color=alt.Color("type:N", scale=class_scale(opts), legend=None),
            tooltip=["region_id:N"]))
    seg_base = alt.Chart(alt.Data(values=rows["segments"]))
    layers.append(seg_base.mark_rule(strokeWidth=T.SEGMENT_WIDTH).encode(
        x=x, x2="x2:Q", y=alt.Y("shown_cn:Q", scale=yscale, title="Total copy number"),
        color=alt.Color("cls:N", scale=class_scale(opts), title="State"),
        tooltip=["where:N", "cn_text:N", "segment_id:N"]))
    layers.append(seg_base.transform_filter("datum.capped").mark_point(
        shape=T.CAPPED_MARKER, filled=True, color=T.REFERENCE_COLOUR).encode(
        x=x, y=alt.Y("shown_cn:Q", scale=yscale), tooltip=["cn_text:N"]))
    layers += _reference_layer(inp, opts, yscale)
    if rows["genes"]:
        gbase = alt.Chart(alt.Data(values=rows["genes"]))
        layers.append(gbase.mark_tick(color="black").encode(
            x=x, y=alt.datum(cap * 0.05), tooltip=["tooltip:N"]))
        layers.append(gbase.mark_text(angle=270, align="left", dx=6,
                                      fontSize=_f(opts, "fig.font_size") - 2, font=T.FONT).encode(
            x=x, y=alt.datum(cap * 0.08), text="label:N"))
    return alt.layer(*layers).properties(width=width, height=height, title=title)
```

- [ ] **Step 4: Run the tests until they pass**

Run: `pixi run pytest tests/figures -q -p no:cacheprovider`
Expected: all pass.

- [ ] **Step 5: Gates and commit**

Run `pixi run lint && pixi run typecheck && pixi run test`.

```bash
git add src/onca/figures/charts.py tests/figures/test_charts.py
git commit -m "feat: regions-and-genes and zoom charts"
```

---

### Task 6: Rendering: offline HTML, exports, manifest, notes, atomic write

**Files:**
- Create: `src/onca/atomic.py`, `src/onca/figures/render.py`
- Modify: `src/onca/evidence/bundle.py` (use `write_directory`; behaviour unchanged)
- Test: `tests/figures/test_render.py`, `tests/test_atomic.py`

**Interfaces:**
- Produces:
  - `onca.atomic.write_directory(final: Path, fill: Callable[[Path], None]) -> Path`.
    - It creates `final.parent/".<final.name>.tmp-<pid>"` and calls `fill(tmp)`.
    - It then swaps `tmp` into `final`, restoring the old copy if the swap fails.
    - It deletes `tmp` on any error and re-raises. It returns `final`.
  - `render.FORMATS = ("svg", "png", "pdf")`.
  - `render.EMBED_ACTIONS = {"export": True, "source": False, "compiled": False, "editor": False}`.
  - `render.RenderReport` (frozen dataclass: `folder: Path`, `written: list[str]`, `failed: list[str]`).
  - `render.build_charts(inp, opts, window: Window | None) -> dict[str, Chart]`.
    - Keys: `fig1`, `fig2`, `fig3`, plus `fig4` when there is a window.
  - `render.html_page(specs: dict[str, dict[str, Any]], title: str) -> str`.
  - `render.write_figures(inp, opts, results_path: Path, window: Window | None, formats: Sequence[str]) -> RenderReport`.
- `figures.json` content:
  - `schema_version`: "1"
  - `onca_version`
  - `created_at` (ISO UTC)
  - `results_sha256`
  - `options`: the resolved options, with tuples as lists
  - `zoom`: the window title or null
  - `files`: written file names, sorted
  - `failed`: `"fig1.pdf: <reason>"` strings
- `notes.txt` content, per figure:
  - its title;
  - the full gene list (figure 3);
  - capped segments with their true values;
  - gap messages.

- [ ] **Step 1: Write the failing tests**

`tests/test_atomic.py`:

```python
from pathlib import Path

import pytest

from onca.atomic import write_directory


def test_replaces_old_contents_atomically(tmp_path: Path) -> None:
    final = tmp_path / "figures"
    write_directory(final, lambda d: (d / "a.txt").write_text("1"))
    write_directory(final, lambda d: (d / "b.txt").write_text("2"))
    assert sorted(p.name for p in final.iterdir()) == ["b.txt"]
    assert not [p for p in tmp_path.iterdir() if p.name.startswith(".")]


def test_failure_keeps_previous_and_cleans_up(tmp_path: Path) -> None:
    final = tmp_path / "figures"
    write_directory(final, lambda d: (d / "a.txt").write_text("1"))

    def boom(d: Path) -> None:
        (d / "x").write_text("x")
        raise RuntimeError("boom")

    with pytest.raises(RuntimeError):
        write_directory(final, boom)
    assert (final / "a.txt").read_text() == "1"
    assert not [p for p in tmp_path.iterdir() if p.name.startswith(".")]
```

`tests/figures/test_render.py`:

```python
import json
import re
from pathlib import Path
from typing import Any

import pytest

from onca.figures import render
from onca.figures.data import load_figure_input, parse_zoom, zoom_window
from onca.figures.options import resolve_options
from onca.genome import GenomeBuild, chromosome_length
from tests.figures.helpers import focal_profile, written
from tests.helpers import make_profile

DEFAULT = resolve_options({}, {})
_RESOURCE = re.compile(r"""(?:src|href)\s*=\s*["']?https?://|url\(\s*["']?https?://|"""
                       r"""import\s*\(?\s*["']https?://|fetch\(\s*["']https?://""")


def _render(tmp_path: Path, label: str = "T1", zoom: list[str] | None = None,
            formats: tuple[str, ...] = ("svg",)) -> render.RenderReport:
    results = written(tmp_path, focal_profile(label=label))
    inp = load_figure_input(results)
    window = zoom_window(inp, parse_zoom(zoom)) if zoom else None
    return render.write_figures(inp, DEFAULT, results, window, formats)


def test_html_is_self_contained_and_editor_is_off(tmp_path: Path) -> None:
    rep = _render(tmp_path)
    html = (rep.folder / "index.html").read_text(encoding="utf-8")
    assert not _RESOURCE.search(html)
    assert '"editor": false' in html and '"source": false' in html
    assert html.count("vegaEmbed(") >= 3


def test_special_characters_in_the_sample_label_are_escaped(tmp_path: Path) -> None:
    rep = _render(tmp_path, label='<b>&"x</script>')
    html = (rep.folder / "index.html").read_text(encoding="utf-8")
    assert '<b>&"x</script>' not in html
    assert html.count("</script>") == html.count("<script")


@pytest.mark.parametrize("fmt", render.FORMATS)
def test_each_export_format_is_a_valid_file(tmp_path: Path, fmt: str) -> None:
    rep = _render(tmp_path, formats=(fmt,))
    data = (rep.folder / f"fig1.{fmt}").read_bytes()
    magic = {"svg": b"<svg", "png": b"\x89PNG", "pdf": b"%PDF"}[fmt]
    assert magic in data[:200]


def test_manifest_links_to_results_and_records_options(tmp_path: Path) -> None:
    rep = _render(tmp_path, zoom=["chr11"])
    m: dict[str, Any] = json.loads((rep.folder / "figures.json").read_text(encoding="utf-8"))
    assert len(m["results_sha256"]) == 64 and m["zoom"] == "Chromosome 11"
    assert m["options"]["fig.cn_cap"] == 8.0
    assert "fig4.svg" in m["files"] and "fig4.vl.json" in m["files"]
    assert (rep.folder / "notes.txt").exists()


def test_a_failed_export_is_reported_and_the_rest_kept(tmp_path: Path, monkeypatch: Any) -> None:
    def broken(*_: object, **__: object) -> bytes:
        raise ValueError("no pdf today")

    monkeypatch.setattr(render.vlc, "vegalite_to_pdf", broken)
    rep = _render(tmp_path, formats=("svg", "pdf"))
    assert "fig1.svg" in rep.written and any(f.startswith("fig1.pdf") for f in rep.failed)
    m = json.loads((rep.folder / "figures.json").read_text(encoding="utf-8"))
    assert "fig1.pdf" not in m["files"]


def test_large_segment_count_renders_one_self_contained_page(tmp_path: Path) -> None:
    b = GenomeBuild.GRCH38
    specs = []
    for c in [str(i) for i in range(1, 23)]:
        n = chromosome_length(b, c)
        step = n // 228
        specs += [(c, i * step + 1, (i + 1) * step, float(2 + i % 3), float(1 + i % 3), 1.0)
                  for i in range(228)]
    results = written(tmp_path, make_profile(specs, build=b))
    inp = load_figure_input(results)
    rep = render.write_figures(inp, DEFAULT, results, None, ())
    html = (rep.folder / "index.html").read_text(encoding="utf-8")
    assert len(specs) > 5000 and not _RESOURCE.search(html)
```

- [ ] **Step 2: Run them to see them fail**

Run: `pixi run pytest tests/test_atomic.py tests/figures/test_render.py -q -p no:cacheprovider`
Expected: ImportError.

- [ ] **Step 3: Implement `atomic.py` and switch the bundle writer to it**

`src/onca/atomic.py`:

```python
"""Replace a whole output directory atomically (shared by the evidence bundle and figures)."""

from __future__ import annotations

import os
import shutil
from collections.abc import Callable
from pathlib import Path


def write_directory(final: Path, fill: Callable[[Path], None]) -> Path:
    tmp = final.parent / f".{final.name}.tmp-{os.getpid()}"
    old = final.parent / f".{final.name}.old-{os.getpid()}"
    try:
        for stale in (tmp, old):
            if stale.exists():
                shutil.rmtree(stale)
        tmp.mkdir(parents=True)
        fill(tmp)
        if final.exists():
            os.replace(final, old)
        try:
            os.replace(tmp, final)
        except BaseException:
            if old.exists() and not final.exists():
                os.replace(old, final)
            raise
        if old.exists():
            shutil.rmtree(old, ignore_errors=True)
    except BaseException:
        shutil.rmtree(tmp, ignore_errors=True)
        raise
    return final
```

In `src/onca/evidence/bundle.py`, change `write_bundle` to:

```python
def write_bundle(bundle: EvidenceBundle, out_dir: Path, results_path: Path) -> Path:
    """Write `out_dir/evidence`, replacing any previous bundle atomically; returns its path."""

    def fill(tmp: Path) -> None:
        _write_tables(tmp, bundle)
        findings = [f.model_dump(mode="json") for f in bundle.findings]
        (tmp / "findings.json").write_text(
            json.dumps(findings, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
        )
        manifest = bundle.manifest.model_copy(update={"results_sha256": _sha256(results_path)})
        (tmp / "manifest.json").write_text(
            json.dumps(manifest.model_dump(mode="json"), indent=2, ensure_ascii=False) + "\n",
            encoding="utf-8",
        )

    return write_directory(out_dir / "evidence", fill)
```

Import `write_directory` from `onca.atomic`, and remove imports that are no longer used (`os`, `shutil`) if ruff flags them. Then run `pixi run pytest tests/evidence/test_bundle.py tests/test_atomic.py -q -p no:cacheprovider`. Expected: all pass. `tests/evidence/test_bundle.py`'s failed-write test patches `_write_tables`, which is still called inside `fill`.

- [ ] **Step 4: Implement `render.py`**

```python
"""Write figures/ next to results.json: one offline interactive page, static exports, the chart
specifications, notes and a manifest (figures spec §4). The page loads nothing from the network
and the vega-embed menu cannot send a chart to the online Vega editor (spec §8)."""

from __future__ import annotations

import hashlib
import html
import json
from collections.abc import Sequence
from dataclasses import dataclass, field
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import vl_convert as vlc

from onca.atomic import write_directory
from onca.figures import charts as C
from onca.figures import data as D
from onca.figures.options import Options

FORMATS: tuple[str, ...] = ("svg", "png", "pdf")
EMBED_ACTIONS: dict[str, bool] = {"export": True, "source": False, "compiled": False,
                                  "editor": False}


@dataclass(frozen=True)
class RenderReport:
    folder: Path
    written: list[str] = field(default_factory=list)
    failed: list[str] = field(default_factory=list)


def build_charts(inp: D.FigureInput, opts: Options, window: D.Window | None) -> dict[str, C.Chart]:
    out = {
        "fig1": C.copy_number_chart(inp, opts),
        "fig2": C.arm_map_chart(inp, opts),
        "fig3": C.regions_chart(inp, opts),
    }
    if window is not None:
        out["fig4"] = C.zoom_chart(inp, window, opts)
    return out


def _script_safe(text: str) -> str:
    """Text placed inside <script> must not close the tag early."""
    return text.replace("</", "<\\/")


def html_page(specs: dict[str, dict[str, Any]], title: str) -> str:
    divs = "\n".join(f'<div id="{name}" class="figure"></div>' for name in specs)
    calls = "\n".join(
        f"vegaEmbed('#{name}', {_script_safe(json.dumps(spec))}, "
        f"{json.dumps({'actions': EMBED_ACTIONS})});"
        for name, spec in specs.items()
    )
    bundle = _script_safe(vlc.javascript_bundle())
    return (
        "<!doctype html>\n<html lang=\"en\"><head><meta charset=\"utf-8\">"
        f"<title>{html.escape(title)}</title>"
        "<style>body{font-family:Helvetica,Arial,sans-serif;margin:16px}"
        ".figure{margin-bottom:40px}</style></head><body>"
        f"<h1>{html.escape(title)}</h1>\n{divs}\n"
        f"<script>{bundle}</script>\n<script>{calls}</script>\n</body></html>\n"
    )


def _notes(inp: D.FigureInput, opts: Options, window: D.Window | None) -> str:
    lines = [f"Figures for {inp.results.sample_label}", ""]
    capped = [s for s in D.segment_rows(inp, opts) if s["capped"]]
    lines.append("Figure 1 - genome-wide copy number")
    lines += [f"  capped at {opts['fig.cn_cap']}: {s['where']} has {s['cn_text']} copies"
              for s in capped] or ["  no segment above the copy-number cap"]
    arms = D.arm_rows(inp)
    lines += ["", "Figure 2 - chromosome-arm calls",
              f"  {arms.message}" if isinstance(arms, D.Gap) else f"  {len(arms)} arms drawn"]
    lines += ["", "Figure 3 - amplified and deleted regions (not validated)"]
    regions = D.region_rows(inp, opts)
    if isinstance(regions, D.Gap):
        lines.append(f"  {regions.message}")
    else:
        lines += [f"  {r['region_id']}: {r['title']}; genes: {r['genes']}" for r in regions] or [
            f"  {C.NO_REGIONS}"]
    if window is not None:
        genes = D.zoom_rows(inp, window, opts)["genes"]
        lines += ["", f"Figure 4 - {window.title}"] + [f"  {g['tooltip']}" for g in genes]
    return "\n".join(lines) + "\n"


def write_figures(inp: D.FigureInput, opts: Options, results_path: Path,
                  window: D.Window | None, formats: Sequence[str]) -> RenderReport:
    charts = build_charts(inp, opts, window)
    specs = {name: chart.to_dict() for name, chart in charts.items()}
    written: list[str] = []
    failed: list[str] = []
    scale = float(opts["fig.png_scale"])  # type: ignore[arg-type]

    def fill(tmp: Path) -> None:
        def put(name: str, payload: str | bytes) -> None:
            path = tmp / name
            if isinstance(payload, bytes):
                path.write_bytes(payload)
            else:
                path.write_text(payload, encoding="utf-8")
            written.append(name)

        title = f"Onca figures - {inp.results.sample_label}"
        put("index.html", html_page(specs, title))
        for name, spec in specs.items():
            put(f"{name}.vl.json", json.dumps(spec, indent=2) + "\n")
            for fmt in formats:
                try:
                    if fmt == "svg":
                        put(f"{name}.svg", vlc.vegalite_to_svg(spec))
                    elif fmt == "png":
                        put(f"{name}.png", vlc.vegalite_to_png(spec, scale=scale))
                    else:
                        put(f"{name}.pdf", vlc.vegalite_to_pdf(spec))
                except (ValueError, RuntimeError, OSError) as exc:
                    failed.append(f"{name}.{fmt}: {exc}")
        put("notes.txt", _notes(inp, opts, window))
        manifest = {
            "schema_version": "1",
            "onca_version": inp.results.onca_version,
            "created_at": datetime.now(UTC).isoformat(timespec="seconds"),
            "results_sha256": hashlib.sha256(results_path.read_bytes()).hexdigest(),
            "options": {k: list(v) if isinstance(v, tuple) else v for k, v in opts.items()},
            "zoom": window.title if window else None,
            "files": sorted([*written, "figures.json"]),
            "failed": failed,
        }
        (tmp / "figures.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    folder = write_directory(results_path.parent / "figures", fill)
    return RenderReport(folder, sorted([*written, "figures.json"]), failed)
```

If `vlc.vegalite_to_png`'s keyword for scale differs, use the documented 1.9 name; it is `scale` in 1.9.

- [ ] **Step 5: Run the tests until they pass**

Run: `pixi run pytest tests/test_atomic.py tests/figures tests/evidence/test_bundle.py -q -p no:cacheprovider`
Expected: all pass.
- If the network-reference regex matches a string inside the vega bundle that is not a resource load (for example a URL in an error message), narrow the regex to resource-loading forms only. Never weaken it to skip the bundle.
- Record whatever matched in the commit message.

- [ ] **Step 6: Gates and commit**

Run `pixi run lint && pixi run typecheck && pixi run test`.

```bash
git add src/onca/atomic.py src/onca/evidence/bundle.py src/onca/figures/render.py tests/test_atomic.py tests/figures/test_render.py
git commit -m "feat: offline figure page, SVG/PNG/PDF exports, manifest and notes, written atomically"
```

---

### Task 7: `onca plot` and `onca figures options`

**Files:**
- Create: `src/onca/figures/cli.py`
- Modify: `src/onca/cli.py` (register; "Next:" lines)
- Test: `tests/figures/test_cli_plot.py`

**Interfaces:**
- Consumes: `load_figure_input`, `FigureError`, `parse_zoom`, `zoom_window`, `resolve_options`, `load_style_file`, `parse_option_set`, `OptionError`, `OPTIONS`, `DEFAULTS`, `write_figures` and `FORMATS`.
- Produces:
  - `onca.figures.cli.plot_command`, registered as `app.command("plot")`.
  - `onca.figures.cli.figures_app` (Typer with `options`), registered as `app.add_typer(figures_app, name="figures")`.
- Command-line behaviour:
  - `onca plot RESULTS [--zoom WORD [WORD]] [--format svg,png,pdf] [--set fig.k=v ...] [--style FILE]`.
  - `--zoom` is a single string option: `--zoom chr11`, `--zoom region:<id>`, or `--zoom "region <id>"`. The value is split on whitespace and `:` before going to `parse_zoom`.
  - `--format` takes a comma-separated subset of `svg,png,pdf`; `none` writes HTML only.
- Exit codes:
  - 0 when everything was written;
  - 1 on a figure, option or zoom error (nothing written) or when any export failed (the rest written).
- Output lines:
  - `Figures written to <folder>`;
  - `Open <folder>/index.html in a browser`;
  - for each failure, `Not written: <fig.fmt>: <reason>`.

- [ ] **Step 1: Write the failing tests**

`tests/figures/test_cli_plot.py`:

```python
import shutil
from pathlib import Path

from typer.testing import CliRunner

from onca.cli import app
from tests.figures.helpers import focal_profile, written

runner = CliRunner()


def _plot(results: Path, *args: str) -> object:
    return runner.invoke(app, ["plot", str(results), "--format", "svg", *args])


def test_plot_writes_the_page_and_exports(tmp_path: Path) -> None:
    results = written(tmp_path, focal_profile())
    out = runner.invoke(app, ["plot", str(results), "--format", "svg"])
    assert out.exit_code == 0, out.output
    folder = results.parent / "figures"
    assert (folder / "index.html").exists() and (folder / "fig3.svg").exists()
    assert "Figures written to" in out.output


def test_plot_zoom_chromosome_and_region(tmp_path: Path) -> None:
    results = written(tmp_path, focal_profile())
    out = runner.invoke(app, ["plot", str(results), "--format", "svg", "--zoom", "chr11"])
    assert out.exit_code == 0, out.output
    assert (results.parent / "figures" / "fig4.svg").exists()
    import csv

    with (results.parent / "evidence" / "regions.csv").open(encoding="utf-8") as fh:
        rid = next(csv.DictReader(fh))["region_id"]
    out2 = runner.invoke(app, ["plot", str(results), "--format", "none", "--zoom", f"region:{rid}"])
    assert out2.exit_code == 0, out2.output
    assert "Region " in (results.parent / "figures" / "index.html").read_text(encoding="utf-8")


def test_replot_without_zoom_removes_old_fig4(tmp_path: Path) -> None:
    results = written(tmp_path, focal_profile())
    runner.invoke(app, ["plot", str(results), "--format", "svg", "--zoom", "chr11"])
    out = runner.invoke(app, ["plot", str(results), "--format", "svg"])
    assert out.exit_code == 0, out.output
    assert not list((results.parent / "figures").glob("fig4.*"))


def test_set_and_style_apply_and_bad_options_are_refused(tmp_path: Path) -> None:
    results = written(tmp_path, focal_profile())
    style = tmp_path / "lab.toml"
    style.write_text('[fig]\ntitle = "Lab style"\n', encoding="utf-8")
    ok = runner.invoke(app, ["plot", str(results), "--format", "none", "--style", str(style),
                             "--set", "fig.cn_cap=6"])
    assert ok.exit_code == 0, ok.output
    html = (results.parent / "figures" / "index.html").read_text(encoding="utf-8")
    assert "Lab style" in html
    bad = runner.invoke(app, ["plot", str(results), "--set", "fig.cn_capp=6"])
    assert bad.exit_code == 1 and "Did you mean fig.cn_cap" in bad.output
    assert "Traceback" not in bad.output


def test_missing_evidence_and_unknown_zoom_are_clean_errors(tmp_path: Path) -> None:
    results = written(tmp_path, focal_profile())
    bad_zoom = runner.invoke(app, ["plot", str(results), "--zoom", "chr99"])
    assert bad_zoom.exit_code == 1 and "Choose one of" in bad_zoom.output
    shutil.rmtree(results.parent / "evidence")
    missing = runner.invoke(app, ["plot", str(results)])
    assert missing.exit_code == 1 and "onca evidence build" in missing.output
    assert "Traceback" not in missing.output


def test_figures_options_lists_every_option() -> None:
    out = runner.invoke(app, ["figures", "options"])
    assert out.exit_code == 0 and "fig.cn_cap" in out.output and "fig.colours.loss" in out.output
```

- [ ] **Step 2: Run them to see them fail**

Run: `pixi run pytest tests/figures/test_cli_plot.py -q -p no:cacheprovider`
Expected: FAIL (no `plot` command).

- [ ] **Step 3: Implement `figures/cli.py`**

```python
"""CLI for figures: `onca plot` and `onca figures options` (figures spec §4-§6)."""

from __future__ import annotations

import re
from pathlib import Path
from typing import Annotated

import typer

from onca.figures.data import FigureError, load_figure_input, parse_zoom, zoom_window
from onca.figures.options import (
    OPTIONS,
    OptionError,
    load_style_file,
    parse_option_set,
    resolve_options,
)
from onca.figures.render import FORMATS, write_figures
from onca.figures.theme import DEFAULTS

figures_app = typer.Typer(help="Figures drawn from the evidence behind each finding.")


def _formats(text: str) -> tuple[str, ...]:
    if text.strip().lower() == "none":
        return ()
    wanted = [f.strip().lower() for f in text.split(",") if f.strip()]
    bad = [f for f in wanted if f not in FORMATS]
    if bad:
        raise OptionError([f"--format must be a comma-separated list of svg, png, pdf or none "
                           f"(got {', '.join(bad)})"])
    return tuple(f for f in FORMATS if f in wanted)


def plot_command(
    results_path: Annotated[Path, typer.Argument(exists=True, dir_okay=False, readable=True)],
    zoom: Annotated[
        str | None,
        typer.Option("--zoom", help="Zoom figure: chr11, or region:<id> (or 'region <id>')"),
    ] = None,
    formats: Annotated[
        str, typer.Option("--format", help="Exports: any of svg,png,pdf, or none")
    ] = "svg,png,pdf",
    set_items: Annotated[
        list[str] | None, typer.Option("--set", help="Figure option, e.g. fig.cn_cap=6")
    ] = None,
    style: Annotated[
        Path | None,
        typer.Option("--style", exists=True, dir_okay=False, help="House-style TOML file"),
    ] = None,
) -> None:
    """Draw the figures for an analysis into a figures/ folder next to results.json."""
    try:
        opts = resolve_options(
            load_style_file(style) if style else {}, parse_option_set(set_items or [])
        )
        fmts = _formats(formats)
        inp = load_figure_input(results_path)
        window = zoom_window(inp, parse_zoom(re.split(r"[\s:]+", zoom.strip()))) if zoom else None
    except OptionError as exc:
        for p in exc.problems:
            typer.echo(f"Figures not drawn: {p}", err=True)
        raise typer.Exit(code=1) from exc
    except FigureError as exc:
        typer.echo(f"Figures not drawn: {exc}", err=True)
        raise typer.Exit(code=1) from exc
    try:
        report = write_figures(inp, opts, results_path, window, fmts)
    except OSError as exc:
        typer.echo(f"Figures not written: {exc}", err=True)
        raise typer.Exit(code=1) from exc
    typer.echo(f"Figures written to {report.folder}")
    typer.echo(f"Open {report.folder / 'index.html'} in a browser")
    for f in report.failed:
        typer.echo(f"Not written: {f}", err=True)
    if report.failed:
        raise typer.Exit(code=1)


@figures_app.command("options")
def figures_options() -> None:
    """List every figure option with its default and allowed values."""
    for spec in OPTIONS.values():
        allowed = (
            f"{spec.minimum:g} to {spec.maximum:g}" if spec.minimum is not None
            else ", ".join(spec.choices) if spec.choices
            else {"colour": "#rrggbb", "flag": "true or false", "text": "plain text",
                  "chromosomes": "e.g. 1-22,X"}.get(spec.kind, spec.kind)
        )
        typer.echo(f"{spec.key} = {DEFAULTS[spec.key]}  [{allowed}]")
        typer.echo(f"    {spec.meaning}.")
```

Note on `--zoom`: `parse_zoom` receives `["chr11"]` or `["region", "<id>"]`. Region ids contain `-` (e.g. `amplification-11-69232797`), and the split is on whitespace and `:` only, so they survive intact.

- [ ] **Step 4: Register in `src/onca/cli.py`**

- Add `from onca.figures.cli import figures_app, plot_command`.
- After `app.command("explain")(explain_command)`, add:

  ```python
  app.command("plot")(plot_command)
  app.add_typer(figures_app, name="figures")
  ```

- In `_finish`, after the `Evidence written to {path}` echo, add:

  ```python
  typer.echo(f"Figures: onca plot {out / 'results.json'}")
  ```

  It goes inside the `try`, so it only prints when evidence exists.

- [ ] **Step 5: Run the tests until they pass**

Run: `pixi run pytest tests/figures tests/evidence/test_cli_build.py -q -p no:cacheprovider`
Expected: all pass.

- [ ] **Step 6: Gates and commit**

Run `pixi run lint && pixi run typecheck && pixi run test`.

```bash
git add src/onca/figures/cli.py src/onca/cli.py tests/figures/test_cli_plot.py
git commit -m "feat: onca plot and onca figures options"
```

---

### Task 8: Confidentiality guards, real-data check and docs

**Files:**
- Modify: `tests/agent/test_structure.py`, `scripts/check_forbidden_files.py`, `tests/test_forbidden_files.py`, `README.md`, `docs/methods-and-changes-log.md`
- Create: `tests/figures/test_real_data.py` (marked `reference`)

**Interfaces:**
- Consumes: `onca.figures.*` from Tasks 1–7. The real-data test reuses `tests/agent_eval/cases.ascat_profile` and `gold_names`, as `tests/evidence/test_real_data.py` does.

- [ ] **Step 1: Write the failing tests**

Append to `tests/agent/test_structure.py`:

```python
# --- Figures stay out of model requests (M1c sub-project 2) ------------------------------


def _imports_module(tree: ast.AST, prefix: str) -> bool:
    for node in ast.walk(tree):
        if isinstance(node, ast.Import) and any(
            a.name == prefix or a.name.startswith(prefix + ".") for a in node.names
        ):
            return True
        if isinstance(node, ast.ImportFrom) and node.module and (
            node.module == prefix
            or node.module.startswith(prefix + ".")
            or (node.module == "onca" and any(a.name == prefix.split(".")[-1] for a in node.names))
        ):
            return True
    return False


def test_agent_never_imports_figures() -> None:
    offenders = [
        p.relative_to(ROOT).as_posix()
        for p in AGENT.rglob("*.py")
        if _imports_module(ast.parse(p.read_text("utf-8")), "onca.figures")
    ]
    assert not offenders


def test_figures_never_import_the_agent() -> None:
    figures = SRC / "figures"
    offenders = [
        p.relative_to(ROOT).as_posix()
        for p in figures.rglob("*.py")
        if _imports_module(ast.parse(p.read_text("utf-8")), "onca.agent")
    ]
    assert figures.exists() and not offenders
```

Append to `tests/test_forbidden_files.py`:

```python
def test_figure_output_forbidden() -> None:
    paths = ["out/figures/index.html", "out/figures/fig1.svg", "out/figures/fig2.png",
             "out/figures/fig3.pdf", "out/figures/fig1.vl.json", "out/figures/figures.json",
             "out/figures/notes.txt", "out\\figures\\fig4.svg"]
    assert find_forbidden(paths) == paths
    assert find_forbidden(["docs/figures-notes.md", "src/onca/figures/charts.py"]) == []
```

`tests/figures/test_real_data.py`:

```python
"""Figures for the 12 pre-registered eval tumours (needs ~/onca-data; marked reference)."""

import json
from pathlib import Path

import pandas as pd
import pytest

from onca.config import data_dir
from onca.evidence.build import run_analysis_with_evidence
from onca.evidence.bundle import write_bundle
from onca.figures.data import Gap, gene_rows, load_figure_input, region_rows
from onca.figures.options import resolve_options
from onca.figures.render import build_charts
from onca.results import write_results
from onca.tools.registry import default_tools
from tests.agent_eval.cases import ascat_profile, gold_names
from tests.test_cin_signatures import FakeBackend

pytestmark = pytest.mark.reference

RAW = data_dir() / "reference" / "raw" / "ascat_tcga_hg19"


@pytest.mark.parametrize("idx", range(12))
def test_all_figures_draw_and_show_every_call(idx: int, tmp_path: Path) -> None:
    out = tmp_path
    summary = pd.read_csv(RAW / "summary.tsv", sep="\t", dtype={"WGD": str})
    name, ct, _ = gold_names(summary)[idx]
    results, bundle = run_analysis_with_evidence(
        ascat_profile(RAW, summary, name), default_tools(FakeBackend()), cancer_type=ct
    )
    write_results(results, out / "results.json")
    write_bundle(bundle, out, out / "results.json")
    inp = load_figure_input(out / "results.json")
    opts = resolve_options({}, {"fig.genes": "changed"})
    charts = build_charts(inp, opts, None)
    for chart in charts.values():
        json.dumps(chart.to_dict())  # every chart serialises
    regions = region_rows(inp, opts)
    genes = gene_rows(inp, opts)
    assert not isinstance(regions, Gap) and not isinstance(genes, Gap)
    assert {r["region_id"] for r in regions} == {
        str(r["region_id"]) for r in inp.bundle.tables["regions"]
    }
    amplified = {str(r["symbol"]) for r in inp.bundle.tables["genes"]
                 if r["state"] == "amplification"}
    assert amplified <= {g["symbol"] for g in genes}
```

- [ ] **Step 2: Run them to see the guard tests fail**

Run: `pixi run pytest tests/agent/test_structure.py tests/test_forbidden_files.py -q -p no:cacheprovider`
Expected: `test_figure_output_forbidden` FAILs. The structure tests should pass already. If one fails, a real import leak exists: fix the import, never the test.

- [ ] **Step 3: Implement the guard**

In `scripts/check_forbidden_files.py`, next to `EVIDENCE_FILES`/`_is_evidence`, add:

```python
FIGURE_FILE = re.compile(r"^(index\.html|figures\.json|notes\.txt|fig\d+\.(svg|png|pdf|vl\.json))$")


def _is_figure_output(p: str) -> bool:
    parts = p.replace("\\", "/").lower().split("/")
    return len(parts) >= 2 and parts[-2] == "figures" and bool(FIGURE_FILE.match(parts[-1]))
```

Add `or _is_figure_output(p)` to `find_forbidden`, and import `re` if it is not already imported. The source package `src/onca/figures/*.py` does not match, because `.py` is not a figure output name.

- [ ] **Step 4: Run the real-data check**

Run: `pixi run pytest -m reference tests/figures/test_real_data.py -q -p no:cacheprovider`
Expected: 12 passed. If any fail, stop and report with the tumour index and assertion. Do not loosen the assertions.

- [ ] **Step 5: Docs**

- **README:** add a short "Figures" section after "Evidence behind each finding", showing:
  - `onca plot results.json`;
  - `--zoom chr11` and `--zoom region:<id>`;
  - `--format`, `--set fig.cn_cap=6`, `--style lab.toml`;
  - `onca figures options`.

  State that the page works offline, that figures stay on the user's machine and are never sent to the model, and that the look is a first-pass default the owner will tune. Check every command with `--help`.
- **Methods log:** in `docs/methods-and-changes-log.md`, append to the entry for the day the work lands, or create one. List:
  - the figures added;
  - the rendering method (Vega-Lite via Altair, exports via vl-convert 1.9.0.post1);
  - the offline/no-editor safeguard;
  - figure options and their precedence;
  - the real-data result.

- [ ] **Step 6: Gates and commit**

Run: `pixi run test && pixi run test-r && pixi run lint && pixi run typecheck && pixi run check-files && pixi run schema` (then `git status` must show no schema change).

```bash
git add tests scripts README.md docs
git commit -m "test: figure confidentiality guards and real-data check; forbid committed figures; docs"
```

---

## Spec coverage check (self-review)

| Spec section | Task |
|---|---|
| §3 Figure 1 | 2 (data), 4 (chart) |
| §3 Figure 2 | 3, 4 |
| §3 Figure 3 | 3, 5 |
| §3 Figure 4 | 3, 5, 7 (`--zoom`) |
| §3 Header and footer: sample, build, version, custom, validation wording | 2 (`header_facts`), 4 (`title_block`) |
| §4 Package layout and outputs (HTML, exports, `.vl.json`, `figures.json`, `notes.txt`) | 1–6 |
| §4 CLI and "Next" line | 7 |
| §4 Dependencies | 1 |
| §5 Options: kinds, set, precedence, unknown-key suggestion, record in manifest | 1, 6, 7 |
| §6 Errors: evidence, option, zoom, export failure, gaps, atomic | 2, 3, 6, 7 |
| §7 Honesty: precision, labels, custom flag, cap shows true value | 2, 3, 4 |
| §8 Confidentiality: no network, no agent link, editor off, forbidden files | 6, 8 |
| §9 Testing, including real data | every task; 8 |
| §10 Open items | Palette: Okabe-Ito (Task 1). PNG scale option (Task 1). Label thinning (Task 3). Interval zoom (Tasks 4–5). Inline JS from `vl_convert.javascript_bundle()`; nothing vendored (Task 6). |
