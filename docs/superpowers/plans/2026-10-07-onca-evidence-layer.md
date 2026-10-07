# Onca evidence layer — implementation plan (M1c sub-project 1)

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Every Onca finding carries its method, location, certainty and source. Evidence is written as a local, checksum-linked bundle of CSV tables plus a findings index. Onca adds user-settable analysis parameters with standard defaults, one precision table, `onca explain`, `onca evidence build`, and a deterministic Evidence section in the report.

**Architecture:**
- **Parameters.** A parameter registry (`onca.params`) replaces the hard-coded cutoffs. Tools read their parameters from it, so the defaults reproduce today's results exactly.
- **Collecting evidence.** WGD, aneuploidy and gene_cn return evidence from the same pass that makes their calls (`ToolOutput.evidence`, never serialised into `results.json`). The other findings are derived from each tool's result data. `onca.evidence.build` assembles everything into an `EvidenceBundle`.
- **Sensitivity.** `onca.evidence.sensitivity` re-runs the threshold-based tools on derived in-memory profiles.
- **Bundle files.** `onca.evidence.bundle` writes and reads `evidence/`, atomically and with checksum verification.
- **Display.** The CLI, the explain output and the report read the bundle. The model never sees it.

**Tech Stack:** Python 3.12, pydantic v2, typer, pytest, `tomllib`, `csv` (stdlib), pixi (WSL), mypy --strict, ruff.

**Spec:** `docs/superpowers/specs/2026-10-07-onca-evidence-layer-design.md` (approved by Harry 2026-10-07).

## Global Constraints

- **Python and quality gates:**
  - Python `3.12.*`.
  - `mypy --strict` on `src/` passes.
  - `ruff check` and `ruff format --check` pass on `src tests scripts`; line length 100.
  - `pixi run test`, `test-r` and `check-files` pass.
- **Where commands run:**
  - Git runs in Windows Git Bash: `cd "/c/Users/Harry/OneDrive/Desktop/ideas/onca" && git ...`.
  - pixi, python and pytest run in WSL: `wsl -e bash -lc "cd /mnt/c/Users/Harry/OneDrive/Desktop/ideas/onca && ~/.pixi/bin/pixi run <cmd>"`.
  - A focused test run is `pixi run pytest <files> -q -p no:cacheprovider`. Never add `-m` to `pixi run test`: it overrides the task's own marker filter.
  - Write files as UTF-8 with LF line endings, using the Write/Edit tools.
- **Never commit** genomic or validation data, `results.json`, evidence bundles, audit logs or eval outputs.
- **Defaults are behaviour-preserving.** With no user parameters, every value in `results.json` (tool `data`, `summary`, `qc_flags`, `result_id`) is identical to before this plan. The only exception is display precision changes listed in Task 3.
- **Confidentiality** (M1b spec, unchanged):
  - The evidence bundle is local data containing raw segments.
  - No code path that builds a model request may read it.
  - Only `src/onca/agent/model.py` imports `anthropic`, and only `src/onca/agent/egress.py` calls `ModelAdapter.complete`.
- **No live API calls.** Never run `llm`-marked tests or `pixi run eval-agent`.
- **`results.json` schema stays version "1".** `ToolOutput.evidence` is never written into it, and `docs/contracts/results.schema.json` must be unchanged (`pixi run schema` produces no diff).
- **Copy rules:**
  - User-facing text is plain English and names things the way a biologist would.
  - Error messages say what went wrong and what to do.
  - No raw tracebacks on expected failures.
- **Commits:** messages end with `Co-Authored-By: <authoring model> <noreply@anthropic.com>`.

## Spec clarifications made while planning (code is authoritative; the spec is corrected in Task 13)

1. **Arm fractions are fractions of the whole arm length**, not of its covered length. The code uses `gained / arm.length`. Arm calls also have a **neutral** rule: an arm is neutral when both the gained and lost fractions are below 20%. An arm between 20% and 80% is `not_called`. The arm margin therefore depends on the call:
   - gain: `gained_fraction − altered_fraction`
   - loss: `lost_fraction − altered_fraction`
   - neutral: `neutral_fraction − max(gained, lost)`
   - not_called (ambiguous): `max(gained, lost) − altered_fraction`, which is negative
   - not_called (low coverage): no margin
2. **The WGD "counted" major copy number is 1.5**, not 2: `major_cn ≥ 1.5`, which is "2 or more after rounding". The parameter default is therefore `wgd.counted_major_cn = 1.5`.
3. **No M1 call depends on purity** (purity is only echoed back). The purity nudge is therefore recorded once as "not applicable: no M1 call depends on purity" rather than run.
4. **CIN signature evidence is derived from the stored result** (activities); there are no segment-level rows. Its sensitivity is `not_checked`, as the spec says.
5. **Refusal sentences and the "(not validated)" label.** The spec says the label never attaches to refusal sentences. Grounding cannot tell a refusal apart from a finding claim without risking unlabelled findings. So this plan removes the label from counts and chromosome numbers (the `descriptive` values), places one label per claim, and defers refusal-sentence handling to sub-project 4 (chat). The spec gets a dated note.

## Review Focus

1. **A user changes one parameter, then compares with the reference cohort or with another tumour.** Percentiles for that tool must be withheld, and every affected finding must say "custom parameters". Tests in Task 2.
2. **The evidence folder sits next to a `results.json` from a different run.** For example, the user re-ran `onca analyse` into the same folder from another input, or copied files around. `explain` and `report` must refuse to show the mismatched evidence. Tests in Tasks 9 and 11.
3. **A tumour with missing allele-specific data** (CNVkit without SNPs). WGD and LOH are skipped. Their findings must exist with status `skipped` and the fixed reason, the segments table has empty `major_cn`/`minor_cn`/`loh`, and nothing crashes. Tests in Tasks 4 and 5.
4. **Values exactly on a cutoff:** an arm at exactly 80%, WGD at exactly 50%, a gene at exactly baseline + 0.5. The margin sign and the call must agree with the tool's `>=` / `>` semantics. Tests in Tasks 5, 6 and 7.
5. **A sensitivity nudge that leaves the allowed range** (for example `arm.altered_fraction` set by the user to 1.0, then +0.05). That grid point is `not_checked` with a reason, the other points still run, and nothing raises. Test in Task 8.

---

## File structure

| File | Responsibility |
|---|---|
| `src/onca/params.py` (new) | Parameter registry: specs, defaults, ranges, validation, TOML loading, per-tool lookup |
| `src/onca/precision.py` (new) | One display-precision table: `display(kind, value)`, `basis(kind)` |
| `src/onca/evidence/__init__.py` (new) | Package marker |
| `src/onca/evidence/model.py` (new) | `Finding`, `Pointer`, `Sensitivity`, `Validation`, `Source`, `ToolEvidence`, `EvidenceBundle`, table column dictionaries |
| `src/onca/evidence/segments.py` (new) | `segments_table(profile)` and the segment-ID convention |
| `src/onca/evidence/findings.py` (new) | Findings derived from result data (ploidy, fga, purity, wgii, loh, CIN); `skipped_findings` |
| `src/onca/evidence/regions.py` (new) | Merging amplified and deep-deleted segments into regions with genes |
| `src/onca/evidence/sensitivity.py` (new) | Sensitivity grid runner |
| `src/onca/evidence/build.py` (new) | `run_analysis_with_evidence`, `finalise_findings`, `rebuild_evidence` |
| `src/onca/evidence/bundle.py` (new) | `write_bundle`, `read_bundle`, `EvidenceError` |
| `src/onca/evidence/explain.py` (new) | `format_finding`, `resolve_finding_id` |
| `src/onca/evidence/cli.py` (new) | `onca evidence build`, `onca explain`, `onca params show` |
| `src/onca/tools/base.py` | `ToolOutput.evidence`; `execute_tool_with_evidence` |
| `src/onca/tools/genome_state.py`, `aneuploidy.py`, `gene_cn.py` | Read parameters; return evidence |
| `src/onca/analysis.py` | `params` argument; custom-parameter marking; `run_analysis` delegates to `run_analysis_with_evidence` |
| `src/onca/reference/store.py` | Withhold percentiles for tools with custom parameters |
| `src/onca/validation_status.py` | `CUSTOM_PARAMS_NOTE` |
| `src/onca/agent/summaries.py`, `grounding.py`, `report.py`, `commands.py`, `chat.py` | Precision table use, `descriptive` values, label placement, CIN naming, Evidence section, re-runs keep parameters |
| `src/onca/cli.py` | `--params`/`--set` on analyse; bundle writing; register the evidence, params and explain commands |
| `scripts/check_forbidden_files.py` | Forbid committed evidence bundles |
| `tests/test_params.py`, `tests/test_precision.py`, `tests/evidence/*` (new) | Tests per task |

---

### Task 1: Parameter registry; tools read their parameters

**Files:**
- Create: `src/onca/params.py`
- Modify: `src/onca/tools/genome_state.py` (WgdTool), `src/onca/tools/aneuploidy.py`, `src/onca/tools/gene_cn.py`
- Test: `tests/test_params.py`

**Interfaces:**
- Produces:
  - `ParamSpec`
  - `PARAMS: dict[str, ParamSpec]`
  - `ParamError(Exception)` with `.problems: list[str]`
  - `tool_params(tool: str) -> list[ParamSpec]`
  - `value(params: Mapping[str, Param], key: str) -> float`
  - `resolve_user_params(raw: Mapping[str, object]) -> dict[str, dict[str, Param]]` (tool name → that tool's overrides only)
  - `load_params_file(path: Path) -> dict[str, object]`
  - `parse_set(items: list[str]) -> dict[str, object]`
  - `effective(tool: str, overrides: Mapping[str, Param]) -> dict[str, float]`
- Tools take their own overrides in `params`. An empty mapping means defaults.

- [ ] **Step 1: Write the failing tests**

`tests/test_params.py`:

```python
from pathlib import Path

import pytest

from onca import params as P
from onca.tools.aneuploidy import AneuploidyTool
from onca.tools.gene_cn import GeneCnTool
from onca.tools.genome_state import WgdTool
from tests.helpers import busy_profile, uniform_profile


def test_every_param_has_default_inside_its_range() -> None:
    for spec in P.PARAMS.values():
        assert spec.minimum <= spec.default <= spec.maximum, spec.key
        assert spec.units and spec.meaning and spec.source


def test_defaults_match_previous_constants() -> None:
    assert P.PARAMS["arm.altered_fraction"].default == 0.8
    assert P.PARAMS["arm.neutral_fraction"].default == 0.2
    assert P.PARAMS["arm.min_coverage"].default == 0.5
    assert P.PARAMS["arm.gain_offset"].default == 0.5
    assert P.PARAMS["arm.loss_offset"].default == 0.5
    assert P.PARAMS["gene.gain_offset"].default == 0.5
    assert P.PARAMS["gene.loss_offset"].default == 0.5
    assert P.PARAMS["gene.deep_deletion_cn"].default == 0.5
    assert P.PARAMS["gene.amp_ploidy_factor"].default == 2.0
    assert P.PARAMS["wgd.fraction"].default == 0.5
    assert P.PARAMS["wgd.counted_major_cn"].default == 1.5
    assert P.PARAMS["wgd.borderline"].default == 0.05
    assert P.PARAMS["arm.borderline"].default == 0.05
    assert P.PARAMS["gene.borderline"].default == 0.1


def test_resolve_groups_by_tool_and_keeps_only_overrides() -> None:
    out = P.resolve_user_params({"arm.altered_fraction": 0.7, "wgd.fraction": 0.55})
    assert out == {"aneuploidy": {"arm.altered_fraction": 0.7}, "wgd": {"wgd.fraction": 0.55}}


@pytest.mark.parametrize(
    ("raw", "fragment"),
    [
        ({"arm.nope": 0.7}, "unknown parameter arm.nope"),
        ({"arm.altered_fraction": "high"}, "arm.altered_fraction must be a number"),
        ({"arm.altered_fraction": True}, "arm.altered_fraction must be a number"),
        ({"arm.altered_fraction": 1.5}, "arm.altered_fraction must be between 0.5 and 1"),
        ({"arm.neutral_fraction": 0.6, "arm.altered_fraction": 0.6}, "must be below"),
    ],
)
def test_resolve_refuses_bad_values(raw: dict[str, object], fragment: str) -> None:
    with pytest.raises(P.ParamError) as exc:
        P.resolve_user_params(raw)
    assert any(fragment in p for p in exc.value.problems)


def test_resolve_reports_every_problem_at_once() -> None:
    with pytest.raises(P.ParamError) as exc:
        P.resolve_user_params({"arm.nope": 1, "wgd.fraction": 9})
    assert len(exc.value.problems) == 2


def test_load_params_file_flattens_tables(tmp_path: Path) -> None:
    f = tmp_path / "p.toml"
    f.write_text("[arm]\naltered_fraction = 0.7\n[wgd]\nfraction = 0.55\n", encoding="utf-8")
    assert P.load_params_file(f) == {"arm.altered_fraction": 0.7, "wgd.fraction": 0.55}


def test_load_params_file_reports_bad_toml(tmp_path: Path) -> None:
    f = tmp_path / "p.toml"
    f.write_text("[arm\n", encoding="utf-8")
    with pytest.raises(P.ParamError, match="not valid TOML"):
        P.load_params_file(f)


def test_parse_set() -> None:
    assert P.parse_set(["arm.altered_fraction=0.7", "wgd.fraction=0.55"]) == {
        "arm.altered_fraction": 0.7,
        "wgd.fraction": 0.55,
    }
    with pytest.raises(P.ParamError, match="key=value"):
        P.parse_set(["arm.altered_fraction"])


def test_tools_default_output_unchanged_by_explicit_defaults() -> None:
    prof = busy_profile()
    for tool, key in (
        (AneuploidyTool(), "arm.altered_fraction"),
        (GeneCnTool(), "gene.gain_offset"),
        (WgdTool(), "wgd.fraction"),
    ):
        base = tool.run(prof, {})
        same = tool.run(prof, {key: P.PARAMS[key].default})
        assert base.data == same.data and base.summary == same.summary


def test_custom_wgd_fraction_changes_call() -> None:
    prof = uniform_profile(2.0, 1.0)  # every segment major 2 -> fraction 1.0
    assert WgdTool().run(prof, {}).data["wgd"] is True
    prof_half = uniform_profile(1.0, 1.0)  # fraction 0.0
    assert WgdTool().run(prof_half, {"wgd.fraction": 0.3}).data["wgd"] is False


def test_custom_arm_altered_fraction_changes_calls() -> None:
    prof = busy_profile()
    strict = AneuploidyTool().run(prof, {"arm.altered_fraction": 1.0}).data["score"]
    loose = AneuploidyTool().run(prof, {"arm.altered_fraction": 0.5}).data["score"]
    assert strict <= AneuploidyTool().run(prof, {}).data["score"] <= loose
```

- [ ] **Step 2: Run them to see them fail**

Run: `pixi run pytest tests/test_params.py -q -p no:cacheprovider`
Expected: FAIL with `ModuleNotFoundError: No module named 'onca.params'`.

- [ ] **Step 3: Write `src/onca/params.py`**

```python
"""User-settable analysis parameters with standard defaults (evidence-layer spec §5a).

Every cutoff a tool uses is a named parameter. Defaults reproduce Onca's validated behaviour;
any override is recorded in provenance and labels the affected findings as custom.
"""

from __future__ import annotations

import math
import tomllib
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path

from onca.tools.base import Param


class ParamError(Exception):
    """One or more user parameters are unknown, malformed or out of range."""

    def __init__(self, problems: list[str]) -> None:
        super().__init__("Invalid analysis parameters: " + "; ".join(problems) + ".")
        self.problems = problems


@dataclass(frozen=True)
class ParamSpec:
    key: str
    tool: str
    default: float
    minimum: float
    maximum: float
    units: str
    meaning: str
    source: str


def _spec(key: str, tool: str, default: float, lo: float, hi: float, units: str, meaning: str,
          source: str) -> ParamSpec:
    return ParamSpec(key, tool, default, lo, hi, units, meaning, source)


_TAYLOR = "Taylor et al., Cancer Cell 2018"
_BIELSKI = "Bielski et al., Nature Genetics 2018"
_GISTIC = "GISTIC-style five-level states (Onca gene panel v1.1)"
_ONCA = "Onca evidence-layer spec 2026-10-07 (owner decision)"

PARAMS: dict[str, ParamSpec] = {
    s.key: s
    for s in (
        _spec("arm.gain_offset", "aneuploidy", 0.5, 0.1, 1.5, "copies",
              "a segment counts as gained at baseline + this many copies or more", _TAYLOR),
        _spec("arm.loss_offset", "aneuploidy", 0.5, 0.1, 1.5, "copies",
              "a segment counts as lost at baseline - this many copies or fewer", _TAYLOR),
        _spec("arm.altered_fraction", "aneuploidy", 0.8, 0.5, 1.0, "fraction of arm length",
              "an arm is gained or lost when at least this share of it is altered one way",
              _TAYLOR),
        _spec("arm.neutral_fraction", "aneuploidy", 0.2, 0.0, 0.5, "fraction of arm length",
              "an arm is neutral when less than this share is gained and less is lost",
              _TAYLOR),
        _spec("arm.min_coverage", "aneuploidy", 0.5, 0.1, 1.0, "fraction of arm length",
              "an arm is called only when segments cover at least this share of it", _TAYLOR),
        _spec("arm.borderline", "aneuploidy", 0.05, 0.0, 0.2, "fraction of arm length",
              "an arm call within this distance of its cutoff is flagged borderline", _ONCA),
        _spec("gene.gain_offset", "gene_cn", 0.5, 0.1, 1.5, "copies",
              "a gene is gained at baseline + this many copies or more", _GISTIC),
        _spec("gene.loss_offset", "gene_cn", 0.5, 0.1, 1.5, "copies",
              "a gene is lost at baseline - this many copies or fewer", _GISTIC),
        _spec("gene.deep_deletion_cn", "gene_cn", 0.5, 0.1, 1.0, "copies",
              "deep deletion when any overlapping segment is below this copy number", _GISTIC),
        _spec("gene.amp_ploidy_factor", "gene_cn", 2.0, 1.25, 5.0, "x ploidy",
              "amplification when the gene's minimum copy number is at least this times "
              "ploidy", _GISTIC),
        _spec("gene.borderline", "gene_cn", 0.1, 0.0, 0.5, "copies",
              "a gene call within this many copies of its cutoff is flagged borderline", _ONCA),
        _spec("wgd.fraction", "wgd", 0.5, 0.3, 0.7, "fraction of autosomal genome",
              "WGD when more than this share of the genome has a doubled major allele",
              _BIELSKI),
        _spec("wgd.counted_major_cn", "wgd", 1.5, 1.0, 3.0, "copies",
              "a segment's major allele counts as doubled at this copy number or more "
              "(1.5 = two or more after rounding)", _BIELSKI),
        _spec("wgd.borderline", "wgd", 0.05, 0.0, 0.2, "fraction of autosomal genome",
              "a WGD call within this distance of its cutoff is flagged borderline", _ONCA),
    )
}

# (lower key, upper key): the lower must be strictly below the upper.
_ORDERED = (("arm.neutral_fraction", "arm.altered_fraction"),)


def tool_params(tool: str) -> list[ParamSpec]:
    return [s for s in PARAMS.values() if s.tool == tool]


def value(params: Mapping[str, Param], key: str) -> float:
    """The override for `key` if present, else its default."""
    raw = params.get(key, PARAMS[key].default)
    return float(raw)


def effective(tool: str, overrides: Mapping[str, Param]) -> dict[str, float]:
    return {s.key: value(overrides, s.key) for s in tool_params(tool)}


def _fmt(x: float) -> str:
    return f"{x:g}"


def resolve_user_params(raw: Mapping[str, object]) -> dict[str, dict[str, Param]]:
    problems: list[str] = []
    clean: dict[str, float] = {}
    for key, val in raw.items():
        spec = PARAMS.get(key)
        if spec is None:
            problems.append(f"unknown parameter {key} (see `onca params show`)")
            continue
        if isinstance(val, bool) or not isinstance(val, int | float) or not math.isfinite(val):
            problems.append(f"{key} must be a number")
            continue
        if not spec.minimum <= float(val) <= spec.maximum:
            problems.append(
                f"{key} must be between {_fmt(spec.minimum)} and {_fmt(spec.maximum)} "
                f"{spec.units} (got {_fmt(float(val))})"
            )
            continue
        clean[key] = float(val)
    for lower, upper in _ORDERED:
        lo = clean.get(lower, PARAMS[lower].default)
        hi = clean.get(upper, PARAMS[upper].default)
        if (lower in clean or upper in clean) and not lo < hi:
            problems.append(f"{lower} ({_fmt(lo)}) must be below {upper} ({_fmt(hi)})")
    if problems:
        raise ParamError(problems)
    out: dict[str, dict[str, Param]] = {}
    for key, val in clean.items():
        out.setdefault(PARAMS[key].tool, {})[key] = val
    return out


def load_params_file(path: Path) -> dict[str, object]:
    try:
        data = tomllib.loads(path.read_text(encoding="utf-8"))
    except tomllib.TOMLDecodeError as exc:
        raise ParamError([f"{path.name} is not valid TOML ({exc})"]) from exc
    except OSError as exc:
        raise ParamError([f"cannot read {path} ({exc.strerror or exc})"]) from exc
    flat: dict[str, object] = {}

    def walk(prefix: str, node: Mapping[str, object]) -> None:
        for k, v in node.items():
            key = f"{prefix}.{k}" if prefix else k
            if isinstance(v, dict):
                walk(key, v)
            else:
                flat[key] = v

    walk("", data)
    return flat


def parse_set(items: list[str]) -> dict[str, object]:
    out: dict[str, object] = {}
    for item in items:
        key, sep, raw = item.partition("=")
        if not sep or not key.strip():
            raise ParamError([f"--set expects key=value, got {item!r}"])
        try:
            out[key.strip()] = float(raw)
        except ValueError:
            out[key.strip()] = raw.strip()
    return out
```

(Format with `ruff format` afterwards; the `_spec(...)` calls will be reflowed.)

- [ ] **Step 4: Make the tools read their parameters**

In `src/onca/tools/genome_state.py`, `WgdTool.run`:

```python
from onca import params as P  # add to imports (no import cycle: params imports only tools.base)

    def run(self, profile: TumourProfile, params: Mapping[str, Param]) -> ToolOutput:
        counted = P.value(params, "wgd.counted_major_cn")
        cutoff = P.value(params, "wgd.fraction")
        borderline = P.value(params, "wgd.borderline")
        # Only autosomal segments with known alleles count; the denominator is their length.
        segs = [s for s in autosomal_segments(profile) if s.major_cn is not None]
        ...
        doubled = sum(s.length for s in segs if s.major_cn is not None and s.major_cn >= counted)
        fraction = doubled / covered
        wgd = fraction > cutoff
        ...
        if abs(fraction - cutoff) <= borderline:
            flags.append("wgd_borderline")
        ...
            summary=(
                f"This tumour {verdict} whole-genome doubling: the major allele has two or more "
                f"copies across {fraction:.0%} of the autosomal genome (threshold {cutoff:.0%})."
            ),
```

Keep the module constants `COUNTED_MAJOR_CN`, `WGD_THRESHOLD` and `WGD_BORDERLINE`, because other modules import them. Add a comment saying they are the defaults and must equal `PARAMS[...].default`, and add this test line to `test_defaults_match_previous_constants`:
`from onca.tools import genome_state as gs; assert gs.WGD_THRESHOLD == P.PARAMS["wgd.fraction"].default`.
Do the same for `ARM_ALTERED`, `ARM_NEUTRAL`, `ARM_MIN_COVERAGE`, `DEEP_DELETION_CN` and `AMP_PLOIDY_FACTOR`.

In `src/onca/tools/aneuploidy.py`, `AneuploidyTool.run`: read `gain_off = P.value(params, "arm.gain_offset")`, `loss_off`, `altered`, `neutral` and `min_cov`, then replace the literals:

```python
                if s.total_cn >= baseline + gain_off:
                    gained += ov
                elif s.total_cn <= baseline - loss_off:
                    lost += ov
            g, lo = gained / arm.length, lost / arm.length
            if covered / arm.length < min_cov:
                calls[arm.name] = "not_called"
            elif g >= altered:
                calls[arm.name] = "gain"
            elif lo >= altered:
                calls[arm.name] = "loss"
            elif g < neutral and lo < neutral:
                calls[arm.name] = "neutral"
            else:
                calls[arm.name] = "not_called"
```

In `src/onca/tools/gene_cn.py`:
- Thread `gain_off`, `loss_off`, `deep_cn` and `amp_factor` through `_gain_loss_neutral(cn, baseline, sex_chrom, gain_off, loss_off)` and `_classify(cn, ploidy, baseline, sex_chrom, cut)`, where `cut` is a small frozen dataclass `GeneCuts(gain_off, loss_off, deep_cn, amp_factor)` built once in `run` from `P.value`.
- Replace every literal 0.5 / `DEEP_DELETION_CN` / `AMP_PLOIDY_FACTOR` use inside `run`, `_classify` and `_gain_loss_neutral` with the matching `cut.*` field.

- [ ] **Step 5: Run the tests**

Run: `pixi run pytest tests/test_params.py tests/test_aneuploidy.py tests/test_gene_cn.py tests/test_genome_state.py -q -p no:cacheprovider`
(Use `ls tests` to find the existing tool test files and include them all.)
Expected: all pass. The existing tool tests passing proves the defaults preserve behaviour.

- [ ] **Step 6: Full suite and gates, then commit**

Run: `pixi run test && pixi run lint && pixi run typecheck`

```bash
git add src/onca/params.py src/onca/tools tests/test_params.py
git commit -m "feat: analysis parameter registry with standard defaults; tools read their cutoffs from it"
```

---

### Task 2: Parameters at the analysis and CLI boundary, with honest labelling

**Files:**
- Modify:
  - `src/onca/analysis.py`
  - `src/onca/validation_status.py`
  - `src/onca/reference/store.py` (`comparable_features`)
  - `src/onca/agent/report.py` (`QC_CAVEATS`, `methods_paragraph`)
  - `src/onca/agent/chat.py` (re-runs keep the parameters)
  - `src/onca/cli.py` (`analyse --params/--set`)
- Create: `src/onca/evidence/__init__.py` (empty) and `src/onca/evidence/cli.py` (`params_app` with `show`)
- Test: `tests/test_params_analysis.py`

**Interfaces:**
- Consumes:
  - `resolve_user_params`, `load_params_file`, `parse_set`, `ParamError`, `tool_params`, `PARAMS` (Task 1)
- Produces:
  - `run_analysis(profile, tools, cancer_type=None, created_at=None, reference=None, params=None)`, where `params: Mapping[str, Mapping[str, Param]] | None` maps tool name to overrides
  - `CUSTOM_PARAMS_FLAG = "custom_parameters"` in `onca.analysis`
  - `CUSTOM_PARAMS_NOTE: str` in `onca.validation_status`
  - `params_from_results(results) -> dict[str, dict[str, Param]]` in `onca.analysis`

- [ ] **Step 1: Write the failing tests**

`tests/test_params_analysis.py`:

```python
from pathlib import Path

from typer.testing import CliRunner

from onca import validation_status
from onca.analysis import CUSTOM_PARAMS_FLAG, params_from_results, run_analysis
from onca.cli import app
from onca.reference.store import comparable_features
from onca.tools.registry import default_tools
from tests.agent.support import small_store
from tests.helpers import busy_profile
from tests.test_cin_signatures import FakeBackend

runner = CliRunner()


def _run(params=None):  # type: ignore[no-untyped-def]
    return run_analysis(
        busy_profile(), default_tools(FakeBackend()), cancer_type="BRCA",
        reference=small_store(), params=params,
    )


def test_defaults_identical_to_no_params() -> None:
    a, b = _run(), _run({})
    assert a.model_dump(exclude={"created_at"}) == b.model_dump(exclude={"created_at"})


def test_custom_param_marks_tool_and_records_provenance() -> None:
    r = _run({"aneuploidy": {"arm.altered_fraction": 0.7}})
    an = r.tool_results["aneuploidy"]
    assert an.provenance.params == {"arm.altered_fraction": 0.7}
    assert CUSTOM_PARAMS_FLAG in an.qc_flags
    assert validation_status.CUSTOM_PARAMS_NOTE.strip() in (an.summary or "")
    assert CUSTOM_PARAMS_FLAG not in r.tool_results["ploidy"].qc_flags


def test_custom_param_withholds_that_tools_percentiles_only() -> None:
    r = _run({"aneuploidy": {"arm.altered_fraction": 0.7}})
    feats = comparable_features(r)
    assert "aneuploidy.score" not in feats
    assert "ploidy.ploidy" in feats
    assert not any(c.feature == "aneuploidy.score" for c in r.reference_comparisons)


def test_params_from_results_round_trip() -> None:
    p = {"aneuploidy": {"arm.altered_fraction": 0.7}, "wgd": {"wgd.fraction": 0.55}}
    assert params_from_results(_run(p)) == p


def test_cli_set_and_params_file_refuse_bad_values(tmp_path: Path) -> None:
    seg = tmp_path / "x.tsv"
    seg.write_text("chromosome\tstart\tend\tcn\n1\t1\t1000\t2\n", encoding="utf-8")
    out = runner.invoke(
        app,
        ["analyse", str(seg), "--build", "hg38", "--cancer-type", "BRCA",
         "--out", str(tmp_path / "o"), "--set", "arm.altered_fraction=7"],
    )
    assert out.exit_code == 2
    assert "must be between 0.5 and 1" in out.output
    assert "Traceback" not in out.output
    assert not (tmp_path / "o" / "results.json").exists()


def test_params_show_lists_every_parameter() -> None:
    out = runner.invoke(app, ["params", "show"])
    assert out.exit_code == 0
    for key in ("arm.altered_fraction", "gene.amp_ploidy_factor", "wgd.counted_major_cn"):
        assert key in out.output
    assert "Taylor et al." in out.output
```

Also add to `tests/agent/test_chat.py`:

```python
def test_rerun_keeps_original_parameters(tmp_path: Path) -> None:
    # Build a session whose results were produced with a custom arm parameter, run a re-run,
    # and assert the re-run's aneuploidy provenance carries the same override.
    ...
```

Write it using that test file's existing session helpers (the `_session`/FakeModel pattern used by the other re-run tests). The test runs `run_analysis(..., params={"aneuploidy": {"arm.altered_fraction": 0.7}})` for the base results, issues one `rerun_analysis` tool call, and asserts `session` re-run results `tool_results["aneuploidy"].provenance.params == {"arm.altered_fraction": 0.7}`.

Also add to `tests/agent/test_report.py`:

```python
def test_methods_paragraph_names_custom_parameters() -> None:
    from onca.agent.report import methods_paragraph
    r = run_analysis(busy_profile(), default_tools(FakeBackend()), params={"wgd": {"wgd.fraction": 0.55}})
    text = methods_paragraph(r, "claude-opus-5-5")
    assert "custom parameters" in text and "wgd.fraction = 0.55 (standard 0.5)" in text
```

- [ ] **Step 2: Run them to see them fail**

Run: `pixi run pytest tests/test_params_analysis.py -q -p no:cacheprovider`
Expected: FAIL (ImportError on `CUSTOM_PARAMS_FLAG`).

- [ ] **Step 3: Implement**

`src/onca/validation_status.py`, next to the other notes:

```python
CUSTOM_PARAMS_NOTE = (
    " This result used custom parameters (see the methods), which are outside the validated "
    "settings; reference percentiles are withheld for it."
)
```

`src/onca/analysis.py`:

```python
from collections.abc import Mapping, Sequence

from onca.tools.base import INPUT_OUTSIDE_VALIDATION, Param, Tool, ToolResult, execute_tool

CUSTOM_PARAMS_FLAG = "custom_parameters"


def _run_tool(tool: Tool, profile: TumourProfile, overrides: Mapping[str, Param]) -> ToolResult:
    result = execute_tool(tool, profile, overrides)
    if overrides and result.status is ToolStatus.OK:
        result = validation_status.mark_unvalidated(result, validation_status.CUSTOM_PARAMS_NOTE)
        result = result.model_copy(update={"qc_flags": [*result.qc_flags, CUSTOM_PARAMS_FLAG]})
    elif not validation_status.tool_validated(tool.name):
        result = validation_status.mark_unvalidated(result)
    elif INPUT_OUTSIDE_VALIDATION in result.qc_flags:
        result = validation_status.mark_unvalidated(
            result, validation_status.OUTSIDE_VALIDATED_INPUT_NOTE
        )
    if caveat := validation_status.tool_caveat(tool.name):
        result = validation_status.add_caveat(result, caveat)
    return result


def params_from_results(results: AnalysisResults) -> dict[str, dict[str, Param]]:
    return {
        name: dict(r.provenance.params)
        for name, r in results.tool_results.items()
        if r.provenance.params
    }
```

`run_analysis` gains `params: Mapping[str, Mapping[str, Param]] | None = None` and calls `_run_tool(t, profile, (params or {}).get(t.name, {}))`. Import `ToolStatus`.

`src/onca/reference/store.py`, `comparable_features`: at the top, set `custom = {n for n, r in results.tool_results.items() if r.provenance.params}`. Wrap each `if (p := tr.get("ploidy")) and ...` condition with `and "ploidy" not in custom`, and likewise for every tool, using its own name.

`src/onca/agent/report.py`:
- Add `"custom_parameters": "Custom analysis parameters were used for this tool; results are outside the validated settings and have no reference percentiles."` to `QC_CAVEATS`. The existing AST test that enumerates flags requires this entry.
- In `methods_paragraph`, after `ref`:

```python
    custom = [
        f"{k} = {v:g} (standard {PARAMS[k].default:g})"
        for r in results.tool_results.values()
        for k, v in sorted(r.provenance.params.items())
        if k in PARAMS and isinstance(v, int | float)
    ]
    params_text = f" Custom parameters: {'; '.join(custom)}." if custom else ""
```

  Insert `{params_text}` after `{ref}`, and import `PARAMS` from `onca.params`.

`src/onca/agent/chat.py`: wherever a re-run calls `run_analysis(...)`, pass `params=params_from_results(self.results)`. Use `grep -n "run_analysis(" src/onca/agent/chat.py` to find the call sites.

`src/onca/evidence/cli.py`:

```python
"""CLI for parameters, evidence bundles and explanations."""

from __future__ import annotations

import typer

from onca.params import PARAMS

params_app = typer.Typer(help="Analysis parameters and their standard defaults.")


@params_app.command("show")
def params_show() -> None:
    """List every analysis parameter with its default, allowed range, units and source."""
    for s in PARAMS.values():
        typer.echo(f"{s.key} = {s.default:g}  [{s.minimum:g} to {s.maximum:g}] {s.units}")
        typer.echo(f"    {s.meaning}. Source: {s.source}.")
```

`src/onca/cli.py`:
- Register the command with `app.add_typer(params_app, name="params")`.
- `analyse` gains these options:

```python
    params_file: Annotated[
        Path | None, typer.Option("--params", exists=True, dir_okay=False,
                                  help="TOML file of analysis parameters to change")
    ] = None,
    set_: Annotated[
        list[str] | None, typer.Option("--set", help="Change one parameter: key=value")
    ] = None,
```

  Before loading the profile:

```python
    try:
        raw = load_params_file(params_file) if params_file else {}
        raw |= parse_set(set_ or [])
        user_params = resolve_user_params(raw)
    except ParamError as exc:
        typer.echo(str(exc), err=True)
        raise typer.Exit(code=2) from exc
```

  Pass `params=user_params` to `run_analysis`. If `user_params` is not empty, echo `"Note: custom parameters in use: ..."` listing them.

- [ ] **Step 4: Run the tests**

Run: `pixi run pytest tests/test_params_analysis.py tests/agent/test_chat.py tests/agent/test_report.py tests/test_reference_store.py -q -p no:cacheprovider` (find the existing reference-store test file name with `ls tests`).
Expected: PASS.

- [ ] **Step 5: Full suite, schema unchanged, commit**

Run: `pixi run test && pixi run lint && pixi run typecheck && pixi run schema && git diff --exit-code docs/contracts/results.schema.json`

```bash
git add src tests
git commit -m "feat: user parameters on onca analyse, custom-parameter labelling and percentile withholding"
```

---

### Task 3: One display-precision table

**Files:**
- Create: `src/onca/precision.py`
- Modify:
  - `src/onca/agent/summaries.py` (`format_scalar` and the gene/CIN display lines use the table)
  - `src/onca/tools/genome_state.py`, `wgii.py`, `loh.py`, `gene_cn.py`, `cin_signatures.py` (the summary f-strings use `display`)
- Test: `tests/test_precision.py`

**Interfaces:**
- Produces:
  - `Kind = Literal["ploidy", "copy_number", "fraction", "purity", "wgii", "activity", "count", "bp", "flag", "text"]`
  - `display(kind: Kind, value: object) -> str`
  - `basis(kind: Kind) -> str`
  - `DECIMALS: dict[Kind, int | None]`

**Display changes (owner-approved 2026-10-07; recorded in the methods log):**
1. Gene copy number in model summaries goes from 1 decimal to 2 (matching `gene_cn` data and its own summary text).
2. Purity is shown as a percentage with as many decimals as were supplied beyond two. For example, 0.77 → `77%` (unchanged) and 0.7712 → `77.12%` (was `77%`).

Everything else is unchanged.

- [ ] **Step 1: Write the failing tests**

`tests/test_precision.py`:

```python
import ast
from pathlib import Path

import pytest

from onca.precision import basis, display


@pytest.mark.parametrize(
    ("kind", "value", "shown"),
    [
        ("ploidy", 2.58737, "2.59"),
        ("copy_number", 4.0, "4.00"),
        ("fraction", 0.5123, "51%"),
        ("purity", 0.77, "77%"),
        ("purity", 0.7712, "77.12%"),
        ("wgii", 0.5212, "0.52"),
        ("activity", 0.5361, "0.54"),
        ("count", 18, "18"),
        ("bp", 1234567, "1,234,567 bp"),
        ("flag", True, "yes"),
        ("flag", False, "no"),
        ("text", "loss", "loss"),
    ],
)
def test_display(kind: str, value: object, shown: str) -> None:
    assert display(kind, value) == shown  # type: ignore[arg-type]


def test_none_is_not_available() -> None:
    assert display("ploidy", None) == "not available"


def test_every_kind_has_basis() -> None:
    from onca.precision import DECIMALS
    for kind in DECIMALS:
        assert basis(kind)


def test_no_module_formats_numbers_on_its_own() -> None:
    """Tools and summaries must not use f-string format specs (":.2f", ":.0%", ":g", ...):
    every displayed number goes through onca.precision.display."""
    root = Path("src/onca")
    offenders = []
    for path in [*root.joinpath("tools").glob("*.py"), root / "agent" / "summaries.py"]:
        tree = ast.parse(path.read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            if isinstance(node, ast.FormattedValue) and node.format_spec is not None:
                offenders.append(f"{path}:{node.lineno}")
    assert offenders == []
```

- [ ] **Step 2: Run them to see them fail**

Run: `pixi run pytest tests/test_precision.py -q -p no:cacheprovider`
Expected: FAIL (`ModuleNotFoundError: onca.precision`).

- [ ] **Step 3: Write `src/onca/precision.py`**

```python
"""One table of display precision and its basis (evidence-layer spec §4). Full values are kept
in the evidence bundle; displays never claim more precision than the input supports."""

from __future__ import annotations

from decimal import Decimal
from typing import Literal

Kind = Literal[
    "ploidy", "copy_number", "fraction", "purity", "wgii", "activity", "count", "bp", "flag",
    "text",
]

DECIMALS: dict[Kind, int | None] = {
    "ploidy": 2,
    "copy_number": 2,
    "fraction": 0,  # shown as a whole percentage
    "purity": None,  # as supplied (see display)
    "wgii": 2,
    "activity": 2,
    "count": 0,
    "bp": 0,
    "flag": None,
    "text": None,
}

_BASIS: dict[Kind, str] = {
    "ploidy": "2 decimals: a length-weighted mean of segment copy numbers (or the caller's value)",
    "copy_number": "2 decimals: a length-weighted mean of segment copy numbers",
    "fraction": "whole percent: a share of the genome measured from segment lengths",
    "purity": "as supplied by the copy-number caller or the user",
    "wgii": "2 decimals: an average of per-chromosome altered fractions",
    "activity": "2 decimals: signature activities from the Drews et al. method",
    "count": "integer count",
    "bp": "integer base pairs",
    "flag": "yes or no",
    "text": "category",
}


def basis(kind: Kind) -> str:
    return _BASIS[kind]


def _supplied_decimals(x: float) -> int:
    exp = Decimal(repr(x)).normalize().as_tuple().exponent
    return max(0, -exp) if isinstance(exp, int) else 0


def display(kind: Kind, value: object) -> str:
    if value is None:
        return "not available"
    if kind == "flag":
        return "yes" if bool(value) else "no"
    if kind == "text" or isinstance(value, str):
        return str(value)
    x = float(value)  # type: ignore[arg-type]
    if kind == "fraction":
        return f"{100 * x:.0f}%"
    if kind == "purity":
        places = max(0, _supplied_decimals(x) - 2)
        return f"{100 * x:.{places}f}%"
    if kind == "bp":
        return f"{int(x):,} bp"
    if kind == "count":
        return str(int(x))
    places = DECIMALS[kind]
    return f"{x:.{places}f}"
```

- [ ] **Step 4: Use it everywhere it applies**

- `summaries.format_scalar(key, value)`:
  - map `PERCENT_KEYS` other than `purity` to `"fraction"`, `purity` to `"purity"`, and `TWO_DP_KEYS` to `ploidy`/`wgii`;
  - `_bp` keys to `"bp"`, bools to `"flag"`, and int-valued count keys (`score`, `arms_called`, `chromosomes_used`) to `"count"`.
  - Keep the list and `None` handling. Leave `f"{value:g}"` as a fallback, through a `display("text", repr-free str)` call: use `str(value)`.
- Gene copy number: `display("copy_number", cn)`. CIN activity: `display("activity", act)`.
- Tool summary f-strings: replace `{ploidy:.2f}` with `{display("ploidy", ploidy)}`, `{altered:.0%}` with `{display("fraction", altered)}`, `{fraction:.0%}` and `{cutoff:.0%}` with `display("fraction", ...)`, `{wgii:.2f}` with `display("wgii", wgii)`, `{wgii:.0%}` with `display("fraction", wgii)`, `{loh_fraction:.0%}` with `display("fraction", ...)`, `{v:.2f}` in CIN with `display("activity", v)`, and in loh `{homdel_bp / 1e6:.1f} Mb` with `display("megabases", ...)`.
- To support that last case, add kind `"megabases"` (1 decimal; basis "1 decimal: total length in millions of base pairs"; display `f"{x / 1e6:.1f} Mb"` taking base pairs) to the table and its test parametrisation.

- [ ] **Step 5: Run the tests (existing summary and tool tests pin today's text)**

Run: `pixi run pytest tests/test_precision.py tests/agent/test_summaries.py tests -q -p no:cacheprovider -x` (or plain `pixi run test`).
Expected: PASS, except the gene copy-number display assertions in `tests/agent/test_summaries.py` that expect 1 decimal. Update those to 2 decimals, citing display change 1 above in the test comment.

- [ ] **Step 6: Gates and commit**

Run: `pixi run test && pixi run lint && pixi run typecheck`

```bash
git add src tests
git commit -m "feat: one display-precision table used by summaries and tool text"
```

---

### Task 4: Evidence model, the evidence-returning execute path, the segments table and data-derived findings

**Files:**
- Create:
  - `src/onca/evidence/model.py`
  - `src/onca/evidence/segments.py`
  - `src/onca/evidence/findings.py`
  - `src/onca/evidence/build.py`
- Modify: `src/onca/tools/base.py`, `src/onca/analysis.py`
- Test: `tests/evidence/__init__.py`, `tests/evidence/test_model_and_build.py`

**Interfaces:**
- Consumes:
  - `display`, `basis` (Task 3)
  - `params_from_results`, `CUSTOM_PARAMS_FLAG` (Task 2)
- Produces (`onca.evidence.model`):

```python
TableName = Literal["segments", "arms", "genes", "regions", "sensitivity"]
FindingStatus = Literal["ok", "skipped", "failed", "withheld"]
class Pointer(BaseModel): table: TableName; key_column: str; keys: list[str] = []; filter: str | None = None
class Sensitivity(BaseModel): status: Literal["holds", "changes", "not_checked"]; tested: list[str] = []; changed_at: list[str] = []; note: str | None = None
class Validation(BaseModel): validated: bool; caveat: str | None = None; note: str | None = None
class Source(BaseModel): input_columns: list[str]; citation: str; params: dict[str, float] = {}
class Finding(BaseModel): id: str; title: str; tool: str; tool_version: str = ""; result_id: str = ""
    status: FindingStatus = "ok"; reason: str | None = None
    call: str | None = None; value: float | int | bool | str | None = None
    display: str = ""; display_precision: str = ""; precision_basis: str = ""
    rule: str = ""; threshold: float | None = None; margin: float | None = None
    margin_units: str | None = None; borderline: bool | None = None; borderline_margin: float | None = None
    sensitivity: Sensitivity = Sensitivity(status="not_checked", note="not computed")
    evidence: list[Pointer] = []; source: Source = Source(input_columns=[], citation="")
    validation: Validation = Validation(validated=False)
class ToolEvidence(BaseModel): findings: list[Finding] = []; arms: list[dict[str, Any]] = []; genes: list[dict[str, Any]] = []; regions: list[dict[str, Any]] = []
class Manifest(BaseModel): schema_version: Literal["1"] = "1"; onca_version: str; created_at: str; results_sha256: str = ""; tables: dict[str, TableInfo]; sensitivity_grid: list[str]
class TableInfo(BaseModel): rows: int; columns: dict[str, str]  # column -> meaning (units)
class EvidenceBundle(BaseModel): manifest: Manifest; findings: list[Finding]; tables: dict[TableName, list[dict[str, Any]]]
COLUMNS: dict[TableName, dict[str, str]]  # every column of every table with meaning and units
def make_finding(*, kind: Kind, value: object, **fields: Any) -> Finding  # fills display/display_precision/precision_basis
```

- `onca.evidence.segments`:
  - `segment_id(i: int) -> str`, which returns `f"seg{i:05d}"`
  - `segments_table(profile: TumourProfile, baseline: int) -> list[dict[str, Any]]`
- `onca.evidence.findings`:
  - `data_findings(result: ToolResult, profile: TumourProfile) -> list[Finding]`, covering ploidy, fga, purity, wgii, loh_fraction, homdel_fraction and cin:CXn
  - `skipped_findings(result: ToolResult) -> list[Finding]`
- `onca.tools.base`:
  - `ToolOutput.evidence: ToolEvidence | None = Field(default=None, exclude=True)`
  - `execute_tool_with_evidence(tool, profile, params) -> tuple[ToolResult, ToolEvidence | None]`
  - `execute_tool` returns `execute_tool_with_evidence(...)[0]`
- `onca.evidence.build`:
  - `run_analysis_with_evidence(profile, tools, cancer_type=None, created_at=None, reference=None, params=None, sensitivity=True) -> tuple[AnalysisResults, EvidenceBundle]`
  - `finalise_findings(results, findings) -> list[Finding]`, which fills tool_version, result_id, validation and source.params from the results
- `onca.analysis.run_analysis` keeps its signature and returns `run_analysis_with_evidence(..., sensitivity=False)[0]`. To avoid an import cycle, move the body into `onca.evidence.build` and have `analysis.run_analysis` import it lazily inside the function.

- [ ] **Step 1: Write the failing tests**

`tests/evidence/test_model_and_build.py`:

```python
from onca.analysis import run_analysis
from onca.evidence.build import run_analysis_with_evidence
from onca.evidence.model import COLUMNS, make_finding
from onca.evidence.segments import segment_id, segments_table
from onca.results import results_json_schema
from onca.tools.registry import default_tools
from tests.helpers import busy_profile, make_profile
from tests.test_cin_signatures import FakeBackend


def _both():  # type: ignore[no-untyped-def]
    return run_analysis_with_evidence(
        busy_profile(), default_tools(FakeBackend()), cancer_type="BRCA",
        created_at="2026-10-07T00:00:00+00:00", sensitivity=False,
    )


def test_results_unchanged_by_evidence_path() -> None:
    results, _ = _both()
    plain = run_analysis(busy_profile(), default_tools(FakeBackend()), cancer_type="BRCA",
                         created_at="2026-10-07T00:00:00+00:00")
    assert results == plain
    assert "evidence" not in results.model_dump_json()
    assert '"evidence"' not in results_json_schema()


def test_segments_table_full_precision_and_states() -> None:
    prof = make_profile([("1", 1, 1000, 2.7, 2.0, 0.7), ("1", 1001, 2000, 1.0, 1.0, 0.0),
                         ("2", 1, 1000, 2.0, None, None)])
    rows = segments_table(prof, baseline=2)
    assert [r["segment_id"] for r in rows] == [segment_id(0), segment_id(1), segment_id(2)]
    assert rows[0]["total_cn"] == 2.7 and rows[0]["state"] == "gain"
    assert rows[1]["state"] == "loss" and rows[1]["loh"] is True
    assert rows[2]["loh"] is None and rows[2]["major_cn"] is None
    assert set(rows[0]) == set(COLUMNS["segments"])


def test_every_tool_result_has_findings_with_status() -> None:
    results, bundle = _both()
    tools_with_findings = {f.tool for f in bundle.findings}
    assert tools_with_findings >= set(results.tool_results)
    for f in bundle.findings:
        assert f.result_id == results.tool_results[f.tool].result_id
        assert f.display and f.precision_basis or f.status != "ok"


def test_data_findings_values_full_precision() -> None:
    from onca.tools.genome_state import ploidy_and_baseline
    results, bundle = _both()
    by_id = {f.id: f for f in bundle.findings}
    full_ploidy = ploidy_and_baseline(busy_profile())[0]
    assert by_id["ploidy"].value == full_ploidy  # not the 4-dp value stored in results.json
    assert round(full_ploidy, 4) == results.tool_results["ploidy"].data["ploidy"]
    assert by_id["fga"].value == pytest.approx(
        results.tool_results["ploidy"].data["fraction_genome_altered"], abs=5e-5)
    assert by_id["fga"].display.endswith("%")
    assert any(i.startswith("cin:CX") for i in by_id)


def test_skipped_tool_findings_have_reason_and_no_rows() -> None:
    prof = make_profile([("1", 1, 1000, 2.0, None, None)])
    results, bundle = run_analysis_with_evidence(prof, default_tools(FakeBackend()),
                                                 sensitivity=False)
    wgd = [f for f in bundle.findings if f.tool == "wgd"]
    assert wgd and all(f.status == "skipped" and f.reason and not f.evidence for f in wgd)


def test_make_finding_fills_precision() -> None:
    f = make_finding(kind="ploidy", value=2.58737, id="ploidy", title="Ploidy", tool="ploidy")
    assert f.display == "2.59" and f.display_precision == "2 decimals" and f.precision_basis
```

- [ ] **Step 2: Run them to see them fail**

Run: `pixi run pytest tests/evidence -q -p no:cacheprovider`
Expected: FAIL (`ModuleNotFoundError: onca.evidence.build`).

- [ ] **Step 3: Implement the model (`src/onca/evidence/model.py`)**

Write the classes exactly as in Interfaces. Set `model_config = ConfigDict(extra="forbid")` on each. Then:

```python
COLUMNS: dict[TableName, dict[str, str]] = {
    "segments": {
        "segment_id": "stable segment identifier (input order)",
        "chromosome": "chromosome name",
        "start": "first base, 1-based inclusive",
        "end": "last base, 1-based inclusive",
        "length_bp": "segment length in base pairs",
        "total_cn": "total copy number as supplied (full precision)",
        "major_cn": "major-allele copy number as supplied, empty if not supplied",
        "minor_cn": "minor-allele copy number as supplied, empty if not supplied",
        "baseline": "baseline copy number (rounded ploidy)",
        "state": "gain, loss or neutral against the baseline (segment rounded, as for FGA)",
        "loh": "true when minor copy number < 0.5 and total >= 0.5; empty without alleles",
    },
    "arms": {
        "arm": "chromosome arm (Taylor et al. 2018)",
        "chromosome": "chromosome name",
        "start": "arm start, 1-based",
        "end": "arm end, 1-based",
        "covered_fraction": "share of the arm length covered by segments",
        "weighted_cn": "length-weighted mean copy number over covered bases",
        "gained_fraction": "share of the arm length at or above the gain cutoff",
        "lost_fraction": "share of the arm length at or below the loss cutoff",
        "call": "gain, loss, neutral or not_called",
        "margin": "signed distance from the deciding cutoff (fraction of arm length)",
        "borderline": "true when |margin| <= arm.borderline",
        "called": "true when the arm counted towards the callable arms",
    },
    "genes": {
        "symbol": "gene symbol (Onca panel)",
        "chromosome": "chromosome name",
        "start": "gene start, 1-based (GENCODE v46)",
        "end": "gene end, 1-based (GENCODE v46)",
        "role": "oncogene, tumour_suppressor or other panel role",
        "copy_number": "length-weighted mean copy number over the gene (full precision)",
        "min_cn": "lowest copy number of any overlapping segment",
        "state": "amplification, gain, neutral, loss, deep_deletion, not_assessed or not_covered",
        "partial": "true when overlapping segments disagree in state",
        "margin": "signed distance from the deciding cutoff (copies)",
        "borderline": "true when |margin| <= gene.borderline",
        "region_id": "amplified or deep-deleted region containing the gene, if any",
    },
    "regions": {
        "region_id": "stable region identifier <type>-<chromosome>-<start>",
        "type": "amplification or deep_deletion",
        "chromosome": "chromosome name",
        "start": "region start, 1-based",
        "end": "region end, 1-based",
        "peak_cn": "highest (amplification) or lowest (deep deletion) segment copy number",
        "segment_ids": "segments merged into the region, separated by ;",
        "genes": "panel genes overlapping the region, separated by ;",
    },
    "sensitivity": {
        "finding_id": "finding re-tested",
        "parameter": "what was nudged (ploidy, purity, or a parameter key)",
        "tested_value": "value used for the re-run",
        "call": "call at that value, empty when not checked",
        "holds": "true, false, or not_checked",
        "note": "why a point was not checked",
    },
}
```

`make_finding` maps each kind to a `display_precision` label: `"2 decimals"`, `"whole percent"`, `"as supplied"`, `"integer"` or `"category"`. It derives the label from `DECIMALS`.

- [ ] **Step 4: Implement the execute path (`src/onca/tools/base.py`)**

Add `evidence: "ToolEvidence | None" = Field(default=None, exclude=True)` to `ToolOutput`. Import `ToolEvidence` under `TYPE_CHECKING` and call `ToolOutput.model_rebuild()` at the end of `onca/evidence/model.py` import time. Simpler and cycle-free alternative: type the field as `Any` and document it. **Use `Any`**: `evidence: Any = Field(default=None, exclude=True)`. Then:
- rename the body of `execute_tool` to `execute_tool_with_evidence(...)`, which returns `(ToolResult(...), output.evidence if output else None)`;
- on the invalid-params path, return `(..., None)`;
- `execute_tool` returns `execute_tool_with_evidence(tool, profile, params)[0]`.

- [ ] **Step 5: Segments, data findings and build**

`src/onca/evidence/segments.py`:

```python
from typing import Any

from onca.models import TumourProfile

LOH_ZERO = 0.5  # same as onca.tools.loh.ZERO_CN


def segment_id(i: int) -> str:
    return f"seg{i:05d}"


def segments_table(profile: TumourProfile, baseline: int) -> list[dict[str, Any]]:
    rows = []
    for i, s in enumerate(profile.segments):
        r = round(s.total_cn)
        state = "gain" if r > baseline else "loss" if r < baseline else "neutral"
        loh = None if s.minor_cn is None else (s.minor_cn < LOH_ZERO and s.total_cn >= LOH_ZERO)
        rows.append({
            "segment_id": segment_id(i), "chromosome": s.chromosome, "start": s.start,
            "end": s.end, "length_bp": s.length, "total_cn": s.total_cn,
            "major_cn": s.major_cn, "minor_cn": s.minor_cn, "baseline": baseline,
            "state": state, "loh": loh,
        })
    return rows
```

Import `ZERO_CN` from `onca.tools.loh` instead of redefining it, and delete `LOH_ZERO`.

**Full precision without duplicating formulas.** `results.json` stores rounded values. Before writing `findings.py`, extract each tool's formula into a module-level helper in the tool's own module, and make the tool's `run` call it:
- `fraction_genome_altered(segs, baseline) -> float` in `genome_state.py`;
- `wgii_value(segs, baseline) -> tuple[float, int]` in `wgii.py`;
- `loh_fractions(segs) -> tuple[float, float]` in `loh.py`.

`data_findings` calls the same helpers on the profile, together with `ploidy_and_baseline`, to get full-precision values. It never re-implements a formula. Existing tool tests prove that the tools' output is unchanged.

`src/onca/evidence/findings.py`: `data_findings(result, profile)` returns findings for an OK result. Values come from the helpers above (full precision); everything else comes from `result.data`. Add `import pytest` to the Task 4 test module.
- **ploidy tool:**
  - `ploidy`: kind `ploidy`. Rule: "length-weighted mean autosomal copy number (or the caller's ploidy when supplied)". Evidence pointer: `Pointer(table="segments", key_column="segment_id", filter="autosomes")`. `input_columns=["total_cn"]` plus `"caller ploidy"` when `ploidy_source == "caller"`.
  - `fga`: kind `fraction`. Rule: "share of the autosomal genome whose rounded copy number differs from the baseline". Pointer filter `"autosomes, state != neutral"`.
  - `purity`, only when not `None`: kind `purity`, rule "supplied by the caller or user; Onca does not estimate purity", `input_columns=["purity"]`.
- **wgii:** `wgii`, kind `wgii`, rule from the citation, pointer filter `"autosomes"`.
- **loh:**
  - `loh_fraction`: kind `fraction`, pointer filter `"loh == true"`.
  - `homdel_fraction`: kind `fraction`, pointer filter `"total_cn < 0.5"`.
- **cin_signatures:**
  - one `cin:CXn` per activity: kind `activity`, title `f"CIN signature {n} ({sig})"`, rule "signature activity from the Drews et al. 2022 method", `source.citation` the result's citation, sensitivity `not_checked` with note "CIN signatures do not use ploidy or purity; sensitivity checks are not run for them in this version".
  - one per withheld signature: `status="withheld"`, `reason=WITHHELD_REASON`.
- wgd, aneuploidy and gene_cn findings come from `ToolOutput.evidence` (Tasks 5–7). Until those tasks land, `data_findings` returns `[]` for them.

`skipped_findings(result)` returns one finding `id=result.tool_name`, with title = `result.title`, `status` = `result.status.value`, and `reason` = the fixed text from `onca.agent.summaries.SKIPPED_REASON`/`FAILED_REASON`, followed by " Local reason: " and `result.reason`. These findings are local only, so the real reason is allowed. The finding carries no evidence.

`src/onca/evidence/build.py`:

```python
def run_analysis_with_evidence(profile, tools, cancer_type=None, created_at=None,
                               reference=None, params=None, sensitivity=True):
    collected: dict[str, ToolEvidence | None] = {}
    tool_results = {}
    for t in tools:
        overrides = (params or {}).get(t.name, {})
        result, ev = execute_tool_with_evidence(t, profile, overrides)
        tool_results[t.name] = _label(t, result, overrides)  # the Task 2 _run_tool logic
        collected[t.name] = ev
    results = AnalysisResults(...)  # exactly the previous run_analysis body, then the reference block
    _, baseline = ploidy_and_baseline(profile)  # guarded: InsufficientDataError -> baseline 2
    findings: list[Finding] = []
    for name, r in results.tool_results.items():
        if r.status is not ToolStatus.OK:
            findings += skipped_findings(r)
        elif (ev := collected.get(name)) is not None:
            findings += ev.findings
        else:
            findings += data_findings(r, profile)
    findings = finalise_findings(results, findings)
    tables = {
        "segments": segments_table(profile, baseline),
        "arms": _rows(collected, "arms"), "genes": _rows(collected, "genes"),
        "regions": _rows(collected, "regions"), "sensitivity": [],
    }
    bundle = EvidenceBundle(manifest=Manifest(onca_version=__version__,
        created_at=results.created_at, tables={k: TableInfo(rows=len(v), columns=COLUMNS[k])
        for k, v in tables.items()}, sensitivity_grid=[]), findings=findings, tables=tables)
    if sensitivity:
        from onca.evidence.sensitivity import add_sensitivity  # Task 8
        bundle = add_sensitivity(bundle, profile, tools, params or {})
    return results, bundle
```

Move `_run_tool` from `analysis.py` into `build.py` as `_label` and delete it from `analysis.py`; `analysis.run_analysis` delegates. Until Task 8 exists, guard the sensitivity import: `run_analysis` always passes `sensitivity=False`, and Task 4's tests use `sensitivity=False`.

`finalise_findings(results, findings)` sets, per finding:
- `tool_version`, `result_id` and `source.params` (from the result provenance) and `source.citation` (if empty);
- `validation`: `validated = "method_not_validated" not in qc_flags and validation_status.tool_validated(tool)`; `caveat = validation_status.tool_caveat(tool)`; `note` = `CUSTOM_PARAMS_NOTE` if `CUSTOM_PARAMS_FLAG in qc_flags`, else `None`.

- [ ] **Step 6: Run the tests**

Run: `pixi run pytest tests/evidence tests/test_analysis.py -q -p no:cacheprovider` (find the existing analysis test file with `ls tests`).
Expected: PASS.

- [ ] **Step 7: Gates, schema unchanged, commit**

Run: `pixi run test && pixi run lint && pixi run typecheck && pixi run schema && git diff --exit-code docs/contracts/results.schema.json`

```bash
git add src tests
git commit -m "feat: evidence model, evidence-returning tool execution, segments table and data-derived findings"
```

---

### Task 5: WGD evidence (rule, margin, borderline, pointer)

**Files:**
- Modify: `src/onca/tools/genome_state.py` (`WgdTool.run` returns `evidence`)
- Test: `tests/evidence/test_wgd_evidence.py`

**Interfaces:**
- Consumes: `make_finding`, `Pointer`, `ToolEvidence`, `segment_id` (Task 4); `P.value` (Task 1)
- Produces: the finding `id="wgd"`, with `call` "yes"/"no", `value` = the full-precision fraction, `threshold` = `wgd.fraction`, `margin` = fraction − cutoff, `margin_units="fraction of autosomal genome"`, `borderline` per `wgd.borderline`, and a pointer to the segments with `major_cn >= counted`.

- [ ] **Step 1: Write the failing tests**

`tests/evidence/test_wgd_evidence.py`:

```python
import pytest

from onca.evidence.segments import segment_id
from onca.genome import AUTOSOMES, chromosome_length, GenomeBuild
from onca.tools.genome_state import WgdTool
from tests.helpers import make_profile


def _profile(doubled_share: float):  # type: ignore[no-untyped-def]
    """Each autosome: first `doubled_share` of its length major 2, rest major 1."""
    specs = []
    for c in AUTOSOMES:
        n = chromosome_length(GenomeBuild.GRCH38, c)
        cut = max(1, int(n * doubled_share))
        specs.append((c, 1, cut, 3.0, 2.0, 1.0))
        if cut < n:
            specs.append((c, cut + 1, n, 2.0, 1.0, 1.0))
    return make_profile(specs)


@pytest.mark.parametrize(("share", "call", "sign"), [(0.7, "yes", 1), (0.3, "no", -1)])
def test_wgd_margin_sign_matches_call(share: float, call: str, sign: int) -> None:
    out = WgdTool().run(_profile(share), {})
    f = next(x for x in out.evidence.findings if x.id == "wgd")
    assert f.call == call and (f.margin or 0) * sign > 0
    assert f.threshold == 0.5 and f.margin_units == "fraction of autosomal genome"
    assert f.value == pytest.approx(out.data["fraction_major_cn_ge_2"], abs=1e-4)


def test_exactly_on_cutoff_is_no_and_borderline() -> None:
    prof = make_profile([("1", 1, 1000, 3.0, 2.0, 1.0), ("2", 1, 1000, 2.0, 1.0, 1.0)])
    out = WgdTool().run(prof, {})
    f = out.evidence.findings[0]
    assert f.call == "no" and f.margin == 0.0 and f.borderline is True


def test_pointer_lists_doubled_segments() -> None:
    prof = make_profile([("1", 1, 1000, 3.0, 2.0, 1.0), ("2", 1, 3000, 2.0, 1.0, 1.0)])
    f = WgdTool().run(prof, {}).evidence.findings[0]
    assert f.evidence[0].table == "segments" and f.evidence[0].keys == [segment_id(0)]
    assert "major_cn >= 1.5" in f.rule and "Bielski" in f.source.citation


def test_custom_cutoff_reflected_in_rule_and_threshold() -> None:
    f = WgdTool().run(_profile(0.6), {"wgd.fraction": 0.65}).evidence.findings[0]
    assert f.threshold == 0.65 and f.call == "no" and "(custom; standard 50%)" in f.rule
```

- [ ] **Step 2: Run them to see them fail**

Run: `pixi run pytest tests/evidence/test_wgd_evidence.py -q -p no:cacheprovider`
Expected: FAIL (`AttributeError: 'NoneType' object has no attribute 'findings'`).

- [ ] **Step 3: Implement in `WgdTool.run`**

Segment IDs need the profile's segment index: enumerate `profile.segments`, keep the index of each counted autosomal segment with `major_cn >= counted`, and build `keys=[segment_id(i) for i in doubled_idx]`. Rule text (the shared helper is defined in `onca.evidence.model` as `custom_note(key, used)`, which returns `" (custom; standard X)"` when `used != default`, with fractions shown as percent for keys whose units start with "fraction", and `""` otherwise):

```python
rule = (
    f"WGD when more than {display('fraction', cutoff)}{custom_note('wgd.fraction', cutoff)} of "
    f"the autosomal genome with known alleles has major_cn >= {counted:g}"
    f"{custom_note('wgd.counted_major_cn', counted)} (two or more copies after rounding)"
)
evidence = ToolEvidence(findings=[make_finding(
    kind="fraction", value=fraction, id="wgd", title="Whole-genome doubling", tool=self.name,
    call="yes" if wgd else "no", rule=rule, threshold=cutoff, margin=fraction - cutoff,
    margin_units="fraction of autosomal genome", borderline=abs(fraction - cutoff) <= borderline,
    borderline_margin=borderline,
    evidence=[Pointer(table="segments", key_column="segment_id", keys=keys)],
    source=Source(input_columns=["major_cn", "minor_cn"], citation=self.citation),
)])
```

Pass `evidence=evidence` to `ToolOutput`. Add `custom_note` to `onca/evidence/model.py`, with a unit test in `test_model_and_build.py`:
- `custom_note("wgd.fraction", 0.5) == ""`
- `custom_note("wgd.fraction", 0.65) == " (custom; standard 50%)"`
- `custom_note("gene.gain_offset", 0.7) == " (custom; standard 0.5)"`

- [ ] **Step 4: Run tests, then commit**

Run: `pixi run pytest tests/evidence -q -p no:cacheprovider && pixi run test && pixi run lint && pixi run typecheck`

```bash
git add src tests
git commit -m "feat: WGD evidence with rule, margin, borderline and doubled-segment pointer"
```

---

### Task 6: Arm evidence

**Files:**
- Modify: `src/onca/tools/aneuploidy.py`
- Test: `tests/evidence/test_arm_evidence.py`

**Interfaces:**
- Produces:
  - one `arms` row per Taylor arm, with the columns in `COLUMNS["arms"]`;
  - findings `arm:<name>` (all 39);
  - finding `aneuploidy_score` (kind `count`; `call` = str(score); evidence pointer = the arms table with the called gain/loss keys).
- The margin follows "Spec clarifications" §1. `borderline` = `abs(margin) <= arm.borderline` when the margin is not `None`.

- [ ] **Step 1: Write the failing tests**

`tests/evidence/test_arm_evidence.py`:

```python
import pytest

from onca.annotation import arms
from onca.genome import GenomeBuild
from onca.tools.aneuploidy import AneuploidyTool
from tests.helpers import make_profile


def _arm(name: str):  # type: ignore[no-untyped-def]
    return next(a for a in arms(GenomeBuild.GRCH38) if a.name == name)


def _one_arm_profile(name: str, gained_share: float):  # type: ignore[no-untyped-def]
    a = _arm(name)
    cut = a.start + int(a.length * gained_share) - 1
    specs = [(a.chromosome, a.start, cut, 3.0, 2.0, 1.0)]
    if cut < a.end:
        specs.append((a.chromosome, cut + 1, a.end, 2.0, 1.0, 1.0))
    # baseline 2: add diploid mass elsewhere so ploidy rounds to 2
    specs.append(("2", 1, 200_000_000, 2.0, 1.0, 1.0))
    return make_profile(specs)


def _row(out, name):  # type: ignore[no-untyped-def]
    return next(r for r in out.evidence.arms if r["arm"] == name)


@pytest.mark.parametrize(
    ("share", "call", "sign"),
    [(0.9, "gain", 1), (0.1, "neutral", 1), (0.5, "not_called", -1)],
)
def test_arm_call_and_margin_sign(share: float, call: str, sign: int) -> None:
    out = AneuploidyTool().run(_one_arm_profile("8q", share), {})
    row = _row(out, "8q")
    assert row["call"] == call == out.data["calls"]["8q"]
    assert row["margin"] * sign > 0


def test_exactly_80_percent_is_gain_with_zero_margin_and_borderline() -> None:
    out = AneuploidyTool().run(_one_arm_profile("8q", 0.8), {})
    row = _row(out, "8q")
    assert row["call"] == "gain"
    assert row["margin"] == pytest.approx(0.0, abs=1e-6) and row["borderline"] is True


def test_low_coverage_arm_has_no_margin() -> None:
    out = AneuploidyTool().run(_one_arm_profile("8q", 0.9), {})
    row = _row(out, "17p")  # not covered at all
    assert row["call"] == "not_called" and row["margin"] is None and row["called"] is False


def test_findings_consistent_with_data() -> None:
    out = AneuploidyTool().run(_one_arm_profile("8q", 0.9), {})
    by_id = {f.id: f for f in out.evidence.findings}
    assert len([i for i in by_id if i.startswith("arm:")]) == 39
    assert by_id["aneuploidy_score"].value == out.data["score"]
    gained = [r["arm"] for r in out.evidence.arms if r["call"] == "gain"]
    assert gained == out.data["gained_arms"]
    assert by_id["arm:8q"].evidence[0].table == "segments"
    assert "80%" in by_id["arm:8q"].rule and "Taylor" in by_id["arm:8q"].source.citation
```

- [ ] **Step 2: Run them to see them fail**

Run: `pixi run pytest tests/evidence/test_arm_evidence.py -q -p no:cacheprovider`
Expected: FAIL.

- [ ] **Step 3: Implement in `AneuploidyTool.run`**

Inside the arm loop, also accumulate `cn_bases += ov * s.total_cn` and the segment indices with `ov > 0`. After the call is decided:

```python
            if covered / arm.length < min_cov:
                margin = None
            elif call == "gain":
                margin = g - altered
            elif call == "loss":
                margin = lo - altered
            elif call == "neutral":
                margin = neutral - max(g, lo)
            else:
                margin = max(g, lo) - altered
            row = {
                "arm": arm.name, "chromosome": arm.chromosome, "start": arm.start,
                "end": arm.end, "covered_fraction": covered / arm.length,
                "weighted_cn": (cn_bases / covered) if covered else None,
                "gained_fraction": g, "lost_fraction": lo, "call": call, "margin": margin,
                "borderline": None if margin is None else abs(margin) <= border,
                "called": call != "not_called",
            }
```

The finding `arm:<name>` uses kind `text`, `value=call`, `call=call` and `title=f"Arm {name}: {call.replace('_', ' ')}"`. Its rule text spells out the cutoffs with `custom_note`, for example "gain when >= 80% of the arm is at baseline + 0.5 copies or more; loss likewise at baseline - 0.5 or fewer; neutral when < 20% is gained and < 20% lost; not called below 50% coverage or in between". Set `threshold=altered`, `margin`, `margin_units="fraction of arm length"`, `borderline`, `borderline_margin=border`, `evidence=[Pointer(table="arms", key_column="arm", keys=[name]), Pointer(table="segments", key_column="segment_id", keys=idx_keys)]` and `source=Source(input_columns=["total_cn"], citation=self.citation)`. Keep `data` and `summary` exactly as before.

- [ ] **Step 4: Run tests, then commit**

Run: `pixi run pytest tests/evidence tests/test_aneuploidy.py -q -p no:cacheprovider && pixi run test && pixi run lint && pixi run typecheck`

```bash
git add src tests
git commit -m "feat: arm-level evidence rows, margins and findings for aneuploidy"
```

---

### Task 7: Gene evidence and amplified/deleted regions

**Files:**
- Create: `src/onca/evidence/regions.py`
- Modify: `src/onca/tools/gene_cn.py`
- Test: `tests/evidence/test_gene_evidence.py`

**Interfaces:**
- Produces: `regions(profile, ploidy, cuts, panel) -> list[dict]` in `onca.evidence.regions`, where `cuts` is the `GeneCuts` from Task 1.
  - Merging: consecutive segments, sorted by (chromosome order, start), on the same chromosome, each amplified (`total_cn >= amp_factor * ploidy`) or each deep-deleted (`total_cn < deep_cn`), with `next.start <= prev.end + 1`. Any gap breaks a region.
  - `region_id = f"{type}-{chromosome}-{start}"`.
  - `peak_cn` is the max for an amplification and the min for a deep deletion.
  - `genes` lists the panel genes overlapping the region.
- Gene rows follow `COLUMNS["genes"]`.
- Findings:
  - `gene:<symbol>` for every panel gene;
  - `region:<id>` for every region (kind `copy_number`, `value=peak_cn`, `call=type`).
- Gene margins, in copies:
  - deep_deletion: `deep_cn − min_cn`
  - amplification: `min_cn − amp_factor × ploidy`
  - gain: `weighted − (baseline + gain_off)`
  - loss: `(baseline − loss_off) − weighted`
  - neutral: `min(weighted − (baseline − loss_off), (baseline + gain_off) − weighted)`
  - not_assessed / not_covered: `None`
- A margin is ≥ 0 when the gene is firmly in its state.

- [ ] **Step 1: Write the failing tests**

`tests/evidence/test_gene_evidence.py`:

```python
import pytest

from onca.annotation import gene_panel
from onca.genome import GenomeBuild
from onca.tools.gene_cn import GeneCnTool
from tests.helpers import make_profile


def _gene(sym: str):  # type: ignore[no-untyped-def]
    return next(g for g in gene_panel(GenomeBuild.GRCH38) if g.gene == sym)


def _amplicon_profile():  # type: ignore[no-untyped-def]
    genes = [_gene(s) for s in ("CCND1", "FGF19", "FGF3", "FGF4")]
    lo, hi = min(g.start for g in genes) - 1000, max(g.end for g in genes) + 1000
    mid = (lo + hi) // 2
    return make_profile([
        ("11", 1, lo - 1, 2.0, 1.0, 1.0),
        ("11", lo, mid, 9.0, 8.0, 1.0),        # two adjacent amplified segments
        ("11", mid + 1, hi, 10.0, 9.0, 1.0),
        ("11", hi + 1, 135_000_000, 2.0, 1.0, 1.0),
        ("2", 1, 240_000_000, 2.0, 1.0, 1.0),
    ])


def test_adjacent_amplified_segments_merge_into_one_region_with_genes() -> None:
    out = GeneCnTool().run(_amplicon_profile(), {})
    regs = [r for r in out.evidence.regions if r["type"] == "amplification"]
    assert len(regs) == 1
    assert {"CCND1", "FGF19", "FGF3", "FGF4"} <= set(regs[0]["genes"])
    assert regs[0]["peak_cn"] == 10.0 and len(regs[0]["segment_ids"]) == 2
    rid = regs[0]["region_id"]
    assert rid.startswith("amplification-11-")
    ccnd1 = next(g for g in out.evidence.genes if g["symbol"] == "CCND1")
    assert ccnd1["region_id"] == rid and ccnd1["state"] == "amplification"
    assert ccnd1["margin"] > 0


def test_gap_splits_regions() -> None:
    prof = make_profile([("11", 1000, 2000, 9.0, 8.0, 1.0), ("11", 2100, 3000, 9.0, 8.0, 1.0),
                         ("2", 1, 240_000_000, 2.0, 1.0, 1.0)])
    out = GeneCnTool().run(prof, {})
    assert len([r for r in out.evidence.regions if r["type"] == "amplification"]) == 2


def test_gain_exactly_on_cutoff_has_zero_margin() -> None:
    g = _gene("MYC")
    prof = make_profile([("8", 1, 145_000_000, 2.5, 2.0, 0.5), ("2", 1, 240_000_000, 2.0, 1.0, 1.0),
                         ("3", 1, 198_000_000, 2.0, 1.0, 1.0)])
    out = GeneCnTool().run(prof, {})
    row = next(r for r in out.evidence.genes if r["symbol"] == g.gene)
    assert row["state"] == out.data["genes"]["MYC"]["state"] == "gain"
    assert row["margin"] == pytest.approx(0.0) and row["borderline"] is True


def test_gene_findings_match_data_and_full_precision() -> None:
    out = GeneCnTool().run(_amplicon_profile(), {})
    by_id = {f.id: f for f in out.evidence.findings}
    assert len([i for i in by_id if i.startswith("gene:")]) == len(out.data["genes"])
    for sym, info in out.data["genes"].items():
        assert by_id[f"gene:{sym}"].call == info["state"]
    amp = {r["symbol"] for r in out.evidence.genes if r["state"] == "amplification"}
    assert amp == set(out.data["amplified"])
    assert any(i.startswith("region:amplification-11-") for i in by_id)


def test_not_covered_gene_has_no_margin() -> None:
    out = GeneCnTool().run(_amplicon_profile(), {})
    row = next(r for r in out.evidence.genes if r["state"] == "not_covered")
    assert row["margin"] is None and row["copy_number"] is None
```

- [ ] **Step 2: Run them to see them fail**

Run: `pixi run pytest tests/evidence/test_gene_evidence.py -q -p no:cacheprovider`
Expected: FAIL.

- [ ] **Step 3: Implement**

`src/onca/evidence/regions.py`: implement `regions(...)` as specified in Interfaces. Use `onca.genome` chromosome ordering (`AUTOSOMES` + `X`, `Y`; take the order from `onca.genome` if exported, else `sorted` by `(chromosome_rank(c), start)`). Use `segment_id(i)` with each segment's original profile index.

In `GeneCnTool.run`:
- keep `min_cn = min(s.total_cn for s, _ in hits)` and the hit indices;
- compute `margin` per the Interfaces rules, then build the gene row and finding;
- after the loop, call `regions(...)` and set each gene row's `region_id` by overlap;
- leave `data` and `summary` unchanged (`copy_number` in data stays rounded to 2);
- the `genes` evidence row and the finding `value` carry the full `weighted`.

The finding `gene:<symbol>` uses kind `copy_number`, `value=weighted`, `call=state`, `title=f"{symbol}: {state.replace('_', ' ')}"`. Its rule describes the state that applied, including `custom_note`, for example "amplification when the gene's lowest overlapping copy number is >= 2 x ploidy (2 x 2.59 = 5.18 copies)". Set `threshold` = the deciding cutoff in copies, `margin_units="copies"` and `evidence=[Pointer(table="genes", key_column="symbol", keys=[symbol]), Pointer(table="segments", ...)]`. For not_covered, use `status="ok"`, `call="not_covered"`, `value=None`, `display="not covered"` and no margin. Region findings point to the regions table row and its segments.

- [ ] **Step 4: Run tests, then commit**

Run: `pixi run pytest tests/evidence tests/test_gene_cn.py -q -p no:cacheprovider && pixi run test && pixi run lint && pixi run typecheck`

```bash
git add src tests
git commit -m "feat: gene evidence rows, margins and merged amplified/deleted regions"
```

---

### Task 8: Sensitivity checks

**Files:**
- Create: `src/onca/evidence/sensitivity.py`
- Modify: `src/onca/evidence/build.py` (`sensitivity=True` by default; `analysis.run_analysis` still passes `False`)
- Test: `tests/evidence/test_sensitivity.py`

**Interfaces:**
- Produces:
  - `PLOIDY_DELTAS = (-0.2, -0.1, 0.1, 0.2)`
  - `CALL_TOOLS = ("wgd", "aneuploidy", "gene_cn")`
  - `THRESHOLD_KEYS = {"wgd": [("wgd.fraction", "wgd.borderline")], "aneuploidy": [("arm.altered_fraction", "arm.borderline")], "gene_cn": [("gene.gain_offset", "gene.borderline"), ("gene.loss_offset", "gene.borderline")]}`
  - `add_sensitivity(bundle, profile, tools, params) -> EvidenceBundle`
- The function fills each call finding's `sensitivity` and appends rows to `tables["sensitivity"]`.
- Grid points:
  - **Ploidy:** a derived profile `profile.model_copy(update={"ploidy": base_ploidy + d})` for each delta, with `base_ploidy` from `ploidy_and_baseline`. A point whose derived ploidy is ≤ 0 is `not_checked`. WGD does not read ploidy, so for WGD each ploidy point records the unchanged call. Re-running it is cheap.
  - **Thresholds:** `overrides | {key: used ± used_borderline}`. If the result fails `resolve_user_params`, the point is `not_checked` with the note "outside the allowed range".
  - **Purity:** one row per run with `finding_id="*"`, `parameter="purity"`, `holds="not_checked"` and note "not applicable: no M1 call depends on purity".
- Only findings from `CALL_TOOLS` whose `status == "ok"` and `call is not None` are re-tested.
- A finding's `Sensitivity`:
  - `status="holds"` if the call is the same at every checked point; `"changes"` otherwise;
  - `tested` = human labels such as `"ploidy 2.39"` or `"arm.altered_fraction 0.75"`;
  - `changed_at` = the labels where the call differed.
- `tables["sensitivity"]` gets one row per (finding, point).
- `manifest.sensitivity_grid` records the labels.
- A grid point whose tool returns a status other than OK records `not_checked` with the note "re-run did not complete".

- [ ] **Step 1: Write the failing tests**

`tests/evidence/test_sensitivity.py`:

```python
from onca.evidence.build import run_analysis_with_evidence
from onca.tools.registry import default_tools
from tests.evidence.test_wgd_evidence import _profile as wgd_profile
from tests.helpers import busy_profile
from tests.test_cin_signatures import FakeBackend


def _bundle(prof, params=None):  # type: ignore[no-untyped-def]
    return run_analysis_with_evidence(prof, default_tools(FakeBackend()), params=params)[1]


def test_clear_wgd_holds() -> None:
    f = next(x for x in _bundle(wgd_profile(0.9)).findings if x.id == "wgd")
    assert f.sensitivity.status == "holds" and f.sensitivity.tested


def test_borderline_wgd_changes_under_threshold_nudge() -> None:
    f = next(x for x in _bundle(wgd_profile(0.53)).findings if x.id == "wgd")
    assert f.sensitivity.status == "changes"
    assert any(lbl.startswith("wgd.fraction") for lbl in f.sensitivity.changed_at)


def test_out_of_range_nudge_is_not_checked_and_others_run() -> None:
    b = _bundle(busy_profile(), {"aneuploidy": {"arm.altered_fraction": 1.0}})
    rows = [r for r in b.tables["sensitivity"]
            if r["parameter"] == "arm.altered_fraction" and r["tested_value"] > 1.0]
    assert rows and all(r["holds"] == "not_checked" and "allowed range" in r["note"]
                        for r in rows)
    assert any(r["parameter"] == "ploidy" and r["holds"] != "not_checked"
               for r in b.tables["sensitivity"])


def test_purity_recorded_as_not_applicable() -> None:
    rows = [r for r in _bundle(busy_profile()).tables["sensitivity"] if r["parameter"] == "purity"]
    assert len(rows) == 1 and "no M1 call depends on purity" in rows[0]["note"]


def test_continuous_and_cin_findings_not_checked() -> None:
    b = _bundle(busy_profile())
    for f in b.findings:
        if f.id in {"ploidy", "fga", "wgii"} or f.id.startswith("cin:"):
            assert f.sensitivity.status == "not_checked"
```

- [ ] **Step 2: Run them to see them fail**

Run: `pixi run pytest tests/evidence/test_sensitivity.py -q -p no:cacheprovider`
Expected: FAIL (`ModuleNotFoundError: onca.evidence.sensitivity`).

- [ ] **Step 3: Implement `add_sensitivity`**

1. For each tool in `tools` with `t.name in CALL_TOOLS`, re-run via `execute_tool_with_evidence(t, derived_profile, overrides)` at each grid point.
2. Read the calls with `{f.id: f.call for f in ev.findings}` when `ev` is not `None` and the result status is OK.
3. Compare them with the base finding calls, then build the rows and summaries as specified in Interfaces.
4. Continuous findings (ploidy, fga, purity, wgii, loh_fraction, homdel_fraction, and aneuploidy_score's numeric value) keep `not_checked` with the note "continuous measure; sensitivity applies to calls". The exception is `aneuploidy_score`, whose `call` is the score string, so it is re-tested.
5. Return `bundle.model_copy(update=...)` with the updated findings, tables and manifest. Recompute `manifest.tables["sensitivity"].rows`.

- [ ] **Step 4: Run tests, then commit**

Run: `pixi run pytest tests/evidence -q -p no:cacheprovider && pixi run test && pixi run lint && pixi run typecheck`

```bash
git add src tests
git commit -m "feat: deterministic sensitivity checks for WGD, arm and gene calls"
```

---

### Task 9: Bundle writing and reading

**Files:**
- Create: `src/onca/evidence/bundle.py`
- Test: `tests/evidence/test_bundle.py`

**Interfaces:**
- Produces:
  - `EvidenceError(Exception)` with `.kind: Literal["missing", "mismatch", "damaged"]`
  - `write_bundle(bundle: EvidenceBundle, out_dir: Path, results_path: Path) -> Path`, which writes `out_dir/"evidence"` and returns its path
  - `read_bundle(evidence_dir: Path, results_path: Path) -> EvidenceBundle`, which verifies and loads `findings.json` and `manifest.json` and checks each table's existence and row count. Table rows are read as strings and are not re-typed.
- Write format:
  - CSV through `csv.writer` (`lineterminator="\n"`), UTF-8, with a header of `COLUMNS[name]` keys in order;
  - `None` → empty, bools → `true`/`false`, floats → `repr(x)`, lists → `";".join`;
  - `findings.json` holds `[f.model_dump(mode="json") for f in findings]`, indented by 2;
  - `manifest.json` holds the manifest with `results_sha256` = the SHA-256 of `results_path.read_bytes()`.
- The write is atomic: write into `out_dir/".evidence.tmp-<pid>"`, then `os.replace` over any existing `evidence/`. If `evidence/` exists, first rename it to `.evidence.old-<pid>`, replace, then delete the old copy with `shutil.rmtree`. On any exception, delete the temporary folder and re-raise.

- [ ] **Step 1: Write the failing tests**

`tests/evidence/test_bundle.py`:

```python
import csv
import json
from pathlib import Path

import pytest

from onca.evidence.build import run_analysis_with_evidence
from onca.evidence.bundle import EvidenceError, read_bundle, write_bundle
from onca.evidence.model import COLUMNS
from onca.results import write_results
from onca.tools.registry import default_tools
from tests.helpers import busy_profile
from tests.test_cin_signatures import FakeBackend


def _written(tmp_path: Path) -> tuple[Path, Path]:
    results, bundle = run_analysis_with_evidence(busy_profile(), default_tools(FakeBackend()))
    rp = tmp_path / "results.json"
    write_results(results, rp)
    return write_bundle(bundle, tmp_path, rp), rp


def test_round_trip_and_columns(tmp_path: Path) -> None:
    ev, rp = _written(tmp_path)
    b = read_bundle(ev, rp)
    for name, cols in COLUMNS.items():
        with (ev / f"{name}.csv").open(encoding="utf-8", newline="") as fh:
            header = next(csv.reader(fh))
        assert header == list(cols)
        assert b.manifest.tables[name].columns == cols
    assert b.findings and json.loads((ev / "findings.json").read_text())[0]["id"]


def test_full_precision_floats(tmp_path: Path) -> None:
    ev, _ = _written(tmp_path)
    text = (ev / "segments.csv").read_text(encoding="utf-8")
    assert "\r" not in text and "true" in text or "false" in text


def test_mismatched_results_refused(tmp_path: Path) -> None:
    ev, rp = _written(tmp_path)
    rp.write_text(rp.read_text() + " ", encoding="utf-8")
    with pytest.raises(EvidenceError) as exc:
        read_bundle(ev, rp)
    assert exc.value.kind == "mismatch" and "onca evidence build" in str(exc.value)


@pytest.mark.parametrize("victim", ["arms.csv", "findings.json", "manifest.json"])
def test_damaged_or_missing_file_is_clean_error(tmp_path: Path, victim: str) -> None:
    ev, rp = _written(tmp_path)
    (ev / victim).unlink()
    with pytest.raises(EvidenceError) as exc:
        read_bundle(ev, rp)
    assert exc.value.kind in {"damaged", "missing"} and victim in str(exc.value)


def test_row_count_mismatch_is_damaged(tmp_path: Path) -> None:
    ev, rp = _written(tmp_path)
    lines = (ev / "genes.csv").read_text(encoding="utf-8").splitlines()
    (ev / "genes.csv").write_text("\n".join(lines[:-1]) + "\n", encoding="utf-8")
    with pytest.raises(EvidenceError, match="genes.csv"):
        read_bundle(ev, rp)


def test_no_bundle_is_missing(tmp_path: Path) -> None:
    rp = tmp_path / "results.json"
    rp.write_text("{}", encoding="utf-8")
    with pytest.raises(EvidenceError) as exc:
        read_bundle(tmp_path / "evidence", rp)
    assert exc.value.kind == "missing"


def test_failed_write_leaves_previous_bundle(tmp_path: Path, monkeypatch) -> None:  # type: ignore[no-untyped-def]
    ev, rp = _written(tmp_path)
    before = (ev / "manifest.json").read_text()
    import onca.evidence.bundle as B
    monkeypatch.setattr(B, "_write_tables", lambda *a, **k: (_ for _ in ()).throw(OSError("disk")))
    results, bundle = run_analysis_with_evidence(busy_profile(), default_tools(FakeBackend()))
    with pytest.raises(OSError):
        write_bundle(bundle, tmp_path, rp)
    assert (ev / "manifest.json").read_text() == before
    assert not list(tmp_path.glob(".evidence.tmp-*"))
```

- [ ] **Step 2: Run them to see them fail**

Run: `pixi run pytest tests/evidence/test_bundle.py -q -p no:cacheprovider`
Expected: FAIL.

- [ ] **Step 3: Implement `src/onca/evidence/bundle.py`**

Implement it per Interfaces, with `_write_tables(tmp_dir, bundle)` as a separate function so the failure test can patch it. Error messages:
- **missing:** `"No evidence found at {dir}. Run `onca evidence build {results} --input <segments file>` to create it."`
- **mismatch:** `"This evidence belongs to a different analysis than {results.name}. Run `onca evidence build` to rebuild it."`
- **damaged:** `"The evidence file {name} is missing or unreadable ({detail}). Run `onca evidence build` to rebuild it."`

Catch `OSError`, `json.JSONDecodeError`, `pydantic.ValidationError` and `csv.Error` while reading, and map each to `damaged`. A missing table file is `damaged` and names the file. A missing `evidence/` folder is `missing`.

- [ ] **Step 4: Run tests, then commit**

Run: `pixi run pytest tests/evidence -q -p no:cacheprovider && pixi run test && pixi run lint && pixi run typecheck`

```bash
git add src tests
git commit -m "feat: atomic, checksum-linked evidence bundle writer and verifying reader"
```

---

### Task 10: `onca analyse`/`demo` write the bundle; `onca evidence build`

**Files:**
- Modify:
  - `src/onca/cli.py` (`analyse`, `demo`, `_finish`; register `evidence_app`)
  - `src/onca/evidence/cli.py` (`evidence_app` with `build`)
  - `src/onca/evidence/build.py` (`rebuild_evidence`)
- Test: `tests/evidence/test_cli_build.py`

**Interfaces:**
- Consumes:
  - `write_bundle`, `read_bundle`, `EvidenceError` (Task 9)
  - `run_analysis_with_evidence` (Tasks 4–8)
  - `load_matching_profile` (`onca.agent.commands`, M1b)
  - `params_from_results` (Task 2)
- Produces: `rebuild_evidence(results: AnalysisResults, profile: TumourProfile, tools: Sequence[Tool]) -> EvidenceBundle`.
  - It re-runs every tool except `cin_signatures` with `params_from_results(results)`.
  - It checks that each re-run `ToolResult.data` equals the stored data. If any differs, it raises `EvidenceError("mismatch", "results.json was produced by a different Onca version or settings; re-run `onca analyse`.")`.
  - CIN findings come from the stored result via `data_findings`.
  - It then finalises the findings and runs sensitivity, exactly like `run_analysis_with_evidence`. Share the private helpers rather than copying them.

- [ ] **Step 1: Write the failing tests**

`tests/evidence/test_cli_build.py`:

```python
from pathlib import Path

from typer.testing import CliRunner

from onca.cli import app

runner = CliRunner()


def _segments(tmp_path: Path) -> Path:
    p = tmp_path / "tumour.tsv"
    rows = ["chromosome\tstart\tend\ttotal_cn\tmajor_cn\tminor_cn"]
    for c in range(1, 23):
        rows.append(f"{c}\t1\t50000000\t3\t2\t1")
        rows.append(f"{c}\t50000001\t100000000\t2\t1\t1")
    p.write_text("\n".join(rows) + "\n", encoding="utf-8")
    return p


def test_analyse_writes_bundle_next_to_results(tmp_path: Path) -> None:
    seg = _segments(tmp_path)
    out = runner.invoke(app, ["analyse", str(seg), "--build", "hg38", "--cancer-type", "BRCA",
                              "--out", str(tmp_path / "o")])
    assert out.exit_code in (0, 1), out.output  # CIN may be skipped without R
    assert (tmp_path / "o" / "evidence" / "findings.json").exists()
    assert "Evidence written to" in out.output


def test_evidence_build_refuses_wrong_input(tmp_path: Path) -> None:
    seg = _segments(tmp_path)
    runner.invoke(app, ["analyse", str(seg), "--build", "hg38", "--cancer-type", "BRCA",
                        "--out", str(tmp_path / "o")])
    other = tmp_path / "other.tsv"
    other.write_text(seg.read_text(encoding="utf-8").replace("\t3\t2\t1", "\t4\t3\t1"),
                     encoding="utf-8")
    out = runner.invoke(app, ["evidence", "build", str(tmp_path / "o" / "results.json"),
                              "--input", str(other)])
    assert out.exit_code == 1 and "does not match" in out.output
    assert "Traceback" not in out.output


def test_evidence_build_rebuilds_matching(tmp_path: Path) -> None:
    seg = _segments(tmp_path)
    runner.invoke(app, ["analyse", str(seg), "--build", "hg38", "--cancer-type", "BRCA",
                        "--out", str(tmp_path / "o")])
    ev = tmp_path / "o" / "evidence"
    import shutil
    shutil.rmtree(ev)
    out = runner.invoke(app, ["evidence", "build", str(tmp_path / "o" / "results.json"),
                              "--input", str(seg)])
    assert out.exit_code == 0, out.output
    assert (ev / "manifest.json").exists()
```

- [ ] **Step 2: Run them to see them fail**

Run: `pixi run pytest tests/evidence/test_cli_build.py -q -p no:cacheprovider`
Expected: FAIL.

- [ ] **Step 3: Implement**

- `analyse` and `demo` call `run_analysis_with_evidence(...)` instead of `run_analysis`.
- `_finish(results, out, bundle)` writes `results.json`, then `write_bundle(bundle, out, out / "results.json")`, and echoes `Evidence written to {path}`. If the bundle write raises `OSError`, it echoes "Evidence not written ({exc}); results.json is complete. Run `onca evidence build` to retry." and keeps the existing exit-code logic.
- `evidence_app` in `src/onca/evidence/cli.py`:

```python
evidence_app = typer.Typer(help="Evidence bundles behind each finding.")


@evidence_app.command("build")
def evidence_build(
    results_path: Annotated[Path, typer.Argument(exists=True, dir_okay=False, readable=True)],
    input_file: Annotated[Path, typer.Option("--input", exists=True, dir_okay=False,
                                             help="The segments file that was analysed")],
) -> None:
    """Rebuild the evidence bundle for an existing results.json."""
    results = _load_results(results_path)  # reuse onca.agent.commands._load_results
    profile, reason = load_matching_profile(input_file, results)
    if profile is None:
        typer.echo(f"Evidence not built: {reason}", err=True)
        raise typer.Exit(code=1)
    try:
        bundle = rebuild_evidence(results, profile, default_tools())
        path = write_bundle(bundle, results_path.parent, results_path)
    except EvidenceError as exc:
        typer.echo(f"Evidence not built: {exc}", err=True)
        raise typer.Exit(code=1) from exc
    except OSError as exc:
        typer.echo(f"Evidence not written: {exc}", err=True)
        raise typer.Exit(code=1) from exc
    typer.echo(f"Evidence written to {path}")
```

  The reason text of `load_matching_profile` on a checksum mismatch must contain "does not match". Check its current wording and, if needed, wrap it here: `f"the input file does not match the one analysed ({reason})"`.
- Register it with `app.add_typer(evidence_app, name="evidence")`.

- [ ] **Step 4: Run tests, then commit**

Run: `pixi run pytest tests/evidence tests/test_cli.py -q -p no:cacheprovider && pixi run test && pixi run lint && pixi run typecheck`

```bash
git add src tests
git commit -m "feat: analyse and demo write the evidence bundle; onca evidence build rebuilds it"
```

---

### Task 11: `onca explain`

**Files:**
- Create: `src/onca/evidence/explain.py`
- Modify: `src/onca/evidence/cli.py` (the `explain` command), `src/onca/cli.py` (register `app.command("explain")`)
- Test: `tests/evidence/test_explain.py`

**Interfaces:**
- Produces:
  - `resolve_finding_id(words: list[str]) -> str`, which maps:
    - `["wgd"]` → `"wgd"`
    - `["arm", "17p"]` → `"arm:17p"`
    - `["gene", "ccnd1"]` → `"gene:CCND1"`
    - `["region", "<id>"]` → `"region:<id>"`
    - `["cin", "3"]` or `["CX3"]` → `"cin:CX3"`
    - anything else → the words joined by `":"`
  - `format_finding(f: Finding, bundle: EvidenceBundle) -> str`
  - `format_list(bundle) -> str`

Output format (exact lines, omitted when not applicable):

```
<title>: <display>  (<validation word>)
Rule: <rule>
Measured: <display> (full value <repr(value)>; <display_precision>: <precision_basis>)
Margin: <signed margin><units suffix> from the cutoff <threshold> (borderline: yes|no, within <borderline_margin>)
Sensitivity: <holds across N checks | changes at: a, b | not checked: note>
Evidence: <table>.csv rows <keys joined by ", " (first 10, then "and N more")> | <table>.csv where <filter>
Source: <input columns>; <tool> <tool_version>; <citation>
Parameters: <key = v (standard d); ...>          # only when source.params
Validation: <caveat and/or note>                 # only when present
Status: <skipped|failed|withheld> — <reason>      # replaces Rule..Sensitivity for non-ok
```

- The validation word is `validated`, `validated, see caveat`, `not validated` or `custom parameters, outside validated settings`.
- Every number in the output comes from the `precision.display` of the finding's kind. Margins use the margin units: fractions are shown as percentage points (`+14.3 points`, one decimal) and copies with 2 decimals (`+0.40 copies`).

- [ ] **Step 1: Write the failing tests**

`tests/evidence/test_explain.py`:

```python
from pathlib import Path

from typer.testing import CliRunner

from onca.cli import app
from onca.evidence.explain import resolve_finding_id
from tests.evidence.test_cli_build import _segments

runner = CliRunner()


def _analysed(tmp_path: Path) -> Path:
    runner.invoke(app, ["analyse", str(_segments(tmp_path)), "--build", "hg38",
                        "--cancer-type", "BRCA", "--out", str(tmp_path / "o")])
    return tmp_path / "o" / "results.json"


def test_resolve_ids() -> None:
    assert resolve_finding_id(["arm", "17p"]) == "arm:17p"
    assert resolve_finding_id(["gene", "ccnd1"]) == "gene:CCND1"
    assert resolve_finding_id(["cin", "3"]) == "cin:CX3"
    assert resolve_finding_id(["CX3"]) == "cin:CX3"
    assert resolve_finding_id(["wgd"]) == "wgd"


def test_explain_wgd_shows_rule_margin_sensitivity_source(tmp_path: Path) -> None:
    out = runner.invoke(app, ["explain", str(_analysed(tmp_path)), "wgd"])
    assert out.exit_code == 0, out.output
    for fragment in ("Whole-genome doubling", "Rule:", "Margin:", "Sensitivity:", "Evidence:",
                     "segments.csv", "Source:", "Bielski"):
        assert fragment in out.output


def test_explain_arm_and_gene(tmp_path: Path) -> None:
    rp = _analysed(tmp_path)
    assert "Arm 1p" in runner.invoke(app, ["explain", str(rp), "arm", "1p"]).output
    assert "CCND1" in runner.invoke(app, ["explain", str(rp), "gene", "ccnd1"]).output


def test_list_and_json(tmp_path: Path) -> None:
    rp = _analysed(tmp_path)
    listed = runner.invoke(app, ["explain", str(rp), "--list"]).output
    assert "wgd" in listed and "arm:17p" in listed
    import json
    js = runner.invoke(app, ["explain", str(rp), "wgd", "--json"]).output
    assert json.loads(js)["id"] == "wgd"


def test_unknown_finding_suggests_list(tmp_path: Path) -> None:
    out = runner.invoke(app, ["explain", str(_analysed(tmp_path)), "gene", "NOTAGENE"])
    assert out.exit_code == 1 and "--list" in out.output and "Traceback" not in out.output


def test_mismatched_evidence_shows_nothing(tmp_path: Path) -> None:
    rp = _analysed(tmp_path)
    rp.write_text(rp.read_text(encoding="utf-8") + " ", encoding="utf-8")
    out = runner.invoke(app, ["explain", str(rp), "wgd"])
    assert out.exit_code == 1 and "different analysis" in out.output
    assert "Rule:" not in out.output
```

- [ ] **Step 2: Run them to see them fail**

Run: `pixi run pytest tests/evidence/test_explain.py -q -p no:cacheprovider`
Expected: FAIL.

- [ ] **Step 3: Implement** `explain.py` per Interfaces, and the command:

```python
def explain_command(
    results_path: Annotated[Path, typer.Argument(exists=True, dir_okay=False, readable=True)],
    finding: Annotated[list[str] | None, typer.Argument(help="e.g. wgd | arm 17p | gene CCND1 | cin 3")] = None,
    list_all: Annotated[bool, typer.Option("--list", help="List every finding")] = False,
    as_json: Annotated[bool, typer.Option("--json", help="Print the finding as JSON")] = False,
) -> None:
    """Show the evidence behind one finding."""
    try:
        bundle = read_bundle(results_path.parent / "evidence", results_path)
    except EvidenceError as exc:
        typer.echo(str(exc), err=True)
        raise typer.Exit(code=1) from exc
    if list_all or not finding:
        typer.echo(format_list(bundle))
        return
    fid = resolve_finding_id(finding)
    match = next((f for f in bundle.findings if f.id == fid), None)
    if match is None:
        typer.echo(f"No finding called {fid}. Run `onca explain {results_path} --list` to see them.", err=True)
        raise typer.Exit(code=1)
    typer.echo(match.model_dump_json(indent=2) if as_json else format_finding(match, bundle))
```

- [ ] **Step 4: Run tests, then commit**

Run: `pixi run pytest tests/evidence -q -p no:cacheprovider && pixi run test && pixi run lint && pixi run typecheck`

```bash
git add src tests
git commit -m "feat: onca explain shows rule, margin, sensitivity, evidence rows and source for a finding"
```

---

### Task 12: Report Evidence section, label placement and CIN naming

**Files:**
- Modify:
  - `src/onca/agent/report.py` (`render_markdown` and `write_report` take an optional bundle)
  - `src/onca/agent/commands.py` (`report_command` loads the bundle)
  - `src/onca/agent/summaries.py` (`Value.descriptive`)
  - `src/onca/agent/grounding.py` (label placement, `apply_cin_names`)
  - `tests/agent_eval/checks.py` (allow `CIN signature N` in the digit-provenance check)
- Test: `tests/agent/test_report.py`, `tests/agent/test_grounding.py`, `tests/agent/test_summaries.py`, `tests/agent_eval/test_checks.py`

**Interfaces:**
- Consumes: `read_bundle`, `EvidenceError`, `format_finding` (Tasks 9 and 11).
- Produces:
  - `Value.descriptive: bool = False`
  - `DESCRIPTIVE_KEYS = frozenset({"wgii.chromosomes_used", "aneuploidy.arms_called", "cin_signatures.withheld", "ploidy.ploidy_source", "gene_cn.panel_version"})`
  - `apply_cin_names(rendered: list[RenderedClaim]) -> list[RenderedClaim]` in `onca.agent.grounding`
  - `EVIDENCE_TITLE = "Evidence"`
  - `render_markdown(report, results, evidence: EvidenceBundle | None = None)`
  - `write_report(report, results, out_dir, evidence=None)`
- Label rules:
  - **(a)** A `descriptive` value is never labelled. It is not counted towards a claim's labels, and it does not set `not_validated`.
  - **(b)** When all labelled values inserted in a claim share the same label set, the claim gets one label at the end, before the final stop, and none inline.
  - **(c)** When inserted values have different label sets, each value keeps its own inline label, as today.
  - **(d)** Citation-only labelling (M1b T7) is unchanged.
- CIN naming: `apply_cin_names` walks the claims in order. The first occurrence of `\bCX(\d{1,2})\b` across the claims becomes `CIN signature N (CXN)`; later ones become `CIN signature N`. `ground()` calls it on the rendered list before returning.
- Evidence section: placed after "Caveats" and before "Methods", built only from the bundle. It lists, in this order:
  - wgd and ploidy;
  - aneuploidy_score;
  - every arm with call gain or loss (one compact line each: "Arm 8q: gain — 92% of the arm gained (cutoff 80%, margin +12.0 points); holds under sensitivity");
  - every region;
  - the 3 highest-activity CIN findings.
- Each line ends with `(evidence/<table>.csv)`.
- When no bundle is given, the section reads: "Evidence is not available for this analysis. Run `onca evidence build` to create it."

- [ ] **Step 1: Write the failing tests**

Add to `tests/agent/test_grounding.py`:

```python
def test_descriptive_values_never_labelled() -> None:
    ctx = _ctx({"wgii.wgii": ("0.52", False, False), "wgii.chromosomes_used": ("22", False, True)})
    r = render_claim(claim("wGII is {wgii.wgii} across {wgii.chromosomes_used} chromosomes.",
                           ["wgii.wgii"]), ctx)
    assert r.text == "wGII is 0.52 across 22 chromosomes (not validated)."


def test_same_status_values_get_one_end_label() -> None:
    ctx = _ctx({"a": ("1.0", False, False), "b": ("2.0", False, False)})
    r = render_claim(claim("A is {a} and B is {b}.", ["a", "b"]), ctx)
    assert r.text == "A is 1.0 and B is 2.0 (not validated)."


def test_mixed_status_values_keep_inline_labels() -> None:
    ctx = _ctx({"a": ("1.0", True, False), "b": ("2.0", False, False)})
    r = render_claim(claim("A is {a} and B is {b}.", ["a", "b"]), ctx)
    assert r.text == "A is 1.0 and B is 2.0 (not validated)."  # only b is unvalidated, at end


def test_cin_names_first_mention_then_short() -> None:
    rendered = ground([claim("CX3 is strongest.", ["r1"]), claim("CX3 and CX1 follow.", ["r1"])],
                      _ctx({}))[0]
    assert rendered[0].text.startswith("CIN signature 3 (CX3) is strongest")
    assert rendered[1].text == "CIN signature 3 and CIN signature 1 (CX1) follow."
```

`_ctx` builds a `GroundingContext` from `{id: (display, validated, descriptive)}`, with `result_refs={"r1"}`. Add it to the test module if no equivalent exists: match the existing `GroundingContext` construction helper in that file and extend it with the `descriptive` field.

**Note for the mixed case:** rule (c) applies only when two inserted values both carry labels but different ones. In the test above, only `b` is labelled, so the label set of the labelled values is uniform and the claim gets one end label. Add a genuine mixed case too: `a` exploratory and validated, `b` not validated. The result is `"A is 1.0 (exploratory) and B is 2.0 (not validated)."`

Add to `tests/agent/test_report.py`:

```python
def test_evidence_section_from_bundle(tmp_path: Path) -> None:
    from onca.evidence.build import run_analysis_with_evidence
    results, bundle = run_analysis_with_evidence(busy_profile(), default_tools(FakeBackend()))
    md = render_markdown(_fake_report(), results, bundle)
    assert "## Evidence" in md and "Whole-genome doubling" in md and "evidence/" in md


def test_evidence_section_absent_bundle_message() -> None:
    md = render_markdown(_fake_report(), make_results())
    assert "Run `onca evidence build`" in md


def test_report_command_ignores_mismatched_evidence(...) -> None:
    # results.json edited after the bundle was written: the report is still written, the
    # Evidence section says evidence is unavailable, and stderr says why.
    ...
```

Write the third test with that file's existing CLI/FakeModel report-command pattern. `_fake_report()` builds a `Report` with no claims, as the file's other markdown tests do (reuse their helper).

Add to `tests/agent_eval/test_checks.py`: `unsourced_digits("CIN signature 3 (CX3) is strongest.", [], frozenset())` returns `[]`.

- [ ] **Step 2: Run them to see them fail**

Run: `pixi run pytest tests/agent/test_grounding.py tests/agent/test_report.py tests/agent_eval/test_checks.py -q -p no:cacheprovider -m "not llm"`
Expected: the new tests FAIL.

- [ ] **Step 3: Implement**

- `summaries.build_summary` sets `descriptive=full in DESCRIPTIVE_KEYS` on each `Value`.
- In `render_claim`, keep the per-value labels in a list `inserted` of `(display, exploratory, unvalidated)`, skipping labels for descriptive values. If the set of non-empty label tuples has at most one distinct element, fill the slots with bare displays and add that label once at the end, merged with the citation suffix using the existing `_label` logic. Otherwise, fill inline as today.
- `apply_cin_names` is a pure function over `RenderedClaim.text`; its regex is `re.compile(r"\bCX(\d{1,2})\b")`.
- In the eval checker's `_ALLOWED` (`tests/agent_eval/checks.py`), add `re.compile(r"\bCIN signature [0-9]{1,2}\b")`.
- Report:
  - Add an `_evidence_lines(bundle)` helper.
  - In `render_markdown`, insert `## Evidence` before `## Methods`.
  - In `write_report`, pass the bundle through.
- `report_command`:
  1. Try `read_bundle(results_path.parent / "evidence", results_path)`.
  2. On `EvidenceError` of kind `mismatch` or `damaged`, echo `f"Note: evidence not used: {exc}"` to stderr and continue with `None`.
  3. On kind `missing`, continue silently with `None`. The section explains.
  4. The bundle is never passed to `ReportAgent` or the gate. It is used only in `write_report`.

- [ ] **Step 4: Confidentiality check (structural)**

Add to `tests/agent/test_structure.py`: an AST test that no module under `src/onca/agent/` other than `report.py` (`render_markdown`/`write_report`) and `commands.py` imports `onca.evidence`, and that `report.py`'s `ReportAgent` class body references no name from `onca.evidence`. This keeps the bundle out of model requests.

- [ ] **Step 5: Run tests, then commit**

Run: `pixi run test && pixi run lint && pixi run typecheck`

```bash
git add src tests
git commit -m "feat: report Evidence section, one label per claim, descriptive values unlabelled, CIN signature names"
```

---

### Task 13: Guard, real-data check, docs

**Files:**
- Modify:
  - `scripts/check_forbidden_files.py`
  - `README.md`
  - `docs/superpowers/specs/2026-10-07-onca-evidence-layer-design.md` (the clarifications)
  - `docs/methods-and-changes-log.md`
- Create: `tests/evidence/test_real_data.py` (marked `reference`)
- Test: `tests/test_check_forbidden_files.py` (extend; find the existing test with `ls tests`)

- [ ] **Step 1: Write the failing tests**

Add to the forbidden-files test:

```python
def test_evidence_bundles_forbidden() -> None:
    assert find_forbidden(["out/evidence/segments.csv", "out/evidence/findings.json",
                           "x/evidence/manifest.json"]) == [
        "out/evidence/segments.csv", "out/evidence/findings.json", "x/evidence/manifest.json"]
    assert find_forbidden(["docs/evidence-notes.md"]) == []
```

`tests/evidence/test_real_data.py`:

```python
"""Evidence for the 12 pre-registered eval tumours (needs ~/onca-data; marked reference)."""

import pandas as pd
import pytest

from onca.config import data_dir
from onca.evidence.build import run_analysis_with_evidence
from onca.tools.registry import default_tools
from tests.agent_eval.cases import ascat_profile, gold_names
from tests.test_cin_signatures import FakeBackend

pytestmark = pytest.mark.reference

RAW = data_dir() / "reference" / "raw" / "ascat_tcga_hg19"


@pytest.mark.parametrize("idx", range(12))
def test_every_finding_has_evidence_or_status_and_is_consistent(idx: int) -> None:
    summary = pd.read_csv(RAW / "summary.tsv", sep="\t", dtype={"WGD": str})
    name, ct, _ = gold_names(summary)[idx]
    results, bundle = run_analysis_with_evidence(
        ascat_profile(RAW, summary, name), default_tools(FakeBackend()), cancer_type=ct)
    for f in bundle.findings:
        assert f.status != "ok" or f.evidence or f.id == "purity", f.id
    an = results.tool_results["aneuploidy"]
    gained = [r["arm"] for r in bundle.tables["arms"] if r["call"] == "gain"]
    assert gained == an.data["gained_arms"]
    wgd = next(f for f in bundle.findings if f.id == "wgd")
    assert (wgd.margin > 0) == results.tool_results["wgd"].data["wgd"]
    amp = {r["symbol"] for r in bundle.tables["genes"] if r["state"] == "amplification"}
    assert amp == set(results.tool_results["gene_cn"].data["amplified"])
```

(Check `ascat_profile`'s current signature in `tests/agent_eval/cases.py` and match it.)

- [ ] **Step 2: Run them to see them fail**

Run: `pixi run pytest tests/test_check_forbidden_files.py -q -p no:cacheprovider`
Expected: the new test FAILs.

- [ ] **Step 3: Implement the guard**

In `find_forbidden`, also forbid any path with a directory component named `evidence` whose filename is one of `segments.csv`, `arms.csv`, `genes.csv`, `regions.csv`, `sensitivity.csv`, `findings.json` or `manifest.json`:

```python
EVIDENCE_FILES = frozenset({"segments.csv", "arms.csv", "genes.csv", "regions.csv",
                            "sensitivity.csv", "findings.json", "manifest.json"})


def _is_evidence(p: str) -> bool:
    parts = p.replace("\\", "/").lower().split("/")
    return len(parts) >= 2 and parts[-2] == "evidence" and parts[-1] in EVIDENCE_FILES


def find_forbidden(paths: Iterable[str]) -> list[str]:
    return [p for p in paths if p.lower().endswith(FORBIDDEN_SUFFIXES) or _is_evidence(p)]
```

- [ ] **Step 4: Run the real-data check**

Run: `pixi run test-reference -- tests/evidence/test_real_data.py` (or `pixi run pytest -m reference tests/evidence/test_real_data.py -q -p no:cacheprovider`).
Expected: 12 passed. If any fail, stop and report. Do not loosen the assertions.

- [ ] **Step 5: Docs**

- **README:** a short "Evidence behind each finding" section showing `onca explain results.json wgd`, `--list`, `onca evidence build`, `onca params show`, and `--set`/`--params`. It states that the bundle stays on the user's machine and is never sent to the model.
- **Spec:** append "## 10. Clarifications from planning (2026-10-07)", listing the five "Spec clarifications" from this plan.
- **Methods log:** append to (or create) the entry for the day the work lands. It lists:
  - the methods added: parameters, evidence bundle, margins, regions, sensitivity, explain, the report Evidence section;
  - the two approved display changes;
  - the spec clarifications.

- [ ] **Step 6: Gates and commit**

Run: `pixi run test && pixi run test-r && pixi run lint && pixi run typecheck && pixi run check-files`

```bash
git add scripts tests README.md docs
git commit -m "test: real-data evidence check on the 12 eval tumours; forbid committed evidence; docs"
```
