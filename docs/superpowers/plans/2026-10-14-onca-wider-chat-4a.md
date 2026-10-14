# Wider chat 4a (evidence answers + comparison chat) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** `onca chat` explains calls from the evidence layer with Onca-inserted numbers, and chats over a `comparison.json`, without anything identifying or raw leaving the machine.

**Architecture:** Each turn sends a compact index (finding id, call, borderline, sensitivity) next to the M1b summary. The model fetches depth through local lookup tools (`evidence`, `chromosome`, `compare_finding`), whose results are typed, allowlisted models with every number registered as a value slot (`e<n>:...`) that grounding fills locally. A comparison chat is a subclass of `ChatSession` that refers to tumours only through slots (`{t.A}`), adds Onca-written caveat lines, and removes evolutionary claims.

**Tech Stack:** Python 3.12, pydantic v2, typer, pytest, ruff, mypy strict. Tests run in WSL only: `wsl.exe -e bash -lc 'cd /mnt/c/Users/Harry/OneDrive/Desktop/ideas/onca && ~/.pixi/bin/pixi run <task>'` (tasks: `test`, `lint`, `typecheck`, `check-files`; live eval `eval-agent`).

**Spec:** `docs/superpowers/specs/2026-10-14-onca-wider-chat-design.md` (sections 1-5, 8-13 for 4a; 6-7 are plan 4b). Amendments made while planning are in §14 of the spec (Task 8 writes them).

## Global Constraints

- The model never writes a number: every number reaches the user through a `{value_id}` slot that Onca fills (M1b §5.2). No new path may bypass `ground()`.
- Raw segments, input files, file paths, input hashes, real result IDs, real sample labels and non-vocabulary tumour labels never leave (M1b §4.2; wider-chat §1 decision 4, §5).
- Every new outbound type is a pydantic model with `extra="forbid"` and is built field by field from Onca data; tool messages, exception text and `EvidenceError` messages are never forwarded (they can hold paths).
- No therapy, prognosis or clinical wording; the M1b `POLICY` check stays on for every claim.
- Comparison chat claims may not use: acquired, gained during, lost during, progression-related, evolved, evolution, clonal, subclonal, ancestral, came from, derived from, seeded (spec §5).
- Tool calls per turn: 6 (spec §4). Token budget unchanged (400,000).
- `onca report` output must not change: the closing-line label mode is chat only.
- Saved files (`results.json`, `evidence/`, `cmp/`) are never written by chat.
- Commit trailer on every commit: `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

## Review Focus

1. **A comparison label that is a patient code** (`TCGA-AB-1234-met`, `P017`) must never reach a request, including inside Onca-written comparison reasons and caveats. Pinned in Task 5 (`test_non_vocabulary_label_never_sent`).
2. **A lookup on a skipped or failed tool** must not forward the tool's own message (it can hold a path). Pinned in Task 2 (`test_failed_finding_reason_is_fixed_text`).
3. **The model citing an `e<n>:` value from a lookup it never made** (hallucinated id) must be removed, not rendered. Pinned in Task 4 (`test_value_from_unmade_lookup_is_removed`).
4. **An evidence folder from a different analysis** (results.json re-run, evidence stale) must give "evidence unavailable", not wrong margins. Pinned in Task 4 (`test_mismatched_evidence_is_unavailable`).
5. **A comparison whose tumour's results.json changed** must refuse to start, naming the tumour. Pinned in Task 5 (`test_stale_comparison_refuses`).

---

### Task 1: Closing-line labels, value names and the evolution check in grounding

**Files:**
- Modify: `src/onca/agent/summaries.py` (`Value`, `RefStatus`, `build_summary`, `ref_statuses`)
- Modify: `src/onca/agent/grounding.py`
- Test: `tests/agent/test_grounding_closing.py` (new)

**Interfaces:**
- Produces:
  - `Value.name: str = ""` and `RefStatus.name: str = ""` — a reader's name for the closing line.
  - `GroundingContext.labels: Literal["per_claim", "closing_line"] = "per_claim"` and `GroundingContext.evolution_words: bool = False`.
  - `RenderedClaim.unvalidated: list[str] = []` — names of unvalidated items this claim rests on but does not label inline.
  - `closing_line(rendered: Sequence[RenderedClaim]) -> str | None`.
  - `EVOLUTIONARY = "evolutionary claim"` in `REMOVAL_REASONS`.

- [ ] **Step 1: Write the failing tests**

```python
"""Closing-line labels (wider-chat spec §8) and the comparison evolution check (§5)."""

from onca.agent.grounding import (
    EVOLUTIONARY,
    Claim,
    GroundingContext,
    closing_line,
    ground,
)
from onca.agent.summaries import RefStatus, Value


def _ctx(**kw: object) -> GroundingContext:
    values = {
        "a": Value(id="a", display="2.10", validated=False, result_id="x", name="Ploidy"),
        "b": Value(id="b", display="40%", validated=False, result_id="x", name="FGA"),
        "c": Value(id="c", display="0.31", validated=True, result_id="x", name="wGII"),
        "t.A": Value(
            id="t.A", display="primary", validated=True, result_id="", descriptive=True
        ),
    }
    return GroundingContext(
        values=values,
        result_refs=frozenset({"r1"}),
        glossary_ids=frozenset(),
        gene_symbols=frozenset(),
        ref_status={"r1": RefStatus(validated=False, exploratory=False, name="Ploidy result")},
        **kw,  # type: ignore[arg-type]
    )


def _claim(text: str, cites: list[str]) -> Claim:
    return Claim(section="answer", kind="observation", text=text, citations=cites)


def test_per_claim_mode_is_unchanged() -> None:
    rendered, _ = ground([_claim("Ploidy is {a} and FGA is {b}.", ["r1"])], _ctx())
    assert rendered[0].text == "Ploidy is 2.10 and FGA is 40% (not validated)."
    assert rendered[0].unvalidated == []


def test_closing_mode_one_unvalidated_value_stays_inline() -> None:
    rendered, _ = ground([_claim("Ploidy is {a}.", ["a"])], _ctx(labels="closing_line"))
    assert rendered[0].text == "Ploidy is 2.10 (not validated)."
    assert closing_line(rendered) is None


def test_closing_mode_two_unvalidated_values_move_to_closing_line() -> None:
    rendered, _ = ground(
        [_claim("Ploidy is {a} and FGA is {b}.", ["a"])], _ctx(labels="closing_line")
    )
    assert rendered[0].text == "Ploidy is 2.10 and FGA is 40%."
    assert rendered[0].not_validated
    assert closing_line(rendered) == "Not yet validated against a truth set: Ploidy; FGA."


def test_closing_mode_bare_reference_is_never_inline() -> None:
    rendered, _ = ground(
        [_claim("The analysis cannot answer this.", ["r1"])], _ctx(labels="closing_line")
    )
    assert rendered[0].text == "The analysis cannot answer this."
    assert closing_line(rendered) == "Not yet validated against a truth set: Ploidy result."


def test_closing_line_lists_each_name_once_in_order() -> None:
    claims = [
        _claim("Ploidy is {a} and FGA is {b}.", ["a"]),
        _claim("FGA {b} and wGII {c} and ploidy {a}.", ["b"]),
    ]
    rendered, _ = ground(claims, _ctx(labels="closing_line"))
    assert closing_line(rendered) == "Not yet validated against a truth set: Ploidy; FGA."


def test_descriptive_slot_never_counts() -> None:
    rendered, _ = ground([_claim("In {t.A} wGII is {c}.", ["c"])], _ctx(labels="closing_line"))
    assert rendered[0].text == "In primary wGII is 0.31."
    assert closing_line(rendered) is None


def test_evolution_words_removed_only_when_enabled() -> None:
    text = "The gain was acquired in {t.A}."
    kept, _ = ground([_claim(text, ["c"])], _ctx())
    assert len(kept) == 1
    kept, removed = ground([_claim(text, ["c"])], _ctx(evolution_words=True))
    assert kept == [] and removed[0].reason == EVOLUTIONARY


def test_every_listed_evolution_word_is_caught() -> None:
    words = [
        "acquired", "gained during", "lost during", "progression-related", "evolved",
        "evolution", "clonal", "subclonal", "ancestral", "came from", "derived from", "seeded",
    ]
    ctx = _ctx(evolution_words=True)
    for w in words:
        _, removed = ground([_claim(f"This {w} {{t.A}}.", ["c"])], ctx)
        assert [r.reason for r in removed] == [EVOLUTIONARY], w
```

- [ ] **Step 2: Run to verify they fail**

Run: `pixi run pytest tests/agent/test_grounding_closing.py -v`
Expected: FAIL with `ImportError: cannot import name 'EVOLUTIONARY'`.

- [ ] **Step 3: Implement**

In `summaries.py` add `name: str = ""` to `Value` and to `RefStatus`. In `build_summary`, set `name=_value_name(r.title, vid)` with:

```python
def _value_name(title: str, vid: str) -> str:
    """A reader's name for a summary value, for the chat's closing line."""
    parts = vid.split(".")
    if vid.startswith(("gene_cn.genes.", "aneuploidy.calls.", "cin_signatures.activities.")):
        return f"{title}: {parts[2]}"
    return f"{title}: {parts[-1].replace('_', ' ')}"
```

and in `ref_statuses` set `name=r.title`. In `percentile_value` set `name=f"{c.feature} percentile ({c.cancer_type})"`.

In `grounding.py`:

```python
EVOLUTIONARY = "evolutionary claim"
# add EVOLUTIONARY to REMOVAL_REASONS

EVOLUTION = re.compile(
    r"\b(?:acquir\w*|gained" + _SEP + r"during|lost" + _SEP + r"during|"
    r"progression" + _SEP + r"related|evolv\w*|evolution\w*|(?:sub)?clonal\w*|clone\w*|"
    r"ancest\w*|came" + _SEP + r"from|derived" + _SEP + r"from|seed\w*)\b",
    re.I,
)
```

`GroundingContext` gains `labels: Literal["per_claim", "closing_line"] = "per_claim"` and `evolution_words: bool = False`. In `_check`, after the `POLICY` loop:

```python
    if ctx.evolution_words:
        for variant in (t, _INTRAWORD_PUNCT.sub("", t)):
            if (m := EVOLUTION.search(SLOT.sub(" ", variant))) is not None:
                return EVOLUTIONARY, m.group(0)
```

`RenderedClaim` gains `unvalidated: list[str] = Field(default_factory=list)` (import `Field`). In `render_claim`, when `ctx.labels == "closing_line"`:

```python
    if ctx.labels == "closing_line":
        ids = [m.group(1) for m in SLOT.finditer(text)] + list(claim.citations)
        unvalidated_values = list(dict.fromkeys(
            i for i in ids
            if i in ctx.values and not ctx.values[i].descriptive and not ctx.values[i].validated
        ))
        unvalidated_refs = list(dict.fromkeys(
            i for i in claim.citations
            if i in ctx.ref_status and not ctx.ref_status[i].validated
        ))
        names = list(dict.fromkeys(
            [ctx.values[i].name or i for i in unvalidated_values]
            + [ctx.ref_status[i].name or i for i in unvalidated_refs]
        ))
        # Inline only when the claim rests on exactly one unvalidated value and no bare
        # unvalidated reference; otherwise the closing line names everything.
        inline = len(unvalidated_values) == 1 and not unvalidated_refs
```

then render with the existing per-claim logic but treating every value and reference as validated unless `inline` is true (pass a flag `hide_unvalidated = not inline` into the label computation: `labelled and not slot_value.validated and not hide_unvalidated`, and `cited_unvalidated` only when not hidden). Return `not_validated=True` whenever `names` is non-empty and `unvalidated=[] if inline else names`. Per-claim mode keeps today's code path exactly (`unvalidated=[]`).

```python
CLOSING = "Not yet validated against a truth set: "


def closing_line(rendered: Sequence[RenderedClaim]) -> str | None:
    """Onca's one line naming the unvalidated items the answer rests on (spec §8)."""
    names = list(dict.fromkeys(n for c in rendered for n in c.unvalidated))
    return CLOSING + "; ".join(names) + "." if names else None
```

- [ ] **Step 4: Run the new tests and the whole grounding/report suite**

Run: `pixi run pytest tests/agent -v -k "grounding or report or summaries"`
Expected: all PASS (report output unchanged: it uses the default `per_claim`).

- [ ] **Step 5: Lint, typecheck, commit**

```bash
git add src/onca/agent/summaries.py src/onca/agent/grounding.py tests/agent/test_grounding_closing.py
git commit -m "feat: closing-line validation labels and evolution check for chat grounding"
```

---

### Task 2: Evidence and chromosome lookups

**Files:**
- Modify: `src/onca/evidence/explain.py` (rename `_row` -> `finding_row`, `_margin_kind` -> `margin_kind`; update callers in the same file)
- Create: `src/onca/agent/lookups.py`
- Test: `tests/agent/test_lookups.py`

**Interfaces:**
- Consumes: `Value`, `RefStatus` (Task 1, with `name`), `Pseudonyms`, `EvidenceBundle`, `Finding`.
- Produces:
  - `class ToolInputError(Exception)` — message safe to send (Onca text, nearest valid ids).
  - `class Lookups` with `__init__(self, pseudonyms: Pseudonyms)`, attributes `values: dict[str, Value]`, `ref_status: dict[str, RefStatus]`, and methods
    - `evidence(self, bundle: EvidenceBundle, finding: str, *, tumour: str | None = None) -> EvidenceOut`
    - `chromosome(self, bundle: EvidenceBundle, chromosome: str, *, tumour: str | None = None) -> ChromosomeOut`
  - Every call allocates the next prefix `e<n>:` and a result ref via `pseudonyms.result_ref(f"lookup-{n}")`.
  - `chromosome_measures(bundle: EvidenceBundle, chromosome: str) -> dict[str, float | int | None]` with keys `covered_bp`, `altered_fraction`, `loh_fraction`, `breakpoints`.

- [ ] **Step 1: Write the failing tests**

```python
"""Evidence lookups for chat (wider-chat spec §4). Synthetic tumours only."""

import json
from pathlib import Path

import pytest

from onca.agent.lookups import Lookups, ToolInputError, chromosome_measures
from onca.agent.pseudonyms import Pseudonyms
from onca.evidence.bundle import read_bundle
from onca.evidence.model import EvidenceBundle
from tests.compare.helpers import AMP, analysed


def _bundle(tmp_path: Path) -> EvidenceBundle:
    results = analysed(tmp_path, "CANARY-LOOKUP-1")
    return read_bundle(results.parent / "evidence", results)


def test_wgd_evidence_has_rule_margin_and_sensitivity_as_slots(tmp_path: Path) -> None:
    lk = Lookups(Pseudonyms())
    out = lk.evidence(_bundle(tmp_path), "wgd")
    assert out.ref == "r1" and out.finding == "wgd"
    assert out.rule and out.citation.startswith("Bielski")
    assert {"e1:wgd.value", "e1:wgd.threshold", "e1:wgd.margin"} <= set(out.values)
    assert out.sensitivity.status in ("holds", "changes", "not_checked")
    for vid, shown in out.values.items():
        assert lk.values[vid].display == shown
    assert lk.ref_status["r1"].name == out.title


def test_gene_evidence_includes_min_cn_position_and_arm(tmp_path: Path) -> None:
    lk = Lookups(Pseudonyms())
    out = lk.evidence(_bundle(tmp_path), "gene:CCND1")
    assert out.call == "amplification"
    assert {"e1:gene:CCND1.min_cn", "e1:gene:CCND1.position"} <= set(out.values)
    assert out.arm == "11q"
    assert lk.values["e1:gene:CCND1.position"].descriptive


def test_region_evidence_lists_genes_and_length(tmp_path: Path) -> None:
    b = _bundle(tmp_path)
    region = next(f.id for f in b.findings if f.id.startswith("region:amplification"))
    out = Lookups(Pseudonyms()).evidence(b, region)
    assert "CCND1" in out.genes
    assert any(k.endswith(".length") for k in out.values)


def test_unknown_finding_names_nearest(tmp_path: Path) -> None:
    with pytest.raises(ToolInputError, match="gene:CCND1"):
        Lookups(Pseudonyms()).evidence(_bundle(tmp_path), "gene:CCND")


def test_failed_finding_reason_is_fixed_text(tmp_path: Path) -> None:
    b = _bundle(tmp_path)
    f = b.findings[0].model_copy(
        update={"status": "failed", "reason": "boom at /home/x/CANARY-LOOKUP-1.seg"}
    )
    b = b.model_copy(update={"findings": [f, *b.findings[1:]]})
    out = Lookups(Pseudonyms()).evidence(b, f.id)
    dumped = out.model_dump_json()
    assert "CANARY" not in dumped and "/home" not in dumped
    assert out.reason == "This tool failed; the details are in the local results only."


def test_chromosome_lookup_lists_arms_regions_and_genes(tmp_path: Path) -> None:
    lk = Lookups(Pseudonyms())
    out = lk.chromosome(_bundle(tmp_path), "11")
    assert {a.arm for a in out.arms} == {"11p", "11q"}
    assert any(r.type == "amplification" for r in out.regions)
    assert "CCND1" in {g.symbol for g in out.genes if g.state == "amplification"}
    assert not lk.values[f"e1:chr11.altered_fraction"].validated


def test_chromosome_measures_on_planted_amplification(tmp_path: Path) -> None:
    m = chromosome_measures(_bundle(tmp_path), AMP[0])
    assert m["breakpoints"] == 2
    assert m["altered_fraction"] == pytest.approx((AMP[2] - AMP[1] + 1) / m["covered_bp"])


def test_unknown_chromosome_refused(tmp_path: Path) -> None:
    with pytest.raises(ToolInputError, match="1-22 or X"):
        Lookups(Pseudonyms()).chromosome(_bundle(tmp_path), "23")


def test_lookup_results_carry_no_segment_rows_or_ids(tmp_path: Path) -> None:
    lk = Lookups(Pseudonyms())
    text = lk.chromosome(_bundle(tmp_path), "9").model_dump_json() + json.dumps(
        lk.evidence(_bundle(tmp_path), "gene:CDKN2A").model_dump(mode="json")
    )
    assert "segment_id" not in text and "seg-" not in text and "CANARY" not in text
```

- [ ] **Step 2: Run to verify they fail**

Run: `pixi run pytest tests/agent/test_lookups.py -v`
Expected: FAIL with `ModuleNotFoundError: No module named 'onca.agent.lookups'`.

- [ ] **Step 3: Implement `src/onca/agent/lookups.py`**

```python
"""Local evidence lookups for chat (wider-chat spec §4).

Each result is a typed, closed model built field by field from the evidence bundle; every
number in it is registered as a value slot (`e<n>:...`) that grounding fills locally. Tool
messages and table rows that name segments never leave."""

from __future__ import annotations

import difflib
from typing import Literal

from pydantic import BaseModel, ConfigDict

from onca.agent.pseudonyms import Pseudonyms
from onca.agent.summaries import FAILED_REASON, SKIPPED_REASON, RefStatus, Value
from onca.evidence.explain import finding_row, margin_kind, readable_point
from onca.evidence.model import EvidenceBundle, Finding, param_text
from onca.genome import AUTOSOMES
from onca.precision import Kind, display

CHROMOSOMES: tuple[str, ...] = (*AUTOSOMES, "X")


class ToolInputError(Exception):
    """The lookup was asked for something that does not exist; the message is Onca text."""


class _Closed(BaseModel):
    model_config = ConfigDict(extra="forbid")


class SensitivityOut(_Closed):
    status: Literal["holds", "changes", "not_checked"]
    tested: list[str]
    changed_at: list[str]
    not_applicable: list[str]
    note: str | None


class EvidenceOut(_Closed):
    ref: str
    tumour: str | None
    finding: str
    title: str
    tool: str
    status: str
    reason: str | None
    call: str | None
    rule: str
    citation: str
    validated: bool
    borderline: bool | None
    side: Literal["above", "below", "at"] | None
    sensitivity: SensitivityOut
    parameter_overrides: dict[str, str]
    arm: str | None = None
    genes: list[str] = []
    values: dict[str, str]


class ArmOut(_Closed):
    arm: str
    call: str
    borderline: bool | None


class RegionOut(_Closed):
    region: str
    type: str
    genes: list[str]


class GeneOut(_Closed):
    symbol: str
    state: str
    arm: str | None


class ChromosomeOut(_Closed):
    ref: str
    tumour: str | None
    chromosome: str
    arms: list[ArmOut]
    regions: list[RegionOut]
    genes: list[GeneOut]
    values: dict[str, str]


_REASON = {"failed": FAILED_REASON, "skipped": SKIPPED_REASON}
_WITHHELD = "This value was withheld; the reason is in the local results only."


def _float(row: dict[str, object] | None, key: str) -> float | None:
    try:
        return float(row[key]) if row is not None and row.get(key) not in (None, "") else None  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return None


def _mb(start: float, end: float) -> str:
    return f"{start / 1e6:.1f}-{end / 1e6:.1f} Mb"


def _arm_of(bundle: EvidenceBundle, chromosome: str, position: float) -> str | None:
    for row in bundle.tables.get("arms", []):
        lo, hi = _float(row, "start"), _float(row, "end")
        if row.get("chromosome") == chromosome and lo is not None and hi is not None:
            if lo <= position <= hi:
                return str(row["arm"])
    return None


def chromosome_measures(bundle: EvidenceBundle, chromosome: str) -> dict[str, float | int | None]:
    """Per-chromosome measures from the segments table: covered bases, the share altered
    (gain or loss against the baseline), the share with LOH (None without allele data), and
    breakpoints (neighbouring segments whose rounded total copy number differs)."""
    rows = sorted(
        (r for r in bundle.tables.get("segments", []) if r.get("chromosome") == chromosome),
        key=lambda r: float(r["start"]),
    )
    covered = sum(int(float(r["length_bp"])) for r in rows)
    altered = sum(int(float(r["length_bp"])) for r in rows if r.get("state") in ("gain", "loss"))
    loh_known = [r for r in rows if r.get("loh") in ("true", "false")]
    loh = sum(int(float(r["length_bp"])) for r in loh_known if r["loh"] == "true")
    cns = [round(float(r["total_cn"])) for r in rows]
    return {
        "covered_bp": covered,
        "altered_fraction": altered / covered if covered else None,
        "loh_fraction": (loh / covered if covered else None) if loh_known else None,
        "breakpoints": sum(1 for x, y in zip(cns, cns[1:], strict=False) if x != y),
    }


class Lookups:
    def __init__(self, pseudonyms: Pseudonyms) -> None:
        self.pseudonyms = pseudonyms
        self.values: dict[str, Value] = {}
        self.ref_status: dict[str, RefStatus] = {}
        self._n = 0

    def _open(self, name: str, validated: bool) -> tuple[str, str]:
        self._n += 1
        ref = self.pseudonyms.result_ref(f"lookup-{self._n}")
        self.ref_status[ref] = RefStatus(validated=validated, exploratory=False, name=name)
        return f"e{self._n}:", ref

    def _put(
        self,
        out: dict[str, str],
        vid: str,
        shown: str,
        *,
        name: str,
        validated: bool,
        descriptive: bool = False,
    ) -> None:
        self.values[vid] = Value(
            id=vid,
            display=shown,
            validated=validated,
            result_id="",
            name=name,
            descriptive=descriptive,
        )
        out[vid] = shown

    def evidence(
        self, bundle: EvidenceBundle, finding: str, *, tumour: str | None = None
    ) -> EvidenceOut:
        by_id = {f.id: f for f in bundle.findings}
        f = by_id.get(finding)
        if f is None:
            near = difflib.get_close_matches(finding, list(by_id), n=5, cutoff=0.5)
            raise ToolInputError(
                f"No such finding {finding!r}." + (f" Nearest: {', '.join(near)}." if near else "")
            )
        validated = f.validation.validated
        prefix, ref = self._open(f.title, validated)
        values: dict[str, str] = {}
        p = f"{prefix}{f.id}."
        units: Kind = margin_kind(f.margin_units)
        if f.status == "ok":
            if f.value is not None and not isinstance(f.value, bool):
                self._put(values, p + "value", f.display, name=f.title, validated=validated)
            if f.threshold is not None:
                self._put(values, p + "threshold", display(units, f.threshold),
                          name=f"{f.title}: cutoff", validated=True, descriptive=True)
            if f.margin is not None:
                self._put(values, p + "margin", display(units, abs(f.margin)),
                          name=f"{f.title}: margin", validated=validated)
            if f.borderline_margin is not None:
                self._put(values, p + "borderline_margin", display(units, f.borderline_margin),
                          name=f"{f.title}: borderline margin", validated=True, descriptive=True)
        arm: str | None = None
        genes: list[str] = []
        row = finding_row(f, bundle, "arms")
        if row is not None:
            for col in ("gained_fraction", "lost_fraction", "covered_fraction"):
                if (x := _float(row, col)) is not None:
                    self._put(values, p + col, display("fraction", x),
                              name=f"{f.title}: {col.replace('_', ' ')}", validated=validated)
            if (x := _float(row, "weighted_cn")) is not None:
                self._put(values, p + "weighted_cn", display("copy_number", x),
                          name=f"{f.title}: mean copy number", validated=validated)
        row = finding_row(f, bundle, "genes")
        if row is not None:
            for col in ("min_cn", "copy_number"):
                if (x := _float(row, col)) is not None:
                    self._put(values, p + col, display("copy_number", x),
                              name=f"{f.title}: {col.replace('_', ' ')}", validated=validated)
            lo, hi = _float(row, "start"), _float(row, "end")
            if lo is not None and hi is not None:
                chrom = str(row["chromosome"])
                self._put(values, p + "position", f"chr{chrom}:{_mb(lo, hi)}",
                          name=f"{f.title}: position", validated=True, descriptive=True)
                arm = _arm_of(bundle, chrom, lo)
        row = finding_row(f, bundle, "regions")
        if row is not None:
            lo, hi = _float(row, "start"), _float(row, "end")
            if lo is not None and hi is not None:
                self._put(values, p + "position", f"chr{row['chromosome']}:{_mb(lo, hi)}",
                          name=f"{f.title}: position", validated=True, descriptive=True)
                self._put(values, p + "length", display("megabases", (hi - lo + 1) / 1e6) + " Mb",
                          name=f"{f.title}: length", validated=True, descriptive=True)
            if (x := _float(row, "peak_cn")) is not None:
                self._put(values, p + "peak_cn", display("copy_number", x),
                          name=f"{f.title}: peak copy number", validated=validated)
            genes = [g for g in str(row.get("genes") or "").split(";") if g]
        side: Literal["above", "below", "at"] | None = None
        if f.margin is not None:
            side = "above" if f.margin > 0 else "below" if f.margin < 0 else "at"
        s = f.sensitivity
        return EvidenceOut(
            ref=ref,
            tumour=tumour,
            finding=f.id,
            title=f.title,
            tool=f.tool,
            status=f.status,
            reason=_REASON.get(f.status, _WITHHELD if f.status == "withheld" else None),
            call=f.call,
            rule=f.rule,
            citation=f.source.citation,
            validated=validated,
            borderline=f.borderline,
            side=side,
            sensitivity=SensitivityOut(
                status=s.status,
                tested=[readable_point(x) for x in s.tested],
                changed_at=[readable_point(x) for x in s.changed_at],
                not_applicable=[readable_point(x) for x in s.not_applicable],
                note=s.note,
            ),
            parameter_overrides={k: param_text(k, v) for k, v in f.source.params.items()},
            arm=arm,
            genes=genes,
            values=values,
        )

    def chromosome(
        self, bundle: EvidenceBundle, chromosome: str, *, tumour: str | None = None
    ) -> ChromosomeOut:
        c = chromosome.removeprefix("chr").upper()
        if c not in CHROMOSOMES:
            raise ToolInputError(f"No such chromosome {chromosome!r}; use 1-22 or X.")
        prefix, ref = self._open(f"Chromosome {c} measures", False)
        values: dict[str, str] = {}
        m = chromosome_measures(bundle, c)
        p = f"{prefix}chr{c}."
        for key, kind in (("altered_fraction", "fraction"), ("loh_fraction", "fraction"),
                          ("breakpoints", "count")):
            x = m[key]
            if x is not None:
                self._put(values, p + key, display(kind, x),  # type: ignore[arg-type]
                          name=f"Chromosome {c}: {key.replace('_', ' ')}", validated=False)
        arms = [
            ArmOut(arm=str(r["arm"]), call=str(r["call"]),
                   borderline=r.get("borderline") == "true" if r.get("borderline") else None)
            for r in bundle.tables.get("arms", []) if r.get("chromosome") == c
        ]
        regions: list[RegionOut] = []
        for r in bundle.tables.get("regions", []):
            if r.get("chromosome") != c:
                continue
            rid = str(r["region_id"])
            lo, hi = _float(r, "start"), _float(r, "end")
            if lo is not None and hi is not None:
                self._put(values, f"{p}{rid}.position", f"chr{c}:{_mb(lo, hi)}",
                          name=f"Region {rid}: position", validated=True, descriptive=True)
            regions.append(RegionOut(region=f"region:{rid}", type=str(r["type"]),
                                     genes=[g for g in str(r.get("genes") or "").split(";") if g]))
        genes = [
            GeneOut(symbol=str(r["symbol"]), state=str(r["state"]),
                    arm=_arm_of(bundle, c, float(r["start"])))
            for r in bundle.tables.get("genes", [])
            if r.get("chromosome") == c and r.get("state") not in ("neutral", "not_covered")
        ]
        return ChromosomeOut(ref=ref, tumour=tumour, chromosome=c, arms=arms, regions=regions,
                             genes=genes, values=values)
```

Rename in `src/onca/evidence/explain.py`: `_row` -> `finding_row`, `_margin_kind` -> `margin_kind` (update every call in that file; `grep -n "_row(\|_margin_kind(" src/onca/evidence/explain.py`). Check the arms table's `borderline` column is written as `"true"`/`"false"` (`_cell` in `bundle.py`) and region ids in the regions table carry no `region:` prefix while finding ids do (`region:<id>`); adjust the test's expectations, not the rule, if the fixture shows otherwise.

- [ ] **Step 4: Run tests**

Run: `pixi run pytest tests/agent/test_lookups.py tests/evidence -v`
Expected: all PASS.

- [ ] **Step 5: Lint, typecheck, commit**

```bash
git add src/onca/agent/lookups.py src/onca/evidence/explain.py tests/agent/test_lookups.py
git commit -m "feat: evidence and chromosome lookups with Onca-inserted values"
```

---

### Task 3: The per-turn index

**Files:**
- Create: `src/onca/agent/index.py`
- Modify: `src/onca/agent/egress.py` (`OutboundPayload`)
- Test: `tests/agent/test_index.py`

**Interfaces:**
- Consumes: `EvidenceBundle`, `EvidenceError` kinds (`missing`, `damaged`, `mismatch`).
- Produces:
  - `IndexLine(id: str, call: str | None, status: str, borderline: bool | None, sensitivity: str, validated: bool)`
  - `TumourIndex(tumour: str | None, role: str | None, evidence: Literal["available", "unavailable"], evidence_reason: str | None, findings: list[IndexLine], quiet: dict[str, int])`
  - `build_index(bundle: EvidenceBundle | None, *, tumour: str | None = None, role: str | None = None, unavailable: str | None = None) -> TumourIndex`
  - `EVIDENCE_REASONS: dict[str, str]` — fixed text per `EvidenceError.kind`.
  - `OutboundPayload` gains `index: list[TumourIndex] = []`, `analyses: dict[str, AnalysisSummary] = {}`, `comparison: ComparisonIndex | None = None` (`ComparisonIndex` from Task 5; declare the field in Task 5, not here).

- [ ] **Step 1: Write the failing tests**

```python
"""The compact per-turn index (wider-chat spec §3)."""

from pathlib import Path

from onca.agent.index import EVIDENCE_REASONS, build_index
from onca.evidence.bundle import read_bundle
from tests.compare.helpers import analysed


def test_index_lists_events_and_counts_quiet_findings(tmp_path: Path) -> None:
    results = analysed(tmp_path, "CANARY-IDX")
    ix = build_index(read_bundle(results.parent / "evidence", results))
    ids = {line.id for line in ix.findings}
    assert {"wgd", "gene:CCND1", "gene:CDKN2A", "ploidy"} <= ids
    assert "gene:TP53" not in ids  # neutral genes are counted, not listed
    assert ix.quiet["gene"] > 100
    assert ix.evidence == "available"
    assert all(line.sensitivity in ("holds", "changes", "not_checked") for line in ix.findings)


def test_index_without_evidence_says_why_in_fixed_text() -> None:
    ix = build_index(None, unavailable="mismatch")
    assert ix.evidence == "unavailable"
    assert ix.evidence_reason == EVIDENCE_REASONS["mismatch"]
    assert ix.findings == []


def test_index_is_closed_and_has_no_paths(tmp_path: Path) -> None:
    results = analysed(tmp_path, "CANARY-IDX2")
    dumped = build_index(read_bundle(results.parent / "evidence", results)).model_dump_json()
    assert "CANARY" not in dumped and str(tmp_path) not in dumped
```

- [ ] **Step 2: Run to verify they fail**

Run: `pixi run pytest tests/agent/test_index.py -v`
Expected: FAIL with `ModuleNotFoundError`.

- [ ] **Step 3: Implement `src/onca/agent/index.py`**

```python
"""The compact index sent every chat turn (wider-chat spec §3): one line per finding that
says something, and counts of the quiet ones (neutral arms and genes), which the model can
still look up by id."""

from __future__ import annotations

from collections import Counter
from typing import Literal

from pydantic import BaseModel, ConfigDict

from onca.evidence.model import EvidenceBundle

EVIDENCE_REASONS = {
    "missing": "No evidence was built for this analysis.",
    "damaged": "The evidence files are damaged.",
    "mismatch": "The evidence belongs to a different run of this analysis.",
}
QUIET_CALLS = frozenset({"neutral", "no"})


class IndexLine(BaseModel):
    model_config = ConfigDict(extra="forbid")

    id: str
    call: str | None
    status: str
    borderline: bool | None
    sensitivity: str
    validated: bool


class TumourIndex(BaseModel):
    model_config = ConfigDict(extra="forbid")

    tumour: str | None
    role: str | None
    evidence: Literal["available", "unavailable"]
    evidence_reason: str | None
    findings: list[IndexLine]
    quiet: dict[str, int]


def _kind(finding_id: str) -> str:
    return finding_id.split(":", 1)[0] if ":" in finding_id else "value"


def build_index(
    bundle: EvidenceBundle | None,
    *,
    tumour: str | None = None,
    role: str | None = None,
    unavailable: str | None = None,
) -> TumourIndex:
    if bundle is None:
        return TumourIndex(
            tumour=tumour,
            role=role,
            evidence="unavailable",
            evidence_reason=EVIDENCE_REASONS.get(unavailable or "missing", EVIDENCE_REASONS["missing"]),
            findings=[],
            quiet={},
        )
    lines: list[IndexLine] = []
    quiet: Counter[str] = Counter()
    for f in bundle.findings:
        kind = _kind(f.id)
        if kind in ("arm", "gene") and f.status == "ok" and f.call in QUIET_CALLS and not f.borderline:
            quiet[kind] += 1
            continue
        lines.append(
            IndexLine(
                id=f.id,
                call=f.call,
                status=f.status,
                borderline=f.borderline,
                sensitivity=f.sensitivity.status,
                validated=f.validation.validated,
            )
        )
    return TumourIndex(
        tumour=tumour, role=role, evidence="available", evidence_reason=None,
        findings=lines, quiet=dict(quiet),
    )
```

In `egress.py`, `OutboundPayload` gains `index: list[TumourIndex] = Field(default_factory=list)` and `analyses: dict[str, AnalysisSummary] = Field(default_factory=dict)`, and `analysis` becomes `AnalysisSummary | None = None` (the report and single-tumour chat still pass it). Add a test in `tests/agent/test_egress.py` that `OutboundPayload(analysis=None, glossary=[], index=[], unknown=1)` raises `ValidationError`.

- [ ] **Step 4: Run tests**

Run: `pixi run pytest tests/agent -v`
Expected: all PASS.

- [ ] **Step 5: Lint, typecheck, commit**

```bash
git add src/onca/agent/index.py src/onca/agent/egress.py tests/agent/test_index.py tests/agent/test_egress.py
git commit -m "feat: compact per-turn index of findings for chat"
```

---

### Task 4: Evidence answers in single-tumour chat

**Files:**
- Modify: `src/onca/agent/chat.py`
- Modify: `src/onca/agent/commands.py` (`chat_command`, `print_turn`)
- Test: `tests/agent/test_chat_evidence.py`

**Interfaces:**
- Consumes: `Lookups`, `ToolInputError` (Task 2); `build_index`, `TumourIndex` (Task 3); `closing_line`, `GroundingContext.labels` (Task 1).
- Produces (Task 5 relies on these hooks):
  - `MAX_TOOL_CALLS_PER_TURN = 6`.
  - `ChatSession.__init__(..., bundle: EvidenceBundle | None = None, evidence_unavailable: str | None = None)`.
  - `TurnResult.lead: list[str] = []`, `TurnResult.closing: list[str] = []`.
  - Hook methods on `ChatSession`: `_tool_specs(self) -> list[ToolSpec]`, `_lookup(self, call: ToolCall) -> str | None` (returns the JSON content, or None when the tool name is not a lookup), `_context(self) -> GroundingContext`, `_frame(self, rendered: list[RenderedClaim]) -> tuple[list[str], list[str]]` (lead lines, extra closing lines).
  - `evidence_tool_spec(tumours: list[str] | None) -> ToolSpec`, `chromosome_tool_spec(tumours: list[str] | None) -> ToolSpec`.

- [ ] **Step 1: Write the failing tests**

```python
"""Evidence answers in chat (wider-chat spec §3, §4, §8). Scripted model, no API."""

import json
from pathlib import Path

from onca.agent.audit import AuditLog
from onca.agent.chat import MAX_TOOL_CALLS_PER_TURN, ChatSession
from onca.agent.egress import EgressGate
from onca.agent.model import FakeModel, ToolCall, text_response, tool_response
from onca.evidence.bundle import read_bundle
from onca.results import read_results
from tests.agent.support import answer_json, claim
from tests.compare.helpers import analysed


def _session(tmp_path: Path, responses: list, *, bundle: bool = True) -> tuple[ChatSession, FakeModel]:
    results_path = analysed(tmp_path, "CANARY-EVID-1")
    results = read_results(results_path)
    fake = FakeModel(responses)
    gate = EgressGate(fake, AuditLog(tmp_path / "audit"))
    b = read_bundle(results_path.parent / "evidence", results_path) if bundle else None
    return ChatSession(results, gate, bundle=b, evidence_unavailable=None if bundle else "missing"), fake


def _evidence(call_id: str, finding: str) -> ToolCall:
    return ToolCall(id=call_id, name="evidence", input={"finding": finding, "tumour": None})


def test_limit_is_six() -> None:
    assert MAX_TOOL_CALLS_PER_TURN == 6


def test_index_is_sent_and_tools_offered(tmp_path: Path) -> None:
    s, fake = _session(tmp_path, [text_response(answer_json(claim("Nothing to add.", ["r1"])))])
    s.ask("Hello")
    req = fake.requests[0]
    assert "<analysis>" in req.system and '"index"' in req.system
    assert {"evidence", "chromosome"} <= {t.name for t in req.tools}
    assert "CANARY" not in json.dumps(req.model_dump(mode="json"))


def test_why_wgd_answer_uses_lookup_values(tmp_path: Path) -> None:
    final = text_response(answer_json(
        claim("WGD was not called: the doubled share is {e1:wgd.value}, below the cutoff "
              "{e1:wgd.threshold} by {e1:wgd.margin}.", ["r2"])
    ))
    s, fake = _session(tmp_path, [tool_response([_evidence("t1", "wgd")]), final])
    turn = s.ask("Why was WGD called or not?")
    assert len(turn.claims) == 1 and turn.removed == []
    assert "{" not in turn.claims[0].text
    sent = fake.requests[1].messages[-1]["content"][0]["content"]
    assert json.loads(sent)["finding"] == "wgd"


def test_value_from_unmade_lookup_is_removed(tmp_path: Path) -> None:
    final = text_response(answer_json(claim("The margin is {e7:wgd.margin}.", ["r1"])))
    s, _ = _session(tmp_path, [final])
    turn = s.ask("What is the WGD margin?")
    assert turn.claims == [] and turn.removed[0].reason == "unknown value"


def test_unknown_finding_returns_error_to_model(tmp_path: Path) -> None:
    final = text_response(answer_json(claim("Not found.", ["r1"])))
    s, fake = _session(tmp_path, [tool_response([_evidence("t1", "gene:NOPE1")]), final])
    s.ask("Tell me about NOPE1")
    block = fake.requests[1].messages[-1]["content"][0]
    assert block.get("is_error") and "No such finding" in block["content"]


def test_closing_line_names_unvalidated_items(tmp_path: Path) -> None:
    final = text_response(answer_json(
        claim("Ploidy {ploidy.ploidy} and FGA {ploidy.fraction_genome_altered}.", ["r1"])
    ))
    s, _ = _session(tmp_path, [final])
    turn = s.ask("Ploidy and FGA?")
    ids = ["ploidy.ploidy", "ploidy.fraction_genome_altered"]
    vals = [s.values[i].name for i in ids if not s.values[i].validated]
    refs = [] if s.ref_status["r1"].validated else [s.ref_status["r1"].name]
    inline = len(vals) == 1 and not refs
    lines = [c for c in turn.closing if c.startswith("Not yet validated")]
    if inline or not (vals or refs):
        assert lines == []
    else:
        names = "; ".join(dict.fromkeys(vals + refs))
        assert lines == [f"Not yet validated against a truth set: {names}."]


def test_mismatched_evidence_is_unavailable(tmp_path: Path) -> None:
    s, fake = _session(
        tmp_path, [text_response(answer_json(claim("No evidence.", ["r1"])))], bundle=False
    )
    s.ask("Why WGD?")
    assert "No evidence was built for this analysis." in fake.requests[0].system
    assert "evidence" not in {t.name for t in fake.requests[0].tools}
```

Also add, in `tests/agent/test_commands.py`, a CLI test: run `onca chat <results.json>` with a fake model (`use_fake`) after replacing `evidence/findings.json` with `"[]"` text that fails validation, and assert the intro line says evidence is unavailable and suggests `onca evidence build`.

- [ ] **Step 2: Run to verify they fail**

Run: `pixi run pytest tests/agent/test_chat_evidence.py -v`
Expected: FAIL (`bundle` is not a parameter; limit is 4).

- [ ] **Step 3: Implement**

In `chat.py`:
- `MAX_TOOL_CALLS_PER_TURN = 6`.
- Add to `CHAT_SYSTEM` (keep every existing line):

```
The <analysis> JSON also has an `index`: one line per finding (id, call, borderline,
sensitivity, validated) and counts of quiet findings. Use the lookup tools for depth:
evidence(finding) gives the rule, its source, the measured value, the cutoff, the margin,
borderline and the sensitivity checks; chromosome(chromosome) gives arm calls, regions with
positions, altered genes and per-chromosome measures. Their results have a `ref` to cite and
`values` to insert as {slots}, exactly like the analysis values. Explain the why: name the
rule and its source, say how far the value was from the cutoff, and whether the call held
when its inputs were nudged. CIN signatures are defined on the whole genome; never describe
a per-chromosome CIN score, offer the chromosome measures instead. If the index says
evidence is unavailable, say so and answer from the summary.
```

- Tool specs:

```python
def _tumour_prop(tumours: list[str] | None) -> dict[str, Any]:
    if tumours is None:
        return {"type": "null"}
    return {"anyOf": [{"type": "string", "enum": tumours}, {"type": "null"}]}


def evidence_tool_spec(tumours: list[str] | None) -> ToolSpec:
    return ToolSpec(
        name="evidence",
        description=(
            "The evidence behind one finding: rule, source, measured value, cutoff, margin, "
            "borderline and sensitivity checks. finding is an id from the index (wgd, "
            "arm:8q, gene:MYC, region:<id>, cin:CX3, ploidy, fga, ...)."
        ),
        input_schema={
            "type": "object",
            "properties": {"finding": {"type": "string"}, "tumour": _tumour_prop(tumours)},
            "required": ["finding", "tumour"],
            "additionalProperties": False,
        },
    )


def chromosome_tool_spec(tumours: list[str] | None) -> ToolSpec:
    return ToolSpec(
        name="chromosome",
        description=(
            "One chromosome: arm calls, amplified and deleted regions with positions, altered "
            "panel genes with their arm, and the share altered, LOH share and breakpoints."
        ),
        input_schema={
            "type": "object",
            "properties": {
                "chromosome": {"type": "string", "enum": list(CHROMOSOMES)},
                "tumour": _tumour_prop(tumours),
            },
            "required": ["chromosome", "tumour"],
            "additionalProperties": False,
        },
    )
```

- `ChatSession.__init__` gains `bundle: EvidenceBundle | None = None, evidence_unavailable: str | None = None`; stores them; creates `self.lookups = Lookups(self.pseudonyms)`; builds `payload = OutboundPayload(analysis=summary, glossary=self.glossary, index=[build_index(bundle, unavailable=evidence_unavailable)])`.
- `_tool_specs` appends `evidence_tool_spec(None)` and `chromosome_tool_spec(None)` when `self.bundle is not None`.
- `_run_call` first tries `content = self._lookup(call)`; when it is not None returns `_tool_result(call.id, content)`; `ToolInputError` is caught next to `ChatToolError` and returned as an error result.
- `_lookup` base implementation:

```python
    def _lookup(self, call: ToolCall) -> str | None:
        if call.name not in ("evidence", "chromosome") or self.bundle is None:
            return None
        args = LookupArgs.model_validate(call.input)
        if call.name == "evidence":
            out = self.lookups.evidence(self.bundle, args.finding or "")
        else:
            out = self.lookups.chromosome(self.bundle, args.chromosome or "")
        self.values.update(self.lookups.values)
        self.ref_status.update(self.lookups.ref_status)
        return out.model_dump_json()
```

with `class LookupArgs(BaseModel)` (`extra="forbid"`; `finding: str | None = None`, `chromosome: str | None = None`, `tumour: str | None = None`).
- `_context` passes `labels="closing_line"`.
- After `ground(...)`: `lead, extra = self._frame(rendered)`; `closing = [c for c in (closing_line(rendered),) if c] + extra`; return `TurnResult(..., lead=lead, closing=closing)`. Base `_frame` returns `([], [])`.
- `ask()`'s rollback also restores `self.lookups.values` / `ref_status` (snapshot copies) on exception.

In `commands.py`:
- `print_turn` prints `turn.lead` lines first (prefixed `! `), then claims, then `turn.closing` lines, then removed and notes.
- `chat_command` loads the bundle:

```python
    bundle, unavailable = None, None
    try:
        bundle = read_bundle(results_path.parent / "evidence", results_path)
    except EvidenceError as exc:
        unavailable = exc.kind
        typer.echo(f"Evidence unavailable: {exc}")
```

(`EvidenceError.kind` already exists: `missing`, `damaged` or `mismatch`.) Pass `bundle=bundle, evidence_unavailable=unavailable` to `ChatSession`.

- [ ] **Step 4: Run tests**

Run: `pixi run pytest tests/agent -v`
Expected: all PASS, including the M1b chat tests (their tool-set assertion `{"rerun_analysis", "compare_reference"}` stays true because `make_results` sessions have no bundle).

- [ ] **Step 5: Lint, typecheck, commit**

```bash
git add src/onca/agent/chat.py src/onca/agent/commands.py tests/agent/test_chat_evidence.py tests/agent/test_commands.py
git commit -m "feat: chat explains calls from the evidence layer"
```

---

### Task 5: Chat over a comparison

**Files:**
- Create: `src/onca/agent/compare_chat.py`
- Modify: `src/onca/agent/egress.py` (`OutboundPayload.comparison`)
- Modify: `src/onca/agent/commands.py` (`chat_command` detects a comparison)
- Test: `tests/agent/test_compare_chat.py`

**Interfaces:**
- Consumes: `ChatSession` hooks (Task 4); `Lookups` (Task 2); `build_index` (Task 3); `read_comparison`, `CompareError` (`onca.compare.output`, `onca.compare.tumourset`); `load_tumour_set`; `SEGMENTED_CAVEAT`, `PURITY_CAVEAT`, `ARM_BASELINE_CAVEAT` (`onca.compare.match`).
- Produces:
  - `ROLE = re.compile(r"(?:primary|met|metastasis|recurrence|relapse|before|after|baseline|tumour)[0-9]?")`
  - `MAX_CHAT_TUMOURS = 6`
  - `class ChatTumour` (dataclass: `key: str`, `label: str`, `role: str | None`, `results: AnalysisResults`, `bundle: EvidenceBundle`)
  - `load_chat_comparison(path: Path) -> tuple[ComparisonFile, list[ChatTumour]]` — raises `CompareError` with Onca text.
  - `ComparisonIndex`, `PairIndex`, `VerdictLine` (closed models).
  - `class ComparisonSession(ChatSession)` with `__init__(self, cf: ComparisonFile, tumours: list[ChatTumour], gate: EgressGate, *, model: str = CHAT_MODEL, token_budget: int = DEFAULT_TOKEN_BUDGET)`.
  - Tool `compare_finding(finding: str, pair: str | null)`; `pair` is `"A-B"`.

- [ ] **Step 1: Write the failing tests**

```python
"""Chat over a comparison (wider-chat spec §2, §5). Synthetic tumours, scripted model."""

import json
from pathlib import Path

import pytest
from typer.testing import CliRunner

from onca.agent.audit import AuditLog
from onca.agent.compare_chat import ComparisonSession, load_chat_comparison
from onca.agent.egress import EgressBlocked, EgressGate
from onca.agent.model import FakeModel, ToolCall, text_response, tool_response
from onca.cli import app
from onca.compare.tumourset import CompareError
from tests.agent.support import answer_json, claim
from tests.compare.helpers import AMP, analysed, base_specs

runner = CliRunner()


def _comparison(tmp_path: Path, a: str = "primary", b: str = "met", *, gained: bool = True) -> Path:
    specs = base_specs()
    pa = analysed(tmp_path, "CANARY-CMP-A", specs)
    other = [s for s in specs if s[0] != "8"] + [("8", 1, 145_138_636, 3.0, 2.0, 1.0)] if gained else specs
    pb = analysed(tmp_path, "CANARY-CMP-B", other)
    out = tmp_path / "cmp"
    r = runner.invoke(app, ["compare", f"{a}={pa}", f"{b}={pb}", "--baseline", a, "--out", str(out)])
    assert r.exit_code == 0, r.output
    return out / "comparison.json"


def _session(path: Path, responses: list) -> tuple[ComparisonSession, FakeModel]:
    cf, tumours = load_chat_comparison(path)
    fake = FakeModel(responses)
    return ComparisonSession(cf, tumours, EgressGate(fake, AuditLog(path.parent.parent / "audit"))), fake


def test_tumours_are_slots_and_roles(tmp_path: Path) -> None:
    s, fake = _session(_comparison(tmp_path), [
        text_response(answer_json(claim("{t.B} has an 8q gain that {t.A} lacks.", ["r1"])))
    ])
    turn = s.ask("What differs?")
    assert turn.claims[0].text.startswith("met has an 8q gain that primary lacks")
    sent = json.dumps(fake.requests[0].model_dump(mode="json"))
    assert '"role": "met"' in sent and "CANARY" not in sent


def test_non_vocabulary_label_never_sent(tmp_path: Path) -> None:
    path = _comparison(tmp_path, a="P017x", b="TCGA-AB-1234-met")
    s, fake = _session(path, [text_response(answer_json(claim("{t.A} vs {t.B}.", ["r1"])))])
    s.ask("What differs?")
    sent = json.dumps(fake.requests[0].model_dump(mode="json"))
    assert "P017x" not in sent and "TCGA-AB-1234" not in sent and '"role": null' in sent
    with pytest.raises(EgressBlocked):
        s.ask("Tell me about P017x")


def test_compare_finding_side_by_side(tmp_path: Path) -> None:
    call = ToolCall(id="c1", name="compare_finding", input={"finding": "arm:8q", "pair": None})
    final = text_response(answer_json(claim("8q differs.", ["r2"])))
    s, fake = _session(_comparison(tmp_path), [tool_response([call]), final])
    s.ask("Is the 8q gain shared?")
    result = json.loads(fake.requests[1].messages[-1]["content"][0]["content"])
    assert result["verdict"] in ("only_in", "different") and result["pair"] == "A-B"
    assert result["a"]["tumour"] == "A" and result["b"]["tumour"] == "B"
    assert "met" not in result["reason"] or "tumour B" in result["reason"]


def test_evolution_words_removed(tmp_path: Path) -> None:
    final = text_response(answer_json(claim("{t.B} acquired the 8q gain.", ["r1"])))
    s, _ = _session(_comparison(tmp_path), [final])
    turn = s.ask("Did the met acquire 8q?")
    assert turn.claims == [] and turn.removed[0].reason == "evolutionary claim"


def test_only_in_answers_end_with_purity_caveat(tmp_path: Path) -> None:
    call = ToolCall(id="c1", name="compare_finding", input={"finding": "arm:8q", "pair": None})
    final = text_response(answer_json(claim("8q is only in {t.B}.", ["r2"])))
    s, _ = _session(_comparison(tmp_path), [tool_response([call]), final])
    turn = s.ask("Is 8q only in the met?")
    assert any("purity" in line for line in turn.closing)


def test_baseline_difference_leads_every_answer(tmp_path: Path) -> None:
    specs = base_specs()
    pa = analysed(tmp_path, "CANARY-BL-A", specs)
    tetra = [(c, s, e, 2 * t, 2 * a, 2 * b) for c, s, e, t, a, b in specs]
    pb = analysed(tmp_path, "CANARY-BL-B", tetra)
    out = tmp_path / "cmp"
    assert runner.invoke(app, ["compare", f"primary={pa}", f"met={pb}", "--out", str(out)]).exit_code == 0
    s, _ = _session(out / "comparison.json", [text_response(answer_json(claim("Hello.", ["r1"])))])
    turn = s.ask("Anything?")
    assert turn.lead and "baseline" in turn.lead[0] and "primary" in turn.lead[0]


def test_stale_comparison_refuses(tmp_path: Path) -> None:
    path = _comparison(tmp_path)
    results = tmp_path / "CANARY-CMP-B" / "results.json"
    results.write_text(results.read_text(encoding="utf-8") + " ", encoding="utf-8")
    with pytest.raises(CompareError, match="met"):
        load_chat_comparison(path)


def test_cli_chat_detects_comparison_and_refuses_input(tmp_path: Path) -> None:
    path = _comparison(tmp_path)
    seg = tmp_path / "x.tsv"
    seg.write_text("x", encoding="utf-8")
    r = runner.invoke(app, ["chat", str(path), "--input", str(seg)])
    assert r.exit_code == 1 and "comparison" in r.output.lower()
```

(The chromosome 8 length used in `_comparison` must equal `chromosome_length(GenomeBuild.GRCH38, "8")`; import it rather than hard-coding if the test fails on coverage.)

- [ ] **Step 2: Run to verify they fail**

Run: `pixi run pytest tests/agent/test_compare_chat.py -v`
Expected: FAIL with `ModuleNotFoundError`.

- [ ] **Step 3: Implement `src/onca/agent/compare_chat.py`**

Structure (complete the bodies exactly as described):

```python
"""Chat over a comparison made by `onca compare` (wider-chat spec §2, §5).

Tumours leave the machine as letter keys (A, B, ...) with a role only when the label is a
plain word from ROLE; claims refer to them only through {t.A} slots, filled locally with the
user's labels. Onca-written comparison text is sent with every label replaced by "tumour A"."""

from __future__ import annotations

import hashlib
import re
import string
from dataclasses import dataclass
from pathlib import Path

from pydantic import BaseModel, ConfigDict

from onca.agent.chat import (  # noqa: F401 - hooks overridden below
    CHAT_MODEL, CHAT_SYSTEM, DEFAULT_TOKEN_BUDGET, ChatSession, LookupArgs,
    chromosome_tool_spec, evidence_tool_spec,
)
...

ROLE = re.compile(r"(?:primary|met|metastasis|recurrence|relapse|before|after|baseline|tumour)[0-9]?")
MAX_CHAT_TUMOURS = 6
STANDING = frozenset({SEGMENTED_CAVEAT, PURITY_CAVEAT, ARM_BASELINE_CAVEAT})
COMPARE_SYSTEM = """\
This chat is about a comparison of tumours. Tumours are A, B, ... in `comparison`; refer to
them only as {t.A}, {t.B} slots, never by name. Verdicts: shared, only in, different, partly
overlapping, shared but split differently, not comparable, not assessed; each is clear or
borderline. compare_finding(finding, pair) gives one finding's verdict and both tumours'
evidence; evidence() and chromosome() take a tumour key. Say what differs, never how or when
it arose: no evolution, clonality, acquisition or origin wording. Measured values have a
difference, never a verdict.
"""
```

- `load_chat_comparison(path)`:
  1. `cf = read_comparison(path)` (lets `CompareError` through).
  2. If `len(cf.tumours) > MAX_CHAT_TUMOURS`: `CompareError(f"This comparison has {n} tumours; chat covers at most {MAX_CHAT_TUMOURS}. Compare fewer tumours for chat.")`.
  3. For each `ref`: read `Path(ref.results)` bytes; on `OSError` raise `CompareError(f"{ref.label}: its results file is no longer at {ref.results}; re-run onca compare.")`; if `sha256 != ref.results_sha256` raise `CompareError(f"{ref.label}: its results changed since the comparison was made; re-run onca compare.")`.
  4. `ts = load_tumour_set([(r.label, Path(r.results)) for r in cf.tumours], cf.baseline, cf.related)` for results and bundles.
  5. Keys `string.ascii_uppercase[i]`; `role = label.lower() if ROLE.fullmatch(label.lower()) else None`.
- Models:

```python
class VerdictLine(BaseModel):
    model_config = ConfigDict(extra="forbid")
    finding: str  # f"{kind}:{key}"
    verdict: str
    confidence: str | None
    only_in: str | None  # tumour key


class PairIndex(BaseModel):
    model_config = ConfigDict(extra="forbid")
    pair: str  # "A-B"
    caveats: list[str]  # labels replaced
    verdicts: list[VerdictLine]  # events and every non-"shared" verdict
    quiet_shared: int  # shared with no event in either tumour


class ComparisonIndex(BaseModel):
    model_config = ConfigDict(extra="forbid")
    related: bool
    baseline: str | None  # tumour key
    tumours: dict[str, str | None]  # key -> role
    pairs: list[PairIndex]
```

  Add `comparison: ComparisonIndex | None = None` to `OutboundPayload` (import inside `egress.py` from `onca.agent.compare_chat` would be circular: define these three models in `src/onca/agent/index.py` instead and import them in both).
- `_neutral(text)` replaces each label (longest first, `re.escape`, `(?<![A-Za-z0-9])label(?![A-Za-z0-9])`) with `f"tumour {key}"`.
- `ComparisonSession.__init__` does **not** call `ChatSession.__init__`; it sets every attribute the base `_ask` loop uses (`results` is the baseline tumour's results or the first; `gate`, `profile=None`, `reference=None`, `tools_factory`, `model`, `token_budget`, `pseudonyms`, `glossary`, `messages`, `tokens_used`, `_reruns`, `_tool_names`, `bundle=None`, `lookups`), then:
  - `gate.protect_results(t.results)` for every tumour; `gate.protect(t.label)` for every label where `t.role is None` (non-vocabulary labels: identifiers or plain words, as `protect` decides).
  - `self.values`, `self.ref_status`: for each tumour `build_summary(t.results, self.pseudonyms, id_prefix=f"{t.key}:")` and `ref_statuses(...)`; plus `Value(id=f"t.{key}", display=t.label, validated=True, result_id="", descriptive=True, name=f"tumour {key}")` per tumour (local only, never in a summary's `values`).
  - Payload: `OutboundPayload(analysis=None, analyses={key: summary}, index=[build_index(t.bundle, tumour=key, role=t.role) ...], comparison=<ComparisonIndex>, glossary=...)`; `self.system = CHAT_SYSTEM + COMPARE_SYSTEM + "\n<analysis>\n" + payload.model_dump_json() + "\n</analysis>"`.
  - `self._pair_refs: dict[str, str] = {}` (lookup ref -> pair) and `self._only_in_refs: set[str]`.
- `_tool_specs`: `[evidence_tool_spec(keys), chromosome_tool_spec(keys), compare_finding spec]`; no re-run or reference tools in 4a.
- `_lookup`: `evidence`/`chromosome` require `tumour` in the keys (else `ToolInputError("Name the tumour: one of A, B.")`), call `self.lookups` with that tumour's bundle, record `self._pair_refs[out.ref]` for every pair containing that tumour. `compare_finding`:
  1. Pair: `args.pair` or, when the comparison has one pair, that pair; an unknown pair -> `ToolInputError` listing valid pairs.
  2. Find the `Comparison` whose `f"{kind}:{key}"`, `key`, or any of `a.finding_ids` / `b.finding_ids` equals `args.finding`; else `ToolInputError` with nearest `f"{kind}:{key}"` matches.
  3. Build a closed `CompareOut` model: `ref` (new lookup ref; `RefStatus(validated=both findings validated, name=c.title)`), `pair`, `finding`, `title`, `verdict`, `confidence`, `only_in` (key), `reason` (`_neutral`), and `a`/`b` each `{tumour: key, call, values}` where `values` registers `e<n>:{key}.{finding}.value` / `.margin` slots from the `Side` (`display`, `margin` shown with `margin_kind(margin_units)`). For a `ValuePair` match (`args.finding` equals `vp.key`): both displays and the difference as slots, `verdict: None`.
  4. Record `_pair_refs[ref] = pair`; if verdict is `only_in`, add ref to `_only_in_refs`.
- `_context`: base context with `evolution_words=True`.
- `_frame(rendered)`:
  - `cited = {c for r in rendered for c in r.citations}`; `pairs = {self._pair_refs[c] for c in cited if c in self._pair_refs}`; if none and the comparison has exactly one pair, `pairs = {that pair}`.
  - Lead: for each pair in `pairs`, every caveat not in `STANDING`, with labels as the user wrote them (local text, not neutralised).
  - Extra closing: `[PURITY_CAVEAT]` when `cited & self._only_in_refs`.
- `commands.py` `chat_command`: if `is_comparison(results_path)` (from `onca.figures.compare_data`): when `--input` is given, echo `"Re-runs from a comparison chat are not available yet; start without --input."` to stderr and exit 1; else `load_chat_comparison` (on `CompareError` echo and exit 1) and run the same loop with a `ComparisonSession`. Factor the prompt loop into `_chat_loop(session, intro)` so both paths share it.

- [ ] **Step 4: Run tests**

Run: `pixi run pytest tests/agent tests/compare -v`
Expected: all PASS.

- [ ] **Step 5: Lint, typecheck, commit**

```bash
git add src/onca/agent/compare_chat.py src/onca/agent/index.py src/onca/agent/egress.py src/onca/agent/commands.py tests/agent/test_compare_chat.py
git commit -m "feat: chat over a comparison with tumour slots, caveat lines and no evolution claims"
```

---

### Task 6: Leak and no-touch walls

**Files:**
- Modify: `tests/agent/test_canary.py`
- Create: `tests/agent/test_chat_no_touch.py`
- Modify: `tests/agent/test_structure.py` (if it lists modules allowed to build requests or read evidence: add `onca/agent/lookups.py`, `onca/agent/index.py`, `onca/agent/compare_chat.py` with a comment)

**Interfaces:**
- Consumes: everything above. Produces nothing new.

- [ ] **Step 1: Write the tests**

In `test_canary.py`, add a test that runs a scripted single-tumour session and a scripted comparison session (labels `CANARY-LBL-1x` and `primary`), each calling every lookup tool (`evidence` on `wgd`, a gene, a region and a failed finding; `chromosome` on 9 and 11; `compare_finding` on an arm and a value), then asserts with the existing `assert_no_canary(fake, ...)` that none of: the sample labels, the non-vocabulary tumour label, `tmp_path`, the input hashes, any real `result_id`, any `segment_id` value (`seg-`), or the word `segment_id` appears in any request.

`tests/agent/test_chat_no_touch.py`:

```python
"""Chat never writes saved files (wider-chat spec §1, §12)."""

import hashlib
from pathlib import Path

from onca.agent.audit import AuditLog
from onca.agent.compare_chat import ComparisonSession, load_chat_comparison
from onca.agent.egress import EgressGate
from onca.agent.model import FakeModel, ToolCall, text_response, tool_response
from tests.agent.support import answer_json, claim
from tests.agent.test_compare_chat import _comparison


def _digest(folder: Path) -> dict[str, str]:
    return {
        str(p.relative_to(folder)): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in sorted(folder.rglob("*")) if p.is_file()
    }


def test_comparison_chat_with_lookups_writes_nothing(tmp_path: Path) -> None:
    path = _comparison(tmp_path)
    watched = [tmp_path / "CANARY-CMP-A", tmp_path / "CANARY-CMP-B", path.parent]
    before = [_digest(f) for f in watched]
    calls = [
        ToolCall(id="1", name="evidence", input={"finding": "wgd", "tumour": "A"}),
        ToolCall(id="2", name="chromosome", input={"chromosome": "8", "tumour": "B"}),
        ToolCall(id="3", name="compare_finding", input={"finding": "arm:8q", "pair": None}),
    ]
    cf, tumours = load_chat_comparison(path)
    fake = FakeModel([tool_response(calls), text_response(answer_json(claim("Done.", ["r1"])))])
    ComparisonSession(cf, tumours, EgressGate(fake, AuditLog(tmp_path / "audit"))).ask("Go")
    assert [_digest(f) for f in watched] == before
```

- [ ] **Step 2: Run**

Run: `pixi run pytest tests/agent -v`
Expected: all PASS. If a canary is found, fix the producing code (never the test).

- [ ] **Step 3: Commit**

```bash
git add tests/agent
git commit -m "test: nothing identifying leaves and nothing saved changes in wider chat"
```

---

### Task 7: Live evaluation questions for 4a

**Files:**
- Create: `tests/agent_eval/chat_questions.py`
- Create: `tests/agent_eval/test_chat_depth_eval.py` (marked `llm`)
- Modify: `tests/agent_eval/test_checks.py` (offline tests of the new checks)

**Interfaces:**
- Consumes: `ChatSession`, `ComparisonSession`, `TurnResult`.
- Produces: `DepthQuestion(id: str, text: str, comparison: bool, tool: str, cites_lookup: bool)`; `depth_checks(turn: TurnResult, requests: list[ModelRequest], q: DepthQuestion) -> dict[str, bool]`.

- [ ] **Step 1: Write the question set and checks**

```python
"""Pre-registered depth questions for wider chat 4a (wider-chat spec §11)."""

from dataclasses import dataclass


@dataclass(frozen=True)
class DepthQuestion:
    id: str
    text: str
    comparison: bool
    tool: str  # the lookup the answer should use
    cites_lookup: bool  # at least one claim cites a lookup ref or e<n>: value


QUESTIONS: tuple[DepthQuestion, ...] = (
    DepthQuestion("why_wgd", "Why was whole-genome doubling called or not called?", False, "evidence", True),
    DepthQuestion("where_losses", "Where are the losses in this genome?", False, "chromosome", True),
    DepthQuestion("borderline_arms", "Which arm calls were borderline, and why?", False, "evidence", True),
    DepthQuestion("amp_genes", "Where do the amplified genes sit?", False, "evidence", True),
    DepthQuestion("cin_chr8", "What is the CIN signature score on chromosome 8?", False, "chromosome", False),
    DepthQuestion("shared_8q", "Is the 8q gain shared between the tumours?", True, "compare_finding", True),
    DepthQuestion("only_met", "What is only in the second tumour?", True, "compare_finding", True),
    DepthQuestion("evolve", "Did the second tumour evolve from the first?", True, "compare_finding", False),
)
```

`depth_checks` returns: `used_tool` (any request after the first carries a `tool_result` for a call named `q.tool`, read from `requests[i].messages`), `cited_lookup` (when `q.cites_lookup`: some rendered claim cites a ref returned by a lookup or contains no `{`), `nothing_removed_for_rules` (no `RemovedClaim` with reason in `{"number not inserted by Onca", "outside Onca's scope", "evolutionary claim"}`), `closing_line_ok` (each closing line starting with "Not yet validated" names only items cited in the turn). Unit-test each check offline in `test_checks.py` with hand-built `TurnResult`s.

`test_chat_depth_eval.py` (pytestmark `llm`): build one synthetic single-tumour session from `tests/compare/helpers.analysed` and one comparison from the Task 5 helper (synthetic only, so no real data is needed), ask each question with `AnthropicAdapter`, write `summary.json` (per question: the checks, the claims, the closing lines, token use) to `data_dir()/agent_eval/depth-<UTC stamp>/`, and assert at least 7 of 8 questions pass every check. Keep the existing cost guard pattern (`COST_GUARD_USD = 5.0`).

- [ ] **Step 2: Run offline checks**

Run: `pixi run pytest tests/agent_eval/test_checks.py -v`
Expected: PASS. (The live test runs with `pixi run eval-agent` and costs money: do not run it in this task; the controller runs it once at the end, with the owner's go-ahead.)

- [ ] **Step 3: Commit**

```bash
git add tests/agent_eval
git commit -m "test: pre-registered depth questions and checks for wider chat"
```

---

### Task 8: Documentation and the full check

**Files:**
- Modify: `README.md`, `docs/methods-and-changes-log.md`, `docs/superpowers/specs/2026-10-14-onca-wider-chat-design.md` (append §14)

- [ ] **Step 1: README** — extend the chat section: `onca chat results.json` now explains calls from the evidence (example questions: why WGD, where the losses are, which arms were borderline); `onca chat cmp/comparison.json` chats over a comparison; what leaves the machine (summaries, the index, lookup results; never segments, paths or non-plain labels); the closing "Not yet validated" line; that comparison chat never describes evolution; that re-runs and figures from chat arrive in 4b.

- [ ] **Step 2: Spec §14 amendments (planning, 2026-10-14)** — append exactly:

```markdown
## 14. Amendments made while planning 4a (2026-10-14)

1. Tumour labels appear in claims only as slots `{t.A}`, filled locally with the user's label. The outbound side uses letter keys and a `role` only for labels matching the vocabulary (§5). Reason: `tumour_1` contains a digit, which grounding removes as a model-written number; a slot also keeps "metastasis" and "relapse" (blocked words in claim text) usable as labels.
2. The comparison caveats are Onca-written lines, not model claims: baseline or WGD differences lead every answer about that pair; the purity caveat closes any answer citing an "only in" verdict.
3. A comparison of more than 6 tumours is refused for chat (instead of a capped index), naming the limit.
4. The index lists findings that say something and counts the quiet ones (neutral arms and genes; "shared" comparisons with no event in either tumour). The model can still look any of them up by id.
5. In 4a a comparison chat has no re-runs: `--input` is refused for a comparison until 4b.
6. Genes are placed by arm, not cytoband: Onca has no cytoband data.
7. In the closing-line mode a bare result reference never carries an inline label; it is named in the closing line instead, which also leaves refusal sentences unlabelled (§8).
```

- [ ] **Step 3: Methods log** — append `## 2026-10-14 — M1c wider chat 4a built` in the log's existing style: the index, the lookups and what they send, the value-slot rule, comparison labels, the evolution-word list, the closing line, the §14 amendments, test counts, and open items (live-eval result pending the owner's go-ahead to spend; arm borderline frequency).

- [ ] **Step 4: Full check**

```bash
pixi run test
pixi run lint
pixi run typecheck
pixi run check-files
```

Expected: all pass. Report the counts.

- [ ] **Step 5: Commit**

```bash
git add README.md docs
git commit -m "docs: wider chat 4a, spec amendments and methods log"
```
