# Report Truthfulness Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Every changed panel gene appears in the report, each status word means one thing, ploidy tests that cannot fail say so, and regions show their arm, copy level and higher segments, all backed by facts written into the evidence bundle.

**Architecture:** New facts are computed when the evidence bundle is built (schema 2): placement, peaks and copy levels in a new `onca.evidence.placement` module, flip points and baseline ranges in a new `onca.evidence.flips` module, the three-part status in `onca.evidence.build.finalise_findings`. The report (`onca.findings_display`, `onca.agent.report`) only renders those facts. A coverage check runs at build and again at render.

**Tech Stack:** Python 3.12, pydantic v2, pytest via pixi (`pixi run test`), ruff, Jinja (report HTML).

**Spec:** `docs/superpowers/specs/2026-12-11-onca-report-truthfulness-design.md` (approved by Harry 2026-12-11, commit 03651d8). Read sections 5 and 5.7 before any task.

## Global Constraints

- Deterministic: the same input gives the same bundle and the same report.
- No change to how calls are made (gene states, arm calls, regions, WGD). Only new facts and wording.
- No change to the model prompt, the policy filter or the prognosis ban.
- The old `Validation.validated` flag keeps exactly today's value for every finding (spec 5.7 item 3).
- Bundle `schema_version` becomes `"2"`. A version-1 bundle is "outdated": rebuilt from the input when there is one, otherwise refused.
- Baseline is `round(ploidy)` (Python half-to-even). 1.50 and 2.50 both give 2; 3.50 gives 4.
- Flip-point search range is ploidy 1.0–8.0. Points are confirmed by re-running the tool with segments held fixed (as the existing sensitivity grid does). A point "just above" a cutoff is tested at cutoff + 0.0001.
- Peaks: segments in a region with total copy number ≥ the region's length-weighted median + 1.0.
- Report wording copied from the spec: "no copy-number change detected at segment resolution" (never "normal"); "supplied by you"; "not informative"; the limit line in spec 5.5; the caveat "Ploidy tests move the ploidy with the segments held fixed; they do not re-fit the profile."
- Other-changed-genes lines show at most 8 names, with the full list in Detail.
- Tests run only through `pixi run test` (it excludes the `llm` marker), from WSL: `wsl bash -lc 'cd /mnt/c/Users/Harry/OneDrive/Desktop/ideas/onca && pixi run test -q <path>'`. Never `pixi run pytest` bare.
- Lint: `pixi run lint`. Never `pixi run ruff format` without `--check`: it reformats the whole repo, plan docs included.
- Work on a new branch `report-truthfulness` from main (c5740ad + 03651d8).

## Review Focus

1. **A gene whose midpoint sits in an arm gap or on a chromosome with no arm rows (X, the p arms of acrocentric chromosomes).** It must still get a home: `genes_other:<chr>`, with `arm` empty. Test: `test_gene_without_arm_row_goes_to_other` (Task 3).
2. **Supplied ploidy (`ploidy_source == "caller"`).** Flip points and baseline ranges are measured from the supplied value, the ploidy finding shows "supplied by you", and assumption lines say "your ploidy", not "Onca's estimate". Tests: `test_supplied_ploidy_status` (Task 2), `test_assumption_line_says_your_ploidy` (Task 6).
3. **A tumour with no changed genes, or no regions.** The build check passes with nothing to place, no empty "Other changed genes" entry is made, and the not-informative line still appears when it applies. Test: `test_no_changed_genes_builds_and_renders` (Task 5).
4. **Ploidy near a half-to-even boundary (the demo, 2.59; and exactly 2.50 or 3.50).** The baseline range and the flip-point side are correct on both sides. Tests: `test_baseline_range_half_to_even`, `test_flip_point_baseline_boundary_sides` (Task 4).
5. **Old reports and old bundles opened in the browser and chat.** A version-1 bundle with no input gives the "outdated" message (not "damaged"). Reports written before this change still open. Tests: `test_v1_bundle_is_outdated`, `test_ensure_bundle_outdated_without_input` (Task 1).

---

### Task 1: Bundle schema 2, new model fields, and the outdated rule

**Files:**
- Modify: `src/onca/evidence/model.py` (Sensitivity, Validation, Finding, Manifest, COLUMNS, make_finding)
- Modify: `src/onca/evidence/bundle.py` (ErrorKind, read_bundle)
- Modify: `src/onca/evidence/ensure.py` (`_WHY`)
- Test: `tests/evidence/test_model_v2.py` (new), `tests/evidence/test_bundle.py` (existing; add cases)

**Interfaces:**
- Produces (in `onca.evidence.model`):
  - `class BaselineRange(BaseModel)`: `baseline: int`, `low: float`, `high: float`, `low_inclusive: bool`, `high_inclusive: bool`, and `text() -> str` returning "1.50–2.50" (2 decimals, en dash).
  - `class FlipPoint(BaseModel)`: `above: float | None = None`, `above_call: str | None = None`, `below: float | None = None`, `below_call: str | None = None`. `above`/`below` hold the tested ploidy (cutoff ± 0.0001). `above_call` is the new call there ("" = no longer called, "split into N regions" for regions).
  - `Sensitivity` gains `status` value `"not_informative"`, plus `not_informative: list[str] = []` (grid labels) and `not_informative_note: str | None = None`.
  - `Validation` gains `method: Literal["validated", "not_validated", "not_applicable"] = "not_validated"`, `method_reason: str | None = None`, `biology_passed: int = 0`, `biology_total: int = 0`, `input: Literal["supplied", "computed"] = "computed"`.
  - `Finding` gains `baseline_range: BaselineRange | None = None` and `flip_point: FlipPoint | None = None`.
  - `Manifest.schema_version: Literal["2"] = "2"`.
  - `COLUMNS` gains: segments `above_ploidy`; genes `arm`, `arm_call`, `shown_in`, `state_share`, `other_cn`; regions `arms`, `arm_calls`, `base_cn`, `peaks`. The meanings are those in spec 5.1. `state_share` is the share of the gene's covered length at its lowest copy number (min_cn); `other_cn` is the other copy numbers under the gene, separated by `;`.
  - `make_finding(kind="fraction", ...)`: a value above 0 that would display "0%" displays "<0.01%" when below 0.0001, otherwise "<1%". Done only in `make_finding`; `precision.display` is unchanged, because `display_difference` relies on it.
- Produces (in `onca.evidence.bundle`): `ErrorKind = Literal["missing", "mismatch", "damaged", "outdated"]`. `read_bundle` reads `manifest.json` as JSON first. If `schema_version != "2"` it raises `EvidenceError("outdated", "This evidence was made by an older version of Onca. " + _REBUILD)`.
- Produces (in `onca.evidence.ensure`): `_WHY["outdated"] = "the evidence was made by an older version of Onca"`.

- [ ] **Step 1: Write the failing tests**

```python
# tests/evidence/test_model_v2.py
def test_baseline_range_text():
    r = BaselineRange(baseline=2, low=1.5, high=2.5, low_inclusive=True, high_inclusive=True)
    assert r.text() == "1.50–2.50"

def test_fraction_display_tiny_nonzero():
    f = make_finding(kind="fraction", value=0.000058, id="homdel_fraction", title="x", tool="loh")
    assert f.display == "<0.01%"
    g = make_finding(kind="fraction", value=0.004, id="x", title="x", tool="loh")
    assert g.display == "<1%"
    z = make_finding(kind="fraction", value=0.0, id="x", title="x", tool="loh")
    assert z.display == "0%"

def test_new_finding_fields_default():
    f = Finding(id="x", title="x", tool="t")
    assert f.flip_point is None and f.baseline_range is None
    assert f.validation.method == "not_validated" and f.validation.input == "computed"

# tests/evidence/test_bundle.py (add)
def test_v1_bundle_is_outdated(tmp_path):
    # write a valid bundle, then rewrite manifest.json with schema_version "1"
    with pytest.raises(EvidenceError) as e:
        read_bundle(evidence_dir, results_path)
    assert e.value.kind == "outdated"

def test_ensure_bundle_outdated_without_input(tmp_path):
    with pytest.raises(NeedsInput) as e:
        ensure_bundle(results_path, results, None)
    assert "older version of Onca" in str(e.value)

def test_ensure_bundle_rebuilds_outdated_with_input(tmp_path):
    bundle = ensure_bundle(results_path, results, input_file)
    assert bundle.manifest.schema_version == "2"
```

- [ ] **Step 2: Run them and check they fail**

Run: `pixi run test -q tests/evidence/test_model_v2.py tests/evidence/test_bundle.py`
Expected: FAIL (ImportError for BaselineRange; outdated kind missing).

- [ ] **Step 3: Implement the model, bundle and ensure changes listed in Interfaces.**

- [ ] **Step 4: Run the tests and check they pass**

Run: `pixi run test -q tests/evidence tests/agent/test_report.py tests/ui/test_report.py`
Expected: PASS. Fix existing tests that pin `schema_version "1"` or the "0%" display of a tiny fraction; list each in the task report.

- [ ] **Step 5: Commit**

```bash
git add src/onca/evidence tests/evidence
git commit -m "feat(evidence): bundle schema 2 fields; outdated bundles rebuild or refuse"
```

---

### Task 2: Three-part status, and showing it

**Files:**
- Modify: `src/onca/evidence/build.py` (`finalise_findings`, new `_method`, `_input`)
- Modify: `src/onca/validation_status.py` (new `finding_check_counts`)
- Modify: `src/onca/evidence/explain.py` (new `status_text`; `validation_word` kept for callers outside the report)
- Modify: `src/onca/findings_display.py` (`_entry` uses `status_text`)
- Test: `tests/evidence/test_status_split.py` (new)

**Interfaces:**
- Consumes: Task 1 `Validation` fields.
- Produces:
  - `validation_status.finding_check_counts(tool: str, *, feature: str | None, genes: Sequence[str] = (), arm: str | None = None) -> tuple[int, int]`: (passed, total) known-biology checks recorded for this finding. It looks in the same places as `finding_failed_checks`.
  - In `finalise_findings`, for each finding:
    - `validated`: unchanged (still `_finding_validated`).
    - `input`: `"supplied"` for `purity`, and for `ploidy` when `results.tool_results["ploidy"].data["ploidy_source"] == "caller"`; otherwise `"computed"`.
    - `method`: `"not_applicable"` when input is supplied. Otherwise `"validated"` when `_finding_validated` would return True if there were no failed checks. Otherwise `"not_validated"`.
    - `method_reason`, when not validated: `"custom settings"` (custom params), `"input outside validation"` (`method_not_validated` qc flag), `"gene <call> calls are not validated"` or `"region <call> calls are not validated"` (gene_cn by call type), `"not validated on chrX/Y"` (the sex-chromosome note), else `None`.
    - `biology_passed`, `biology_total` from `finding_check_counts`.
  - `explain.status_text(f: Finding) -> str`: joins only the parts that say something, with " · ":
    - method: "validated method" / "not validated method (<reason>)" / "supplied by you" (input supplied; method part omitted);
    - "biology checks <p> of <t> passed" when total > 0 and nothing failed; "biology checks failed: <names>" when `failed_checks`; omitted when total is 0;
    - ", see caveat" after "validated method" only when `f.validation.caveat` and input is computed.

- [ ] **Step 1: Write the failing tests**

```python
def test_old_flag_unchanged_on_fixture_bundle():
    # build the standard fixture bundle (tests/helpers.py) before and after: same validated per id
    assert {f.id: f.validation.validated for f in new.findings} == EXPECTED_FLAGS

def test_supplied_purity_status():
    f = by_id(bundle, "purity")
    assert f.validation.input == "supplied" and f.validation.method == "not_applicable"
    assert status_text(f) == "supplied by you"

def test_supplied_ploidy_status():  # profile with caller ploidy
    assert by_id(bundle, "ploidy").validation.input == "supplied"

def test_gene_amplification_validated_gain_not():
    assert by_id(bundle, "gene:<amplified gene>").validation.method == "validated"
    g = by_id(bundle, "gene:<gained gene>")
    assert g.validation.method == "not_validated"
    assert g.validation.method_reason == "gene gain calls are not validated"

def test_failed_check_goes_to_biology_not_method():
    # a finding with a failed known-biology check and a validated method
    assert f.validation.method == "validated" and f.validation.validated is False
    assert "biology checks failed:" in status_text(f)

def test_custom_settings_reason():
    assert f.validation.method_reason == "custom settings"
```

`EXPECTED_FLAGS`: capture it by running the fixture through the code at main before changing anything, and paste it into the test.

- [ ] **Step 2: Run them and check they fail**

Run: `pixi run test -q tests/evidence/test_status_split.py` → FAIL.

- [ ] **Step 3: Implement `finding_check_counts`, the `finalise_findings` additions and `status_text`, and switch `_entry` in `findings_display.py` to `status_text`.**

- [ ] **Step 4: Run the tests and check they pass**

Run: `pixi run test -q tests/evidence tests/test_findings_display.py tests/agent/test_report.py` → PASS. Existing assertions on the old status words in report entries change to the new text; list each.

- [ ] **Step 5: Commit** — `feat(evidence): method, biology checks and input as separate status fields`

---

### Task 3: Placement facts, gene homes and the build coverage check

**Files:**
- Create: `src/onca/evidence/placement.py`
- Modify: `src/onca/evidence/build.py` (`_bundle_for` calls placement after `finalise_findings`)
- Modify: `src/onca/evidence/segments.py` (`above_ploidy`)
- Modify: `src/onca/findings_display.py` (`_arm_genes` uses `placement.gene_arm`)
- Test: `tests/evidence/test_placement.py` (new)

**Interfaces:**
- Consumes: Task 1 COLUMNS and Validation fields.
- Produces (in `onca.evidence.placement`):
  - `gene_arm(gene: Mapping[str, Any], arms: Sequence[Mapping[str, Any]]) -> str | None`: the arm whose span holds the gene's midpoint (the rule `_arm_genes` uses today), or None. This decides the arm by midpoint only, not the "both" arm the spec mentions for centromere-spanning genes (Claude's call: it matches the arm entries, which already use the midpoint).
  - `place_genes(genes, arms, regions, segments, findings) -> list[dict]`: adds `arm`, `arm_call`, `state_share`, `other_cn` and `shown_in`. `shown_in` rule, in order:
    1. `region:<region_id>` when `region_id` is set;
    2. `arm:<arm>` when the arm finding is ok, its call is gain or loss, and the gene's state equals that call;
    3. `genes_other:<chromosome>` for any other gain, loss, amplification or deep deletion;
    4. empty for neutral, not_assessed and not_covered.
  - `place_regions(regions, arms, segments) -> list[dict]`: adds `arms` and `arm_calls` (every arm row the region overlaps, `;`-joined, in order), `base_cn` (length-weighted median total_cn of its segments, 2 decimals) and `peaks` (`seg:cn` for segments ≥ base_cn + 1.0; amplification regions only; empty otherwise).
  - `other_genes_findings(genes) -> list[Finding]`: one per chromosome that has any `genes_other:` home. `id="genes_other:<chr>"`, `title="Other changed genes on chr<chr>"`, `tool="gene_cn"`, `status="ok"`, `call=None`, `value=<count>`, `display=str(count)`, `rule="changed panel genes not shown in an arm or region entry"`, `evidence=[Pointer(table="genes", key_column="symbol", keys=[...])]`, `sensitivity=Sensitivity(status="not_checked", note="a list; each gene's own entry carries its tests")`, `validation=Validation(validated=False, method="not_validated", method_reason="gene gain/loss calls are not validated")`.
  - `unchanged_genes_finding(genes) -> Finding`: `id="genes_unchanged"`, `title="Panel genes with no copy-number change detected"`, `tool="gene_cn"`, value = count of neutral genes. `display` is "N of T with no copy-number change detected at segment resolution; M not assessed (X/Y genes, or no segment covers them)". The evidence pointer lists the neutral symbols. `validation=Validation(validated=False, method="not_applicable")`.
  - `check_gene_homes(genes, findings) -> None`: raises `EvidenceError("damaged", "Changed genes with no place in the report: <symbols>")` when a gain/loss/amplification/deep-deletion gene has an empty `shown_in`, or one naming a finding id that is not in `findings`.
  - `segments_table(profile, baseline, ploidy)` gains `above_ploidy` = total_cn − ploidy (2 decimals).
- `_bundle_for` order: finalise → `place_regions` → `place_genes` → append `other_genes_findings` and `unchanged_genes_finding` → `check_gene_homes` → sensitivity (Task 4).

- [ ] **Step 1: Write the failing tests**

```python
def test_gene_on_called_arm_goes_to_arm(): assert row["shown_in"] == "arm:1p"
def test_gene_in_region_goes_to_region(): assert row["shown_in"].startswith("region:")
def test_gene_on_uncalled_arm_goes_to_other(): assert row["shown_in"] == "genes_other:17"
def test_gene_against_arm_direction_goes_to_other(): ...  # gain on a lost arm
def test_gene_without_arm_row_goes_to_other(): assert row["arm"] == "" and row["shown_in"] == "genes_other:X"  # Review Focus 1
def test_neutral_gene_has_no_home(): assert row["shown_in"] == ""
def test_region_arms_and_calls():  # region crossing the centromere
    assert r["arms"] == "8p;8q" and r["arm_calls"] == "loss;gain"
def test_region_peaks():  # segments at 4,4,6,4,5 copies (lengths equal)
    assert r["base_cn"] == "4.00" and r["peaks"] == "segA:6.00;segB:5.00"
def test_no_peaks_when_flat(): assert r["peaks"] == ""
def test_partial_gene_share():  # gene 90% at 0.00, 10% at 1.00
    assert row["state_share"] == pytest.approx(0.9) and row["other_cn"] == "1.00"
def test_other_genes_finding_per_chromosome(): assert ids == ["genes_other:17"]
def test_unchanged_genes_display():
    assert f.display.startswith("618 of 620 with no copy-number change detected at segment resolution")
def test_check_gene_homes_fails_on_planted_gap():
    with pytest.raises(EvidenceError, match="TP53"): check_gene_homes(genes_with_blank_tp53, findings)
def test_segments_above_ploidy(): assert seg["above_ploidy"] == "2.10"
```

Use small hand-built tables. The spec's numbers (4.00 base; 6.00 and 5.00 peaks; 90%) are the cases.

- [ ] **Step 2: Run them and check they fail** (`pixi run test -q tests/evidence/test_placement.py`).
- [ ] **Step 3: Implement `placement.py` and wire it into `_bundle_for`; `_arm_genes` calls `gene_arm`.**
- [ ] **Step 4: Run** `pixi run test -q tests/evidence tests/test_findings_display.py` → PASS.
- [ ] **Step 5: Commit** — `feat(evidence): place genes and regions; every changed gene has a home`

---

### Task 4: Baseline ranges, not-informative tests and flip points

**Files:**
- Create: `src/onca/evidence/flips.py`
- Modify: `src/onca/evidence/sensitivity.py` (`add_sensitivity` sets `not_informative`, then calls flips)
- Modify: `src/onca/evidence/explain.py` (`_sensitivity_text` / `compact_sensitivity` wording)
- Test: `tests/evidence/test_flips.py` (new)

**Interfaces:**
- Consumes: Task 1 `BaselineRange`, `FlipPoint`, `Sensitivity.not_informative`.
- Produces (in `onca.evidence.flips`):
  - `baseline_range(ploidy: float) -> BaselineRange`: the interval where `round()` gives `round(ploidy)`. For an even baseline b, both ends are inclusive (b−0.5, b+0.5). For an odd baseline, both ends are exclusive.
  - `baseline_breakpoints(ploidy: float, lo: float = 1.0, hi: float = 8.0) -> tuple[list[float], list[float]]`: test points above (ascending) and below (descending) where the baseline changes. Each is the boundary when that boundary already rounds to the new side, otherwise the boundary ± 0.0001.
  - `amplification_breakpoints(cns: Iterable[float], factor: float, ploidy: float, hi: float = 8.0) -> list[float]`: the points `cn / factor + 0.0001` above `ploidy`, ascending, distinct.
  - `add_flip_points(bundle, profile, tools, params) -> EvidenceBundle`:
    - For each finding with `depends_on(f, "ploidy")` (from `sensitivity.py`), it tries the candidates nearest first and re-runs the tool at each candidate ploidy (one run per tool per candidate, cached). The first point where the call changes becomes `above` / `below`, with the new call.
    - Region findings use `_match_region`, and only "not_called" or "split into N regions" count (spec 5.7 item 2). Their candidates are their segments' copy numbers / `gene.amp_factor`, so `below` is always None.
    - Gene amplification: candidate `min_cn / factor + 0.0001`.
    - Baseline calls (arms, aneuploidy score, gene gain/loss/neutral): `baseline_breakpoints`.
    - No change found in 1.0–8.0 → that side is None.
  - In `add_sensitivity`, for a finding where `_uses_baseline(f)` is true, a ploidy grid point with `round(value) == base_baseline` is added to `not_informative`. `not_informative_note = f"baseline stays {b} copies for any ploidy from {range.text()}"`. When every tested point is in `not_informative`, `status = "not_informative"`.
  - `baseline_range` is set on every `_uses_baseline` finding and on `fga` and `wgii`.
- Wording in `compact_sensitivity`: "ploidy test not informative (baseline stays 2 copies for any ploidy from 1.50–2.50)". When the other tested points hold: "…; holds at <points>".

- [ ] **Step 1: Write the failing tests**

```python
def test_baseline_range_half_to_even():  # Review Focus 4
    assert baseline_range(1.90).text() == "1.50–2.50" and baseline_range(1.90).low_inclusive
    r3 = baseline_range(2.59)
    assert (r3.baseline, r3.low_inclusive, r3.high_inclusive) == (3, False, False)
    assert baseline_range(3.5).baseline == 4

def test_flip_point_baseline_boundary_sides():
    above, below = baseline_breakpoints(1.90)
    assert above[0] == pytest.approx(2.5001) and below[0] == pytest.approx(1.4999)
    above, below = baseline_breakpoints(2.59)
    assert above[0] == pytest.approx(3.5) and below[0] == pytest.approx(2.5)

def test_amplification_breakpoint():
    assert amplification_breakpoints([4.0, 6.0, 5.0], 2.0, 1.90) == pytest.approx([2.0001, 2.5001, 3.0001])

def test_region_flip_point_6p_shape():
    # region of segments 4,4,6,4,5 at ploidy 1.90: just above 2.00 it splits into 2 regions
    fp = by_id(bundle, "region:...").flip_point
    assert fp.above == pytest.approx(2.0001) and fp.above_call == "split into 2 regions"
    assert fp.below is None

def test_region_shrink_is_not_a_flip(): ...  # boundary moves, still one region → next candidate
def test_arm_call_not_informative_on_grid():
    f = by_id(bundle, "arm:1p")
    assert "ploidy +0.10 (2.0001)" in f.sensitivity.not_informative
    assert f.sensitivity.not_informative_note == "baseline stays 2 copies for any ploidy from 1.50–2.50"
def test_all_points_not_informative_status():  # aneuploidy score with only ploidy points
def test_flip_none_in_range(): assert fp.above is None
def test_flip_confirmed_by_rerun():  # a candidate where the call does not actually change is skipped
def test_fga_wgii_get_baseline_range(): assert by_id(bundle, "fga").baseline_range.baseline == 2
```

- [ ] **Step 2: Run them and check they fail** (`pixi run test -q tests/evidence/test_flips.py`).
- [ ] **Step 3: Implement `flips.py`, the `add_sensitivity` additions and the wording.**
- [ ] **Step 4: Run** `pixi run test -q tests/evidence tests/test_findings_display.py` → PASS.
- [ ] **Step 5: Commit** — `feat(evidence): flip points, baseline ranges, not-informative ploidy tests`

---

### Task 5: Rendering the new entries

**Files:**
- Modify: `src/onca/findings_display.py` (`region_title`, `_region_entry`, `_arm_entry`, `_genome_group`, `build_findings`, new `_other_genes_entry`)
- Test: `tests/test_findings_display.py`

**Interfaces:**
- Consumes: Task 3 columns and findings; Task 2 `status_text`.
- Produces:
  - `region_title(kind: str, chromosome: str, arms: str = "") -> str`: "chr6 (6p) amplified region"; "chr8 (8p–8q) amplified region" when two arms; no brackets when `arms` is empty.
  - Region entry evidence gains:
    - the copy level: "<base_cn> copies (<base−ploidy:+.2f> above ploidy <ploidy>)", plus "; major M, minor m" from the longest segment at `base_cn` when alleles exist;
    - "on <arm>, which is called <call>" when the region is amplification and that arm's call is not gain (deep deletion: not loss).
  - Peaks line: a new optional `FindingEntry.peaks: str | None`, rendered under the evidence line: "Contains higher segments: 6.00 copies at chr6:36.79–37.43 Mb (seg00059), 5.00 at 47.04–47.72 Mb (seg00061), on a 4.00-copy base." It has no status.
  - `_other_genes_entry(f, bundle) -> tuple[str, FindingEntry]`:
    - Evidence: one clause per arm (or "outside arms"), e.g. "17p (arm not called: 76% lost, between cutoffs): TP53 loss 1.00, MAP2K4 loss 1.00".
    - Genes against the arm: "1p (called loss): ABL2 gain 3.00".
    - Partial genes: "IRF2 deep deletion (partial: 90% of the gene at its lowest level, 0.00; the rest at 1.00)".
    - At most 8 names in the evidence; Detail lists all.
    - Status is per gene state, appended to each clause only when the states are mixed. Otherwise there is one status for the line.
  - Genome group appends the `genes_unchanged` entry last, with the full list in Detail.
  - `build_findings` puts `genes_other:<chr>` entries after the region entries in their chromosome group. A chromosome with only an other-genes entry is a group, not "quiet".
  - Report markdown/HTML (`onca.agent.report._entry_markdown`, `report_template.html`) render `peaks` under the evidence line.

- [ ] **Step 1: Write the failing tests**

```python
def test_region_title_names_arm(): assert region_title("amplification", "6", "6p") == "chr6 (6p) amplified region"
def test_region_title_two_arms(): assert region_title("amplification", "8", "8p;8q") == "chr8 (8p–8q) amplified region"
def test_region_on_opposite_arm_says_so(): assert "on 6q, which is called loss" in entry.evidence
def test_region_copy_level(): assert "4.00 copies (+2.10 above ploidy 1.90); major 3, minor 1" in entry.evidence
def test_region_peaks_line(): assert entry.peaks.startswith("Contains higher segments: 6.00 copies at chr6:")
def test_other_genes_entry_names_tp53(): assert "TP53 loss 1.00" in entry.evidence
def test_other_genes_cap_8(): assert entry.evidence.count(",") <= 8 and all(g in " ".join(entry.detail) for g in genes)
def test_unchanged_entry_last_in_genome_group(): assert view.groups[0].entries[-1].finding_id == "genes_unchanged"
def test_chromosome_with_only_other_genes_not_quiet(): assert "17" not in view.quiet_chromosomes
def test_no_changed_genes_builds_and_renders():  # Review Focus 3
    assert not any(e.finding_id.startswith("genes_other:") for g in view.groups for e in g.entries)
```

- [ ] **Step 2: Run them and check they fail.**
- [ ] **Step 3: Implement.**
- [ ] **Step 4: Run** `pixi run test -q tests/test_findings_display.py tests/agent/test_report.py tests/ui/test_report.py` → PASS.
- [ ] **Step 5: Commit** — `feat(report): regions on their arms, copy levels, peaks, other changed genes`

---

### Task 6: Assumption lines, limits, the render coverage check, deferred minors

**Files:**
- Modify: `src/onca/findings_display.py` (`_conditions`, `assumption_lines`, new `not_informative_line`)
- Modify: `src/onca/agent/report.py` (`report_limits`/`deterministic_caveats` take the bundle; `report_document` runs the coverage check; `claim_links` label fix)
- Modify: the departures test that may self-skip (`tests/evolution/test_display_departures.py::test_departures_value_has_no_brackets` or wherever it lives: `grep -rn test_departures_value_has_no_brackets tests`)
- Test: `tests/test_findings_display.py`, `tests/agent/test_report.py`

**Interfaces:**
- Consumes: Tasks 1–5.
- Produces:
  - `_conditions(changed_at, estimate, flip: FlipPoint | None = None, supplied: bool = False) -> str`: when `flip` has a side, ploidy shifts are worded "just above ploidy <cutoff 2dp>" / "just below ploidy <cutoff 2dp>", where cutoff is the stored point minus or plus 0.0001, rounded to 2 dp. The grid values move to Detail. "Onca's estimate" becomes "your ploidy" when `supplied`. Region groups key on `(kind, changed_at, outcomes, flip.above, flip.below)`.
  - `not_informative_line(bundle) -> AssumptionLine | None`:
    - Text: "Ploidy tests are not informative for arm calls, the aneuploidy score and gene gain/loss here: the baseline stays <b> copies for any ploidy from <range> (FGA and wGII are measured against the same baseline). The nearest ploidy that changes these calls is <x>." `<x>` is the smallest `flip_point.above` and the largest `below` among them, worded "just above A or just below B", or "none between 1.0 and 8.0".
    - `finding_ids` are those findings. It is placed first in the assumption lines.
  - Findings whose status is `not_informative` are no longer listed as "Borderline" or "holds".
  - `report_limits(results, bundle)` adds, once each:
    - spec 5.5's line, when every segment's `total_cn` in the bundle is a whole number;
    - "Ploidy tests move the ploidy with the segments held fixed; they do not re-fit the profile.", when any finding has a flip point.
  - `check_report_genes(doc: ReportDocument, bundle: EvidenceBundle) -> None` in `report.py`: every gene with a non-empty `shown_in` must appear as a whole word in some entry's evidence, peaks or detail text. Otherwise it raises `ReportError("Changed genes missing from the report: <symbols>")`. It is called at the end of `report_document`.
  - `claim_links`: a region link label keeps its gene names when the region is cited before its gene (final-review minor).
  - The departures test fails, with no skip, when its fixture is missing.

- [ ] **Step 1: Write the failing tests**

```python
def test_flip_point_wording(): assert "just above ploidy 2.00" in line.text and "tested at" not in line.text
def test_assumption_line_says_your_ploidy(): assert "your ploidy" in line.text and "Onca's estimate" not in line.text  # Review Focus 2
def test_not_informative_line_first():
    assert lines[0].text.startswith("Ploidy tests are not informative for arm calls")
    assert "from 1.50–2.50" in lines[0].text
def test_not_informative_finding_not_borderline(): ...
def test_whole_number_limit_present(): assert LIMIT in report_limits(results, bundle)
def test_whole_number_limit_absent_for_fractional_cn(): ...
def test_held_fixed_caveat_once(): assert limits.count(HELD_FIXED) == 1
def test_report_gene_coverage_fails_on_dropped_gene():
    with pytest.raises(ReportError, match="TP53"): check_report_genes(doc_without_tp53, bundle)
def test_region_label_keeps_genes_when_cited_first(): ...
```

- [ ] **Step 2: Run them and check they fail.**
- [ ] **Step 3: Implement.**
- [ ] **Step 4: Run** `pixi run test -q tests/test_findings_display.py tests/agent tests/ui tests/evolution` → PASS. Then run the full suite, `pixi run test -q`, and `pixi run lint` → PASS. If the full run is killed for low memory, say so in the task report; don't retry in a loop.
- [ ] **Step 5: Commit** — `feat(report): flip points and not-informative line; whole-number limit; gene coverage at render`

---

### Task 7: Real examples and pre-written expectations

The controller runs this task in WSL. There are no paid calls.

**Files:**
- Create: `docs/validation/report-truthfulness-expectations.md` (written and committed **before** any re-render)
- Modify: `docs/methods-and-changes-log.md`

- [ ] **Step 1: Verify each expectation against the current evidence files first** (`~/onca-data/analyses/PCAWG-liver-eb1792ee-subclonal/evidence`), then write the expectations file. Drop or correct anything the files don't support, and note what changed and why. The liver expectations (spec section 6):
  - TP53, MAP2K4 and NCOR1 (17p), MYC (8q) and BRCA1 each appear with state and copy level;
  - the 6p region shows peaks seg00059 (6.00) and seg00061 (5.00) on a 4.00 base;
  - the 6p region's flip point is just above ploidy 2.00, where it splits into 2 regions;
  - the chr6:63.9 Mb region is titled 6q and says 6q is called loss;
  - IRF2 shows as partial with its share;
  - purity shows "supplied by you";
  - the homozygous-deletion share shows "<0.01%";
  - the not-informative line appears with "1.50–2.50";
  - no changed gene is missing (both coverage checks pass).
- [ ] **Step 2: Commit the expectations file** — `docs(validation): report truthfulness expectations (before re-render)`.
- [ ] **Step 3: Rebuild both bundles from their inputs.**

  ```bash
  wsl bash -lc 'cd /mnt/c/Users/Harry/OneDrive/Desktop/ideas/onca && pixi run onca evidence build ~/onca-data/analyses/<name>/results.json --input ~/onca-data/ui/inputs/<name>/<segments file>'
  ```

  Check the exact flags with `onca evidence build --help`.
- [ ] **Step 4: Re-render each report with its stored model lines.**

  ```bash
  pixi run python scripts/render_report_offline.py ~/onca-data/analyses/<name> ~/onca-data/scratch/truthfulness/<name> --report-json ~/onca-data/analyses/<name>/report.json
  ```

  If the evidence checksum no longer matches the stored report.json, use the script's summary-only mode (no `--report-json`) and record that.
- [ ] **Step 5: Check every expectation and record pass/fail per line in the expectations file.** Then write the demo's expectations (ploidy 2.59: its ploidy tests should be informative and the not-informative line absent) and check them.
- [ ] **Step 6: Methods log entry** (dated 2026-12-11 or the run date): what changed, the three-part status, flip points, coverage checks, and the results.
- [ ] **Step 7: Commit** — `docs: report truthfulness real-data check; methods log`.

---

### After Task 7 (controller with Harry, not a coding task)

1. **Claude Science read** (claude.ai/science via Chrome, Harry signed in): both re-rendered reports plus their evidence folders, with the one question in spec section 6. Verify each finding against the files before acting.
2. **One fix wave** for verified findings. Then the final whole-branch review. Then ask Harry about merging and pushing.
