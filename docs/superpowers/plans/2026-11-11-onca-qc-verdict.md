# Input-Quality (QC) Verdict Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** One deterministic input-quality verdict per analysis (passes / passes with warnings / fails) from five lean checks, attached to findings and shown on every surface, then calibrated on TCGA and frozen after Harry approves the thresholds.

**Architecture:** A pure module `src/onca/qc.py` computes the verdict from the `TumourProfile` plus Onca's own doubling call, reading thresholds from a packaged registry `src/onca/data/qc_checks.json`. The verdict is stored on `AnalysisResults.qc`; `finalise_findings` copies the per-finding warnings onto each `Finding.qc_warnings`; the report, CLI, explain text, figures, browser interface, chat and comparisons read those two fields. A calibration script runs the checks over the TCGA reference cohort before the HUMAN GATE.

**Tech Stack:** Python 3.12, pydantic v2, pytest, ruff, mypy; tests run in WSL with `~/.pixi/bin/pixi run ...` from `/mnt/c/Users/Harry/OneDrive/Desktop/ideas/onca`.

**Spec:** `docs/superpowers/specs/2026-11-11-onca-qc-verdict-design.md` (approved 2026-11-11). Research: `reports/Copy number profile QC methods.md`.

## Global Constraints

- Deterministic code only; no language model decides any status.
- No change to any existing call, default, parameter, validation status or frozen validation check.
- A failed tumour keeps every result visible; nothing is suppressed (Harry, 2026-11-11).
- Check statuses: `passed`, `warning`, `failed`, `not_checked`. Verdict: any failed → `fails`; else any warning → `passes_with_warnings`; else `passes`. `not_checked` never worsens the verdict and is always listed.
- Every verdict display ends with the checks Onca cannot run: "array noise (MAPD), logR/BAF disagreement, contamination, structural-variant support, goodness of fit".
- Thresholds are not user-adjustable in this stage.
- Until the registry has an `approval_commit`, every verdict display says "draft thresholds, awaiting approval".
- Plain English in all user-facing sentences; research-use-only wording unchanged.
- Total segment count alone is never a noise check.
- Analyses saved before this stage (no `qc` field) show "quality checks not run" and are otherwise unchanged.
- Fractional copy numbers are rounded to the nearest whole number before state tests.
- Autosomes only for every check.

## Review Focus

1. Total-copy-number-only input (no alleles, e.g. CNVkit): allele checks must be `not_checked` with the reason, never `passed` and never a crash.
2. No purity supplied: low-purity check `not_checked` ("purity not supplied"), and no deep-deletion purity warning attached.
3. A quiet near-diploid undoubled tumour must not get a doubling-ambiguity warning from the zero/odd-even tests (spec: those run only when Onca calls doubling).
4. A profile whose only homozygous deletions sit at fragile sites (e.g. 20 small HDs inside *WWOX*/*FHIT*/*MACROD2*) must not be flagged noisy by the count rule.
5. Old saved analyses and old comparison files load and display without error and say "quality checks not run".

Each line has its test in the owning task (Tasks 1, 2, 3, 6).

---

### Task 1: Registry, models, roll-up and three simple checks

**Files:**
- Create: `src/onca/qc.py`, `src/onca/data/qc_checks.json`
- Test: `tests/test_qc.py`

**Interfaces:**
- Produces (in `onca.qc`):
  - `QCStatus = Literal["passed", "warning", "failed", "not_checked"]`
  - `QCVerdictLevel = Literal["passes", "passes_with_warnings", "fails"]`
  - `class QCCheck(BaseModel)`: `id: str`, `title: str`, `status: QCStatus`, `value: float | int | None`, `threshold: str`, `sentence: str`, `source: str`, `reason: str | None = None` (why not checked). `extra="forbid"`.
  - `class QCVerdict(BaseModel)`: `verdict: QCVerdictLevel`, `checks: list[QCCheck]`, `not_run: list[str]`, `thresholds_approved: bool`, `registry_version: str`, plus `purity: float | None`, `deep_deletion_purity_note: bool` (purity supplied and ≤ 0.4). `extra="forbid"`.
  - `class QCRegistry(BaseModel)` loaded by `load_qc_registry() -> QCRegistry` (cached), with `version: str`, `approval_commit: str | None`, `checks: dict[str, QCCheckSpec]` where `QCCheckSpec` has `title: str`, `source: str`, `thresholds: dict[str, float]`, and `fragile_sites: dict[str, list[FragileSite]]` keyed by build (`"GRCh37"`, `"GRCh38"`), `FragileSite(gene: str, chromosome: str, start: int, end: int)`.
  - `roll_up(checks: Sequence[QCCheck]) -> QCVerdictLevel`
  - `assess_quality(profile: TumourProfile, wgd_call: bool | None) -> QCVerdict` (this task fills three checks; Task 2 adds two).
  - `NOT_RUN: tuple[str, ...]` = the five checks Onca cannot run (Global Constraints wording).

Registry ids and draft thresholds (values copied from the spec, all subject to the Task 7 gate):
- `impossible_fit`: `hd_largest_mb: 20`, `hd_total_mb: 40`, `arm_hd_fraction: 0.5`, `ploidy_tolerance: 0.5`. Source: ASCAT TCGA release "Wrong fit"/"HD size"; PCAWG; tolerance and arm fraction Onca rules of thumb.
- `noisy_profile`: `hd_count: 16` (placeholder until calibration), `fail_multiple: 3`, `hd_total_mb: 25`.
- `doubling_ambiguity`: `zero_allele_fraction: 0.02`, `odd_even_fraction: 0.05`, `purple_autosomes: 10`, `purple_major: 1.5`.
- `low_purity`: `warn_below: 0.2`, `deep_deletion_note_at_or_below: 0.4`.
- `near_normal`: `diploid_fraction: 0.97`.
- Fragile sites: *FHIT*, *WWOX*, *MACROD2*, *PARK2* (*PRKN*), *PTPRD*, *DMD* gene spans for both builds (GENCODE coordinates; Onca's panel annotation may be used to look them up when writing the file). `approval_commit: null`.

- [ ] **Step 1: Write the failing tests** in `tests/test_qc.py`:

```python
def test_roll_up_worst_wins():
    assert roll_up([chk("passed"), chk("not_checked")]) == "passes"
    assert roll_up([chk("passed"), chk("warning")]) == "passes_with_warnings"
    assert roll_up([chk("warning"), chk("failed"), chk("not_checked")]) == "fails"

def test_registry_loads_with_draft_values():
    r = load_qc_registry()
    assert r.approval_commit is None
    assert r.checks["noisy_profile"].thresholds["hd_total_mb"] == 25
    assert {f.gene for f in r.fragile_sites["GRCh38"]} >= {"FHIT", "WWOX", "MACROD2"}

def test_low_purity_statuses():
    assert check(assess_quality(profile(purity=0.15), None), "low_purity").status == "warning"
    v = assess_quality(profile(purity=0.35), None)
    assert check(v, "low_purity").status == "passed" and v.deep_deletion_purity_note
    v = assess_quality(profile(purity=None), None)
    assert check(v, "low_purity").status == "not_checked"
    assert check(v, "low_purity").reason == "purity not supplied"
    assert not v.deep_deletion_purity_note

def test_near_normal_flags_flat_profile():
    assert check(assess_quality(uniform_profile(1, 1), None), "near_normal").status == "warning"
    assert check(assess_quality(busy_profile(), None), "near_normal").status == "passed"

def test_impossible_fit_rules():
    # modal autosomal major copy number 0
    assert check(assess_quality(uniform_profile(0, 0), None), "impossible_fit").status == "failed"
    # one 21 Mb homozygous deletion on an otherwise 1+1 genome
    assert check(assess_quality(with_hd(21_000_000), None), "impossible_fit").status == "failed"
    # supplied ploidy 3.0 vs segment ploidy ~2.0
    assert check(assess_quality(profile(ploidy=3.0), None), "impossible_fit").status == "failed"
    assert check(assess_quality(busy_profile(), None), "impossible_fit").status == "passed"

def test_verdict_lists_not_run_and_draft_flag():
    v = assess_quality(busy_profile(), None)
    assert v.not_run == list(NOT_RUN) and v.thresholds_approved is False
```

`chk`, `check`, `profile`, `with_hd` are small local helpers built on `tests/helpers.py` (`make_profile`, `uniform_profile`, `busy_profile`). `with_hd(n)` = `uniform_profile(1, 1)` with one 0+0 segment of `n` bp inserted on chromosome 2.

- [ ] **Step 2: Run** `~/.pixi/bin/pixi run pytest tests/test_qc.py -q` — expected: FAIL (module missing).
- [ ] **Step 3: Implement** the models, registry loader, `roll_up`, and in `assess_quality` the checks `impossible_fit`, `low_purity`, `near_normal`. Definitions:
  - Homozygous deletion (HD) segment: autosomal, `round(total_cn) == 0`.
  - `impossible_fit` failed when any of: length-weighted mode of `round(major_cn)` over allele-known autosomal length is 0 (allele-free input: skip this part only); largest HD ≥ `hd_largest_mb`; total HD ≥ `hd_total_mb`; HD length on any Taylor arm (`onca.annotation.arms(profile.build)`) ≥ `arm_hd_fraction` of that arm; `profile.ploidy` supplied and `abs(profile.ploidy - segment_weighted_ploidy(autosomal_segments(profile))) > ploidy_tolerance`. `value` = the first rule's measured value; `sentence` names which rule fired.
  - `near_normal` warning when ≥ `diploid_fraction` of allele-known autosomal length is 1+1 after rounding; allele-free input uses rounded total CN 2 instead and says so in the sentence.
  - `low_purity` as tested; sentence for the 0.2–0.4 band: "Deep deletions may be missed at this purity."
- [ ] **Step 4: Run** the tests — expected: PASS.
- [ ] **Step 5: Commit** `feat(qc): verdict models, registry and first three checks`.

### Task 2: Noisy-profile and doubling-ambiguity checks

**Files:**
- Modify: `src/onca/qc.py`
- Test: `tests/test_qc.py`

**Interfaces:**
- Consumes: Task 1 models and registry.
- Produces: `hd_summary(profile: TumourProfile) -> HDSummary` with `count: int` (all HD segments), `count_non_fragile: int`, `total_bp: int`, `largest_bp: int` (also used by Task 7); `assess_quality` now returns all five checks in the order `impossible_fit, noisy_profile, doubling_ambiguity, low_purity, near_normal`.

Rules (from the spec, including Claude's calls after the builder check):
- `noisy_profile`: warning when `count_non_fragile ≥ hd_count` or `total_bp > hd_total_mb` Mb; failed when `count_non_fragile ≥ fail_multiple × hd_count`. An HD segment is "at a fragile site" when it overlaps any registry fragile-site span for the profile's build. Platform rule by `profile.source_format`: `ascat`, `gdc_ascat` → count rule as is; `purple`, `generic`, `synthetic` → count rule runs and the sentence adds "(count cut-off calibrated on SNP6 arrays)"; `facets`, `cnvkit` → count rule `not_checked`, reason "input may be targeted; the count cut-off needs genome-wide segments", while the 25 Mb rule still runs.
- `doubling_ambiguity` (allele-free input → `not_checked`, reason "input has no allele-specific copy number"):
  - (a) only when `wgd_call is True`: warning if the share of allele-known autosomal length with an allele at 0 is ≤ `zero_allele_fraction`, or the share with one odd and one even allele is ≤ `odd_even_fraction` (rounded alleles).
  - (b) every profile with alleles: warning if these three disagree — `wgd_call`; PURPLE rule (more than `purple_autosomes` autosomes whose length-weighted mean major copy number > `purple_major`); modal rule (length-weighted mode of rounded major ≥ 2). When `wgd_call is None`, (b) compares the other two only.
  - The sentence always adds: "Onca cannot detect an undoubled call that should be doubled."

- [ ] **Step 1: Write the failing tests:**

```python
def test_noisy_count_warns_then_fails():
    cut = int(load_qc_registry().checks["noisy_profile"].thresholds["hd_count"])
    assert check(assess_quality(many_hds(cut), None), "noisy_profile").status == "warning"
    assert check(assess_quality(many_hds(3 * cut), None), "noisy_profile").status == "failed"
    assert check(assess_quality(many_hds(cut - 1), None), "noisy_profile").status == "passed"

def test_fragile_site_hds_do_not_count():  # Review Focus 4
    v = assess_quality(fragile_hds(20), None)
    assert check(v, "noisy_profile").status == "passed"
    assert hd_summary(fragile_hds(20)).count == 20

def test_noisy_total_length_rule():
    assert check(assess_quality(many_hds(3, size=9_000_000), None), "noisy_profile").status == "warning"

def test_count_rule_not_checked_for_possibly_targeted_input():
    c = check(assess_quality(many_hds(60, source_format="cnvkit"), None), "noisy_profile")
    assert c.status == "not_checked" and "targeted" in (c.reason or "")

def test_quiet_undoubled_tumour_not_ambiguous():  # Review Focus 3
    assert check(assess_quality(uniform_profile(1, 1), False), "doubling_ambiguity").status == "passed"

def test_all_even_doubled_profile_is_ambiguous():
    assert check(assess_quality(uniform_profile(2, 2), True), "doubling_ambiguity").status == "warning"

def test_rules_disagree_is_ambiguous():
    # Onca says yes but the modal and PURPLE rules say no
    assert check(assess_quality(uniform_profile(1, 1), True), "doubling_ambiguity").status == "warning"

def test_allele_free_input_not_checked():  # Review Focus 1
    v = assess_quality(total_only_profile(), None)
    assert check(v, "doubling_ambiguity").status == "not_checked"
    assert check(v, "near_normal").status in ("passed", "warning")
```

Tests that need a failing count use `3 * noisy_cut()`, where `noisy_cut()` reads `hd_count` from the registry, so they survive the Task 8 freeze. `many_hds(n, size=50_000, source_format="ascat")` = 1+1 genome with `n` 0+0 segments of `size` bp spread across autosomes outside fragile sites; `fragile_hds(n)` puts `n` small HDs inside the GRCh38 *WWOX*, *FHIT* and *MACROD2* spans; `total_only_profile()` = `busy_profile()` with alleles removed.

- [ ] **Step 2: Run** — expected: FAIL.
- [ ] **Step 3: Implement** `hd_summary` and the two checks as specified.
- [ ] **Step 4: Run** `pixi run pytest tests/test_qc.py -q` — expected: PASS.
- [ ] **Step 5: Commit** `feat(qc): noisy-profile and doubling-ambiguity checks`.

### Task 3: Store the verdict and attach per-finding warnings

**Files:**
- Modify: `src/onca/results.py` (`AnalysisResults`), `src/onca/evidence/model.py` (`Finding`), `src/onca/evidence/build.py` (`run_analysis_with_evidence`, `finalise_findings`), `src/onca/qc.py`, `docs/contracts/results.schema.json` (regenerate with `pixi run schema`)
- Test: `tests/test_qc_analysis.py`

**Interfaces:**
- Consumes: `assess_quality`, `QCVerdict`.
- Produces:
  - `AnalysisResults.qc: QCVerdict | None = None` (description: "Input-quality verdict; None for analyses made before quality checks existed").
  - `Finding.qc_warnings: list[str] = []`.
  - `finding_warnings(verdict: QCVerdict | None, finding: Finding) -> list[str]` in `onca.qc`. Mapping (one plain sentence per non-passed check, de-duplicated): `impossible_fit` failed → every finding; `noisy_profile` warning/failed → findings of tools `ploidy`, `aneuploidy`, `wgii`, `cin_signatures`, every `region:` finding and every gene finding whose call is `deep_deletion`; `doubling_ambiguity` warning → finding `wgd` and findings of tools `ploidy` and `aneuploidy`; `low_purity` warning, or `deep_deletion_purity_note` → every `region:` deep-deletion finding and gene findings with call `deep_deletion`; `near_normal` warning → every finding ("absence of changes is not informative for this profile").
  - `QUALITY_NOT_RUN_TEXT = "quality checks not run"` for `qc is None`.
- `wgd_call` passed to `assess_quality` = `tool_results["wgd"].data["wgd"]` when that tool ran OK, else `None`.

- [ ] **Step 1: Write the failing tests:**

```python
def test_analysis_carries_verdict_and_finding_warnings():
    results, bundle = run_analysis_with_evidence(many_hds(3 * noisy_cut()), default_tools(), sensitivity=False)
    assert results.qc is not None and results.qc.verdict == "fails"
    wgii = next(f for f in bundle.findings if f.tool == "wgii")
    assert any("noisy" in w for w in wgii.qc_warnings)

def test_clean_profile_has_no_warnings():
    results, bundle = run_analysis_with_evidence(busy_profile(purity=0.7), default_tools(), sensitivity=False)
    assert results.qc.verdict in ("passes", "passes_with_warnings")
    assert all(not f.qc_warnings for f in bundle.findings if results.qc.verdict == "passes")

def test_old_results_without_qc_load():  # Review Focus 5
    data = json.loads(old_results_json())  # a committed pre-QC results.json fixture without "qc"
    r = AnalysisResults.model_validate(data)
    assert r.qc is None and finding_warnings(r.qc, any_finding()) == []
```

Also run the existing `tests/test_results_contract.py` after regenerating the schema.

- [ ] **Step 2: Run** — expected: FAIL.
- [ ] **Step 3: Implement**; regenerate the schema with `~/.pixi/bin/pixi run schema`.
- [ ] **Step 4: Run** `pixi run pytest tests/test_qc_analysis.py tests/test_results_contract.py tests/evidence -q` — expected: PASS. Existing tests that compare full results or bundles byte-for-byte may need the new fields added to their expected values; the existing values must not change otherwise.
- [ ] **Step 5: Commit** `feat(qc): store verdict on results and warnings on findings`.

### Task 4: Report, CLI, explain text and figures

**Files:**
- Modify: `src/onca/agent/report.py` (`render_markdown`, `deterministic_caveats`), `src/onca/cli.py` (analyse output), `src/onca/evidence/explain.py` (per-finding lines), `src/onca/figures/data.py` (figure notes), `src/onca/qc.py`
- Test: `tests/test_qc_display.py`

**Interfaces:**
- Consumes: `AnalysisResults.qc`, `Finding.qc_warnings`.
- Produces in `onca.qc`: `verdict_line(verdict: QCVerdict | None) -> str` (e.g. "Input quality: fails — noisy profile (52 homozygous deletions outside fragile sites; fails at 48 or more)"; for `None` → "Input quality: quality checks not run"); `check_table_markdown(verdict: QCVerdict) -> list[str]` (one row per check: check, status, value, threshold, sentence) and `not_run_line() -> str`. Every verdict string carries "draft thresholds, awaiting approval" while `thresholds_approved` is False. A `fails` verdict line adds: "Results are shown but are not reliable for instability or evolution conclusions."

- [ ] **Step 1: Write the failing tests:** the rendered report markdown has an "## Input quality" section directly after the header block, containing `verdict_line`, the check table and `not_run_line`; a failing fixture's report contains "not reliable for instability or evolution conclusions"; `onca analyse` CLI output (existing CLI test pattern in `tests/test_cli.py`) prints the verdict line; an explain line for a finding with `qc_warnings` shows each warning; figure notes for a failing fixture include the verdict line; a pre-QC results fixture renders "quality checks not run" in each surface.
- [ ] **Step 2: Run** — expected: FAIL.
- [ ] **Step 3: Implement.** `deterministic_caveats` adds `verdict_line` plus each non-passed check sentence, so the report's grounding accepts them.
- [ ] **Step 4: Run** `pixi run pytest tests/test_qc_display.py tests/agent tests/figures tests/test_cli.py -q` — expected: PASS.
- [ ] **Step 5: Commit** `feat(qc): show the verdict in report, CLI, explain text and figures`.

### Task 5: Browser badge and chat

**Files:**
- Modify: `src/onca/ui/views.py` (`AnalysisView`, `analysis_view`, library rows), the analysis and library templates under `src/onca/ui/templates/`, `src/onca/agent/summaries.py` (`build_summary`), `src/onca/agent/chat.py` (system prompt text)
- Test: `tests/ui/test_qc_badge.py`, `tests/agent/test_qc_chat.py`

**Interfaces:**
- Consumes: `verdict_line`, `AnalysisResults.qc`, `Finding.qc_warnings`.
- Produces: `AnalysisView.quality: str` (the verdict line) and `AnalysisView.quality_level: QCVerdictLevel | None`; a badge per library row with text "passes" / "passes with warnings" / "fails" / "not checked"; finding rows gain a "quality warning" badge when `qc_warnings` is non-empty. In the chat summary, each check's measured value is a citable `Value` with id `qc.<check_id>` (validated=False, descriptive=True), and the summary carries `quality: list[str]` = verdict line + non-passed sentences; the system prompt tells the model to mention the verdict when an answer relies on an affected finding.

- [ ] **Step 1: Write the failing tests:** analysis page HTML for a failing fixture contains the badge text "fails" and the verdict line; a pre-QC analysis shows "not checked"; `build_summary` on a failing fixture returns `qc.noisy_profile` among values and the quality lines; the chat system prompt contains the new instruction (string check).
- [ ] **Step 2: Run** — expected: FAIL.
- [ ] **Step 3: Implement.** Keep the existing egress and grounding rules: quality lines contain no sample label.
- [ ] **Step 4: Run** `pixi run pytest tests/ui tests/agent -q` — expected: PASS.
- [ ] **Step 5: Commit** `feat(qc): verdict badge in the browser and verdict in chat`.

### Task 6: Comparisons carry the worse verdict

**Files:**
- Modify: `src/onca/compare/model.py` (`Pair`), `src/onca/compare/match.py` (`compare_pair`), `src/onca/compare/output.py` (`_pair_text`), `src/onca/agent/compare_chat.py`, `src/onca/qc.py`
- Test: `tests/compare/test_qc_pairs.py`

**Interfaces:**
- Produces: `worse_verdict(a: QCVerdict | None, b: QCVerdict | None) -> QCVerdictLevel | None` in `onca.qc` (order fails > passes_with_warnings > passes; `None` when either is `None`); `Pair.quality: str = ""` — e.g. "Input quality for this pair: fails (A: passes; B: fails)"; for a missing verdict: "quality checks not run for B".

- [ ] **Step 1: Write the failing tests:** pass + fail → pair says fails with both shown; pass + pass → passes; one pre-QC tumour → mentions "quality checks not run" and does not crash (Review Focus 5); an old `comparison.json` without `quality` still loads; comparison chat summary includes the pair quality line.
- [ ] **Step 2: Run** — expected: FAIL.
- [ ] **Step 3: Implement.**
- [ ] **Step 4: Run** `pixi run pytest tests/compare tests/agent -q` — expected: PASS.
- [ ] **Step 5: Commit** `feat(qc): comparisons carry the worse verdict of each pair`.

### Task 7: Calibrate on TCGA and draft the threshold registry — HUMAN GATE

**Files:**
- Create: `scripts/validation/qc_calibration.py`, `docs/validation/qc-checks.md`
- Test: `tests/test_qc_calibration_script.py` (small synthetic raw folder, no real data)

**Interfaces:**
- Consumes: `assess_quality`, `hd_summary`, the raw ASCAT TCGA folder (`scripts/validation/_common.raw_dir()`; `summary.tsv` + `segments/<name>.segments.txt`, loaded the same way as `scripts/validation/onca_regions.py`, QC == "Pass" rows only), Onca's doubling call from `WgdTool`.
- Produces: `~/onca-data/validation/qc_calibration.tsv` (per tumour: case, cancer type, every check status and value, `hd_count`, `hd_count_non_fragile`, `hd_total_bp`, verdict) and `qc_calibration_summary.json` (flag rate per check overall and by cancer type; quantiles of `hd_count_non_fragile` at 0.5/0.9/0.95/0.98/0.99/0.995/0.999; flag rate of the noisy check at candidate cut-offs 10–30; status of the five outliers TCGA-AG-A02G, TCGA-AA-A01K, TCGA-AG-A01J, TCGA-AG-A02X, TCGA-AA-A029).

- [ ] **Step 1: Write the failing test** for the script on a two-tumour synthetic raw folder (one clean, one with 60 HDs): TSV has two rows, the noisy one `fails`, summary JSON has the quantile keys.
- [ ] **Step 2: Run** — expected: FAIL. **Step 3: Implement.** **Step 4: Run** — expected: PASS. **Step 5: Commit** `feat(validation): QC calibration script`.
- [ ] **Step 6: Run on real data:** `pixi run python scripts/validation/qc_calibration.py`. Record row counts.
- [ ] **Step 7: Choose the proposed count cut-off** by the spec's rule: the smallest whole number that is above Cheng 2017's per-tumour maximum (11) and at or above the cohort 99th percentile of `hd_count_non_fragile`; report the resulting noisy flag rate (expected ≤ about 2%) and confirm the five outliers fail at 3 × the cut-off. Do not tune towards a flag rate.
- [ ] **Step 8: Write `docs/validation/qc-checks.md`:** every check, rule, draft threshold, source, and calibration results (flag rates overall and by cancer type, the quantiles, the five outliers), plus a plain-English summary for Harry. Optional, reported only: overlap with Steele 2022's exclusion list if obtainable; whether flagged tumours have lower focal-region F1 (use the per-tumour table from `scripts/validation/region_failure_causes.py`).
- [ ] **Step 9: Commit** `docs(validation): QC thresholds and TCGA calibration for approval`.
- [ ] **Step 10: HUMAN GATE — STOP.** Harry approves the threshold list (including the drafted rules of thumb) and the proposed count cut-off. Nothing in Task 8 starts before his approval.

### Task 8: Freeze, record, finish

**Files:**
- Modify: `src/onca/data/qc_checks.json` (approved `hd_count`, `approval_commit`), `docs/validation/qc-checks.md`, `docs/methods-and-changes-log.md`
- Test: `tests/test_qc.py`

- [ ] **Step 1: Write the failing test** `test_registry_approved`: `load_qc_registry().approval_commit` is a 7+ character hex string and `thresholds_approved` is True on a fresh verdict; displays no longer contain "draft thresholds".
- [ ] **Step 2: Run** — expected: FAIL. **Step 3:** set the approved values; record the approval commit (approval commit first, then the commit that writes its hash, as in earlier stages). **Step 4: Run** — expected: PASS.
- [ ] **Step 5:** Re-run the calibration script with the frozen cut-off; append the final flag rates to `qc-checks.md`.
- [ ] **Step 6:** Methods-log entry for the day; full suite `pixi run test`, `pixi run ruff check .`, `pixi run ruff format --check src tests scripts`, `pixi run typecheck` — all green.
- [ ] **Step 7: Commit** `feat(qc): thresholds approved and frozen`.
