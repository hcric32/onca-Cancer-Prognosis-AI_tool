# Known-biology validation (sub-project 6, stage 1) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Register known-biology checks with published pass marks, run them on a fresh TCGA rebuild, and show every result — pass or fail — wherever the output appears, under a strict "validated only if every check passes" rule.

**Architecture:** Checks are data (`src/onca/data/known_biology_checks.json`) evaluated by pure functions in `src/onca/known_biology.py` over the long-format reference table (`case, cancer_type, feature, value`). A reference test runs them; a recording script writes outcomes into `validation_status.json`, whose loader enforces the strict rule. Existing status consumers (evidence, report, chat, UI) read the outcomes.

**Tech Stack:** Python 3.12, pydantic, pandas, scipy, pytest (`-m reference`), Typer CLI, R (CINSignatureQuantification) for CIN. All commands run in WSL from `/mnt/c/Users/Harry/OneDrive/Desktop/ideas/onca` with `~/.pixi/bin/pixi run …`.

**Spec:** `docs/superpowers/specs/2026-11-03-onca-known-biology-validation-design.md`

## Global Constraints

- Pass marks come from published figures, with full citation, recorded **before** any check runs; frozen once Harry approves (spec §6.2–6.3). Never changed after results are seen.
- Strict rule: an output is "validated" only when every registered check on it passes, caller concordance and known biology alike (spec §6.5).
- Nothing hidden: failures shown wherever the output appears; status words are exactly *passed*, *failed*, *not checked* (spec §6.5).
- No overclaiming: wording says "reproduces published TCGA biology on TCGA", never "accurate on your tumour"; nothing implies clinical use (spec §5).
- Patient/genomic data and third-party files are never committed; only cited published values go in the repo.
- User-visible text added to chat must be fixed Onca-written text (grounding and egress rules in `src/onca/agent/grounding.py`, `egress.py`); never echo user labels or paths.
- Replaced pass marks keep history: old entry stays with `superseded_by` set (spec §6.6).
- Full suite stays green (`pixi run test`), ruff + mypy clean.

## Review Focus

1. **A check whose group has too few tumours** (e.g. a rare cancer type with n < 30): expect the outcome to be *not checked* with the reason, never a pass or a fail on noise — test in Task 1.
2. **A known-biology failure on an output validated today** (e.g. ploidy): the loader must refuse a status file that says `validated: true` with a failed outcome, so the strict rule can't be bypassed by hand-editing — test in Task 3.
3. **A failure scoped to one gene/cancer type while the user's tumour has a different cancer type or none:** the failure is still shown on that gene's call, stating the cancer type where it failed — test in Task 4.
4. **Superseded checks:** a check with `superseded_by` set is not evaluated and does not count towards the strict rule, but stays in the file — test in Task 1.
5. **Stale reference values:** running checks against a store whose manifest has no `git_commit` (the 2026-10-01 build) must skip with a message to rebuild, so old-code results can't be recorded — test in Task 6.

---

### Task 1: Check registry and evaluators

**Files:**
- Create: `src/onca/known_biology.py`
- Create: `src/onca/data/known_biology_checks.json` (contents: `[]`)
- Test: `tests/test_known_biology.py`

**Interfaces:**
- Produces:
  - `class Citation(BaseModel)`: `authors: str, year: int, journal: str, doi: str, location: str` (table/figure), `published_value: str`, `cohort: str`.
  - `class Event(BaseModel)`: `op: Literal["eq", "ge", "le", "present"]`, `value: float | None = None`. A case has the event if it has a row for the feature satisfying the op (`present`: any row).
  - `class KnownBiologyCheck(BaseModel)` (`extra="forbid"`): `id: str`, `output: str` (status key, e.g. `"gene_cn"`, `"wgd"`, `"cin_signatures"`), `statement: str` (plain-language, Onca-written), `dataset: Literal["reference", "cin_unrounded"]`, `kind: Literal["frequency", "enrichment", "rank_correlation"]`, `feature: str`, `event: Event | None` (required for frequency; enrichment uses it if set, else compares continuous values), `gene: str | None`, `arm: str | None`, `cancer_type: str | None`, `compare_to: list[str] | None` (enrichment comparison cancer types; `["REST"]` = all other types), `expected_low: float | None`, `expected_high: float | None`, `expected_per_type: dict[str, float] | None`, `alpha: float | None`, `min_rho: float | None`, `min_n: int = 30`, `citation: Citation`, `derivation: str`, `registered: str` (ISO date), `superseded_by: str | None = None`.
  - `class CheckOutcome(BaseModel)`: `id, output, statement: str`, `gene, arm, cancer_type: str | None`, `status: Literal["passed", "failed", "not checked"]`, `observed: str`, `expected: str`, `statistic: str`, `n: int`, `reason: str | None`, `run_date: str`, `onca_version: str`.
  - `load_checks(path: Path | None = None) -> list[KnownBiologyCheck]` (default: packaged data file; validates ids unique and `superseded_by` points to an existing id).
  - `active_checks(checks) -> list[KnownBiologyCheck]` (drops superseded).
  - `evaluate(check: KnownBiologyCheck, values: pd.DataFrame, run_date: str) -> CheckOutcome`.

- [ ] **Step 1: Write failing tests** using a synthetic long-format frame (helper `_frame(rows)`), covering:
  - `test_frequency_pass`: 100 BRCA cases, 13 with `gene_cn.state.ERBB2 == 2`, check `expected_low=0.08, expected_high=0.18` → `status == "passed"`, `observed == "0.130 (13/100)"`, `n == 100`.
  - `test_frequency_fail`: same frame, `expected_low=0.20, expected_high=0.30` → `"failed"`.
  - `test_frequency_denominator_is_all_cases_of_type`: cases with no row for the feature count in the denominator (regions features only have rows where a region exists).
  - `test_enrichment_binary_fisher`: GBM 40/100 with `gene_cn.state.CDKN2A == -2` vs REST 5/200, `alpha=0.01` → passed; reversed → failed.
  - `test_enrichment_continuous_mannwhitney`: `wgii.wgii` higher in OV than THCA, one-sided, `alpha=0.01` → passed.
  - `test_rank_correlation`: per-type event rates vs `expected_per_type` for 6 types, `min_rho=0.6` → passed when order matches, failed when reversed; `statistic` starts `"Spearman rho="`.
  - `test_too_few_cases_not_checked`: group n=12 with `min_n=30` → `status == "not checked"`, `reason` mentions `12 < 30`.
  - `test_superseded_not_active` and `test_load_rejects_dangling_superseded_by` / `test_load_rejects_duplicate_ids`.

- [ ] **Step 2: Run** `~/.pixi/bin/pixi run pytest tests/test_known_biology.py -v` — expect FAIL (module missing).

- [ ] **Step 3: Implement** in `src/onca/known_biology.py`. Frequency: rate = cases-with-event / distinct cases of `cancer_type` in `values`; pass iff `expected_low <= rate <= expected_high`. Enrichment: one-sided `scipy.stats.fisher_exact(alternative="greater")` when `event` set, else `mannwhitneyu(alternative="greater")` on per-case values; pass iff `p < alpha`. Rank correlation: per-type rate (or median if no event) for types in `expected_per_type` that meet `min_n`; Spearman vs expected; pass iff `rho >= min_rho`; `not checked` if fewer than 4 types qualify. Formats: rates to 3 dp with counts, p as `p=1.2e-05`.

- [ ] **Step 4: Run** the tests — expect PASS. Also `pixi run ruff check src tests` and `pixi run mypy src`.

- [ ] **Step 5: Commit** `feat(validation): known-biology check registry and evaluators`.

### Task 2: Reference build records focal regions and code version

**Files:**
- Modify: `src/onca/reference/build.py` (gene_cn block, ~line 147; manifest write ~line 205)
- Modify: `src/onca/reference/manifest.py`
- Test: `tests/test_reference_build.py`

**Interfaces:**
- Produces: features `regions.amplification.<GENE>` and `regions.deep_deletion.<GENE>`, one row per (case, panel gene inside a region of that type), value = region length in bp (`end - start`). `ReferenceManifest.git_commit: str | None = None` (from `git rev-parse HEAD`, `None` if git unavailable; append `-dirty` when the tree has uncommitted changes).
- Consumes: `GeneCnTool` result's `evidence.regions` (each row has `type`, `start`, `end`, `genes`).

- [ ] **Step 1: Write failing tests** in `tests/test_reference_build.py` reusing its existing small-cohort fixture: `test_build_writes_region_features` (a fixture case with an amplified segment over a panel gene yields `regions.amplification.<that gene>` with the segment length) and `test_manifest_records_git_commit` (monkeypatch the commit helper to return `"abc123"` → manifest has `git_commit == "abc123"`).
- [ ] **Step 2: Run** them — expect FAIL.
- [ ] **Step 3: Implement**: emit the region rows next to the gene-state rows; add `_git_commit() -> str | None` in `build.py` using `subprocess.run(["git", "rev-parse", "HEAD"], cwd=<repo of onca package>)` and `git status --porcelain`.
- [ ] **Step 4: Run** `pixi run pytest tests/test_reference_build.py tests/test_reference_store.py -v` — PASS. Confirm the new features are not in `COMPARABLE_SCALARS`/`COMPARABLE_PREFIXES` (`store.py`), so percentiles are unchanged.
- [ ] **Step 5: Commit** `feat(reference): record focal regions and git commit in reference builds`.

### Task 3: Strict validation status with check outcomes

**Files:**
- Modify: `src/onca/validation_status.py`
- Test: `tests/test_validation_status.py`

**Interfaces:**
- Consumes: `CheckOutcome` (Task 1).
- Produces:
  - `FeatureStatus.known_biology: list[CheckOutcome] = []`.
  - Loader rule: raise `ValueError` naming the key if `validated` is true while any `known_biology` outcome has `status == "failed"`. (`not checked` does not fail, but does not count as passed either.)
  - `failed_checks(key: str, *, gene: str | None = None, arm: str | None = None) -> list[CheckOutcome]` — failed outcomes for the tool key (and, if `key` is a feature key, its tool); when `gene`/`arm` given, only outcomes scoped to that gene/arm.
  - `known_biology_line(key: str) -> str | None` — `None` if no outcomes; else exactly `"Known-biology checks: {p} of {t} passed"` plus `"; {f} failed: {statement} ({cancer_type})"` joined by `"; "` for each failure, plus `"; {c} not checked"` when any. `t` counts passed + failed only.
  - `FAILED_CHECK_NOTE = " This result failed a known-biology check (see docs/validation/known-biology-checks.md)."`

- [ ] **Step 1: Write failing tests**: `test_loader_rejects_validated_with_failed_check` (write a temp status JSON, point the loader at it via a `path` parameter added to `_load`/`load_validation_status`), `test_failed_checks_scoped_by_gene`, `test_known_biology_line_wording` (exact strings above, including the all-pass case `"Known-biology checks: 3 of 3 passed"`), `test_shipped_status_file_obeys_strict_rule` (loads the packaged file).
- [ ] **Step 2: Run** — FAIL.
- [ ] **Step 3: Implement.** Keep `@cache` on the default-path load.
- [ ] **Step 4: Run** `pixi run pytest tests/test_validation_status.py -v` — PASS.
- [ ] **Step 5: Commit** `feat(validation): strict status rule and known-biology outcomes`.

### Task 4: Show outcomes everywhere the output appears

**Files:**
- Modify: `src/onca/evidence/model.py` (`Validation`), `src/onca/evidence/build.py` (`_label`, `finalise_findings`)
- Modify: `src/onca/agent/report.py` (`deterministic_caveats`), `src/onca/agent/summaries.py` (where tool status reaches chat)
- Modify: `src/onca/ui/views.py` (badges ~line 173 and finding rows)
- Regenerate: results schema via `scripts/write_results_schema.py`
- Test: `tests/evidence/…`, `tests/agent/test_report.py`, `tests/agent/test_summaries.py`, `tests/test_browser.py` (or the UI view tests that cover `views.py`)

**Interfaces:**
- Consumes: `failed_checks`, `known_biology_line`, `FAILED_CHECK_NOTE` (Task 3).
- Produces: `Validation.failed_checks: list[str] = []` — statements (with cancer type in brackets) of failed checks scoped to that finding's gene/arm, or tool-wide failures for tool-level findings.

- [ ] **Step 1: Write failing tests** with a monkeypatched status containing one failed gene-scoped outcome (`gene="ERBB2", cancer_type="BRCA"`) for `gene_cn`:
  - evidence: the ERBB2 finding has `validation.failed_checks == ["ERBB2 amplification frequency in BRCA (BRCA)"]`-style entry and `validated is False`; a CDKN2A finding has `failed_checks == []`; holds when the analysed tumour's cancer type is `None` or `"LUAD"`.
  - report: `deterministic_caveats` includes the tool's `known_biology_line` for every tool with outcomes, pass or fail.
  - chat: the summary the model sees for `gene_cn` carries the same fixed line (assert via the existing summaries test helpers).
  - UI: the ERBB2 row/key number carries badge `"failed known-biology check"`; a tool with only passed outcomes shows no such badge.
- [ ] **Step 2: Run** them — FAIL.
- [ ] **Step 3: Implement.** In `_label`, apply `mark_unvalidated(result, FAILED_CHECK_NOTE)` when `failed_checks(tool.name)` is non-empty (the strict rule normally already makes the tool not validated; this keeps the specific note). Add the line to report caveats and chat summaries. Regenerate the schema and update its contract test if it pins fields.
- [ ] **Step 4: Run** the full suite `pixi run test` — PASS; ruff + mypy clean.
- [ ] **Step 5: Commit** `feat(validation): show known-biology outcomes in evidence, report, chat and UI`.

### Task 5: Draft the check list — STOP for Harry's approval

**Files:**
- Create: `docs/validation/known-biology-checks.md` (registration + empty results log)
- Modify: `src/onca/data/known_biology_checks.json`

- [ ] **Step 1: Research** the published values from the papers themselves (not memory): Bielski et al. 2018 Nat Genet (WGD by cancer type), Taylor et al. 2018 Cancer Cell (arm-level frequencies), Zack et al. 2013 Nat Genet and Beroukhim et al. 2010 Nature (recurrent focal SCNAs), TCGA marker papers for KIRC (3p loss), GBM (CDKN2A, EGFR), BRCA (ERBB2), OV (CCNE1, high CIN), Drews et al. 2022 Nature (CIN by cancer type). Record DOI, table/figure, value, cohort for each.
- [ ] **Step 2: Draft 15–25 checks** covering every status key, including those not validated today: `gene_cn` amplification and deep deletion (micro), focal regions (`regions.*` features, `output: "gene_cn"`), `aneuploidy` arm calls, `ploidy`, `wgd`, `wgii`, `ploidy.fraction_genome_altered`, `wgd.fraction_major_cn_ge_2`, `loh`, `cin_signatures` (`dataset: "cin_unrounded"`). Each `derivation` states how the pass mark follows from the published value (e.g. "published 15%; pass if within 15% ± 5 points, the paper's cohort being the same TCGA tumours"). Note in each where the paper's TCGA cohort overlaps ours.
- [ ] **Step 3: Write** `docs/validation/known-biology-checks.md` mirroring `concordance-thresholds.md`: a table of every check (id, output, statement, pass mark, citation), the rule "pass marks are not changed after results are seen", the strict rule, and an empty `## Results log`. `pixi run pytest tests/test_known_biology.py` must load the file.
- [ ] **Step 4: STOP.** Present the table to Harry in plain language. Do not run any check until he approves. Apply his changes.
- [ ] **Step 5: Commit** `docs(validation): register known-biology checks (approved by Harry YYYY-MM-DD)` and write that commit's hash into the document's header in a follow-up commit.

### Task 6: Fresh TCGA rebuild and unrounded CIN activities

**Files:**
- Create: `scripts/validation/cin_unrounded_activities.py`
- Create: `tests/concordance/test_known_biology.py` (stale-store guard only in this task)

- [ ] **Step 1: Write the guard test** `test_requires_fresh_reference`: a fixture loading the manifest skips with `"Reference built before known-biology validation; rebuild with \`onca reference build\`."` when `git_commit` is missing. Mark `reference`.
- [ ] **Step 2: Write the script**: runs `DrewsBackend` over `~/onca-data/validation/drews2022_tcga_segments.tsv` (reuse `_profiles` and batching from `tests/concordance/test_cin_unrounded_concordance.py` — move `_profiles` into the script module and import it from the test), joins cancer type from the reference store on the 12-character barcode, writes `~/onca-data/validation/cin_unrounded_activities.tsv` in long format (`case, cancer_type, feature, value`, features `cin_signatures.CX1..CX17`).
- [ ] **Step 3: Back up and rebuild.** `mv ~/onca-data/reference/ascat_tcga_hg19 ~/onca-data/reference/ascat_tcga_hg19.2026-10-01`, then `pixi run onca reference build > ~/onca-data/reference/build-known-biology.log 2>&1` (long run; use background). Expected last line: `Built reference for 9966 cases …`; manifest has `git_commit`.
- [ ] **Step 4: Run the script** (long; background). Expect ~6,300 cases with all 17 signatures.
- [ ] **Step 5: Run** `pixi run pytest -m reference -v` — existing concordance checks must still give the same verdicts as the log; any change is recorded in `concordance-thresholds.md` with cause. Then `pixi run test`.
- [ ] **Step 6: Commit** `feat(validation): fresh reference rebuild and unrounded CIN activity table`.

### Task 7: Run the checks, record results, investigate failures

**Files:**
- Modify: `tests/concordance/test_known_biology.py`
- Create: `scripts/validation/record_known_biology.py`
- Modify: `src/onca/data/validation_status.json`, `docs/validation/known-biology-checks.md`

- [ ] **Step 1: Write** `test_known_biology_checks` (marker `reference`): loads active checks, evaluates each on the reference values or the unrounded CIN table per `dataset`, prints one line per outcome, writes `~/onca-data/validation/known_biology_results.json` (list of `CheckOutcome`), and asserts only that every active check produced an outcome (failures are findings, not test failures).
- [ ] **Step 2: Write** `record_known_biology.py <results.json>`: replaces each status key's `known_biology` list with that key's outcomes; sets `validated: false` and appends `"; known-biology: <line>"` to `evidence` for any key with a failure; never sets `validated: true` (only an owner decision does that); appends a dated results table (id, observed, expected, statistic, n, status) plus the manifest's `git_commit` and Onca version to the results log. Unit-test it on a temp status file in `tests/test_record_known_biology.py`.
- [ ] **Step 3: Run** the reference test, then the script. Inspect the diff of `validation_status.json`.
- [ ] **Step 4: Investigate each failure** in the results log: likely cause, evidence (e.g. per-type numbers, threshold sensitivity), recommended fix and what re-running needs. Do not change any pass mark or code to make a check pass.
- [ ] **Step 5: Run** `pixi run test` (the shipped-file strict-rule test must pass); commit `feat(validation): known-biology results recorded`.

### Task 8: Methods log and hand-back

- [ ] **Step 1:** Append a dated entry to `docs/methods-and-changes-log.md`: what was registered, rebuild provenance, results summary (passed / failed / not checked per output), which outputs changed validated status, and the recommended fixes awaiting Harry's decision.
- [ ] **Step 2:** Commit `docs: methods log — known-biology validation`.
