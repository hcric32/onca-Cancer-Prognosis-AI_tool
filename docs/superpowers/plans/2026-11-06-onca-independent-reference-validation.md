# Independent-Reference Validation (stage 1b) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Validate gene amplification, FGA, wGII and the WGD major-CN fraction against independent published references (Thorsson 2018, cBioPortal, ABSOLUTE recounts), with gene copy-number validation split by call type and every check registered and approved before it runs.

**Architecture:** Structured check records are added to `validation_status.json`, so the strict rule covers caller and independent-reference checks, not only known-biology ones. A standalone recount script (no `onca` imports) turns ABSOLUTE's segments into a per-tumour TSV. A new `onca.independent_reference` module holds the check registry and evaluator, and mirrors `onca.known_biology`. A `reference`-marked test runs the checks, and a recorder writes the outcomes into the status file and the docs.

**Tech Stack:** Python 3.12, pandas, scipy, pydantic, httpx, openpyxl (new, dev feature), pytest. pixi in WSL.

**Spec:** `docs/superpowers/specs/2026-11-06-onca-independent-reference-validation-design.md`

## Global Constraints

- Run tests in WSL from `/mnt/c/Users/Harry/OneDrive/Desktop/ideas/onca`:
  - all tests: `~/.pixi/bin/pixi run test`;
  - reference tests: `~/.pixi/bin/pixi run pytest -m reference`;
  - lint and types: `~/.pixi/bin/pixi run ruff check . && ~/.pixi/bin/pixi run mypy src` (ruff and mypy must be clean).
- No model (API) calls anywhere in this work.
- Saved analysis and comparison folders are never rewritten; existing byte-for-byte tests must stay green.
- Data lives under `~/onca-data` (`onca.config.data_dir()`); nothing is committed except code, registry JSON and docs.
- hg19 throughout.
- No Onca calculation, threshold or default changes.
- **Nothing in Task 8 runs before Harry approves the registry (Task 7).** Pass marks are frozen once approved; changing one means a new check id.
- An output is validated only when every non-superseded check on it that counts towards status passes, or carries a recorded owner exception.
- Purity bands: ABSOLUTE purity ≤0.4, 0.4–0.6, 0.6–0.8, >0.8.
- Doubling-agreement coverage floor: **0.75** of matched tumours.
- Commit messages end with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.
- Branch: `m1c-validation-independent-reference` (created at Task 1).

## Review Focus

1. **Analyses saved before this change** (no `gene_validation_by_call` flag on the gene_cn result): reports, chat and the UI show gene calls exactly as before, without error or a claim of the split. Tested in Task 3.
2. **gene_cn run with custom parameters, or input outside validation:** amplification findings are *not* validated, even though `gene_cn.amplification` is. Tested in Task 3.
3. **Tumours present in only one source** (no Thorsson row, no ABSOLUTE call, no cBioPortal sample): they are excluded and counted at each matching step, never treated as 0. Tested in Task 6.
4. **Thorsson `"NA"` strings and blank cells:** dropped and counted, never parsed as 0 or crashing the reader. Tested in Task 4.
5. **ABSOLUTE segments with missing allele copy numbers, or a tumour with no usable autosomal segments:** missing segments are left out of the length totals; a tumour with no usable autosomes gets no recount row rather than 0 or NaN. Tested in Task 5.

---

### Task 1: Stage 1 final review and branch

Stage 1's final review was skipped on 2026-11-05 (spec §5.1 step 0). This task runs it before anything builds on top.

**Files:**
- Modify: whatever the review finds (stage 1 range `260b306..6c4dbf5`)
- Ledger: `.superpowers/sdd/2026-11-03-onca-known-biology-validation/progress.md` (git-ignored; read its deferred-minors list and the flagged comparison-chat `rN` trace minor)

- [ ] **Step 1:** `git checkout -b m1c-validation-independent-reference` from main (HEAD `fcbb80d` or later).
- [ ] **Step 2:** Dispatch the final whole-branch code review over `260b306..6c4dbf5`, with the stage 1 spec and plan (`docs/superpowers/specs/2026-11-03-onca-known-biology-validation-design.md`, `docs/superpowers/plans/` stage 1 plan). Include the ledger's flagged minor.
- [ ] **Step 3:** Fix Critical and Important findings test-first, one commit each. Record Minor findings in the stage 1 ledger as deferred, unless trivial.
- [ ] **Step 4:** Run all tests, ruff and mypy. Expected: all green, test count ≥ 1620 passed.
- [ ] **Step 5:** Commit any fixes (`fix(validation): stage 1 final review — <item>`).

---

### Task 2: Structured caller-check records and the extended strict rule

**Files:**
- Modify: `src/onca/validation_status.py`
- Modify: `src/onca/data/validation_status.json`
- Modify: `docs/validation/concordance-thresholds.md` (retirement note for the `GI` check)
- Test: `tests/test_validation_status.py` (create it if absent; otherwise add to the existing validation-status test file — find it with `grep -rl "validation_status" tests`)

**Interfaces:**
- Produces, in `onca/validation_status.py`:
  ```python
  CheckKind = Literal["caller", "independent_reference"]
  class RecordedCheck(BaseModel):
      model_config = ConfigDict(extra="forbid")
      id: str
      kind: CheckKind
      statement: str
      status: Literal["passed", "failed", "not checked"]
      statistic: str          # e.g. "kappa=0.286"
      expected: str           # e.g. "kappa >= 0.40"
      n: int
      run_date: str           # ISO date
      source: str             # concordance-log entry or results file
      counts_toward_status: bool = True
      superseded_by: str | None = None
      superseded_reason: str | None = None
      approval_commit: str | None = None
      owner_exception: str | None = None   # recorded owner decision that keeps it validated
  ```
  - `FeatureStatus.checks: list[RecordedCheck] = []` (new field).
  - `def blocking_checks(entry: FeatureStatus) -> list[RecordedCheck]`: checks with `status == "failed"`, `counts_toward_status`, `superseded_by is None` and `owner_exception is None`.
  - `_load` strict rule: raise `ValueError(f"{key}: marked validated but check {id} failed")` when `entry.validated` and `blocking_checks(entry)` is non-empty. The existing known-biology rule stays.

- [ ] **Step 1: Write failing tests**
  ```python
  def test_validated_with_blocking_caller_check_rejected(tmp_path): ...
      # entry validated=True, checks=[failed caller check] -> _load raises "check gistic_deep_deletion failed"
  def test_superseded_failed_check_does_not_block(tmp_path): ...
      # same, with superseded_by="wgii_burrell_absolute" -> loads
  def test_owner_exception_does_not_block(tmp_path): ...
  def test_not_counting_check_does_not_block(tmp_path): ...   # counts_toward_status=False
  def test_packaged_status_records_existing_caller_checks():
      s = load_validation_status()
      gi = next(c for c in s["wgii"].checks if c.id == "wgii_vs_ascat_gi")
      assert gi.status == "failed" and gi.superseded_by == "wgii_burrell_absolute"
      assert gi.superseded_reason.startswith("wrong yardstick")
      abs_ploidy = next(c for c in s["ploidy"].checks if c.id == "ploidy_vs_absolute")
      assert abs_ploidy.owner_exception
  ```
- [ ] **Step 2:** Run `~/.pixi/bin/pixi run pytest tests/test_validation_status.py -v`. Expected: FAIL (no `RecordedCheck`).
- [ ] **Step 3:** Implement the model, the `checks` field, `blocking_checks` and the strict rule.
- [ ] **Step 4: Populate `checks` in `validation_status.json`** from the recorded values in `docs/validation/concordance-thresholds.md`. Nothing is re-run. Each recorded caller check gets its id, statistic, expected, n and source entry date:
  - ploidy vs ASCAT (pass) and vs ABSOLUTE (fail, `owner_exception` = the 2026-10-01 decision);
  - WGD vs ASCAT (pass) and vs ABSOLUTE (fail, `owner_exception`);
  - aneuploidy vs Taylor (score and arm calls);
  - LOH and homdel vs ASCAT;
  - CIN unrounded (pass) and whole-number (fail; it is filed under the CX feature keys' input-outside-validation reason, so make it `counts_toward_status: false` on `cin_signatures` with the reason in `statement`);
  - gene amplification and deep deletion vs GISTIC: put them on `gene_cn` for now; Task 3 moves them;
  - `wgii_vs_ascat_gi` (fail) with:
    - `superseded_by: "wgii_burrell_absolute"`;
    - `superseded_reason: "wrong yardstick: ASCAT GI is a different measure (plain fraction altered), found 2026-09-25"`;
    - `approval_commit`: this task's commit hash, filled in a follow-up commit, as stage 1 did in `3ef6e22`.

  The id `wgii_burrell_absolute` is defined in Task 7's registry. Until then, `_load` must not require `superseded_by` to resolve.
- [ ] **Step 5:** Add a dated "Retired 2026-11-06 (Harry)" note under the 2026-09-25 wGII entry in `concordance-thresholds.md`, quoting the reason.
- [ ] **Step 6:** Run all tests, ruff and mypy. Expected: PASS. Statuses are unchanged: no `validated` value flips in this task (assert in a test that the set of validated keys equals the pre-change set).
- [ ] **Step 7:** Commit (`feat(validation): structured caller-check records; retire wGII-vs-GI (approved by Harry 2026-11-06)`), then a second commit recording its hash in `approval_commit`.

---

### Task 3: Gene copy-number validation by call type

**Files:**
- Modify: `src/onca/data/validation_status.json` (new keys)
- Modify: `src/onca/data/known_biology_checks.json` (re-file `output` only)
- Modify: `docs/validation/known-biology-checks.md` (note the re-filing)
- Modify: `src/onca/validation_status.py`
- Modify: `src/onca/evidence/build.py` (`_label`, the finding-validation fill around lines 115–145, `_failed_checks`)
- Modify: `src/onca/agent/summaries.py` (`result_validated` and the per-gene values)
- Modify: `src/onca/agent/report.py` (lines ~160–176)
- Modify: `src/onca/ui/views.py` (key-number badges)
- Test: `tests/test_gene_cn_validation_by_call.py`

**Interfaces:**
- Consumes: `RecordedCheck` and `blocking_checks` from Task 2.
- Produces, in `onca/validation_status.py`:
  - `GENE_CALL_KEYS: dict[str, str] = {"amplification": "gene_cn.amplification", "deep_deletion": "gene_cn.deep_deletion", "gain": "gene_cn.gain_loss", "loss": "gene_cn.gain_loss", "neutral": "gene_cn.gain_loss"}`
  - `BY_CALL_FLAG = "gene_validation_by_call"`: a qc flag added to every new OK `gene_cn` result.
  - `def gene_call_validated(call: str) -> bool`: `feature_validated(GENE_CALL_KEYS[call])`; False for unknown calls and `not_assessed`.
  - `def gene_cn_call_note() -> str`: built from the three keys' statuses, e.g. `" Amplification calls are validated (passed narrowly: kappa 0.529 against 0.50); deep-deletion and gain/loss calls are not (see docs/validation/concordance-thresholds.md)."` Wording comes from the entries' `evidence`, not hard-coded per key.

**Status content:**
- `gene_cn.amplification`: `validated: true`, provided `blocking_checks` is empty and every known-biology outcome on it passed. Evidence text includes "passed narrowly (kappa 0.529, bar 0.50)". `checks` holds GISTIC +2.
- `gene_cn.deep_deletion`: `validated: false`; `checks` holds GISTIC −2 (failed, κ 0.286).
- `gene_cn.gain_loss`: `validated: false`, evidence `"no pre-registered check covers gain/loss/neutral gene calls"`.
- `gene_cn` (tool key): stays `validated: false`, evidence `"validated by call type; see gene_cn.amplification, gene_cn.deep_deletion, gene_cn.gain_loss"`. Its known-biology list moves to the new keys.

**Known-biology re-filing:**
- Set `output` to `gene_cn.amplification` for `gbm_egfr_amplification`, `ov_ccne1_amp_enriched`, `brca_erbb2_amp_enriched`, `region_egfr_amp_gbm`, `region_erbb2_amp_brca` and `region_ccne1_amp_ov`.
- Set it to `gene_cn.deep_deletion` for `gbm_cdkn2a_deep_deletion` and `region_cdkn2a_del_gbm`.
- Pass marks are untouched. Add a dated note to the registry doc: "re-filed by call type 2026-11-06; pass marks unchanged".
- Move the stored outcomes in `validation_status.json` to match.

**Behaviour:**
- Applies to gene findings and per-gene values only (finding id `gene:<GENE>`, value id `gene_cn.genes.<GENE>...`).
- **Region findings stay not validated:** focal regions have no caller check (spec §8).
- A gene finding is validated only when all of these hold:
  - the result carries `BY_CALL_FLAG`;
  - it carries neither `CUSTOM_PARAMS_FLAG` nor `INPUT_OUTSIDE_VALIDATION`;
  - `gene_call_validated(finding.call)`;
  - no failed check applies to it.
- Failed checks are looked up under `GENE_CALL_KEYS[call]`, which also covers the `gene_cn` parent through `failed_checks`.
- `_label` for `gene_cn`, when there are no custom params and no failed check: append `gene_cn_call_note()` in place of `NOT_VALIDATED_NOTE`, keep `method_not_validated` (the tool as a whole is mixed), and add `BY_CALL_FLAG`.
- In the report, a `gene_cn` result with `BY_CALL_FLAG` prints the call-type note instead of `NOT_VALIDATED_NOTE`. Without the flag (old file), it prints exactly what it printed before.

- [ ] **Step 1: Write failing tests**
  ```python
  def test_amplification_finding_validated(): ...      # synthetic profile with an ERBB2 amp -> finding.validation.validated is True
  def test_deep_deletion_finding_not_validated(): ...   # CDKN2A deep deletion -> False
  def test_gain_finding_not_validated(): ...
  def test_region_finding_not_validated(): ...          # amplified region containing ERBB2 -> False
  def test_custom_params_amplification_not_validated(): ...   # Review Focus 2
  def test_input_outside_validation_amplification_not_validated(): ...
  def test_old_results_without_flag_unchanged(): ...    # Review Focus 1: strip BY_CALL_FLAG from a fresh
      # result; report lines and summary values equal the pre-change output (NOT_VALIDATED_NOTE, gene values unvalidated)
  def test_gene_cn_summary_carries_call_note(): ...     # "Amplification calls are validated"
  def test_status_gene_keys():
      s = load_validation_status()
      assert s["gene_cn.amplification"].validated
      assert not s["gene_cn.deep_deletion"].validated and not s["gene_cn"].validated
  ```
  Build the profiles with the existing synthetic-profile helpers in `tests/` (find one with `grep -rn "def .*profile" tests/conftest.py tests/helpers*`).
- [ ] **Step 2:** Run the new test file. Expected: FAIL.
- [ ] **Step 3:** Implement the status content, the re-filing and the behaviour above.
- [ ] **Step 4:** Run the new tests. Expected: PASS. Run the full suite. Expected: PASS. Fix any expected-text tests whose gene_cn summary now ends with the call note, updating the expected strings and nothing else.
- [ ] **Step 5:** Ruff and mypy clean. Commit (`feat(validation): gene copy-number validation by call type`).

---

### Task 4: Reference data sources and readers

**Files:**
- Modify: `src/onca/reference/sources.py` (add to `PANCANATLAS`)
- Modify: `src/onca/reference/pancanatlas.py`
- Create: `scripts/validation/fetch_cbioportal_fga.py`
- Modify: `pixi.toml` (`openpyxl = "*"` under `[feature.dev.dependencies]`)
- Test: `tests/test_pancanatlas_readers.py` (add to the existing reader test file if one exists)

**Interfaces:**
- Produces:
  - `Source("absolute_segments", "https://api.gdc.cancer.gov/data/0f4f5701-7b61-41ae-bda9-2805d1ca9781", "TCGA_mastercalls.abs_segtabs.fixed.txt", "<sha256>")`. Download once, compute the SHA-256 (expected size 253,061,161 bytes) and pin it.
  - `read_absolute(path)`: unchanged columns, plus `array` (the chosen sample id per patient).
  - `read_absolute_segments(path: Path, samples: Collection[str]) -> pd.DataFrame` with columns `sample, chrom (str, no "chr"), start, end, length, hscn1, hscn2, total` (from `Sample, Chromosome, Start, End, Length, Modal_HSCN_1, Modal_HSCN_2, Modal_Total_CN`). Keeps only `samples`; NaN copy numbers are kept as NaN (the recount decides). Reads in chunks.
  - `read_thorsson(path: Path) -> pd.Series` (index = 12-char participant barcode, name `fraction_altered`, float). Reads sheet `PanImmune_MS`, column `Fraction Altered`. `"NA"`, blank and non-numeric cells are dropped. Duplicate barcodes raise `ValueError`.
  - `THORSSON_TABLE = data_dir() / "validation" / "thorsson_2018_table_s1.xlsx"` and `THORSSON_SHA256` (pinned constant; copy the file from `papers/NIHMS958212-supplement-2.xlsx`).
  - `scripts/validation/fetch_cbioportal_fga.py`:
    - fetches `FRACTION_GENOME_ALTERED` for every study id matching `*_tcga_pan_can_atlas_2018` from `https://www.cbioportal.org/api` with httpx (generic client name, no user identity in headers);
    - writes `~/onca-data/validation/cbioportal_fga.tsv` (`sample_id, study_id, fraction_genome_altered`) and `cbioportal_fga.meta.json` (`fetched` ISO date, studies, API base, row count, SHA-256 of the TSV).
  - `read_cbioportal_fga(path: Path) -> pd.Series`: index = patient barcode, primary (`-01`) samples only, first per patient by sorted sample id.

- [ ] **Step 1: Write failing tests**, with small fixture files written to `tmp_path`:
  ```python
  def test_read_thorsson_drops_na_and_blank(): ...   # Review Focus 4: rows "NA", "", 0.3 -> one value 0.3; a real 0 is kept
  def test_read_thorsson_duplicate_barcode_raises(): ...
  def test_read_absolute_segments_columns_and_filter(): ...   # keeps only requested samples; NaN HSCN stays NaN; "chr1" -> "1"
  def test_read_absolute_keeps_array(): ...
  def test_read_cbioportal_fga_primary_first_per_patient(): ...
  def test_pancanatlas_sources_include_absolute_segments():
      assert any(s.key == "absolute_segments" for s in PANCANATLAS)
  ```
  For the xlsx fixture, write it with openpyxl in the test.
- [ ] **Step 2:** Run them. Expected: FAIL.
- [ ] **Step 3:** Add openpyxl (`~/.pixi/bin/pixi install`), then implement the readers, the source entry (download and pin the SHA) and the fetch script.
- [ ] **Step 4:** Run them. Expected: PASS. Run `onca validation fetch` (or the existing fetch entry point) to confirm the new file downloads and verifies. Run the cBioPortal script once and check that `cbioportal_fga.meta.json` row count is > 9,000. Copy the Thorsson file to `THORSSON_TABLE` and check its SHA matches.
- [ ] **Step 5:** Ruff and mypy clean. Commit (`feat(validation): ABSOLUTE segments, Thorsson and cBioPortal FGA sources`).

---

### Task 5: Independent recount script (wGII and major-CN fraction from ABSOLUTE)

**Independence rule (spec §5.3):** the implementer of this task gets **only** this task text, the spec's §5.3 and the ABSOLUTE file format. They must not open `src/onca/tools/wgii.py`, `src/onca/tools/genome_state.py` or any other `onca` source. The script imports nothing from `onca`, and a test enforces this.

**Files:**
- Create: `scripts/validation/independent_recount.py`
- Test: `tests/test_independent_recount.py`

**Interfaces:**
- Produces, as pure functions plus a CLI:
  ```python
  AUTOSOMES = [str(i) for i in range(1, 23)]
  def wgii_burrell(segs: pd.DataFrame, ploidy: float) -> float | None
  def major_cn_fraction(segs: pd.DataFrame) -> float | None
  def rescale(segs: pd.DataFrame, factor: float) -> pd.DataFrame
  ```
  Input `segs` columns: `chrom, length, hscn1, hscn2, total` (one tumour).
- **Definitions** (from the papers):
  - `wgii_burrell`: Burrell 2013. Baseline = `round(ploidy)`, half to even, using Python `round`, with the choice documented in the docstring. For each autosome present, the share of its usable length (segments with non-NaN `total`) whose `total` ≠ baseline. Return the unweighted mean over those autosomes.
  - `major_cn_fraction`: Bielski 2018. Major = `max(hscn1, hscn2)`. Return the share of usable autosomal length (both allele values non-NaN) with major ≥ 2.
  - Both use clonal modal values only and return `None` when no usable autosomal length remains (Review Focus 5).
  - `rescale`: multiply `hscn1`, `hscn2` and `total` by `factor` and round half to even (spec §5.4 secondary check). The rescaled `total` is `hscn1 + hscn2` after rounding.
- CLI: `pixi run python scripts/validation/independent_recount.py --segments <abs_segtabs> --tables <abs_tables> --ascat-ploidy <tsv patient→ploidy> --out ~/onca-data/validation/absolute_recount.tsv`.
  - The ASCAT-ploidy TSV is produced by Task 8's test helper. The CLI only needs it for the rescaled columns, and leaves them empty when it is absent.
  - Output columns: `patient, sample, absolute_ploidy, absolute_purity, genome_doublings, wgii_burrell, major_cn_fraction, wgii_burrell_rescaled, major_cn_fraction_rescaled`.
  - Writes `absolute_recount.meta.json` with input SHA-256s and the date.
  - Uses the ABSOLUTE tables' chosen sample per patient (primary `-01`, first by sorted id, `call status == "called"`). The script implements this itself, with no `onca` import.

- [ ] **Step 1: Write failing tests** with hand-computed expected values:
  ```python
  def test_wgii_equal_weight_per_chromosome():
      # chr1: 100 bp CN2 + 100 bp CN3 (0.5 altered); chr2: 50 bp CN2 (0.0); ploidy 2.1 -> 0.25
  def test_wgii_baseline_rounds_half_even():       # ploidy 2.5 -> baseline 2
  def test_major_cn_fraction_length_weighted():    # 300 bp major 2 + 100 bp major 1 -> 0.75
  def test_nan_segments_excluded_from_length(): ...    # Review Focus 5
  def test_no_usable_autosomes_returns_none(): ...     # only chrX, or all NaN -> None
  def test_sex_chromosomes_ignored(): ...
  def test_rescale_doubles_and_rounds():           # factor 2.0: (1,1) -> (2,2); factor 0.5: (1,3) -> (0,2) half-even
  def test_script_imports_no_onca():
      src = Path("scripts/validation/independent_recount.py").read_text()
      assert not re.search(r"^\s*(from|import)\s+onca\b", src, re.M)
  ```
- [ ] **Step 2:** Run them. Expected: FAIL.
- [ ] **Step 3:** Implement the functions and the CLI.
- [ ] **Step 4:** Run them. Expected: PASS. Run the CLI on the real files (no ASCAT-ploidy file yet) and check row count > 9,000 with no NaN in `major_cn_fraction` for rows that have a value.
- [ ] **Step 5:** Ruff and mypy clean. Commit (`feat(validation): independent ABSOLUTE recount of wGII and major-CN fraction`).

---

### Task 6: Independent-reference check model and evaluator

**Files:**
- Create: `src/onca/independent_reference.py`
- Test: `tests/test_independent_reference.py`

**Interfaces:**
- Produces:
  ```python
  class IRCitation(BaseModel): authors: str; year: int; journal: str; doi: str; location: str
  class IndependentReferenceCheck(BaseModel):
      model_config = ConfigDict(extra="forbid")
      id: str
      output: str                      # status key, e.g. "ploidy.fraction_genome_altered"
      statement: str
      onca_column: str                 # column in the joined table, e.g. "onca_fga"
      reference_column: str            # e.g. "thorsson_fga"
      onca_definition: str             # quoted
      reference_definition: str        # quoted, with citation location
      statistic: Literal["pearson", "spearman"]
      min_value: float                 # pass mark
      subset: Literal["all", "doubling_agree"] = "all"
      coverage_floor: float | None = None     # required when subset == "doubling_agree"
      purity_bands: bool = False
      counts_toward_status: bool = True
      secondary_of: str | None = None  # e.g. rescaled check -> its main check id
      min_n: int = 100
      citation: IRCitation
      reference_file: str
      reference_sha256: str
      derivation: str
      registered: str
      approval_commit: str | None = None
      superseded_by: str | None = None
  class IROutcome(BaseModel):
      id: str; output: str; statement: str
      status: Literal["passed", "failed", "not checked"]
      statistic: str; expected: str; n: int; n_matched: int
      coverage: float | None = None
      agree: str | None = None          # stats on the agreeing group, e.g. "r=0.95 (n=7012)"
      disagree: str | None = None       # same on the disagreeing group
      purity_bands: dict[str, str] = {} # band label -> "rho=0.91 (n=1200)"
      median_abs_diff: float | None = None
      reason: str | None = None
      counts_toward_status: bool = True
      run_date: str; onca_version: str
  def load_ir_checks(path: Path | None = None) -> list[IndependentReferenceCheck]  # default data/independent_reference_checks.json; duplicate-id and superseded_by checks as known_biology.load_checks
  def evaluate_ir(check: IndependentReferenceCheck, table: pd.DataFrame, run_date: str) -> IROutcome
  def disagreement_rows(table: pd.DataFrame) -> pd.DataFrame
  ```
- **Joined table contract** (built in Task 8). Index is the patient barcode; columns are:
  - `cancer_type`, `onca_fga`, `onca_wgii`, `onca_major_cn_fraction`, `onca_wgd` (bool), `ascat_ploidy`;
  - `thorsson_fga`, `cbioportal_fga`;
  - `absolute_purity`, `absolute_ploidy`, `absolute_wgd` (bool, genome doublings ≥ 1);
  - `recount_wgii`, `recount_major_cn_fraction`, `recount_wgii_rescaled`, `recount_major_cn_fraction_rescaled`.

  Missing values are NaN.
- **Evaluator rules:**
  - Drop rows where either column is NaN. `n_matched` is the count before the subset and `n` the count after it (Review Focus 3).
  - For `doubling_agree`:
    - `coverage` = share of matched rows with `onca_wgd == absolute_wgd`;
    - if `coverage < coverage_floor`, return `failed` with reason `"not representative: doubling agreement covers {coverage:.3f} < {floor}"`;
    - otherwise compute the statistic on the agreeing rows, and fill `agree` and `disagree` with the same statistic on each group.
  - `n < min_n` gives `not checked`.
  - `purity_bands` reports the statistic per band in the global band order. Bands are reported only and do not affect status.
  - `median_abs_diff` is always reported.
  - A secondary check uses the disagreeing rows only (`onca_wgd != absolute_wgd`).
  - `disagreement_rows` returns `cancer_type, onca_wgd, absolute_wgd, ascat_ploidy, absolute_ploidy, onca_wgii, recount_wgii, onca_major_cn_fraction, recount_major_cn_fraction` for the disagreeing rows, sorted by index.

- [ ] **Step 1: Write failing tests** on synthetic tables:
  ```python
  def test_pearson_pass_and_fail(): ...
  def test_spearman_used_when_registered(): ...
  def test_nan_rows_dropped_and_counted(): ...            # Review Focus 3: n_matched vs n
  def test_doubling_agree_below_floor_fails(): ...         # 70% agree, floor 0.75 -> failed, reason "not representative"
  def test_doubling_agree_reports_both_groups(): ...
  def test_secondary_uses_disagreeing_rows_only(): ...
  def test_purity_bands_reported_not_scored(): ...         # band with poor rho does not change status
  def test_too_few_not_checked(): ...
  def test_disagreement_rows_columns_and_order(): ...
  def test_load_ir_checks_rejects_duplicates(tmp_path): ...
  def test_doubling_agree_requires_floor(): ...            # model validation error when coverage_floor is None
  ```
- [ ] **Step 2:** Run them. Expected: FAIL.
- [ ] **Step 3:** Implement. Use `scipy.stats.pearsonr`/`spearmanr`. Format statistics as `"r=0.912"` / `"rho=0.912"` and expected as `"r >= 0.90"` / `"rho >= 0.85"`.
- [ ] **Step 4:** Run them. Expected: PASS. Ruff and mypy clean.
- [ ] **Step 5:** Commit (`feat(validation): independent-reference check model and evaluator`).

---

### Task 7: Confirm definitions, draft the registry, and get Harry's approval (HUMAN GATE)

**Files:**
- Create: `src/onca/data/independent_reference_checks.json`
- Create: `docs/validation/independent-reference-checks.md`

- [ ] **Step 1: Confirm the Thorsson `Fraction Altered` definition** from the paper's STAR Methods (PMC5982584). Scripted access is blocked, so if needed ask Harry to download the main-text PDF into `papers/`. Quote it, and record:
  - the caller;
  - the threshold;
  - whether purity and ploidy are accounted for.

  **If the definition cannot be confirmed, or turns out to come from ASCAT data, stop and bring it to Harry** (spec §3.2). Do not swap references.
- [ ] **Step 2: Confirm cBioPortal's `FRACTION_GENOME_ALTERED` definition** from cBioPortal's documentation or source code. Quote it.
- [ ] **Step 3: Draft one entry per check** in the JSON (pydantic-valid against Task 6's model) and mirror it in the doc, each with its derivation:
  - `fga_thorsson`: `ploidy.fraction_genome_altered`, Spearman, purity bands, counts.
  - `fga_cbioportal`: same output, Spearman, its own bar for the looser definition, purity bands, counts.
  - `wgii_burrell_absolute`: `wgii`, Pearson, `subset: doubling_agree`, `coverage_floor: 0.75`, counts.
  - `wgii_burrell_absolute_rescaled`: `secondary_of: wgii_burrell_absolute`, rescaled column. `counts_toward_status` is left as Harry decides.
  - `major_cn_fraction_absolute`: `wgd.fraction_major_cn_ge_2`, Pearson, `doubling_agree`, floor 0.75, counts.
  - `major_cn_fraction_absolute_rescaled`: secondary, as above.

  Starting pass marks (spec §5.5): Pearson r ≥ 0.90 for same-definition recounts. For different-definition FGA, propose a Spearman bar and explain it from the definition gap. **Do not look at any result before approval** (no joining, no correlations).
- [ ] **Step 4:** Commit the draft (`docs(validation): draft independent-reference check registry (awaiting owner approval)`).
- [ ] **Step 5: Stop and ask Harry** to approve the registry. Bring his three spec §9 decisions with a recommendation each:
  - the pass marks;
  - whether the rescaled secondary checks count;
  - whether purity bands are reported only.

  Apply his answers, then commit (`docs(validation): register independent-reference checks (approved by Harry <date>)`) and record that hash in each entry's `approval_commit` in a follow-up commit.

---

### Task 8: Run, record, update statuses and docs

**Files:**
- Create: `tests/concordance/test_independent_reference.py` (marker `reference`)
- Create: `scripts/validation/record_independent_reference.py`
- Test: `tests/test_record_independent_reference.py`
- Modify: `src/onca/data/validation_status.json` (by the recorder), `docs/validation/independent-reference-checks.md` (results log), `docs/validation/concordance-thresholds.md` (investigation of any failure), `docs/methods-and-changes-log.md` (dated entry)

**Interfaces:**
- Consumes:
  - `load_ir_checks`, `evaluate_ir` and `disagreement_rows` (Task 6);
  - readers (Task 4);
  - `absolute_recount.tsv` (Task 5);
  - `RecordedCheck` (Task 2);
  - `scripts/validation/_common.py` (`reference_values`, `scalars`, `ascat_summary`, `case_to_patient`, `by_patient`).
- Produces:
  - `build_joined_table() -> pd.DataFrame` in the test module, following Task 6's contract. Onca columns come from the reference store (`ploidy.fraction_genome_altered`, `wgii.wgii`, `wgd.fraction_major_cn_ge_2`, `wgd.wgd`, `ploidy.ploidy`) joined by `case_to_patient`.
  - Before joining, write the ASCAT-ploidy TSV and re-run the recount CLI with it, so the rescaled columns are filled.
  - `~/onca-data/validation/independent_reference_results.json` (list of `IROutcome`);
  - `~/onca-data/validation/doubling_disagreement.tsv`.
  - `record(results: Path, status_path: Path, doc: Path, *, run_label: str) -> None` in the recorder:
    1. Converts each outcome to a `RecordedCheck` (`kind="independent_reference"`, carrying `counts_toward_status`) and replaces the same-id check on its `output` key.
    2. Recomputes each touched key's `validated` as: no `blocking_checks`, no failed known-biology outcome, and every counting non-superseded check `passed` (a `not checked` counting check leaves it not validated).
    3. Appends the failure or pass to `evidence`.
    4. Appends a dated results table to the doc, with the agree/disagree and purity-band columns and the disagreement count, linking the TSV path.

- [ ] **Step 1: Write failing recorder tests** on tmp copies of a minimal status file:
  ```python
  def test_all_counting_pass_sets_validated(): ...       # FGA: both pass -> validated True
  def test_one_counting_fail_unvalidates(): ...          # cbioportal fails -> False, evidence names it
  def test_not_checked_counting_leaves_unvalidated(): ...
  def test_non_counting_fail_does_not_block(): ...
  def test_superseded_gi_ignored_for_wgii(): ...         # wgii: GI failed+superseded, recount passes, KB passed -> True
  def test_owner_exception_respected(): ...
  def test_log_entry_lists_disagreement_count(): ...
  ```
- [ ] **Step 2:** Run them. Expected: FAIL. Implement the recorder. Run them. Expected: PASS.
- [ ] **Step 3:** Write the `reference` test: build the joined table, evaluate every active approved check (skip with a message if any `approval_commit` is missing), print each outcome, write both files, and assert one outcome per active check (failures are findings, not test failures, as in stage 1).
- [ ] **Step 4:** Run `~/.pixi/bin/pixi run pytest -m reference tests/concordance/test_independent_reference.py -s`. Expected: one outcome per check printed, files written.
- [ ] **Step 5:** Run the recorder. Check with `git diff` that only the expected keys changed. Run the full suite and the other reference tests (no caller verdict may change). Ruff and mypy clean.
- [ ] **Step 6:** For any failed check, add a dated investigation to `concordance-thresholds.md` (cause, action) without changing any pass mark. Add the day's methods-log entry: what was registered, results, status changes, disagreement count and the deferred items (focal-region check next).
- [ ] **Step 7:** Commit (`feat(validation): independent-reference results recorded`, then `docs: methods log <date>`).
