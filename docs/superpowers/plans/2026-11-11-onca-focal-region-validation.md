# Focal-Region Validation (stage 1c) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Check Onca's amplified and deep-deleted regions, tumour by tumour, against regions recounted independently from the published TCGA ABSOLUTE segments, and give regions their own validation status.

**Architecture:** Two region tables are produced per TCGA tumour: Onca's (Onca code on the ASCAT reference input) and an independent recount from ABSOLUTE (a script that imports nothing from `onca`). A region-level evaluator added to `onca.independent_reference` matches them with the comparison tool's `match_regions` and scores pooled precision/recall/F1. Results flow through the existing registry → run test → recorder → `validation_status.json` path from stage 1b. Region findings read new status keys `gene_cn.regions.amplification` / `gene_cn.regions.deep_deletion`.

**Tech Stack:** Python 3.12, pandas, pydantic, pytest (markers `reference`), pixi in WSL.

**Spec:** `docs/superpowers/specs/2026-11-11-onca-focal-region-validation-design.md` (approved, d934254). Pattern to follow: stage 1b, `docs/superpowers/specs/2026-11-06-onca-independent-reference-validation-design.md` and its plan.

## Global Constraints

- Tests run in WSL: `~/.pixi/bin/pixi run test` from `/mnt/c/Users/Harry/OneDrive/Desktop/ideas/onca`; reference tests `~/.pixi/bin/pixi run pytest -m reference <path>`. Ruff and mypy clean.
- No model (API) calls.
- No Onca calculation, threshold or default changes. Defaults used everywhere: `gene.amp_ploidy_factor` 2.0, `gene.deep_deletion_cn` 0.5, `region.max_gap` 100 000 bp.
- hg19 throughout. Data stays under `~/onca-data`. Saved analysis/comparison folders never rewritten.
- Region matching overlap: 0.5, reciprocal grouped rule (`onca.compare.regions.match_regions`); `shared` and `shared_split` count as matched, `partly_overlapping` does not.
- Autosomes only (1–22). Regions on X/Y stay not validated with the reason "no check covers sex-chromosome regions".
- Judging set: tumours where Onca WGD (ASCAT input) and ABSOLUTE genome doublings ≥ 1 agree; coverage floor 0.75.
- One called primary (-01) ABSOLUTE sample per patient, first by sorted id (as `independent_recount.choose_samples`).
- GISTIC checks are **not** recorded on the region keys.
- The four frozen Zack region checks in `known_biology_checks.json` are not edited; copies with new ids go on the region keys.
- Nothing in the new registry entries runs before Harry approves them (Task 5 gate).

## Review Focus

1. A tumour with regions on one side only (e.g. Onca finds an amplicon, ABSOLUTE none) must count against precision, not be dropped — Task 3 test `test_one_sided_tumour_counts`.
2. A small Onca amplicon inside a large ABSOLUTE region is `partly_overlapping` under the reciprocal rule; it must show up in the reported one-sided figure — Task 3 test `test_onesided_reports_nested_amplicon`.
3. ABSOLUTE segments with a missing `Modal_Total_CN` must break a run, never be bridged — Task 2 test `test_missing_cn_breaks_run`.
4. Region findings in old saved analyses must still load and display (status keys they never saw) — Task 4 test `test_saved_region_finding_loads`.
5. A region on chrX must read not validated even after the region keys are validated — Task 4 test `test_sex_chromosome_region_not_validated`.

---

### Task 1: Export Onca's regions for every TCGA reference tumour

**Files:**
- Create: `scripts/validation/onca_regions.py`
- Test: `tests/test_onca_regions_export.py`

**Interfaces:**
- Produces: `onca_regions(raw_dir: Path, limit: int | None = None) -> pd.DataFrame` with columns `case, type, chromosome, start, end, peak_cn` (one row per region, every chromosome; QC-pass cases only, same skip rules as `onca.reference.build.build_reference`). CLI `main(argv) -> int` writes `~/onca-data/validation/onca_regions.tsv` plus `onca_regions.meta.json` (git commit, date, n cases, n regions).
- WGD and ploidy per case are not exported here; Task 6 reads them from the reference store as stage 1b did (`_common.reference_values`).

- [ ] **Step 1: Write the failing test** `test_exports_regions_from_segments`: build a tiny raw dir in `tmp_path` (`summary.tsv` with columns `name, cancer_type, purity, ploidy, WGD, QC` for two cases, one `QC=Fail`; `segments/<name>.segments.txt` in the ASCAT format `load_profile` reads) where the passing case has one chr7 segment at total CN 10 with ploidy 2. Assert one row: `type == "amplification"`, `chromosome == "7"`, `peak_cn == 10`, and the failing case absent.
- [ ] **Step 2: Run** `~/.pixi/bin/pixi run pytest tests/test_onca_regions_export.py -v` — FAIL (module missing).
- [ ] **Step 3: Implement** using `load_profile(..., GenomeBuild.GRCH37, purity, ploidy)` and `execute_tool_with_evidence(GeneCnTool(), profile)`, taking `evidence.regions`. Reuse `_common.raw_dir()` for the default path.
- [ ] **Step 4: Run test** — PASS.
- [ ] **Step 5: Commit** `feat(validation): export Onca regions for TCGA reference tumours`.

---

### Task 2: Independent region recount from ABSOLUTE

**Isolation:** dispatch to a subagent that is given only this task text, the ABSOLUTE header below and `src/onca/data/arms_GRCh37.tsv`. It must **not** read `src/onca/tools/gene_cn.py`, `src/onca/evidence/regions.py` or Task 1's script.

**Files:**
- Create: `scripts/validation/region_recount.py`
- Test: `tests/test_region_recount.py`

**Definition (the only source for this script):**
- Per tumour, using ABSOLUTE clonal `Modal_Total_CN` (subclonal columns unused), autosomes 1–22 only.
- A segment is *amplified* when total CN ≥ 2.0 × the tumour's ABSOLUTE ploidy (abs_tables `ploidy`); *deep-deleted* when total CN < 0.5.
- A *region* is a run of segments of the same kind on one chromosome, sorted by start. The next segment of that kind joins the current run only if nothing lies between them except an unmeasured gap of at most 100 000 bp (`gap = next.start − current.end − 1`) that does not cross the centromere. Any other segment in between (including one with a missing total CN), a longer gap, the centromere or a change of kind starts a new run.
- Centromere: a gap `gap_start..gap_end` crosses it when `gap_start < q_start` and `gap_end > p_end`, where `p_end` is the `end` of the chromosome's `p` row and `q_start` the `start` of its `q` row in `arms_GRCh37.tsv`. For chromosomes with no `p` row (13, 14, 15, 21, 22), use these UCSC hg19 acen bands `(acen_start, first_q_base)`: 13 (16 300 000, 19 500 001), 14 (16 100 000, 19 100 001), 15 (15 800 000, 20 700 001), 21 (10 900 000, 14 300 001), 22 (12 200 000, 17 900 001), with `mid = (acen_start + first_q_base) // 2`, `p_end = mid − 1`, `q_start = mid + 1`.
- Region value: highest total CN for amplification, lowest for deep deletion.
- A third kind, `homdel_flag`: the same run rule applied to segments with ABSOLUTE `Homozygous_deletion == 1`.
- ABSOLUTE header: `Sample Chromosome Start End Num_Probes Length Modal_HSCN_1 Modal_HSCN_2 Modal_Total_CN Subclonal_HSCN_a1 Subclonal_HSCN_a2 Cancer_cell_frac_a1 ... LOH Homozygous_deletion solution`; chromosomes are floats (`1.0`, `23.0` = X).

**Interfaces:**
- Consumes: `choose_samples`, `normalise_chrom`, `_sha256` from `scripts/validation/independent_recount.py` (it imports nothing from `onca`).
- Produces: `recount_regions(segs: pd.DataFrame, ploidy: float, arms: pd.DataFrame) -> list[dict]` (keys `type, chromosome, start, end, value`); `build_region_table(segments: Path, tables: Path, arms: Path) -> pd.DataFrame` with columns `patient, sample, type, chromosome, start, end, value`; and `build_sample_table(...)` written alongside as `absolute_region_samples.tsv` with `patient, sample, absolute_ploidy, absolute_purity, genome_doublings` (every chosen sample, including those with no regions). CLI writes `~/onca-data/validation/absolute_regions.tsv`, the sample table, and a meta JSON with input SHA-256s.

- [ ] **Step 1: Write failing tests** in `tests/test_region_recount.py`:
  - `test_no_onca_import`: parse the script's AST; no import starts with `onca`.
  - `test_merges_across_small_gap`: two chr1 segments CN 10, ploidy 2, gap 50 000 bp → one amplification region spanning both, value 10.
  - `test_gap_too_long_splits`: same with gap 150 000 → two regions.
  - `test_missing_cn_breaks_run`: amp, NaN-CN segment, amp → two regions.
  - `test_centromere_splits`: chr1 amp segments either side of the chr1 p/q boundary with a 50 kb gap spanning it → two regions.
  - `test_acrocentric_midpoint`: chr13 gap spanning 17 900 000 splits; a gap wholly below 17 899 999 does not.
  - `test_deep_deletion_and_lowest_value`: CN 0 and 0.4 neighbours → one `deep_deletion` region, value 0.
  - `test_homdel_flag_regions`: segments flagged `Homozygous_deletion == 1` form `homdel_flag` regions independent of CN.
  - `test_sex_chromosomes_ignored`: `23.0` segments produce nothing.
- [ ] **Step 2: Run** — FAIL.
- [ ] **Step 3: Implement** `recount_regions` and the file/CLI functions; read segments in chunks as `independent_recount._load_segments` does (add `Start`, `End`, `Homozygous_deletion` columns).
- [ ] **Step 4: Run tests** — PASS.
- [ ] **Step 5: Commit** `feat(validation): independent region recount from ABSOLUTE`.

---

### Task 3: Region-level evaluator

**Files:**
- Modify: `src/onca/independent_reference.py`
- Test: `tests/test_independent_reference_regions.py`

**Interfaces:**
- Consumes: `match_regions`, `Span` from `onca.compare.regions`.
- Produces:
  - `IndependentReferenceCheck.statistic` gains `"region_f1"`; new optional field `region_type: Literal["amplification", "deep_deletion"] | None = None`, and `reference_region_type: str | None = None` (the reference table's `type` to match against, e.g. `"deep_deletion"` or `"homdel_flag"`). A model validator requires both when `statistic == "region_f1"`. For region checks `onca_column` / `reference_column` name the region tables (`"onca_regions"`, `"absolute_regions"`) for the record.
  - `region_match_counts(onca: Sequence[Span], ref: Sequence[Span]) -> dict[str, int]` returning `onca_n, onca_matched, ref_n, ref_matched, onca_onesided` for one tumour (spans already filtered to one type; reference spans have their type rewritten to the Onca type so `match_regions` can pair them). `onca_matched`/`ref_matched` count regions in `shared` or `shared_split` groups; `onca_onesided` counts Onca regions ≥ 50% of whose length lies inside reference regions.
  - `evaluate_region_ir(check, table: pd.DataFrame, run_date: str) -> IROutcome`, where `table` has one row per judged tumour with the five count columns plus `onca_wgd, absolute_wgd, absolute_purity`. Pooled precision `P = Σonca_matched/Σonca_n`, recall `R = Σref_matched/Σref_n`, `F1 = 2PR/(P+R)`. `statistic` text `f1=0.xxx (precision=…, recall=…, one-sided precision=…)`; `expected` `f1 >= {min_value:.2f}`. Uses the same subset/coverage-floor/purity-band/`min_n` logic as `evaluate_ir`; `min_n` counts tumours with ≥ 1 region on either side. Tumours with no regions on either side are excluded from P/R and reported in a new optional field `IROutcome.note: str | None` as `no regions either side: n=…`. `median_abs_diff` is None.

- [ ] **Step 1: Write failing tests:**
  - `test_identical_regions_f1_one`: 120 tumours each with one identical amp span → passed, `f1=1.000`.
  - `test_one_sided_tumour_counts`: 60 tumours matched, 60 with an Onca region and no reference region → precision 0.5, recall 1.0, F1 0.667.
  - `test_onesided_reports_nested_amplicon`: Onca 300 kb inside reference 20 Mb → `onca_matched == 0`, `onca_onesided == 1`.
  - `test_split_counts_as_matched`: one Onca region vs two reference pieces covering it → both sides counted matched.
  - `test_doubling_floor_fails`: agreement 0.70 with floor 0.75 → failed, reason starts `not representative`.
  - `test_region_check_needs_types`: a `region_f1` check without `region_type` fails validation.
- [ ] **Step 2: Run** — FAIL.
- [ ] **Step 3: Implement.** Factor the subset/floor/band selection out of `evaluate_ir` into a private helper both evaluators call, so behaviour stays identical for stage 1b checks (their existing tests must still pass unchanged).
- [ ] **Step 4: Run** `pytest tests/test_independent_reference_regions.py tests/test_independent_reference.py -v` — PASS.
- [ ] **Step 5: Commit** `feat(validation): region-level independent-reference evaluator`.

---

### Task 4: Region status keys and region finding validation

**Files:**
- Modify: `src/onca/validation_status.py`, `src/onca/evidence/build.py`, `src/onca/data/validation_status.json`, `src/onca/figures/data.py` (fallback wording only if needed)
- Test: `tests/test_region_validation_status.py`

**Interfaces:**
- Produces in `validation_status.py`:
  - `REGION_CALL_KEYS: dict[str, str] = {"amplification": "gene_cn.regions.amplification", "deep_deletion": "gene_cn.regions.deep_deletion"}`
  - `SEX_CHROMOSOME_REGION_NOTE = "no check covers sex-chromosome regions"`
  - `region_result_validated(qc_flags: Collection[str], call: str, chromosome: str, genes: Sequence[str]) -> bool`: true only if the chromosome is 1–22, `CUSTOM_PARAMS_FLAG` and `INPUT_OUTSIDE_VALIDATION` are absent, `feature_validated(REGION_CALL_KEYS[call])`, and no failed known-biology check on that key concerns any of `genes`.
- New status entries, both `{"validated": false, "evidence": "no pre-registered check covers this feature", "date": "2026-11-11"}` (the recorder's `NO_CHECK_EVIDENCE`, so Task 6 can flip them). Regions are already not validated today (they fall through to the `gene_cn` tool key, which is false), so this is not a downgrade.
- `evidence/build.py`: `_check_key` returns `REGION_CALL_KEYS[f.call]` for region findings (gene findings unchanged); `_finding_validated` routes `kind == "region"` to `region_result_validated`, taking the chromosome from the region id (`<type>-<chromosome>-<start>`) and genes from `region_genes`.
- `gene_cn_call_note()` adds one sentence on region call types, built from the two region keys, saying regions are judged against an independent recount from ABSOLUTE segments and gene calls against GISTIC.

- [ ] **Step 1: Write failing tests:**
  - `test_region_keys_present_not_validated`: both keys load, `validated is False`.
  - `test_region_finding_reads_region_key`: patch `gene_cn.regions.amplification` validated (add `patch_validated(monkeypatch, *keys)` to `tests/helpers.py`, mirroring `patch_unvalidated`) → an autosomal amplification region finding is validated while `gene_cn.amplification` is patched false.
  - `test_sex_chromosome_region_not_validated`: same patch, region on X → not validated.
  - `test_custom_params_region_not_validated`.
  - `test_saved_region_finding_loads`: load an existing saved analysis fixture with region findings (use one under `tests/fixtures` that has a regions table) and render its report without error.
- [ ] **Step 2: Run** — FAIL.
- [ ] **Step 3: Implement.**
- [ ] **Step 4: Run full suite** `~/.pixi/bin/pixi run test` — all pass; ruff + mypy clean.
- [ ] **Step 5: Commit** `feat(validation): region findings read their own status keys`.

---

### Task 5: Draft the registry — HUMAN GATE

**Files:**
- Modify: `src/onca/data/independent_reference_checks.json`, `docs/validation/independent-reference-checks.md`, `src/onca/data/known_biology_checks.json`, `docs/validation/known-biology-checks.md`

Entries (all `registered: "2026-11-11"`, `approval_commit: null` until approval, `reference_file: "TCGA_mastercalls.abs_segtabs.fixed.txt"` with the existing SHA):

| id | output | region_type → reference_region_type | subset | counts |
|---|---|---|---|---|
| `regions_amp_absolute` | `gene_cn.regions.amplification` | amplification → amplification | doubling_agree, floor 0.75, purity bands | yes |
| `regions_del_absolute` | `gene_cn.regions.deep_deletion` | deep_deletion → deep_deletion | doubling_agree, floor 0.75, purity bands | yes |
| `regions_del_homdel_flag` | `gene_cn.regions.deep_deletion` | deep_deletion → homdel_flag | doubling_agree, floor 0.75 | no (reported only) |

Doubling-disagreeing tumours are reported through the outcome's `disagree` text (no separate check). Known-biology copies: `region_egfr_amp_gbm_r`, `region_erbb2_amp_brca_r`, `region_ccne1_amp_ov_r` (output `gene_cn.regions.amplification`) and `region_cdkn2a_del_gbm_r` (output `gene_cn.regions.deep_deletion`), each identical to its frozen original except id, output, `registered` and a derivation sentence "Copy of <id> on the region key (stage 1c)".

- [ ] **Step 1:** Write both definitions quoted (Onca: `evidence/regions.py` docstring + `region_type`; reference: Task 2's module docstring), the matching rule, and the `min_value` for each counting check with a **derivation**: cite the closest published evidence (stage 1b doubling agreement 0.826; gene amplification κ 0.529 vs GISTIC; CDKN2A/CDKN2B/MTAP κ ≈ 0.82 vs GISTIC −2; differences in segmentation pipeline on the same SNP6 arrays); search for any published ASCAT-vs-ABSOLUTE focal-region agreement figure and state the result; state the judgement plainly where no paper gives a number. **Do not look at any region results before this is approved.**
- [ ] **Step 2:** Mirror in the markdown docs. Run `pytest tests/test_independent_reference.py tests/test_known_biology*.py` — loaders accept the new entries.
- [ ] **Step 3:** Commit `docs(validation): draft focal-region checks for approval`.
- [ ] **Step 4: STOP — Harry approves** the drafted entries (pass marks, and whether any reported-only item counts). Record his decisions; set `approval_commit` to the approval commit hash in a follow-up commit `docs(validation): focal-region checks approved`.

---

### Task 6: Run, record, document

**Files:**
- Create: `tests/concordance/test_region_reference.py` (marker `reference`)
- Modify: `scripts/validation/record_independent_reference.py` only if it cannot accept region outcomes as-is; `docs/validation/independent-reference-checks.md`, `docs/validation/known-biology-checks.md`, `docs/methods-and-changes-log.md`, `src/onca/data/validation_status.json` (via recorders)

**Interfaces:**
- Consumes: Task 1 `onca_regions.tsv`, Task 2 `absolute_regions.tsv` + `absolute_region_samples.tsv`, Task 3 `region_match_counts` / `evaluate_region_ir`, reference store WGD via `_common.reference_values`, `case_to_patient`.
- Produces: `~/onca-data/validation/region_reference_results.json` (list of `IROutcome`), `region_reference_matching.json` (rows kept at each matching step), `region_disagreement.tsv` (per tumour: patient, cancer type, both doubling calls, both ploidies, counts per type).

- [ ] **Step 1:** Generate inputs: `pixi run python scripts/validation/onca_regions.py`, `pixi run python scripts/validation/region_recount.py`. Record row counts.
- [ ] **Step 2:** Write the run test: verify reference SHA (`verify_reference_files`), join on patient (Onca case → patient; one primary -01 per participant), restrict to autosomes, build per-check tables with `region_match_counts`, evaluate each active region check, write outputs, print matching counts. Assert only that each active check produced an outcome (failures are findings, not test failures), as stage 1b.
- [ ] **Step 3:** Run `~/.pixi/bin/pixi run pytest -m reference tests/concordance/test_region_reference.py -s`, then the known-biology run test (for the four `_r` copies).
- [ ] **Step 4:** Record: known-biology recorder first, then `record_independent_reference.py region_reference_results.json`. Check the printed status changes: only the two region keys may change.
- [ ] **Step 5:** Any failure: investigation entry in `concordance-thresholds.md` (cause, next action), no pass mark changed. Dated results tables in both docs. Methods-log entry for the day.
- [ ] **Step 6:** Full suite, ruff, mypy. Commit `feat(validation): focal-region checks run and recorded`.
