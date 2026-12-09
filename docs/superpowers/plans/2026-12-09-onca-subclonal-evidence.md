# Aggressiveness Part 2 — subclonal evidence from the user's own mutations: implementation plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Onca accepts a mutation file with the segments and shows "Evidence of a subclonal
population: yes / no / not enough data" plus an approximate clonal fraction. It never shows a
clone count. Check S1, pre-registered and approved by Harry, decides the cut-offs and the badge.

**Architecture:** A mutation reader (`onca/ingest/mutations.py`) turns a MAF or VCF into a
`MutationSet`. The subclonal package (`onca/subclonal/`) does the rest at analysis time:

- joins each SNV to Onca's segments and estimates nrpcc;
- applies the gate;
- runs PyClone-VI as a subprocess, the way `tools/r_runner.py` runs R;
- reads the fit by fixed rules into a `SubclonalEvidence` record.

The record is saved as `AnalysisResults.subclonal`, like `type_panel`. Every surface reads that
saved record through `onca/subclonal_display.py`. The cut-offs live in a packaged file,
`src/onca/data/subclonal_cutoffs.json`: provisional until S1 runs, then set from S1.

**Tech Stack:** Python 3.12, pydantic v2, PyClone-VI 0.2.0 (bioconda), Altair 6,
Jinja2/FastAPI, pytest. Run everything in WSL with `~/.pixi/bin/pixi run …`.

**Spec:** `docs/superpowers/specs/2026-12-09-onca-subclonal-evidence-design.md` (approved
2026-12-09). Read it whole before any task. Clone-test code to reuse:
`scripts/validation/clone_test_run.py` and `clone_test_sim.py`.

## Global Constraints

- **Never a clone count**, clone list or tree on any surface or in chat. Shown outputs: the
  answer (`yes` / `no` / `not enough data`), the approximate clonal fraction, nrpcc, the SNV
  count, and the histogram.
- **No "associated with" line** and no outlook wording. The `POLICY` filter is unchanged.
- **Reading rules** (spec §6.2):
  - a cluster counts at `cluster_share` (from the cut-offs file) and ≥ 2 SNVs;
  - a counted cluster is clonal if its mean CCF ≥ 0.9;
  - **yes** = at least one counted cluster with CCF < 0.9; **no** = none;
  - clonal fraction = share of fitted SNVs in clonal clusters (counted clusters only);
  - **collapse guard**: no counted cluster with CCF ≥ 0.9 → `not enough data`.
- **PyClone-VI settings:** `fit -c 10 -d beta-binomial -r 10 --seed 20261209`, at most 10,000
  SNVs (seeded draw with seed 20261209), normal copy number 2, tumour content = purity.
- **nrpcc** = median(alt + ref) × purity / (purity × ploidy + 2 × (1 − purity)). It uses the
  profile's ploidy, or the ploidy tool's value when the profile has none.
- **Mutation filters:** autosomal single-base SNVs with alt ≥ 1. VCF records whose `FILTER` is
  not `PASS` or `.` are dropped. Duplicates (chrom, pos, ref, alt) are dropped. An SNV with no
  covering segment, or one with total copy number 0, is dropped and counted.
- **Assay:** `wgs` | `exome` | `panel` | `not_stated`, default `not_stated`. Only `wgs` can be
  validated. Every other value adds `INPUT_OUTSIDE_VALIDATION` with `OUTSIDE_VALIDATED_INPUT_NOTE`
  (rule B, as in Part 1).
- **Validation status keys:** `subclonal.presence`, `subclonal.clonal_fraction`, both
  `"validated": false` until S1 passes.
- **Exact copy** (all in `onca/subclonal_display.py`):
  - Heading: `Subclonal evidence (from {n} SNVs; nrpcc {nrpcc:.0f})`
  - `Evidence of a subclonal population: {yes|no}`
  - `Approximate clonal fraction: {cf:.2f} (±{u:.2f})`. `u` comes from the cut-offs file:
    0.15 while provisional.
  - Footer: `This shows whether a subclonal population is detectable in one sample. It does not
    give the number of clones, and it is not a measure of outlook.`
  - Refusal heading: `Subclonal evidence: not enough data`. Reason lines, one per gate:
    - `Input quality fails, so this cannot be judged.`
    - `No tumour purity was given or found, so allele fractions cannot be converted.`
    - `Too few SNVs to judge ({n}; needs {min} or more).`
    - `Read depth is too low to judge (nrpcc {x:.0f}; needs {min} or more).`
    - `The fit could not separate a clonal group.`
    - `PyClone-VI is not installed, so this was not run.`
  - No mutations given: `Subclonal evidence: add a mutation file (MAF or VCF) to see this.`
  - Old analyses: `Subclonal evidence: not available for analyses saved before this feature.`
  - Histogram caption: `Cancer-cell fraction of each SNV (display only, not a validated output).
    Line at 0.9: clonal.`
  - Credit line wherever S1 numbers appear: `Checked on simulations from Dentro et al. 2021 (CC
    BY 4.0).`
- **Privacy:** mutation positions never reach the chat model. Only the answer, clonal fraction,
  nrpcc and SNV count go out, as `{slots}`.
- Old results.json without `subclonal` must load unchanged (default `None`). `schema_version`
  stays `"1"`. Regenerate `docs/contracts/results.schema.json` with
  `scripts/write_results_schema.py`.
- Lint with `~/.pixi/bin/pixi run lint`. Format **only touched files** with
  `~/.pixi/bin/pixi run ruff format <files>`. The suite is `~/.pixi/bin/pixi run test`.
- **Methods log:** each task that changes a method or a number adds lines to the day's entry in
  `docs/methods-and-changes-log.md`.

## Review Focus

1. **A VCF from a tumour-normal caller has two samples, and `AD` is per sample.** Taking the
   normal's column would silently give near-zero alt counts. Rule: with more than one sample and
   no `--mutation-sample`, the reader refuses and lists the sample names. Test: Task 2
   (`test_two_sample_vcf_needs_sample_choice`).
2. **Chromosome naming differs between files** (`chr1` in the VCF, `1` in the segments). Rule:
   strip `chr` on both sides before joining, so it is not "0 SNVs matched". Test: Task 3
   (`test_chr_prefix_mismatch_still_joins`).
3. **A mutation file from a different tumour or build than the segments** shows up as almost no
   SNVs inside segments, or as an impossible VAF distribution. Rule: if fewer than 50% of the
   filtered SNVs fall in a segment, add the ingest note `Only {pct}% of SNVs fall inside the
   copy-number segments; check that both files are from the same tumour and genome build.` Test:
   Task 3 (`test_low_overlap_note`).
4. **Purity of exactly 1.0, or a purity from the user that disagrees with the caller's.** 1.0
   is legal (CCF = VAF × total CN). The user's `--purity` wins, as today, and the saved record
   says which purity was used. Test: Task 3 (`test_purity_one_and_source_recorded`).
5. **PyClone-VI missing, failing or timing out** (for example on a laptop without the env).
   The analysis still completes. The subclonal record says `not enough data` with the "not
   installed" reason (missing) or `The fit failed: {short reason}` (failure). Other tools are
   untouched. Test: Task 3 (`test_backend_missing_and_failing`).

---

### Task 1: Check S1 written for Harry's sign-off (stop point)

**Files:**
- Create: `docs/validation/subclonal-checks.md`, `src/onca/data/subclonal_checks.json`
- Create: `scripts/validation/subclonal_s1_split.py`, output
  `docs/validation/subclonal_s1_split.json` (simulation names per set, committed)
- Test: `tests/test_subclonal_s1_split_script.py`

**Interfaces:**
- Produces: `subclonal_checks.json` with `approval_commit: null`, read later by Task 8 through
  `onca.subclonal.checks.load_s1() -> S1Spec` (the pydantic model is defined in this task, in
  `src/onca/subclonal/checks.py`). The model holds:
  - the marks, as numbers: `s1a_max 0.10`, `s1b_min 0.80`, `s1c_within 0.15`, `s1c_share 0.80`,
    `s1d_max 0.10`, `s1e_min 0.50`;
  - the minimum data: `min_clonal_sims 25`, `min_subclone_sims 60`;
  - the grids: `snv_grid [50,100,200,300,500]`, `nrpcc_grid [6,8,10,12,15]`,
    `share_options [0.05,0.02]`;
  - `draws 3`, `seed 20261209`, `approval_commit`.
- `split_simulations(n_clusters: pd.DataFrame, excluded: set[str], seed: int) -> dict[str,
  list[str]]` returns `{"tuning": [...], "test": [...]}`.

- [ ] **Step 1: Write failing tests** for `split_simulations`:
  - `test_split_excludes_clone_test_and_trial`: none of the 20 clone-test simulation names
    (from `clone_test_sim.choose`) or `Sim_500_1` appear in either set.
  - `test_split_puts_30_clonal_in_test`: the test set holds exactly 30 of the 1-cluster
    simulations; the other strata split half and half (odd remainder to tuning).
  - `test_split_is_deterministic`: the same seed gives the same lists.
- [ ] **Step 2: Run** `~/.pixi/bin/pixi run pytest tests/test_subclonal_s1_split_script.py -v`
  → FAIL.
- [ ] **Step 3: Implement** `split_simulations` and a `main` that writes
  `docs/validation/subclonal_s1_split.json`. Implement `S1Spec` / `load_s1` and write
  `subclonal_checks.json` with the values above.
- [ ] **Step 4: Run** the tests → PASS. Run the script once in the `clone` env and commit its
  output.
- [ ] **Step 5: Write `docs/validation/subclonal-checks.md`** in the style of
  `docs/validation/evolution-checks.md`. Cover:
  - spec §5 verbatim: data, truth definitions, the two sweeps, the tuning rule, marks S1a-S1e,
    minimum data, outcomes, and the secondary comparison;
  - the split file's sha256;
  - "Approval: pending".
- [ ] **Step 6: Commit**, then **stop and ask Harry to approve the marks**. On approval, set
  `approval_commit` in `subclonal_checks.json` to that commit's hash and commit
  (`docs(validation): S1 approved by Harry`). Tasks 2-7 may proceed before approval; Task 8 may
  not.

### Task 2: Mutation reader

**Files:**
- Create: `src/onca/ingest/mutations.py`
- Test: `tests/test_mutations.py`, fixtures `tests/data/mutations_small.maf`,
  `tests/data/mutations_mutect2.vcf` (two samples, `AD`),
  `tests/data/mutations_strelka.vcf` (no `AD`)

**Interfaces:**
- Produces:
  - `class SNV(BaseModel)` (frozen): `chromosome: str` (no `chr`), `position: int`, `ref: str`,
    `alt: str`, `ref_count: int`, `alt_count: int`;
  - `class MutationSet(BaseModel)` (frozen): `snvs: tuple[SNV, ...]`, `source_format:
    Literal["maf","vcf"]`, `sample: str | None`, `input_sha256: str`, `notes: tuple[str, ...]`
    (dropped-row counts);
  - `read_mutations(path: Path, sample: str | None = None) -> MutationSet`. It raises
    `onca.errors.InputError` with a plain message.

- [ ] **Step 1: Write failing tests:**
  - `test_maf_reads_counts`: the MAF fixture gives the expected SNV count. Indels, chrX and
    alt = 0 are dropped, with a note per category.
  - `test_vcf_ad_reads_named_sample`: `sample="TUMOR"` reads `AD` from that column. FILTER
    `germline` rows are dropped.
  - `test_two_sample_vcf_needs_sample_choice` (Review Focus 1): no `sample` → `InputError`
    whose message names `NORMAL` and `TUMOR`.
  - `test_vcf_without_ad_explains`: the Strelka fixture → `InputError` mentioning `AD` and MAF
    `t_ref_count`/`t_alt_count`.
  - `test_duplicates_dropped` and `test_chr_prefix_stripped`.
  - `test_gzip_inputs`: `.maf.gz` and `.vcf.gz` read the same as plain files.
- [ ] **Step 2: Run** `~/.pixi/bin/pixi run pytest tests/test_mutations.py -v` → FAIL.
- [ ] **Step 3: Implement `read_mutations`.** Detect the format by suffix, or by the header line
  (`##fileformat=VCF` versus a MAF header row containing `t_alt_count`). Parse VCF with the
  standard library (`gzip`, `csv`), not a new dependency. Multi-allelic VCF rows are split per
  alt, with `AD[i]`.
- [ ] **Step 4: Run** the tests → PASS.
- [ ] **Step 5: Commit** `feat(ingest): read mutations from MAF or VCF with AD`.

### Task 3: Subclonal core (conversion, gate, PyClone-VI backend, reading rules)

**Files:**
- Create: `src/onca/subclonal/__init__.py`, `convert.py`, `backend.py`, `evidence.py`
- Create: `src/onca/data/subclonal_cutoffs.json`. Contents: `{"status": "provisional",
  "min_snvs": 100, "min_nrpcc": 10, "cluster_share": 0.05, "clonal_fraction_uncertainty": 0.15,
  "source": "clone test 2026-12-09 (provisional)"}`
- Modify: `pixi.toml` (dependency route, Step 1)
- Test: `tests/subclonal/test_convert.py`, `test_evidence.py`, `test_backend.py`

**Interfaces:**
- Consumes: `MutationSet` (Task 2), `TumourProfile` (`onca.models`).
- Produces:
  - `convert.join_segments(ms: MutationSet, profile: TumourProfile) -> tuple[pd.DataFrame,
    list[str]]`. The columns are those `clone_test_run.pyclone_input` writes, plus
    `chromosome`, `position`. The list holds notes (dropped counts, the low-overlap note).
  - `convert.nrpcc(table: pd.DataFrame, purity: float, ploidy: float) -> float`.
  - `backend.pyclone_available() -> bool`.
  - `backend.run_pyclone(table: pd.DataFrame, seed: int = 20261209, timeout_s: int = 1800) ->
    pd.DataFrame`. It returns PyClone-VI's results table and raises `ToolError` on failure or
    timeout. It finds `pyclone-vi` with `shutil.which`, as `r_runner` finds `Rscript`.
  - `evidence.SubclonalEvidence(BaseModel)`:
    - `answer: Literal["yes","no","not_enough_data"]`
    - `reasons: list[str]`
    - `clonal_fraction: float | None`
    - `uncertainty: float | None`
    - `n_snvs: int`
    - `nrpcc: float | None`
    - `purity_used: float | None`
    - `purity_source: Literal["user","caller","none"]`
    - `assay: Literal["wgs","exome","panel","not_stated"]`
    - `snv_ccfs: list[float]` (the fitted SNVs' cellular prevalence, 3 dp; no positions)
    - `pyclone_version: str | None`
    - `cutoffs: dict[str, float | str]` (a copy of the file used)
    - `validated: bool`
    - `qc_flags: list[str]`
  - `evidence.compute_subclonal(profile, ms, ploidy: float | None, qc: QCVerdict | None, assay:
    str, cutoffs: dict | None = None, run=backend.run_pyclone) -> SubclonalEvidence`. The `run`
    argument is injectable so tests use a fake.
  - `evidence.load_cutoffs() -> dict`.

- [ ] **Step 1: Dependency route** (spec §6.4).
  - Add `pyclone-vi = "*"` to `[dependencies]`, run `~/.pixi/bin/pixi install`, and compare the
    default environment's package list with `HEAD:pixi.lock`. Use the comparison from the clone
    test: parse `environments.default.packages.linux-64`.
  - Identical apart from the additions → keep it, and remove the `clone` feature's duplicate.
  - Any existing version changed → revert `pixi.toml`/`pixi.lock`. PyClone-VI then stays in
    the `clone` environment, and the README says to run `pixi run -e clone onca analyse …` for
    subclonal evidence.
  - Record the outcome in the methods log.
- [ ] **Step 2: Write failing tests:**
  - `test_convert.py`:
    - `test_join_drops_unsegmented_and_zero_cn` (counts in notes);
    - `test_chr_prefix_mismatch_still_joins` (Review Focus 2);
    - `test_low_overlap_note` (Review Focus 3);
    - `test_nrpcc_formula`: depth 40, purity 0.5, ploidy 2 → 40 × 0.5 / (1 + 1) = 10.0.
  - `test_evidence.py`, with a fake `run` returning hand-built PyClone-VI tables:
    - `test_yes_when_subclonal_cluster_counts`: clusters at 1.0 (700 SNVs) and 0.5 (300) →
      `yes`, clonal fraction 0.70.
    - `test_no_when_only_clonal`.
    - `test_small_cluster_below_share_ignored`: a 0.4 cluster with 3% of SNVs at share 0.05 →
      `no`.
    - `test_collapse_guard`: one cluster at 0.8 → `not_enough_data` with reason
      `The fit could not separate a clonal group.`
    - `test_gate_reasons`: one test per gate, each with its exact reason line from Global
      Constraints. The fake `run` must not be called when a pre-fit gate refuses.
    - `test_assay_rule_b`: assay `exome` → `qc_flags` contains `INPUT_OUTSIDE_VALIDATION`, and
      `validated` is False even when the status file says validated (patch the status).
    - `test_cap_10000_seeded`: 12,000 SNVs → the fake receives 10,000, and the same 10,000 on
      rerun.
    - `test_purity_one_and_source_recorded` (Review Focus 4).
  - `test_backend.py`:
    - `test_backend_missing_and_failing` (Review Focus 5): `which` returns None →
      `pyclone_available()` is False and `compute_subclonal` gives the "not installed" reason.
      A failing subprocess gives `The fit failed: …`.
    - `test_real_pyclone_small` (marked `@pytest.mark.skipif(not pyclone_available())`): 300
      simulated SNVs at two CCFs → `yes`.
- [ ] **Step 3: Run** `~/.pixi/bin/pixi run pytest tests/subclonal -v` → FAIL.
- [ ] **Step 4: Implement.**
  - Move the clone test's `pyclone_input` logic into `convert.join_segments`, and make
    `clone_test_run.py` import it, so the S1 script and the product share one conversion.
  - Validated = `feature_validated("subclonal.presence")` and no `INPUT_OUTSIDE_VALIDATION`.
  - `pyclone_version` comes from `pyclone-vi --version`.
- [ ] **Step 5: Run** the tests → PASS. Also run `pytest tests/test_clone_test*` if present, and
  rerun `clone_test_compare` on the saved fits to confirm the numbers are unchanged.
- [ ] **Step 6: Commit** `feat(subclonal): conversion, gate, PyClone-VI backend and reading
  rules`.

### Task 4: Analysis, saved results, CLI and validation status

**Files:**
- Modify: `src/onca/results.py`: add `subclonal: SubclonalEvidence | None = Field(default=None,
  description="Subclonal evidence from the user's mutations; None when no mutation file was
  given or for older analyses")`.
- Modify: `src/onca/evidence/build.py`: `run_analysis_with_evidence(..., *, mutations:
  MutationSet | None = None, assay: str = "not_stated")`. Compute after `qc` and `type_panel`.
  Ploidy = `profile.ploidy` or the ploidy tool's value.
- Modify: `src/onca/evidence/model.py` and `build.py`: a new evidence table `snvs` (columns
  `chromosome, position, ref, alt, ref_count, alt_count, major_cn, minor_cn, ccf`; local
  only).
- Modify: `src/onca/cli.py` (`analyse`): add these options:
  - `--mutations PATH`
  - `--mutation-sample NAME`
  - `--assay [wgs|exome|panel|not_stated]` (default `not_stated`)
- Modify: `src/onca/data/validation_status.json`: add `subclonal.presence` and
  `subclonal.clonal_fraction` with `"validated": false` and evidence `"check S1 not yet run
  (spec 2026-12-09)"`.
- Modify: `docs/contracts/results.schema.json` (regenerated).
- Test: `tests/test_analysis_subclonal.py`, `tests/test_cli.py` (extend)

**Interfaces:**
- Consumes: `read_mutations` (Task 2), `compute_subclonal` (Task 3).
- Produces: `AnalysisResults.subclonal`, and the evidence table `snvs`.

- [ ] **Step 1: Write failing tests:**
  - `test_no_mutations_gives_none`.
  - `test_mutations_saved_and_reloaded`: results.json round-trips `subclonal` (fake backend via
    monkeypatch).
  - `test_old_results_without_subclonal_load`.
  - `test_schema_file_current`: the existing schema test covers this.
  - `test_cli_mutations_and_assay_flags`: CliRunner run → results.json has
    `subclonal.assay == "exome"`.
  - `test_cli_mutation_error_is_plain`: the two-sample VCF without `--mutation-sample` exits 2
    with the sample names.
  - `test_snvs_table_written_not_in_chat_summary`: the `snvs` table exists in the bundle, and
    no position appears in `summaries` output.
- [ ] **Step 2: Run** → FAIL.
- [ ] **Step 3: Implement**, then regenerate the schema with
  `~/.pixi/bin/pixi run python scripts/write_results_schema.py`.
- [ ] **Step 4: Run** the tests, then the full suite → PASS.
- [ ] **Step 5: Commit** `feat(subclonal): computed and saved at analysis time; CLI flags`.

### Task 5: Browser upload

**Files:**
- Modify: `src/onca/ui/routes_analyse.py`: `start_analysis` gains these inputs, passed through
  `_analyse` / `_analyse_stored`:
  - `mutations: UploadFile | None = File(None)`
  - `mutation_sample: str = Form("")`
  - `assay: str = Form("not_stated")`

  The stored mutation file is removed afterwards, like the segments. Its copy goes to
  `ui/inputs/<name>/` beside the segments copy.
- Modify: `src/onca/ui/templates/` (the analyse form): an optional second file slot labelled
  `Mutations (optional): MAF or VCF with read depths`, and an assay select labelled `Data type`
  with options `Not stated`, `Whole genome`, `Exome`, `Panel`.
- Modify: `src/onca/ui/uploads.py`: allow `.maf`, `.vcf`, `.gz` for the mutation slot, with the
  same size limits.
- Test: `tests/ui/test_upload_mutations.py`

- [ ] **Step 1: Write failing tests:**
  - `test_form_has_mutation_slot_and_assay`;
  - `test_upload_with_mutations_runs` (fake backend; the job finishes and the analysis has
    `subclonal`);
  - `test_upload_without_mutations_unchanged`;
  - `test_mutation_file_removed_after_job`;
  - `test_bad_assay_value_rejected` (400 with a plain message).
- [ ] **Step 2: Run** → FAIL. **Step 3: Implement.** **Step 4: Run** → PASS.
- [ ] **Step 5: Commit** `feat(ui): optional mutation upload and data type`.

### Task 6: Display — report, CLI line, browser block, histogram, comparison page

**Files:**
- Create: `src/onca/subclonal_display.py`. It provides:
  - `subclonal_lines(results) -> list[str]`, all exact copy;
  - `cli_line(results) -> str`, one line: `Subclonal evidence: {yes|no|not enough data}` (+
    `, clonal fraction ~{cf:.2f}` when there is one);
  - `subclonal_markdown(results) -> str`.
- Modify: `src/onca/agent/report.py` (subsection after the TCGA comparison), `src/onca/cli.py`
  (print `cli_line` after the type-panel line), `src/onca/ui/views.py` plus the analysis
  template (block after the TCGA block), and `src/onca/figures/` (fig9: an Altair histogram of
  `snv_ccfs`, bin width 0.05, rule at 0.9, the exact caption; in `onca plot` and the browser
  figures).
- Modify: `src/onca/compare/model.py` (`subclonal: list[SubclonalSide] = []`),
  `src/onca/compare/output.py`, and `src/onca/ui/routes_compare.py`: one column per tumour with
  answer, clonal fraction, nrpcc, n, and the badge.
- Test: `tests/test_subclonal_display.py`, `tests/figures/test_subclonal_figure.py`,
  `tests/compare/test_subclonal_compare.py`

- [ ] **Step 1: Write failing tests:**
  - `test_lines_yes_exact_copy`, `test_lines_refusal_each_reason`, `test_lines_no_mutations`
    and `test_lines_old_analysis`: exact strings from Global Constraints.
  - `test_never_mentions_count`: for every fixture, no line matches
    `r"\b(\d+|one|two|three)\s+(sub)?clones?\b"`.
  - `test_badge_not_validated_for_exome`.
  - `test_fig9_has_rule_and_caption`.
  - `test_compare_mixes_old_and_new` (an old result shows the "not available" line).
- [ ] **Step 2: Run** → FAIL. **Step 3: Implement.** **Step 4: Run** → PASS, then the full suite.
- [ ] **Step 5: Commit** `feat(subclonal): shown in report, CLI, browser, figures and comparison`.

### Task 7: Chat values and grounding

**Files:**
- Modify: `src/onca/agent/summaries.py`. Add `_subclonal_values(results, values, id_prefix,
  exploratory) -> list[str]`, following `_panel_values`, with these value ids:
  - `subclonal:answer` (display `yes` / `no` / `not enough data`)
  - `subclonal:clonal_fraction`
  - `subclonal:nrpcc`
  - `subclonal:n_snvs`

  Each `validated` follows `SubclonalEvidence.validated`. Add a `subclonal: list[str]` field
  to the summary model.
- Modify: `src/onca/agent/glossary.json`: entries `g:subclonal_evidence` and `g:nrpcc` in plain
  words. Neither says anything about outlook or clone counts.
- Test: `tests/agent/test_subclonal_chat.py`

- [ ] **Step 1: Write failing tests:**
  - `test_values_are_slots_only`: no raw number appears in the text sent to the model.
  - `test_no_positions_in_payload`.
  - `test_refusal_reason_in_lines`.
  - `test_clone_count_claim_removed`: a model claim `There are two clones.` is removed by
    grounding (the number-in-words rule).
  - `test_policy_blocks_outlook_with_subclonal`: `A subclonal population means a poor outlook.`
    → `outside Onca's scope`.
- [ ] **Step 2: Run** → FAIL. **Step 3: Implement.** **Step 4: Run** → PASS.
- [ ] **Step 5: Commit** `feat(chat): grounded subclonal evidence values`.

### Task 8: Run check S1 and set cut-offs and badges (needs Task 1 approval)

**Files:**
- Create: `scripts/validation/subclonal_s1.py`
- Modify (outputs): `src/onca/data/subclonal_cutoffs.json`, `src/onca/data/subclonal_checks.json`
  (results), `src/onca/data/validation_status.json`, `docs/validation/subclonal-checks.md`
  (results section), `docs/methods-and-changes-log.md`
- Test: `tests/test_subclonal_s1_script.py`

**Interfaces:**
- Consumes: `load_s1()` (Task 1), `convert.join_segments`, `backend.run_pyclone`, the reading
  rules in `evidence` (Task 3), and `clone_test_sim.read_sim`'s file readers.
  `clone_test_sim.clonal_segments` stays unchanged, so the logged clone-test numbers still
  reproduce. S1 adds its own `dominant_segments(seg) -> pd.DataFrame`, which keeps every segment
  and takes the largest-CCF row where copy number is subclonal (spec §5, Harry's choice).
- Produces:
  - `thin_reads(alt: np.ndarray, ref: np.ndarray, factor: float, rng) -> tuple[np.ndarray,
    np.ndarray]` (binomial);
  - `choose_cutoffs(tuning: pd.DataFrame, spec: S1Spec) -> dict | None`;
  - `score_marks(test: pd.DataFrame, cutoffs: dict, spec: S1Spec) -> dict`.

- [ ] **Step 1: Write failing tests on small synthetic tables:**
  - `test_dominant_segments_keeps_subclonal_with_largest_ccf`;
  - `test_refuses_without_approval_commit` (exit 2, as `pcawg_timing._refuse_unapproved`);
  - `test_thin_reads_expected_depth`;
  - `test_choose_cutoffs_smallest_passing_grid_value` and
    `test_choose_cutoffs_none_when_nothing_passes`;
  - `test_share_tie_prefers_5pct`;
  - `test_truth_definitions` (2% clonal rule, 10% clear subclone);
  - `test_min_data_counts_distinct_sims`;
  - `test_score_marks_counts_collapse_separately` (S1a-c exclude refused cases; S1d is their
    share).
- [ ] **Step 2: Run** → FAIL. **Step 3: Implement.** **Step 4: Run** → PASS.
- [ ] **Step 5: Run the tuning sweeps** in the background (`clone` or default env per Task 3).
  Record the chosen cut-offs in the methods log **before** opening the test set, and commit
  that log entry.
- [ ] **Step 6: Run the test set once.** Write marks, n, and the verdict (pass / fail / not
  enough data) to `subclonal_checks.json` and the checks doc.
  - Pass → both validation status keys become validated, and the cut-offs file is set from S1
    with `status: "S1"`. The uncertainty is 0.15, or the measured 80% interval if tighter.
  - Otherwise → the status stays not validated. The cut-offs file still takes the tuned values
    if they exist, with `status: "S1 failed"`.
  - Run the secondary real-tumour comparison (held-out PCAWG, Dentro), descriptive only.
- [ ] **Step 7: Bring the verdict to Harry before committing status changes.** Then commit
  `docs(validation): check S1 results`.

### Task 9: Real-tumour check, full suite, methods log

- [ ] **Step 1:** `onca analyse` on two PCAWG tumours not used in the clone test or S1:
  segments from the cohort, mutations written to a MAF from `pcawg_snvs.parquet`, with `--assay
  wgs`. Also run one exome-like input (a MAF thinned to 150 SNVs, `--assay exome`). Record the
  outputs in a table in the methods log.
- [ ] **Step 2:** `~/.pixi/bin/pixi run lint` and `~/.pixi/bin/pixi run test` → all pass. Record
  the counts.
- [ ] **Step 3:** Update the spec header if anything was decided along the way. Commit
  `docs: methods log for subclonal evidence`.
