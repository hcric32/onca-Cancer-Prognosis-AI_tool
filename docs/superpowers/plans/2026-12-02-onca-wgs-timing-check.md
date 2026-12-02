# Whole-genome gain-timing check (PCAWG open tier) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Run check 1's question (Onca copy-number gain labels vs MutationTimeR) on the PCAWG ICGC open whole genomes as a new pre-registered check "1w", and decide `evolution.timing.gain` by rule B.

**Architecture:** PCAWG files are adapted into the shapes the existing TCGA pipeline already reads: ASCAT-format segment files, a `selected` tumour frame and an SNV frame. So `build_evolution_paths._row`, `mutation_timing_pooled.run_all` and `timing_check.build_event_table` / `check1` run unchanged. A registry addendum file holds check 1w and rule B, and the frozen `evolution_checks.json` is never edited. A blinded sanity gate must pass before any label–timing comparison is computed.

**Tech Stack:** Python 3.12 (pandas, httpx, openpyxl, pyarrow), R MutationTimeR via the existing `mutation_timing_pooled.R`, pixi in WSL.

**Spec:** `docs/superpowers/specs/2026-12-02-onca-wgs-timing-check-design.md` (approved 24ec7e7)

## Global Constraints

- Branch `m1c-wgs-timing` off `main`, in place (no worktree).
- Tests: WSL `cd /mnt/c/Users/Harry/OneDrive/Desktop/ideas/onca && ~/.pixi/bin/pixi run pytest <paths>`. Ruff ONLY as `.pixi/envs/default/bin/ruff check <files>` and `.pixi/envs/default/bin/ruff format --check <files>`. Never `pixi run ruff format` (it reformats the whole repo, plan docs included).
- `src/onca/data/evolution_checks.json` stays byte-identical. Check 1's marks, n floors, clarity rule and SNV minimum are not changed.
- Check 1w marks are check 1's, verbatim: agreement ≥ 0.80 **and** κ ≥ 0.60, ≥ 100 clear gain events from ≥ 20 tumours, ≥ 10 per mutation-timing class.
- Rule B: `evolution.timing.gain` validated **iff** 1w outcome is `pass` **and** check 1 outcome is not `fail` and not `kappa_undefined`.
- 1w outcomes: `pass`, `fail`, `not_enough_data`, `kappa_undefined`, `not_run`. `not_run` = data gate stopped, sanity gate failed twice, or a missing input. Under rule B, `not_run` counts like `not_enough_data`.
- GRCh37 throughout; Onca arms from `arms(GenomeBuild.GRCH37)`. Chromosomes are written without a `chr` prefix, as in the TCGA ASCAT files.
- All data goes under `ONCA_DATA_DIR/validation/pcawg/` (`onca.config.data_dir()`); nothing downloaded is committed. Downloads are resumable with sha256 in a manifest.
- No SNV is timed (Task 6) before Harry approves the pre-declaration (Task 4 HUMAN GATE).
- Downloaded files are untrusted: parse them, never execute them; xlsx is read with openpyxl via pandas.
- GRITIC is reported only. It never changes any outcome.

## Review Focus

1. **A donor with several ICGC aliquots** (multi-region/metastasis) must yield exactly one kept aliquot, by the spec rule: the aliquot in `wgdMrcaTiming.txt`, else the sample sheet's primary. Pinned by `test_one_aliquot_per_donor` (Task 2).
2. **Consensus CN rows with NA major/minor** (they exist in PCAWG consensus files) must be dropped and counted, not crash `load_profile` or become 0:0 homdels. Pinned by `test_na_segments_dropped_and_counted` (Task 2).
3. **The blinded order:** running the PCAWG timing check without a passing `sanity_gate.json` must write only a `not_run` summary, with no events table. Pinned by `test_pcawg_check_refuses_without_sanity_pass` (Task 7).
4. **Rule B with check 1 failing** must give not validated even when 1w passes. Check 1 at `not_enough_data` plus 1w `pass` must give validated, with an `owner_exception` on both check-1 records, so that `onca.validation_status._load` accepts it. Pinned by `test_rule_b_matrix` and `test_rule_b_records_load` (Task 5).
5. **MAF rows for aliquots outside the cohort, MNVs/indels, and missing counts** must be filtered while streaming, without loading the 0.93 GB file whole. Pinned by `test_parse_maf_filters` (Task 2), which uses a chunk size smaller than the fixture.

---

### Task 1: Fetch the open PCAWG SNV, biospecimen, clinical and GRITIC files

**Files:**
- Modify: `scripts/validation/pcawg_gate.py` (`PREFIXES`, `WANTED_SUFFIXES`; add `fetch_gritic`)
- Test: `tests/test_pcawg_gate.py`

**Interfaces:**
- Produces: files under `pcawg_dir()`, at the same relative paths as their bucket keys (as now). GRITIC lands at `pcawg_dir() / "gritic" / "PCAWG_timing_data.zip"`, with the Zenodo checksum verified. `fetch_gritic(client: httpx.Client, dest_dir: Path) -> Path`.

- [ ] **Step 1: Write failing tests**

```python
def test_select_downloads_includes_snv_and_biospecimen_files():
    keys = [f"PCAWG/{k}" for k in (
        "consensus_snv_indel/final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz",
        "consensus_snv_indel/final_consensus_snv_indel_passonly_icgc.public.tgz",
        "consensus_snv_indel/README.md",
        "donors_and_biospecimens/pcawg_sample_sheet.tsv",
        "donors_and_biospecimens/pcawg-exclusion-list.xlsx",
        "donors_and_biospecimens/pcawg-grey-list.xlsx",
        "clinical_and_histology/pcawg_donor_clinical_August2016_v9.xlsx",
        "clinical_and_histology/README.md",
    )]
    got = {d["Key"] for d in select_downloads([{"Key": k, "Size": 1} for k in keys])}
    assert got == set(keys) - {"PCAWG/consensus_snv_indel/final_consensus_snv_indel_passonly_icgc.public.tgz"}

def test_fetch_gritic_rejects_checksum_mismatch(tmp_path):  # httpx.MockTransport: record JSON lists
    ...  # file PCAWG_timing_data.zip with checksum "md5:<x>", body bytes whose md5 differs
    with pytest.raises(GateError, match="checksum"):
        fetch_gritic(client, tmp_path)
```

- [ ] **Step 2: Run, expect FAIL** — `pixi run pytest tests/test_pcawg_gate.py -v`.
- [ ] **Step 3: Implement.** Add `"PCAWG/consensus_snv_indel/"`, `"PCAWG/donors_and_biospecimens/"` and `"PCAWG/clinical_and_histology/"` to `PREFIXES`, and the seven suffixes above to `WANTED_SUFFIXES`. Not the `.tgz` (it is a VCF duplicate) and not `wig_files`. `fetch_gritic` reads `https://zenodo.org/api/records/12010145`, finds the entry whose key is `PCAWG_timing_data.zip`, downloads it with the existing `download()` retry loop, and checks the `md5:` checksum. `main` gains `--gritic` (default on). Keep `MAX_DOWNLOAD_BYTES`.
- [ ] **Step 4: Run tests, expect PASS.** Ruff check/format --check on both files.
- [ ] **Step 5: Data run (WSL):** `pixi run python -m scripts.validation.pcawg_gate`. Expect the MAF ≈ 925,418,964 bytes and the GRITIC zip ≈ 261 MB, with each sha256 in the manifest. Put the sizes in the report.
- [ ] **Step 6: Commit** `feat(validation): fetch open PCAWG SNVs, biospecimen, clinical and GRITIC files`.

### Task 2: PCAWG cohort adapter (aliquots, segments, SNVs, sex)

**Files:**
- Create: `scripts/validation/pcawg_cohort.py`
- Test: `tests/test_pcawg_cohort_script.py` (small in-memory fixtures; tar fixture built in `tmp_path`)

**Interfaces:**
- Consumes: Task 1 files; `consensus.20170217.purity.ploidy.txt.gz`; `consensus.20170119.somatic.cna.icgc.public.tar.gz`; `2018-07-24-wgdMrcaTiming.txt`.
- Produces:
  - `select_aliquots(cn_ids: set[str], purity: pd.DataFrame, maf_ids: set[str], sample_sheet: pd.DataFrame, timing: pd.DataFrame, exclusion: set[str], grey: set[str]) -> tuple[pd.DataFrame, dict[str, int]]`. Returns the cohort frame and drop counts keyed `no_cn`, `no_purity`, `no_snvs`, `excluded_list`, `not_kept_for_donor`.
  - `segments_to_ascat(seg: pd.DataFrame, name: str) -> tuple[pd.DataFrame, int]`. Returns (ASCAT frame with columns `sample, chr, startpos, endpos, nMajor, nMinor`, the number of NA rows dropped).
  - `parse_maf(path: Path, keep: set[str], chunksize: int = 500_000) -> pd.DataFrame`. Columns `barcode16, chr, pos, ref, alt, t_ref_count, t_alt_count`. `barcode16` is the aliquot uuid (the name `run_all` keys on).
  - `donor_sex(clinical: pd.DataFrame) -> dict[str, str]`. icgc_donor_id → `"XX"` / `"XY"`; unknown is left out.
  - `main(argv) -> int`. Writes `pcawg_dir()/cohort/`: `cohort.tsv` (columns `name, donor, cancer_type, purity, ploidy, sex, wgd_status, wgd_uncertain, grey_listed, star_mean, n_na_segments`), `segments/<name>.segments.txt` (ASCAT format, tab-separated), `pcawg_snvs.parquet`, `cohort_counts.json`.

- [ ] **Step 1: Write failing tests**

```python
def test_one_aliquot_per_donor():
    # donor D1 has aliquots a1 (in timing table) and a2 (sample sheet primary, not in timing) -> a1
    # donor D2 has a3 (metastasis) and a4 (primary), neither in timing -> a4
    cohort, drops = select_aliquots(...)
    assert sorted(cohort["name"]) == ["a1", "a4"]
    assert drops["not_kept_for_donor"] == 2

def test_exclusion_list_dropped_grey_list_kept_and_flagged():
    cohort, drops = select_aliquots(..., exclusion={"a1"}, grey={"a4"})
    assert "a1" not in set(cohort["name"]) and drops["excluded_list"] == 1
    assert cohort.set_index("name").loc["a4", "grey_listed"] == True  # noqa: E712

def test_na_segments_dropped_and_counted():
    seg = pd.DataFrame({"chromosome": ["1", "1", "X"], "start": [1, 101, 1], "end": [100, 200, 50],
                        "total_cn": [3, None, 2], "major_cn": [2, None, 1],
                        "minor_cn": [1, None, 1], "star": [3, 1, 2]})
    out, n_na = segments_to_ascat(seg, "a1")
    assert n_na == 1 and list(out.columns) == ["sample", "chr", "startpos", "endpos", "nMajor", "nMinor"]
    assert out["nMajor"].tolist() == [2, 1] and out["chr"].tolist() == ["1", "X"]

def test_parse_maf_filters(tmp_path):
    # gzipped fixture, 7 rows: SNP kept; DNP, INS dropped; aliquot not in keep dropped;
    # t_alt_count NA dropped; "chr2" normalised to "2"; a second kept SNP on another chunk
    df = parse_maf(path, keep={"u1"}, chunksize=2)
    assert len(df) == 2 and set(df["chr"]) == {"1", "2"}
    assert list(df.columns) == ["barcode16", "chr", "pos", "ref", "alt", "t_ref_count", "t_alt_count"]

def test_donor_sex_maps_and_omits_unknown():
    assert donor_sex(pd.DataFrame({"icgc_donor_id": ["D1", "D2", "D3"],
                                   "donor_sex": ["female", "male", None]})) == {"D1": "XX", "D2": "XY"}
```

- [ ] **Step 2: Run, expect FAIL.**
- [ ] **Step 3: Implement.** MAF columns used: `Tumor_Sample_Barcode`, `Variant_Type`, `Chromosome`, `Start_position`, `Reference_Allele`, `Tumor_Seq_Allele2`, `t_ref_count`, `t_alt_count`. Read the README and the header first, and match column names case-insensitively, because PCAWG spells `Start_position`. Read in `usecols` chunks. Keep `Variant_Type == "SNP"` and aliquots in `keep`, with both counts present. The sample sheet joins aliquot → donor and specimen type: "Primary tumour" is primary. The exclusion and grey list xlsx files give aliquot or donor ids. Read the sheets to see which, and drop by whichever id they carry. Purity/ploidy/wgd come from the purity table. `cancer_type` is the timing table's `tissue`, else the sample sheet's `dcc_project_code`; record per source how many were filled in `cohort_counts.json`. `star_mean` is the length-weighted mean `star`, reported only. Segment files are written atomically (`.part` then rename).
- [ ] **Step 4: Run tests, expect PASS;** ruff.
- [ ] **Step 5: Data run (WSL):** `pixi run python -m scripts.validation.pcawg_cohort`. Report: kept aliquots by histology, drop counts, SNVs per aliquot (median and quartiles), NA-segment total, and how many have unknown sex.
- [ ] **Step 6: Commit** `feat(validation): PCAWG open cohort adapter (aliquots, ASCAT-format segments, SNVs)`.

### Task 3: Onca labels on PCAWG copy number

**Files:**
- Create: `scripts/validation/pcawg_labels.py`
- Test: `tests/test_pcawg_labels_script.py`

**Interfaces:**
- Consumes: `build_evolution_paths._tools`, `_row`, `_excluded`, `META`; `load_evolution_registry().high_ploidy`; Task 2 `cohort.tsv` and `segments/`.
- Produces: `load_pcawg_rows(cohort: pd.DataFrame, seg_dir: Path, limit: int | None = None) -> pd.DataFrame`, and `main` writing `pcawg_dir()/evolution_labels_pcawg.tsv`. Its columns follow `evolution_labels.tsv` (META, then sorted `ev:` columns), plus `wgd_status_pcawg`, `wgd_uncertain`, `grey_listed`.

- [ ] **Step 1: Failing tests:** `test_labels_columns_match_tcga_layout`. A two-aliquot cohort with tiny ASCAT files: one 2:2 everywhere with a 4:2 arm, one diploid. Assert META columns come first, `wgd` is True for the first, `excluded` is filled by `_excluded`, and the extra PCAWG columns are present. Also `test_missing_segment_file_skipped_and_logged`.
- [ ] **Step 2: Run, expect FAIL.**
- [ ] **Step 3: Implement.** Mirror `build_evolution_paths.load_rows` without the TCGA `QC == Pass` prefilter; the spec's exclusion list stands in for it, and that filter already ran in Task 2. Each profile is built by `load_profile(seg_file, GenomeBuild.GRCH37, purity=..., ploidy=...)`, and `_row(name, cancer_type, profile, tools)` is reused. Then `df["excluded"] = _excluded(df, reg.high_ploidy)`. Do not write `evolution_paths.json`.
- [ ] **Step 4: Run tests, expect PASS;** ruff.
- [ ] **Step 5: Data run (WSL):** `pixi run python -m scripts.validation.pcawg_labels`. Report:
  - Onca-doubled, QC-pass and not-excluded count, by histology.
  - Onca-vs-PCAWG doubling agreement count.
  - Doubled tumours with ≥ 1 SNV.
  - **Stop rule:** fewer than 20 doubled tumours with SNVs → status BLOCKED. Record and stop the plan.
- [ ] **Step 6: Commit** `feat(validation): Onca evolution labels on PCAWG consensus copy number`.

### Task 4: Data-gate report, pre-declaration and addendum draft — HUMAN GATE

**Files:**
- Modify: `docs/validation/evolution-checks.md` (new section "Check 1w — whole-genome gain timing (PCAWG open tier) — pre-declared, awaiting approval")
- Create: `src/onca/data/evolution_checks_addendum_wgs.json` (`"approval_commit": null` until approved)

**Interfaces:**
- Produces: the addendum JSON, read by Task 5's loader:

```json
{
  "version": "2026-12-wgs.1",
  "approval_commit": null,
  "checks": [ {"id": "wgs_timing_gain_agreement", "group": "1w", "min_value": 0.8, "min_n": 100, "counts_toward_status": true, "...": "check 1 fields with PCAWG wording"},
              {"id": "wgs_timing_gain_kappa", "group": "1w", "min_value": 0.6, "min_n": 100, "counts_toward_status": true} ],
  "check_outcomes": [ "one row per 1w outcome: pass, fail, not_enough_data, kappa_undefined, not_run; status_key evolution.timing.gain" ],
  "rule_b": {"status_key": "evolution.timing.gain", "decides": "1w", "must_not_fail": "1",
             "owner_exception": "<text Harry approves>"},
  "sanity_gate": {"statistic": "spearman", "min_rho": 0.8, "min_n": 50,
                  "published_file": "evolution_and_heterogeneity/2018-07-24-wgdMrcaTiming.txt",
                  "published_column": "<set at gate>", "transform": "<none | set at gate>"},
  "gritic": {"clear_posterior": 0.8}
}
```

- [ ] **Step 1: Settle the must-verify items, from files only (no timing):**
  - The unit of `WGD.time`. The sample row shows `WGD.time 11.93` with `age 54`, which looks like years before diagnosis. Read `2018-07-25-timelineInfo.zip` and the evolution README.
  - The published quantity the sanity gate compares with our WGD-pool `time` (molecular time, 0–1). If only years exist, propose `transform` = `1 - WGD.time / age`, stating the acceleration caveat.
  - GRITIC genome build and how many cohort tumours it covers (`icgc_sample_id` join).
  - The bucket licence text, or its absence.
- [ ] **Step 2: Write the pre-declaration section.** It holds:
  - The Task 1–3 counts.
  - Every rule from the spec, steps 2–7.
  - The sanity-gate statistic, with the exact column and transform.
  - Rule B and the owner-exception text.
  - The five 1w outcome wordings, each with the "partly by construction" caveat.
  - The GRITIC clear rule.
  - A statement that nothing has been timed.
- [ ] **Step 3: Write the addendum JSON** to match it. Add `tests/test_evolution_registry_addendum.py::test_addendum_marks_equal_check1`: 1w `min_value` / `min_n` equal check 1's entries, and the frozen registry file sha256 is unchanged from `main`.
- [ ] **Step 4: Commit** `docs(validation): check 1w pre-declaration and registry addendum (awaiting approval)`.
- [ ] **Step 5: STOP — HUMAN GATE.** Harry approves the section and the addendum. Then set `approval_commit` to the Step 4 commit hash, change the heading to "APPROVED by Harry <date>", and commit `docs(validation): check 1w approved by Harry`. Tasks 5–9 run only after this.

### Task 5: Registry addendum loader, `not_run` outcome and rule B in the verdict runner

**Files:**
- Modify: `src/onca/evolution/registry.py` (`EvolutionCheck`: add `approval_commit: str | None = None`, `missing_summary_outcome: Literal["not_enough_data", "not_run"] = "not_enough_data"`; `OutcomeKind` += `"not_run"`; add `WgsAddendum` model and `load_wgs_addendum()`)
- Modify: `scripts/validation/evolution_verdicts.py`
- Test: `tests/test_evolution_verdicts_script.py`, `tests/test_evolution_registry_addendum.py`

**Interfaces:**
- Consumes: Task 4 addendum.
- Produces:
  - `load_wgs_addendum() -> WgsAddendum`, with fields `version`, `approval_commit`, `checks`, `check_outcomes`, `rule_b`, `sanity_gate`, `gritic`. `@cache`; the loader stamps each addendum check's `approval_commit` and sets `missing_summary_outcome="not_run"`.
  - `merged_registry(reg, add) -> EvolutionRegistry` (`model_copy` with checks and check_outcomes appended).
  - `apply_rule_b(result: dict, add: WgsAddendum) -> dict`. Adds `result["rule_b"] = {"status_key", "validated": bool, "outcome_1w", "outcome_1", "reason"}`, and when validated sets `owner_exception` on every group-1 record under the key.
  - `EXTRACTORS["wgs_timing_gain_agreement"] = _gain("agreement")`, `EXTRACTORS["wgs_timing_gain_kappa"] = _gain("kappa")`.
  - `SUMMARY_FILES["1w"] = "pcawg/timing_check_summary.json"`.

- [ ] **Step 1: Failing tests**

```python
@pytest.mark.parametrize("o1w,o1,valid", [
    ("pass", "not_enough_data", True), ("pass", "pass", True), ("pass", "fail", False),
    ("pass", "kappa_undefined", False), ("fail", "pass", False),
    ("not_enough_data", "pass", False), ("not_run", "pass", False)])
def test_rule_b_matrix(o1w, o1, valid): ...  # synthetic summaries producing each outcome

def test_summary_not_run_field_gives_not_run():
    # 1w summary {"not_run": "sanity gate failed twice"} -> group 1w outcome "not_run", reason kept

def test_missing_1w_summary_is_not_run_but_missing_group_1_stays_not_enough_data(): ...

def test_rule_b_records_load(tmp_path):
    # validated case: write {key: FeatureStatus(validated=True, checks=records)} and load it with
    # onca.validation_status._load(path) -> no ValueError; group-1 records keep status "not checked"
    # and carry owner_exception == addendum.rule_b["owner_exception"]; 1w records have
    # approval_commit == addendum.approval_commit

def test_frozen_registry_untouched():
    assert load_evolution_registry().checks == <the frozen file's checks parsed directly>
```

- [ ] **Step 2: Run, expect FAIL.**
- [ ] **Step 3: Implement.**
  - `not_run` goes into `OUTCOMES`, and into `PRECEDENCE` straight after `not_evaluable`.
  - In `judge_statistic`: a summary with a truthy `"not_run"` gives outcome `not_run` with that reason. A missing summary gives `check.missing_summary_outcome`.
  - `_record` maps `not_run` to `"not checked"` and uses `c.approval_commit or reg.approval_commit`.
  - `_values` group `"1w"` mirrors group `"1"`.
  - `decide_all` takes `addendum: WgsAddendum | None = None`, merges, runs, then calls `apply_rule_b`. `main` loads the addendum and **refuses to run (exit 2, message) if its `approval_commit` is null**.
  - The key's evidence is the 1w evidence, then the check-1 evidence, then one rule-B sentence ("validated under rule B: 1w passed and check 1 did not fail" or the reason it is not), joined by " | ".
- [ ] **Step 4: Run tests, expect PASS** (the full `tests/test_evolution_verdicts_script.py`, so the existing check 0–3a tests still pass); ruff; `pixi run mypy src`.
- [ ] **Step 5: Commit** `feat(validation): check 1w addendum, not_run outcome and rule B in verdicts`.

### Task 6: PCAWG pooled timing and the blinded sanity gate

**Files:**
- Create: `scripts/validation/pcawg_timing.py`
- Test: `tests/test_pcawg_timing_script.py`

**Interfaces:**
- Consumes: `mutation_timing_pooled.run_all(selected, snvs, seg_dir, out_dir, workers)`; Task 2 cohort/segments/SNVs; Task 3 labels; `load_wgs_addendum().sanity_gate`.
- Produces:
  - `select_pcawg(cohort: pd.DataFrame, labels: pd.DataFrame, snvs: pd.DataFrame) -> pd.DataFrame`. Columns `name, barcode16, purity, ploidy, cancer_type, n_snv, sex`; Onca `wgd` True, `excluded` empty, n_snv > 0; `barcode16 = name`.
  - `sanity_gate(pooled_dir: Path, published: pd.DataFrame, cfg: dict, attempt: int) -> dict`. Writes `pcawg_dir()/sanity_gate.json` = `{"attempt", "n", "rho", "outcome": "pass"|"fail"|"not_enough_data", "column", "transform"}`.
  - CLI: `python -m scripts.validation.pcawg_timing run [--workers N] [--limit N]` writes timing to `pcawg_dir()/mutation_timing_pooled/`; `python -m scripts.validation.pcawg_timing sanity --attempt {1,2}`.

- [ ] **Step 1: Failing tests:**
  - `test_select_pcawg_doubled_only`.
  - `test_sanity_gate_pass_fail_and_min_n`: synthetic pooled `wgd` rows against a published table. ρ ≥ 0.8 with n 50 → pass; n 49 → not_enough_data; a shuffled order → fail. The `transform` `"1 - WGD.time / age"` is applied when configured.
  - `test_sanity_refuses_attempt_3`.
  - `test_run_refuses_without_approved_addendum`.
- [ ] **Step 2: Run, expect FAIL.**
- [ ] **Step 3: Implement.**
  - `run` calls `run_all` unchanged; the resumable outputs are as for TCGA.
  - The sanity gate uses only `kind == "wgd"`, `status == "ok"` rows and `scipy.stats.spearmanr`, joined to the published table on `uuid` = name.
  - It never reads labels or arm rows. A comment says so, because that is the blinding.
  - `not_enough_data` at the sanity gate means check 1w is `not_run`, with reason "sanity gate not enough data".
- [ ] **Step 4: Run tests, expect PASS;** ruff.
- [ ] **Step 5: Data run (WSL, long; background):** `pixi run python -m scripts.validation.pcawg_timing run --workers 4`, then `... sanity --attempt 1`. Report the run summary and the sanity result.
  - **If attempt 1 fails:** status DONE_WITH_CONCERNS. Diagnose the adapter only (units, purity, coordinates), make one fix commit, and add a dated note to the methods log. Then re-run timing for affected tumours and `sanity --attempt 2`.
  - **If attempt 2 fails or is not_enough_data:** stop. Task 7 writes the `not_run` summary.
- [ ] **Step 6: Commit** `feat(validation): PCAWG pooled timing and blinded sanity gate`.

### Task 7: Check 1w — the PCAWG timing check

**Files:**
- Modify: `scripts/validation/timing_check.py` (`main`: `--cohort {tcga,pcawg}`; `write_outputs(..., run_check2: bool = True)`)
- Test: `tests/test_timing_check_script.py` (or the existing timing-check test file)

**Interfaces:**
- Consumes: Task 3 labels, Task 6 timing dir and `sanity_gate.json`.
- Produces: `pcawg_dir()/timing_check_summary.json`, in the same structure as TCGA's (so `_gain` reads it), with `"check2": {"skipped": "not run on PCAWG (spec non-goal)"}` and `"cohort": "pcawg"`; plus `timing_check_events.tsv`. The reported-only extras go under `"check1w_reported"`: `doubling_agree` (Onca wgd and `wgd_status_pcawg == "wgd"`), `doubling_agree_certain` (also `wgd_uncertain` False), `by_histology`, each a `_kind_stats` dict. On a missing or non-passing sanity gate the file holds only `{"cohort": "pcawg", "not_run": "<reason>"}`.

- [ ] **Step 1: Failing tests:**
  - `test_pcawg_check_refuses_without_sanity_pass`: no `sanity_gate.json`, and separately one with `"outcome": "fail"`, `"attempt": 2`. Assert only the `not_run` summary is written and no events file exists.
  - `test_pcawg_summary_shape`: a passing gate with fixture labels and pooled files. `check1.gain` is present, check2 is skipped, and the three reported-only subsets are present.
  - `test_tcga_default_unchanged`: the default args still write check2.
- [ ] **Step 2: Run, expect FAIL.**
- [ ] **Step 3: Implement.** `--cohort pcawg` sets the defaults:
  - labels `pcawg_dir()/evolution_labels_pcawg.tsv`
  - timing `pcawg_dir()/mutation_timing_pooled`
  - segment-timing `None`, so no weighted fallback (no per-segment run exists for PCAWG)
  - out-dir `pcawg_dir()`

  The sanity check happens **before** `build_event_table` is called.
- [ ] **Step 4: Run tests, expect PASS;** ruff.
- [ ] **Step 5: Data run (WSL):** `pixi run python -m scripts.validation.timing_check --cohort pcawg`. Report:
  - The `check1.gain` block: agreement, κ, n events, n tumours, the per-class counts and the ambiguity shares.
  - The reported subsets.
  - Do not interpret against the marks here; Task 9 does.
- [ ] **Step 6: Commit** `feat(validation): check 1w on PCAWG (timing check cohort option)`.

### Task 8: GRITIC cross-check (reported only)

**Files:**
- Create: `scripts/validation/gritic_crosscheck.py`
- Test: `tests/test_gritic_crosscheck_script.py`

**Interfaces:**
- Consumes: the GRITIC zip (`complete_route_table_PCAWG.tsv`, streamed from the zip, never extracted whole); the `uuid ↔ icgc_sample_id` columns of `wgdMrcaTiming.txt`; the Task 7 events table; `timing_check` dominant-state arm logic (reuse its helpers; no copies); `load_wgs_addendum().gritic["clear_posterior"]`.
- Produces: `arm_calls(routes: pd.DataFrame, arm_list, reg, clear: float) -> pd.DataFrame` (columns `case, arm, p_before, gritic_label`, with label `before` / `after` / `ambiguous`), and `pcawg_dir()/gritic_crosscheck_summary.json` = `{"onca_vs_gritic": stats, "mutationtimer_vs_gritic": stats, "n_joined", "build", "not_run": reason|None}`.

- [ ] **Step 1: Failing tests:**
  - `test_arm_calls_posterior_weighting`: two routes, probabilities 0.85 / 0.15, before / after → `before`; 0.6 / 0.4 → `ambiguous`.
  - `test_not_run_when_build_not_grch37_or_no_join`.
- [ ] **Step 2: Run, expect FAIL.**
- [ ] **Step 3: Implement.** "Gain before WGD" for a route is read the way `gritic_analysis/arm_pre_post.py` reads it: the gain node's `Timing` < `WGD_Timing`. Weight by `Probability`, normalised per segment. Map segments to arms with the dominant-state rule. Statistics use `_kind_stats` on the joined frame.
- [ ] **Step 4–6:** Run the tests and ruff. Data run: `pixi run python -m scripts.validation.gritic_crosscheck`. Commit `feat(validation): GRITIC cross-check for check 1w (reported only)`.

### Task 9: Verdict, status, results docs and methods log

**Files:**
- Modify: `src/onca/data/validation_status.json` (`evolution.timing.gain` only)
- Modify: `docs/validation/evolution-checks.md` (new "Results — check 1w (PCAWG), <date>" section)
- Modify: `docs/methods-and-changes-log.md` (dated entry)

- [ ] **Step 1: Run** `pixi run python -m scripts.validation.evolution_verdicts`. Read `groups["1w"]`, `groups["1"]` and `rule_b` from `evolution_verdicts.json`.
- [ ] **Step 2: Copy into `validation_status.json["evolution.timing.gain"]`:**
  - `validated` = `rule_b.validated`.
  - `evidence` from the runner.
  - `date`.
  - `checks` = the runner's `validation_status_entries["evolution.timing.gain"]`: the check-1 records unchanged except for any `owner_exception`, plus the 1w records.

  Copy runner text only; write no sentence by hand.
- [ ] **Step 3: Verify:**
  - `pixi run pytest tests/test_validation_status*.py tests/evolution tests/compare tests/test_build_evolution_paths_script.py`.
  - The reading, report and comparison tests now run with whatever flag value the runner gave. A failure here is a real downstream regression: report it, do not edit the expectations to match.
  - `pixi run test`.
- [ ] **Step 4: Results section.** It holds:
  - The table of check 1 (unchanged, "not enough data (89/100)") and 1w (outcome, agreement + Wilson interval, κ, n events / tumours, per class, ambiguity).
  - The reported-only subsets.
  - GRITIC both comparisons, or `not_run` with the reason.
  - The rule-B decision.
  - The "partly by construction" caveat.
  - The sanity-gate result (and attempt number).
- [ ] **Step 5: Methods-log entry** for the day: what ran, outcomes, status change, nothing adjusted after results.
- [ ] **Step 6: Commit** `docs(validation): check 1w results and gain-timing status under rule B`.
