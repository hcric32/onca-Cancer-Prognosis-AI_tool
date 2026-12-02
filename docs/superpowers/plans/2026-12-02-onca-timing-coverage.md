# Mutation-timing coverage (GDC open SNVs) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

> **STOPPED 2026-12-02 after Task 2 (data gate: 60 usable tumours, median 53 SNVs). Tasks 3–7 not built. See docs/validation/evolution-checks.md "Coverage addition 2026-12".**

**Goal:** Time Onca-doubled TCGA tumours that have no MC3 PASS SNVs using GDC open masked SNVs (normal DNA only), gated by a pre-declared MC3-vs-GDC agreement check, then re-run evolution checks 1–2 with the frozen marks.

**Architecture:** One new fetch/parse script turns GDC open aliquot MAFs into an hg19 SNV parquet with the same columns as the MC3 cache. The existing pooled MutationTimeR runner gains `--snvs` so it can time from that parquet into a separate folder. A new gate script compares MC3 and GDC timing on shared tumours. `timing_check` learns to read several timing folders (one source per tumour, MC3 first) and refuses GDC events unless the gate passed.

**Tech Stack:** Python 3.12 (pandas, httpx, pyarrow), `pyliftover` (new, conda-forge) + UCSC `hg38ToHg19.over.chain.gz`, R MutationTimeR via existing `mutation_timing_pooled.R`. Tests: `~/.pixi/bin/pixi run pytest` in WSL from `/mnt/c/Users/Harry/OneDrive/Desktop/ideas/onca`.

**Spec:** `docs/superpowers/specs/2026-12-02-onca-timing-coverage-design.md`

## Global Constraints

- No change to any frozen mark, n floor, clarity rule or SNV-per-arm minimum in `src/onca/data/evolution_registry*` or `docs/validation/evolution-checks.md` registry sections.
- Analyte letter = tumour aliquot barcode character 20 (index 19). Keep only `D`. Exclude `W`, `G`, `X`. Sample type (barcode chars 14–15) must be `01`.
- GDC SNV rule: `Variant_Type == "SNP"`, `FILTER == "PASS"`, `t_ref_count` and `t_alt_count` numeric, ≥ 2 callers in the `callers` column (split on `;`).
- Liftover hg38 → hg19 with the UCSC chain; drop SNVs that fail, map to a different chromosome, or map to the minus strand; count each drop reason per tumour.
- One timing source per tumour: a tumour with any MC3 PASS SNV is never timed from GDC for check 1.
- Gate marks (pre-declared): agreement ≥ 0.90 and κ ≥ 0.80 on ≥ 30 gain events clear on both sources; ≤ 300 tumours; seed `20261202`.
- No MutationTimeR run on GDC SNVs before Harry approves the pre-declaration section (Task 5 HUMAN GATE). Listing, download and parsing (Tasks 1–2) are allowed before it.
- MC3 outputs (`~/onca-data/validation/mutation_timing_pooled/`) are never modified. GDC outputs: `mutation_timing_pooled_gdc/` (check-1 addition) and `mutation_timing_pooled_gdc_gate/` (gate).
- Ruff: only `ruff check`/`ruff format --check` on changed files via `.pixi/envs/default/bin/ruff`; never `pixi run ruff format` (reformats old plan docs).
- Old outputs kept beside new ones as `*.pre_gdc_20261202.*` before any overwrite in `~/onca-data/validation/`.

## Review Focus

1. **Gate sample too thin to ever pass.** Only 109 MC3 gain events are clear in all 3,706 timed tumours (82 tumours); a purely random 300 gives ~9. → Task 4 draws every MC3-timed tumour with ≥ 1 clear gain first, then random fill (see "Change from the approved spec" below); test `test_gate_sample_takes_clear_gain_tumours_first`.
2. **A tumour with several GDC aliquots / MAFs** (re-sequenced, multiple vials). → keep one per barcode16: the `D` aliquot with the most PASS SNVs, ties by file_id; test `test_select_one_maf_per_tumour`.
3. **GDC chromosome names (`chr1`, `chrX`) vs MC3 (`1`, `X`) and the ASCAT segments.** → parquet writes MC3 style; test `test_parse_maf_strips_chr_prefix`.
4. **GDC events slipping into check 1 without a passing gate** (e.g. someone runs timing_check by hand). → timing_check raises unless `--gdc-gate` summary has outcome `pass`; test `test_gdc_dir_requires_passing_gate`.
5. **A tumour present in both the MC3 and GDC folders** (e.g. a gate tumour copied into the wrong folder). → MC3 wins, GDC file ignored and counted; test `test_mc3_wins_when_both_sources_have_a_file`.

## Change from the approved spec (needs Harry's OK at plan review)

The spec says the gate uses "a pre-declared random sample of tumours that have both MC3 and GDC SNVs (≤ 300, fixed seed)". Measured on the existing MC3 events: only 109 gain events in 82 tumours are clear on MC3 at all, so a random 300 of 3,706 tumours yields ~9 clear events and the gate (≥ 30) could never pass. Proposed rule, still pre-declared and capped at 300: **every MC3-timed doubled tumour with ≥ 1 clear MC3 gain label and an eligible GDC MAF, then random fill (seed 20261202) from MC3-timed tumours with ≥ 1 timed (clear or ambiguous) gain, to 300.** Selecting on MC3 clarity is fine for an agreement check (check 1 also judges only clear events); reported alongside: how often a clear MC3 label turns ambiguous on GDC.

---

### Task 1: GDC open MAF listing and tumour selection

**Files:**
- Create: `scripts/validation/gdc_snvs.py`
- Test: `tests/test_gdc_snvs_script.py`
- Modify: `pixi.toml` (add `pyliftover = "*"` under dependencies; used in Task 2)

**Interfaces:**
- Produces:
  - `GDC_FILES = "https://api.gdc.cancer.gov/files"`; `DATA_TYPE = "Masked Somatic Mutation"`; `KEEP_ANALYTE = "D"`; `AMPLIFIED_ANALYTES = frozenset("WGX")`.
  - `analyte(barcode: str) -> str` — barcode[19] or `""` if shorter.
  - `fetch_maf_listing(client: httpx.Client) -> list[dict[str, Any]]` — TCGA, `data_type` Masked Somatic Mutation, `access` open, `experimental_strategy` WXS, `data_format` MAF; fields `file_id,file_name,file_size,cases.submitter_id,cases.project.project_id,cases.samples.submitter_id,cases.samples.sample_type,cases.samples.portions.analytes.aliquots.submitter_id`.
  - `@dataclass(frozen=True) class MafPick: case: str; barcode16: str; aliquot: str; file_id: str; file_name: str; project: str`.
  - `select_mafs(hits, targets: set[str]) -> tuple[list[MafPick], dict[str, int]]` — `targets` are barcode16s; returns picks and drop counts with keys `not_target`, `not_primary`, `amplified_dna`, `other_analyte`, `duplicate`.
  - `untimed_targets(labels: pd.DataFrame, summary: pd.DataFrame, mc3_snvs: pd.DataFrame) -> pd.DataFrame` — columns `case, barcode16, cancer_type`: ASCAT QC-pass, Onca-doubled, not excluded, barcode16 with zero MC3 PASS SNVs (reuse `select_tumours` logic from `mutation_timing.py`).

- [ ] **Step 1: Write failing tests**

```python
def test_analyte_letter():
    assert analyte("TCGA-04-1331-01A-01D-0431-01") == "D"
    assert analyte("TCGA-04-1331-01A-01W-0421-08") == "W"
    assert analyte("TCGA-04") == ""

def test_select_mafs_drops_amplified_and_non_primary(): ...
    # hits for: D primary target (kept), W target (amplified_dna), X target (amplified_dna),
    # 11A normal-ish sample type (not_primary), non-target (not_target)
    # assert [p.barcode16 for p in picks] == ["TCGA-AA-0001-01A"]
    # assert drops == {"not_target": 1, "not_primary": 1, "amplified_dna": 2,
    #                  "other_analyte": 0, "duplicate": 0}

def test_select_one_maf_per_tumour():
    # two D MAFs for one barcode16 -> one pick (lowest file_id here; SNV-count tie-break
    # applied in Task 2), drops["duplicate"] == 1

def test_untimed_targets_excludes_tumours_with_mc3_snvs():
    # 3 doubled QC-pass tumours, one has MC3 PASS SNVs, one not doubled, one excluded
    # -> exactly the doubled, non-excluded, MC3-free tumours
```

- [ ] **Step 2: Run** `pixi run pytest tests/test_gdc_snvs_script.py -v` — expect FAIL (module missing).
- [ ] **Step 3: Implement** the functions above in `scripts/validation/gdc_snvs.py`. The aliquot to read the analyte from is the *tumour* aliquot of the hit (the one whose sample type is "Primary Tumor"); hits whose case has more than one tumour aliquot become one pick per tumour aliquot before the duplicate rule. Duplicate rule here: keep lowest `file_id`, count the rest (Task 2 replaces it with most-SNVs).
- [ ] **Step 4: Run** tests — expect PASS. `ruff check` + `ruff format --check` on the two files.
- [ ] **Step 5: Commit** `feat(validation): GDC open MAF listing and untimed-tumour selection`.

### Task 2: Download, parse, lift over → hg19 SNV parquet

**Files:**
- Modify: `scripts/validation/gdc_snvs.py`
- Test: `tests/test_gdc_snvs_script.py`

**Interfaces:**
- Consumes: `MafPick`, `select_mafs`, `untimed_targets` (Task 1).
- Produces:
  - `MIN_CALLERS = 2`.
  - `parse_maf(path: Path) -> pd.DataFrame` — columns `chr, pos, ref, alt, t_ref_count, t_alt_count` (hg38, `chr` prefix stripped), SNV rule from Global Constraints. Raises `ValueError("missing columns: ...")` if `callers`, `FILTER`, `t_ref_count` or `t_alt_count` is absent.
  - `lift_to_hg19(snv: pd.DataFrame, lifter: Any) -> tuple[pd.DataFrame, dict[str, int]]` — drop keys `unmapped`, `other_chromosome`, `minus_strand`; `pos` stays 1-based (pyliftover is 0-based: convert in and out).
  - `build_snv_parquet(picks: Sequence[MafPick], maf_dir: Path, out: Path, lifter: Any) -> dict[str, Any]` — writes the parquet with MC3 cache columns `barcode16, chr, pos, ref, alt, t_ref_count, t_alt_count` (all tumours), plus `out.with_suffix(".meta.json")`: per-tumour `{file_id, aliquot, n_snv_hg38, n_snv_hg19, drops}`, chain file sha256, listing date, drop counts from `select_mafs`, SNV rule text.
  - `main(argv)` with `--targets {untimed,gate}`, `--gate-cases <tsv>` (for Task 4), `--out <parquet>`; MAF downloads cached in `~/onca-data/validation/gdc_mafs/` (resumable: existing non-empty `.maf.gz` skipped; `.part` re-downloaded); chain cached in `~/onca-data/reference/hg38ToHg19.over.chain.gz` from `https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz`.
- Duplicate rule upgraded: among a barcode16's `D` MAFs keep the one with most parsed PASS SNVs, ties by lowest `file_id`.

- [ ] **Step 1: Write failing tests** (small fixture MAF text written to `tmp_path`, a fake lifter object with `convert_coordinate(chrom, pos0)` returning canned results):

```python
def test_parse_maf_applies_snv_rule():
    # rows: PASS SNP 3 callers (kept), PASS SNP 1 caller (dropped), non-PASS (dropped),
    # DNP (dropped), missing t_alt_count (dropped)
    assert len(parse_maf(p)) == 1

def test_parse_maf_strips_chr_prefix():
    assert parse_maf(p)["chr"].tolist() == ["1"]

def test_parse_maf_missing_callers_column_raises():
    with pytest.raises(ValueError, match="missing columns: callers"): parse_maf(p)

def test_lift_drops_unmapped_other_chrom_and_minus_strand():
    out, drops = lift_to_hg19(snv, FakeLifter(...))
    assert drops == {"unmapped": 1, "other_chromosome": 1, "minus_strand": 1}
    assert out["pos"].tolist() == [expected_hg19_1_based]

def test_build_parquet_keeps_most_snv_maf_per_tumour(): ...
```

- [ ] **Step 2: Run** — expect FAIL.
- [ ] **Step 3: Implement.** Reuse `fetch_mc3.sha256_file` and the `gdc_pairs._download` pattern (httpx streaming, `.part` then rename).
- [ ] **Step 4: Run** tests — PASS; ruff on changed files.
- [ ] **Step 5: Data gate run (no timing).** In WSL: `pixi install` then `python -m scripts.validation.gdc_snvs --targets untimed --out ~/onca-data/validation/gdc/gdc_untimed_snvs.parquet`. Record in the ledger: targets, picks, drop counts by reason and cancer type, SNVs per tumour (median), liftover drops. Open one downloaded MAF and confirm column names (`callers`, `FILTER`, `t_ref_count`, `t_alt_count`). If zero picks, STOP and report to Harry. Do **not** look at or run any timing.
- [ ] **Step 6: Commit** `feat(validation): GDC SNVs parsed and lifted to hg19` (code + `pixi.toml`/`pixi.lock`).

### Task 3: Pooled timing runner reads any SNV parquet

**Files:**
- Modify: `scripts/validation/mutation_timing_pooled.py` (`main`, ~339-377)
- Test: `tests/test_mutation_timing_pooled_script.py`

**Interfaces:**
- Produces: `main` accepts `--snvs <parquet>` (default: the MC3 cache path, today's behaviour) and `--source {mc3,gdc}` (default `mc3`); the summary JSON gains `"source"` and `"snv_file_sha256"`. With `--source gdc`, `--out` is required and must not equal `pooled_dir()` (raise `SystemExit("GDC timing must not write into the MC3 folder")`). `--cases <tsv>` (optional, column `case`) limits selection.

- [ ] **Step 1: Failing tests:** `test_main_reads_given_snv_parquet` (monkeypatch `run_all` to capture `snvs` and assert it came from the given parquet); `test_gdc_source_refuses_mc3_folder`; `test_cases_file_limits_selection`.
- [ ] **Step 2: Run** — FAIL.
- [ ] **Step 3: Implement** (no change to `_one`, `build_pools` or the R script).
- [ ] **Step 4: Run** — PASS; also the whole file `tests/test_mutation_timing_pooled_script.py`.
- [ ] **Step 5: Commit** `feat(validation): pooled timing from any SNV parquet, GDC kept out of MC3 folder`.

### Task 4: Source-agreement gate

**Files:**
- Create: `scripts/validation/timing_source_gate.py`
- Test: `tests/test_timing_source_gate_script.py`

**Interfaces:**
- Consumes: `build_event_table(labels, tdir, ...)` and `_common.kappa`, `wilson` (existing); Task 2 `main --targets gate --gate-cases`; Task 3 `--source gdc --cases`.
- Produces:
  - Constants: `GATE_MIN_AGREEMENT = 0.90`, `GATE_MIN_KAPPA = 0.80`, `GATE_MIN_EVENTS = 30`, `GATE_MAX_TUMOURS = 300`, `GATE_SEED = 20261202`.
  - `gate_sample(mc3_events: pd.DataFrame, eligible: set[str], max_n: int = GATE_MAX_TUMOURS, seed: int = GATE_SEED) -> list[str]` — cases; first all `eligible` cases with ≥ 1 gain whose `timing_label` ∈ {before, after}, sorted; then random fill (numpy `default_rng(seed)`, sorted candidate list) from eligible cases with ≥ 1 gain with non-null `timing_label`; truncated to `max_n` (if the clear set alone exceeds `max_n`, take a seeded random `max_n` of it).
  - `compare_sources(mc3_events: pd.DataFrame, gdc_events: pd.DataFrame) -> dict[str, Any]` — joins gain events on (case, arm); `n_events` = both labels in {before, after}; `agreement`, `agreement_wilson95`, `kappa`; reported: `clear_mc3_ambiguous_gdc`, `clear_gdc_ambiguous_mc3`, `n_tumours`.
  - `gate_verdict(stats) -> {"outcome": "pass"|"fail"|"not_enough_data", "reasons": [...], "marks": {...}}`.
  - `main`: `--stage sample` writes `~/onca-data/validation/gdc/gate_cases.tsv` (eligible = MC3-timed doubled tumours with a `D` GDC MAF from the Task 1 listing); `--stage judge` reads MC3 events (`timing_check_events.tsv` rebuilt for the sample via `build_event_table` on `pooled_dir()`) and GDC events (`build_event_table` on `mutation_timing_pooled_gdc_gate/`), writes `~/onca-data/validation/gdc/gate_summary.json`.

- [ ] **Step 1: Failing tests:**

```python
def test_gate_sample_takes_clear_gain_tumours_first():
    # 5 clear-gain cases, 10 ambiguous-only, max_n=8 -> all 5 clear + 3 seeded others
def test_gate_sample_is_reproducible(): assert gate_sample(e, s) == gate_sample(e, s)
def test_compare_sources_counts_only_clear_on_both(): ...
def test_gate_verdict_not_enough_data_below_30(): ...
def test_gate_verdict_fails_on_kappa(): ...  # agreement 0.92, kappa 0.70 -> fail
def test_gate_verdict_passes(): ...         # 0.93 / 0.85 on 40 -> pass
```

- [ ] **Step 2: Run** — FAIL. **Step 3: Implement.** **Step 4: Run** — PASS; ruff.
- [ ] **Step 5: Commit** `feat(validation): MC3-vs-GDC timing agreement gate`.

### Task 5: Pre-declaration — HUMAN GATE

**Files:**
- Modify: `docs/validation/evolution-checks.md` (new section after the 2026-11-28 results: "Coverage addition 2026-12 (pre-declared)")

- [ ] **Step 1: Write the section**, plain language, containing: why (89/100), source (GDC open masked aliquot MAFs, listing date), every Global Constraints rule (analyte, sample type, SNV rule, liftover drops, one source per tumour), the Task 1–2 data-gate counts (no timing results), the gate rule and marks and sample rule (Task 4), what happens on gate fail (GDC events reported only), "the frozen marks are unchanged; whatever check 1 shows is the result; no further relaxing", expected outcome (~+5–15 events, about a coin flip), and that a pass is shown with n and Wilson interval.
- [ ] **Step 2: Commit** `docs(validation): pre-declare GDC timing coverage addition (draft)`.
- [ ] **Step 3: STOP — HUMAN GATE.** Harry reads and approves. Then commit his approval line (`Approved by Harry YYYY-MM-DD as drafted`) and, in a second commit, record that approval commit's hash in the section. No GDC timing runs before this.

### Task 6: timing_check reads several sources

**Files:**
- Modify: `scripts/validation/timing_check.py` (`build_event_table` ~341, `write_outputs` ~664, `main` ~693; add `timing_source` to `EVENT_COLUMNS`)
- Test: `tests/test_timing_check_script.py`

**Interfaces:**
- Produces:
  - `build_event_table(labels, tdirs: Mapping[str, Path] | Path, limit=None, seg_dir=None)` — a plain `Path` means `{"mc3": path}` (old callers unchanged). Sources tried in mapping order; first with a non-empty file wins; events get `timing_source`. `tumours` gains `"by_source": {src: n_tumours}` and `"ignored_duplicate_source_files": n`.
  - `check1` output gains `"gain_by_source": {src: _kind_stats(...)}` (reported only; the verdict stays on the pooled gain events).
  - `main`: `--timing` repeatable as `src=path` (bare path = mc3); `--gdc-gate <gate_summary.json>`; if any source is `gdc` and the gate file is missing or its outcome is not `pass`, raise `SystemExit("GDC timing needs a passing source gate (...)")`.
  - `main --report-only gdc=<path>`: allowed without a passing gate; builds that source's events separately and writes them to `summary["reported_only"]["gdc"]` (`_kind_stats` for gains, no verdict) and `timing_check_events_gdc_reported.tsv`; never enters `check1`.

- [ ] **Step 1: Failing tests:** `test_build_event_table_accepts_plain_path` (existing behaviour, `timing_source == "mc3"`); `test_events_carry_their_source`; `test_mc3_wins_when_both_sources_have_a_file`; `test_gdc_dir_requires_passing_gate` (missing file, `fail`, `not_enough_data` all raise; `pass` runs); `test_check1_reports_gain_by_source`; `test_report_only_source_never_enters_check1`.
- [ ] **Step 2: Run** — FAIL. **Step 3: Implement.** **Step 4: Run** the whole `tests/test_timing_check_script.py` and `tests/test_evolution_verdicts_script.py` — PASS; ruff.
- [ ] **Step 5: Commit** `feat(validation): timing_check pools MC3 and gated GDC timing, one source per tumour`.

### Task 7: Run, record, status

**Files:**
- Modify: `docs/validation/evolution-checks.md` (results section), `docs/methods-and-changes-log.md` (2026-12-xx entry), `src/onca/data/validation_status.json` (only if the runner's `validation_status_entries` change)

- [ ] **Step 1: Back up** `timing_check_events.tsv`, `timing_check_summary.json`, `evolution_verdicts.json` as `*.pre_gdc_20261202.*`.
- [ ] **Step 2: Gate.** `python -m scripts.validation.timing_source_gate --stage sample`; `python -m scripts.validation.gdc_snvs --targets gate --gate-cases ~/onca-data/validation/gdc/gate_cases.tsv --out ~/onca-data/validation/gdc/gdc_gate_snvs.parquet`; `python -m scripts.validation.mutation_timing_pooled --snvs .../gdc_gate_snvs.parquet --source gdc --cases .../gate_cases.tsv --out ~/onca-data/validation/mutation_timing_pooled_gdc_gate --workers 12`; `python -m scripts.validation.timing_source_gate --stage judge`. Record the outcome.
- [ ] **Step 3: GDC timing of untimed tumours** (run even if the gate failed, for the reported-only numbers): `python -m scripts.validation.mutation_timing_pooled --snvs .../gdc_untimed_snvs.parquet --source gdc --out ~/onca-data/validation/mutation_timing_pooled_gdc --workers 12`.
- [ ] **Step 4: Check 1–2.** Gate pass: `python -m scripts.validation.timing_check --timing mc3=<pooled_dir> --timing gdc=<..._gdc> --gdc-gate .../gate_summary.json`. Gate not passed: `python -m scripts.validation.timing_check --timing mc3=<pooled_dir> --report-only gdc=<..._gdc>` (check 1 stays on MC3; GDC numbers reported only). Then `python -m scripts.validation.evolution_verdicts`.
- [ ] **Step 5: Record** results in evolution-checks.md (table like 2026-11-28: outcome, agreement + Wilson, κ, n events / tumours, by source; gate result; data-gate counts), copy status entries from `evolution_verdicts.json` into `validation_status.json` if changed, methods-log entry. Run `pixi run pytest tests/test_validation_status.py tests/test_timing_check_script.py tests/test_evolution_verdicts_script.py`.
- [ ] **Step 6: Commit** `docs(validation): GDC timing coverage results`.
- [ ] **Step 7: If `evolution.timing.gain` became validated:** rebuild paths (`python -m scripts.validation.build_evolution_paths`) so placement counts gains, run the full suite, and record in the methods log. If not: nothing else changes.
