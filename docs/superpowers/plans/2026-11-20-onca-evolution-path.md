# Evolution Path (Cancer-Type Path) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** For each doubled tumour, label arm gains, losses and LOH as before / after doubling / ambiguous, place the tumour on its cancer type's three-tier TCGA path, show what typically comes next, and validate every piece against independent truth (per-arm LOH vs ABSOLUTE, timing vs mutation-based timing on open TCGA mutations, "what comes next" vs TCGA relapses) with pass marks Harry approves before any run.

**Architecture:** A new package `src/onca/evolution/` computes a deterministic `EvolutionReading` after the tools run (like the QC verdict): it reads Onca's own doubling call, arm calls and gene amplification calls from `tool_results`, derives per-arm allele states and LOH from the profile, applies the label rule table, and places the tumour using a packaged, versioned `src/onca/data/evolution_paths.json` built from the TCGA ASCAT cohort. The reading is stored on `AnalysisResults.evolution`; report, CLI, figures, browser, chat and comparisons read it. Trust per piece comes from new keys in `validation_status.json`; validation scripts under `scripts/validation/` produce the evidence.

**Tech Stack:** Python 3.12, pydantic v2, pandas, httpx, Altair/Vega-Lite, pytest, ruff, mypy; tests run in WSL with `~/.pixi/bin/pixi run ...` from `/mnt/c/Users/Harry/OneDrive/Desktop/ideas/onca`.

**Spec:** `docs/superpowers/specs/2026-11-20-onca-evolution-path-design.md` (approved 2026-11-20). Research: `reports/Tumour evolution inference from copy number.md` and its must-verify list.

## Global Constraints

- Deterministic code only; no language model decides a label, tier, placement or next event.
- No change to any existing call, default, parameter, validation status entry or frozen check. New fields and new validation keys only.
- Arm gain/loss events are the existing `aneuploidy` arm calls (`tool_results["aneuploidy"].data["calls"]`); allele states only time them. Doubling is the existing `wgd` call.
- Labels apply only to tumours Onca calls doubled. Undoubled → exactly "Evolution path not available: no doubling detected." and nothing placed.
- Three tiers only: `before` → doubling → `after`. Within a tier events are shown with their frequency in that tier, never as an order.
- An event counts towards placement and "what comes next" only if its timing (and for LOH, its call) is validated per `validation_status.json`; otherwise it is shown with the badge "not validated" and `counts=False`. Deep deletions, gene gain/loss calls and focal regions never appear.
- "What comes next" always carries "exploratory" until `evolution.next_events` is validated.
- Every user-facing evolution block contains "Research inference, not treatment advice." once.
- While `evolution_checks.json` or `evolution_paths.json` has `approval_commit: null`, every display adds "draft, awaiting approval".
- QC-failed tumours keep their full reading, marked "Not reliable for evolution conclusions (input quality fails)."
- Analyses saved before this stage (no `evolution` field) show "evolution path not run" and are otherwise unchanged.
- Outcome (context) statements appear only if `verified: true` in the approved registry; unverifiable figures are dropped, never shown.
- Copy numbers are rounded to the nearest whole number before state tests (as in QC). Autosomes only.
- Plain English in user-facing text; research-use-only wording unchanged; no sample label in any chat or figure text beyond existing rules.

## Review Focus

1. Total-copy-number-only input (e.g. CNVkit, no alleles): reading status `no_allele_data` with its message, never a crash and never labels.
2. A doubled tumour with no cancer type, or a cancer type with no built path: per-arm labels still shown; placement and "what comes next" replaced by the path-not-available message.
3. Arms whose dominant allele state covers less than the registry's `arm_state_dominant_fraction`, arms with part-missing alleles, and arms whose arm call is `not_called`: label `ambiguous` (or no event), never forced.
4. A very high-ploidy doubled tumour (ploidy > 5.5, possible second doubling): every label `ambiguous` with reason "possible second doubling".
5. Old saved analyses and old comparison files load and display "evolution path not run" without error.

Each line has its test in the owning task (Tasks 2, 4, 6, 7).

---

### Task 1: PCAWG data gate

**Files:**
- Create: `scripts/validation/pcawg_gate.py`, `docs/validation/evolution-checks.md` (section "Data gate")
- Test: `tests/test_pcawg_gate.py`

**Interfaces:**
- Produces: `list_open_prefix(client: httpx.Client, prefix: str) -> list[dict[str, Any]]` (keys `key`, `size`), using unauthenticated S3 ListObjectsV2 over HTTPS: `GET https://object.genomeinformatics.org/icgc25k-open?list-type=2&prefix=<prefix>` with continuation-token paging; `main()` lists `PCAWG/evolution_and_heterogeneity/`, `PCAWG/consensus_cnv/`, `PCAWG/subclonal_reconstruction/`, writes `~/onca-data/validation/pcawg/listing.json`, downloads the files the gate identifies (timing per segment, WGD status, consensus allele-specific CN) into `~/onca-data/validation/pcawg/` and records each file's sha256.

- [ ] **Step 1: Write the failing test** with `httpx.MockTransport` serving two XML pages (second via continuation token): `list_open_prefix` returns all keys from both pages; a 403 response raises `GateError("PCAWG open bucket refused the listing (HTTP 403)")`.
- [ ] **Step 2: Run** `pixi run pytest tests/test_pcawg_gate.py -q` — expected: FAIL.
- [ ] **Step 3: Implement.**
- [ ] **Step 4: Run** — expected: PASS. **Commit** `feat(validation): PCAWG open-bucket data gate script`.
- [ ] **Step 5: Run on the real bucket.** Record in `evolution-checks.md` "Data gate": file names, sizes, sha256, columns, which events are timed (expected: gains and copy-neutral LOH only), the timing classes used and their meaning relative to WGD, whether consensus CN has major/minor per segment, number of tumours with WGD.
- [ ] **Step 6: Commit** `docs(validation): PCAWG data gate findings`.
- [ ] **Step 7: GATE.** If per-segment timing or allele-specific consensus CN is missing or not open: **STOP the stage** and report to Harry with alternatives (spec §4.6). Otherwise continue.

### Task 2: Per-arm allele states, per-arm LOH and the timing-label rule

**Files:**
- Create: `src/onca/evolution/__init__.py`, `src/onca/evolution/labels.py`, `src/onca/evolution/model.py`
- Test: `tests/evolution/test_labels.py`

**Interfaces:**
- Produces (in `onca.evolution.model`):
  - `TimingLabel = Literal["before", "after", "ambiguous"]`
  - `LohCall = Literal["loh", "no_loh", "not_called"]`
  - `class ArmState(BaseModel)`: `arm: str`, `major: int | None`, `minor: int | None` (dominant rounded state), `dominant_fraction: float`, `arm_call: str`, `loh_call: LohCall`, `copy_neutral_loh: bool`. `extra="forbid"`.
  - `class PathEvent(BaseModel)`: `event_id: str` (`"17p_loss"`, `"8q_gain"`, `"9p_loh"`, `"MYC_amp"`), `kind: Literal["gain", "loss", "loh", "amplification"]`, `label: TimingLabel | Literal["present"]`, `reason: str | None`, `validated: bool`, `counts: bool`. `extra="forbid"`.
- Produces (in `onca.evolution.labels`):
  - `arm_states(profile: TumourProfile, arm_calls: Mapping[str, str], dominant_fraction: float, loh_altered: float, loh_neutral: float) -> list[ArmState]`
  - `label_gain(s: ArmState) -> tuple[TimingLabel, str | None]`, `label_loss(...)`, `label_loh(...)` (same signature)
  - `arm_events(states: Sequence[ArmState], ploidy: float) -> list[PathEvent]` (with `validated=False, counts=False`; Task 4 sets them)

Per-arm state: length-weighted share of each rounded (major, minor) state over the arm's covered autosomal length; dominant state = largest share; if its share < `dominant_fraction` (draft 0.8) or any covered segment lacks alleles → `major=minor=None`. Per-arm LOH (mirrors Taylor's arm rule): LOH share (minor == 0, major ≥ 1) ≥ `loh_altered` (0.8) → `loh`; < `loh_neutral` (0.2) → `no_loh`; else or coverage < 0.5 → `not_called`. `copy_neutral_loh` = `loh` and arm call `neutral`.

Label rule table (single doubling; M = major, m = minor of the dominant state):

| Event | State | Label | Reason text |
|---|---|---|---|
| gain (arm call `gain`) | M even, m even | before | |
| gain | M odd | after | |
| gain | M even, m odd | ambiguous | "more than one route explains this state" |
| loss (arm call `loss`) | m ≥ 1 | after | |
| loss | (2, 0) | before | |
| loss | m = 0, M odd | after | |
| LOH (`loh_call == "loh"`) | m = 0, M even | before | |
| LOH | m = 0, M odd | ambiguous | "LOH may have come before or after doubling" |
| any | state `None` | ambiguous | "the arm has mixed or missing allele states" |
| any | ploidy > 5.5 | ambiguous | "possible second doubling" |

Events: one per arm with call `gain`/`loss`, plus one per arm with `loh_call == "loh"`. Arms with call `neutral` or `not_called` produce no gain/loss event.

- [ ] **Step 1: Write the failing tests** (build profiles with the existing helpers in `tests/helpers.py`):

```python
@pytest.mark.parametrize("state,label", [((4, 2), "before"), ((3, 2), "after"), ((4, 3), "ambiguous")])
def test_gain_labels(state, label): ...
@pytest.mark.parametrize("state,label", [((2, 1), "after"), ((1, 1), "after"), ((2, 0), "before"), ((1, 0), "after")])
def test_loss_labels(state, label): ...
@pytest.mark.parametrize("state,label", [((2, 0), "before"), ((4, 0), "before"), ((3, 0), "ambiguous")])
def test_loh_labels(state, label): ...
def test_mixed_arm_is_ambiguous():  # Review Focus 3: 60% (4,2) / 40% (3,2)
    assert events_for(mixed_arm_profile())["5p_gain"].label == "ambiguous"
def test_part_missing_alleles_is_ambiguous(): ...  # Review Focus 3
def test_not_called_arm_gives_no_event(): ...  # Review Focus 3
def test_high_ploidy_all_ambiguous():  # Review Focus 4
    assert {e.reason for e in arm_events(states, ploidy=6.2)} == {"possible second doubling"}
def test_copy_neutral_loh_flag(): ...  # (4,0) on an arm called neutral
```

- [ ] **Step 2: Run** `pixi run pytest tests/evolution/test_labels.py -q` — expected: FAIL.
- [ ] **Step 3: Implement.**
- [ ] **Step 4: Run** — expected: PASS.
- [ ] **Step 5: Commit** `feat(evolution): per-arm allele states, arm LOH and timing labels`.

### Task 3: Registry, path models, validation keys and placement

**Files:**
- Create: `src/onca/data/evolution_checks.json`, `src/onca/data/evolution_paths.json` (empty paths, version `"0"`), `src/onca/evolution/registry.py`, `src/onca/evolution/paths.py`
- Modify: `src/onca/data/validation_status.json` (new keys)
- Test: `tests/evolution/test_paths.py`

**Interfaces:**
- Produces (in `onca.evolution.registry`): `class EvolutionRegistry(BaseModel)` via cached `load_evolution_registry()`: `version: str`, `approval_commit: str | None`, `arm_state_dominant_fraction: float` (0.8), `loh_altered: float` (0.8), `loh_neutral: float` (0.2), `high_ploidy: float` (5.5), `min_doubled_per_cancer_type: int` (draft 30), `driver_amplifications: dict[str, list[str]]` (cancer type → genes; empty until Task 12), `checks: list[EvolutionCheck]` (`id`, `statement`, `statistic`, `min_value: float | None`, `source`, `counts_toward_status: bool`; ids `arm_loh_vs_absolute`, `timing_vs_pcawg`, `tiers_vs_pcawg`, `next_events_vs_relapse`), `outcome_statements: list[OutcomeStatement]` (`id`, `event_id`, `cancer_types: list[str]` (`["*"]` = pan-cancer), `text`, `effect`, `cohort`, `doi`, `location`, `verified: bool`).
- Produces (in `onca.evolution.paths`):
  - `class TierEvent(BaseModel)`: `event_id`, `kind`, `tier: Literal["before", "after"]`, `fraction_in_tier: float`, `ci_low: float`, `ci_high: float`, `prevalence: float` (share of doubled tumours with the event), `n_with_event: int`.
  - `class CancerTypePath(BaseModel)`: `cancer_type`, `n_doubled: int`, `n_total: int`, `events: list[TierEvent]`.
  - `class EvolutionPaths(BaseModel)`: `version`, `approval_commit: str | None`, `built_from: str`, `onca_version: str`, `paths: dict[str, CancerTypePath]`; cached `load_evolution_paths()`.
  - `class NextEvent(BaseModel)`: `event_id`, `fraction: float`, `n: int` (doubled tumours of the type).
  - `place(events: Sequence[PathEvent], path: CancerTypePath) -> tuple[list[str], list[str], list[NextEvent]]` → (before-tier event ids present, after-tier ids present, next events). Only `counts=True` events are matched. Next events = the path's after-tier events with `counts`-eligible kinds that the tumour lacks, sorted by `prevalence` descending, top 5, `fraction = prevalence`, `n = n_doubled` ("comparable" = all doubled tumours of that type; spec §6 leaves the definition to the builder — record it in the methods log).
- New `validation_status.json` keys, all `validated: false`, evidence "not yet checked (evolution stage, 2026-11-20)", except `evolution.timing.loss`: evidence "no independent truth: mutation-based timing cannot time plain losses (no duplicated allele); spec 2026-11-20 §4.2". Keys: `evolution.arm_loh`, `evolution.timing.gain`, `evolution.timing.cnloh`, `evolution.timing.loss`, `evolution.next_events`.

- [ ] **Step 1: Write the failing tests:** registry loads with the draft values and `approval_commit is None`; paths file loads with no paths; `place` on a synthetic path matches only `counts=True` events, never returns an event the tumour has, returns at most 5 sorted by prevalence; `feature_validated("evolution.timing.loss") is False` and its evidence mentions "no duplicated allele".
- [ ] **Step 2: Run** `pixi run pytest tests/evolution/test_paths.py tests/test_validation_status.py -q` — expected: FAIL.
- [ ] **Step 3: Implement.**
- [ ] **Step 4: Run** — expected: PASS.
- [ ] **Step 5: Commit** `feat(evolution): registry, cancer-type path models and placement`.

### Task 4: Assess the reading and store it on results

**Files:**
- Create: `src/onca/evolution/reading.py`
- Modify: `src/onca/results.py` (`AnalysisResults`), `src/onca/evidence/build.py` (`run_analysis_with_evidence`), `docs/contracts/results.schema.json` (regenerate with `pixi run schema`)
- Test: `tests/evolution/test_reading.py`

**Interfaces:**
- Consumes: Tasks 2–3; `tool_results["wgd"].data["wgd"]`, `tool_results["aneuploidy"].data["calls"]`, `tool_results["gene_cn"].data["amplified"]`, `tool_results["ploidy"].data["ploidy"]`; `results.qc`.
- Produces:
  - `EvolutionStatus = Literal["placed", "labels_only", "no_doubling", "no_allele_data", "not_run"]`
  - `class EvolutionReading(BaseModel)`: `status`, `message: str` (path-not-available text or `""`), `cancer_type: str | None`, `events: list[PathEvent]`, `before_tier: list[str]`, `after_tier: list[str]`, `next_events: list[NextEvent]`, `next_events_exploratory: bool`, `context: list[str]`, `qc_unreliable: bool`, `draft: bool`, `paths_version: str`, `registry_version: str`. `extra="forbid"`.
  - `assess_evolution(profile: TumourProfile, tool_results: Mapping[str, ToolResult], cancer_type: str | None, qc: QCVerdict | None) -> EvolutionReading`
  - `AnalysisResults.evolution: EvolutionReading | None = None` (description "Evolution path reading; None for analyses made before the evolution stage").
- Validation per event: gain → `evolution.timing.gain`; loss → `evolution.timing.loss`; LOH → `evolution.arm_loh` and (copy-neutral) `evolution.timing.cnloh`, LOH-from-loss always not validated; amplification → existing `gene_cn.amplification` and `label="present"`. `counts = validated`. Amplification events only for genes in `driver_amplifications[cancer_type]`.
- Exact messages: no doubling → "Evolution path not available: no doubling detected."; no alleles → "Evolution path not available: needs allele-specific (major/minor) copy number."; doubled, no cancer type → status `labels_only`, "Cancer-type path not available: no cancer type given."; type not in paths → `labels_only`, "Cancer-type path not available: too few doubled tumours in TCGA {TYPE}, or no TCGA cohort for this cancer type."; wgd tool failed → `not_run`, "Evolution path not available: the doubling call did not run."
- `context`: verified outcome statements whose `event_id` is `"wgd"` or an event present, and whose `cancer_types` contains the cancer type or `"*"`.

- [ ] **Step 1: Write the failing tests:**

```python
def test_undoubled_tumour_not_placed(): r = reading(undoubled()); assert r.status == "no_doubling" and r.events == []
def test_total_cn_only_input():  # Review Focus 1
    r = reading(total_cn_only()); assert r.status == "no_allele_data"
def test_doubled_without_cancer_type_keeps_labels():  # Review Focus 2
    r = reading(doubled(), cancer_type=None); assert r.status == "labels_only" and r.events and not r.next_events
def test_unvalidated_losses_shown_not_counted():
    e = event(reading(doubled_with_17p_loss()), "17p_loss"); assert e.validated is False and e.counts is False
def test_qc_fail_marks_unreliable(): ...
def test_old_results_without_evolution_load():  # Review Focus 5 (reuse the committed pre-QC fixture)
    assert AnalysisResults.model_validate(old_results()).evolution is None
def test_analysis_carries_reading():
    results, _ = run_analysis_with_evidence(doubled(), default_tools(), cancer_type="LUAD", sensitivity=False)
    assert results.evolution is not None
```

- [ ] **Step 2: Run** — expected: FAIL.
- [ ] **Step 3: Implement**; regenerate the schema.
- [ ] **Step 4: Run** `pixi run pytest tests/evolution tests/test_results_contract.py tests/evidence -q` — expected: PASS. Byte-for-byte fixtures may need the new field added; no existing value may change.
- [ ] **Step 5: Commit** `feat(evolution): assess the reading and store it on results`.

### Task 5: Report, CLI, explain text and the evolution figure

**Files:**
- Create: `src/onca/evolution/display.py`
- Modify: `src/onca/agent/report.py` (`render_markdown`, `deterministic_caveats`), `src/onca/cli.py` (analyse output), `src/onca/figures/data.py`, `src/onca/figures/charts.py`, `src/onca/figures/render.py` (add `"fig5"`)
- Test: `tests/evolution/test_display.py`, `tests/figures/test_evolution_figure.py`

**Interfaces:**
- Produces (in `onca.evolution.display`): `NOT_RUN_TEXT = "evolution path not run"`, `RESEARCH_LINE = "Research inference, not treatment advice."`, `evolution_line(r: EvolutionReading | None) -> str` (one line, e.g. "Evolution path: placed on the TCGA LUAD path (3 before-doubling, 1 after-doubling events)"), `evidence_table_rows(r) -> list[dict[str, str]]` (columns `event`, `vs_doubling`, `badge` ∈ "validated" / "not validated" / "ambiguous"), `next_event_rows(r) -> list[dict[str, Any]]` (`event`, `percent`, `n`, `badge` "exploratory" while exploratory), `evolution_markdown(r) -> list[str]`.
- Figure `fig5` "Evolution path": the evidence table beside a horizontal bar chart of next events (Harry's option B), cohort and n in the title block, `RESEARCH_LINE` and the draft/QC notes in the figure notes; absent reading → a `Gap` "evolution path not run".

- [ ] **Step 1: Write the failing tests:** report markdown has a "## Evolution path" section after "## Input quality" containing the table, the next-event lines with "exploratory", `RESEARCH_LINE` exactly once, "draft, awaiting approval" while unapproved; an undoubled fixture shows only the no-doubling message; a pre-stage fixture shows "evolution path not run" (Review Focus 5); CLI analyse output prints `evolution_line`; `render` writes `fig5` for a placed fixture and a gap note otherwise.
- [ ] **Step 2: Run** — expected: FAIL.
- [ ] **Step 3: Implement.** `deterministic_caveats` adds `evolution_line`, every table row's sentence and `RESEARCH_LINE` so grounding accepts them.
- [ ] **Step 4: Run** `pixi run pytest tests/evolution tests/agent tests/figures tests/test_cli.py -q` — expected: PASS.
- [ ] **Step 5: Commit** `feat(evolution): report section, CLI line and evolution figure`.

### Task 6: Browser section and chat

**Files:**
- Modify: `src/onca/ui/views.py` (`AnalysisView`, `analysis_view`), `src/onca/ui/templates/analysis.html` (new "Evolution path" section after "Findings"), `src/onca/agent/summaries.py` (`AnalysisSummary`, `build_summary`), `src/onca/agent/lookups.py` (new lookup), `src/onca/agent/chat.py` (tool registration and system prompt line)
- Test: `tests/ui/test_evolution_section.py`, `tests/agent/test_evolution_chat.py`

**Interfaces:**
- Consumes: Task 5 display helpers.
- Produces: `AnalysisView.evolution_rows: list[dict[str, str]]`, `AnalysisView.next_rows: list[dict[str, Any]]`, `AnalysisView.evolution_message: str`; `AnalysisSummary.evolution: list[str]` (`evolution_line` + messages); citable `Value`s `evolution.next.<event_id>` (validated=False, exploratory=True) and `evolution.label.<event_id>` (validated per event); `Lookups.evolution() -> EvolutionOut` (events with label, reason, badge; next events with fraction and n; the message) registered as a chat tool following the pattern of `Lookups.chromosome`. System prompt: "When you discuss the evolution path, say which labels are not validated and that 'what comes next' is exploratory; never give treatment advice."

- [ ] **Step 1: Write the failing tests:** analysis HTML for a placed fixture contains "Evolution path", a row "17p loss" with "not validated", the "exploratory" badge and `RESEARCH_LINE`; undoubled fixture shows the no-doubling message; pre-stage analysis shows "evolution path not run" (Review Focus 5); `build_summary` exposes `evolution.next.*` values marked exploratory; `Lookups.evolution()` returns the reason "more than one route explains this state" for an ambiguous gain; system prompt contains the new line; no sample label in any evolution text.
- [ ] **Step 2: Run** — expected: FAIL.
- [ ] **Step 3: Implement**, keeping existing egress and grounding rules.
- [ ] **Step 4: Run** `pixi run pytest tests/ui tests/agent -q` — expected: PASS.
- [ ] **Step 5: Commit** `feat(evolution): browser section and chat lookup`.

### Task 7: Comparisons show both positions

**Files:**
- Modify: `src/onca/compare/model.py` (`Comparison`), `src/onca/compare/output.py`, `src/onca/agent/compare_chat.py`
- Test: `tests/compare/test_evolution_pairs.py`

**Interfaces:**
- Produces: `Comparison.evolution: list[str] = []` — one line per tumour (`evolution_line`), plus "Gained since <baseline>: …" listing counted events present in the later tumour but not the baseline (display only; no pass/fail).

- [ ] **Step 1: Write the failing tests:** two placed fixtures → two lines and the "Gained since" line; one pre-stage tumour → "evolution path not run" for it and no crash (Review Focus 5); an old `comparison.json` without `evolution` loads; comparison chat summary includes the lines.
- [ ] **Step 2: Run** — expected: FAIL. **Step 3: Implement.** **Step 4: Run** `pixi run pytest tests/compare tests/agent -q` — expected: PASS.
- [ ] **Step 5: Commit** `feat(evolution): comparisons show both tumours' path positions`.

### Task 8: Build the TCGA cancer-type paths

**Files:**
- Create: `scripts/validation/build_evolution_paths.py`
- Modify: `src/onca/data/evolution_paths.json` (written by the script; `approval_commit: null`)
- Test: `tests/test_build_evolution_paths_script.py` (synthetic raw folder)

**Interfaces:**
- Consumes: raw ASCAT folder (`scripts/validation/_common.raw_dir()`, `summary.tsv` + `segments/<name>.segments.txt`, QC == "Pass" rows, loaded as in `scripts/validation/qc_calibration.py`); `run_analysis_with_evidence(..., bundle=False, sensitivity=False)` per tumour; `assess_evolution`.
- Produces: `build_paths(raw: Path, limit: int | None = None) -> tuple[EvolutionPaths, pd.DataFrame]`; per-tumour TSV `~/onca-data/validation/evolution_labels.tsv` (case, cancer type, wgd, qc verdict, every event and label); paths JSON. Tumours excluded and counted: QC `fails`, ploidy > `high_ploidy`. Tier = the label with the larger share among non-ambiguous labels (ties → `after`); `fraction_in_tier` with a Wilson 95% interval; cancer types with fewer than `min_doubled_per_cancer_type` doubled tumours get no path. Uses all event kinds regardless of validation (validation gates display, not the build).

- [ ] **Step 1: Write the failing test:** a synthetic folder of 40 doubled tumours of type "AAA" (35 with 17p (2,0) → before) and 5 doubled of type "BBB": AAA path has `17p_loss` in tier `before` with `fraction_in_tier` ≈ 1.0, BBB has no path, TSV row count 45.
- [ ] **Step 2: Run** — expected: FAIL. **Step 3: Implement.** **Step 4: Run** — expected: PASS. **Commit** `feat(validation): build TCGA cancer-type evolution paths`.
- [ ] **Step 5: Run on real data** `pixi run python scripts/validation/build_evolution_paths.py`; record counts (doubled per type, types with paths, exclusions) in `evolution-checks.md`. **Commit** the paths file `data(evolution): draft TCGA cancer-type paths`.

### Task 9: Check 0 — per-arm LOH vs ABSOLUTE

**Files:**
- Create: `scripts/validation/arm_loh_vs_absolute.py`
- Test: `tests/test_arm_loh_vs_absolute_script.py`

**Interfaces:**
- Consumes: Onca per-arm LOH (Task 2 `arm_states` on the ASCAT cohort, from Task 8's TSV or recomputed); ABSOLUTE segtabs (GDC id `0f4f5701-7b61-41ae-bda9-2805d1ca9781`, loader in `scripts/validation/independent_recount.py`), recounted per arm with the same LOH rule (minor allele copy number 0) — the independent definition is ABSOLUTE's allele copy numbers, not Onca's output; patients matched via `_common.case_to_patient`.
- Produces: `~/onca-data/validation/arm_loh_pairs.tsv` and a summary JSON: Cohen's κ over arms called by both, overall agreement, n arms, n tumours; also on the doubling-agree subset (coverage floor 0.75, as in the independent-reference stage).

- [ ] **Step 1: Write the failing test** on synthetic Onca/ABSOLUTE tables: κ = 1 for identical calls; arms `not_called` on either side are excluded and counted.
- [ ] **Step 2: Run** — expected: FAIL. **Step 3: Implement.** **Step 4: Run** — expected: PASS. **Commit** `feat(validation): per-arm LOH vs ABSOLUTE script`.

> **Amendment 2026-11-20 (Harry chose option 1 after the Task 1 gate):** PCAWG per-segment timing is controlled access, so checks 1–2 use mutation-based timing (MutationTimeR) run on open TCGA MC3 mutations. Tasks 10 and 10b replace the original PCAWG Task 10. Spec §4.6 amended accordingly.

### Task 10: Mutation-timing truth on TCGA (MC3 + MutationTimeR)

**Files:**
- Modify: `pixi.toml` (R feature: `bioconductor-variantannotation` and what MutationTimeR needs; MutationTimeR itself installed from GitHub `gerstung-lab/MutationTimeR` at a pinned commit by a pixi task `install-mutationtimer`)
- Create: `scripts/validation/fetch_mc3.py`, `scripts/validation/mutation_timing.R`, `scripts/validation/mutation_timing.py`
- Test: `tests/test_mutation_timing_script.py` (small synthetic tumour; R test marked like the existing R-backed tests and skipped when R/MutationTimeR is unavailable)

**Interfaces:**
- `fetch_mc3.py`: downloads the open MC3 public MAF (`mc3.v0.2.8.PUBLIC.maf.gz`, GDC PanCanAtlas publication page; record GDC file id and sha256 in `evolution-checks.md`) to `~/onca-data/validation/mc3/`. Refuses to proceed and reports if the file is not open.
- `mutation_timing.py`: `select_tumours(summary: pd.DataFrame, maf: pd.DataFrame, wgd_calls: pd.Series) -> pd.DataFrame` — ASCAT QC-pass TCGA tumours Onca calls doubled, matched to MC3 by tumour sample barcode (first 16 characters), with SNVs only (`Variant_Type == "SNP"`, `t_alt_count`, `t_ref_count` present); then runs `mutation_timing.R` per tumour with ASCAT allele-specific segments and purity, writing `~/onca-data/validation/mutation_timing/<case>.tsv` (per segment: chromosome, start, end, major, minor, n clonal SNVs, MutationTimeR timing estimate and 95% interval, MutationTimeR timing class). Resumable (skips tumours already written); logs and counts failures.
- Produces `mutation_timing_summary.json`: tumours selected, run, failed, with timing.

- [ ] **Step 1: Write the failing tests:** `select_tumours` keeps only doubled QC-pass tumours with matching barcodes and SNVs; barcode matching uses the first 16 characters; the R wrapper on one synthetic tumour (simulated reads on a 4:2 gained segment duplicated early) returns a per-segment table with the expected columns (skip if MutationTimeR unavailable).
- [ ] **Step 2: Run** — expected: FAIL. **Step 3: Implement**; run `pixi run install-mutationtimer`. **Step 4: Run** — expected: PASS (R test not skipped once installed).
- [ ] **Step 5: Commit** `feat(validation): MC3 fetch and MutationTimeR runner`.
- [ ] **Step 6: Run on real data** (background, resumable); record counts and runtime in `evolution-checks.md`. Do not compare against Onca labels yet — the pass mark is registered first (Task 12).

### Task 10b: Checks 1–2 — labels and tiers vs mutation timing

**Files:**
- Create: `scripts/validation/timing_check.py`
- Test: `tests/test_timing_check_script.py`

**Interfaces:**
- Consumes: Task 10's per-segment timing; Onca labels per arm from Task 8's `evolution_labels.tsv` (same ASCAT input).
- Mapping (registered in Task 12 before running; draft here): per arm, the clonal SNV-weighted MutationTimeR timing of the arm's dominant state segments vs the tumour's WGD time (median timing of 2:2 segments, Gerstung 2020 definition, to be verified from the paper in Task 12): interval entirely below → `before`; entirely above → `after`; overlapping → `ambiguous`. Arms with fewer than the registered minimum clonal SNVs are excluded and counted.
- Produces: per-event table (case, arm, kind, Onca label, mutation-timing label, n SNVs) and summary JSON: check 1 = agreement and κ on events where both are non-ambiguous, separately for gains and copy-neutral LOH, plus the share each side left ambiguous and the number of qualifying tumours/arms; check 2 = per cancer type with ≥ 10 qualifying tumours, share of Onca's TCGA before-tier events whose mutation-timing majority is also before doubling.

- [ ] **Step 1: Write the failing test** on synthetic tables: known agreement 0.75 reproduced; ambiguous labels excluded and counted; arms under the SNV minimum excluded and counted; plain losses never enter check 1.
- [ ] **Step 2: Run** — expected: FAIL. **Step 3: Implement.** **Step 4: Run** — expected: PASS. **Commit** `feat(validation): labels and tiers vs mutation timing script`.
- [ ] **Step 5 (reported only):** Onca's doubling call on PCAWG open consensus CN vs PCAWG open per-tumour WGD status (Task 1 files); agreement recorded in `evolution-checks.md`; does not change any status.

### Task 11: Check 3 — "what comes next" vs TCGA relapses

**Files:**
- Modify: `src/onca/reference/gdc_pairs.py` (add `select_recurrence_pairs(hits) -> list[PairPick]`: every TCGA case with a "Primary Tumor" and a "Recurrent Tumor" allele-specific CN segment file, open access)
- Create: `scripts/validation/relapse_next_events.py`
- Test: `tests/test_gdc_pairs.py` (new cases), `tests/test_relapse_next_events_script.py`

**Interfaces:**
- Produces: per-pair table (case, cancer type, primary placed?, predicted top-5 next events, events gained in the recurrence) and summary JSON: hit rate (pairs whose recurrence gained ≥ 1 predicted event, among doubled, placed primaries) vs a baseline from 1,000 random draws of 5 after-tier events of the same path (seed 2026), with the one-sided permutation p; counts of pairs excluded and why.

- [ ] **Step 1: Write the failing tests:** `select_recurrence_pairs` keeps only cases with both sample types and open allele-specific files; the script on three synthetic pairs gives the known hit rate and a reproducible baseline with the fixed seed.
- [ ] **Step 2: Run** — expected: FAIL. **Step 3: Implement.** **Step 4: Run** — expected: PASS. **Commit** `feat(validation): relapse check for what comes next`.

### Task 12: Draft the validation registry — HUMAN GATE

**Files:**
- Modify: `src/onca/data/evolution_checks.json`, `docs/validation/evolution-checks.md`

- [ ] **Step 1: Driver lists.** For each cancer type with a path, the recurrent amplification peaks from Zack 2013 (doi 10.1038/ng.2760) restricted to genes on Onca's panel; record table and page/figure for each.
- [ ] **Step 2: Pass marks**, written before any check is run on real data:
  - check 0: the bar used for the existing arm-call check vs Taylor 2018 — agreement ≥ 0.85 **and** Cohen's κ ≥ 0.70 (`docs/validation/concordance-thresholds.md`, arm-call row), with that entry cited.
  - check 1: no published figure exists (research report). Draft a reasoned mark (e.g. agreement on non-ambiguous labels at or above the WGD-call agreement Onca already achieves vs ABSOLUTE, and κ ≥ 0.6) and state the reasoning; label it an Onca rule of thumb.
  - check 1 inputs: the minimum clonal SNVs per arm (draft from GRITIC/Baker 2024's ≥ 20 per segment if verified in the paper; else a reasoned rule of thumb) and the timing mapping in Task 10b, with the WGD-time definition verified from Gerstung 2020.
  - check 2: draft from Gerstung 2020 if a usable figure is verified, else a rule of thumb with reasoning.
  - check 3: draft: hit rate above the random baseline at one-sided p < 0.05 and ≥ 20 usable pairs; otherwise "not enough pairs" → stays exploratory.
  - `min_doubled_per_cancer_type`: reasoned draft (Wilson interval width ≤ 0.3 on a 50% fraction ⇒ about 40; record the arithmetic).
- [ ] **Step 3: Outcome statements.** For each candidate in the research report (doubling HR 1.18 pan-cancer, Bielski 2018; per-cancer doubling HRs; others), retrieve the full text and copy the exact figure and its location; mark `verified: true` only when read in the paper. Anything that cannot be read is listed as dropped.
- [ ] **Step 4:** Write `evolution-checks.md`: every check, pass mark, source or reasoning, driver lists, minimum cohort, outcome statements (verified and dropped), the data-gate record, and a plain-English summary for Harry. **Commit** `docs(validation): evolution checks, pass marks and statements for approval`.
- [ ] **Step 5: HUMAN GATE — STOP.** Harry approves the registry. Nothing in Task 13 starts before his approval.

### Task 13: Run the checks, record, freeze, finish

**Files:**
- Modify: `src/onca/data/evolution_checks.json` and `src/onca/data/evolution_paths.json` (`approval_commit`), `src/onca/data/validation_status.json` (evolution keys), `docs/validation/evolution-checks.md`, `docs/methods-and-changes-log.md`
- Test: `tests/evolution/test_paths.py`

- [ ] **Step 1: Write the failing test** `test_registry_and_paths_approved`: both `approval_commit` values are 7+ character hex strings; a fresh reading has `draft is False`; displays no longer contain "draft, awaiting approval".
- [ ] **Step 2: Run** — expected: FAIL. **Step 3:** record the approval commit (approval commit first, then the commit that writes its hash, as in earlier stages); rebuild paths with the approved registry. **Step 4: Run** — expected: PASS.
- [ ] **Step 5:** Run checks 0–3 on real data. Record each result (statistic, pass mark, n, pass/fail) in `evolution-checks.md` and as `checks` entries on the evolution keys in `validation_status.json`; set `validated: true` only for keys whose checks passed. `evolution.timing.loss` stays false. Failures are shown, never hidden.
- [ ] **Step 6:** Methods-log entry for the day (including the "comparable position" definition and the bonus figure: Onca copy-number-only vs mutation-based (MutationTimeR, TCGA MC3) timing agreement); full suite `pixi run test`, `pixi run ruff check .`, `pixi run ruff format --check src tests scripts`, `pixi run typecheck` — all green.
- [ ] **Step 7: Commit** `feat(evolution): checks run, registry approved and frozen`.
