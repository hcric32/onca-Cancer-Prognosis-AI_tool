# Aggressiveness Part 1 — "How this tumour compares with TCGA <type>": implementation plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** For every analysed tumour, show where each existing genome-wide measure sits among
TCGA tumours of the same cancer type (percentile, uncertainty range and n). Also show a
gain/loss-by-arm bar graph against the tumour's own baseline, with the type's arm frequencies
shaded behind. Both appear in the browser, report, CLI, chat, comparison page and `onca plot`.

**Architecture:** A build script runs Onca's own tools over the TCGA ASCAT cohort and writes a
packaged, versioned `src/onca/data/type_panel.json`: sorted values per measure per type, the
doubled share, and arm gain/loss counts against the 2/4 baseline. At analysis time
`compute_type_panel` reads that file once and saves a `TypePanel` record in
`AnalysisResults.type_panel`, the same way step 2 saved `departures`. Every surface reads the
saved record through helpers in `onca/type_panel_display.py`. Unlike today's
`reference_comparisons`, this needs no user-built reference store.

**Tech Stack:** Python 3.12, pydantic v2, Altair 6, Jinja2/FastAPI, pytest. Run everything in
WSL with `~/.pixi/bin/pixi run …`.

**Spec:** `docs/superpowers/specs/2026-12-08-onca-aggressiveness-design.md` §5.4 (approved
2026-12-09). Read §5.4 and §3 before any task.

## Global Constraints

- **No prognosis, survival, treatment, resistance or "aggressive" wording** anywhere. The
  `POLICY` filter is unchanged. There is no composite score.
- **"Associated with … in published cohorts" lines:** none in this plan. They are added later,
  one at a time, after Harry approves each.
- **Reference group:** ASCAT QC `Pass` (as `QC_PASS` in `onca.reference.build`) **and** Onca QC
  verdict not `fail`. One sample per case, as the ASCAT release already provides.
- **Percentile:** mid-rank, `100 * (below + 0.5 * ties) / n`, the same formula as
  `ReferenceStore.percentile`. **Range:** the Wilson 95% interval on `p = (below + 0.5 * ties)
  / n` with `z = 1.959964`, written as whole-number percentiles. There is **no minimum group
  size**; every percentile shows n. A zero-variance distribution gives no percentile (as today).
- **Exact copy:**
  - Heading: `How this tumour compares with TCGA {type} (n = {n})`
  - Row: `{measure}: {value} — {pct}th percentile ({lo}th-{hi}th) of {n} TCGA {type} tumours`
    (use correct ordinals: 1st, 2nd, 3rd, 11th-13th, 21st…). Ranges use an ASCII hyphen.
  - Doubling row: `Doubled: yes|no — {k} of {n} TCGA {type} tumours are doubled ({pct}%,
    {lo}-{hi}%)`
  - Departures row: `Departures from the type's path: {count} (validated events only; no
    percentile)`. Use `differs_summary`'s validated counting from `onca/evolution/display.py`.
    Show `not available` when `evolution.departures` is None.
  - Source line (on every surface): `TCGA group: ASCAT segments from SNP arrays, QC-passing
    tumours (panel {version}).`
  - No type: `How this tumour compares with TCGA: no TCGA group for cancer type {type}.` Or,
    with no type given: `… add a cancer type to see this comparison.`
  - Old analyses: `How this tumour compares with TCGA: not available for analyses saved before
    this feature; re-run the analysis to see it.`
- **Input rule B (spec §5.4):** a row's badge is "not validated" when its measure is not
  validated (`validation_status.feature_validated(key)`), **or** its tool result carries
  `INPUT_OUTSIDE_VALIDATION` in `qc_flags`. The second case gives the reason text
  `OUTSIDE_VALIDATED_INPUT_NOTE`. Custom parameters give no percentile, matching
  `comparable_features`.
- **One comparison per measure:** when `type_panel` is present, surfaces omit the old
  `reference_comparisons` lines for the same features. Old analyses without `type_panel` keep
  their old lines. (Claude's call: two slightly different percentiles for one measure would
  confuse.)
- **Bar graph baseline:** 4 if the tumour is doubled, else 2 (spec §5.4). The validated arm
  calls use round(ploidy) instead, so the bar states are a display, not the validated arm calls.
  fig7 carries the note `Gains and losses here are measured against {baseline} copies and are
  not the validated arm calls (figure 2).`
- **QC-failed tumour:** the panel shows, with the existing QC-unreliable note beside it.
- Old results.json without `type_panel` must load unchanged. `type_panel` defaults to `None`.
  `schema_version` stays `"1"`. Regenerate `docs/contracts/results.schema.json` with
  `scripts/write_results_schema.py`.
- Numbers reach the chat model only as `{slots}`. Nothing identifies the sample to the model.
- Lint with `~/.pixi/bin/pixi run lint`. Format **only touched files** with
  `~/.pixi/bin/pixi run ruff format <files>`; never the whole repo. The suite is
  `~/.pixi/bin/pixi run test`.
- **Methods log:** each task that changes a method or a number adds a line to the day's entry in
  `docs/methods-and-changes-log.md`. Harry will write a report from it, so record what changed,
  why, and the numbers.

## Review Focus

1. **A cancer type missing from the panel**, or a typo such as `brca`, must normalise like
   `suggest_cancer_type`, or else give the no-group message. It must never crash or show an
   empty table. Test: Task 3 (`test_unknown_type_gives_message_not_panel`).
2. **A tumour whose measure equals the type's minimum or maximum**, or ties many values (e.g.
   aneuploidy score 0), must give a percentile in [0, 100] with a valid range. Test: Task 1
   (`test_percentile_at_extremes_and_ties`).
3. **No WGD call** (wgd tool failed or not run) means no bar graph baseline. The bar graph shows
   a gap message and the doubling row says `unknown`. Test: Task 3 (`test_no_wgd_call`) and
   Task 5 (`test_arm_bars_gap_without_wgd`).
4. **Input without allele-specific copy number** (e.g. CNVkit without a VCF): there are no LOH
   marks, and the LOH-fraction row is absent, not zero. Test: Task 3
   (`test_total_cn_only_input`).
5. **A comparison mixing a tumour with a panel and an old result without one** must render both,
   with the old one saying "not available". Test: Task 6
   (`test_comparison_with_old_result_panel`).

---

### Task 1: Panel models, loader and percentile range

**Files:**
- Create: `src/onca/type_panel.py`
- Test: `tests/test_type_panel.py`, fixture `tests/data/type_panel_small.json` (2 types, a few
  tumours each)

**Interfaces:**
- Produces (pydantic, `extra="forbid"`):
  - `ArmCounts(gain: int, loss: int, n: int)`
  - `TypeDistribution(n: int, measures: dict[str, list[float]], doubled_k: int, doubled_n: int,
    arms: dict[str, ArmCounts])`. Each `measures` list is sorted ascending.
  - `PanelFile(version: str, built_from: str, onca_version: str, approval_commit: str | None,
    types: dict[str, TypeDistribution])`
  - `load_type_panel() -> PanelFile`, read from package data `onca/data/type_panel.json` and
    cached with `functools.cache`. Validate that every measures list is sorted.
  - `percentile_with_range(values: Sequence[float], x: float) -> tuple[float, float, float] |
    None`, returning `(pct, lo, hi)` on a 0-100 scale, or None for empty or zero-variance input.
  - `share_with_range(k: int, n: int) -> tuple[float, float, float]`, a Wilson interval on a
    0-100 scale.
  - `arm_state(weighted_cn: float | None, baseline: int) -> int | None`: +1 when
    `weighted_cn - baseline >= 0.5`, -1 when `<= -0.5`, otherwise 0; None when `weighted_cn` is
    None. Shared by the build script (Task 2) and the analysis-time panel (Task 3).
  - `MEASURES: tuple[str, ...]`, in this display order: `"ploidy.fraction_genome_altered"`,
    `"wgii.wgii"`, `"aneuploidy.score"`, `"loh.loh_fraction"`,
    `"regions.amplification_count"`. CIN signatures (`"cin_signatures.<CX>"`) follow, sorted.
  - `MEASURE_NAMES: dict[str, str]` holds plain names ("Fraction of genome altered", "wGII",
    "Aneuploidy score (arms altered)", "LOH fraction", "Amplification regions").
  - `MEASURE_STATUS_KEY: dict[str, str]` maps each measure to its validation-status key:
    `regions.amplification_count` → `gene_cn.regions.amplification`, and the others to
    themselves (CIN → `cin_signatures`).

- [ ] **Step 1: Write failing tests.**

```python
def test_percentile_matches_reference_store_formula():
    pct, lo, hi = percentile_with_range([0.1, 0.2, 0.3, 0.4], 0.3)
    assert pct == 62.5 and lo < 62.5 < hi

def test_percentile_at_extremes_and_ties():
    v = [0, 0, 0, 0, 1, 2]
    for x in (0, -1, 2, 5):
        pct, lo, hi = percentile_with_range(v, x)
        assert 0 <= lo <= pct <= hi <= 100

def test_zero_variance_gives_none():
    assert percentile_with_range([0.0, 0.0, 0.0], 0.0) is None

def test_range_narrows_with_n():
    small = percentile_with_range(list(range(12)), 9.5)
    big = percentile_with_range(list(range(1200)), 950)
    assert (small[2] - small[1]) > (big[2] - big[1])

def test_loader_rejects_unsorted(tmp_path, monkeypatch): ...

def test_packaged_file_loads():   # skip until Task 2 has written the real file
    p = load_type_panel(); assert "BRCA" in p.types and p.version
```

- [ ] **Step 2: Run** `~/.pixi/bin/pixi run pytest tests/test_type_panel.py -q`. Expected:
  FAIL (ImportError).
- [ ] **Step 3: Implement.** The Wilson interval takes a float `k` (`below + 0.5 * ties`).
  Write it here; don't change `evolution.paths.wilson`'s int signature.
- [ ] **Step 4: Run** the tests again. Expected: PASS, with the packaged-file test skipped.
- [ ] **Step 5: Commit** `feat(panel): type panel models, loader and percentile ranges`.

### Task 2: Build script and packaged panel file

**Files:**
- Create: `scripts/validation/build_type_panel.py`
- Create (output): `src/onca/data/type_panel.json`
- Modify: `pyproject.toml` / package-data config if `src/onca/data/*.json` is not already
  included (check how `evolution_paths.json` ships)
- Test: `tests/validation/test_build_type_panel.py`

**Interfaces:**
- Consumes: Task 1 models, `MEASURES`. The tools run are `PloidyTool, WgdTool, AneuploidyTool,
  WgiiTool, LohTool, GeneCnTool`, with the same loop shape as
  `scripts/validation/build_evolution_paths.py` (`load_rows`: one tumour at a time, no results
  kept). The QC verdict comes from `assess_quality(profile, wgd_call)`.
- Produces: `row_for(name, cancer_type, profile) -> dict` (one tumour's measures,
  `wgd: bool | None`, `qc_verdict`, and `arm.<arm>` states in {-1, 0, 1, None}), plus
  `aggregate(df: pd.DataFrame) -> dict[str, TypeDistribution]`.
  - `regions.amplification_count`: the number of `gene_cn` evidence regions with `type ==
    "amplification"` on autosomes.
  - Arm state against the baseline (`arm_state` is from Task 1): `arm_state(weighted_cn,
    baseline)`, with baseline 4 if `wgd` else 2. A tumour with `wgd is None` is left out of the
    arm counts and the doubled share.
  - CIN signatures: join `cin_signatures.*` from the built reference store
    (`ReferenceStore.load(reference_dir(), all_features=True)`) on case. Missing rows are
    absent, not zero.
  - Exclude tumours with `qc_verdict == "fail"`. The ASCAT QC filter is as in
    `build_evolution_paths`.
  - Round values to 4 decimal places. `version = "2026-12-09.1"`. Record the raw summary sha256
    in `built_from`, as the paths file does.

- [ ] **Step 1: Write failing tests** for `aggregate` on a hand-built DataFrame:

```python
def test_qc_fail_excluded_and_values_sorted():
    d = aggregate(df_with(types=["BRCA"]*3, qc=["pass","warn","fail"], fga=[0.3,0.1,0.9]))
    assert d["BRCA"].measures["ploidy.fraction_genome_altered"] == [0.1, 0.3]

def test_doubled_share_skips_unknown_wgd(): ...
def test_arm_counts_use_doubled_baseline(): ...   # weighted_cn 3.0, wgd True -> loss; wgd False -> gain
def test_missing_cin_is_absent_not_zero(): ...
```

- [ ] **Step 2: Run** them. Expected: FAIL.
- [ ] **Step 3: Implement** the script, with `--limit` and `--out`, like
  `build_evolution_paths.main`.
- [ ] **Step 4: Run** the tests. Expected: PASS. Then run a smoke build: `~/.pixi/bin/pixi run
  python -m scripts.validation.build_type_panel --limit 200 --out /tmp/tp.json`.
- [ ] **Step 5: Full build** in WSL (detached with `setsid nohup` if it is long; log to
  `~/onca-data/validation/type_panel.log`). Write the packaged file, then un-skip the Task 1
  packaged-file test.
- [ ] **Step 6: Record** in the methods log the counts per type, the n excluded by each QC rule,
  the file size and the version.
- [ ] **Step 7: Commit** `feat(panel): build and package TCGA type panel 2026-12-09.1`.

### Task 3: Compute and save the panel at analysis time

**Files:**
- Create: `src/onca/type_panel_compute.py`
- Modify: `src/onca/results.py` (add `type_panel: TypePanel | None = None` to
  `AnalysisResults`), `src/onca/evidence/build.py` (in `run_analysis_with_evidence`, after
  `evolution=`; the amplification count comes from `collected["gene_cn"].regions`),
  `docs/contracts/results.schema.json` (regenerate)
- Test: `tests/test_type_panel_compute.py`

**Interfaces:**
- Consumes: Task 1, `comparable_features`, `suggest_cancer_type`, `EvolutionReading`.
- Produces (pydantic, `extra="forbid"`, in `type_panel_compute.py`):
  - `PanelRow(measure: str, value: float, percentile: float | None, lo: float | None, hi: float
    | None, n: int, validated: bool, reason: str | None, source_result_id: str)`
  - `ArmBar(arm: str, chromosome: str, delta: float | None, state: Literal["gain", "loss",
    "neutral", "not_called"], loh: bool, type_gain: float | None, type_loss: float | None,
    type_n: int)`. `delta` is `weighted_cn - baseline`; `type_gain` and `type_loss` are shares
    from 0 to 1.
  - `TypePanel(cancer_type: str, n: int, panel_version: str, rows: list[PanelRow], doubled:
    bool | None, doubled_k: int, doubled_n: int, departures: int | None, baseline: int | None,
    arms: list[ArmBar])`
  - `compute_type_panel(results: AnalysisResults, amplification_count: int | None, panel:
    PanelFile) -> TypePanel | None`. It returns None when `cancer_type` is None or not in the
    panel after `suggest_cancer_type`. Surfaces tell those two cases apart by `cancer_type`.
  - Arm LOH mark: at least `arm.altered_fraction` (0.8) of the covered arm has rounded
    `minor_cn == 0`, and the arm is not a loss. With no allele-specific data, `loh` is False and
    the LOH-fraction row is absent. Compute this from the profile's segments, so the signature
    also takes `profile: TumourProfile`.

- [ ] **Step 1: Write failing tests** against the small fixture panel:
  `test_rows_follow_measure_order_and_badges`,
  `test_input_outside_validation_marks_row_not_validated_with_reason`,
  `test_custom_params_give_no_row`, `test_unknown_type_gives_message_not_panel` (`"brca"`
  normalises to BRCA; `"XYZ"` gives None), `test_no_wgd_call` (doubled None, baseline None,
  arms with delta but no state), `test_total_cn_only_input`, `test_departures_count_validated`,
  `test_old_results_without_key_load`, and `test_schema_file_is_current` (the existing schema
  test should cover this).
- [ ] **Step 2: Run.** Expected: FAIL.
- [ ] **Step 3: Implement** and wire it into `run_analysis_with_evidence`. Regenerate the
  schema.
- [ ] **Step 4: Run** the new tests, then `~/.pixi/bin/pixi run pytest tests/evidence tests/agent
  -q -m "not llm"`. Expected: PASS. If fixtures compare whole results, update only their
  `type_panel` field.
- [ ] **Step 5: Commit** `feat(panel): save the TCGA type comparison with each analysis`.

### Task 4: Display helpers, report subsection and CLI line

**Files:**
- Create: `src/onca/type_panel_display.py`
- Modify: `src/onca/agent/report.py` (new subsection after the genome-wide measures; skip the
  old reference lines for features in the panel), `src/onca/cli.py` (one line under the summary:
  `Compared with TCGA {type}: {k} measures, see report`), `src/onca/formatting.py` if the
  reference-line skipping belongs there
- Test: `tests/test_type_panel_display.py`

**Interfaces:**
- Produces: `panel_heading(r) -> str`, `panel_rows(r) -> list[dict[str, str]]` (keys `measure`,
  `value`, `percentile`, `badge`), `doubling_line(r) -> str`, `departures_line(r) -> str`,
  `panel_source(r) -> str`, `panel_unavailable(results) -> str | None`, and `ordinal(n: int) ->
  str`. All copy is exactly as in Global Constraints.
- [ ] **Step 1: Write failing tests** for every copy string, ordinals (1st, 2nd, 3rd, 11th,
  12th, 13th, 21st, 22nd, 101st), the old-analysis message, the no-type and unknown-type
  messages, and `test_report_omits_old_reference_lines_when_panel_present`.
- [ ] **Step 2-4:** Run (FAIL), implement, run (PASS).
- [ ] **Step 5: Commit** `feat(panel): report and CLI show the TCGA type comparison`.

### Task 5: Figures (fig7 arm bars, fig8 percentile strips) and the browser block

**Files:**
- Modify: `src/onca/figures/data.py` (add a `panel` table to `FigureTables`), `src/onca/figures/
  charts.py` (`arm_bars_chart`, `panel_strips_chart`), `src/onca/figures/render.py` (register
  `"fig7"` and `"fig8"`), `src/onca/figures/options.py` if figures are listed there,
  `src/onca/ui/views.py`, `src/onca/ui/templates/analysis.html` (block after the genome-wide
  measures; reference lines filtered as in Task 4)
- Test: `tests/figures/test_type_panel_figures.py`, `tests/ui/test_type_panel_block.py`

**Interfaces / decisions:**
- **fig7 `arm_bars_chart`:** one bar per arm in genome order; height is `delta`, clipped at ±4
  with the true value in the tooltip.
  - Colours: gain uses the existing gain colour and loss the existing loss colour from
    `figures/theme.py`. `not_called` is grey and hatched or light.
  - LOH arms get a small marker above the axis.
  - Behind each bar there is a light band to `+type_gain * 2` above zero and `-type_loss * 2`
    below. Label the scale "share of TCGA {type} with this arm gained/lost". Use a secondary
    axis or a note; pick whichever reads clearly.
  - Title: `Arm gains and losses against baseline {baseline}`. With no baseline, call
    `gap_chart` with `"Doubling not called, so no baseline for the bar graph."`.
- **fig8 `panel_strips_chart`:** one row per panel measure. It shows the type's values as faint
  ticks, and the tumour's value as a mark coloured by the badge. Each row is labelled with
  `panel_rows` text.
- **Browser:** heading, rows table, doubling and departures lines, source line, then fig7 and
  fig8 embedded as the other figures are.
- [ ] **Step 1: Write failing tests:** `test_fig7_and_fig8_registered`,
  `test_arm_bars_gap_without_wgd`, `test_arm_bars_clip_keeps_tooltip_value`,
  `test_block_renders_rows_and_source`, `test_old_result_block_says_unavailable`, and
  `test_qc_failed_block_marked_unreliable`.
- [ ] **Step 2-4:** Run (FAIL), implement, run (PASS). Open one real analysis page in a browser
  (headless, as in earlier stages) and look at fig7 and fig8.
- [ ] **Step 5: Commit** `feat(panel): arm bar graph, percentile strips and browser block`.

### Task 6: Comparison page and comparison figure

**Files:**
- Modify: `src/onca/compare/output.py` (panel lines per tumour), `src/onca/ui/routes_compare.py`,
  `src/onca/ui/templates/comparison.html`, `src/onca/figures/compare_charts.py` (`"fig6"`:
  stacked fig7 bars, one row per tumour)
- Test: `tests/compare/test_type_panel_compare.py`

**Decisions:** a side-by-side table has rows for measures and columns for tumours. Each cell is
`{pct}th ({lo}-{hi})` plus a badge, and the column header names the tumour's type and n. Tumours
of different types each name their own type.
- [ ] **Step 1: Write failing tests:** `test_side_by_side_rows`,
  `test_comparison_with_old_result_panel`, and `test_mixed_types_name_their_own_type`.
- [ ] **Step 2-4:** Run (FAIL), implement, run (PASS).
- [ ] **Step 5: Commit** `feat(panel): comparison page shows each tumour's TCGA comparison`.

### Task 7: Chat values, lookup and grounding

**Files:**
- Modify: `src/onca/agent/summaries.py` (panel values as slots and ids; skip old reference
  values for features in the panel), `src/onca/agent/lookups.py` (a `type_panel` lookup),
  `src/onca/agent/grounding.py` (a percentile or range in an answer must come from a panel slot)
- Test: `tests/agent/test_type_panel_chat.py`, `tests/agent/test_grounding.py` (extend)

- [ ] **Step 1: Write failing tests:** `test_panel_values_are_slots_without_sample_label`,
  `test_unslotted_percentile_is_dropped`, `test_prognosis_wording_still_blocked` (e.g. "this
  suggests a poor outlook" around a panel value is removed by `POLICY`), and
  `test_old_result_chat_says_unavailable`.
- [ ] **Step 2-4:** Run (FAIL), implement, run (PASS), including `-m "not llm"` on
  `tests/agent`.
- [ ] **Step 5: Commit** `feat(chat): answer from the TCGA type comparison`.

### Task 8: Real-tumour check, full suite and methods log

**Files:** `docs/methods-and-changes-log.md`, and the spec header if anything was decided along
the way.

- [ ] **Step 1:** Run `onca analyse` on two real TCGA tumours, one doubled and one not, and on
  one CNVkit fixture (input outside validation). Read the report, the CLI line, the browser page
  and one chat answer. Check against every copy string and rule B.
- [ ] **Step 2:** `~/.pixi/bin/pixi run lint` and `~/.pixi/bin/pixi run test`. Expected: all
  pass. Record the count.
- [ ] **Step 3:** Methods log entry covering:
  - the panel version and how it was built;
  - the reference-group rules and the exclusion counts;
  - the percentile and range method;
  - rule B;
  - the 2/4 baseline for the bar graph and how it differs from the arm calls' round(ploidy)
    baseline;
  - the old reference lines being replaced;
  - the test count.
- [ ] **Step 4: Commit** `docs: methods log for the TCGA type comparison panel`.
