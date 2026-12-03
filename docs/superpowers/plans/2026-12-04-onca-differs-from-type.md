# How a tumour differs from its cancer type: implementation plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Show, for a doubled tumour, where its evolution departs from its TCGA cancer type.
The departures are timing unlike its type, events uncommon in its type, matches, and placement
against the type's common gains. They appear in the browser, report, CLI, chat and comparison
page, plus a chromosome map of timed events.

**Architecture:** `assess_evolution` computes a `Departures` record once at analysis time from
the packaged paths and saves it in `EvolutionReading.departures`. Every surface reads that saved
record through helpers in `onca/evolution/display.py`, so the wording never drifts. The paths
file is not rebuilt. The timed-vote count n is recovered exactly from each tier's stored fraction
and Wilson bounds.

**Tech Stack:** Python 3.12, pydantic v2, Altair 6 (Vega-Lite), Jinja2/FastAPI, pytest. Run
everything in WSL with `~/.pixi/bin/pixi run …`.

**Spec:** `docs/superpowers/specs/2026-12-03-onca-differs-from-type-design.md` (approved by Harry
2026-12-04). Read §5.2 and §5.5 before any task: they hold every rule and value used here.

## Global Constraints

- Confident type tier: `ci_low > 0.5` (strict). "Uncommon": prevalence `< 0.10` (strict), or the
  event is absent from the path. "Common" (placement): prevalence `>= 0.20` and a confident tier.
  Name these `CONFIDENT_CI_LOW = 0.5`, `UNCOMMON_PREVALENCE = 0.10` and `COMMON_PREVALENCE =
  0.20` in `src/onca/evolution/departures.py`.
- Which kinds go where (spec §5.5.3):
  - LOH is never in timing-unlike, matches, placement or the map's timing shading; it is only in
    uncommon.
  - Amplification (`present`) is only in uncommon.
  - Losses are eligible everywhere and keep the "not validated" badge.
  - Placement counts gains only, with losses on a separate line.
- Only `before`/`after` labels are timed. `ambiguous` means "has it, timing ambiguous".
- Summary counts include only events whose label is validated (`label_validated(e)` in
  `display.py`).
- No interpretation, prognosis or treatment wording anywhere. The existing `POLICY` filter is
  unchanged.
- Numbers reach the model only as `{slots}`. Nothing identifies the sample to the model.
- Old results.json files without `departures` must load unchanged. `departures` defaults to
  `None`. `schema_version` stays `"1"`.
- Gain-timing caveat scope is unchanged:
  - one note under the evolution table (`gain_timing_note`);
  - one chat closing line when an answer cites a **gain's** label, departure or tier value;
  - no other copies.
- Formatting:
  - Percentages are whole numbers (`round(x * 100)`).
  - Ranges are written `69-90%`, with an ASCII hyphen.
  - Every frequency shows its n.
- Exact copy:
  - Heading: `How this tumour differs from doubled TCGA {type} (n = {n_doubled})`
  - Summary: `{k} timing departure(s), {m} uncommon event(s) (validated events only)`. Use
    singular forms for 1: "1 timing departure", "1 uncommon event".
  - Unavailable (old analyses): `How this tumour differs: not available for analyses saved
    before this feature; re-run the analysis to see it.`
  - CLI: `Differs from TCGA {type}: {summary}`
- Lint with `~/.pixi/bin/pixi run lint`. Format **only the files you touched**, with
  `~/.pixi/bin/pixi run ruff format <files>`; never format the whole repo. The standard suite is
  `~/.pixi/bin/pixi run test`.

## Review Focus

1. A cancer type with no path (`labels_only`, or under 40 doubled tumours) must give
   `departures = None`. Every surface shows the evolution message, never a crash or an empty
   block. Test: Task 2 (`test_no_path_gives_no_departures`) and Task 3
   (`test_display_without_departures`).
2. A doubled tumour whose events are all ambiguous or uncounted must still show the block, with
   "0 timing departures, 0 uncommon events (validated events only)". Test: Task 2
   (`test_all_ambiguous_tumour`).
3. Old results.json (pre-feature fixtures `tests/data/results_pre_qc.json` and a placed reading
   without the key) must load in the report, browser page, chat summary, comparison and figures.
   Test: Task 3 (`test_old_reading_loads_and_says_unavailable`) and Task 6
   (`test_comparison_with_old_result`).
4. A QC-failed tumour must show the block, with the existing QC note beside it. Test: Task 4
   (`test_qc_failed_block_marked_unreliable`).
5. A comparison where one tumour is undoubled or has another cancer type must keep the shared
   lists to placed tumours only, with each departure naming its own type. Test: Task 6
   (`test_shared_lists_skip_unplaced_and_name_types`).

---

### Task 1: Recover each tier's timed-vote n

**Files:**
- Modify: `src/onca/evolution/paths.py`
- Test: `tests/evolution/test_paths_timed_n.py` (create)

**Interfaces:**
- Produces:
  - `timed_votes(e: TierEvent) -> int` in `paths.py`: the unique n in `1..e.n_with_event` with
    `round(e.fraction_in_tier * n) / n == e.fraction_in_tier` and
    `wilson(k, n) == (e.ci_low, e.ci_high)`.
  - `wilson(k: int, n: int, z: float = 1.959964) -> tuple[float, float]`, moved into `paths.py`
    verbatim from `scripts/validation/build_evolution_paths.py:51-57`. The script imports it from
    `onca.evolution.paths`, so there is one copy.
  - `load_evolution_paths()` raises `ValueError("evolution paths: no unique timed n for <type>
    <event_id>")` if any event fails.

- [ ] **Step 1: Write the failing tests.**

```python
def test_every_packaged_event_has_a_unique_timed_n():
    paths = load_evolution_paths()
    events = [e for p in paths.paths.values() for e in p.events]
    assert len(events) == 2620
    for e in events:
        n = timed_votes(e)
        k = round(e.fraction_in_tier * n)
        assert 1 <= n <= e.n_with_event and wilson(k, n) == (e.ci_low, e.ci_high)

def test_stad_20q_gain_timed_n():
    e = next(x for x in load_evolution_paths().paths["STAD"].events if x.event_id == "20q_gain")
    assert timed_votes(e) == 77  # 62 of 77 after doubling (0.8051948...)

def test_unrecoverable_event_is_refused():
    bad = TierEvent(event_id="1p_gain", kind="gain", tier="after", fraction_in_tier=0.7,
                    ci_low=0.1, ci_high=0.2, prevalence=0.5, n_with_event=10)
    with pytest.raises(ValueError, match="no unique timed n"):
        timed_votes(bad)
```

- [ ] **Step 2: Run** `~/.pixi/bin/pixi run pytest tests/evolution/test_paths_timed_n.py -q`.
  Expected: FAIL (`ImportError: timed_votes`).
- [ ] **Step 3: Implement `wilson`, `timed_votes`, and the load-time check.** `load_evolution_paths`
  stays `@cache`d and calls `timed_votes` on every event once. Change the script's import of
  `wilson` and run `tests/test_build_evolution_paths*.py`, if present, to confirm the script is
  unchanged.
- [ ] **Step 4: Run** the test file again, then `~/.pixi/bin/pixi run pytest tests/evolution -q`.
  Expected: PASS.
- [ ] **Step 5: Commit** `feat(evolution): recover each tier's timed-vote n from stored bounds`.

### Task 2: Compute and save the departures

**Files:**
- Create: `src/onca/evolution/departures.py`
- Modify: `src/onca/evolution/reading.py` (add `departures: Departures | None = None` to
  `EvolutionReading`; set it in the `placed` branch of `assess_evolution`)
- Test: `tests/evolution/test_departures.py` (create)

**Interfaces:**
- Consumes: `timed_votes`, `TierEvent` and `CancerTypePath` from Task 1; `PathEvent`.
- Produces (pydantic models with `extra="forbid"`, in `departures.py`):
  - `TimingDeparture(event_id: str, kind: Literal["gain","loss"], label:
    Literal["before","after"], type_tier: Literal["before","after"], fraction: float, ci_low:
    float, ci_high: float, n_timed: int)`
  - `UncommonEvent(event_id: str, kind: EventKind, prevalence: float, n_with_event: int,
    in_path: bool)`
  - `PathPlacement(event_id: str, kind: Literal["gain","loss"], type_tier:
    Literal["before","after"], prevalence: float, fraction: float, ci_low: float, ci_high:
    float, n_timed: int, status: Literal["same_side","other_side","ambiguous","lacks"])`
  - `Departures(cancer_type: str, n_doubled: int, paths_version: str, timing_unlike:
    list[TimingDeparture], uncommon: list[UncommonEvent], matches: list[str], path_events:
    list[PathPlacement])`
  - `compute_departures(events: Sequence[PathEvent], path: CancerTypePath, paths_version: str)
    -> Departures`

  Rules (spec §5.2, §5.5):
  - **Confident tier:** `ci_low > CONFIDENT_CI_LOW`.
  - **`timing_unlike`:** the tumour's gain or loss with label before/after where the path has
    that event with a confident tier on the opposite side. Order by `fraction`, highest first.
  - **`matches`:** event ids, in the tumour's event order, for gains and losses whose label
    equals a confident tier.
  - **`uncommon`:** any tumour event (any label) whose path prevalence is
    `< UNCOMMON_PREVALENCE`, or which is absent from the path (`in_path=False`, prevalence 0.0,
    `n_with_event` 0). Order by prevalence, lowest first.
  - **`path_events`:** every path gain or loss with a confident tier, with the tumour's status:
    - `same_side`: label equals the tier;
    - `other_side`: before/after on the other side;
    - `ambiguous`: label ambiguous;
    - `lacks`: the tumour has no such event.

- [ ] **Step 1: Write the failing tests.** Use a hand-built `CancerTypePath` (n_doubled 100)
  whose events have Wilson bounds from `wilson()`, so `timed_votes` succeeds. Build them with a
  helper `tier(event_id, kind, tier, k, n, n_with_event)`.

```python
def test_timing_unlike_needs_a_confident_opposite_tier():
    path = make_path(tier("8q_gain", "gain", "after", 41, 50, 60))   # ci_low ~0.69
    d = compute_departures([ev("8q_gain", "gain", "before")], path, "v")
    assert [x.event_id for x in d.timing_unlike] == ["8q_gain"]
    assert d.timing_unlike[0].n_timed == 50 and d.timing_unlike[0].type_tier == "after"

def test_coin_flip_tier_is_never_a_departure():
    # choose k, n so wilson(k, n)[0] <= 0.5, e.g. 11 of 20
    path = make_path(tier("8q_gain", "gain", "after", 11, 20, 25))
    assert compute_departures([ev("8q_gain", "gain", "before")], path, "v").timing_unlike == []

def test_ci_low_exactly_half_is_not_confident(monkeypatch): ...
    # build a TierEvent with ci_low == 0.5 by monkeypatching timed_votes to return n;
    # it is neither a departure nor a match nor in path_events

def test_loh_and_amplification_never_timed():
    path = make_path(tier("17p_loh", "loh", "before", 30, 30, 30))
    d = compute_departures([ev("17p_loh", "loh", "after"), ev("MYC_amp", "amplification", "present")], path, "v")
    assert d.timing_unlike == [] and d.matches == [] and d.path_events == []
    assert [u.event_id for u in d.uncommon] == ["MYC_amp"] and d.uncommon[0].in_path is False

def test_uncommon_is_strictly_below_ten_percent():
    path = make_path(tier("3q_gain", "gain", "after", 5, 6, 9),   # prevalence 0.09
                     tier("5p_gain", "gain", "after", 8, 9, 10))  # prevalence 0.10 exactly
    d = compute_departures([ev("3q_gain", "gain", "ambiguous"), ev("5p_gain", "gain", "after")], path, "v")
    assert [u.event_id for u in d.uncommon] == ["3q_gain"]

def test_path_events_statuses():
    # same_side, other_side, ambiguous, lacks each appear once, for gains and losses only

def test_all_ambiguous_tumour():
    # every tumour event ambiguous -> timing_unlike == [], matches == [], statuses "ambiguous"/"lacks"

def test_no_path_gives_no_departures():
    # assess_evolution for a cancer type with no path -> status "labels_only", departures is None

def test_placed_reading_saves_departures_with_paths_version():
    # assess_evolution on tests.evolution.test_reading.doubled_with_17p_loss with
    # patch_luad_path -> reading.departures.paths_version == load_evolution_paths().version

def test_old_reading_without_key_loads():
    data = placed().model_dump(); data.pop("departures", None)
    assert EvolutionReading.model_validate(data).departures is None
```

- [ ] **Step 2: Run** `~/.pixi/bin/pixi run pytest tests/evolution/test_departures.py -q`.
  Expected: FAIL (`ModuleNotFoundError`).
- [ ] **Step 3: Implement** the models, `compute_departures` and the `assess_evolution` wiring
  (pass `paths.version`).
- [ ] **Step 4: Run** the file, then `~/.pixi/bin/pixi run pytest tests/evolution tests/agent
  -q -m "not llm"`. Expected: PASS. If fixtures compare whole readings, update only their
  expected `departures` field.
- [ ] **Step 5: Commit** `feat(evolution): save how a tumour departs from its cancer type`.

### Task 3: Display helpers, report subsection and CLI line

**Files:**
- Modify: `src/onca/evolution/display.py`, `src/onca/cli.py` (under the evolution line, near
  `cli.py:130`)
- Test: `tests/evolution/test_display_departures.py` (create)

**Interfaces:**
- Consumes: `Departures` from Task 2; the existing `label_validated` and `_badge` in
  `display.py`.
- Produces, in `display.py`:
  - `DIFFERS_UNAVAILABLE` (the exact copy in Global Constraints)
  - `differs_heading(r: EvolutionReading) -> str | None` (None when `r.status != "placed"`)
  - `differs_summary(r: EvolutionReading) -> str | None`
  - `tier_text(fraction, ci_low, ci_high, n_timed, side) -> str`, giving e.g.
    `"after in 82% (69-90%, n = 50)"`
  - `prevalence_text(u: UncommonEvent, r: EvolutionReading) -> str`, giving
    `"in 6% of 219 doubled TCGA STAD tumours"` or `"not seen in doubled TCGA STAD tumours"`
  - `departure_rows(r) -> list[dict[str, str]]`, with keys
    `event, this_tumour, type_text, badge`
  - `uncommon_rows(r) -> list[dict[str, str]]`, with keys `event, type_text, badge`
  - `matches_line(r) -> str | None`, e.g. `"Matches its type: 7p gain, 7q gain (after
    doubling); 17p loss (before doubling)"`. Group by label in tumour order; None when empty.
  - `placement_lines(r) -> list[str]`, giving up to four lines:
    - `"Of STAD's common after-doubling gains, this tumour has 5 of 12 (7p, 7q, 13q, 20p, 20q)."`
    - the same for before-doubling gains;
    - `"Of STAD's common after-doubling losses (not validated), this tumour has 2 of 9 (…)."`
    - the same for before-doubling losses.
    Omit any line whose type has no common events on that side.
  - `differs_markdown(r) -> list[str]`, inserted by `evolution_markdown` after the notes and
    before the evidence table. It holds the heading, summary, the "Timing unlike its type" rows
    as sentences, "Uncommon in its type", the matches line, the placement lines, and the
    unavailable line when `r.status == "placed"` and `r.departures is None`.
  - `differs_cli_line(r) -> str | None`

- [ ] **Step 1: Write the failing tests.** Build readings with `placed(departures=…)` from
  `tests/evolution/test_display.py`.

```python
def test_summary_counts_validated_events_only():
    # departures: 8q_gain (validated gain) and 17p_loss (not validated loss) in timing_unlike;
    # 3q_gain untested allele state (reason UNTESTED_STATE) in uncommon
    assert differs_summary(r) == "1 timing departure, 0 uncommon events (validated events only)"

def test_tier_text_whole_percent_and_n():
    assert tier_text(0.8051948, 0.7031, 0.8782, 77, "after") == "after in 81% (70-88%, n = 77)"

def test_rows_carry_the_events_badges():
    assert [x["badge"] for x in departure_rows(r)] == ["validated", "not validated"]

def test_markdown_order_heading_before_table():
    md = evolution_markdown(r); i = md.index(differs_heading(r))
    assert i < next(j for j, x in enumerate(md) if x.startswith("| Event"))

def test_old_reading_loads_and_says_unavailable():
    assert DIFFERS_UNAVAILABLE in "\n".join(evolution_markdown(placed()))   # departures None

def test_display_without_departures():
    r = placed(status="labels_only", message="Cancer-type path not available: …")
    assert differs_heading(r) is None and differs_markdown(r) == []

def test_cli_prints_differs_line(capsys): ...   # same pattern as test_cli_prints_evolution_line_and_notes
```

- [ ] **Step 2: Run** the file. Expected: FAIL (`ImportError`).
- [ ] **Step 3: Implement** the helpers and wire `evolution_markdown` and the CLI.
- [ ] **Step 4: Run** `~/.pixi/bin/pixi run pytest tests/evolution tests/agent/test_report.py
  -q`. Expected: PASS. Update exact-list report tests only where the new subsection appears.
- [ ] **Step 5: Commit** `feat(evolution): show how a tumour differs from its type in report and CLI`.

### Task 4: Browser analysis page block

**Files:**
- Modify: `src/onca/ui/views.py`, `src/onca/ui/templates/analysis.html` (the block goes inside
  `#evolution-path`, above the evolution table), `src/onca/ui/static/*.css` (only if a class
  needs a style; reuse existing table and badge styles)
- Test: `tests/ui/test_evolution_section.py` (extend)

**Interfaces:**
- Consumes: the Task 3 helpers.
- Produces: `AnalysisView` fields `differs_heading: str = ""`, `differs_summary: str = ""`,
  `differs_departures: list[dict[str, str]]`, `differs_uncommon: list[dict[str, str]]`,
  `differs_matches: str = ""`, `differs_placement: list[str]` and `differs_unavailable: str =
  ""`. The template renders, in order: heading, summary, the "Timing unlike its type" table
  (Event | This tumour | TCGA type | Status), "Uncommon in its type", matches, placement.

- [ ] **Step 1: Write the failing tests.** `test_differs_block_above_table` checks the heading
  text appears and its index is before `class="evolution-table"`.
  `test_qc_failed_block_marked_unreliable` checks that with `placed(qc_unreliable=True,
  departures=…)` both the heading and `QC_NOTE` appear. `test_old_analysis_shows_unavailable`
  checks the page body contains `html.escape(DIFFERS_UNAVAILABLE)`.
- [ ] **Step 2: Run** `~/.pixi/bin/pixi run pytest tests/ui/test_evolution_section.py -q`.
  Expected: FAIL.
- [ ] **Step 3: Implement** the view fields and template.
- [ ] **Step 4: Run** `~/.pixi/bin/pixi run pytest tests/ui -q`. Expected: PASS.
- [ ] **Step 5: Commit** `feat(ui): differs-from-type block on the analysis page`.

### Task 5: Chromosome map (fig6) for one tumour, and stacked maps for comparisons (fig5)

**Files:**
- Modify: `src/onca/figures/charts.py` (new `evolution_map_chart`), `src/onca/figures/render.py`
  (`build_charts` adds `"fig6"`; `_notes` adds a "Figure 6 - evolution map" block),
  `src/onca/figures/compare_charts.py` (`build_comparison_charts` adds `"fig5"`),
  `src/onca/figures/theme.py` (any new constants)
- Test: `tests/figures/test_evolution_map.py` (create)

**Interfaces:**
- Consumes: `FigureTables.evolution` (an `EvolutionReading | Gap`), `Departures`, the Task 1
  `timed_votes`, and `load_evolution_paths()` for the type row.
- Produces:
  - `evolution_map_rows(r: EvolutionReading) -> list[dict[str, Any]]`, one row per arm in
    genome order, with keys:
    - `arm`, `chromosome`;
    - `event` (`"gain"`, `"loss"` or `""`);
    - `label` (`"before"`, `"after"`, `"ambiguous"` or `""`);
    - `departure: bool`, `loh: bool`;
    - `type_before`, `type_after`: shares of **all** doubled tumours of the type with that arm's
      **gain** timed before or after. Derive them from `timed_votes`, `fraction_in_tier` and
      `tier`, divided by `n_doubled`; use 0.0 when the gain is absent from the path.
  - `evolution_map_chart(t: FigureTables, opts: Options) -> Chart`
  - `evolution_map_comparison_chart(t: ComparisonTables, opts: Options) -> Chart`, which stacks
    one `evolution_map_chart` per placed tumour from `t.per_tumour`, each titled with its label
    and cancer type.
  - The caption, always shown: `"Arms only: doubling copies the whole genome and has no
    location. Type row: share of doubled TCGA {type} tumours with the arm's gain timed before or
    after doubling (n = {n_doubled}); LOH timing is not shown."`
  - Colours: reuse the existing evolution chart's palette and `fig.colours.*`. Departures are
    outlined, and LOH is a small marker.
  - The draw tool (`agent/draw.py`) keeps `fig1`–`fig4`. fig5 and fig6 are not offered to the
    chat, so the `fig[1-4]` grounding token is unchanged.

- [ ] **Step 1: Write the failing tests.**
  - `test_map_rows_type_shares`: on the STAD path, an 8q gain tier after 0.82 with n_timed 50 and
    n_doubled 219 gives `type_after == round(41/219, 6)` within 1e-9.
  - `test_map_marks_departures_and_loh`.
  - `test_map_has_no_loh_timing`: no row key holds an LOH share.
  - `test_build_charts_includes_fig6_for_placed_and_gap_otherwise`.
  - `test_comparison_fig5_stacks_placed_tumours_only`.
- [ ] **Step 2: Run** `~/.pixi/bin/pixi run pytest tests/figures/test_evolution_map.py -q`.
  Expected: FAIL.
- [ ] **Step 3: Implement.** A Gap reading, or `departures is None`, gives `gap_chart` with
  `DIFFERS_UNAVAILABLE` or the reading's message.
- [ ] **Step 4: Run** `~/.pixi/bin/pixi run pytest tests/figures tests/ui -q`. Expected: PASS.
  Existing tests that list chart names exactly gain `fig6` (single) or `fig5` (comparison).
- [ ] **Step 5: Commit** `feat(figures): evolution map of timed arm events against the cancer type`.

### Task 6: Comparison file lines and the comparison browser page

**Files:**
- Modify: `src/onca/compare/output.py` (`evolution_lines`), `src/onca/ui/routes_compare.py`,
  `src/onca/ui/templates/comparison.html`
- Test: `tests/compare/test_evolution_pairs.py` (extend; update exact-list expectations),
  `tests/ui/test_compare.py` (extend)

**Interfaces:**
- Consumes: the Task 3 helpers and `Departures`.
- Produces: `evolution_lines(ts)` appends the following after each tumour's existing line and
  notes:
  - `"{label}: Differs from TCGA {type}: {summary}"` when it has departures, or
    `"{label}: How this tumour differs: not available …"` when placed without them.
  - Then, once, when two or more tumours are placed:
    - `"Shared timed events: 8q gain before doubling (A, B); 20q gain after doubling (A, C)"`,
      or `"Shared timed events: none"`;
    - `"Shared departures (each relative to its tumour's own cancer type): 8q gain (A: STAD, B:
      STAD)"`, or `"Shared departures: none"`.
  - Shared means the same event id and the same before/after label in ≥ 2 placed tumours.
    Ambiguous labels never count, and unplaced tumours are skipped. The lines go before the
    final `RESEARCH_LINE`.
  - The comparison page renders `cf.evolution` as a new "Evolution path" section, a `<ul>` of
    the lines, before the figures section. Older comparison files with `evolution == []` show no
    section.

- [ ] **Step 1: Write the failing tests:**
  - `test_shared_timed_events_and_departures`
  - `test_shared_lists_skip_unplaced_and_name_types`: B undoubled, C a different type
  - `test_comparison_with_old_result`: a tumour whose reading has no `departures`
  - `test_comparison_page_shows_evolution_section`
  - `test_comparison_page_without_evolution_lines`
- [ ] **Step 2: Run** `~/.pixi/bin/pixi run pytest tests/compare tests/ui/test_compare.py -q`.
  Expected: FAIL.
- [ ] **Step 3: Implement.**
- [ ] **Step 4: Run** the same command. Expected: PASS. Keep `test_comparison_chat_letter_keys_only`
  green: real tumour labels must not reach the comparison chat's model payload.
- [ ] **Step 5: Commit** `feat(compare): shared timed events and departures across tumours`.

### Task 7: Chat values, lookup, grounding rule and caveat trigger

**Files:**
- Modify: `src/onca/agent/summaries.py` (`_evolution_values`), `src/onca/agent/lookups.py`
  (`evolution`, `EvolutionOut`), `src/onca/agent/grounding.py` (`_LABEL_SLOT`,
  `RULESET_VERSION`), `src/onca/agent/chat.py` (system prompt paragraph; `_evolution_lines`
  caveat trigger)
- Test: `tests/agent/test_evolution_chat.py`, `tests/agent/test_grounding.py` (extend; version
  pin to `"5"`)

**Interfaces:**
- Consumes: the Task 3 helpers (`tier_text`, `prevalence_text`, `differs_heading`,
  `differs_summary`).
- Produces:
  - **Summary values.**
    - `evolution.departure.<event_id>`: display is `tier_text` of the type tier;
      `validated = label_validated(event)`; name `"Evolution path: <event> versus TCGA <type>"`.
    - `evolution.tier.<event_id>`: for each matched event, the same display.
    - `evolution.prevalence.<event_id>`: for each uncommon event, the display is
      `prevalence_text`; descriptive False; validated as its event label.
    - The summary's `evolution` lines gain `differs_heading` and `differs_summary`. They do
      **not** gain the caveat.
  - **Lookup.** `EvolutionOut` gains `differs: list[str]` (Onca sentences with slots) and
    carries the same three value families under the lookup prefix (`e<n>:evolution.departure.…`).
  - **Grounding.** `_LABEL_SLOT` becomes
    `r"(?:^|:)evolution\.(?:label|departure|tier|prevalence)\.([A-Za-z0-9]+)_[a-z]+$"`, with the
    same four-word adjacency rule and reason. `RULESET_VERSION = "5"`.
  - **Caveat trigger.** `_evolution_lines` adds `GAIN_TIMING_CAVEAT` once when any cited or
    inserted id, after stripping a `<prefix>:` part, is `evolution.label|departure|tier.<g>`
    for a gain `<g>` whose label is before or after. It never fires for `prevalence` or for
    losses.
  - **Prompt.** One paragraph in `CHAT_SYSTEM` after the evolution paragraph: the differs block
    lists timing unlike the type, uncommon events and matches against TCGA; insert departure,
    tier and prevalence slots directly after their arm or gene name; describe, never interpret.
    Avoid the words "right" and "left", because the privacy test uses tumour names like
    `right`.

- [ ] **Step 1: Write the failing tests:**
  - `test_summary_carries_departure_tier_prevalence_values`: exact ids and displays.
  - `test_departure_slot_must_follow_its_arm`: `"8q ({evolution.departure.8q_gain})"` passes,
    `"The figure is {evolution.departure.8q_gain}."` is removed with `"timing label not next to
    its event"`, and the lookup-prefixed form `e1:evolution.tier.7p_gain` follows the same rule.
  - `test_caveat_fires_for_gain_departure_not_for_prevalence_or_loss`.
  - `test_ruleset_version_bumped` pinned to `"5"`.
  - `test_lookup_returns_differs`.
- [ ] **Step 2: Run** `~/.pixi/bin/pixi run pytest tests/agent -q -m "not llm"`. Expected:
  FAIL on the new tests.
- [ ] **Step 3: Implement.**
- [ ] **Step 4: Run** the same command, then `~/.pixi/bin/pixi run pytest tests/ui -q`.
  Expected: PASS.
- [ ] **Step 5: Commit** `feat(chat): cite how a tumour differs from its type`.

### Task 8: Real-tumour check, full suite and methods log

**Files:**
- Modify: `docs/methods-and-changes-log.md` (dated entry), the spec header if anything was
  decided during the build
- No new tests.

- [ ] **Step 1: Re-run the three tumours.** Run `onca analyse` on TCGA-CG-4305 (STAD,
  purity 0.25, ploidy 4.4778), TCGA-GN-A26C (SKCM, 0.23, 4.9616) and TCGA-EE-A2MJ (SKCM, 0.21,
  3.958), from `~/onca-data/reference/raw/ascat_tcga_hg19/segments/` with `--build hg19`, into
  `~/onca-data/scratch/differs_20261204/<case>`. Record each tumour's differs block (report
  markdown) and CLI line in the methods log. Expected for CG-4305: 8p and 8q gains appear under
  "Timing unlike its type", because STAD places them after doubling.
- [ ] **Step 2: One live chat question** on CG-4305 (a few cents; API key working): "How does
  this tumour's evolution differ from stomach cancers in general?" Check that departure slots sit
  next to their arms and that the caveat closes once.
- [ ] **Step 3: Run** `~/.pixi/bin/pixi run test` and `~/.pixi/bin/pixi run lint`. Expected: 0
  failures, and lint clean apart from the known `scripts/validation/gdc_snvs.py` format issue
  (pre-existing; do not fix it here).
- [ ] **Step 4: Commit** `docs: methods log for differs-from-type displays`.
