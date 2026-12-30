# How Common Arm Changes Are, Without Doubling: Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: superpowers:subagent-driven-development or superpowers:executing-plans.
> Implement task by task, test first. Steps use checkbox syntax for tracking.

**Goal:** For a tumour without genome doubling, show how many non-doubled TCGA tumours of its type share each of its
arm changes.

**Architecture:** A script counts arm changes in the matched TCGA group and writes a small packaged file. A new module
compares one tumour with it and saves an optional `how_common` block in `results.json`. Every surface shows that saved
block; nothing is worked out again.

**Tech Stack:** Python 3.12, pydantic, pandas (script only), pytest; run in WSL through pixi.

**Spec:** `docs/superpowers/specs/2026-12-31-onca-how-common-design.md` (approved 2026-12-31). One difference, *(call)*:
the counts go in their own file, not in `type_panel.json`, so that file and its version stay untouched.

## Global Constraints

- Group: `wgd` False, `abs(fraction_major - 0.5) > 0.05`, input quality not "fails", ploidy rounds to 2. Expected:
  5,369 tumours; 27 types with 40 or more.
- Gain: mean arm copy number >= 2.5. Loss: <= 1.5. Use `type_panel.arm_state(cn, 2)`, nothing new.
- Rows in chromosome order (`TAYLOR_ARMS`), never by percentage. No "usual", "rare", "expected" or "likely".
- Changes common in the type but absent from this tumour are never listed, saved or sent to the chat.
- Page wording is copied from the spec. No prognosis, treatment, driver or timing wording.
- No existing call, cutoff, label, percentage or doubled-tumour output changes. `type_panel.json` stays byte-identical.
- No paid model call. Format with `ruff format <files>`, never `pixi run ruff format`. Commits stay local.

## Review Focus

1. Arm with too little coverage (`margin` None): not a row and not "no change" (Task 2).
2. Arm Onca's call says is changed but the average rule does not (and the reverse): both are said (Task 2).
3. Analysis saved before this existed: "not run" wording, no crash (Task 3).
4. A change no TCGA tumour of the group has: "not seen in N tumours", with no range (Task 2).
5. Chat puts one arm's percentage beside another arm's name: claim removed (Task 4).

### Task 1: The packaged counts

**Files:** create `scripts/validation/build_how_common.py`, `src/onca/data/not_doubled_arms.json`,
`src/onca/how_common.py`; test `tests/test_how_common_data.py`.

**Produces**, in `how_common.py`:
```python
MIN_TUMOURS = 40
class TypeArms(BaseModel): n: int; no_change: int; arms: dict[str, ArmCounts]   # ArmCounts from onca.type_panel
class NotDoubledArms(BaseModel): version: str; built_from: str; absolute_known: int; absolute_doubled: int; types: dict[str, TypeArms]
def load_not_doubled_arms() -> NotDoubledArms   # cached
```
In the script: `matched_group(rows: DataFrame) -> DataFrame` and `count(rows: DataFrame, min_n: int) -> dict[str, TypeArms]`.
All 33 types are kept in the file, so that the page can say how many tumours a small type has.

- [ ] **Step 1: failing tests.** On a hand-made frame of 8 tumours: one doubled, one with fraction 0.47, one failing
  input quality and one of ploidy 2.6 are left out; gains, losses, `n` and `no_change` equal hand counts; an uncallable arm lowers that
  arm's `n` only. On the packaged file: LIHC n 198, 1q gain 133, 8q gain 102, 16q loss 59, 17p loss 93, `no_change`
  5; BRCA 17p loss 224 of 468; 27 types with n >= 40; the other six are ACC 14, CHOL 23, DLBC 29, KICH 29, TGCT 10, UCS 13.
- [ ] **Step 2:** run them; they fail on the missing module.
- [ ] **Step 3:** write the script. It reads `validation/type_panel_rows.tsv`, joins `wgd.fraction_major_cn_ge_2` and
  `ploidy.ploidy` from the reference store on `case` (stop if any case has no match), and `genome_doublings` from
  `validation/absolute_recount.tsv` on the first 12 characters of `case`. It stops if the rows don't reproduce the
  shipped `type_panel.json` counts. Run it and commit the file.
- [ ] **Step 4: separate recount**, a test marked `reference` (needs the raw data): for 20 LIHC and 20 BRCA tumours,
  recompute each arm's mean copy number straight from the segment files and `arms_GRCh37.tsv` with code that imports
  nothing from `onca.tools`, and match the rows' arm states. Recount LIHC and BRCA totals with plain loops, no pandas.
- [ ] **Step 5:** tests pass; commit.

### Task 2: Compare one tumour and save it

**Files:** modify `src/onca/how_common.py`, `src/onca/results.py` (field `how_common: HowCommon | None = None`, and drop
it when its `cancer_type` differs, as `_panel_is_for_the_given_type` does), `src/onca/evidence/build.py` (beside
`compute_type_panel`), `docs/contracts/results.schema.json` (by `scripts/write_results_schema.py`); test
`tests/test_how_common.py`.

**Produces:**
```python
Status = Literal["shown", "no_change", "doubled", "not_called", "borderline", "custom", "ploidy", "no_type", "small_type", "qc_failed"]
class ArmShare(BaseModel): arm: str; change: Literal["gain", "loss"]; copies: float; k: int; n: int; onca_call: str | None  # set only when it differs
class HowCommon(BaseModel): status: Status; cancer_type: str | None; n: int; no_change: int; rows: list[ArmShare]; only_onca_call: list[str]; version: str
def compute_how_common(results: AnalysisResults, arm_rows: Sequence[Mapping[str, Any]], ploidy_baseline: int | None, data: NotDoubledArms) -> HowCommon
```
When several reasons apply, the first in this order is given: not_called, custom, doubled, borderline, qc_failed, ploidy, no_type, small_type.

- [ ] **Step 1: failing tests.** One per status, each asserting `rows == []` unless "shown". Copies 2.5 is a gain, 2.49 is not, 1.5
  is a loss. Rows come in `TAYLOR_ARMS` order when percentages run the other way. An arm with `margin` None is absent.
  Arm at 3 copies over 60% of its length: row present with `onca_call` "neutral". Arm Onca calls lost with mean 1.6: named in
  `only_onca_call`. Pan-cancer and unknown types give no_type. Old JSON without the key loads as None. The schema file is current.
- [ ] **Step 2:** run; fail. **Step 3:** implement. The borderline flag is `wgd_borderline` in the wgd result's `qc_flags`;
  custom settings are `provenance.params` on the wgd result. **Step 4:** pass; commit.

### Task 3: Page, report, command line, figure 7

**Files:** create `src/onca/how_common_display.py`; modify `src/onca/ui/views.py`, `src/onca/ui/templates/analysis.html` (in
`#evolution-path`, under the message), `src/onca/evolution/display.py` or `agent/report.py` (report section after the
evolution line), `src/onca/cli.py`, `src/onca/figures/charts.py` (`type_shade_note`, `arm_bar_rows` tooltip); tests
`tests/test_how_common_display.py`, `tests/ui/`, and the existing figure 7 tests.

**Produces:** `heading(h) -> str`; `intro() -> str`; `table_rows(h) -> list[dict[str, str]]` (keys `change`, `copies`, `share`, `note`);
`notes(h) -> list[str]`; `reason(h: HowCommon | None) -> str` (one sentence per status; None gives "not run"); `markdown(h) -> list[str]`.

- [ ] **Step 1: failing tests.** The LIHC example gives exactly `67%  (133 of 198; 60-73%)` for 1q, using
  `share_with_range`. k = 0 gives "not seen in 198 tumours". Every sentence in the spec's example block appears once, and so does
  the ABSOLUTE sentence, its percentage worked out from the saved counts. All ten statuses have distinct wording. small_type names the number and the minimum of 40. No text from any
  status matches the grounding `POLICY` pattern or the words banned in Global Constraints. Doubled tumour: page and report are identical
  to before. Command line: one line, pointing to the report. Figure 7 key and tooltip say "all tumours, doubled or not".
- [ ] **Step 2:** run; fail. **Step 3:** implement; page and report use the same functions. **Step 4:** pass; commit.

### Task 4: Chat

**Files:** modify `src/onca/agent/summaries.py` (new `_how_common_values`, field `how_common: list[str]`),
`src/onca/agent/grounding.py` (`_LABEL_SLOT`, `LINK_VALUE_PREFIXES`), `src/onca/agent/report.py:142` (link name),
`src/onca/agent/chat.py` (prompt), `src/onca/data/validation_status.json` (key `how_common`: calculation checked by Task
1's recount; independent evidence not tested); test `tests/agent/test_how_common_chat.py`.

**Produces:** value IDs `howcommon:<arm>_<gain|loss>`, displayed as "67%, 133 of 198 tumours, 95% range 60-73%": no
brackets, because the model often puts its own round a value.

- [ ] **Step 1: failing tests.** Values exist only for the tumour's own changes. "1q ({howcommon:1q_gain})" passes and
  "8q ({howcommon:1q_gain})" is removed. The block sent to the model holds no digits outside values and no sample name. Asked for
  its support, Onca's record reads "independent evidence: not tested". Prompt text says: a share is how many TCGA
  tumours have the change, never an order, a chance or a prediction; mention it only when asked. A chat re-run with
  another ploidy recomputes the block.
- [ ] **Step 2:** run; fail. **Step 3:** implement; raise `RULESET_VERSION` to "11". **Step 4:** pass; commit.

### Task 5: Check the whole thing

- [ ] Full suite with `scripts/run.sh tests`, plus the `reference` test from Task 1.
- [ ] Look at the page, report and figure 7 in the browser for one public non-doubled tumour (shown), one doubled (unchanged) and
  one of a small type, in a throwaway data folder with a dummy key and dead API address.
- [ ] One code reviewer and one science adviser read the finished change; fix what holds up.
- [ ] Methods log entry. Harry decides on merge and push. A live chat question costs money and needs Harry's OK.
