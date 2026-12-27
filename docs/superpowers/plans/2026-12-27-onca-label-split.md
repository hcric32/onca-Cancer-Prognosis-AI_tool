# Splitting the "validated" label: implementation plan

> **For agentic workers:** use superpowers:executing-plans, task by task. After Tasks 1, 3 and 5 run
> `onca-code-reviewer`, `onca-science-adviser` and `onca-tester`.

**Goal:** show two labels, "calculated correctly" and "independent evidence", in place of "validated".

**Architecture:** each recorded check is tagged with what it tests. Two functions work the labels out
from the tags; one module words them. Displays call that module and never write their own wording.

**Tech stack:** Python 3.12, pydantic, pytest, pixi in WSL.

**Spec:** `docs/superpowers/specs/2026-12-27-onca-validation-labels-design.md`

## Global constraints

- `validated`, evolution `counts`, cut-offs and results do not change; only what users read.
- No check is re-run, and no recorded result or mark changes.
- An owner decision may lower a label, never raise it.
- A comparison that used Onca's own copy number is not independent.
- Saved analyses keep their old label, with a line saying it predates the split.
- Tests first. No merge or push without Harry's OK.

## Review focus

1. A new check recorded without a tag: the packaged-file test must fail.
2. A failed independent check with an owner exception: must still read "disagrees".
3. Custom settings or input outside validation: neither label may read as a pass.
4. An analysis saved before the split: old label plus the line, no crash.
5. Several checks from one shared source: named once, not counted as separate evidence.

### Task 1: tags and worked-out labels (nothing visible)

**Files:** `src/onca/validation_status.py`, `src/onca/data/validation_status.json`,
`tests/test_validation_labels.py` (new)

**Produces:**
- `RecordedCheck.tests: Literal["calculation","independent","different_tumours","shared_input"] | None`
- `RecordedCheck.source_name: str | None`
- `calculation_label(key: str) -> Literal["yes","no","not recorded"]`
- `independent_label(key: str) -> IndependentLabel` with `answer` ("agrees", "disagrees",
  "supported in different tumours", "not tested") and `sources: list[str]`

Rules: superseded checks, uncounted checks and `shared_input` are ignored. Any failed independent check
gives "disagrees". Missing two-hit and subclonal records are added from `docs/validation`.

- [x] Write the tests; see them fail; implement; tag the file; see them pass; commit.

### Task 2: one wording module

**Files:** `src/onca/validation_wording.py` (new), its test

**Produces:** `label_words(key, *, custom: bool, outside: bool) -> str`, giving for example
"calculated correctly: yes; independent evidence: disagrees (ABSOLUTE)". `custom` and `outside` replace
both answers with the reason they don't apply. Whole-number CIN input reads "calculated correctly: no".

- [x] Test every row of the spec's §3 table word for word, plus custom and outside input; implement; commit.

### Task 3: evidence bundle, command line and report

**Files:** `src/onca/evidence/{model,build,explain}.py`, `src/onca/agent/report.py`,
`report_template.html`, `src/onca/formatting.py`, their tests

- [x] Add the two labels to each finding as optional fields; absent means saved before the split.
- [x] Change the wording; keep every existing caveat; commit each file group separately.

Left for Task 4: `subclonal_display.py` (its badge is also in the report), `validation_word` in
`explain.py`, and the word "validated" in the status file's caveats and tool citations.

### Task 4: web page, figures and comparisons

**Files:** `src/onca/ui/views.py` and templates, `src/onca/figures/charts.py`,
`src/onca/compare/output.py`, `src/onca/evolution/display.py`, `src/onca/two_hit_display.py`,
`src/onca/type_panel_display.py`, their tests

- [x] Same approach (one commit, because the displays share helpers).
- [ ] Check the page in a browser with a dummy key.

### Task 5: chat

**Files:** `src/onca/agent/{chat,compare_chat,summaries,lookups,grounding}.py`, their tests

- [ ] Give the model the two labels, update its rules and raise the ruleset version. A typed claim that
  a result is "validated" is checked against both labels. No paid call without Harry's OK.

### Task 6: finish

- [ ] Help text says neither label is proof about a patient's tumour. Update README, `agent-notes.md`
  and the log.
- [ ] Full offline suite and lint; the three agents; findings and result to Harry before any merge.

## Review of stages 3-5 (2026-12-27, commit 4c9c680): not yet fixed

Both reviewers read the code and ran nothing. Reproduce each code finding with a failing test first.

**Code, to fix before merging**

- [ ] 1. `label_conflict` (consistency.py) skips a claim with no labelled item: a finding ID, a glossary
  entry or a figure alone lets "ploidy is validated" through. Give finding IDs their `saved_label`;
  a figure must not count as support; definitions must still pass.
- [ ] 2. An old "validated" status is accepted as "independent evidence agrees" or "calculated correctly".
  It may support only the word "validated".
- [ ] 3. `ComparisonSession._labels` returns "" when one side is pre-split, which drops the new side's
  "disagrees". Return "" only when every side is old. No mixed old/new test exists.
- [ ] 4. Overclaims that pass: a "not" in an earlier sentence; "calculated correctly: yes" (regex
  backtracking); "independent evidence from ABSOLUTE agrees"; a swapped "only X is supported, Y is not".
  Judge each sentence, and each clause with its own slots.
- [ ] 5. After a re-run, the original and re-run values share a name, so the closing line loses one
  label. Key by (name, remark) and mark the re-run's name.
- [ ] 6. Correct sentences removed: "X is supported, while Y is a supplied value"; "not proven, confirmed
  or validated"; "calculated correctly is not recorded".
- [ ] 7. agent_eval `digit_provenance`: a label's digits are allowed anywhere. Strip Onca's brackets
  first, then check the rest against display values only.
- [ ] 8. Smaller: some old analyses show new labels (lookups.py `NO_CHECK`, `is_labelled` with no
  events); findings that are not ok show old words; evolution `row["badge"]` is sent unstripped.

**Wording, no decision needed**

- [ ] 9. No page or report text says the labels describe checks on other tumours, not this sample
  (design section 2 requires it). Add it to both.
- [ ] 10. LABEL_PROMPT: "does not say which is correct" is wrong for simulated tumours (the truth is
  known) and for two-hit TP53. Explain "agrees" (always give its limit) and "supported in different
  tumours". "Not tested" also covers too little data and shared input.
- [ ] 11. The rank of a CIN signature takes the activity's "calculated correctly: yes"; no check covers
  the rank.
- [ ] 12. The report's Limits line reads as if this tumour was compared, and leaves out the clonal
  fraction and "two hits, likely".
- [ ] 13. Smaller: TWO_HIT_X should name GISTIC; "unvalidated" remains in formatting.py:27 and
  report.py:345; the figure 8 key drops limits; agent-notes.md and the log are out of date.

**Wording, decided by Harry 2026-12-28: do all three as recommended**

- [ ] A. Report note. Group by label ("independent evidence disagrees: ploidy; not tested: ...") in place
  of "has not, or not fully, confirmed", which hides disagreement. Leave out supplied values.
- [ ] B. Gain-timing note. "Has not been tested" hides that GRITIC agreed on 67% of 348 gains.
- [ ] C. "Well-supported timing". Untrue for analyses saved while gain timing was marked validated
  (2026-12-03 to 2026-12-24).

**State at the end of 2026-12-28 (unfinished commit):** code written for 1, 2, 3, 4, 5, 6, 7 and A;
the last edit (`render_claim`, "differs by measure" left out of the closing line) is not yet tested, and 3
has no mixed old/new test. Not started: 8 to 13, B, C.
