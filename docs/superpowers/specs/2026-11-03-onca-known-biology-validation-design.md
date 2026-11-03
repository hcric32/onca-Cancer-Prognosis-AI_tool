# Onca sub-project 6, stage 1: known-biology validation — design

Date: 2026-11-03. Status: approved by Harry 2026-11-03.

## 1. Intent and why

Harry's words: a result "is useless without accuracy", and "this result can't afford to be
inaccurate", because Onca handles data from real people. Trust comes from values that are
"closer to the true value and what you would expect".

So far Onca's validation has compared Onca against other callers (ASCAT, ABSOLUTE, GISTIC,
Taylor arm calls, Drews activities). Several outputs are still "not validated" (see §3). This
stage adds a second, independent kind of evidence that a researcher recognises immediately:
**run across TCGA, does Onca reproduce well-established, published biology?** For example,
ERBB2 amplification in breast cancer, CDKN2A deep deletion in glioblastoma, 3p loss in clear
cell renal carcinoma, WGD rates by cancer type, and CIN differences between cancer types. If
Onca missed these, a supervisor or PI would distrust it straight away.

This matches how Harry worked in his honours: group-level comparisons against a reference
baseline, judged with significance testing.

## 2. Where this sits (agreed with Harry, 2026-11-03)

Sub-project 6 has three pieces. This document covers only **stage 1**.

1. **Stage 1 (this document): known-biology checks.** A registered set of checks, each with a
   pass mark taken from published figures, run across Onca's TCGA results; results shown
   openly in reports, chat and the browser UI.
2. **Per-output trusted baseline display** (e.g. "CDKN2A deep deletion; seen in X% of TCGA
   glioblastomas; this kind of call passed validation"). Harry preferred this output. It is
   folded into the next roadmap item (TCGA frequency + input-quality verdict), not built here.
3. **Later: learning from mistakes, new data and new papers.** Corrections and new datasets
   are recorded; a proposed adjustment is re-tested against the known-biology checks and
   applied only if it passes. When a new paper changes an accepted figure, the check is updated
   from that paper (with its citation) and Onca is re-tested. Nothing changes itself silently.
   Not built here, but stage 1 must make it possible (§6.6).

## 3. Current state (what exists)

- Pre-registered concordance checks and a results log: `docs/validation/concordance-thresholds.md`.
  Rule already in force: thresholds are set before running and never changed after results are
  seen; failures are investigated and documented with cause and action.
- Validation status per tool/feature: `src/onca/data/validation_status.json`, read by
  `src/onca/validation_status.py`; reports and chat already say when a result is not validated.
- Reference tests run in WSL with `~/.pixi/bin/pixi run pytest -m reference`; scripts in
  `scripts/validation/`.
- **Onca's outputs on 9,966 QC-pass TCGA tumours, with cancer type, are already stored** in
  `~/onca-data/reference/ascat_tcga_hg19/values.parquet` (columns `case, cancer_type, feature,
  value`): gene copy-number states for the panel (incl. ERBB2, CDKN2A), arm calls, ploidy, WGD,
  wGII, fraction genome altered, LOH, homdel fraction, aneuploidy score, and CIN signature
  activities (7,112 cases). Stage 1 needs no new processing of TCGA segments for these.
- PanCanAtlas files already downloaded in `~/onca-data/validation/pancanatlas/`.
- Not validated today: gene copy-number calls (deep deletion vs GISTIC −2 failed, kappa 0.286;
  amplification passed, kappa 0.529); wGII (failed vs ASCAT GI, a different definition);
  fraction genome altered and the WGD major-allele fraction (no check); CIN reference
  percentiles (built from whole-number input); focal regions (no check). Ploidy and WGD pass
  vs ASCAT but fail vs ABSOLUTE and carry a mandatory caveat.

## 4. Goals

- A registered list of known-biology checks covering both scales Harry named:
  - **micro**: gene-level amplification and deep-deletion calls, and focal regions;
  - **macro**: arm-level events, ploidy/WGD, wGII, fraction genome altered, aneuploidy, LOH,
    CIN signatures.
  Every output currently marked "not validated" gets at least one check where published
  biology allows it.
- Every pass mark is taken from a published figure, with a full citation (paper, table/figure,
  value, cohort), recorded **before** the check is run.
- Each check produces pass / fail with the observed value, the expected value and the
  statistic, written to the results log.
- Results are **shown, never hidden**: a failed check is visible wherever that output appears.
- Failures are investigated with a written cause and recommended fix. Harry: "we should strive
  to make a model that doesn't fail".

## 5. Non-goals and anti-goals

Non-goals (stage 1):
- The per-output baseline display (§2 item 2) and the learning/paper-tracking loop (§2 item 3).
- Building the fixes for failed checks. Fixes are recommended in the results log and become
  their own piece of work after Harry sees the results.
- New input data types (SNVs, SVs) or new cancer cohorts beyond TCGA.

Anti-goals (would make this a failure even if it technically works):
- **Pass marks chosen or adjusted after seeing Onca's numbers.** That is circular and
  destroys the point. Pass marks come from papers and are fixed before running.
- **Hiding or softening a failure.** Harry: "I don't want anything hidden."
- **Overclaiming.** Reproducing published TCGA biology on TCGA shows Onca agrees with the
  field on that cohort; it does not prove accuracy on a new tumour. Wording in reports and
  chat must say exactly what was checked.
- Anything that implies clinical use or a treatment decision.

## 6. The how — decided

### 6.1 Check types
Each check is one of a few kinds (builder may add a kind if a check needs it):
- **Frequency**: the fraction of tumours of a cancer type with an event (e.g. ERBB2
  amplification in BRCA; 3p loss in KIRC; WGD in OV) lies within a published range.
- **Ordering / enrichment**: a feature is higher in one group than another, judged with a
  significance test (e.g. CIN or wGII higher in OV than THCA; CDKN2A deep deletion more common
  in GBM than in a stated comparison set).
- **Correlation with a published per-cancer-type value**: e.g. Onca's per-cancer-type WGD rate
  vs the published per-cancer-type rates, Spearman ρ above a stated mark.

### 6.2 Pass marks from published figures
Harry chose published figures as the source. Each registered check records: the paper
(authors, year, journal, DOI), the exact table/figure, the published value, the cohort the
paper used, and how the pass mark is derived from it (e.g. "published 15%, pass if Onca's rate
is within its 95% binomial CI ±5 percentage points"). Likely sources (builder to confirm
values from the papers themselves): Bielski et al. 2018 (WGD by cancer type), Taylor et al. 2018
(arm-level frequencies), Zack et al. 2013 / Beroukhim et al. 2010 (recurrent focal events),
the TCGA marker papers for the specific cancer types, Drews et al. 2022 (CIN signatures by type).

### 6.3 Registration step with Harry before anything runs
The builder drafts the full check list, with citations and pass marks, into a new registration
document `docs/validation/known-biology-checks.md`. **Harry reviews and approves that list
before any check is run.** Once approved and committed, pass marks are frozen (same rule as
the existing concordance file). The commit hash of the approval is recorded in the document.

### 6.4 Running
**Fresh rebuild first (my call, accepted by Harry):** the stored TCGA values were built
2026-10-01; before any check runs, rebuild them with current code (`onca reference build`
equivalent), recording the commit and Onca version in the manifest, so results describe today's
Onca. **Focal regions are added to that rebuild** (they are not in the stored values today), so
they can be checked in stage 1. **CIN checks use the validated route** — Onca's Drews back-end
on the Drews authors' 6,335 unrounded segment sets (`~/onca-data/validation/`), including CX7
and CX14 — and their results belong to the `cin_signatures` entry; the whole-number reference
percentiles stay not validated.

Checks run as reference tests (`pytest -m reference`) reading the stored TCGA values; the
results (observed, expected, statistic, pass/fail, n) are appended to the results log in the
registration document, dated, with the Onca version and reference manifest.

### 6.5 Showing results — nothing hidden
- **Strict rule (Harry's decision, 2026-11-03):** an output is "validated" only when *every*
  check registered on it passes — caller concordance and known biology alike. A known-biology
  pass never outvotes a caller failure (deep deletions stay not validated while they fail vs
  GISTIC), and a known-biology failure removes "validated" from an output that has it today
  (ploidy, WGD, aneuploidy, LOH). The existing 2026-10-01 ploidy/WGD exception covers only the
  ABSOLUTE disagreement; it does not extend to known-biology failures.
- `validation_status.json` records known-biology results per tool/feature alongside the existing
  caller-concordance results, so an output shows both, e.g. "matches ASCAT: pass; matches
  known biology: 6/7 checks pass (1 failed: …)".
- **Granularity (my call, accepted by Harry):** a failure is shown on the exact result it is
  about — e.g. "ERBB2 amplification frequency in BRCA" failing is shown on ERBB2 calls, with the
  cancer type stated — plus a one-line count at tool level ("gene calls: 1 of 9 known-biology
  checks failed"). Because of the strict rule, that one failure also makes the tool's results
  not validated. When the user's cancer type is unknown, the failure is still shown, with the
  cancer type it was found in.
- A failed known-biology check is shown wherever that output appears (report, chat answers,
  browser UI), with a short plain-language statement of what failed and a pointer to the log.
- Status words are exact: *passed*, *failed*, *not checked*. "Not checked" is never shown as
  passing.

### 6.6 Built so the later loop can update it
Checks are data (one entry per check, with its citation and pass mark), not hard-coded logic,
so that a later stage can add a check from a new paper or replace a pass mark with a newer
published figure. A replaced pass mark keeps the old one in the log with the reason and the
new citation; it never overwrites history.

### 6.7 Failures
Each failure gets a written investigation in the results log: likely cause, evidence, and a
recommended fix (e.g. for deep deletions, a threshold or purity-adjustment change), plus what
re-running would need. The fix itself is a separate piece of work Harry approves.

## 7. Left to the builder

- The exact check list and pass marks (subject to Harry's approval at §6.3).
- Statistics per check (binomial CIs, Fisher/Mann-Whitney tests, multiple-testing correction).
- Data structure for check entries and how status merges with the existing file.
- Exact wording in reports/chat/UI, within §5 and §6.5.
- Whether extra published data (e.g. PanCanAtlas subtype calls for HER2-positive breast) is
  needed for a specific check.

## 8. Constraints

- Patient/genomic data never committed (existing `.gitignore` rules); published values cited
  but third-party files not redistributed.
- Tests run in WSL via pixi; full test suite must stay green.
- Follow existing project practice: methods log entry at end of each working day.
