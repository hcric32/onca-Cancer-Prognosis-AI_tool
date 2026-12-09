# Onca: subclonal evidence from the user's own mutations (Part 2 design)

Status: APPROVED by Harry 2026-12-09 (builder check done; subclonal copy number: keep; Claude's calls accepted). Parent: `2026-12-08-onca-aggressiveness-design.md`
§5 (Part 2). Evidence base: the throwaway clone test, methods log 2026-12-09 (real tumours and
simulations), and `reports/Aggressiveness and heterogeneity evidence.md`.

Decisions made along the way (2026-12-09; the sections below are the design as approved):

- Check S1 stopped at tuning; S2 (presence only) was approved and passed, with cut-offs 100 SNVs, nrpcc 6 and cluster share 5%.
- The clonal fraction is shown but not validated, with the sentence "It tends to read high".
- A separate `clonal_fraction_validated` flag sits beside the presence flag `validated`.
- pyclone-vi is in the default pixi environment; there is no separate `clone` environment.
- The browser upload gained `mutation_sample`.

## 1. Intent and why

Harry wants Onca to show evidence about how varied a tumour is, so the person viewing it can judge.
Onca never states a prognosis (memory `onca-aggressiveness-stage`). The clone test showed what
clone estimation from one sample can and cannot support:

- **Holds up:** whether a tumour has a subclonal population at all. No truly clonal simulation got
  a false subclone at any mutation count, and an existing subclone was found in 88% of simulations
  at full count.
- **Does not hold up:** the clone count (exact in 40% against truth) and the exact clonal fraction
  (median gap 0.11 against truth). PyClone-VI merges subclones near the clonal peak into it.
- **Fails badly at low depth:** below about 10 reads per tumour chromosome copy (nrpcc), fits
  collapsed into one cluster, calling every mutation subclonal.

So Part 2 shows only what held up (Harry chose this, option A, 2026-12-09):

> **Evidence of a subclonal population: yes / no / not enough data**, plus an **approximate
> clonal fraction** with its stated uncertainty. **No clone count.**

**Who it is for:** as the parent spec: a researcher looking at one tumour or a couple, today
running ASCAT, then PyClone, then stitching results together by hand. **Inputs (Claude's call,
accepted by Harry 2026-12-09):** whole genomes and exomes. Panels will mostly fall below the gate
and say "not enough data", which is correct behaviour.

**What is Onca's own here** (research report): one solution checked first (QC), allele fractions
converted with that same validated purity and copy number, and a **measured refusal**. Onca says
"not enough data" below cut-offs it measured, rather than showing a clone result the data cannot
support. No existing tool gates its output this way.

**Purpose link** (memory `onca-anchor-to-purpose`): subclonal diversity is the raw material for
resistance and aggression. Showing whether it is detectable at all, and refusing when it is not,
serves the trajectory question honestly.

## 2. Goals

1. **Mutation input:** Onca accepts a mutation file next to the segments, in the CLI, browser
   upload, saved analysis, report and chat.
2. **Subclonal evidence tool:** converts allele fractions to cancer-cell fractions (CCF) with Onca's
   purity and copy number, runs PyClone-VI, and reports yes / no / not enough data plus an
   approximate clonal fraction.
3. **Gate:** "not enough data" whenever depth (nrpcc), mutation count or input quality is below the
   cut-offs fixed by the check (§5).
4. **Pre-registered check** (§5) with marks Harry approves before it runs. Until it passes, the
   panel shows "not validated", like every other unvalidated Onca measure.
5. **Surfaces:** browser analysis page, written report, chat (grounded), comparison page, `onca plot`.

## 3. Non-goals and anti-goals

- **Non-goal:** a clone count, a phylogenetic tree, a clone-by-clone CCF list, or multi-sample
  (multi-region or primary/relapse) clustering.
- **Non-goal:** indels, SVs, or Battenberg-style subclonal copy number as input (the Battenberg
  reader is the §9 follow-on project).
- **Non-goal:** a home-made clusterer (option B; a possible later challenger to PyClone-VI if the
  check shows it is too coarse).
- **Anti-goal: a subclonal answer shown on data that cannot support it.** Below the gate the
  answer is "not enough data" with the reason, never a guess.
- **Anti-goal: quoting the real-tumour agreement as accuracy.** The real-tumour clonal-fraction gap
  of about 0.01 against the Dentro consensus is not accuracy (methods log 2026-12-09). Stated
  uncertainty comes only from the check against truth.
- **Anti-goal: heterogeneity framed as prognosis.** No "heterogeneous, therefore aggressive"
  wording anywhere. The research report found no within-type outcome association for clone
  measures that survives adjustment, so the panel gets **no "associated with" line**.
- **Anti-goal: mutation positions leaving the machine.** Only derived values reach the chat model
  (existing privacy rule).

## 4. Approaches (chosen: A)

- **A. Run PyClone-VI inside Onca (chosen, Harry 2026-12-09).** Onca reads mutations, converts with
  its own purity and copy number, runs PyClone-VI with the clone-test settings, and reads the
  result by fixed rules. *For:* exactly what was measured. Its strengths and weaknesses are known
  numbers, and it is a recognised tool. *Against:* a new dependency; fits take seconds to a few
  minutes.
- **B. A small estimator written in Onca** (one clonal group against clonal plus one subclonal
  group). *For:* fast, transparent, no dependency, might merge less. *Against:* a new, untested
  method needing its own clone test first. Kept as a possible later challenger.
- **C. The user brings their own clone result.** *Against:* pushes the hardest step back onto the
  user, and Onca cannot vouch for settings it did not choose.

## 5. The pre-registered check (check S1)

Written as `docs/validation/subclonal-checks.md` and **approved by Harry before it runs**, as for
every earlier validation. The marks below are Claude's proposal for Harry to accept or change.

**Data.**

- **Pool:** the 479 PhylogicNDT500 simulations not used in the clone test. The 20 clone-test
  simulations and the trial simulation Sim_500_1 are excluded, since they shaped this design
  (Claude's call). The 20 real clone-test tumours are excluded from the secondary comparison too.
- **Split (Claude's call):** seeded and stratified by true cluster count. Only 50 of the 500
  simulations are truly clonal (46 in the pool), so 30 of those go to the test set and the rest
  to tuning. Other strata split half and half.
- **Test set:** opened once, after the cut-offs are fixed.
- **Subclonal copy number (Harry, 2026-12-09):** SNVs in segments with subclonal copy number are
  **kept**. They are given the copy-number state carried by the most cells (the row with the
  largest CCF), because real callers give Onca whole-number copy number everywhere. A pass
  therefore means "validated on realistic input". This differs from the clone test, which
  dropped those SNVs.

**Fixed method:** the clone-test pipeline (`scripts/validation/clone_test_run.py` settings),
except the cut-offs below.

**Truth definitions (fixed; Claude's call):**

- **Truly clonal:** no true cluster with CCF < 0.9 holding ≥ 2% of the SNVs that entered the fit.
- **Clear subclone:** a true cluster with CCF < 0.9 holding ≥ 10% of those SNVs.
- Cases in between are scored only for the clonal fraction (S1c).
- Truth is computed on the SNVs that entered each fit.

**What a case is (Claude's call):** one simulation at one grid point.

- Each of its 3 seeded draws is scored, and the marks pool all draws.
- The minimum-data rule counts **distinct simulations**.

**Two sweeps (Claude's call; not a full cross):**

- **Count sweep:** each simulation subsampled to SNVs 50/100/200/300/500 at its own depth, 3 draws.
  Simulated depth (about 30-40×) is below typical exome depth, so this is conservative for exomes.
- **Depth sweep:** 500 SNVs, reads binomially thinned to each nrpcc level 6/8/10/12/15, 3 draws.
  A simulation whose own nrpcc is below a level is skipped at that level, never inflated.
- About 7,000 small fits on the tuning set.

**Cut-offs tuned on the tuning set only, by a rule fixed now (Claude's call):**

- **Minimum SNVs** comes from the count sweep and **minimum nrpcc** from the depth sweep: in each,
  the smallest grid value at which the tuning set meets marks S1a-S1d.
- **Cluster-share cut for "yes":** 5% or 2%. Choose whichever gives the lower minimum SNVs while
  meeting the marks; on ties, 5% (fewer false subclones).
- If no grid value meets the marks, S1 stops and the panel stays "not validated". That result goes
  to Harry.
- Then, on the test set: every simulation at full count and its own depth goes through the full
  gate at the tuned cut-offs (the joint test), plus the two sweeps at the tuned values.

**Marks** (on the test set, at the tuned cut-offs, counting only cases above the gate):

| # | Question | Mark |
|---|---|---|
| S1a | Truly clonal (no true subclone holding ≥ the share cut of SNVs): how often does Onca say "yes"? | ≤ 10% |
| S1b | A true subclone holds ≥ 10% of SNVs: how often does Onca say "yes"? | ≥ 80% |
| S1c | Clonal fraction gap to truth, where the answer is yes or no | 80% of cases within ±0.15 |
| S1d | Share of cases refused by the collapse guard (§6.2) | ≤ 10% |
| S1e | Share of test simulations at full count and own depth that pass the gate (so the gate does not refuse everything) | ≥ 50% |

The collapse guard runs inside S1 as it will ship. S1a-S1c are scored on cases it does not refuse,
and S1d measures how often it fires, so the guard is tested rather than hidden.

**Minimum data (Claude's call; Harry approves with the marks):** ≥ 25 distinct truly clonal
simulations and ≥ 60 distinct simulations with a clear subclone in the test set, above the gate.
Otherwise the verdict is "not enough data to judge", as check 1 was in 2026-11.

**Outcomes:**

- **Pass:** the panel's two outputs (`subclonal.presence`, `subclonal.clonal_fraction`) become
  validated. The ±0.15 (or the measured 80% interval, if tighter) is printed as the clonal
  fraction's uncertainty.
- **Fail:** they stay "not validated", and the panel still shows them with that badge (rule as
  for every unvalidated measure). Harry decides next steps (for example option B).

**Secondary (descriptive only, no mark):** the same pipeline on held-out real PCAWG tumours against
the Dentro consensus, reported as agreement, never accuracy.

## 6. The design

### 6.1 Mutation input

- **Formats:** MAF with `t_ref_count`/`t_alt_count`, and VCF with per-sample allelic depth (`AD`,
  as Mutect2 and most GATK-style callers write it). Others get a plain message naming the columns
  needed. Strelka's tier counts are a later adapter (§9).
- **Kept:** autosomal single-base SNVs with ≥ 1 alt read. Records failing `FILTER` (VCF) are
  dropped. Multi-sample files need `--mutation-sample`, like `--sample` for segments. Duplicates
  are dropped.
- **Genome build:** must match the segments' build. A mismatch is an error, not a liftover.
- **Saved with the analysis:** the derived per-mutation table (position, counts, local copy
  number, CCF), not the raw file, together with the raw file's sha256.
- **Surfaces:** `onca analyse --mutations FILE [--mutation-sample NAME]`; an optional second upload
  slot on the browser page; the comparison page shows each tumour's own answer.

### 6.2 The tool

- **Inputs:** Onca's validated segments (clonal integer copy number), purity and ploidy, plus the
  mutation table.
- **Purity:** from the segment caller or `--purity`. **No purity → "not enough data (no purity)"**,
  never a default.
- **Conversion:** each SNV joins its segment's major/minor copy number. SNVs in segments with
  total copy number 0 or without a segment are dropped, and the count is stated. Normal copy
  number 2.
- **nrpcc:** estimated from the mutation file: median depth × purity / (purity × ploidy +
  2 × (1 − purity)), Dentro's definition. Shown with the answer.
- **PyClone-VI:** beta-binomial, ≤ 10 clusters, 10 restarts, fixed seed, at most 10,000 SNVs
  (seeded draw).
- **Reading the fit:** a cluster counts at the tuned share cut and ≥ 2 SNVs. Clonal if mean CCF
  ≥ 0.9. **Yes** = at least one counted cluster with CCF < 0.9. **No** = none. Clonal fraction =
  share of SNVs in clonal clusters.
- **Gate (evaluated before fitting where possible), each with its own reason line:**
  - QC verdict fails;
  - no purity;
  - SNVs after filtering below the tuned minimum;
  - nrpcc below the tuned minimum;
  - **collapse guard (Claude's call):** the fit has no clonal cluster at all (no counted cluster
    with CCF ≥ 0.9). Every tumour has a clonal group by definition, so this means the fit could
    not separate it. Reason line: "the fit could not separate a clonal group". This guards
    against the low-depth failure the clone test found.
- **Subclonal copy number:** Onca's segments are whole-number copy number, so no SNV is dropped for
  sitting in a subclonal region. This matches what S1 tests.
- **Assay (Claude's call):** the user states it: `--assay wgs|exome|panel` in the CLI, and a choice
  on the upload page. The default is "not stated". S1 covers WGS-like data only, so only
  "whole genome" can show "validated". Every other value, including "not stated", carries the
  existing "input outside what the method was validated on" mark (rule B), like Part 1. Onca does
  not guess the assay.

### 6.3 What the user sees

```
Subclonal evidence (from your 3,412 SNVs; nrpcc 18)          [validated | not validated]
  Evidence of a subclonal population: yes
  Approximate clonal fraction: 0.62 (±0.15)
  [small histogram: SNV cancer-cell fractions, clonal line at 0.9]
  This shows whether a subclonal population is detectable in one sample. It does not give
  the number of clones, and it is not a measure of outlook.
```

```
Subclonal evidence: not enough data
  Read depth is too low to judge (nrpcc 7; needs 10 or more).
```

- **Histogram:** a display of the per-SNV CCFs (Altair, existing style), not a validated output,
  and its caption says so.
- **Report:** a subsection after the TCGA comparison. **CLI summary:** one line.
- **Chat:** answer, clonal fraction, nrpcc and SNV count as grounded value slots. The policy
  filter applies unchanged. The comparison chat's evolution-word rule is unchanged ("subclonal" in
  model-written comparison text stays removed; fixed Onca text is not filtered).
- **QC first:** a failed QC verdict shows "not enough data (input quality fails)".

### 6.4 Dependency

PyClone-VI must run in the default environment, or be called as an isolated backend like the R
runner (`src/onca/tools/r_runner.py`). Which one is the builder's call after a trial solve, under
one constraint: the default environment's existing packages must not change version. If they would
have to, use the isolated-backend route.

## 7. Constraints

- Every output keeps the validated / not validated system. Nothing is validated until S1 passes.
- Grounding, policy filter and privacy rules apply to all new text. Only derived values reach the
  chat model.
- Tests run in WSL (`~/.pixi/bin/pixi run test`). Run ruff format only with `--check` or on named
  files (memory `onca-ruff-format-gotcha`).
- Simulation data are CC BY 4.0: credit Dentro et al. 2021 wherever results are shown.
- Saved analyses never change behind the user's back: the answer is computed at analysis time and
  saved, with the PyClone-VI version and the cut-offs used.

## 8. Left to the builder

- Module layout, the MAF/VCF parser details, the upload page layout (following the existing upload
  slot).
- The histogram's exact design.
- Default-environment versus isolated backend (§6.4).
- Run time handling (progress line in the CLI, waiting message in the browser).

## 9. Order of work

1. Write S1 (`docs/validation/subclonal-checks.md`) → **Harry approves the marks**.
2. Build the mutation reader, tool, gate and surfaces against fixtures, with cut-offs as
   placeholders marked "not validated", in parallel with 3.
3. Run S1: tune on the tuning set, then open the test set once. Record it in the methods log and
   the validation status.
4. Set the cut-offs and badges from S1. Real-tumour check on a couple of PCAWG tumours (§5
   secondary) and one exome-like input.
