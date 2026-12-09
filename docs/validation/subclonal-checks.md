# Subclonal evidence: pre-registered check S1

Written 2026-12-09 for Harry's sign-off, before any code that runs it. Spec:
`docs/superpowers/specs/2026-12-09-onca-subclonal-evidence-design.md` §5. The numbers are also in
`src/onca/data/subclonal_checks.json` (read by `onca.subclonal.checks.load_s1`).

**Approval: APPROVED by Harry on 2026-12-09, as written (marks, minimum data and grids together),
before check S1 was run.** `approval_commit` in `subclonal_checks.json` records 17da5ce, the commit
that wrote these marks; no mark has changed since.

## Simulation split

`scripts/validation/subclonal_s1_split.py` (seed 20261209) wrote `docs/validation/subclonal_s1_split.json`.
sha256: `1e7307be00853cc7a593c739f2b4dc3512c0625772717a776cd862b3bcb9b068`.
Excluded: the 20 clone-test simulations and Sim_500_1. Counts by true cluster count (1/2/3/4/5):

| Set | Total | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|---|
| Tuning | 234 | 16 | 12 | 62 | 71 | 73 |
| Test | 245 | 30 | 11 | 61 | 70 | 73 |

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

## Results (2026-12-09)

**Verdict: stopped at tuning. No grid point met the marks, so no cut-offs were set and the test set was not opened.** Both outputs (`subclonal.presence`, `subclonal.clonal_fraction`) stay not validated. The cut-offs file stays provisional. The secondary real-tumour comparison was not run: it is "the same pipeline" at the tuned cut-offs, and there are none.

Tuning set: 234 simulations, 7,020 cases, 0 fit failures (`scripts/validation/subclonal_s1.py`). Interpretive decisions and the full tuning table are in `docs/methods-and-changes-log.md` (2026-12-09; commits 40ede56 and b628d57).

| Mark | Range over all grid points, both share options | Mark |
|---|---|---|
| S1a (yes when truly clonal) | 0.000-0.020 (26-54 truly clonal cases per grid point) | ≤ 0.10 |
| S1b (yes with a clear subclone) | 0.786-0.991 (below the mark only at 50 SNVs, 5% share) | ≥ 0.80 |
| S1c (clonal fraction within ±0.15) | **0.512-0.691** | ≥ 0.80 |
| S1d (collapse guard refusals) | 0.025-0.113 (above the mark only at 50 SNVs) | ≤ 0.10 |

S1c failed everywhere. The clonal fraction was overestimated: across grid points the mean signed gap (fit minus truth) was +0.11 to +0.19 and the median +0.07 to +0.14. This is consistent with the clone-test finding that PyClone-VI merges subclones near the clonal peak into the clonal cluster, but S1 did not test that mechanism. Giving SNVs in subclonal copy-number segments the dominant state may also contribute. Presence calls (S1a, S1b) met their marks at most grid points. That is a descriptive observation only: S1 judges the marks together, so it does not validate presence on its own. Next steps are Harry's decision.

Checked on simulations from Dentro et al. 2021 (CC BY 4.0).

---

# Check S2: presence only (APPROVED by Harry 2026-12-09)

**Approval: APPROVED by Harry on 2026-12-09, as written, before S2 was run.**
`s2.approval_commit` in `subclonal_checks.json` records be3d803, the commit that wrote S2; nothing
has changed since. S1's result above stands unchanged; S2 is a new check, not a
re-reading of S1.

**Why S2.** S1 judged its marks together and stopped at tuning because the clonal fraction (S1c)
failed. Harry chose (2026-12-09) to validate the yes / no presence answer on its own, with a
stricter rule for false "yes" because few simulations are truly clonal.

**Disclosed before writing:** S2 was written after S1's tuning results were seen (S1a 0.00-0.02,
S1b 0.79-0.99, S1d 0.03-0.11 over the grid). The tuning set is therefore not fresh, and S2 does not
claim it is. What keeps S2 honest is that the **test set has never been opened** (no test-set row
or fit exists; checked in the S1 review) and that the cut-off rule below is mechanical.

**Unchanged from S1:** pool, split (`subclonal_s1_split.json`), fixed method, subclonal copy
number rule, truth definitions, what a case is, both sweeps, grids, draws, seed, collapse guard,
and the joint test on the test set. The cached S1 tuning rows are reused as they are.

**Cut-offs (tuning set only, mechanical):** the S1 rule with S1c removed. In each sweep, the
smallest grid value at which the tuning set meets S2a (point mark only), S2b and S2d; share cut 5%
or 2%, whichever gives the lower minimum SNVs, ties to 5%. If nothing meets them, S2 stops and
presence stays not validated. The chosen cut-offs are committed to the methods log before the test
set is opened. The test set is then run once.

**Marks** (test set, tuned cut-offs, cases above the gate; pooled as in S1):

| # | Question | Mark |
|---|---|---|
| S2a | Truly clonal: how often does Onca say "yes"? | ≤ 10%, **and** the 95% Wilson upper bound ≤ 20% |
| S2b | A true subclone holds ≥ 10% of SNVs: how often does Onca say "yes"? | ≥ 80% |
| S2d | Share of cases refused by the collapse guard | ≤ 10% |
| S2e | Share of test simulations at full count and own depth that pass the gate | ≥ 50% |

- **S2a upper bound (Harry, 2026-12-09):** computed on the joint test only, one fit per truly
  clonal simulation, so n counts independent simulations (at most 30), not correlated draws. For
  example 0 of 30 gives an upper bound of about 11% (pass); 2 of 30 gives about 21% (fail).
- **No clonal-fraction mark.** The clonal fraction stays not validated whatever S2 shows.

**Minimum data:** as S1: ≥ 25 distinct truly clonal and ≥ 60 distinct clear-subclone test
simulations above the gate, else "not enough data to judge".

**Outcomes:**

- **Pass:** `subclonal.presence` becomes validated. `subclonal.clonal_fraction` stays not
  validated. The cut-offs file takes the tuned values with `status: "S2"`; the ±0.15 stays as the
  printed uncertainty, still provisional.
- **Fail or not enough data:** presence stays not validated, and the cut-offs file takes the
  tuned values (if any) with `status: "S2 failed"`. Harry decides next steps.
- The verdict comes to Harry before any status change is committed.

**Display change for the clonal fraction (Harry, 2026-12-09), whatever S2 shows:** the line stays,
labelled not validated, followed by: `It tends to read high: in checks on simulated tumours it was
about 0.1 above the true value on average.` The S1 credit line appears with it.

**Secondary (descriptive only):** after the test set, the held-out PCAWG comparison from S1's plan
at the S2 cut-offs, reported as agreement, never accuracy.
