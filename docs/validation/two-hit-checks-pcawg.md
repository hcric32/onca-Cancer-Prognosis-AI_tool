# Two-hit check on whole genomes outside TCGA: checks V1-V4

**Definitions approved by Harry on 2026-12-27**, with their marks, before the run, as they stood at commit 0967eb4.

Question: when a tumour has a breaking TP53 mutation and only one TP53 copy left, is Onca right to say
"two hits, likely"?

This is a new, narrower check, not a repeat of H2. H2 failed on TCGA (70.3% against 75%) and that stays
recorded. Its 30.0-point difference also fell to 16.6 when tumours were matched on LOH elsewhere. H2 mixed
how often a copy loss is found, which Onca does not decide, with what Onca says once one is found. V2
leaves out the part H2 mostly failed on, so it is an easier question, and **a pass does not reverse H2**.
The idea came from the TCGA misses and TCGA results were used to choose the marks, so it has to be tested
on other tumours.

## What was looked at before writing this

Mutations and copy number were summarised separately, never together. Before the exclusions below: 1,830
tumours, one per donor; 192 with a breaking TP53 mutation (66 pancreas, 28 liver, 27 oesophagus, 24 ovary,
19 breast, 28 other), 188 without the grey-listed ones. Over all 1,782 tumours not grey-listed, mutated or not, 464 have
TP53 LOH with one copy left, 314 with two and 80 with three or more. No LOH rate in mutated tumours was
looked at. The same data were used before to time gains (`docs/validation/evolution-checks.md`, check 1w),
without looking at genes.

**Why only tumours with one copy left.** With two copies left, a mutation on just one of them would still
pass Onca's mutated-copy test about 60% of the time, from the TP53 depths and purities here. Only 12 of
188 tumours have enough reads to bring that to 20% or less. About 15 such tumours with two or more copies
left are expected, too few for a check. With one copy left, the question is only whether the mutation is in
most of the tumour's cells.

## Data, under `ONCA_DATA_DIR/validation/pcawg`

- **Copy number and purity:** `cohort/segments` and `cohort/cohort.tsv`: the PCAWG consensus of several
  callers, in ASCAT columns.
- **Mutations:** `consensus_snv_indel/final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz`, GRCh37.
  It holds PASS mutations only and no ClinVar or hotspot column, so only breaking mutations can count.
  Its position columns are renamed to the usual MAF spelling; nothing else is changed.
- No TCGA donors: this is the open ICGC part.

**Left out, and counted:** grey-listed tumours (48); tumours with over 75,000 PASS mutations (about 25 per
million bases, close to the 1,000 per exome used before); tumours Onca's readers refuse. More than 1%
refused means "not enough data" for every check.

## Terms

As in `docs/validation/two-hit-checks.md` (breaking, LOH, copy-number states, Mantel-Haenszel, resampling
whole tumours 1,000 times, seed 20261227), with assay `wgs`. Every answer is Onca's own, with the 0.75 cut
unchanged. **Passes the mutated-copy test** means that the upper 95% limit of the estimated share of copies
mutated is at least 0.75.

## The checks

**V1, recount.** The separate program `two_hit_recount.py` answers every tumour and gene.
Mark: at least 99.9% equal, and every difference explained. Agreement among pairs with a counted mutation is
also reported. V1 shows the rule was followed, not that it is right.

**V2, main check.** Tumours with a breaking TP53 mutation and TP53 LOH with one copy left (total copy number
below 1.5 at the mutation): the share answered "two hits, likely". Left out and counted: deleted, partly
deleted and unknown genes, tumours where the mutated-copy test could not run (Onca then answers "likely"
without it), and tumours that fail the input-quality check.
Marks: at least 80%, and a lower 95% Wilson limit of at least 70%. Under 60 tumours is "not enough data";
about 80 are expected. TCGA gave 89% over all copy numbers. With 80 tumours, a true rate of 89% passes
about 99 times in 100, and a true rate of 70% about 3 times in 100.
A rule that always said "likely" would also pass, so V2 counts only together with V3 and V4.

**V3, is the copy loss linked to the mutation?** TP53 LOH, with any number of copies left, in tumours with a
breaking TP53 mutation against tumours in H2's comparison group (H2's mutation rules; filtered mutations
cannot be seen in this PASS-only file). Strata: cancer type x third of LOH on the other autosomes, so that
general instability is matched. Thirds are made within cancer type, after the exclusions.
Mark: odds ratio above 1 with one-sided p below 0.001. At least 100 mutated tumours must lie in strata that
add information, otherwise "not enough data". TCGA, also matched on purity and mutation count, gave 2.61; by
a rough estimate an effect of that size passes 80 to 85 times in 100. The result matched on purity thirds as
well is reported beside it.

**V4, does the mutated-copy test tell mutations apart?** In V2's tumours, the breaking TP53 mutation (the one
with most reads, if several) is compared with the other SNVs on the same segment, outside the panel's genes.
Each SNV is tested singly with Onca's own test. The difference in the share passing is averaged over
tumours. Tumours without another SNV leave both sides.
Mark: TP53 higher, with the lower 95% resampled limit above 0. Under 40 tumours is "not enough data". An
always-"likely" rule has a difference of 0 and fails.

## Reported without a mark

- **H2's own figure:** the share of all tumours with a breaking TP53 mutation answered "likely", and the
  ceiling set by how many have LOH. It is given beside V2 wherever V2 is quoted.
- V2 and V4 for tumours with two copies left and with three or more, each with the chance, from its reads,
  purity and copies, that a mutation on one copy only would have passed.
- V2 for RB1, PTEN, APC, VHL, NF1, SMAD4 and BAP1, gene by gene. They stay "not validated": there is no
  control for them here, and pooling them could hide a gene that fails.
- V2 by cancer type, by depth (under 30 reads, 30 or more), and with cuts of 0.65 and 0.85.
- V2 and V3 without pancreatic cancers, the largest group.
- Tumours with a breaking TP53 mutation and no LOH: how many have a second counted mutation, or read counts
  suggesting that most copies are mutated.

## What each result does

- **V1-V4 pass:** "two hits, likely" may be marked validated only for a breaking TP53 mutation with one TP53
  copy left and a mutated-copy test that could be run, in whole genomes with PCAWG consensus copy number.
  Copy number from a single caller was not tested, and Onca's wording must say so. "Validated" means that
  the answer fits known TP53 patterns, not that both copies are proven hit. Harry confirms first.
- **Any of V1-V4 fails or lacks data:** the label stays "not validated", and the result is recorded.
- **Either way:** H2's failure stays on record and is stated beside any "validated" label. Exome data, other
  genes, tumours with two or more copies left, "two hits", and ClinVar or hotspot labels stay "not validated".
- The first full run is the registered result. No mark, cut or definition changes afterwards.

## Limits

- No open data say for certain that both copies are hit, so this checks consistency, not truth.
- At these depths the mutated-copy test has wide limits and rarely says no, even with one copy left.
- PCAWG's copy number and purity may have used some of the same mutations, which would make V2 and V4 less
  independent.
- V4's other SNVs include late mutations found in only some cells. A gap shows that the test responds to
  that. It does not show that each TP53 answer is right.

## Results

**Note, 2026-12-27, before the run.** Testing the script showed that 64 of 80 gives a lower limit of 69.95%,
just under the 70% mark. So with 80 tumours V2 needs 65 (81.3%), and a true rate of 70% would pass about 2
times in 100, not 3. The marks are unchanged.

**V1-V4 all passed in the registered run (2026-12-27).** Harry confirmed the
narrow TP53 label the same day.

Run 2026-12-27, definitions approved in 6cbb92b, code 6cbb92b. 1740 tumours. Left out: grey-listed: 48; no usable mutation: 0; over 75000 PASS mutations: 42.

| Check | Result | Status |
|---|---|---|
| V1 recount | 0 of 341040 pairs differ (0 of 3059 with a mutation) | pass |
| V2 TP53, one copy left | 100.0% likely (79 of 79), 95% limits 95.4% to 100.0% | pass |
| V3 link with LOH | odds ratio 45.99 (14.54 to 145.49), p 6.2e-22; 141 mutated tumours in informative strata | pass |
| V4 against other SNVs | TP53 100.0%, others 89.2%, difference 10.8 points (7.6 to 14.7), 79 tumours | pass |

Beside V2, H2's own figure here: 93.5% of all 185 tumours with a breaking TP53 mutation were answered likely; 94.1% had LOH.

V2 left out: two or more copies left: 94; input-quality check fails: 1; no_copy_lost: 11.

All four pass: yes.

**How strong this is.**
- V2: 79 of 79. With one copy left the mutated-copy test rarely says no: 89.2% of other SNVs on the same
  segments passed it too. So V2 alone says little, and V4's gap (10.8 points) is real but small.
- V3: the link is strong, also when matched on purity thirds (odds ratio 43). Without pancreatic cancers only
  77 mutated tumours lie in informative strata, below the minimum of 100, with an odds ratio of 93.
- H2's own figure is 93.5% here, against 70.3% on TCGA, partly because more mutated tumours
  had LOH (94.1% against 79%), and partly because more of those with LOH were called likely (99% against 89%). The cancer types and the copy-number method both differ, so the two cannot be compared directly.
  PCAWG's copy number may also have used some of these mutations.
- Two copies left (74 tumours): 98.6% likely, but a mutation on one copy only would pass about 60% of the time, so
  this is not evidence. Three or more (20): all likely, where such a mutation would pass about 2% of the time.

**Other results without a mark.** V2 was 100% in every cancer type, below 30 reads (27 tumours) and from 30 reads
(52), with cuts of 0.65 and 0.85, and without pancreatic cancers (50 of 50). V4's difference was 32.5 points with two
copies left and 61.6 with three or more. Of the 11 tumours without LOH, 1 has a second counted mutation and in 2
the reads suggest that most copies are mutated.

**Commits.** Harry approved the definitions as at 0967eb4, recorded in 3ba3bbb. The run used 6cbb92b, which adds only
script fixes, the note above and a corrected title ("V1-V4", not "V1-V5"); no definition or mark differs.

**Correction, same day.** The script's unmarked table for the other seven genes read TP53's answer instead of
each gene's own, and gave rates such as 0 of 35 for VHL. This was a script fault, not Onca's. It was fixed, with a test, and the
data were run again: V1-V4 were identical. Corrected, still without a mark: VHL 35 of 35, RB1 9 of 9, APC 10 of 10,
BAP1 8 of 8, NF1 2 of 2, SMAD4 32 of 34, PTEN 19 of 21. The first output is kept in `summary.json` and the
corrected table in `other_genes_corrected.json`.
