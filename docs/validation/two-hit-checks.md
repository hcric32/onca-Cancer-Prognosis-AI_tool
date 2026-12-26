# Two-hit check: registered checks (H1-H5)

Design: `docs/superpowers/specs/2026-12-25-onca-two-hit-check-design.md`, section 10.

**Marks approved by Harry on 2026-12-25** ("all your picks"). The definitions below fill in what the
design left open.

**Definitions approved by Harry on 2026-12-27**, before the run, as they stood at commit b52f321. The
commit is recorded under Results. They include five things the design does not have, each making a pass harder or a
claim narrower: the 500-pair minimum in H3, the "more than half left out" rule in H2, H3 having to
pass both with and without heavily mutated tumours, the limit on refused tumours in H1, and keeping answers that rest on a ClinVar label
"not validated".

**Amended, and the amendment approved by Harry, on 2026-12-27, before the run and before any two-hit
answer was computed.** The definitions first approved (commit 797a0e7) took the total from
`Modal_Total_CN`. The count of refused tumours, made first, showed that this is a separate estimate,
capped at 7, that often differs from the sum of the two alleles: in 128,855 of 1,520,172 segments
(3.5% of the autosomes in the average tumour). Onca's reader refuses such rows, so 7,012 of 8,265
tumours would have been left out. The total is now the sum of the two alleles, as in ASCAT files;
with it none is refused. In 3,109 segments the sum is 0 but `Modal_Total_CN` is not: these now count
as deleted. In 4,515 the sum is above 0 but `Modal_Total_CN` is 0: these now do not. No mark changed.

MC3 mutations were joined with ASCAT copy number earlier, to time gains, without gene names or
effects (`scripts/validation/mutation_timing.py`). No gene-level comparison of mutations with copy
loss had been made when this was written, so no two-hit result had been seen. Nothing here changes
after the run; a mistake found later is added as a dated note, and both results are reported.

## Data

| Data | File, under `ONCA_DATA_DIR` |
|---|---|
| Mutations | `validation/mc3/mc3.v0.2.8.PUBLIC.maf.gz` (GRCh37, exome) |
| Copy number and purity, main | ABSOLUTE: `validation/pancanatlas/TCGA_mastercalls.abs_segtabs.fixed.txt` (`Modal_HSCN_1`, `Modal_HSCN_2`; the total is their sum) and `TCGA_mastercalls.abs_tables_JSedit.fixed.txt` |
| Copy number and purity, second (H3 only) | ASCAT: `reference/raw/ascat_tcga_hg19` |
| Cancer type | `Type` in `validation/pancanatlas/PANCAN_ArmCallsAndAneuploidyScore_092817.txt` |

## Which tumours

- One primary tumour per patient, chosen from ABSOLUTE with `independent_recount.choose_samples`.
  Patients whose main sample is not a primary tumour, such as many melanomas, are therefore left out.
- Matched to MC3 on the first 15 characters of the barcode. If MC3 has several aliquots for one
  sample, the first by barcode order is used.
- Left out: no PASS mutation in MC3, no ABSOLUTE purity, or no ABSOLUTE segments.
- Left out of H2, H4 and H5 only: more than 1,000 PASS mutations, or no cancer type. The mutation
  count is every PASS row in MC3 for the chosen aliquot, all genes and classes.
- ASCAT cases for H3: QC "Pass", matched by patient, with ASCAT's own purity.
  Only primary tumours (barcode type 01) are used. If a patient has several, the first by barcode
  order is taken.
- ABSOLUTE segments without a position or both allele copy numbers are left out for both programs, and
  counted, because Onca's input cannot hold them. The number of tumours affected, and H2's unknown
  pairs in each group, are reported.
- Tumours Onca's readers refuse are left out of every check, and counted by reason. Any refusal keeps
  H1 at "to be explained", with the number in H1's own result, since H1 is meant to cover every chosen
  tumour. A refusal is explained only if the tumour's own data are faulty; if Onca's reader is at
  fault, H1 fails. If more than 1% of the tumours otherwise usable are refused, H1 is "not enough
  data". If only a tumour's ASCAT file is refused, it is left out of H3 alone, and counted there.

The counts in the design (8,789 and 8,310) were made before the one-per-patient rule, so the final
counts will be lower. They are reported.

## Terms

- Every answer, copy-number state and "counted" mutation is Onca's own output for that tumour, with
  assay `exome`. **LOH** is state "copy lost".
- **Breaking** means at least one PASS breaking change that Onca counts.
- **Silent** means `Variant_Classification` is `Silent`, PASS, and matched to the gene by the same
  name and position rules.
- **Usable pair:** a tumour and gene whose copy-number state is not "unknown". H2 (both groups), H4
  and H5 use usable pairs only.
- **Thirds** are made once, within each cancer type, on the tumours left after the H2, H4 and H5
  exclusions: third = floor(3 x (rank - 1) / n), ties ordered by barcode.
- **Resampling** draws whole tumours with replacement, 1,000 times, seed 20261225. Each tumour keeps
  its original strata. Limits are the 2.5th and 97.5th percentiles.
  Tumours are drawn from those in both sources (H3) or left after the exclusions (H5).
- **Odds ratios** are Mantel-Haenszel, with the Robins-Breslow-Greenland 95% interval and a
  one-sided Mantel-Haenszel p value without continuity correction. A stratum with an empty row or
  column adds nothing.

## The checks

**H1, recount.** Separate code, written from sections 5-7 of the design by an agent that has not read
Onca's version, gives an answer for every chosen tumour and all 196 genes.
Mark: at least 99.9% of pairs equal, and every difference explained. Agreement among pairs with a
counted or uncertain mutation is also reported, since most pairs are easy.
The first full run is the registered result. "Explained" means traced to a named line of the design
or of either program. If Onca's code departs from the design, H1 fails; after a fix, all five checks
are run again and both results are reported.
A program cannot decide what is explained, so the script reports any difference as "to be explained"
and H1 as not passed until the explanations are written here.
The first run stays the registered result. A pass on a later run can support the label only if the fix
made a program follow the design as written, no definition or mark changed, and Harry agrees. The
label then says it passed on a later run.
Both programs share the gene panel, the old-name table, the first filter on MC3 gene names, the reading
of the ABSOLUTE columns (the smaller allele is the minor one) and the input-quality verdict. H1 cannot
see an error in those. The two had already agreed on made-up tumours. H1 shows that the design was followed, not that it is right.
Before any real tumour was read, the recount's author listed 23 places where the design could be read
in two ways. The design was made exact where the two programs could have differed (sections 5 and 6,
2026-12-25), and the author was sent only the design's words. The recount is given the input-quality
verdict as an input, since it does not repeat that check.

**H2, TP53.** Among tumours with a breaking TP53 mutation and a usable pair, the share answered "two
hits, likely". A deleted or partly deleted gene, or any other answer, counts as not likely.
Comparison group: TP53 LOH in tumours of the same cancer type and purity third with no PASS
TP53 mutation other than a silent, intron, UTR or flanking one, and no filtered one that would have
counted. In this group a deleted or partly deleted TP53 is left out and counted. Any other effect,
including splice region and RNA, and any PASS row Onca could not place or judge, keeps a tumour out
of the group. The rate is weighted
to the mutated tumours' mix of type and purity third. Strata with no comparison tumours are left out
of both sides of the difference; the number and share of mutated tumours lost this way is reported.
If it is more than half, H2 is "not enough data".
Marks: at least 75% likely, over all mutated tumours; and a difference of at least 30 points.

**H3, repeatability.** Pairs of a tumour in both ABSOLUTE and ASCAT and an autosomal suppressor with
at least one counted mutation. Each is "likely" or "not likely" with each copy-number source. Pairs
that are "can't tell" or partly deleted in either are left out and counted.
Mark: Cohen's kappa at least 0.70. With under 500 pairs it is "not enough data". A 95% interval from
resampling is reported. "Two hits", "possible", "uncertain" and "one hit" count as "not likely", even when the
copy-number state is unknown. Kappa must reach 0.70 both with and without tumours above 1,000 PASS
mutations, with at least 500 pairs each time. H3 shows repeatability, not correctness: both sources
may use the same arrays.

**H4, enrichment.** For each of TP53, RB1, PTEN, APC, VHL, NF1, SMAD4 and BAP1: is LOH commoner with a
breaking mutation than with no counted mutation? "Copy lost" is compared with "no copy lost".
Tumours whose only counted mutation rests on a
ClinVar label are left out, as are deleted and partly deleted genes.
Strata: cancer type x purity third x mutation-count third.
Mark: odds ratio above 1 with one-sided p below 0.001, in at least 6 of the 8. A gene with no stratum
that adds information counts as not passing; the 8 stays the denominator.

**H5, control.** The same question for silent mutations, over all 185 autosomal suppressors
together. Tumours with a counted mutation in the gene are left out of that gene, as are deleted and
partly deleted genes. Strata as in H4, within each gene.
Mark: upper 95% limit of the odds ratio at most 1.25, with at least 1,000 pairs that have a silent
mutation and lie in a stratum that adds information. One tumour gives many pairs, so the limit used
is the larger of the usual one and the resampled one. The odds ratio and both limits are reported. A
pass means no enrichment above the mark, not "no link": losing a copy leaves less DNA to mutate, and
also makes mutations easier to see, so the ratio can move either way without a fault in Onca.

If a limit in H5 cannot be computed, the result is "not enough data".

An H4 odds ratio not clearly above H5's upper limit may reflect detection alone. Whether ABSOLUTE used
these mutations to estimate purity was not checked; if so, H2 is less independent.

A check with too little data is "not enough data". That is not a pass.

## Reported without a mark

- Every answer's count, per gene.
- H2 and H3 with the mutated-copy cut at 0.65 and 0.85 as well as 0.75.
- Results with and without mutations counted only because of a ClinVar label.
- H2 and H4 with tumours also split into thirds, within cancer type, by the share of the other
  autosomes with LOH. Unstable tumours have more LOH everywhere, which could look like a second hit.

## What each result does

- **All five pass:** "two hits, likely" may be marked validated for breaking mutations in exome data
  with ASCAT-format array copy number. This means the rule was applied as written, was repeatable, and
  matched known patterns in TP53 and at least six of eight well-known genes. It was not tested gene by
  gene in the other suppressors. H3 is the only check that uses ASCAT data; the others use
  ABSOLUTE. Harry confirms before the label changes.
- **Any fails, or lacks data:** it stays "not validated", and the failure is written here.
- **Whatever happens, these stay "not validated":** "two hits" (it rests on deep-deletion calls,
  which failed their own check), partly deleted genes, answers resting only on a hotspot label, a
  ClinVar label or both, answers where the mutated-copy test could not be run, tumours that fail the
  input-quality check, and copy number not in an ASCAT format.
- **Stated limits, which do not block the label:** no check tests metastases, and H2, H4 and H5 do
  not test tumours with over 1,000 mutations.

A pass shows that Onca repeats known TCGA patterns. It does not measure accuracy in one new tumour,
and H2 and H4 do not fully separate a second hit from generally high LOH.

## Results

Explanations of H1 differences and any dated notes go below this line. The text above it does not
change after approval.

**The five checks did not all pass: H2 failed, so "two hits, likely" stays "not validated".**

Before the run, the count of refused tumours found that `Modal_Total_CN` could not be used (see the
amendment above). With the amended definitions, approved by Harry and in commit 5ef03c7, the one used
for the run, no tumour was refused. H1 found no
differences, so there is nothing to explain.

**H2.** 695 of 988 tumours with a breaking TP53 mutation were answered "two hits, likely": 70.3%,
below the mark of 75%. The difference from the comparison group was 30.0 points (30.05 before
rounding, from the run's `summary.json`), only just at the mark of 30.

*Looked at after the result, so not registered.* Of the 293 not called likely, 207 had
no TP53 LOH (H4's table) and about 86 did. So even without the mutated-copy test, at most 79% could
have been called likely. The 86 fit that test holding them at "possible". Whether it is too strict, or
is right about these tumours, cannot be told from this run.

*Planned before the run, but without a mark.* A mutated-copy cut of 0.65 would have given 75.8%.
Choosing it now, because it passes, would not be a fair test. When tumours were also matched on LOH elsewhere, the difference fell to 16.6 points, so much of it goes
with generally high LOH. H4 held when matched the same way.

VHL is the one H4 gene that missed its mark (p 0.0014 against 0.001): only 3 of its 94 mutated
tumours had no LOH.

The script's own report follows, unchanged.

Run 2026-12-27, definitions approved in 5ef03c7, code 5ef03c7. 8265 tumours.

| Check | Mark | Result | Status |
|---|---|---|---|
| H1 recount | at least 99.9% equal, all explained | 100.0000% of 1619940 pairs equal, 0 different; 100.0000% of 31525 pairs with a mutation; 0 tumours refused | pass |
| H2 TP53 | at least 75% likely and 30 points above | 70.3% likely (695 of 988); where compared 70.3% against 40.3%, difference 30.0 points; 0 mutated tumours (0.0%) had no comparison group; copy number unknown in 1 mutated and 18 comparison tumours | fail |
| H3 repeatability | kappa at least 0.70, 500 pairs, both times | all tumours: kappa 0.874 (0.863 to 0.883), 10130 pairs; without those above 1000 mutations: kappa 0.851 (0.839 to 0.863), 7217 pairs | pass |
| H4 enrichment | 6 of 8 genes | 7 of 8 genes pass | pass |
| H5 control | upper limit at most 1.25, 1,000 pairs | odds ratio 0.73; upper limit 0.799 usual, 0.804 resampled; 2825 pairs with a silent mutation | pass |

All five pass: no.

H4, gene by gene:

| Gene | Odds ratio (95%) | p | Breaking: LOH / not | None: LOH / not | Passes |
|---|---|---|---|---|---|
| TP53 | 3.73 (3.07 to 4.52) | 5.4e-47 | 781 / 207 | 2103 / 3940 | yes |
| RB1 | 9.32 (6.30 to 13.80) | 1.3e-41 | 201 / 38 | 2241 / 5272 | yes |
| PTEN | 5.16 (3.73 to 7.15) | 3.0e-34 | 189 / 127 | 1535 / 5729 | yes |
| APC | 2.30 (1.56 to 3.41) | 1.3e-06 | 147 / 172 | 1581 / 5942 | yes |
| VHL | 6.04 (1.65 to 22.02) | 1.4e-03 | 91 / 3 | 2098 / 5650 | no |
| NF1 | 7.34 (5.01 to 10.74) | 3.6e-32 | 108 / 83 | 1348 / 6294 | yes |
| SMAD4 | 8.62 (3.85 to 19.28) | 4.9e-12 | 55 / 6 | 1957 / 5721 | yes |
| BAP1 | 16.13 (6.28 to 41.40) | 7.3e-17 | 85 / 7 | 2398 / 5375 | yes |

Left out:

| From | Counted in | Reason and number |
|---|---|---|
| All checks | tumours | no PASS mutation in MC3: 854; not in MC3: 183 |
| All checks, refused | tumours | none |
| H2, H4, H5 | tumours | more than 1000 PASS mutations: 371; no cancer type: 0 |
| H3 | tumours | no primary ASCAT case with QC Pass: 720; ASCAT segments refused by Onca's reader: 0 |
| H2, mutated | tumours | copy-number state unknown: 1; no known alleles on the other autosomes: 0 |
| H2, comparison | tumours | another PASS TP53 mutation: 1946; a filtered TP53 mutation that would have counted: 5; copy-number state unknown: 18; deleted: 22; partly deleted: 6; no known alleles on the other autosomes: 0 |
| H3 | pairs | can't tell in either: 103; partly deleted in either: 10 |
| H3, up to 1000 mutations | pairs | can't tell in either: 64; partly deleted in either: 9 |
| H4, TP53 | tumours | copy-number state unknown: 22; deleted: 23; partly deleted: 6; only a ClinVar label counts the mutation: 812; no known alleles on the other autosomes: 0 |
| H4, RB1 | tumours | copy-number state unknown: 41; deleted: 19; partly deleted: 79; only a ClinVar label counts the mutation: 3; no known alleles on the other autosomes: 0 |
| H4, PTEN | tumours | copy-number state unknown: 34; deleted: 99; partly deleted: 122; only a ClinVar label counts the mutation: 59; no known alleles on the other autosomes: 0 |
| H4, APC | tumours | copy-number state unknown: 39; deleted: 9; partly deleted: 4; only a ClinVar label counts the mutation: 0; no known alleles on the other autosomes: 0 |
| H4, VHL | tumours | copy-number state unknown: 28; deleted: 6; partly deleted: 0; only a ClinVar label counts the mutation: 18; no known alleles on the other autosomes: 0 |
| H4, NF1 | tumours | copy-number state unknown: 35; deleted: 5; partly deleted: 18; only a ClinVar label counts the mutation: 3; no known alleles on the other autosomes: 0 |
| H4, SMAD4 | tumours | copy-number state unknown: 54; deleted: 52; partly deleted: 17; only a ClinVar label counts the mutation: 32; no known alleles on the other autosomes: 0 |
| H4, BAP1 | tumours | copy-number state unknown: 9; deleted: 16; partly deleted: 3; only a ClinVar label counts the mutation: 1; no known alleles on the other autosomes: 0 |
| H5 | pairs | counted mutation in the gene: 7671; copy-number state unknown: 30625; deleted: 4375; partly deleted: 2033; stratum adds no information: 1317866 |
| Notes | see each | tumours without a PASS mutation whose other MC3 aliquot has one: 0; tumours used that have several MC3 aliquots: 0; tumours used with ABSOLUTE segments left out (no place or total): 0; ABSOLUTE segments left out in the tumours used: 0; further primary ASCAT cases of the tumours used: 0; MC3 rows with FILTER '.', empty or NA in the tumours used, not counted as PASS: 0 |

Reported without a mark:

| Variant | Check | Result |
|---|---|---|
| mutated-copy cut 0.65 | H2 | 75.8% likely (749 of 988); where compared 75.8% against 40.3%, difference 35.5 points; 0 mutated tumours (0.0%) had no comparison group; copy number unknown in 1 mutated and 18 comparison tumours |
| mutated-copy cut 0.65 | H3 | all tumours: kappa 0.884 (0.874 to 0.894), 10130 pairs; without those above 1000 mutations: kappa 0.858 (0.844 to 0.870), 7217 pairs |
| mutated-copy cut 0.85 | H2 | 64.8% likely (640 of 988); where compared 64.8% against 40.3%, difference 24.5 points; 0 mutated tumours (0.0%) had no comparison group; copy number unknown in 1 mutated and 18 comparison tumours |
| mutated-copy cut 0.85 | H3 | all tumours: kappa 0.870 (0.859 to 0.880), 10130 pairs; without those above 1000 mutations: kappa 0.849 (0.838 to 0.861), 7217 pairs |
| ClinVar-only mutations not counted | H2 | 70.3% likely (695 of 988); where compared 70.3% against 40.3%, difference 30.0 points; 0 mutated tumours (0.0%) had no comparison group; copy number unknown in 1 mutated and 18 comparison tumours |
| ClinVar-only mutations not counted | H3 | all tumours: kappa 0.876 (0.865 to 0.887), 9032 pairs; without those above 1000 mutations: kappa 0.857 (0.844 to 0.870), 6221 pairs |
| ClinVar-only mutations not counted | H4 | 7 of 8 genes pass |
| ClinVar-only mutations not counted | H5 | odds ratio 0.73; upper limit 0.798 usual, 0.802 resampled; 2841 pairs with a silent mutation |
| also split by LOH elsewhere | H2 | 70.3% likely (695 of 988); where compared 70.2% against 53.6%, difference 16.6 points; 35 mutated tumours (3.5%) had no comparison group; copy number unknown in 1 mutated and 18 comparison tumours |
| also split by LOH elsewhere | H4 | 8 of 8 genes pass |

H4 also split by LOH elsewhere:

| Gene | Odds ratio (95%) | p | Breaking: LOH / not | None: LOH / not | Passes |
|---|---|---|---|---|---|
| TP53 | 2.61 (2.12 to 3.22) | 2.5e-21 | 781 / 207 | 2103 / 3940 | yes |
| RB1 | 9.85 (6.40 to 15.15) | 2.0e-35 | 201 / 38 | 2241 / 5272 | yes |
| PTEN | 11.75 (7.41 to 18.63) | 5.0e-47 | 189 / 127 | 1535 / 5729 | yes |
| APC | 1.99 (1.31 to 3.04) | 1.2e-04 | 147 / 172 | 1581 / 5942 | yes |
| VHL | 6.33 (1.74 to 23.06) | 8.3e-04 | 91 / 3 | 2098 / 5650 | yes |
| NF1 | 9.32 (5.94 to 14.63) | 9.4e-29 | 108 / 83 | 1348 / 6294 | yes |
| SMAD4 | 8.95 (3.56 to 22.52) | 4.7e-09 | 55 / 6 | 1957 / 5721 | yes |
| BAP1 | 18.18 (6.32 to 52.31) | 6.3e-16 | 85 / 7 | 2398 / 5375 | yes |

Answers over all genes and tumours (each gene's counts are in summary.json):

| Answer | Pairs |
|---|---|
| two_hits | 4463 |
| likely | 5869 |
| possible | 1553 |
| uncertain | 7003 |
| cant_tell | 139998 |
| one_hit | 340935 |
| no_hit | 1120119 |

### Why tumours missed H2 (looked at on 2026-12-27, after the result; not registered)

The registered result stays: H2 failed, 70.3% against 75%. Script: `scripts/validation/two_hit_h2_misses.py`.

- **Ceiling.** 781 of 988 tumours (79%) had TP53 LOH in ABSOLUTE, so no more could be called likely by
  that route. Onca called 695 of those 781 likely (89%).
- **No LOH, 207 tumours.** Copy number was known in all of them. ASCAT finds LOH in 51 of the 188 it
  covers; 58 have a second counted TP53 mutation; in 40 the read counts suggest that at least 75% of
  copies are mutated. 112 have at least one of these signs, 95 have none. Over half (108) are head and
  neck cancers (72 of 154) and lower-grade gliomas (36 of 55).
- **LOH but not likely, 86 tumours.** Median purity 0.76, and about half of the TP53 copies are estimated to be
  mutated, against 0.94 in tumours called likely. ASCAT also finds LOH in 77 of them. This fits a
  mutation that is not on every remaining copy, so it gives no reason to loosen the 0.75 cut.
- ABSOLUTE and ASCAT can each be wrong; neither is the truth here.
