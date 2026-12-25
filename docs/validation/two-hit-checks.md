# Two-hit check: registered checks (H1-H5)

Design: `docs/superpowers/specs/2026-12-25-onca-two-hit-check-design.md`, section 10.

**Marks approved by Harry on 2026-12-25** ("all your picks"). The definitions below fill in what the
design left open. They were written before MC3 mutations were joined with copy number, so no two-hit
result had been seen. Nothing here changes after the join; a mistake found later is added as a dated
note, and both results are reported.

## Data

| Data | File, under `ONCA_DATA_DIR` |
|---|---|
| Mutations | `validation/mc3/mc3.v0.2.8.PUBLIC.maf.gz` (GRCh37, exome) |
| Copy number and purity, main | ABSOLUTE: `validation/pancanatlas/TCGA_mastercalls.abs_segtabs.fixed.txt` (`Modal_HSCN_1`, `Modal_HSCN_2`, `Modal_Total_CN`) and `TCGA_mastercalls.abs_tables_JSedit.fixed.txt` |
| Copy number and purity, second (H3 only) | ASCAT: `reference/raw/ascat_tcga_hg19` |
| Cancer type | `Type` in `validation/pancanatlas/PANCAN_ArmCallsAndAneuploidyScore_092817.txt` |

## Which tumours

- One primary tumour per patient, chosen from ABSOLUTE with `independent_recount.choose_samples`.
  Patients whose main sample is not a primary tumour, such as many melanomas, are therefore left out.
- Matched to MC3 on the first 15 characters of the barcode. If MC3 has several aliquots for one
  sample, the first by barcode order is used.
- Left out: no PASS mutation in MC3, no ABSOLUTE purity, or no ABSOLUTE segments.
- Left out of H2, H4 and H5 only: more than 1,000 PASS mutations, or no cancer type.
- ASCAT cases for H3: QC "Pass", matched by patient, with ASCAT's own purity.

The counts in the design (8,789 and 8,310) were made before the one-per-patient rule, so the final
counts will be lower. They are reported.

## Terms

- Every answer, copy-number state and "counted" mutation is Onca's own output for that tumour, with
  assay `exome`. **LOH** is state "copy lost".
- **Breaking** means at least one PASS breaking change that Onca counts.
- **Usable pair:** a tumour and gene whose copy-number state is not "unknown".
- **Thirds** are made within each cancer type, by rank, ties ordered by barcode.
- **Odds ratios** are Mantel-Haenszel, with the Robins-Breslow-Greenland 95% interval and a
  one-sided Mantel-Haenszel p value without continuity correction. A stratum with an empty row or
  column adds nothing.

## The checks

**H1, recount.** Separate code, written from sections 5-7 of the design by an agent that has not read
Onca's version, gives an answer for every chosen tumour and all 196 genes.
Mark: at least 99.9% of pairs equal, and every difference explained. Agreement among pairs with a
counted or uncertain mutation is also reported, since most pairs are easy.

**H2, TP53.** Among tumours with a breaking TP53 mutation and a usable pair, the share answered "two
hits, likely". A deleted gene or any other answer counts as not likely.
Comparison group: TP53 LOH in tumours of the same cancer type and purity third with no PASS
TP53 mutation other than a silent one, and no filtered one that would have counted. Its rate is
weighted to the mutated tumours' mix of type and purity third. Strata with no comparison tumours are
left out of both sides of the difference, and their number is reported.
Marks: at least 75% likely, over all mutated tumours; and a difference of at least 30 points.

**H3, repeatability.** Pairs of a tumour in both ABSOLUTE and ASCAT and an autosomal suppressor with
at least one counted mutation. Each is "likely" or "not likely" with each copy-number source. Pairs
that are "can't tell" in either are left out and counted.
Mark: Cohen's kappa at least 0.70, from at least 500 pairs. A 95% interval from resampling tumours is
reported.

**H4, enrichment.** For each of TP53, RB1, PTEN, APC, VHL, NF1, SMAD4 and BAP1: is LOH commoner with a
breaking mutation than with no counted mutation? Tumours whose only counted mutation rests on a
ClinVar label are left out, as are deleted and partly deleted genes.
Strata: cancer type x purity third x mutation-count third.
Mark: odds ratio above 1 with one-sided p below 0.001, in at least 6 of the 8.

**H5, control.** The same question for silent mutations, over all 185 autosomal suppressors
together. Tumours with a counted mutation in the gene are left out of that gene, as are deleted and
partly deleted genes. Strata as in H4, within each gene.
Mark: upper 95% limit of the odds ratio at most 1.25, with at least 1,000 pairs that have a silent
mutation and lie in a stratum that adds information. One tumour gives many pairs, so the limit used
is the larger of the usual one and one from resampling whole tumours (1,000 times, seed 20261225).

A check with too little data is "not enough data". That is not a pass.

## Reported without a mark

- Every answer's count, per gene.
- H2 and H3 with the mutated-copy cut at 0.65 and 0.85 as well as 0.75.
- Results with and without mutations counted only because of a ClinVar label.

## What each result does

- **All five pass:** "two hits, likely" may be marked validated, for exome mutations with
  allele-specific array copy number. Harry confirms before the label changes.
- **Any fails, or lacks data:** it stays "not validated", and the failure is written here.
- **Whatever happens, these stay "not validated":** "two hits" (it rests on deep-deletion calls,
  which failed their own check), partly deleted genes, and answers resting on a hotspot alone.

A pass shows that Onca repeats known TCGA patterns. It does not measure accuracy in one new tumour.

## Results

Not run yet.
