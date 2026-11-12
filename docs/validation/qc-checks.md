# Input-quality (QC) checks: thresholds and TCGA calibration (for approval)

Status: **APPROVED by Harry on 2026-11-12** ("yes i approve"), as recommended: `hd_count` 12,
`arm_hd_fraction` 0.5, `ploidy_tolerance` 0.5, every other threshold as drafted. The registry
file `src/onca/data/qc_checks.json` now holds these values and is what runs. The approval
commit is `b7736cb`. Calibrated 2026-11-12 on 9,966 QC-pass TCGA tumours (ASCAT v3, SNP6,
hg19), using `scripts/validation/qc_calibration.py`. Per-tumour results are in
`~/onca-data/validation/qc_calibration.tsv`, the summary in `qc_calibration_summary.json`.

## In plain English

Onca now gives every profile a verdict: **passes**, **passes with warnings** or **fails**. The
worst check wins. Five checks feed it, all computed from the segments (plus purity and ploidy if
supplied). None needs the raw array data.

| Check | What it asks | Result if triggered |
|---|---|---|
| Impossible copy-number fit | Does the fit show something biology rarely allows: a huge homozygous deletion (HD), too much total HD, most of a chromosome arm deleted, a modal major allele of 0, or a supplied ploidy that disagrees with the segments? | fail |
| Noisy profile | Are there many separate small HDs (the pattern of over-segmented, noisy arrays), or a lot of HD in total? Common fragile-site deletions (FHIT, WWOX, MACROD2, PARK2, PTPRD, DMD) are not counted. | warning; fail at 3 x the count cut-off |
| Genome-doubling ambiguity | Could the doubled-or-not call be wrong? Doubled solutions that look like a halved solution, or Onca's rule, PURPLE's rule and the modal-major rule disagreeing. | warning |
| Low purity | Is tumour purity below 0.2? (A note, not a warning, at 0.4 or below for deep deletions.) | warning |
| Near-normal | Is 97% or more of the autosomes at 1+1 (flat)? | warning |

**Approved count cut-off: 12 homozygous deletions** (fragile sites excluded), so a warning at 12
or more and a fail at 36 or more. Why 12: the rule from the design is the smallest whole number
that sits above Cheng 2017's highest per-tumour count (11, in liver; colon's highest is 9) and
at or above the TCGA 99th percentile (9 here). That is 12. I did not tune it towards a flag rate.

**What it flags on TCGA at 12:** the whole noisy check (count rule plus the 25 Mb rule) flags
73 of 9,966 tumours, **0.73%**, inside the expected "about 1-2%" upper bound. Of those, 16
(0.16%) reach "fails" (36 or more HDs). **All five colorectal outliers fail** (they have 100 to
146 HDs; 3 x 12 = 36). Overall verdicts at 12: 19 fail (16 noisy, 3 impossible fit), the rest
pass or pass with warnings; the other three checks' rates do not depend on the cut-off.

**Two things that look surprising, with numbers.**
1. *Near-normal* flags 7.0% overall, but it is concentrated in cancers that really are flat:
   thyroid 74%, thymoma 57%, acute myeloid leukaemia 57% (leukaemia samples are mostly
   near-diploid), then prostate 16%, endometrial 17%. Everywhere else it is up to 10.4%.
   Hypothesis: a real quiet genome, not an error. The warning wording ("may be mostly normal
   cells or the call may have missed it") is the right level; it is a warning, not a fail.
2. *Doubling ambiguity* flags 7.3% overall, but 28% in adrenocortical (ACC) and 28% in
   chromophobe kidney (KICH), 14% in GBM and DLBC. Hypothesis: these cancers have many
   tumours with little allele-level variation in a doubled genome, which is the pattern the rule
   treats as ambiguous, and ACC and KICH are known for near-haploid and doubled states. Not
   investigated further. No threshold was changed.

Also: **low purity never fires on TCGA** (0 of 9,966; the lowest purity is exactly 0.2, ASCAT's
own floor). That is expected for this cohort, so it is untested here, not shown to work.

## Decisions for you

1. **Count cut-off: 12** (warning at 12+, fail at 36+). It replaces the draft placeholder 16.
   Alternatives for reference: 16 would flag 0.53% (53 tumours); 20 would flag 0.43%.
   Anything of 12 or more meets the floor; 12 is the smallest. Approve 12, or choose another.
2. **`impossible_fit.arm_hd_fraction` = 0.5.** The spec said "covering a whole chromosome arm";
   0.5 of an arm is my reading. It fires on 3 tumours here, and all three are this rule:
   TCGA-28-2514 (GBM, 52.5% of 8p), TCGA-AR-A0TT (BRCA, 54.1% of 8p), TCGA-AB-2917 (AML, 86% of
   17p). None has a single HD of 20 Mb or more (largest 13-19 Mb). The two 8p cases sit just
   above 0.5, so the value matters: raising it to 0.6 would drop them. Confirm 0.5, or choose a
   value (1.0 would be literally a whole arm).
3. **`impossible_fit.ploidy_tolerance` = 0.5** (an Onca rule of thumb). It did not fire on any
   TCGA tumour (they were fitted by the same ASCAT that produced the ploidy), so this
   cohort cannot tell you whether 0.5 is sensible.
4. **Approve the remaining thresholds as drafted** (table below), including the Onca rules of
   thumb, or name the ones to change.

## The thresholds

"Published" means borrowed from the named source. "Rule of thumb" means no published value
exists and the number is Onca's own reasoned draft.

| Check | Threshold | Approved value | Origin |
|---|---|---|---|
| Impossible fit | single HD size (`hd_largest_mb`) | 20 Mb | Published: ASCAT TCGA release "HD size" flag |
| Impossible fit | total HD (`hd_total_mb`) | 40 Mb | Published: ASCAT TCGA release "HD size" flag |
| Impossible fit | arm fraction deleted (`arm_hd_fraction`) | 0.5 | Rule of thumb. Concept published (PCAWG: whole-arm HDs "should not occur"); 0.5 is Onca's |
| Impossible fit | most common major copy number | 0 | Published: ASCAT TCGA release "Wrong fit" |
| Impossible fit | ploidy disagreement (`ploidy_tolerance`) | 0.5 | Rule of thumb |
| Noisy profile | HD count, fragile sites excluded (`hd_count`) | **12 (approved; the earlier draft said 16)** | Rule of thumb, calibrated on TCGA here. No published count rule exists |
| Noisy profile | fail multiple (`fail_multiple`) | 3 (fail at 36) | Rule of thumb (your decision of 2026-11-11) |
| Noisy profile | total HD (`hd_total_mb`) | 25 Mb | Published: Steele 2022 |
| Doubling ambiguity | genome share with an allele at 0 (`zero_allele_fraction`) | 0.02 | Rule of thumb, modelled on ASCAT's acceptance filters |
| Doubling ambiguity | share with one odd and one even allele (`odd_even_fraction`) | 0.05 | Rule of thumb, modelled on ASCAT's acceptance filters |
| Doubling ambiguity | PURPLE autosomes / major copy number (`purple_autosomes`, `purple_major`) | more than 10 / above 1.5 | Published: PURPLE whole-genome-doubling rule |
| Low purity | warn below (`warn_below`) | 0.2 | Published: PURPLE WARN_LOW_PURITY, ASCAT MINRHO, FoundationOne CDx 20% floor |
| Low purity | deep-deletion note at or below | 0.4 | Rule of thumb, informed by FoundationOne CDx (35% for PTEN HD) and Onca's focal-region validation |
| Near-normal | share at 1+1 (`diploid_fraction`) | 0.97 | Rule of thumb, informed by ASCAT "likely normal", PURPLE HIGHLY_DIPLOID |
| Fragile sites | gene list | FHIT, WWOX, MACROD2, PARK2, PTPRD, DMD | Published basis: Cheng 2017 models these as a separate fragile-site null; the coordinates are from Onca's gene panel and Ensembl (see the registry) |

## Calibration of the count cut-off

Fragile-site-excluded HD count per tumour (`hd_count_non_fragile`), 9,966 tumours:

| Quantile | 0.5 | 0.9 | 0.95 | 0.98 | 0.99 | 0.995 | 0.999 | max |
|---|---|---|---|---|---|---|---|---|
| HDs | 0 | 3 | 4 | 7 | **9** | 14 | 52 | 146 |

(Counting fragile-site HDs as well, the 99th percentile is 10.)

Flag rate of the noisy check at candidate cut-offs (the 25 Mb rule adds 8 tumours below a
cut-off of 12, and 12 in all):

| Cut-off | Count rule flags | Count or 25 Mb rule | Fails (3x) |
|---|---|---|---|
| 10 | 92 (0.92%) | 99 (0.99%) | 20 (0.20%) |
| 11 | 74 (0.74%) | 82 (0.82%) | 18 (0.18%) |
| **12** | **65 (0.65%)** | **73 (0.73%)** | **16 (0.16%)** |
| 13 | 58 (0.58%) | 67 (0.67%) | 16 (0.16%) |
| 14 | 53 (0.53%) | 62 (0.62%) | 16 (0.16%) |
| 15 | 46 (0.46%) | 55 (0.55%) | 15 (0.15%) |
| 16 | 43 (0.43%) | 53 (0.53%) | 13 (0.13%) |
| 18 | 35 (0.35%) | 45 (0.45%) | 10 (0.10%) |
| 20 | 33 (0.33%) | 43 (0.43%) | 9 (0.09%) |
| 25 | 25 (0.25%) | 36 (0.36%) | 7 (0.07%) |
| 30 | 20 (0.20%) | 32 (0.32%) | 5 (0.05%) |

The floor rule picks 12 (above Cheng's 11 and above 9). The flag rate (0.73%) is reported, not
tuned towards; it is below the expected 1-2% upper bound. For context, the exclusion rates
published for noise or artefact range from 0.46% (Zack 2013) and 1.8% (Steele 2022) upward.

### The five colorectal outliers

All five fail the noisy check at 3 x 12 = 36. They pass ASCAT's release QC.

| Tumour | HDs (non-fragile) | Total HD (Mb) | Noisy | Verdict |
|---|---|---|---|---|
| TCGA-AG-A02G | 146 (147 in all) | 6.6 | failed | fails |
| TCGA-AA-A01K | 126 | 5.7 | failed | fails |
| TCGA-AG-A01J | 111 | 15.1 | failed | fails |
| TCGA-AG-A02X | 105 | 4.3 | failed | fails |
| TCGA-AA-A029 | 100 | 2.9 | failed | fails |

Their totals are far under the 25 Mb and 40 Mb size rules, which is exactly why a count rule is
needed. The counts (100-146) are a little lower than the 111-165 HD segments in ASCAT's summary
file; Onca counts only autosomal segments with a rounded total copy number of 0. The five also fail
at the draft value of 16 (fail at 48), so the choice of 12 does not change their result.

## Flag rates by check (9,966 tumours)

"Flagged" is a warning or a fail. Noisy figures use the approved cut-off of 12.

| Check | Flagged | Of which failed |
|---|---|---|
| Impossible fit | 3 (0.03%) | 3 |
| Noisy profile | 73 (0.73%) | 16 |
| Doubling ambiguity | 725 (7.3%) | 0 (warning only) |
| Low purity | 0 (0.0%) | 0 |
| Near-normal | 695 (7.0%) | 0 (warning only) |

No check returned "not checked" on this cohort (all inputs have allele-specific copy numbers and
purity). The two ambiguity checks never flagged the same tumour. **Frozen run (registry value 12,
re-run 2026-11-12 after approval): 8,477 pass, 1,470 pass with warnings, 19 fail** (16 by the
noisy check, 3 by the impossible-fit check). The earlier draft-16 run gave 8,495 / 1,455 / 16;
noisy flags rose from 53 at 16 to 73 at 12 (20 more tumours, mostly pass to warning). The noisy
check's statuses in the frozen run are 9,893 pass, 57 warning, 16 fail.

### By cancer type

| Cancer type | Tumours | Impossible fit | Noisy (flagged / failed) | Doubling ambiguity | Near-normal |
|---|---|---|---|---|---|
| ACC | 89 | 0 (0.0%) | 0 (0.0%) / 0 | 25 (28.1%) | 3 (3.4%) |
| BLCA | 380 | 0 (0.0%) | 2 (0.5%) / 1 | 15 (3.9%) | 16 (4.2%) |
| BRCA | 1026 | 1 (0.1%) | 9 (0.9%) / 3 | 74 (7.2%) | 14 (1.4%) |
| CESC | 292 | 0 (0.0%) | 0 (0.0%) / 0 | 29 (9.9%) | 6 (2.1%) |
| CHOL | 35 | 0 (0.0%) | 0 (0.0%) / 0 | 0 (0.0%) | 1 (2.9%) |
| COAD | 418 | 0 (0.0%) | 5 (1.2%) / 3 | 27 (6.5%) | 37 (8.9%) |
| DLBC | 44 | 0 (0.0%) | 0 (0.0%) / 0 | 6 (13.6%) | 2 (4.5%) |
| ESCA | 178 | 0 (0.0%) | 3 (1.7%) / 0 | 7 (3.9%) | 4 (2.2%) |
| GBM | 501 | 1 (0.2%) | 0 (0.0%) / 0 | 68 (13.6%) | 2 (0.4%) |
| HNSC | 493 | 0 (0.0%) | 1 (0.2%) / 0 | 34 (6.9%) | 6 (1.2%) |
| KICH | 65 | 0 (0.0%) | 0 (0.0%) / 0 | 18 (27.7%) | 4 (6.2%) |
| KIRC | 506 | 0 (0.0%) | 0 (0.0%) / 0 | 53 (10.5%) | 14 (2.8%) |
| KIRP | 262 | 0 (0.0%) | 0 (0.0%) / 0 | 27 (10.3%) | 8 (3.1%) |
| LAML | 123 | 1 (0.8%) | 0 (0.0%) / 0 | 10 (8.1%) | 70 (56.9%) |
| LGG | 484 | 0 (0.0%) | 0 (0.0%) / 0 | 59 (12.2%) | 26 (5.4%) |
| LIHC | 355 | 0 (0.0%) | 2 (0.6%) / 0 | 22 (6.2%) | 8 (2.3%) |
| LUAD | 487 | 0 (0.0%) | 3 (0.6%) / 0 | 25 (5.1%) | 6 (1.2%) |
| LUSC | 477 | 0 (0.0%) | 4 (0.8%) / 0 | 21 (4.4%) | 7 (1.5%) |
| MESO | 84 | 0 (0.0%) | 1 (1.2%) / 0 | 6 (7.1%) | 2 (2.4%) |
| OV | 556 | 0 (0.0%) | 2 (0.4%) / 0 | 18 (3.2%) | 3 (0.5%) |
| PAAD | 131 | 0 (0.0%) | 1 (0.8%) / 0 | 9 (6.9%) | 7 (5.3%) |
| PCPG | 167 | 0 (0.0%) | 12 (7.2%) / 6 | 13 (7.8%) | 5 (3.0%) |
| PRAD | 434 | 0 (0.0%) | 11 (2.5%) / 0 | 39 (9.0%) | 71 (16.4%) |
| READ | 153 | 0 (0.0%) | 5 (3.3%) / 3 | 7 (4.6%) | 3 (2.0%) |
| SARC | 243 | 0 (0.0%) | 1 (0.4%) / 0 | 12 (4.9%) | 17 (7.0%) |
| SKCM | 446 | 0 (0.0%) | 1 (0.2%) / 0 | 17 (3.8%) | 8 (1.8%) |
| STAD | 438 | 0 (0.0%) | 9 (2.1%) / 0 | 37 (8.4%) | 15 (3.4%) |
| TGCT | 146 | 0 (0.0%) | 0 (0.0%) / 0 | 3 (2.1%) | 1 (0.7%) |
| THCA | 264 | 0 (0.0%) | 0 (0.0%) / 0 | 7 (2.7%) | 196 (74.2%) |
| THYM | 77 | 0 (0.0%) | 0 (0.0%) / 0 | 8 (10.4%) | 44 (57.1%) |
| UCEC | 480 | 0 (0.0%) | 1 (0.2%) / 0 | 27 (5.6%) | 80 (16.7%) |
| UCS | 55 | 0 (0.0%) | 0 (0.0%) / 0 | 0 (0.0%) | 1 (1.8%) |
| UVM | 77 | 0 (0.0%) | 0 (0.0%) / 0 | 2 (2.6%) | 8 (10.4%) |
| **All** | 9966 | 3 (0.0%) | 73 (0.7%) / 16 | 725 (7.3%) | 695 (7.0%) |

Noisy flags are highest in pheochromocytoma/paraganglioma (PCPG, 7.2%) and rectal (READ, 3.3%)
cancers, then prostate (2.5%), stomach (2.1%) and oesophageal (1.7%). The PCPG and READ figures
include several of the very high-count tumours. Not investigated; reported only.

## Reported only, not done

- **Steele 2022 exclusion list:** not obtained (publisher blocks), so the overlap with the
  flagged tumours is not reported.
- **Focal-region F1 of flagged tumours:** not done. It needs the per-tumour region-matching
  tables from `region_failure_causes.py`, which is a separate piece of work. It is a sanity
  check only and does not affect the thresholds.

## How to reproduce

`pixi run python -m scripts.validation.qc_calibration` (run as a module; it took tens of
minutes). One tumour at a time. The figures above were first computed from the draft-16 run's
stored counts and total HD; the script was then **re-run on 2026-11-12 with the approved registry
(`hd_count` 12)** and every figure in this document matches that frozen run: 73 noisy flags
(0.73%), 16 noisy fails, 19 fails overall, and all five colorectal outliers fail.

The summary JSON has two flag-rate tables by cut-off. `noisy_flag_rate_at_cutoff` is the count
rule only (65 at 12, 0.65%). `noisy_combined_flag_rate_at_cutoff` is the whole noisy check, the
count rule or total HD over 25 Mb (73 at 12, 0.73%); it is the figure quoted in the text and in
the "Count or 25 Mb rule" column of the calibration table.
