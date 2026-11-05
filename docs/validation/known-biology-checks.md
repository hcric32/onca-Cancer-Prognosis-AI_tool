# Known-biology checks (registration)

Status: **REGISTERED — approved by Harry 2026-11-05 (as drafted, no changes).** Pass marks are frozen.
Drafted 2026-11-03; registered 2026-11-05. Approval commit: _see the commit after this one_.
Registry file: `src/onca/data/known_biology_checks.json` (22 checks). This document
mirrors it; if they ever differ, the JSON is what runs.

Each check asks whether Onca, run over the TCGA tumours in its reference (ASCAT v3, SNP6,
hg19), reproduces a published TCGA copy-number finding. A pass means "Onca reproduces published
TCGA biology on TCGA tumours"; it says nothing about accuracy on any other tumour, and nothing
here implies clinical use.

## Rules

- **Pass marks are not changed after results are seen.** They come from the published values
  below, with the derivation recorded per check in the JSON `derivation` field. A pass mark is
  replaced only with a new check (new id) and the old entry kept with `superseded_by` set.
- **Strict rule:** an output is "validated" only when every registered check on it passes —
  caller concordance (`concordance-thresholds.md`) and known biology alike. A known-biology
  failure removes "validated" from an output that has it today.
- Status words are exactly *passed*, *failed*, *not checked*. A check is *not checked* when a
  cancer type has fewer than 30 cases (`min_n`), or a rank check has fewer than 4 qualifying
  types; it never counts as passed.
- Cohort overlap: every source analysed TCGA tumours, most of which are also in Onca's
  reference. These checks therefore test reproduction of published TCGA biology on largely
  the same tumours, not independent replication.

## How pass marks were set (before any run)

- **Focal gene frequency:** published value × 2/3 to × 4/3, rounded outward to 2 dp (Onca calls
  amplification and deep deletion relative to ploidy on ASCAT segments; papers used their own
  thresholds).
- **Arm frequency:** from Taylor et al. Table S2 counts: [fraction of all tumours − 0.05,
  fraction of tumours with a call + 0.05], rounded outward (both Taylor and Onca leave some arms
  uncalled).
- **WGD frequency:** published value ± 0.15 (Onca and ABSOLUTE disagree on 17% of tumours,
  recorded caller-concordance result).
- **Enrichment:** one-sided test, p < 0.001, for an event the paper reports as a top recurrent,
  highly significant feature of that cancer type.
- **Rank correlation:** Spearman ρ ≥ 0.80 when Onca's quantity matches the published one;
  ρ ≥ 0.70 when it is related but not identical, or has a recorded caller disagreement.
- Per-type values marked "computed by the Onca builder" were counted or summarised (median,
  fraction) from the paper's supplementary tables, not taken from a printed number. Where the
  paper also printed a value, the computation reproduced it (e.g. Taylor means THCA 0.87,
  GBM 8.2, UCS 17.2, TGCT 18.7, all 10.0; Drews Fig. 2 counts matched in all 561 cells).

## Checks

| Id | Output | Statement | Feature (event) | Pass mark | Source |
|---|---|---|---|---|---|
| `gbm_cdkn2a_deep_deletion` | `gene_cn` | CDKN2A deep deletion is common in glioblastoma (GBM) | `gene_cn.state.CDKN2A` (= -2) | rate in GBM within 0.36–0.74 | Cancer Genome Atlas Research Network 2008, Nature, doi 10.1038/nature07385 — Results text (RB pathway paragraph) and Fig. 5c; Fig. 5 maps homozygous deletions and focal amplifications: deletion of the CDKN2A/CDKN2B locus in 55% (CDKN2A) and 53% (CDKN2B) |
| `gbm_egfr_amplification` | `gene_cn` | EGFR amplification is common in glioblastoma (GBM) | `gene_cn.state.EGFR` (= 2) | rate in GBM within 0.27–0.56 | Cancer Genome Atlas Research Network 2008, Nature, doi 10.1038/nature07385 — Results text, 'Prevalence of EGFR family activation': focal EGFR amplification in 38 of 91 sequenced GBMs (22 without and 16 with an EGFR point mutation) = 41.8% |
| `ov_ccne1_amp_enriched` | `gene_cn` | CCNE1 amplification is more common in high-grade serous ovarian cancer (OV) than in other cancer types | `gene_cn.state.CCNE1` (= 2) | OV > all other types, one-sided Fisher p < 0.001 | Cancer Genome Atlas Research Network 2011, Nature, doi 10.1038/nature10166 — Results text, copy-number section ('most common focal amplifications'), Fig. 1c, Table S5.2: CCNE1, MYC and MECOM each highly amplified in more than 20% of tumours |
| `brca_erbb2_amp_enriched` | `gene_cn` | ERBB2 amplification is more common in breast cancer (BRCA) than in other cancer types | `gene_cn.state.ERBB2` (= 2) | BRCA > all other types, one-sided Fisher p < 0.001 | Cancer Genome Atlas Network 2012, Nature, doi 10.1038/nature11412 — Table 1 (copy number row, HER2-enriched column) and Results text: 17q12 focal ERBB2 amplification in 71% of HER2-enriched tumours; HER2-enriched subtype has 'frequent HER2/ERBB2 amplification (80%)' |
| `region_egfr_amp_gbm` | `gene_cn` | A focal amplified region containing EGFR is more common in glioblastoma (GBM) than in other cancer types | `regions.amplification.EGFR` (region present) | GBM > all other types, one-sided Fisher p < 0.001 | Zack TI et al. 2013, Nature Genetics, doi 10.1038/ng.2760 — Supplementary Table 3 (MOESM72), sheet amp_genes.annotated.GBM: peak 1: GBM amplification peak 1 at 7p11.2 containing EGFR, q = 0 |
| `region_cdkn2a_del_gbm` | `gene_cn` | A focal deep-deleted region containing CDKN2A is more common in glioblastoma (GBM) than in other cancer types | `regions.deep_deletion.CDKN2A` (region present) | GBM > all other types, one-sided Fisher p < 0.001 | Zack TI et al. 2013, Nature Genetics, doi 10.1038/ng.2760 — Supplementary Table 3 (MOESM72), sheet del_genes.annotated.GBM: peak 1: GBM deletion peak 1 at 9p21.3 containing CDKN2A, q = 0 |
| `region_erbb2_amp_brca` | `gene_cn` | A focal amplified region containing ERBB2 is more common in breast cancer (BRCA) than in other cancer types | `regions.amplification.ERBB2` (region present) | BRCA > all other types, one-sided Fisher p < 0.001 | Zack TI et al. 2013, Nature Genetics, doi 10.1038/ng.2760 — Supplementary Table 3 (MOESM72), sheet amp_genes.annotated.BRCA: peak 2: BRCA amplification peak 2 at 17q12 containing ERBB2, q = 3.98e-106 |
| `region_ccne1_amp_ov` | `gene_cn` | A focal amplified region containing CCNE1 is more common in ovarian cancer (OV) than in other cancer types | `regions.amplification.CCNE1` (region present) | OV > all other types, one-sided Fisher p < 0.001 | Zack TI et al. 2013, Nature Genetics, doi 10.1038/ng.2760 — Supplementary Table 3 (MOESM72), sheet amp_genes.annotated.OV: peak 3: OV amplification peak 3 at 19q12 containing CCNE1, q = 2.49e-84 |
| `kirc_3p_loss` | `aneuploidy` | Loss of chromosome arm 3p is very common in clear cell renal carcinoma (KIRC) | `aneuploidy.arm_call.3p` (= -1) | rate in KIRC within 0.63–0.91 | Taylor AM et al. 2018, Cancer Cell, doi 10.1016/j.ccell.2018.03.007 — Table S2 (per-tumour arm calls), column 3p, Type = KIRC; counted by the Onca builder: 3p loss in 329 of 483 KIRC tumours (0.681); 329 of 383 with a call (0.859) |
| `lusc_3q_gain` | `aneuploidy` | Gain of chromosome arm 3q is common in lung squamous cell carcinoma (LUSC) | `aneuploidy.arm_call.3q` (= 1) | rate in LUSC within 0.55–0.88 | Taylor AM et al. 2018, Cancer Cell, doi 10.1016/j.ccell.2018.03.007 — Table S2 (per-tumour arm calls), column 3q, Type = LUSC; counted by the Onca builder: 3q gain in 290 of 482 LUSC tumours (0.602); 290 of 350 with a call (0.829) |
| `gbm_10q_loss` | `aneuploidy` | Loss of chromosome arm 10q is very common in glioblastoma (GBM) | `aneuploidy.arm_call.10q` (= -1) | rate in GBM within 0.78–0.93 | Taylor AM et al. 2018, Cancer Cell, doi 10.1016/j.ccell.2018.03.007 — Table S2 (per-tumour arm calls), column 10q, Type = GBM; counted by the Onca builder: 10q loss in 476 of 569 GBM tumours (0.837); 476 of 544 with a call (0.875) |
| `coad_20q_gain` | `aneuploidy` | Gain of chromosome arm 20q is common in colon adenocarcinoma (COAD) | `aneuploidy.arm_call.20q` (= 1) | rate in COAD within 0.62–0.75 | Taylor AM et al. 2018, Cancer Cell, doi 10.1016/j.ccell.2018.03.007 — Table S2 (per-tumour arm calls), column 20q, Type = COAD; counted by the Onca builder: 20q gain in 294 of 433 COAD tumours (0.679); 294 of 426 with a call (0.690) |
| `lusc_vs_luad_3p_loss` | `aneuploidy` | Loss of chromosome arm 3p is more common in lung squamous cell carcinoma (LUSC) than in lung adenocarcinoma (LUAD) | `aneuploidy.arm_call.3p` (= -1) | LUSC > LUAD, one-sided Fisher p < 0.001 | Taylor AM et al. 2018, Cancer Cell, doi 10.1016/j.ccell.2018.03.007 — Results text, 'Cancer-type-specific patterns of chromosome arm-level aneuploidies', and Fig. 4B: 3p deleted in almost 80% of LUSC; in LUAD less than half of tumours had 3p loss |
| `aneuploidy_score_by_type` | `aneuploidy` | Cancer types rank by aneuploidy score as published, from thyroid cancer (fewest arm changes) to testicular germ cell and uterine carcinosarcoma (most) | `aneuploidy.score` (value) | Spearman ρ ≥ 0.80 over 33 types (n ≥ 30 each) | Taylor AM et al. 2018, Cancer Cell, doi 10.1016/j.ccell.2018.03.007 — Table S2, AneuploidyScore(AS) by Type; per-type medians computed by the Onca builder. Text reports means, e.g. THCA 0.87, GBM 8.2, UCS 17.2, TGCT 18.7, all 10.0 (reproduced exactly from Table S2): per-type median aneuploidy score, 33 types (see expected_per_type) |
| `ploidy_by_type` | `ploidy` | Cancer types rank by median tumour ploidy as published | `ploidy.ploidy` (value) | Spearman ρ ≥ 0.80 over 33 types (n ≥ 30 each) | Drews RM et al. 2022, Nature, doi 10.1038/s41586-022-04789-9 — Source Data Extended Data Fig. 1 (MOESM9), sheet 'Panel d', column ploidy by cancer_type; per-type medians computed by the Onca builder: per-type median ploidy, 33 types, 7,880 tumours (see expected_per_type) |
| `wgd_rate_by_type` | `wgd` | Cancer types rank by how often whole-genome doubling occurs, as published | `wgd.wgd` (= 1) | Spearman ρ ≥ 0.70 over 33 types (n ≥ 30 each) | Taylor AM et al. 2018, Cancer Cell, doi 10.1016/j.ccell.2018.03.007 — Table S2, Genome_doublings (ABSOLUTE) by Type; per-type fraction with >= 1 doubling computed by the Onca builder: per-type WGD fraction, 33 types, e.g. TGCT 0.955, UCS 0.839, THCA 0.025 (see expected_per_type); pan-cancer 0.354 |
| `ov_wgd_frequency` | `wgd` | About half of ovarian cancers (OV) have a whole-genome doubling | `wgd.wgd` (= 1) | rate in OV within 0.38–0.69 | Zack TI et al. 2013, Nature Genetics, doi 10.1038/ng.2760 — Supplementary Table 1 (MOESM70), row Ovarian, genome doubled: 245 of 459 tumours with a purity/ploidy call (0.534) |
| `major_cn_fraction_by_type` | `wgd.fraction_major_cn_ge_2` | Cancer types with more whole-genome doubling have more of the genome at two or more copies of the major allele | `wgd.fraction_major_cn_ge_2` (value) | Spearman ρ ≥ 0.70 over 10 types (n ≥ 30 each) | Zack TI et al. 2013, Nature Genetics, doi 10.1038/ng.2760 — Supplementary Table 1 (MOESM70), genome doubled fraction by disease: WGD fraction: Bladder 0.622, Breast 0.454, Colorectal 0.431, GBM 0.107, Head and neck 0.430, Kidney clear cell 0.201, Lung adeno 0.586, Lung squamous 0.640, Ovarian 0.534, Endometrial 0.271 (AML not analysed) |
| `fga_by_type` | `ploidy.fraction_genome_altered` | Cancer types rank by the fraction of the genome altered by copy number, as published | `ploidy.fraction_genome_altered` (value) | Spearman ρ ≥ 0.80 over 33 types (n ≥ 30 each) | Thorsson V et al. 2018, Immunity, doi 10.1016/j.immuni.2018.03.023 — Table S1 (PanImmune feature matrix), column 'Fraction Altered' by 'TCGA Study'; per-type medians computed by the Onca builder. STAR Methods define it as the fraction of bases deviating from baseline ploidy (log2 copy ratio above 0.1 or below -0.1): per-type median fraction altered, 33 types (see expected_per_type) |
| `wgii_by_type` | `wgii` | Cancer types with more of the genome altered by copy number have a higher weighted genome instability index | `wgii.wgii` (value) | Spearman ρ ≥ 0.70 over 33 types (n ≥ 30 each) | Thorsson V et al. 2018, Immunity, doi 10.1016/j.immuni.2018.03.023 — Table S1, column 'Fraction Altered' by 'TCGA Study'; per-type medians computed by the Onca builder: per-type median fraction altered, 33 types (see expected_per_type) |
| `kich_loh_enriched` | `loh` | Chromophobe renal carcinoma (KICH) shows more loss of heterozygosity than other cancer types | `loh.loh_fraction` (value) | KICH > all other types, one-sided Mann-Whitney p < 0.001 | Davis CF et al. 2014, Cancer Cell, doi 10.1016/j.ccr.2014.07.014 — Results text, copy-number section, and Fig. 1A: loss of one copy of the entire chromosome, for most or all of chromosomes 1, 2, 6, 10, 13 and 17, in the majority of cases (86%) |
| `cin_cx3_by_type` | `cin_signatures` | Cancer types rank by how often the impaired homologous recombination signature CX3 is active, as published, with ovarian and lung squamous cancers among the highest | `cin_signatures.CX3` (≥ 1e-09) | Spearman ρ ≥ 0.80 over 33 types (n ≥ 30 each) | Drews RM et al. 2022, Nature, doi 10.1038/s41586-022-04789-9 — Fig. 2 heatmap, Source Data Fig. 2 (MOESM6, columns N and Prop); detectable-CIN counts per type from Source Data Extended Data Fig. 1 (MOESM9, 'Panel d', dCIN): per-type share of detectable-CIN tumours with CX3 activity above zero = N / dCIN count, e.g. OV 529/545 = 0.971, LUSC 295/302 = 0.977, KIRC 42/167 = 0.251 (see expected_per_type) |

## Status keys without a check

None: every status key has at least one check (`gene_cn`, `aneuploidy`, `ploidy`, `wgd`,
`wgii`, `loh`, `cin_signatures`, `ploidy.fraction_genome_altered`,
`wgd.fraction_major_cn_ge_2`). The per-signature reference keys `cin_signatures.CX1`…`CX17`
(percentiles built from whole-number input) have no check; no published reference covers them.

## Results log
(Append dated results here.)
