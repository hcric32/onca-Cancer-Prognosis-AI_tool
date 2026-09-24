# Pre-registered concordance thresholds (M1a)

Registered: 2026-09-24, before any concordance test was run.
Cohort: ASCAT v3 TCGA SNP6 release (penalty 70, hg19), all released cases.

| Check | Onca output | Ground truth | Metric | Pass threshold |
|---|---|---|---|---|
| WGD | `wgd.wgd` (Bielski 2018) | ASCAT summary `WGD` | Agreement (accuracy) | ≥ 0.90 |
| Ploidy | `ploidy.segment_weighted_ploidy` | ASCAT summary `ploidy` | Pearson r | ≥ 0.95 |
| Ploidy | same | same | Median absolute difference | ≤ 0.10 |
| CIN signatures | `cin_signatures.CX*` | Drews et al. 2022 published TCGA activities (Supplementary data) | Median per-signature Spearman ρ over shared cases | ≥ 0.80 |

Rules: thresholds are not changed after results are seen. Failures are investigated and
documented below with cause and action.

## Results log
(Append dated results here.)
