# Comparison validation: pre-registered TCGA tumour pairs

Date: 2026-10-14. Source: NCI Genomic Data Commons, open-access "Allele-specific Copy Number Segment" files (ASCAT2, hg38), TCGA program. Data-use terms were checked on 2026-10-14 (see the methods log).

## Selection rule

Patients with exactly two tumour samples, a primary and a metastasis or recurrence. Per stratum: projects in name order, one patient at a time from each in turn (patients in identifier order), until 6 are chosen. A sample with several files uses the file with the lowest file id. Patients with two primaries, an additional new primary, or three or more tumour samples are left out.

The rule is implemented in `src/onca/reference/gdc_pairs.py` (`select_pairs`).

## Listing

- Files listed by the GDC: 11104
- SHA-256 of the listing (JSON, sorted keys): `852d3ce20d0d1808e1c4988ff79194fe14250a5c76677d4f96bccf369801e3e6`
- Pairs chosen: 12 (6 metastasis, 6 recurrence). Both strata reached 6.

This list was fixed and committed before any pair file was downloaded or analysed. It is not to be edited after seeing results. If a stratum had fewer than 6 eligible patients, the smaller number would stand.

## Chosen pairs

| Stratum | Cancer type | Patient | Primary sample | Other sample |
|---|---|---|---|---|
| metastasis | BLCA | TCGA-DK-A1A6 | TCGA-DK-A1A6-01A | TCGA-DK-A1A6-06A |
| metastasis | BRCA | TCGA-AC-A6IX | TCGA-AC-A6IX-01A | TCGA-AC-A6IX-06A |
| metastasis | CESC | TCGA-HM-A6W2 | TCGA-HM-A6W2-01A | TCGA-HM-A6W2-06A |
| metastasis | COAD | TCGA-NH-A8F7 | TCGA-NH-A8F7-01A | TCGA-NH-A8F7-06A |
| metastasis | ESCA | TCGA-V5-A7RC | TCGA-V5-A7RC-01B | TCGA-V5-A7RC-06A |
| metastasis | HNSC | TCGA-KU-A6H7 | TCGA-KU-A6H7-01A | TCGA-KU-A6H7-06A |
| recurrence | COAD | TCGA-G4-6317 | TCGA-G4-6317-01A | TCGA-G4-6317-02A |
| recurrence | GBM | TCGA-06-0125 | TCGA-06-0125-01A | TCGA-06-0125-02A |
| recurrence | LGG | TCGA-DH-A669 | TCGA-DH-A669-01A | TCGA-DH-A669-02A |
| recurrence | LIHC | TCGA-ZS-A9CF | TCGA-ZS-A9CF-01A | TCGA-ZS-A9CF-02A |
| recurrence | LUAD | TCGA-50-5066 | TCGA-50-5066-01A | TCGA-50-5066-02A |
| recurrence | OV | TCGA-13-0791 | TCGA-13-0791-01A | TCGA-13-0791-02A |
