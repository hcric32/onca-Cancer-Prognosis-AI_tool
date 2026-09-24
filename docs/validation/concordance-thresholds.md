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

### 2026-09-24 — Onca 0.1.0

Reference: `ascat_tcga_hg19`, penalty70-hg19, 10,674 cases (`manifest.json` `built_at`
2026-09-23T22:25:14+00:00).

**Drews et al. 2022 published TCGA activities — source and provenance**
(per controller note `task-11-drews-source.md`; the Nature supplementary page is login-walled,
so the authors' own GitHub repository was used instead):

- Source URL: `https://raw.githubusercontent.com/markowetzlab/Drews2022_CIN_Compendium/main/Section%2010%20Supplementary%20figures/input/Signature_Compendium_v5_Cosine-0.74_Activities_THRESH95_NAMESAPRIL21.rds`
- Repository: `markowetzlab/Drews2022_CIN_Compendium`, branch `main`. Licence: NOASSERTION —
  used for validation only, never redistributed or committed.
- Downloaded file: `drews2022_raw.rds`, 493,242 bytes,
  sha256 `13a7d7e8758e3250cf5b556723cac2221a779678f76e572f6e30eb0afa79c329`
  (matches the size recorded in the controller note).
- Converted with R (`readRDS` → 6,335 × 17 numeric matrix, rownames = TCGA sample barcodes
  12–14 characters, colnames `CX1`..`CX17`, no `NA`s). `case` = first 12 characters of the
  row name. All 6,335 truncated barcodes were already unique (0 duplicates dropped).
- Written to `~/onca-data/validation/drews2022_tcga_activities.tsv` (not committed; data
  directory only), 6,335 data rows,
  sha256 `6f21f4f65dc3dfe129b67bbd48dbfb0e916f0a31a137e1c4973799a534ed27ad`.

**Test run** — `pixi run pytest -m reference -v -s`:

| Test | Metric | Threshold | Result |
|---|---|---|---|
| `test_wgd_agreement` | agreement = 0.996 over 10,674 cases | ≥ 0.90 | **PASS** |
| `test_ploidy_concordance` | Pearson r = 0.999; median \|diff\| = 0.042 over 10,674 cases | r ≥ 0.95, MAD ≤ 0.10 | **PASS** |
| `test_cin_signatures_match_published` | median Spearman ρ = nan over 5,819 shared cases, 17 signatures | ≥ 0.80 | **FAIL** |

**Investigation of the CIN signature failure** (pre-registered threshold not changed):

Per-signature Spearman ρ (5,114 cases with values for all 17 signatures on both sides,
after pairwise `dropna`):

| Sig | ρ | Sig | ρ | Sig | ρ |
|---|---|---|---|---|---|
| CX1 | 0.929 | CX7 | **NaN** (constant 0) | CX13 | 0.897 |
| CX2 | 0.840 | CX8 | 0.814 | CX14 | **NaN** (constant 0) |
| CX3 | 0.869 | CX9 | 0.725 | CX15 | 0.036 |
| CX4 | 0.832 | CX10 | 0.693 | CX16 | 0.581 |
| CX5 | 0.840 | CX11 | 0.604 | CX17 | 0.444 |
| CX6 | 0.764 | CX12 | 0.413 | | |

Cause: `cin_signatures.CX7` and `cin_signatures.CX14` are **exactly, deterministically zero
for every one of the 10,674 built reference cases** — `nunique == 1`, `std == 0.0` in the
full parquet. `scipy.stats.spearmanr` returns NaN for a constant input array
(`ConstantInputWarning`), which propagates through `np.median` to NaN, failing the assertion.
Drews's own published data shows substantial variance for these exact two signatures
(1,868–3,581 unique values over the shared cases), so this is not a general dataset
mismatch — it is specific to CX7 and CX14 in Onca's own output.

Probed directly with R (`CINSignatureQuantification` 1.2.0) on a 200-sample batch built the
same way as `reference/build.py`'s `CIN_BATCH`: `getActivities(quant, type="raw")` — i.e.
*before* any normalisation or thresholding — already shows CX7 and CX14 as exactly zero for
every sample. So the zeroing happens at feature/activity computation, not at the
threshold-correction step (`Drews2022_TCGA_Signature_Thresholds` is a fixed, pre-trained
17-vector shipped with the package, not batch-computed, so batch size is not implicated).
`quantifyCNSignatures` itself emits: *"segVal appears to be rounded, copy number signatures
were defined on unrounded absolute copy numbers, use caution when interpreting and comparing
between rounded and unrounded inputs."* Onca's ASCAT parser
(`src/onca/ingest/formats.py`) builds `total_cn` as `nMajor + nMinor` from ASCAT's
already-integer allele-specific segment calls, so every `segVal` fed to
`cin_signatures_drews.R` is an integer — triggering this exact warning. The most likely
explanation is that CX7 and CX14 are the two signatures whose defining copy-number features
depend on sub-integer resolution that Onca's ASCAT-integer `segVal` cannot supply, so their
activity is identically suppressed; further confirmation would require inspecting the
package's internal feature formulas for CX7/CX14 or trying an unrounded/continuous copy
number input.

Separately, even **excluding** the two collapsed signatures, the median ρ over the
remaining 15 signatures is **0.764** — below the pre-registered 0.80 threshold. So the
failure is not solely a CX7/CX14 artifact: overall CIN-signature concordance with the
published Drews activities is short of the pre-registered bar.

**Verdict: FAIL** (test_cin_signatures_match_published). Threshold not changed.

**Next action:** (1) determine whether CX7/CX14's defining features in
`CINSignatureQuantification` require unrounded/continuous absolute copy number and, if so,
whether an alternative ASCAT output (e.g. an unrounded copy-number/log2-ratio file) is
available to feed instead of the rounded `nMajor + nMinor` segments; (2) check whether the
package version (1.2.0) used here matches the package version Drews et al. used to produce
the published TCGA activities, since a signature-definition or feature-formula update
between versions could also explain the broader ~0.76 median shortfall; (3) re-run this
pre-registered test (unchanged thresholds) once a fix is attempted, and record the new
result as a new dated entry below rather than editing this one.
