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

### 2026-09-24 — Onca 0.1.0, final-review fix wave (code at commit 3f596b1)

Re-run after the M1a final-review fixes. Thresholds unchanged. Changes relevant to this run:
the reference now keeps only ASCAT `QC == "Pass"` cases (708 "Likely normal" cases dropped);
the CIN quiet-sample criterion counts chr1–22 and X with |total_cn − 2| ≥ 0.5 (no rounding);
the concordance test now prints per-signature ρ and reports constant signatures explicitly
(excluded from the median, but a signature constant in Onca's output while the published
values vary fails the test).

Reference: `ascat_tcga_hg19`, penalty70-hg19, rebuilt with `pixi run onca reference build`
(run time not recorded). `manifest.json`:

```json
{
  "cohort": "ascat_v3_tcga_snp6",
  "version": "penalty70-hg19",
  "onca_version": "0.1.0",
  "built_at": "2026-09-24T02:44:38+00:00",
  "sources": {
    "summary.tsv": "4e0cc0c8948dc70b41c6301badc581d1829fa23aa11e7c3803295c862a126d4b",
    "segments.tar.gz": "49ac0584423a16d246a597fab6db7e62e0a424a399ab0b555d8274df4d500c47"
  },
  "n_cases": 9966,
  "qc_filter": "Pass",
  "n_dropped_qc": 708
}
```

9,966 cases (all QC-Pass cases; none skipped for missing or invalid segments); 7,112 cases with
CIN activities (22 excluded by the package as quiet after smoothing). Published Drews
activities: same file as the previous entry (sha256 `6f21f4f6…d27ad`). None of the published
cases is a "Likely normal" case, so the CIN comparison set is unchanged.

**Test run** — `pixi run pytest -m reference -v -s`:

| Test | Metric | Threshold | Result |
|---|---|---|---|
| `test_wgd_agreement` | agreement = 0.996 over 9,966 cases | ≥ 0.90 | **PASS** |
| `test_ploidy_concordance` | Pearson r = 0.999; median \|diff\| = 0.043 over 9,966 cases | r ≥ 0.95, MAD ≤ 0.10 | **PASS** |
| `test_cin_signatures_match_published` | median Spearman ρ = 0.764 over 15 correlatable signatures (5,819 shared cases; 5,114 with values on both sides); CX7 and CX14 constant (0) in Onca's output only | ≥ 0.80, and no signature constant in Onca's output | **FAIL** |

Per-signature Spearman ρ (n = 5,114 each):

| Sig | ρ | Sig | ρ | Sig | ρ |
|---|---|---|---|---|---|
| CX1 | 0.929 | CX7 | constant — cannot correlate | CX13 | 0.897 |
| CX2 | 0.840 | CX8 | 0.814 | CX14 | constant — cannot correlate |
| CX3 | 0.869 | CX9 | 0.725 | CX15 | 0.036 |
| CX4 | 0.832 | CX10 | 0.693 | CX16 | 0.581 |
| CX5 | 0.840 | CX11 | 0.604 | CX17 | 0.444 |
| CX6 | 0.764 | CX12 | 0.413 | | |

**Verdict:** WGD PASS, ploidy PASS, CIN signatures **FAIL** (unchanged from the previous
entry; cause and next actions as recorded there). Onca therefore presents CIN signatures as
*not yet validated*: every CIN result carries the `method_not_validated` QC flag and a caveat in
its summary, CIN percentile comparisons are marked `validated: false` (and "(unvalidated)" in
the CLI), and comparisons against zero-variance reference distributions (CX7, CX14, and any
signature constant within one cancer type) are omitted.

**Note on what the WGD and ploidy checks show.** Onca's WGD call and segment-weighted ploidy
are computed from ASCAT's own segments, and they are compared with ASCAT's own summary `WGD`
and `ploidy`. The agreement is therefore partly circular: it verifies that Onca implements the
Bielski criterion and the length-weighted ploidy correctly on ASCAT output, not that the
methods are accurate against an independent ground truth. Independent validation (e.g. against
another caller or orthogonal WGD calls) remains future work.

## M1a+ pre-registered thresholds (registered 2026-09-25, before any run)

Registered 2026-09-25, before any M1a+ concordance test was run. Thresholds copied verbatim
from the M1a+ design spec §6 (`docs/superpowers/specs/2026-09-24-onca-m1a-plus-design.md`).
The M1a thresholds above and every earlier log entry are unchanged; the independent WGD and
ploidy checks below are added alongside the M1a ASCAT checks.

**Independent validation (different caller and segmentation).** Source: TCGA PanCanAtlas
aneuploidy publication page (<https://gdc.cancer.gov/about-data/publications/pancan-aneuploidy>):
`PANCAN_ArmCallsAndAneuploidyScore_092817.txt` (Taylor 2018),
`TCGA_mastercalls.abs_tables_JSedit.fixed.txt` (ABSOLUTE purity, ploidy and genome doublings),
`all_thresholded.by_genes_whitelisted.tsv` (GISTIC2 thresholded −2…+2).

| Check | Onca | Ground truth | Pass threshold |
|---|---|---|---|
| Aneuploidy score | `aneuploidy.score` | Taylor Aneuploidy Score | Spearman ρ ≥ 0.80 **and** median \|diff\| ≤ 3 arms |
| Arm calls | per-arm gain/neutral/loss | Taylor arm calls (both called) | agreement ≥ 0.85 **and** Cohen's κ ≥ 0.70 |
| WGD (independent) | `wgd.wgd` | ABSOLUTE genome doublings ≥ 1 | agreement ≥ 0.85 |
| Ploidy (independent) | `ploidy.segment_weighted_ploidy` | ABSOLUTE ploidy | Pearson r ≥ 0.85 |
| Gene amplification | `gene_cn` amplification | GISTIC = +2 (panel genes) | Cohen's κ ≥ 0.50 |
| Gene deep deletion | `gene_cn` deep deletion | GISTIC = −2 (panel genes) | Cohen's κ ≥ 0.40 |

**Implementation checks (same ASCAT segments; these test the code, not the method):**

| Check | Pass threshold |
|---|---|
| LOH fraction vs ASCAT `LOH` | Pearson ≥ 0.95 **and** median \|diff\| ≤ 0.02 |
| Homozygous-deletion fraction vs ASCAT `homdel_fraction` | Pearson ≥ 0.95 |
| wGII vs ASCAT `GI` | Pearson ≥ 0.90 |

**Rules.**

- **Join:** cases are joined on the 12-character TCGA patient barcode, using primary tumours
  (sample type `01`) only — on the Onca side, the ASCAT `barcodeTumour` sample type; on the
  PanCanAtlas side, the Taylor `Sample`, ABSOLUTE `array` and GISTIC column barcodes (first
  primary sample per patient). ABSOLUTE rows are restricted to `call status == "called"`.
- **Arm calls:** agreement and Cohen's κ (3-class: gain / neutral / loss) are computed over the
  (case, arm) pairs called by **both** Onca and Taylor (Onca "not called" and Taylor blank are
  excluded).
- **Gene calls:** κ is computed over the (case, panel gene) pairs present in **both** Onca's
  `gene_cn` output (genes `not_covered` or `not_assessed` are absent) and the GISTIC table.
  Amplification is binary: Onca `amplification` vs GISTIC = +2. Deep deletion is binary: Onca
  `deep_deletion` vs GISTIC = −2.
- **WGD:** agreement between Onca `wgd.wgd` and ABSOLUTE `Genome doublings ≥ 1`.
- **Panel selection / validation overlap (disclosure):** the gene panel (v1) was *selected*
  using TCGA GISTIC2 recurrence frequencies from the same `all_thresholded.by_genes_whitelisted.tsv`
  file used here to *validate* per-tumour gene calls. Selection uses cohort-level frequencies
  and does not bias the per-tumour call agreement, but the overlap is stated here.
- Thresholds are never changed after results are seen. Failures are investigated and
  documented as new dated log entries. A failure leads to `validated: false` for the affected
  features.

### 2026-09-25 — Onca 0.1.0, M1a+ pre-registered validation (code at commit 03a1150; thresholds registered in 8e97151)

First run of the M1a+ checks, made after the pre-registration commit `8e97151`. Thresholds
unchanged. Tests: `tests/concordance/test_pancanatlas_concordance.py` (new) and
`tests/concordance/test_ascat_concordance.py` (M1a, re-run unchanged), via
`pixi run pytest -m reference -v -s`.

Reference: `ascat_tcga_hg19`, penalty70-hg19, rebuilt at `03a1150` with the M1a+ tools
(`manifest.json` `built_at` 2026-09-24T20:44:08+00:00; 9,966 QC-Pass cases; source checksums as
in the previous entry). PanCanAtlas files from `onca validation fetch` in
`~/onca-data/validation/pancanatlas/` (checksum-pinned in `onca.reference.sources`). Gene panel
v1 (598 genes present in both Onca output and GISTIC).

Join: independent checks use the 9,497 primary-tumour (`01`) reference cases, joined on the
patient barcode. Implementation checks (same ASCAT segments) use all 9,966 reference cases, as
the M1a ASCAT checks do.

| Check | Metric | n | Threshold | Result |
|---|---|---|---|---|
| Aneuploidy score vs Taylor | Spearman ρ = 0.910; median \|diff\| = 1.00 | 9,079 cases | ρ ≥ 0.80, ≤ 3 arms | **PASS** |
| Arm calls vs Taylor | agreement = 0.926; κ = 0.845 | 299,167 (case, arm) pairs, 9,079 cases | ≥ 0.85, κ ≥ 0.70 | **PASS** |
| WGD vs ABSOLUTE doublings ≥ 1 | agreement = 0.826 | 8,500 cases | ≥ 0.85 | **FAIL** |
| Ploidy vs ABSOLUTE | Pearson r = 0.504 | 8,500 cases | ≥ 0.85 | **FAIL** |
| Gene amplification vs GISTIC +2 | κ = 0.531 (Onca 72,266 amp; GISTIC 64,325) | 5,265,509 (case, gene) pairs, 9,140 cases | κ ≥ 0.50 | **PASS** |
| Gene deep deletion vs GISTIC −2 | κ = 0.291 (Onca 5,835; GISTIC 27,067) | 5,265,509 pairs | κ ≥ 0.40 | **FAIL** |
| LOH fraction vs ASCAT `LOH` | Pearson r = 1.000; median \|diff\| = 0.0000 | 9,966 cases | r ≥ 0.95, ≤ 0.02 | **PASS** |
| Homdel fraction vs ASCAT `homdel_fraction` | Pearson r = 0.952 | 9,966 cases | r ≥ 0.95 | **PASS** |
| wGII vs ASCAT `GI` | Pearson r = 0.885 | 9,966 cases | r ≥ 0.90 | **FAIL** |
| (M1a) WGD vs ASCAT | agreement = 0.996 | 9,966 | ≥ 0.90 | PASS |
| (M1a) Ploidy vs ASCAT | r = 0.999; median \|diff\| = 0.043 | 9,966 | r ≥ 0.95, ≤ 0.10 | PASS |
| (M1a) CIN signatures vs Drews | median ρ = 0.764; CX7, CX14 constant | 5,114 | ≥ 0.80 | FAIL (unchanged) |

**Investigation of failures** (scratch analysis, not committed; no threshold changed).

- **Ploidy vs ABSOLUTE (r = 0.504) and WGD vs ABSOLUTE (0.826).** The disagreement is between
  the two *callers*, not in Onca's computation. ASCAT's own summary ploidy correlates with
  ABSOLUTE ploidy at r = 0.502 over the same 8,500 cases (Onca: 0.504), and Onca still matches
  ASCAT at r = 0.999 / WGD agreement 0.996. The Onca/ABSOLUTE ploidy ratio is ≈ 1 (0.85–1.15)
  for 78.2% of cases, ≈ 2 for 12.6% and ≈ 0.5 for 3.5%: ASCAT and ABSOLUTE chose different
  genome-doubling solutions (the known ploidy/purity ambiguity). Excluding the ≈ 2 / ≈ 0.5
  cases, r = 0.951 (n = 7,011); within cases whose WGD calls agree, r = 0.892 (n = 7,025). The
  WGD confusion table is Onca WGD & ABSOLUTE none 1,098; Onca none & ABSOLUTE doubled 377, i.e.
  ASCAT's segments favour doubled solutions more often than ABSOLUTE. Cause: caller solution
  choice on the ASCAT input segments; Onca's methods (Bielski WGD, length-weighted ploidy) are
  inherited from those segments. **Next action:** these methods cannot be independently
  validated on ASCAT input against ABSOLUTE; options for Harrison: (a) keep ploidy/WGD
  unvalidated with a caveat that they inherit the upstream caller's solution; (b) pre-register
  a new check on an independent orthogonal WGD source (e.g. sequencing-based calls) in a
  future entry. No threshold is changed.
- **Gene deep deletion (κ = 0.291).** GISTIC calls −2 about 4.6× as often as Onca. Onca deep
  deletions are precise (82.3% are GISTIC −2), but 73.4% of GISTIC −2 pairs are an Onca
  single-copy *loss* (−1). Purity does not explain it: κ is 0.264 / 0.289 / 0.269 / 0.330 for
  ABSOLUTE purity ≤ 0.4 / 0.4–0.6 / 0.6–0.8 / > 0.8. Ploidy does: κ = 0.338 when ABSOLUTE
  ploidy < 2.5 vs 0.228 when ≥ 2.5, where 81.3% of GISTIC −2 are Onca losses. GISTIC's −2 is a
  sample-relative log-ratio threshold that, without purity/ploidy correction, labels deep
  single-copy losses in high-ploidy tumours as "high-level" deletions; Onca's rule
  (`total_cn < 0.5`, i.e. homozygous loss) is stricter by definition. Canonical focal
  homozygous deletions agree well (CDKN2A κ = 0.817, CDKN2B 0.832, MTAP 0.814); agreement is
  poor in large fragile-site genes (WWOX 0.350, LRP1B 0.461). Tumour-suppressor genes only:
  κ = 0.370. Cause: a definitional mismatch between absolute homozygous deletion and GISTIC's
  relative −2. **Next action:** keep `gene_cn` unvalidated; Harrison to decide whether to
  pre-register a check against an absolute homozygous-deletion ground truth (e.g. ABSOLUTE
  allelic calls) rather than GISTIC −2. No threshold is changed.
- **wGII vs ASCAT `GI` (r = 0.885).** ASCAT's `GI` is not the Burrell wGII. On a random sample
  of 800 cases recomputed from the raw segments, `GI` is reproduced by *the fraction of the
  autosomal genome not in the modal allelic state (`mode_majA`, `mode_minA`)* (median
  |diff| = 0.0000, r = 0.934), whereas a wGII recomputed independently from the raw segments
  (per-chromosome fraction with total ≠ round(ploidy), unweighted mean) gives r = 0.884 vs
  `GI` — the same as Onca's output on that sample (0.881). The gap is concentrated in WGD
  tumours (r = 0.948 non-WGD vs 0.675 WGD), where the modal allelic state differs from
  round(ploidy). Cause: the pre-registered comparator measures a different quantity, so this
  "implementation" check cannot reach r ≥ 0.90 even for a correct wGII. **Next action:** keep
  `wgii` unvalidated; Harrison to decide whether to pre-register a new implementation check
  against an independent wGII recomputation or a published wGII set. No threshold is changed.

  **Retired 2026-11-06 (Harry).** The `wGII vs ASCAT GI` check is retired as a status check:
  "wrong yardstick: ASCAT GI is a different measure (plain fraction altered), found 2026-09-25".
  Its recorded result (r = 0.885, FAIL) stays logged and shown in `validation_status.json` as
  `wgii_vs_ascat_gi`, superseded by `wgii_burrell_absolute` (to be defined in the stage-1b
  registry). No threshold is changed.

**Verdict:** aneuploidy (score + arm calls) PASS; LOH (LOH + homdel) PASS; gene_cn FAIL
(amplification passes, deep deletion fails); wGII FAIL; independent ploidy and WGD FAIL
(M1a ASCAT checks still pass); CIN unchanged (FAIL). Proposed status:
`docs/validation/proposed_validation_status.json` (not applied; applying it is Harrison's
decision under spec §5).

### 2026-10-01 — Gene-check join correction and re-run on gene panel v1.1 (thresholds unchanged)

**Join correction (final review I2).** The 2026-09-25 gene checks joined Onca's `gene_cn`
output to the GISTIC table on the panel gene symbol only. GISTIC rows use 2015-era symbols, so
the 22 panel genes whose GISTIC row has a different symbol were silently dropped: ADGRA2, AFDN,
CCN6, CEP43, CILK1, COP1, CRLF2, EMSY, H1-4, H2AC17, H3-3A, H3C2, H3C3, MAP3K21, MRE11, NHERF1,
NSD2, P2RY8, PAK5, PRKN, TENT5C, TIGAR. The "598 genes present in both" in that entry was a join
artefact, not a property of the data: the pre-registered rule is every (case, panel gene) pair
present in **both** Onca's output and the GISTIC table, and these genes are in GISTIC. The test
(`tests/concordance/test_pancanatlas_concordance.py`, fixture `gene_pairs`) now maps panel
symbols to GISTIC rows through the panel generator's Entrez-ID matches
(`inputs.gistic_symbol_matches` in the panel meta, read by
`onca.annotation.gistic_symbol_matches()`). Thresholds are unchanged. The 2026-09-25 gene-check
numbers (κ 0.531 and 0.291 over 598 genes) are superseded by the numbers below.

**Gene panel v1.1 (owner decision 2026-10-01; final review M5).** Panel v1 took GRCh37 spans from
GENCODE v19 and GRCh38 spans from GENCODE v46 basic, so a gene's span depended on the build
(e.g. RB1 178 kb on GRCh37 vs 296 kb on GRCh38). Panel v1.1 has the same 620 genes, roles and
inclusion data; its GRCh37 spans are the GENCODE v46 lift37 basic spans of the same Ensembl gene
as each GRCh38 span (`scripts/build_gene_panel.py --from-panel v1 --version v1.1`; sources, release
and dates in `src/onca/data/gene_panel_v1.1.meta.json`). 493 of 620 GRCh37 spans changed (RB1 is
now 296 kb on both builds). 43 genes map only partially in the liftover, so their GRCh37 length
differs from GRCh38 (40 of them by less than 1%; FAS, CRLF2 and CCNB3 by more); they are listed
in the meta. GRCh38 spans are unchanged. The reference was rebuilt with panel v1.1 at commit
`91daa5e` (`manifest.json` `built_at` 2026-10-01T03:54:36+00:00; 9,966 QC-Pass cases; source
checksums as in the 2026-09-24 entry).

**Re-run** — `pixi run pytest -m reference -v -s` (corrected join). To separate the two changes,
the gene checks were also run with the corrected join against the previous reference (panel v1
spans, built at `03a1150`, kept outside the repo).

| Check | Reference | Metric | n | Threshold | Result |
|---|---|---|---|---|---|
| Gene amplification vs GISTIC +2 | panel v1 spans | κ = 0.529 (Onca 75,187 amp; GISTIC 66,714) | 5,448,517 (case, gene) pairs, 620 genes, 9,140 cases | κ ≥ 0.50 | PASS |
| Gene deep deletion vs GISTIC −2 | panel v1 spans | κ = 0.286 (Onca 5,976; GISTIC 27,924) | 5,448,517 pairs | κ ≥ 0.40 | FAIL |
| Gene amplification vs GISTIC +2 | **panel v1.1** | κ = **0.529** (Onca 75,202 amp; GISTIC 66,718) | 5,448,524 pairs, 620 genes, 9,140 cases | κ ≥ 0.50 | **PASS** |
| Gene deep deletion vs GISTIC −2 | **panel v1.1** | κ = **0.286** (Onca 5,993; GISTIC 27,925) | 5,448,524 pairs | κ ≥ 0.40 | **FAIL** |

Every other check on the panel v1.1 reference reproduced the previous entries exactly:
aneuploidy score ρ = 0.910, median |diff| 1.00 (9,079); arm calls agreement 0.926, κ 0.845
(299,167 pairs); WGD vs ABSOLUTE 0.826 (8,500); ploidy vs ABSOLUTE r = 0.504 (8,500); LOH
r = 1.000, median |diff| 0.0000; homdel r = 0.952; wGII vs GI r = 0.885 (9,966); M1a WGD vs ASCAT
0.996, ploidy r = 0.999 / median |diff| 0.043; CIN median ρ 0.764 with CX7, CX14 constant.

**Verdict:** amplification still passes (κ 0.529, 0.029 above its threshold); deep deletion still
fails. `gene_cn` stays not validated (owner decision 2026-10-01). Its status evidence now cites
this entry.

### 2026-10-01 — Investigation scripts committed; reproduction of the 2026-09-25 investigation numbers (corrections)

The 2026-09-25 failure investigations were scratch analyses whose code was lost (final review
I4). They were rewritten as committed scripts (code only, reading from `ONCA_DATA_DIR`, printing
results) and run against the reference that entry used (panel v1 spans, built at `03a1150`,
kept outside the repo) and against the current panel v1.1 reference:

- `scripts/validation/ploidy_wgd_vs_absolute.py`
- `scripts/validation/deep_deletion_vs_gistic.py` (`--legacy-symbol-join --panel-version v1`
  reproduces the 2026-09-25 join and spans)
- `scripts/validation/wgii_vs_gi.py` (`--sample N --seed S` for a random subset)

**Reproduced exactly (2026-09-25 reference and join):** ASCAT summary ploidy vs ABSOLUTE
r = 0.502 (Onca 0.504, n = 8,500); ratio ≈ 1 (0.85–1.15) 78.2% and ≈ 2 (1.70–2.30) 12.6%;
r = 0.951 (n = 7,011) and r = 0.892 within WGD-agreeing cases (n = 7,025); WGD confusion
1,098 / 377. Deep deletion: GISTIC −2 4.64× Onca; 82.3% precision; 73.4% of GISTIC −2 called
loss; κ by purity 0.264 / 0.289 / 0.269 / 0.330; κ by ploidy 0.338 / 0.228, 81.3% losses at
ploidy ≥ 2.5; CDKN2A 0.817, CDKN2B 0.832, MTAP 0.814, WWOX 0.350, LRP1B 0.461; tumour
suppressors only 0.370. wGII: on a random sample of 800 cases (seed 0) the modal-allelic-state
fraction gives r = 0.934, median |diff| 0.0000 vs `GI`, and Onca's wGII r = 0.881.

**Corrections and clarifications** (the 2026-09-25 entry is not edited):

1. *≈ 0.5 ratio class.* The band was not recorded. With ±15% bands (0.425–0.575, matching the
   other two classes) it is **3.4%** (291 cases), not 3.5%.
2. *"Excluding the ≈ 2 / ≈ 0.5 cases, r = 0.951 (n = 7,011)".* That number is reproduced by
   keeping only cases with 0.6 < Onca/ABSOLUTE ratio < 1.6, i.e. excluding every case nearer a
   doubled or halved solution, not only the ±15% classes. Excluding only the two ±15% classes
   gives r = **0.844** (n = 7,140). The conclusion (the disagreement is the callers'
   genome-doubling solution choice) is unchanged.
3. *wGII "independent recomputation r = 0.884 on 800 cases" and the WGD split
   (0.948 non-WGD / 0.675 WGD).* The original random sample's seed was not recorded, so these
   sample values cannot be reproduced. On **all 9,966 cases**: independent wGII recomputed from
   the raw segments r = **0.885**, identical to Onca's output (the implementation is reproduced);
   modal-allelic-state fraction r = **0.931**, median |diff| 0.0000; split by ASCAT WGD, Onca wGII
   r = **0.946** (non-WGD, n = 5,477) vs **0.677** (WGD, n = 4,489). On the seed-0 800-case
   sample: recomputed wGII 0.881, non-WGD 0.956, WGD 0.703. The conclusion (GI measures a
   different quantity; the gap is concentrated in WGD tumours) is unchanged.

**Raw-segment breakdown of deep-deletion misses** (new; from the same script, 2026-09-25 join):
of the 22,265 pairs GISTIC calls −2 but Onca does not, ASCAT's minimum total copy number over
the gene is 1 in 70.4% (15,667), 2 in 25.3% (5,629) and ≥ 3 in 4.4% (969); relative to
round(ASCAT ploidy) it is −1 in 8,925, −2 in 8,061, −3 in 2,949 and 0 in 1,865 pairs; 94.8% of
missed genes lie inside a single ASCAT segment; median ABSOLUTE purity 0.63; 60.1% have ASCAT
ploidy ≥ 2.5 (51.5% by ABSOLUTE ploidy). These match the final review's independent analysis.
None of the missed genes has a 0-copy ASCAT segment, so they are not homozygous deletions in the
purity-corrected absolute profile.

**Same analyses with the corrected join on panel v1.1** (current reference): deep deletion
κ 0.286; precision 81.4%; 73.5% of GISTIC −2 called loss; κ by purity 0.260 / 0.284 / 0.266 /
0.323; by ploidy 0.333 / 0.225 (81.3% losses at ≥ 2.5); CDKN2A 0.817, CDKN2B 0.832, MTAP 0.810,
PTEN 0.687, RB1 0.449, SMAD4 0.452, WWOX 0.350, LRP1B 0.461, FHIT 0.226 (Onca 395 vs GISTIC
180); tumour suppressors only 0.366; misses 23,047 with minimum CN 1 / 2 / ≥ 3 in 70.4% / 25.2%
/ 4.4%. The ploidy/WGD and wGII numbers are unchanged by the panel (they do not use it).

### 2026-10-01 — Owner decision on validation status (recorded exception to spec §5)

Decision by the project owner (Harrison), 2026-10-01, applied in
`src/onca/data/validation_status.json` (the superseded `proposed_validation_status.json` is
deleted):

| Feature | validated | Basis |
|---|---|---|
| `aneuploidy` | true | all pre-registered checks pass (2026-09-25) |
| `loh` | true | all pre-registered checks pass (2026-09-25) |
| `ploidy`, `wgd` | **true, with caveat** | **explicit exception to spec §5** (below) |
| `gene_cn` | false | deep deletion vs GISTIC −2 fails (re-run above: κ 0.286) |
| `wgii` | false | wGII vs ASCAT `GI` fails (r 0.885) |
| `cin_signatures` | false | Drews 2022 check fails (M1a) |
| `ploidy.fraction_genome_altered`, `wgd.fraction_major_cn_ge_2` | false | no pre-registered check covers these features (feature-level keys, final review M1) |

**Exception to spec §5.** Spec §5 says `validated` is true only when every pre-registered check
covering the feature passed in the latest logged run. Ploidy and WGD **fail** their independent
checks against ABSOLUTE (r 0.504; agreement 0.826) and **pass** their M1a checks against ASCAT
(r 0.999, MAD 0.043; agreement 0.996). The investigation (scripts above) shows that the failure
is the two callers choosing different genome-doubling solutions: ASCAT's own ploidy correlates
with ABSOLUTE at r 0.502, and r rises to 0.951 once doubled/halved solutions are excluded. The
owner keeps ploidy and WGD validated on the ASCAT evidence, with the mandatory user-visible
caveat: *"ASCAT and ABSOLUTE disagree on genome-doubling solutions for a minority of TCGA
tumours; Onca follows ASCAT-style solutions."* Onca appends it to the ploidy and WGD summaries,
carries it on their reference comparisons (`ReferenceComparison.caveat`) and flags it on CLI
percentile lines. Spec §5 was amended the same day to allow such owner-recorded exceptions only
with a mandatory caveat. No threshold is changed, and both failures stay logged as failures.

**Follow-ons** (not done in M1a+):

- Pre-register an orthogonal WGD/ploidy check that does not depend on the caller's
  doubling-solution choice (e.g. sequencing-based WGD calls).
- Pre-register an absolute homozygous-deletion check to replace GISTIC −2 for `gene_cn` deep
  deletions. Candidates: ABSOLUTE allelic segment calls with total copy number 0, or ASCAT's own
  homozygous-deletion segments mapped to genes (an implementation check).
- Pre-register an independent wGII implementation check (an independent recomputation, such as
  `scripts/validation/wgii_vs_gi.py`'s, or a published wGII set) to replace the ASCAT `GI`
  comparator.
- Decide the gene panel v2 inclusion threshold (panel v1/v1.1 has 620 genes).

## CIN unrounded-input check (registered 2026-10-01, before the Onca-pipeline run)

**Why.** An investigation on 2026-10-01 (results logged in the next entry, together with this
check's run) traced the M1a CIN failure to whole-number copy-number input: the public ASCAT
release supplies only integer `nMajor`/`nMinor`, while Drews et al. defined the signatures on
unrounded absolute copy number.

**Disclosure — not blind.** Before this registration, the investigation had already run
`CINSignatureQuantification` 1.2.0 directly on all of the authors' unrounded segments
(per-signature ρ = 1.000), and Onca's R wrapper on a random 600 of them (ρ = 1.000 on 568
shared cases). The registered check below runs the **complete Onca back-end path**
(`DrewsBackend.quantify_many`, batched as in `reference/build.py`) on **every** case. Its
outcome was therefore largely predictable. It is registered as an implementation check of
Onca's pipeline on the method's intended input, not as a blind test.

**Input.** The authors' own TCGA input segments, from `markowetzlab/Drews2022_CIN_Compendium`
(branch `main`): `Section 10 Supplementary figures/input/0_TCGA_Segments_dCIN.rds`.
- 11,506,331 bytes, sha256 `1ef2035c6880687e20741dc13df23b90df03904a09593030f26074f1b0b4ff78`.
- 6,335 samples and 764,049 segments; columns `chromosome, start, end, segVal, sample`;
  hg19; unrounded (16% of `segVal` values are whole numbers).
- Licence NOASSERTION: used for validation only, never redistributed or committed.
- Converted to TSV with `scripts/validation/convert_drews_segments.R`.

**Comparator.** The same published activities file as the M1a check (sha256 `13a7d7e8…c329`).

**Threshold (unchanged from M1a).** Median per-signature Spearman ρ ≥ 0.80 over shared
cases. No signature may be constant in Onca's output while varying in the published values.
At least 1,000 shared cases.

**Validation-status rule (decided now, before the run).**
- If this check passes, `cin_signatures` becomes `validated: true` **for unrounded input
  only**.
- The M1a check (ASCAT whole-number input, FAIL) stays in force and covers whole-number input.
  CIN results computed from whole-number input are therefore always marked
  `method_not_validated`, and CX7 and CX14 are withheld for such input.
- CIN reference percentiles stay `validated: false`, because the reference cohort is built
  from whole-number ASCAT copy number.
- This scoping of a feature's validation by input type is a dated amendment to spec §5.
- If this check fails, `cin_signatures` stays `validated: false`.

### 2026-10-01 — CIN rounding investigation and unrounded-input check (code at branch `cin-unrounded`; check registered in a2eb4a7)

**Investigation** (`scripts/validation/cin_rounding_spike.R`; inputs in
`ONCA_DATA_DIR/validation/drews_inputs`, from `markowetzlab/Drews2022_CIN_Compendium`, `main`,
`Section 10 Supplementary figures/input/`):

| File | sha256 |
|---|---|
| `0_TCGA_Segments_dCIN.rds` | `1ef2035c…4ff78` |
| `…_Activities_THRESH95_NAMESAPRIL21.rds` | `13a7d7e8…c329` (same as M1a) |
| `…_Activities_raw_THRESH95_NAMESAPRIL21.rds` | `3633b1f7…a9be` |
| `TCGA_SxC_uninfPrior_Input_Matrix.rds` | `4ce75ca6…ca6e` |
| `…_Signatures_NAMESAPRIL21.rds` | `05683c21…293e` |

- **E1: package 1.2.0 on the authors' unrounded segments (6,335 samples).**
  - Thresholded activities match the published values: ρ = 1.000 for all 17 signatures, max |diff| 5.2e-6.
  - The sample-by-component matrix matches exactly (max |diff| 2.8e-14).
  - The package version and method therefore reproduce the publication.
- **E2: the same segments rounded to whole numbers.**
  - 5,567 samples are scored; 768 lose features because rounding merges segments.
  - CX7 and CX14 are constant 0. Median ρ = 0.809. The weakest signatures are CX15 0.044, CX12 0.510 and CX17 0.481. This is the same pattern as Onca's M1a failure on ASCAT whole-number input (CX15 0.036, CX12 0.413, CX17 0.444).
  - Mechanism: CX7 is 99% `changepoint1` + `changepoint2` (copy-number changes smaller than one copy), and CX14 is about 41%. Rounding removes those changes (E2 vs published, `changepoint1` ρ = 0.221).
- **Onca on ASCAT whole-number input vs E2** over 5,046 shared cases: median ρ = 0.877. The residual difference reflects the public ASCAT segmentation differing from the authors' segments.
- **Cause of the M1a failure:** whole-number copy-number input, which the method was not designed for. It is not an Onca or package defect.

**Pre-registered check run** (`tests/concordance/test_cin_unrounded_concordance.py`; segments
converted with `scripts/validation/convert_drews_segments.R`; TSV sha256 `8f04354c…04fbf`):

| Check | Result | n | Threshold | Verdict |
|---|---|---|---|---|
| Onca Drews back-end (batches of 200) on unrounded authors' segments vs published activities | median ρ = 1.000; every signature ρ = 1.000; 0 constant; 0 excluded | 6,335 | median ρ ≥ 0.80, no collapsed signature, ≥ 1,000 cases | **PASS** |

**Full reference suite after the change** (reference rebuilt 2026-10-01T05:28:39Z, 9,966 cases; CX7
and CX14 are no longer written for whole-number reference cases):
- 8 passed, 4 failed, 1 xfailed.
- The 4 failures are unchanged: WGD vs ABSOLUTE, ploidy vs ABSOLUTE, deep deletion vs GISTIC, and wGII vs GI.
- The M1a CIN check (ASCAT whole-number input) still fails, at median ρ = 0.764 over the 15 signatures now emitted. It is marked `xfail(strict=True)` with this entry as the reason. Its threshold is unchanged, and it would report if it ever passed.

**Status applied (per the rule registered before the run, and spec §5 amendment
2026-10-01):**
- `cin_signatures`: `validated: true`, with the caveat "validated for unrounded absolute copy number only".
- Whole-number input: always `method_not_validated` (QC flag `input_outside_validation`), and CX7 and CX14 are withheld.
- `cin_signatures.CX1`–`CX17` reference percentiles: `validated: false`, because the reference is built from whole-number ASCAT copy number.

**Follow-on:** an unrounded CIN reference cohort, so that percentiles are validated. Option 3 of
the investigation, building it from the authors' segments, was not chosen because the source
licence is NOASSERTION.

### 2026-11-11 — Focal-region checks `regions_amp_absolute` and `regions_del_absolute` failed (investigation; no threshold changed)

Pre-registered in `docs/validation/independent-reference-checks.md` (stage 1c, approved 2026-11-11,
approval commit e168596), run by `tests/concordance/test_region_reference.py`, recorded by
`scripts/validation/record_independent_reference.py`. Pass mark: pooled region F1 ≥ 0.60.

| Check | Pooled F1 | Precision | Recall | Median per-tumour F1 (reported only) | n |
|---|---|---|---|---|---|
| `regions_amp_absolute` | 0.572 | 0.515 | 0.642 | 0.500 | 5,548 |
| `regions_del_absolute` | 0.575 | 0.716 | 0.480 | 0.500 | 4,289 |
| `regions_del_homdel_flag` (reported only) | 0.607 | 0.714 | 0.527 | 0.667 | 3,932 |

Both counting checks **failed** (0.572 and 0.575 against 0.60). Both region keys therefore stay
`validated: false`; the failure is recorded on each key and is not reworded.

**Observations (from the results log, no new analysis run):**
- *Amplification:* precision (0.515) is below recall (0.642), so across the judged cohort
  Onca has more amplified regions than the ABSOLUTE recount (46,587 vs 41,772). The subset where the two
  callers disagree on genome doubling scores about the same (0.579 vs 0.572), so the doubling
  call does not explain the shortfall. F1 rises gently with purity (0.525 at ≤ 0.4 to 0.591 at
  > 0.8).
- *Deep deletion:* recall (0.480) is below precision (0.716); across the judged cohort the
  ABSOLUTE recount has more deleted regions (15,624 vs 9,690). F1 depends strongly on purity (0.337 at ≤ 0.4, 0.522, 0.661,
  0.724 at > 0.8), and the doubling-disagreeing subset is lower (0.494 vs 0.575). The
  `homdel_flag` comparison, which uses ABSOLUTE's own homozygous-deletion calls, scores 0.607.
- The 1,475 doubling-disagreeing tumours are listed in `~/onca-data/validation/region_disagreement.tsv`.

**Measured contributor: holes in the ABSOLUTE segment table** (found at final review,
2026-11-11; the reviewer's measurement, not a registered check). ABSOLUTE has no segment at all
over some of Onca's strongest amplicons, so the recount cannot see them and those Onca regions
count as unmatched. Example: TCGA-02-0003 (GBM), where Onca calls EGFR at CN 27 on
chr7:54,738,893–55,402,064 and the ABSOLUTE segments jump from 54,734,220 to 55,403,859 (a
669 kb hole; checked by hand). Across the judged cohort, 2,313 of 46,587 autosomal Onca amplified
regions are less than half covered by any ABSOLUTE segment (1,035 not covered at all; 1,677 of
the 2,313 have peak CN ≥ 10); for deep deletion, 355 of 9,690. Leaving these regions out on an
approximate doubling-agreeing cohort raises amplification F1 by about 0.016 (precision 0.515 →
0.541) and deep-deletion F1 by about 0.009. **Neither verdict changes**: both stay below 0.60.
A sensitivity check that leaves out unmeasured territory would be a new check, registered by the
owner and reported only.

**Split or nested regions explain about one point.** One-sided precision (an Onca region counts as
matched if it overlaps a reference region by half its own length) is already recorded: 0.526 vs
0.515 for amplification, 0.725 vs 0.716 for deep deletion.

**Other possible causes (hypotheses, not established):** a purity effect on the deletion calls (ASCAT
and ABSOLUTE estimate purity differently, and low-purity tumours show shallower deletions); the
two segmentations breaking regions differently around the 0.5-overlap matching rule; the ploidy-
relative amplification cut-off using different ploidy estimates in the two callers.

**Next action:** examine the per-tumour listing for the lowest-F1 tumours by cancer type and
purity band, to separate calling differences (purity, ploidy) from the measured segment-table
holes. Any change to Onca's region definition or to the checks is a new, separately registered
decision by the owner.

**No threshold is changed.** The pass marks, matching rule and defaults are as approved.

#### 2026-11-11 (later) — Cause analysis (analysis only; no check, threshold or default changed)

Scripts: `scripts/validation/region_failure_causes.py` (every unmatched region on the scored,
doubling-agreeing tumours put in one cause bucket, using the run's own join code) and
`scripts/validation/region_failure_followups.py`. The bucket counts reproduce the recorded
pooled precision and recall exactly (amplification 0.515 / 0.642, deep deletion 0.716 / 0.480).
Buckets: the other caller has no segments over most of the region (hole); the regions overlap
but miss the 0.5 reciprocal rule (partial overlap); the other caller's copy number does not reach
its own cut, split into "just below" (at least 75% of the cut), "clearly below", and "would pass
this caller's cut" (a ploidy difference).

| Unmatched regions, share of that side's regions | Amp, Onca side | Amp, ABSOLUTE side | Del, Onca side | Del, ABSOLUTE side |
|---|---|---|---|---|
| Other caller's CN just below its cut / says 1 copy | 0.275 | 0.089 | 0.089 | 0.171 |
| Other caller's CN clearly below cut / says ≥ 2 copies | 0.087 | 0.163 | 0.130 | 0.320 |
| Partial overlap (fails 0.5 reciprocal) | 0.060 | 0.080 | 0.041 | 0.029 |
| Hole in the other caller's segments | 0.034 | 0.000 | 0.023 | 0.000 |
| Ploidy difference (other CN passes this caller's cut) | 0.029 | 0.026 | — | — |

**Finding 1 — amplification disagreement is mostly at the cut-off.** 41% of Onca's amplified
regions peak below 1.25 × Onca's cut (2 × ploidy). Only 31% of those within 10% of the cut
match, against 60–64% for regions well above it. Where ABSOLUTE is "just below", the two callers
nearly always differ by exactly one copy (Onca 4 vs ABSOLUTE 3, 5 vs 4, 7 vs 6, …). The ploidies
agree closely (ASCAT minus ABSOLUTE: median −0.003, interquartile range −0.044 to 0.048), so
this is two callers seeing the same gain and rounding it to neighbouring whole copy numbers on
either side of a sharp cut, not a ploidy disagreement. This is the main cause of the low
amplification precision.

**Finding 2 — small regions rarely match.** Below 100 kb only 20% of ABSOLUTE's and 29–42% of
Onca's regions match (amplification 87–90% of ABSOLUTE regions of 1–10 Mb and above match).
ABSOLUTE has many more tiny regions, especially deep deletions: 42% of its deep-deleted regions
are under 100 kb, and these make up 65% of the deep deletions Onca misses. For most of them
ASCAT's segments show two or more copies, so the difference is in segmentation resolution:
the two callers break the genome into segments differently, which is beyond Onca's control.

**Finding 3 — five colorectal tumours with noisy ASCAT profiles.** Colorectal deep-deletion
precision is very low (READ 0.087, COAD 0.211) because Onca calls far more deep deletions there
than ABSOLUTE (READ 484 vs 78). Five tumours account for about 590 of the roughly 970 unmatched
ones: TCGA-AG-A02G, TCGA-AA-A01K, TCGA-AG-A01J, TCGA-AG-A02X and TCGA-AA-A029. Each has 111–165
homozygous-deletion segments in ASCAT's own summary (the median tumour has 0 and the 99th
percentile has 11), yet all five pass ASCAT's QC. Onca reports what the input says. The most
frequent loci (3p14 *FHIT*, 16q23 *WWOX*, 20p12 *MACROD2*) are known common fragile sites, so
some of these deletions may be real and missed by ABSOLUTE's coarser segmentation. The study does
not settle which.

**Other observations.** Quiet tumour types (THCA, PCPG, THYM, KIRC) have very low F1 on few
regions: a handful of borderline calls on either side decides them. Deep-deletion recall rises
with purity, as recorded in the purity bands.

**Implications (for owner decision; nothing here changes a check or a default):**
1. A borderline flag for regions whose peak is close to the cut (for example within one copy, or
   within 25%) would mark the calls least likely to be reproduced by another caller. Today the
   gene borderline margin (`gene.borderline`, 0.1 copies) is too narrow to catch a one-copy
   difference on whole-number input. The sensitivity check moves the amplification cut only
   through its ploidy nudges (±0.1, ±0.2, so at most ±0.4 copies), and `gene.amp_ploidy_factor`
   itself is not nudged. Such a flag would change what is shown, not the region definition.
2. The planned QC verdict (roadmap: "TCGA frequency + QC verdict") could flag profiles with an
   extreme number of homozygous-deletion segments, such as the five tumours above.
3. A minimum region size, or a check scored only on regions ≥ 100 kb, would have to be a new
   registered check approved before it is run. The current results stand as recorded.
