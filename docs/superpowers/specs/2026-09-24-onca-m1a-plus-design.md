# Onca M1a+ — Extended Genome-State Analyses (Design Addendum)

| | |
|---|---|
| Status | Approved 2026-09-24 |
| Date | 2026-09-24 |
| Parent spec | `2026-09-24-onca-design.md` (this addendum extends §6.3–§6.4 and §8) |
| Builds on | M1a analysis core (merged to `main`, commit 0060a24) |

## 1. Purpose

M1a validated ploidy and whole-genome doubling (WGD) and added CIN signatures, which are not yet validated. That set overlapped the author's thesis and did not describe a tumour's genome state fully. M1a+ adds the standard copy-number metrics a professional report contains, before the agent (M1b) begins interpreting results:

1. arm-level aneuploidy score and arm calls;
2. gene-level copy-number states for a database-derived panel of copy-number driver genes (OncoKB + TCGA recurrence + CIViC);
3. loss of heterozygosity (LOH) fraction and homozygous deletions;
4. weighted genome instability index (wGII).

M1a+ also adds **independent** validation, using ABSOLUTE and GISTIC from TCGA PanCanAtlas, for new and existing metrics. It also makes each result's `validated` status depend on validation outcomes rather than hard-coded values.

Non-goals: new input types (SNV/SV), the Steele CN-signature back-end, liftover, X-chromosome arm calls, genome-wide (all-gene) calls, agent or UI work.

## 2. Approach

One tool per analysis, reusing M1a's tool contract (status/reason/data/summary/qc_flags/provenance) and a shared **genome-annotation** module. A single combined tool was rejected because one missing input, such as allele data for LOH, would hide unrelated results. Computing these metrics in the agent was rejected because scientific computation stays deterministic and outside the LLM.

## 3. Genome annotation module (`onca.annotation`)

Small, versioned, committed data files under `src/onca/data/`:

- **Arm boundaries** `arms_GRCh37.tsv`, `arms_GRCh38.tsv`: columns `chromosome, arm, start, end`, derived from UCSC `cytoBand` centromere (`acen`) bands. p arm = 1 … centromere start − 1; q arm = centromere end + 1 … chromosome end. The acrocentric chromosomes 13, 14, 15, 21 and 22 contribute **q arms only**, giving **39 autosomal arms**, as in Taylor et al. 2018. A generator script under `scripts/` records the source URLs and checksums used.
- **Gene panel** `gene_panel_v1.tsv` is **derived reproducibly from databases, not hand-curated**. A generator script `scripts/build_gene_panel.py` builds it from pinned, checksummed downloads and records every source version.
  - **Columns:** `gene, role (oncogene|tumour_suppressor), chromosome, start_GRCh37, end_GRCh37, start_GRCh38, end_GRCh38, inclusion (tcga_recurrence|civic_evidence|both), tcga_pancan_freq, tcga_top_cancer_types (types ≥ 2% with frequencies), civic_ids`.
  - **Coordinates:** GENCODE basic gene spans (hg19: GENCODE v19; hg38: a GENCODE release pinned in the script).
    - *Amendment 2026-10-01 (owner decision, final review M5):* one gene model for both builds. From panel v1.1 the hg19 spans are the GENCODE lift37 spans of the same Ensembl genes as the hg38 release (GENCODE v46 basic / v46lift37 basic), so a gene's span no longer depends on the build. v1.1 has the same genes as v1; only coordinates changed.
- **Inclusion rule (Harrison approved 2026-09-24).** A gene enters the panel if it is in the **OncoKB Cancer Gene List** with a role of ONCOGENE or TSG. Genes labelled both use the direction supported by the evidence. It must also meet **either** condition:
  1. **TCGA recurrence in the matching direction.** Oncogenes are amplified (GISTIC2 thresholded +2), and tumour suppressors are deeply deleted (−2). The event must appear in **≥ 2% of primary tumours in at least one TCGA cancer type with ≥ 50 tumours**, or in **≥ 0.5% pan-cancer**. Source: PanCanAtlas `all_thresholded.by_genes_whitelisted.tsv`.
  2. **CIViC clinical evidence** (CC0) for an amplification (oncogene) or deletion/loss (tumour suppressor) variant of the gene, taken from the CIViC variant summaries at a pinned release.
- **Expected size:** about 100–200 genes. The panel is versioned (`panel_version` in results). Regenerating it with newer database releases creates a new version and never edits an old one.
- **Transparency:** the panel is *selected* using TCGA GISTIC frequencies, and gene calls are *validated* against GISTIC per tumour (§6). Selection does not bias the per-tumour call agreement, but this is stated in the validation log.
- **Licensing:** OncoKB's gene list is freely downloadable. Its terms for commercial redistribution must be confirmed before any paid release, as with OncoKB and COSMIC in the parent spec. When COSMIC CGC is licensed, its amplification/deletion annotations become an additional cross-check column.
- API: `arms(build) -> list[Arm]`, `gene_panel(build) -> list[PanelGene]`, `panel_version() -> str`.

## 4. Tools

All four tools use the baseline `round(ploidy)`. Ploidy comes from the caller if the user supplied it, otherwise from the segments, exactly as in `PloidyTool`. Segment lengths are inclusive.

### 4.1 `aneuploidy` — arm calls and aneuploidy score
- Requires: absolute copy number.
- For each of the 39 arms, compute the fraction of the arm's length that is (a) above baseline (`total_cn ≥ baseline + 0.5`) and (b) below baseline (`total_cn ≤ baseline − 0.5`). Coverage is the fraction of the arm with any segment.
- **Calls, per Taylor et al. 2018:**
  - **gain** if ≥ 80% of the arm is gained;
  - **loss** if ≥ 80% is lost;
  - **neutral** if the altered fraction in either direction is < 20%;
  - otherwise **not called**.
  - An arm with coverage < 50% is **not called**.
- Data: `score` (number of gain + loss arms), `arms_called` (count), `calls` (arm → `gain|loss|neutral|not_called`), `gained_arms`, `lost_arms`.
- QC flag `few_arms_called` when `arms_called < 30`.
- Summary example: "23 of 39 chromosome arms are altered (aneuploidy score 23), including gains of 8q and 20q and loss of 13q."

### 4.2 `gene_cn` — gene-level states for the panel
- Requires: absolute copy number.
- For each panel gene, find the overlapping segments.
  - **No overlap:** the gene is `not_covered`.
  - **Deep deletion:** any overlapping segment has `total_cn < 0.5`.
  - **Amplification:** the minimum copy number across the gene is ≥ 2 × ploidy.
  - **Otherwise,** use the length-weighted copy number across the gene: **gain** if ≥ baseline + 0.5; **loss** if ≤ baseline − 0.5; else **neutral**.
  - Flag `partial` when the gene spans more than one segment with different states.
  - **Genes on chrX and chrY** (definition added 2026-12-24; in the code from the start): only amplification and deep deletion are called, by the rules above, because they do not depend on the patient's sex. Any other covered gene on X or Y is `not_assessed`, never gain, loss or neutral.
- Data: `panel_version`, `genes` (gene → `{state, copy_number, role, partial}`), `amplified`, `deep_deleted` (lists), `not_covered`.
- Summary lists amplified oncogenes and deep-deleted tumour suppressors first. Example: "MYC is amplified (9.1 copies); CDKN2A is deeply deleted."

### 4.3 `loh` — LOH fraction and homozygous deletions
- Requires: allele-specific copy number (with M1a's ≥ 80% availability rule).
- **LOH fraction:** autosomal length with `minor_cn < 0.5` and `total_cn ≥ 0.5`, divided by autosomal length with known alleles.
- **Homozygous deletions:** segments with `total_cn < 0.5`.
- Data: `loh_fraction`, `homdel_regions` (chromosome, start, end, panel genes inside), `homdel_size_bp`, `homdel_fraction` (of covered autosomal length).
- QC flag `partial_allele_specific_coverage`, inherited from the M1a rule.

### 4.4 `wgii` — weighted genome instability index
- Requires: absolute copy number.
- Following Burrell et al. 2013: for each autosome with coverage, the fraction of its covered length with `round(total_cn) ≠ baseline`; wGII is the unweighted mean across those autosomes.
- Data: `wgii`, `chromosomes_used`.
- QC flag `low_genome_coverage` when fewer than 20 autosomes are covered.

### 4.5 Reference and results
- Reference build adds these features:
  - `aneuploidy.score`
  - `wgii.wgii`
  - `loh.loh_fraction`
  - `loh.homdel_fraction`
  - the raw validation columns from the ASCAT summary: `ascat.LOH`, `ascat.homdel_fraction`, `ascat.GI`
- The zero-variance suppression from M1a applies.
- `results.json`: the new tool data keys are pinned by the golden key-set test, and `docs/contracts/results.schema.json` is regenerated.

## 5. Validation-status mechanism
- A committed `src/onca/data/validation_status.json` maps feature → `{validated: bool, evidence: str, date: str}`.
  - `validated` is true only when **every** pre-registered check covering that feature passed in the latest logged run.
  - `evidence` points to the results-log entry.
- `ReferenceComparison.validated` and a tool-level `method_not_validated` flag are derived from this file. This replaces M1a's hard-coded rule that CIN is unvalidated; CIN stays unvalidated because its check failed.
- A failing future check automatically marks its feature unvalidated in user-facing output.
- The concordance run writes a proposed update, and a human commits it.
- *Amendment 2026-10-01 (owner decision; final review I1, M1).*
  - **Owner-recorded exception.** The owner may keep `validated: true` for a feature whose latest logged run failed a pre-registered check only as a recorded exception, with both of:
    - a dated entry in `docs/validation/concordance-thresholds.md` that names the failed check(s) and the evidence relied on instead, and states that it is an exception to the rule above;
    - a mandatory user-visible `caveat` on the status entry. Onca appends it to the tool's summary, carries it on every `ReferenceComparison` (`caveat` field) and flags it on CLI percentile lines.
  - Thresholds are still never changed after results are seen, and the failed check stays in the log as a failure.
  - **Feature-level keys.** Status entries may also use a full feature key (`tool.feature`, e.g. `ploidy.fraction_genome_altered`), which takes precedence over the tool key for that feature. A comparable feature that no pre-registered check covers is marked `validated: false`.
- *Amendment 2026-10-01 (CIN unrounded-input check; registered before its run).*
  - **Input-scoped validation.** A tool may be `validated: true` for a stated input domain only. Two conditions apply:
    - its `caveat` must state the domain;
    - the tool must set the `input_outside_validation` QC flag for inputs outside that domain.
  - Onca then marks those results `method_not_validated`, whatever the status file says.
  - The pre-registered checks on out-of-domain input stay in the log, with their thresholds unchanged, as failures that document the boundary.
  - First use: `cin_signatures` is validated on unrounded absolute copy number. Whole-number input gets the flag, and CX7 and CX14 are withheld for it.

## 6. Validation plan (pre-registered; thresholds committed before any run)

All data is open-access, checksum-pinned, stored in `~/onca-data/validation/`, and never committed. Cases are joined on the 12-character TCGA patient barcode, using primary tumours (sample type `01`) only.

**Independent validation (different caller and segmentation).** Source: [TCGA PanCanAtlas aneuploidy publication page](https://gdc.cancer.gov/about-data/publications/pancan-aneuploidy):
- `PANCAN_ArmCallsAndAneuploidyScore_092817.txt` (Taylor 2018; `\r` line endings; arm calls −1/0/1/blank)
- `TCGA_mastercalls.abs_tables_JSedit.fixed.txt` (ABSOLUTE purity, ploidy and genome doublings)
- `all_thresholded.by_genes_whitelisted.tsv` (GISTIC2 thresholded −2…+2)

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

**Rules** are the same as M1a:
- Thresholds are never changed after results are seen.
- Failures are investigated and documented as new dated log entries.
- A failure leads to `validated: false` for the affected features.
- Existing M1a checks and log entries are untouched; the new independent WGD and ploidy checks are added alongside them.

## 7. Testing
- TDD unit tests per tool with synthetic profiles, including:
  - arm calls at the 80% and 20% boundaries; acrocentric arms; low-coverage arms;
  - gene not covered / partial / deep deletion inside an otherwise gained region;
  - amplification relative to a WGD ploidy;
  - LOH with missing alleles; wGII with missing chromosomes.
- Annotation data tests:
  - 39 arms per build;
  - arms tile each chromosome without overlap;
  - every panel gene lies within its chromosome in both builds.
- Validation-status tests: the `validated` flag follows the file.
- The concordance tests are marked `reference`; per-check metrics are printed.

## 8. Risks
| Risk | Mitigation |
|---|---|
| ASCAT vs ABSOLUTE baseline differences depress arm-call agreement | Pre-registered, caller-appropriate thresholds; investigate before any change |
| GISTIC is not purity-corrected, so deep deletions are missed at low purity | Lower κ threshold for deletions; stratify by purity in the investigation if it fails |
| Panel selection bias | Data-driven rule from OncoKB + TCGA recurrence + CIViC; versioned, per-gene evidence recorded |
| Coordinate-build mismatch in annotation | Separate per-build files; tests confirm genes and arms fall within chromosome lengths |
