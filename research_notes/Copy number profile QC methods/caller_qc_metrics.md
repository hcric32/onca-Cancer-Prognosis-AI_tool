# Built-in QC metrics and verdicts of somatic copy-number callers (single tumour profile)

Context for the report writer: Onca receives **segments with nMajor/nMinor + purity + ploidy** only (no raw logR/BAF, no SNP-level data, no SVs). Each section marks which metrics are **[SEG]** = computable from segment table + purity/ploidy alone, **[RAW]** = needs logR/BAF/SNP/read-level data, **[OTHER]** = needs SVs, matched normal, mutations, etc.

Note on the brief: the "Steele et al. 2022" pan-cancer ASCAT paper is in *Nature* (606:984–991, "Signatures of copy number alterations in human cancer", DOI 10.1038/s41586-022-04738-6), not *Nature Communications*. The TCGA ASCAT QC rules themselves are published in the ASCAT GitHub `ReleasedData` README, not in the paper's main Methods.

## Q1. ASCAT: goodness_of_fit, solution acceptance, and TCGA release QC (Pass vs fail)

### Takeaway
ASCAT's goodness_of_fit is 100 × (1 − observed length-weighted squared distance of minor-allele copy number from integers / theoretical maximum distance); a solution must have GoF > 80 and purity ≥ 0.2 to be accepted by the search. The released TCGA ASCAT data use explicit, published rule-based QC categories (No fit / Likely normal / Noisy logR / Likely wrong germline / Oversegmented / Wrong fit / HD size / Contamination-or-swap / Pass), and several of them (Wrong fit, HD size, Likely normal) are computable from segments alone.

### Cited Findings
**goodness_of_fit definition (ascat.runAscat.R, `runASCAT`)**
- `goodnessOfFit = (1-m/TheoretMaxdist) * 100`, where `TheoretMaxdist = sum(rep(0.25, n) * length * ifelse(b==0.5, 0.05, 1))` — i.e. max possible squared distance (0.5² = 0.25 per base), with BAF=0.5 segments down-weighted to 0.05 — [ascat.runAscat.R](https://raw.githubusercontent.com/VanLoo-lab/ascat/master/ASCAT/R/ascat.runAscat.R)
- The distance `m` for a (ploidy, purity) grid point: `sum(abs(nMinor - pmax(round(nMinor),0))^2 * length * ifelse(b==0.5, 0.05, 1))` — the length-weighted squared gap between the (unrounded) minor-allele copy number and nearest non-negative integer. This is the "roundedness" measure; no separate non-roundedness threshold exists — [ascat.runAscat.R](https://raw.githubusercontent.com/VanLoo-lab/ascat/master/ASCAT/R/ascat.runAscat.R)
- Search grid defaults in `ascat.runAscat`: `min_ploidy=1.5, max_ploidy=5.5, min_purity=0.1, max_purity=1.05`; ploidy grid 1.0–6.0 step 0.05, purity grid 0.10–1.05 step 0.01; candidate optima = local minima in a 7×7 neighbourhood — [ascat.runAscat.R](https://raw.githubusercontent.com/VanLoo-lab/ascat/master/ASCAT/R/ascat.runAscat.R)
- Hard-coded acceptance constants: `MINRHO = 0.2; MINGOODNESSOFFIT = 80; MINPERCZERO = 0.02; MINPERCZEROABB = 0.1; MINPERCODDEVEN = 0.05; MINPLOIDYSTRICT = 1.7; MAXPLOIDYSTRICT = 2.3`; non-aberrant flag if `percentAbb <= 0.03 && maxsegAbb <= 0.005` — [ascat.runAscat.R](https://raw.githubusercontent.com/VanLoo-lab/ascat/master/ASCAT/R/ascat.runAscat.R)
- Four fallback passes: (1) aberrant, ploidy within [min,max], purity ≥ 0.2, GoF > 80, `percentzero > 0.02`; (2) strict ploidy 1.7–2.3, purity ≥ 0.2, GoF > 80, `perczeroAbb > 0.1`; (3) purity ≤ 1 with `perczeroAbb > 0.1 || percentzero > 0.02 || percOddEven > 0.05`; (4) strict ploidy 1.7–2.3, purity ≥ 0.2, GoF > 80. Lowest-distance surviving optimum is chosen; purity > 1 capped to 1 — [ascat.runAscat.R](https://raw.githubusercontent.com/VanLoo-lab/ascat/master/ASCAT/R/ascat.runAscat.R)
- `percentzero` = fraction of (allele × length) with rounded nA or nB = 0 (counts both alleles); `perczeroAbb` = same restricted to allelically imbalanced segments — [ascat.runAscat.R](https://raw.githubusercontent.com/VanLoo-lab/ascat/master/ASCAT/R/ascat.runAscat.R)
- Failure: if no optimum survives, ASCAT emits "ASCAT could not find an optimal ploidy and purity value for sample …" and returns `rho = NA` (sample goes to `failedarrays`). Manual `rho_manual/psi_manual` bypasses the search and all thresholds — [ascat.runAscat.R](https://raw.githubusercontent.com/VanLoo-lab/ascat/master/ASCAT/R/ascat.runAscat.R)

**TCGA ASCAT release QC rules (verbatim filters)** — all from [ReleasedData/TCGA_SNP6_hg19 README](https://raw.githubusercontent.com/VanLoo-lab/ascat/master/ReleasedData/TCGA_SNP6_hg19/README.md)
- **No ASCAT fit**: "ASCAT could not find an optimal ploidy and purity value."
- **Likely normal** ("CNA profile matches with a normal sample"): `LOH<0.1 & GI<0.1 & purity=1 & ((sex='XX' & ploidy>=1.99 & ploidy<=2.01) | (sex='XY' & ploidy>=1.945 & ploidy<=1.965))`
- **Noisy logR**: `tumour_mapd>=0.75 | normal_mapd>=0.75`
- **Likely wrong germline** ("matched normal is likely to come from another patient"): `tumour_mapd>0.4 & normal_mapd>0.4 & frac_homo>0.1`
- **Oversegmented** ("difference in segmentation between logR and BAF tracks"): `n_segs_logRBAF_diff>250`
- **Wrong fit** ("CNA profile is incorrect, with extreme losses"): `mode_majA=0`
- **HD size** ("large segments with homozygous deletion"): `homdel_largest>=20e6 | homdel_size>=40e6` (i.e. any single HD ≥ 20 Mb or total HD ≥ 40 Mb)
- **Contamination or swap and Large CNV**: "germline data contains copy-number changes" (no numeric filter quoted)
- **Pass**: "sample has correct metrics."
- Inclusion: "Only samples defined as Likely normal and Pass have been included in this data release."
- Note: goodness_of_fit is reported in the summary table but is **not** one of the published release filters (beyond the internal GoF > 80 needed to obtain a fit at all) — inferred from the README filter list above.

**Steele et al. 2022 (Nature) additional exclusion**
- TCGA profiles generated with ASCAT segmentation penalty 70 for 9,873 cancers; "samples with >25 Mb of homozygous deletions across the genome were removed from downstream analyses (58 samples)"; separately 116 samples attributed to artefactual over-segmentation signatures were removed, leaving 9,699 — [Steele et al. 2022, Nature (PMC9242861)](https://pmc.ncbi.nlm.nih.gov/articles/PMC9242861/)

### Inferences
- Segment-only computable ASCAT QC rules for Onca: **Wrong fit** (`mode_majA == 0`), **HD size** (≥20 Mb single / ≥40 Mb total; or Steele's >25 Mb total), **Likely normal** (needs LOH, GI, purity, ploidy, sex — all segment-derivable; sex can be inferred from presence of chrY segments or supplied). Noisy logR / wrong germline / oversegmented need raw tracks and are **not** computable by Onca.
- GoF cannot be recomputed from integer nMajor/nMinor alone (it needs unrounded nA/nB or BAF/logR); if the upstream supplies ASCAT GoF, Onca can echo it and apply "< 80 = solution was only obtainable outside default search" logic, but by construction any default ASCAT fit already has GoF > 80 unless manually forced. A GoF near 80–90 is a weak fit (inference; no published tiering found).
- If unrounded nA/nB are provided (ASCAT `segments_raw`), `size_intermediate_segments` (fractional part 0.45–0.55) is a direct segment-level measure of poor integer fit.

### Gaps
- No published GoF tier (e.g. "good > 95") found in ASCAT docs; only the hard 80 cut-off.
- The Steele Nature Supplementary Methods were not read (truncated); exact provenance of the release README rules vs paper could not be cross-checked.
- ascat.sc (single-cell/shallow) QC was not examined.
- hg38 README assumed identical to hg19; not separately verified.

## Q2. ASCAT `ascat.metrics()` — metrics and definitions

### Takeaway
`ascat.metrics()` produces one row per sample of raw-data noise metrics (MAPD, frac_homo, segment counts) and output-derived metrics (purity, ploidy, GoF, homdel stats, LOH, mode alleles, WGD, GI); it has no built-in cut-offs — the cut-offs are those in the TCGA release README (Q1).

### Cited Findings
All from [ascat.metrics.R](https://raw.githubusercontent.com/VanLoo-lab/ascat/master/ASCAT/R/ascat.metrics.R):
- **[RAW] tumour_mapd / normal_mapd**: median absolute difference between consecutive logR values (NA if no germline).
- **[RAW] GC_correction_before/after, RT_correction_before/after**: correlation-type values stored by GC/replication-timing correction.
- **[RAW] n_het_SNP**: number of probes in segmented tumour BAF; **n_segs_logR / n_segs_BAF**: runs of identical segmented values; **n_segs_logRBAF_diff** = |n_segs_logR − n_segs_BAF|; **frac_homo**: fraction of tumour BAF probes < 0.1 or > 0.9.
- **[SEG-raw] size_intermediate_segments**: total length of *unrounded* segments where fractional part of nA or nB ∈ [0.45, 0.55]; **size_odd_segments**: total length with odd nMajor or nMinor.
- **[SEG] n_segs, segs_size; n_segs_1kSNP** = n_segs / (n_het_SNP/1000) [needs n_het_SNP].
- **[SEG] homdel_segs, homdel_largest, homdel_size, homdel_fraction** (segments with nMajor = nMinor = 0; fraction = homdel_size/segs_size).
- **[SEG] LOH** (autosomes): fraction of segment length with nMinor = 0.
- **[SEG] mode_minA / mode_majA** (autosomes): length-weighted (Mb) modal rounded allele copy number, capped at 5.
- **[SEG] WGD**: from mode_majA — 1 → 0 (no WGD); 2 → 1; 3–5 → "1+"; 0 or out of range → NA.
- **[SEG] GI** (genomic instability): 1 − fraction of autosomal length where nMajor = nMinor = baseline (baseline 1 if WGD = 0, 2 if WGD ≥ 1); NA if WGD NA.

### Inferences
- Onca can reproduce the entire output-derived half of `ascat.metrics()` (n_segs, homdel_*, LOH, mode_majA, WGD, GI) from segments; this gives direct compatibility with the TCGA release QC table and its Wrong fit / HD size / Likely normal rules.
- `mode_majA = 0` is equivalent to "the modal major allele is zero", an impossible profile for a viable cell → hard FAIL.

### Gaps
- No suggested thresholds inside `ascat.metrics()` itself; none documented in ASCAT vignette (not separately checked).

## Q3. PURPLE (Hartwig) QC status and fit diagnostics

### Takeaway
PURPLE emits a `QCStatus` of PASS or one/more of FAIL_CONTAMINATION (>10%), FAIL_NO_TUMOR, FAIL_TINC (≥25%), WARN_DELETED_GENES (>280 homdel genes excl. Y), WARN_HIGH_COPY_NUMBER_NOISE (>220 segments unsupported by SVs on both sides), WARN_GENDER_MISMATCH, WARN_LOW_PURITY (<20%), WARN_TINC; plus fit-method flags (NORMAL / HIGHLY_DIPLOID / SOMATIC / NO_TUMOR) and solution-ambiguity ranges (purity/ploidy of solutions within 10% of best score).

### Cited Findings
All from [PURPLE README](https://raw.githubusercontent.com/hartwigmedical/hmftools/master/purple/README.md):
- **FAIL_CONTAMINATION**: "Contamination in the tumor measured by Amber is above 10%." [OTHER]
- **FAIL_NO_TUMOR**: "No evidence of tumor is found in the sample." [OTHER/fit]
- **FAIL_TINC**: tumour-in-normal contamination (SAGE) ≥ 25%. [OTHER]
- **WARN_DELETED_GENES**: "More than 280 homozygously deleted genes, excluding chromosome Y." DeletedGenes = number of genes with copy number < 0.5. [SEG + gene annotation]
- **WARN_HIGH_COPY_NUMBER_NOISE**: "More than 220 copy number segments are unsupported on both sides" (UnsupportedCopyNumberSegments = segments with no SV support at either breakpoint). [OTHER — needs SV calls]
- **WARN_GENDER_MISMATCH**: Amber and Cobalt genders differ. [RAW]
- **WARN_LOW_PURITY**: "Purity is below 20%." [SEG]
- **WARN_TINC**: TINC > 0 but < 25%. [OTHER]
- QC file fields: QCStatus, Method, CopyNumberSegments, UnsupportedCopyNumberSegments, Purity, AmberGender, CobaltGender, DeletedGenes, Contamination, GermlineAberration (KLINEFELTER, TRISOMY_X/21/13/18/15, XYY, MOSAIC_X), AmberMeanDepth.
- Purity TSV: **score** (lower better); **diploidProportion** = proportion of regions with major and minor allele CN within 1 ± 0.2; **polyclonalProportion** = proportion of regions > 0.25 from a whole copy number; **minPurity/maxPurity, minPloidy/maxPloidy** = range of solutions scoring within 10% of the best; **wholeGenomeDuplication** = true if more than 10 autosomes have major allele CN > 1.5.
- Fit method: candidate is **HIGHLY_DIPLOID** if diploidProportion ≥ 0.97 (`highly_diploid_percentage` default); tumour-only mode uses 1.8 ≤ ploidy ≤ 2.2 and purity ≥ 0.92. A segment is diploid if both allele CNs ∈ [0.8, 1.2].
- Segment support values: CENTROMERE, TELOMERE, INV, DEL, DUP, BND, SGL, NONE, MULT.

### Inferences
- Segment-only analogues for Onca: WARN_LOW_PURITY (purity < 0.20); WARN_DELETED_GENES (count genes with total CN 0 overlapped by segments, excl. Y, > 280 — needs a gene annotation, which Onca already has for gene CN findings); HIGHLY_DIPLOID (≥ 97% of genome with nMajor = nMinor = 1 → profile ~indistinguishable from normal/no-tumour; purity estimate unreliable); polyclonalProportion only if non-integer CN supplied; WGD via the >10 autosomes with major CN > 1.5 rule (with integer nMajor this means nMajor ≥ 2 on most of the chromosome — the README does not say how a chromosome-level "major allele CN" is summarised; inferred length-weighted).
- WARN_HIGH_COPY_NUMBER_NOISE is not reproducible without SVs; a proxy is raw segment count (PURPLE reports CopyNumberSegments but sets no threshold on it).
- Solution ambiguity: PURPLE's reporting of min/max purity & ploidy of near-optimal solutions is a model for an "ambiguous fit" warning, but needs the caller's solution space; Onca can only echo it if supplied.

### Gaps
- PURPLE README does not define the scoring formula numerically in the part read (score components exist but were not extracted); last 459 chars of README unread.
- No PURPLE threshold for total segment count.

## Q4. FACETS / facets-suite / facets-qc

### Takeaway
facets-suite `check_fit()` computes ~40 fit metrics; the MSK `facets_fit_qc` (facets-preview, facets_qc v1.0) turns them into 11 pass/fail filters whose AND gives `facets_qc`. Many are segment-level (homdels, diploid-segment fraction, hyper-segmentation, high ploidy, subclonal genome, allelic-state concordance).

### Cited Findings
**check_fit metrics** — [facets-suite check-fit.R](https://raw.githubusercontent.com/mskcc/facets-suite/master/R/check-fit.R)
- `dipLogR_flag = abs(dipLogR) > 1`; `n_alternative_dipLogR`; `clonal := cf >= (purity * 0.8)`; `n_amps = nrow(segs[tcn >= 10])` (all chromosomes); `n_homdels/frac_homdels` (autosomal tcn == 0) and clonal versions; `n_loh/frac_loh` (lcn == 0); `n_segs_subclonal/frac_segs_subclonal`; `n_dip_bal_segs/frac_dip_bal_segs` (segments in dipLogR cluster with mcn == lcn) and imbalanced counterpart; `frac_balanced_odd_tcn` (`mafR <= 0.025 & tcn odd & clonal & tcn < 8`); `frac_imbalanced_diploid_cn` (`clonal & mafR > 0.1 & lcn != 0 & tcn/lcn == 2`); `n_lcn_na`; SNP metrics (`n_het_snps_hom_in_tumor_5pct`: depth > 35 and vafT < 0.05 or > 0.95); `sd_cnlr_residual`; EM vs CNCF discordance; `wgd`, `fga`.

**facets_fit_qc filters (verbatim code)** — [facets_fit_qc.R (facets-preview-dev)](https://rdrr.io/github/mskcc/facets-preview-dev/src/facets_qc/v1.0/facets_fit_qc.R)
1. homdel_filter: `frac_homdels_clonal < 0.02 & frac_homdels < 0.05` [SEG]
2–4. diploid_seg_filter: pass if `(frac_dip_bal_segs > 0.01 & n_dip_bal_segs > 0)` OR `(frac_dip_imbal_segs > 0.05 & n_dip_imbal_segs > 1)` [SEG-ish; "diploid" = in dipLogR cluster]
5. waterfall_filter: fail if `(is.na(purity) | purity < 0.5) & sd_cnlr_residual > 1` [RAW]
6. hyper_seg_filter: fail if `n_segs > 65 & (n_dip_bal_segs + n_dip_imbal_segs) < 4 & frac_dip_bal_segs < 0.02 & frac_dip_imbal_segs < 0.1` [SEG]
7. high_ploidy_filter: fail if `ploidy > 5 & (ploidy > 7 || purity < 0.1 || frac_dip_bal_segs < 0.05)` [SEG]
8. valid_purity_filter: `!is.na(purity) & !(purity == 0.3)` (0.3 is FACETS' default/fallback purity) [SEG]
9. em_cncf_icn_discord: `frac_discordant_tcn < 0.5 & frac_discordant_lcn < 0.5` [needs two FACETS fits]
10. dipLogR_too_low: fail if `frac_below_dipLogR < 0.01 & frac_dip_bal_segs < 0.01 & frac_dip_imbal_segs < 0.5` (note text says <5% but code uses 0.01) [RAW/logR]
11. subclonal_genome_filter: fail if `frac_segs_subclonal > 0.6 & frac_dip_bal_segs < 0.02` [SEG if cell fraction supplied]
12. icn_allelic_state_concordance: fail if `frac_balanced_odd_tcn > 0.2 | frac_imbalanced_diploid_cn > 0.2` [needs mafR]
13. contamination_filter: fail if `frac_het_snps_hom_in_tumor_5pct > 0.05 & purity < 0.8` [RAW]
- Final: `facets_qc = homdel & diploid_seg & waterfall & hyper_seg & high_ploidy & valid_purity & em_cncf_icn_discord & dipLogR_too_low & subclonal_genome & icn_allelic_state_concordance & contamination` (all must pass).

### Inferences
- Segment-only FACETS-style rules Onca can port: homdel fraction (> 5% total or > 2% clonal = fail); hyper-segmentation (> 65 segments with almost no diploid baseline — note 65 is calibrated to FACETS' IMPACT panel/WES segment granularity, not SNP6/WGS); high ploidy (> 5 with no diploid support, or > 7 outright); "no diploid baseline" (< 1% balanced 1+1 genome and < 5% imbalanced at the baseline level); "sentinel purity" check (a purity equal to a caller's default/fallback value e.g. FACETS 0.3 indicates no fit).
- In Onca terms, "diploid balanced" ≈ segments with nMajor = nMinor = baseline (1, or 2 after WGD); "diploid imbalanced" has no direct integer analogue (FACETS uses logR cluster membership).

### Gaps
- Original Shen & Seshan 2016 NAR QC guidance not read; facets-suite README not read for documented thresholds beyond code.

## Q5. ABSOLUTE: solution ranking, call status, ambiguity

### Takeaway
ABSOLUTE classifies each sample into result types — called (unique purity/ploidy solution), non-aberrant, insufficient purity, polygenomic (discrete copy-ratio levels cannot be determined) — and presents a ranked list of candidate solutions for (often manual) review; detailed defaults could not be verified from primary sources in this session.

### Cited Findings
- Result types from Carter et al. 2012 Fig. 3: "(i) 'called' -- unique purity/ploidy solution; (ii) 'non-aberrant' -- sample has no detectable somatic copy-number alterations; (iii) 'insufficient purity' – insufficient fraction of cancer cells; (iv) 'polygenomic' discrete copy-ratio levels could not be determined." — [Carter et al. 2012, PMC4383288 Fig 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC4383288/figure/F3) (via search snippet)
- In the pan-cancer data set ABSOLUTE judged 9.1% of samples non-aberrant; heavily contaminated tumours are difficult to call — [Carter et al. 2012 (PMC4383288)](https://pmc.ncbi.nlm.nih.gov/articles/PMC4383288/) (via search snippet; full text blocked by reCAPTCHA)

### Inferences
- The ABSOLUTE taxonomy maps cleanly onto an Onca verdict vocabulary: "called" / "non-aberrant (looks normal)" / "insufficient purity" / "polygenomic (too subclonal to fit integers)".

### Gaps (UNVERIFIED — from background knowledge, not confirmed this session)
- Firehose/DoAbsolute outputs reportedly use call status strings like "called", "low purity", "non-aberrant", "high non-clonal", "FAILED", and a `genome fraction subclonal` / `Subclonal.genome.fraction` column — UNVERIFIED.
- Commonly cited RunAbsolute defaults (UNVERIFIED): `min.ploidy = 0.95`, `max.ploidy = 10`, `max.sigma.h = 0.015` (or 0.02), `max.as.seg.count = 1500`, `max.non.clonal = 0.05`, `max.neg.genome = 0.005`, `sigma.p = 0`. Samples exceeding `max.as.seg.count` or `max.non.clonal` are rejected — UNVERIFIED.
- Solution ranking: log-likelihood of copy-ratio fit combined with a karyotype prior learned from recurrent cancer karyotypes; top-ranked solutions reviewed manually when log-likelihoods are close — UNVERIFIED (Broad documentation page returned HTTP 500; PMC full text blocked).

## Q6. Battenberg, Sequenza, CNVkit, Control-FREEC, HATCHet (brief)

### Takeaway
None of these publishes a single PASS/FAIL verdict comparable to PURPLE or facets-qc; they expose the purity/ploidy solution space (Battenberg, Sequenza) or noise metrics without fixed cut-offs (CNVkit).

### Cited Findings
- Battenberg: reports rho (purity) and psi in `rho_and_psi` file; `[samplename]_distance.png` shows the purity/ploidy solution space "and can be used to pick alternative solutions"; package exposes `cnfit_to_refit_suggestions` and `calc_rho_psi_refit` for refitting — [Battenberg man pages](https://rdrr.io/github/Wedge-lab/battenberg/man). Battenberg's clonal fit derives from ASCAT code (`clonal_ascat.R`) — [clonal_ascat.R](https://rdrr.io/github/Wedge-Oxford/battenberg/src/R/clonal_ascat.R)
- CNVkit `metrics`: segment count, stdev, MAD, IQR, biweight midvariance of bin residuals from segment means; heuristic "multiply the segment count by the biweight midvariance… the value will tend to be higher for unreliable samples"; no numeric cut-offs; `segmetrics --ci/--pi/--sem` for per-segment confidence; `sex` command infers chromosomal sex from X/Y coverage — [CNVkit reports docs](https://cnvkit.readthedocs.io/en/stable/reports.html)

### Inferences
- CNVkit's "segment count × spread" heuristic suggests a segment-count-only noise proxy is meaningful but must be normalised by platform/resolution.

### Gaps
- Sequenza (CP likelihood surface, confidence intervals on cellularity/ploidy), Control-FREEC (no QC verdict known), and HATCHet (model selection across number of clones/WGD) were not verified this session — no primary-source findings to report.

## Cross-tool summary: segment-only QC rules Onca could adopt (synthesised from the cited sources above)

| Rule | Source & threshold | Onca computable? |
|---|---|---|
| Modal major allele = 0 ("wrong fit") | ASCAT TCGA: `mode_majA=0` → fail | Yes |
| Largest homdel ≥ 20 Mb or total homdel ≥ 40 Mb | ASCAT TCGA HD size | Yes |
| Total homdel > 25 Mb | Steele 2022 exclusion | Yes |
| Homdel genome fraction > 5% (or clonal > 2%) | facets-qc homdel_filter | Yes (clonal needs CCF) |
| > 280 homozygously deleted genes (excl. Y) | PURPLE WARN_DELETED_GENES | Yes (with gene annotation) |
| Purity < 0.20 | PURPLE WARN_LOW_PURITY; ASCAT MINRHO 0.2 | Yes |
| Purity equals caller default/fallback (FACETS 0.3) or NA | facets-qc valid_purity | Yes |
| Looks normal: LOH < 0.1, GI < 0.1, purity = 1, ploidy ≈ 2 | ASCAT TCGA Likely normal | Yes |
| ≥ 97% genome 1+1 ("highly diploid") | PURPLE HIGHLY_DIPLOID | Yes |
| Ploidy > 7, or > 5 with < 5% balanced baseline | facets-qc high_ploidy | Yes |
| > 65 segments with no diploid baseline | facets-qc hyper_seg (panel-calibrated) | Yes (recalibrate) |
| Subclonal genome > 60% with < 2% balanced baseline | facets-qc subclonal_genome | Only if CCF/non-integer CN supplied |
| GoF ≤ 80 | ASCAT MINGOODNESSOFFIT | Only if GoF supplied |
| MAPD ≥ 0.75; logR/BAF seg diff > 250; contamination; gender mismatch; SV-unsupported segments > 220 | ASCAT / PURPLE / FACETS | No (raw/SV data) |
