# Purity/ploidy plausibility and how much to trust a copy-number solution

Scope: criteria for judging whether an upstream purity/ploidy "solution" (e.g. from ASCAT) is believable, how WGD (doubled/halved) ambiguity is handled, what purity is too low, and which checks need only allele-specific segments (nMajor/nMinor) + purity + ploidy. Researched 2026-11-11. Several primary papers (Dentro 2021 Cell STAR Methods, Carter 2012, Gerstung 2020, CNAqc 2024, Shen & Seshan 2016) could not be fetched in full (paywall/captcha). Where that blocked a detail, it is listed under Gaps rather than filled in from memory.

## 1. Minimum purity for reliable allele-specific copy number

### Takeaway
No single published cut-off exists. The floors in use cluster at **~0.1 (the caller's search bound) / 0.2 (warning or acceptance minimum) / 0.25–0.3 (where CNA sensitivity is known to fall)**. TCGA's pathology entry gate was ≥60% tumour nuclei, but genomic estimates often come in well below pathology. That fits Onca's own finding that deep-deletion agreement collapses at purity ≤0.4: deletions need more purity than the caller's search floor.

### Cited Findings
- **ASCAT (current VanLoo-lab code):** `ascat.runAscat` defaults are `min_purity = 0.1`, `max_purity = 1.05`, `min_ploidy = 1.5`, `max_ploidy = 5.5`. The internal constant block in the same file also contains `MINRHO = 0.2`, and every automatic search pass requires `rho >= MINRHO`. **Discrepancy:** the fetched summary did not make clear whether MINRHO is set from `min_purity` or hard-coded at 0.2. Check the installed version. — [ASCAT source, ascat.runAscat.R](https://raw.githubusercontent.com/VanLoo-lab/ascat/master/ASCAT/R/ascat.runAscat.R)
- ASCAT returns `rho = NA` with the warning "ASCAT could not find an optimal ploidy and purity value for sample" when no candidate passes its filters. Such samples are dropped from combined output. With `rho_manual`/`psi_manual`, all goodness-of-fit and plausibility filters are bypassed. — [ASCAT source](https://raw.githubusercontent.com/VanLoo-lab/ascat/master/ASCAT/R/ascat.runAscat.R)
- **Battenberg** (an ASCAT-style fitter) defaults: min.rho 0.1, max.rho 1, min.ploidy 1.6, max.ploidy 4.8, min.goodness 63. — [Battenberg runASCAT docs](https://wedge-lab.github.io/battenberg/reference/runASCAT.html); [fit.copy.number docs](https://rdrr.io/github/Wedge-lab/battenberg/man/fit.copy.number.html)
- **Hartwig PURPLE:** `WARN_LOW_PURITY` = purity **below 20%** (confirmed). Purity search range defaults to 0.08–1.0. `FAIL_NO_TUMOR` = no evidence of tumour; the "NO_TUMOR" fit method sets purity to the minimum. `FAIL_CONTAMINATION` = AMBER contamination >10%. `FAIL_TINC` = tumour-in-normal contamination ≥25%. — [PURPLE README](https://raw.githubusercontent.com/hartwigmedical/hmftools/master/purple/README.md)
- **ABSOLUTE:** its pan-cancer output categories include "called" (unique purity/ploidy solution), "non-aberrant" (no detectable SCNAs), "**insufficient purity**", and "polygenomic" (discrete copy-ratio levels could not be determined). ABSOLUTE judged 9.1% of the pan-cancer set non-aberrant. Heavily contaminated tumours are hard to call. No numeric purity floor was retrievable. — [Carter et al. 2012, via PMC figure/summary](https://pmc.ncbi.nlm.nih.gov/articles/PMC4383288/)
- **FoundationOne CDx:** samples with **<25% tumour** "may have decreased sensitivity for detecting copy number alterations, including ERBB2" (FDA technical label). A lab test catalogue lists specimen minimum 20% / optimum 30% tumour nuclei. A Frontiers review notes a minimum computational purity (20% or 30%) may be needed to report copy-number gains/losses, with limits of detection ranging from 9.8% purity (MSI-high) to 35% purity (gLOH in ovarian cancer). — [F1CDx technical label (FDA P170019/S048)](https://www.foundationmedicine.com/sites/default/files/media/documents/2023-11/RAL-0003-24%20F1CDx%20Technical%20Label%20%28P170019_S048%29_Clean.pdf); [Frontiers in Oncology 2024](https://www.frontiersin.org/articles/10.3389/fonc.2024.1328512/full); [Marshfield test catalog](https://marshfieldlabs.testcatalog.org/show/FND1CSO)
- **FACETS (MSK):** the FACETS-preview QC criteria (v1.0) include "Invalid purity: purity = 0.3 or NA" (0.3 appears to be a FACETS fallback value that indicates no real estimate). Other criteria: low fraction of genome diploid, high dipLogR (many homozygous deletions), low dipLogR (high ploidy), high ploidy, hypersegmentation, EM vs CNCF total-CN discordance, too large a subclonal genome fraction, integer CN vs logOR discordance, contamination. Numeric thresholds were not published on the page. A FACETS QC script uses a 10% purity cut-off inside a high-ploidy failure rule. — [FACETS QC criteria (facets-preview docs)](https://bandla-chai.gitbook.io/facets-preview/facets-qc-criteria); [facets_fit_qc.R](https://rdrr.io/github/mskcc/facets-preview-dev/src/facets_qc/v1.0/facets_fit_qc.R)
- **TCGA:** originally required ≥80% tumour nuclei by visual assessment. This was later lowered to **60%**. — [Aran et al. 2015 Nat Commun](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC4671203/fullTextXML)
- **Pathology vs genomic purity in TCGA:** mean purity was ESTIMATE 81.1±13.9%, LUMP 76.1±16.1%, IHC 75.7±21.2%, **ABSOLUTE 62.3±19.9%**. In the passage reporting it (SKCM context, possibly cohort-wide; ambiguous in the text), 1.9% of samples had IHC purity <60% versus **40.3% by ABSOLUTE**, 8.9% by ESTIMATE and 18.5% by LUMP. Many samples that passed the 60% pathology gate therefore have genomic purity below 0.6. — [Aran et al. 2015](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC4671203/fullTextXML)

### Inferences
- A sensible tiering for Onca from these sources: **purity <0.2 → strong warning/fail for CN interpretation** (PURPLE WARN_LOW_PURITY; ASCAT MINRHO 0.2; F1CDx minimum 20%). **0.2–0.3 → caution, CNA sensitivity reduced** (F1CDx <25% statement; FACETS 0.3 sentinel). **≤0.4 → do not trust deep deletions/homozygous loss calls specifically** (Onca's own validation; no external paper found with this exact number).
- Why low purity hurts deletions more than amplifications: with purity p, a homozygous deletion's expected total-CN signal is 2(1−p) normal copies against an otherwise ploidy-ψ background. As p falls, the log-ratio separation between CN 0 and CN 1 shrinks, while high-level amplifications still stand out. This is first-principles reasoning, not taken from a cited paper.
- Purity exactly at a search bound (e.g. 0.1, 1.0/1.05 for ASCAT, 0.08 for PURPLE) suggests the optimiser hit a wall. This can be checked from the purity value alone, given the caller's known bounds.

### Gaps
- Shen & Seshan 2016 (FACETS paper) and MSK-IMPACT methods were not retrieved. No official FACETS purity floor was confirmed.
- No retrieved paper quantified deep-deletion or amplification detection sensitivity as a function of purity for ASCAT specifically.
- Whether ASCAT's MINRHO is hard-coded at 0.2 or follows `min_purity` is unverified (see discrepancy above).

## 2. Ploidy / WGD ambiguity: quantifying a solution versus its doubled or halved alternative

### Takeaway
Doubled and halved solutions fit the same relative copy-number data almost equally well, because doubling ploidy and adjusting purity keeps the integer ladder aligned. Callers break the tie with **parsimony priors** (prefer the simpler, mostly-diploid genome), **near-optimal solution sets** (PURPLE's min/max purity/ploidy within 10% of best score; ABSOLUTE's ranked top models), and **orthogonal evidence**, chiefly SNV allele fractions/multiplicities and the requirement for odd copy states and allele-specific zeros. PCAWG combined six callers and resolved disagreements by expert panel. WGD calls agree highly between definitions once the solution is fixed; the disagreement sits in the solution itself.

### Cited Findings
- **PCAWG (Dentro et al. 2021 Cell):** consensus purity/ploidy came from agreement among six CNA callers (ABSOLUTE, ACEseq, Battenberg, cloneHD, JaBbA, Sclust). An **expert panel reviewed and resolved disagreements**. Disagreement "mostly stems from either difference in the segmentation step" or from uncertainty about WGD status. WGD was classified "based on tumor ploidy and the extent of loss of heterozygosity". Samples with WGD separate visually on a ploidy-vs-LOH-fraction plot. This classification agreed **98.7%** with an alternative definition using the mode of the major allele. A high-confidence consensus was reached on average over **93% of the genome (median 95%, SD 13%)**. — [Dentro et al. bioRxiv v5 (published Cell 2021)](https://www.biorxiv.org/content/10.1101/312041v5.full); [Cell](https://www.cell.com/cell/fulltext/S0092-8674(21)00294-4)
- **PCAWG star rating:** every consensus segment carries a `star` (3 = highest, 2 = medium, 1 = lowest confidence), a finer-grained `level` (tiers mapped onto stars; levels g, h, i → 1 star) and `methods_agree` (number of callers agreeing on that segment's CN). Tier definitions are deferred to the manuscript. — [icgc_consensus_copynumber README](https://github.com/sdentro/icgc_consensus_copynumber); [Bio-protocol summary](https://bio-protocol.org/exchange/minidetail?id=9405674&type=30)
- **PCAWG consensus purity:** combines six CN callers plus four SNV-based subclonal callers by removing outliers and taking the highest-density value. Output includes `purity_conf_mad` (a MAD-based confidence) and `wgd_status`. Ploidy is recomputed from the consensus profile. — [icgc_consensus_purity README](https://github.com/sdentro/icgc_consensus_purity)
- **Note: the PCAWG "star rating" for sample QC is a different thing.** Whalley et al. 2020 Nat Commun rated *sequencing quality* (coverage, evenness, etc.) on a star scale, not copy-number confidence. — [Whalley et al. 2020 Nat Commun](https://www.nature.com/articles/s41467-020-18688-y)
- **ABSOLUTE:** shows the top 3 models per sample (purity/ploidy plot shows top 12). Models are ranked by combined SCNA fit + karyotype log-likelihood (a prior learned from a large tumour collection). Analysts may override. Review guidance: "choose the simplest solution… if fits are similar, prefer the mostly-normal genome over a doubled or tripled one". Integer CN peaks should sit near integers, with the tallest on 1, 2 or 4 and the bottom peak near 0. The α/2 line should split the highest SSNV allelic-fraction peak. Dotted lines link alternative solutions sharing the zero-copy ratio (b) or integer spacing (δν), i.e. the doubled/halved family. — [GenePattern: Analyzing ABSOLUTE data](https://www.genepattern.org/analyzing-absolute-data); [Carter et al. 2012](https://pmc.ncbi.nlm.nih.gov/articles/PMC4383288/)
- **PURPLE:** candidate solutions are those within 10% (or 0.0005) of the best fit score. The purity file reports **minPurity/maxPurity/minPloidy/maxPloidy across these candidates**, which directly measures solution ambiguity. A purity-range file lists the best fit at each purity. Fit score = DeviationPenalty × EventPenaltyMultiplier + SomaticDeviationPenalty. The event penalty treats WGD as a single step (parsimony). Fit methods are NORMAL, HIGHLY_DIPLOID, SOMATIC (purity from somatic VAF peaks, ploidy set to 2) and NO_TUMOR. **PURPLE WGD = more than 10 autosomes with major-allele CN >1.5.** — [PURPLE README](https://raw.githubusercontent.com/hartwigmedical/hmftools/master/purple/README.md)
- **Bielski et al. 2018 Nat Genet (MSK-IMPACT, FACETS):** WGD = **>50% of the autosomal genome with major CN ≥2**. Relaxing to 40% raised the WGD rate to 33% (from ~30% of 9,692 patients). WES confirmed WGD calls in 147/149 (99%). Where both WGD-positive and WGD-negative FACETS solutions existed, mutant allele fractions favoured the WGD-positive solution. Median ploidy was 3.3 (IQR 2.9–3.8) in WGD+ versus 2.1 (IQR 1.9–2.4) in WGD−. Specimens with <2% of the genome at MCN≥2 were treated as copy-neutral. — [Bielski et al. 2018 (EuropePMC full text)](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC6072608/fullTextXML); [PubMed](https://pubmed.ncbi.nlm.nih.gov/30013179/)
- **CNAqc (Antonello et al. 2024 Genome Biology):** a QC framework that checks allele-specific CN and purity against SNV VAF peaks per karyotype. It was applied to 2,589 PCAWG samples and can be used to choose between diploid and tetraploid solutions. — [Genome Biology 2024](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-024-03170-5) (full text not retrieved; thresholds unverified)
- **ASCAT's built-in anti-doubling filters** (see §3): an accepted solution must have some allele-level zeros (`percentzero > 0.02`) and, in fallback passes, odd/even allele combinations (`percOddEven > 0.05`). A uniformly doubled solution has no odd states and fewer zeros, so these filters push against over-doubled fits. — [ASCAT source](https://raw.githubusercontent.com/VanLoo-lab/ascat/master/ASCAT/R/ascat.runAscat.R)

### Inferences
- Onca's ~17% ASCAT-vs-ABSOLUTE WGD disagreement is consistent with PCAWG's statement that WGD uncertainty is a main source of inter-caller disagreement. Fixed-solution WGD definitions agree ~98.7–99%, so the 17% reflects solution choice, not WGD-definition choice. (Comparison only; PCAWG did not report an inter-caller WGD discordance rate in the retrieved text.)
- With only segments + purity + ploidy, Onca can **construct the doubled/halved alternative explicitly**. For a solution (p, ψ), the "same-ladder" alternatives are the halved solution (all nMajor/nMinor halved, possible only if all states are even) and the doubled solution. A profile where nearly all states are even (low odd-state fraction) and few alleles are 0 is the signature of a solution that *could* be halved. Flag "WGD call ambiguous" rather than trusting it.
- Without VAFs, Onca cannot apply the main orthogonal tiebreaker (SNV multiplicity / VAF peaks). If MAF data are present, a CNAqc-style VAF-peak check is the published way to arbitrate.

### Gaps
- Exact PCAWG star-tier definitions (levels a–i) and WGD formula were not retrievable. Unverified recollection: WGD if ploidy > 2.9 − 2 × (fraction homozygous genome). **Treat as unverified.**
- The fraction of samples in PCAWG/TCGA where ABSOLUTE needed manual override, or where the top two solutions were doubled pairs, was not found.
- HATCHet (Zaccaria & Raphael) and Cmero/Haase papers on solution ambiguity were not retrieved in this pass.

## 3. Internal consistency checks computable from segments + purity + ploidy alone

### Takeaway
The best-documented checks with exact thresholds come from **ASCAT's own acceptance filters** (goodness of fit >80%, ploidy window, purity ≥0.2, allele-zero fraction >2%, odd/even fraction >5%, non-aberrant definition) and **PURPLE's QC** (polyclonal proportion, >280 homozygously deleted genes, WGD rule). All are recomputable from nMajor/nMinor + lengths. Some, like ASCAT goodness of fit, also need the raw BAF/logR unless the upstream file reports them.

### Cited Findings (segments + purity + ploidy only unless noted)
| Check | Definition / threshold | Source |
|---|---|---|
| Ploidy consistency | ploidy = length-weighted mean of (nA+nB). Reported ψ should match the recomputed value | [ASCAT source](https://raw.githubusercontent.com/VanLoo-lab/ascat/master/ASCAT/R/ascat.runAscat.R) |
| Ploidy plausibility window | ASCAT default accepts 1.5 < ψ < 5.5. Strict fallback window 1.7–2.3. Battenberg 1.6–4.8. PURPLE searches 1–8 | ASCAT source; [Battenberg](https://wedge-lab.github.io/battenberg/reference/runASCAT.html); [PURPLE README](https://raw.githubusercontent.com/hartwigmedical/hmftools/master/purple/README.md) |
| Purity floor | ASCAT `rho >= 0.2` (MINRHO) in every pass; PURPLE WARN <0.20 | ASCAT source; PURPLE README |
| Allele-zero fraction ("percentzero") | Σ length where round(nA)==0 + Σ length where round(nB)==0, divided by genome length (range 0–2). Pass 1 requires **> 0.02** | ASCAT source |
| Allele-zero in imbalanced segments ("perczeroAbb") | same, excluding BAF=0.5 segments. Fallback requires **> 0.1** | ASCAT source (needs BAF to define imbalanced segments; approximable as nMajor≠nMinor) |
| Odd/even balance ("percOddEven") | fraction of length where one allele is odd and the other even. Fallback accepts **> 0.05** | ASCAT source |
| Non-aberrant sample | aberrant fraction ≤ **0.03** of genome AND largest aberrant segment ≤ **0.005** of genome | ASCAT source |
| Goodness of fit | (1 − m/TheoretMaxdist) × 100, where m = weighted squared distance of allele CN from nearest integer (BAF=0.5 segments weighted 0.05). Auto-accept requires **> 80**; Battenberg min 63. Manual fits are not gated | ASCAT source; Battenberg docs. *Needs unrounded CN or BAF/logR. If Onca receives only integer nMajor/nMinor, use ASCAT's reported value.* |
| Polyclonal proportion | proportion of CN regions **>0.25 from a whole copy number** (no fixed warn threshold given) | [PURPLE README](https://raw.githubusercontent.com/hartwigmedical/hmftools/master/purple/README.md). *Needs non-integer CN.* |
| Homozygous deletion burden | PURPLE `WARN_DELETED_GENES`: **>280 genes with CN <0.5** (excl. chrY). Somatic fit rejected if **>0.3% of depth windows have CN <0.5** (excl. chrY and the CDKN2A region) | PURPLE README (gene count needs a gene annotation; the 0.3% genome rule maps to "fraction of genome at total CN 0") |
| Segmentation noise | PURPLE `WARN_HIGH_COPY_NUMBER_NOISE`: **>220 segments unsupported by SVs on both sides** | PURPLE README (*needs SV calls*; a raw segment count is a weak proxy) |
| WGD rule (PURPLE) | **>10 autosomes with major-allele CN >1.5** | PURPLE README |
| WGD rule (Bielski/FACETS) | **>50% autosomal genome with nMajor ≥2** | [Bielski 2018](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC6072608/fullTextXML) |
| WGD rule (PCAWG) | ploidy vs LOH-fraction separation. 98.7% agreement with the major-allele-mode definition | [Dentro et al.](https://www.biorxiv.org/content/10.1101/312041v5.full) |
| FACETS fit QC | low fraction genome diploid; high dipLogR (many hom-dels); high ploidy; hypersegmentation; large subclonal fraction; purity = 0.3/NA. Thresholds not published | [FACETS QC criteria](https://bandla-chai.gitbook.io/facets-preview/facets-qc-criteria) |
| ABSOLUTE visual QC | CN peaks near integers, tallest at 1/2/4, lowest near 0 | [GenePattern](https://www.genepattern.org/analyzing-absolute-data) |

### Inferences
- **Fraction of genome at total CN 0:** PURPLE's 0.3%-of-windows rule is the only published threshold found. Large homozygous losses are biologically implausible because they remove essential genes. A check like "total CN 0 over > X Mb or > 0.3% of genome → suspect solution, ploidy probably under-called or purity mis-set" is defensible, citing PURPLE. Combined with low purity, this is the deep-deletion failure Onca already saw.
- **LOH fraction extremes:** no explicit LOH-fraction threshold was found. PCAWG uses ploidy vs LOH fraction jointly to place WGD. A sample with high LOH and ploidy ~2 is a classic "near-haploid then doubled" or mis-fit candidate. Treat as an informative pattern, not a pass/fail.
- **Recommended solution-only QC set for Onca** (all computable without BAF): recomputed vs reported ploidy; ploidy in [1.5, 5.5]; purity ≥0.2 and not at a search bound; non-aberrant flag (ASCAT 0.03/0.005); percentzero >0.02; percOddEven (low values plus all-even states → "could be halved", WGD ambiguous); fraction of genome total CN 0 (PURPLE 0.3%); WGD under 2–3 definitions (PURPLE / Bielski / ploidy-LOH), flagging when they disagree; ASCAT goodness of fit if supplied (>80).

### Gaps
- No published threshold was found for "fraction of genome at implausible states" beyond PURPLE polyclonal proportion and ASCAT goodness of fit.
- FACETS QC numeric thresholds are in source code not retrieved.

## 4. How clinical-grade pipelines report purity/ploidy confidence or failure

### Takeaway
Clinical and production pipelines use **categorical QC flags plus a numeric purity**, sometimes with a near-optimal range. They do not give a probabilistic confidence. PURPLE is the most transparent: PASS/WARN/FAIL plus min/max purity and ploidy. FoundationOne gates on tumour content and caveats CNA sensitivity below 25%.

### Cited Findings
- **PURPLE** writes a QC status (PASS, or one or more of FAIL_NO_TUMOR, FAIL_CONTAMINATION, FAIL_TINC, WARN_LOW_PURITY, WARN_DELETED_GENES, WARN_HIGH_COPY_NUMBER_NOISE, WARN_GENDER_MISMATCH, WARN_TINC), the fit method, and purity/ploidy min–max across near-optimal candidates. Under WARN_DELETED_GENES or WARN_HIGH_COPY_NUMBER_NOISE, deletion drivers are reported only if supported by SVs on both sides (or near a centromere/telomere and <10 Mb). — [PURPLE README](https://raw.githubusercontent.com/hartwigmedical/hmftools/master/purple/README.md)
- **FoundationOne CDx:** specimen minimum 20% tumour nuclei, optimum 30%. Label caveat on decreased CNA sensitivity at <25% tumour. ERBB2 amplification is reported relative to tumour ploidy (CN equal to 4, i.e. baseline ploidy + 2, triggers reflex testing). This shows CN calls are interpreted relative to ploidy. — [F1CDx technical label](https://www.foundationmedicine.com/sites/default/files/media/documents/2023-11/RAL-0003-24%20F1CDx%20Technical%20Label%20%28P170019_S048%29_Clean.pdf); [Frontiers 2024](https://www.frontiersin.org/articles/10.3389/fonc.2024.1328512/full)
- **MSK-IMPACT/FACETS:** internal FACETS QC (facets-preview) applies the pass/fail criteria listed in §3. — [FACETS QC criteria](https://bandla-chai.gitbook.io/facets-preview/facets-qc-criteria)
- **ABSOLUTE:** call status (called / non-aberrant / insufficient purity / polygenomic) plus analyst override of the top-ranked model. — [Carter 2012](https://pmc.ncbi.nlm.nih.gov/articles/PMC4383288/); [GenePattern](https://www.genepattern.org/analyzing-absolute-data)

### Inferences
- A verdict modelled on PURPLE (PASS / WARN_x / FAIL_x with named reasons) plus an "ambiguity range" (is the doubled/halved alternative plausible?) fits clinical precedent and is explainable in a report.

### Gaps
- How MSK-IMPACT clinical reports display FACETS purity/ploidy to clinicians was not found.
- The F1CDx report's own purity/ploidy fields and failure wording were not retrieved.

## 5. Agreement between purity estimators (expected spread)

### Takeaway
Purity estimators agree well on ranking within a cancer type but differ systematically in level. **ABSOLUTE runs ~13–19 points lower than ESTIMATE, LUMP and IHC on average.** IHC correlates worst and is described as "qualitative". A QC check should compare purity to an expectation using method-specific baselines and wide tolerances. Aran's CPE normalises methods before taking the median for this reason.

### Cited Findings
- Aran et al. 2015: 9,364 tumours across 21 TCGA cancer types. Means: ESTIMATE 81.1±13.9%, LUMP 76.1±16.1%, IHC 75.7±21.2%, ABSOLUTE 62.3±19.9%. DNA-, RNA- and methylation-based methods "agree highly in most cancer types". IHC correlations are lower in all types but positive, suggesting IHC gives "a qualitative estimation of purity". — [Aran et al. 2015](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC4671203/fullTextXML)
- **CPE method:** each method is normalised to a common mean/SD (75.3±18.9%), and CPE is the median of normalised values. It requires ≥2 estimates. The authors call the normalisation target arbitrary. — [Aran et al. 2015](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC4671203/fullTextXML)
- PCAWG consensus purity "correlate[s] strongly" with Aran's cross-omics purity (Fig. S1 shows Pearson correlations vs ESTIMATE, ABSOLUTE, LUMP, H&E; coefficients not in retrieved text). — [Dentro et al.](https://www.biorxiv.org/content/10.1101/312041v5.full)

### Inferences
- For an ASCAT purity, the most comparable published reference is ABSOLUTE (both SNP/CN-based), not CPE or pathology. Onca could flag purity that differs from ABSOLUTE/CPE for the same TCGA sample by more than ~0.2. This tolerance is a judgement call based on the ~14–21-point SDs above, not a published threshold.
- A large purity discrepancy between two CN-based callers is itself a marker of a doubled/halved solution switch. Under the same-ladder relationship, doubling ploidy is generally accompanied by a purity change.

### Gaps
- Numeric pairwise correlation coefficients (e.g. ABSOLUTE vs ESTIMATE r) were not stated in the retrieved Aran text; they are in Fig./Supp. tables.
- ASCAT-vs-ABSOLUTE purity concordance on TCGA was not found in this pass. Onca's own validation data may be the best source.
