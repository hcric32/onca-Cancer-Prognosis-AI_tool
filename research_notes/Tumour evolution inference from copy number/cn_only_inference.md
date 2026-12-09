# Tumour-evolution inference from allele-specific copy number alone (no mutations)

Compiled 2026-11-20. Scope: what can be inferred from ASCAT/TCGA-style segments (nMajor, nMinor, purity, ploidy, WGD call), with no SNVs, about history and trajectory.

**How the sources were checked.** Many full texts (PMC, nature.com, link.springer.com) could not be fetched because of bot checks and login redirects. Facts marked [abstract/search-verified] were checked in this session against an abstract or a repository record. Facts marked [prior knowledge, verify] come from my training knowledge of the primary paper and need checking against the full text before Onca relies on them. DOIs are given so they can be checked.

**Key cross-cutting caveat.** Several well-known "timing" methods actually depend on SNV VAFs and are **not** CN-only. These are Gerstung 2020 / PCAWG MutationTimeR, Purdom 2013 cancerTiming, CNAqc, and the ordering inputs to the PCAWG league model. Onca's CN-only design excludes them unless mutation calls are added.

---

## 1. Timing LOH/gains/losses relative to WGD from allele states alone

### Takeaway
In a WGD+ tumour you can usually tell from integer allele states, by parsimony, whether an event came before or after WGD:
- 2:0 means LOH before WGD.
- Odd states (3:2, 2:1, 1:0, 3:1) need at least one event after WGD.
- 4:2 suggests a gain before WGD.

This is cheap, single-sample and works on SNP-array segments. It is a **parsimony inference, not an observation**. It cannot be applied to WGD− tumours. It is ambiguous for copy-neutral LOH, high-level states and subclonal segments, and it gives only relative order ("before/after WGD"), not real time.

### Cited findings
- **Bielski et al. 2018 (MSK-IMPACT, targeted panel + FACETS).** WGD was called in tumours with ≥50% of the autosomal genome at major copy number (MCN) ≥2. WGD was found in ~30% of 9,692 advanced cancers. WGD arose early, after an antecedent transforming driver. Of 73,545 arm/chromosome-level heterozygous losses in WGD+ tumours, ~70% arose after WGD. WGD predicted worse outcome independent of clinical factors. This shows allele-state timing works even on panel-derived allele-specific CN. Nat Genet 50:1189, doi:10.1038/s41588-018-0165-1 [abstract/search-verified] — [PubMed](https://pubmed.ncbi.nlm.nih.gov/30013179/); [Nature](https://www.nature.com/articles/s41588-018-0165-1)
- **López et al. 2020 (TRACERx/TCGA).** Simulations indicate WGD can be selected to mitigate the irreversible, ratchet-like accumulation of deleterious alterations in LOH regions, if those alterations occur at a high enough rate. WGD is enriched in LOH-heavy tumour types (lung squamous, TNBC). Negative selection against homozygous loss of essential genes is seen **before but not after** WGD. Nat Genet 52:283–293, doi:10.1038/s41588-020-0584-7 [abstract/search-verified] — [Glasgow eprint](https://eprints.gla.ac.uk/218524); [Nature PDF](https://www.nature.com/articles/s41588-020-0584-7.pdf)
- **López 2020, logic detail [prior knowledge, verify].** In WGD+ tumours, LOH segments with 2:0 (two copies of one parental allele) are classed as pre-WGD. LOH at 1:0 is classed as post-WGD, because it needs loss of both copies of one parental allele after doubling. Full method text was not retrieved — [Nature](https://www.nature.com/articles/s41588-020-0584-7)
- **Watkins et al. 2020.** Multi-sample phasing of 1,421 samples from 394 tumours found that most recurrent losses probably occurred **before** WGD. WGD was clonal in 49% of tumours. Subclonal HLA LOH and 8p loss to a single copy recurred even in WGD tumours, which indicates ongoing remodelling after WGD. Nature 587:126–132, doi:10.1038/s41586-020-2698-6 [abstract/search-verified] — [Crick](https://www.crick.ac.uk/research/publications/pervasive-chromosomal-instability-and-karyotype-order-in-tumour-evolution); [eScholarship](https://escholarship.org/uc/item/88c165bn)
- **Bielski vs Watkins: an apparent contradiction.** Bielski reports ~70% of heterozygous losses post-WGD (advanced cancers, panel data, counts of all arm-level losses). Watkins reports most *recurrent* losses pre-WGD. The two may be counting different things: all events versus recurrent/selected ones. Onca must state which quantity it reports — [Bielski](https://pubmed.ncbi.nlm.nih.gov/30013179/); [Watkins](https://www.crick.ac.uk/research/publications/pervasive-chromosomal-instability-and-karyotype-order-in-tumour-evolution)
- **Carter et al. 2012, ABSOLUTE [prior knowledge, verify].** Fits purity/ploidy plus karyotype models. It introduced the idea that, in WGD+ genomes, homozygous allelic states (e.g. 2:0) reflect LOH before doubling. It enabled pan-cancer WGD and timing analysis on SNP6 arrays. Nat Biotechnol 30:413, doi:10.1038/nbt.2203 — [doi](https://doi.org/10.1038/nbt.2203)
- **Zack et al. 2013 (TCGA SNP6 + ABSOLUTE) [prior knowledge, verify].** ~37% of tumours had WGD. Allelic states were used to infer that many SCNAs, especially losses, preceded WGD in some tumour types. Nat Genet 45:1134, doi:10.1038/ng.2760 — [doi](https://doi.org/10.1038/ng.2760)
- **Dewhurst et al. 2014 [prior knowledge, verify].** In colorectal cancer, WGD was an early event that promotes later CIN (tolerance of tetraploidy), and it was associated with poor relapse-free survival. This is the mechanistic basis for treating WGD as a CIN "accelerant". Cancer Discov 4:175, doi:10.1158/2159-8290.CD-13-0285 — [doi](https://doi.org/10.1158/2159-8290.CD-13-0285)

### Inferences

**State-to-history table** (WGD+ tumour, clonal integer states, parsimony rule):

| Allele state | Most parsimonious history |
|---|---|
| 2:2 | No event (doubled 1:1) |
| 2:0 | LOH (1:0) **before** WGD |
| 4:2 | Gain (2:1) **before** WGD |
| 4:0 | LOH before WGD, then gain; or two WGDs on an LOH background |
| 3:2 / 2:1 | Single gain / loss **after** WGD |
| 1:0 | Two losses of one parental allele **after** WGD |
| 3:1, 3:0 | At least two post-WGD events, or mixed pre/post |
| 0:0 | Homozygous deletion; timing ambiguous |

**Remaining ambiguities:**
- **Equifinality.** 2:0 can also arise post-WGD by losing both copies of one homologue. This is less parsimonious but plausible under high CIN.
- **Copy-neutral LOH before WGD (2:0 → 4:0).** It looks like a gain on an LOH background.
- **No timing for WGD− tumours.** A 2:0 state in a non-WGD tumour is CN-LOH, and its timing is unrecoverable.
- **Subclonal segments.** These are forced to integer states (ASCAT is clonal-only), which creates spurious odd states.
- **Calling errors.** Purity/ploidy fitting errors (e.g. a diploid vs tetraploid solution) flip the entire timing.
- **Gains.** Timing gains precisely, beyond a coarse pre/post-WGD split, needs SNV multiplicities (Gerstung 2020).

**For Onca.** Event-level pre/post-WGD classification is feasible from existing TCGA ASCAT inputs. The natural validation truth is TRACERx/PCAWG multi-region or SNV-timed events.

### Gaps
- No published per-segment accuracy (e.g. % concordance of CN-only parsimony timing against SNV-based timing) was found in this session. PCAWG (Gerstung 2020) could serve as truth, because it timed gains with SNVs.
- López 2020's exact segment classification rules and thresholds were not retrieved (paywall / bot block).

---

## 2. Clonal vs subclonal copy number from a single sample

### Takeaway
Single-sample subclonal CN can be inferred only by tools that model a segment as a mixture of two integer states using BAF and logR: Battenberg, HATCHet/HATCHet2 and FACETS (partially). It is most reliable on WGS. The TCGA ASCAT segments Onca uses are **clonal-only** by construction. They cannot reveal subclonal CN; subclonality appears only as noise or as non-integer fits. Onca therefore cannot currently report subclonal CN burden without re-calling from raw data.

### Cited findings
- **HATCHet2 (Myers et al. 2024).** Infers haplotype- and clone-specific CN jointly from one or more bulk samples. It introduces the mhBAF statistic for "mirrored-subclonal" CNAs and uses variable-width bins based on reads covering heterozygous germline SNPs. It improves focal detection and outperforms HATCHet and other callers in simulated single- and multi-sample data. Applied to 10 prostate cancer patients. Genome Biol 25:130, doi:10.1186/s13059-024-03267-x [abstract/search-verified] — [Springer](https://link.springer.com/10.1186/s13059-024-03267-x); [Princeton](https://collaborate.princeton.edu/en/publications/hatchet2-clone-and-haplotype-specific-copy-number-inference-from-/)
- **HATCHet (Zaccaria & Raphael 2020).** Fits WGD and no-WGD solutions in parallel and defers the choice until clone proportions are inferred. Designed for multi-sample WGS/WES. Nat Commun 11:4301, doi:10.1038/s41467-020-17967-y [search-verified] — [PMC](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC7468132/)
- **CNAqc (Antonello et al. 2024).** Validates clonal and subclonal CNAs by combining allele-specific CN, purity **and somatic mutations**: the expected VAF peaks per allele state. It outputs a pass/fail score under a purity tolerance. Validated with single-cell data and simulations, applied to >4,000 TCGA/PCAWG samples, and used in Genomics England QC. **It requires mutations, so it is not CN-only.** It is relevant only as a QC truth source. Genome Biol 25:38, doi:10.1186/s13059-024-03170-5 [abstract/search-verified] — [Springer](https://link.springer.com/article/10.1186/s13059-024-03170-5)
- **Battenberg (Nik-Zainal et al. 2012) [prior knowledge, verify].** Phases heterozygous SNPs (impute2/Beagle). For each segment, it tests whether the BAF fits a single clonal integer state. If not, it fits a mixture of two adjacent states and reports the fraction of cells in each. Built for WGS, and it was a core caller in PCAWG. Cell 149:994, doi:10.1016/j.cell.2012.04.024 — [doi](https://doi.org/10.1016/j.cell.2012.04.024)
- **ASCAT (Van Loo et al. 2010) [prior knowledge, verify].** Clonal integer allele-specific CN plus purity/ploidy, originally for SNP arrays. The TCGA ASCAT segments are this output, with no subclonal model. PNAS 107:16910, doi:10.1073/pnas.1009843107 — [doi](https://doi.org/10.1073/pnas.1009843107)
- **PCAWG ITH (Dentro et al. 2021) [prior knowledge, verify].** Built consensus CN across multiple callers (incl. Battenberg, ABSOLUTE, ACEseq, Sclust, cloneHD, JaBbA). Caller disagreement on purity/ploidy and subclonal segments was substantial, so a consensus/rounding procedure was needed. Subclonal CNAs were widespread. Cell 184:2239, doi:10.1016/j.cell.2021.03.009 — [doi](https://doi.org/10.1016/j.cell.2021.03.009)
- **Single-cell route [prior knowledge, verify].** ASCAT.sc (Van Loo lab) is for scDNA-seq / shallow WGS of single cells. Clonal structure is directly observed there, not inferred, but it is a different data type.

### Inferences
- **Reliability by data type:**
  - **WGS (≥30×):** dense heterozygous SNPs give the best BAF resolution for subclonal fits.
  - **SNP array (SNP6):** BAF is available at ~1M probes. Subclonal fitting is possible in principle (ASCAT/Battenberg-style), but noisier.
  - **WES:** sparse, biased heterozygous SNP coverage, so subclonal CN is unreliable outside large segments.
  - **Targeted panel (FACETS):** clonal states only, at coarse resolution.
- **Subclonal fraction detectability depends on purity.** At low purity, a 20% subclone's CN change produces a tiny BAF shift.

### Gaps
- No head-to-head accuracy figures (subclonal CN sensitivity/precision by platform) were retrieved this session. The PCAWG/Dentro 2021 and HATCHet2 supplements are the places to look.
- Whether TCGA ASCAT v3 releases include any subclonal flag was not confirmed.

---

## 3. Ongoing vs punctuated/historical instability from CN alone

### Takeaway
A single bulk CN profile mostly records **cumulative history**. Distinguishing *ongoing* CIN needs one of these:
- subclonal CN (heterogeneity within the sample; needs a subclonal-aware caller and ideally WGS);
- multiple regions or timepoints, where CN differences between samples are the most direct evidence;
- parallel or convergent events across subclones.

Punctuated events (chromothripsis) cannot be confirmed from CN alone. ShatterSeek requires SV calls. CIN signatures (Drews/Steele) describe the *type* of process, not whether it is still active.

### Cited findings
- **Watkins 2020.** Ongoing CIN produces widespread CN heterogeneity. Parallel events disrupting the same genes in separate subclones (BCL9, MCL1, ARNT, TERT, MYC) occurred in 37% of tumours. Subclonal HLA LOH and 8p loss recurred, consistent with continuous selection. SCNAs are "ordered events that often occur in parallel" through evolution and metastasis. 13 focal SCNAs were enriched in 1,024 metastatic samples vs primaries. Requires **multi-sample** data with phasing — [Crick](https://www.crick.ac.uk/research/publications/pervasive-chromosomal-instability-and-karyotype-order-in-tumour-evolution); [IDEAS/RePEc](https://ideas.repec.org/a/nat/nature/v587y2020i7832d10.1038_s41586-020-2698-6.html)
- **Frankell et al. 2023, TRACERx421 (1,644 regions, 421 patients).**
  - Subclonal WGD was detected in 19% of tumours.
  - **Subclonal, but not truncal, WGD** was associated with shorter disease-free survival.
  - CN heterogeneity was associated with extrathoracic relapse within 1 year.
  - The method ParallelGDDetect estimates numbers of truncal and subclonal WGDs.

  Nature 616:525, doi:10.1038/s41586-023-05783-5 [abstract/search-verified] — [doi](https://dx.doi.org/10.1038/s41586-023-05783-5); [White Rose](https://eprints.whiterose.ac.uk/id/eprint/200023/)
- **Bakir et al. 2023 (126 NSCLC with metastasis).** Reported no significant difference in WGD status, wGII, LOH fraction or TMB in the comparison shown in the snippet. The exact comparison groups could not be confirmed. Nature 616:534, doi:10.1038/s41586-023-05729-x [search-verified, partial] — [PubMed](https://pubmed.ncbi.nlm.nih.gov/37046096/)
- **Jamal-Hanjani et al. 2017, TRACERx100 [prior knowledge, verify].** The fraction of subclonal SCNAs (multi-region) was associated with increased risk of recurrence or death; subclonal SNV burden was not. NEJM 376:2109, doi:10.1056/NEJMoa1616288 — [doi](https://doi.org/10.1056/NEJMoa1616288)
- **Steele et al. 2022 (TCGA 9,873 cancers, SNP6/ASCAT).** 21 CN signatures, 17 attributed to WGD, aneuploidy, LOH, HRD, chromothripsis and haploidisation. Signatures from segments alone; works on arrays. Nature 606:984, doi:10.1038/s41586-022-04738-6 [abstract/search-verified] — [UCL](https://discovery.ucl.ac.uk/cgi/export/eprint/10150964/HTML/discovery-eprint-10150964.html); [PMC](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC9242861/)
- **Drews et al. 2022.** Pan-cancer compendium of 17 CIN signatures (Nature 606:976, doi:10.1038/s41586-022-04789-9), already in Onca — [search-verified](https://discovery.ucl.ac.uk/cgi/export/eprint/10150964/HTML/discovery-eprint-10150964.html)
- **Cortés-Ciriano et al. 2020, ShatterSeek [prior knowledge, verify].** Chromothripsis calling requires SV breakpoints (clustered interleaved SVs, fragment-join randomness), as well as CN oscillation between 2–3 states. CN oscillation alone yields false positives (e.g. from serial events). This was PCAWG WGS-only. Nat Genet 52:331, doi:10.1038/s41588-019-0576-7 — [doi](https://doi.org/10.1038/s41588-019-0576-7)

### Inferences
- **What Onca can say CN-only, single sample:** "Profile consistent with [WGD-associated / HRD-like / chromothripsis-like oscillation] history". It should flag chromothripsis as *suspected* only.
- **What Onca cannot say:** "instability is ongoing". That needs subclonal CN calls or multi-sample input.
- **One weak single-sample proxy:** many odd post-WGD states plus a high wGII may suggest prolonged CIN after WGD. Use it as a heuristic only, with no published validation found.

### Gaps
- No validated single-sample, CN-only "ongoing CIN" classifier was found. The FISH/single-cell "karyotypic heterogeneity" literature would be the truth source.

---

## 4. Multi-sample CN phylogenetics

### Takeaway
MEDICC2 is the mature, CN-only, WGD-aware tool for bulk multi-region and single-cell allele-specific CN. It outputs:
- a tree;
- ancestral CN profiles at internal nodes;
- per-branch events, including WGD per lineage (clonal vs subclonal WGD);
- pairwise minimum-event distances.

Other tools in this space:
- **HATCHet2:** calls clones jointly, but its clone tree is not a full event-history model.
- **CONET / SCICoNE:** single-cell only.
- **TUSV:** requires SVs.
- **PICNIC:** a SNP-array CN caller, not a phylogeny tool.

### Cited findings
- **MEDICC2 (Kaufmann et al. 2022).**
  - Builds phylogenies from allele-specific SCNAs using the minimum-event distance: the minimum number of LOH, WGD and segmental gain/loss events of arbitrary size needed to turn one genome into another.
  - Processes both haplotypes jointly while respecting chromosome boundaries. WGD is modelled as a gain applied to all non-zero segments.
  - Validated on simulations and multiple data types from 2,780 tumours, with accurate inference of phylogenies, clonal and subclonal WGD, and ancestral CN states.
  - CC BY 4.0. Genome Biol 23:241, doi:10.1186/s13059-022-02794-9 [abstract/search-verified] — [Crick](https://www.crick.ac.uk/research/publications/medicc2-whole-genome-doubling-aware-copy-number-phylogenies-for-cancer-evolution); [UCL](https://discovery.ucl.ac.uk/id/eprint/10160816/); [MDC PDF](https://edoc.mdc-berlin.de/id/eprint/22818/1/22818oa.pdf)
- **MEDICC2 details [prior knowledge, verify]:**
  - Input is a TSV of sample/chrom/start/end/cn_a/cn_b. It accepts unphased major/minor CN, though phased input, e.g. from refphase, is preferred.
  - Can run total-CN only.
  - Single-sample WGD detection compares the event distance to a diploid normal with and without a WGD.
  - The repository was on Bitbucket (schwarzlab/medicc2) and is pip/conda installable. The GitHub URL tried this session returned 404.
- **Origin of the CNT model.** MEDICC (Schwarz et al. 2014, PLoS Comput Biol) introduced the copy-number transformation (CNT) model, where a contiguous gain or loss is one event. Even the small-parsimony problem (ancestral states on a fixed tree) has no known efficient solution [search-verified] — [PMC7355291](https://pmc.ncbi.nlm.nih.gov/articles/PMC7355291); [PMC10120719](https://pmc.ncbi.nlm.nih.gov/articles/PMC10120719/)
- **Lazac / ZCNT relaxation.** Allows zero-copy regions to be amplified or deleted. Reported phylogenies more consistent with CN clones and SNVs in breast/ovarian data — [PMC10120719](https://pmc.ncbi.nlm.nih.gov/articles/PMC10120719/)
- **SCICoNE.** Statistical model + MCMC for single-cell CN from shallow WGS. Reconstructs CNA event histories on a tree and was benchmarked against 8 methods (Bioinformatics 2025) — [PMC11897432](https://pmc.ncbi.nlm.nih.gov/articles/PMC11897432)
- **CONET.** Copy Number Event Tree for single-cell data, in which tree nodes are (possibly overlapping) CN events (bioRxiv 2021; published Genome Biol 2022 [prior knowledge, verify]) — [bioRxiv](https://www.biorxiv.org/content/biorxiv/early/2021/04/24/2021.04.23.441204.full.pdf)
- **MEDICC-based approaches are described as the current gold standard** for single-cell CNA lineage trees (DICE paper) — [par.nsf.gov](https://par.nsf.gov/servlets/purl/10518671)
- **HATCHet2.** Outputs clone-specific, haplotype-specific CN across samples, and the clone proportions in each sample. Mirrored-subclonal CNAs are evidence of parallel or convergent evolution — [Springer](https://link.springer.com/10.1186/s13059-024-03267-x)
- **TUSV / TUSV-ext (El-Kebir/Schwartz labs) [prior knowledge, verify].** Deconvolves multi-sample bulk data into a phylogeny using **both CN and SVs** (and SNVs in -ext). Not usable on CN segments alone.
- **PICNIC (Greenman et al. 2010, Biostatistics) [prior knowledge, verify].** An HMM allele-specific CN caller for Affymetrix SNP6 used by the Sanger CGP. **It is not a phylogenetic method**, so the brief's listing is a category error.

### Inferences
- **For Onca's primary vs relapse/metastasis use case:** MEDICC2 on ASCAT major/minor segments from ≥2 samples per patient is directly usable, without mutations. Outputs to expose:
  - shared (trunk) vs private events;
  - WGD on the trunk vs on one branch;
  - the minimum-event distance as a "divergence" measure;
  - recurrent private focal events, e.g. amplifications in the relapse sample.
- **Validation truth:** TRACERx multi-region data (CN plus SNV phylogenies) or PCAWG multi-sample data.

### Gaps
- MEDICC2 accuracy figures (e.g. RF distance, WGD detection F1) were not retrieved, because full-text access was blocked. They are in the Genome Biol paper and its supplement.

---

## 5. Multiple WGD rounds and WGD timing from CN alone

### Takeaway
A WGD call from CN alone is robust. Simple rules work: ≥50% of the autosomes at MCN ≥2 (Bielski), or ploidy >~2.7–3 plus LOH-adjusted rules. MEDICC2's distance-based single-sample test is a more principled alternative.

Further inferences are weaker:
- **Second WGD:** suggested by majority states of 4:x and 4:0/4:4 patterns. It is also inferable by MEDICC2, but it is confounded by purity/ploidy errors.
- **When WGD happened in real time:** not inferable from CN alone. The CN-only proxy is the relative fraction of events pre- vs post-WGD. Absolute or molecular-time WGD timing needs SNV multiplicities (Gerstung 2020).

### Cited findings
- **Bielski 2018 WGD rule (MCN ≥2 on ≥50% of the autosomes).** It is panel-compatible — [Nature](https://www.nature.com/articles/s41588-018-0165-1)
- **Gerstung 2020.** WGD appears as a single event, because the mutation-time estimates of many gains cluster together. Gains are late in lung, melanoma and papillary kidney cancers, while breast, ovarian and colorectal cancers show broad windows of CIN. This timing uses **SNV multiplicities on WGS** and is not CN-only. Nature 578:122, doi:10.1038/s41586-019-1907-7 [search-verified] — [Crick](https://www.crick.ac.uk/research/publications/the-evolutionary-history-of-2658-cancers); [MIT PDF](https://compbio.mit.edu/publications/Gerstung_Nature_20.pdf)
- **Frankell 2023 ParallelGDDetect.** Estimates the number of truncal and subclonal WGDs in multi-region data — [doi](https://dx.doi.org/10.1038/s41586-023-05783-5)
- **MEDICC2.** Infers clonal and subclonal WGD, and models WGD as an explicit event that can occur more than once — [Crick](https://www.crick.ac.uk/research/publications/medicc2-whole-genome-doubling-aware-copy-number-phylogenies-for-cancer-evolution)
- **HATCHet.** Tests WGD vs no-WGD solutions explicitly — [PMC](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC7468132/)

### Inferences
- **A fraction-based CN-only timing proxy:** pre-WGD LOH fraction vs post-WGD odd-state fraction. It orders WGD as "early" (few pre-WGD events) or "late" (many pre-WGD LOH) relative to other SCNAs. This is the logic of López, Watkins and Bielski.
- **Double-WGD calls need care.** Purity/ploidy degeneracy (ploidy ~4 vs ~8 solutions) makes them the least reliable CN-only claim. Onca should require high confidence and report the ploidy solution.

### Gaps
- No published concordance of CN-only double-WGD calls against an independent truth was found this session.

---

## 6. CN-only evolutionary ordering across cohorts

### Takeaway
Cross-sectional ordering methods work on binary events, e.g. "arm 3p loss present", "WGD present", "chr8q gain". CN-only inputs are therefore possible:
- **Oncogenetic trees, CBN, CAPRI/TRONCO, Mutual Hazard Networks:** order events by co-occurrence and implied precedence.
- **PCAWG league model (Gerstung 2020):** used clonal/subclonal and early/late labels that were derived **from SNVs**.

A CN-only ordering is feasible using pre/post-WGD and clonal/subclonal labels (from section 1). Watkins 2020's "karyotype order" is the closest published precedent, but it used multi-sample data.

### Cited findings
- **Gerstung 2020.** Reconstructed relative event ordering across 38 cancer types from WGS. Ordering details (league model) were not retrieved in this session — [Crick](https://www.crick.ac.uk/research/publications/the-evolutionary-history-of-2658-cancers)
- **League model and cancerTiming [prior knowledge, verify].**
  - The PCAWG league model ranks events per tumour type from pairwise "A before B" comparisons in each sample, much like a Bradley–Terry ranking.
  - The pairwise relations came from clonal vs subclonal and early vs late (SNV-timed) status.
  - Purdom et al. 2013 (Bioinformatics, doi:10.1093/bioinformatics/btt546; R package cancerTiming) times gains from SNV allele frequencies, so it is not CN-only.
- **Watkins 2020.** SCNAs are "established as ordered events", with recurrent losses typically before WGD — [Crick](https://www.crick.ac.uk/research/publications/pervasive-chromosomal-instability-and-karyotype-order-in-tumour-evolution)
- **Cross-sectional models [prior knowledge, verify].**
  - Desper et al. 1999 oncogenetic trees were originally built on **CGH copy-number** events, so a CN-only precedent exists. J Comput Biol 6:37.
  - CAPRI (Ramazzotti et al. 2015, Bioinformatics, doi:10.1093/bioinformatics/btv296) and TRONCO (De Sano et al. 2016, Bioinformatics) infer probabilistic causation from binary alteration matrices.
  - Mutual Hazard Networks (Schill et al. 2020, Bioinformatics, doi:10.1093/bioinformatics/btz513) allow inhibitory as well as promoting dependencies.
  - All four accept arm/focal CN events as binary features.

### Inferences
- **Proposed Onca pipeline:** binarise arm and focal events per TCGA tumour type → per tumour, derive pairwise orderings (pre-WGD 2:0 LOH precedes WGD, which precedes post-WGD odd-state events) → aggregate with a Bradley–Terry model → validate against PCAWG SNV-timed orderings (Gerstung 2020). This would be partly novel, a CN-only analogue of the league model.
- **Inference only:** cross-sectional models infer population-level tendencies, not individual histories. They are sensitive to selection bias and to inter-tumour heterogeneity (multiple pathways).

### Gaps
- No published CN-only Bradley–Terry ordering was found. Whether TRONCO/CAPRI are still maintained in 2026 was not checked.

---

## 7. What is available as tools today vs only in papers

### Takeaway
Ready-to-run, CN-only tools that work on Onca's existing inputs:
- MEDICC2 (multi-sample or single-sample WGD; ASCAT segments OK);
- the CIN signature tools Onca already uses (CINSignatureQuantification for Drews, SigProfilerExtractor-CNV for Steele);
- WGD rules (Bielski), as a simple implementation.

Tools that need raw data (BAM/BAF) or extra inputs: Battenberg, HATCHet2, FACETS, CNAqc (mutations), ShatterSeek (SVs), TUSV (SVs), ParallelGDDetect (multi-region TRACERx pipeline) and MutationTimeR (SNVs).

| Inference | CN-only? | Single sample? | Platform | Tool available |
|---|---|---|---|---|
| WGD call | Yes | Yes | Array/WES/WGS/panel | Rule (Bielski); MEDICC2; ASCAT/ABSOLUTE ploidy |
| Pre/post-WGD timing of LOH/losses | Yes (parsimony) | Yes | Array OK | No dedicated tool; implement (López/Watkins logic); MEDICC2 ancestral states |
| Real/molecular timing of gains & WGD | **No** (SNVs) | Yes | WGS best | MutationTimeR (Gerstung 2020), cancerTiming |
| Subclonal CN | Needs BAF/logR re-calling | Yes | WGS best; array possible; WES weak | Battenberg, HATCHet2, FACETS |
| CN validation | **No** (mutations) | Yes | WES/WGS | CNAqc |
| Ongoing CIN | Yes, if multi-sample | Weak | Multi-region | MEDICC2 + refphase; Watkins pipeline |
| Subclonal WGD | Yes | Multi-region | WES/WGS | MEDICC2; ParallelGDDetect (TRACERx) |
| Chromothripsis | **No** (SVs) | Yes | WGS | ShatterSeek |
| CN phylogeny | Yes | **Multi-sample** | Any allele-specific | MEDICC2; Lazac; HATCHet2 (clones); CONET/SCICoNE (single-cell) |
| Cohort ordering | Yes (binary events) | Cohort | Any | TRONCO/CAPRI, MHN, oncotree; league model (paper only) |

### Cited findings
- MEDICC2 tool and validation on 2,780 tumours — [Crick](https://www.crick.ac.uk/research/publications/medicc2-whole-genome-doubling-aware-copy-number-phylogenies-for-cancer-evolution)
- HATCHet2 release — [Springer](https://link.springer.com/10.1186/s13059-024-03267-x)
- CNAqc requires mutations — [Springer](https://link.springer.com/article/10.1186/s13059-024-03170-5)
- Subclonal WGD prognostic in TRACERx421 — [doi](https://dx.doi.org/10.1038/s41586-023-05783-5)

### Inferences
- **Aggression/resistance claims with the strongest independent evidence that Onca can make CN-only:**
  - WGD presence (Bielski: prognosis independent of clinical factors);
  - SCNA heterogeneity / subclonal WGD (TRACERx; needs multi-region);
  - CIN signatures (Drews: predicted drug response; already implemented).

  "Where the tumour is heading" from a single CN snapshot has weak direct evidence. Multi-sample divergence (MEDICC2) is the defensible route.

### Gaps
- Exact current repository locations, versions and maintenance status (2025–2026) of MEDICC2, refphase, ParallelGDDetect, TRONCO and SCICoNE were not verified (the MEDICC2 GitHub URL returned 404).
- Schwarz/Van Loo reviews of CN phylogenetics from 2020–2025 were not retrieved this session.
