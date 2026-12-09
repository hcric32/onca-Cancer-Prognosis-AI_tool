# Mutation-dependent tumour-evolution inference (SNV/indel + allele-specific CN) and the tool-landscape gap

Scope note: these notes cover inferences that need somatic point mutations alongside allele-specific copy number (major/minor CN, purity, ploidy, WGD). Research done 2026-11-20 with about 17 search/fetch calls. Where a fact comes from search-result summaries rather than a full-text read, that is noted. Items recalled from background knowledge but not re-verified this session are kept out of "Cited Findings" and listed under "Gaps" with a flag.

---

## 1. Timing copy-number gains and WGD from mutation multiplicity (MutationTimeR, GRITIC, AmplificationTimeR, early/late clonal classes)

### Takeaway
To get real (relative) timing of gains and WGD, you need point mutations: SNVs that fall in a gained segment act as a molecular clock. The share of them on 2+ copies versus 1 copy gives the fraction of "mutation time" that passed before the gain. Copy number alone gives at most the order of events (e.g. LOH before or after WGD). The standard tools (MutationTimeR, GRITIC, AmplificationTimeR) are built and validated on WGS. GRITIC states explicit minimums: at least 20 SNVs per segment and at least 5 reads per clonal copy. WES and panels give too few mutations per segment to time individual gains.

### Cited Findings
- Gerstung et al. 2020, "The evolutionary history of 2,658 cancers", Nature 578:122–128, DOI 10.1038/s41586-019-1907-7 (PCAWG). It analysed WGS of 2,778 samples from 2,658 donors across 38 cancer types and timed WGD and other large events by comparing mutation counts on duplicated vs non-duplicated alleles. Clock-like signatures map mutation time to approximate real time. Example: in ovarian adenocarcinoma, WGD occurs on average about 8 years before diagnosis. 2,116 samples had gains suitable for timing. Drivers can precede diagnosis by years to decades. — [Springer record](https://link.springer.com/10.1038/s41586-019-1907-7); [Gerstung PDF](https://compbio.mit.edu/publications/Gerstung_Nature_20.pdf); [CRUK summary](https://www.cruk.cam.ac.uk/?p=18836)
- **MutationTimeR inputs.** It takes a VCF of SNVs/MNVs/indels with tumour read counts (AD/DP or t_alt_count/t_ref_count), plus a GRanges of CN segments with `major_cn`, `minor_cn` and `clonal_frequency` (purity). Subclonal clusters (cluster, n_ssms, proportion) are optional. — [GitHub gerstung-lab/MutationTimeR](https://github.com/gerstung-lab/MutationTimeR)
- **MutationTimeR outputs.** Each mutation gets a clonal state (CLS): "clonal [early]", "clonal [late]", "clonal [NA]" or "subclonal". Each gain gets a timing with 95% CI, and a second-gain timing for +2 states. Reliability tiers are `***` for +1 gains, `**` for +2 gains (less reliable, rely on order assumptions) and `*` for subclonal gains ("hit-or-miss" per README). Timing is in "mutation time" and is proportional to real time only if the per-bp mutation rate is constant. The README gives no minimum mutation count and no WES/panel guidance. — [GitHub gerstung-lab/MutationTimeR](https://github.com/gerstung-lab/MutationTimeR)
- **GRITIC** (Gain Route Identification and Timing In Cancer). Baker et al. 2024, "The history of chromosomal instability in genome doubled tumors", Cancer Discovery, DOI 10.1158/2159-8290.CD-23-1249. It times gains that lead to complex CN states from a single bulk WGS sample. It uses Bayesian MCMC over all possible "routes" (gain orders), with SNVs on multiple copies as clocks. — [PMC7616501](https://pmc.ncbi.nlm.nih.gov/articles/PMC7616501/)
- **GRITIC data requirements.** It needs WGS. Inputs are PURPLE clonal integer allele-specific CN and DPClust SNV clustering, with kataegis SNVs removed. Thresholds: at least 5 reads per clonal copy (purity-corrected coverage) and at least 20 SNVs per segment. Segments with more than 500 possible routes are excluded. — [PMC7616501](https://pmc.ncbi.nlm.nih.gov/articles/PMC7616501/)
- **GRITIC validation.** It accurately timed complex gains in simulations with realistic purity and coverage, but route probabilities were more sensitive to simulation conditions. Independent check: in multi-sample Hartwig patients, shared gains were timed earlier than sample-unique gains in 78.9% (142/180) of cases. — [PMC7616501](https://pmc.ncbi.nlm.nih.gov/articles/PMC7616501/)
- **GRITIC findings** (6,091 tumours: 1,751 PCAWG primaries and 4,340 Hartwig metastases; 164,062 clonally gained regions). 29.8% of posterior probability on gained segments in WGD tumours fell on non-parsimonious routes. Gains came in punctuated bursts in 33.3% of informative WGD tumours, and 88.7% of those bursts were post-WGD. Some losses (9p, 17p) occur disproportionately before WGD. Code: github.com/VanLoo-lab/gritic. — [PMC7616501](https://pmc.ncbi.nlm.nih.gov/articles/PMC7616501/)
- **AmplificationTimeR.** Jakobsdottir et al. 2024, Bioinformatics, DOI 10.1093/bioinformatics/btae281. It times higher-level gains and infers the most likely order in regions with single gains plus WGD, up to 10+1 without WGD and 10+2 with WGD. It assumes parsimony (per the GRITIC paper), cannot detect co-occurring amplifications, and can occasionally return timing above 1. GitHub: Wedge-lab/AmplificationTimeR. — [PMC11153944](https://pmc.ncbi.nlm.nih.gov/articles/PMC11153944/); [GRITIC paper on parsimony assumption](https://pmc.ncbi.nlm.nih.gov/articles/PMC7616501/); [bioRxiv 2025 follow-up on co-occurring amplifications](https://www.biorxiv.org/content/10.1101/2025.03.31.646456.full.pdf)
- **Panel-scale WGD analysis.** Bielski et al. 2018, Nat Genet, "Genome doubling shapes the evolution and prognosis of advanced cancers", DOI 10.1038/s41588-018-0165-1. It used MSK-IMPACT, a 468-gene panel, on 9,692 advanced cancers. WGD was present in about 30%, called as ≥50% of the autosomal genome with major CN ≥2. About 70% of 73,545 arm/chromosome-level heterozygous losses in WGD+ tumours arose after WGD. WGD was associated with poor prognosis independent of clinical factors, and 46% of WGD arose in TP53-wild-type tumours. WGD followed an antecedent transforming driver. — [Nature](https://www.nature.com/articles/s41588-018-0165-1); [PMC6072608](https://pmc.ncbi.nlm.nih.gov/articles/PMC6072608); [MSK news](https://www.mskcc.org/news/double-jeopardy-gene-sequencing-test-uncovers-new-clues-about-defect-seen-many-tumors)

### Inferences
- **What mutations add beyond CN.** CN alone can say a segment is 2:0 (copy-neutral LOH) or 4:2 in a WGD tumour. It cannot say when within the tumour's lifetime the gain happened, or whether a set of gains happened together. Bielski shows that loss-vs-WGD ordering is partly recoverable from CN states alone. GRITIC and MutationTimeR show that quantitative timing, bursts and non-parsimonious routes need SNV multiplicities.
- **Minimum data.** GRITIC's ≥20 SNVs/segment and ≥5 reads per clonal copy are the clearest published floors. At a typical WGS burden of about 1–10 mutations/Mb, a 10 Mb gained segment has about 10–100 SNVs. An exome (~30–40 Mb total, spread over all segments) usually gives fewer than 20 SNVs per arm-level segment except in hypermutated tumours. Panels cannot time individual segments, but they can still classify a driver as pre- or post-gain from its own VAF and multiplicity.
- **For Onca.** Mutation-based timing should be an optional module that is enabled only when a per-segment SNV count threshold is met. Report "insufficient mutations to time" rather than a number below that. Outputs should carry MutationTimeR-style reliability tiers.
- **Independent-truth options.** These are internal consistency (shared-before-private gains in multi-sample patients, as GRITIC used), simulation, and agreement with PCAWG/Hartwig published timings for the same samples.

### Gaps
- No found source gives a formal benchmark of MutationTimeR accuracy versus mutation count, or a validated WES application. cancerTiming (Purdom et al. 2013) and PURPLE's own timing outputs were not verified this session.
- Background, not verified this session: the TCGA WES WGD-timing work by López et al. 2020 Nat Genet ("Interplay between whole-genome doubling and the accumulation of deleterious alterations in cancer evolution") reportedly used exomes. Check before citing.

---

## 2. Clonal vs subclonal mutations and subclonal reconstruction (PyClone/PyClone-VI, DPClust, PhyloWGS, SciClone, CliP, Pairtree, CONIPHER; PCAWG consensus; benchmarks)

### Takeaway
Clonal versus subclonal calling requires mutation VAFs corrected by local allele-specific CN and purity, giving the cancer cell fraction (CCF). Community benchmarks (SMC-Het 2020; crowd-sourced single-sample benchmark 2024) show accuracy depends strongly on depth, purity and subclone size. Consensus approaches are favoured. Single-region bulk data systematically underestimate subclones. Practical guidance is >60x WGS at high purity, and exomes often lack enough SNVs.

### Cited Findings
- **SMC-Het.** Salcedo et al. 2020, "A community effort to create standards for evaluating tumor subclonal reconstruction", Nat Biotechnol 38:97–107, DOI 10.1038/s41587-019-0364-z (ICGC-TCGA DREAM SMC-Het). It defined metrics, built simulated tumours containing clonal and subclonal mutation types, and benchmarked 580 reconstructions while varying depth, tumour type and variant detection. The task had seven sub-challenges. It notes that no rigorous benchmarking had existed before. — [Nature PDF](https://www.nature.com/articles/s41587-019-0364-z.pdf); [PMC6956735](https://pmc.ncbi.nlm.nih.gov/articles/PMC6956735)
- **2024 follow-up.** "Crowd-sourced benchmarking of single-sample tumor subclonal reconstruction", Nat Biotechnol 2024/2025, DOI 10.1038/s41587-024-02250-y. It benchmarked 31 algorithms on 51 simulated tumours. The full text could not be fetched, so detailed results are not captured here. — [UCLA-hosted PDF](https://qcb.ucla.edu/wp-content/uploads/sites/14/2025/02/s41587-024-02250-y.pdf); [MSK record](https://synapse.mskcc.org/synapse/works/224879)
- **PCAWG consensus.** Dentro et al. 2021, "Characterizing genetic intra-tumor heterogeneity across 2,658 human cancer genomes", Cell 184(8):2239–2254.e39, DOI 10.1016/j.cell.2021.03.009. 95.1% of informative samples had evidence of distinct subclonal expansions, often branching. Positive selection acts on subclonal drivers in most cancer types, and mutational processes change between subclones. — [MSK record](https://synapse.mskcc.org/synapse/works/180067); [Heidelberg record](https://heibib.ub.uni-heidelberg.de/search/Record/1760693332)
- **Tarabichi et al. 2021 practical guide**, Nat Methods, DOI 10.1038/s41592-020-01013-2. Table 1 checklist (from search snippets):
  - Sequence at >60x at the highest achievable purity, ideally adding deep targeted sequencing.
  - High purity raises NRPCC (number of reads per chromosome copy).
  - Single-region bulk sequencing systematically underestimates subclones, and locally dominant subclones can be mistaken for clonal.
  - Use binomial or beta-binomial noise models.
  - Use a matched normal and a panel of normals to remove germline variants.
  - The low coding substitution rate can give insufficient data for exome-based reconstruction.
  - CCF = cellular prevalence / purity.
  — [PMC7867630](https://pmc.ncbi.nlm.nih.gov/articles/PMC7867630); [Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC7867630/table/T1); [Nature PDF](https://www.nature.com/articles/s41592-020-01013-2.pdf)
- **CONIPHER.** Grigoriadis, Huebner et al. 2023/2024, Nat Protoc 19:159–183, DOI 10.1038/s41596-023-00913-9. It infers subclonal structure and phylogeny from multi-sample sequencing while accounting for CNAs and mutation errors. Used on high-depth WES from TRACERx421 and on matched primary–metastasis cases. Runtime is under 1.5 h on average. Code: McGranahanLab/CONIPHER. — [Nature Protocols](https://www.nature.com/articles/s41596-023-00913-9)

### Inferences
- **Multi-region vs single-sample.** CONIPHER works on WES because TRACERx is multi-region (several samples per tumour) at high depth. Multiple samples compensate for the low per-sample mutation count. For single-sample WES or panels, subclonal reconstruction is weak.
- **For Onca.** Clonal/subclonal labels for individual drivers (CCF with CI) are feasible from WES or panel data if depth is high. Full clone-tree reconstruction should be restricted to WGS or multi-sample input, and should be flagged as a lower bound on heterogeneity.
- **Truth set.** Validation could reuse SMC-Het simulated tumours (publicly released) and PCAWG consensus subclonal calls as independent truth.

### Gaps
- Specific accuracy numbers and method rankings from the 2024 crowd-sourced benchmark were not captured because the fetch failed.
- Background, not verified this session (check before citing):
  - PyClone (Roth et al. 2014 Nat Methods) and PyClone-VI (Gillis & Roth 2020 BMC Bioinformatics)
  - DPClust (Nik-Zainal et al. 2012 Cell)
  - PhyloWGS (Deshwar et al. 2015 Genome Biol)
  - SciClone (Miller et al. 2014 PLoS Comput Biol)
  - CliP (Jiang et al. ~2021)
  - Pairtree (Wintersinger et al. 2022 Blood Cancer Discov)
- The exact NRPCC thresholds from Tarabichi 2021 (for subclone detection and timing) were not captured because PMC served a CAPTCHA.

---

## 3. Driver timing: early vs late, clonal vs subclonal drivers (McGranahan 2015, TRACERx, PCAWG)

### Takeaway
Drivers are usually early and clonal. A meaningful minority of actionable drivers are subclonal, and subclonal selection and recent subclonal expansions carry prognostic weight (TRACERx 421). This is the inference most directly relevant to a "where is the tumour heading" claim, and it needs mutation CCFs. CN-only analysis cannot assess point-mutation drivers.

### Cited Findings
- McGranahan et al. 2015, "Clonal status of actionable driver events and the timing of mutational processes in cancer evolution", Sci Transl Med 7(283):283ra54, DOI 10.1126/scitranslmed.aaa1408. It used TCGA data across 9 cancer types. Drivers were typically early, but some actionable mutations were subclonal:
  - more than 20% of IDH1 mutations in GBM were subclonal
  - about 15% of PI3K-AKT-mTOR mutations pan-cancer were subclonal
  - RAS-MEK mutations were less often subclonal than PI3K-AKT-mTOR mutations
  - APOBEC mutagenesis was linked to subclonal driver acquisition
  — [PMC4636056](https://pmc.ncbi.nlm.nih.gov/articles/PMC4636056); [QxMD](https://read.qxmd.com/read/25877892/clonal-status-of-actionable-driver-events-and-the-timing-of-mutational-processes-in-cancer-evolution)
- Frankell et al. 2023, "The evolution of lung cancer and impact of subclonal selection in TRACERx", Nature, DOI 10.1038/s41586-023-05783-5. 1,644 regions from 421 NSCLC patients.
  - Recent subclonal expansions (terminal branches) were associated with shorter disease-free survival.
  - Large subclonal expansions were associated with positive subclonal selection.
  - Subclonal, but not truncal, WGD was associated with shorter DFS.
  - In LUAD, 22 of 40 common cancer genes (including TP53 and KRAS) were under significant subclonal selection.
  — [PubMed 37046096](https://pubmed.ncbi.nlm.nih.gov/37046096/); [White Rose PDF](https://eprints.whiterose.ac.uk/200023/1/The%20evolution%20of%20lung%20cancer%20and%20impact%20of%20subclonal%20selection%20in%20TRACERx.pdf)
- PCAWG: drivers can precede diagnosis by years to decades (Gerstung 2020). — [CRUK](https://www.cruk.cam.ac.uk/?p=18836)
- PCAWG: selection on subclonal drivers is present in most cancer types (Dentro 2021). — [MSK record](https://synapse.mskcc.org/synapse/works/180067)

### Inferences
- **Two forward-looking signals need mutations.** (a) Whether an actionable target is clonal (therapy hits all cells) or subclonal (expected escape). (b) Whether there is a recent, large subclonal expansion (adverse prognosis in TRACERx). Subclonal WGD (Frankell) needs CN at subclonal resolution, which is hard from single samples. Both are candidate "aggression/resistance" features but are validated mainly in NSCLC multi-region data.
- **Ordering drivers relative to WGD.** A driver at multiplicity 2 in a WGD tumour was present before doubling. This early/late-relative-to-gain call needs only the driver's VAF, local CN and purity, so it is feasible even from panels.

### Gaps
- Background, not verified this session: Jamal-Hanjani et al. 2017 NEJM "Tracking the evolution of non-small-cell lung cancer" (DOI 10.1056/NEJMoa1616288). Recalled finding: subclonal copy-number heterogeneity was associated with relapse/death. Verify before citing.
- No source found validating clonal-vs-subclonal driver status as a predictor of targeted-therapy response across cancer types. That is a key evidence gap for any "resistance potential" claim.

---

## 4. Mutational signature timing and treatment signatures as evidence of exposure in relapses

### Takeaway
Signature activity can be split between early clonal, late clonal and subclonal mutations to show changes in mutational process over time (PCAWG, McGranahan 2015). Treatment signatures act as a "barcode" for therapy exposure: platinum SBS31/35 (Pich 2019) and temozolomide SBS11 with MMR loss (Touat 2020). Pich 2021 used the platinum signature to date clonal expansion relative to treatment start. All of this needs mutation calls, preferably WGS for adequate counts.

### Cited Findings
- Pich et al. 2019, "The mutational footprints of cancer therapies", Nat Genet 51(12):1732–1740. Footprints of six therapies (five chemotherapies plus radiotherapy) across 3,506 metastatic tumours (Hartwig), including known and novel platinum signatures and a new nucleoside metabolic inhibitor signature. — [PMC6887544](https://pmc.ncbi.nlm.nih.gov/articles/PMC6887544); [IRB Barcelona](https://www.irbbarcelona.org/en/about-us/publications/mutational-footprints-cancer-therapies)
- Pich et al. 2021, "The evolution of hematopoietic cells under cancer therapy", Nat Commun 12:4803, DOI 10.1038/s41467-021-24858-3. It used the platinum signature as a time barcode:
  - The clonal expansion founding secondary AML began after cytotoxic treatment started.
  - The signature is absent in clonal haematopoiesis, consistent with those expansions predating platinum exposure.
  - The 5-FU footprint is absent in secondary AML, suggesting quiescent progenitors at the time of treatment.
  — [Nat Commun](https://www.nature.com/articles/s41467-021-24858-3); [PMC8355079](https://pmc.ncbi.nlm.nih.gov/articles/PMC8355079)
- Touat et al. 2020, "Mechanisms and therapeutic implications of hypermutation in gliomas", Nature 580:517–523. >10,000 gliomas.
  - Hypermutation was rare de novo and common after alkylating agents: 16.6% of recurrences vs 2.0% of newly diagnosed tumours (figure from a secondary PMC reproduction; verify).
  - It was associated with temozolomide in a dose-dependent manner, but not with radiation or nitrosoureas.
  - The footprint is SBS11 (C>T) with acquired MMR loss.
  - Hypermutated gliomas showed no significant benefit from checkpoint blockade.
  — [PMC8235024](https://pmc.ncbi.nlm.nih.gov/articles/PMC8235024); [Neuroscience News summary](https://neurosciencenews.com/hypermutated-brain-tumors-16186/); [PMC12786236 review](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC12786236/)
- McGranahan 2015 linked late (subclonal) mutations to APOBEC activity. — [PMC4636056](https://pmc.ncbi.nlm.nih.gov/articles/PMC4636056)
- Dentro 2021 found mutational processes change between subclonal expansions. — [MSK record](https://synapse.mskcc.org/synapse/works/180067)

### Inferences
- **Relapse samples.** A treatment-signature-rich private/subclonal mutation set in a relapse is direct genomic evidence that the relapse clone expanded after therapy (or was mutagenised by it). This is a strong, testable "resistance history" claim, but it requires mutations. CN-only Onca cannot make it.
- **Per-class counts.** Signature fitting on small sets (panels, or per-timing-class subsets of WES) is unreliable. Signature timing realistically needs WGS or hypermutated WES. Panel-based TMB plus SBS11-like C>T enrichment is a crude proxy at best.

### Gaps
- No source captured giving the minimum mutation count for reliable signature attribution per timing class. Background recollection is that hundreds of mutations are typically needed, but this is not verified.
- SBS31/SBS35 naming was not re-verified against COSMIC v3.4 this session.

---

## 5. Integrating SNV + CN for primary-vs-relapse/metastasis phylogenies (CONIPHER, MACHINA, PhylogicNDT, Hartwig)

### Takeaway
Multi-sample phylogenies (primary vs relapse/metastasis) need shared vs private mutations with CN-corrected CCFs. The main tools are CONIPHER (multi-region WES/WGS), PhylogicNDT (multi-timepoint ordering and clone dynamics) and MACHINA (migration history on top of clone trees). Migration histories are often not uniquely determined from sequencing alone.

### Cited Findings
- **CONIPHER** handles multi-sample and primary–metastasis cases, accounting for CNAs and mutation errors. — [Nature Protocols](https://www.nature.com/articles/s41596-023-00913-9)
- **PhylogicNDT** (bioRxiv). Models tumour evolution from mutation plus CN data at one or several time points. Infers clonal driver order, subclonal populations, phylogeny and cell-population dynamics. The authors were not confirmed in the search snippet, though it is the Getz-lab/Leshchiner tool used in PCAWG timing per Gerstung 2020 authorship. — [bioRxiv 508127](https://www.biorxiv.org/content/10.1101/508127.full.pdf)
- **MACHINA.** El-Kebir, Satas & Raphael 2018, Nat Genet, DOI 10.1038/s41588-018-0106-z. Jointly infers parsimonious clone trees and migration histories by minimising migration, comigration and seeding-site counts. Requires bulk SNVs and CNAs, with SNVs in copy-neutral regions clustered via SciClone/PyClone. Migration patterns are often not uniquely determined. — [Nature Genetics](https://www.nature.com/articles/s41588-018-0106-z); [GitHub raphael-group/machina](https://github.com/raphael-group/machina)
- **GRITIC in multi-sample Hartwig patients**: shared gains were timed earlier than private gains in 78.9% of cases. This is an example of multi-sample data used as internal truth for timing. — [PMC7616501](https://pmc.ncbi.nlm.nih.gov/articles/PMC7616501/)

### Inferences
- **CN-only multi-sample comparison.** Comparing CN profiles between primary and relapse (shared vs private breakpoints and LOH) gives a coarse phylogeny. Shared breakpoint positions are strong evidence of common ancestry. Mutations add resolution: the number of private mutations scales with time since divergence, and private treatment signatures show post-therapy expansion. CN-only multi-tumour comparison is a reasonable Onca feature, with mutation-enhanced resolution as an optional add-on.

### Gaps
- No head-to-head benchmark of multi-sample phylogeny tools was found this session.

---

## 6. Tool landscape and the gap

### Takeaway
The components exist but are fragmented. Mature pipelines produce CN and mutation calls (Hartwig WiGiTS via nf-core/oncoanalyser, with PURPLE/LINX). QC tools check CN–mutation consistency (CNAqc). Specialist R/Python research packages do timing, subclonal reconstruction and phylogeny (MutationTimeR, GRITIC, AmplificationTimeR, PyClone, CONIPHER, PhylogicNDT, MACHINA). No tool found takes allele-specific CN (with optional mutations), chains these inferences, reports validated uncertainty, and translates the trajectory into interpretable forward-looking statements (resistance potential, aggression) with each claim tied to an independent-truth benchmark.

### Cited Findings
- **nf-core/oncoanalyser.** A Nextflow pipeline running Hartwig's WiGiTS toolkit on FASTQ/BAM/CRAM, covering WGS, WTS and targeted panels (`--mode wgts/targeted`). It includes AMBER/COBALT/PURPLE (CN, purity, ploidy), ESVEE (SVs), LINX (SV/driver interpretation) and SAGE/PAVE (small variants). Some tools do not run in targeted mode. Latest listed version is 3.0.0. — [nf-co.re/oncoanalyser](https://nf-co.re/oncoanalyser/); [3.0.0](https://nf-co.re/oncoanalyser/3.0.0/)
- **CNAqc.** Antonello et al. 2024, Genome Biol 25:38, DOI 10.1186/s13059-024-03170-5. Uses mutations, allele-specific CN and purity to validate clonal and subclonal CNA calls (WGS and WES), giving a per-sample pass/fail and helping re-parametrise or choose among CN solutions. Validated with single-cell data and simulations, applied to >4,000 TCGA and PCAWG samples, and incorporated into Genomics England's accredited pipeline validation. — [Genome Biology](https://link.springer.com/article/10.1186/s13059-024-03170-5); [PMC10832148](https://pmc.ncbi.nlm.nih.gov/articles/PMC10832148)
- **Research timing and reconstruction packages are single-purpose and need WGS.**
  - MutationTimeR: VCF + CN GRanges in R, research outputs. — [GitHub](https://github.com/gerstung-lab/MutationTimeR)
  - GRITIC: WGS, PURPLE + DPClust inputs. — [PMC7616501](https://pmc.ncbi.nlm.nih.gov/articles/PMC7616501/)
  - AmplificationTimeR: R. — [PMC11153944](https://pmc.ncbi.nlm.nih.gov/articles/PMC11153944/)
- **No benchmarking before SMC-Het.** Salcedo 2020 states there was no rigorous benchmarking of subclonal reconstruction before SMC-Het, so independent-truth evaluation in this field is recent. — [PMC6956735](https://pmc.ncbi.nlm.nih.gov/articles/PMC6956735)
- **Prognostic evolutionary features are cohort-specific.** Examples are recent subclonal expansion and subclonal WGD (TRACERx NSCLC), and WGD as poor prognosis (MSK-IMPACT advanced cancers). — [PubMed 37046096](https://pubmed.ncbi.nlm.nih.gov/37046096/); [Bielski 2018](https://www.nature.com/articles/s41588-018-0165-1)

### Inferences
- **What exists.** (1) Calling pipelines: oncoanalyser/Hartwig, plus background tools not verified this session (FACETS, Sequenza, ASCAT, Battenberg, nf-core/sarek). (2) Consistency QC: CNAqc. (3) Isolated evolutionary inference packages in R/Python with heterogeneous inputs and no shared output schema. (4) Visual browsers like cBioPortal, which show alterations but do not infer trajectories (background, not verified). (5) Large consortium analyses (PCAWG, Hartwig, TRACERx) whose pipelines are reproducible but not packaged as end-user tools.
- **The gap Onca could fill.** An accessible layer that:
  - takes CN-first input and optional VCF/MAF;
  - auto-selects which inferences the data can support (e.g. timing only if ≥20 SNVs/segment and enough reads per copy; subclonal trees only for WGS or multi-sample input);
  - runs established methods or reimplements them faithfully;
  - reports reliability tiers;
  - frames forward-looking interpretation (clonal vs subclonal actionable targets, recent subclonal expansion, WGD, treatment-signature evidence) with citations to the cohort in which each association was validated;
  - ships a reproducibility harness against independent truth (SMC-Het simulations, PCAWG consensus timings/subclones, Hartwig multi-sample shared-before-private consistency, CNAqc-style checks).
  No found tool offers this combination. The absence of evidence is from a limited search, not an exhaustive market scan.
- **The weakest link for "where it's heading".** Forward-looking claims rest on associations validated in specific cohorts: TRACERx NSCLC (subclonal selection), MSK-IMPACT (WGD prognosis) and glioma (TMZ hypermutation with no ICB benefit). Onca should label these as cohort-bound associations, not general predictions.

### Gaps
- Commercial platforms with evolutionary or clonality reporting were not searched. Examples might be clinical WGS providers or Hartwig's diagnostic reports. A definitive "no one does this" claim needs a dedicated market scan.
- The evoverse suite (Caravagna lab: CNAqc, MOBSTER, VIBER, mobster neutral-tail modelling) was not confirmed. Search results did not link CNAqc to evoverse, and the relationship is background knowledge only.
- PURPLE's own subclonal-likelihood and variant-copy-number outputs, and their targeted-mode availability, were not verified from Hartwig docs.
- FACETS, Sequenza, cBioPortal and sarek features were not verified this session.
