# Notes: what existing tools give one tumour, and how clone estimation works (2026-12-09)

Tags: [V] checked this session against abstract / full text / README / file. [V-prior] verified in an earlier
Onca research item (cited report). [K] background knowledge, not re-checked.

## A. Tools a researcher stitches together today

### PyClone (Roth 2014) and PyClone-VI (Gillis 2020)
- PyClone: Bayesian clustering of "deeply sequenced" mutations into clonal clusters, estimating cellular
  prevalence while "accounting for allelic imbalances introduced by segmental copy-number changes and
  normal-cell contamination". Nat Methods 2014; DOI 10.1038/nmeth.2883; PMID 24633410 [V abstract].
- PyClone-VI: variational version, "10-100× faster", demonstrated on 1,717 PCAWG patients and 100 TRACERx
  patients. BMC Bioinformatics 2020; DOI 10.1186/s12859-020-03919-2; PMID 33302872 [V abstract].
- Input (README, github.com/Roth-Lab/pyclone-vi) [V]: per mutation `ref_counts, alt_counts, major_cn,
  minor_cn, normal_cn`, plus `tumour_content` per sample. Output: `cluster_id, cellular_prevalence,
  cellular_prevalence_std, cluster_assignment_prob`. User must set `--num-clusters` (max) and `--density`
  (binomial / beta-binomial).
- => The user has to join mutations to segments and supply purity themselves. No QC of the CN/purity it is fed,
  no type context, no "too few mutations" refusal.

### PhyloWGS (Deshwar 2015)
- Reconstructs subclone genotypes and phylogeny from VAFs of point mutations and population frequencies of
  SVs/CNAs; "principled phylogenic correction for VAFs in loci affected by copy number alterations".
  Genome Biol 2015; DOI 10.1186/s13059-015-0602-8; PMID 25786235 [V abstract]. Needs CN parsed into its own
  format (from Battenberg/TITAN) [K].

### DPClust (Nik-Zainal 2012; Wedge lab)
- Dirichlet-process clustering of CCFs; first used in "The life history of 21 breast cancers", Cell 2012;
  PMID 22608083 [V PubMed match; method details K]. Used inside PCAWG consensus (Dentro 2021) [V].

### MutationTimeR (Gerstung 2020)
- Times gains and WGD from SNV multiplicities; labels each mutation clonal-early / clonal-late /
  clonal-NA / subclonal. Nature 2020; PMID 32025013 [V-prior: "Tumour evolution inference from copy number"].
  Needs VCF read counts + CN with clonal frequency + purity.

### GRITIC (Baker 2024)
- Gain-route timing for complex gains in WGD tumours; floor ≥20 SNVs per segment, WGS. Cancer Discov 2024;
  PMID 38943574 [V-prior].

### CNAqc (Antonello 2024)
- "computational validation of clonal and subclonal CNAs detected from bulk DNA sequencing", validated with
  single-cell data and simulation, applied to >4,000 TCGA and PCAWG samples, used in Genomics England's
  accredited pipeline. Genome Biol 2024; DOI 10.1186/s13059-024-03170-5; PMID 38297376 [V abstract].
  Computes CCF from VAF given CN/purity and checks that VAF peaks match the CN/purity solution [K for CCF
  detail]. => closest existing tool to "use the CN to check and convert VAFs", but it is an R QC library,
  not an interpreted single-tumour report.

### Hartwig PURPLE (hmftools)
- README [V] (github.com/hartwigmedical/hmftools/blob/master/purple/README.md): "For each point mutation we
  determined the clonality ... comparing the estimated number of copies of the variant to the local copy
  number"; variant copy number = VAF adjusted by purity × local CN. Fits peaks in the variant-copy-number
  distribution; "We mark a peak as subclonal if the peak variant copy number < 0.85"; per-variant `SUBCL`
  subclonal likelihood 0–1. Known issue in README: "Subclonal likelihood can be very volatile if subclonal
  peak and clonal peak hardly overlap."
- => CN-aware per-variant clonality from one consistent CN+purity solution **already exists**, but only inside
  the Hartwig WGS pipeline (its own CN, its own VCF). Not available for a lab holding ASCAT/FACETS segments +
  a MAF from elsewhere.

### PCGR (Personal Cancer Genome Reporter)
- Open-source single-tumour HTML report; shows TMB **against TCGA distributions** per primary site; lists
  clinically relevant CNAs (focal <25% of arm vs broad), MSI, signatures, kataegis
  (sigven.github.io/pcgr/articles/output.html; Bioinformatics 2018 PMC5946881) [V via search summary only —
  not opened directly]. No clonality, no WGD, no arm-level type comparison found [unverified absence].
- => precedent for "place one tumour's metric in its TCGA type", but for TMB only.

### cBioPortal
- News, 2026-04-10 [V, docs.cbioportal.org/news]: "Clonality and Cancer Cell Fraction (CCF) are available now
  as a data option in the Plots tab, allowing visualization of clonality across samples" (example: MSK-IMPACT
  50K cohort). Study-level FGA and mutation count fields exist [K]. => CCF is shown only where the study
  uploaded it (e.g. MSK FACETS); a researcher cannot upload one new tumour and get it.

### PCAWG-style consensus (Dentro 2021)
- 11 subclonal methods, 6 CN callers, expert-panel review; median ~46× WGS; consensus limited to nrpcc ≥ 10
  (detects subclones at CCF ≥ 30%) [V full text]. A cohort effort, not a tool a lab can run on one tumour
  (each component installs separately; see repo submodules) [V repo README].

### Commercial / clinical reports [K, not re-checked this session]
- FoundationOne CDx: TMB, MSI, genomic LOH (gLOH) score; Myriad myChoice: genomic instability score; Caris:
  GIS/HRD. These give single scores with a threshold for therapy selection, not type-percentile context or
  clonality. Needs checking before naming in user-facing text.

## B. Clone estimation from allele fractions

### CCF conversion (Dentro 2021 STAR Methods, [V full text])
- VAF_s = CN_M · ρ / (ρ · CN_T + (1 − ρ) · CN_N), where CN_M is the mutation copy number (copies of mutant
  allele averaged over cells), ρ purity, CN_T tumour total CN, CN_N normal CN (2).
- Multiplicity m_s = argmin over t ∈ {1..q2} of |1 − CN_M/t| (q2 = major CN). CCF = CN_M / m_s.
- Then a Gaussian (or binomial/Dirichlet) mixture is fitted to CCFs.
- nrpcc = ρ · cov / (ρ · ψ_t + (1 − ρ) · ψ_n), ψ_n = 2. Dentro: "the nrpcc is a strong factor influencing the
  number of identified subclones ... whereas the total number of mutations identified does not impact the
  reconstruction (Figure S2A)" [V]. nrpcc ≥ 10 → powered for CCF ≥ 30% [V]. "On average, 14% of SNVs in
  observable subclones fall below the detection limit" [V via fetch]. Winner's-curse correction (SpoilSport)
  is part of the consensus [V repo].

### Tarabichi 2021 practical guide (Nat Methods; DOI 10.1038/s41592-020-01013-2; PMID 33398189) [V full text]
- "An NRPCC of 10 represents a read depth of ~40x in a diploid 50% purity tumor."
- "WES detects ~50-fold fewer SNVs and indels, and decreases CNA reconstruction resolution and quality,
  thus hindering subclonal lineage detection."
- "Targeted sequencing using smaller gene panels rarely supports meaningful subclonal reconstruction, unless
  an initial round of WGS or WES is performed..." and with few genes "allele-specific CNA reconstruction will
  be unreliable".
- Checklist: "Ensure the number of SNVs called is sufficient ... A low coding substitution rate can lead to
  insufficient data for accurate subclonal reconstruction in exome-based studies." No numeric minimum given.
- "Single-region bulk sequencing systematically underestimates the number of subclones and locally dominant
  subclones can be mistaken as clonal." Recommends fresh-frozen tissue only; FFPE WGS has variable quality.

### Method disagreement
- Liu et al. 2020 Nat Commun (DOI 10.1038/s41467-020-20055-w; PMID 33288765) [V abstract]: 16 pipelines on
  293 localized prostate cancers: "predictions of subclonal architecture and timing of somatic mutations vary
  extensively across pipelines"; Battenberg/SomaticSniper pipelines favour homogeneous, MuTect pipelines favour
  multiple populations; single-sample reconstructions find "on average fewer than half of the cancer cell
  populations identified by multi-region sequencing".
- Raynaud 2018 PLoS Genet (DOI 10.1371/journal.pgen.1007669) [V abstract]: ~6,000 tumours; most unstable
  tumours (repair deficiency, high CIN) are not the most heterogeneous — ITH peaks with moderate-high numbers of
  both mutations and CNAs.
- Abécassis 2021 CloneSig (Nat Commun; DOI 10.1038/s41467-021-24992-y) [V abstract]: applied to 8,951 TCGA
  exomes and 2,632 PCAWG genomes.
- Search snippet (not opened): PairClone preprint reports PyClone giving 34 clusters from 1,800 SNVs (many
  noise) vs ~8 from 200 [unverified]. One pipeline paper marked reconstructions failed if <5 SNVs assigned to
  clusters [unverified].

### Minimum mutation count
- **No published minimum number of mutations for reliable single-sample clustering was found** (searched
  PubMed and web; Tarabichi guide gives none; Dentro says count matters less than nrpcc on WGS). This is the
  gap §5.3's downsampling test fills.
- Onca context: untimed TCGA exomes checked 2026-12-02 had median 53 SNVs (spec §4).

## C. Open truth for testing
- See data_gate_pcawg.md: cluster-level consensus open (GitHub), per-mutation real-data truth controlled,
  per-mutation simulated truth open (Mendeley by4gbgr9gd, CC BY 4.0).
