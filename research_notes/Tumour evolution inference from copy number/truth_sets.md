# Truth sets / validation datasets for tumour-evolution inference from copy number

Scope note: compiled 2026-11-20. About 20 tool calls. PMC, nature.com, cell.com and springer.com full text was mostly blocked (reCAPTCHA, 403 or login redirects), so several concordance numbers could not be checked against the primary text. Those are listed under Gaps and must not be used as pass marks until someone reads the paper. Items marked "[unverified this session]" come from background knowledge and still need checking against the paper.

---

## 1. PCAWG (Gerstung 2020 timing; Dentro 2021 subclonal; consensus CN/WGD/purity/ploidy)

### Takeaway
PCAWG is the strongest openly downloadable evolutionary truth set for WGS. The consensus CNV, subclonal reconstruction and evolution/heterogeneity result folders sit in an **open, no-authentication** object-store bucket (`icgc25k-open`). Raw reads and TCGA-derived SNV/indel VCFs are controlled (DACO/dbGaP). It covers 2,658 tumours in 38 cancer types.

### Cited Findings
- ICGC 25K legacy data: "All open access release data is stored on a publicly available Object Storage Bucket": `s3://icgc25k-open/PCAWG/<dir>` at endpoint `https://object.genomeinformatics.org`, using `--no-sign-request`. The named PCAWG directories are `PCAWG/consensus_cnv`, `PCAWG/subclonal_reconstruction` and `PCAWG/evolution_and_heterogeneity`. Controlled data is on SFTP (`icgc-legacy-sftp.platform.icgc-argo.org:2222`) for DACO-approved users only. TCGA-origin raw data is under dbGaP phs000178, and the EGA reprocessed files need DACO. A per-file location map is at `https://icgc25k.s3.ca-central-1.amazonaws.com/icgc25k-legacy-data-locations.tsv`. Example command: `aws s3 cp s3://icgc25k-open/PCAWG/consensus_cnv <dir> --recursive --endpoint-url https://object.genomeinformatics.org --no-sign-request` — [ICGC ARGO docs: ICGC 25K data](https://docs.icgc-argo.org/docs/data-access/icgc-25k-data)
- PCAWG flagship: "all open-tier PCAWG genomics data ... can be downloaded from the ICGC Data Portal at http://docs.icgc.org/pcawg/data/". Controlled tier includes TCGA-origin SNV/indel VCFs and BAMs (EGA EGAS00001001692). Consensus pipelines are on Dockstore. UCSC Xena gives per-tumour allele-specific CN views. Doi 10.1038/s41586-020-1969-6 (2020) — [PCAWG Nature 2020](https://link.springer.com/article/10.1038/s41586-020-1969-6)
- Dentro et al. 2021 Cell (doi 10.1016/j.cell.2021.03.009):
  - 2,658 tumours in 38 cancer types, median coverage about 46×.
  - 1,705 samples were powered to detect subclones above 30% CCF, and 1,621 of these (95.1%) had at least one subclonal expansion.
  - Consensus CN came from **6 callers**; the "high consensus confidence" tier covered a **median of 95% of the genome**.
  - Subclonal reconstruction compared **11 methods**, 3 consensus approaches and 3 controls. The highest similarities were between individual and consensus methods, not between pairs of individual methods.
  - Validation used **965 simulated samples**, and the consensus performed "comparably" with the best individual methods.
  - Consensus purity correlates strongly with a cross-omics purity estimate (coefficient appears only in Fig. S1).
  - WGD was called from ploidy and LOH.
  - Data: PCAWG via https://dcc.icgc.org/pcawg; code at https://github.com/PCAWG-11/Heterogeneity; original data at Mendeley Data doi:10.17632/by4gbgr9gd.1.
  — [Europe PMC full text PMC8054914](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC8054914/fullTextXML)
- Gerstung et al. 2020 Nature "The evolutionary history of 2,658 cancers" (doi 10.1038/s41586-019-1907-7) is the timing companion paper (cited as ref. 7 in the flagship) — [PCAWG Nature 2020](https://link.springer.com/article/10.1038/s41586-020-1969-6). Its full text could not be fetched this session (see Gaps).

### Inferences
- For Onca, PCAWG supplies per-sample: consensus allele-specific CN segments, purity/ploidy, WGD status, subclonal architecture (CCF clusters), and (via `evolution_and_heterogeneity`) Gerstung's MutationTimeR-style relative timing of gains/WGD. All of these appear to be open, because only TCGA-origin mutation VCFs and BAMs are listed as controlled. Someone should download the directory listing to confirm the file names before committing.
- Suggested pass marks:
  - WGD presence agreement with PCAWG consensus WGD calls.
  - Segment-level allele-specific state agreement, restricted to the "high consensus confidence" regions (95% median genome coverage, so this is an achievable denominator).
  - Clonal vs subclonal CN calls compared with the Dentro consensus.
- Timing pass marks need mutations. Onca's CN-only input can be checked on ordering (LOH/gain before vs after WGD), not on mutation-clock timing.

### Gaps
- No numeric inter-method similarity scores were retrieved for Dentro (they are only in Fig. 1D/S figures), and no simulation performance metrics.
- Gerstung 2020 validation numbers (simulation accuracy of timing, number of WGD tumours, about 29%? [unverified]) were not retrieved; PMC and Nature were blocked. PMC7025898 turned out to be the flagship paper, not Gerstung.
- The exact file names for WGD/timing tables inside `evolution_and_heterogeneity` were not confirmed.

---

## 2. TCGA ABSOLUTE / Taylor 2018 / Bielski 2018 (MSK-IMPACT WGD)

### Takeaway
TCGA ABSOLUTE (already used by Onca) and Taylor 2018 arm calls are open via the GDC PanCanAtlas publication page [unverified this session]. Bielski 2018 reports a **99% (147/148?) WGD concordance** between MSK-IMPACT and WES on matched cases. That is a published, achievable pass mark for WGD calling across platforms.

### Cited Findings
- Bielski et al. 2018 Nat Genet 50:1189–1195, doi 10.1038/s41588-018-0165-1:
  - WGD in nearly 30% of 9,692 prospectively sequenced advanced cancers.
  - Called with FACETS allele-specific CN, using a threshold on the fraction of the autosomal genome with major copy number ≥2.
  - "WGD was concordant in 147 cases (99%)" in the comparison between targeted panel and WES.
  - The TCGA WES cohort gave a similar 31% rate.
  - Supplementary figures cover MSK-IMPACT vs WES CN concordance, simulated genomes, and FACETS solutions.
  — [Nature Genetics](https://www.nature.com/articles/s41588-018-0165-1); [PubMed 30013179](https://pubmed.ncbi.nlm.nih.gov/30013179/)
- ABSOLUTE (Carter 2012) analysed 3,155 specimens and found genome doubling common — [search summary of PMC4383288 / ABSOLUTE literature](https://pmc.ncbi.nlm.nih.gov/articles/4383288/)
- A 2024 Genome Biology CNV-caller benchmark (ascatNgs plus 5 others) found variation in CNV calls "mostly affected by the determination of genome ploidy" — [Genome Biology 2024, doi 10.1186/s13059-024-03294-8](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-024-03294-8)

### Inferences
- Ploidy determination drives most caller disagreement, so WGD-call concordance between callers is the key realistic ceiling. Bielski's 99% is cross-platform with the same caller (FACETS), so it is an upper bound. Cross-caller agreement (ASCAT vs ABSOLUTE vs FACETS) is likely lower. A pass mark of about 90% WGD agreement against ABSOLUTE on TCGA is a defensible starting point, but it is an inference, not a published figure.
- Per-sample Bielski WGD calls: MSK-IMPACT data is on cBioPortal (open). Whether a per-sample WGD column is released was not confirmed.

### Gaps
- No published head-to-head WGD concordance figure for ASCAT vs ABSOLUTE vs FACETS on TCGA was found.
- Not confirmed: whether the Bielski supplementary tables include per-sample WGD calls.
- Taylor 2018 Cancer Cell arm-level calls (doi 10.1016/j.ccell.2018.03.007), the PanCanAtlas ABSOLUTE purity/ploidy table (with "Genome doublings" column), and the TCGA ASCAT "Allele-specific Copy Number Segment" files on GDC are believed open [unverified this session]. The GDC API (section 5) confirms that allele-specific CN segment files are open access.

---

## 3. Lopez et al. 2020 Nat Genet (WGD timing)

### Takeaway
López et al. 2020 Nat Genet 52:283–293, doi 10.1038/s41588-020-0584-7: "Interplay between whole-genome doubling and the accumulation of deleterious alterations in cancer evolution". It uses TRACERx and TCGA data and reports WGD as primarily early. Supplementary tables exist, but their contents were not inspected.

### Cited Findings
- Citation confirmed. WGD buffers deleterious passenger alterations (a Muller's ratchet model). In TRACERx data, WGD is primarily an early event. Supplementary Table 1 exists. An accepted manuscript is open at UCL Discovery — [Nature Genetics PDF](https://www.nature.com/articles/s41588-020-0584-7.pdf); [UCL Discovery](https://discovery-pp.ucl.ac.uk/id/eprint/10093692)

### Inferences
- If its supplementary tables give per-tumour WGD timing for TCGA samples, they could serve as a timing reference for TCGA tumours Onca already processes. This needs to be checked.

### Gaps
- Per-sample WGD timing table availability and the TCGA sample counts were not retrieved.

---

## 4. TRACERx 421 (Frankell 2023; Bakir 2023; Martínez-Ruiz 2023) and Watkins 2020

### Takeaway
TRACERx 421 gives the richest multi-region phylogenetic truth: trees for 401 tumours, WGD clonal vs subclonal, and primary-vs-recurrence relationships. The **raw WES is controlled** (EGA, TRACERx DAC). Figure-reproduction data and code are on Zenodo, which may contain processed per-tumour tables. Published concordance and benchmark figures are usable as pass marks.

### Cited Findings
- Frankell et al. 2023 Nature 616:525–533, doi 10.1038/s41586-023-05783-5:
  - 421 patients, 432 tumours (248 LUAD, 138 LUSC, 46 other subtypes), 1,644 regions, WES at median 413×.
  - Trees for 401 tumours with at least 2 regions (1,428 regions).
  - WGD: at least one WGD in 307/401 (77%), at least one subclonal WGD in 78/401 (19%), and multiple parallel subclonal WGDs in 39/401 (10%).
  - Subclonal WGD was associated with shorter DFS (HR 1.63, 95% CI 1.08–2.47).
  — [PMC10115649 via WebFetch](https://pmc.ncbi.nlm.nih.gov/articles/10115649)
- Frankell 2023 validation:
  - The phylogeny method was benchmarked on 150 simulated datasets and outperformed PyClone, LICHeE, CITUP and PhyloWGS.
  - ParallelGDDetect was tested on 500 simulated tumours: 460/460 without multiple subclonal WGDs were correct (specificity 100%), and 27/40 with multiple subclonal WGDs were detected (68% sensitivity; the figure legend appears to mislabel this).
  - Clonal relatedness vs clinical assessment: recurrence consistent in 47/49 (96%), second primary lung cancer in 10/12 (83%), and 6/74 pairs (8%) discordant overall.
  — [PMC10115649](https://pmc.ncbi.nlm.nih.gov/articles/10115649)
- Data availability, verbatim: WES is at "European Genome–phenome Archive ... accession code EGAS00001006494. Access is controlled by the TRACERx data access committee." Code: clustering/tree-building at 10.5281/zenodo.6497179; simulation tool at https://github.com/zaccaria-lab/TRACERx_simulation_tool; ParallelGDDetect at https://github.com/amf71/ParallelGDDetect; figure-reproduction code at 10.5281/zenodo.7018497 — [PMC10115649](https://pmc.ncbi.nlm.nih.gov/articles/10115649)
- An older Biostars thread reported that TRACERx tree data were hard to obtain — [Biostars](https://biostars.org/p/9537266)

### Inferences
- The figure-reproduction Zenodo record (7018497) probably contains processed per-tumour tables (clone trees, WGD status, maybe CN segments), because Nature requires source data for figures. If so, it is open and usable as a truth table for WGD clonality and tree topology. This is the top item to check.
- The TRACERx simulation tool (GitHub) can generate multi-region truth with known WGD and trees. That makes it a good open benchmark generator for Onca's phylogeny/WGD-timing module.
- Realistic pass marks:
  - About 100% specificity and about 68% sensitivity for detecting parallel subclonal WGD. Even the authors' tool misses a third, so Onca should not be expected to beat that.
  - About 92–96% agreement of primary-vs-recurrence clonal relatedness with clinical assessment.

### Gaps
- Bakir 2023 (doi 10.1038/s41586-023-05729-x) and Martínez-Ruiz 2023 (doi 10.1038/s41586-023-05706-4; metastasis seeding, 421/126 patients) data availability were not retrieved [unverified this session]. They likely use the same EGA accession.
- Watkins 2020 Nature (doi 10.1038/s41586-020-2698-6; pervasive CIN, mirrored subclonal allelic imbalance, multi-region) was not retrieved [unverified]. Its MSAI (mirrored subclonal allelic imbalance) rates would be a useful pass mark for ongoing-CIN calls.
- Contents of Zenodo 7018497 were not inspected.

---

## 5. TCGA/GDC recurrent and metastatic samples (paired primary vs later tumour)

### Takeaway
GDC has only **58 TCGA cases** with a "Recurrent Tumor" sample: OV 19, LGG 16, GBM 13, SARC 3, LIHC 2, LUAD 2, COAD/READ/UCEC 1 each. Their copy-number segment files (masked and allele-specific) are **open access**. There are 398 TCGA cases with a "Metastatic" sample, 370 of them SKCM, and most of those are not paired with a primary.

### Cited Findings
- GDC API query run 2026-11-20 (`/cases`, program TCGA, `samples.sample_type = Recurrent Tumor`): total 58 cases, with the per-project counts above — [GDC API](https://api.gdc.cancer.gov/cases)
- Files linked to those cases: "Masked Copy Number Segment" gives 70 files, all `open`. "Allele-specific Copy Number Segment" gives 71 files, all `open`. Note that this filter counts files from any sample of a case that has a recurrence, not only the recurrence sample itself — [GDC API](https://api.gdc.cancer.gov/files)
- Metastatic: 398 TCGA cases (SKCM 370, THCA 8, BRCA 7, others 1–2) — [GDC API](https://api.gdc.cancer.gov/cases)
- Broad GDAC defines TR = Recurrent Solid Tumor and TP = Primary Solid Tumor — [Broad GDAC CHOL report](https://gdac.broadinstitute.org/runs/stddata__2014_09_02/samples_report/CHOL.html)

### Inferences
- Roughly 50 TCGA primary+recurrence pairs (OV, LGG, GBM) with open ASCAT allele-specific CN make an open "primary vs relapse" smoke test. However, there is **no published per-pair evolutionary truth** for them. The test would check self-consistency (shared clonal events, e.g. 1p/19q co-deletion in LGG, which should be retained) rather than accuracy against a truth set.

### Gaps
- The exact number of cases with both a primary and a recurrence CN file was not computed. A follow-up GDC query filtering by `cases.samples.sample_type` per file is needed.

---

## 6. GLASS (Barthel 2019) and other paired primary/recurrence datasets

### Takeaway
GLASS has 222 glioma patients with at least 2 timepoints. Its de-identified somatic variant profiles and clinical data are on **Synapse** (non-protected). Whether allele-specific CN segments are included was not confirmed.

### Cited Findings
- Barthel et al. 2019 Nature 576:112–120, doi 10.1038/s41586-019-1775-1. Longitudinal data from 288 patients at 35 hospitals; 222 patients retained with high-quality data at at least 2 timepoints. "De-identified, non-protected access somatic variant profiles and clinical data are accessible via Synapse". A later GLASS paper says all processed genomic data and clinical annotation are on the Synapse GLASS page — [PMC6897368 / search summary](https://pmc.ncbi.nlm.nih.gov/articles/PMC6897368); [eScholarship PDF](https://escholarship.org/content/qt0km0h0p6/qt0km0h0p6.pdf?t=qb8hpj)

### Inferences
- If GLASS releases the TITAN/GATK CN segments (Barthel analysed aneuploidy changes at recurrence) [unverified], it is the best open primary-vs-recurrence CN dataset with published evolutionary conclusions to use as pass marks, e.g. aneuploidy increase at recurrence in IDH-mutant tumours.

### Gaps
- Not checked: the Synapse GLASS file list, its access tier (Synapse "registered user" vs controlled), and whether per-sample CN segments are included.
- Not researched this session for lack of tool budget [unverified, background only]:
  - Gundem 2015 Nature prostate metastases (doi 10.1038/nature14347; 10 patients, 51 samples, WGS; raw data on EGA, controlled; used as a phylogeny benchmark in MEDICC2).
  - AACR GENIE (open registration on Synapse; mostly panel data, few paired samples).
  - MSK-IMPACT paired samples on cBioPortal.
  - Breast and prostate multi-region studies.

---

## 7. Hartwig Medical Foundation (Priestley 2019; Martínez-Jiménez 2023)

### Takeaway
Hartwig holds more than 5,500 metastatic WGS (tumour biopsy plus blood) with PURPLE CN, purity/ploidy and WGD. Access is **controlled**: a Data Access Request is made via BizzMine by a non-profit academic institution, followed by a licence agreement. It is free for academic use and hosted on Google Cloud. It is **not openly downloadable**.

### Cited Findings
- Requests go through BizzMine on behalf of an institution, with an institutional email required. A licence agreement follows approval. Contact: dataaccess@hartwigmedicalfoundation.nl — [Hartwig DAR guide](https://hartwigmedical.github.io/documentation/data-access-request-guide.html); [Hartwig DAR FAQ](https://hartwigmedical.github.io/documentation/data-access-request-faq.html)
- Free for academic (non-profit) use, hosted on Google Cloud, shared only with countries guaranteeing strong data protection. Includes CNAs, fusions and signatures — [Cuppen GenomDE symposium 2025 slides](https://www.tmf-ev.de/sites/default/files/2025-12/cuppen-routine-whole-genome-sequencing-based-cancer-diagnostics-genomde-symposium-2025.pdf)
- Database size: about 2,800 metastatic patients in an older report, more than 5,500 in a later ESMO abstract — [NHS Genomics Education](https://www.genomicseducation.hee.nhs.uk/blog/whole-genome-sequencing-drives-progress-in-cancer/); [ESMO 2023 abstract](https://oncologypro.esmo.org/meeting-resources/esmo-congress-2023/whole-genome-sequencing-of-aya-patients?page=2)

### Inferences
- Hartwig suits a later, controlled-access validation of metastasis-level WGD rates (Priestley 2019 reported about 56% WGD in metastases [unverified]). Martínez-Jiménez 2023 published cohort-level primary (PCAWG) vs metastatic (Hartwig) comparisons, which can serve as **aggregate** pass marks without needing per-sample access.

### Gaps
- Priestley 2019 (doi 10.1038/s41586-019-1689-y) and Martínez-Jiménez 2023 (doi 10.1038/s41586-022-05435-x) figures were not retrieved.

---

## 8. Simulation benchmarks (truth where real truth is absent)

### Takeaway
Open simulators with known ground truth exist:
- the TRACERx simulation tool (multi-region, WGD, trees);
- the MEDICC2 simulations (WGD-aware CN phylogenies);
- the PCAWG 965-sample simulation set;
- SMC-Het / CNAsim, which were not verified this session.

MEDICC2 (Kaufmann 2022 Genome Biology 23:241, doi 10.1186/s13059-022-02794-9) evaluated phylogeny, clonal and subclonal WGD, and ancestral states on simulations plus 2,780 tumours.

### Cited Findings
- MEDICC2 infers trees and WGD from haplotype-specific CN in single-cell or bulk data. It was evaluated with simulations and multiple data types from 2,780 tumours, covering phylogeny inference, clonal/subclonal WGD and ancestral CN states. An open-access PDF is at edoc.mdc-berlin.de/22818 — [DOAJ record](https://doaj.org/article/e4b330fa56874857bbfdc7ede9300d31); [MDC edoc](https://edoc.mdc-berlin.de/22818/)
- TRACERx simulation tool: https://github.com/zaccaria-lab/TRACERx_simulation_tool (150 simulated datasets for tree benchmarking, 500 for parallel WGD) — [PMC10115649](https://pmc.ncbi.nlm.nih.gov/articles/10115649)
- PCAWG-11 validation used 965 simulated samples — [Dentro 2021 via Europe PMC](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC8054914/fullTextXML)
- Bielski 2018 also used simulated genomes to validate WGD calling (Supplementary Fig.) — [Nature Genetics](https://www.nature.com/articles/s41588-018-0165-1)

### Inferences
- Simulation gives exact truth for WGD timing relative to LOH and gains, which no real dataset gives. Onca could publish a simulation-based confusion matrix for "LOH before vs after WGD" alongside its real-data checks.

### Gaps
- Not retrieved (Springer blocked): MEDICC2's WGD detection accuracy on simulations and its concordance with PCAWG WGD calls. Background memory [unverified] is that MEDICC2 WGD calls agreed with PCAWG calls for most of the 2,778 PCAWG tumours.
- SMC-Het (Salcedo et al. 2020 Nat Biotechnol, doi 10.1038/s41587-019-0364-z) and CNAsim (2023 Bioinformatics) were not checked.

---

## 9. Single-cell CN datasets as subclonal truth

### Takeaway
Funnell et al. 2022 Nature (DLP+): 22,057 primary TNBC/HGSC cells and 13,818 mammary epithelial cells. The Zenodo deposit is **open** and contains per-cell allele-specific CN, clone assignments, phylogenies **and matched bulk WGS CN profiles**. That makes it a near-ideal open truth set for checking bulk subclonal CN inference against single-cell truth.

### Cited Findings
- Funnell, O'Flanagan, Williams et al. 2022 Nature 612:106–115 (doi 10.1038/s41586-022-05249-0). The scWGS covers 13,818 mammary epithelial and 22,057 TNBC/HGSC cells — [IDEAS/RePEc](https://ideas.repec.org/a/nat/nature/v612y2022i7938d10.1038_s41586-022-05249-0.html)
- Zenodo record 6998936 (v0.2, 2022-09-01) holds the processed data needed to reproduce the paper: allele-specific CN for scWGS, per-cell SNV/SV counts, QC, clone assignments, phylogenetic trees and **bulk WGS copy number profiles**. Earlier version: Zenodo 6407098 — [Zenodo 6998936](https://zenodo.org/record/6998936); [Zenodo 6407098](https://zenodo.org/records/6407098)

### Inferences
- The test: run Onca on the bulk CN profiles, then compare its clonal/subclonal calls and WGD-subclonality calls with the clone-level CN from single cells. Funnell's HGSC cases include WGD subclones, so this directly tests subclonal-WGD detection. This needs checking in the paper.

### Gaps
- Not checked: 10x Genomics scCNV public demo datasets (breast tissue, open download), and the newer DLP+ WGD paper (McPherson et al. 2025 Nature, "Ongoing genome doubling shapes evolvability..." [unverified]).

---

## Summary of usable pass marks (from cited figures)

| Check | Published figure | Source |
|---|---|---|
| WGD call, cross-platform (panel vs WES, same caller) | 99% concordance (147 cases) | Bielski 2018 |
| WGD prevalence, advanced/TCGA | about 30% (9,692 MSK-IMPACT); 31% (TCGA WES) | Bielski 2018 |
| WGD prevalence, NSCLC multi-region | 77% any WGD; 19% subclonal WGD; 10% parallel | Frankell 2023 |
| Parallel subclonal WGD detection (simulated) | 100% specificity (460/460); 68% sensitivity (27/40) | Frankell 2023 |
| Primary vs recurrence clonal relatedness vs clinic | 96% (47/49) recurrence; 83% (10/12) second primary; 8% discordant overall | Frankell 2023 |
| CN consensus coverage | median 95% of genome in high-confidence consensus (6 callers) | Dentro 2021 |
| Subclone detection prevalence (WGS) | 95.1% of powered tumours (1,621/1,705) | Dentro 2021 |

Access summary:
- Open: PCAWG `icgc25k-open` bucket (consensus CN, subclonal, evolution folders), TCGA GDC CN segments (including 58 recurrence cases), DLP+ Zenodo, TRACERx code/simulator/figure Zenodo, Bielski paper/cBioPortal.
- Unconfirmed: GLASS Synapse.
- Controlled: TRACERx WES (EGAS00001006494), Hartwig (DAR plus licence), PCAWG BAMs and TCGA-origin VCFs.
