# Noise, over-segmentation and artefact criteria in copy-number studies

Scope: how major pan-cancer and cohort copy-number studies detect noisy, over-segmented or artefactual tumour profiles, and which samples they exclude. Context: Onca gets ASCAT-style allele-specific segments plus purity and ploidy. In TCGA, five COAD/READ tumours (TCGA-AG-A02G, TCGA-AA-A01K, TCGA-AG-A01J, TCGA-AG-A02X, TCGA-AA-A029) pass ASCAT QC but carry 111–165 homozygous-deletion (HD) segments each. Across ~10k tumours the median is 0 and the 99th percentile is 11.

How the sources were read: full texts came from Europe PMC (PMC9242861 Steele 2022; PMC5663922 Cheng 2017; PMC8054914 Dentro 2021; PMC6130818 Macintyre 2018; PMC3966983 Zack 2013; PMC6145837 Hieronymus 2018; PMC4563570 BACOM2.0). Nature, Springer and NCBI-PMC pages were blocked (paywall redirect or captcha), so the Drews 2022 and Taylor 2018 Methods could **not** be read. Those gaps are marked below.

## 1. Which studies exclude samples for excess segments, hyper-segmentation or many homozygous deletions, and with what thresholds?

### Takeaway
The most directly relevant precedent is Steele et al. 2022 (Nature), which used the same ASCAT TCGA SNP6 profiles Onca uses. It found three "artefactual" copy-number signatures (CN22–CN24) caused by over-segmentation. Two of them are "typified by a large number of homozygous deletions". Steele excluded every sample with any attribution to those signatures (116 samples, 1.2%) plus every sample with >25 Mb of total HD (58 samples), going from 9,873 to 9,699 samples. Other studies mostly use qualitative noise ratings (Macintyre's 1–3 stars), data-driven segment-count "knees" (the Broad/TCGA SNP6 pipeline), or ASCAT fit failure (Cheng 2017).

### Cited Findings
- **Steele et al. 2022 Nature (copy-number signatures, TCGA SNP6, ASCAT):**
  - Profiles were made for 9,873 TCGA cancers "using allele-specific copy number analysis of tumours (ASCAT) with a segmentation penalty of 70". Penalty 70 "gave the best concordance" against WGS and WES of the same samples — [Steele 2022, PMC9242861](https://europepmc.org/article/PMC/PMC9242861)
  - "three signatures (CN22–CN24) indicative of copy number profile oversegmentation were identified" — [Steele 2022](https://europepmc.org/article/PMC/PMC9242861)
  - Extended Data Fig. 2f: "Artefactual signatures are typified by a large number of homozygous deletions (top two), or small segment sizes of equal copy number in LOH and heterozygous segments (bottom)." — [Steele 2022](https://europepmc.org/article/PMC/PMC9242861)
  - "These artefactual signatures were removed from further analyses, as were samples with any attribution of any of these artefactual signatures (116 samples; 1.2% of all TCGA samples). Moreover, samples with >25 Mb of homozygous deletions across the genome were removed from downstream analyses (58 samples), leaving 9,699 samples for full analysis." — [Steele 2022](https://europepmc.org/article/PMC/PMC9242861)
  - Total excluded: 174 of 9,873 (1.76%).
  - A separate 3% of samples were "poorly reconstructed owing to a combination of a low number of segments and/or a high diversity of copy number states", described as unrelated to purity. On the COSMIC CN-signature pages, samples are shown only if reconstruction accuracy is >0.90 — [Steele 2022](https://europepmc.org/article/PMC/PMC9242861); [COSMIC CN signatures](https://cancer.sanger.ac.uk/signatures/cn/)
  - In Steele's 48-channel scheme, HD (TCN=0) segments get their own size classes, and the largest HD bin is ">1 Mb", not ">40 Mb" as for other states. So large HDs are implicitly treated as rare — [Steele 2022](https://europepmc.org/article/PMC/PMC9242861)
  - The released profiles are at https://github.com/VanLoo-lab/ascat/tree/master/ReleasedData/TCGA_SNP6_hg19 — [Steele 2022](https://europepmc.org/article/PMC/PMC9242861)
- **Cheng et al. 2017 Nat Commun (pan-cancer HDs, 2,218 tumours on Affymetrix 250K StyI arrays, ASCAT):**
  - "ASCAT failed on 81 samples (3.7%) due to excessive noise, and these samples were excluded from further analyses."
  - "Of the 2137 cases that passed ASCAT analysis, 273 (12.8%) showed only few or no copy number aberrations, resulting in high variance tumour purity estimates". These were excluded from purity/ploidy analysis only — [Cheng 2017, PMC5663922](https://europepmc.org/article/PMC/PMC5663922)
  - Germline CNV probes were removed *before* ASCAT: "all SNPs within known germline CNVs were removed prior to ASCAT analysis", using DGV hg19.v10 CNVs seen on Affymetrix 500K and SNP6 platforms. This cut probes from 228,586 to 208,786 — [Cheng 2017](https://europepmc.org/article/PMC/PMC5663922)
- **Macintyre et al. 2018 Nat Genet (ovarian CN signatures, shallow WGS):**
  - After absolute fitting, samples were rated on 1–3 stars. "1-star samples (n=54) showed a noisy copy-number profile and were considered likely to have incorrect segments and missing calls. These were excluded from further analysis."
  - 2-star samples (n=52) had "only a small number of miscalled segments". 3-star samples (n=147) were high quality.
  - So 54 of 253 rated samples (21%) were excluded as noisy, by visual rating rather than a numeric threshold — [Macintyre 2018, PMC6130818](https://europepmc.org/article/PMC/PMC6130818)
  - Before rating, 47 of 300 samples were excluded for low purity (24), mislabelling (7), non-HGSOC pathology (3) or no TP53 mutation (13) — [Macintyre 2018](https://europepmc.org/article/PMC/PMC6130818)
- **Broad/TCGA SNP6 copy-number pipeline (GenePattern; upstream of GISTIC and Zack 2013):**
  - "Noisy samples exhibit hyper-segmentation, where CBS calls a huge number of segments." The total segment count is compared with a threshold set by "examining a q-q plot of its log and identifying the knee".
  - A separate noise QC metric uses the step size between hg19-adjacent probes, with its threshold also set at a q-q-plot knee. No fixed numeric cutoff is published — [GenePattern SNP6 pipeline](https://www.genepattern.org/affymetrix-snp6-copy-number-inference-pipeline/)
- **Zack et al. 2013 Nat Genet (TCGA pan-cancer SCNA, SNP6, 4,934 tumours):**
  - "Quality control metrics were applied at various stages in the pipeline, resulting in the removal of data representing 23 cancers out of 4957 primary cancers" (0.46%).
  - Recurrent germline CNVs in normals (~15% of markers) were removed, followed by tangent normalisation and CBS. The individual QC thresholds are not given in the main text — [Zack 2013, PMC3966983](https://europepmc.org/article/PMC/PMC3966983)
- **PCAWG consensus copy number (Dentro et al. 2021 Cell):**
  - Six callers were combined, and every segment got a 1–3 star confidence. Callers whose ploidy differed from the reference ploidy by >0.25× were "automatically overruled and excluded".
  - "samples with very heavy wave artifacts in the coverage. In this case, some methods would over-segment the genome to fit the noise". These were handled by expert review, not a numeric rule.
  - A WGD sanity check states that "very large homozygous deletions in general should not occur (whole chromosome(s), or whole chromosome arms)".
  - Donors went from 2,834 to 2,658 after the PCAWG-wide QC. Purity-call agreement was summarised by median absolute deviation (MAD) as a confidence measure — [Dentro 2021, PMC8054914](https://europepmc.org/article/PMC/PMC8054914)
- **Hieronymus et al. 2018 eLife (CNA burden):** No segment-count or noise exclusion was found in the full text. Exclusions were clinical or for missing data, and burden was taken from existing TCGA/MSK-IMPACT calls — [Hieronymus 2018, PMC6145837](https://europepmc.org/article/PMC/PMC6145837)
- **Drews et al. 2022 Nature (CIN signatures):** The abstract and main text report "7,880 high-quality absolute copy number profiles" from TCGA SNP6. 6,335 of these (80%) had "detectable CIN" and went into signature analysis. The exact QC that produced the 7,880 (and from how many) could not be read — [CRUK publication page](https://www.cruk.cam.ac.uk/?p=4080); [CIN compendium portal](https://markowetz.cruk.cam.ac.uk/cincompendium)

### Inferences
- Steele's ">25 Mb total HD per genome" rule can be computed from segments alone. It is the closest literature-backed numeric threshold for Onca. Onca's five tumours are flagged by HD *count* (111–165). Whether they also exceed 25 Mb of HD *length* needs checking in our data. Many small HD segments could total <25 Mb and still be artefactual, and that is the pattern Steele's CN22/CN23 signatures pick up.
- Steele's signature-based exclusion (any attribution to CN22–CN24) is also segment-only. Replicating it would need the 48-channel summary plus the CN22–24 signature definitions, which are not in the released COSMIC set. A simpler proxy is a high count of short HD segments (Steele's HD size bins are 0–100 kb, 100 kb–1 Mb and >1 Mb).
- **Unverified but likely:** our five COAD/READ tumours may be among Steele's 116 + 58 excluded samples. This could be checked by comparing their sample list (Supplementary Table 1) with ours.
- Exclusion rates span ~0.5% (Zack, pipeline QC only), ~1.8% (Steele, artefact-specific), 3.7% (Cheng, ASCAT failure) and 21% (Macintyre, noisy shallow WGS). A segment-based "noisy" flag affecting ~1–2% of TCGA is in line with the closest comparable study.

### Gaps
- The Drews 2022 Methods and Supplementary Methods could not be read (Nature/PMC blocked). Their QC criteria and the size of the starting cohort are unverified.
- Taylor et al. 2018 Cancer Cell (aneuploidy; ABSOLUTE): the full text was not available via Europe PMC, so their exclusions are unverified. As background, not checked here: Taylor used ABSOLUTE calls and excluded samples without a confident ABSOLUTE solution.
- Not checked for lack of budget: Bielski 2018 (WGD), Cohen-Sharir 2021, Li 2020 (PCAWG SV), and Steele's Nat Commun ASCAT reprocessing paper.
- The Broad pipeline's numeric segment-count cutoffs for TCGA (from the q-q knee) are not published on the pipeline page.

## 2. Problematic TCGA batches/centres or plate effects, SNP6 array QC (MAPD, waviness, GC wave)

### Takeaway
Array-level metrics (MAPD, Contrast QC, waviness) need raw intensities or CEL files and **cannot be computed from segments**. No source was found confirming a SNP6 MAPD cutoff of 0.35, and none documenting a copy-number-specific artefact at the TCGA-AA/TCGA-AG tissue source sites. The literature's practical answer is wave and noise artefacts that drive over-segmentation (PCAWG), which shows up in segments as hyper-segmentation.

### Cited Findings
- Thermo Fisher technical note: MAPD (median absolute pairwise difference of log2 ratios between adjacent probes) tracks copy-number performance, and lower MAPD means higher quality. No numeric SNP6 cutoff is given in the excerpt — [Thermo Fisher CN/SNP technote](https://documents.thermofisher.com/TFS-Assets/LSG/brochures/cn_snp_variation_technote.pdf)
- One SNP6 study removed arrays with Contrast QC <0.4 (a genotyping metric, not MAPD) — [PMC3084167](https://pmc.ncbi.nlm.nih.gov/articles/PMC3084167) (via search snippet; full text not read)
- Users on the Bioconductor forum report getting MAPD from Genotyping Console and ask what thresholds others use. This suggests there is no universal published SNP6 MAPD cutoff — [Bioconductor support](https://support.bioconductor.org/p/83859)
- The Broad SNP6 pipeline's probe-step noise metric is in effect a MAPD-like measure, with a data-driven threshold — [GenePattern](https://www.genepattern.org/affymetrix-snp6-copy-number-inference-pipeline/)
- PCAWG: "very heavy wave artifacts in the coverage" led some callers to "over-segment the genome to fit the noise" — [Dentro 2021](https://europepmc.org/article/PMC/PMC8054914)
- BACOM2.0 (TCGA data): "many normal/amplified copy regions or hemi-deletions were misclassified as homo-deletions". Imprecise normalisation can turn a non-deletion into a deletion, then into a homo-deletion under allelic balance — [BACOM2.0, PMC4563570](https://europepmc.org/article/PMC/PMC4563570)
- Cheng 2017: "random (Gaussian) noise in the signal may result in 'misclassification' of a homozygously deleted array probe". In other words, noise affects HD calls at the probe level — [Cheng 2017](https://europepmc.org/article/PMC/PMC5663922)
- TCGA batch effects are documented for exome *sequence variants* (tissue source site, plate, centre), with 999 batch-biased variants. This is not a copy-number result — [PMC5387285](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC5387285/)

### Inferences
- The thresholds in the 0.30–0.35 range commonly quoted for MAPD come from Thermo CytoScan/OncoScan guidance, not SNP6. **Unverified.** Do not cite 0.35 for SNP6 without a primary source.
- Onca's five outliers all come from two tissue source site codes (AA, AG). From memory, both are Indivumed sites (AA for COAD, AG for READ) — **unverified**. That clustering hints at a site, plate or batch effect. Testing it would need plate IDs from the full TCGA aliquot barcodes. No published confirmation was found.
- From segments alone, waviness shows up as many short segments alternating between neighbouring copy states. This resembles Steele's third artefactual signature ("small segment sizes of equal copy number in LOH and heterozygous segments") and Macintyre's "oscillating CN" feature.

### Gaps
- No primary Affymetrix/Thermo document giving a SNP6 MAPD threshold was found.
- No source documents copy-number plate effects for early TCGA COAD/READ batches or the AA/AG sites.

## 3. Homozygous deletions: expected number and size, implausible counts, filtering of artefactual HDs

### Takeaway
Real HDs are rare and small. Cheng 2017 (2,137 tumours) found a mean of ~0.87 HDs per tumour (1,865 HDs). Only 826 tumours (39%) had any HD at all, the median HD was 315 kb, and the per-tumour maximum in colon was 9. Against that baseline, 111–165 HD segments per tumour is more than an order of magnitude above the largest counts seen in any tumour type.

### Cited Findings
- "We identified 1865 homozygous deletions in total (median length: 315 kb), involving 826 tumours, each having on average 2.0 Mb (median 524 kb) homozygously deleted" (across 2,137 tumours) — [Cheng 2017](https://europepmc.org/article/PMC/PMC5663922)
- Table 1 per-case HD counts (mean, range):
  - colon: 125 cases, 98 HDs, 0.78 (0–9), median length 205 kb, 389 kb deleted per case
  - breast: 0.72 (0–8)
  - ovary: 0.83 (0–6)
  - liver: 0.75 (0–11)
  - kidney: "25 in 73 cases"
  - Source: [Cheng 2017](https://europepmc.org/article/PMC/PMC5663922)
- Cheng's permutation analysis showed "homozygous deletions are strongly depleted across the genome due to negative selection" — [Cheng 2017](https://europepmc.org/article/PMC/PMC5663922)
- Artefact filters in use:
  - Remove germline CNV probes before calling: Cheng used DGV; Zack used recurrent CNVs in TCGA normals, ~15% of markers — [Cheng 2017](https://europepmc.org/article/PMC/PMC5663922); [Zack 2013](https://europepmc.org/article/PMC/PMC3966983)
  - Cap total HD length at >25 Mb per genome, as Steele did — [Steele 2022](https://europepmc.org/article/PMC/PMC9242861)
  - Treat arm- or chromosome-scale HDs as implausible, as PCAWG did — [Dentro 2021](https://europepmc.org/article/PMC/PMC8054914)

### Inferences
- A cohort-calibrated count threshold is defensible. Our cohort's 99th percentile is 11, and Cheng's maximum is 11 (liver) and 9 (colon). An HD-count threshold somewhere in the ~15–20 range would sit above every per-tumour maximum in Cheng and above our own 99th percentile, and would flag the five tumours by a wide margin. This is my synthesis, not a published threshold.
- Pairing the count rule with Steele's >25 Mb total-HD rule covers both artefact modes: many small HDs, and a few huge ones.
- Since germline-CNV probes were masked before segmentation in most pipelines, recurrent HDs in our five tumours at DGV loci would point to a residual germline or normalisation problem. This could be checked against DGV.

### Gaps
- Bignell et al. 2010 Nature (cell-line HD/fragile-site study) was not read here. Its HD size distributions are not cited.
- Cheng's Table 1 counts come from 250K arrays, which have lower resolution than SNP6. SNP6 may legitimately call somewhat more small HDs. No SNP6-specific per-tumour HD distribution from the literature was found, beyond our own cohort data.

## 4. Common fragile sites in colorectal cancer

### Takeaway
Deletions at fragile sites (FHIT/FRA3B, WWOX/FRA16D, MACROD2/FRA20B, PARK2/FRA6E, PTPRD, DMD/FRAXC) are real and recurrent. Their HDs are usually treated as passenger "fragile-site" events rather than artefacts. Cheng 2017 explicitly modelled them as a separate null. In CRC, MACROD2 deletions are common (~17–30%), so a handful of fragile-site HDs is expected and should **not** trigger a noise flag.

### Cited Findings
- "These recurrent homozygous deletions occur either over tumour suppressors or over fragile sites". Cheng built a statistical model to separate the two — [Cheng 2017](https://europepmc.org/article/PMC/PMC5663922)
- Cheng's fragile-site null excluded FRA16B and FRA17A because they contain the tumour suppressors CDH1 and MAP2K4. "PTPRD has been suggested to be a tumour suppressor, while other reports indicate this is a fragile site". DMD sits within FRAXC — [Cheng 2017](https://europepmc.org/article/PMC/PMC5663922)
- MACROD2: whole-gene or microdeletion prevalence of ~30% in CRC (Sakthianandeswaren et al. 2018 Cancer Discovery; summarised in a 2018 Oncotarget follow-up). An earlier pan-cancer estimate gave 17% in CRC, the highest of any tumour type — [Oncotarget 2018](https://oncotarget.com/article/17776/text/); [PMC6145690](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC6145690/) (search snippets; full text not read)
- Loss of mismatch repair in CRC has been linked to more frequent FHIT and WWOX deletions. In one review cohort (n=52 CRC), FHIT and MACROD2 fragile-site regions were affected in >40% of cases (deletions generally, not only HDs) — [MDPI IJMS 2022](https://mdpi.com/1422-0067/23/9/5080) (search snippet)
- PCAWG counted an SV as a driver only when recurrent breakpoints fell "at a non-fragile site" — [Dentro 2021](https://europepmc.org/article/PMC/PMC8054914)

### Inferences
- In a noise flag, fragile-site HDs could be counted separately or down-weighted, so that a CRC with 3–6 HDs at FHIT/WWOX/MACROD2/PARK2/PTPRD is not penalised. 111–165 HDs cannot be explained by the ~10–20 known common fragile-site loci, so excluding them would not rescue the five outliers.

### Gaps
- No exact per-gene HD frequencies (as opposed to any-deletion frequencies) for FHIT/WWOX in TCGA CRC were verified.

## 5. Robust statistics for outlier flagging of segment counts

### Takeaway
Published approaches are data-driven rather than fixed. The Broad pipeline uses the "knee" of a q-q plot of log segment count. PCAWG uses MAD as a confidence measure for purity agreement. Steele uses signature attribution. No study was found that applies a formal median-plus-k×MAD rule to segment counts.

### Cited Findings
- Broad SNP6 pipeline: segment count is compared with a threshold chosen by "examining a q-q plot of its log and identifying the knee" — [GenePattern](https://www.genepattern.org/affymetrix-snp6-copy-number-inference-pipeline/)
- PCAWG: "the median absolute deviation is calculated to capture the amount of agreement between the [purity] calls and is used as a measure of confidence" — [Dentro 2021](https://europepmc.org/article/PMC/PMC8054914)
- Steele 2022: segment number rises roughly linearly with fraction of genome LOH across tumour types. Total segment count therefore varies with biology (CIN level), and a raw segment-count cutoff would penalise genuinely unstable tumours — [Steele 2022](https://europepmc.org/article/PMC/PMC9242861)

### Inferences
- With a median of 0, a plain MAD is 0 and a robust z-score is undefined. Workable options:
  - a cohort percentile cutoff (e.g. ≥99.5th or ≥99.9th), possibly per tumour type
  - median + k×MAD on log(1+count)
  - a fixed count anchored to Cheng's maxima (0–11 per tumour)
- Flagging on HD count or short-HD burden is more specific to artefact than total segment count, which is confounded by real CIN.
- Criteria that are **segment-only** (computable in Onca):
  - HD count
  - total HD length (Steele >25 Mb)
  - largest HD size (arm-scale implausible, per PCAWG)
  - total segment count and short-segment fraction
  - oscillation between adjacent states
  - cohort percentiles of all of the above
- Criteria that **need raw data**: MAPD, Contrast QC, the probe-step noise metric, GC-wave/waviness indices, and ASCAT goodness-of-fit if not supplied.

### Gaps
- No published median+k·MAD segment-count rule was found for TCGA copy number. The proposed rules above are synthesis.
