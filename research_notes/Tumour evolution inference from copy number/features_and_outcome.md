# Tumour evolutionary features (copy number, optionally mutations) and resistance, aggression, metastasis and prognosis

Scope: evidence linking features a copy-number-first tool (Onca) could derive to clinical outcomes. Notes written 2026-11-20.

Verification legend, used throughout:
- **[V]** means the number was checked this session against the primary paper's full text, abstract, or PMC copy.
- **[K]** means it comes from background knowledge of the literature and was NOT re-checked this session. The report writer should treat [K] numbers as needing checking before they are quoted in user-facing text. DOIs marked "(DOI unverified)" need checking too.

Overarching caveat for every feature below: nearly all of these associations are prognostic (they link to outcome) and come from retrospective observational cohorts. Very few have been shown to predict benefit from a specific treatment. The main exception is the CIN-signature chemotherapy-resistance work, and even that uses emulated trials rather than real prospective randomised trials. None is a validated clinical biomarker for treatment choice. Pan-cancer hazard ratios mix cancer types with very different baseline CNA burden, so effects often weaken or disappear within individual types.

---

## 1. Whole-genome doubling (WGD): outcome, aggression, drug tolerance

### Takeaway
WGD is the most robust macro-level CN feature. It occurs in about 30% of tumours, and its link to worse survival has been replicated pan-cancer, with modest effect size overall (adjusted HR about 1.2) and larger effects in specific contexts (pancreatic, KRAS-mutant CRC, TP53-wild-type ER+ breast). Mechanistic work shows WGD tolerates aneuploidy and creates specific vulnerabilities (KIF18A). It is defensible to report as a research inference, provided it is framed as a prognostic association whose size depends on cancer type.

### Cited Findings
- **Bielski et al. 2018, Nat Genet 50:1189 (doi:10.1038/s41588-018-0165-1).** MSK-IMPACT cohort of 9,692 prospectively sequenced advanced cancers; WGD in 28.2% (TCGA validation about 31%). **[V]** — [PMC6072608](https://pmc.ncbi.nlm.nih.gov/articles/PMC6072608)
  - Pan-cancer overall survival, unadjusted: HR 1.3 (95% CI 1.2–1.4), p = 3.9×10⁻⁷. Adjusted for cancer type, age and TP53 status: **HR 1.18 (1.08–1.32), p = 0.0005**. Stage is not listed as a covariate; the cohort is advanced/metastatic. **[V]** — [PMC6072608](https://pmc.ncbi.nlm.nih.gov/articles/PMC6072608)
  - Primary pancreatic cancer: HR 3.1 (1.6–6.1), p = 0.003, adjusted for age, resection status and TP53. Replicated in an ICGC resected cohort (the text gives no HR). **[V]** — [PMC6072608](https://pmc.ncbi.nlm.nih.gov/articles/PMC6072608)
  - KRAS-mutant colorectal cancer: HR 2.8 (1.5–5.2). Adjusted for age, MSI and sidedness: **HR 2.3 (1.2–4.4), p = 0.015**. WGD was seen only in MSS tumours (36% of CRC). **[V]** — [PMC6072608](https://pmc.ncbi.nlm.nih.gov/articles/PMC6072608)
  - ER+/HER2− breast, TP53-wild-type only: adjusted HR 2.1 (1.1–3.7), p = 0.016. No association in TP53-mutant tumours. **[V]** — [PMC6072608](https://pmc.ncbi.nlm.nih.gov/articles/PMC6072608)
  - After adjusting for TP53, WGD was generally NOT enriched in metastases compared with primaries, except in NSCLC, pancreatic and prostate. In an independent prostate cohort it was 46% in metastases vs 6% in primaries. Overall CNA burden was not significantly prognostic in the CRC and breast cohorts. The paper did not analyse drug response directly. **[V]** — [PMC6072608](https://pmc.ncbi.nlm.nih.gov/articles/PMC6072608)
- **Dewhurst et al. 2014, Cancer Discov 4:175 (doi:10.1158/2159-8290.CD-13-0285).** Isogenic tetraploid cells tolerated chromosome segregation errors and generated chromosomal heterogeneity faster. In a stage II/III colorectal cancer cohort, WGD was associated with poorer relapse-free survival. Cohort size was small (on the order of 100) and the exact HR was not retrieved. **[K]**
- **Quinton et al. 2021, Nature 590:492 (doi:10.1038/s41586-020-03133-3).** WGD cells depend on the mitotic kinesin KIF18A. Cohen-Sharir et al. 2021 (Nature 590:486, doi:10.1038/s41586-020-03114-6) found the same for highly aneuploid cells. This is preclinical (cell lines and dependency screens) and suggests a WGD-selective vulnerability; KIF18A inhibitors entered early-phase trials. It is NOT evidence that WGD predicts any drug benefit in patients. **[K]**
- **Prasad et al. 2022 (Cancer Res; "Whole-genome duplication shapes the aneuploidy landscape of human cancers"; DOI unverified).** Pan-cancer TCGA/CCLE analysis: WGD+ tumours carry different, more permissive aneuploidy patterns, and WGD+ cell lines show altered drug sensitivities. Cell-line drug associations are hypothesis-generating only. **[K]**
- **TRACERx 421 (Frankell et al. 2023, Nature 616:525, doi:10.1038/s41586-023-05783-5).** **Subclonal WGD** and recent subclonal expansion were associated with shorter disease-free survival in NSCLC and were described as better relapse predictors than ITH alone. — [Nature](https://www.nature.com/articles/s41586-023-05783-5); [search summary of full text] **[V for direction; HR for subclonal WGD not retrieved]**
- Experimental and observational work also links aneuploidy and WGD to tolerating chemotherapy and targeted drugs (for example Replogle et al. 2020 PNAS, doi:10.1073/pnas.2009506117; Lukow et al. 2021 Dev Cell, doi:10.1016/j.devcel.2021.07.009). The evidence is mostly cell lines, and the effect depends on context: aneuploidy can also sensitise. **[K]**

### Inferences
- Defensible for Onca: "WGD detected; in large cohorts WGD is associated with modestly worse survival (pan-cancer adjusted HR about 1.2), with stronger associations reported in specific contexts." Report the cancer-type-specific HR only when the input cancer type matches, and include the TP53 interaction for ER+ breast.
- WGD calls from CN alone depend on purity/ploidy fitting. A wrong ploidy solution flips the call, so the tool should carry the ploidy-fit confidence into the statement (this ties into the existing QC verdict).
- Do not frame KIF18A as actionable; describe it as a "preclinical vulnerability under investigation."

### Gaps
- Exact Dewhurst 2014 cohort HR, and Prasad 2022 DOI and effect sizes, were not re-verified.
- Bielski's outcome analysis did not adjust for stage, and no study has shown WGD predicts response to a specific systemic therapy in a prospective trial.

---

## 2. Chromosomal instability (CIN) level, ongoing CIN, CN burden (FGA/PGA) and CIN signatures

### Takeaway
CN burden (fraction genome altered) is a replicated prognostic factor, strongest in prostate cancer, where it is independent of Gleason grade and CAPRA score. The relationship between CIN and outcome is not monotonic: extreme CIN can relate to better outcome (Birkbak 2011; Andor 2016's >4 clones). CIN signatures (Drews 2022) are a descriptive compendium. The chemotherapy-resistance predictions come from a separate 2025 Nat Genet paper (Thompson et al.) using emulated trials, with HRs of about 1.5–7 and commercial conflicts. Bakhoum 2018 (CIN → metastasis via cGAS-STING) is mechanistic and mostly preclinical.

### Cited Findings
- **Hieronymus et al. 2018, eLife 7:e37294 (doi:10.7554/eLife.37294).** CNA burden was associated with prostate cancer-specific death in a conservatively treated (non-surgical) cohort, independent of Gleason sum and CAPRA score. Events: 47 metastases and 43 prostate cancer deaths. The association was also tested in breast, endometrial, kidney, thyroid and colorectal cancer and held to varying degrees. **[V]** — [eLife](https://elifesciences.org/articles/37294). Per-quartile HRs were not retrieved this session.
- **Lalonde et al. 2014, Lancet Oncol 15:1521 (doi:10.1016/S1470-2045(14)71021-6).** Percent genome alteration (PGA) predicted biochemical recurrence in intermediate-risk localised prostate cancer, independent of clinical variables. Hieronymus et al. 2014 PNAS (doi:10.1073/pnas.1411446111) also found CN burden predicted recurrence and metastasis after prostatectomy. **[K]**
- **Birkbak et al. 2011, Cancer Res 71:3447 (doi:10.1158/0008-5472.CAN-10-3667).** "Paradoxical" relationship: extreme CIN was associated with improved outcome compared with intermediate CIN in ER-negative breast, ovarian, gastric and NSCLC cohorts. The inverse was found in ER+ breast. Supports a "just-right" or trade-off model. **[K]**
- **Andor et al. 2016, Nat Med 22:105 (doi:10.1038/nm.3984).** Mortality risk rose with >2 clones but fell again with >4 coexisting clones, consistent with a cost-benefit trade-off of instability. — [PMC4830693](https://pmc.ncbi.nlm.nih.gov/articles/PMC4830693) **[V via abstract]**
- **Bakhoum et al. 2018, Nature 553:467 (doi:10.1038/nature25432).** Missegregation → micronuclei rupture → cytosolic DNA → cGAS-STING → non-canonical NF-κB, which promotes invasion and metastasis. Reducing CIN (KIF2B/MCAK overexpression) delayed metastasis even in highly aneuploid models (MDA-MB-231, PDX). Includes a correlative human analysis of a CIN/STING-related gene signature and metastasis. Key point: **ongoing CIN, not static aneuploidy,** drove metastasis. — [Crick summary](https://www.crick.ac.uk/research/publications/chromosomal-instability-drives-metastasis-through-a-cytosolic-dna-response); [Nat Rev Cancer highlight](https://www.nature.com/articles/nrc.2018.16) **[V for mechanism]**
- **Watkins et al. 2020, Nature 587:126 (doi:10.1038/s41586-020-2698-6).** Multi-region analysis (about 1,400 samples, 394 tumours across 22 types) showed pervasive ongoing CIN, including parallel/convergent events and mirrored subclonal allelic imbalance (MSAI). The same loci are hit repeatedly in different subclones, indicating selection. Focus was evolutionary rather than outcome. **[K]**
- **Drews et al. 2022, Nature 606:976 (doi:10.1038/s41586-022-04789-9).** 7,880 samples across 33 cancer types. 17 CN signatures linked to CIN mechanisms (HRD, replication stress, chromothripsis, WGD timing and so on). About 80% of samples had detectable CIN. The paper frames itself as a resource, not a validated treatment predictor; it did report hypothesis-level associations with drug sensitivity in cell lines. — [Cambridge repository](https://www.repository.cam.ac.uk/handle/1810/384771); [CRUK CI](https://www.cruk.cam.ac.uk/publications/a-pancancer-compendium-of-chromosomal-instability/) **[V]**
- **Thompson, Madrid, Hernando et al. 2025, Nat Genet 57:1708 (doi:10.1038/s41588-025-02233-y).** CIN-signature biomarkers predicting resistance to platinum, taxane and anthracycline. Emulated trials in real-world cohorts (n = 840). **[V]** — [PMC12283407](https://pmc.ncbi.nlm.nih.gov/articles/PMC12283407/)
  - Primary HGSOC, platinum (n = 352, single-arm emulation): **HR 1.46 (1.12–1.90), p = 0.0049**
  - Relapsed ovarian, taxane (n = 112, RCT emulation): **HR 7.44 (3.97–20.46), p = 0.0003**
  - Metastatic prostate, taxane (n = 238, RCT emulation): **HR 5.46 (2.19–13.63), p = 0.0003**
  - Metastatic breast, taxane (n = 134, RCT emulation): **HR 3.98 (1.20–13.22), p = 0.024**
  - Metastatic breast, anthracycline (n = 108, enrichment emulation): HR 3.69 (1.87–7.28); relapsed ovarian, anthracycline: HR 1.88 (1.03–3.44); sarcoma, anthracycline (n = 27): HR 3.59 (1.19–10.81)
  - Caveats stated by the authors: retrospective design; no correction for multiple testing; missing covariates (stage and Gleason grade in prostate; stage in sarcoma); anthracycline thresholds derived from only 23 ex vivo models; wide CIs in pilot cohorts; tissue–plasma concordance 83%; authors hold equity in Tailor Bio Ltd and are named on patents.
- **Macintyre et al. 2018, Nat Genet 50:1262 (doi:10.1038/s41588-018-0179-8).** Seven CN signatures in HGSOC from shallow WGS; signature exposures were associated with overall survival and platinum-resistant relapse. This is the precursor to the Drews and Thompson work. **[K]**
- **Nguyen et al. 2022, Cell 185:563 (doi:10.1016/j.cell.2022.01.003; MSK-MET, >25,000 patients).** CIN (FGA) correlated strongly with metastatic burden in prostate adenocarcinoma, lung adenocarcinoma and HR+/HER2+ breast, but not in others such as colorectal. — [PMC9147702](https://pmc.ncbi.nlm.nih.gov/articles/PMC9147702) **[V for direction; effect sizes not retrieved]**

### Inferences
- CN burden/FGA is the most defensible "aggression" metric for prostate cancer specifically. In other types, report it as context with a type-specific caveat, because the relationship is non-linear and type-dependent (Birkbak; Nguyen showed no association in CRC).
- A single CN profile cannot measure **ongoing** CIN, which is what Bakhoum shows drives metastasis. Static FGA is only a proxy. Subclonal CN heterogeneity, MSAI from multi-region or longitudinal samples, or a high-CIN signature are better proxies. Onca should label FGA as "accumulated CN burden," not "ongoing instability."
- CIN-signature resistance prediction is the closest thing to a treatment-response claim. If Onca reports anything related, it must say "a retrospective, emulated-trial study (single group, commercial interest) reported…" and must never recommend for or against a drug.

### Gaps
- Hieronymus 2018 per-quartile HR/CI, and Birkbak 2011 cohort sizes, were not re-verified.
- No independent group has yet replicated the Thompson 2025 predictive biomarkers, as far as could be found.

---

## 3. Subclonal diversity / intratumour heterogeneity (ITH) and outcome

### Takeaway
Copy-number ITH, not mutational ITH, predicts relapse in NSCLC. TRACERx found this in the first 100 patients (HR 4.9) and replicated it with a smaller effect in TRACERx 421 (HR 1.38). Pan-cancer single-sample estimates (Andor 2016: >2 clones HR 1.49) agree in direction but depend heavily on method. Robust in NSCLC multi-region data; weaker and noisier from single biopsies.

### Cited Findings
- **Jamal-Hanjani et al. 2017, NEJM 376:2109 (doi:10.1056/NEJMoa1616288).** Multi-region WES of 100 early-stage NSCLC tumours, resected before systemic therapy. Median 30% of mutations and 48% of CNAs subclonal. High SCNA-ITH → recurrence or death **HR 4.9, p = 4.4×10⁻⁴**, still significant in multivariable analysis. Subclonal mutation burden was not prognostic (HR 0.86, p = 0.70). — [search summary of abstract](https://www.med.upenn.edu/timm/assets/user-content/documents/Fall%202023/nejmoa1616288.pdf) **[V]**. The 95% CI was not retrieved this session. The multivariable covariates (stage, histology, age, adjuvant therapy, smoking) are **[K]**.
- **Frankell et al. 2023, Nature 616:525 (TRACERx 421; doi:10.1038/s41586-023-05783-5).** 1,644 regions from 421 patients; DFS model with n = 392. **SCNA-ITH HR 1.38 (95% CI 1.03–1.83)**; mutational ITH HR 0.85 (0.64–1.13), not significant. Subclonal WGD and recent subclonal expansion predicted relapse better. — [Nature](https://www.nature.com/articles/s41586-023-05783-5) **[V]**
  - Replication note: the effect shrank from 4.9 (n = 100) to 1.38 (n = 392). This is a classic winner's-curse pattern; the larger estimate is the more credible one.
- **Andor et al. 2016, Nat Med 22:105 (doi:10.1038/nm.3984).** 1,165 TCGA exomes, 12 cancer types; clones at ≥10% called with EXPANDS/PyClone. 86% had ≥2 clones. **>2 clones: HR 1.49 (1.20–1.87)** for death. Risk fell when >4 clones coexisted. A driver mutation typically found in small clones was a risk factor (HR 2.15, 1.71–2.69). — [PMC4830693](https://pmc.ncbi.nlm.nih.gov/articles/PMC4830693) **[V via abstract]**
- **Morris et al. 2016, Oncotarget (>3,300 tumours, 9 cancer types)** is a related pan-cancer ITH–survival study. ITH was associated with worse survival in several types. — [Oncotarget](https://oncotarget.com/article/7067) **[K for specifics]**
- **McGranahan et al. 2015, Sci Transl Med 7:283ra54 (doi:10.1126/scitranslmed.aaa1408).** Pan-cancer clonal/subclonal driver timing across 9 types (about 2,700 tumours). Early drivers (for example TP53 in some types) tend to be clonal; PI3K pathway alterations are often subclonal. Some subclonal drivers are potential resistance mechanisms (for example in targeted-therapy contexts). Mainly evolutionary, with limited outcome analysis. **[K]**
- **Martínez-Ruiz et al. 2023, Nature 616:543 (doi:10.1038/s41586-023-05706-4) and Al Bakir et al. 2023, Nature 616:534 (doi:10.1038/s41586-023-05729-x), TRACERx.** Metastasis-seeding clones showed increased CIN, with enriched losses of tumour suppressors and CCND1 amplification (from a Cambridge-hosted abstract whose authors could not be confirmed). Polyclonal seeding was associated with extrathoracic recurrence and poor outcome, per a review. — [review, PMC10409755](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10409755/); [Cambridge abstract](https://api.repository.cam.ac.uk/server/api/core/bitstreams/44418fa0-8e01-4941-bace-f7e28e48e21c/content) **[partially V; DOIs K]**

### Inferences
- From a single sample, Onca can estimate clone count/subclonal CN fraction only approximately. Without multi-region data, a "high SCNA-ITH" claim mainly rests on NSCLC evidence. Report it as "subclonal CN fraction elevated; in NSCLC multi-region studies higher SCNA heterogeneity was associated with shorter DFS (HR 1.38 in n = 392)."
- The non-monotonic Andor result argues against simple "more heterogeneity = worse" messaging.

### Gaps
- No large single-biopsy, CN-only validation of SCNA-ITH as prognostic outside NSCLC was found in this session.

---

## 4. Subclonal SCNAs and relapse

### Takeaway
The proportion of subclonal SCNAs is the specific variable behind the TRACERx relapse association (above). The replicated estimate is HR about 1.4 per high vs low in 392 patients. Subclonal WGD and recent subclonal expansion add information.

### Cited Findings
- Jamal-Hanjani 2017: tumours with a high proportion of subclonal SCNAs (above the median) had HR 4.9 for recurrence or death; multivariable analysis significant. — [NEJM PDF mirror](https://www.med.upenn.edu/timm/assets/user-content/documents/Fall%202023/nejmoa1616288.pdf) **[V]**
- Frankell 2023: SCNA-ITH HR 1.38 (1.03–1.83); subclonal expansion and subclonal WGD predicted relapse. — [Nature](https://www.nature.com/articles/s41586-023-05783-5) **[V]**
- In the review summary, tumours with a recent large subclonal expansion in at least one region had reduced DFS. — [PMC10409755](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10409755/) **[V]**

### Inferences
- Reportable as a research inference for NSCLC with multi-region input. For single-sample input in other cancer types, keep it qualitative and give the NSCLC evidence as context only.

### Gaps
- HR for the subclonal expansion score was not retrieved.

---

## 5. LOH timing, early vs late events, clonal vs subclonal drivers

### Takeaway
Timing studies (PCAWG) show that many arm-level gains, LOH events and WGD happen early, often years to decades before diagnosis. This supports inferring the order of tumourigenesis from CN. Direct prognostic evidence for event timing is thin. The strongest outcome links are for subclonal drivers in CLL (mutation-based) and HLA LOH as immune escape.

### Cited Findings
- **Gerstung et al. 2020, Nature 578:122 (PCAWG; doi:10.1038/s41586-019-1907-7).** 2,658 whole genomes. Copy-number gains can be timed with molecular clocks. Early drivers are often clonal (TP53, KRAS, CDKN2A, chr arm gains such as 7, 8q in some types). WGD and many gains happen early, sometimes more than a decade before diagnosis. This informs inference of evolutionary order; it is not a prognostic study. **[K]**
- **Landau et al. 2013, Cell 152:714 (doi:10.1016/j.cell.2013.01.019).** In CLL (n = 149 for evolution analyses), presence of a subclonal driver was associated with shorter failure-free survival, independent of other factors. This is mutation-based and haematological, and was replicated in later CLL cohorts (Landau 2015 Nature). **[K]**
- **McGranahan et al. 2017, Cell 171:1259 (doi:10.1016/j.cell.2017.10.001).** HLA LOH (LOHHLA) in about 40% of early-stage NSCLC, often subclonal and enriched in metastases. Associated with higher subclonal neoantigen burden, which suggests immune escape. Outcome association not established. **[K]**
- **Watkins 2020** (above): mirrored subclonal allelic imbalance and parallel LOH at the same loci in different subclones indicate ongoing selection for LOH. **[K]**

### Inferences
- Defensible: "Event X is predicted clonal/early, consistent with an initiating or early role." That is evolutionary inference, not prognosis.
- Not defensible from current evidence: a prognosis based on event timing alone.
- HLA LOH needs HLA-typed allele-specific CN, which may be beyond Onca's scope.

### Gaps
- No large study was found linking CN-derived timing (for example early vs late WGD) to survival with adjusted effect sizes.

---

## 6. Recurrent relapse-, metastasis- and resistance-specific CN changes

### Takeaway
The strongest and most replicated CN-resistance links are **AR amplification in castration-resistant prostate cancer**, **MET amplification (and less often ERBB2) as EGFR-TKI resistance** in NSCLC, **CCNE1 amplification in primary platinum resistance in HGSOC**, and **BRCA1/2 reversion** in acquired PARP-inhibitor/platinum resistance (the reversion itself is sequence-level, not CN). Hartwig shows treatment selects known resistance drivers in about half of treated metastatic patients, while the karyotype stays largely conserved between primary and metastasis.

### Cited Findings
- **AR amplification, CRPC.** Visakorpi et al. 1995 Nat Genet 9:401 (doi:10.1038/ng0495-401): AR amplification found in about 30% of hormone-refractory tumours and absent in untreated primaries. Robinson et al. 2015 Cell 161:1215 (SU2C mCRPC, n = 150; doi:10.1016/j.cell.2015.05.001): AR alterations in about 63%, mostly amplification. Romanel et al. 2015 Sci Transl Med 7:312re10 (doi:10.1126/scitranslmed.aac9511): plasma AR gain associated with abiraterone resistance and worse survival. Replicated in ctDNA studies (Annala/Wyatt 2018 Cancer Discov; Conteduca 2017 Ann Oncol). **[K]** Strong and replicated.
- **MET amplification, EGFR-TKI resistance.** Engelman et al. 2007 Science 316:1039 (doi:10.1126/science.1141478): MET amplification causing gefitinib resistance, about 20% of resistant cases in early series. Takezawa et al. 2012 Cancer Discov (doi:10.1158/2159-8290.CD-12-0108): ERBB2 amplification in about 12% of resistant cases. After osimertinib, MET amplification is among the most common resistance mechanisms (about 15–25% in series). **[K]** Strong and replicated.
- **CCNE1 amplification, platinum resistance in HGSOC.** Etemadmoghadam et al. 2009 Clin Cancer Res (doi:10.1158/1078-0432.CCR-08-2442; DOI unverified): CCNE1 gain associated with primary treatment failure. Patch et al. 2015 Nature 521:489 (doi:10.1038/nature14410; AOCS n = 92): CCNE1 amplification enriched in primary resistance/refractory disease; acquired resistance included BRCA reversion, ABCB1 fusions and loss of BRCA1 promoter methylation. CCNE1-amplified tumours are largely mutually exclusive with HRD. **[K]** Replicated.
- **BRCA reversion.** Edwards et al. 2008 Nature 451:1111 (doi:10.1038/nature06548) and Sakai et al. 2008 Nature 451:1116: secondary BRCA2 mutations restore function and cause platinum/PARPi resistance. Later ctDNA studies (Lin et al. 2019 Cancer Discov, ARIEL2) linked pre-treatment reversions to shorter PFS on rucaparib. These are sequence events; CN can only show loss of HRD scarring indirectly, and HRD scars persist after reversion ("genomic scar memory"). **[K]**
- **ESR1.** Resistance to aromatase inhibitors is driven mainly by ESR1 **point mutations** (for example Y537S, D538G), not amplification. ESR1 amplification as a resistance marker is controversial and conflicting across studies. **[K]** Not suitable for a CN-based resistance claim.
- **MYC, MDM2, CDKN2A.** MYC gain is common and is enriched in metastatic/late stages in several types (for example 8q gain in prostate associated with poor prognosis). MDM2 amplification is associated with hyperprogression on immune-checkpoint therapy only in small case series (Kato et al. 2017 Clin Cancer Res, n ≈ 155; weak). CDKN2A homozygous deletion is prognostic in IDH-mutant astrocytoma: it grades tumours as WHO grade 4 in the 2021 classification, backed by multiple cohorts. **[K]**
- **Hartwig metastatic vs primary (Martínez-Jiménez et al. 2023, Nature 618:333; doi:10.1038/s41586-023-06054-z).** 7,108 WGS tumours across 5 cohorts (PCAWG primaries reprocessed through the Hartwig pipeline). Metastases show **lower ITH and a largely conserved karyotype**, with a modest increase in mutations. Treatment selects known therapy-resistance drivers in about half of treated patients. Genomic instability (TP53, ploidy) is linked to these differences per commentary. Sample counts differ across versions (7,108 vs 5,365 after selection). — [Nature PDF](https://www.nature.com/articles/s41586-023-06054-z.pdf); [commentary PMC10539520](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10539520/) **[V]**
- **MSK-MET (Nguyen 2022 Cell).** Within cancer types, metastatic tumours generally had higher FGA, WGD frequency and TMB than primaries. CIN correlated with metastatic burden in specific types. Organ-specific genomic correlates included, for example, metastasis site associations of specific alterations. — [PMC9147702](https://pmc.ncbi.nlm.nih.gov/articles/PMC9147702) **[V for direction]**
- **GLASS (Barthel et al. 2019, Nature 576:112; doi:10.1038/s41586-019-1775-1).** Longitudinal glioma (222 adult patients). Driver landscape largely stable at recurrence. Treatment-associated hypermutation after temozolomide (IDH-mutant). Acquired aneuploidy and specific CN changes (for example CDKN2A deletion, CCND2 amplification) at recurrence were associated with worse outcome. **[K]** The direction is reliable; the exact effect sizes need checking.

### Inferences
- Onca can defensibly flag "AR amplification (castration-resistance-associated)," "MET/ERBB2 amplification (known EGFR-TKI escape)" and "CCNE1 amplification (associated with primary platinum resistance in HGSOC)" as context-dependent resistance-associated events. These are well replicated. Statements need the cancer type plus treatment context, framed as "reported in the literature as associated with," not as a prediction for this patient.
- BRCA reversion and ESR1 resistance are mostly sequence-level. Without mutation data, Onca should not claim them.
- The Hartwig "conserved karyotype" finding means metastatic CN often resembles the primary's. Divergent CN in a metastasis (for example a new focal amplification) is the informative signal.

### Gaps
- Precise prevalences and HRs for AR, MET, CCNE1 and GLASS were not re-verified this session.
- No consolidated meta-analysis of CN-resistance drivers was found.

---

## 7. Aneuploidy and immune evasion

### Takeaway
Pan-cancer, high aneuploidy (especially arm/whole-chromosome-level SCNA) correlates with reduced cytotoxic immune infiltration. In small melanoma checkpoint cohorts it correlated with worse outcome. Replication is mixed in large ICI cohorts once TMB is accounted for.

### Cited Findings
- **Davoli et al. 2017, Science 355:eaaf8399 (doi:10.1126/science.aaf8399).** 5,255 TCGA tumour/normal samples, 12 cancer types. Highly aneuploid tumours had lower markers of cytotoxic immune cells (especially CD8+ T cells) and higher proliferation markers. Arm/chromosome-level SCNAs related more strongly to immune evasion than focal SCNAs. In melanoma checkpoint trial data (CTLA-4 cohorts, small n), high aneuploidy correlated with poorer survival. — [PMC5592794](https://pmc.ncbi.nlm.nih.gov/articles/PMC5592794) **[V]**
- Spurr et al. 2022 (Nat Genet? DOI unverified) analysed large ICI cohorts (MSK) and found high aneuploidy associated with worse ICI outcomes, independent of TMB in some types. **[K, needs verification]**
- Bakhoum 2018: CIN-driven cGAS-STING with chronic activation can be co-opted toward immune suppression and metastasis. — [Crick](https://www.crick.ac.uk/research/publications/chromosomal-instability-drives-metastasis-through-a-cytosolic-dna-response) **[V]**

### Inferences
- Onca could say "high arm-level aneuploidy has been associated with reduced immune infiltration (pan-cancer TCGA)." This is a correlative TME inference and links to the parked TME/immunotherapy module. ICI-outcome claims should stay hypothesis-level.

### Gaps
- The large-cohort ICI replication (Spurr 2022) was not verified this session.

---

## 8. Copy-number evolution under therapy (PCAWG timing implications, ctDNA longitudinal CN)

### Takeaway
Longitudinal CN tracking is feasible with shallow WGS of plasma (ichorCNA). ctDNA tumour fraction and the appearance of specific CN events (AR gain, MET amplification) track resistance and are prognostic. This is a strong rationale for Onca accepting serial CN profiles.

### Cited Findings
- **Adalsteinsson et al. 2017, Nat Commun 8:1324 (doi:10.1038/s41467-017-00965-y).** ichorCNA: tumour fraction and CN from ultra-low-pass WGS of cfDNA; reliable at ≥10% tumour fraction. Stover et al. 2018 JCO (doi:10.1200/JCO.2017.76.0033): in metastatic TNBC, ctDNA tumour fraction ≥10% associated with worse survival. **[K]**
- **Romanel 2015 / Annala 2018:** plasma AR gain predicts poor response to abiraterone/enzalutamide (see section 6). **[K]**
- **Thompson 2025:** CIN signatures can be derived from cfDNA; only 9/29 plasma samples had high ctDNA, and tissue–plasma concordance was 83.3%. — [PMC12283407](https://pmc.ncbi.nlm.nih.gov/articles/PMC12283407/) **[V]**
- **Hartwig 2023:** therapy-resistance drivers were selected in about half of treated patients, showing therapy shapes metastatic genomes. — [Nature PDF](https://www.nature.com/articles/s41586-023-06054-z.pdf) **[V]**
- **Gerstung 2020 PCAWG:** many CN events precede diagnosis by years. CN present at diagnosis is mostly clonal truncal history; events arising under therapy are distinguishable only with serial samples. **[K]**
- **TRACERx ctDNA (Abbosh et al. 2017, Nature 545:446, doi:10.1038/nature22364; Abbosh et al. 2023, Nature 616:553):** ctDNA detection before and after surgery predicts relapse in NSCLC. These assays are mutation-based (bespoke panels), not CN. **[K]**

### Inferences
- For serial inputs, Onca could report "newly acquired" vs "persistent" CN events and changes in tumour fraction. This is supported, but low tumour fraction (<10%) limits CN calls; the QC verdict should gate this.

### Gaps
- No large study was found validating CN-only (non-targeted) longitudinal ctDNA change as a predictor of treatment failure with HRs, outside prostate (AR) and Thompson 2025.

---

## Summary of robustness: what a CN-based tool could defensibly report

| Feature | Evidence strength | Effect size (best estimate) | Independent of covariates? | Defensible in Onca? |
|---|---|---|---|---|
| WGD | Strong, replicated pan-cancer | adj. HR 1.18 pan-cancer; 2–3 in pancreatic, KRAS-mut CRC, TP53-wt ER+ breast | Yes (type, age, TP53); stage not adjusted | Yes, as a prognostic association; type-specific |
| CN burden / FGA | Strong in prostate; mixed elsewhere | prostate: independent of Gleason/CAPRA | Yes in prostate | Yes for prostate; context only elsewhere |
| SCNA-ITH / subclonal SCNA | Replicated in NSCLC (TRACERx) | HR 4.9 (n=100) → 1.38 (n=392) | Yes (multivariable) | Yes for NSCLC multi-region; caution for single sample |
| Clone count (pan-cancer) | Single study, method-dependent | >2 clones HR 1.49; non-monotonic | Partial | Qualitative only |
| CIN signatures → chemo resistance | Single group, emulated trials, COI | HR 1.46 (platinum) to 7.4 (taxane) | Partial (missing covariates) | Only as "reported research association," never advice |
| Ongoing CIN → metastasis (cGAS-STING) | Mechanistic, preclinical | n/a | n/a | Background explanation only |
| AR / MET / ERBB2 / CCNE1 amplification → resistance | Strong, replicated | prevalence-based | n/a | Yes, as context-dependent known resistance-associated events |
| Aneuploidy → immune evasion | Correlative, replicated in TCGA | correlation | Partial | As a TME hypothesis |
| Event timing (clonal/early) | Strong for ordering; weak for prognosis | n/a | n/a | Yes for evolutionary narrative; not for prognosis |
