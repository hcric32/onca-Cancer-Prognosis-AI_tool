# How sample-quality (QC) verdicts are communicated for tumour copy-number / genomic profiling

Scope: how QC outcomes are structured and worded in clinical reporting standards, clinical/commercial pipelines and research tools, and what transfers to Onca (a research-only tool that needs one overall input-quality verdict plus per-check reasons). Researched 2026-11-11. Items marked **[UNVERIFIED]** come from background knowledge and were not confirmed against a primary source in this session.

## 1. Professional standards: what must a report say when purity is low or data quality is borderline?

### Takeaway
The major guidelines do **not** set a pass / qualified / fail vocabulary. What they require is that uncertainty from sample adequacy and tumour content is **stated on the report**, that regions or genes that failed QC are **declared as failed** rather than left out silently, and that the methods/limitations section names the assay's low-tumour-fraction blind spots (e.g. "lack of sensitivity for detecting abnormalities present in a low proportion of cells"). Pass/fail categories come from individual labs and vendors, not from the standards.

### Cited Findings
- AMP/ASCO/CAP 2017 (Li et al., J Mol Diagn 19:4–23), "Other Reporting Elements": "Uncertainty, if present, must be communicated in reports; this includes issues of sequence quality, sample adequacy, tumor content, and biomedical knowledge." — [Li et al. 2017 (MCW-hosted PDF)](https://ocpe.mcw.edu/sites/default/files/course/2023-09/AMP-ASCO-CAP%20guidelines%20-%20somatic%20variants.pdf)
- Same guideline: "The report should include the sequencing coverage cutoff for the NGS assay used. All genes and/or hot spots not meeting the minimal required sequencing coverage criteria should be declared in the report as having failed." — [Li et al. 2017](https://ocpe.mcw.edu/sites/default/files/course/2023-09/AMP-ASCO-CAP%20guidelines%20-%20somatic%20variants.pdf)
- Same guideline: "Reports should not be limited to positive findings. Pertinent negatives should be reported…". It also says a suspected germline call from VAF (40–60%) "should be made with caution and correlated with tumor cellularity." — [Li et al. 2017](https://ocpe.mcw.edu/sites/default/files/course/2023-09/AMP-ASCO-CAP%20guidelines%20-%20somatic%20variants.pdf)
- Same guideline: the report should include "critical quality metrics for the assay run" and "the details of what was actually tested". Its summary recommendation is that reporting should follow standard nomenclature "with testing method and limitations clearly described." — [Li et al. 2017](https://ocpe.mcw.edu/sites/default/files/course/2023-09/AMP-ASCO-CAP%20guidelines%20-%20somatic%20variants.pdf)
- Same guideline: VAF and coverage "should be evaluated and included in the report when appropriate", in a table "away from the topline results", i.e. technical detail goes to a secondary section. — [Li et al. 2017](https://ocpe.mcw.edu/sites/default/files/course/2023-09/AMP-ASCO-CAP%20guidelines%20-%20somatic%20variants.pdf)
- ACMG/CGC 2019 technical standard for acquired CNAs and CN-LOH (Mikhail et al., Genet Med 21:1903–1916): "it is recommended to report the approximate percentage of cells (levels of mosaicism) for acquired variants to give an estimate of possible clones and subclones." — [Mikhail et al. 2019 (WSLH-hosted PDF)](https://www.slh.wisc.edu/wp-content/uploads/2022/12/2019-ACMG-CGC-CNV-CN-LOH-Technical-Standard-VLH.pdf)
- Mikhail et al., "Methodology and disclaimers": "Methodologic details should be presented at the bottom of the report and should include a brief description of the array platform and assay performance characteristics; this may include size resolution and limitations of the assay (e.g., lack of sensitivity for detecting abnormalities present in a low proportion of cells in the sample, inaccuracy in ploidy determination, inability to detect balanced rearrangements, etc.). Criteria for inclusion of findings in the report and criteria for tier classification should be briefly stated." — [Mikhail et al. 2019](https://www.slh.wisc.edu/wp-content/uploads/2022/12/2019-ACMG-CGC-CNV-CN-LOH-Technical-Standard-VLH.pdf)
- Mikhail et al. on layout: clinically significant findings go at the beginning, the complete results table at the end, with "an additional abridged summary table with clinically significant variants at the beginning of the report." — [Mikhail et al. 2019](https://www.slh.wisc.edu/wp-content/uploads/2022/12/2019-ACMG-CGC-CNV-CN-LOH-Technical-Standard-VLH.pdf)
- The ACMG standard calls itself "an educational resource" (disclaimer on p.1). — [Mikhail et al. 2019](https://www.slh.wisc.edu/wp-content/uploads/2022/12/2019-ACMG-CGC-CNV-CN-LOH-Technical-Standard-VLH.pdf)

### Inferences
- The transferable rules are: (a) always print the estimated tumour fraction/purity; (b) state uncertainty from tumour content explicitly instead of hiding it; (c) list failed checks or regions by name ("declared … as having failed"), never omit them silently; (d) put the methods/limitations block at the bottom, with low-purity and ploidy-inaccuracy limitations written in standard form; (e) headline findings first, full tables later.
- "Inaccuracy in ploidy determination" is a limitation that ACMG names explicitly. It maps directly onto Onca's WGD and aneuploidy calls.

### Gaps
- I could not retrieve the CAP Molecular Pathology checklist wording. It is behind a paywall/login. **[UNVERIFIED]** It is widely reported that CAP MOL/checklist items require pathologist review and estimation of tumour content (percentage of neoplastic cells) for somatic NGS and require labs to define a minimum. I did not confirm item numbers or exact wording.
- I found no ACGS (UK) guidance on wording of somatic CNA QC in this session.
- The ACMG 2019 standard, as extracted, gives no numeric purity threshold.

## 2. Commercial / clinical pipelines: categories and wording

### Takeaway
Clinical pipelines use roughly three tiers: **pass**; a **qualified / reduced-confidence** report that still releases results with a caveat; and **fail / not reported / "Cannot Be Determined"** at the level of a whole sample or of a single biomarker. A failed QC usually **suppresses the affected result type** (e.g. MSI shown as "Cannot Be Determined"; TSO500 drops the variant class whose library QC failed). Low purity is handled as a sensitivity caveat ("decreased sensitivity for … copy number alterations"), not as a reason to suppress results.

### Cited Findings
**FoundationOne CDx (FDA technical label, RAL-0003-24, P170019/S048)**
- Limitation 3: "A negative result does not rule out the presence of a mutation below the limits of detection of the assay." — [F1CDx FDA label](https://www.accessdata.fda.gov/cdrh_docs/pdf17/P170019S048D.pdf)
- Limitation 4: "Samples with <25% tumor may have decreased sensitivity for the detection of copy number alterations including ERBB2." — [F1CDx FDA label](https://www.accessdata.fda.gov/cdrh_docs/pdf17/P170019S048D.pdf)
- CNA method: tumour purity and segment copy number are estimated from log-ratio plus SNP allele frequencies. "Amplifications are called at segments with ≥6 copies (or ≥7 for triploid/≥8 for tetraploid tumors) and homozygous deletions at 0 copies, in samples with tumor purity ≥20%." So CN calling is conditional on purity ≥20%, and amplification thresholds are adjusted for ploidy. — [F1CDx FDA label](https://www.accessdata.fda.gov/cdrh_docs/pdf17/P170019S048D.pdf)
- Per-biomarker indeterminate category: MSI scores in an intermediate band ">0.0041 and <0.0124" get "an MSI 'Cannot Be Determined' result … as these MSI scores represent a range of scores with low reliability." Separately, "Patients with solid tumors may also receive an MSI status reported as 'Cannot Be Determined' due to a quality control (QC) failure… should consider re-testing". — [F1CDx FDA label](https://www.accessdata.fda.gov/cdrh_docs/pdf17/P170019S048D.pdf)
- Release gating: "Samples failing any QC metrics are automatically held and not released." The SNP-profile contamination check is described as "reducing the risk of false-positive calls". — [F1CDx FDA label](https://www.accessdata.fda.gov/cdrh_docs/pdf17/P170019S048D.pdf)
- In tissue types with lower report-issue rates, "the most frequent cause of failure was low tumor purity with no alterations detected". In other words, low purity combined with a negative result is what leads to failure. — [F1CDx FDA label](https://www.accessdata.fda.gov/cdrh_docs/pdf17/P170019S048D.pdf)
- PTEN homozygous deletion LoD was 35.25% tumour purity. Deep deletions need much higher purity than other alteration types. — [F1CDx FDA label](https://www.accessdata.fda.gov/cdrh_docs/pdf17/P170019S048D.pdf)
- "Qualified" status: a Japanese multicentre study (Sci Rep 2025) states "If any of these quality control metrics is not met, the result is returned as 'qualified' from FMI". Of 1,204 F1CDx tests, 1,024 were "pass" and 180 "qualified". Hard failures were counted separately (low DNA yield, poor QC, contamination). Low % tumour nuclei was a risk factor for qualified status. The authors note the FMI QC process "is not publicly disclosed" and that "whether the variant call is also affected in qualified status is not clear". They suggest ">35% as an ideal percentage of tumor nuclei". — [Sci Rep 2025, PMC11822185](https://pmc.ncbi.nlm.nih.gov/articles/PMC11822185/)
- A search summary reported Foundation report disclaimer text saying the data "may not support comprehensive detection of genomic alterations", attributed mainly to sample quality. I saw this only in a search snippet and did not read the report text directly. — [Frontiers in Oncology 2024](https://www.frontiersin.org/articles/10.3389/fonc.2024.1328512/full) **[snippet only]**

**Illumina TSO500 / DRAGEN TSO500**
- MetricsOutput.tsv is a combined report of sample status and metrics. Each metric carries a lower and upper specification limit (LSL/USL). QC is split by category: run QC, DNA library QC for small variants/TMB, MSI, CNV, and RNA library QC. — [Illumina TSO500 Metrics Output](https://support-docs.illumina.com/SW/DRAGEN_Analysis_Workflows/Content/SW/TSO500/MetricsOutput_TSO500v2.htm)
- Consequence of failure (per search summary of Illumina docs): "If the library fails one or more quality metrics, then the corresponding variant type or biomarker is not reported, and the associated QC category in the report header displays FAIL." — [Illumina TSO500 Metrics Output](https://help.tso500software.illumina.com/analysis-outputs/metrics-output) (wording from search extract; page not opened directly)
- CNV-specific metrics (ctDNA v2.6): GENE_SCALED_MAD "The median of absolute deviations normalized by gene fold change", threshold ≤0.059; MEDIAN_BIN_COUNT_CNV_TARGET "The median raw bin count per CNV target", threshold ≥6.0. — [Illumina TSO500 ctDNA Sample QC](https://help.tso500software.illumina.com/dragen-tso-500-ctdna-guides/dragen-tso-500-ctdna-v2.6/analysis-methods/quality-control/sample-qc)
- Contamination: a high contamination score with p-value ≤0.049 "suggests that the sample has large-scale rearrangements that could lead to high-contamination scores without actual sample contamination". The QC rule therefore uses a second metric to avoid falsely failing highly rearranged (high-CIN) tumours. — [Illumina TSO500 Metrics Output](https://support-docs.illumina.com/SW/DRAGEN_Analysis_Workflows/Content/SW/TSO500/MetricsOutput_TSO500v2.htm)

**Hartwig (PURPLE → OncoAct)**
- PURPLE's single `qcStatus` field uses PASS / WARN_* / FAIL_* tokens. Triggers: FAIL_CONTAMINATION ("contamination … >10%"), FAIL_NO_TUMOR ("no evidence of tumor is found"), FAIL_TINC (tumour-in-normal ≥25%), WARN_DELETED_GENES (homozygously deleted genes >280), WARN_HIGH_COPY_NUMBER_NOISE ("copy number segments unsupported on both sides is >220"), WARN_GENDER_MISMATCH, WARN_LOW_PURITY ("purity is less than 20%"), WARN_TINC. "If no warning or fail criteria is met, Purple will set qcStatus = PASS." — [PURPLE README](https://github.com/hartwigmedical/hmftools/blob/master/purple/README.md)
- PURPLE also reports a `fitMethod` (NORMAL, HIGHLY_DIPLOID, SOMATIC, NO_TUMOR). This records *how* purity/ploidy was obtained, separately from whether QC passed. — [PURPLE README](https://github.com/hartwigmedical/hmftools/blob/master/purple/README.md)
- Hartwig says FFPE or biopsies with 10–20% tumour cell content are not always suited for OncoAct WGS, so a targeted panel was built for them. — [GenomeWeb (search snippet)](https://gw-resources.genomeweb.com/free/w_defa6270/) **[snippet only]**

**MSK-IMPACT, Caris**
- No primary QC-wording sources found this session.

### Inferences
- Common pattern: **sample-level verdict + result-type-level gating**. A whole-sample FAIL (no tumour, contamination) stops reporting. A metric failure that affects one result type turns *only that result* into "not reported / Cannot Be Determined". Low purity alone produces a caveat on sensitivity (especially for deep deletions and negatives), not suppression.
- An indeterminate "Cannot Be Determined" is used both for borderline values (an intermediate grey zone) and for QC failure. This fits Onca well, e.g. "WGD: cannot be determined (purity/ploidy fit unreliable)".
- PURPLE's token style (`WARN_LOW_PURITY`) is a good model for machine-readable per-check reasons sitting under one status, but PURPLE does not document how several triggered warnings are combined (see Gaps).
- Illumina's contamination/p-value rule is a useful precedent. Highly rearranged genomes can trip naive noise or contamination metrics, so a QC rule should not penalise a genuinely high-CIN tumour. This matters for Onca's segment-count-based noise checks.

### Gaps
- I could not retrieve FMI's exact "qualified report" text or the definition of its QC metrics. The Sci Rep authors say the process is not public.
- I could not access the OncoAct / Hartwig patient-reporter wording (repo README returned 404). **[UNVERIFIED]** My recollection is that the Hartwig report shows purity and flags results as less reliable when purity is low or QC is not PASS, and that a separate "QC fail" report type exists for e.g. insufficient tumour cells. Exact wording is not confirmed.
- For TSO500 I did not open the page with the exact "not reported … displays FAIL" sentence; it came from a search extract.
- No sources found for MSK-IMPACT or Caris QC wording.

## 3. Research tools: how QC is presented

### Takeaway
Research tools report QC either as **a single enumerated status with reason tokens** (PURPLE) or as **raw per-metric tables with relative, heuristic guidance and no hard cutoffs** (CNVkit). MultiQC standardises a **three-colour pass/warn/fail** convention in tables, where "fail" wins when several rules match.

### Cited Findings
- PURPLE: one `qcStatus` column, values PASS / WARN_* / FAIL_* with documented numeric triggers (see §2). It is written to the purity output file alongside purity, ploidy and fitMethod. — [PURPLE README](https://github.com/hartwigmedical/hmftools/blob/master/purple/README.md)
- CNVkit `metrics`: reports segment count, SD, MAD, IQR and biweight midvariance. "A large number of segments can indicate that the sample has either many real CNAs, or noisy coverage". Multiplying segment count by biweight midvariance gives a value that "will tend to be higher for unreliable samples". It advises "Check questionable samples for poor coverage" and visual review. **No numeric pass/fail cutoffs are given.** — [CNVkit docs: reports](https://cnvkit.readthedocs.io/en/stable/reports.html)
- CNVkit `sex`: outputs inferred sex and X/Y log2 ratios. It is used as a sanity check (comparable to PURPLE's WARN_GENDER_MISMATCH). — [CNVkit docs: reports](https://cnvkit.readthedocs.io/en/stable/reports.html)
- MultiQC: default `table_cond_formatting_rules` map cell values "pass"/"true" to green, "warn"/"unknown" to orange and "fail"/"false" to red (colours `pass: #5cb85c`, `warn: #f0ad4e`, `fail: #d9534f`). Numeric thresholds can be set per table or per column (e.g. pass `gt: 80`, warn `lt: 80`, fail `lt: 70`). When several styles match, rules apply in order, "so `fail` wins". — [MultiQC docs: customisation](https://docs.seqera.io/multiqc/reports/customisation)
- **[UNVERIFIED]** FACETS-suite (MSKCC) has a QC function that outputs a set of named boolean flags (e.g. hypersegmentation, purity/dipLogR checks, WGD consistency) plus an overall pass flag. Not confirmed this session.
- **[UNVERIFIED]** ASCAT reports goodness-of-fit (%) for the chosen purity/ploidy solution and returns no solution ("ASCAT could not find an optimal ploidy and cellularity value") when fitting fails. Not confirmed this session.

### Inferences
- "Worst status wins" aggregation (MultiQC's "fail wins") is the established way to roll per-check results up into one verdict: any FAIL → FAIL; else any WARN → WARN; else PASS.
- CNVkit's position, that noise metrics are relative and must be judged against real CNA burden, supports Onca treating segment-count or noise checks as WARN, not FAIL, and explaining that high segment counts may be genuine CIN.

### Gaps
- FACETS-suite and ASCAT QC outputs are not verified (no fetch done within budget).

## 4. Best practice: suppress, flag, or downgrade? How are per-finding caveats attached?

### Takeaway
Across sources the consensus is graded. **Hard failures** (no tumour detected, contamination, unusable data) **suppress** reporting or make it indeterminate. **Borderline quality** (low purity, noise) **releases results with explicit caveats**, and the caveats are tied to the affected result type: CN sensitivity, deep deletions, negatives. **Per-result indeterminate states** ("Cannot Be Determined", "failed") apply where a specific metric is not met. Caveats appear in three places: a sample-level status/banner, per-result flags, and a standard limitations block at the bottom.

### Cited Findings
- Failed regions must be named, not omitted: "declared in the report as having failed". — [Li et al. 2017](https://ocpe.mcw.edu/sites/default/files/course/2023-09/AMP-ASCO-CAP%20guidelines%20-%20somatic%20variants.pdf)
- Uncertainty about tumour content "must be communicated in reports". — [Li et al. 2017](https://ocpe.mcw.edu/sites/default/files/course/2023-09/AMP-ASCO-CAP%20guidelines%20-%20somatic%20variants.pdf)
- Example of a result-type caveat: "<25% tumor may have decreased sensitivity for the detection of copy number alterations". Example of a negative-result caveat: "A negative result does not rule out…". — [F1CDx FDA label](https://www.accessdata.fda.gov/cdrh_docs/pdf17/P170019S048D.pdf)
- Per-biomarker suppression on QC failure: MSI "Cannot Be Determined" "due to a quality control (QC) failure". Whole-sample hold: "Samples failing any QC metrics are automatically held and not released." — [F1CDx FDA label](https://www.accessdata.fda.gov/cdrh_docs/pdf17/P170019S048D.pdf)
- Per-variant-class suppression: a failed library QC means "the corresponding variant type or biomarker is not reported" and the header shows FAIL. — [Illumina TSO500 Metrics Output](https://help.tso500software.illumina.com/analysis-outputs/metrics-output) (search extract)
- The middle tier exists: F1CDx "qualified" results are still released when a QC metric is not met (180/1,204 in one series). — [Sci Rep 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC11822185/)
- Limitations wording for CN assays: "lack of sensitivity for detecting abnormalities present in a low proportion of cells … inaccuracy in ploidy determination". — [Mikhail et al. 2019](https://www.slh.wisc.edu/wp-content/uploads/2022/12/2019-ACMG-CGC-CNV-CN-LOH-Technical-Standard-VLH.pdf)
- Deep-deletion detection needs high purity (PTEN homdel LoD 35.25%), and CN calls require purity ≥20%. — [F1CDx FDA label](https://www.accessdata.fda.gov/cdrh_docs/pdf17/P170019S048D.pdf)

### Inferences (proposed Onca design, grounded in the above)
- **Overall verdict, three tiers plus an indeterminate state per result.** Suggested labels: `PASS`; `PASS WITH WARNINGS` (or "Qualified", the F1CDx term); `FAIL`. Roll up as worst status wins (MultiQC, PURPLE).
  - FAIL triggers (suppress or mark all derived findings "not assessable"): no tumour signal / flat profile, unusable or malformed segments, implausible genome coverage. These are analogous to PURPLE FAIL_NO_TUMOR / FAIL_CONTAMINATION and F1CDx hold-and-not-release.
  - WARN triggers (report with caveats): purity below ~20% (PURPLE WARN_LOW_PURITY; F1CDx CN-calling floor 20%, CN sensitivity caveat <25%), excessive segmentation/noise (PURPLE WARN_HIGH_COPY_NUMBER_NOISE; CNVkit heuristic), excessive homozygous deletions (PURPLE WARN_DELETED_GENES >280 genes), sex/X-Y inconsistency (PURPLE WARN_GENDER_MISMATCH; CNVkit `sex`).
- **Per-check reasons as stable tokens plus plain-English text**, e.g. `WARN_LOW_PURITY` → "Estimated tumour purity is 15%, below 20%; copy-number losses, especially homozygous deletions, may be missed and absence of a finding is not evidence of absence."
- **Attach caveats to the affected findings, not only the banner.** Low purity → caveat on gene-level deep deletions and on negatives. Unreliable purity/ploidy fit → WGD and ploidy-dependent aneuploidy shown as "Cannot be determined" (F1CDx MSI precedent; ACMG "inaccuracy in ploidy determination"). High noise → caveat on CIN or segment-count metrics, noting that high segmentation can be genuine CIN (CNVkit; Illumina's contamination/p-value precedent for rearranged genomes).
- **Always print purity/ploidy and the fit method** (ACMG "approximate percentage of cells"; PURPLE fitMethod), and list every check run with its value, threshold and status (TSO500 LSL/USL table style). Failed checks are declared, never silently dropped (AMP).
- **Standard limitations block at the bottom** (ACMG layout), together with the research-use-only statement. For research-only provenance, compare the AMP note that results from research protocols should not enter the medical record without IRB approval ([Li et al. 2017](https://ocpe.mcw.edu/sites/default/files/course/2023-09/AMP-ASCO-CAP%20guidelines%20-%20somatic%20variants.pdf)).
- Thresholds borrowed from PURPLE and F1CDx are tuned for WGS or panel data with matched normals. Onca's thresholds for segment-only input should be presented as Onca's own heuristics, not as clinical cut-offs.

### Gaps
- I found no formal guideline that prescribes the exact choice between suppressing and flagging. The graded approach above is inferred from vendor practice (F1CDx, TSO500, PURPLE), not mandated by AMP or ACMG.
- Exact FMI "qualified" report caveat text, Hartwig/OncoAct report wording, CAP checklist items, ACGS guidance, and MSK-IMPACT/Caris practice remain unverified.
