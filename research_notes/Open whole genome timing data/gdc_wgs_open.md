# GDC open-access WGS somatic SNVs + allele-specific copy number + purity/ploidy (for MutationTimeR gain timing)

All API counts below were queried directly on 2026-12-02 against https://api.gdc.cancer.gov (status endpoint reported "Data Release 46.0 - August 10, 2026", tag 8.5.0). Scripts were run in the scratchpad (not saved to the repo). "Verified directly" = I ran the API query or downloaded the file myself. "Docs" = read via WebFetch of docs.gdc.cancer.gov (paraphrase by fetch tool; wording quotes are as returned by it).

Base endpoint for all filters: `https://api.gdc.cancer.gov/files?size=0&facets=<field>&filters=<json>` with AND-combined `=` clauses.

## Q1. Are WGS somatic SNV MAFs/VCFs open (masked) or controlled? How many cases?

### Takeaway
No. There is NO open-access WGS somatic SNV call set at the GDC. Every WGS SNV file type (Raw Simple Somatic Mutation VCF, Annotated Somatic Mutation VCF) is controlled; the open "Masked Somatic Mutation" MAFs exist only for WXS and targeted sequencing. WGS SNV calls (GATK4 MuTect2, VarScan2) need dbGaP authorisation (~15,500 cases, 8,940 of them TCGA).

### Cited Findings
- Open-access WGS files, whole GDC (filter `experimental_strategy=WGS AND access=open`): 34,560 files, ALL of data_type Copy Number Segment (18,167; workflow GATK4 CNV), Allele-specific Copy Number Segment (8,201; AscatNGS), Gene Level Copy Number (8,192; AscatNGS). Zero open SNV/MAF/VCF/BAM files. (Verified directly, API)
- `data_type=Masked Somatic Mutation AND access=open`: 24,498 files, experimental_strategy WXS 22,950 and Targeted Sequencing 1,548; zero WGS. (Verified directly, API)
- `Annotated Somatic Mutation`, `Raw Simple Somatic Mutation`, `Aggregated Somatic Mutation`: 0 open files each (all controlled). (Verified directly, API)
- Controlled WGS files (`experimental_strategy=WGS AND access=controlled`): 218,214 files: Structural Rearrangement 64,266; Raw Simple Somatic Mutation 56,914; Aligned Reads 41,099; Annotated Somatic Mutation 37,181; Intermediate Analysis Archive 18,167; Raw CGI Variant 581; Aggregated/Masked Somatic Mutation 3 each. (Verified directly, API)
- Only 3 "Masked Somatic Mutation" files are WGS at all: HCMI-CMDC `*.wgs.aliquot_ensemble_masked.maf.gz`, workflow "Tumor-Only Somatic Variant Merging and Masking", and they are access=controlled. (Verified directly, API)
- WGS SNV workflow_type values (controlled): GATK4 MuTect2 (19,538 raw), GATK4 MuTect2 Annotation (18,342), VarScan2 (19,477), VarScan2 Annotation (17,588), CaVEMan (8,201), Pindel (8,201), SvABA/SvABA Indel, Manta, BRASS (SV callers), BWA with Mark Duplicates and BQSR (alignment). (Verified directly, API)
- Cases with at least one WGS Annotated Somatic Mutation (MuTect2 or VarScan2) file: 15,548. By program: TCGA 8,940; CPTAC 1,762; MP2PRT 1,557; ALCHEMIST 1,030; MMRF 908; REBC 394; CGCI 367; TARGET 181; APOLLO 154; WCDT 101; RC 57; CDDP_EAGLE 50; CCG 25; ORGANOID 22. HCMI has only tumour-only WGS calls (not matched), so effectively 0. (Verified directly, API, files endpoint, distinct case_id)
- Docs: Aggregated MAFs are controlled "due to the presence of germline mutations"; Masked MAFs are the open derivative ("modified for public release by removing columns and variants"). The page covers WXS/targeted pipelines and does not describe a WGS masked MAF. Reference genome GRCh38.d1.vd1. — [GDC DNA-Seq variant calling pipeline](https://docs.gdc.cancer.gov/Data/Bioinformatics_Pipelines/DNA_Seq_Variant_Calling_Pipeline/)
- Release notes: DR39 (2023-12-04) added 6,957 TCGA WGS alignments and 1,002 WGS variant sets, and states "all tumor-only variants are controlled-access"; DR40 added 486 TCGA variant-call aliquot pairs; DR43 (2025-05-07) added new WGS variant-calling workflows incl. WGS VarScan2; DR44 (2025-10-29) new WGS MuTect2/VarScan2 variants. Known issue (DR43/DR45): MuTect2 WGS VCFs are missing all variants from chromosomes 10 and 20. — [GDC Data Release Notes](https://docs.gdc.cancer.gov/Data/Release_Notes/Data_Release_Notes/)
- The Raw/Annotated WGS VCF files also carry read counts (tumour/normal depth fields) per VCF convention, but I did not open one (they are controlled), so the exact AD/t_alt_count fields are unverified.

### Inferences
- The counts are file-level, so "1,002 TCGA WGS variant sets" in release notes vs 8,940 TCGA cases here suggests TCGA WGS in the GDC includes many low-pass/WGA-type aliquots or the MuTect2 files for many aliquots; I did not check coverage, so do not assume 30x for all 8,940. Needs a depth check before use.
- For an open-data-only pipeline, WGS SNVs cannot be had from the GDC. Options: apply for dbGaP (TCGA, CPTAC-3), or use non-GDC open WGS (PCAWG consensus is controlled/ICGC-DACO too; this was out of scope).

### Gaps
- Exact tumour-normal-matched WGS depth distribution for the TCGA cases (not queried).
- Whether the controlled VCFs contain t_ref/t_alt allele depths per sample (not opened).

## Q2. WGS copy number: AscatNGS, allele-specific? purity/ploidy? open? data_type/workflow names

### Takeaway
Yes, open and allele-specific. AscatNGS (workflow_type "AscatNGS") produces open "Allele-specific Copy Number Segment" TXT files with Copy_Number/Major_Copy_Number/Minor_Copy_Number on GRCh38 coordinates, for 7,286 distinct cases; a second open WGS CN product, GATK4 CNV, is total-copy-ratio only (not allele-specific). The GDC says AscatNGS is "now deprecated" (no longer run), but existing files remain.

### Cited Findings
- Open WGS files by workflow_type: GATK4 CNV 18,167 files; AscatNGS 16,393 files (= 8,201 Allele-specific Copy Number Segment + 8,192 Gene Level Copy Number). (Verified directly, API: facet `analysis.workflow_type`)
- Allele-specific files: 8,201, all `data_format=TXT`, data_category "copy number variation", platform illumina; file names like `<uuid>.wgs.ASCAT.copy_number_variation.seg.txt`; size ~6-10 kB each (observed 6,059 and 10,117 bytes). Gene-level file `*.wgs.ASCAT.gene_level.copy_number_variation.tsv` ~3.4 MB. (Verified directly, API + downloaded)
- Downloaded file header (verified): `GDC_Aliquot  Chromosome  Start  End  Copy_Number  Major_Copy_Number  Minor_Copy_Number`; integer values; chr-prefixed contigs (chr1...); coordinates consistent with GRCh38 (chr1 ends at 248,956,422-ish: observed last segment end 248,945,703, GRCh38 chr1 is 248,956,422; hg19 would be 249,250,621). First column is the tumour aliquot UUID; the analysis input BAMs are `*_wgs_gdc_realn.bam` (GDC GRCh38 realigned). Gene-level file columns: gene_id, gene_name, chromosome, start, end, copy_number, min_copy_number, max_copy_number. (Verified directly)
- Docs: ASCAT "is able to generate Allele-specific Copy Number Segment data with integer copy number values"; Major_Copy_Number = larger allele; Copy_Number = Major + Minor; WGS algorithm estimates and adjusts for tumour purity and ploidy; WGS ascatNGS is "now deprecated at the GDC". — [GDC CNV pipeline](https://docs.gdc.cancer.gov/Data/Bioinformatics_Pipelines/CNV_Pipeline)
- DR43 (2025-05-07): Sanger WGS-derived AscatNGS files now have data type "Allele-specific Copy Number Segment". DR46 (2026-08-10): new WGS data for GATK4 CNV. — [Release notes](https://docs.gdc.cancer.gov/Data/Release_Notes/Data_Release_Notes/)
- Open allele-specific segment files by program (cases): CPTAC (CPTAC-3) 1,725; MP2PRT 1,544; TCGA 1,468; ALCHEMIST 1,002; HCMI 590; REBC 390; CGCI 358; APOLLO 83; RC 57; CDDP_EAGLE 44; CCG 25; total 7,286 distinct cases. TARGET has open WGS CN files (217 files) but none allele-specific from AscatNGS in this facet. (Verified directly, API)
- TCGA projects with open AscatNGS WGS files (files, not cases): TGCT 496, PCPG 278, PAAD 270, BRCA 226, OV 188, THYM 174, LUSC 142, KICH 138, ACC 128, MESO 124, UVM 96, CHOL 84, UCS 76, DLBC 66, KIRP/PRAD 52 each, HNSC 50, others <50. (Verified directly, API)
- The facet on file sample_type shows file-level cases include both normal and tumour samples (tumour-normal pair listed per file); allele-specific files per tumour aliquot. Sample types include primary tumor, metastatic, recurrent, blood-derived cancer (leukaemia, myeloma). (Verified directly, API)
- Note: the GDC open-data statement "ASCAT priority for TCGA display: SNP6 ABSOLUTE (LiftOver) > SNP6 ASCAT3 > WGS AscatNGS > SNP6 ASCAT2" was returned by a web search summary of the GDC Analyze Data page; not independently opened. — [GDC Analyze Data](https://gdc.cancer.gov/subject-tag/analyze-data)

### Inferences
- TCGA SNP6 ASCAT3 is also allele-specific and open, but those are array-based, not WGS-matched; irrelevant for WGS timing unless one accepts WES/WGS mixing.
- Coordinates look GRCh38; the CNV doc page does not state the build, so I infer from the realigned BAM names and the chr1 end coordinate (inference).

### Gaps
- Exact genome-build declaration for AscatNGS in docs (CNV page silent). WGS ASCAT-specific docs page not fetched.

## Q3. Purity and ploidy: where, and are they open?

### Takeaway
Purity and ploidy are NOT inside the segment TXT file but ARE open, per-file API metadata fields `tumor_purity` and `tumor_ploidy` attached to every open AscatNGS allele-specific segment file (8,201 of 8,201). They can be retrieved via the files endpoint with no authentication.

### Cited Findings
- `exists tumor_purity` and `exists tumor_ploidy` on `experimental_strategy=WGS AND access=open AND data_type=Allele-specific Copy Number Segment`: 8,201 / 8,201 of 8,201 files have both. Example values: purity 0.477, ploidy 2.06; purity 0.782, ploidy 3.87; purity 0.360, ploidy 3.98. (Verified directly, API: `fields=tumor_purity,tumor_ploidy`)
- Files with purity populated, by program: CPTAC 1,900; MP2PRT 1,591; TCGA 1,489; HCMI 1,109; ALCHEMIST 1,027; REBC 449; CGCI 426; APOLLO 83; RC 58; CDDP_EAGLE 44; CCG 25 (this facet includes the gene-level and some other files). GATK4 CNV open files also all have purity/ploidy (18,167 of 18,167; origin of these values for GATK4 CNV not investigated). (Verified directly, API)
- Release notes: DR42 started and DR45 (2025-12-04) completed migration of tumor purity/ploidy "from the aligned reads node to the correct copy number segment file". — [Release notes](https://docs.gdc.cancer.gov/Data/Release_Notes/Data_Release_Notes/)
- GDC docs page for CNV does not list purity/ploidy as separate output files; only ABSOLUTE purity/ploidy mentioned there (via publication page). — [CNV pipeline](https://docs.gdc.cancer.gov/Data/Bioinformatics_Pipelines/CNV_Pipeline)
- Pathology-estimated purity also exists in clinical/biospecimen (`samples.portions.slides.percent_tumor_nuclei`) per the cases mapping (field name verified; coverage not measured). (Verified directly, API mapping)

### Inferences
- Because the segment file's first column is the tumour aliquot UUID and files list `tumor_purity/ploidy` as top-level metadata, a pipeline can fetch both with one `files` query (fields=file_id,tumor_purity,tumor_ploidy,analysis.input_files.file_name) and join to the seg file by file_id. Purity/ploidy are exactly what MutationTimeR needs.
- ASCAT purity is known to be unreliable at low purity (<=~20%); a 2024 Genome Biology benchmark reported ascatNgs/DRAGEN accuracy drops sharply at purity <=20% — [Springer](https://link.springer.com/article/10.1186/s13059-024-03294-8) (from search snippet only; paper not opened).

### Gaps
- Whether the GATK4 CNV purity/ploidy values are real estimates or placeholders (not investigated); GATK4 CNV is not allele-specific anyway.

## Q4. Matching SNV and CN, build, formats, terms of use, practical blockers

### Takeaway
The matching is easy on paper (both tied to the same GDC tumour aliquot/case; 6,696 cases have both a WGS SNV file and an open allele-specific segment file) but the SNV side is controlled, so the combination is not open. Genome build is GRCh38 for both.

### Cited Findings
- Cases having both WGS annotated SNV calls (MuTect2 or VarScan2) AND open allele-specific AscatNGS segments: 6,696. By program: CPTAC 1,725; MP2PRT 1,544; TCGA 1,468; ALCHEMIST 1,002; REBC 390; CGCI 358; APOLLO 83; RC 57; CDDP_EAGLE 44; CCG 25. HCMI: 590 cases with open CN but SNV WGS calls are tumour-only/controlled, no matched set; TARGET and MMRF/WCDT have WGS SNV calls but no open AscatNGS segment. TCGA overlap by project: TGCT 243, PCPG 139, PAAD 135, BRCA 101, OV 94, THYM 87, LUSC 71, KICH 69, ACC 64, MESO 62, UVM 48, CHOL 42, UCS 38, DLBC 33; the rest <30. (Verified directly, API; joined on case_id, so aliquot-level concordance is not guaranteed)
- Open CN segment file ties to aliquot via GDC_Aliquot column and `analysis.input_files` BAM names; the SNV VCF files are linked through the same case/aliquot metadata. (Verified for CN file)
- Open GDC data may be used without dbGaP; controlled data (VCF, MAF with germline, BAMs) requires dbGaP authorisation. Dataset-specific terms were not read this session. Known data issue: MuTect2 WGS VCFs lack chr10 and chr20 variants (DR43/DR45 notes).
- Previous project check: the earlier repo work (GDC open MAF, 60 tumours median 53 SNVs) is consistent with this finding: open MAFs are WXS-derived.

### Inferences
- Practical blocker is access to SNVs, not CN. Fully open route is not available: WES MAF + WGS CN would be an aliquot-mismatched hybrid (WES and WGS are different aliquots, possibly different tumour samples), though ~tens-to-hundreds of cases might have both.
- If dbGaP were obtained: ~6,700 cases with matched MuTect2/VarScan2 SNVs and ASCAT purity/ploidy/major/minor CN, which would give ~30x more SNVs/arm than exomes (subject to depth).

### Gaps
- Aliquot-level (not case-level) match rates; per-case coverage; terms-of-use text; whether GDC WGS VCF depth fields give t_alt_count equivalents.
- Did not check CPTAC-2 or HCMI-specific WGS availability beyond API facets above (CPTAC-2 does not appear as a WGS program in the facets; CPTAC-3 only).
