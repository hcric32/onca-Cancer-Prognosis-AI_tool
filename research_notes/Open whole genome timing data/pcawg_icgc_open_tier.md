# PCAWG / ICGC open-tier data for MutationTimeR gain timing

All "verified" items below were checked directly on 2026-12-02 by listing the public S3 bucket and downloading/inspecting files (no credentials). Bucket base: `https://object.genomeinformatics.org/icgc25k-open/PCAWG/` (anonymous S3, e.g. `aws s3 ls --no-sign-request --endpoint-url https://object.genomeinformatics.org s3://icgc25k-open/PCAWG/`). Files are also directly HTTPS-downloadable at `<base>/<path>`; bucket listing works with `curl "https://object.genomeinformatics.org/icgc25k-open?prefix=PCAWG/&delimiter=/"`.

## Q1. Are PCAWG consensus SNV/MNV calls for non-TCGA (ICGC) donors open, with t_ref/t_alt counts, and where hosted?

### Takeaway
Yes. The ICGC-donor portion of the PCAWG consensus SNV/MNV/indel calls is open (PASS-only) in a public ICGC 25K bucket that replaced the closed ICGC portal, and the open MAF carries per-variant `t_alt_count` and `t_ref_count`. TCGA-donor calls are controlled (dbGaP / Protected Data Cloud). No account or DACO is needed for the open files.

### Cited Findings
- (Verified) Bucket listing `PCAWG/consensus_snv_indel/` contains: `README.md`, `final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz` (925,418,964 bytes), `final_consensus_snv_indel_passonly_icgc.public.tgz` (652,553,300 bytes), and a `wig_files/` folder; last modified 2024-07-18 — [bucket listing](https://object.genomeinformatics.org/icgc25k-open?prefix=PCAWG/consensus_snv_indel/&delimiter=/)
- (Verified) README states access per file: `..._passonly_icgc.public.tgz` = open; `final_consensus_snv_indel_icgc.controlled.tgz` (non-PASS ICGC) = controlled; `final_consensus_snv_indel_tcga.controlled.tgz` = controlled (hosted in Protected Data Cloud, `s3://pcawg-tcga/...`); `final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz` = open; `...tcga.controlled.maf.gz` = controlled — [README](https://object.genomeinformatics.org/icgc25k-open/PCAWG/consensus_snv_indel/README.md)
- (Verified, by range-downloading the head of the open MAF) columns include `Hugo_Symbol, Chromosome, Start_position, End_position, Variant_Classification, Variant_Type, Reference_Allele, Tumor_Seq_Allele2, Tumor_Sample_Barcode (= aliquot UUID, same ID as CN/purity files), i_Callers, i_NumCallers, i_VAF, t_alt_count, t_ref_count, Project_Code, Donor_ID`. Example row: Ovary-AdenoCA donor DO46416, t_alt_count 7, t_ref_count 36, i_VAF 0.1628, GRCh37 coordinates (chr 1:1230448). So per-variant counts needed by MutationTimeR are present — [open MAF](https://object.genomeinformatics.org/icgc25k-open/PCAWG/consensus_snv_indel/final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz)
- The open MAF includes SNPs, MNVs and indels, genome-wide (coding and non-coding) — the first rows are intronic, confirming non-coding is included in the open ICGC file (this contradicts the older description in the Xena/Nature paper wording that "whole-genome" non-coding SNVs are protected; that applies to the TCGA portion / the older portal 'protected' mechanism) — verified from file head; see also [PCAWG Nature 2020 paper text via search snippet](https://pmc.ncbi.nlm.nih.gov/articles/PMC7025898)
- Where hosted now: ICGC 25K Data Portal closed June 2024; "most recent release and PCAWG data remain available for authorized users" per [docs.icgc.org/pcawg/data](https://docs.icgc.org/pcawg/data/). The ICGC ARGO docs say open release data is in public bucket `icgc25k-open` at `https://object.genomeinformatics.org` ("available to everyone", AWS CLI with `--no-sign-request`), controlled data on SFTP (`icgc-legacy-sftp.platform.icgc-argo.org:2222`, DACO + ARGO API key); both have a `/PCAWG` directory; PCAWG TCGA data is under dbGaP phs000178; reprocessed PCAWG BAMs at EGA (EGAC00001000010) — [ICGC ARGO docs](https://docs.icgc-argo.org/docs/data-access/icgc-25k-data)
- Practical blockers: open MAF is 0.93 GB gz; ARGO account not needed for the open bucket (verified by anonymous download).

### Inferences
- t_alt_count + t_ref_count give the depth/alt-count inputs MutationTimeR needs (`t_alt_count`, `t_ref_count` fields map directly onto its VCF-style `t_alt_count`/`t_ref_count` info fields; the MAF would need converting to a VCF or data.frame input).
- The open file is PASS-only consensus; this is the same call set Gerstung et al. used, minus filtered calls, so should be fine for timing.

### Gaps
- Exact number of donors/aliquots and per-project SNV counts inside the open MAF were not verified (full 925 MB stream scan was still running when notes were written). Donor set can be inferred from the CN file list (see Q2).
- Whether the `.tgz` (VCF form) also carries t_ref/t_alt in INFO was not inspected; the MAF was.

## Q2. Consensus copy number (allele-specific) and purity/ploidy: open for all donors?

### Takeaway
Yes. Allele-specific consensus CN segments (total, major, minor) are open for BOTH ICGC (1,950 aliquots) and TCGA (828) donors, and the consensus purity/ploidy/WGD table covers 2,778 aliquots, all open.

### Cited Findings
- (Verified) `PCAWG/consensus_cnv/` files, all marked open in README: `consensus.20170217.purity.ploidy.txt.gz` (74,870 B), `consensus.20170119.somatic.cna.icgc.public.tar.gz` (4.84 MB), `consensus.20170119.somatic.cna.tcga.public.tar.gz` (3.08 MB), `consensus.20170119.somatic.cna.annotated.tar.gz` (34.7 MB), plus `gene_level_calls/` and `GISTIC_analysis/` — [README](https://object.genomeinformatics.org/icgc25k-open/PCAWG/consensus_cnv/README.md)
- (Verified) CN tarballs contain one file per aliquot, named `<aliquot_uuid>.consensus.20170119.somatic.cna.txt`: icgc tar = 1,950 files, tcga tar = 828 files. Columns: `chromosome, start, end, total_cn, major_cn, minor_cn, star` (star = confidence level). GRCh37.
- (Verified) Purity/ploidy table columns: `samplename, purity, ploidy, purity_conf_mad, wgd_status (wgd/no_wgd), wgd_uncertain`. 2,778 rows: 818 wgd, 1,960 no_wgd overall; 118 flagged `wgd_uncertain=TRUE`. Restricted to the 1,950 ICGC aliquots: 504 wgd, 1,446 no_wgd — [purity/ploidy](https://object.genomeinformatics.org/icgc25k-open/PCAWG/consensus_cnv/consensus.20170217.purity.ploidy.txt.gz)
- Aliquot UUIDs in the purity file match the MAF `Tumor_Sample_Barcode` and the CN file names (checked by inspecting the first IDs: 0009b464-..., 003819bc-... present in all).
- Also open: `donors_and_biospecimens/pcawg_sample_sheet.tsv` (donor/aliquot mapping, 1.5 MB), `pcawg-exclusion-list.xlsx`, `pcawg-grey-list.xlsx`, `clinical_and_histology/`.

### Inferences
- All four ingredients (SNV counts, major/minor CN, purity, ploidy) are open for the same 1,950 ICGC aliquots (provided each has SNVs in the MAF; to confirm).

### Gaps
- Selection of the one-aliquot-per-donor "white list" (the 2,658 set) vs. 2,778 aliquots: the timing table has a `remove` column; 1,309 of the 1,950 ICGC aliquots have `remove != TRUE` (see Q3). I did not cross-check against the official white/grey/exclusion lists.

## Q3. How many non-TCGA donors, which cancer types, how many WGD, genome build?

### Takeaway
1,950 ICGC-portion aliquots in the CN set (504 WGD by PCAWG consensus call), 25 histology labels, GRCh37/hg19. Only about 1,309 pass Gerstung's own QC (`remove` != TRUE), with 315 ICGC tumours having an actual WGD timing estimate.

### Cited Findings
- (Verified, computed from open `2018-07-24-wgdMrcaTiming.txt` joined to the ICGC CN file list) ICGC aliquots per tissue, count / WGD / with WGD.time estimate: Prost-AdenoCa 267/29/4; Liver-HCC 272/63/45; Panc-AdenoCa 241/94/68; Lymph-CLL 95/0/0; CNS-Medullo 146/31/13; Breast-AdenoCa 113/49/31; Lymph-BNHL 100/10/10; Eso-AdenoCa 98/60/33; CNS-PiloAstro 89/0/0; Panc-Endocrine 85/18/10; Kidney-CCRCC 74/9/7; Ovary-AdenoCa 71/46/41; Skin-Melanoma 70/38/23; Myeloid-MPN 55/0/0; Bone-Osteosarc 38/26/17; Stomach-AdenoCa 37/11/3; Biliary-AdenoCa 35/9/6; Head-SCC 13/5/4; Bone-Benign 16/0/0; Myeloid-AML 11/0/0; Bone-Epith 10/1/0; Breast-LobularCa 7/3/0; Myeloid-MDS 4/0/0; Breast-DCIS 3/2/0. Total 1,950 / 504 WGD / 315 with WGD timing — [timing file](https://object.genomeinformatics.org/icgc25k-open/PCAWG/evolution_and_heterogeneity/2018-07-24-wgdMrcaTiming.txt)
- Note this mix is heavily non-WGD-enriched types (prostate, CLL, pilocytic astro, MPN); good WGD-rich ICGC types for gain timing: pancreatic adeno, liver HCC, oesophageal, ovary, breast, melanoma, osteosarcoma.
- Whole PCAWG set (ICGC+TCGA) per the timing table: 2,778 rows, 743 with `remove==TRUE`... (see below), 571 with a WGD.time estimate; 818 WGD overall.
- Genome build: GRCh37/hg19 (coordinates in MAF and CN files; the PCAWG standard build, hs37d5 — build name from general PCAWG knowledge, coordinate style verified).

### Inferences
- A usable ICGC-only validation cohort for timing relative to WGD is a few hundred tumours (about 315 with Gerstung WGD times; the remaining non-WGD or low-SNV ones are the "remove" ones).
- Correction: `remove==TRUE` count across the whole 2,778-row file is 743 (computed on column 15); of the ICGC subset, 1,950-1,309 = 641 are removed.

### Gaps
- Official donor-level mapping to ICGC vs TCGA (via `pcawg_sample_sheet.tsv`) not used; ICGC defined here as aliquots in the ICGC CN tarball. Some labels such as Skin-Melanoma, Head-SCC, Breast-AdenoCa, Kidney-CCRCC are present in both tiers.

## Q4. Are Gerstung 2020 per-tumour timing outputs openly downloadable?

### Takeaway
Only the summary-level timing is open: per-tumour WGD and MRCA timing, acceleration, signature changes. The per-segment (gain) timing tables, raw segment timing and driver timing are controlled for both ICGC and TCGA. So an open ICGC cohort lets you run MutationTimeR yourself but the published per-segment gain timing cannot be used as a benchmark without DACO.

### Cited Findings
- (Verified) `PCAWG/evolution_and_heterogeneity/README.md` access table. OPEN: `2018_05_acceleration.txt`, `2018-07-24-wgdMrcaTiming.txt` (518 kB), `2018-07-25-allSignatureChanges.txt` (5.3 MB), `2018-07-25-timelineInfo.zip`, `icgc_histology_summary_table.txt`, `icgc_sample_annotations_summary_table.txt` (779 kB). CONTROLLED: `2018-07-19-allSegmentsTimeRaw.{icgc,tcga}.controlled.txt.gz`, `2018-07-25-allSegmentsTime.{icgc,tcga}.controlled.txt`, `2018-07-25-driversTiming.{icgc,tcga}.controlled.txt` — [README](https://object.genomeinformatics.org/icgc25k-open/PCAWG/evolution_and_heterogeneity/README.md)
- (Verified) The open `2018-07-24-wgdMrcaTiming.txt` has one row per aliquot (2,778 data rows) with columns: `uuid, icgc_sample_id, icgc_donor_id, tissue, WGD, ploidy, eff_ploidy, purity, age, n_snv_mnv, CpG_TpG_trunk_pwradj, ..., TiN, remove, accel, WGD.time, WGD.time.10%, WGD.time.90%, WGD.CpG_TpG_total, MRCA.time.branching(+10/90%), MRCA.time.linear(+10/90%)`. Example: aliquot 0009b464..., Ovary-AdenoCa, WGD TRUE, WGD.time 11.93 (10-90%: 8.78-19.53 mutation-time/CpG units). 571 of 2,778 rows have a WGD.time (315 in the ICGC subset). Note the WGD.time here is in the paper's scale of molecular time converted to years-ish/or mutation units; check the paper's definition before comparing with MutationTimeR's pi/fraction timing (not verified).
- The gerstung-lab/PCAWG-11 repo contains code (`VCF-annotate.R`, `PCAWG-final.R`, MutationTimeR submodule) and a rendered report at gerstung-lab.github.io/PCAWG-11, but says protected inputs (consensus CN segments, subclonal reconstruction, SNV/indel VCFs, gender) "are not part of this repository"; no Synapse IDs or data URLs listed there — [GitHub repo](https://github.com/gerstung-lab/PCAWG-11)
- Consensus subclonal reconstruction (`20190221_consensus_subclonal_reconstruction_beta1*`, incl. mutCCF) is controlled for both ICGC and TCGA — [README](https://object.genomeinformatics.org/icgc25k-open/PCAWG/subclonal_reconstruction/README.md)
- `evolution_and_heterogeneity/timelineInfo.zip` (19 kB) was not opened; contents unknown.

### Inferences
- For validation of gain timing on open data, the open per-tumour benchmark is the WGD timing (WGD.time with 10/90% bounds; 315 ICGC tumours), not per-segment gain timing.

### Gaps
- Did not check whether Synapse (e.g. Gerstung's syn IDs) hosts additional open per-segment tables; search/fetch did not surface any. Cannot confirm none exist.
- Units/scale of `WGD.time` vs MutationTimeR's native time not verified.

## Q5. UCSC Xena PCAWG hub

### Takeaway
Not verified. The Xena page could not be rendered (JavaScript required), so the dataset list is unknown. Given that the S3 open tier carries everything needed, Xena is not required.

### Cited Findings
- A search snippet cites a Xena supplement stating the whole-genome consensus simple somatic mutation dataset is protected (authorised users only) — secondhand, from [PMC article](https://pmc.ncbi.nlm.nih.gov/articles/PMC7025898) search summary; not verified.

### Gaps
- Xena hub dataset list (CN, purity, SNV) not retrieved.

## Q6. Licence / terms and practical blockers

### Takeaway
Open files need no application or login; formal licence text was not located. Practical issues are file size (~0.9 GB MAF), conversion to MutationTimeR input, and the QC subset.

### Cited Findings
- Open data "available to everyone", anonymous S3 — [ICGC ARGO docs](https://docs.icgc-argo.org/docs/data-access/icgc-25k-data)
- ICGC 25K portal closed June 2024; older PCAWG portal links no longer list files (the dcc.icgc.org/releases/PCAWG page only returned a closure notice) — [dcc.icgc.org](https://dcc.icgc.org/releases/PCAWG)
- Controlled ICGC data requires DACO approval; TCGA via dbGaP — [docs.icgc.org/pcawg/data](https://docs.icgc.org/pcawg/data/)

### Inferences
- Reuse conditions: ICGC open-data policy historically asked users not to attempt re-identification and to cite; not verified here, check before publishing.

### Gaps
- No licence or terms-of-use text found for the open tier; contact ICGC ARGO helpdesk if needed.
- ICGC portion is only ~1,950 of 2,778 aliquots; TCGA tumours (828 aliquots) have open CN/purity but SNVs are controlled, so they cannot be timed openly.
