# Data gate notes: PCAWG subclonal reference (checked 2026-12-09)

All checks were anonymous HTTPS requests (no login, no key). Small files only were downloaded, into
`C:/Users/Harry/AppData/Local/Temp/claude/s/771356584430/scratchpad/pcawg-gate/` (temporary). Copies of the
READMEs and file headers are in `raw/` next to this note.

Tags: [V] = seen directly in this session (page text, bucket listing, or file header). [K] = background
knowledge, not re-checked.

## 1. Open object-store bucket `icgc25k-open`

Endpoint: `https://object.genomeinformatics.org/icgc25k-open/PCAWG/` (S3-compatible; list with
`?list-type=2&prefix=...`). Listed 2026-12-09 [V].

### 1a. `PCAWG/subclonal_reconstruction/` — consensus subclonal reconstruction

- Bucket listing returns **only `README.md`** (1,571 bytes). No data files are present in the open bucket [V].
- README table (verbatim, see `raw/subclonal_reconstruction.README.md`) [V]:
  - `20190221_consensus_subclonal_reconstruction_beta1.icgc.controlled.tar.gz` — controlled
  - `20190221_consensus_subclonal_reconstruction_beta1.tcga.controlled.tar.gz` — controlled* (hosted in the
    Protected Data Cloud, University of Chicago)
  - `..._mutccf.icgc.controlled.tar.gz` — controlled
  - `..._mutccf.tcga.controlled.tar.gz` — controlled*
  - "Please login to access controlled data."
- HEAD request on `.../subclonal_reconstruction/20190221_consensus_subclonal_reconstruction_beta1.icgc.controlled.tar.gz`
  → **HTTP 404** [V]. So the per-mutation CCF / cluster-assignment files are not anonymously reachable.
- Who grants access: ICGC DACO for ICGC donors; dbGaP (via PDC) for TCGA donors. DACO requires an independent
  researcher (PI) with institutional sign-off; students only as collaborators (from the earlier Onca report
  "Open whole genome timing data", [V] there via docs.icgc-argo.org).

### 1b. `PCAWG/evolution_and_heterogeneity/`

- Open files present [V]: `2018-07-24-wgdMrcaTiming.txt`, `2018-07-25-allSignatureChanges.txt`,
  `2018-07-25-timelineInfo.zip`, `2018_05_acceleration.txt`, `icgc_histology_summary_table.txt`,
  **`icgc_sample_annotations_summary_table.txt`** (778,893 bytes), and `clustered_mut_processes/`.
- `icgc_sample_annotations_summary_table.txt` header [V]:
  `histology_abbreviation, icgc_sample_id, purity, ploidy, wgd_status, purity_conf_mad, num_subclones,
  num_clonal_snvs, num_subclonal_snvs, num_clonal_indels, num_subclonal_indels, num_clonal_svs,
  num_subclonal_svs, tumour_aliquot_id, icgc_donor_id, tumour_type, reported_sex, inferred_sex,
  donor_survival_time, donor_age_at_diagnosis, tumour_stage, tumour_grade, first_therapy_type,
  first_therapy_response, specimen_donor_treatment_type, cov_tumour, cov_normal, nrpcc, is_preferred`
- Computed from the file (scripts in scratchpad) [V]:
  - 2,778 rows (all PCAWG aliquots, ICGC + TCGA).
  - `num_subclones`: 0 → 637; 1 → 1,483; 2 → 596; 3 → 61; 4 → 1.
  - `is_preferred` TRUE: 2,658 (one per donor). Of these, nrpcc ≥ 10: 1,901; ≥1 subclone: 2,038.
  - Non-missing `donor_survival_time`: 1,651 preferred samples; non-missing `tumour_stage`: 1,532.
- So a **per-tumour summary** of the consensus (number of subclones, clonal vs subclonal SNV counts, nrpcc)
  is open in the bucket.

### 1c. `PCAWG/consensus_cnv/`

- README lists four files, all **open** [V]: `consensus.20170217.purity.ploidy.txt.gz`,
  `consensus.20170119.somatic.cna.icgc.public.tar.gz` (1,950 files — counted by streaming the tar listing),
  `consensus.20170119.somatic.cna.tcga.public.tar.gz`, `consensus.20170119.somatic.cna.annotated.tar.gz`
  (34.7 MB; 2,778 files — counted by streaming the tar listing) [V].
- The public per-aliquot consensus files carry clonal `total_cn, major_cn, minor_cn, star` only (earlier report,
  [V] there).
- **The annotated tarball carries each caller's own calls, including subclonal states** [V — header of
  `0009b464-...annotated.txt`, first 3 MB range-read]:
  `chromosome start end total_cn major_cn minor_cn star level methods_agree
  absolute_broad_major_cn absolute_broad_minor_cn absolute_broad_het_error absolute_broad_cov_error
  aceseq_copy_number aceseq_minor_cn aceseq_major_cn
  battenberg_nMaj1_A battenberg_nMin1_A battenberg_frac1_A battenberg_nMaj2_A battenberg_nMin2_A
  battenberg_frac2_A battenberg_SDfrac_A battenberg_SDfrac_A_BS battenberg_frac1_A_0.025 battenberg_frac1_A_0.975
  clonehd_copy_number clonehd_minor_cn clonehd_major_cn
  sclust_nMaj1_A sclust_nMin1_A sclust_frac1_A sclust_nMaj2_A sclust_nMin2_A sclust_frac2_A
  jabba_copy_number jabba_minor_cn jabba_major_cn`
  Example row: chr1 17,378,698–27,256,755, consensus 2+2, Battenberg 2+1 in 55.5% of cells and 2+2 in 44.5%
  (95% CI of frac1 0.533–0.561); Sclust agrees (2+2 0.447 / 2+1 0.553) [V].
- Interpretation: there is no single "consensus subclonal CN" product. The consensus is clonal, but
  **Battenberg-style two-state subclonal CN (and Sclust's) are open, per segment, for all 2,778 aliquots**,
  laid on the consensus segmentation. [Interpretation; the README does not describe these columns.]

### 1d. `PCAWG/consensus_snv_indel/`

- README [V]: `final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz` — **open**;
  `final_consensus_snv_indel_passonly_icgc.public.tgz` — open; ICGC non-PASS and all TCGA files controlled.
- HEAD on the open MAF → HTTP 200, 925,418,964 bytes, last modified 2024-07-18 [V].
- MAF header (range-read first 200 kB) includes `Tumor_Sample_Barcode, i_VAF, i_NumCallers, t_alt_count,
  t_ref_count, Project_Code, Donor_ID` [V].
- Covers the 1,950 ICGC aliquots (earlier report, [V] there). TCGA-donor SNVs (828 aliquots) are controlled.

### 1e. Per-caller folders

- `PCAWG/sanger_calls/README.md` [V]: `PCAWG_SANGER.somatic.cnv.icgc.controlled.tgz` — **controlled** (this
  is the raw Sanger pipeline incl. Battenberg output). Only the metadata file is open. Broad and DKFZ/EMBL
  folders likewise hold only metadata openly [V listing].

## 2. GitHub: PCAWG-11/Heterogeneity (Dentro et al. 2021 code repo)

URL: https://github.com/PCAWG-11/Heterogeneity — cited in Dentro 2021's Data and code availability [V].
Repository licence field: `null` (no licence file; `LICENSE` returns 404) [V].

Files in `code_figures_paper/` downloaded and inspected [V]:

| File | Rows | Content |
|---|---|---|
| `figure_5/consensus_subclonal_reconstruction_v1.1_20181121_structures.txt.gz` (250 kB) | 5,757 clusters, 2,778 samples | `cluster, fraction_total_cells, fraction_cancer_cells, n_snvs, n_indels, n_svs, samplename` |
| `figure_5/consensus_subclonal_reconstruction_v1.1_20181121_summary_table.txt.gz` (392 kB) | 2,778 | `samplename, purity, ploidy, sex, wgd_status, num_subclones, num_clonal, num_subclonal, num_superclones, ..., cluster_locations, cluster_sizes, frac_clonal, qq_snv, ..., p_snv, ...` |
| `figure_2bc/pcawg_weme2018_final.txt.gz` | 5,805 | one consensus method's clusters (`cluster, n_ssms, proportion, samplename`) |
| `figure_1c/summary_stats_agreement.txt.gz` | 2,778 | per-sample agreement levels between methods |

- Clusters per sample (structures file) [V computed]: 1 → 631; 2 → 1,408; 3 → 649; 4 → 87; 5 → 3.
- Median total SNVs per sample (sum of `n_snvs`): ~5,303 [V computed].
- `n_snvs` values are fractional (probabilistic assignment), e.g. 9,876.43 [V].
- Sample IDs are aliquot UUIDs, matching the bucket annotation table (2,778/2,778 overlap) [V], and therefore
  the open MAF `Tumor_Sample_Barcode` and CN file names (UUID match across files was [V] in the earlier report).
- Version caveat: GitHub file is "v1.1_20181121"; the controlled bucket release is "20190221 beta1". Whether
  they differ is **not verified**.

## 3. Mendeley Data: Dentro 2021 simulated truth

- https://data.mendeley.com/datasets/by4gbgr9gd/1 — cited in Dentro 2021 [V]. Page states CC BY 4.0, published
  2021-03-31, contributor Stefan Dentro [V via fetch summary; file list not rendered].
- Contents per page description: **PhylogicNDT500** and **SimClone1000** simulated tumours with CN segments,
  VCFs with read counts, purity/ploidy, and **truth clusters, truth mutation assignments, truth multiplicity**.
  "_all" directories include mutations below the 3-variant-read limit and are not recommended [V summary].
- This gives open per-mutation truth (simulated) — the one thing the real-data reference withholds.

## 4. TRACERx

- TRACERx 421 WES: EGA EGAS00001006494, controlled by the TRACERx DAC (Frankell 2023 Data availability) [V].
- Figure-reproduction Zenodo 10.5281/zenodo.7018497 (record 6505183 / 7018497): API reports
  `access_right: restricted`, no files listed [V]. Earlier Onca report assumed it might be open — it is not.
- TRACERx simulator (github.com/zaccaria-lab/TRACERx_simulation_tool) open (earlier report [V]).
- Dentro 2021 used TRACERx100 data deposited at Mendeley (above) — that record is the simulations; the
  TRACERx100 trees used in figure 4 are in the PCAWG-11 repo (`figure_4eg/Tx100TreesCRUK.rda.gz`) [V file listing;
  content not inspected].

## 5. Verdicts

| Item | Verdict | Exact location | What is withheld |
|---|---|---|---|
| (a) Consensus subclonal architecture | **OPEN at cluster level** | GitHub PCAWG-11/Heterogeneity `code_figures_paper/figure_5/consensus_subclonal_reconstruction_v1.1_20181121_{structures,summary_table}.txt.gz`; bucket `evolution_and_heterogeneity/icgc_sample_annotations_summary_table.txt` | Per-mutation CCF and cluster assignment (`*_mutccf*`, controlled: ICGC DACO / dbGaP) |
| (b) Subclonal copy number | **OPEN (per caller), no consensus subclonal product** | bucket `consensus_cnv/consensus.20170119.somatic.cna.annotated.tar.gz` (Battenberg + Sclust two-state columns) | Raw Battenberg output files (Sanger caller folder, controlled) |
| (c) SNVs with allele counts | **OPEN for 1,950 ICGC aliquots** | bucket `consensus_snv_indel/final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz` | Non-PASS ICGC calls; all 828 TCGA-donor aliquots |
