# Open PCAWG data can unblock gain-timing validation

The answer is yes, and the data are already public. The ICGC (non-TCGA) part of PCAWG is a no-login download. It contains all four things MutationTimeR needs for the same tumours: whole-genome somatic SNVs with per-variant `t_alt_count`/`t_ref_count`, allele-specific consensus copy-number segments, purity, and ploidy. That covers **1,950 tumour aliquots in 24 histologies, on GRCh37/hg19**. **504** of them are whole-genome doubled, and **315** already have an open published WGD timing estimate to check your own MutationTimeR run against ([PCAWG open bucket](https://object.genomeinformatics.org/icgc25k-open/PCAWG/consensus_snv_indel/README.md)). Separately, a ready-made truth table exists. The GRITIC data release on Zenodo (**CC-BY-4.0**, open, no application) holds per-segment gain routes and timings relative to WGD, with major and minor copy number, for PCAWG and Hartwig tumours ([Zenodo 12010145](https://zenodo.org/api/records/12010145)). Two things are useful here. Hartwig tumours appear in that table even though Hartwig's own data are controlled. And because the table lists each segment's copy-number state, Onca could in principle be run on the very profile the truth was timed on. That matters because Onca's check 1 is stuck at **89 clear gain events against a frozen minimum of 100**, using exome SNVs. A whole-genome cohort gives roughly 30 to 100 times more SNVs per arm. The minimum then stops being the limit, and the real limit becomes how much the truth itself can be trusted. Everything else is weaker. The GDC has open WGS copy number and purity/ploidy for about 7,300 cases, but its WGS SNVs are all controlled. POG570 is open but caps copy number at 5 copies. The Nik-Zainal breast set has no open purity or ploidy. Every controlled route (Hartwig, Genomics England, ICGC DACO, dbGaP) needs an institution and a principal investigator (PI). An individual honours graduate cannot apply alone.

**Terms used in this report.** *MutationTimeR* times a copy-number gain by counting SNVs on the gained segment. Mutations present before the gain are copied with it, so they sit on several copies. Mutations that arrived after the gain sit on one copy. The ratio places the gain in "molecular time" (0 = conception, 1 = the last common ancestor of the tumour cells). If you also know when the WGD happened, you can say whether a gain came before or after it. *GRITIC* (Baker et al. 2024) does the same job more carefully. For complex gains it weighs several possible routes (orders of events) and outputs a probability for each. *Onca's labels* use copy number only. They rely on a parsimony rule, for example 4:2 means the gain came before WGD and 3:2 means it came after. So any of these SNV-based results is independent evidence against which to check Onca.

## PCAWG's open ICGC tier has all four ingredients for 1,950 tumours

The ICGC 25K data portal closed in June 2024. Its open files now sit in an anonymous S3 bucket, `s3://icgc25k-open/PCAWG/`, at `https://object.genomeinformatics.org`. You can list it with the AWS CLI using `--no-sign-request`, or download any file over plain HTTPS. No account, DACO or ARGO key is needed ([ICGC ARGO docs](https://docs.icgc-argo.org/docs/data-access/icgc-25k-data)). The research notes for this report verified each file by listing the bucket and downloading or range-reading it anonymously.

**SNVs with read counts.** `PCAWG/consensus_snv_indel/final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz` (0.93 GB, gzipped) is marked open in the folder README ([README](https://object.genomeinformatics.org/icgc25k-open/PCAWG/consensus_snv_indel/README.md)). It contains the PASS-only consensus SNVs, MNVs and indels for ICGC donors, genome-wide, including intronic and intergenic calls. The columns include `t_alt_count`, `t_ref_count`, `i_VAF`, `i_NumCallers`, `Tumor_Sample_Barcode` (the aliquot UUID), `Project_Code` and `Donor_ID`. One example row is an ovarian tumour with 7 alt reads and 36 ref reads on GRCh37 coordinates ([open MAF](https://object.genomeinformatics.org/icgc25k-open/PCAWG/consensus_snv_indel/final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz)). This is the same consensus call set Gerstung et al. timed, minus the non-PASS calls. The non-PASS ICGC calls and **all TCGA-donor SNVs remain controlled**.

**Allele-specific copy number, purity, ploidy.** `PCAWG/consensus_cnv/` is open for both ICGC and TCGA donors ([README](https://object.genomeinformatics.org/icgc25k-open/PCAWG/consensus_cnv/README.md)). It has one segment file per aliquot: **1,950 ICGC** and **828 TCGA**. Each file has columns `chromosome, start, end, total_cn, major_cn, minor_cn, star`, where `star` is a consensus confidence level. `consensus.20170217.purity.ploidy.txt.gz` gives `purity, ploidy, purity_conf_mad, wgd_status, wgd_uncertain` for all 2,778 aliquots: 818 are WGD and **118 are flagged as uncertain WGD calls** ([purity/ploidy](https://object.genomeinformatics.org/icgc25k-open/PCAWG/consensus_cnv/consensus.20170217.purity.ploidy.txt.gz)). Aliquot UUIDs match across the MAF, the copy-number files and the purity table. The open `donors_and_biospecimens/pcawg_sample_sheet.tsv` and the exclusion and grey lists help with choosing one sample per donor.

**What the ICGC subset looks like.** The notes joined the open timing table to the ICGC copy-number file list. The WGD-rich types, shown as aliquots / WGD / with a published WGD time, are:

| Histology | Aliquots | WGD | With WGD.time |
|---|---|---|---|
| Panc-AdenoCa | 241 | 94 | 68 |
| Liver-HCC | 272 | 63 | 45 |
| Ovary-AdenoCa | 71 | 46 | 41 |
| Eso-AdenoCa | 98 | 60 | 33 |
| Breast-AdenoCa | 113 | 49 | 31 |
| Skin-Melanoma | 70 | 38 | 23 |
| Bone-Osteosarc | 38 | 26 | 17 |
| CNS-Medullo | 146 | 31 | 13 |
| All 24 ICGC histologies | 1,950 | 504 | 315 |

Source: computed from [2018-07-24-wgdMrcaTiming.txt](https://object.genomeinformatics.org/icgc25k-open/PCAWG/evolution_and_heterogeneity/2018-07-24-wgdMrcaTiming.txt). The rest is padded with types that are almost never doubled, such as prostate (267 aliquots, 29 WGD), CLL, pilocytic astrocytoma and MPN. These are useful as WGD-negative controls but add no before/after events. Gerstung's own QC column `remove` drops 641 of the 1,950 ICGC aliquots.

**What is not open.** Only the summary timing is open. The `evolution_and_heterogeneity` README lists `2018-07-24-wgdMrcaTiming.txt` as open. It has one row per aliquot, with WGD status, purity, ploidy, SNV count, `WGD.time` with a 10-90% interval, and MRCA timing. The README also lists signature-change and acceleration tables as open. **The per-segment gain timings (`allSegmentsTime`, `allSegmentsTimeRaw`) and the driver timings are controlled for both ICGC and TCGA donors** ([README](https://object.genomeinformatics.org/icgc25k-open/PCAWG/evolution_and_heterogeneity/README.md)). So are the consensus subclonal reconstructions ([README](https://object.genomeinformatics.org/icgc25k-open/PCAWG/subclonal_reconstruction/README.md)). Gerstung 2020's data statement still points to `dcc.icgc.org/releases/PCAWG/evolution-heterogeneity` ([Europe PMC](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7054212/fullTextXML)), but that path now redirects to a generic page. This corrects the earlier Onca background report, which assumed PCAWG's timing results were all open. Only the per-tumour WGD and MRCA timing is open. The Gerstung analysis code is public at [PCAWG-11/Evolution](https://raw.githubusercontent.com/PCAWG-11/Evolution/master/README.md), but it expects the protected inputs.

**What this means for Onca.** You can run MutationTimeR yourself on about 1,950 ICGC tumours, using the exact copy-number profile Onca would also read. You can then confirm your run is sane by comparing your WGD times with the open `WGD.time` column for the 315 tumours that have one. Onca's validation code already lifts GDC SNVs to hg19, so the GRCh37 coordinates here are a convenience, not a hurdle. There are three practical costs. First, converting the MAF into MutationTimeR's VCF-style input. Second, the absence of subclonal copy-number fractions in the open files, which means you would treat segments as clonal. Third, the lack of any licence text: the docs say only that the bucket is "available to everyone". The usual ICGC norms, which ask you to cite and not attempt re-identification, have not been confirmed for this bucket.

## GRITIC's Zenodo release is a ready-made per-segment truth table

The best open truth table is the data release for Baker et al., "The history of chromosomal instability in genome-doubled tumors", *Cancer Discovery* 2024 (doi 10.1158/2159-8290.CD-23-1249, not *Nature Genetics*). The study applied GRITIC to about 6,000 PCAWG and Hartwig tumours ([PMC7616501](https://pmc.ncbi.nlm.nih.gov/articles/PMC7616501)). Zenodo record **12010145** (published 2024-06-17) is open, licensed **CC-BY-4.0**, and needs no application ([Zenodo API](https://zenodo.org/api/records/12010145)). It contains:

- `PCAWG_timing_data.zip` (261 MB)
- `Hartwig_timing_data.zip` (1.19 GB)
- top-level filtered route tables (about 310 MB each)
- posterior tables (3.5 to 4.6 GB)
- `wgd_calling_info.tsv`, `good_samples.txt` and `cancer_type_classifications.tsv`
- simulation-validation bundles

Inside the PCAWG zip are `complete_route_table_PCAWG.tsv` (386 MB), `complete_wgd_table_PCAWG.tsv` (11 MB), `complete_wgd_calling_info_PCAWG.tsv` and `complete_nrpcc_table_PCAWG.tsv`. The Hartwig zip mirrors this; its route table alone is 2.0 GB.

**The columns answer Onca's question almost directly.** Each route-table row is one segment × route × gain node. It carries:

- `Chromosome`, `Segment_Start`, `Segment_End`
- `Major_CN`, `Minor_CN`, `N_Mutations`
- `Route` and its posterior `Probability`
- `Average_Pre_WGD_Losses` and `Average_Post_WGD_Losses`
- `Timing` with a CI, plus `WGD_Status` and `WGD_Timing` with a CI
- `Sample_ID`

For example, Hartwig tumour `HMF003097A` has a 3+1 segment on chromosome 10 with three alternative routes, with probabilities 0.11, 0.0001 and 0.89, and a WGD timing of 0.392. The WGD table adds `Best_Overlap_Timing`, `Overlap_Proportion` and `Intersecting` per segment. `wgd_calling_info` gives a per-tumour WGD call and timing. The NRPCC table gives coverage, reads per chromosome copy, and ploidy. PCAWG tumours are keyed by ICGC sample IDs (`SA…`) and Hartwig tumours by `HMF…`. The open PCAWG timing table already has both `uuid` and `icgc_sample_id` columns, so it links GRITIC rows to the open PCAWG copy number and purity. The release holds derived results only, with no reads or SNV positions, which is presumably why it could be published openly even for Hartwig.

The GRITIC tool (AGPL-3.0) defines timing on the same 0-to-MRCA molecular scale and handles states up to one WGD ([README](https://raw.githubusercontent.com/VanLoo-lab/gritic/main/README.md)). The companion analysis repository (MIT) includes `arm_pre_post.py` and `pre_post_non_gain.py`, which build the paper's own arm-level pre- versus post-WGD gain tables ([gritic_analysis](https://raw.githubusercontent.com/VanLoo-lab/gritic_analysis/main/README.md)). Those scripts are the reference for how "before/after WGD" should be read off the route table. They need raw data to run end to end, but their logic can be reused on the released tables.

**Three cautions turn this from a convenience into a design decision.**

First, GRITIC's output is a model posterior, not an observation. Weight by `Probability`, or keep only segments where one before/after answer dominates. The earlier Onca background work recorded that GRITIC put **29.8% of posterior probability in gained segments of WGD tumours on non-parsimonious routes** ([PMC7616501](https://pmc.ncbi.nlm.nih.gov/articles/PMC7616501/)). That is exactly where Onca's parsimony rule should disagree, and it is what the test is meant to measure.

Second, the "same copy-number profile" claim needs checking. Each row carries `Major_CN`/`Minor_CN` and coordinates, so Onca could be fed those segments. But the route table may list only gained, timeable segments rather than the whole genome. Whether the PCAWG segments equal the open PCAWG consensus segments is not confirmed. Neither is the genome build (PCAWG is probably hg19; Hartwig may be hg38).

Third, changing the truth from MutationTimeR to GRITIC changes what check 1 measures. Use GRITIC as a second, independent truth, or record the change openly as a protocol amendment.

**Other published tables are leads only.** Gerstung 2020's per-segment table is controlled, as above. A November 2026 preprint characterises WGD with evolutionary timing across **41,332 tumours from 12 cancer types**, but its data availability was not read ([arXiv 2611.01897](https://arxiv.org/abs/2611.01897)). A search snippet mentions "published joint posterior draws from 492 PCAWG tumours" for gain timing in bioRxiv 10.1101/2025.03.31.646456. That was not opened and cannot be relied on. TRACERx, López 2020, Watkins 2020, MEDICC2, Priestley 2019 and Martínez-Jiménez 2023 were not checked for per-tumour timing tables.

## GDC, POG570 and Nik-Zainal each miss one ingredient

| Source | Tumours / types | SNV + counts | Allele-specific CN | Purity | Ploidy | Build | Main blocker |
|---|---|---|---|---|---|---|---|
| PCAWG ICGC open tier | 1,950 aliquots, 24 histologies (504 WGD) | Open | Open | Open | Open | GRCh37 | No per-segment truth; clonal-only CN; no licence text |
| PCAWG TCGA donors | 828 aliquots | **Controlled** | Open | Open | Open | GRCh37 | SNVs need dbGaP; GRITIC truth may still cover them |
| GRITIC Zenodo | about 6,000 PCAWG + Hartwig (paper) | Not included | Per timed segment | Not included | Hartwig/PCAWG ploidy (NRPCC table) | Unconfirmed | Model posterior; segment coverage unconfirmed |
| GDC WGS (DR46) | 7,286 cases with open ASCAT; 6,696 also with WGS SNVs | **Controlled** | Open (AscatNGS) | Open (API field) | Open (API field) | GRCh38 | dbGaP for SNVs |
| POG570 (BC Cancer) | 570 metastatic, many sites | Open | Open (APOLLOH, capped at 5) | Open (tumour content) | Categorical only | hg19 | Copy cap breaks pre-WGD states; no redistribution |
| Nik-Zainal 2016 | 560 breast | Open (rebuild from strand counts) | Open (ASCAT, headerless) | Not found | Not found | GRCh37 (inferred) | Missing purity/ploidy |

**GDC.** The GDC API was queried directly at Data Release 46. It returned **zero open WGS SNV files** of any type. Open "Masked Somatic Mutation" MAFs exist only for WXS (22,950 files) and targeted panels (1,548 files). Every WGS MuTect2/VarScan2 VCF is controlled ([GDC pipeline docs](https://docs.gdc.cancer.gov/Data/Bioinformatics_Pipelines/DNA_Seq_Variant_Calling_Pipeline/)). The release notes also flag that MuTect2 WGS VCFs are missing all chr10 and chr20 variants ([release notes](https://docs.gdc.cancer.gov/Data/Release_Notes/Data_Release_Notes/)).

The copy-number side, by contrast, is well served. There are **8,201 open AscatNGS "Allele-specific Copy Number Segment" files** (`*.wgs.ASCAT.copy_number_variation.seg.txt`) with `Copy_Number, Major_Copy_Number, Minor_Copy_Number` on GRCh38. Every one of them carries open `tumor_purity` and `tumor_ploidy` API fields, which DR45 finished moving onto the segment files. AscatNGS itself is now deprecated, but the files remain ([CNV pipeline](https://docs.gdc.cancer.gov/Data/Bioinformatics_Pipelines/CNV_Pipeline)).

The 6,696 cases that have both open copy number and controlled WGS SNVs include **1,468 TCGA** cases, led by TGCT, PCPG, PAAD, BRCA and OV, plus CPTAC-3 (1,725) and MP2PRT (1,544). The match was joined on case, not aliquot, and sequencing depth was not checked. With dbGaP approval this would become the largest matched set. Without it, the GDC repeats the exome dead end Onca already hit (60 SNV-poor open-MAF tumours, median 53 SNVs). Mixing open exome SNVs with open WGS copy number would also mix aliquots, so it is not a fix.

**POG570.** BC Cancer's Personalized OncoGenomics cohort sits in an open directory ([POG570 downloads](https://www.bcgsc.ca/downloads/POG570/)). `POG570_small_mutations.txt.gz` (257 MB, genome-wide, hg19) has `tumour_ref_count`, `tumour_alt_count` and `tumour_total_count`, from the Strelka and MutationSeq callers, with SNVs and indels mixed together. A GRCh37 MAF version sits under `cbioportal/`. `POG570_apolloh.tar.gz` gives per-sample `major_allele_copies`/`minor_allele_copies`, with tumour content embedded in the file name (`tc_75`). However, **the README caps major plus minor at 5**. A 4:2 or 3:3 segment, the very states that mark a pre-WGD gain in a doubled tumour, therefore cannot be represented. The README also says APOLLOH was not used in the paper ([README](https://bcgsc.ca/downloads/POG570/POG570_README.txt)).

Ploidy is only a categorical label: 275 diploid, 178 triploid, 103 tetraploid, 13 pentaploid. The Ploidetect tarball (hg19 and hg38) gives total copy number with HET/HOM zygosity but no explicit major/minor columns, despite what the README says. Its models file has a column shift that leaves numeric purity and ploidy unreadable. The terms in the README allow research use but forbid redistribution without written permission, so committing derived files to a repo would need care.

**Nik-Zainal et al. 2016 (560 breast cancers).** The Sanger FTP directory is openly listable ([FTP](https://ftp.sanger.ac.uk/pub/cancer/Nik-ZainalEtAl-560BreastGenomes/)). `Caveman_560_20Nov14_clean.txt` (1.2 GB) has total depth and per-strand base counts for each tumour, so ref and alt counts can be rebuilt. `CopyNumber/Breast560/` has one headerless ASCAT summary CSV per tumour. The column order (normal total, normal minor, tumour total, tumour minor) was inferred from the ascatNgs format, not documented. No open per-sample purity or ploidy file was found. The paper's supplementary tables are the place to look ([Nature](https://www.nature.com/articles/nature17676)). Estimating purity and ploidy yourself from VAF clusters would make the truth partly circular.

## Every controlled route needs a PI and an institutional signature

None of the four controlled routes lets an individual honours graduate apply alone. In each case the realistic path is to join a PI's application at a university.

**Hartwig Medical Foundation** releases data only to a legal entity. The applicant is normally a PI, who submits a CV, a lay summary, a project description and a disclosure of any commercial involvement. Someone at the same institution with signing authority must sign the licence. The Scientific Board and the Data Access Board then review it ([application guide](https://hartwigmedical.github.io/documentation/data-access-request-application)). Hartwig does not charge for access, but Google Cloud storage, compute and download costs fall on you. The FAQ gives about EUR 500 for analysing 100 samples on GCP, against about EUR 858 to download them ([FAQ](https://hartwigmedical.github.io/documentation/data-access-request-faq.html)). No review timeline is published. Delivered PURPLE files include somatic VCFs and purity tables ([data guide](https://hartwigmedical.github.io/documentation/data-access-request-guide.html)). GRITIC's open Hartwig timing removes most of the reason to apply for this project.

**Genomics England** (the 100,000 Genomes cancer cohort) allows analysis only inside its Research Environment. No patient-level data leaves it, and results come out only through a reviewed Airlock ([GEL data](https://www.genomicsengland.co.uk/research/data)). Academics worldwide may apply. The institution must have signed the Research Network Access Agreement. Review by the chosen community takes up to 10 working days. Access follows within 2 working days of a 30-60 minute information governance course, and a project must start within 3 months ([join as academic](https://www.genomicsengland.co.uk/join-us/academics)). The Code of Conduct reserves the right to charge for compute and requires manuscripts to reach Genomics England at least 10 working days before external submission ([Code of Conduct](https://www.genomicsengland.co.uk/assets/documents/Research-Network-Code-of-Conduct-July-2025.pdf)). Onca and the timing code would have to be imported and run inside the environment.

**ICGC DACO** controls the non-PASS ICGC SNVs, the per-segment Gerstung timing and the subclonal reconstructions. The applicant must be an independent researcher. Students and postdocs can appear only as collaborators at the same institution, and an institutional representative such as a VP Research or contracts officer must sign. Applications are made at daco.icgc-argo.org; fees and timelines are not stated ([DACO applying](https://docs.icgc-argo.org/docs/data-access/daco/applying)). Access lasts two years with annual attestation ([DACO approval](https://docs.icgc-argo.org/docs/data-access/daco/approval)).

**dbGaP** (TCGA-donor PCAWG SNVs, and GDC WGS VCFs) requires a PI who is tenure-track or a senior scientist with an eRA Commons account, co-signed by the institution's Signing Official. This comes from search summaries only, because the NCBI pages blocked automated reading ([dbGaP FAQ](https://dbgap.ncbi.nlm.nih.gov/FAQs/data-access-requests/)).

## Ranked shortlist for Onca's gain-timing validation

**1. PCAWG ICGC open tier, timed with MutationTimeR by you.** This keeps check 1's definition of "agreement with MutationTimeR" and swaps only the cohort from exome to genome. Download the open MAF, the ICGC consensus copy-number tarball and the purity/ploidy table. Keep WGD tumours that pass the `remove` column and the exclusion list, and are not flagged `wgd_uncertain`. Run MutationTimeR with the consensus segments treated as clonal. Check that your WGD times track the open `WGD.time` for the 315 timed tumours. Then compare per-arm before/after calls with Onca's labels. **Onca runs on exactly the same copy-number profile the truth was timed on**, because it is the same file. The test then isolates the labelling rule from copy-number calling noise. As an inference: with about 300 WGD tumours, each with several gained arms, clearing 100 clear events should be easy. Since the cohort changes, record it as an amendment to the frozen protocol rather than quietly re-scoring check 1.

**2. GRITIC Zenodo, PCAWG portion.** This is an independent, SNV-informed truth that needs no SNV processing at all. Join `SA…` IDs to aliquot UUIDs through the open timing table. Derive P(gain before WGD) per segment using the logic in `arm_pre_post.py`, and compare with Onca run on the open PCAWG consensus segments. Onca's input is almost certainly the same profile, but that still has to be verified. This also covers the **828 TCGA-donor PCAWG tumours**, whose SNVs are controlled but whose copy number and purity are open. That is the only open way to get SNV-based timing truth for TCGA tumours. Agreement with both #1 and #2 is much stronger evidence than agreement with either alone.

**3. GRITIC Zenodo, Hartwig portion.** This is a generalisation test on metastatic tumours from a different caller (PURPLE), from a cohort whose own data are closed. Onca would have to run on the segments reconstructed from the route table. That is the same profile, but possibly incomplete, and there is no open purity. Treat it as secondary until the segment coverage is checked.

**4. POG570.** This is a fully open, independent metastatic cohort for a MutationTimeR re-run. However, the 5-copy cap removes the pre-WGD states Onca most needs to test, and tumour content and ploidy are coarse. It is usable only for post-WGD gains and WGD-negative controls, and only under its no-redistribution terms.

**5. Nik-Zainal 560 breast.** This becomes a clean primary-tumour cohort if open ASCAT purity and ploidy turn up in the supplementary tables. Until then it is blocked.

**6. GDC WGS / dbGaP, Hartwig raw data, Genomics England.** These are only worth pursuing if a supervisor's institution is already approved. The open PCAWG and GRITIC routes make them unnecessary for check 1.

## Must-verify list

Check each of these before relying on the corresponding route:

- The number of ICGC aliquots, and SNVs per aliquot, actually present in the open MAF. The full scan was not completed.
- Whether the open consensus copy-number files are usable as MutationTimeR clonal input without subclonal fractions. Also how to treat low-`star` segments.
- The units of `WGD.time` in the open table versus MutationTimeR's native molecular time. Only then can it serve as a run sanity check.
- Whether GRITIC's PCAWG segments are the PCAWG consensus segments.
- Whether the GRITIC route table covers all segments or only timed gains.
- The genome build of each GRITIC dataset.
- Exactly how `pre_post_non_gain.py` and `arm_pre_post.py` turn routes into before/after calls.
- The data availability statement of arXiv 2611.01897 (41,332 tumours), and whether bioRxiv 2025.03.31.646456 releases its 492-tumour posterior draws.
- Any licence or terms text for the `icgc25k-open` bucket.
- POG570's tumour-content method and the Ploidetect column shift.
- The Nik-Zainal ASCAT column order, and whether purity and ploidy are in the supplementary tables.
- Hartwig and DACO review times and student eligibility, which are not published.

## Conclusion

The data bottleneck for check 1 was mostly a matter of where to look. Exome SNVs are the wrong tool for timing gains, and the GDC withholds every WGS SNV. But the ICGC half of PCAWG has been open all along, with the counts, segments and purity Onca needs, on the build Onca already uses. The more important shift is in method, not data. With PCAWG and GRITIC, Onca can be validated on the identical copy-number profile the truth was derived from. Any disagreement then measures the parsimony rule itself, not differences between copy-number callers. And having two SNV-based truths (MutationTimeR and GRITIC) lets you see where the truth is itself uncertain. This makes the open per-segment GRITIC posteriors more than a fallback. They are what lets Onca report not just whether it agrees with SNV timing, but where copy number alone can and cannot be trusted. That is the honest pass mark the product has lacked.
