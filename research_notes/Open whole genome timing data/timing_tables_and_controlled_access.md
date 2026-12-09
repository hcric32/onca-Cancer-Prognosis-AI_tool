# Open per-tumour gain-timing truth tables, and controlled-access routes (late 2026)

Verification legend: [V] = I opened the page/file/API directly this session; [S] = search-result snippet only, not opened; [X] = could not be verified (site blocked or not researched).

## (a) Openly downloadable per-tumour / per-segment timing tables

### Takeaway
The best find is the GRITIC data release on Zenodo (CC-BY-4.0, open, no application). It holds per-tumour, per-segment, allele-specific (Major_CN/Minor_CN) route and timing tables for about 2,700 PCAWG-style tumours (SA IDs) and Hartwig tumours (HMF IDs), plus per-tumour WGD status/timing. Table headers and contents were checked directly. Gerstung 2020 (MutationTimeR) per-sample timing was said to be on the ICGC DCC, but that URL now redirects to a generic index page, so I could not confirm it is still downloadable. Other published timing tables (TRACERx, Lopez, Watkins, MEDICC2, Priestley, Martinez-Jimenez) were not researched.

### Cited Findings

**GRITIC (Baker et al., Cancer Discovery 2024, 14(10):1810-1822; NOT Nature Genetics)**
- Journal and title confirmed by search: "The history of chromosomal instability in genome-doubled tumors", Cancer Discovery, DOI 10.1158/2159-8290.CD-23-1249; applied to about 6,000 PCAWG + Hartwig tumours [S] — [search result summary, PMC7616501](https://pmc.ncbi.nlm.nih.gov/articles/PMC7616501)
- bioRxiv preprint data availability: Hartwig data need an access request; PCAWG via ICGC docs; GRITIC code at github.com/VanLoo-lab/gritic. The visible text lists a Supplementary Methods file and Supplementary Figures S1-S40 and no supplementary per-sample timing tables (last ~18k characters unread) [V, partial] — [bioRxiv](https://www.biorxiv.org/content/10.1101/2023.10.22.563273.full)
- Zenodo record 12010145, "The history of chromosomal instability in genome doubled tumors : Data release", published 2024-06-17, access_right = open, licence CC-BY-4.0 [V via Zenodo API] — [Zenodo API](https://zenodo.org/api/records/12010145) (DOI 10.5281/zenodo.12010145, https://doi.org/10.5281/zenodo.12010145)
- Files in the record (sizes from API) [V]: `PCAWG_timing_data.zip` (261 MB), `Hartwig_timing_data.zip` (1.19 GB), `wgd_calling_info.tsv` (0.33 MB), `route_table_filtered_penalty_True.tsv` (310 MB) and `route_table_filtered_penalty_False.tsv` (308 MB), `posterior_table_filtered_penalty_True/False.tsv` (3.5 GB / 4.6 GB), `good_samples.txt`, `cancer_type_classifications.tsv` and `..._all_samples.tsv`, four `state_validation_*` simulation zips (0.9-1.8 GB each), and `usarc_*` tree files.
- Contents of `PCAWG_timing_data.zip`, read via HTTP range requests on the zip directory [V]: `PCAWG/complete_wgd_calling_info_PCAWG.tsv` (84 kB), `complete_route_table_PCAWG.tsv` (386 MB), `complete_wgd_table_PCAWG.tsv` (11 MB), `complete_nrpcc_table_PCAWG.tsv`, and two posterior tables (0.9 and 1.1 GB, penalty True/False).
- Contents of `Hartwig_timing_data.zip` [V]: `Hartwig/complete_route_table_Hartwig.tsv` (2.0 GB), `complete_wgd_table_Hartwig.tsv` (51 MB), `complete_wgd_calling_info_Hartwig.tsv` (0.25 MB), `complete_nrpcc_table_Hartwig.tsv`, two posterior tables (3.9 and 5.1 GB).
- Column headers actually observed [V]:
  - Route table (PCAWG): `Segment_ID, Chromosome, Segment_Start, Segment_End, Major_CN, Minor_CN, Total_CN, N_Mutations, Mutation_Rate, Route, Probability, Average_N_Events, Average_Pre_WGD_Losses, Average_Post_WGD_Losses, Time, Node, Node_Phasing, Timing, Timing_CI_Low, Timing_CI_High, WGD_Status, WGD_Timing, WGD_Timing_CI_Low, WGD_Timing_CI_High, Density, Sample_ID` (one row per segment x route x gain node; route is a hashed ID with posterior `Probability`).
  - Top-level filtered route table (`route_table_filtered_penalty_True.tsv`): `Segment_ID, Chromosome, Segment_Start, Segment_End, Major_CN, Minor_CN, Route, N_Mutations, Probability, Average_N_Events, Average_Pre_WGD_Losses, Average_Post_WGD_Losses, Dataset, WGD_Status, WGD_Timing, WGD_Timing_CI_Low, WGD_Timing_CI_High, Segment_Width, Cancer_Type, Sample_ID`. Example row: Hartwig `HMF003097A`, segment 10:119509000-122349000, 3+1, three alternative routes with probabilities 0.11 / 0.0001 / 0.89, WGD timing 0.392.
  - WGD table: `Route, Node_Phasing, Timing, Timing_CI_Low, Timing_CI_High, Average_N_Events, Time, Density, ..., Segment_ID, Chromosome, Segment_Start, Segment_End, Major_CN, Minor_CN, Total_CN, N_Mutations, Mutation_Rate, Best_Overlap_Timing, Overlap_Proportion, Intersecting, Sample_ID` (per-segment gain timing relative to the sample's WGD).
  - `wgd_calling_info`: `Timing, CI_High, CI_Low, Major_CN_Mode, Overlap_Proportion, WGD_Status, Best_Overlap_Timing, Sample_ID` (per-tumour WGD call and timing; blank timing when not WGD).
  - `cancer_type_classifications.tsv`: `Donor_ID, Cancer_Type, Cancer_Type_Code, Cancer_Type_Code_Joint, ..., WGD_Status, ..., Sample_ID`.
  - `complete_nrpcc_table`: `Average_Coverage, NRPCC, Ploidy, Sample_ID`.
- Sample ID format: PCAWG tumours as `SA…` (e.g. SA533698, SA530442; `good_samples.txt` lists SA IDs), Hartwig as `HMF…A/B` (e.g. HMF003097A) [V].
- GRITIC definition: timing in mutation time, 0 near conception to 1 at the tumour's MRCA; handles allele-specific states up to one WGD; outputs `_route_table.tsv`, `_gain_timing_table.tsv`, `_gain_timing_table_wgd_segments.tsv`, `_wgd_calling_info.json` [V] — [GRITIC README](https://raw.githubusercontent.com/VanLoo-lab/gritic/main/README.md). Repo is VanLoo-lab/gritic (AGPL-3.0); analysis scripts in VanLoo-lab/gritic_analysis (MIT) [V] — [org repos API](https://api.github.com/orgs/VanLoo-lab/repos)
- `arm_pre_post.py` and `pre_post_non_gain.py` in the analysis repo build aggregated arm-level pre/post-WGD gain tables (paper Fig 4, Supp Figs 37-49), i.e. the paper's own arm-level pre- vs post-WGD logic; scripts need raw PCAWG/Hartwig access to run [V] — [gritic_analysis README](https://raw.githubusercontent.com/VanLoo-lab/gritic_analysis/main/README.md)
- The released route/posterior tables contain only derived results (segments, CN, probabilities, sample IDs), no SNV-level or read-level data, which is why they can be open while the cohorts are controlled. [V that tables are open; the reason is my inference.]

**Gerstung et al. 2020 Nature (PCAWG evolutionary history, 2,658 cancers)**
- Data availability statement (from Europe PMC full text): timing estimates for copy-number gains, chronological WGD/MRCA estimates and signature changes "are described in Supplementary Note 3 and are available at https://dcc.icgc.org/releases/PCAWG/evolution-heterogeneity"; raw reads/germline/identifying data need TCGA DAC (dbGaP) and ICGC DACO; somatic SNVs from TCGA donors also need dbGaP [V] — [Europe PMC XML](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7054212/fullTextXML)
- Fetching that dcc.icgc.org URL (and docs.icgc.org/pcawg/data/) returned HTTP 200 but redirected to the generic site index, so the old DCC release path appears retired or moved; I could not confirm the evolution-heterogeneity files are still downloadable [V of the redirect; status of files unknown].
- Code: github.com/PCAWG-11/Evolution (submodules MutationTimeR, EBI, PhylogicNDT, Crick); reports at gerstung-lab.github.io/PCAWG-11 [V] — [repo README](https://raw.githubusercontent.com/PCAWG-11/Evolution/master/README.md). MutationTimeR is the package used for PCAWG timing of 2,778 samples [S].
- Per-sample timing of gains was shown as heat maps by arm (Fig. 1d) and covered 2,116 samples with timeable gains [S/V partial]. Whether the supplementary tables in the Nature SI are per-tumour was NOT verified (PMC and Nature pages blocked bot access).

**Other possibly useful (not opened)**
- A preprint (arXiv 2611.01897, Nov 2026), "Evolutionary characterization of whole-genome doubling across human cancers", integrates 41,332 tumours from 12 cancer types with evolutionary timing; abstract opened, full text too large to fetch and data availability not read [V abstract only] — [arXiv](https://arxiv.org/abs/2611.01897)
- A search snippet mentions a preprint using "published joint posterior draws from 492 PCAWG tumours" for chromosome-gain timing (bioRxiv 10.1101/2025.03.31.646456, "Timing and clustering co-occurring genome amplifications in cancers") [S only].

### Inferences
- The Zenodo release is directly usable as truth for the Onca question: for each segment with Major_CN/Minor_CN and per-route posteriors, `Average_Pre_WGD_Losses`/`Average_Post_WGD_Losses`, `Timing` vs `WGD_Timing` (and `Intersecting`/`Overlap_Proportion` in the WGD table), you can derive P(gain before WGD) per segment, then aggregate to arm level by segment-width-weighted overlap. The exact derivation (how "before/after" maps from route and node timing vs WGD timing) should be checked against the paper and `pre_post_non_gain.py`.
- It is model-based (probabilistic posterior over routes), not observed ground truth; use `Probability` weighting or restrict to high-confidence routes. Coordinates are likely hg19 (PCAWG) and hg38 for Hartwig (GRITIC is "agnostic"; this was not checked), so liftover/consistent build must be confirmed.
- Because Hartwig IDs (HMF…) are in the open tables, Hartwig tumours' timing can be used for validation without Hartwig DR approval, but the Onca tool's own input (CN calls) for those tumours would need either Hartwig data access or a PCAWG route; PCAWG SA IDs map to ICGC open-tier data only partly (copy number and SNVs were historically open for ICGC non-TCGA donors on the DCC; not verified here).
- Since the GRITIC authors' pipeline already uses PURPLE/ASCAT-like CN, comparing a CN-only tool against it tests CN-only vs SNV-informed inference, which is the independence we want, but note GRITIC's WGD calls are CN-driven too.

### Gaps
- Supplementary tables of Gerstung 2020 (per-tumour or not) not verified; PMC/Nature blocked automated fetch.
- Current availability of the PCAWG evolution-heterogeneity files (post-DCC retirement; ICGC ARGO / Synapse / EGA mirror) not confirmed.
- Not researched: Priestley 2019, Martinez-Jimenez 2023, Watkins 2020, Lopez 2020, Dentro 2021, TRACERx 421 (Frankell 2023), MEDICC2 outputs, Jakobsdottir.
- Genome build and exact column semantics (Node, Time, Density) of the GRITIC tables not read; sample counts in PCAWG zip not counted (files too large to stream fully).
- bioRxiv text last ~18k characters unread, so a supplementary-tables list there may be missing.

## (b) Controlled-access routes

### Hartwig Medical Foundation

#### Takeaway
Hartwig releases data to a legal entity (your institution), never an individual. A PI applies, a person with signing authority at the institution signs the license agreement, and a Scientific Board plus Data Access Board review. Hartwig does not charge for access, but GCP compute/egress costs fall on the user. No timeline is published.

#### Cited Findings
- Data is released to legal entities, not individuals; requests are on behalf of the institution, which signs the license agreement and is responsible for compliance; consortia cannot apply (not legal entities); multi-institution collaboration needs its own request; collaborators at other institutions need their own request for raw data [V] — [Hartwig FAQ](https://hartwigmedical.github.io/documentation/data-access-request-faq.html)
- Applicant is usually the PI, with CV; needs a person in the same organisation authorised to sign for the legal entity; names/emails of all researchers with "download contacts" marked; lay summary, detailed project description, motivation for data; disclosure of commercial party involvement; review by Scientific Board and Data Access Board via BizzMine; access granted for a limited number of years; only strictly necessary data released [V] — [Application guide](https://hartwigmedical.github.io/documentation/data-access-request-application)
- Fees: "Hartwig doesn't bill for data access"; GCP costs (egress for download; storage/compute if analysing on GCP, no egress within same region); FAQ example about EUR 500 on GCP vs about EUR 858 local for 100 samples (illustrative); GCP accounts need personal institutional email; MFA required [V] — [FAQ](https://hartwigmedical.github.io/documentation/data-access-request-faq.html)
- Other cost figures from a search summary: about US$1.60/hour for a 32-CPU VM, about US$20/TB/month storage, about US$120/TB egress [S, summary of Hartwig docs pages] — [GCP access page](https://hartwigmedical.github.io/documentation/accessing-hartwig-data-through-gcp.html)
- Timeline: no approval or processing duration is published on any page I opened [V]. Bucket files are removed one month after creation; extension by email within one workday [V] — [Data guide](https://hartwigmedical.github.io/documentation/data-access-request-guide.html)
- Delivered per sample: `somatics.tar.gz` including a `purple` folder with `purple.somatic.vcf.gz` (SNVs/indels), `purple.sv.vcf.gz`, `purple.purity.tsv`, and copy-number files; `linx` folder; germline VCF; CRAM (up to 300 GB each); `metadata.tsv` clinical. Default exclusion of samples with PURPLE qcStatus not PASS, under 19.5% purity, or insufficient coverage [V] — [Data guide](https://hartwigmedical.github.io/documentation/data-access-request-guide.html). The page does not itself list allele-specific CN columns or AD fields in the VCF; PURPLE normally provides them but that was not verified here.
- Contact: dataaccess@hartwigmedicalfoundation.nl [V].

#### Inferences
- An honours graduate cannot apply alone: needs an institution with a research PI and a contracts/legal signatory. A student without an institutional PI would have to collaborate with one whose institution is the applicant (and be listed as researcher/download contact).

#### Gaps
- Whether students/non-academics are eligible, review duration, and any academic-only restriction are not stated in the pages opened (the separate "Data Access Request Procedure" page was not fetched).

### Genomics England (100,000 Genomes Project / NGRL)

#### Takeaway
Access is only via the cloud Research Environment (no raw data download), through Research Network membership with an institutional Access Agreement. The academic page says academics worldwide can apply (not UK-only). No fee is stated for membership, but Genomics England reserves the right to charge for compute and storage.

#### Cited Findings
- Analysis only inside the Research Environment; patient-level data cannot be exported; only results via the reviewed Airlock; no copy/paste; internet limited; NGRL includes germline and somatic cancer genomes and treatment data [V] — [GEL data page](https://www.genomicsengland.co.uk/research/data)
- Academics and research institutions worldwide can apply; steps: check institution is registered (else it must sign the Research Network Access Agreement), pick one of 8 communities, submit application, create Research Portal account; institution takes responsibility for membership; community review up to 10 working days; access up to 2 working days after IG training (30-60 min); must submit/join a project within 3 months; costs not mentioned on that page [V] — [Join as academic](https://www.genomicsengland.co.uk/join-us/academics)
- Code of Conduct: Genomics England reserves the right to charge for use of the Research Environment, incl. compute/storage; publications must go to Genomics England at least 10 working days before external review; independent Access Review Committee approves access [S] — [Code of Conduct July 2025](https://www.genomicsengland.co.uk/assets/documents/Research-Network-Access-Agreement-Academic-Non-IDTA-Editable-PDF.pdf) and [Code of Conduct PDF](https://www.genomicsengland.co.uk/assets/documents/Research-Network-Code-of-Conduct-July-2025.pdf)
- An older FAQ restricted membership to UK academic/NHS affiliations; a later FAQ extended to foreign healthcare organisations [S] — [Researcher FAQs](https://re-docs.genomicsengland.co.uk/researcher_faqs/)

#### Inferences
- Because data stay in the TRE, a tool must be run inside it (code in via Airlock, results out), so it fits validation only if the Onca tool and any truth-timing code can be imported and run there.
- GeCIP is not required for current access (the join page describes communities of interest instead); not confirmed whether the GeCIP agreement is still in use.

#### Gaps
- Whether GRITIC/MutationTimeR-style SNV timing is feasible on NGRL cancer genomes, and per-sample data format, not checked. Fee schedule not found.

### ICGC DACO (PCAWG ICGC portion) and dbGaP/TCGA

#### Takeaway
Both require a PI at an institution plus an institutional official's signature; students/postdocs are only collaborators. ICGC DACO applies to ICGC controlled data on the ARGO platform and the 25K portal; TCGA portions need dbGaP.

#### Cited Findings
- ICGC DACO: applicant/PI must be an independent researcher affiliated with a legal entity; trainees not listed as applicants (students/postdocs are collaborators at the same institution); an institutional representative with authority to bind the entity (e.g. VP Research, Contracts Officer) from the same primary affiliation must sign; steps: log in with Google email at daco.icgc-argo.org, complete sections, ethics letter if required, download PDF, sign by PI and institutional rep, upload and submit; covers both ARGO and the ICGC 25K Portal; fees and review timeline not given on the page [V] — [DACO applying](https://docs.icgc-argo.org/docs/data-access/daco/applying)
- Access for two years from approval with annual attestation; external collaborators need their own application [S] — [DACO approval/renew pages](https://docs.icgc-argo.org/docs/data-access/daco/approval)
- PCAWG: Gerstung 2020 states ICGC portion via DACO and TCGA portion via dbGaP; SNVs from TCGA donors need dbGaP [V] — [Europe PMC](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7054212/fullTextXML)
- dbGaP: extramural PI must be a tenure-track professor, senior scientist or equivalent with an eRA Commons account; the request is routed to the institution's eRA Commons Signing Official for co-signature, then to the Data Access Committee; renewal/close-out must be done or PI and collaborators may be suspended [S] — [dbGaP FAQ](https://dbgap.ncbi.nlm.nih.gov/FAQs/data-access-requests/) and [NIH sharing](https://sharing.nih.gov/node/57). NCBI and sharing.nih.gov pages blocked automated fetch, so this is from search summaries.

#### Gaps
- PCAWG-specific DACO steps, approval times and fees not found. dbGaP approval duration (typically one year, renewable) not confirmed. Whether TCGA-only CN/SNV for the specific tumours in the GRITIC release are open-tier (e.g. GDC open MAF, which the project already found to be sparse: 60 tumours, median 53 SNVs) is not checked here.
