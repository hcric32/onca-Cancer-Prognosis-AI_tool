# Aggressiveness and heterogeneity: what is original, what the evidence allows, and what data are open

Research item for spec `2026-12-08-onca-aggressiveness-design.md` §5.1 and data gate §5.2. Written 2026-12-09.
Source notes, raw README text and file headers are in `research_notes/Aggressiveness and heterogeneity evidence/`.

**Summary.** The data gate mostly passes, and in a better form than expected. The PCAWG consensus clone
structure (how many clusters each tumour has, each cluster's cancer-cell fraction (CCF) and SNV count, and
the fraction of SNVs that are clonal) is openly downloadable for all 2,778 PCAWG samples. It sits in the
Dentro et al. code repository on GitHub, not in the ICGC bucket. Battenberg-style subclonal copy number is
open, per segment, inside the PCAWG "annotated" consensus copy-number tarball. SNVs with read counts are open
for the 1,950 ICGC samples. Only the **per-mutation** cluster assignments and CCFs are controlled (ICGC DACO /
dbGaP), and they are not even present in the open bucket. Open simulated tumours with per-mutation truth
(Mendeley, CC BY 4.0) fill that gap for the throwaway test. So §5.3 can run now, comparing clone count, cluster
CCFs and clonal fraction with the consensus, but it cannot score per-mutation assignment on real tumours.

On originality, the single parts exist. PyClone(-VI), PhyloWGS and DPClust cluster allele fractions. Hartwig
PURPLE already gives each variant a subclonal likelihood from its own copy number and purity. CNAqc checks that
allele fractions fit a copy-number solution. cBioPortal shows CCF where a study uploaded it. PCGR places TMB
against TCGA. What nobody offers is this: take segments from any of six callers plus a MAF from any lab, check
the copy-number/purity solution first, convert to CCF with the same validated solution, **refuse to show a
clone count when the data cannot support one**, and show the result beside the tumour's type and its timing.
The gain/loss-by-arm bars and type percentiles mostly save time; they are not new biology.

On outcomes, the evidence is thinner than the spec hoped. Only a few associations are within type and survive
the paper's own adjustment. These are WGD in specific MSK subgroups (adjusted HR about 2 in KRAS-mutant
colorectal and TP53-wild-type ER+ breast, advanced disease) and copy-number burden or aneuploidy in prostate
cancer, independent of Gleason. TRACERx's heterogeneity measures lost significance once stage was in the model,
except a "recent subclonal expansion" score that needs multi-region trees. No published minimum mutation count
for reliable single-sample clustering was found. The §5.3 downsampling test would produce that number, and it
would be new.

**Tags.** [V] = checked this session against full text, abstract, README, repository file or bucket listing.
[V-prior] = verified in an earlier Onca research item (named). [K] = background knowledge, not re-checked: do
not use in user-facing text until verified (see the must-verify list).

## 1. Originality survey: what a researcher already gets for one tumour

| Tool | What it gives for one tumour | What the researcher must do themselves | Tag |
|---|---|---|---|
| PyClone / PyClone-VI | Mutation clusters with cellular prevalence and assignment probability, CN-aware | Join each mutation to a segment and supply `major_cn, minor_cn, normal_cn` and `tumour_content`; choose max clusters and density; no QC of the CN it is fed; no minimum-data refusal | V (README; Roth 2014 [doi](https://doi.org/10.1038/nmeth.2883); Gillis 2020 [doi](https://doi.org/10.1186/s12859-020-03919-2)) |
| PhyloWGS | Subclone genotypes and a tree, CN-corrected VAFs | Convert CN into its format; WGS-oriented | V abstract ([doi](https://doi.org/10.1186/s13059-015-0602-8)); format K |
| DPClust | Dirichlet-process CCF clusters | Battenberg-style input; Wedge-lab pipeline | V PubMed match (Nik-Zainal 2012, PMID 22608083); details K |
| MutationTimeR | Each mutation clonal-early / late / subclonal; gain and WGD timing | VCF with read counts + CN with clonal frequency + purity; WGS for timing | V-prior ("Tumour evolution inference from copy number") |
| GRITIC | Gain routes and timing in WGD tumours | WGS, ≥20 SNVs per segment | V-prior |
| CNAqc | Checks that VAF peaks fit the CN/purity solution; computes CCF; used in Genomics England's accredited pipeline | R library; user assembles inputs and interprets | V abstract ([doi](https://doi.org/10.1186/s13059-024-03170-5)); CCF detail K |
| Hartwig PURPLE | Per-variant clonality from VAF × purity × local CN; peaks with variant copy number <0.85 called subclonal; `SUBCL` likelihood 0-1 | Must run the whole Hartwig WGS pipeline; README warns the likelihood "can be very volatile" when peaks overlap | V ([README](https://github.com/hartwigmedical/hmftools/blob/master/purple/README.md)) |
| PCGR | Single-tumour report; TMB against TCGA per primary site; actionable CNAs | No clonality, WGD or arm context found (absence not confirmed) | V via search summary only ([docs](https://sigven.github.io/pcgr/articles/output.html)) |
| cBioPortal | Type-level frequencies; since 2026-04 "Clonality and CCF ... in the Plots tab" for studies that uploaded them | Cannot place a new, unpublished tumour; CCF only where the study supplied it | V ([news](https://docs.cbioportal.org/news/)) |
| PCAWG consensus (Dentro 2021) | 11 clustering methods, 6 CN callers, expert review | A cohort effort; each component is a separate repository | V ([repo](https://github.com/PCAWG-11/Heterogeneity); [doi](https://doi.org/10.1016/j.cell.2021.03.009)) |
| Commercial reports (FoundationOne CDx gLOH, Myriad GIS, Caris) | One instability score with a therapy threshold | No type percentile, no clonality | K |

**Verdict per candidate Onca piece.**

| Candidate piece | Verdict | Concrete gap or duplicate |
|---|---|---|
| Type-percentile panel (FGA, wGII, aneuploidy, LOH, amplification count, WGD) | **Saves work** | Today: download the TCGA type from cBioPortal or GDC, recompute the same measure the same way, and rank by hand. PCGR does this for TMB only. Not new biology (spec anti-goal stands). |
| Gain/loss-by-arm bars against type frequency | **Saves work**, small | cBioPortal and GISTIC show cohort arm frequencies but not one new tumour overlaid. The overlay is the time-saver. |
| CCF clustering using Onca's own CN and purity | **Saves work and removes an error source** | PyClone makes the user join segments and supply purity. PURPLE does it but only for its own pipeline. Onca can convert with the *same QC-checked solution* it already uses for every other measure, from six caller formats. |
| "Not enough mutations to judge" refusal, with a measured minimum | **Tells something new** | No published minimum mutation count for single-sample clustering was found (see §4). Tarabichi 2021 says only "ensure the number of SNVs called is sufficient". A measured floor, plus nrpcc, is original. |
| Clonal vs subclonal label per CN event (arm gains) | **Partly new** | MutationTimeR labels mutations, and Battenberg labels segments. Linking Onca's validated before/after-doubling arm timing to whether the event is clonal or subclonal, in one place, is not offered by any tool found. Needs subclonal CN input (optional Battenberg) for the CN side. |
| Combined view (CN events + timing + clones + type context, grounded chat, QC first) | **The main original piece** | Every part exists separately (table above). No tool found takes heterogeneous inputs, gates each inference on data sufficiency, and shows them together with cohort-bound citations. This is from a targeted search, not a full market scan. |

## 2. What copy number alone can measure about aggressiveness

From segments alone (no mutations), Onca can describe five things.

- **Accumulated burden**: FGA, wGII, aneuploidy (arm count), LOH fraction, number and size of focal
  amplifications.
- **Doubling**: WGD yes/no, and pre/post-WGD order of arm events (Onca's validated timing).
- **Type of instability**: CIN signatures (Drews 2022 [V-prior]; Steele 2022 [V abstract]).
- **Departure from type**: how far the profile sits from its type's usual path (step 2).
- **Subclonal CN**, only if the input carries two-state calls (Battenberg-style). ASCAT clonal segments
  cannot show it [V-prior].

It cannot measure four things.

- **Ongoing instability** from one sample. Bulk CN is cumulative (Bakhoum 2018 [V-prior]).
- **Clone number**. That needs allele fractions or subclonal CN.
- **ecDNA**. That needs SV/WGS amplicon reconstruction (Kim 2020 [V abstract](https://doi.org/10.1038/s41588-020-0678-2)).
- **Chromothripsis** as fact.

Dentro 2021 adds a caution: the fraction of subclonal CN varies widely by type (13.3% ± 16.8% in chromophobe
RCC up to 53.8% ± 32.0% in prostate), and burden, WGD and power did not explain the variation [V]. Type
context is therefore essential for any heterogeneity number.

## 3. Published outcome associations (the only material an "associated with" line may cite)

Full table with all numbers in `research_notes/.../outcome_associations.md`.

| Measure | Best within-type evidence | Effect | Survives the paper's own adjustment? | Tag |
|---|---|---|---|---|
| WGD | Bielski 2018, 9,692 advanced cancers (MSK-IMPACT/FACETS) [doi](https://doi.org/10.1038/s41588-018-0165-1) | Pan-cancer OS HR 1.18 (1.08-1.32) adj. for type, age, TP53. KRAS-mut CRC adj. HR 2.3 (1.2-4.4). TP53-wt ER+/HER2− breast adj. HR 2.1 (1.1-3.7) | Yes for these covariates; **no stage term** (advanced cohort) | V full text |
| FGA in those same subgroups | Bielski 2018 | "not significantly associated with survival" | — | V full text |
| Truncal WGD | Frankell 2023, TRACERx 421 NSCLC [doi](https://doi.org/10.1038/s41586-023-05783-5) | HR 1.04 (0.73-1.49) vs no WGD: null | — | V full text |
| Subclonal WGD | Frankell 2023 | DFS HR 1.63 (1.08-2.47) | **No**, once stage, age, pack-years, histology and adjuvant therapy are in | V |
| SCNA heterogeneity | Frankell 2023 (392 patients) | DFS HR 1.38 (1.03-1.83); early relapse ratio 2.23 (1.39-3.56) | **No** in the combined stage-adjusted model | V |
| Recent subclonal expansion | Frankell 2023 | DFS HR 1.53 (1.13-2.1) | **Yes**, but needs multi-region trees | V |
| Clone count (single biopsy) | Andor 2016, 1,165 TCGA exomes [doi](https://doi.org/10.1038/nm.3984) | >2 clones HR 1.49 (1.20-1.87); risk falls again above 4 clones | Adjustment not retrieved | V abstract |
| CN burden (FGA) | Hieronymus 2018 [doi](https://doi.org/10.7554/eLife.37294) | Prostate-cancer death, independent of clinical prognosticators; TCGA breast, endometrial, ccRCC, thyroid, CRC; "varied based on cancer type"; purity-sensitive | Prostate yes | V abstract |
| Aneuploidy (arm count) | Stopsack 2019, 404 prostate, 15-y follow-up [doi](https://doi.org/10.1073/pnas.1902645116) | ≥5 arm events OR 5.3 (2.2-13.1) for lethal disease, same Gleason | Gleason yes | V abstract (aneuploidy inferred from RNA, not DNA) |
| Aneuploidy score | Taylor 2018 [doi](https://doi.org/10.1016/j.ccell.2018.03.007) | Correlates with TP53, proliferation, low immune signalling; **no survival claim in abstract** | — | V abstract |
| Driver-gene CNAs | Smith & Sheltzer 2018, 17,879 tumours [doi](https://doi.org/10.7554/eLife.39217) | Focal worse than broad; many stay prognostic after stage, grade, TP53, total aneuploidy | Yes for many | V abstract |
| CN signatures | Steele 2022 [doi](https://doi.org/10.1038/s41586-022-04738-6) | Amplicon signatures linked to disease-specific survival in some types | Not retrieved | V abstract |
| CIN signatures | Drews 2022 [doi](https://doi.org/10.1038/s41586-022-04789-9) | "predict drug response"; Thompson 2025 chemo HRs carry heavy caveats | — | V abstract; V-prior |
| LOH burden | HRD-LOH literature | Treatment-response marker, not an established prognostic | — | K: do not use |

What this means in plain terms:

- **The candidates for an "associated with" line** are WGD (only in Bielski's subgroups, labelled
  advanced disease) and FGA or aneuploidy in prostate cancer.
- **Andor's non-monotonic curve** argues against any "more = worse" wording.
- **Single-biopsy clone count** has only one exome study behind it, and it depends on the method used.
- **TRACERx is multi-region NSCLC**: its HRs should not be attached to a single-sample clone count.

## 4. Clone estimation from allele fractions

**How the conversion is done.** For a mutation in a clonal segment, Dentro 2021 (STAR Methods) [V] works in
four steps:

1. Mutation copy number CN_M = VAF × (ρ·CN_T + (1−ρ)·CN_N) / ρ, where ρ is purity and CN_T, CN_N are tumour
   and normal total copy number.
2. Multiplicity m = the integer in 1..major CN closest to CN_M.
3. CCF = CN_M / m.
4. Fit a mixture model to the CCFs.

Onca already holds ρ, CN_T, major and minor CN for every segment, so step 1 needs only the MAF's
`t_alt_count`/`t_ref_count`. Mutations in subclonal CN segments need the two-state model (or must be excluded).
That is where optional Battenberg input helps.

**Power depends on depth × purity, not on mutation count, on WGS.**

- nrpcc = ρ·coverage / (ρ·ploidy + 2(1−ρ)). Dentro: nrpcc "is a strong factor influencing the number of
  identified subclones ... whereas the total number of mutations ... does not impact the reconstruction".
- nrpcc ≥ 10 is powered for subclones at CCF ≥ 30% [V].
- Tarabichi 2021: nrpcc 10 ≈ 40× at 50% purity in a diploid tumour [V]
  ([doi](https://doi.org/10.1038/s41592-020-01013-2)).
- On average 14% of SNVs in observable subclones fall below detection (winner's curse) [V via fetch].

**Exomes and panels (Tarabichi 2021 [V]).**

- "WES detects ~50-fold fewer SNVs and indels, and decreases CNA reconstruction resolution and quality."
- "A low coding substitution rate can lead to insufficient data for accurate subclonal reconstruction in
  exome-based studies."
- Small panels "rarely support meaningful subclonal reconstruction", and allele-specific CN from few genes
  "will be unreliable".
- Fresh-frozen tissue only (FFPE quality varies).
- Single-region sampling "systematically underestimates the number of subclones".

**Failure modes, with numbers.**

- **Methods disagree.** Liu 2020: 16 pipelines on 293 prostate cancers; architecture and timing "vary
  extensively across pipelines". Battenberg-based pipelines favour one population, MuTect-based ones several.
  Single samples find fewer than half the populations seen by multi-region sequencing [V abstract]
  ([doi](https://doi.org/10.1038/s41467-020-20055-w)).
- **Over-splitting.** A PairClone preprint reports PyClone producing 34 clusters from 1,800 SNVs. This comes
  from a search snippet only [unverified].
- **Illusion of clonality.** A locally dominant subclone looks clonal [V Tarabichi; Frankell].
- **Purity/ploidy error.** A wrong solution shifts every CCF. Onca's QC verdict must gate this.

**Minimum mutation count.** None was found in the published literature (PubMed and web searched; Tarabichi
gives no figure). Onca's untimed TCGA exomes had a median of 53 SNVs (spec §4). Dentro's consensus median is
about 5,300 SNVs per WGS tumour [V, computed from the open structures file]. The §5.3 downsampling (25 to 500)
spans that gap, and its result would be a genuinely new, publishable number.

## 5. Open reference data and access tiers

| Resource | Access | Exact location | Tag |
|---|---|---|---|
| PCAWG consensus clone structure, per cluster (CCF, n SNVs/indels/SVs) | **Open** (no licence file in repo) | `github.com/PCAWG-11/Heterogeneity/code_figures_paper/figure_5/consensus_subclonal_reconstruction_v1.1_20181121_structures.txt.gz` | V |
| PCAWG consensus summary per tumour (num_subclones, clonal/subclonal counts, frac_clonal, cluster CCFs) | **Open** | same folder, `..._summary_table.txt.gz`; also bucket `PCAWG/evolution_and_heterogeneity/icgc_sample_annotations_summary_table.txt` (adds nrpcc, coverage, survival time, stage) | V |
| PCAWG per-mutation CCF and cluster assignment (`*_mutccf*`) | **Controlled**: ICGC DACO (ICGC donors); dbGaP via PDC (TCGA donors). Not in open bucket (HEAD 404) | bucket `PCAWG/subclonal_reconstruction/README.md` | V |
| PCAWG consensus CN (clonal major/minor, star), purity, ploidy | **Open** | bucket `PCAWG/consensus_cnv/` | V |
| Battenberg and Sclust two-state subclonal CN per segment | **Open** | bucket `PCAWG/consensus_cnv/consensus.20170119.somatic.cna.annotated.tar.gz` (2,778 files) | V |
| PCAWG SNVs with t_alt/t_ref counts | **Open** for 1,950 ICGC aliquots; TCGA donors controlled | bucket `PCAWG/consensus_snv_indel/final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz` (925 MB) | V |
| Dentro simulated tumours with per-mutation truth (PhylogicNDT500, SimClone1000) | **Open**, CC BY 4.0 | Mendeley Data [doi 10.17632/by4gbgr9gd.1](https://doi.org/10.17632/by4gbgr9gd.1) | V (page summary; file list not rendered) |
| TRACERx 421 WES | **Controlled**, TRACERx DAC | EGA EGAS00001006494 | V |
| TRACERx 421 figure data (Zenodo 7018497) | **Restricted** (Zenodo API `access_right: restricted`) | zenodo.org/records/7018497 | V. Corrects the earlier report's hope that it was open. |

Bucket base URL: `https://object.genomeinformatics.org/icgc25k-open/` (anonymous S3; ICGC ARGO docs [V-prior]).

## 6. A pre-registered within-type check against TCGA-CDR

**Feasible, but only as a narrow, honest association check.** Liu 2018 [V full text]
([doi](https://doi.org/10.1016/j.cell.2018.02.052)) gives the endpoint rules:

- **PFI is the default endpoint.** It is "recommended for use without reservation in all but 4 of the 33" types
  (exceptions: LAML (no data), DLBC and KICH (caution), PCPG).
- **No endpoint is usable for PCPG.**
- **OS is not recommended for TGCT, THYM, DLBC and PCPG**, and only with caution for BRCA, KICH, LGG, PRAD,
  READ and THCA. PRAD has 10 OS events in 500 cases.
- **Median follow-up is 22.1 months.**
- The authors warn that adding molecular subgroups "begins to partition the sample sets", and that findings
  "should be further validated on independent tumor datasets". They advise using primary tumours only (SKCM is
  mostly metastases).
- The table is open: GDC `TCGA-CDR-SupplementalTableS1.xlsx` (api.gdc.cancer.gov/data/1b5f413e-…, HTTP 206 on
  a range request) [V].

**Pitfalls.**

- **Many types × many measures × several endpoints** means multiple testing.
- **Stage confounding.** Burden rises with stage, so stage has to be in the model; pathologic stage fields are
  in the CDR [K].
- **Non-proportional hazards.**
- **Purity confounding** (Hieronymus) and **TP53 confounding** (Bielski).
- **Small types.** UVM 80, CHOL 45.
- **Self-inclusion.** The TCGA tumours that define Onca's percentiles are the same ones being tested, so the
  check describes TCGA rather than validating anything.
- **ASCAT-on-array only.** It does not transfer to other platforms without the §9 calibration project.

**How to report it honestly** (recommendation):

- Pre-register a short list before any data are touched: measure, type, endpoint (PFI), covariates (age,
  stage), direction, and a correction method.
- Report per-type HRs with CIs and the number of events, including the nulls.
- Phrase results as "in TCGA <type> (n, events), higher X was / was not associated with shorter PFI after
  adjusting for stage and age".
- Do not use the words "predicts" or "risk", and never apply a result to the user's tumour.
- Treat Bielski and Hieronymus as external replications to compare against, not as targets.

## 7. Patient-use notes (for later; no clinician features this stage)

- **Labelling.** Every surface should carry "For research use only. Not for diagnosis, prognosis or treatment
  decisions." Under TGA, FDA and EU rules the intended purpose decides device status. A label helps only if the
  functions match it. TGA: two-step test, and *every* function must meet an exclusion
  ([TGA excluded software](https://www.tga.gov.au/resources/resource/guidance/excluded-software)) [V via
  search summary]. TGA text on research-use-only wording was not found [unverified].
- **What would trigger device rules.**
  - Any output **intended** to inform a diagnosis, prognosis or treatment for an individual patient [K for
    exact statutory wording].
  - In the US, the January 2026 CDS guidance keeps the four 520(o)(1)(E) criteria. It covers only HCP-facing
    tools, so patient-facing prognosis would not qualify for the exclusion
    ([FDA CDS guidance](https://www.fda.gov/regulatory-information/search-fda-guidance-documents/clinical-decision-support-software))
    [V via search summary; criteria text not read].
  - In the EU, MDCG 2019-11 makes software for cancer diagnosis class III under Rule 11 [V via search summary].
  - Onca's no-prognosis rule, no composite score and no treatment wording are what keep it on the research
    side.
  - Showing a patient their own percentile plus an outcome association edges toward prognosis, so a regulatory
    opinion should be obtained before any patient-facing release.
- **Privacy of chat egress.**
  - Anthropic API content is not retained by default, except "Covered Models" (30 days), and is not used for
    training without permission. Zero Data Retention is available by arrangement
    ([docs](https://platform.claude.com/docs/en/build-with-claude/api-and-data-retention)) [V via search
    summary].
  - Pseudonymised genomic summaries are still personal information under GDPR (Recital 26) [K] and probably
    under the Australian Privacy Act (APP 8 cross-border disclosure; OAIC Chapter 8 v1.3) [V framework; K for
    pseudonymisation].
  - The existing rule (derived summaries only; no IDs, no dates, no free-text clinical notes) is right. For
    patient use, add consent wording that names the overseas processor.

## Data gate verdicts (§5.2)

Evidence (README text, bucket listings, file headers and computed counts) is in
`research_notes/.../data_gate_pcawg.md` and `raw/`.

| Item | Verdict | Exact URL | Notes |
|---|---|---|---|
| (a) PCAWG subclonal architecture consensus | **OPEN at cluster and tumour level; CONTROLLED per mutation** | `https://raw.githubusercontent.com/PCAWG-11/Heterogeneity/master/code_figures_paper/figure_5/consensus_subclonal_reconstruction_v1.1_20181121_structures.txt.gz` and `..._summary_table.txt.gz`; `https://object.genomeinformatics.org/icgc25k-open/PCAWG/evolution_and_heterogeneity/icgc_sample_annotations_summary_table.txt` | Per-mutation CCF and assignment: ICGC DACO (ICGC) / dbGaP (TCGA). Repo has no licence file. GitHub v1.1_20181121 vs bucket 20190221 beta1 versions not compared. |
| (b) PCAWG subclonal copy number | **OPEN (per caller: Battenberg + Sclust two-state calls); no consensus subclonal product exists** | `https://object.genomeinformatics.org/icgc25k-open/PCAWG/consensus_cnv/consensus.20170119.somatic.cna.annotated.tar.gz` | Raw Sanger/Battenberg files are controlled, but the per-segment states and fractions are in the open annotated files |
| (c) SNVs with allele fractions, same tumours | **OPEN for 1,950 ICGC aliquots**; TCGA-donor aliquots CONTROLLED (dbGaP) | `https://object.genomeinformatics.org/icgc25k-open/PCAWG/consensus_snv_indel/final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz` | PASS-only; has `t_alt_count`, `t_ref_count`; aliquot UUIDs match (a) and (b) |

**What this means for the throwaway clone test (§5.3).** It can run on open data with no application.

1. **Choosing tumours.** Pick ~20 ICGC tumours from the open annotation table, using nrpcc, purity, type and
   num_subclones to span the range. Prefer nrpcc ≥ 10 so the consensus itself is trustworthy.
2. **Running.** Run PyClone-VI on the open MAF counts, with Onca-parsed consensus CN and purity.
3. **What can be compared.** Clone count, cluster CCFs, clonal fraction (`frac_clonal`), and number of
   clonal/subclonal SNVs against the consensus.
4. **What cannot be compared.** Per-mutation clonal/subclonal assignment on real tumours. The closest proxy is
   assigning each mutation to the nearest consensus cluster by its own CCF, which is weaker and circular-ish,
   so label it.
5. **Per-mutation truth from simulations.** Add 10-20 SimClone1000 or PhylogicNDT500 simulations from
   Mendeley (CC BY 4.0) for a true per-mutation check at full and downsampled counts.
6. **Segment rules.** Mutations in segments where Battenberg calls a subclonal state can be flagged, using the
   open annotated tarball, and either excluded or modelled.
7. **Consent needed.** None. Not stopping, because the reference is open at the level the test needs. Harry
   should still confirm that cluster-level comparison is acceptable (see Implications).

## Implications for Onca (recommendations, not decisions)

1. **Recommendation: keep Part 2's main claim narrow and measurable.** "Clone estimates from your own
   mutation calls, converted with the same QC-checked copy-number solution, with a measured minimum below
   which Onca says *not enough mutations to judge*." The measured minimum (from §5.3, downsampling ICGC WGS
   plus simulations) is the most original output of this stage. It is worth reporting as Onca's own number,
   like the κ 0.93 timing check.
2. **Recommendation: gate on nrpcc as well as mutation count.** Dentro shows depth × purity, not count,
   decides power on WGS. Onca can compute nrpcc if the user supplies coverage, or estimate it from MAF depth
   (`t_alt_count + t_ref_count`) and purity. Store both and show both.
3. **Recommendation: treat exome and panel clone counts as "limited" by default.** Run the test at exome-like
   counts, and expect that panels mostly get "not enough to judge" (Tarabichi).
4. **Recommendation: Part 1 should carry at most two "associated with" lines, and only after Harry approves:**
   - WGD: "associated with shorter overall survival in advanced <KRAS-mutant colorectal | TP53-wild-type
     ER+/HER2− breast> cancer (Bielski 2018)". Shown only for those types and states, and labelled advanced
     disease.
   - FGA/aneuploidy in prostate: "associated with prostate-cancer death independent of Gleason grade
     (Hieronymus 2018; Stopsack 2019)".

   No association line for clone count, LOH burden, amplification count or heterogeneity. Their evidence is
   pan-cancer, multi-region, non-monotonic, or loses significance after stage.
5. **Recommendation: frame the type panel as time-saving context.** For example, "Where this tumour sits
   among TCGA <type> (ASCAT, SNP array)". Keep the spec's anti-goal.
6. **Recommendation: if a TCGA-CDR check is wanted, pre-register it as a description of TCGA, not a validation
   of Onca.** Use PFI only, adjust for stage and age, cover only types with enough events, and report the
   nulls. It should not unlock any user-facing outcome line by itself.
7. **Recommendation: the combined view is the originality claim, so build the joins Onca uniquely holds.**
   Two examples: an arm gain timed "before doubling" that is also clonal, and a focal amplification that sits in
   a subclonal segment. Both require the optional Battenberg input or the PCAWG annotated-style two-state
   columns. A Battenberg reader would be a small adapter, since the column names are seen above.
8. **Recommendation: record in the methods log** that the earlier note "consensus subclonal reconstructions are
   controlled" was only half right (controlled per mutation, open per cluster via GitHub), and that TRACERx
   Zenodo 7018497 is restricted.

## Must-verify list

1. Whether GitHub `consensus_subclonal_reconstruction_v1.1_20181121_*` equals the bucket's `20190221 beta1`
   consensus (cluster counts or CCFs may differ).
2. Re-use terms for the PCAWG-11/Heterogeneity repo files (no licence file) and for the `icgc25k-open` bucket
   (no licence text found). Cite and do not redistribute until checked.
3. Exact meaning of the Battenberg columns in the annotated CN files (`frac1_A` = fraction of tumour cells?
   `_A` = solution A?), and how often they are non-NA.
4. Mendeley by4gbgr9gd file list and sizes (the page did not render the file list).
5. Whether the open MAF's PASS-only SNVs match the SNV set Dentro clustered (the controlled set may include
   non-PASS calls). This affects cluster sizes.
6. Andor 2016: covariates in the >2-clones HR model.
7. Jamal-Hanjani 2017 HR 4.9 CI and covariates (carried from the earlier report).
8. Hieronymus 2018 per-type HRs and the exact covariates in the prostate model.
9. Steele 2022: which types and signatures are linked to DSS, and the effect sizes.
10. Drews 2022: any survival analyses in the paper body (abstract says drug response only).
11. Taylor 2018: confirm there is no survival analysis of the aneuploidy score in the full text.
12. PCGR: confirm it has no clonality, WGD or arm-level type comparison (absence not confirmed).
13. Commercial report contents (FoundationOne CDx gLOH, Myriad GIS, Caris): marked [K].
14. CNAqc: exact CCF computation and whether it outputs clusters.
15. Liu 2018: full list of the 13 types with all four endpoints recommended (extract truncated after PAAD).
16. TCGA-CDR stage field names and completeness per type.
17. PCAWG clinical xlsx: vital-status field (needed for any PCAWG survival use; only survival time is in the
    annotation table).
18. TGA s41BD definition wording on "prognosis/prediction", and any TGA statement on research-use-only software.
19. FDA January 2026 CDS guidance: exact text of the four criteria.
20. EU MDR or MDCG wording on research-only software, and whether MDCG 2019-11 was revised in 2025.
21. OAIC de-identification guidance on pseudonymised data, and the new exception in APP Guidelines Chapter 8 v1.3.
22. Anthropic DPA wording on retention for the model Onca's chat uses (Covered Model or not).
23. The "PairClone: PyClone 34 clusters from 1,800 SNVs" and "<5 SNVs = failed reconstruction" snippets: open the
    sources or drop them.
24. Dentro 2021 "14% of SNVs in observable subclones fall below the detection limit": this came via a fetch
    summary and should be confirmed in the text.
