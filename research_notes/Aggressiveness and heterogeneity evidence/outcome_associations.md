# Notes: published outcome associations per measure (2026-12-09)

Tags as in the other notes. "Within type" = association shown inside one cancer type (or adjusted for type).
"Stage-independent" = stage in the multivariable model.

| Measure | Study | Cohort | Effect | Within type? | Stage-adjusted? | Tag |
|---|---|---|---|---|---|---|
| WGD | Bielski 2018 Nat Genet, DOI 10.1038/s41588-018-0165-1, PMID 30013179 | 9,692 advanced cancers, MSK-IMPACT (FACETS) | OS HR 1.3 (1.2–1.4) unadjusted; **1.18 (1.08–1.32)** adjusted for cancer type, age, TP53 | Pan-cancer adjusted for type; KRAS-mut CRC HR 2.8 (1.5–5.2), adj. **2.3 (1.2–4.4)** (age, MSI, sidedness); TP53-wt ER+/HER2− breast HR 2.0 (1.2–3.3), adj. **2.1 (1.1–3.7)** | No stage term in pan-cancer model (advanced cohort); subgroup models adjust "clinical features prognostic at diagnosis" | V full text |
| FGA (in same Bielski subgroups) | Bielski 2018 | same | FGA "was not significantly associated with survival" in KRAS-mut CRC and ER+/HER2− breast | yes | — | V full text |
| Truncal vs subclonal WGD | Frankell 2023 Nature, DOI 10.1038/s41586-023-05783-5, PMID 37046096 | TRACERx 421 NSCLC, multi-region WES, 392 for DFS | Subclonal WGD vs none DFS HR 1.63 (1.08–2.47); truncal-only WGD vs none HR **1.04 (0.73–1.49)** | NSCLC only | In final model with stage, age, pack-years, histology, adjuvant: subclonal WGD **not** significant | V full text |
| SCNA ITH (fraction of aberrant genome subclonal) | Frankell 2023 | same | DFS HR 1.38 (1.03–1.83) (median split); early relapse RMTL ratio 2.23 (1.39–3.56); extrathoracic relapse OR 2.7 | NSCLC | **Not significant** in the stage-adjusted combined model | V full text |
| SCNA ITH | Jamal-Hanjani 2017 NEJM, PMID 28445112 | TRACERx first 100 | HR 4.9 (from prior report) | NSCLC | CI/covariates not retrieved | V-prior for HR |
| Mutational ITH | Frankell 2023 | 392 | DFS HR 0.85 (0.64–1.13), null | NSCLC | — | V |
| Recent subclonal expansion score | Frankell 2023 | 392 | DFS HR **1.53 (1.13–2.1)** median split; 1.25 per 0.3 (1.06–1.5) | NSCLC | **Yes — significant after stage etc.** | V |
| Clone number (single biopsy) | Andor 2016 Nat Med, DOI 10.1038/nm.3984, PMID 26618723 | 1,165 TCGA exomes, 12 types, EXPANDS + PyClone | >2 clones HR 1.49 (1.20–1.87); risk **declines** with >4 clones; CNA <25% or >75% of genome HR 0.15 (0.08–0.29) (lower risk) | pan-cancer (adjustment not retrieved) | not retrieved | V abstract |
| CNA burden (FGA) | Hieronymus 2018 eLife, DOI 10.7554/eLife.37294, PMID 30178746 | Conservatively treated prostate (biopsy/TURP); TCGA; MSK-IMPACT validation | Prognostic for prostate-cancer death "independent of standard clinical prognosticators"; DFS/OS associations in TCGA breast, endometrial, ccRCC, thyroid, colorectal; "prognostic value varied based on cancer type"; affected by purity in some cohorts | yes, per type | prostate: yes (Gleason/CAPRA) [V-prior] | V abstract |
| Aneuploidy (arm count) | Stopsack 2019 PNAS, DOI 10.1073/pnas.1902645116, PMID 31085648 | 404 primary prostate, 2 prospective cohorts, 15 y median follow-up; aneuploidy inferred from transcriptome | ≥5 arm alterations: OR 5.3 (2.2–13.1) for lethal cancer vs none, same Gleason | prostate | Gleason-matched; holds in Gleason 8–10 | V abstract |
| Aneuploidy / CNAs | Smith & Sheltzer 2018 eLife, DOI 10.7554/eLife.39217, PMID 30526857 | 17,879 tumours | Driver-gene CNAs carry prognostic power, mutations little; focal worse than broad; many remain prognostic controlling for stage, grade, TP53, **total aneuploidy** | per type + meta-analysis | yes for many gene CNAs | V abstract |
| Aneuploidy score correlates | Taylor 2018 Cancer Cell, DOI 10.1016/j.ccell.2018.03.007, PMID 29622463 | 10,522 TCGA | Correlates with TP53 mutation, mutation rate, proliferation expression; anti-correlated with immune signalling | — | — | V abstract. **No survival association stated in abstract.** |
| CN signatures | Steele 2022 Nature, DOI 10.1038/s41586-022-04738-6, PMID 35705804 | 9,873 TCGA | Some types: amplicon signatures associated with ecDNA, **disease-specific survival**, MDM2 gains | within some types | not retrieved | V abstract |
| CIN signatures | Drews 2022 Nature, DOI 10.1038/s41586-022-04789-9, PMID 35705807 | 7,880 tumours, 33 types | "The signatures predict drug response" — survival association not in abstract | — | — | V abstract; Thompson 2025 chemo-resistance HRs V-prior with heavy caveats |
| ecDNA | Kim 2020 Nat Genet, DOI 10.1038/s41588-020-0678-2, PMID 32807987 | 3,212 WGS | Shorter survival "even when controlled for tissue type" | type-adjusted | not stated | V abstract (Onca cannot call ecDNA) |
| LOH burden (HRD-LOH) | Abkevich 2012 / Telli 2016 [K] | — | Predictive of platinum/PARP response, not established as prognostic | — | — | K — do not use |

Key reading:
- Only two lines survive stage adjustment *in their own papers* and are within-type: WGD in specific MSK
  subgroups (advanced disease; not stage), FGA/aneuploidy in prostate (Gleason/CAPRA adjusted). Everything
  heterogeneity-related in TRACERx loses significance once stage etc. are added, except the "recent subclonal
  expansion" score, which needs multi-region phylogenies.
- Non-monotonic evidence (Andor 2016: >4 clones and extreme CNA lower risk) argues against "more = worse"
  phrasing.
- Smith & Sheltzer 2022 Cell Rep (DOI 10.1016/j.celrep.2022.110569) [V abstract]: >100,000 significant
  prognostic features; adverse biomarkers mostly proliferation/housekeeping genes — a caution that
  prognostic association ≠ biology to act on.
